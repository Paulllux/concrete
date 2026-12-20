// Model: bouwboom met stabiele namen en rechtstreekse bewerkingen (zie model.h en docs/BEWERKBAAR.md).
//
// Opbouw:
//   - Gegevens: de bewerkingen in het receptformaat (wkern::parameters::W), elk met een naam en
//     verwijzingen; de openbare parameters (variabelen van de uitdrukkingen).
//   - Berekening: per stap wordt de bewerking ingevuld (uitdrukkingen), worden de verwijzingen opgelost op
//     het lichaam van de vorige stap, en vormt het opgeloste recept tot en met die stap de sleutel van een
//     cache. Een stap met dezelfde sleutel als een vorige berekening wordt hergebruikt; alleen vanaf de
//     eerste gewijzigde bewerking wordt opnieuw gebouwd. Een lichaam wordt alleen gebouwd waar het nodig
//     is: voor een verwijzing van de volgende stap, het eindresultaat of een vraag naar een tussenstand.
//   - Namen: elke vorm-bewerking legt dragers vast (vlak, cilinder, kegel, bol, torus met naam en zin).
//     Een vlak van het resultaat dat op een drager ligt (randen en binnenpunt, met dezelfde buitenzin),
//     krijgt diens naam. De overige vlakken komen uit rand- en schilbewerkingen: hun naam volgt uit de
//     buren (de twee vlakken van de afgeronde ribbe) of uit een verschoven drager. Zie BEWERKBAAR.md.
#include "model.h"
#include "concrete_intern.h"
#include "../src/invoertoets.h"
#include "../src/model9.h"
#include "../src/veeg10.h"
#include "../src/wis.h"
#include "../tools/invoer.h"
#include "../tools/parameters.h"
#include <algorithm>
#include <cctype>
#include <charconv>
#include <chrono>
#include <cmath>
#include <map>
#include <mutex>
#include <set>

namespace concrete {
namespace {
namespace N=wkern::nurbs;
namespace prm=wkern::parameters;
using NP=wkern::vrij11::P;
using W=prm::W;
using wkern::vrij11::dot;
using wkern::vrij11::kruis;
using wkern::vrij11::norm;

void eis(bool ok,const std::string& reden) { if (!ok) throw Fout(reden); }

// ---------------------------------------------------------------- JSON
W lees_w(const std::string& t) {
    prm::Lezer l{t};
    W w=l.waarde();
    return w;
}
std::string tekst(const W& w) {
    std::string u;
    prm::schrijf(w,u);
    return u;
}
std::string getal(double x) {
    eis(std::isfinite(x),"maat is geen eindig getal");
    if (x==0) return "0";
    char b[40];
    auto r=std::to_chars(b,b+sizeof b,x);
    return std::string(b,r.ptr);
}
W w_getal(double x) { W w; w.soort='#'; w.s=getal(x); return w; }
W w_tekst(const std::string& s) { W w; w.soort='"'; w.s=s; return w; }
W w_lijst() { W w; w.soort='['; return w; }
W w_punt(NP p) { W w=w_lijst(); w.a={w_getal(p.x),w_getal(p.y),w_getal(p.z)}; return w; }
double num(const W& w) {
    eis(w.soort=='#',"getal verwacht, gevonden: "+tekst(w));
    double x=0;
    auto r=std::from_chars(w.s.data(),w.s.data()+w.s.size(),x);
    eis(r.ec==std::errc(),"onleesbaar getal "+w.s);
    return x;
}
NP punt3(const W& w) {
    eis(w.soort=='[' && w.a.size()==3,"punt verwacht, gevonden: "+tekst(w));
    return {num(w.a[0]),num(w.a[1]),num(w.a[2])};
}
NP np(P p) { return {p.x,p.y,p.z}; }
P cp(NP p) { return {p.x,p.y,p.z}; }
NP eenheid(NP p) { const double l=norm(p); return l>0?p/l:NP{}; }
bool is_uitdrukking(const W& w) { return w.soort=='"' && !w.s.empty() && w.s[0]=='='; }
std::string trim(std::string s) {
    while (!s.empty() && s.front()==' ') s.erase(s.begin());
    while (!s.empty() && s.back()==' ') s.pop_back();
    return s;
}

// ---------------------------------------------------------------- beweging
struct Beweging {
    double r[3][3]={{1,0,0},{0,1,0},{0,0,1}};
    NP t;
    NP draai(NP p) const { return {r[0][0]*p.x+r[0][1]*p.y+r[0][2]*p.z,r[1][0]*p.x+r[1][1]*p.y+r[1][2]*p.z,
                                   r[2][0]*p.x+r[2][1]*p.y+r[2][2]*p.z}; }
    NP operator()(NP p) const { return draai(p)+t; }
    // eerst b, dan deze
    Beweging na(const Beweging& b) const {
        Beweging c;
        for (int i=0;i<3;++i) for (int j=0;j<3;++j) {
            double s=0;
            for (int k=0;k<3;++k) s+=r[i][k]*b.r[k][j];
            c.r[i][j]=s;
        }
        c.t=draai(b.t)+t;
        return c;
    }
    Beweging inverse() const {
        Beweging c;
        for (int i=0;i<3;++i) for (int j=0;j<3;++j) c.r[i][j]=r[j][i];
        c.t=c.draai(t)*-1.;
        return c;
    }
};
// Draaiing om as door punt c over graden (rechterhand), zoals "draai" in de kern; veelvouden van 90 exact.
Beweging rotatie(NP c,NP as,double graden) {
    const double l=norm(as);
    eis(l>0,"draaiing: as nul");
    as=as/l;
    const double a=graden*wkern::pi_d/180;
    double co=wkern::wis::cos(a),si=wkern::wis::sin(a);
    for (double* x:{&co,&si}) if (std::abs(*x)<1e-15) *x=0; else if (std::abs(std::abs(*x)-1)<1e-15) *x=*x>0?1:-1;
    Beweging b;
    const double u[3]={as.x,as.y,as.z};
    for (int i=0;i<3;++i) for (int j=0;j<3;++j) {
        double e=(1-co)*u[i]*u[j]+(i==j?co:0);
        const int k=3-i-j;
        if (i!=j) e+=((j==(i+1)%3)?-1:1)*si*u[k];
        b.r[i][j]=e;
    }
    b.t=c-b.draai(c);
    return b;
}
Beweging verschuiving(NP d) { Beweging b; b.t=d; return b; }

// ---------------------------------------------------------------- dragers
// Een oppervlak dat een bewerking maakt, met naam en buitenzin (de zin van het lichaam na de bewerking).
struct Drager {
    int soort=0; // 0 vlak, 1 cilinder, 2 kegel, 3 bol, 4 torus
    NP o,z;      // vlak: punt en normaal; anders basis/centrum en as (eenheid)
    double r=0,k=0; // cilinder/bol: straal; kegel: straal in o, k = dr/dt; torus: r = buis, k = grote straal
    double teken=1;  // buitennormaal = teken * gradiënt (vlak: z; anders radiaal naar buiten)
    std::string naam,element;
    int stap=-1;
    int bron=-1; // index van de drager waaruit deze verplaatst werd (directe bewerking), anders -1
};
double afstand(const Drager& d,NP p) {
    const NP q=p-d.o;
    switch (d.soort) {
    case 0: return dot(d.z,q);
    case 1: { const NP rad=q-d.z*dot(q,d.z); return norm(rad)-d.r; }
    case 2: { const double t=dot(q,d.z); const NP rad=q-d.z*t;
              return (norm(rad)-(d.r+d.k*t))/std::sqrt(1+d.k*d.k); }
    case 3: return norm(q)-d.r;
    default: { const double h=dot(q,d.z); const NP rad=q-d.z*h; const double rho=norm(rad);
               return wkern::wis::hypot(rho-d.k,h)-d.r; }
    }
}
NP gradient(const Drager& d,NP p) {
    const NP q=p-d.o;
    NP g;
    switch (d.soort) {
    case 0: g=d.z; break;
    case 1: g=eenheid(q-d.z*dot(q,d.z)); break;
    case 2: { const NP rad=eenheid(q-d.z*dot(q,d.z)); g=(rad-d.z*d.k)/std::sqrt(1+d.k*d.k); break; }
    case 3: g=eenheid(q); break;
    default: { const NP rad=eenheid(q-d.z*dot(q,d.z)); g=eenheid(q-rad*d.k); break; }
    }
    return g*d.teken;
}
Drager beweeg(Drager d,const Beweging& b) {
    d.o=b(d.o);
    d.z=eenheid(b.draai(d.z));
    return d;
}
// Verschoven langs de buitennormaal over s.
Drager verschoven(Drager d,double s) {
    switch (d.soort) {
    case 0: d.o=d.o+d.z*(d.teken*s); break;
    case 2: d.r+=d.teken*s*std::sqrt(1+d.k*d.k); break;
    default: d.r+=d.teken*s;
    }
    return d;
}
Drager vlakdrager(NP o,NP n,const std::string& el) { Drager d; d.soort=0; d.o=o; d.z=eenheid(n); d.element=el; return d; }

NP as_van(const W& w) {
    if (w.soort=='"') {
        eis(w.s.size()==1 && w.s[0]>='x' && w.s[0]<='z',"onbekende as "+w.s);
        NP a; (w.s[0]=='x'?a.x:w.s[0]=='y'?a.y:a.z)=1;
        return a;
    }
    return eenheid(punt3(w));
}

// Dragers van een profiel (gesloten veelhoek in (u, v)) langs as k of rond de z-as.
void profieldragers(const std::vector<std::array<double,2>>& pr,std::vector<Drager>& uit,
                    int as,double begin,double lengte,NP basis,bool omw) {
    const std::size_t n=pr.size();
    double opp=0;
    for (std::size_t i=0;i<n;++i) { const auto& a=pr[i]; const auto& b=pr[(i+1)%n]; opp+=a[0]*b[1]-b[0]*a[1]; }
    const double zin=opp>0?1:-1; // tegen de klok in: materiaal links, buitennormaal rechts
    const int u=as==0?1:0,v=as==2?1:2;
    auto e=[](int k){ NP p; (k==0?p.x:k==1?p.y:p.z)=1; return p; };
    for (std::size_t i=0;i<n;++i) {
        const auto& a=pr[i]; const auto& b=pr[(i+1)%n];
        const double da=b[0]-a[0],db=b[1]-a[1];
        if (da==0 && db==0) continue;
        const double na=db*zin,nb=-da*zin; // buitennormaal in het profielvlak
        const std::string el="zijde"+std::to_string(i+1);
        if (!omw) {
            NP p=e(u)*a[0]+e(v)*a[1]+e(as)*begin;
            uit.push_back(vlakdrager(p,e(u)*na+e(v)*nb,el));
            continue;
        }
        // Omwenteling: (r, z) rond de z-as door basis.
        if (a[0]==0 && b[0]==0) continue; // op de as
        Drager d;
        d.element=el;
        d.z={0,0,1};
        if (db==0) { d=vlakdrager(basis+NP{0,0,a[1]},{0,0,nb},el); }
        else if (da==0) { d.soort=1; d.o=basis; d.r=a[0]; d.teken=na>0?1:-1; }
        else { d.soort=2; d.o=basis+NP{0,0,a[1]}; d.r=a[0]; d.k=da/db; d.teken=na>0?1:-1; }
        uit.push_back(d);
    }
    if (!omw) {
        uit.push_back(vlakdrager(e(as)*begin,e(as)*-1.,"begin"));
        uit.push_back(vlakdrager(e(as)*(begin+lengte),e(as),"eind"));
    }
}

std::vector<std::array<double,2>> profiel_van(const W& w) {
    eis(w.soort=='[',"profiel verwacht");
    std::vector<std::array<double,2>> p;
    for (auto& q:w.a) {
        eis(q.soort=='[' && q.a.size()==2,"profielpunt [a, b] verwacht");
        p.push_back({num(q.a[0]),num(q.a[1])});
    }
    return p;
}

// Dragers van een ingevulde vorm, geplaatst met b.
void vormdragers(const W& v,const Beweging& b,std::vector<Drager>& uit) {
    eis(v.soort=='[' && !v.a.empty() && v.a[0].soort=='"',"vorm verwacht");
    const std::string& s=v.a[0].s;
    const auto& a=v.a;
    std::vector<Drager> d;
    if (s=="draai" && a.size()==6) {
        const NP c=punt3(a[4]),sch=punt3(a[5]);
        const Beweging r=verschuiving(sch).na(rotatie(c,punt3(a[2]),num(a[3])));
        vormdragers(a[1],b.na(r),uit);
        return;
    }
    if (s=="box" && a.size()==3) {
        const NP h=punt3(a[1]),m=punt3(a[2]),g=h+m;
        d.push_back(vlakdrager(h,{-1,0,0},"links"));
        d.push_back(vlakdrager(g,{1,0,0},"rechts"));
        d.push_back(vlakdrager(h,{0,-1,0},"voor"));
        d.push_back(vlakdrager(g,{0,1,0},"achter"));
        d.push_back(vlakdrager(h,{0,0,-1},"onder"));
        d.push_back(vlakdrager(g,{0,0,1},"boven"));
    } else if ((s=="cyl" && a.size()==5) || (s=="kegel" && a.size()==6)) {
        const NP o=punt3(a[1]),u=as_van(a.back());
        const double r0=num(a[2]),r1=s=="cyl"?r0:num(a[3]),L=num(a[a.size()-2]);
        Drager m;
        m.soort=s=="cyl"?1:2; m.o=o; m.z=u; m.r=r0; m.k=(r1-r0)/L; m.element="wand";
        d.push_back(m);
        if (r0>0) d.push_back(vlakdrager(o,u*-1.,"onder"));
        if (r1>0) d.push_back(vlakdrager(o+u*L,u,"boven"));
    } else if (s=="bol" && a.size()==3) {
        Drager m; m.soort=3; m.o=punt3(a[1]); m.r=num(a[2]); m.element="oppervlak";
        d.push_back(m);
    } else if (s=="torus" && a.size()==6) {
        const NP c=punt3(a[1]);
        Drager m; m.soort=4; m.o=c; m.z={0,0,1}; m.k=num(a[2]); m.r=num(a[3]); m.element="wand";
        d.push_back(m);
        const double b0=num(a[4])*wkern::pi_d/180,b1=num(a[5])*wkern::pi_d/180;
        if (std::abs(num(a[5])-num(a[4]))<360) {
            d.push_back(vlakdrager(c,{wkern::wis::sin(b0),-wkern::wis::cos(b0),0},"begin"));
            d.push_back(vlakdrager(c,{-wkern::wis::sin(b1),wkern::wis::cos(b1),0},"eind"));
        }
    } else if (s=="omw" && a.size()==3) {
        profieldragers(profiel_van(a[1]),d,2,0,0,punt3(a[2]),true);
    } else if ((s=="prism_x" || s=="prism_y" || s=="prism_z") && a.size()==4) {
        profieldragers(profiel_van(a[1]),d,s.back()-'x',num(a[2]),num(a[3]),{},false);
    } else return; // onbekende vorm: geen dragers (vlakken krijgen een naam uit hun buren of "onbekend")
    for (auto& x:d) uit.push_back(beweeg(x,b));
}

// Alle dragers van een vorm-bewerking (basis, min, plus, snij), met patronen.
std::vector<Drager> bewerkingsdragers(const W& op,const std::string& naam,int stap) {
    std::vector<Drager> uit;
    const std::string& s=op.a[0].s;
    if (s!="basis" && s!="min" && s!="plus" && s!="snij") return uit;
    const W& v=op.a[1];
    const double teken=s=="min"?-1:1;
    auto voeg=[&](const W& vorm,const Beweging& b,const std::string& voor) {
        std::vector<Drager> d;
        vormdragers(vorm,b,d);
        for (auto& x:d) { x.teken*=teken; x.naam=voor+"/"+x.element; x.stap=stap; uit.push_back(x); }
    };
    if (v.soort=='[' && !v.a.empty() && v.a[0].s=="patroon") {
        std::vector<std::pair<NP,long>> rij;
        for (std::size_t j=2;j<v.a.size();++j) rij.push_back({punt3(v.a[j].a.at(0)),std::stol(v.a[j].a.at(1).s)});
        std::vector<long> i(rij.size(),0);
        int nr=0;
        for (;;) {
            NP d;
            for (std::size_t j=0;j<rij.size();++j) d=d+rij[j].first*double(i[j]);
            voeg(v.a[1],verschuiving(d),naam+"."+std::to_string(++nr));
            std::size_t j=rij.size();
            while (j-->0) { if (++i[j]<rij[j].second) break; i[j]=0; }
            if (j==std::size_t(-1)) break;
        }
        return uit;
    }
    voeg(v,{},naam);
    return uit;
}

// ---------------------------------------------------------------- namen
// Achtervoegsels: "#n" voor een gesplitst vlak, "~n" voor een herhaalde ribbe; "[...]" nest een bron.
std::size_t buiten_haken(const std::string& s,char c,bool laatste) {
    int diepte=0;
    std::size_t gevonden=std::string::npos;
    for (std::size_t i=0;i<s.size();++i) {
        if (s[i]=='[') ++diepte;
        else if (s[i]==']') --diepte;
        else if (diepte==0 && s[i]==c) { gevonden=i; if (!laatste) return i; }
    }
    return gevonden;
}
std::string zonder(const std::string& s,char c) {
    const auto i=buiten_haken(s,c,true);
    if (i==std::string::npos) return s;
    for (std::size_t j=i+1;j<s.size();++j) if (s[j]<'0' || s[j]>'9') return s;
    return i+1<s.size()?s.substr(0,i):s;
}
bool heeft(const std::string& s,char c) { return zonder(s,c)!=s; }
struct Ribnaam { std::string a,b,volledig; bool geldig=false; };
Ribnaam ontleed(const std::string& r) {
    Ribnaam n;
    n.volledig=r;
    const std::string kern=zonder(r,'~');
    const auto i=buiten_haken(kern,'|',false);
    if (i==std::string::npos) return n;
    n.a=kern.substr(0,i); n.b=kern.substr(i+1); n.geldig=true;
    return n;
}
// Past de vlaknaam van een verwijzing op een vlak? Exact, of de verwijzing zonder "#n" op elk deel.
bool vlak_past(const std::string& ref,const std::string& naam) {
    if (ref==naam) return true;
    if (!heeft(ref,'#')) return zonder(naam,'#')==ref;
    return false;
}

// ---------------------------------------------------------------- geschiedenis
struct Bron {
    int stap=-1;
    std::string naam,soort; // afschuin, afrond, schil, verdik, offset
    double maat=0;
    struct Rand { std::string naam,a,b; std::vector<NP> monsters; };
    std::vector<Rand> randen;     // randbewerking: de gekozen ribben in het lichaam ervoor
    std::vector<double> afstanden; // schil, verdik, offset: verschuivingen van de dragers
};
struct Geschiedenis {
    std::vector<Drager> dragers;
    std::vector<Bron> bronnen;
};

struct Benoeming {
    std::vector<std::string> vlakken,ribben;
    std::vector<Herkomst> herkomst;
    std::vector<int> drager;              // per vlak: index in de dragers, of -1
    std::vector<int> bron;                // per vlak: index in de bronnen (afgeleid), of -1
    std::vector<NP> binnen,normaal;       // per vlak: binnenpunt en gemiddelde buitennormaal
    std::vector<std::array<int,2>> buren; // per ribbe
};

double tot_polylijn(NP p,const std::vector<NP>& q) {
    if (q.size()==1) return norm(p-q[0]);
    double d=1e300;
    for (std::size_t i=1;i<q.size();++i) {
        const NP a=q[i-1],ab=q[i]-a;
        const double l=dot(ab,ab);
        const double s=l>0?std::clamp(dot(p-a,ab)/l,0.,1.):0;
        d=std::min(d,norm(a+ab*s-p));
    }
    return d;
}

// Lexicografische volgorde van punten op een rooster (deterministisch, ongevoelig voor ruis onder q).
bool voor(NP a,NP b,double q) {
    const double x[3]={a.x,a.y,a.z},y[3]={b.x,b.y,b.z};
    for (int i=0;i<3;++i) {
        const double s=std::nearbyint(x[i]/q),t=std::nearbyint(y[i]/q);
        if (s!=t) return s<t;
    }
    return false;
}

Benoeming benoem(const N::Lichaam& g,const Weergave& w,const Geschiedenis& h) {
    Benoeming b;
    const std::size_t nv=g.velden.size(),nr=g.ribben.size();
    // Schaal en tolerantie.
    NP lo{1e300,1e300,1e300},hi{-1e300,-1e300,-1e300};
    for (auto& p:g.punten) { lo={std::min(lo.x,p.x),std::min(lo.y,p.y),std::min(lo.z,p.z)};
                             hi={std::max(hi.x,p.x),std::max(hi.y,p.y),std::max(hi.z,p.z)}; }
    const double schaal=nv?std::max(1.,norm(hi-lo)):1.;
    const double tol=1e-7*schaal+1e-6;
    // Ribben: buren en monsters.
    b.buren.assign(nr,{-1,-1});
    for (std::size_t f=0;f<nv;++f) for (auto& lus:g.velden[f].lussen) for (int e:lus) {
        auto& x=b.buren[std::abs(e)-1];
        (e>0?x[0]:x[1])=int(f);
    }
    std::vector<std::vector<NP>> rm(nr);
    for (std::size_t i=0;i<nr;++i) for (double t:{0.,.25,.5,.75,1.}) rm[i].push_back(g.ribben[i].kromme(t));
    // Vlakken: monsters, binnenpunt, normaal; driehoeken voor de zin.
    b.binnen.resize(nv); b.normaal.resize(nv);
    std::vector<std::vector<NP>> monsters(nv);
    std::vector<NP> midden(nv);
    std::vector<std::vector<int>> buren(nv);
    for (std::size_t f=0;f<nv;++f) {
        b.binnen[f]=np(w.vlakken[f].binnen);
        monsters[f].push_back(b.binnen[f]);
        NP som;
        int n=0;
        for (auto& lus:g.velden[f].lussen) for (int e:lus) {
            for (auto& p:rm[std::abs(e)-1]) { monsters[f].push_back(p); som=som+p; ++n; }
            const auto& x=b.buren[std::abs(e)-1];
            const int ander=x[0]==int(f)?x[1]:x[0];
            if (ander>=0 && ander!=int(f)) buren[f].push_back(ander);
        }
        midden[f]=n?som/double(n):b.binnen[f];
        std::stable_sort(buren[f].begin(),buren[f].end());
        buren[f].erase(std::unique(buren[f].begin(),buren[f].end()),buren[f].end());
    }
    auto driehoek=[&](std::uint32_t t,int j){ const auto i=w.driehoeken[3*t+j];
        return NP{w.punten[3*i],w.punten[3*i+1],w.punten[3*i+2]}; };
    std::vector<std::vector<std::pair<NP,NP>>> drie(nv); // (midden, normaal * oppervlak)
    for (std::size_t f=0;f<nv;++f) {
        const auto& v=w.vlakken[f];
        NP som;
        for (std::uint32_t t=v.eerste;t<v.eerste+v.aantal;++t) {
            const NP a=driehoek(t,0),c=driehoek(t,1),d=driehoek(t,2);
            const NP n=kruis(c-a,d-a)*.5;
            drie[f].push_back({(a+c+d)/3.,n});
            som=som+n;
        }
        b.normaal[f]=eenheid(som);
        if (monsters[f].size()==1) // geen randen (volle bol of torus): netpunten
            for (std::uint32_t t=v.eerste;t<v.eerste+v.aantal && monsters[f].size()<12;++t) monsters[f].push_back(driehoek(t,0));
    }
    const double tol_net=std::max(tol,1e-6*schaal); // netpunten zijn float
    // 1. Dragers.
    b.drager.assign(nv,-1);
    b.bron.assign(nv,-1);
    std::vector<std::string> basis(nv);
    std::vector<int> soort(nv,0); // 0 nog niet, 1 drager, 2 rand, 3 hoek, 4 afgeleid
    auto op_drager=[&](std::size_t f,const Drager& d,bool zin) {
        const double t=monsters[f].size()>1 && g.velden[f].lussen.empty()?tol_net:tol;
        for (auto& p:monsters[f]) if (!(std::abs(afstand(d,p))<=t)) return false;
        double s=0;
        for (auto& [m,n]:drie[f]) s+=dot(n,gradient(d,m));
        return zin?s>0:s<0;
    };
    for (std::size_t f=0;f<nv;++f) {
        int beste=-1;
        for (std::size_t i=0;i<h.dragers.size();++i) {
            if (!op_drager(f,h.dragers[i],true)) continue;
            if (beste<0 || h.dragers[i].stap<h.dragers[beste].stap) beste=int(i);
        }
        if (beste>=0) { b.drager[f]=beste; basis[f]=h.dragers[beste].naam; soort[f]=1; }
    }
    // 2. Afgeleide vlakken, in rondes op de stand van de vorige ronde (onafhankelijk van de volgorde).
    std::vector<std::string> bronnaam(nv); // rand-, hoek- of drager-naam binnen de haken
    for (bool verder=true;verder;) {
        verder=false;
        const auto vorige_basis=basis;
        const auto vorige_soort=soort;
        const auto vorige_bron=b.bron;
        const auto vorige_bronnaam=bronnaam;
        for (std::size_t f=0;f<nv;++f) {
            if (vorige_soort[f]) continue;
            std::set<std::string> nb;
            for (int x:buren[f]) if (vorige_soort[x]) nb.insert(zonder(vorige_basis[x],'#'));
            // a. Vlak van een randbewerking: beide vlakken van de gekozen ribbe zijn buren.
            int bi=-1; const Bron::Rand* br=nullptr; double bd=1e300;
            for (std::size_t j=0;j<h.bronnen.size();++j) {
                const auto& bron=h.bronnen[j];
                for (auto& r:bron.randen) {
                    if (!nb.count(zonder(r.a,'#')) || !nb.count(zonder(r.b,'#'))) continue;
                    const double d=tot_polylijn(b.binnen[f],r.monsters);
                    if (!br || d<bd) { bi=int(j); br=&r; bd=d; }
                }
            }
            if (br) {
                b.bron[f]=bi; soort[f]=2; bronnaam[f]=br->naam;
                basis[f]=h.bronnen[bi].naam+"["+br->naam+"]";
                verder=true;
                continue;
            }
            // b. Hoek: twee of meer buren uit dezelfde rand- of schilbewerking.
            std::map<int,std::set<std::string>> per;
            std::map<int,int> tel;
            for (int x:buren[f]) if ((vorige_soort[x]==2 || vorige_soort[x]==4) && vorige_bron[x]>=0) {
                ++tel[vorige_bron[x]];
                const auto& n=vorige_bronnaam[x];
                const auto r=ontleed(n);
                if (vorige_soort[x]==2 && r.geldig) { per[vorige_bron[x]].insert(zonder(r.a,'#')); per[vorige_bron[x]].insert(zonder(r.b,'#')); }
                else per[vorige_bron[x]].insert(zonder(n,'#'));
            }
            int hoek=-1;
            for (auto& [j,n]:tel) if (n>=2 && (hoek<0 || j>hoek)) hoek=j;
            if (hoek>=0) {
                std::string s;
                for (auto& x:per[hoek]) s+=(s.empty()?"":"&")+x;
                b.bron[f]=hoek; soort[f]=3; bronnaam[f]=s;
                basis[f]=h.bronnen[hoek].naam+"["+s+"]";
                verder=true;
                continue;
            }
            // c. Verschoven drager van een schil-, verdik- of offsetbewerking.
            for (std::size_t j=h.bronnen.size();j-->0 && !soort[f];) {
                const auto& bron=h.bronnen[j];
                for (double s:bron.afstanden) {
                    for (std::size_t i=0;i<h.dragers.size() && !soort[f];++i) {
                        if (h.dragers[i].stap>=bron.stap) continue;
                        const Drager d=verschoven(h.dragers[i],s);
                        if (op_drager(f,d,true) || op_drager(f,d,false)) {
                            b.bron[f]=int(j); soort[f]=4; bronnaam[f]=h.dragers[i].naam;
                            basis[f]=bron.naam+"["+h.dragers[i].naam+"]";
                            verder=true;
                        }
                    }
                }
            }
        }
    }
    // 3. Achtervoegsels voor gesplitste vlakken.
    for (std::size_t f=0;f<nv;++f) if (!soort[f]) basis[f]="onbekend";
    std::map<std::string,std::vector<int>> groep;
    for (std::size_t f=0;f<nv;++f) groep[basis[f]].push_back(int(f));
    b.vlakken.resize(nv);
    const double q=std::max(tol*10,1e-6*schaal);
    for (auto& [naam,rij]:groep) {
        std::stable_sort(rij.begin(),rij.end(),[&](int x,int y){ return voor(midden[x],midden[y],q); });
        for (std::size_t i=0;i<rij.size();++i)
            b.vlakken[rij[i]]=rij.size()==1 && naam!="onbekend"?naam:naam+"#"+std::to_string(i+1);
    }
    // 4. Ribben naar hun twee vlakken.
    std::map<std::string,std::vector<int>> rgroep;
    for (std::size_t i=0;i<nr;++i) {
        const auto& x=b.buren[i];
        std::string a=x[0]>=0?b.vlakken[x[0]]:"",c=x[1]>=0?b.vlakken[x[1]]:"";
        if (c<a) std::swap(a,c);
        rgroep[a+"|"+c].push_back(int(i));
    }
    b.ribben.resize(nr);
    for (auto& [naam,rij]:rgroep) {
        std::stable_sort(rij.begin(),rij.end(),[&](int x,int y){ return voor(rm[x][2],rm[y][2],q); });
        for (std::size_t i=0;i<rij.size();++i)
            b.ribben[rij[i]]=rij.size()==1?naam:naam+"~"+std::to_string(i+1);
    }
    // 5. Herkomst.
    b.herkomst.resize(nv);
    for (std::size_t f=0;f<nv;++f) {
        auto& x=b.herkomst[f];
        x.vlak=b.vlakken[f];
        if (soort[f]==1) {
            const auto& d=h.dragers[b.drager[f]];
            const auto i=d.naam.find('/');
            x.bewerking=d.naam.substr(0,std::min(i,d.naam.find('.')));
            x.element=d.element;
            x.soort=d.bron>=0?"verplaatst":"vorm";
            if (d.bron>=0) x.bewerking=d.naam.substr(0,i);
        } else if (soort[f]) {
            const auto& br=h.bronnen[b.bron[f]];
            x.bewerking=br.naam;
            x.element="["+bronnaam[f]+"]";
            x.soort=soort[f]==2?"rand":soort[f]==3?"hoek":"afgeleid";
        } else x.soort="onbekend";
    }
    return b;
}

// ---------------------------------------------------------------- bouwen
double ms_sinds(std::chrono::steady_clock::time_point t0) {
    return std::chrono::duration<double,std::milli>(std::chrono::steady_clock::now()-t0).count();
}
std::shared_ptr<Toestand> bouw_recept(const std::string& ops) {
    const std::string bank="[{\"naam\":\"lichaam\",\"ops\":["+ops+"]}]";
    wkern::BewRecept extra;
    wkern::VeegRecept veegop;
    auto maak=wkern::zoek_recept(bank,"lichaam",&extra,&veegop);
    eis(bool(maak),"recept onleesbaar");
    auto t=std::make_shared<Toestand>();
    if (veegop) {
        auto v=wkern::veeg::bouw(*veegop,true);
        const double x=wkern::bew::afgerond(v.model.inhoud);
        eis(x>0 && std::isfinite(x),"lege grens na veeg");
        t->model=std::make_shared<const wkern::bew::Model>(std::move(v.model));
        return t;
    }
    if (extra) if (auto m=wkern::bew::bouw_bewerking(extra())) {
        const double v=wkern::bew::afgerond(m->inhoud),a=wkern::bew::afgerond(m->opp);
        eis(v>0 && a>0 && std::isfinite(v) && std::isfinite(a),"lege grens na bewerking");
        t->model=std::make_shared<const wkern::bew::Model>(std::move(*m));
        return t;
    }
    auto b=wkern::bouw_voor_export(maak());
    eis(b.genegeerd.empty(),b.genegeerd.empty()?"":"keuze overgeslagen: "+b.genegeerd.front().reden);
    t->brep=std::make_shared<const wkern::BRep>(std::move(b));
    return t;
}


// ---------------------------------------------------------------- exacte keuzepunten
// De kern toetst een vlakkeuze exact (rationaal): het punt moet precies op het vlak liggen. Op een vlak
// loodrecht op een as krijgt die coördinaat haar waarde op het rooster van 1e-6 mm; op een cilinder langs
// een as komt het punt op een richting (a, b) / 5^j met a + bi = (3 + 4i)^j, zodat middelpunt + straal *
// richting een eindige decimale breuk is. Anders: het binnenpunt zelf.
double rooster(double x,double q) { return std::nearbyint(x/q)*q; }
double um(double x) { return std::nearbyint(x*1000)/1000; }
std::string decimaal(long long teller,int macht) { // teller * 10^-macht
    const bool min=teller<0;
    std::string t=std::to_string(min?-teller:teller);
    if (macht>0) {
        if (int(t.size())<=macht) t.insert(0,std::size_t(macht+1-int(t.size())),'0');
        t.insert(t.size()-std::size_t(macht),".");
        while (t.back()=='0') t.pop_back();
        if (t.back()=='.') t.pop_back();
    }
    return (min && t!="0"?"-":"")+t;
}
// Punt op het nm-rooster, decimaal exact geschreven (de kern leest randen exact; ruis van de omzetting valt weg).
W nm_punt(NP p) {
    W w=w_lijst();
    for (double x:{p.x,p.y,p.z}) { W g; g.soort='#'; g.s=decimaal(std::llround(x*1e6),6); w.a.push_back(g); }
    return w;
}
W exact_punt(const N::Veld& v,NP binnen,NP normaal) {
    double c[3]={binnen.x,binnen.y,binnen.z};
    auto uit=[&](std::array<std::string,3> t){ W w=w_lijst(); for (auto& x:t) { W g; g.soort='#'; g.s=x; w.a.push_back(g); } return w; };
    const double n[3]={normaal.x,normaal.y,normaal.z};
    for (int k=0;k<3;++k) if (std::abs(std::abs(n[k])-1)<1e-9 && (!v.analytisch || v.analytisch->soort==0)) {
        std::array<std::string,3> t;
        for (int j=0;j<3;++j) t[j]=getal(j==k?rooster(c[j],1e-6):um(c[j]));
        return uit(t);
    }
    if (v.analytisch && v.analytisch->soort==1) {
        const auto& a=*v.analytisch;
        const double z[3]={a.z.x,a.z.y,a.z.z},o[3]={a.o.x,a.o.y,a.o.z};
        for (int k=0;k<3;++k) {
            if (std::abs(std::abs(z[k])-1)>=1e-12) continue;
            const int u=(k+1)%3,w=(k+2)%3;
            const double cu=o[u]*1000,cw=o[w]*1000,rr=a.r*1000;
            if (std::abs(cu-std::nearbyint(cu))>1e-6 || std::abs(cw-std::nearbyint(cw))>1e-6 ||
                std::abs(rr-std::nearbyint(rr))>1e-6) break;
            const long long Cu=std::llround(cu),Cw=std::llround(cw),R=std::llround(rr);
            const double du=c[u]-o[u],dw=c[w]-o[w],l=std::sqrt(du*du+dw*dw);
            if (!(l>0) || std::abs(Cu)>100000000 || std::abs(Cw)>100000000 || R>100000000) break;
            long long beste_a=1,beste_b=0,beste_m=1;
            int beste_j=0;
            double bd=-2;
            long long pa=1,pb=0,m=1;
            for (int j=0;j<=8;++j) {
                for (int s=0;s<8;++s) {
                    long long x=s&4?pb:pa,y=s&4?pa:pb;
                    if (s&1) x=-x;
                    if (s&2) y=-y;
                    const double d=(du*double(x)+dw*double(y))/(l*double(m));
                    if (d>bd+1e-12) { bd=d; beste_a=x; beste_b=y; beste_m=m; beste_j=j; }
                }
                const long long na=pa*3-pb*4,nb=pa*4+pb*3;
                pa=na; pb=nb; m*=5;
            }
            // (C * m + R * a) / (1000 * m) = (C * m + R * a) * 2^j / 10^(3 + j)
            const long long f=1LL<<beste_j;
            std::array<std::string,3> t;
            t[k]=getal(um(c[k]));
            t[u]=decimaal((Cu*beste_m+R*beste_a)*f,3+beste_j);
            t[w]=decimaal((Cw*beste_m+R*beste_b)*f,3+beste_j);
            return uit(t);
        }
    }
    return w_punt(binnen);
}

// ---------------------------------------------------------------- bewerkingen: soorten en parameters
bool vormop(const std::string& s) { return s=="basis" || s=="min" || s=="plus" || s=="snij"; }
bool randop(const std::string& s) { return s=="afschuin" || s=="afrond"; }
bool vlakop(const std::string& s) {
    return s=="lossing" || s=="schil" || s=="verdik" || s=="verwijder" || s=="verplaats" || s=="verschuif";
}
bool directop(const std::string& s) { return s=="verwijder" || s=="verplaats" || s=="verschuif" || s=="lossing"; }

// De bewerking zelf (zonder ["als", voorwaarde, ...]).
const W& kernop(const W& op) { return op.soort=='[' && op.a.size()==3 && op.a[0].s=="als"?op.a[2]:op; }
W& kernop(W& op) { return op.soort=='[' && op.a.size()==3 && op.a[0].s=="als"?op.a[2]:op; }

struct ParamPad { std::string naam; std::vector<int> pad; bool hoofd=true; std::string soort; };
void vormparams(const W& v,std::vector<int> voor,std::vector<ParamPad>& uit) {
    if (v.soort!='[' || v.a.empty()) return;
    const std::string& s=v.a[0].s;
    auto p=[&](const char* n,std::vector<int> rest,bool hoofd=true,const char* soort="getal") {
        auto q=voor; q.insert(q.end(),rest.begin(),rest.end());
        uit.push_back({n,q,hoofd,soort});
    };
    if (s=="draai") {
        p("draaias",{2},true,"punt"); p("graden",{3}); p("draaicentrum",{4},true,"punt"); p("verschuiving",{5},true,"punt");
        auto q=voor; q.push_back(1);
        vormparams(v.a[1],q,uit);
    } else if (s=="patroon") {
        auto q=voor; q.push_back(1);
        vormparams(v.a[1],q,uit);
        for (std::size_t j=2;j<v.a.size();++j) {
            const std::string n=std::to_string(j-1);
            uit.push_back({"stap"+n,[&]{ auto r=voor; r.insert(r.end(),{int(j),0}); return r; }(),true,"punt"});
            uit.push_back({"aantal"+n,[&]{ auto r=voor; r.insert(r.end(),{int(j),1}); return r; }(),true,"getal"});
        }
    } else if (s=="box") {
        p("hoek",{1},true,"punt"); p("maten",{2},true,"punt");
        p("lengte",{2,0},false); p("breedte",{2,1},false); p("hoogte",{2,2},false);
    } else if (s=="cyl") {
        p("basis",{1},true,"punt"); p("straal",{2}); p("hoogte",{3}); p("as",{4},true,"tekst");
    } else if (s=="kegel") {
        p("basis",{1},true,"punt"); p("straal_onder",{2}); p("straal_boven",{3}); p("hoogte",{4}); p("as",{5},true,"tekst");
    } else if (s=="bol") {
        p("centrum",{1},true,"punt"); p("straal",{2});
    } else if (s=="torus") {
        p("centrum",{1},true,"punt"); p("grote_straal",{2}); p("buisstraal",{3}); p("begin",{4}); p("eind",{5});
    } else if (s=="omw") {
        p("profiel",{1},true,"lijst"); p("basis",{2},true,"punt");
    } else if (s=="prism_x" || s=="prism_y" || s=="prism_z") {
        p("profiel",{1},true,"lijst"); p("begin",{2}); p("lengte",{3});
    }
}
std::vector<ParamPad> params_van(const W& op0) {
    const W& op=kernop(op0);
    std::vector<ParamPad> uit;
    if (op.soort!='[' || op.a.empty()) return uit;
    const std::string& s=op.a[0].s;
    const int voor=&op==&op0?0:2; // pad binnen ["als", c, op]
    auto pad=[&](std::vector<int> r){ if (voor) r.insert(r.begin(),voor); return r; };
    auto p=[&](const char* n,std::vector<int> r,const char* soort="getal") { uit.push_back({n,pad(r),true,soort}); };
    if (vormop(s) && op.a.size()>1) vormparams(op.a[1],pad({1}),uit);
    else if (s=="afschuin") { p("randen",{1},"keuze"); if (op.a.size()>2 && op.a[2].soort!='{') p("afstand",{2}); }
    else if (s=="afrond") { p("randen",{1},"keuze"); if (op.a.size()>2 && op.a[2].soort!='{') p("straal",{2}); }
    else if (s=="lossing") { p("vlakken",{1},"keuze"); p("richting",{2},"punt"); p("neutraal",{3},"punt"); p("hoek",{4}); }
    else if (s=="schil" || s=="verdik") { p("vlakken",{1},"keuze"); p("dikte",{2}); }
    else if (s=="offset") p("afstand",{1});
    else if (s=="verwijder") p("vlakken",{1},"keuze");
    else if (s=="verplaats") { p("vlakken",{1},"keuze"); p("verschuiving",{2},"punt"); }
    else if (s=="verschuif") { p("vlakken",{1},"keuze"); p("afstand",{2}); }
    if (voor) uit.insert(uit.begin(),{"voorwaarde",{1},true,"getal"});
    return uit;
}
W* knoop(W& w,const std::vector<int>& pad) {
    W* x=&w;
    for (int i:pad) { if (x->soort!='[' || i<0 || std::size_t(i)>=x->a.size()) return nullptr; x=&x->a[i]; }
    return x;
}
const W* knoop(const W& w,const std::vector<int>& pad) { return knoop(const_cast<W&>(w),pad); }
// Pad van een parameter op naam, met onderdeel: "basis.z", "maten.2", "profiel.3", "profiel.3.1".
std::vector<int> zoek_pad(const W& op,const std::string& naam) {
    for (auto& p:params_van(op)) if (p.naam==naam) return p.pad;
    const auto i=naam.find('.');
    if (i!=std::string::npos) {
        auto pad=zoek_pad(op,naam.substr(0,i));
        std::string rest=naam.substr(i+1);
        while (!rest.empty()) {
            const auto j=rest.find('.');
            const std::string deel=rest.substr(0,j);
            int k=-1;
            if (deel=="x") k=0; else if (deel=="y") k=1; else if (deel=="z") k=2;
            else { k=0; for (char c:deel) { eis(c>='0' && c<='9',"onbekende parameter "+naam); k=k*10+(c-'0'); } }
            pad.push_back(k);
            rest=j==std::string::npos?"":rest.substr(j+1);
        }
        eis(knoop(op,pad)!=nullptr,"onbekende parameter "+naam);
        return pad;
    }
    throw Fout("onbekende parameter "+naam);
}

std::string basisnaam(const W& op0) {
    const W& op=kernop(op0);
    eis(op.soort=='[' && !op.a.empty() && op.a[0].soort=='"',"bewerking verwacht: [soort, ...]");
    const std::string& s=op.a[0].s;
    if (vormop(s) && op.a.size()>1) {
        const W* v=&op.a[1];
        while (v->soort=='[' && v->a.size()>1 && (v->a[0].s=="draai" || v->a[0].s=="patroon")) v=&v->a[1];
        const std::string f=v->soort=='[' && !v->a.empty()?v->a[0].s:"";
        if (f=="box") return s=="min"?"uitsparing":"blok";
        if (f=="cyl") return s=="min"?"gat":"cilinder";
        if (f=="kegel") return "kegel";
        if (f=="bol") return "bol";
        if (f=="torus") return "torus";
        if (f=="omw") return "omwenteling";
        if (f.rfind("prism",0)==0) return "prisma";
        return "vorm";
    }
    if (s=="afschuin") return "afschuining";
    if (s=="afrond") return "afronding";
    if (s=="verdik") return "verdikking";
    if (directop(s)) return "direct";
    return s;
}
std::string vormnaam(const W& op0) {
    const W& op=kernop(op0);
    if (op.a.size()<2 || !vormop(op.a[0].s)) return {};
    const W* v=&op.a[1];
    while (v->soort=='[' && v->a.size()>1 && (v->a[0].s=="draai" || v->a[0].s=="patroon")) v=&v->a[1];
    return v->soort=='[' && !v->a.empty()?v->a[0].s:"";
}

// Bevat een verwijzing een vlak van deze bewerking?
bool noemt(const std::string& ref,const std::string& op) {
    for (std::size_t i=0;i+op.size()<=ref.size();++i) {
        if (ref.compare(i,op.size(),op)!=0) continue;
        const bool begin=i==0 || ref[i-1]=='[' || ref[i-1]=='|' || ref[i-1]=='&';
        const char na=i+op.size()<ref.size()?ref[i+op.size()]:'\0';
        if (begin && (na=='/' || na=='.' || na=='[')) return true;
    }
    return false;
}

} // namespace


// ---------------------------------------------------------------- toestand van het model
namespace {
struct StapData { std::string naam; W op; std::vector<std::string> verwijzingen; };
struct Uitslag {
    std::string naam,soort;
    std::string sleutel;  // namen en opgeloste bewerkingen tot en met deze stap
    std::string recept;   // opgeloste bewerkingen tot en met deze stap (zonder namen)
    W op;                 // opgeloste bewerking
    std::shared_ptr<const Geschiedenis> hist; // tot en met deze stap
    std::shared_ptr<const Toestand> toestand;
    std::shared_ptr<const Benoeming> namen;
    std::uint64_t gebruikt=0;
};
// Gedeeld door kopieën van een model. Een uitslag hangt alleen van haar sleutel af; het slot maakt rekenen met
// twee kopieën tegelijk (in twee draden) veilig, de uitkomst is dezelfde als na elkaar.
struct Cache {
    std::map<std::string,std::shared_ptr<Uitslag>> m;
    std::uint64_t ronde=0;
    std::recursive_mutex slot;
};

// Joker: * staat voor een willekeurige reeks tekens.
bool joker(const char* p,const char* t) {
    if (*p=='\0') return *t=='\0';
    if (*p=='*') {
        for (;;) { if (joker(p+1,t)) return true; if (*t=='\0') return false; ++t; }
    }
    return *p==*t && joker(p+1,t+1);
}
bool heeft_joker(const std::string& r) { return r.find('*')!=std::string::npos; }
std::vector<int> vind_vlakken(const Benoeming& nm,const std::string& ref) {
    std::vector<int> uit;
    if (heeft_joker(ref)) {
        for (std::size_t i=0;i<nm.vlakken.size();++i)
            if (joker(ref.c_str(),zonder(nm.vlakken[i],'#').c_str()) || joker(ref.c_str(),nm.vlakken[i].c_str())) uit.push_back(int(i));
        return uit;
    }
    for (std::size_t i=0;i<nm.vlakken.size();++i) if (nm.vlakken[i]==ref) uit.push_back(int(i));
    if (!uit.empty()) return uit;
    for (std::size_t i=0;i<nm.vlakken.size();++i) if (vlak_past(ref,nm.vlakken[i])) uit.push_back(int(i));
    if (!uit.empty() || !heeft(ref,'#')) return uit;
    for (std::size_t i=0;i<nm.vlakken.size();++i) if (nm.vlakken[i]==zonder(ref,'#')) uit.push_back(int(i));
    return uit;
}
bool vlak_past2(const std::string& ref,const std::string& naam) {
    return vlak_past(ref,naam) || (heeft(ref,'#') && zonder(ref,'#')==naam);
}
bool ribbe_past(const std::string& ref,const std::string& naam) {
    if (ref==naam) return true;
    const auto r=ontleed(ref),e=ontleed(naam);
    if (!r.geldig || !e.geldig) return false;
    return (vlak_past2(r.a,e.a) && vlak_past2(r.b,e.b)) || (vlak_past2(r.a,e.b) && vlak_past2(r.b,e.a));
}
std::vector<int> vind_ribben(const Benoeming& nm,const std::string& ref) {
    std::vector<int> uit;
    if (heeft_joker(ref)) {
        const auto r=ontleed(ref);
        if (!r.geldig) return uit;
        for (std::size_t i=0;i<nm.ribben.size();++i) {
            const auto e=ontleed(nm.ribben[i]);
            if (!e.geldig) continue;
            const std::string a=zonder(e.a,'#'),b=zonder(e.b,'#');
            if (a==b) continue; // naad binnen één vlak
            if ((joker(r.a.c_str(),a.c_str()) && joker(r.b.c_str(),b.c_str())) ||
                (joker(r.a.c_str(),b.c_str()) && joker(r.b.c_str(),a.c_str()))) uit.push_back(int(i));
        }
        return uit;
    }
    for (std::size_t i=0;i<nm.ribben.size();++i) if (nm.ribben[i]==ref) uit.push_back(int(i));
    if (!uit.empty()) return uit;
    for (std::size_t i=0;i<nm.ribben.size();++i) if (ribbe_past(ref,nm.ribben[i])) uit.push_back(int(i));
    if (heeft(ref,'~') && uit.size()>1) {
        std::vector<int> zelfde;
        const std::string n=ref.substr(buiten_haken(ref,'~',true));
        for (int i:uit) if (nm.ribben[i].size()>=n.size() && nm.ribben[i].compare(nm.ribben[i].size()-n.size(),n.size(),n)==0)
            zelfde.push_back(i);
        if (!zelfde.empty()) return zelfde;
    }
    return uit;
}
std::array<NP,2> doos(const N::Kromme& k) {
    NP lo=k.p.front(),hi=lo;
    for (auto q:bemonster(k,1e-4)) {
        lo={std::min(lo.x,q.x),std::min(lo.y,q.y),std::min(lo.z,q.z)};
        hi={std::max(hi.x,q.x),std::max(hi.y,q.y),std::max(hi.z,q.z)};
    }
    return {lo,hi};
}
} // namespace

struct Model::Binnen {
    std::string naam="model";
    std::vector<std::pair<std::string,std::string>> parameters;
    std::vector<StapData> stappen;
    std::vector<std::pair<std::string,W>> rest;
    std::map<std::string,std::pair<double,double>> bereik; // openbare parameters: min, max
    std::shared_ptr<Cache> cache=std::make_shared<Cache>();
    // Berekend (gedeeld bij kopiëren; leeg na een wijziging).
    mutable std::shared_ptr<const std::vector<std::shared_ptr<Uitslag>>> uit;
    mutable Meting meting;
    std::string melding;

    std::map<std::string,double> waarden() const {
        std::map<std::string,double> m;
        for (auto& [k,v]:parameters) m[k]=std::stod(v);
        return m;
    }
    static W ingevuld(const W& op,const std::map<std::string,double>& w) {
        W x=op;
        prm::Rekenaar r{w};
        prm::vul(x,r);
        return x;
    }
    void zeker_gebouwd(Uitslag& u) const {
        std::lock_guard<std::recursive_mutex> slot(cache->slot);
        if (u.toestand) return;
        const auto t0=std::chrono::steady_clock::now();
        try { u.toestand=bouw_recept(u.recept); }
        catch (const std::exception& e) { throw Fout(u.naam+": "+e.what()); }
        meting.ms_bouw+=ms_sinds(t0);
        ++meting.gebouwd;
    }
    void zeker_benoemd(Uitslag& u) const {
        std::lock_guard<std::recursive_mutex> slot(cache->slot);
        zeker_gebouwd(u);
        if (u.namen) return;
        try {
            auto t0=std::chrono::steady_clock::now();
            const auto& schil=schil_van(*u.toestand);
            meting.ms_schil+=ms_sinds(t0);
            // Het net van de viewport (koorde 0,5 mm); faalt het netten, dan een andere koorde.
            t0=std::chrono::steady_clock::now();
            Lichaam l(u.toestand);
            std::string reden;
            for (double k:{.5,.35,.8,.25,1.5}) {
                try { l.weergave(k); reden.clear(); break; }
                catch (const std::exception& e) { if (reden.empty()) reden=e.what(); }
            }
            if (!reden.empty()) throw Fout(reden);
            meting.ms_net+=ms_sinds(t0);
            t0=std::chrono::steady_clock::now();
            u.namen=std::make_shared<const Benoeming>(benoem(schil,*u.toestand->weergave,*u.hist));
            meting.ms_namen+=ms_sinds(t0);
        } catch (const std::exception& e) { throw Fout(u.naam+": "+e.what()); }
        ++meting.benoemd;
    }
    const std::vector<std::shared_ptr<Uitslag>>& bereken() const;
    const Uitslag& laatste() const {
        const auto& r=bereken();
        for (std::size_t i=r.size();i-->0;) if (r[i]) return *r[i];
        throw Fout("leeg model");
    }
    int stap(const std::string& n) const {
        for (std::size_t i=0;i<stappen.size();++i) if (stappen[i].naam==n) return int(i);
        return -1;
    }
    int vereist(const std::string& n) const {
        const int k=stap(n);
        eis(k>=0,"onbekende bewerking "+n);
        return k;
    }
    std::string unieke_naam(const std::string& basis) const {
        for (int i=1;;++i) { const std::string n=basis+std::to_string(i); if (stap(n)<0) return n; }
    }
    // Variabele die een uitdrukking alleen noemt ("=H"), anders "".
    std::string kale_variabele(const W& x) const {
        if (!is_uitdrukking(x)) return {};
        const std::string n=trim(x.s.substr(1));
        for (auto& [k,v]:parameters) if (k==n) return k;
        return {};
    }
    void zet_var(const std::string& n,double x) {
        if (auto it=bereik.find(n);it!=bereik.end())
            eis(x>=it->second.first && x<=it->second.second,
                n+" = "+getal(x)+" buiten het bereik ["+getal(it->second.first)+", "+getal(it->second.second)+"]");
        for (auto& [k,v]:parameters) if (k==n) { v=getal(x); return; }
        parameters.push_back({n,getal(x)});
    }
    double ingevulde_waarde(int k,const std::vector<int>& pad) const {
        const W op=ingevuld(stappen[k].op,waarden());
        const W* x=knoop(op,pad);
        eis(x!=nullptr,"onbekende parameter");
        return num(*x);
    }
    std::string paramnaam(int k,const std::vector<int>& pad) const;
    // Verander een getal in de boom met d: een getal direct, een variabele ("=H") via de variabele, een
    // uitdrukking in één variabele via die variabele (lineair), anders wordt de uitdrukking een getal.
    void verhoog(int k,const std::vector<int>& pad,double d);
    void zet_getal(int k,const std::vector<int>& pad,double x) {
        W* n=knoop(stappen[k].op,pad);
        eis(n!=nullptr,"onbekende parameter");
        const std::string v=kale_variabele(*n);
        if (!v.empty()) zet_var(v,x);
        else *n=w_getal(x);
    }
    std::vector<std::pair<std::vector<int>,double>> vormdelta(int k,const Drager& d,double dt) const;
    void duw_vorm(int k,const Drager& d,double dt);
    void verwijder_stap(int k,std::string& melding);
    std::string voeg_direct(const std::string& soort,const std::string& vlak,const W& extra);
};

const std::vector<std::shared_ptr<Uitslag>>& Model::Binnen::bereken() const {
    if (uit) return *uit;
    std::lock_guard<std::recursive_mutex> slot(cache->slot);
    if (uit) return *uit;
    const auto t0=std::chrono::steady_clock::now();
    meting=Meting{};
    const auto w=waarden();
    auto& c=*cache;
    ++c.ronde;
    auto rij=std::make_shared<std::vector<std::shared_ptr<Uitslag>>>();
    std::shared_ptr<Uitslag> vorige;
    std::string sleutel,recept;
    for (std::size_t k=0;k<stappen.size();++k) {
        const auto& sd=stappen[k];
        W op;
        try { op=ingevuld(sd.op,w); }
        catch (const std::exception& e) { throw Fout(sd.naam+": "+e.what()); }
        if (op.soort=='[' && op.a.size()==3 && op.a[0].s=="als") {
            if (op.a[1].soort!='#' || num(op.a[1])==0) { rij->push_back(nullptr); continue; }
            W x=op.a[2];
            op=std::move(x);
        }
        eis(op.soort=='[' && !op.a.empty() && op.a[0].soort=='"',sd.naam+": bewerking verwacht");
        const std::string soort=op.a[0].s;
        std::vector<Bron::Rand> randen;
        std::vector<int> vlakken;
        if (!sd.verwijzingen.empty() && (randop(soort) || vlakop(soort))) {
            eis(vorige!=nullptr,sd.naam+": verwijzing zonder lichaam ervoor");
            eis(op.a.size()>=2,sd.naam+": keuze ontbreekt");
            zeker_benoemd(*vorige);
            const auto& nm=*vorige->namen;
            const auto& g=schil_van(*vorige->toestand);
            W sel; sel.soort='{';
            W lijst=w_lijst();
            if (randop(soort)) {
                std::set<int> gekozen;
                for (auto& ref:sd.verwijzingen) {
                    const auto r=vind_ribben(nm,ref);
                    eis(!r.empty(),sd.naam+": ribbe "+ref+" niet gevonden in "+vorige->naam);
                    gekozen.insert(r.begin(),r.end());
                }
                // Aaneensluitende stukken met hetzelfde paar vlakken (een cirkel in vier bogen) zijn één
                // ribbe van de kern: één omhullende, één rand voor de namen.
                const std::vector<int> rij(gekozen.begin(),gekozen.end());
                auto paar=[&](int i){ std::string x=zonder(nm.vlakken.at(nm.buren[i][0]),'#'),y=zonder(nm.vlakken.at(nm.buren[i][1]),'#');
                                     if (y<x) std::swap(x,y); return x+"|"+y; };
                std::vector<int> ouder(rij.size());
                for (std::size_t i=0;i<rij.size();++i) ouder[i]=int(i);
                auto wortel=[&](int i){ while (ouder[i]!=i) i=ouder[i]=ouder[ouder[i]]; return i; };
                for (std::size_t i=0;i<rij.size();++i) for (std::size_t j=i+1;j<rij.size();++j) {
                    const auto& p=g.ribben[rij[i]];
                    const auto& q=g.ribben[rij[j]];
                    if ((p.a==q.a || p.a==q.b || p.b==q.a || p.b==q.b) && paar(rij[i])==paar(rij[j]))
                        ouder[wortel(int(j))]=wortel(int(i));
                }
                std::map<int,std::vector<int>> groepen;
                for (std::size_t i=0;i<rij.size();++i) groepen[wortel(int(i))].push_back(rij[i]);
                for (auto& [w0,leden]:groepen) {
                    std::array<NP,2> d=doos(g.ribben[leden[0]].kromme);
                    std::vector<NP> monsters;
                    for (int i:leden) {
                        const auto e=doos(g.ribben[i].kromme);
                        d[0]={std::min(d[0].x,e[0].x),std::min(d[0].y,e[0].y),std::min(d[0].z,e[0].z)};
                        d[1]={std::max(d[1].x,e[1].x),std::max(d[1].y,e[1].y),std::max(d[1].z,e[1].z)};
                        for (auto& q:bemonster(g.ribben[i].kromme,.5)) monsters.push_back(q);
                    }
                    W duo=w_lijst();
                    duo.a={nm_punt(d[0]),nm_punt(d[1])};
                    lijst.a.push_back(duo);
                    const int i=leden[0];
                    const auto x=nm.buren[i];
                    std::string naam=leden.size()==1?nm.ribben[i]:paar(i);
                    randen.push_back({naam,x[0]>=0?nm.vlakken[x[0]]:"",x[1]>=0?nm.vlakken[x[1]]:"",monsters});
                }
                sel.o={{"soort",w_tekst("randen")},{"lijst",lijst}};
            } else {
                std::set<int> gekozen;
                for (auto& ref:sd.verwijzingen) {
                    const auto r=vind_vlakken(nm,ref);
                    eis(!r.empty(),sd.naam+": vlak "+ref+" niet gevonden in "+vorige->naam);
                    gekozen.insert(r.begin(),r.end());
                }
                for (int f:gekozen) { lijst.a.push_back(exact_punt(g.velden[f],nm.binnen[f],nm.normaal[f])); vlakken.push_back(f); }
                sel.o={{"soort",w_tekst("vlakken")},{"punten",lijst}};
            }
            op.a[1]=sel;
        } else if ((randop(soort) || vlakop(soort)) && vorige && op.a.size()>1 && op.a[1].soort=='{') {
            // Keuze op coördinaten (een recept zonder namen): de gekozen ribben en vlakken voor de namen.
            const W* l=op.a[1].veld(randop(soort)?"lijst":"punten");
            if (l && l->soort=='[' && !l->a.empty()) {
                zeker_benoemd(*vorige);
                const auto& nm=*vorige->namen;
                const auto& g=schil_van(*vorige->toestand);
                try {
                    if (randop(soort)) {
                        std::vector<std::array<NP,2>> dozen;
                        for (auto& r:g.ribben) dozen.push_back(doos(r.kromme));
                        for (auto& paar:l->a) {
                            const NP p=punt3(paar.a.at(0)),q=punt3(paar.a.at(1));
                            const NP lo{std::min(p.x,q.x),std::min(p.y,q.y),std::min(p.z,q.z)};
                            const NP hi{std::max(p.x,q.x),std::max(p.y,q.y),std::max(p.z,q.z)};
                            int beste=-1;
                            double bd=1e300;
                            for (std::size_t i=0;i<dozen.size();++i) {
                                const double d=norm(dozen[i][0]-lo)+norm(dozen[i][1]-hi);
                                if (d<bd) { bd=d; beste=int(i); }
                            }
                            if (beste<0 || bd>1e-3*std::max(1.,norm(hi-lo))) continue;
                            const auto x=nm.buren[beste];
                            randen.push_back({nm.ribben[beste],x[0]>=0?nm.vlakken[x[0]]:"",x[1]>=0?nm.vlakken[x[1]]:"",
                                              bemonster(g.ribben[beste].kromme,.5)});
                        }
                    } else {
                        const Lichaam lv(vorige->toestand);
                        for (auto& p:l->a) vlakken.push_back(lv.vlak_bij(cp(punt3(p))));
                    }
                } catch (const std::exception& e) { throw Fout(sd.naam+": "+e.what()); }
            }
        }
        const std::string opj=tekst(op);
        recept+=(recept.empty()?"":",")+opj;
        sleutel+=sd.naam+"="+opj+";";
        std::shared_ptr<Uitslag> u;
        if (auto it=c.m.find(sleutel);it!=c.m.end()) { u=it->second; ++meting.hergebruikt; }
        else {
            u=std::make_shared<Uitslag>();
            u->naam=sd.naam; u->soort=soort; u->sleutel=sleutel; u->recept=recept; u->op=op;
            auto h=std::make_shared<Geschiedenis>(vorige?*vorige->hist:Geschiedenis{});
            try {
                if (vormop(soort)) for (auto& d:bewerkingsdragers(op,sd.naam,int(k))) h->dragers.push_back(d);
                else if (randop(soort) || soort=="schil" || soort=="verdik" || soort=="offset") {
                    Bron b;
                    b.stap=int(k); b.naam=sd.naam; b.soort=soort; b.randen=std::move(randen);
                    if (randop(soort) && op.a.size()>2 && op.a[2].soort=='#') b.maat=num(op.a[2]);
                    if (soort=="offset") b.afstanden={num(op.a.at(1))};
                    else if (!randop(soort)) { const double t=num(op.a.at(2)); b.maat=t; b.afstanden={-t,0,t}; }
                    h->bronnen.push_back(std::move(b));
                } else if ((soort=="verplaats" || soort=="verschuif" || soort=="lossing") && vorige && vorige->namen) {
                    // Het verplaatste vlak houdt zijn naam: een nieuwe drager met die naam.
                    const auto& nm=*vorige->namen;
                    for (int f:vlakken) {
                        const int i=nm.drager[f];
                        if (i<0) continue;
                        Drager d=h->dragers[i];
                        if (soort=="verplaats") d.o=d.o+punt3(op.a.at(2));
                        else if (soort=="verschuif") d=verschoven(d,num(op.a.at(2)));
                        else {
                            if (d.soort!=0) continue;
                            const NP n=d.z*d.teken,R=eenheid(punt3(op.a.at(2))),Nn=punt3(op.a.at(3));
                            if (std::abs(dot(n,R))>1e-9) continue;
                            const double a=num(op.a.at(4))*wkern::pi_d/180;
                            d.o=Nn+n*dot(n,d.o-Nn);
                            d.z=(n*wkern::wis::cos(a)+R*wkern::wis::sin(a))*d.teken;
                        }
                        d.naam=nm.vlakken[f]; d.stap=int(k); d.bron=i;
                        h->dragers.push_back(d);
                    }
                }
            } catch (const std::exception& e) { throw Fout(sd.naam+": "+e.what()); }
            u->hist=h;
            c.m[sleutel]=u;
        }
        u->gebruikt=c.ronde;
        rij->push_back(u);
        vorige=u;
    }
    eis(vorige!=nullptr,"leeg model");
    zeker_benoemd(*vorige);
    // Cache: wat een paar rondes niet meer gebruikt werd, valt weg.
    if (c.m.size()>64)
        for (auto it=c.m.begin();it!=c.m.end();) it=it->second->gebruikt+4<c.ronde?c.m.erase(it):std::next(it);
    uit=rij;
    meting.ms=std::chrono::duration<double,std::milli>(std::chrono::steady_clock::now()-t0).count();
    return *uit;
}

std::string Model::Binnen::paramnaam(int k,const std::vector<int>& pad) const {
    std::string beste;
    std::size_t lengte=0;
    for (auto& p:params_van(stappen[k].op)) {
        if (p.pad.size()>pad.size() || !std::equal(p.pad.begin(),p.pad.end(),pad.begin())) continue;
        if (beste.empty() || p.pad.size()>lengte || (p.pad.size()==lengte && p.hoofd)) {
            beste=p.naam;
            lengte=p.pad.size();
            static const char* xyz[]={"x","y","z"};
            for (std::size_t i=p.pad.size();i<pad.size();++i)
                beste+="."+(pad[i]<3 && p.soort=="punt"?std::string(xyz[pad[i]]):std::to_string(pad[i]));
        }
    }
    return stappen[k].naam+"."+beste;
}

namespace {
// Uitdrukking plus d: een getal achteraan wordt bijgesteld ("=H+50" -> "=H+70"), anders komt het erbij.
W met_verschil(const W& x,double d) {
    std::string e=trim(x.s.substr(1));
    std::size_t i=e.size();
    while (i>0 && ((e[i-1]>='0' && e[i-1]<='9') || e[i-1]=='.')) --i;
    double c=0;
    std::string kern=e;
    if (i<e.size() && i>0 && (e[i-1]=='+' || e[i-1]=='-') && i>=2 && e[i-2]!='e' && e[i-2]!='E') {
        int diepte=0;
        bool boven=true;
        for (std::size_t j=0;j+1<i;++j) { if (e[j]=='(') ++diepte; else if (e[j]==')') --diepte; }
        boven=diepte==0;
        if (boven) {
            c=std::stod(e.substr(i))*(e[i-1]=='-'?-1:1);
            kern=trim(e.substr(0,i-1));
        }
    }
    c+=d;
    bool eenvoudig=true;
    for (char ch:kern) if (!(std::isalnum((unsigned char)ch) || ch=='_' || ch=='.' || ch=='*' || ch=='/' || ch=='(' || ch==')')) eenvoudig=false;
    if (kern!=e || eenvoudig) {} else kern="("+kern+")";
    if (c==0) return w_tekst("="+kern);
    return w_tekst("="+kern+(c>0?"+":"-")+getal(std::abs(c)));
}
} // namespace

void Model::Binnen::verhoog(int k,const std::vector<int>& pad,double d) {
    W* n=knoop(stappen[k].op,pad);
    eis(n!=nullptr,"onbekende parameter");
    d=um(d);
    if (n->soort=='#') { *n=w_getal(um(num(*n)+d)); return; }
    eis(is_uitdrukking(*n),"getal verwacht in "+paramnaam(k,pad));
    if (const auto v=kale_variabele(*n);!v.empty()) { zet_var(v,um(waarden()[v]+d)); return; }
    *n=met_verschil(*n,d);
}

// Paden en veranderingen van een vorm-element dat dt langs zijn eigen buitennormaal schuift.
std::vector<std::pair<std::vector<int>,double>> Model::Binnen::vormdelta(int k,const Drager& d,double dt) const {
    const W op=ingevuld(stappen[k].op,waarden());
    std::vector<int> pad;
    if (&kernop(op)!=&op) pad.push_back(2);
    pad.push_back(1);
    const W* v=&kernop(op).a.at(1);
    while (v->soort=='[' && v->a.size()>1 && (v->a[0].s=="draai" || v->a[0].s=="patroon")) { v=&v->a[1]; pad.push_back(1); }
    const std::string s=v->a.at(0).s;
    const std::string& e=d.element;
    std::vector<std::pair<std::vector<int>,double>> uit;
    auto p=[&](std::vector<int> r,double x){ auto q=pad; q.insert(q.end(),r.begin(),r.end()); uit.push_back({q,x}); };
    if (s=="box") {
        const int i=e=="links"||e=="rechts"?0:e=="voor"||e=="achter"?1:2;
        if (e=="rechts" || e=="achter" || e=="boven") p({2,i},dt);
        else { p({1,i},-dt); p({2,i},dt); }
    } else if (s=="cyl" || s=="kegel") {
        const NP u=as_van(v->a.back());
        const double r0=num(v->a[2]),r1=s=="cyl"?r0:num(v->a[3]),L=num(v->a[v->a.size()-2]);
        const double kk=(r1-r0)/L;
        const int h=s=="cyl"?3:4;
        if (e=="wand") {
            if (s=="cyl") p({2},dt);
            else { const double f=dt*std::sqrt(1+kk*kk); p({2},f); p({3},f); }
        } else if (e=="boven") { p({h},dt); if (s=="kegel") p({3},kk*dt); }
        else {
            p({1,0},-u.x*dt); p({1,1},-u.y*dt); p({1,2},-u.z*dt); p({h},dt);
            if (s=="kegel") p({2},-kk*dt);
        }
    } else if (s=="bol") p({2},dt);
    else if (s=="torus" && e=="wand") p({3},dt);
    else if ((s=="omw" || s.rfind("prism_",0)==0) && e.rfind("zijde",0)==0) {
        const auto pr=profiel_van(v->a[1]);
        const std::size_t n=pr.size(),i=std::stoul(e.substr(5))-1;
        double opp=0;
        for (std::size_t j=0;j<n;++j) { const auto& a=pr[j]; const auto& b=pr[(j+1)%n]; opp+=a[0]*b[1]-b[0]*a[1]; }
        const double zin=opp>0?1:-1;
        const auto& a=pr[i];
        const auto& a1=pr[(i+1)%n];
        const double ux=a1[0]-a[0],uy=a1[1]-a[1],lu=wkern::wis::hypot(ux,uy);
        const std::array<double,2> m{uy*zin/lu,-ux*zin/lu};
        const std::array<double,2> a2{a[0]+m[0]*dt,a[1]+m[1]*dt};
        // Snijpunt van de verschoven lijn i met buurlijn j; evenwijdig: het eindpunt q schuift mee.
        auto snij=[&](std::size_t j,std::size_t q)->std::array<double,2> {
            const auto& c=pr[j];
            const auto& c2=pr[(j+1)%n];
            const double wx=c2[0]-c[0],wy=c2[1]-c[1];
            const double det=ux*wy-uy*wx;
            if (std::abs(det)<=1e-12*lu*wkern::wis::hypot(wx,wy)) return {pr[q][0]+m[0]*dt,pr[q][1]+m[1]*dt};
            const double t=((c[0]-a2[0])*wy-(c[1]-a2[1])*wx)/det;
            return {a2[0]+ux*t,a2[1]+uy*t};
        };
        const auto pi=snij((i+n-1)%n,i),pj=snij((i+1)%n,(i+1)%n);
        p({1,int(i),0},pi[0]-a[0]); p({1,int(i),1},pi[1]-a[1]);
        p({1,int((i+1)%n),0},pj[0]-a1[0]); p({1,int((i+1)%n),1},pj[1]-a1[1]);
    } else if (s.rfind("prism_",0)==0 && (e=="begin" || e=="eind")) {
        if (e=="begin") { p({2},-dt); p({3},dt); } else p({3},dt);
    }
    // Patroon of draai: de paden wijzen naar de binnenste vorm (zelfde vorm, zelfde maat).
    std::vector<std::pair<std::vector<int>,double>> echt;
    for (auto& x:uit) if (x.second!=0) echt.push_back(x);
    return echt;
}

void Model::Binnen::duw_vorm(int k,const Drager& d,double dt) {
    const auto delta=vormdelta(k,d,dt);
    eis(!delta.empty(),"duwen: element "+d.element+" van "+stappen[k].naam+" heeft geen maat");
    bool getallen=true;
    for (auto& [pad,x]:delta) getallen=getallen && knoop(stappen[k].op,pad)->soort=='#';
    if (!getallen) {
        // Hangt de plaats van dit element van precies één variabele af (lineair), dan verandert die.
        auto w=waarden();
        auto positie=[&](const std::map<std::string,double>& x) {
            W op=ingevuld(stappen[k].op,x);
            for (auto& q:bewerkingsdragers(kernop(op),stappen[k].naam,k))
                if (q.naam==d.naam) return q.soort==0?dot(q.z,q.o):q.r;
            throw Fout("duwen: element "+d.naam+" verdwenen");
        };
        const double p0=positie(w);
        std::string enige;
        double c=0;
        int aantal=0;
        for (auto& [v,x]:parameters) {
            auto w1=w; w1[v]+=1;
            auto w2=w; w2[v]+=2;
            const double p1=positie(w1),p2=positie(w2);
            if (p1==p0) continue;
            ++aantal;
            if (std::abs((p2-p1)-(p1-p0))<=1e-9*std::max(1.,std::abs(p1-p0))) { enige=v; c=p1-p0; }
        }
        if (aantal==1 && !enige.empty()) {
            zet_var(enige,um(w[enige]+dt/c));
            melding="variabele "+enige+" = "+getal(um(w[enige]+dt/c));
            return;
        }
    }
    for (auto& [pad,x]:delta) verhoog(k,pad,x);
    melding="parameter "+paramnaam(k,delta.front().first)+(delta.size()>1?" e.a.":"");
}

void Model::Binnen::verwijder_stap(int k,std::string& m) {
    const std::string naam=stappen[k].naam;
    stappen.erase(stappen.begin()+k);
    m+=(m.empty()?"":"; ")+std::string("bewerking ")+naam+" verwijderd";
    // Verwijzingen naar vlakken van die bewerking vallen weg; een keuze zonder verwijzingen ook.
    for (std::size_t j=0;j<stappen.size();++j) {
        auto& v=stappen[j].verwijzingen;
        if (v.empty()) continue;
        const auto n=v.size();
        v.erase(std::remove_if(v.begin(),v.end(),[&](const std::string& r){ return noemt(r,naam); }),v.end());
        if (v.empty() && n) { verwijder_stap(int(j),m); return; }
    }
}

std::string Model::Binnen::voeg_direct(const std::string& soort,const std::string& vlak,const W& extra) {
    W op=w_lijst();
    W sel; sel.soort='{';
    sel.o={{"soort",w_tekst("vlakken")},{"punten",w_lijst()}};
    op.a={w_tekst(soort),sel};
    if (extra.soort) for (auto& x:extra.a) op.a.push_back(x);
    const std::string n=unieke_naam("direct");
    stappen.push_back({n,op,{vlak}});
    melding="directe bewerking "+n+" ("+soort+")";
    return n;
}

// ---------------------------------------------------------------- Model
Model::Model():b_(std::make_shared<Binnen>()) {}
Model::Binnen& Model::eigen() {
    if (b_.use_count()>1) b_=std::make_shared<Binnen>(*b_);
    b_->uit.reset();
    b_->melding.clear();
    return *b_;
}

Model Model::apart() const {
    Model m;
    m.b_=std::make_shared<Binnen>(*b_);
    m.b_->cache=std::make_shared<Cache>();
    m.b_->uit.reset();
    return m;
}

Model Model::lees(const std::string& json) {
    Model m;
    auto& b=*m.b_;
    W w;
    try { w=lees_w(json); } catch (const std::exception& e) { throw Fout(std::string("model: ")+e.what()); }
    if (w.soort=='[' && !w.a.empty() && w.a[0].soort=='{') { W x=w.a[0]; w=std::move(x); }
    W ops;
    const W* boom=nullptr;
    if (w.soort=='[') ops=w;
    else {
        eis(w.soort=='{',"model: object of lijst verwacht");
        for (auto& [k,v]:w.o) {
            if (k=="naam") b.naam=v.s;
            else if (k=="parameters") for (auto& [n,x]:v.o) { eis(x.soort=='#',"model: parameter "+n+" is geen getal"); b.parameters.push_back({n,x.s}); }
            else if (k=="ops") ops=v;
            else if (k=="boom") boom=&v;
            else if (k=="bereik") for (auto& [n,x]:v.o) {
                eis(x.soort=='[' && x.a.size()==2,"model: bereik van "+n+" als [min, max]");
                b.bereik[n]={num(x.a[0]),num(x.a[1])};
            }
            else b.rest.push_back({k,v});
        }
    }
    eis(ops.soort=='[',"model: geen bewerkingen");
    for (std::size_t i=0;i<ops.a.size();++i) {
        StapData s;
        s.op=ops.a[i];
        if (boom && i<boom->a.size()) {
            const W& x=boom->a[i];
            if (auto n=x.veld("naam")) s.naam=n->s;
            if (auto r=x.veld("verwijzingen")) for (auto& q:r->a) s.verwijzingen.push_back(q.s);
        }
        if (s.naam.empty()) s.naam=b.unieke_naam(basisnaam(s.op));
        eis(b.stap(s.naam)<0,"model: dubbele naam "+s.naam);
        b.stappen.push_back(std::move(s));
    }
    return m;
}

std::string Model::json() const {
    const auto& b=*b_;
    std::shared_ptr<const std::vector<std::shared_ptr<Uitslag>>> r;
    try { b.bereken(); r=b.uit; } catch (const Fout&) {}
    std::string u="{\n \"naam\": \""+b.naam+"\",\n \"parameters\": {";
    for (std::size_t i=0;i<b.parameters.size();++i)
        u+=(i?", ":"")+std::string("\"")+b.parameters[i].first+"\": "+b.parameters[i].second;
    u+="},\n \"ops\": [";
    for (std::size_t i=0;i<b.stappen.size();++i) {
        W op=b.stappen[i].op;
        // De laatst opgeloste keuze, zodat het recept ook zonder het model bouwt.
        if (r && i<r->size() && (*r)[i] && !b.stappen[i].verwijzingen.empty()) {
            W& k=kernop(op);
            if (k.a.size()>1 && (*r)[i]->op.a.size()>1) k.a[1]=(*r)[i]->op.a[1];
        }
        u+=(i?",\n  ":"\n  ")+tekst(op);
    }
    u+="\n ],\n \"boom\": [";
    for (std::size_t i=0;i<b.stappen.size();++i) {
        u+=(i?",\n  ":"\n  ")+std::string("{\"naam\": \"")+b.stappen[i].naam+"\"";
        if (!b.stappen[i].verwijzingen.empty()) {
            u+=", \"verwijzingen\": [";
            for (std::size_t j=0;j<b.stappen[i].verwijzingen.size();++j)
                u+=(j?", \"":"\"")+b.stappen[i].verwijzingen[j]+"\"";
            u+="]";
        }
        u+="}";
    }
    u+="\n ]";
    if (!b.bereik.empty()) {
        u+=",\n \"bereik\": {";
        bool eerste=true;
        for (auto& [k,v]:b.parameters) if (auto it=b.bereik.find(k);it!=b.bereik.end()) {
            u+=(eerste?"":", ")+std::string("\"")+k+"\": ["+getal(it->second.first)+", "+getal(it->second.second)+"]";
            eerste=false;
        }
        u+="}";
    }
    for (auto& [k,v]:b.rest) u+=",\n \""+k+"\": "+tekst(v);
    return u+"\n}\n";
}
std::string Model::recept() const {
    const auto& r=b_->bereken();
    std::string u="{\"naam\": \""+b_->naam+"\", \"ops\": [";
    bool eerste=true;
    for (auto& x:r) if (x) { u+=(eerste?"\n  ":",\n  ")+tekst(x->op); eerste=false; }
    return u+"\n]}\n";
}

std::vector<std::pair<std::string,double>> Model::variabelen() const {
    std::vector<std::pair<std::string,double>> v;
    for (auto& [k,x]:b_->parameters) v.push_back({k,std::stod(x)});
    return v;
}
double Model::variabele(const std::string& n) const {
    for (auto& [k,x]:b_->parameters) if (k==n) return std::stod(x);
    throw Fout("onbekende variabele "+n);
}
void Model::zet_variabele(const std::string& n,double x) {
    auto& b=eigen();
    b.zet_var(n,x);
    b.melding="variabele "+n+" = "+getal(x);
}

std::string Model::voeg_toe(const std::string& j,const std::string& naam,const std::vector<std::string>& verwijzingen) {
    W op;
    try { op=lees_w(j); } catch (const std::exception& e) { throw Fout(std::string("voeg_toe: ")+e.what()); }
    const std::string basis=basisnaam(op);
    auto& b=eigen();
    const std::string n=naam.empty()?b.unieke_naam(basis):naam;
    eis(b.stap(n)<0,"voeg_toe: naam "+n+" bestaat al");
    eis(n.find_first_of("/|[]#~&.=\"")==std::string::npos,"voeg_toe: naam zonder / | [ ] # ~ & . = \"");
    b.stappen.push_back({n,op,verwijzingen});
    b.melding="bewerking "+n+" toegevoegd";
    return n;
}
void Model::verwijder_bewerking(const std::string& n) {
    auto& b=eigen();
    const int k=b.vereist(n);
    b.verwijder_stap(k,b.melding);
}
int Model::aantal_bewerkingen() const { return int(b_->stappen.size()); }
int Model::index(const std::string& n) const { return b_->stap(n); }
ModelBewerking Model::bewerking(int i) const {
    const auto& b=*b_;
    eis(i>=0 && std::size_t(i)<b.stappen.size(),"onbekende bewerking");
    const auto& s=b.stappen[i];
    ModelBewerking m;
    m.naam=s.naam;
    const W& op=kernop(s.op);
    m.soort=op.a.at(0).s;
    m.vorm=vormnaam(s.op);
    m.verwijzingen=s.verwijzingen;
    W vul;
    bool gevuld=false;
    try { vul=b.ingevuld(s.op,b.waarden()); gevuld=true; } catch (const std::exception&) {}
    if (gevuld && &kernop(s.op)!=&s.op) m.actief=vul.a.at(1).soort=='#' && num(vul.a[1])!=0;
    for (auto& p:params_van(s.op)) {
        if (!p.hoofd) continue;
        ModelParameter x;
        x.naam=p.naam;
        x.soort=p.soort;
        const W* r=knoop(s.op,p.pad);
        if (!r) continue;
        x.tekst=r->soort=='"' && !is_uitdrukking(*r)?r->s:(r->soort=='"'?r->s:tekst(*r));
        const W* f=gevuld?knoop(vul,p.pad):nullptr;
        try {
            if (f && f->soort=='#') x.getal=num(*f);
            else if (f && f->soort=='[' && f->a.size()==3 && f->a[0].soort=='#') x.punt=cp(punt3(*f));
        } catch (const std::exception&) {}
        m.parameters.push_back(x);
    }
    return m;
}
ModelBewerking Model::bewerking(const std::string& n) const { return bewerking(b_->vereist(n)); }

void Model::zet_parameter(const std::string& op,const std::string& p,double x) {
    if (op.empty()) { zet_variabele(p,x); return; }
    auto& b=eigen();
    const int k=b.vereist(op);
    const auto pad=zoek_pad(b.stappen[k].op,p);
    b.zet_getal(k,pad,x);
    b.melding="parameter "+op+"."+p+" = "+getal(x);
}
void Model::zet_parameter(const std::string& op,const std::string& p,P x) {
    auto& b=eigen();
    const int k=b.vereist(op);
    auto pad=zoek_pad(b.stappen[k].op,p);
    W* n=knoop(b.stappen[k].op,pad);
    eis(n && n->soort=='[' && n->a.size()==3,op+"."+p+": punt verwacht");
    const double c[3]={x.x,x.y,x.z};
    for (int i=0;i<3;++i) { auto q=pad; q.push_back(i); b.zet_getal(k,q,c[i]); }
    b.melding="parameter "+op+"."+p+" = "+tekst(w_punt(np(x)));
}
void Model::zet_parameter(const std::string& op,const std::string& p,const std::string& t) {
    auto& b=eigen();
    const int k=b.vereist(op);
    const auto pad=zoek_pad(b.stappen[k].op,p);
    W* n=knoop(b.stappen[k].op,pad);
    W nieuw;
    const char c=t.empty()?'\0':t[0];
    if (c=='=' || c=='\0') nieuw=w_tekst(t);
    else if (c=='[' || c=='{' || c=='"' || c=='-' || (c>='0' && c<='9')) {
        try { nieuw=lees_w(t); } catch (const std::exception& e) { throw Fout(op+"."+p+": "+e.what()); }
    } else nieuw=w_tekst(t);
    *n=nieuw;
    b.melding="parameter "+op+"."+p+" = "+t;
}
void Model::zet_verwijzingen(const std::string& op,const std::vector<std::string>& v) {
    auto& b=eigen();
    b.stappen[b.vereist(op)].verwijzingen=v;
    b.melding="verwijzingen van "+op;
}

Lichaam Model::lichaam() const { return Lichaam(b_->laatste().toestand); }
Lichaam Model::lichaam_na(const std::string& n) const {
    const int k=b_->vereist(n);
    const auto& r=b_->bereken();
    eis(r[k]!=nullptr,n+": bewerking niet actief");
    b_->zeker_gebouwd(*r[k]);
    return Lichaam(r[k]->toestand);
}
const std::vector<std::string>& Model::vlaknamen() const { return b_->laatste().namen->vlakken; }
const std::vector<std::string>& Model::ribbenamen() const { return b_->laatste().namen->ribben; }
std::vector<std::string> Model::vlaknamen_na(const std::string& n) const {
    const int k=b_->vereist(n);
    const auto& r=b_->bereken();
    eis(r[k]!=nullptr,n+": bewerking niet actief");
    b_->zeker_benoemd(*r[k]);
    return r[k]->namen->vlakken;
}
std::vector<std::string> Model::ribbenamen_na(const std::string& n) const {
    const int k=b_->vereist(n);
    const auto& r=b_->bereken();
    eis(r[k]!=nullptr,n+": bewerking niet actief");
    b_->zeker_benoemd(*r[k]);
    return r[k]->namen->ribben;
}
int Model::vlak(const std::string& n) const {
    const auto v=vind_vlakken(*b_->laatste().namen,n);
    return v.empty()?-1:v.front();
}
int Model::ribbe(const std::string& n) const {
    const auto v=vind_ribben(*b_->laatste().namen,n);
    return v.empty()?-1:v.front();
}

namespace {
// Het vlak in het eindresultaat, met zijn naamgegevens.
struct Gekozen { const Uitslag* u; int f; const Benoeming* nm; const Geschiedenis* h; };
Gekozen kies(const Model::Binnen& b,const std::string& vlak,const char* wat) {
    const auto& u=b.laatste();
    const auto v=vind_vlakken(*u.namen,vlak);
    eis(!v.empty(),std::string(wat)+": geen vlak "+vlak);
    // Delen van één vlak (dezelfde drager of dezelfde bron) gelden samen.
    const auto& nm=*u.namen;
    for (int f:v) eis(nm.drager[f]==nm.drager[v[0]] && nm.bron[f]==nm.bron[v[0]] &&
                      nm.herkomst[f].element==nm.herkomst[v[0]].element,
                      std::string(wat)+": "+vlak+" heeft delen uit verschillende bewerkingen, kies er één (#n)");
    return {&u,v.front(),u.namen.get(),u.hist.get()};
}
// De rand van een randbewerking waaruit dit vlak ontstond.
const Bron::Rand* rand_van(const Gekozen& g) {
    const int j=g.nm->bron[g.f];
    if (j<0) return nullptr;
    const auto& br=g.h->bronnen[j];
    const std::string e=g.nm->herkomst[g.f].element;
    for (auto& r:br.randen) if ("["+r.naam+"]"==e) return &r;
    return nullptr;
}
NP normaal_van(const Gekozen& g,const std::string& naam) {
    for (std::size_t i=0;i<g.nm->vlakken.size();++i) if (zonder(g.nm->vlakken[i],'#')==zonder(naam,'#')) return g.nm->normaal[i];
    throw Fout("vlak "+naam+" niet meer in het lichaam");
}
}

Herkomst Model::herkomst(const std::string& vlak) const {
    const auto& b=*b_;
    const auto g=kies(b,vlak,"herkomst");
    Herkomst x=g.nm->herkomst[g.f];
    try {
        if (g.nm->drager[g.f]>=0) {
            const auto& d=g.h->dragers[g.nm->drager[g.f]];
            if (d.bron<0) {
                const auto delta=b.vormdelta(d.stap,d,1);
                if (delta.size()==1) {
                    const W* n=knoop(b.stappen[d.stap].op,delta[0].first);
                    const auto v=b.kale_variabele(*n);
                    x.greep=v.empty()?b.paramnaam(d.stap,delta[0].first):v;
                    x.waarde=b.ingevulde_waarde(d.stap,delta[0].first);
                }
            } else if (kernop(b.stappen[d.stap].op).a.at(0).s=="verschuif") {
                x.greep=b.stappen[d.stap].naam+".afstand";
                x.waarde=b.ingevulde_waarde(d.stap,zoek_pad(b.stappen[d.stap].op,"afstand"));
            }
        } else if (g.nm->bron[g.f]>=0) {
            const auto& br=g.h->bronnen[g.nm->bron[g.f]];
            const int k=b.stap(br.naam);
            if (k>=0) {
                const char* p=br.soort=="afschuin"?"afstand":br.soort=="afrond"?"straal":br.soort=="offset"?"afstand":"dikte";
                const auto pad=zoek_pad(b.stappen[k].op,p);
                const auto v=b.kale_variabele(*knoop(b.stappen[k].op,pad));
                x.greep=v.empty()?br.naam+"."+p:v;
                x.waarde=b.ingevulde_waarde(k,pad);
            }
        }
    } catch (const Fout&) {}
    return x;
}

void Model::duw(const std::string& vlak,double s) {
    const auto g=kies(*b_,vlak,"duwen");
    const Benoeming nm=*g.nm;
    const Geschiedenis h=*g.h;
    const int f=g.f;
    const Bron::Rand* rand=rand_van(g);
    const Bron::Rand rk=rand?*rand:Bron::Rand{};
    NP na,nb;
    if (rand) { na=normaal_van(g,rk.a); nb=normaal_van(g,rk.b); }
    auto& b=eigen();
    if (nm.drager[f]>=0) {
        const auto& d=h.dragers[nm.drager[f]];
        const int k=d.stap;
        const W& op=kernop(b.stappen[k].op);
        if (d.bron<0) { b.duw_vorm(k,d,s*(op.a[0].s=="min"?-1:1)); return; }
        if (op.a[0].s=="verschuif" && b.stappen[k].verwijzingen.size()==1) {
            b.verhoog(k,zoek_pad(b.stappen[k].op,"afstand"),s);
            b.melding="parameter "+b.stappen[k].naam+".afstand";
            return;
        }
    } else if (nm.bron[f]>=0) {
        const auto& br=h.bronnen[nm.bron[f]];
        const int k=b.stap(br.naam);
        if (k>=0 && (br.soort=="schil" || br.soort=="verdik" || br.soort=="offset")) {
            b.verhoog(k,zoek_pad(b.stappen[k].op,br.soort=="offset"?"afstand":"dikte"),s);
            b.melding="parameter "+br.naam+(br.soort=="offset"?".afstand":".dikte");
            return;
        }
        if (k>=0 && rand && br.maat>0) {
            const NP n=nm.normaal[f];
            if (br.soort=="afschuin") {
                const double sin_t=norm(kruis(n,na));
                eis(sin_t>1e-6,"duwen: afschuining evenwijdig aan haar vlak");
                b.verhoog(k,zoek_pad(b.stappen[k].op,"afstand"),-s/sin_t);
                b.melding="parameter "+br.naam+".afstand";
                return;
            }
            const double c=std::sqrt(std::max(0.,(1+dot(na,nb))/2)); // cos(phi/2)
            eis(c>1e-6 && c<1-1e-9,"duwen: afronding zonder hoek");
            const NP mid=rk.monsters[rk.monsters.size()/2];
            const double zin=dot(n,mid-nm.binnen[f])>0?-1:1; // bol: straal kleiner
            b.verhoog(k,zoek_pad(b.stappen[k].op,"straal"),zin*s/(1/c-1));
            b.melding="parameter "+br.naam+".straal";
            return;
        }
    }
    W e=w_lijst();
    e.a={w_getal(s)};
    b.voeg_direct("verschuif",nm.vlakken[f],e);
}

void Model::verplaats(const std::string& vlak,P v) {
    const auto g=kies(*b_,vlak,"verplaatsen");
    const Benoeming nm=*g.nm;
    const Geschiedenis h=*g.h;
    const int f=g.f;
    auto& b=eigen();
    const NP d=np(v);
    if (nm.drager[f]>=0) {
        const auto& dr=h.dragers[nm.drager[f]];
        const int k=dr.stap;
        if (dr.bron<0) {
            if (dr.soort==0) {
                b.duw_vorm(k,dr,dot(d,dr.z));
                return;
            }
            // Gebogen vlak: de hele vorm schuift (loodrecht op zijn as bij cilinder, kegel en omwenteling).
            W op=b.ingevuld(b.stappen[k].op,b.waarden());
            std::vector<int> pad;
            if (&kernop(op)!=&op) pad.push_back(2);
            pad.push_back(1);
            const W* x=&kernop(op).a.at(1);
            Beweging tr;
            while (x->soort=='[' && x->a.size()>1 && (x->a[0].s=="draai" || x->a[0].s=="patroon")) {
                if (x->a[0].s=="draai") tr=tr.na(rotatie({},punt3(x->a[2]),num(x->a[3])));
                x=&x->a[1]; pad.push_back(1);
            }
            NP l=tr.inverse().draai(d);
            const std::string s=x->a.at(0).s;
            if (s=="cyl" || s=="kegel") { const NP u=as_van(x->a.back()); l=l-u*dot(l,u); }
            if (s=="omw") l.z=0;
            const double c[3]={l.x,l.y,l.z};
            const int plaats=s=="omw"?2:1;
            for (int i=0;i<3;++i) if (c[i]!=0) { auto q=pad; q.insert(q.end(),{plaats,i}); b.verhoog(k,q,c[i]); }
            b.melding="parameter "+b.stappen[k].naam+"."+(s=="bol"||s=="torus"?"centrum":"basis");
            return;
        }
        const W& op=kernop(b.stappen[k].op);
        if (op.a[0].s=="verplaats" && b.stappen[k].verwijzingen.size()==1) {
            const auto pad=zoek_pad(b.stappen[k].op,"verschuiving");
            const double c[3]={d.x,d.y,d.z};
            for (int i=0;i<3;++i) { auto q=pad; q.push_back(i); b.verhoog(k,q,c[i]); }
            b.melding="parameter "+b.stappen[k].naam+".verschuiving";
            return;
        }
    }
    W e=w_lijst();
    e.a={w_punt(d)};
    b.voeg_direct("verplaats",nm.vlakken[f],e);
}

namespace {
// As en hoek (graden) van een draaimatrix.
std::pair<NP,double> as_hoek(const Beweging& b) {
    const double tr=b.r[0][0]+b.r[1][1]+b.r[2][2];
    const double c=std::clamp((tr-1)/2,-1.,1.);
    const double a=wkern::wis::acos(c);
    NP as{b.r[2][1]-b.r[1][2],b.r[0][2]-b.r[2][0],b.r[1][0]-b.r[0][1]};
    if (norm(as)<1e-12) {
        if (c>0) return {{0,0,1},0};
        // 180 graden: as uit de diagonaal.
        const double x=std::sqrt(std::max(0.,(b.r[0][0]+1)/2)),y=std::sqrt(std::max(0.,(b.r[1][1]+1)/2)),
                     z=std::sqrt(std::max(0.,(b.r[2][2]+1)/2));
        as={x,y,z};
        if (x>=y && x>=z) { as.y=std::copysign(y,b.r[0][1]); as.z=std::copysign(z,b.r[0][2]); }
        else if (y>=z) { as.x=std::copysign(x,b.r[0][1]); as.z=std::copysign(z,b.r[1][2]); }
        else { as.x=std::copysign(x,b.r[0][2]); as.y=std::copysign(y,b.r[1][2]); }
        return {eenheid(as),180};
    }
    return {eenheid(as),a*180/wkern::pi_d};
}
}

void Model::draai(const std::string& vlak,P punt,P as,double graden) {
    const auto g=kies(*b_,vlak,"draaien");
    const Benoeming nm=*g.nm;
    const Geschiedenis h=*g.h;
    const int f=g.f;
    auto& b=eigen();
    const NP c=np(punt),a=eenheid(np(as));
    eis(norm(a)>0,"draaien: as nul");
    if (nm.drager[f]>=0) {
        const auto& dr=h.dragers[nm.drager[f]];
        const int k=dr.stap;
        W& op=kernop(b.stappen[k].op);
        if (dr.bron<0 && dr.soort!=0 && op.a.size()>1 && !(op.a[1].soort=='[' && op.a[1].a.at(0).s=="patroon")) {
            // Een gebogen vlak van een vorm: de vorm draait (de as van het gat, de stand van de nok).
            const Beweging nieuw=rotatie(c,a,graden);
            W& v=op.a[1];
            // Draaien om een as evenwijdig aan die van de vorm (of een bol) is schuiven: de vorm blijft recht.
            if (v.a.at(0).s!="draai") {
                const W vul=b.ingevuld(v,b.waarden());
                const std::string vs=vul.a.at(0).s;
                const bool rond=vs=="bol" || vs=="torus" || vs=="omw";
                NP u{0,0,1};
                if (vs=="cyl" || vs=="kegel") u=as_van(vul.a.back());
                if ((vs=="cyl" || vs=="kegel" || rond) && (vs=="bol" || std::abs(std::abs(dot(u,a))-1)<1e-12)) {
                    const int plaats=vs=="omw"?2:1;
                    const NP o=punt3(vul.a.at(plaats)),d=nieuw(o)-o;
                    std::vector<int> pad;
                    if (&kernop(b.stappen[k].op)!=&b.stappen[k].op) pad.push_back(2);
                    pad.insert(pad.end(),{1,plaats});
                    const double x[3]={d.x,d.y,d.z};
                    for (int i=0;i<3;++i) if (um(x[i])!=0) { auto q=pad; q.push_back(i); b.verhoog(k,q,x[i]); }
                    b.melding="parameter "+b.stappen[k].naam+(vs=="bol"||vs=="torus"?".centrum":".basis")+" (draaien om een evenwijdige as)";
                    return;
                }
            }
            if (v.a.at(0).s=="draai") {
                const W vul=b.ingevuld(v,b.waarden());
                const NP c0=punt3(vul.a[4]),s0=punt3(vul.a[5]);
                const Beweging oud=verschuiving(s0).na(rotatie(c0,punt3(vul.a[2]),num(vul.a[3])));
                const Beweging samen=nieuw.na(oud);
                const auto [as2,hoek]=as_hoek(samen);
                const Beweging r=rotatie(c0,as2,hoek);
                const NP s=samen.t-r.t;
                v.a[2]=w_punt(as2); v.a[3]=w_getal(hoek); v.a[4]=w_punt(c0); v.a[5]=w_punt(s);
            } else {
                W x=w_lijst();
                x.a={w_tekst("draai"),v,w_punt(a),w_getal(graden),w_punt(c),w_punt({})};
                v=std::move(x);
            }
            b.melding="parameter "+b.stappen[k].naam+".graden";
            return;
        }
    }
    // Vlak vlak: lossing om de lijn door punt langs as (in het vlak); de buitennormaal kantelt naar as x n.
    const NP n=nm.normaal[f];
    eis(std::abs(dot(n,a))<1e-6,"draaien: de as moet in het vlak liggen");
    const NP r=eenheid(kruis(a,n));
    const NP q=c+n*dot(n,nm.binnen[f]-c);
    W e=w_lijst();
    e.a={w_punt(r),w_punt(q),w_getal(graden)};
    b.voeg_direct("lossing",nm.vlakken[f],e);
}

void Model::verwijder(const std::string& vlak) {
    const auto g=kies(*b_,vlak,"verwijderen");
    const Benoeming nm=*g.nm;
    const Geschiedenis h=*g.h;
    const int f=g.f;
    const Bron::Rand* rand=rand_van(g);
    const std::string randnaam=rand?rand->naam:"";
    auto& b=eigen();
    if (nm.drager[f]>=0) {
        const auto& dr=h.dragers[nm.drager[f]];
        const std::string s=kernop(b.stappen[dr.stap].op).a.at(0).s;
        if (dr.bron<0 && (s=="min" || s=="plus")) { b.verwijder_stap(dr.stap,b.melding); return; }
    } else if (nm.bron[f]>=0 && rand) {
        const auto& br=h.bronnen[nm.bron[f]];
        const int k=b.stap(br.naam);
        if (k>=0 && !b.stappen[k].verwijzingen.empty()) {
            auto& v=b.stappen[k].verwijzingen;
            const auto n=v.size();
            v.erase(std::remove_if(v.begin(),v.end(),[&](const std::string& r){ return ribbe_past(r,randnaam); }),v.end());
            if (v.size()!=n) {
                if (v.empty()) b.verwijder_stap(k,b.melding);
                else b.melding="ribbe "+randnaam+" uit "+br.naam;
                return;
            }
        }
    }
    b.voeg_direct("verwijder",nm.vlakken[f],W{});
}

void Model::zet_straal(const std::string& vlak,double r) {
    eis(r>0,"straal: moet positief zijn");
    const auto g=kies(*b_,vlak,"straal");
    const Benoeming nm=*g.nm;
    const Geschiedenis h=*g.h;
    const int f=g.f;
    auto& b=eigen();
    if (nm.bron[f]>=0) {
        const auto& br=h.bronnen[nm.bron[f]];
        const int k=b.stap(br.naam);
        eis(k>=0 && br.soort=="afrond","straal: "+nm.vlakken[f]+" is geen afronding");
        b.zet_getal(k,zoek_pad(b.stappen[k].op,"straal"),r);
        b.melding="parameter "+br.naam+".straal";
        return;
    }
    eis(nm.drager[f]>=0,"straal: "+nm.vlakken[f]+" komt niet uit de boom");
    const auto& dr=h.dragers[nm.drager[f]];
    eis(dr.bron<0 && (dr.soort==1 || dr.soort==3 || dr.soort==4),"straal: "+nm.vlakken[f]+" is geen cilinder, bol of torus");
    const int k=dr.stap;
    const std::string v=vormnaam(b.stappen[k].op);
    eis(v=="cyl" || v=="bol" || v=="torus","straal: vorm "+v+" heeft geen enkele straal");
    b.zet_getal(k,zoek_pad(b.stappen[k].op,v=="torus"?"buisstraal":"straal"),r);
    b.melding="parameter "+b.stappen[k].naam+".straal";
}

void Model::zet_maat(const std::string& vlak,double x) {
    const auto h=herkomst(vlak);
    if (h.greep.empty()) { duw(vlak,x); return; }
    const auto i=h.greep.find('.');
    if (i==std::string::npos) { zet_variabele(h.greep,x); return; }
    zet_parameter(h.greep.substr(0,i),h.greep.substr(i+1),x);
}

std::string Model::melding() const { return b_->melding; }
Model::Meting Model::meting() const { return b_->meting; }

// ---------------------------------------------------------------- scripten
Model Model::nieuw(const std::string& naam) {
    Model m;
    m.b_->naam=naam;
    return m;
}
void Model::parameter(const std::string& naam,double waarde,double min,double max) {
    eis(!naam.empty() && naam.find_first_of(" =+-*/()[]{}\"'|#.~&")==std::string::npos,"parameter: ongeldige naam "+naam);
    eis(min<=max,"parameter "+naam+": min groter dan max");
    auto& b=eigen();
    if (min>-1e300 || max<1e300) b.bereik[naam]={min,max};
    else b.bereik.erase(naam);
    b.zet_var(naam,waarde);
    b.melding="parameter "+naam+" = "+getal(waarde);
}
std::pair<double,double> Model::bereik(const std::string& naam) const {
    auto it=b_->bereik.find(naam);
    return it==b_->bereik.end()?std::pair<double,double>{-1e300,1e300}:it->second;
}
std::vector<Model::VlakInfo> Model::vlakken_info() const {
    const auto& u=b_->laatste();
    const auto& w=*u.toestand->weergave; // het net waarop de namen staan
    const auto& nm=*u.namen;
    std::vector<VlakInfo> uit;
    for (std::size_t f=0;f<w.vlakken.size();++f) {
        const auto& v=w.vlakken[f];
        VlakInfo x;
        x.naam=nm.vlakken[f];
        x.soort=v.soort;
        x.normaal=cp(nm.normaal[f]);
        x.punt=cp(nm.binnen[f]);
        NP som;
        double opp=0;
        for (std::uint32_t t=v.eerste;t<v.eerste+v.aantal;++t) {
            NP q[3];
            for (int j=0;j<3;++j) { const auto i=w.driehoeken[3*t+j]; q[j]={w.punten[3*i],w.punten[3*i+1],w.punten[3*i+2]}; }
            const double a=norm(kruis(q[1]-q[0],q[2]-q[0]))/2;
            som=som+(q[0]+q[1]+q[2])*(a/3);
            opp+=a;
        }
        NP c=opp>0?som/opp:nm.binnen[f];
        // Op een vlak vlak ligt het zwaartepunt exact in het vlak (het net is float).
        if (v.soort==VlakSoort::vlak) c=c-nm.normaal[f]*dot(nm.normaal[f],c-nm.binnen[f]);
        x.midden=cp(c);
        x.oppervlakte=opp;
        uit.push_back(x);
    }
    return uit;
}
std::vector<Model::RibbeInfo> Model::ribben_info() const {
    const auto& u=b_->laatste();
    const auto& g=schil_van(*u.toestand);
    const auto& nm=*u.namen;
    std::vector<RibbeInfo> uit;
    for (std::size_t i=0;i<g.ribben.size();++i) {
        const auto& k=g.ribben[i].kromme;
        RibbeInfo x;
        x.naam=nm.ribben[i];
        const NP a=k.p.front(),e=k.p.back();
        x.begin=cp(a); x.eind=cp(e);
        const auto q=bemonster(k,1e-3);
        double L=0;
        NP som;
        for (std::size_t j=1;j<q.size();++j) { const double l=norm(q[j]-q[j-1]); L+=l; som=som+(q[j]+q[j-1])*(l/2); }
        x.lengte=L;
        if (q.size()==2) { x.soort="lijn"; x.midden=cp((a+e)/2.); uit.push_back(x); continue; }
        x.midden=cp(L>0?som/L:a);
        // Cirkel(boog): alle monsters even ver van het middelpunt door drie punten, in één vlak.
        x.soort="kromme";
        const NP p1=k(0),p2=k(1./3),p3=k(2./3);
        const NP u1=p2-p1,u2=p3-p1,n=kruis(u1,u2);
        const double nn=dot(n,n);
        if (nn>0) {
            const NP m=p1+(kruis(n,u1)*dot(u2,u2)+kruis(u2,n)*dot(u1,u1))/(2*nn);
            const double r=norm(p1-m);
            bool cirkel=r>0;
            for (auto& p:q) cirkel=cirkel && std::abs(norm(p-m)-r)<=1e-7*std::max(1.,r) && std::abs(dot(p-m,n))<=1e-7*std::max(1.,r)*std::sqrt(nn);
            if (cirkel) { x.soort="cirkel"; x.straal=r; }
        }
        uit.push_back(x);
    }
    return uit;
}

// ---------------------------------------------------------------- recepten voor andere delen van de API
ReceptUitkomst bouw_ops(const std::string& ops) {
    const std::string bank="[{\"naam\":\"lichaam\",\"ops\":["+ops+"]}]";
    wkern::BewRecept extra;
    wkern::VeegRecept veegop;
    auto maak=wkern::zoek_recept(bank,"lichaam",&extra,&veegop);
    eis(bool(maak),"recept onleesbaar");
    eis(!veegop,"veeg in een samengesteld recept");
    ReceptUitkomst u;
    auto t=std::make_shared<Toestand>();
    if (extra) if (auto m=wkern::bew::bouw_bewerking(extra())) {
        const double v=wkern::bew::afgerond(m->inhoud),a=wkern::bew::afgerond(m->opp);
        if (v==0 && a==0 && m->stukken.empty()) { u.leeg=true; return u; }
        eis(v>0 && a>0 && std::isfinite(v) && std::isfinite(a),"lege grens na bewerking");
        t->model=std::make_shared<const wkern::bew::Model>(std::move(*m));
        u.toestand=t;
        return u;
    }
    try {
        auto b=wkern::bouw_voor_export(maak());
        eis(b.genegeerd.empty(),b.genegeerd.empty()?"":"keuze overgeslagen: "+b.genegeerd.front().reden);
        t->brep=std::make_shared<const wkern::BRep>(std::move(b));
    } catch (const wkern::NietOndersteund& e) {
        // bouw_voor_export: de exacte grens heeft geen enkel vlak.
        if (std::string(e.what())=="leeg lichaam") { u.leeg=true; return u; }
        throw;
    }
    u.toestand=t;
    return u;
}

} // namespace concrete
