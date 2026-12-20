#include <cstring>
#include "lappen.h"
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <functional>
#include <chrono>
#include <cstdint>
#include <map>
#include <memory>
#include <optional>
#include <set>
#include <tuple>
#include "doosboom.h"
#include "exact_ligging.h"
#include "rolbal.h"
#include "wis.h"

namespace wkern::lappen {
using namespace nurbs;
using nurbs::Kromme;
using nurbs::Lus;
using nurbs::Lichaam;
using nurbs::Veld;
using vrij11::Lap;
using vrij11::Jet;
using vrij11::P;
using W=parameters::W;
namespace {
using Q2=std::array<double,2>;
constexpr double tau=6.283185307179586;

double getal(const W& w) { eis(w.soort=='#',"getal verwacht in lap"); return std::stod(w.s); }
P punt(const W& w) {
    eis(w.soort=='[' && w.a.size()==3,"punt met drie getallen verwacht");
    return {getal(w.a[0]),getal(w.a[1]),getal(w.a[2])};
}

// B-splinelap: {"graad": [p, q], "knopen": [[u...], [v...]], "polen": [[[x,y,z], ...], ...]}
// (ingeklemde knopenrijen op [0, 1], optioneel "gewichten": [[w, ...], ...]).
Lap splinelap(const W& w) {
    const W* g=w.veld("graad");
    const W* k=w.veld("knopen");
    const W* p=w.veld("polen");
    eis(g && g->soort=='[' && g->a.size()==2 && k && k->soort=='[' && k->a.size()==2 && p && p->soort=='[',
        "lap: graad, knopen en polen verwacht");
    Lap l;
    l.gu=int(getal(g->a[0])); l.gv=int(getal(g->a[1]));
    eis(l.gu>=1 && l.gu<=15 && l.gv>=1 && l.gv<=15,"lap: graad 1 tot 15");
    for (auto& x:k->a[0].a) l.ku.push_back(getal(x));
    for (auto& x:k->a[1].a) l.kv.push_back(getal(x));
    for (auto& rij:p->a) {
        auto& r=l.p.emplace_back();
        for (auto& q:rij.a) r.push_back(punt(q));
        eis(r.size()==l.p.front().size(),"lap: rijen van gelijke lengte verwacht");
    }
    eis(l.ku.size()==l.p.size()+l.gu+1 && l.kv.size()==l.p.front().size()+l.gv+1,"lap: knopen passen niet bij de polen");
    const W* gw=w.veld("gewichten");
    for (std::size_t i=0;i<l.p.size();++i) {
        l.w.emplace_back(l.p[i].size(),1.);
        if (gw) for (std::size_t j=0;j<l.p[i].size();++j) l.w[i][j]=getal(gw->a.at(i).a.at(j));
    }
    l.toets();
    return l;
}

Lap bezierlap(const W& w) {
    if (w.soort=='{') return splinelap(w);
    eis(w.soort=='[' && w.a.size()>=2 && w.a.size()<=16,"lap: 2 tot 16 rijen stuurpunten verwacht");
    Lap l;
    l.gu=int(w.a.size())-1;
    for (auto& rij:w.a) {
        eis(rij.soort=='[' && rij.a.size()>=2 && rij.a.size()<=16 && rij.a.size()==w.a[0].a.size(),
            "lap: rijen van gelijke lengte verwacht");
        auto& r=l.p.emplace_back();
        for (auto& q:rij.a) r.push_back(punt(q));
        l.w.emplace_back(rij.a.size(),1.);
    }
    l.gv=int(w.a[0].a.size())-1;
    l.ku.assign(l.gu+1,0.); l.ku.resize(2*(l.gu+1),1.);
    l.kv.assign(l.gv+1,0.); l.kv.resize(2*(l.gv+1),1.);
    l.toets();
    return l;
}

bool ontaard(const Kromme& k) {
    for (auto& p:k.p) if (norm(p-k.p.front())>1e-12) return false;
    return true;
}
// 1: dezelfde stuurpunten, -1: omgekeerd, 0: verschillend.
int vergelijk_rand(const Kromme& a,const Kromme& b) {
    if (a.p.size()!=b.p.size()) return 0;
    bool z=true,t=true;
    const auto n=a.p.size();
    for (std::size_t i=0;i<n;++i) {
        z=z && norm(a.p[i]-b.p[i])<=1e-12;
        t=t && norm(a.p[i]-b.p[n-1-i])<=1e-12;
    }
    return z?1:t?-1:0;
}

Lichaam schil(const std::vector<Lap>& laps,const std::vector<char>& om) {
    Lichaam g;
    for (std::size_t i=0;i<laps.size();++i) g.voeg(laps[i],om[i]);
    std::vector<int> heen(g.ribben.size()),terug(g.ribben.size());
    for (auto& v:g.velden) for (auto& l:v.lussen) for (int id:l) ++(id>0?heen:terug)[std::abs(id)-1];
    // Een vrije ribbe wordt door het sluitvlak tegengesteld doorlopen.
    std::vector<std::pair<std::size_t,bool>> vrij;
    for (std::size_t i=0;i<g.ribben.size();++i) {
        eis(heen[i]<=1 && terug[i]<=1,"rand gedeeld door meer dan twee lappen");
        if (heen[i]+terug[i]==1) vrij.push_back({i,terug[i]==1});
    }
    auto begin=[&](std::size_t k){auto& e=g.ribben[vrij[k].first]; return vrij[k].second?e.a:e.b;};
    auto eind=[&](std::size_t k){auto& e=g.ribben[vrij[k].first]; return vrij[k].second?e.b:e.a;};
    std::vector<bool> klaar(vrij.size());
    std::vector<Lus> kappen;
    for (std::size_t s=0;s<vrij.size();++s) if (!klaar[s]) {
        Lus lus;
        std::size_t k=s;
        while (true) {
            klaar[k]=true;
            auto& e=g.ribben[vrij[k].first];
            lus.push_back(vrij[k].second?e.kromme:keer(e.kromme));
            if (eind(k)==begin(s)) break;
            std::size_t volgende=vrij.size();
            for (std::size_t j=0;j<vrij.size();++j) if (!klaar[j] && begin(j)==eind(k)) { volgende=j; break; }
            eis(volgende<vrij.size(),"open randlus bij het naaien");
            k=volgende;
        }
        kappen.push_back(std::move(lus));
    }
    for (auto& lus:kappen) g.vlak(lus);
    g.toets();
    return g;
}

// Gerichte inhoud (1/3 van de flux van p), grof bemonsterd: alleen voor de zin van de schil.
double gerichte_inhoud(const Lichaam& g) {
    double v=0;
    for (auto& f:g.velden) {
        if (f.lap.gu) {
            double s=0;
            for (int i=0;i<24;++i) for (int j=0;j<24;++j) {
                Jet x=f.lap((i+.5)/24,(j+.5)/24);
                s+=dot(x.p,kruis(x.du,x.dv));
            }
            v+=(f.om?-1:1)*s/(24.*24*3);
        } else {
            P a{};
            for (auto& l:f.lussen) for (int id:l) {
                auto& k=g.ribben[std::abs(id)-1].kromme;
                for (int j=0;j<64;++j) {
                    double t0=j/64.,t1=(j+1)/64.;
                    if (id<0) { t0=1-t0; t1=1-t1; }
                    a=a+kruis(k(t0),k(t1))*.5;
                }
            }
            v+=dot(f.c,a)/3;
        }
    }
    return v;
}

int vakken(const Kromme& k) {
    int n=0;
    for (std::size_t i=1;i<k.k.size();++i) if (k.k[i]>k.k[i-1]) ++n;
    return n;
}

// Eén knoop invoegen, in homogene coördinaten.
Kromme voeg_knoop(const Kromme& k,double t) {
    const int g=k.g;
    const int n=int(k.p.size());
    int s=g;
    while (s<n-1 && k.k[s+1]<=t) ++s;
    Kromme r{g,{},{},{}};
    for (int i=0;i<=n;++i) {
        if (i<=s-g) { r.p.push_back(k.p[i]); r.w.push_back(k.w[i]); }
        else if (i<=s) {
            const double a=(t-k.k[i])/(k.k[i+g]-k.k[i]);
            const double w=(1-a)*k.w[i-1]+a*k.w[i];
            // Ten opzichte van de vorige pool: een coördinaat die beide polen delen blijft exact.
            r.p.push_back(k.p[i-1]+(k.p[i]-k.p[i-1])*(a*k.w[i]/w));
            r.w.push_back(w);
        } else { r.p.push_back(k.p[i-1]); r.w.push_back(k.w[i-1]); }
    }
    r.k=k.k;
    r.k.insert(r.k.begin()+s+1,t);
    return r;
}
std::pair<Kromme,Kromme> knip(Kromme k,double t) {
    eis(t>0 && t<1,"knip buiten de kromme");
    while (std::count(k.k.begin(),k.k.end(),t)<k.g) k=voeg_knoop(k,t);
    const int g=k.g;
    const int m=int(std::find(k.k.begin(),k.k.end(),t)-k.k.begin());
    const int c=m-1;
    Kromme a{g,{},{k.p.begin(),k.p.begin()+c+1},{k.w.begin(),k.w.begin()+c+1}};
    Kromme b{g,{},{k.p.begin()+c,k.p.end()},{k.w.begin()+c,k.w.end()}};
    for (int i=0;i<m;++i) a.k.push_back(k.k[i]/t);
    a.k.insert(a.k.end(),g+1,1.);
    b.k.assign(g+1,0.);
    for (std::size_t i=m+g;i<k.k.size();++i) b.k.push_back((k.k[i]-t)/(1-t));
    for (auto* x:{&a,&b}) { x->k.front()=0; x->k.back()=1; for (int i=0;i<=g;++i) { x->k[i]=0; x->k[x->k.size()-1-i]=1; } }
    return {a,b};
}

// ---------------------------------------------------------------- dragers en vlakken
// De drager van een vlak vlak geeft drie exacte punten (o, o + x, o + z x x) als zijn assen langs de
// coördinaatassen liggen; een schuine as (0,6; 0,8) is in double al afgerond, dan zijn de hoekpunten beter.
bool assen_exact(const Analytisch& a) {
    for (double c:{a.x.x,a.x.y,a.x.z,a.z.x,a.z.y,a.z.z}) if (c!=0 && c!=1 && c!=-1) return false;
    return true;
}
// Twee analytische dragers die hetzelfde oppervlak zijn (exact, gehele getallen; de voorstelling mag verschillen: een
// ander punt op de as, de as omgekeerd, een andere x-richting). Cilinder: gelijke straal, de assen op één lijn; bol:
// zelfde middelpunt en straal; torus: zelfde middelpunt, evenwijdige assen, gelijke stralen; kegel: alleen dezelfde
// voorstelling (top en tophoek liggen niet exact in de gegevens).
bool zelfde_oppervlak(const Analytisch& a,const Analytisch& b) {
    if (a.soort!=b.soort || a.r!=b.r) return false;
    const double za[3]={a.z.x,a.z.y,a.z.z},zb[3]={b.z.x,b.z.y,b.z.z};
    switch (a.soort) {
    case 1: {
        if (!exact::evenwijdig(za,zb)) return false;
        // o_b - o_a evenwijdig aan de as, exact op de coördinaten (het verschil zelf zou afronden).
        const auto g=exact::detail::geheel<9>({a.o.x,a.o.y,a.o.z,b.o.x,b.o.y,b.o.z,za[0],za[1],za[2]});
        const algebra::Geheel d[3]={g[3]-g[0],g[4]-g[1],g[5]-g[2]},z[3]={g[6],g[7],g[8]};
        return !exact::detail::kruis_kw(d,z).teken();
    }
    case 3: return a.o==b.o;
    case 4: return a.o==b.o && a.k==b.k && exact::evenwijdig(za,zb);
    case 2: return a.o==b.o && a.z==b.z && a.k==b.k;
    default: return false;
    }
}
// Dezelfde lap (graden, knopen, polen en gewichten precies gelijk).
bool zelfde_lap(const Lap& a,const Lap& b) {
    return a.gu==b.gu && a.gv==b.gv && a.ku==b.ku && a.kv==b.kv && a.p==b.p && a.w==b.w;
}
// Bernstein-basis met afgeleide, ook buiten [0,1]: een Bézierlap loopt als veelterm door.
void bernstein(int g,double t,double* b,double* d) {
    double c[16];
    c[0]=1;
    for (int i=1;i<=g;++i) c[i]=c[i-1]*(g-i+1)/i;
    double pt[16],ps[16];                 // dezelfde machten, één keer per exponent
    for (int i=0;i<=g;++i) { pt[i]=wis::pow(t,i); ps[i]=wis::pow(1-t,i); }
    for (int i=0;i<=g;++i) {
        b[i]=c[i]*pt[i]*ps[g-i];
        d[i]=c[i]*((i?i*pt[i-1]*ps[g-i]:0)-(g-i?(g-i)*pt[i]*ps[g-i-1]:0));
    }
}
struct Opp {
    bool vlak=false;
    Lap l;
    P c,x,y;
    mutable std::vector<P> rooster;  // de 13 x 13 beginpunten van startpunt(), één keer berekend
    bool bezier() const { return l.ku.size()==std::size_t(2*(l.gu+1)) && l.kv.size()==std::size_t(2*(l.gv+1)); }
    Jet operator()(double u,double v) const {
        if (vlak) return {c+x*u+y*v,x,y};
        if (!bezier()) return l(std::clamp(u,0.,1.),std::clamp(v,0.,1.));
        double bu[16],du[16],bv[16],dv[16];
        bernstein(l.gu,u,bu,du); bernstein(l.gv,v,bv,dv);
        P s,su,sv;
        double h=0,hu=0,hv=0;
        for (int i=0;i<=l.gu;++i) for (int j=0;j<=l.gv;++j) {
            const double w=l.w[i][j];
            s=s+l.p[i][j]*(w*bu[i]*bv[j]); su=su+l.p[i][j]*(w*du[i]*bv[j]); sv=sv+l.p[i][j]*(w*bu[i]*dv[j]);
            h+=w*bu[i]*bv[j]; hu+=w*du[i]*bv[j]; hv+=w*bu[i]*dv[j];
        }
        s=s/h;
        return {s,(su-s*hu)/h,(sv-s*hv)/h};
    }
};

void startpunt(const Opp& o,P p,double& u,double& v) {
    if (o.vlak) { u=dot(p-o.c,o.x); v=dot(p-o.c,o.y); return; }
    if (o.rooster.empty())
        for (int i=0;i<=12;++i) for (int j=0;j<=12;++j) o.rooster.push_back(o(i/12.,j/12.).p);
    double best=1e300;
    for (int i=0;i<=12;++i) for (int j=0;j<=12;++j) {
        const double d=norm(o.rooster[std::size_t(i*13+j)]-p);
        if (d<best) { best=d; u=i/12.; v=j/12.; }
    }
}
double projecteer(const Opp& o,P p,double& u,double& v) {
    if (o.vlak) { u=dot(p-o.c,o.x); v=dot(p-o.c,o.y); return std::abs(dot(p-o.c,kruis(o.x,o.y))); }
    // Klaar als de stap onder 1e-14 valt (de ruis van de stap zelf ligt rond 1e-16: met de vroegere
    // grens 1e-16 liep een derde van de projecties tot 60 stappen). Elke stap hangt alleen van (u, v)
    // af. Keert de toestand bitgelijk terug (een kringloop in de laatste bit), dan ligt de toestand na
    // de 60 stappen al vast: die wordt meteen genomen.
    double hu[61],hv[61];
    hu[0]=u; hv[0]=v;
    auto zelfde=[](double x,double y) { return std::memcmp(&x,&y,sizeof x)==0; };
    for (int i=0;i<60;++i) {
        Jet j=o(u,v);
        P r=p-j.p;
        const double a=dot(j.du,j.du),b=dot(j.du,j.dv),c=dot(j.dv,j.dv),d=a*c-b*b;
        if (!(d>1e-300)) break;
        const double e=dot(j.du,r),f=dot(j.dv,r);
        const double du=(c*e-b*f)/d,dv=(a*f-b*e)/d;
        const double u0=u,v0=v;
        u=std::clamp(u+du,-.3,1.3); v=std::clamp(v+dv,-.3,1.3);
        if (std::abs(du)+std::abs(dv)<1e-14) break;
        // Stilstand (ook tegen de grens): verdere stappen geven hetzelfde.
        if (u==u0 && v==v0) break;
        const int n=i+1;
        hu[n]=u; hv[n]=v;
        // Vergeleken met de drie vorige toestanden en met die na 1, 2, 4, 8, 16 en 32 stappen: een
        // kringloop wordt zo ook bij een lange periode gevonden, zonder alle paren te vergelijken.
        int s=-1;
        for (int q=n-2;q>=n-4 && q>=0 && s<0;--q) if (zelfde(u,hu[q]) && zelfde(v,hv[q])) s=q;
        for (int q=1;q<=32 && q<=n-5 && s<0;q*=2) if (zelfde(u,hu[q]) && zelfde(v,hv[q])) s=q;
        if (s>=0) {
            // x(m) = x(s + (m - s) mod (n - s)) voor m >= s.
            const int k=s+(60-s)%(n-s);
            u=hu[k]; v=hv[k];
            return norm(p-o(u,v).p);
        }
    }
    return norm(p-o(u,v).p);
}

// Projectie met een tweede kans: liep Newton vanaf het dichtste roosterpunt weg (bij een ontaarde zijde van de lap, een
// pool, is de eerste parameter daar onbepaald en de stap onbegrensd) of landde ze buiten de lap, dan opnieuw vanaf de
// acht dichtste roosterpunten; de kleinste afstand blijft (bij gelijke afstand een punt binnen de lap). Deterministisch;
// een geslaagde eerste projectie blijft ongewijzigd.
double projecteer_zeker(const Opp& o,P p,double& u,double& v) {
    startpunt(o,p,u,v);
    double d=projecteer(o,p,u,v);
    if (o.vlak) return d;
    auto binnen=[](double a,double b){ return a>=-1e-9 && a<=1+1e-9 && b>=-1e-9 && b<=1+1e-9; };
    const double klein=1e-12*(1+norm(p));
    if (d<=klein && binnen(u,v)) return d;
    std::vector<std::pair<double,int>> rij;
    for (int i=0;i<=12;++i) for (int j=0;j<=12;++j) rij.push_back({norm(o.rooster[std::size_t(i*13+j)]-p),i*13+j});
    std::stable_sort(rij.begin(),rij.end(),[](auto& a,auto& b){ return a.first<b.first; });
    for (std::size_t k=0;k<8 && k<rij.size();++k) {
        double a=(rij[k].second/13)/12.,b=(rij[k].second%13)/12.;
        const double e=projecteer(o,p,a,b);
        const bool beter=e<d-klein || (e<=d+klein && binnen(a,b) && !binnen(u,v));
        if (beter) { d=e; u=a; v=b; }
    }
    return d;
}

bool los3(const P& a,const P& b,const P& c,const P& r,P& x) {
    const double d=dot(a,kruis(b,c));
    if (!(std::abs(d)>1e-300)) return false;
    x={dot(r,kruis(b,c))/d,dot(a,kruis(r,c))/d,dot(a,kruis(b,r))/d};
    return true;
}
bool los4(double m[4][5],double x[4]) {
    for (int k=0;k<4;++k) {
        int p=k;
        for (int i=k+1;i<4;++i) if (std::abs(m[i][k])>std::abs(m[p][k])) p=i;
        if (!(std::abs(m[p][k])>1e-300)) return false;
        for (int j=0;j<5;++j) std::swap(m[k][j],m[p][j]);
        for (int i=k+1;i<4;++i) {
            const double f=m[i][k]/m[k][k];
            for (int j=k;j<5;++j) m[i][j]-=f*m[k][j];
        }
    }
    for (int k=3;k>=0;--k) {
        double s=m[k][4];
        for (int j=k+1;j<4;++j) s-=m[k][j]*x[j];
        x[k]=s/m[k][k];
    }
    return true;
}

bool in_veelhoek(const std::vector<std::vector<Q2>>& poly,Q2 q,double tol) {
    bool binnen=false;
    for (auto& l:poly) for (std::size_t i=0;i<l.size();++i) {
        const Q2 a=l[i],b=l[(i+1)%l.size()];
        const double ex=b[0]-a[0],ey=b[1]-a[1],L=ex*ex+ey*ey;
        const double t=L>0?std::clamp(((q[0]-a[0])*ex+(q[1]-a[1])*ey)/L,0.,1.):0.;
        const double dx=a[0]+t*ex-q[0],dy=a[1]+t*ey-q[1];
        if (tol>0 && dx*dx+dy*dy<=tol*tol) return true;
        if ((a[1]>q[1])!=(b[1]>q[1]) && q[0]<a[0]+(q[1]-a[1])*ex/ey) binnen=!binnen;
    }
    return binnen;
}

// Per lus van een veelhoek: de omhullende en de randen per strook in v (vakken op de hoogte), om
// in_veelhoek alleen de randen te laten toetsen die iets kunnen bijdragen (zelfde uitkomst).
struct Veelhoekindex {
    struct Lus { double x0,x1,y0,y1,h=1; std::vector<std::vector<std::uint32_t>> vak; };
    std::vector<Lus> lussen;
    explicit Veelhoekindex(const std::vector<std::vector<Q2>>& poly) {
        for (auto& l:poly) {
            Lus u{1e300,-1e300,1e300,-1e300};
            for (auto& q:l) { u.x0=std::min(u.x0,q[0]); u.x1=std::max(u.x1,q[0]); u.y0=std::min(u.y0,q[1]); u.y1=std::max(u.y1,q[1]); }
            const std::size_t n=l.size(),m=std::max<std::size_t>(1,std::min<std::size_t>(4096,n/4));
            u.h=(u.y1-u.y0)/double(m);
            u.vak.assign(m,{});
            for (std::size_t i=0;i<n;++i) {
                const Q2 a=l[i],b=l[(i+1)%n];
                for (std::size_t k=strook(u,std::min(a[1],b[1]));k<=strook(u,std::max(a[1],b[1]));++k)
                    u.vak[k].push_back(std::uint32_t(i));
            }
            lussen.push_back(std::move(u));
        }
    }
    static std::size_t strook(const Lus& u,double y) {
        if (!(u.h>0)) return 0;
        const double k=std::floor((y-u.y0)/u.h);
        return std::size_t(std::clamp(k,0.,double(u.vak.size()-1)));
    }
};
// Zoals in_veelhoek, met de index: een lus waar q (met tol en een marge voor afronding) buiten de omhullende
// ligt, draagt niets bij (geen rand binnen tol, en geen of een even aantal kruisingen); in een lus alleen
// de randen uit de stroken binnen tol van q (andere kruisen de lijn v = q niet en liggen verder dan tol).
bool in_veelhoek(const std::vector<std::vector<Q2>>& poly,const Veelhoekindex& ix,Q2 q,double tol) {
    bool binnen=false;
    for (std::size_t li=0;li<poly.size();++li) {
        auto& l=poly[li];
        auto& u=ix.lussen[li];
        const double marge=std::max(tol,0.)+1e-12*(1+std::abs(u.x0)+std::abs(u.x1)+std::abs(u.y0)+std::abs(u.y1));
        if (q[0]<u.x0-marge || q[0]>u.x1+marge || q[1]<u.y0-marge || q[1]>u.y1+marge) continue;
        const std::size_t k0=Veelhoekindex::strook(u,q[1]-marge),k1=Veelhoekindex::strook(u,q[1]+marge);
        const std::size_t n=l.size();
        std::vector<std::uint32_t> kandidaten;
        for (std::size_t k=k0;k<=k1;++k) kandidaten.insert(kandidaten.end(),u.vak[k].begin(),u.vak[k].end());
        if (k1>k0) {
            std::stable_sort(kandidaten.begin(),kandidaten.end());
            kandidaten.erase(std::unique(kandidaten.begin(),kandidaten.end()),kandidaten.end());
        }
        for (std::uint32_t i:kandidaten) {
            const Q2 a=l[i],b=l[(i+1)%n];
            const double ex=b[0]-a[0],ey=b[1]-a[1],L=ex*ex+ey*ey;
            const double t=L>0?std::clamp(((q[0]-a[0])*ex+(q[1]-a[1])*ey)/L,0.,1.):0.;
            const double dx=a[0]+t*ex-q[0],dy=a[1]+t*ey-q[1];
            if (tol>0 && dx*dx+dy*dy<=tol*tol) return true;
            if ((a[1]>q[1])!=(b[1]>q[1]) && q[0]<a[0]+(q[1]-a[1])*ex/ey) binnen=!binnen;
        }
    }
    return binnen;
}

struct Vl {
    int s=0;
    Id i=0;
    Opp o;
    bool om=false,volledig=false;
    std::vector<std::vector<int>> lussen;
    const Lichaam* g=nullptr;
    P lo,hi;
    double maat=1;
    Q2 q(double u,double v) const { return {u,om?-v:v}; }
    Q2 uv(Q2 x) const { return {x[0],om?-x[1]:x[1]}; }
    bool binnen(double u,double v,double tol) const {
        if (!o.vlak && (u<-tol || u>1+tol || v<-tol || v>1+tol)) return false;
        if (!o.vlak && volledig) return true;
        return binnen_q(q(u,v),tol*maat);
    }
    // Ligt q (kaartcoördinaten) in het vlak, of binnen tol van zijn rand? Getoetst tegen de echte randkrommen,
    // niet tegen de veelhoek van hun monsters: zie binnen_q.
    bool binnen_q(Q2 q,double tol) const;
    // Ligt q binnen tol van de echte rand (met de lenzen van binnen_q)?
    bool op_rand_q(Q2 q,double tol) const;
    // De randen in de parameterkaart en de dozen van de stukken van de drager: pas gemaakt als ze
    // nodig zijn (een vlak ver van het andere lichaam krijgt ze nooit).
    const std::vector<std::vector<Q2>>& poly() const;
    const doosboom::Boom& boom() const;
    doosboom::Doos doos() const { return {lo,hi}; }
private:
    // Per hoek van de veelhoek: de ribbe, de zin, de parameter op de ribbe en het hoeveelste stuk van de lus.
    struct Hoek { std::size_t rib; bool terug; double t; std::size_t stuk; };
    // De lens van een zijde: drie punten van de echte rand ertussen (op 1/4, 1/2, 3/4) en hun grootste afstand
    // tot de zijde. Pas berekend als een punt dicht bij die zijde getoetst wordt.
    struct Lens { bool klaar=false; std::array<Q2,3> m{}; double dev=0; };
    mutable std::vector<std::vector<Q2>> poly_;
    mutable std::vector<std::vector<Hoek>> hoek_;
    mutable std::vector<std::vector<Lens>> lens_;
    mutable std::vector<double> langst_; // langste zijde per lus
    mutable bool poly_klaar_=false;
    mutable std::shared_ptr<const doosboom::Boom> boom_;
    mutable std::shared_ptr<const Veelhoekindex> index_;
    Q2 beeld(P p,Q2 warm) const;
    double t_eind(std::size_t li,std::size_t i) const;
    const Lens& lens(std::size_t li,std::size_t i) const;
    std::pair<bool,double> verfijn(const Kromme& k,double t0,double t1,Q2 a,Q2 b,const std::array<Q2,3>* m,Q2 q,
                                   double tol,double klein,int diepte,int& budget) const;
};

std::vector<Q2> volg(const Vl& f,const Kromme& k,int n,bool terug) {
    std::vector<Q2> uit;
    double u=.5,v=.5;
    const double grens=1e-9*std::max(1e-9,norm(f.hi-f.lo));
    for (int j=0;j<=n;++j) {
        double t=double(j)/n;
        if (terug) t=1-t;
        const P p=k(t);
        if (!j) startpunt(f.o,p,u,v);
        const double afstand=projecteer(f.o,p,u,v);
        // Vanaf het vorige monster loopt Newton weg bij een ontaarde zijde van de lap (een pool of top: daar is de
        // eerste parameter onbepaald en de stap onbegrensd). Dan opnieuw vanaf het dichtste punt van het rooster.
        if (!f.o.vlak && afstand>grens) {
            double u2=.5,v2=.5;
            startpunt(f.o,p,u2,v2);
            if (projecteer(f.o,p,u2,v2)<afstand) { u=u2; v=v2; }
        }
        uit.push_back(f.q(u,v));
    }
    return uit;
}

const std::vector<std::vector<Q2>>& Vl::poly() const {
    if (poly_klaar_) return poly_;
    for (auto& l:lussen) {
        auto& p=poly_.emplace_back();
        auto& h=hoek_.emplace_back();
        std::size_t stuk=0;
        for (int id:l) {
            auto& k=g->ribben[std::abs(id)-1].kromme;
            const int n=std::max(32,16*vakken(k));
            auto rij=volg(*this,k,n,id<0);
            p.insert(p.end(),rij.begin(),rij.end()-1);
            for (int j=0;j<n;++j) h.push_back({std::size_t(std::abs(id)-1),id<0,id<0?1-double(j)/n:double(j)/n,stuk});
            ++stuk;
        }
        double langst=0;
        for (std::size_t i=0;i<p.size();++i) {
            const Q2 a=p[i],b=p[(i+1)%p.size()];
            langst=std::max(langst,wis::hypot(b[0]-a[0],b[1]-a[1]));
        }
        langst_.push_back(langst);
    }
    lens_.resize(poly_.size());
    for (std::size_t li=0;li<poly_.size();++li) lens_[li].resize(poly_[li].size());
    poly_klaar_=true;
    return poly_;
}

// Afstand van q tot de zijde a b, en kruist de halve rechte vanaf q naar rechts (+u) de zijde (zoals in_veelhoek)?
double afstand_zijde(Q2 q,Q2 a,Q2 b) {
    const double ex=b[0]-a[0],ey=b[1]-a[1],L=ex*ex+ey*ey;
    const double t=L>0?std::clamp(((q[0]-a[0])*ex+(q[1]-a[1])*ey)/L,0.,1.):0.;
    return wis::hypot(a[0]+t*ex-q[0],a[1]+t*ey-q[1]);
}
bool kruist_zijde(Q2 q,Q2 a,Q2 b) {
    return (a[1]>q[1])!=(b[1]>q[1]) && q[0]<a[0]+(q[1]-a[1])*(b[0]-a[0])/(b[1]-a[1]);
}

// Het beeld van een punt van een rand in de kaart, Newton vanaf een naburig kaartpunt (zoals volg()).
Q2 Vl::beeld(P p,Q2 warm) const {
    const Q2 w=uv(warm);
    double u=w[0],v=w[1];
    projecteer(o,p,u,v);
    return q(u,v);
}
// Parameter op de ribbe aan het einde van zijde i (het begin van de volgende zijde, of het einde van de ribbe).
double Vl::t_eind(std::size_t li,std::size_t i) const {
    const auto& h=hoek_[li];
    if (i+1<h.size() && h[i+1].stuk==h[i].stuk) return h[i+1].t;
    return h[i].terug?0.:1.;
}
const Vl::Lens& Vl::lens(std::size_t li,std::size_t i) const {
    Lens& L=lens_[li][i];
    if (L.klaar) return L;
    const auto& h=hoek_[li][i];
    const Kromme& k=g->ribben[h.rib].kromme;
    const double t0=h.t,t1=t_eind(li,i);
    const Q2 a=poly_[li][i],b=poly_[li][(i+1)%poly_[li].size()];
    for (int s=0;s<3;++s) {
        L.m[std::size_t(s)]=beeld(k(t0+(t1-t0)*(s+1)/4.),a);
        L.dev=std::max(L.dev,afstand_zijde(L.m[std::size_t(s)],a,b));
    }
    L.klaar=true;
    return L;
}
// De bijdrage van het stuk van de echte rand tussen t0 en t1 (koorde a b) aan de pariteit van de halve rechte
// vanaf q, en de afstand van q tot dat stuk. Ligt q buiten de lens tussen de koorde en de rand (verder van de
// koorde dan 1,5 keer de grootste afstand van drie randpunten ertot), dan kruist de halve rechte de rand en de
// koorde even vaak (samen een gesloten kromme waar q buiten ligt): de koorde telt. Anders in vier stukken.
std::pair<bool,double> Vl::verfijn(const Kromme& k,double t0,double t1,Q2 a,Q2 b,const std::array<Q2,3>* m0,Q2 q,
                                   double tol,double klein,int diepte,int& budget) const {
    const double d=afstand_zijde(q,a,b);
    std::array<Q2,3> m;
    double dev=0;
    for (int s=0;s<3;++s) {
        m[std::size_t(s)]=m0?(*m0)[std::size_t(s)]:beeld(k(t0+(t1-t0)*(s+1)/4.),a);
        dev=std::max(dev,afstand_zijde(m[std::size_t(s)],a,b));
    }
    // Een lens breder dan haar koorde is geen boog maar een sprong van de kaart (een rand over de zijde van een lap):
    // daar telt de veelhoek, zoals vroeger. Ook als het werk voor deze vraag op is (elk niveau kost drie projecties).
    const double koorde=wis::hypot(b[0]-a[0],b[1]-a[1]);
    if (diepte>=30 || !(t1!=t0) || dev<=klein || (tol>0 && 1.5*dev<=tol) || d>1.5*dev+tol+klein || dev>koorde ||
        --budget<0)
        return {kruist_zijde(q,a,b),d};
    const Q2 p[5]={a,m[0],m[1],m[2],b};
    bool kruis=false;
    double afstand=1e300;
    for (int s=0;s<4;++s) {
        const auto [x,y]=verfijn(k,t0+(t1-t0)*s/4.,t0+(t1-t0)*(s+1)/4.,p[s],p[s+1],nullptr,q,tol,klein,diepte+1,budget);
        kruis=kruis!=x;
        afstand=std::min(afstand,y);
    }
    return {kruis,afstand};
}
// Zoals in_veelhoek met de index, maar exact tegenover de echte rand: de veelhoek van de monsters wijkt bij een
// gebogen rand tot zijn pijl af (een cirkel in 64 stukken: 1,2e-3 van de straal), en een punt daartussen viel
// aan de verkeerde kant (een snijlijn die schuin van een cirkelrand vertrekt, kwam de vlakken niet in). Een zijde
// waar q dicht bij ligt (binnen de langste zijde van de lus) krijgt haar lens; ligt q erin, dan telt de echte
// rand (verfijnd tot q er buiten ligt of op de rand ligt). Zonder q in een lens: dezelfde uitkomst als de veelhoek.
bool Vl::binnen_q(Q2 q,double tol) const {
    const auto& p=poly();
    if (!index_) index_=std::make_shared<const Veelhoekindex>(p);
    const double klein=1e-13*(o.vlak?maat:1.);
    tol=std::max(tol,0.);
    bool binnen=false;
    int budget=256; // verfijningen per vraag (een gewone verfijning naar een punt op de rand kost er een paar tiental)
    for (std::size_t li=0;li<p.size();++li) {
        auto& l=p[li];
        auto& u=index_->lussen[li];
        const double band=tol+langst_[li];
        const double marge=band+1e-12*(1+std::abs(u.x0)+std::abs(u.x1)+std::abs(u.y0)+std::abs(u.y1));
        if (q[0]<u.x0-marge || q[0]>u.x1+marge || q[1]<u.y0-marge || q[1]>u.y1+marge) continue;
        const std::size_t k0=Veelhoekindex::strook(u,q[1]-marge),k1=Veelhoekindex::strook(u,q[1]+marge);
        const std::size_t n=l.size();
        std::vector<std::uint32_t> kandidaten;
        for (std::size_t k=k0;k<=k1;++k) kandidaten.insert(kandidaten.end(),u.vak[k].begin(),u.vak[k].end());
        if (k1>k0) {
            std::stable_sort(kandidaten.begin(),kandidaten.end());
            kandidaten.erase(std::unique(kandidaten.begin(),kandidaten.end()),kandidaten.end());
        }
        for (std::uint32_t i:kandidaten) {
            const Q2 a=l[i],b=l[(i+1)%n];
            const double d=afstand_zijde(q,a,b);
            if (d<=band) {
                const Lens& L=lens(li,i);
                if (L.dev>klein && L.dev<=wis::hypot(b[0]-a[0],b[1]-a[1]) && d<=1.5*L.dev+tol+klein) {
                    const auto& h=hoek_[li][i];
                    const auto [kruis,afstand]=verfijn(g->ribben[h.rib].kromme,h.t,t_eind(li,i),a,b,&L.m,q,tol,klein,0,budget);
                    if (tol>0 && afstand<=tol) return true;
                    if (kruis) binnen=!binnen;
                    continue;
                }
            }
            if (tol>0 && d<=tol) return true;
            if (kruist_zijde(q,a,b)) binnen=!binnen;
        }
    }
    return binnen;
}

bool Vl::op_rand_q(Q2 q,double tol) const {
    const auto& p=poly();
    if (!index_) index_=std::make_shared<const Veelhoekindex>(p);
    const double klein=1e-13*(o.vlak?maat:1.);
    int budget=256;
    for (std::size_t li=0;li<p.size();++li) {
        auto& l=p[li];
        const std::size_t n=l.size();
        for (std::size_t i=0;i<n;++i) {
            const Q2 a=l[i],b=l[(i+1)%n];
            const double d=afstand_zijde(q,a,b);
            if (d<=tol) return true;
            if (d>tol+langst_[li]) continue;
            const Lens& L=lens(li,i);
            if (L.dev>klein && L.dev<=wis::hypot(b[0]-a[0],b[1]-a[1]) && d<=1.5*L.dev+tol+klein) {
                const auto& h=hoek_[li][i];
                const auto [kruis,afstand]=verfijn(g->ribben[h.rib].kromme,h.t,t_eind(li,i),a,b,&L.m,q,tol,klein,0,budget);
                (void)kruis;
                if (afstand<=tol) return true;
            }
        }
    }
    return false;
}

// Een B-splinelap met de knopen tu en tv erbij (in homogene coördinaten, de vorm blijft).
Lap voeg_knopen_in(const Lap& l,const Rij& tu,const Rij& tv) {
    Lap r=l;
    if (!tu.empty()) {
        r.p.clear(); r.w.clear();
        for (std::size_t j=0;j<l.p[0].size();++j) {
            Kromme k{l.gu,l.ku,{},{}};
            for (std::size_t i=0;i<l.p.size();++i) { k.p.push_back(l.p[i][j]); k.w.push_back(l.w[i][j]); }
            for (double t:tu) k=voeg_knoop(k,t);
            if (r.p.empty()) { r.p.resize(k.p.size()); r.w.resize(k.p.size()); r.ku=k.k; }
            for (std::size_t i=0;i<k.p.size();++i) { r.p[i].push_back(k.p[i]); r.w[i].push_back(k.w[i]); }
        }
    }
    if (!tv.empty()) {
        for (std::size_t i=0;i<r.p.size();++i) {
            Kromme k{r.gv,l.kv,r.p[i],r.w[i]};
            for (double t:tv) k=voeg_knoop(k,t);
            r.p[i]=k.p; r.w[i]=k.w;
            if (i+1==r.p.size()) r.kv=k.k;
        }
    }
    return r;
}

// De dozen van de stukken van een lap: knopen ingevoegd tot minstens zestien vakken per richting;
// het stuk boven een vak ligt in de convexe omhulling van zijn (gu+1) x (gv+1) polen (bij
// positieve gewichten). Anders één doos om alle polen.
std::vector<doosboom::Doos> lapdozen(const Lap& l) {
    bool positief=true;
    for (auto& rij:l.w) for (double w:rij) positief=positief && w>0;
    doosboom::Doos alles;
    for (auto& rij:l.p) for (P p:rij) alles.neem(p);
    if (!positief) return {alles};
    constexpr int N=16;
    auto nieuw=[&](const Rij& k) {
        Rij t;
        for (int i=1;i<N;++i) {
            const double x=double(i)/N;
            if (std::find(k.begin(),k.end(),x)==k.end()) t.push_back(x);
        }
        return t;
    };
    const Lap f=voeg_knopen_in(l,nieuw(l.ku),nieuw(l.kv));
    std::vector<doosboom::Doos> uit;
    const int nu=int(f.p.size()),nv=int(f.p[0].size());
    for (int a=f.gu;a<nu;++a) if (f.ku[a]<f.ku[a+1])
        for (int b=f.gv;b<nv;++b) if (f.kv[b]<f.kv[b+1]) {
            doosboom::Doos d;
            for (int i=a-f.gu;i<=a;++i) for (int j=b-f.gv;j<=b;++j) d.neem(f.p[i][j]);
            uit.push_back(d);
        }
    if (uit.empty()) uit.push_back(alles);
    return uit;
}

// De boom van een lap hangt alleen van de lap af. Een lap komt in opeenvolgende bewerkingen vaak
// ongewijzigd terug (de route rond leest het lichaam na elke bewerking uit zijn eigen STEP: bitgelijk),
// dus worden de bomen per lap onthouden (gevonden op een hash, vergeleken op de volle inhoud).
std::shared_ptr<const doosboom::Boom> lapboom(const Lap& l) {
    struct Item { Lap lap; std::shared_ptr<const doosboom::Boom> boom; };
    thread_local std::map<std::uint64_t,std::vector<Item>> geheugen;
    thread_local std::size_t aantal=0;
    std::uint64_t h=1469598103934665603ULL;
    auto neem=[&](const void* d,std::size_t n) {
        const auto* b=static_cast<const unsigned char*>(d);
        for (std::size_t i=0;i<n;++i) { h^=b[i]; h*=1099511628211ULL; }
    };
    neem(&l.gu,sizeof l.gu); neem(&l.gv,sizeof l.gv);
    neem(l.ku.data(),l.ku.size()*sizeof(double)); neem(l.kv.data(),l.kv.size()*sizeof(double));
    for (auto& rij:l.p) neem(rij.data(),rij.size()*sizeof(P));
    for (auto& rij:l.w) neem(rij.data(),rij.size()*sizeof(double));
    auto bits_gelijk=[](const auto& a,const auto& b) {
        return a.size()==b.size() && (a.empty() || std::memcmp(a.data(),b.data(),a.size()*sizeof a[0])==0);
    };
    auto gelijk=[&](const Lap& a) {
        if (a.gu!=l.gu || a.gv!=l.gv || !bits_gelijk(a.ku,l.ku) || !bits_gelijk(a.kv,l.kv) ||
            a.p.size()!=l.p.size() || a.w.size()!=l.w.size()) return false;
        for (std::size_t i=0;i<a.p.size();++i) if (!bits_gelijk(a.p[i],l.p[i])) return false;
        for (std::size_t i=0;i<a.w.size();++i) if (!bits_gelijk(a.w[i],l.w[i])) return false;
        return true;
    };
    auto& lijst=geheugen[h];
    for (auto& x:lijst) if (gelijk(x.lap)) return x.boom;
    auto boom=std::make_shared<const doosboom::Boom>(lapdozen(l));
    if (aantal>=4096) { geheugen.clear(); aantal=0; }
    geheugen[h].push_back({l,boom});
    ++aantal;
    return boom;
}

const doosboom::Boom& Vl::boom() const {
    if (!boom_) boom_=o.vlak?std::make_shared<const doosboom::Boom>(std::vector<doosboom::Doos>{doos()}):lapboom(o.l);
    return *boom_;
}

std::vector<Vl> lees_vlakken(const Lichaam& g,int s) {
    std::vector<Vl> uit;
    for (Id i=0;i<g.velden.size();++i) {
        auto& v=g.velden[i];
        eis(!v.straal,"cilindervlak in vereniging van vrije vormen niet ondersteund");
        Vl f;
        f.s=s; f.i=i; f.lussen=v.lussen; f.om=v.om; f.volledig=v.volledig; f.g=&g;
        f.lo={1e300,1e300,1e300}; f.hi=f.lo*-1;
        auto neem=[&](P p) {
            f.lo={std::min(f.lo.x,p.x),std::min(f.lo.y,p.y),std::min(f.lo.z,p.z)};
            f.hi={std::max(f.hi.x,p.x),std::max(f.hi.y,p.y),std::max(f.hi.z,p.z)};
        };
        if (v.lap.gu) {
            f.o.l=v.lap;
            for (auto& rij:v.lap.p) for (P p:rij) neem(p);
        } else {
            f.o.vlak=true; f.om=false; f.o.c=v.c;
            const P n=v.n,a=std::abs(n.x)<.9?P{1,0,0}:P{0,1,0};
            f.o.x=kruis(a,n); f.o.x=f.o.x/norm(f.o.x); f.o.y=kruis(n,f.o.x);
        }
        for (auto& l:v.lussen) for (int id:l) for (P p:g.ribben[std::abs(id)-1].kromme.p) neem(p);
        if (f.o.vlak) f.maat=std::max(1e-9,norm(f.hi-f.lo));
        uit.push_back(std::move(f));
    }
    return uit;
}

bool overlap(const Vl& a,const Vl& b,double marge) {
    return a.lo.x<=b.hi.x+marge && b.lo.x<=a.hi.x+marge && a.lo.y<=b.hi.y+marge && b.lo.y<=a.hi.y+marge &&
           a.lo.z<=b.hi.z+marge && b.lo.z<=a.hi.z+marge;
}

// ---------------------------------------------------------------- snijden
struct Treffer { double t,u,v; P p; };

std::vector<Treffer> kromme_op_vlak(const Kromme& k,const Vl& f,double schaal) {
    std::vector<Treffer> uit;
    const int n=std::max(96,48*vakken(k));
    auto newton=[&](double t,double u,double v)->std::optional<Treffer> {
        for (int i=0;i<60;++i) {
            auto [p,dp]=k.raak(std::clamp(t,0.,1.));
            Jet s=f.o(u,v);
            const P F=s.p-p;
            if (norm(F)<1e-15*schaal) break;
            P x;
            if (!los3(dp,s.du*-1,s.dv*-1,F,x)) return std::nullopt;
            const double t0=t,u0=u,v0=v;
            t+=x.x; u+=x.y; v+=x.z;
            if (!(std::abs(t)<10 && (f.o.vlak || (std::abs(u)<10 && std::abs(v)<10)))) return std::nullopt;
            if (t==t0 && u==u0 && v==v0) break;
        }
        if (norm(k(std::clamp(t,0.,1.))-f.o(u,v).p)>1e-11*schaal || t<-1e-12 || t>1+1e-12 || !f.binnen(u,v,1e-9))
            return std::nullopt;
        t=std::clamp(t,0.,1.);
        return Treffer{t,u,v,k(t)};
    };
    // Newton vanuit elk monster; een wortel telt alleen vanuit een naburig monster. Een monster
    // ver buiten de omhullende dozen van de stukken van de drager wordt niet geprojecteerd.
    const auto& boom=f.boom();
    double u=.5,v=.5;
    bool warm=false;
    for (int j=0;j<=n;++j) {
        const double t=double(j)/n;
        const P p=k(t);
        const double stap=norm(k(std::min(1.,t+1./n))-k(std::max(0.,t-1./n)));
        const double m=4*stap+1e-9*schaal;
        if (!boom.bij(p,m)) {
            warm=false;
            continue;
        }
        if (!warm) { startpunt(f.o,p,u,v); warm=true; }
        double afstand=projecteer(f.o,p,u,v);
        if (afstand>.2*schaal) { startpunt(f.o,p,u,v); afstand=projecteer(f.o,p,u,v); }
        if (afstand>4*stap+1e-9*schaal) continue;
        auto x=f.o.vlak?newton(t,u,v):newton(t,std::clamp(u,0.,1.),std::clamp(v,0.,1.));
        if (x && std::abs(x->t-t)<=1.5/n) uit.push_back(*x);
        // Een eindpunt dat op de drager ligt, ook zonder snijden (raakpunt).
        if ((j==0 || j==n) && afstand<1e-10*schaal && f.binnen(u,v,1e-9)) uit.push_back({t,u,v,p});
    }
    std::stable_sort(uit.begin(),uit.end(),[](auto& a,auto& b){return a.t<b.t;});
    // Raakt een eindpunt de drager, dan geeft afrondruis vlak ernaast schijnbare tekenwissels.
    std::vector<Treffer> eind;
    for (auto& x:uit) if (x.t==0 || x.t==1) eind.push_back(x);
    std::vector<Treffer> uniek;
    for (auto& x:uit) {
        bool weg=!uniek.empty() && norm(x.p-uniek.back().p)<=1e-9*schaal;
        if (x.t!=0 && x.t!=1) for (auto& e:eind) weg=weg || norm(x.p-e.p)<=1e-5*schaal;
        if (!weg) uniek.push_back(x);
    }
    return uniek;
}

// Ligt p op de kromme? Geeft de parameter of niets.
std::optional<double> op_kromme(const Kromme& k,P p,double tol) {
    const int n=std::max(64,32*vakken(k));
    int beste=0;
    double d=1e300;
    for (int j=0;j<=n;++j) { const double e=norm(k(double(j)/n)-p); if (e<d) { d=e; beste=j; } }
    double t=double(beste)/n;
    for (int i=0;i<50;++i) {
        auto [q,dq]=k.raak(t);
        const double l=dot(dq,dq);
        if (!(l>0)) break;
        const double dt=dot(p-q,dq)/l;
        t=std::clamp(t+dt,0.,1.);
        if (std::abs(dt)<1e-16) break;
    }
    if (norm(k(t)-p)>tol) return std::nullopt;
    return t;
}

// Kruisingen van twee krommen in één vlak met normaal n: (t1, t2) per snijpunt, en waar een eindpunt
// van de ene op de andere ligt. Bemonsterd in het vlak, daarna Newton op beide parameters.
std::vector<std::pair<double,double>> kruisingen(const Kromme& k1,const Kromme& k2,P n,double tol) {
    const P a=std::abs(n.x)<.9?P{1,0,0}:P{0,1,0};
    P ex=kruis(a,n);
    ex=ex/norm(ex);
    const P ey=kruis(n,ex)/norm(n);
    auto twee=[&](P p) { return Q2{dot(p,ex),dot(p,ey)}; };
    const int n1=std::max(64,32*vakken(k1)),n2=std::max(64,32*vakken(k2));
    std::vector<Q2> m1(n1+1),m2(n2+1);
    for (int i=0;i<=n1;++i) m1[i]=twee(k1(double(i)/n1));
    for (int j=0;j<=n2;++j) m2[j]=twee(k2(double(j)/n2));
    std::vector<std::pair<double,double>> uit;
    auto neem=[&](double t1,double t2) {
        for (auto& x:uit) if (norm(k1(x.first)-k1(t1))<=tol) return;
        uit.push_back({t1,t2});
    };
    auto newton=[&](double t1,double t2) {
        for (int it=0;it<60;++it) {
            auto [p1,d1]=k1.raak(std::clamp(t1,0.,1.));
            auto [p2,d2]=k2.raak(std::clamp(t2,0.,1.));
            const P F=p1-p2;
            const double a11=dot(d1,ex),a12=-dot(d2,ex),a21=dot(d1,ey),a22=-dot(d2,ey),det=a11*a22-a12*a21;
            if (!(std::abs(det)>1e-300)) return;
            const double f1=-dot(F,ex),f2=-dot(F,ey);
            const double o1=t1,o2=t2;
            t1+=(f1*a22-a12*f2)/det; t2+=(a11*f2-a21*f1)/det;
            if (!(t1>-.5 && t1<1.5 && t2>-.5 && t2<1.5)) return;
            if (t1==o1 && t2==o2) break;
        }
        if (t1<-1e-12 || t1>1+1e-12 || t2<-1e-12 || t2>1+1e-12) return;
        t1=std::clamp(t1,0.,1.); t2=std::clamp(t2,0.,1.);
        if (!(norm(k1(t1)-k2(t2))<=tol)) return;
        // Binnen een samenvallend stuk (twee bogen op dezelfde cirkel, de gedeelde rand van samenvallende vlakken: k1
        // ligt aan beide kanten van t1 op k2) is er geen kruising; de monsters kruisen elkaar daar overal. De einden
        // van zo'n stuk zijn eindpunten van een van beide krommen (hieronder, eerst).
        const double h=.5/n1;
        if (op_kromme(k2,k1(std::max(0.,t1-h)),tol) && op_kromme(k2,k1(std::min(1.,t1+h)),tol)) return;
        neem(t1,t2);
    };
    for (int e=0;e<2;++e) {
        if (auto t=op_kromme(k2,k1(e),tol)) neem(e,*t);
        if (auto t=op_kromme(k1,k2(e),tol)) neem(*t,e);
    }
    for (int i=0;i<n1;++i) for (int j=0;j<n2;++j) {
        const Q2 p=m1[i],r={m1[i+1][0]-p[0],m1[i+1][1]-p[1]},q=m2[j],s={m2[j+1][0]-q[0],m2[j+1][1]-q[1]};
        const double d=r[0]*s[1]-r[1]*s[0];
        if (!(std::abs(d)>1e-300)) continue;
        const double w0=q[0]-p[0],w1=q[1]-p[1];
        const double u=(w0*s[1]-w1*s[0])/d,v=(w0*r[1]-w1*r[0])/d;
        if (u>-.25 && u<1.25 && v>-.25 && v<1.25) newton((i+std::clamp(u,0.,1.))/n1,(j+std::clamp(v,0.,1.))/n2);
    }
    return uit;
}

// Kruisingen van twee krommen op hetzelfde oppervlak (de drager van f): bemonsterd in de kaart van f, daarna Newton
// in de ruimte op beide parameters (kleinste kwadraten; de krommen liggen op één oppervlak en kruisen elkaar dwars),
// en de eindpunten van de ene op de andere (eerst: die zijn exact). Binnen een samenvallend stuk geen punten.
std::vector<std::pair<double,double>> kruisingen_op(const Vl& f,const Kromme& k1,const Kromme& k2,double tol,bool samenvallend) {
    const int n1=std::max(64,32*vakken(k1)),n2=std::max(64,32*vakken(k2));
    const auto m1=volg(f,k1,n1,false),m2=volg(f,k2,n2,false);
    std::vector<std::pair<double,double>> uit;
    auto neem=[&](double t1,double t2) {
        for (auto& x:uit) if (norm(k1(x.first)-k1(t1))<=tol) return;
        uit.push_back({t1,t2});
    };
    auto newton=[&](double t1,double t2) {
        for (int it=0;it<60;++it) {
            auto [p1,d1]=k1.raak(std::clamp(t1,0.,1.));
            auto [p2,d2]=k2.raak(std::clamp(t2,0.,1.));
            const P F=p1-p2;
            const double a11=dot(d1,d1),a12=-dot(d1,d2),a22=dot(d2,d2),det=a11*a22-a12*a12;
            if (!(std::abs(det)>1e-300)) return;
            const double b1=-dot(d1,F),b2=dot(d2,F);
            const double o1=t1,o2=t2;
            t1+=(b1*a22-a12*b2)/det; t2+=(a11*b2-a12*b1)/det;
            if (!(t1>-.5 && t1<1.5 && t2>-.5 && t2<1.5)) return;
            if (t1==o1 && t2==o2) break;
        }
        if (t1<-1e-12 || t1>1+1e-12 || t2<-1e-12 || t2>1+1e-12) return;
        t1=std::clamp(t1,0.,1.); t2=std::clamp(t2,0.,1.);
        if (!(norm(k1(t1)-k2(t2))<=tol)) return;
        // Binnen een samenvallend stuk (de gedeelde rand van twee partners op een cilinder: k1 ligt aan beide kanten
        // van t1 op k2) is er geen kruising; de monsters van beide krommen kruisen elkaar daar overal. De einden van
        // zo'n stuk zijn eindpunten van een van beide krommen (hierboven). Alleen op een cilinder (samenvallend): op
        // een bol bleek het de indeling van samenvallende bollen te breken (ontaarding c22).
        const double h=.5/n1;
        if (samenvallend && op_kromme(k2,k1(std::max(0.,t1-h)),tol) && op_kromme(k2,k1(std::min(1.,t1+h)),tol)) return;
        neem(t1,t2);
    };
    for (int e=0;e<2;++e) {
        if (auto t=op_kromme(k2,k1(e),tol)) neem(e,*t);
        if (auto t=op_kromme(k1,k2(e),tol)) neem(*t,e);
    }
    for (int i=0;i<n1;++i) for (int j=0;j<n2;++j) {
        const Q2 p=m1[std::size_t(i)],r={m1[std::size_t(i+1)][0]-p[0],m1[std::size_t(i+1)][1]-p[1]};
        const Q2 q=m2[std::size_t(j)],s={m2[std::size_t(j+1)][0]-q[0],m2[std::size_t(j+1)][1]-q[1]};
        const double d=r[0]*s[1]-r[1]*s[0];
        if (!(std::abs(d)>1e-300)) continue;
        const double w0=q[0]-p[0],w1=q[1]-p[1];
        const double u=(w0*s[1]-w1*s[0])/d,v=(w0*r[1]-w1*r[0])/d;
        if (u>-.25 && u<1.25 && v>-.25 && v<1.25) newton((i+std::clamp(u,0.,1.))/n1,(j+std::clamp(v,0.,1.))/n2);
    }
    return uit;
}

struct Knopen {
    std::vector<P> p;
    double tol;
    Id id(P q) {
        for (Id i=0;i<p.size();++i) if (norm(p[i]-q)<=tol) return i;
        p.push_back(q);
        return Id(p.size()-1);
    }
};

struct Punt4 { P p; double u,v,s,r; P t; };
struct Lijn {
    Id va=0,vb=0;
    std::size_t fa=0,fb=0;  // vlak van A en van B
    std::vector<Punt4> p;
    Kromme k;
    bool enkel=false;       // alleen een koorde van fa: een rand van fb die in het vlak fa ligt
};

struct Paar {
    const Vl& a;
    const Vl& b;
    double schaal;
    bool zelfde(double& u,double& v,double& s,double& r,P Q,P T) const {
        for (int i=0;i<60;++i) {
            Jet A=a.o(u,v),B=b.o(s,r);
            const P F=A.p-B.p;
            const double g=dot(A.p-Q,T);
            if (norm(F)<1e-15*schaal && std::abs(g)<1e-15*schaal) return true;
            double m[4][5]={{A.du.x,A.dv.x,-B.du.x,-B.dv.x,-F.x},{A.du.y,A.dv.y,-B.du.y,-B.dv.y,-F.y},
                            {A.du.z,A.dv.z,-B.du.z,-B.dv.z,-F.z},{dot(T,A.du),dot(T,A.dv),0,0,-g}};
            double x[4];
            if (!los4(m,x)) return false;
            const double u0=u,v0=v,s0=s,r0=r;
            u+=x[0]; v+=x[1]; s+=x[2]; r+=x[3];
            // Een vlak vlak heeft parameters in mm; alleen lapparameters zijn begrensd.
            if (!((a.o.vlak || (std::abs(u)<10 && std::abs(v)<10)) && (b.o.vlak || (std::abs(s)<10 && std::abs(r)<10))))
                return false;
            if (u==u0 && v==v0 && s==s0 && r==r0) break;
        }
        Jet A=a.o(u,v),B=b.o(s,r);
        return norm(A.p-B.p)<1e-12*schaal && std::abs(dot(A.p-Q,T))<1e-11*schaal;
    }
    P raak(double u,double v,double s,double r) const {
        Jet A=a.o(u,v),B=b.o(s,r);
        P t=kruis(kruis(A.du,A.dv),kruis(B.du,B.dv));
        const double l=norm(t);
        eis(l>1e-14,"rakende dragers langs een snijlijn");
        return t/l;
    }
};

// Marcheer vanaf een randpunt tot het volgende. Leeg als de lijn de vlakken niet in gaat.
std::optional<Lijn> marcheer(const Paar& pr,const Punt4& start,const std::vector<Punt4>& doelen,
                             std::vector<bool>& bezet,std::size_t zelf,double stap0) {
    auto binnen=[&](const Punt4& x,double tol){return pr.a.binnen(x.u,x.v,tol) && pr.b.binnen(x.s,x.r,tol);};
    Punt4 h=start;
    h.t=pr.raak(h.u,h.v,h.s,h.r);
    int richting=0;
    for (int z:{1,-1}) {
        Punt4 x=h;
        const P T=h.t*double(z);
        if (!pr.zelfde(x.u,x.v,x.s,x.r,h.p+T*(stap0*.05),T)) continue;
        if (binnen(x,0)) { richting=z; break; }
    }
    if (!richting) return std::nullopt;
    h.t=h.t*double(richting);
    Lijn lijn;
    lijn.p.push_back(h);
    double stap=stap0;
    for (int n=0;n<200000;++n) {
        // Een doel vlak voor ons sluit de lijn exact af.
        std::size_t beste=doelen.size();
        double afstand=1e300;
        for (std::size_t j=0;j<doelen.size();++j) if (j!=zelf && !bezet[j]) {
            const double d=norm(doelen[j].p-h.p);
            if (d<=stap*1.01 && dot(doelen[j].p-h.p,h.t)>0 && d<afstand) { afstand=d; beste=j; }
        }
        if (beste<doelen.size()) {
            Punt4 e=doelen[beste];
            e.t=pr.raak(e.u,e.v,e.s,e.r);
            if (dot(e.t,h.t)<0) e.t=e.t*-1.;
            lijn.p.push_back(e);
            bezet[beste]=true;
            return lijn;
        }
        Punt4 x=h;
        if (!pr.zelfde(x.u,x.v,x.s,x.r,h.p+h.t*stap,h.t)) {
            stap/=2;
            eis(stap>1e-9*pr.schaal,"snijlijn: marcheren convergeert niet");
            continue;
        }
        x.p=pr.a.o(x.u,x.v).p;
        x.t=pr.raak(x.u,x.v,x.s,x.r);
        if (dot(x.t,h.t)<0) x.t=x.t*-1.;
        if (dot(x.t,h.t)<wis::cos(.06)) {
            stap/=2;
            eis(stap>1e-9*pr.schaal,"snijlijn: te sterke kromming");
            continue;
        }
        if (!binnen(x,1e-12)) {
            stap/=2;
            if (!(stap>1e-9*pr.schaal) && omgeving_gezet("WKERN_ROND_SPOOR")) {
                std::fprintf(stderr,"marcheren: verlaat de vlakken bij (%.17g,%.17g,%.17g) na %zu punten, a %d (%g,%g) b %d (%g,%g); doelen:",
                             h.p.x,h.p.y,h.p.z,lijn.p.size(),int(pr.a.binnen(x.u,x.v,1e-12)),x.u,x.v,int(pr.b.binnen(x.s,x.r,1e-12)),x.s,x.r);
                for (std::size_t j=0;j<doelen.size();++j) std::fprintf(stderr," (%g,%g,%g)%s",doelen[j].p.x,doelen[j].p.y,doelen[j].p.z,bezet[j]?"*":"");
                std::fprintf(stderr,"\n");
            }
            eis(stap>1e-9*pr.schaal,"snijlijn verlaat de vlakken buiten een bekend randpunt");
            continue;
        }
        lijn.p.push_back(x);
        h=x;
        stap=std::min(stap*1.5,stap0);
    }
    throw NietOndersteund("snijlijn: te veel stappen");
}

// Hermite-stukken met de echte raakrichting; verfijn tot het midden op beide dragers ligt.
// Lengte van de raakarmen van een Hermite-stuk met koorde L en eenheidsraaklijnen ta, tb: die van de
// cirkelboog door beide eindpunten met die raaklijnen (L/3 voor een recht stuk). Een stuk volgt dan
// een kromme met traag veranderende kromming tot op de zesde orde in plaats van de vierde.
double arm(P ta,P tb,double L) {
    const double c=std::clamp(dot(ta,tb),-1.,1.);
    return 2*L/(3*(1+std::sqrt((1+c)/2)));
}

// Volgt het Hermite-stuk van p[i] naar p[k] (met de echte raakrichtingen) de marspunten ertussen
// binnen tol? Elk tussenpunt tegen het dichtste punt van het stuk (Newton vanaf de booglengte).
bool volgt(const std::vector<Punt4>& p,std::size_t i,std::size_t k,double tol) {
    const P a=p[i].p,b=p[k].p;
    const double L=norm(b-a);
    if (!(L>0) || dot(p[i].t,p[k].t)<wis::cos(.5)) return false;
    const double al=arm(p[i].t,p[k].t,L);
    const P c1=a+p[i].t*al,c2=b-p[k].t*al;
    auto h=[&](double s){ const double r=1-s; return a*(r*r*r)+c1*(3*r*r*s)+c2*(3*r*s*s)+b*(s*s*s); };
    auto dh=[&](double s){ const double r=1-s; return (c1-a)*(3*r*r)+(c2-c1)*(6*r*s)+(b-c2)*(3*s*s); };
    auto ddh=[&](double s){ return (c2-c1*2.+a)*(6*(1-s))+(b-c2*2.+c1)*(6*s); };
    double totaal=0;
    for (std::size_t m=i;m<k;++m) totaal+=norm(p[m+1].p-p[m].p);
    double l=0;
    for (std::size_t m=i+1;m<k;++m) {
        l+=norm(p[m].p-p[m-1].p);
        double s=l/totaal;
        for (int it=0;it<8;++it) {
            const P e=h(s)-p[m].p,d=dh(s);
            const double f=dot(e,d),df=dot(d,d)+dot(e,ddh(s));
            if (!(df>0)) break;
            s=std::clamp(s-f/df,0.,1.);
        }
        if (norm(h(s)-p[m].p)>tol) return false;
    }
    return true;
}

Kromme pas(const Paar& pr,std::vector<Punt4> p) {
    const double tol=1e-10*pr.schaal;
    // Marspunten die een langer stuk niet nodig heeft vallen weg (de mars zet een punt per kleine
    // stap; elk vak van de rand kost later bij het meten en snijden). De verfijning hieronder bewaakt
    // daarna het midden van elk stuk.
    {
        std::vector<Punt4> q{p.front()};
        for (std::size_t i=0;i+1<p.size();) {
            std::size_t j=i+1;
            for (std::size_t k=i+2;k<p.size() && k<=i+64 && volgt(p,i,k,tol);++k) j=k;
            q.push_back(p[j]);
            i=j;
        }
        p=std::move(q);
    }
    for (std::size_t i=0;i+1<p.size();) {
        const P a=p[i].p,b=p[i+1].p;
        const double L=norm(b-a);
        const P m=(a+b)*.5+(p[i].t-p[i+1].t)*(arm(p[i].t,p[i+1].t,L)*3/8);
        Punt4 x=p[i];
        x.u=(p[i].u+p[i+1].u)/2; x.v=(p[i].v+p[i+1].v)/2; x.s=(p[i].s+p[i+1].s)/2; x.r=(p[i].r+p[i+1].r)/2;
        eis(pr.zelfde(x.u,x.v,x.s,x.r,m,(b-a)/L),"snijlijn: midden niet te projecteren");
        x.p=pr.a.o(x.u,x.v).p;
        if (norm(x.p-m)<=tol || L<1e-7*pr.schaal) { ++i; continue; }
        x.t=pr.raak(x.u,x.v,x.s,x.r);
        if (dot(x.t,b-a)<0) x.t=x.t*-1.;
        p.insert(p.begin()+i+1,x);
        eis(p.size()<200000,"snijlijn: verfijning loopt uit");
    }
    Lus stukken;
    for (std::size_t i=0;i+1<p.size();++i) {
        const P a=p[i].p,b=p[i+1].p;
        const double L=norm(b-a);
        const double al=arm(p[i].t,p[i+1].t,L);
        stukken.push_back(bezier({a,a+p[i].t*al,b-p[i+1].t*al,b}));
    }
    return keten(stukken);
}

// Snijlijn van een verschoven lap met een vlak vlak, exact. De lap is graad 1 in v met rij 1 = rij 0
// + D (gelijke gewichten): een extrusie, ook een cilinder of kegel zonder tophoek van de kern. Ligt
// rij 0 in een vlak evenwijdig aan het snijvlak, dan is de snijlijn de isolijn v = s: dezelfde
// knopen, de polen van rij 0 verschoven. Zo krijgt een letter of een boring in een vlakke wand haar
// eigen kromme als rand in plaats van honderden Hermite-stukken.
std::optional<double> isolijn(const Vl& lap,const Vl& f,double schaal) {
    if (lap.o.vlak || !f.o.vlak) return std::nullopt;
    const Lap& l=lap.o.l;
    if (l.gv!=1 || l.kv.size()!=4 || l.p.empty() || l.p[0].size()!=2) return std::nullopt;
    P n=kruis(f.o.x,f.o.y);
    n=n/norm(n);
    const P D=l.p[0][1]-l.p[0][0];
    const double nD=dot(n,D);
    if (!(std::abs(nD)>1e-6*norm(D))) return std::nullopt;
    const double h0=dot(n,l.p[0][0]-f.o.c);
    for (std::size_t i=0;i<l.p.size();++i) {
        if (norm(l.p[i][1]-l.p[i][0]-D)>1e-12*schaal || l.w[i][0]!=l.w[i][1]) return std::nullopt;
        if (std::abs(dot(n,l.p[i][0]-f.o.c)-h0)>1e-12*schaal) return std::nullopt;
    }
    const double s=-h0/nD;
    if (!(s>-1e-9 && s<1+1e-9)) return std::nullopt;
    return s;
}
// Het stuk van de isolijn v = s van u0 tot u1 (ook terug), met exacte eindpunten.
Kromme iso_stuk(const Lap& l,double s,double u0,double u1,P a,P b) {
    Kromme k{l.gu,l.ku,{},{}};
    for (std::size_t i=0;i<l.p.size();++i) { k.p.push_back(l.p[i][0]+(l.p[i][1]-l.p[i][0])*s); k.w.push_back(l.w[i][0]); }
    const bool terug=u0>u1;
    double lo=std::clamp(std::min(u0,u1),0.,1.),hi=std::clamp(std::max(u0,u1),0.,1.);
    if (hi<1-1e-12) { k=knip(k,hi).first; lo/=hi; }
    if (lo>1e-12) k=knip(k,lo).second;
    if (terug) k=keer(k);
    k.p.front()=a; k.p.back()=b;
    return k;
}

// Windingsgetal van een gesloten net.
double winding(const Net& net,P q) {
    q=q*1000.;  // het net staat in µm
    double s=0;
    for (auto& d:net.driehoeken) {
        P a{net.monsters[d[0]][0]-q.x,net.monsters[d[0]][1]-q.y,net.monsters[d[0]][2]-q.z};
        P b{net.monsters[d[1]][0]-q.x,net.monsters[d[1]][1]-q.y,net.monsters[d[1]][2]-q.z};
        P c{net.monsters[d[2]][0]-q.x,net.monsters[d[2]][1]-q.y,net.monsters[d[2]][2]-q.z};
        const double la=norm(a),lb=norm(b),lc=norm(c),det=dot(a,kruis(b,c));
        // Een punt in het vlak van de driehoek (en erbuiten) ziet geen ruimtehoek.
        if (std::abs(det)<=1e-13*la*lb*lc) continue;
        s+=2*wis::atan2(det,la*lb*lc+dot(a,b)*lc+dot(a,c)*lb+dot(b,c)*la);
    }
    return s/(2*tau);
}

struct Half {
    Id van,naar;
    Kromme k;
    std::vector<Q2> q;
    bool koorde=false;
    int s=-1,r=-1,j=-1; // deelribbe (schil, ribbe, deel) van een randhalfribbe
    int lijn=-1;        // snijlijn van een koorde
};
Q2 sonde(const std::vector<Q2>& q,bool achter) {
    double totaal=0;
    for (std::size_t i=1;i<q.size();++i) totaal+=wis::hypot(q[i][0]-q[i-1][0],q[i][1]-q[i-1][1]);
    const double grens=std::max(totaal*.02,1e-300);
    const Q2 o=achter?q.back():q.front();
    double l=0;
    for (std::size_t j=1;j<q.size();++j) {
        const Q2 a=achter?q[q.size()-j]:q[j-1],b=achter?q[q.size()-1-j]:q[j];
        l+=wis::hypot(b[0]-a[0],b[1]-a[1]);
        if (l>=grens || j+1==q.size()) return {b[0]-o[0],b[1]-o[1]};
    }
    return {0,0};
}
double oppervlakte(const std::vector<Q2>& q) {
    double s=0;
    for (std::size_t i=0;i<q.size();++i) {
        const Q2 a=q[i],b=q[(i+1)%q.size()];
        s+=a[0]*b[1]-a[1]*b[0];
    }
    return s/2;
}
}

Lichaam naai(const W& lichaam) {
    const W* lijst=lichaam.veld("lappen");
    eis(lijst && lijst->soort=='[' && !lijst->a.empty(),"lappen ontbreken");
    std::vector<Lap> laps;
    for (auto& w:lijst->a) laps.push_back(bezierlap(w));
    // Optioneel "verplaats": [dx, dy, dz]: het lichaam als geheel verschoven (een starre beweging).
    if (const W* d=lichaam.veld("verplaats")) {
        const P v=punt(*d);
        for (auto& l:laps) for (auto& rij:l.p) for (auto& q:rij) q=q+v;
    }
    return naai_lappen(laps);
}

Lichaam naai_lappen(const std::vector<Lap>& laps) {
    eis(!laps.empty(),"lappen ontbreken");
    const std::size_t n=laps.size();
    struct Zijde { std::size_t lap; Kromme k; };
    std::vector<Zijde> zijden;
    for (std::size_t i=0;i<n;++i) for (int s=0;s<4;++s) {
        auto k=rand(laps[i],s);
        if (!ontaard(k)) zijden.push_back({i,k});
    }
    std::vector<std::vector<std::pair<std::size_t,int>>> buren(n);
    for (std::size_t a=0;a<zijden.size();++a) for (std::size_t b=a+1;b<zijden.size();++b)
        if (zijden[a].lap!=zijden[b].lap) if (int c=vergelijk_rand(zijden[a].k,zijden[b].k)) {
            buren[zijden[a].lap].push_back({zijden[b].lap,c});
            buren[zijden[b].lap].push_back({zijden[a].lap,c});
        }
    // Twee gelijk gerichte lappen doorlopen hun gedeelde rand tegengesteld.
    std::vector<int> om(n,-1);
    om[0]=0;
    std::vector<std::size_t> rij{0};
    for (std::size_t q=0;q<rij.size();++q) for (auto [j,c]:buren[rij[q]]) {
        const int f=om[rij[q]]^int(c==1);
        if (om[j]<0) { om[j]=f; rij.push_back(j); }
        else eis(om[j]==f,"lappen niet gelijk te richten");
    }
    eis(rij.size()==n,"lappen vormen geen samenhangend lichaam");
    std::vector<char> o(om.begin(),om.end());
    auto g=schil(laps,o);
    if (gerichte_inhoud(g)<0) {
        for (auto& x:o) x=!x;
        g=schil(laps,o);
    }
    return g;
}

Lichaam booleaans(const Lichaam& A,const Lichaam& B,char soort) { return booleaans(A,B,soort,Opties{}); }

// Een lap van graad 1 x 1 waarvan de vier polen exact in één vlak liggen (positieve gewichten) is een stuk van dat vlak:
// een vlak van OCCT na nurbsconvert, de zijde van een extrusie langs een rechte. Liggen ook alle polen van zijn randen
// exact in dat vlak (orient3d), dan wordt het een vlak vlak met dezelfde randen: samenvallen beslist de bewerking dan
// exact (drie hoekpunten in het vlak van het andere), in plaats van te weigeren omdat één van beide een lap is. Geen
// benadering: dezelfde punten, alleen de drager is het vlak zelf. Alleen een lap die (voorselectie in doubles, zoals bij
// het samenvallen: evenwijdig tot op 1e-12, tot op 1e-9 van de maat in elkaars vlak, de dozen raken) met een vlak vlak
// of een vlakke lap van het andere lichaam kan samenvallen: elders blijft de lap een lap (als vlak vlak gaf een snede
// vlak naast een hoek van een extrusie een andere uitkomst, DE d_snijvlak_FOUT_03). Niets veranderd: niets.
std::optional<Lichaam> vlakke_lappen(const Lichaam& g,const Lichaam& ander,double schaal,std::vector<char>& omgezet) {
    omgezet.assign(g.velden.size(),0);
    // De vlakke vlakken en vlakke lappen van het andere lichaam: normaal, punt en doos.
    struct Vlak { P n,c,lo,hi; };
    std::vector<Vlak> vlakken;
    for (auto& w:ander.velden) {
        Vlak x;
        if (!w.lap.gu && !w.straal) { x.n=w.n; x.c=w.c; }
        else if (w.lap.gu==1 && w.lap.gv==1 && w.lap.p.size()==2 && w.lap.p[0].size()==2) {
            const P k=kruis(w.lap.p[1][0]-w.lap.p[0][0],w.lap.p[0][1]-w.lap.p[0][0]);
            if (!(norm(k)>0)) continue;
            x.n=k/norm(k); x.c=w.lap.p[0][0];
        } else continue;
        if (!(norm(x.n)>0)) continue;
        x.n=x.n/norm(x.n);
        x.lo={1e300,1e300,1e300}; x.hi=x.lo*-1.;
        for (auto& l:w.lussen) for (int id:l) for (P q:ander.ribben[std::size_t(std::abs(id)-1)].kromme.p) {
            x.lo={std::min(x.lo.x,q.x),std::min(x.lo.y,q.y),std::min(x.lo.z,q.z)};
            x.hi={std::max(x.hi.x,q.x),std::max(x.hi.y,q.y),std::max(x.hi.z,q.z)};
        }
        vlakken.push_back(x);
    }
    std::optional<Lichaam> uit;
    for (std::size_t i=0;i<g.velden.size();++i) {
        const Veld& v=g.velden[i];
        const Lap& l=v.lap;
        if (l.gu!=1 || l.gv!=1 || l.p.size()!=2 || l.p[0].size()!=2 || l.p[1].size()!=2 || v.straal) continue;
        bool pos=true;
        for (auto& rij:l.w) for (double w:rij) pos=pos && w>0;
        if (!pos) continue;
        auto arr=[](P x){ return std::array<double,3>{x.x,x.y,x.z}; };
        const auto a=arr(l.p[0][0]),b=arr(l.p[1][0]),c=arr(l.p[0][1]);
        // Drie polen niet op één rechte: een punt ernaast ligt niet in hun 'vlak'.
        bool ontaard=true;
        for (P e:{P{1,0,0},P{0,1,0},P{0,0,1}}) {
            const auto d=arr(l.p[0][0]+e);
            ontaard=ontaard && exact::orient3d(a.data(),b.data(),c.data(),d.data())==0;
        }
        if (ontaard) continue;
        bool in=true;
        auto toets=[&](P x) { const auto q=arr(x); in=in && exact::orient3d(a.data(),b.data(),c.data(),q.data())==0; };
        toets(l.p[1][1]);
        for (auto& lus:v.lussen) for (int id:lus) for (P x:g.ribben[std::size_t(std::abs(id)-1)].kromme.p) toets(x);
        if (!in) continue;
        {
            P k=kruis(l.p[1][0]-l.p[0][0],l.p[0][1]-l.p[0][0]);
            k=k/norm(k);
            P lo{1e300,1e300,1e300},hi=lo*-1.;
            for (auto& lus:v.lussen) for (int id:lus) for (P q:g.ribben[std::size_t(std::abs(id)-1)].kromme.p) {
                lo={std::min(lo.x,q.x),std::min(lo.y,q.y),std::min(lo.z,q.z)};
                hi={std::max(hi.x,q.x),std::max(hi.y,q.y),std::max(hi.z,q.z)};
            }
            const double m=1e-9*schaal;
            bool kan=false;
            for (auto& x:vlakken)
                kan=kan || (std::abs(std::abs(dot(k,x.n))-1)<=1e-12 && std::abs(dot(x.n,l.p[0][0]-x.c))<=m &&
                            lo.x<=x.hi.x+m && x.lo.x<=hi.x+m && lo.y<=x.hi.y+m && x.lo.y<=hi.y+m && lo.z<=x.hi.z+m && x.lo.z<=hi.z+m);
            if (!kan) continue;
        }
        // De normaal uit de buitenlus (tegen de klok in gezien van buiten, zoals Lichaam::vlak).
        P n{};
        const P o=g.ribben[std::size_t(std::abs(v.lussen.front().front())-1)].kromme.p.front();
        for (int id:v.lussen.front()) {
            const Kromme k=id>0?g.ribben[std::size_t(id-1)].kromme:keer(g.ribben[std::size_t(-id-1)].kromme);
            P vorig=k.p.front()-o;
            for (int j=1;j<=16;++j) { const P q=k(j/16.)-o; n=n+kruis(vorig,q); vorig=q; }
        }
        if (!(norm(n)>0)) continue;
        if (!uit) uit=g;
        omgezet[i]=1;
        Veld& w=uit->velden[i];
        w.lap=Lap{}; w.om=false; w.volledig=false; w.zijde={};
        w.c=l.p[0][0]; w.n=n/norm(n);
        if (!w.analytisch) {
            auto x=std::make_shared<Analytisch>();
            x->soort=0; x->o=w.c; x->z=w.n;
            const P r=l.p[1][0]-l.p[0][0];
            x->x=(r-w.n*dot(r,w.n))/norm(r-w.n*dot(r,w.n));
            w.analytisch=x;
        }
    }
    return uit;
}

Lichaam booleaans(const Lichaam& A0,const Lichaam& B0,char soort,const Opties& opties) {
    eis(soort=='+' || soort=='-' || soort=='*',"onbekende booleaanse bewerking");
    const bool spoor=omgeving_gezet("WKERN_ROND_SPOOR"),tijd=omgeving_gezet("WKERN_KLOK");
    const auto t0=std::chrono::steady_clock::now();
    auto klok=[&](const char* wat) {
        if (spoor || tijd) std::fprintf(stderr,"boolean: %s na %.3f s\n",wat,
            std::chrono::duration<double>(std::chrono::steady_clock::now()-t0).count());
    };
    A0.toets();
    // Naden van omwentelingsdragers (een keuze van de kern) die bijna in een vlak van het andere lichaam liggen,
    // eerst verleggen (lappen_naden.cpp): de snijlijn zou anders langs een rand lopen.
    std::optional<Lichaam> A1,B1;
    std::vector<char> omgezet[2];  // per vlak: een vlakke lap die hier een vlak vlak werd (vlakke_lappen)
    {
        P lo{1e300,1e300,1e300},hi=lo*-1.;
        for (const Lichaam* g:{&A0,&B0}) for (auto& r:g->ribben) for (P p:r.kromme.p) {
            lo={std::min(lo.x,p.x),std::min(lo.y,p.y),std::min(lo.z,p.z)};
            hi={std::max(hi.x,p.x),std::max(hi.y,p.y),std::max(hi.z,p.z)};
        }
        const double s=std::max(1e-9,norm(hi-lo));
        // Cilindervlakken zonder lap (ingelezen .brep): eerst als exacte lap met etiket.
        if (opties.vlakken_a.empty()) A1=als_lappen(A0);
        if (!opties.open_b) B1=als_lappen(B0);
        if (opties.vlakken_a.empty()) if (auto x=verleg_naden(A1?*A1:A0,B1?*B1:B0,s)) A1=std::move(x);
        if (!opties.open_b) if (auto x=verleg_naden(B1?*B1:B0,A1?*A1:A0,s)) B1=std::move(x);
        // Vlakke lappen van graad 1 x 1 als vlak vlak (exact in hun vlak), waar ze met een vlak van de ander kunnen samenvallen
        // (na het verleggen van naden: de nummers van de vlakken blijven dan die van omgezet).
        {
            const Lichaam& a0=A1?*A1:A0;
            const Lichaam& b0=B1?*B1:B0;
            auto a2=opties.vlakken_a.empty()?vlakke_lappen(a0,b0,s,omgezet[0]):std::nullopt;
            auto b2=vlakke_lappen(b0,a0,s,omgezet[1]);
            if (!a2) omgezet[0].clear();
            if (!b2) omgezet[1].clear();
            if (a2) A1=std::move(a2);
            if (b2) B1=std::move(b2);
        }
    }
    const Lichaam& A=A1?*A1:A0;
    const Lichaam& B=B1?*B1:B0;
    if (A1) A.toets();
    // Het gereedschap mag uit losse schillen bestaan (een reeks boringen): alleen gepaarde ribben.
    {
        std::vector<int> heen(B.ribben.size()),terug(B.ribben.size());
        for (auto& v:B.velden) for (auto& l:v.lussen) for (int id:l) ++(id>0?heen:terug)[std::abs(id)-1];
        for (std::size_t i=0;i<B.ribben.size();++i)
            eis((heen[i]==1 && terug[i]==1) || (opties.open_b && heen[i]+terug[i]==1),"gereedschap: ribbe zonder tegenribbe");
    }
    std::vector<Vl> vl=lees_vlakken(A,0);
    const std::size_t nA=vl.size();
    for (auto& f:lees_vlakken(B,1)) vl.push_back(std::move(f));
    const Lichaam* bron[2]={&A,&B};
    klok("vlakken gelezen");
    P lo{1e300,1e300,1e300},hi=lo*-1;
    for (auto& f:vl) {
        lo={std::min(lo.x,f.lo.x),std::min(lo.y,f.lo.y),std::min(lo.z,f.lo.z)};
        hi={std::max(hi.x,f.hi.x),std::max(hi.y,f.hi.y),std::max(hi.z,f.hi.z)};
    }
    const double schaal=std::max(1e-9,norm(hi-lo));
    Knopen knopen{{},1e-9*schaal};
    // Grootste afstand van een benaderde snijlijn (gemarcheerd en gepast, zie pas) tot de echte: de foutgrens van
    // de meting rekent ermee (Lichaam::afwijking). Gesloten vormen (isolijn, ellipsen, koorden) zijn exact.
    double benadering=0;

    std::vector<char> weg(vl.size());
    std::vector<std::vector<std::pair<int,std::vector<int>>>> extra(vl.size()); // gaten uit de andere schil
    // Plaatselijk werken: per vlak van A alleen de vlakken van B waarvan de omhullende doos de zijne
    // raakt (een boom over de dozen van B), oplopend zoals de volle dubbele lus.
    std::vector<std::vector<std::size_t>> kandidaten(nA);
    {
        std::vector<doosboom::Doos> dozen;
        for (std::size_t j=nA;j<vl.size();++j) dozen.push_back(vl[j].doos());
        const doosboom::Boom boomB(std::move(dozen));
        std::vector<char> gekozen(nA,opties.vlakken_a.empty());
        for (int f:opties.vlakken_a) for (std::size_t i=0;i<nA;++i) if (vl[i].i==std::size_t(f)) gekozen[i]=1;
        for (std::size_t i=0;i<nA;++i) if (gekozen[i])
            for (std::size_t j:boomB.alle(vl[i].doos(),1e-9*schaal)) kandidaten[i].push_back(nA+j);
    }
    // Samenvallende vlakke vlakken met tegengestelde normaal: het ene ligt in het andere. Met dezelfde
    // normaal bij de vereniging: partners (zie verder). Een vlak kan meer vlakke partners hebben (een vlak van het
    // ene lichaam dat met twee vlakke stroken van het andere samenvalt), zoals de gekromde (mantel); alle paren van
    // één vlak zijn van dezelfde soort.
    std::vector<std::vector<std::size_t>> partners(vl.size());
    // Algemeen samenvallend paar (niet de klassieke vereniging met dezelfde normaal): beide vlakken worden langs
    // elkaars rand gesplitst; het stuk van A dat B bedekt blijft of valt weg volgens de bewerking en de zin
    // (zelfde: aan dezelfde kant; anders tegen elkaar), het stuk van B daar valt altijd weg (A draagt het).
    std::vector<char> algemeen(vl.size(),0),zelfde_zin(vl.size(),0);
    auto koppel=[&](std::size_t i,std::size_t j,char alg,char zelfde) {
        for (std::size_t x:{i,j})
            if (!partners[x].empty() && (algemeen[x]!=alg || zelfde_zin[x]!=zelfde))
                throw NietOndersteund("vlak met samenvallende vlakke vlakken van verschillende soort");
        partners[i].push_back(j); partners[j].push_back(i);
        algemeen[i]=algemeen[j]=alg;
        zelfde_zin[i]=zelfde_zin[j]=zelfde;
    };
    std::set<std::pair<std::size_t,std::size_t>> naast_elkaar;  // vlak en vlakke lap naast elkaar in één vlak
    for (std::size_t i=0;i<nA;++i) for (std::size_t j:kandidaten[i]) {
        auto& a=vl[i];
        auto& b=vl[j];
        if (!overlap(a,b,1e-9*schaal)) continue;
        // Een vlak vlak, of een lap van graad 1 x 1 met vier polen in één vlak (de zijde van een
        // extrusie langs een rechte): normaal naar buiten en een punt.
        auto plat=[&](const Vl& f,P& n,P& c) {
            if (f.o.vlak) { n=kruis(f.o.x,f.o.y); c=f.o.c; return true; }
            const Lap& l=f.o.l;
            if (l.gu!=1 || l.gv!=1 || l.p.size()!=2 || l.p[0].size()!=2) return false;
            const P w=kruis(l.p[1][0]-l.p[0][0],l.p[0][1]-l.p[0][0]);
            const double lw=norm(w);
            if (!(lw>1e-12*schaal*schaal)) return false;
            n=w/lw; c=l.p[0][0];
            if (std::abs(dot(n,l.p[1][1]-c))>1e-12*schaal) return false;
            if (f.om) n=n*-1.;
            return true;
        };
        // Twee lappen: geen vlak dat de gaten kan dragen.
        if (!a.o.vlak && !b.o.vlak) continue;
        P na,nb,ca,cb;
        if (!plat(a,na,ca) || !plat(b,nb,cb)) continue;
        if (std::abs(std::abs(dot(na,nb))-1)>1e-12 || std::abs(dot(nb,ca-cb))>1e-9*schaal) continue;
        auto in=[&](const Vl& x,const Vl& y) {
            for (auto& l:y.poly()) for (Q2 q:l) {
                const P p=y.o(q[0],q[1]).p;
                double u,v;
                projecteer(x.o,p,u,v);
                if (!in_veelhoek(x.poly(),{u,v},-1)) return false;
            }
            return true;
        };
        auto los=[&](const Vl& x,const Vl& y) {
            for (auto& l:y.poly()) for (Q2 q:l) {
                const P p=y.o(q[0],q[1]).p;
                double u,v;
                projecteer(x.o,p,u,v);
                if (in_veelhoek(x.poly(),{u,v},-1)) return false;
            }
            return true;
        };
        const bool b_in_a=in(a,b),a_in_b=!b_in_a && in(b,a);
        // Naast elkaar in hetzelfde vlak: geen wisselwerking.
        if (!b_in_a && !a_in_b && los(a,b) && los(b,a)) {
            if (!a.o.vlak || !b.o.vlak) naast_elkaar.insert({i,j});
            continue;
        }
        // Bij het verschil wordt b omgekeerd: het ene vlak ligt dan in het andere als hun normalen
        // gelijk zijn (de mond van een kamer in het vlak waar ze begint).
        const bool tegen=dot(na,nb)<0;
        if (soort=='+' && !tegen && a.o.vlak && b.o.vlak) {
            koppel(i,j,0,1);
            continue;
        }
        // Samenvallen exact: drie punten van het ene vlak liggen precies in het vlak van het andere (de toets hierboven
        // is alleen een voorselectie). Anders is het geen samenvallen; de snijlogica beslist verder.
        // nood: de drager had exacte assen maar geen x-richting (een drager uit gegevens met alleen een normaal); dan de
        // polen van de randen. Zo'n paar weigerde vroeger altijd ("deels samenvallende vlakke vlakken").
        bool nood=false;
        auto drie_van=[&](const Vl& f,std::array<P,3>& d)->bool {
            const Veld& v=bron[f.s]->velden[f.i];
            if (v.analytisch && v.analytisch->soort==0 && assen_exact(*v.analytisch)) {
                const auto& x=*v.analytisch;
                d={x.o,x.o+x.x,x.o+kruis(x.z,x.x)};
                if (norm(kruis(d[1]-d[0],d[2]-d[0]))>0) return true;
                nood=true;
            }
            // Alle polen van de randen (ook de tussenpolen van een veelhoekige rand liggen in het vlak).
            std::vector<P> q;
            for (auto& l:f.lussen) for (int id:l) for (P x:bron[f.s]->ribben[std::size_t(std::abs(id)-1)].kromme.p) q.push_back(x);
            if (q.size()<3) return false;
            std::size_t b2=0,c2=0;
            double lb=0,lc=0;
            for (std::size_t k=1;k<q.size();++k) if (norm(q[k]-q[0])>lb) { lb=norm(q[k]-q[0]); b2=k; }
            for (std::size_t k=1;k<q.size();++k) if (norm(kruis(q[b2]-q[0],q[k]-q[0]))>lc) { lc=norm(kruis(q[b2]-q[0],q[k]-q[0])); c2=k; }
            d={q[0],q[b2],q[c2]};
            return lc>0;
        };
        bool exact_samen=false;
        if (a.o.vlak && b.o.vlak) {
            std::array<P,3> da,db;
            if (drie_van(a,da) && drie_van(b,db)) {
                auto arr=[](P x){ return std::array<double,3>{x.x,x.y,x.z}; };
                const auto a0=arr(da[0]),a1=arr(da[1]),a2=arr(da[2]);
                exact_samen=true;
                for (auto& x:db) { const auto q=arr(x); exact_samen=exact_samen && exact::orient3d(a0.data(),a1.data(),a2.data(),q.data())==0; }
                // Exact niet in één vlak: geen samenvallen, de snijlogica beslist verder. Langs de noodweg (zie nood) is dat
                // invoer die door afronding net naast een samenvallen ligt (gegevens van OCCT: twee vlakken 3e-13 mm uit
                // elkaar, evenwijdig, overlappend): daar weigeren, zoals vroeger, nu met de afstand. Door naar de
                // snijlogica gaf daar twee schillen met een spleet van 3e-13 mm in plaats van één lichaam.
                // Zo ook als een van beide een vlakke lap was (vlakke_lappen): zo'n paar weigerde vroeger ("deels
                // samenvallende vlakke vlakken"), en naar de snijlogica gaf een prisma 4e-16 mm naast het voorvlak van een
                // blok stil een verkeerde vereniging (OCCT bfuse_simple/I6, 8 %).
                const bool was_lap=(a.i<omgezet[a.s].size() && omgezet[a.s][a.i]) || (b.i<omgezet[b.s].size() && omgezet[b.s][b.i]);
                if (!exact_samen && (nood || was_lap)) {
                    char b[200];
                    std::snprintf(b,sizeof b,"bijna samenvallende vlakke vlakken (%.1e mm uit elkaar: door afronding, exact niet)",
                                  std::abs(dot(nb,ca-cb)));
                    throw NietOndersteund(b);
                }
                if (!exact_samen) continue;
            }
        }
        if (spoor) std::fprintf(stderr,"boolean: samenvallend paar %zu %zu: vlak %d %d, exact %d, tegen %d, b_in_a %d, a_in_b %d\n",
                                i,j-nA,int(a.o.vlak),int(b.o.vlak),int(exact_samen),int(tegen),int(b_in_a),int(a_in_b));
        // De algemene weg voor twee vlakke vlakken die exact samenvallen: doorsnede, verschil tegen elkaar, of
        // een vereniging of verschil waarbij geen van beide het andere bevat.
        if (exact_samen && (soort=='*' || (soort=='-' && tegen) || (!b_in_a && !a_in_b))) {
            koppel(i,j,1,!tegen);
            continue;
        }
        eis(soort=='+' ? tegen : true,"samenvallende vlakke vlakken met dezelfde normaal");
        if (soort=='*' || (soort=='-' && tegen)) throw NietOndersteund("samenvallende vlakke vlakken bij verschil of doorsnede");
        auto omgekeerd=[&](std::vector<int> l) {
            if (tegen) return l;
            std::reverse(l.begin(),l.end());
            for (int& id:l) id=-id;
            return l;
        };
        // De lussen van het binnenste vlak worden gaten in het buitenste: dat moet een vlak vlak zijn.
        if (b_in_a && !a.o.vlak) throw NietOndersteund("samenvallend vlak in een vlakke lap");
        if (a_in_b && !b.o.vlak) throw NietOndersteund("samenvallend vlak in een vlakke lap");
        if (b_in_a) { weg[j]=1; for (auto& l:b.lussen) extra[i].push_back({1,omgekeerd(l)}); }
        else if (a_in_b) { weg[i]=1; for (auto& l:a.lussen) extra[j].push_back({0,omgekeerd(l)}); }
        else throw NietOndersteund("deels samenvallende vlakke vlakken");
    }

    // Samenvallende gekromde vlakken: op hetzelfde oppervlak (dezelfde analytische drager, exact: zelfde_oppervlak, of
    // dezelfde lap). Zoals de vlakke in het algemene geval: elk vlak wordt langs de rand van zijn partners gesplitst;
    // in de overlap blijft alleen het stuk van A (volgens de bewerking en de zin), het stuk van B valt weg; de rest volgt
    // het windingsgetal. Eén vlak kan meer partners hebben (de naden van beide liggen elders). Zo'n paar krijgt geen
    // snijlijn (de dragers raken elkaar overal).
    std::vector<std::vector<std::size_t>> mantel(vl.size());
    std::map<std::pair<std::size_t,std::size_t>,char> mantel_zin; // (i, j), i in A: 1 dezelfde zin, 0 tegengesteld
    for (std::size_t i=0;i<nA;++i) for (std::size_t j:kandidaten[i]) {
        if (vl[i].o.vlak || vl[j].o.vlak || weg[i] || weg[j] || !overlap(vl[i],vl[j],1e-9*schaal)) continue;
        const Veld& vi=bron[vl[i].s]->velden[vl[i].i];
        const Veld& vj=bron[vl[j].s]->velden[vl[j].i];
        char zin=-1;
        if (vi.analytisch && vj.analytisch) {
            if (zelfde_oppervlak(*vi.analytisch,*vj.analytisch)) zin=vi.analytisch->zin==vj.analytisch->zin;
        } else if (!vi.analytisch && !vj.analytisch && zelfde_lap(vi.lap,vj.lap)) zin=vi.om==vj.om;
        if (zin<0) continue;
        mantel[i].push_back(j); mantel[j].push_back(i);
        mantel_zin[{i,j}]=zin;
        if (spoor) std::fprintf(stderr,"boolean: samenvallende lappen %zu %zu, zelfde zin %d\n",i,j-nA,int(zin));
    }
    // Randpunten: ribben van de ene schil op de vlakken van de andere.
    std::map<std::pair<int,int>,std::vector<double>> knip_op;
    // Snijpunten van een ribbe met een vlak: elke ribbe grenst aan twee vlakken, één keer rekenen.
    std::map<std::tuple<int,int,std::size_t>,std::vector<Treffer>> treffers;
    const double ruim=1e-6*schaal;  // marge voor de dozen van de stukken van een lap
    // Samenvallende vlakke vlakken met dezelfde normaal bij de vereniging (deels overlappend, of het
    // ene in het andere): het vlak van A blijft heel, dat van B wordt gesplitst langs de rand van dat
    // van A en verliest het deel dat erin ligt, zodat het gedeelde stuk één keer blijft. Beide randen
    // worden geknipt waar ze elkaar kruisen. Een vlak van de andere schil dat helemaal aan één kant
    // van het gedeelde vlak ligt, raakt het alleen (langs de rand): dat paar wordt niet gesneden.
    std::set<std::pair<std::size_t,std::size_t>> raakt_alleen;
    auto een_kant=[&](const Vl& x,P c,P n) {
        double lo=1e300,hi=-1e300;
        const Lichaam& g=*bron[x.s];
        const Veld& v=g.velden[x.i];
        auto neem=[&](P p) { const double d=dot(p-c,n); lo=std::min(lo,d); hi=std::max(hi,d); };
        // De rand (polen van de randkrommen) en de lap: bij een volledige lap haar polen, bij een
        // bijgesneden lap (groter dan het vlak) een rooster van punten binnen het vlak.
        for (auto& l:x.lussen) for (int id:l) {
            const auto& k=g.ribben[std::abs(id)-1].kromme;
            for (double w:k.w) if (!(w>0)) return false;
            for (P p:k.p) neem(p);
        }
        if (v.lap.gu && x.volledig) {
            for (auto& rij:v.lap.w) for (double w:rij) if (!(w>0)) return false;
            for (auto& rij:v.lap.p) for (P p:rij) neem(p);
        } else if (v.lap.gu) {
            constexpr int N=16;
            for (int a=0;a<=N;++a) for (int b=0;b<=N;++b)
                if (x.binnen(double(a)/N,double(b)/N,0)) neem(x.o(double(a)/N,double(b)/N).p);
        }
        return lo>=-1e-9*schaal || hi<=1e-9*schaal;
    };
    for (std::size_t i=0;i<nA;++i) for (std::size_t j:partners[i]) {
        const P n=kruis(vl[i].o.x,vl[i].o.y),c=vl[i].o.c;
        for (std::size_t x:kandidaten[i]) if (x!=j && een_kant(vl[x],c,n)) raakt_alleen.insert({i,x});
        for (std::size_t y=0;y<nA;++y)
            if (y!=i && overlap(vl[y],vl[j],1e-9*schaal) && een_kant(vl[y],c,n)) raakt_alleen.insert({y,j});
        if (spoor) {
            std::fprintf(stderr,"boolean: samenvallend vlak %zu met %zu, raakparen",i,j-nA);
            for (auto [x,y]:raakt_alleen) std::fprintf(stderr," (%zu,%zu)",x,y-nA);
            std::fprintf(stderr,"\n");
        }
        for (auto& la:vl[i].lussen) for (int ida:la) for (auto& lb:vl[j].lussen) for (int idb:lb) {
            const int ra=std::abs(ida)-1,rb=std::abs(idb)-1;
            for (auto [t1,t2]:kruisingen(A.ribben[ra].kromme,B.ribben[rb].kromme,n,1e-9*schaal)) {
                if (t1>1e-12 && t1<1-1e-12) knip_op[{0,ra}].push_back(t1);
                if (t2>1e-12 && t2<1-1e-12) knip_op[{1,rb}].push_back(t2);
            }
        }
    }
    for (auto& m:mantel_zin) {
        const std::size_t i=m.first.first,j=m.first.second;
        const Veld& vi=bron[vl[i].s]->velden[vl[i].i];
        for (auto& la:vl[i].lussen) for (int ida:la) for (auto& lb:vl[j].lussen) for (int idb:lb) {
            const int ra=std::abs(ida)-1,rb=std::abs(idb)-1;
            for (auto [t1,t2]:kruisingen_op(vl[i],A.ribben[std::size_t(ra)].kromme,B.ribben[std::size_t(rb)].kromme,1e-9*schaal,
                                            vi.analytisch && vi.analytisch->soort==1)) {
                if (t1>1e-12 && t1<1-1e-12) knip_op[{0,ra}].push_back(t1);
                if (t2>1e-12 && t2<1-1e-12) knip_op[{1,rb}].push_back(t2);
            }
        }
    }
    // Ligt p in het vlakke vlak f (strikt: niet op de rand), of in of op het vlak.
    auto in_vlak_q=[&](const Vl& f,Q2 q,bool strikt) {
        const double tol=1e-7*f.maat;
        // In of op het vlak: tegenover de echte rand (binnen_q), niet de veelhoek van haar monsters. Een punt op een
        // cirkelrand ligt tot de pijl van een koorde buiten die veelhoek: een deelribbe op de rand van een samenvallend
        // vlak telde dan niet als 'op de andere schil' en gaf haar ligging door aan het buurvlak (een gladde bocht op
        // een buis verdween zo helemaal uit de vereniging).
        if (!strikt) return f.binnen_q(q,tol);
        // Strikt binnen: niet binnen tol van de echte rand (een punt op een cirkelrand ligt tot de pijl van een koorde
        // van de veelhoek af: een samenvallende rand werd zo een koorde binnen het vlak, dubbel met de rand zelf).
        if (f.op_rand_q(q,tol)) return false;
        return f.binnen_q(q,0);
    };
    auto in_vlak=[&](const Vl& f,P p,bool strikt) {
        double u=0,v=0;
        projecteer(f.o,p,u,v);
        return in_vlak_q(f,f.q(u,v),strikt);
    };
    // Zoals in_vlak voor een samenvallend vlak op hetzelfde oppervlak: alleen als p ook op de drager van f ligt (een
    // punt buiten het gebied van een lap projecteert op haar rand), en met een beginpunt uit het rooster van de lap
    // (Newton vanaf een hoek van een bollap liep naar de verkeerde kant).
    auto op_partner=[&](const Vl& f,P p,bool strikt) {
        double u=.5,v=.5;
        startpunt(f.o,p,u,v);
        if (projecteer(f.o,p,u,v)>1e-9*schaal) return false;
        // Een volledige lap is haar hele gebied [0, 1]²: haar rand in de kaart is geen veelhoek als een naad twee keer in
        // de lus staat (een volle omwenteling), daar zou de veelhoek ontaarden.
        if (f.volledig && !f.o.vlak) {
            const double m=strikt?1e-9:-1e-9;
            return u>=m && u<=1-m && v>=m && v<=1-m;
        }
        return in_vlak_q(f,f.q(u,v),strikt);
    };
    // Ribben die exact in het vlak van een vlak vlak van de andere schil liggen (schil, ribbe, dat vlak): ze snijden
    // dat vlak niet maar liggen erin; alleen hun eindpunten zijn randpunten (zie het paar hieronder).
    std::set<std::tuple<int,int,std::size_t>> in_vlak_rib;
    // Een rechte ribbe die de bol of cilinder van het andere vlak raakt (exact beslist op de dragers, gehele getallen)
    // raakt die drager in één punt T: bij de bol de voet van de loodlijn uit het middelpunt, bij de cilinder het punt
    // van de rechte het dichtst bij de as. Daar heeft de wortelzoeker een dubbele wortel: de afstand groeit
    // kwadratisch, en een punt tot sqrt(2 r 1e-11 schaal) van T telt als wortel. Een tweede wortel 6e-7 mm naast de
    // pool van een bol knipte zo de meridianen vlak bij de pool (generator c68). Alle treffers in die buurt worden T;
    // ligt T buiten de ribbe, dan raakt de ribbe de drager niet en blijft er geen.
    auto raakpunt_rechte=[&](const Kromme& k,const Vl& f,std::vector<Treffer>& tr) {
        if (tr.empty() || f.o.vlak || k.p.size()!=2 || k.g!=1) return;
        const Veld& vf=bron[f.s]->velden[f.i];
        if (!vf.analytisch) return;
        const Analytisch& A=*vf.analytisch;
        const double a[3]={k.p[0].x,k.p[0].y,k.p[0].z},b[3]={k.p[1].x,k.p[1].y,k.p[1].z};
        const double o[3]={A.o.x,A.o.y,A.o.z},z[3]={A.z.x,A.z.y,A.z.z};
        const P d=k.p[1]-k.p[0];
        double s=0;
        if (A.soort==3 && exact::lijn_raakt_bol(a,b,o,A.r)) s=dot(A.o-k.p[0],d)/dot(d,d);
        else if (A.soort==1 && exact::lijn_raakt_cilinder(a,b,o,z,A.r)) {
            const P w=k.p[0]-A.o;
            const double a11=dot(d,d),a12=dot(d,A.z),a22=dot(A.z,A.z),b1=dot(d,w),b2=dot(A.z,w);
            s=(a12*b2-a22*b1)/(a11*a22-a12*a12);
        } else return;
        P T=k.p[0]+d*s;
        const double ruis=4*std::sqrt(2*A.r*1e-11*schaal)+1e-9*schaal;
        for (auto& x:tr) if (norm(x.p-T)>ruis) return; // een treffer ver van T: niet van de raking, niets veranderd
        // Een raakpunt in een eindpunt van de ribbe is dat eindpunt (de voet als double ligt er hoogstens een afronding
        // naast).
        double t;
        if (norm(T-k.p[0])<=1e-9*schaal) { T=k.p[0]; t=0; }
        else if (norm(T-k.p[1])<=1e-9*schaal) { T=k.p[1]; t=1; }
        else if (s>0 && s<1) {
            const auto x=op_kromme(k,T,1e-9*schaal);
            if (!x) return;
            t=*x;
        } else { tr.clear(); return; }
        double u=tr.front().u,v=tr.front().v;
        projecteer(f.o,T,u,v);
        tr.assign(1,Treffer{t,u,v,T});
    };
    auto randpunten=[&](std::size_t fi,std::size_t fj,std::vector<Punt4>& uit) {
        const Vl& rib_vlak=vl[fi];
        const Vl& ander=vl[fj];
        const Lichaam& g=*bron[rib_vlak.s];
        std::vector<int> gezien;
        for (auto& l:rib_vlak.lussen) for (int id:l) {
            const int r=std::abs(id)-1;
            if (std::find(gezien.begin(),gezien.end(),r)!=gezien.end()) continue;
            gezien.push_back(r);
            if (in_vlak_rib.count({rib_vlak.s,r,fj})) {
                const auto& k=g.ribben[r].kromme;
                for (P q:{k.p.front(),k.p.back()}) {
                    Punt4 x{q,0,0,0,0,{}};
                    double u=.5,v=.5,su=.5,sv=.5;
                    startpunt(rib_vlak.o,q,u,v); projecteer(rib_vlak.o,q,u,v);
                    startpunt(ander.o,q,su,sv); projecteer(ander.o,q,su,sv);
                    if (rib_vlak.s==0) { x.u=u; x.v=v; x.s=su; x.r=sv; }
                    else { x.u=su; x.v=sv; x.s=u; x.r=v; }
                    uit.push_back(x);
                }
                continue;
            }
            // Een ribbe die de omhullende doos van het andere vlak niet raakt, snijdt het niet.
            {
                const auto& k=g.ribben[r].kromme;
                P lo{1e300,1e300,1e300},hi=lo*-1.;
                for (P q:k.p) {
                    lo={std::min(lo.x,q.x),std::min(lo.y,q.y),std::min(lo.z,q.z)};
                    hi={std::max(hi.x,q.x),std::max(hi.y,q.y),std::max(hi.z,q.z)};
                }
                const double m=1e-9*schaal;
                if (lo.x>ander.hi.x+m || hi.x<ander.lo.x-m || lo.y>ander.hi.y+m || hi.y<ander.lo.y-m ||
                    lo.z>ander.hi.z+m || hi.z<ander.lo.z-m) continue;
                // Ook niet als ze geen doos van een stuk van de lap raakt.
                if (!ander.o.vlak && !ander.boom().raakt(doosboom::Doos{lo,hi},ruim)) continue;
            }
            auto [it,nieuw]=treffers.try_emplace({rib_vlak.s,r,fj});
            if (nieuw) {
                it->second=kromme_op_vlak(g.ribben[r].kromme,ander,schaal);
                raakpunt_rechte(g.ribben[r].kromme,ander,it->second);
            }
            for (auto& t:it->second) {
                Punt4 x{t.p,0,0,0,0,{}};
                double u=.5,v=.5;
                startpunt(rib_vlak.o,t.p,u,v);
                projecteer(rib_vlak.o,t.p,u,v);
                if (rib_vlak.s==0) { x.u=u; x.v=v; x.s=t.u; x.r=t.v; }
                else { x.u=t.u; x.v=t.v; x.s=u; x.r=v; }
                if (t.t>1e-12 && t.t<1-1e-12) knip_op[{rib_vlak.s,r}].push_back(t.t);
                uit.push_back(x);
            }
        }
    };
    // Twee cilinders met gelijke straal waarvan de assen elkaar snijden, exact beslist op de analytische
    // dragers (gelijke straal, assen niet evenwijdig en in één vlak: exacte determinanten). De mantels raken
    // elkaar in twee punten S- en S+ (op de gemeenschappelijke loodlijn van de assen, op afstand r van hun
    // snijpunt) en de snijkromme valt uiteen in twee ellipsen in de bissectricevlakken van de assen, die
    // elkaar in S- en S+ kruisen (Steinmetz). Marcheren door een raakpunt kan niet; de ellipsen in gesloten
    // vorm wel (rationaal kwadratisch, vier kwarten, S- en S+ als naden).
    struct Gelijk { P x0,e,s[2],n[2]; Kromme ellips[2]; double r=0,ruis=0; };
    auto gelijke_cilinders=[&](const Vl& a,const Vl& b)->std::optional<Gelijk> {
        const auto& va=bron[a.s]->velden[a.i];
        const auto& vb=bron[b.s]->velden[b.i];
        if (!va.analytisch || !vb.analytisch) return std::nullopt;
        const Analytisch &A=*va.analytisch,&B=*vb.analytisch;
        if (A.soort!=1 || B.soort!=1 || !(A.r>0) || A.r!=B.r) return std::nullopt;
        const double za[3]={A.z.x,A.z.y,A.z.z},zb[3]={B.z.x,B.z.y,B.z.z};
        const double oa[3]={A.o.x,A.o.y,A.o.z},ob[3]={B.o.x,B.o.y,B.o.z};
        if (exact::evenwijdig(za,zb) || exact::det_lijnen(za,zb,oa,ob)!=0) return std::nullopt;
        Gelijk g;
        g.r=A.r;
        const P z1=A.z/norm(A.z),z2=B.z/norm(B.z),w=B.o-A.o;
        const double c=dot(z1,z2);
        g.x0=A.o+z1*((dot(w,z1)-c*dot(w,z2))/(1-c*c));
        g.e=kruis(z1,z2);
        const double sinus=norm(g.e);
        g.e=g.e/sinus;
        g.s[0]=g.x0-g.e*g.r; g.s[1]=g.x0+g.e*g.r;
        // Een raakpunt (een rand die een mantel in S raakt) vindt de wortelzoeker tot op deze afstand van S:
        // de afstand tot de mantel groeit daar kwadratisch (kromming 1/r, verschil sin² van de ashoek), en
        // een wortel wordt aanvaard tot 1e-11 schaal.
        g.ruis=4*std::sqrt(2*g.r*1e-11*schaal)/std::max(sinus,1e-3);
        const double h=std::sqrt(.5);
        for (int k=0;k<2;++k) {
            P n=z1+z2*(k?-1.:1.);
            n=n/norm(n);
            g.n[k]=n;
            P m=kruis(n,g.e);
            m=m/norm(m);
            const double cm=dot(m,z1);
            const P M=m*(g.r/std::sqrt(1-cm*cm)),E=g.e*g.r;
            const P q0=g.s[0],q1=g.x0+M,q2=g.s[1],q3=g.x0-M;
            g.ellips[k]=keten({bezier({q0,q1-E,q1},{1,h,1}),bezier({q1,q1+E,q2},{1,h,1}),
                               bezier({q2,q3+E,q3},{1,h,1}),bezier({q3,q3-E,q0},{1,h,1})});
        }
        return g;
    };
    std::vector<std::pair<P,double>> raakpunten;  // S- en S+ van elk paar gelijke cilinders, met de ruis van de wortels
    for (std::size_t i=0;i<nA;++i) for (std::size_t j:kandidaten[i])
        if (auto g=gelijke_cilinders(vl[i],vl[j])) for (P q:g->s) {
            bool al=false;
            for (auto& [x,r]:raakpunten) al=al || (x.x==q.x && x.y==q.y && x.z==q.z);
            if (!al) raakpunten.push_back({q,g->ruis});
        }
    std::vector<Lijn> lijnen;
    // Een rand van het ene vlak die precies in het vlak van een vlak vlak van de andere schil ligt (exact
    // beslist: elke pool in het vlak door drie hoekpunten, orient3d). Ligt het ene vlak bovendien helemaal
    // aan één kant van dat vlak (alle polen, exact), dan raken beide vlakken elkaar alleen langs die randen:
    // het stuk van de rand binnen het vlakke vlak is een koorde van dat vlak, de rand zelf wordt geknipt
    // waar hij de rand van het vlakke vlak kruist (rechte stukken exact met orient2d), en er wordt niet
    // gemarcheerd (een snijlijn langs de rand van een vlak verlaat dat vlak bij elke stap). Een deelribbe in
    // het vlakke vlak ligt op de andere schil: geen buur erover bij het klasseren.
    struct Drie { std::array<double,3> a{},b{},c{}; bool ok=false; int as=0; };
    std::map<std::size_t,Drie> drie_van;
    auto drie=[&](std::size_t gi)->const Drie& {
        auto [it,nieuw]=drie_van.try_emplace(gi);
        if (!nieuw) return it->second;
        Drie& d=it->second;
        const Lichaam& g=*bron[vl[gi].s];
        // Een vlak met zijn exacte drager (punt o, assen x en z x y): drie punten op de drager zelf. De randen
        // zijn uitgerekend en kunnen afgerond zijn (een rand in y = 730 op 730,00000000000023).
        const Veld& vd=g.velden[vl[gi].i];
        if (vd.analytisch && vd.analytisch->soort==0 && assen_exact(*vd.analytisch)) {
            const auto& a=*vd.analytisch;
            const P b=a.o+a.x,c=a.o+kruis(a.z,a.x);
            const P n=kruis(b-a.o,c-a.o);
            if (norm(n)>0) {
                d.a={a.o.x,a.o.y,a.o.z}; d.b={b.x,b.y,b.z}; d.c={c.x,c.y,c.z};
                d.as=std::abs(n.x)>=std::abs(n.y) && std::abs(n.x)>=std::abs(n.z)?0:std::abs(n.y)>=std::abs(n.z)?1:2;
                d.ok=true;
                return d;
            }
        }
        std::vector<P> q;
        for (auto& l:vl[gi].lussen) for (int id:l) for (P x:g.ribben[std::size_t(std::abs(id)-1)].kromme.p) q.push_back(x);
        if (q.size()<3) return d;
        std::size_t b=0,c=0;
        double lb=0,lc=0;
        for (std::size_t k=1;k<q.size();++k) if (norm(q[k]-q[0])>lb) { lb=norm(q[k]-q[0]); b=k; }
        for (std::size_t k=1;k<q.size();++k) if (norm(kruis(q[b]-q[0],q[k]-q[0]))>lc) { lc=norm(kruis(q[b]-q[0],q[k]-q[0])); c=k; }
        if (!(lc>0)) return d;
        d.a={q[0].x,q[0].y,q[0].z}; d.b={q[b].x,q[b].y,q[b].z}; d.c={q[c].x,q[c].y,q[c].z};
        const P n=kruis(q[b]-q[0],q[c]-q[0]);
        d.as=std::abs(n.x)>=std::abs(n.y) && std::abs(n.x)>=std::abs(n.z)?0:std::abs(n.y)>=std::abs(n.z)?1:2;
        d.ok=true;
        return d;
    };
    auto zijde_van=[](const Drie& d,P q) { const double x[3]={q.x,q.y,q.z}; return exact::orient3d(d.a.data(),d.b.data(),d.c.data(),x); };
    // Ligt vlak f (exact) helemaal aan één kant van het vlak d (hoogstens rakend)? 1 of -1; 2: in het vlak;
    // 0: aan beide kanten of niet te beslissen. Een cilindermantel die het vlak raakt (as evenwijdig op
    // afstand r, exact), anders de polen van de drager (of van de rand bij een vlak vlak; positieve gewichten).
    auto kant=[&](std::size_t f,const Drie& d)->int {
        const Vl& F=vl[f];
        const Lichaam& gf=*bron[F.s];
        const Veld& v=gf.velden[F.i];
        if (v.analytisch && v.analytisch->soort==1) {
            const auto& a=*v.analytisch;
            const double o[3]={a.o.x,a.o.y,a.o.z},z[3]={a.z.x,a.z.y,a.z.z};
            if (const int r=exact::cilinder_raakt_vlak(d.a.data(),d.b.data(),d.c.data(),o,z,a.r)) return r;
        }
        int boven=0,onder=0;
        bool positief=true;
        auto neem=[&](P q) { const int z=zijde_van(d,q); boven+=z>0; onder+=z<0; };
        // Een cilinder- of kegelvlak met de as loodrecht op het vlak (exact): de hoogte is lineair langs elke
        // beschrijvende, het vlak bereikt zijn uitersten op zijn rand. Dan de rand, niet de lap (die steekt een
        // marge buiten het vlak uit).
        bool langs_as=false;
        if (v.analytisch && (v.analytisch->soort==1 || v.analytisch->soort==2)) {
            const auto& a=*v.analytisch;
            const double z[3]={a.z.x,a.z.y,a.z.z};
            // Exact: de as staat loodrecht op het vlak als ze loodrecht staat op twee richtingen in het vlak.
            langs_as=exact::loodrecht(z,d.a.data(),d.b.data()) && exact::loodrecht(z,d.a.data(),d.c.data());
        }
        // Een cilindervlak waarvan de rand aan één kant van het vlak ligt: het deel van de (onbegrensde) cilinder aan
        // de andere kant is samenhangend en onbegrensd, het vlak begrensd, en de rand komt er niet in; dus ligt het vlak
        // er helemaal buiten. Zo ook een vlak dat het vlak alleen langs een naad (een beschrijvende) raakt.
        if (v.lap.gu && !langs_as && v.analytisch && v.analytisch->soort==1) {
            int rb=0,ro=0;
            bool pos=true;
            for (auto& l:F.lussen) for (int id:l) {
                const auto& k=gf.ribben[std::size_t(std::abs(id)-1)].kromme;
                for (P q:k.p) { const int z=zijde_van(d,q); rb+=z>0; ro+=z<0; }
                for (double w:k.w) pos=pos && w>0;
            }
            if (pos && (rb>0)!=(ro>0)) return rb>0?1:-1;
        }
        // Een bolvlak waarvan de rand (polen van de randkrommen, positieve gewichten) aan één kant van het vlak ligt
        // en met een ribbe helemaal in het vlak (de eindboog van een afronding op het vlak van haar eindstrook). De
        // open kap aan de andere kant is samenhangend en de rand komt er niet in: ze ligt helemaal in het bolvlak of
        // er helemaal buiten. Ze ligt erbuiten als het bolvlak naast die ribbe naar de kant van de rand loopt
        // (het vlak ligt links van zijn rand om de uitwendige normaal). De lap zelf steekt een marge buiten het
        // vlak uit en beslist niets.
        if (v.lap.gu && !langs_as && v.analytisch && v.analytisch->soort==3) {
            int rb=0,ro=0;
            bool pos=true;
            int in=0;
            for (auto& l:F.lussen) for (int id:l) {
                const auto& k=gf.ribben[std::size_t(std::abs(id)-1)].kromme;
                bool alle_nul=true;
                for (P q:k.p) { const int z=zijde_van(d,q); rb+=z>0; ro+=z<0; alle_nul=alle_nul && z==0; }
                for (double w:k.w) pos=pos && w>0;
                if (alle_nul && !in) in=id;
            }
            if (pos && in && (rb>0)!=(ro>0)) {
                // Exact: de ribbe is een boog van de snijcirkel van het vlak met de bol; naast haar loopt het bolvlak
                // (links van de ribbe om de uitwendige normaal nb) in de richting nb x t. Met t = k n x (q - o) (de
                // raaklijn aan de cirkel, n de normaal van het vlak) is n.(nb x t) = zin k |n x (q - o)|²: het teken
                // is de zin van het bolvlak maal de draaizin van de boog om n, en die volgt uit de eerste drie polen
                // (positieve gewichten, een boog van een cirkel: de veelhoek draait mee). Vroeger op een punt 1e-3 r
                // naast de ribbe getoetst.
                const auto& a=*v.analytisch;
                const Kromme e=in>0?gf.ribben[std::size_t(in-1)].kromme:nurbs::keer(gf.ribben[std::size_t(-in-1)].kromme);
                if (e.g==2 && e.p.size()>=3) {
                    const double q0[3]={e.p[0].x,e.p[0].y,e.p[0].z},q1[3]={e.p[1].x,e.p[1].y,e.p[1].z},
                                 q2[3]={e.p[2].x,e.p[2].y,e.p[2].z};
                    const int z=exact::draaizin(d.a.data(),d.b.data(),d.c.data(),q0,q1,q2)*(a.zin?1:-1);
                    if (z!=0) return (z>0)==(rb>0)?(rb>0?1:-1):0;
                }
            }
        }
        if (v.lap.gu && !langs_as) {
            for (auto& rij:v.lap.p) for (P q:rij) neem(q);
            for (auto& rij:v.lap.w) for (double w:rij) positief=positief && w>0;
        } else for (auto& l:F.lussen) for (int id:l) {
            const auto& k=gf.ribben[std::size_t(std::abs(id)-1)].kromme;
            for (P q:k.p) neem(q);
            for (double w:k.w) positief=positief && w>0;
        }
        if (!positief || (boven && onder)) return 0;
        return boven?1:onder?-1:2;
    };
    // Het andere vlak (index in vl) aan ribbe r van vlak f.
    auto buur=[&](std::size_t f,int r)->std::optional<std::size_t> {
        const Lichaam& g=*bron[vl[f].s];
        for (std::size_t k=0;k<g.velden.size();++k) if (k!=vl[f].i)
            for (auto& l:g.velden[k].lussen) for (int id:l) if (std::abs(id)-1==r) return (vl[f].s?nA:0)+k;
        return std::nullopt;
    };
    // Een cilindermantel die het vlak van een vlak vlak raakt (as evenwijdig aan het vlak op afstand precies r,
    // exact: cilinder_raakt_vlak) snijdt dat vlak niet: ze raken elkaar langs één beschrijvende. Zo'n paar
    // krijgt geen snijlijn (de ligging is aan beide kanten van de raaklijn dezelfde). Een rand van het vlakke
    // vlak die de raaklijn kruist, raakt de mantel daar: het punt volgt exact in het vlak (twee krommen in
    // één vlak kruisen elkaar dwars); de wortelzoeker vindt het in de ruimte alleen tot op de ruis van een
    // dubbel nulpunt, en die wortels worden dat punt.
    std::set<std::pair<std::size_t,std::size_t>> raakt_vlak;
    for (std::size_t i=0;i<nA;++i) for (std::size_t j:kandidaten[i]) for (int z=0;z<2;++z) {
        const std::size_t gi=z?j:i,fi=z?i:j;
        if (!vl[gi].o.vlak || weg[gi] || weg[fi] || !overlap(vl[gi],vl[fi],1e-9*schaal)) continue;
        const Veld& v=bron[vl[fi].s]->velden[vl[fi].i];
        if (!v.analytisch || v.analytisch->soort!=1) continue;
        const Drie& d=drie(gi);
        if (!d.ok) continue;
        const auto& a=*v.analytisch;
        const double o[3]={a.o.x,a.o.y,a.o.z},zz[3]={a.z.x,a.z.y,a.z.z};
        const int raakt=exact::cilinder_raakt_vlak(d.a.data(),d.b.data(),d.c.data(),o,zz,a.r);
        if (spoor && !raakt) std::fprintf(stderr,"boolean: mantel %zu en vlak %zu: o (%.17g,%.17g,%.17g) z (%.17g,%.17g,%.17g) r %.17g; vlak (%.17g,%.17g,%.17g) (%.17g,%.17g,%.17g) (%.17g,%.17g,%.17g)\n",
                                          fi,gi,o[0],o[1],o[2],zz[0],zz[1],zz[2],a.r,d.a[0],d.a[1],d.a[2],d.b[0],d.b[1],d.b[2],d.c[0],d.c[1],d.c[2]);
        if (!raakt) continue;
        raakt_vlak.insert({i,j});
        const P A{d.a[0],d.a[1],d.a[2]},B{d.b[0],d.b[1],d.b[2]},C{d.c[0],d.c[1],d.c[2]};
        P n=kruis(B-A,C-A);
        n=n/norm(n);
        const P as=a.z/norm(a.z),voet=a.o-n*dot(a.o-A,n);
        const Kromme lijn=nurbs::lijn(voet-as*(2*schaal),voet+as*(2*schaal));
        const Lichaam& gg=*bron[vl[gi].s];
        for (auto& lg:vl[gi].lussen) for (int idg:lg) {
            const Kromme& kg=gg.ribben[std::size_t(std::abs(idg)-1)].kromme;
            for (auto [t1,t2]:kruisingen(lijn,kg,n,1e-9*schaal)) {
                const P q=kg(t2);
                auto [x,dg]=kg.raak(t2);
                const double sinus=norm(kruis(as,dg))/std::max(1e-300,norm(dg));
                const double ruis=4*std::sqrt(2*a.r*1e-11*schaal)/std::max(sinus,1e-3);
                bool al=false;
                for (auto& [y,r]:raakpunten) al=al || norm(y-q)<=r;
                if (!al) raakpunten.push_back({q,ruis});
                if (spoor) std::fprintf(stderr,"boolean: mantel %zu raakt vlak %zu; rand raakt de mantel in (%.17g,%.17g,%.17g)\n",fi,gi,q.x,q.y,q.z);
            }
        }
    }
    // Andere paren analytische dragers die elkaar exact raken zonder te snijden (bol en vlak, torus en vlak, twee
    // bollen, bol en cilinder, twee cilinders, torus en cilinder of bol op dezelfde as): ook geen snijlijn. De
    // ligging is aan beide kanten van het raakpunt of de raakkromme dezelfde; de vlakken worden geklasseerd
    // zoals elk vlak zonder snijlijn.
    for (std::size_t i=0;i<nA;++i) for (std::size_t j:kandidaten[i]) {
        if (raakt_vlak.count({i,j}) || weg[i] || weg[j] || !overlap(vl[i],vl[j],1e-9*schaal)) continue;
        const Veld& vi=bron[vl[i].s]->velden[vl[i].i];
        const Veld& vj=bron[vl[j].s]->velden[vl[j].i];
        auto drager=[&](std::size_t f,const Veld& v)->int {
            if (vl[f].o.vlak) return drie(f).ok?0:-1;
            return v.analytisch?v.analytisch->soort:-1;
        };
        const int si=drager(i,vi),sj=drager(j,vj);
        if (si<0 || sj<0 || (si==0 && sj==0)) continue;
        auto drie_d=[](const std::array<double,3>& x){ return x.data(); };
        auto raken=[&](std::size_t f,const Veld& v,int sf,std::size_t h,const Veld& w,int sh)->bool {
            if (sf==0) {
                const Drie& d=drie(f);
                const auto& b=*w.analytisch;
                const double o[3]={b.o.x,b.o.y,b.o.z},z[3]={b.z.x,b.z.y,b.z.z};
                if (sh==3) return exact::bol_raakt_vlak(drie_d(d.a),drie_d(d.b),drie_d(d.c),o,b.r);
                if (sh==4) return exact::torus_raakt_vlak(drie_d(d.a),drie_d(d.b),drie_d(d.c),o,z,b.r);
                return false;
            }
            if (sh==0 || !v.analytisch || !w.analytisch) return false;
            const auto& a=*v.analytisch;
            const auto& b=*w.analytisch;
            const double oa[3]={a.o.x,a.o.y,a.o.z},za[3]={a.z.x,a.z.y,a.z.z};
            const double ob[3]={b.o.x,b.o.y,b.o.z},zb[3]={b.z.x,b.z.y,b.z.z};
            if (sf==3 && sh==3) return exact::bollen_raken(oa,a.r,ob,b.r);
            if (sf==3 && sh==1) return exact::bol_raakt_cilinder(oa,a.r,ob,zb,b.r);
            if (sf==1 && sh==1) return exact::cilinders_raken(oa,za,a.r,ob,zb,b.r);
            if (sf==4 && sh==1) return exact::torus_raakt_cilinder(oa,za,a.k,a.r,ob,zb,b.r);
            if (sf==4 && sh==3) return exact::torus_raakt_bol(oa,za,a.k,a.r,ob,b.r);
            return false;
        };
        // Een cilinder en een torus met dezelfde as en de straal van de middencirkel snijden elkaar alleen in de boven-
        // en ondercirkel van de buis (hoogte -r en r). Ligt de rand van het cilindervlak (polen, positieve gewichten)
        // tussen die hoogtes, dan raakt het vlak die cirkels hoogstens op zijn rand (de hoogte is lineair op de
        // cilinder, haar uitersten liggen op de rand): geen snijlijn. Zo een strook van een veeg langs een cirkelribbe
        // tegen de torus om die ribbe.
        auto langs_rand=[&](std::size_t f,const Veld& v,int sf,const Veld& w,int sh)->bool {
            if (sf!=1 || sh!=4) return false;
            const auto& a=*v.analytisch;
            const auto& b=*w.analytisch;
            const double oa[3]={a.o.x,a.o.y,a.o.z},za[3]={a.z.x,a.z.y,a.z.z};
            const double ob[3]={b.o.x,b.o.y,b.o.z},zb[3]={b.z.x,b.z.y,b.z.z};
            if (!exact::torus_cilinder_middencirkel(ob,zb,b.k,oa,za,a.r)) return false;
            // Bij een spiltorus met 2R <= r snijdt de cilinder ook de binnenste tak (afstand tot de as -(R + r cos v)), op
            // hoogte sqrt(r^2 - 4R^2). Een torusvlak op de buitenste tak (een kap tot de top) raakt die niet. De tak van
            // het vlak: het exacte teken van |p - o|² + R² - r² in een punt p van de lap (exact::torus_tak: 2 R rho op de
            // buitenste tak, -2 R rho op de binnenste). Vroeger: de residuen van beide takken, met een factor 4 ertussen.
            if (!(2*b.k>b.r)) {
                if (!w.lap.gu || !(b.k>0)) return false;
                const P q=w.lap(.5,.5).p;
                const double qq[3]={q.x,q.y,q.z};
                if (exact::torus_tak(qq,ob,b.k,b.r)<=0) return false;
            }
            const Lichaam& g=*bron[vl[f].s];
            for (auto& l:vl[f].lussen) for (int id:l) {
                const auto& k=g.ribben[std::size_t(std::abs(id)-1)].kromme;
                for (double x:k.w) if (!(x>0)) return false;
                for (P q:k.p) {
                    const double qq[3]={q.x,q.y,q.z};
                    if (exact::hoogte_min(qq,ob,zb,b.r)>0 || exact::hoogte_min(qq,ob,zb,-b.r)<0) return false;
                }
            }
            return true;
        };
        const bool rand=langs_rand(i,vi,si,vj,sj) || langs_rand(j,vj,sj,vi,si);
        if (!rand && !raken(i,vi,si,j,vj,sj) && !raken(j,vj,sj,i,vi,si)) continue;
        raakt_vlak.insert({i,j});
        if (spoor) std::fprintf(stderr,"boolean: vlakken %zu en %zu %s (dragers %d en %d), geen snijlijn\n",
                                i,j-nA,rand?"snijden elkaar alleen op de rand van het cilindervlak":"raken elkaar exact",si,sj);
    }
    std::set<std::tuple<std::size_t,int,int>> rand_gedaan;
    std::vector<std::tuple<int,int,std::size_t>> rand_in;  // (schil, ribbe, vlak): deelribben in dat vlak
    auto rand_in_vlak=[&](std::size_t gi,std::size_t fi)->bool {
        const Vl& G=vl[gi];
        const Vl& F=vl[fi];
        if (!G.o.vlak) return false;
        const Drie& d=drie(gi);
        if (!d.ok) return false;
        const Lichaam& gf=*bron[F.s];
        std::vector<int> randen;
        for (auto& l:F.lussen) for (int id:l) {
            const int r=std::abs(id)-1;
            if (std::find(randen.begin(),randen.end(),r)!=randen.end()) continue;
            const auto& k=gf.ribben[std::size_t(r)].kromme;
            bool in=true;
            for (P q:k.p) in=in && zijde_van(d,q)==0;
            for (double w:k.w) in=in && w>0;
            if (in) randen.push_back(r);
        }
        if (randen.empty()) return false;
        const int kF=kant(fi,d);
        if (kF!=1 && kF!=-1) {
            if (omgeving_gezet("WKERN_ROND_SPOOR"))
                std::fprintf(stderr,"boolean: %zu randen van vlak %zu in vlak %zu, maar het vlak ligt niet aan één kant\n",
                             randen.size(),fi,gi);
            return false;
        }
        const Lichaam& gg=*bron[G.s];
        const int ax=(d.as+1)%3,ay=(d.as+2)%3;
        auto twee=[&](P q) { const double c[3]={q.x,q.y,q.z}; return std::array<double,2>{c[ax],c[ay]}; };
        const P nG=kruis(G.o.x,G.o.y);
        for (int r:randen) {
            if (!rand_gedaan.insert({gi,F.s,r}).second) continue;
            // Liggen de twee vlakken aan de ribbe aan dezelfde kant, dan raakt het lichaam het vlak alleen langs
            // de ribbe: geen koorde, en de ligging gaat gewoon over de ribbe heen (beide kanten liggen gelijk).
            const auto b=buur(fi,r);
            const int kB=b?kant(*b,d):0;
            if (kB!=-kF) continue;
            rand_in.push_back({F.s,r,gi});
            const Kromme& k=gf.ribben[std::size_t(r)].kromme;
            const bool recht=k.p.size()==2;
            std::vector<double> ts{0,1};
            for (auto& l:G.lussen) for (int idg:l) {
                const int rg=std::abs(idg)-1;
                const Kromme& kg=gg.ribben[std::size_t(rg)].kromme;
                if (recht && kg.p.size()==2) {
                    const auto a=twee(k.p[0]),b=twee(k.p[1]),c=twee(kg.p[0]),e=twee(kg.p[1]);
                    const int o1=exact::orient2d(a.data(),b.data(),c.data()),o2=exact::orient2d(a.data(),b.data(),e.data());
                    const int o3=exact::orient2d(c.data(),e.data(),a.data()),o4=exact::orient2d(c.data(),e.data(),b.data());
                    // Parameter van q op het stuk p0 p1 (q ligt erop).
                    auto par=[](const std::array<double,2>& p0,const std::array<double,2>& p1,const std::array<double,2>& q) {
                        const double dx=p1[0]-p0[0],dy=p1[1]-p0[1];
                        return ((q[0]-p0[0])*dx+(q[1]-p0[1])*dy)/(dx*dx+dy*dy);
                    };
                    // Ligt q (op de drager van p0 p1) strikt tussen p0 en p1? Exact op de coördinaten.
                    auto tussen=[](const std::array<double,2>& p0,const std::array<double,2>& p1,const std::array<double,2>& q) {
                        const int i=p0[0]!=p1[0]?0:1;
                        return (p0[i]<q[i] && q[i]<p1[i]) || (p1[i]<q[i] && q[i]<p0[i]);
                    };
                    if (o1*o2<0 && o3*o4<0) {
                        const double ux=b[0]-a[0],uy=b[1]-a[1],vx=e[0]-c[0],vy=e[1]-c[1];
                        const double den=ux*vy-uy*vx;
                        const double t=((c[0]-a[0])*vy-(c[1]-a[1])*vx)/den,t2=((c[0]-a[0])*uy-(c[1]-a[1])*ux)/den;
                        ts.push_back(std::clamp(t,0.,1.));
                        knip_op[{G.s,rg}].push_back(std::clamp(t2,0.,1.));
                        continue;
                    }
                    if (o1==0 && tussen(a,b,c)) ts.push_back(par(a,b,c));
                    if (o2==0 && tussen(a,b,e)) ts.push_back(par(a,b,e));
                    if (o3==0 && tussen(c,e,a)) knip_op[{G.s,rg}].push_back(par(c,e,a));
                    if (o4==0 && tussen(c,e,b)) knip_op[{G.s,rg}].push_back(par(c,e,b));
                } else for (auto [t1,t2]:kruisingen(k,kg,nG,1e-9*schaal)) {
                    ts.push_back(t1);
                    if (t2>1e-12 && t2<1-1e-12) knip_op[{G.s,rg}].push_back(t2);
                }
            }
            std::stable_sort(ts.begin(),ts.end());
            ts.erase(std::unique(ts.begin(),ts.end()),ts.end());
            for (double t:ts) if (t>0 && t<1) knip_op[{F.s,r}].push_back(t);
            for (std::size_t m=1;m<ts.size();++m) {
                const double t0=ts[m-1],t1=ts[m];
                if (!in_vlak(G,k((t0+t1)/2),true)) continue;
                Kromme stuk=k;
                if (t1<1) stuk=knip(stuk,t1).first;
                if (t0>0) stuk=knip(stuk,t0/t1).second;
                stuk.p.front()=t0>0?k(t0):k.p.front();
                stuk.p.back()=t1<1?k(t1):k.p.back();
                Lijn ln;
                ln.fa=gi; ln.fb=fi; ln.enkel=true; ln.k=stuk;
                const int n=std::max(8,8*vakken(stuk));
                double u=.5,v=.5,su=.5,sv=.5;
                for (int q=0;q<=n;++q) {
                    const double t=double(q)/n;
                    auto [x,dx]=stuk.raak(t);
                    if (q==0) { x=stuk.p.front(); startpunt(G.o,x,u,v); startpunt(F.o,x,su,sv); }
                    if (q==n) x=stuk.p.back();
                    projecteer(G.o,x,u,v);
                    projecteer(F.o,x,su,sv);
                    const double l=norm(dx);
                    ln.p.push_back({x,u,v,su,sv,l>0?dx/l:dx});
                }
                ln.va=knopen.id(ln.p.front().p);
                ln.vb=knopen.id(ln.p.back().p);
                lijnen.push_back(std::move(ln));
            }
        }
        if (omgeving_gezet("WKERN_ROND_SPOOR"))
            std::fprintf(stderr,"boolean: %zu randen van vlak %zu in vlak %zu, geen snijlijn gemarcheerd\n",randen.size(),fi,gi);
        return true;
    };
    // Een vlak vlak G met één lus waarvan elke ribbe ook een ribbe is van een vlak op hetzelfde oppervlak als F (een
    // cilinder, kegel of bol, exact: zelfde_oppervlak): F en G snijden elkaar alleen in die rand (het vlak snijdt het
    // oppervlak in één kegelsnede, en die is de rand van G), en die ligt al als koorde in F (de rand van zijn
    // samenvallende partners). Geen tweede snijlijn erover.
    auto rand_op_partners=[&](std::size_t fi,std::size_t gi) {
        if (!vl[gi].o.vlak || vl[fi].o.vlak || mantel[fi].empty() || vl[gi].lussen.size()!=1) return false;
        const Veld& vf=bron[vl[fi].s]->velden[vl[fi].i];
        if (!vf.analytisch || vf.analytisch->soort<1 || vf.analytisch->soort>3) return false;
        const Lichaam& gg=*bron[vl[gi].s];
        for (int id:vl[gi].lussen.front()) {
            const int r=std::abs(id);
            bool gevonden=false;
            for (std::size_t k=0;k<gg.velden.size() && !gevonden;++k) {
                const Veld& w=gg.velden[k];
                if (k==vl[gi].i || !w.analytisch || !zelfde_oppervlak(*vf.analytisch,*w.analytisch)) continue;
                for (auto& l:w.lussen) for (int q:l) gevonden=gevonden || std::abs(q)==r;
            }
            if (!gevonden) return false;
        }
        return true;
    };
    // Twee vlakken aan weerszijden van een vlak P (exact: kant, alle polen met positieve gewichten, of de rand bij een
    // mantel met de as loodrecht op P) snijden elkaar niet dwars: alles wat ze gemeen hebben ligt in P, op hun rand of
    // waar ze P raken (een gladde aansluiting: een bocht op een rechte buis langs hun gemeenschappelijke eindcirkel, een
    // halve bol op een cilinder). Zo'n paar krijgt geen snijlijn; marcheren langs die rand kan niet (de dragers raken
    // elkaar er) en de lusvinder vindt er een kritiek punt. P: het vlak van een vlak vlak naast een van beide.
    std::map<std::pair<std::size_t,std::size_t>,int> kant_van;
    auto kant_c=[&](std::size_t f,std::size_t vlak)->int {
        auto [it,nieuw]=kant_van.try_emplace({f,vlak},0);
        if (nieuw) it->second=kant(f,drie(vlak));
        return it->second;
    };
    std::map<std::size_t,std::vector<std::size_t>> vlakke_buren;
    auto buren=[&](std::size_t f)->const std::vector<std::size_t>& {
        auto [it,nieuw]=vlakke_buren.try_emplace(f);
        if (!nieuw) return it->second;
        for (auto& l:vl[f].lussen) for (int id:l) if (auto b=buur(f,std::abs(id)-1))
            if (vl[*b].o.vlak && drie(*b).ok && std::find(it->second.begin(),it->second.end(),*b)==it->second.end())
                it->second.push_back(*b);
        return it->second;
    };
    auto gescheiden=[&](std::size_t i,std::size_t j) {
        if (vl[i].o.vlak && vl[j].o.vlak) return false;
        for (std::size_t f:{i,j}) for (std::size_t b:buren(f)) {
            const int ki=kant_c(i,b);
            if (ki!=1 && ki!=-1) continue;
            if (kant_c(j,b)==-ki) return true;
        }
        return false;
    };
    // Tijd per deel (alleen met WKERN_KLOK).
    double t_rand=0,t_knip=0,t_mar=0;
    auto nu=[]{ return std::chrono::steady_clock::now(); };
    auto sinds=[&](auto a){ return std::chrono::duration<double>(nu()-a).count(); };
    for (std::size_t i=0;i<nA;++i) for (std::size_t j:kandidaten[i]) {
        if (weg[i] || weg[j] || !overlap(vl[i],vl[j],1e-9*schaal)) continue;
        if (naast_elkaar.count({i,j})) continue;
        // Een vlak naast een samenvallend vlak (of tegenover een vlak met gaten uit de andere schil) raakt het andere vlak
        // alleen langs de rand: niet snijden. Ligt er wel een ribbe van dat vlak in het vlak met haar buurvlak aan de
        // andere kant (een gladde aansluiting in het vlak: een bocht op een buis, gesneden in hun gemeenschappelijke
        // eindcirkel), dan ligt die ribbe op de andere schil (rand_in_vlak): de ligging mag er niet overheen naar het
        // buurvlak.
        if (!extra[i].empty() || !extra[j].empty() || (!raakt_alleen.empty() && raakt_alleen.count({i,j}))) {
            if (!rand_in_vlak(i,j)) rand_in_vlak(j,i);
            continue;
        }
        if (vl[i].o.vlak && vl[j].o.vlak) {
            const P na=kruis(vl[i].o.x,vl[i].o.y),nb=kruis(vl[j].o.x,vl[j].o.y);
            if (norm(kruis(na,nb))<1e-12) continue;
        }
        // Geen stuk van de ene drager raakt een stuk van de andere: geen snijpunten.
        else if (!vl[i].boom().raakt(vl[j].boom(),ruim)) continue;
        if (raakt_vlak.count({i,j})) continue;
        if (mantel_zin.count({i,j})) continue;
        if (rand_op_partners(i,j) || rand_op_partners(j,i)) continue;
        if (rand_in_vlak(i,j) || rand_in_vlak(j,i)) continue;
        if (gescheiden(i,j)) {
            if (spoor) std::fprintf(stderr,"boolean: paar %zu %zu aan weerszijden van een vlak, geen snijlijn\n",i,j-nA);
            continue;
        }
        // Een ribbe precies in het vlak van het andere (vlakke) vlak, terwijl haar vlak aan beide kanten ligt (anders
        // nam rand_in_vlak het paar al): ze ligt in de snijlijn. Geen wortels langs haar (ze raakt het vlak overal),
        // alleen haar eindpunten; het marcheren loopt van daar verder over de rest van de snijlijn.
        for (int z=0;z<2;++z) {
            const std::size_t fi=z?j:i,fj=z?i:j;
            if (!vl[fj].o.vlak) continue;
            const Drie& d=drie(fj);
            if (!d.ok) continue;
            const Lichaam& gf=*bron[vl[fi].s];
            for (auto& l:vl[fi].lussen) for (int id:l) {
                const int r=std::abs(id)-1;
                const auto& k=gf.ribben[std::size_t(r)].kromme;
                bool in=true;
                for (P q:k.p) in=in && zijde_van(d,q)==0;
                for (double w:k.w) in=in && w>0;
                if (in) in_vlak_rib.insert({vl[fi].s,r,fj});
            }
        }
        std::vector<Punt4> pt;
        auto ta=nu();
        randpunten(i,j,pt);
        randpunten(j,i,pt);
        t_rand+=sinds(ta);
        // Een randpunt bij een raakpunt van gelijke cilinders is dat raakpunt (zie gelijke_cilinders).
        for (auto& x:pt) for (auto& [q,ruis]:raakpunten) if (norm(x.p-q)<=ruis) {
            x.p=q;
            double u=.5,v=.5;
            startpunt(vl[i].o,q,u,v); projecteer(vl[i].o,q,u,v); x.u=u; x.v=v;
            u=v=.5;
            startpunt(vl[j].o,q,u,v); projecteer(vl[j].o,q,u,v); x.s=u; x.r=v;
        }
        std::vector<Punt4> uniek;
        for (auto& x:pt) {
            bool dubbel=false;
            for (auto& y:uniek) dubbel=dubbel || norm(x.p-y.p)<=1e-9*schaal;
            if (!dubbel) uniek.push_back(x);
        }
        if (omgeving_gezet("WKERN_ROND_SPOOR")) {
            std::fprintf(stderr,"boolean: paar %zu %zu randpunten %zu\n",i,j-nA,uniek.size());
            for (std::size_t f:{i,j}) std::fprintf(stderr,"   vlak %zu: %s doos (%g,%g,%g)-(%g,%g,%g)\n",f,vl[f].o.vlak?"vlak":"lap",
                                                    vl[f].lo.x,vl[f].lo.y,vl[f].lo.z,vl[f].hi.x,vl[f].hi.y,vl[f].hi.z);
            for (std::size_t k=0;k<uniek.size() && k<8;++k)
                std::fprintf(stderr,"   randpunt (%.17g,%.17g,%.17g)\n",uniek[k].p.x,uniek[k].p.y,uniek[k].p.z);
        }
        // Gesloten snijlussen zonder randpunt (lappen_lus.cpp): de drager van het ene vlak impliciet, de lap van het
        // andere gedeeld tot geen lus binnen één stuk past; de kruisingen met de grenzen van de stukken zijn
        // beginpunten. Een vlak vlak is impliciet zijn vlak; anders een lap met etiket cilinder, kegel of bol. Twee
        // lappen zonder etiket: nog niet (open, docs/INGELEZEN.md).
        std::vector<Punt4> lusp;
        // Een vlak vlak tegen een bol: exact beslist (gehele getallen) of het vlak de bol raakt of mist; dan geen
        // snijlijn (een raakpunt is geen kromme).
        if (vl[i].o.vlak!=vl[j].o.vlak) {
            const std::size_t gi=vl[i].o.vlak?i:j,fi=vl[i].o.vlak?j:i;
            const Veld& vf=bron[vl[fi].s]->velden[vl[fi].i];
            if (vf.analytisch && vf.analytisch->soort==3 && drie(gi).ok) {
                const Drie& d=drie(gi);
                const auto& a=*vf.analytisch;
                const auto g=exact::detail::geheel<13>({d.a[0],d.a[1],d.a[2],d.b[0],d.b[1],d.b[2],d.c[0],d.c[1],d.c[2],a.o.x,a.o.y,a.o.z,a.r});
                const algebra::Geheel ux=g[3]-g[0],uy=g[4]-g[1],uz=g[5]-g[2],vx=g[6]-g[0],vy=g[7]-g[1],vz=g[8]-g[2];
                const algebra::Geheel nx=uy*vz-uz*vy,ny=uz*vx-ux*vz,nz=ux*vy-uy*vx;
                const algebra::Geheel h=nx*(g[9]-g[0])+ny*(g[10]-g[1])+nz*(g[11]-g[2]);
                if ((h*h-g[12]*g[12]*(nx*nx+ny*ny+nz*nz)).teken()>=0) {
                    if (spoor) std::fprintf(stderr,"boolean: paar %zu %zu: het vlak raakt of mist de bol (exact)\n",i,j-nA);
                    continue;
                }
            }
        }
        // Een vlak tegen een kegelsnede in gesloten vorm: ook zonder randpunt verder (een gesloten kegelsnede helemaal
        // binnen beide vlakken, zie hieronder). Vroeger stopte zo'n paar hier: een bol die onder een vlak uitsteekt,
        // kreeg zijn snijcirkel niet als die geen rand van de bollap kruiste (stil fout).
        bool kegel_eigen=false;
        {
            std::size_t fi=nA+vl.size(),gi=fi; // fi: de lap, gi: het impliciete vlak
            std::optional<Impliciet> f;
            // Paren met een eigen exacte route hebben de lusvinder niet nodig: vlak tegen een kegelsnede in gesloten
            // vorm (die vindt ook een gesloten kegelsnede), gelijke cilinders (Steinmetz).
            bool eigen=false;
            if (vl[i].o.vlak!=vl[j].o.vlak) {
                const std::size_t g2=vl[i].o.vlak?i:j,f2=vl[i].o.vlak?j:i;
                const Veld& vf=bron[vl[f2].s]->velden[vl[f2].i];
                eigen=vf.analytisch && vf.analytisch->soort>=1 && vf.analytisch->soort<=3 &&
                      vlak_snede(*vf.analytisch,vl[g2].o.c,kruis(vl[g2].o.x,vl[g2].o.y)).has_value();
                kegel_eigen=eigen;
            }
            eigen=eigen || gelijke_cilinders(vl[i],vl[j]).has_value();
            if (eigen) {}
            else if (vl[i].o.vlak!=vl[j].o.vlak) {
                gi=vl[i].o.vlak?i:j; fi=vl[i].o.vlak?j:i;
                f=impliciet_vlak(vl[gi].o.c,kruis(vl[gi].o.x,vl[gi].o.y));
            } else if (!vl[i].o.vlak) {
                for (std::size_t z:{j,i}) {
                    const Veld& v=bron[vl[z].s]->velden[vl[z].i];
                    if (!f && v.analytisch) if ((f=impliciet(*v.analytisch))) { gi=z; fi=z==i?j:i; }
                }
            }
            if (f) {
                const Vl& F=vl[fi];
                double u0=0,u1=1,v0=0,v1=1;
                if (!F.volledig) {
                    u0=v0=1e300; u1=v1=-1e300;
                    for (auto& l:F.poly()) for (Q2 q:l) {
                        const Q2 w=F.uv(q);
                        u0=std::min(u0,w[0]); u1=std::max(u1,w[0]); v0=std::min(v0,w[1]); v1=std::max(v1,w[1]);
                    }
                    const double m=1e-9;
                    u0=std::max(0.,u0-m); u1=std::min(1.,u1+m); v0=std::max(0.,v0-m); v1=std::min(1.,v1+m);
                }
                const auto lu=lus_punten(F.o.l,*f,u0,u1,v0,v1);
                if (!lu.beslist) throw NietOndersteund(lu.reden);
                for (auto uv:lu.punten) {
                    const P q=F.o(uv[0],uv[1]).p;
                    double a=.5,b=.5;
                    startpunt(vl[gi].o,q,a,b);
                    if (projecteer(vl[gi].o,q,a,b)>1e-9*schaal) continue;
                    if (!F.binnen(uv[0],uv[1],0) || !vl[gi].binnen(a,b,0)) continue;
                    Punt4 x{q,0,0,0,0,{}};
                    if (fi==i) { x.u=uv[0]; x.v=uv[1]; x.s=a; x.r=b; } else { x.u=a; x.v=b; x.s=uv[0]; x.r=uv[1]; }
                    lusp.push_back(x);
                }
                if (spoor && !lusp.empty()) std::fprintf(stderr,"boolean: paar %zu %zu: %zu punten op mogelijke gesloten lussen\n",i,j-nA,lusp.size());
            }
        }
        if (uniek.empty() && lusp.empty() && !kegel_eigen) continue;
        // Een randpunt op een ribbe van een van beide vlakken knipt die ribbe (ook waar
        // twee randen elkaar kruisen).
        ta=nu();
        for (std::size_t f:{i,j}) for (auto& l:vl[f].lussen) for (int id:l) {
            const int r=std::abs(id)-1;
            const auto& k=bron[vl[f].s]->ribben[r].kromme;
            // Een punt buiten de doos van de polen ligt niet op de ribbe (positieve gewichten).
            doosboom::Doos d;
            bool positief=true;
            for (P q:k.p) d.neem(q);
            for (double w:k.w) positief=positief && w>0;
            for (auto& x:uniek) if (!positief || doosboom::bij(d,x.p,1e-9*schaal)) if (auto t=op_kromme(k,x.p,1e-9*schaal))
                if (*t>1e-12 && *t<1-1e-12) knip_op[{vl[f].s,r}].push_back(*t);
        }
        t_knip+=sinds(ta);
        ta=nu();
        if (auto g=gelijke_cilinders(vl[i],vl[j])) {
            // Elke ellips geknipt in S-, S+ en de randpunten erop; een stuk binnen beide vlakken is een snijlijn.
            for (P q:g->s) for (std::size_t f:{i,j}) for (auto& l:vl[f].lussen) for (int id:l) {
                const int r=std::abs(id)-1;
                if (auto t=op_kromme(bron[vl[f].s]->ribben[std::size_t(r)].kromme,q,1e-9*schaal))
                    if (*t>1e-12 && *t<1-1e-12) knip_op[{vl[f].s,r}].push_back(*t);
            }
            for (int k=0;k<2;++k) {
                const Kromme& el=g->ellips[k];
                std::vector<std::pair<double,P>> ts{{0.,g->s[0]},{.5,g->s[1]},{1.,g->s[0]}};
                for (auto& x:uniek) {
                    if (x.p==g->s[0] || x.p==g->s[1]) continue;
                    const double d0=std::abs(dot(x.p-g->x0,g->n[k])),d1=std::abs(dot(x.p-g->x0,g->n[1-k]));
                    if (d0>d1) continue;
                    auto t=op_kromme(el,x.p,1e-7*schaal);
                    if (!t) throw NietOndersteund("gelijke cilinders: randpunt niet op de ellips");
                    ts.push_back({*t,x.p});
                }
                std::stable_sort(ts.begin(),ts.end(),[](auto& a,auto& b){ return a.first<b.first; });
                for (std::size_t m=1;m<ts.size();++m) {
                    const double t0=ts[m-1].first,t1=ts[m].first;
                    if (!(t1>t0)) continue;
                    const P mid=el((t0+t1)/2);
                    double u=.5,v=.5,su=.5,sv=.5;
                    startpunt(vl[i].o,mid,u,v); projecteer(vl[i].o,mid,u,v);
                    startpunt(vl[j].o,mid,su,sv); projecteer(vl[j].o,mid,su,sv);
                    if (!vl[i].binnen(u,v,1e-9) || !vl[j].binnen(su,sv,1e-9)) continue;
                    Kromme stuk=el;
                    if (t1<1) stuk=knip(stuk,t1).first;
                    if (t0>0) stuk=knip(stuk,t0/t1).second;
                    stuk.p.front()=ts[m-1].second;
                    stuk.p.back()=ts[m].second;
                    Lijn ln;
                    ln.fa=i; ln.fb=j; ln.k=stuk;
                    const int n=std::max(16,8*vakken(stuk));
                    u=v=su=sv=.5;
                    for (int q=0;q<=n;++q) {
                        auto [x,dx]=stuk.raak(double(q)/n);
                        if (q==0) { x=stuk.p.front(); startpunt(vl[i].o,x,u,v); startpunt(vl[j].o,x,su,sv); }
                        if (q==n) x=stuk.p.back();
                        projecteer(vl[i].o,x,u,v);
                        projecteer(vl[j].o,x,su,sv);
                        const double l=norm(dx);
                        ln.p.push_back({x,u,v,su,sv,l>0?dx/l:dx});
                    }
                    ln.va=knopen.id(ln.p.front().p);
                    ln.vb=knopen.id(ln.p.back().p);
                    lijnen.push_back(std::move(ln));
                }
            }
            if (spoor) std::fprintf(stderr,"boolean: paar %zu %zu gelijke cilinders, snijas door (%g,%g,%g)\n",i,j-nA,g->x0.x,g->x0.y,g->x0.z);
            t_mar+=sinds(ta);
            continue;
        }
        // Een vlak vlak tegen een bol, cilinder of kegel: de kegelsnede in gesloten vorm (lappen_snede.cpp), geknipt
        // in de randpunten; een stuk binnen beide vlakken is een snijlijn (zoals bij gelijke cilinders). Exact op de
        // afronding na, en zonder de grenzen van het marcheren (een pool, een top, een rand langs de snijlijn). Ligt
        // een randpunt niet op de kegelsnede, of is er maar één, dan marcheren.
        // Een vlak vlak precies evenwijdig aan de as van een cilinder (exact: n.z = 0 met n uit drie hoekpunten): de snede
        // zijn twee beschrijvenden op afstand sqrt(r² - d²) van de voet van de as, exact als lijnstukken tussen de
        // randpunten erop. Marcheren tussen twee bijna rakende dragers (een snede 5e-4 mm in de mantel) kon van de ene
        // lijn naar de andere springen: stil een te smal vlak.
        if (vl[i].o.vlak!=vl[j].o.vlak) {
            const std::size_t gi=vl[i].o.vlak?i:j,fi=vl[i].o.vlak?j:i;
            const Veld& vf=bron[vl[fi].s]->velden[vl[fi].i];
            if (vf.analytisch && vf.analytisch->soort==1 && drie(gi).ok && !uniek.empty()) {
                const Drie& d=drie(gi);
                const auto& a=*vf.analytisch;
                const auto g=exact::detail::geheel<12>({d.a[0],d.a[1],d.a[2],d.b[0],d.b[1],d.b[2],d.c[0],d.c[1],d.c[2],a.z.x,a.z.y,a.z.z});
                const algebra::Geheel ux=g[3]-g[0],uy=g[4]-g[1],uz=g[5]-g[2],vx=g[6]-g[0],vy=g[7]-g[1],vz=g[8]-g[2];
                const algebra::Geheel nx=uy*vz-uz*vy,ny=uz*vx-ux*vz,nz=ux*vy-uy*vx;
                if (!(nx*g[9]+ny*g[10]+nz*g[11]).teken()) {
                    const P A{d.a[0],d.a[1],d.a[2]},B{d.b[0],d.b[1],d.b[2]},C{d.c[0],d.c[1],d.c[2]};
                    P n=kruis(B-A,C-A);
                    n=n/norm(n);
                    const P z=a.z/norm(a.z);
                    const double afst=dot(a.o-A,n);
                    if (std::abs(afst)<a.r) {
                        const double w=std::sqrt((a.r-afst)*(a.r+afst));
                        const P F=a.o-n*afst,e=kruis(n,z);
                        std::vector<std::pair<double,P>> op[2];
                        bool alle=true;
                        for (auto& x:uniek) {
                            bool gevonden=false;
                            for (int h=0;h<2 && !gevonden;++h) {
                                const P L=F+e*(h?w:-w);
                                const P q=x.p-L;
                                if (norm(q-z*dot(q,z))<=1e-7*schaal) { op[h].push_back({dot(q,z),x.p}); gevonden=true; }
                            }
                            alle=alle && gevonden;
                        }
                        if (alle) {
                            for (int h=0;h<2;++h) {
                                auto& rij=op[h];
                                std::stable_sort(rij.begin(),rij.end(),[](auto& p1,auto& p2){ return p1.first<p2.first; });
                                for (std::size_t m=1;m<rij.size();++m) {
                                    if (!(rij[m].first>rij[m-1].first)) continue;
                                    const P mid=(rij[m-1].second+rij[m].second)*.5;
                                    double u=.5,v=.5,su=.5,sv=.5;
                                    startpunt(vl[i].o,mid,u,v); projecteer(vl[i].o,mid,u,v);
                                    startpunt(vl[j].o,mid,su,sv); projecteer(vl[j].o,mid,su,sv);
                                    if (!vl[i].binnen(u,v,1e-9) || !vl[j].binnen(su,sv,1e-9)) continue;
                                    Lijn ln;
                                    ln.fa=i; ln.fb=j; ln.k=nurbs::lijn(rij[m-1].second,rij[m].second);
                                    const int nn=16;
                                    u=v=su=sv=.5;
                                    for (int q=0;q<=nn;++q) {
                                        auto [x,dx]=ln.k.raak(double(q)/nn);
                                        if (q==0) { startpunt(vl[i].o,x,u,v); startpunt(vl[j].o,x,su,sv); }
                                        projecteer(vl[i].o,x,u,v);
                                        projecteer(vl[j].o,x,su,sv);
                                        const double l=norm(dx);
                                        ln.p.push_back({x,u,v,su,sv,l>0?dx/l:dx});
                                    }
                                    ln.va=knopen.id(ln.p.front().p);
                                    ln.vb=knopen.id(ln.p.back().p);
                                    lijnen.push_back(std::move(ln));
                                }
                            }
                            if (spoor) std::fprintf(stderr,"boolean: paar %zu %zu: vlak evenwijdig aan de cilinderas, twee beschrijvenden exact\n",i,j-nA);
                            t_mar+=sinds(ta);
                            continue;
                        }
                    }
                }
            }
        }
        if (vl[i].o.vlak!=vl[j].o.vlak) {
            const std::size_t gi=vl[i].o.vlak?i:j,fi=vl[i].o.vlak?j:i;
            const Veld& vf=bron[vl[fi].s]->velden[vl[fi].i];
            std::optional<Kegelsnede> K;
            if (vf.analytisch && vf.analytisch->soort>=1 && vf.analytisch->soort<=3)
                K=vlak_snede(*vf.analytisch,vl[gi].o.c,kruis(vl[gi].o.x,vl[gi].o.y));
            std::vector<std::pair<double,P>> ts;
            if (K) for (auto& x:uniek) {
                const double t=K->hoek(x.p);
                if (!(norm(K->punt(t)-x.p)<=1e-7*schaal)) {
                    if (spoor) std::fprintf(stderr,"boolean: paar %zu %zu randpunt niet op de kegelsnede: marcheren\n",i,j-nA);
                    K.reset();
                    break;
                }
                ts.push_back({t,x.p});
            }
            if (K && uniek.empty()) {
                // Een gesloten kegelsnede zonder randpunt: ze ligt helemaal binnen beide vlakken of helemaal erbuiten.
                // Binnen: twee bogen tussen t = 0 en t = pi (exact), met die punten als hoekpunten.
                const P a=K->punt(0),b=K->punt(wkern::pi_d),mid=K->punt(wkern::pi_d/2);
                double u=.5,v=.5,su=.5,sv=.5;
                projecteer_zeker(vl[i].o,mid,u,v);
                projecteer_zeker(vl[j].o,mid,su,sv);
                if (vl[i].binnen(u,v,1e-9) && vl[j].binnen(su,sv,1e-9)) {
                    for (int h=0;h<2;++h) {
                        Kromme stuk=K->boog(h*wkern::pi_d,(h+1)*wkern::pi_d);
                        stuk.p.front()=h?b:a; stuk.p.back()=h?a:b;
                        Lijn ln;
                        ln.fa=i; ln.fb=j; ln.k=stuk;
                        const int n=std::max(16,8*vakken(stuk));
                        u=v=su=sv=.5;
                        for (int q=0;q<=n;++q) {
                            auto [x,dx]=stuk.raak(double(q)/n);
                            if (q==0) { x=stuk.p.front(); startpunt(vl[i].o,x,u,v); startpunt(vl[j].o,x,su,sv); }
                            if (q==n) x=stuk.p.back();
                            projecteer(vl[i].o,x,u,v);
                            projecteer(vl[j].o,x,su,sv);
                            const double l=norm(dx);
                            ln.p.push_back({x,u,v,su,sv,l>0?dx/l:dx});
                        }
                        ln.va=knopen.id(ln.p.front().p);
                        ln.vb=knopen.id(ln.p.back().p);
                        lijnen.push_back(std::move(ln));
                    }
                    if (spoor) std::fprintf(stderr,"boolean: paar %zu %zu gesloten kegelsnede binnen beide vlakken\n",i,j-nA);
                }
                t_mar+=sinds(ta);
                continue;
            }
            // Eén randpunt: de gesloten kegelsnede raakt de rand van een vlak daar (een cirkel door de pool van een bol,
            // naast een vlak dat daar met een ribbe op de bol rust). Dan twee bogen, tot het tegenoverliggende punt en
            // terug, elk binnen beide vlakken of erbuiten; verschillen ze, dan snijdt de kegelsnede de rand ergens
            // zonder randpunt, en dat is niet beslist. Vroeger ging zo'n paar naar het marcheren, dat in de pool niet
            // kan ("rakende dragers langs een snijlijn": het raakvlak van de lap is daar singulier).
            if (K && ts.size()==1) {
                const double t2=ts[0].first+wkern::pi_d;
                bool in[2];
                for (int h=0;h<2;++h) {
                    const P mid=K->punt(ts[0].first+(2*h+1)*wkern::pi_d/2);
                    double u=.5,v=.5,su=.5,sv=.5;
                    projecteer_zeker(vl[i].o,mid,u,v);
                    projecteer_zeker(vl[j].o,mid,su,sv);
                    in[h]=vl[i].binnen(u,v,1e-9) && vl[j].binnen(su,sv,1e-9);
                }
                if (in[0]!=in[1]) throw NietOndersteund("kegelsnede raakt de rand van een vlak in één punt, ligging onbeslist");
                if (!in[0]) {
                    if (spoor) std::fprintf(stderr,"boolean: paar %zu %zu kegelsnede raakt de rand in één punt, buiten de vlakken\n",i,j-nA);
                    t_mar+=sinds(ta);
                    continue;
                }
                ts.push_back({t2,K->punt(t2)});
            }
            if (K && ts.size()>=2) {
                std::stable_sort(ts.begin(),ts.end(),[](auto& a,auto& b){ return a.first<b.first; });
                for (std::size_t m=0;m<ts.size();++m) {
                    const bool rond=m+1==ts.size();
                    const double t0=ts[m].first,t1=rond?ts.front().first+2*wkern::pi_d:ts[m+1].first;
                    if (!(t1>t0)) continue;
                    const P mid=K->punt((t0+t1)/2);
                    double u=.5,v=.5,su=.5,sv=.5;
                    projecteer_zeker(vl[i].o,mid,u,v);
                    projecteer_zeker(vl[j].o,mid,su,sv);
                    if (!vl[i].binnen(u,v,1e-9) || !vl[j].binnen(su,sv,1e-9)) continue;
                    Kromme stuk=K->boog(t0,t1);
                    stuk.p.front()=ts[m].second;
                    stuk.p.back()=rond?ts.front().second:ts[m+1].second;
                    Lijn ln;
                    ln.fa=i; ln.fb=j; ln.k=stuk;
                    const int n=std::max(16,8*vakken(stuk));
                    u=v=su=sv=.5;
                    for (int q=0;q<=n;++q) {
                        auto [x,dx]=stuk.raak(double(q)/n);
                        if (q==0) { x=stuk.p.front(); startpunt(vl[i].o,x,u,v); startpunt(vl[j].o,x,su,sv); }
                        if (q==n) x=stuk.p.back();
                        projecteer(vl[i].o,x,u,v);
                        projecteer(vl[j].o,x,su,sv);
                        const double l=norm(dx);
                        ln.p.push_back({x,u,v,su,sv,l>0?dx/l:dx});
                    }
                    ln.va=knopen.id(ln.p.front().p);
                    ln.vb=knopen.id(ln.p.back().p);
                    lijnen.push_back(std::move(ln));
                }
                if (spoor) std::fprintf(stderr,"boolean: paar %zu %zu kegelsnede in gesloten vorm, %zu randpunten\n",i,j-nA,ts.size());
                t_mar+=sinds(ta);
                continue;
            }
        }
        const Paar pr{vl[i],vl[j],schaal};
        const double stap=.004*std::min(norm(vl[i].hi-vl[i].lo),norm(vl[j].hi-vl[j].lo));
        std::vector<bool> bezet(uniek.size());
        // Weigert het marcheren, zeg dan ook of een rand van het ene vlak bijna (maar niet precies) in het vlak
        // van het andere ligt: dat is geen fout van de snijlogica maar invoer die door afronding net naast een
        // samenvallen ligt (alleen voor de reden; de beslissing blijft exact).
        auto bijna=[&]()->std::string {
            for (int z=0;z<2;++z) {
                const std::size_t gi=z?j:i,fi=z?i:j;
                if (!vl[gi].o.vlak) continue;
                const Drie& d=drie(gi);
                if (!d.ok) continue;
                const P A{d.a[0],d.a[1],d.a[2]},B{d.b[0],d.b[1],d.b[2]},C{d.c[0],d.c[1],d.c[2]};
                P n=kruis(B-A,C-A);
                n=n/norm(n);
                const Lichaam& gf=*bron[vl[fi].s];
                for (auto& l:vl[fi].lussen) for (int id:l) {
                    const auto& k=gf.ribben[std::size_t(std::abs(id)-1)].kromme;
                    double m=0;
                    bool exact_in=true;
                    for (P q:k.p) { m=std::max(m,std::abs(dot(q-A,n))); exact_in=exact_in && zijde_van(d,q)==0; }
                    if (!exact_in && m<=1e-9*schaal) {
                        char b[200];
                        std::snprintf(b,sizeof b," (een rand ligt %.1e mm naast het vlak van het andere lichaam: bijna samenvallend "
                                      "door afronding, exact niet)",m);
                        return b;
                    }
                }
            }
            return "";
        };
        try {
        for (std::size_t k=0;k<uniek.size();++k) if (!bezet[k]) {
            bezet[k]=true;
            auto l=marcheer(pr,uniek[k],uniek,bezet,k,stap);
            if (spoor) std::fprintf(stderr,"boolean: paar %zu %zu vanaf randpunt %zu: %s\n",i,j-nA,k,
                                    l?("snijlijn met "+std::to_string(l->p.size())+" punten").c_str():"gaat de vlakken niet in");
            if (!l) continue;
            l->fa=i; l->fb=j;
            // Een extrusie tegen een vlak evenwijdig aan haar rand: de isolijn, anders gepast.
            std::optional<double> iso;
            const bool lap_a=!vl[i].o.vlak;
            if (vl[i].o.vlak!=vl[j].o.vlak) iso=lap_a?isolijn(vl[i],vl[j],schaal):isolijn(vl[j],vl[i],schaal);
            if (iso) {
                const Punt4 &a=l->p.front(),&b=l->p.back();
                l->k=iso_stuk((lap_a?vl[i]:vl[j]).o.l,*iso,lap_a?a.u:a.s,lap_a?b.u:b.s,a.p,b.p);
            } else if (vl[i].o.vlak && vl[j].o.vlak) {
                // Twee vlakke vlakken snijden elkaar langs een rechte: het stuk tussen de twee randpunten is een
                // lijnstuk (gesloten vorm), geen gepaste kubische kromme.
                l->k=nurbs::lijn(l->p.front().p,l->p.back().p);
            } else { l->k=pas(pr,l->p); benadering=std::max(benadering,1e-10*schaal); }
            l->va=knopen.id(l->p.front().p);
            l->vb=knopen.id(l->p.back().p);
            lijnen.push_back(std::move(*l));
        }
        // Gesloten lussen: een beginpunt dat niet op een gevonden snijlijn van dit paar ligt, ligt op een lus zonder
        // randpunt. Rondom marcheren tot het beginpunt (een kopie als enig doel), dan in twee bogen met het verste
        // punt als tweede hoekpunt.
        const std::size_t eerste=lijnen.size();
        for (auto& x:lusp) {
            // Op een snijlijn van dit paar: tegen de gepaste kromme (de marspunten liggen er tot een pijl van 1e-4 naast).
            auto op_lijn=[&](const Lijn& ln) {
                if (!((ln.fa==i && ln.fb==j) || (ln.fa==j && ln.fb==i))) return false;
                P lo=ln.k.p.front(),hi=lo;
                for (P q:ln.k.p) { lo={std::min(lo.x,q.x),std::min(lo.y,q.y),std::min(lo.z,q.z)}; hi={std::max(hi.x,q.x),std::max(hi.y,q.y),std::max(hi.z,q.z)}; }
                const double m=1e-6*schaal;
                if (x.p.x<lo.x-m || x.p.y<lo.y-m || x.p.z<lo.z-m || x.p.x>hi.x+m || x.p.y>hi.y+m || x.p.z>hi.z+m) return false;
                return bool(op_kromme(ln.k,x.p,1e-7*schaal));
            };
            bool al=false;
            for (auto& ln:lijnen) al=al || op_lijn(ln);
            // Een randpunt van dit paar is al een beginpunt (gaat de snijlijn daar de vlakken niet in, dan raken ze
            // elkaar daar alleen).
            for (auto& y:uniek) al=al || norm(y.p-x.p)<=1e-9*schaal;
            if (al) continue;
            std::vector<Punt4> doel{x};
            std::vector<bool> bz{false};
            auto l=marcheer(pr,x,doel,bz,1,stap);
            if (!l || l->p.size()<4) throw NietOndersteund("gesloten snijlus: marcheren rondom niet gelukt");
            std::size_t m=0;
            double ver=-1;
            for (std::size_t q=0;q<l->p.size();++q) if (norm(l->p[q].p-x.p)>ver) { ver=norm(l->p[q].p-x.p); m=q; }
            if (m==0 || m+1>=l->p.size()) throw NietOndersteund("gesloten snijlus: geen tweede hoekpunt");
            for (int h=0;h<2;++h) {
                Lijn ln;
                ln.fa=i; ln.fb=j;
                ln.p.assign(l->p.begin()+(h?std::ptrdiff_t(m):0),h?l->p.end():l->p.begin()+std::ptrdiff_t(m)+1);
                ln.p.back().p=h?x.p:ln.p.back().p;
                ln.k=pas(pr,ln.p);
                benadering=std::max(benadering,1e-10*schaal);
                ln.va=knopen.id(ln.p.front().p);
                ln.vb=knopen.id(ln.p.back().p);
                lijnen.push_back(std::move(ln));
            }
            if (spoor) std::fprintf(stderr,"boolean: paar %zu %zu gesloten lus met %zu punten\n",i,j-nA,l->p.size());
        }
        (void)eerste;
        } catch (const NietOndersteund& e) {
            const std::string reden=bijna();
            if (reden.empty()) throw;
            throw NietOndersteund(e.what()+reden);
        }
        t_mar+=sinds(ta);
    }
    if (tijd) std::fprintf(stderr,"boolean: randpunten %.3f s, knippen %.3f s, marcheren %.3f s, %zu snijlijnen\n",
                           t_rand,t_knip,t_mar,lijnen.size());

    klok("snijlijnen");
    // Deelribben: elke ribbe één keer geknipt, gedeeld door beide aangrenzende vlakken.
    struct Deel { Kromme k; Id a,b; };
    std::map<std::pair<int,int>,std::vector<Deel>> delen;
    auto deel=[&](int s,int r)->const std::vector<Deel>& {
        auto it=delen.find({s,r});
        if (it!=delen.end()) return it->second;
        auto& e=bron[s]->ribben[r];
        auto t=knip_op[{s,r}];
        std::stable_sort(t.begin(),t.end());
        std::vector<double> u;
        for (double x:t) if (u.empty() || x-u.back()>1e-9) u.push_back(x);
        std::vector<Deel> rij;
        Kromme rest=e.kromme;
        double vorig=0;
        Id begin=knopen.id(bron[s]->punten[e.a]);
        // Een knip vlak naast een binnenknoop laat een vak van lengte nul achter (de kwadratuur integreert daar
        // ruis). Bij een cirkelboog dan elk stuk opnieuw uit zijn eindpunten (rolbal::deelrand), zoals bij het
        // inlezen: hetzelfde punt, een exacte boog, geen knoop ernaast. Het punt wordt niet op de knoop gelegd.
        bool naast_knoop=false;
        for (double x:u) for (double kn:e.kromme.k) naast_knoop=naast_knoop || (kn>0 && kn<1 && x!=kn && std::abs(x-kn)<=1e-9);
        if (naast_knoop && rolbal::is_cirkelboog(e.kromme)) {
            std::vector<double> ts{0};
            ts.insert(ts.end(),u.begin(),u.end());
            ts.push_back(1);
            for (std::size_t i=1;i<ts.size();++i) {
                Kromme st=rolbal::deelrand(e.kromme,ts[i-1],ts[i]);
                st.p.front()=i==1?bron[s]->punten[e.a]:rij.back().k.p.back();
                if (i+1==ts.size()) st.p.back()=bron[s]->punten[e.b];
                const Id m=knopen.id(st.p.back());
                rij.push_back({st,begin,m});
                begin=m;
            }
            return delen[{s,r}]=std::move(rij);
        }
        for (double x:u) {
            auto [a,b]=knip(rest,(x-vorig)/(1-vorig));
            const Id m=knopen.id(a.p.back());
            rij.push_back({a,begin,m});
            begin=m; rest=b; vorig=x;
        }
        rij.push_back({rest,begin,knopen.id(bron[s]->punten[e.b])});
        return delen[{s,r}]=std::move(rij);
    };

    // De andere schil als net, alleen als een gebied niet anders te klasseren is.
    Net net[2];
    bool netten[2]={false,false};
    auto buiten=[&](int s,P p){
        if (opties.open_b && s==0)
            throw NietOndersteund("een deel van het lichaam wordt niet door de open vlakken geraakt");
        if (!netten[1-s]) { net[1-s]=trianguleer(*bron[1-s]); netten[1-s]=true; klok("net"); }
        return std::abs(winding(net[1-s],p))<.5;
    };
    // Welke delen blijven: vereniging de buitenste van beide, doorsnede de binnenste, verschil de
    // buitenste van A en de binnenste van B (omgekeerd gericht).
    auto houd=[&](int s,bool b){
        if (opties.inprent) return s==0;
        return soort=='+'?b:soort=='*'?!b:(s==0?b:!b);
    };

    // Eerst alle gebieden met hun ligging: naast een snijlijn uit de normaal van het andere vlak
    // daar, anders van een buurgebied over een gedeelde deelribbe, als laatste met het windingsgetal.
    struct Gebied {
        std::size_t fi;
        Lus buiten;
        std::vector<Lus> gaten;
        bool volledig=false;
        int ligging=-1;                         // 0 buiten de andere schil, 1 binnen
        bool samen=false;                       // in de overlap met een samenvallend vlak (exact beslist)
        std::vector<std::array<int,3>> sleutels; // deelribben langs de rand
        std::function<std::optional<P>()> monster;
    };
    std::vector<Gebied> gebieden_alle;
    for (std::size_t fi=0;fi<vl.size();++fi) {
        if (weg[fi]) continue;
        if (opties.inprent && vl[fi].s==1) continue; // van b blijft niets
        const Vl& f=vl[fi];
        // Randhalfribben in de zin van de lus.
        auto h=std::make_shared<std::vector<Half>>();
        std::vector<std::vector<std::size_t>> lusdelen;
        bool gewijzigd=false;
        auto lus=[&](int s,const std::vector<int>& l) {
            auto& rij=lusdelen.emplace_back();
            for (int id:l) {
                auto& d=deel(s,std::abs(id)-1);
                gewijzigd=gewijzigd || d.size()>1;
                for (std::size_t j=0;j<d.size();++j) {
                    const std::size_t jj=id>0?j:d.size()-1-j;
                    auto& x=d[jj];
                    Half e{id>0?x.a:x.b,id>0?x.b:x.a,id>0?x.k:keer(x.k),{},false,s,std::abs(id)-1,int(jj)};
                    rij.push_back(h->size());
                    h->push_back(std::move(e));
                }
            }
        };
        for (auto& l:f.lussen) lus(f.s,l);
        for (auto& [s,l]:extra[fi]) lus(s,l);
        auto parameters=[h,&f]{
            for (auto& e:*h) if (e.q.empty()) e.q=volg(f,e.k,std::max(24,8*vakken(e.k)),false);
        };
        bool koorden=false;
        for (std::size_t li=0;li<lijnen.size();++li) {
            auto& l=lijnen[li];
            if (l.fa!=fi && l.fb!=fi) continue;
            if (l.enkel && l.fa!=fi) continue;
            const bool a=l.fa==fi;
            std::vector<Q2> q;
            for (auto& x:l.p) q.push_back(a?f.q(x.u,x.v):f.q(x.s,x.r));
            auto terug=q;
            std::reverse(terug.begin(),terug.end());
            koorden=true;
            h->push_back({l.va,l.vb,l.k,q,true,-1,-1,-1,int(li)});
            h->push_back({l.vb,l.va,keer(l.k),terug,true,-1,-1,-1,int(li)});
        }
        // Vlak van B met samenvallende vlakken van A: de stukken van hun rand binnen dit vlak (in het algemene
        // geval ook omgekeerd: de rand van B in het vlak van A), elke deelribbe één keer (twee partners naast elkaar
        // delen een ribbe).
        std::set<std::pair<int,const void*>> vlak_koorde_gezien;
        if (f.s==1 || algemeen[fi]) for (std::size_t pj:partners[fi]) {
            const Vl& ander=vl[pj];
            for (auto& l:ander.lussen) for (int id:l) for (auto& d:deel(ander.s,std::abs(id)-1)) {
                if (!vlak_koorde_gezien.insert({ander.s,&d}).second) continue;
                if (!in_vlak(f,d.k(.5),true)) continue;
                auto q=volg(f,d.k,std::max(24,8*vakken(d.k)),false);
                auto terug=q;
                std::reverse(terug.begin(),terug.end());
                koorden=true;
                h->push_back({d.a,d.b,d.k,q,true,-1,-1,-1,-2});
                h->push_back({d.b,d.a,keer(d.k),terug,true,-1,-1,-1,-2});
            }
        }
        // Samenvallende lappen: de stukken van de rand van elke partner binnen dit vlak, elke deelribbe één keer (twee
        // partners naast elkaar delen hun naad).
        std::set<std::pair<int,const void*>> koorde_gezien;
        for (std::size_t pj:mantel[fi]) {
            const Vl& ander=vl[pj];
            for (auto& l:ander.lussen) for (int id:l) for (auto& d:deel(ander.s,std::abs(id)-1)) {
                if (!koorde_gezien.insert({ander.s,&d}).second) continue;
                if (!op_partner(f,d.k(.5),true)) continue;
                auto q=volg(f,d.k,std::max(24,8*vakken(d.k)),false);
                auto terug=q;
                std::reverse(terug.begin(),terug.end());
                koorden=true;
                h->push_back({d.a,d.b,d.k,q,true,-1,-1,-1,-2});
                h->push_back({d.b,d.a,keer(d.k),terug,true,-1,-1,-1,-2});
            }
        }
        // Monster links van een halfribbe, binnen het gebied (vorm: buitenrand en gaten).
        auto monster=[h,&f](std::size_t x,const std::vector<std::vector<Q2>>* gebied,double d0)->std::optional<P> {
            const auto& q=(*h)[x].q;
            const std::size_t m=q.size()/2;
            const Q2 a=q[m>0?m-1:0],b=q[std::min(m+1,q.size()-1)];
            const double dx=b[0]-a[0],dy=b[1]-a[1],l=wis::hypot(dx,dy);
            if (!(l>0)) return std::nullopt;
            for (double d=d0;d>d0*5e-4;d/=2) {
                const double dd=d*(f.o.vlak?f.maat:1);
                const Q2 x={q[m][0]-dy/l*dd,q[m][1]+dx/l*dd};
                const Q2 uv=f.uv(x);
                if (!f.binnen(uv[0],uv[1],0)) continue;
                if (gebied && !in_veelhoek(*gebied,x,0)) continue;
                return f.o(uv[0],uv[1]).p;
            }
            return std::nullopt;
        };
        // Ligging naast een koorde: dicht bij de snijlijn, aan de kant van het gebied, tegen de
        // uitwendige normaal van het andere vlak.
        auto naast=[&,h](std::size_t x,const std::vector<std::vector<Q2>>& vorm)->int {
            auto p=monster(x,&vorm,1e-4);
            if (!p) return -1;
            const Lijn& l=lijnen[(*h)[x].lijn];
            const bool a=l.fa==fi;
            const Vl& g2=vl[a?l.fb:l.fa];
            const Punt4& m=l.p[l.p.size()/2];
            double u=a?m.s:m.u,v=a?m.r:m.v;
            projecteer(g2.o,*p,u,v);
            const Jet J=g2.o(u,v);
            const P n=kruis(J.du,J.dv)*(g2.om?-1.:1.);
            const double z=dot(*p-J.p,n);
            if (!(std::abs(z)>1e-14*schaal*norm(n))) return -1;
            return z<0?1:0;
        };
        if (!koorden) {
            Gebied gb;
            gb.fi=fi;
            const Veld& v=bron[f.s]->velden[f.i];
            gb.volledig=!gewijzigd && extra[fi].empty() && v.lap.gu && v.volledig;
            std::vector<Lus> lussen;
            for (auto& rij:lusdelen) {
                auto& l=lussen.emplace_back();
                for (auto j:rij) {
                    l.push_back((*h)[j].k);
                    // Een gat uit de andere schil (samenvallend vlak) ligt op die schil: geen buur.
                    if ((*h)[j].s==f.s) gb.sleutels.push_back({(*h)[j].s,(*h)[j].r,(*h)[j].j});
                }
            }
            gb.buiten=lussen.front();
            gb.gaten.assign(lussen.begin()+1,lussen.end());
            gb.monster=[h,parameters,monster]()->std::optional<P> {
                parameters();
                std::optional<P> p;
                for (std::size_t j=0;j<h->size() && !p;++j) p=monster(j,nullptr,.02);
                return p;
            };
            gebieden_alle.push_back(std::move(gb));
            continue;
        }
        parameters();
        // Gebieden: volg steeds de eerstvolgende halfribbe met de klok mee. Een cyclus met
        // positieve oppervlakte is een gebied, een negatieve een gat (een oorspronkelijk gat of
        // een gesloten snijlijn binnen het vlak) van het kleinste gebied dat haar bevat.
        std::multimap<Id,std::size_t> uit;
        for (std::size_t j=0;j<h->size();++j) uit.emplace((*h)[j].van,j);
        auto volgende=[&](std::size_t j) {
            const Q2 d=sonde((*h)[j].q,true);
            const double ain=wis::atan2(d[1],d[0]);
            std::size_t beste=h->size();
            double kleinste=1e300;
            auto [a,b]=uit.equal_range((*h)[j].naar);
            for (auto it=a;it!=b;++it) {
                const Q2 e=sonde((*h)[it->second].q,false);
                double cw=ain-wis::atan2(e[1],e[0]);
                while (cw<=1e-12) cw+=tau;
                while (cw>tau+1e-12) cw-=tau;
                if (cw<kleinste) { kleinste=cw; beste=it->second; }
            }
            eis(beste<h->size(),"open gebied bij splitsen van vlak");
            return beste;
        };
        struct Cyclus { std::vector<std::size_t> h; std::vector<Q2> poly; double opp; };
        std::vector<Cyclus> gebieden,gaten;
        std::vector<bool> gebruikt(h->size());
        for (std::size_t j=0;j<h->size();++j) if (!gebruikt[j]) {
            Cyclus c;
            std::size_t k=j;
            do {
                if (spoor && (gebruikt[k] || c.h.size()>h->size())) {
                    std::fprintf(stderr,"boolean: ongeldige gebiedsgrens in vlak %zu (schil %d), halfribben:\n",fi,f.s);
                    for (std::size_t x=0;x<h->size();++x) {
                        const auto& e=(*h)[x];
                        std::fprintf(stderr,"   %zu: %u -> %u koorde %d lijn %d (%g,%g)->(%g,%g)\n",x,unsigned(e.van),unsigned(e.naar),int(e.koorde),e.lijn,
                                     e.q.front()[0],e.q.front()[1],e.q.back()[0],e.q.back()[1]);
                    }
                }
                eis(!gebruikt[k] && c.h.size()<=h->size(),"ongeldige gebiedsgrens");
                gebruikt[k]=true;
                c.h.push_back(k);
                k=volgende(k);
            } while (k!=j);
            for (auto x:c.h) c.poly.insert(c.poly.end(),(*h)[x].q.begin(),(*h)[x].q.end()-1);
            c.opp=oppervlakte(c.poly);
            (c.opp>0?gebieden:gaten).push_back(std::move(c));
        }
        std::vector<std::vector<std::size_t>> van(gebieden.size());
        for (std::size_t j=0;j<gaten.size();++j) {
            // Proefpunt links van de gatrand (buiten het gat, in het omsluitende gebied).
            const auto& q=(*h)[gaten[j].h.front()].q;
            const std::size_t m=q.size()/2;
            const Q2 a=q[m>0?m-1:0],b=q[std::min(m+1,q.size()-1)];
            double lo0=1e300,hi0=-1e300,lo1=1e300,hi1=-1e300;
            for (Q2 x:gaten[j].poly) { lo0=std::min(lo0,x[0]); hi0=std::max(hi0,x[0]); lo1=std::min(lo1,x[1]); hi1=std::max(hi1,x[1]); }
            const double l=wis::hypot(b[0]-a[0],b[1]-a[1]),e=1e-4*std::max(hi0-lo0,hi1-lo1);
            const Q2 proef=l>0?Q2{q[m][0]-(b[1]-a[1])/l*e,q[m][1]+(b[0]-a[0])/l*e}:q[m];
            std::size_t beste=gebieden.size();
            for (std::size_t i=0;i<gebieden.size();++i)
                if (in_veelhoek({gebieden[i].poly},proef,0) &&
                    (beste==gebieden.size() || gebieden[i].opp<gebieden[beste].opp)) beste=i;
            eis(beste<gebieden.size(),"gebied zonder buitenrand");
            van[beste].push_back(j);
        }
        for (std::size_t i=0;i<gebieden.size();++i) {
            auto& c=gebieden[i];
            auto vorm=std::make_shared<std::vector<std::vector<Q2>>>();
            vorm->push_back(c.poly);
            for (auto j:van[i]) vorm->push_back(gaten[j].poly);
            Gebied gb;
            gb.fi=fi;
            std::vector<std::size_t> alle=c.h;
            for (auto j:van[i]) alle.insert(alle.end(),gaten[j].h.begin(),gaten[j].h.end());
            for (auto x:alle) {
                if ((*h)[x].koorde) {
                    if (gb.ligging<0 && (*h)[x].lijn>=0 && !lijnen[std::size_t((*h)[x].lijn)].enkel) gb.ligging=naast(x,*vorm);
                }
                else if ((*h)[x].s==f.s) gb.sleutels.push_back({(*h)[x].s,(*h)[x].r,(*h)[x].j});
            }
            for (auto x:c.h) gb.buiten.push_back((*h)[x].k);
            for (auto j:van[i]) {
                auto& gat=gb.gaten.emplace_back();
                for (auto x:gaten[j].h) gat.push_back((*h)[x].k);
            }
            gb.monster=[h,vorm,alle,monster]()->std::optional<P> {
                std::optional<P> p;
                for (auto x:alle) if ((*h)[x].koorde && !p) p=monster(x,vorm.get(),.02);
                for (auto x:alle) if (!p) p=monster(x,vorm.get(),.02);
                return p;
            };
            gebieden_alle.push_back(std::move(gb));
        }
    }
    // Gebieden van samenvallende vlakken: een deelribbe in het andere vlak ligt op de andere schil
    // (geen buur erover). Wat van B in het vlak van A ligt, valt weg; het vlak van A blijft waar het
    // het andere vlak bedekt; de rest volgt het windingsgetal.
    for (auto& gb:gebieden_alle) if (!opties.inprent && !partners[gb.fi].empty()) {
        const Vl& f=vl[gb.fi];
        // In (strikt) of in of op een van de samenvallende vlakken.
        auto in_een=[&](P q,bool strikt) {
            for (std::size_t pj:partners[gb.fi]) if (in_vlak(vl[pj],q,strikt)) return true;
            return false;
        };
        std::vector<std::array<int,3>> blijft;
        for (auto& k:gb.sleutels) if (!in_een(delen.at({k[0],k[1]})[std::size_t(k[2])].k(.5),false)) blijft.push_back(k);
        gb.sleutels=std::move(blijft);
        auto p=gb.monster();
        eis(bool(p),"geen monsterpunt in gebied");
        if (algemeen[gb.fi]) {
            // In de overlap: alleen het stuk van A kan blijven (zelfde zin bij vereniging en doorsnede, tegen elkaar
            // bij het verschil). Buiten de overlap: het windingsgetal (het punt ligt niet op de andere schil).
            if (in_een(*p,true)) {
                gb.samen=true;
                const bool blijf=f.s==0 && (zelfde_zin[gb.fi]?soort!='-':soort=='-');
                // ligging 0 = buiten; houd(s, b) met b = buiten.
                bool b=blijf;
                if (soort=='*' || (soort=='-' && f.s==1)) b=!blijf;
                gb.ligging=b?0:1;
            } else gb.ligging=buiten(f.s,*p)?0:1;
            continue;
        }
        if (f.s==1 && in_een(*p,true)) gb.ligging=1;
        else if (gb.ligging<0) gb.ligging=(f.s==0 && in_een(*p,false)) || buiten(f.s,*p)?0:1;
    }
    // Gebieden van samenvallende lappen: zoals de vlakke in het algemene geval. Een deelribbe op een partner ligt op de
    // andere schil (geen buur erover); in de overlap met een partner beslist de bewerking en de zin, daarbuiten het
    // windingsgetal.
    for (auto& gb:gebieden_alle) if (!opties.inprent && !mantel[gb.fi].empty()) {
        const Vl& f=vl[gb.fi];
        auto op_een=[&](P q,bool strikt)->long {
            for (std::size_t pj:mantel[gb.fi]) if (op_partner(vl[pj],q,strikt)) return long(pj);
            return -1;
        };
        std::vector<std::array<int,3>> blijft;
        for (auto& k:gb.sleutels) if (op_een(delen.at({k[0],k[1]})[std::size_t(k[2])].k(.5),false)<0) blijft.push_back(k);
        gb.sleutels=std::move(blijft);
        auto p=gb.monster();
        eis(bool(p),"geen monsterpunt in gebied");
        const long pj=op_een(*p,true);
        if (spoor) {
            std::fprintf(stderr,"boolean: gebied van lap %zu, monster (%.17g,%.17g,%.17g), partner %ld\n",gb.fi,p->x,p->y,p->z,pj);
            for (std::size_t q:mantel[gb.fi]) {
                double u=.5,v=.5;
                startpunt(vl[q].o,*p,u,v);
                const double d=projecteer(vl[q].o,*p,u,v);
                std::fprintf(stderr,"   partner %zu: afstand %g, (u, v) (%g, %g), in %d op %d\n",q,d,u,v,int(in_vlak_q(vl[q],vl[q].q(u,v),true)),int(in_vlak_q(vl[q],vl[q].q(u,v),false)));
            }
        }
        if (pj<0) { gb.ligging=buiten(f.s,*p)?0:1; continue; }
        gb.samen=true;
        const std::size_t a=f.s==0?gb.fi:std::size_t(pj),b=f.s==0?std::size_t(pj):gb.fi;
        const bool zelfde=mantel_zin.at({a,b})!=0;
        const bool blijf=f.s==0 && (zelfde?soort!='-':soort=='-');
        bool bu=blijf;
        if (soort=='*' || (soort=='-' && f.s==1)) bu=!blijf;
        gb.ligging=bu?0:1;
    }
    // Onbesliste gebieden: een buur over een gedeelde deelribbe (die niet op de andere schil ligt)
    // ligt aan dezelfde kant.
    if (!opties.inprent) {
        std::map<std::array<int,3>,std::vector<std::size_t>> bij;
        // Een deelribbe die in een vlak vlak van de andere schil ligt (rand_in_vlak), ligt op die schil.
        std::set<std::array<int,3>> op_ander;
        for (auto [s,r,gi]:rand_in) {
            const auto& rij=deel(s,r);
            for (std::size_t j=0;j<rij.size();++j) if (in_vlak(vl[gi],rij[j].k(.5),false)) op_ander.insert({s,r,int(j)});
        }
        for (std::size_t i=0;i<gebieden_alle.size();++i)
            for (auto& k:gebieden_alle[i].sleutels) if (!op_ander.count(k)) bij[k].push_back(i);
        std::vector<std::size_t> rij;
        for (std::size_t i=0;i<gebieden_alle.size();++i) if (gebieden_alle[i].ligging>=0) rij.push_back(i);
        for (std::size_t q=0;;++q) {
            if (q==rij.size()) {
                // Een samenhangend deel zonder snijlijn: één gebied met het windingsgetal.
                std::size_t i=0;
                while (i<gebieden_alle.size() && gebieden_alle[i].ligging>=0) ++i;
                if (i==gebieden_alle.size()) break;
                auto& gb=gebieden_alle[i];
                auto p=gb.monster();
                eis(bool(p),"geen monsterpunt in gebied");
                gb.ligging=buiten(vl[gb.fi].s,*p)?0:1;
                rij.push_back(i);
            }
            const auto& gb=gebieden_alle[rij[q]];
            for (auto& k:gb.sleutels) for (auto j:bij[k]) if (gebieden_alle[j].ligging<0) {
                gebieden_alle[j].ligging=gb.ligging;
                rij.push_back(j);
            }
        }
    }
    klok("gebieden geklasseerd");
    if (opties.op_b) {
        bool op_b=true,iets=false;
        for (auto& gb:gebieden_alle) if (vl[gb.fi].s==0) { op_b=op_b && gb.samen; iets=true; }
        for (std::size_t i=0;i<nA;++i) iets=iets || weg[i];
        *opties.op_b=op_b && iets;
    }
    if (spoor) for (auto& gb:gebieden_alle) {
        const P m=gb.buiten.empty()?P{}:gb.buiten.front()(.5);
        std::fprintf(stderr,"boolean: gebied van vlak %zu (schil %d): %zu randen, %zu gaten, ligging %d, rand bij (%g,%g,%g)\n",
                     gb.fi,vl[gb.fi].s,gb.buiten.size(),gb.gaten.size(),gb.ligging,m.x,m.y,m.z);
    }

    Lichaam g;
    // Gehouden gebieden van samenvallende vlakken: per groep samenvallende vlakken (samenhangend over de partners)
    // samen in één vlak (verderop), onder het kleinste vlak van de groep.
    std::vector<std::size_t> groep(vl.size());
    for (std::size_t i=0;i<vl.size();++i) groep[i]=i;
    auto wortel=[&](std::size_t x) { while (groep[x]!=x) x=groep[x]=groep[groep[x]]; return x; };
    for (std::size_t i=0;i<vl.size();++i) for (std::size_t j:partners[i]) {
        const std::size_t a=wortel(i),b=wortel(j);
        if (a!=b) groep[std::max(a,b)]=std::min(a,b);
    }
    std::map<std::size_t,std::vector<const Gebied*>> samen_vlak;
    for (auto& gb:gebieden_alle) {
        const Vl& f=vl[gb.fi];
        if (!houd(f.s,gb.ligging==0)) continue;
        // Samenvoegen in één vlak alleen bij dezelfde normaal: in het algemene geval met tegengestelde zin houdt elk
        // vlak zijn eigen gehouden stukken (die van B omgekeerd bij het verschil).
        if (!partners[gb.fi].empty() && (!algemeen[gb.fi] || zelfde_zin[gb.fi] || f.s==0)) {
            samen_vlak[wortel(gb.fi)].push_back(&gb); continue;
        }
        const Veld& v=bron[f.s]->velden[f.i];
        const bool omkeren=soort=='-' && f.s==1;
        if (gb.volledig) g.voeg(v.lap,v.om!=omkeren);
        else {
            Lus buitenlus=gb.buiten;
            std::vector<Lus> gaten=gb.gaten;
            if (omkeren) { buitenlus=keer(buitenlus); for (auto& l:gaten) l=keer(l); }
            if (f.o.vlak) g.vlak(buitenlus,gaten);
            else g.trim(f.o.l,buitenlus,gaten,f.om!=omkeren);
        }
        if (v.analytisch) {
            if (!omkeren) g.velden.back().analytisch=v.analytisch;
            else {
                auto a=std::make_shared<Analytisch>(*v.analytisch);
                a->zin=!a->zin;
                g.velden.back().analytisch=a;
            }
        }
    }
    // Samenvallende vlakken: de randen van alle gehouden gebieden in het vlak, zonder de ribben die
    // twee ervan delen (tegengesteld doorlopen), opnieuw tot lussen gekoppeld; een lus tegen de klok
    // in (gezien van buiten) is een buitenrand, een andere een gat in de buitenrand die haar bevat.
    for (auto& [fa,rij]:samen_vlak) {
        const Vl& f=vl[fa];
        const double tol=1e-9*schaal;
        std::vector<Kromme> randen;
        for (const Gebied* gb:rij) {
            for (auto& k:gb->buiten) randen.push_back(k);
            for (auto& l:gb->gaten) for (auto& k:l) randen.push_back(k);
        }
        std::vector<char> weg(randen.size(),0);
        for (std::size_t x=0;x<randen.size();++x) for (std::size_t y=x+1;y<randen.size() && !weg[x];++y) {
            if (weg[y]) continue;
            const Kromme &a=randen[x],&b=randen[y];
            if (norm(a(0)-b(1))<=tol && norm(a(1)-b(0))<=tol && norm(a(.5)-b(.5))<=tol) weg[x]=weg[y]=1;
        }
        auto twee=[&](P q) { return Q2{dot(q-f.o.c,f.o.x),dot(q-f.o.c,f.o.y)}; };
        std::vector<char> klaar(randen.size(),0);
        struct Ring { Lus lus; std::vector<Q2> poly; double opp; };
        std::vector<Ring> ringen;
        for (std::size_t s0=0;s0<randen.size();++s0) if (!weg[s0] && !klaar[s0]) {
            Ring r;
            std::size_t k=s0;
            while (true) {
                klaar[k]=1;
                r.lus.push_back(randen[k]);
                for (int t=0;t<16;++t) r.poly.push_back(twee(randen[k](t/16.)));
                if (norm(randen[k](1)-randen[s0](0))<=tol) break;
                std::size_t volgende=randen.size();
                for (std::size_t j=0;j<randen.size();++j)
                    if (!weg[j] && !klaar[j] && norm(randen[j](0)-randen[k](1))<=tol) { volgende=j; break; }
                eis(volgende<randen.size(),"samenvallende vlakken: open rand na samenvoegen");
                k=volgende;
            }
            r.opp=oppervlakte(r.poly);
            ringen.push_back(std::move(r));
        }
        for (auto& r:ringen) if (r.opp>0) {
            std::vector<Lus> gaten;
            for (auto& h:ringen) if (h.opp<0 && in_veelhoek({r.poly},h.poly.front(),0)) {
                // Het kleinste omsluitende buitenrand krijgt het gat.
                bool kleinste=true;
                for (auto& r2:ringen) if (&r2!=&r && r2.opp>0 && r2.opp<r.opp && in_veelhoek({r2.poly},h.poly.front(),0)) kleinste=false;
                if (kleinste) gaten.push_back(h.lus);
            }
            g.vlak(r.lus,gaten);
            const Veld& v=bron[f.s]->velden[f.i];
            if (v.analytisch) g.velden.back().analytisch=v.analytisch;
        }
    }
    klok("vlakken opgebouwd");
    if (omgeving_gezet("WKERN_ROND_SPOOR")) {
        // Ribben die maar in één zin gebruikt worden (spoor bij een open uitkomst).
        std::vector<int> heen(g.ribben.size()),terug(g.ribben.size());
        for (auto& v:g.velden) for (auto& l:v.lussen) for (int id:l) ++(id>0?heen:terug)[std::abs(id)-1];
        bool open=false;
        for (std::size_t i=0;i<g.ribben.size();++i) if (heen[i]!=1 || terug[i]!=1) {
            open=true;
            const P a=g.ribben[i].kromme(0),b=g.ribben[i].kromme(1),m=g.ribben[i].kromme(.5);
            std::fprintf(stderr,"boolean: ribbe %zu heen %d terug %d (%.6g,%.6g,%.6g) (%.6g,%.6g,%.6g) (%.6g,%.6g,%.6g)\n",
                         i,heen[i],terug[i],a.x,a.y,a.z,m.x,m.y,m.z,b.x,b.y,b.z);
        }
        for (std::size_t j=0;open && j<g.velden.size();++j) {
            auto& v=g.velden[j];
            std::fprintf(stderr,"boolean: vlak %zu %s lussen %zu:",j,v.lap.gu?"lap":"vlak",v.lussen.size());
            for (auto& l:v.lussen) { for (int id:l) std::fprintf(stderr," %d",id); std::fprintf(stderr," |"); }
            std::fprintf(stderr,"\n");
        }
    }
    g.delen=opties.delen;
    g.afwijking=std::max({g.afwijking,A.afwijking,B.afwijking,benadering});
    if (opties.delen && g.velden.empty()) return g; // niets over: leeg (de API toetst dat)
    g.toets();
    return g;
}

Lichaam verenig(const Lichaam& A,const Lichaam& B) { return booleaans(A,B,'+'); }

bool gescheiden(const Lichaam& a,const Lichaam& b) {
    using D3=std::array<double,3>;
    auto arr=[](P x){ return D3{x.x,x.y,x.z}; };
    // Alle polen die een lichaam omvatten (de convexe omhulling van elke rand en lap, bij positieve gewichten).
    auto polen=[&](const Lichaam& g,std::vector<D3>& uit)->bool {
        for (auto& r:g.ribben) {
            for (double w:r.kromme.w) if (!(w>0)) return false;
            for (P q:r.kromme.p) uit.push_back(arr(q));
        }
        for (auto& v:g.velden) if (v.lap.gu) {
            for (auto& rij:v.lap.w) for (double w:rij) if (!(w>0)) return false;
            for (auto& rij:v.lap.p) for (P q:rij) uit.push_back(arr(q));
        }
        std::stable_sort(uit.begin(),uit.end());
        uit.erase(std::unique(uit.begin(),uit.end()),uit.end());
        return !uit.empty();
    };
    std::vector<D3> pa,pb;
    if (!polen(a,pa) || !polen(b,pb)) return false;
    // Een vlak loodrecht op een coördinaatas: de polen van a hoogstens waar die van b beginnen (exact vergeleken).
    for (int k=0;k<3;++k) {
        double ha=-1e300,la=1e300,hb=-1e300,lb=1e300;
        for (auto& q:pa) { ha=std::max(ha,q[std::size_t(k)]); la=std::min(la,q[std::size_t(k)]); }
        for (auto& q:pb) { hb=std::max(hb,q[std::size_t(k)]); lb=std::min(lb,q[std::size_t(k)]); }
        if (ha<=lb || hb<=la) return true;
    }
    // Alle polen aan één kant (of op het vlak): 1 of -1, 2 allemaal op het vlak, 0 aan beide kanten.
    auto kant=[](const D3& x,const D3& y,const D3& z,const std::vector<D3>& q)->int {
        int boven=0,onder=0;
        for (auto& p:q) {
            const int s=exact::orient3d(x.data(),y.data(),z.data(),p.data());
            boven+=s>0; onder+=s<0;
            if (boven && onder) return 0;
        }
        return boven?1:onder?-1:2;
    };
    auto scheidt=[&](const D3& x,const D3& y,const D3& z) {
        const int ka=kant(x,y,z,pa);
        if (ka!=1 && ka!=-1) return false;
        return kant(x,y,z,pb)==-ka;
    };
    // Drie exacte punten van een vlak vlak: zijn drager als zijn assen langs de coördinaatassen liggen, anders de
    // polen van zijn randen (het verste punt en het punt met de grootste oppervlakte).
    auto drie=[&](const Lichaam& g,const Veld& v,std::array<D3,3>& d)->bool {
        if (v.analytisch && v.analytisch->soort==0 && assen_exact(*v.analytisch)) {
            const auto& x=*v.analytisch;
            d={arr(x.o),arr(x.o+x.x),arr(x.o+kruis(x.z,x.x))};
            return norm(kruis(x.x,kruis(x.z,x.x)))>0;
        }
        std::vector<P> q;
        for (auto& l:v.lussen) for (int id:l) for (P x:g.ribben[std::size_t(std::abs(id)-1)].kromme.p) q.push_back(x);
        if (q.size()<3) return false;
        std::size_t i=0,j=0;
        double li=0,lj=0;
        for (std::size_t k=1;k<q.size();++k) if (norm(q[k]-q[0])>li) { li=norm(q[k]-q[0]); i=k; }
        for (std::size_t k=1;k<q.size();++k) if (norm(kruis(q[i]-q[0],q[k]-q[0]))>lj) { lj=norm(kruis(q[i]-q[0],q[k]-q[0])); j=k; }
        if (!(lj>0)) return false;
        d={arr(q[0]),arr(q[i]),arr(q[j])};
        // Alle randpolen in dat vlak (exact), anders is het geen vlak dat we kennen.
        for (P x:q) if (exact::orient3d(d[0].data(),d[1].data(),d[2].data(),arr(x).data())!=0) return false;
        return true;
    };
    for (const Lichaam* g:{&a,&b}) for (auto& v:g->velden) if (!v.lap.gu) {
        std::array<D3,3> d;
        if (drie(*g,v,d) && scheidt(d[0],d[1],d[2])) return true;
    }
    // Twee rechte ribben die in één vlak liggen (bv. kruisende ribben die elkaar raken): het vlak door beide.
    for (auto& ra:a.ribben) {
        if (ra.kromme.p.size()!=2 || ra.kromme.g!=1) continue;
        const D3 a0=arr(ra.kromme.p[0]),a1=arr(ra.kromme.p[1]);
        for (auto& rb:b.ribben) {
            if (rb.kromme.p.size()!=2 || rb.kromme.g!=1) continue;
            const D3 b0=arr(rb.kromme.p[0]),b1=arr(rb.kromme.p[1]);
            if (exact::orient3d(a0.data(),a1.data(),b0.data(),b1.data())!=0) continue;
            for (const D3& c:{b0,b1}) {
                const double u[3]={a1[0]-a0[0],a1[1]-a0[1],a1[2]-a0[2]};
                // c niet op de lijn a0 a1: het vlak (a0, a1, c) is bepaald.
                const double w[3]={c[0]-a0[0],c[1]-a0[1],c[2]-a0[2]};
                if (!(std::abs(u[1]*w[2]-u[2]*w[1])+std::abs(u[2]*w[0]-u[0]*w[2])+std::abs(u[0]*w[1]-u[1]*w[0])>0)) continue;
                if (scheidt(a0,a1,c)) return true;
                break;
            }
        }
    }
    return false;
}

Lichaam samen(const std::vector<Lichaam>& delen) {
    Lichaam g;
    for (auto& d:delen) {
        const Id p0=Id(g.punten.size()),r0=Id(g.ribben.size());
        g.punten.insert(g.punten.end(),d.punten.begin(),d.punten.end());
        for (auto e:d.ribben) { e.a+=p0; e.b+=p0; g.ribben.push_back(std::move(e)); }
        for (auto v:d.velden) {
            for (auto& l:v.lussen) for (int& id:l) id=id>0?id+int(r0):id-int(r0);
            for (int& id:v.zijde) if (id) id=id>0?id+int(r0):id-int(r0);
            g.velden.push_back(std::move(v));
        }
        g.afwijking=std::max(g.afwijking,d.afwijking);
    }
    return g;
}

Lichaam bouw(const W& ops) {
    eis(ops.soort=='[' && !ops.a.empty(),"lege lappenbewerking");
    auto& eerste=ops.a[0].a;
    eis(eerste.size()==2 && eerste[0].s=="lappen","eerste bewerking moet lappen zijn");
    Lichaam g=naai(eerste[1]);
    for (std::size_t i=1;i<ops.a.size();++i) {
        auto& op=ops.a[i].a;
        eis(op.size()==2 && op[0].s=="plus" && op[1].soort=='[' && op[1].a.size()==2 && op[1].a[0].s=="lappen",
            "alleen plus met een lappenlichaam ondersteund");
        g=verenig(g,naai(op[1].a[1]));
    }
    return g;
}
}
