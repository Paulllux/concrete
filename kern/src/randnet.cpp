#include "randnet.h"
#include "netinstelling.h"
#include <algorithm>
#include <cmath>
#include <numeric>
#include <unordered_map>
#include <unordered_set>
#include <stdexcept>
#include "wis.h"

namespace wkern::detail {
void kaartnet(Net&, const std::vector<std::array<Id,2>>&);
}

namespace wkern::vrij {
namespace {
using P = Monster6;
using Drie = std::array<Id,3>;
using Kant = std::array<Id,2>;
using Sleutel = std::uint64_t;
constexpr double pi = pi_d;

Sleutel paar(Id a, Id b) { return Sleutel(a)<<32 | b; }
Sleutel lijn(Id a, Id b) { return a<b ? paar(a,b) : paar(b,a); }
P som(P a,P b) { return {a[0]+b[0],a[1]+b[1],a[2]+b[2]}; }
P maal(P a,double k) { return {a[0]*k,a[1]*k,a[2]*k}; }
P minpunt(P a,P b) { return {a[0]-b[0],a[1]-b[1],a[2]-b[2]}; }
double dot(P a,P b) { return a[0]*b[0]+a[1]*b[1]+a[2]*b[2]; }
P kruis(P a,P b) {
    return {a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]};
}
P eenheid(P p) {
    const double l=std::sqrt(dot(p,p));
    if (!(l>0)) throw std::runtime_error("as van netkaart ontbreekt");
    return maal(p,1/l);
}
double zijde(P a,P b,P c) {
    return (b[0]-a[0])*(c[1]-a[1])-(b[1]-a[1])*(c[0]-a[0]);
}

// De pool ligt buiten het te bedekken bolstuk. Voor een mantel neemt
// de projectiestraal af met de hoogte, zodat hoek × hoogte en de kaart
// dezelfde zin hebben. Rond een scherpe top sluit de kaart in het midden.
class Projectie {
    Netkaart k;
    P x,y,z;
    bool punt;
public:
    explicit Projectie(const Netkaart& kaart) : k(kaart), punt(k.vorm==Vorm::kegel && k.eind==0) {
        z=eenheid(k.vorm==Vorm::bol ? maal(k.pool,-1) : k.as);
        P hulp{};
        int j=0;
        for (int i=1;i<3;++i) if (std::abs(z[i])<std::abs(z[j])) j=i;
        hulp[j]=1;
        x=eenheid(kruis(hulp,z));
        y=kruis(z,x);
    }

    P vlak(P p) const {
        const P q=minpunt(p,k.p);
        const double a=dot(q,x), b=dot(q,y), c=dot(q,z);
        if (k.vorm==Vorm::box) return {a,b,0};
        const double r=wis::hypot(a,b);
        if (k.vorm==Vorm::bol) {
            if (r==0 && c<=0) throw std::runtime_error("netpool op een bolrand");
            const double f=c<0 ? (k.r-c)/(r*r) : 1/(k.r+c);
            return {a*f,b*f,0};
        }
        if (punt && r<k.r*1e-14) return {};
        if (!(r>0)) throw std::runtime_error("as in mantelnet");
        // Rond een rakende kap kan de koorde van een cirkel op de
        // binnenboog vallen. Een tweede kaart met vier rechte zijden
        // houdt een lijn van constante hoogte daar recht.
        if (k.vierkant) {
            double s=std::max(std::abs(a),std::abs(b)),t=2-c/k.h;
            return {a/s*t,b/s*t,0};
        }
        const double f=(punt ? r/k.r : 2-c/k.h)/r;
        return {a*f,b*f,0};
    }

    P ruimte(P a) const {
        const P radiaal=som(maal(x,a[0]),maal(y,a[1]));
        if (k.vorm==Vorm::box) return som(k.p,radiaal);
        const double r2=dot(a,a);
        if (k.vorm==Vorm::bol)
            return som(k.p,maal(som(maal(radiaal,2),maal(z,1-r2)),k.r/(1+r2)));
        const double rho=std::sqrt(r2);
        const double d=k.vierkant?std::max(std::abs(a[0]),std::abs(a[1])):rho;
        const double t=std::clamp((punt ? 1 : 2)-d,0.,1.);
        const double r=(1-t)*k.r+t*k.eind;
        return som(som(k.p,maal(z,t*k.h)),maal(radiaal,rho>0 ? r/rho : 0));
    }

    template<class F> void rooster(F voeg) const {
        if (k.vorm==Vorm::box) return;
        if (punt) voeg(P{},true);
        const bool bol=k.vorm==Vorm::bol;
        // De boog van een smalle kegelsector wordt bij de top heel kort.
        // Verfijn voor STL zowel de lagen als de hoekverdeling per laag.
        const int factor=detail::fijn_net && k.vorm==Vorm::kegel ? 4 : 1;
        const int lagen=bol ? int(detail::netminimum(14.,28.)) : 6*factor;
        for (int i=1;i<lagen;++i) {
            const double t=double(i)/lagen;
            const double r=bol ? wis::tan(t*pi/2) : (punt ? 1 : 2)-t;
            const int n=bol ? std::max(6,int(std::ceil(2*lagen*wis::sin(pi*t)))) :
                        punt ? std::max(6,int(std::ceil(32*r*factor))) : 32*factor;
            for (int j=0;j<n;++j) {
                const double a=(j+.37+.5*(i%2))*2*pi/n;
                const double s=k.vierkant?r/std::max(std::abs(wis::cos(a)),std::abs(wis::sin(a))):r;
                voeg(P{s*wis::cos(a),s*wis::sin(a),0},false);
            }
        }
        if (bol) voeg(P{},false);
    }
};

void bolnet(const Netkaart& kaart,int zin,Net& net) {
    constexpr Id n=32, m=16;
    const Id start=Id(net.monsters.size());
    auto drie=[&](Id a,Id b,Id c) {
        if (zin<0) std::swap(b,c);
        net.driehoeken.push_back({a,b,c});
    };
    auto punt=[&](P v){ net.monsters.push_back(som(kaart.p,maal(v,kaart.r))); };
    punt({0,0,-1});
    for (Id i=1;i<m;++i) {
        const double h=pi*(double(i)/m-.5), r=wis::cos(h);
        const Id rij=Id(net.monsters.size());
        for (Id j=0;j<n;++j) {
            const double t=2*pi*j/n;
            punt({r*wis::cos(t),r*wis::sin(t),wis::sin(h)});
            const Id a=rij+j,b=rij+(j+1)%n;
            if (i==1) drie(start,b,a);
            else { drie(a-n,b-n,b); drie(a-n,b,a); }
            if (i+1==m) drie(a,b,rij+n);
        }
    }
    punt({0,0,1});
}

// Plaats alleen binnenmonsters. De koorden van de gerichte lussen blijven
// aan twee kanten identiek. Bij een top op een inwendige diagonaal moeten
// de beide aanliggende driehoeken dezelfde nieuwe index gebruiken.
void invoegen(Net& kaart,Net& net,const Projectie& projectie,P q,bool top) {
    auto& d=kaart.driehoeken;
    auto& p=kaart.monsters;
    for (std::size_t j=0;j<d.size();++j) {
        const auto [a,b,c]=d[j];
        if (top && (p[a]==q || p[b]==q || p[c]==q)) return;
        const double s=zijde(p[a],p[b],q),t=zijde(p[b],p[c],q),u=zijde(p[c],p[a],q);
        if (s<0 || t<0 || u<0) continue;
        const double klein=std::min({s,t,u});
        const Id k=Id(p.size());
        if (klein<=(s+t+u)*1e-9) {
            if (!top) return;
            const int i=s==klein ? 0 : t==klein ? 1 : 2;
            const Id v=d[j][i],w=d[j][(i+1)%3],h=d[j][(i+2)%3];
            for (std::size_t l=0;l<d.size();++l) for (int r=0;r<3;++r) {
                if (d[l][r]!=w || d[l][(r+1)%3]!=v) continue;
                const Id g=d[l][(r+2)%3];
                d[j]={v,k,h}; d[l]={w,k,g};
                d.push_back({k,w,h}); d.push_back({k,v,g});
                p.push_back(q);
                net.monsters.push_back(projectie.ruimte(q));
                return;
            }
            return;
        }
        d[j]={a,b,k};
        d.push_back({b,c,k});
        d.push_back({c,a,k});
        p.push_back(q);
        net.monsters.push_back(projectie.ruimte(q));
        return;
    }
}

// Lawson-wissels op uitsluitend de inwendige diagonalen van één kaart.
// Twee overstaande hoeken met negatieve som van cotangenten zijn samen
// groter dan π. Bij bijna gelijke diagonalen behouden we de eerdere keuze.
// Gerichte kant -> driehoek, als open adressering (lineair zoeken): dezelfde bewerkingen als een
// unordered_map (zetten, zoeken, wissen, tellen, doorlopen), zonder een toewijzing per kant.
class Kantkaart {
    std::vector<Sleutel> sleutel;
    std::vector<Id> waarde;
    std::vector<unsigned char> staat;           // 0 leeg, 1 bezet, 2 gewist
    std::size_t bezet=0,gebruikt=0,masker=0;
    static std::size_t meng(Sleutel k) {
        k^=k>>33; k*=0xff51afd7ed558ccdULL; k^=k>>33; k*=0xc4ceb9fe1a85ec53ULL; k^=k>>33;
        return std::size_t(k);
    }
    void maat(std::size_t n) {
        std::size_t c=16;
        while (c<2*n) c*=2;
        std::vector<Sleutel> s(c);
        std::vector<Id> w(c);
        std::vector<unsigned char> t(c);
        std::swap(s,sleutel); std::swap(w,waarde); std::swap(t,staat);
        masker=c-1; bezet=gebruikt=0;
        for (std::size_t i=0;i<t.size();++i) if (t[i]==1) zet(s[i],w[i]);
    }
public:
    static constexpr std::size_t geen_plek=std::size_t(-1);
    void reserve(std::size_t n) { maat(n); }
    std::size_t zoek(Sleutel k) const {
        if (staat.empty()) return geen_plek;
        for (std::size_t i=meng(k)&masker;;i=(i+1)&masker) {
            if (staat[i]==0) return geen_plek;
            if (staat[i]==1 && sleutel[i]==k) return i;
        }
    }
    void zet(Sleutel k,Id w) {
        if (2*(gebruikt+1)>staat.size()) maat(std::max<std::size_t>(bezet+1,staat.size()/2));
        std::size_t vrij=geen_plek,i=meng(k)&masker;
        for (;;i=(i+1)&masker) {
            if (staat[i]==1 && sleutel[i]==k) { waarde[i]=w; return; }
            if (staat[i]==2 && vrij==geen_plek) vrij=i;
            if (staat[i]==0) break;
        }
        if (vrij==geen_plek) { vrij=i; ++gebruikt; }
        sleutel[vrij]=k; waarde[vrij]=w; staat[vrij]=1; ++bezet;
    }
    bool count(Sleutel k) const { return zoek(k)!=geen_plek; }
    Id op(std::size_t i) const { return waarde[i]; }
    Id at(Sleutel k) const {
        const auto i=zoek(k);
        if (i==geen_plek) throw std::out_of_range("Kantkaart::at");
        return waarde[i];
    }
    void wis_plek(std::size_t i) { staat[i]=2; --bezet; }
    void wis(Sleutel k) { const auto i=zoek(k); if (i!=geen_plek) wis_plek(i); }
    template<class F> void elk(const F& f) const {
        for (std::size_t i=0;i<staat.size();++i) if (staat[i]==1) f(sleutel[i]);
    }
};

class Diagonalen {
    Net& kaart;
    Kantkaart buur;
    std::vector<Kant> werk;

    void registreer(Id j) {
        auto t=kaart.driehoeken[j];
        for (int i=0;i<3;++i) {
            Id a=t[i], b=t[(i+1)%3];
            buur.zet(paar(a,b),j);
            if (buur.count(paar(b,a))) werk.push_back({a,b});
        }
    }
    Id derde(Id j,Id a,Id b) const {
        for (Id c:kaart.driehoeken[j]) if (c!=a && c!=b) return c;
        throw std::runtime_error("dubbele knoop in kaart");
    }
public:
    explicit Diagonalen(Net& k):kaart(k) {
        buur.reserve(4*k.driehoeken.size());
        for (Id i=0;i<k.driehoeken.size();++i) registreer(i);
    }

    void verbeter() {
        auto& p=kaart.monsters;
        std::size_t rest=64*kaart.driehoeken.size();
        while (!werk.empty() && rest--) {
            auto [a,b]=werk.back();
            werk.pop_back();
            const auto h=buur.zoek(paar(a,b)),r=buur.zoek(paar(b,a));
            if (h==Kantkaart::geen_plek || r==Kantkaart::geen_plek) continue;
            const Id j=buur.op(h),k=buur.op(r);
            const Id c=derde(j,a,b),d=derde(k,b,a);
            if (zijde(p[c],p[d],p[b])<=0 || zijde(p[d],p[c],p[a])<=0) continue;
            const auto ca=minpunt(p[a],p[c]),cb=minpunt(p[b],p[c]);
            const auto da=minpunt(p[a],p[d]),db=minpunt(p[b],p[d]);
            const double l=dot(ca,cb)*zijde(p[d],p[b],p[a]);
            const double m=dot(da,db)*zijde(p[c],p[a],p[b]);
            if (l+m>=-1e-12*(std::abs(l)+std::abs(m))) continue;
            if (buur.count(paar(c,d)) || buur.count(paar(d,c))) continue;
            buur.wis_plek(h); buur.wis_plek(r);
            kaart.driehoeken[j]={c,d,b};
            kaart.driehoeken[k]={d,c,a};
            registreer(j); registreer(k);
        }
    }

    // Een binnenkoord tussen twee randmonsters kan ook op de buurdrager
    // voorkomen. Splits dat koord dan op de eigen drager.
    void onderscheid(Net& net,const Projectie& projectie,Id grens,std::unordered_set<Sleutel>& bezet) {
        std::vector<Kant> dubbel;
        buur.elk([&](Sleutel s) {
            Id a=Id(s>>32), b=Id(s);
            if (a<b && b<grens && buur.count(paar(b,a)) && !bezet.insert(lijn(a,b)).second)
                dubbel.push_back({a,b});
        });
        std::stable_sort(dubbel.begin(),dubbel.end());
        for (auto [a,b]:dubbel) {
            const Id k=Id(net.monsters.size());
            P q=maal(som(kaart.monsters[a],kaart.monsters[b]),.5);
            net.monsters.push_back(projectie.ruimte(q));
            kaart.monsters.push_back(q);
            for (int i=0;i<2;++i) {
                const Id j=buur.at(paar(a,b)),c=derde(j,a,b);
                kaart.driehoeken[j]={a,k,c};
                kaart.driehoeken.push_back({k,b,c});
                buur.wis(paar(a,b));
                registreer(j); registreer(Id(kaart.driehoeken.size()-1));
                std::swap(a,b);
            }
        }
    }
};

// Puntcontacten behouden één exacte knoop in de B-rep. Enkel de weergave
// krijgt voor elke extra gesloten waaier een afzonderlijke index.
void waaiers(Net& net) {
    const auto aantal=net.driehoeken.size()*3;
    auto volgende=[](Id i){return i%3==2 ? i-2 : i+1;};
    auto punt=[&](Id i)->Id& {return net.driehoeken[i/3][i%3];};
    std::unordered_map<Sleutel,Id> kant;
    kant.reserve(aantal);
    for (Id i=0;i<aantal;++i)
        if (!kant.emplace(paar(punt(i),punt(volgende(i))),i).second)
            throw std::runtime_error("dubbel gericht netkoord");
    // Leg alle overgangen vast vóór de eerste index wordt gesplitst.
    std::vector<Id> over(aantal);
    for (Id i=0;i<aantal;++i) {
        const auto it=kant.find(paar(punt(volgende(i)),punt(i)));
        if (it==kant.end()) throw std::runtime_error("open netwaaier");
        over[i]=volgende(it->second);
    }
    std::vector<bool> bezocht(aantal),bekend(net.monsters.size());
    for (Id i=0;i<aantal;++i) {
        if (bezocht[i]) continue;
        const Id a=punt(i);
        Id b=a;
        if (bekend[a]) {
            b=Id(net.monsters.size());
            net.monsters.push_back(net.monsters[a]);
        }
        bekend[a]=true;
        Id j=i;
        do {
            if (bezocht[j]) throw std::runtime_error("gebroken netwaaier");
            bezocht[j]=true;
            punt(j)=b;
            j=over[j];
        } while (i!=j);
    }
}
// Kleine randen kunnen na projectie op de vlakkaart op één punt vallen.
// Trek alleen aanliggende randmonsters samen, in beide buurvlakken vóór
// de triangulatie. De B-rep en de maatberekeningen blijven ongewijzigd.
using Rijen = std::vector<std::vector<Id>>;
Rijen verkort(const Rijen& bron,Net& net) {
    auto& p=net.monsters;
    if (p.empty()) return {};
    auto lo=p.front(),hi=lo;
    for (auto v:p) for (int k=0;k<3;++k) {
        lo[k]=std::min(lo[k],v[k]);
        hi[k]=std::max(hi[k],v[k]);
    }
    const auto diagonaal=minpunt(hi,lo);
    const double klein=dot(diagonaal,diagonaal)*0x1p-92; // (64 eps)² in binary64
    // Laat tussenmonsters dichter dan de binary32-resolutie weg. Een
    // eindpunt blijft behouden, ook wanneer de boog maar één koorde krijgt.
    const double stap=detail::fijn_net ? std::max(dot(lo,lo),dot(hi,hi))*0x1p-48 : 0.;
    auto afstand2=[&](Id a,Id b) {
        auto v=minpunt(p[a],p[b]);
        return dot(v,v);
    };
    std::vector<Id> groep(p.size());
    std::iota(groep.begin(),groep.end(),Id(0));
    auto zoek=[&](Id a){ while (groep[a]!=a) a=groep[a]; return a; };
    Rijen uit;
    uit.reserve(bron.size());
    for (const auto& rand:bron) {
        auto& rij=uit.emplace_back();
        rij.push_back(rand.front());
        for (std::size_t j=1;j<rand.size();++j) {
            Id a=rij.back(),b=rand[j];
            if (j+1<rand.size() && (afstand2(a,b)<stap || afstand2(b,rand.back())<stap)) continue;
            rij.push_back(b);
            if (afstand2(a,b)<=klein) {
                a=zoek(a); b=zoek(b);
                groep[std::max(a,b)]=std::min(a,b);
            }
        }
    }
    std::vector<bool> gebruikt(p.size());
    for (const auto& rij:uit) for (Id j:rij) gebruikt[zoek(j)]=true;
    Id aantal=0;
    for (Id j=0;j<p.size();++j) {
        if (groep[j]!=j) groep[j]=groep[groep[j]];
        else if (gebruikt[j]) {
            p[aantal]=p[j];
            groep[j]=aantal++;
        }
    }
    p.resize(aantal);
    for (auto& rij:uit) {
        for (auto& a:rij) a=groep[a];
        rij.erase(std::unique(rij.begin(),rij.end()),rij.end());
    }
    return uit;
}

// Als een smalle strook in de weergave helemaal wegvalt, kunnen zijn
// twee lange zijden hetzelfde koord in tegengestelde zin worden. Alleen
// identieke netindices op hetzelfde vlak mogen tegen elkaar wegvallen.
void schrap_retour(std::vector<Kant>& kanten) {
    std::unordered_multimap<Sleutel,std::size_t> open;
    open.reserve(kanten.size());
    for (std::size_t j=0;j<kanten.size();++j) {
        auto [a,b]=kanten[j];
        auto t=open.find(paar(b,a));
        if (t==open.end()) open.emplace(paar(a,b),j);
        else {
            kanten[t->second][0]=kanten[j][0]=geen;
            open.erase(t);
        }
    }
    kanten.erase(std::remove_if(kanten.begin(),kanten.end(),
                                [](Kant k){return k[0]==geen;}),kanten.end());
}
} // namespace

void scheid_waaiers(Net& net) { waaiers(net); }

// Zoals invoegen(..., false) voor elk punt: de eerste driehoek (in volgorde) die het punt bevat krijgt
// het punt, op een kant of hoek niets. De driehoeken worden niet allemaal doorlopen maar via vakken op
// hun omhullende gezocht; dunne of verkeerd gerichte driehoeken worden altijd getoetst. Zelfde keuze,
// zelfde net.
void verfijn_kaart(Net& kaart,const std::vector<Monster6>& punten) {
    auto& d=kaart.driehoeken;
    auto& p=kaart.monsters;
    if (punten.size()<16 || d.size()<64) {
        const Projectie vlak({Vorm::box,{},{0,0,1}});
        Net los;
        for (auto q:punten) invoegen(kaart,los,vlak,q,false);
        Diagonalen(kaart).verbeter();
        return;
    }
    double lo[2]={1e300,1e300},hi[2]={-1e300,-1e300};
    for (const auto& t:d) for (Id i:t) for (int k:{0,1}) { lo[k]=std::min(lo[k],p[i][k]); hi[k]=std::max(hi[k],p[i][k]); }
    const double bx=std::max(hi[0]-lo[0],1e-300),by=std::max(hi[1]-lo[1],1e-300);
    const double n=std::sqrt(double(d.size()));
    const int nx=std::clamp(int(std::ceil(n*std::sqrt(bx/by))),1,1024),ny=std::clamp(int(std::ceil(n*std::sqrt(by/bx))),1,1024);
    const double wx=bx/nx,wy=by/ny,marge=1e-9*std::max(bx,by);
    auto vak=[&](double x,double w,double o,int m) { return std::clamp(int(std::floor((x-o)/w)),0,m-1); };
    std::vector<std::vector<Id>> vakken(std::size_t(nx)*ny);
    std::vector<Id> altijd;
    auto neem=[&](Id j) {
        const auto [a,b,c]=d[j];
        double l2=0;
        for (auto [x,y]:{std::pair{a,b},std::pair{b,c},std::pair{c,a}}) {
            const double ex=p[y][0]-p[x][0],ey=p[y][1]-p[x][1];
            l2=std::max(l2,ex*ex+ey*ey);
        }
        if (!(zijde(p[a],p[b],p[c])>1e-9*l2)) { altijd.push_back(j); return; }
        const int i0=vak(std::min({p[a][0],p[b][0],p[c][0]})-marge,wx,lo[0],nx);
        const int i1=vak(std::max({p[a][0],p[b][0],p[c][0]})+marge,wx,lo[0],nx);
        const int j0=vak(std::min({p[a][1],p[b][1],p[c][1]})-marge,wy,lo[1],ny);
        const int j1=vak(std::max({p[a][1],p[b][1],p[c][1]})+marge,wy,lo[1],ny);
        for (int i=i0;i<=i1;++i) for (int k=j0;k<=j1;++k) vakken[std::size_t(i)*ny+k].push_back(j);
    };
    for (Id j=0;j<d.size();++j) neem(j);
    for (auto q:punten) {
        Id beste=geen;
        double s=0,t=0,u=0;
        auto toets=[&](Id j) {
            if (j>=beste) return;
            const auto [a,b,c]=d[j];
            const double s1=zijde(p[a],p[b],q),t1=zijde(p[b],p[c],q),u1=zijde(p[c],p[a],q);
            if (s1<0 || t1<0 || u1<0) return;
            beste=j; s=s1; t=t1; u=u1;
        };
        if (q[0]>=lo[0]-marge && q[0]<=hi[0]+marge && q[1]>=lo[1]-marge && q[1]<=hi[1]+marge)
            for (Id j:vakken[std::size_t(vak(q[0],wx,lo[0],nx))*ny+vak(q[1],wy,lo[1],ny)]) toets(j);
        for (Id j:altijd) toets(j);
        if (beste==geen) continue;
        if (std::min({s,t,u})<=(s+t+u)*1e-9) continue;
        const auto [a,b,c]=d[beste];
        const Id k=Id(p.size());
        d[beste]={a,b,k};
        d.push_back({b,c,k});
        d.push_back({c,a,k});
        p.push_back(q);
        neem(beste);                 // kleiner dan voorheen: de oude vakken blijven een ruime keuze
        neem(Id(d.size()-2));
        neem(Id(d.size()-1));
    }
    Diagonalen(kaart).verbeter();
}

void randnet(const BRep& grens,const std::vector<Netkaart>& kaarten,const Rijen& bron,Net& net,bool herstel) {
    const auto ingekort=detail::fijn_net || herstel ? verkort(bron,net) : Rijen{};
    const auto& rijen=ingekort.empty() ? bron : ingekort;
    const Id randpunten=Id(net.monsters.size());
    std::unordered_set<Sleutel> bezet;
    for (const auto& rij:rijen) for (std::size_t j=1;j<rij.size();++j)
        bezet.insert(lijn(rij[j-1],rij[j]));
    for (Id i=0;i<grens.vlakken.size();++i) {
        const auto& v=grens.vlakken[i];
        const auto& k=kaarten.at(i);
        if (v.lussen.empty() && k.vorm==Vorm::bol) {
            bolnet(k,v.zin,net);
            continue;
        }
        const Projectie projectie(k);
        Net kaart;
        kaart.monsters.resize(net.monsters.size());
        std::vector<Kant> kanten;
        for (Id l:v.lussen) {
            const Id start=grens.lussen[l].begin;
            Id h=start;
            do {
                const auto& helft=grens.halfribben[h];
                const auto& rij=rijen.at(helft.ribbe);
                const bool heen=(grens.ribben[helft.ribbe].heen==h)==(v.zin>0);
                for (Id j:rij) kaart.monsters.at(j)=projectie.vlak(net.monsters.at(j));
                for (std::size_t j=1;j<rij.size();++j)
                    kanten.push_back(heen ? Kant{rij[j-1],rij[j]} : Kant{rij[j],rij[j-1]});
                h=helft.volgende;
            } while (h!=start);
        }
        if (herstel) schrap_retour(kanten);
        detail::kaartnet(kaart,kanten);
        projectie.rooster([&](P q,bool top){invoegen(kaart,net,projectie,q,top);});
        Diagonalen d(kaart);
        d.verbeter();
        d.onderscheid(net,projectie,randpunten,bezet);
        for (auto t:kaart.driehoeken) {
            if (v.zin<0) std::swap(t[0],t[1]);
            net.driehoeken.push_back(t);
        }
    }
    waaiers(net);
    if (herstel && !gesloten(net)) throw std::runtime_error("open net na samentrekken van randmonsters");
}
} // namespace wkern::vrij
