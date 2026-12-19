// Pijpbocht met twee gelijke rechte benen en een kwartslag: herkenning, exacte B-rep en net.
#include "bocht.h"
#include "draaiblok.h"
#include "netinstelling.h"
#include "vrij.h"
#include <algorithm>
#include <charconv>
#include "wis.h"

namespace wkern::vrij {
namespace {
using G=algebra::inhoud::Grenzen;

// Gebruik de plaatsing pas na een bewijs dat de benodigde coördinaten
// exact op het rooster liggen. Een cilinderas mag ongenormaliseerd zijn.
struct Plaats {
    std::array<G,12> m;
    explicit Plaats(const Bewerking& b) {
        if (b.draai) m=beweging(*b.draai,b.eenheid,160);
        else for (int j=0;j<3;++j) m[5*j]={1,1,1};
    }
    G component(Punt p,int k,bool richting) const {
        G x=richting?G{}:m[4*k+3];
        for (int j=0;j<3;++j) if (p[j]) x=x+m[4*k+j]*p[j];
        return x;
    }
    int as(Punt v) const {
        int uit=0;
        for (int j=0;j<3;++j) {
            auto d=component(v,j,true);
            if (vergelijk(d.laag,d.hoog)) return 0;
            if (!d.laag.teken()) continue;
            if (uit) return 0;
            uit=d.laag.teken()*(j+1);
        }
        return uit;
    }
};

bool kwart(const Bewerking& t,Punt& o) {
    if (t.straal<=0 || t.straal>=t.eindstraal || t.eindstraal>INT64_MAX-t.straal ||
        t.hoeken[0]%90000 || vergelijk(Geheel(t.hoeken[1])-t.hoeken[0],90000)) return false;
    const Plaats p(t);
    constexpr Punt v[]={{1,0,0},{0,1,0},{-1,0,0},{0,-1,0}};
    int j=int(t.hoeken[0]/90000%4+4)%4;
    int a=p.as(v[j]),b=p.as(v[(j+1)%4]);
    if (!((a==1 && b==3) || (a==3 && b==1))) return false;
    for (int k=0;k<3;++k) {
        auto x=p.component(t.hoek,k,false);
        if (vergelijk(x.laag,x.hoog) || (x.laag%x.noemer).teken()) return false;
        auto s=(x.laag/x.noemer).tekst();
        if (std::from_chars(s.data(),s.data()+s.size(),o[k]).ec!=std::errc{}) return false;
    }
    return true;
}

int been(const Bewerking& b,Punt o,Maat R,Maat r,Maat L) {
    if (b.vorm!=Vorm::cyl || b.straal!=r || b.lengte!=L) return 0;
    const Plaats p(b);
    int as=p.as(b.richting);
    if (abs(as)!=1 && abs(as)!=3) return 0;
    int k=abs(as)-1;
    for (int j=0;j<3;++j) {
        auto x=p.component(b.hoek,j,false);
        Geheel q=Geheel(o[j])+(j==2-k?R:j==k && as>0?-L:0);
        if (vergelijk(x.laag,x.hoog) || vergelijk(x.laag,q*x.noemer)) return 0;
    }
    return abs(as);
}

// Bij vaste y en s=sqrt(r²-y²) is de doorsnede van elk been een
// rechthoek met breedte 2s. Als s>R overlappen ze op [R-s,0]².
// Beide zichtbare binnenwanden eindigen dan op x=z=R-s.
Net bochtnet(const Geometrie& g) {
    Net n;
    const auto [groot,klein,lengte]=g.bocht;
    const double R=double(groot),r=double(klein),L=double(lengte);
    const double h=std::sqrt(double(klein-groot)*double(klein+groot));
    const double pi=pi_d,beta=wis::atan2(h,R);
    auto kwartjes=[&](double straal) {
        return Id(std::clamp(std::ceil(pi*std::sqrt(straal/(1600.*g.eenheid))/4),
                             detail::netminimum(5.,24.),96.));
    };
    const Id m=kwartjes(r),k=kwartjes(r+R);
    auto punt=[&](double x,double y,double z) {
        Id i=Id(n.monsters.size());
        n.monsters.push_back({x+double(g.oorsprong[0]),y+double(g.oorsprong[1]),z+double(g.oorsprong[2])});
        return i;
    };
    auto drie=[&](Id a,Id b,Id c) {
        if (a!=b && b!=c && a!=c) n.driehoeken.push_back({a,b,c});
    };
    auto vier=[&](Id a,Id b,Id c,Id d) { drie(a,b,c); drie(a,c,d); };
    const Id kapx=punt(-L,0,R),kapz=punt(R,0,-L);
    struct Rij { Id ex,ez; std::vector<Id> wand; };
    auto rij=[&](double y,double rho,bool boog) {
        Rij t{punt(-L,y,rho),punt(rho,y,-L)};
        if (boog) {
            t.wand.push_back(punt(rho,y,0));
            for (Id j=1;j<k;++j) {
                double a=(.5*pi*j)/k;
                t.wand.push_back(punt(rho*wis::cos(a),y,rho*wis::sin(a)));
            }
            t.wand.push_back(punt(0,y,rho));
        } else t.wand.assign(k+1,punt(rho,y,rho));
        return t;
    };
    auto verbind=[&](const Rij& a,const Rij& b) {
        drie(kapx,a.ex,b.ex);
        drie(kapz,b.ez,a.ez);
        vier(a.ex,a.wand.back(),b.wand.back(),b.ex);
        vier(a.ez,b.ez,b.wand.front(),a.wand.front());
        for (Id j=0;j<k;++j) vier(a.wand[j],b.wand[j],b.wand[j+1],a.wand[j+1]);
    };
    auto begin=rij(-h,0,false),vorige=begin;
    auto voeg=[&](Rij t) { verbind(vorige,t); vorige=std::move(t); };
    // De hoek om de buis loopt van de onderste naar de bovenste pool
    // en terug via de ellips op het bissectricevlak. Gebruik verschillen
    // van cosinussen in productvorm vlak bij de pool.
    auto binnen=[&](double u,int zin,bool boog) {
        double rho=2*r*wis::sin((u+beta)/2)*wis::sin((u-beta)/2);
        voeg(rij(zin*r*wis::sin(u),rho,boog));
    };
    for (Id i=1;i<m;++i) binnen(beta+(.5*pi-beta)*i/m,-1,true);
    voeg(rij(-r,R,true));
    for (Id i=1;i<2*m;++i) {
        double u=.5*pi*(double(i)-m)/m;
        voeg(rij(r*wis::sin(u),R+r*wis::cos(u),true));
    }
    voeg(rij(r,R,true));
    for (Id i=m-1;i>0;--i) binnen(beta+(.5*pi-beta)*i/m,1,true);
    voeg(rij(h,0,false));
    for (Id i=m-1;i>0;--i) binnen(beta*i/m,1,false);
    voeg(rij(0,double(groot-klein),false));
    for (Id i=1;i<m;++i) binnen(beta*i/m,-1,false);
    verbind(vorige,begin);
    return n;
}

BRep grens(Punt o,Punt maten,Maat eenheid) {
    BRep b;
    b.vrij=std::make_shared<Geometrie>();
    auto& g=*b.vrij;
    g.oorsprong=o;
    g.eenheid=eenheid;
    g.bocht=maten;
    g.bereken=[maten](std::size_t bits){return bochtinhoud(maten,bits);};
    g.net=[](const BRep& grens){return bochtnet(*grens.vrij);};
    const auto [R,r,L]=maten;
    g.dragers={algebra::torus({},{0,1,0},R,r),
               algebra::cilinder({0,0,R},{1,0,0},r),algebra::cilinder({R,0,0},{0,0,1},r),
               algebra::vlak({-1,0,0},L),algebra::vlak({0,0,-1},L)};
    // De twee polen en het binnenste punt splitsen de meridianen
    // en de gemeenschappelijke ellips in bogen kleiner dan een halve slag.
    auto y=algebra::Poly::x();
    for (auto h:algebra::isoleer(y*y-algebra::Poly(Geheel(r)*r-Geheel(R)*R)))
        g.knopen.emplace_back(h,std::array<algebra::Poly,3>{0,y,0});
    for (Punt p:{Punt{R+r,0,0},Punt{0,0,R+r},Punt{R-r,0,R-r},
                 Punt{-L,0,R+r},Punt{-L,r,R},Punt{-L,0,R-r},Punt{-L,-r,R},
                 Punt{R+r,0,-L},Punt{R,r,-L},Punt{R-r,0,-L},Punt{R,-r,-L}})
        g.knopen.emplace_back(p);
    auto& schil=b.schillen.emplace_back();
    for (Id i=0;i<5;++i) {
        Drager d{-1,0};
        d.definitie=i;
        b.vlakken.push_back({d,1,0});
        schil.vlakken.push_back(i);
    }
    auto lus=[&](Id f,std::array<Id,4> rij) {
        Id l=Id(b.lussen.size()),start=Id(b.halfribben.size());
        b.vlakken[f].lussen.push_back(l);
        b.lussen.push_back({start,f});
        for (Id j=0;j<4;++j)
            b.halfribben.push_back({rij[j],start+(j+1)%4,geen,l,geen});
    };
    // Polen 0 en 1, buitenpunten 2 en 3, binnenpunt 4.
    lus(0,{0,2,1,3});
    lus(1,{0,3,1,4}); lus(1,{5,8,7,6});
    lus(2,{1,2,0,4}); lus(2,{9,10,11,12});
    lus(3,{5,6,7,8}); lus(4,{9,12,11,10});
    auto& h=b.halfribben;
    for (Id j=0;j<h.size();++j) if (h[j].tegen==geen) {
        Id a=h[j].begin,v=h[h[j].volgende].begin,k=j+1;
        while (k<h.size() && (h[k].begin!=v || h[h[k].volgende].begin!=a)) ++k;
        if (k==h.size() || h[k].tegen!=geen) throw std::logic_error("onvolledige omloop van bocht");
        h[j].tegen=k; h[k].tegen=j;
        h[j].ribbe=h[k].ribbe=Id(b.ribben.size());
        b.ribben.push_back({a,v,j,k,{-1}});
    }
    return b;
}
}

std::optional<BRep> bocht(const std::vector<Bewerking>& ops) {
    if (ops.size()!=3 || ops[0].soort!=Soort::basis ||
        ops[1].soort!=Soort::plus || ops[2].soort!=Soort::plus) return {};
    for (const auto& b:ops) if (b.plaats || b.fijn || b.eenheid!=ops[0].eenheid) return {};
    int j=0;
    while (j<3 && ops[j].vorm!=Vorm::torus) ++j;
    if (j==3) return {};
    const auto& t=ops[j];
    Punt o;
    if (!kwart(t,o)) return {};
    auto R=t.straal,r=t.eindstraal,L=ops[(j+1)%3].lengte;
    if (L<=r-R) return {};
    int a=been(ops[(j+1)%3],o,R,r,L),b=been(ops[(j+2)%3],o,R,r,L);
    if (!a || !b || a==b) return {};
    return grens(o,{R,r,L},t.eenheid);
}
}
