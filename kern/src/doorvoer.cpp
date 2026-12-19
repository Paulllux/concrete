// Twee cilinders waarvan de smalle schuin door de brede steekt: exacte B-rep, inhoud en net.
#include "doorvoer.h"
#include "dwars.h"
#include <algorithm>
#include <cmath>
#include "wis.h"

namespace wkern::vrij {
namespace {
using namespace dwarsvlak;

struct Omtrek {
    V midden,x,y;
    V knoop(int j) const {
        return midden-(j%2 ? y : x)*Q(j<2?-1:1);
    }
};

struct Doorvoer {
    // De volgorde van de beide einden is die langs de as van de buitenwand.
    Omtrek buiten[2],ellips[2],einde[2];
    Q secans;
    bool om,schijf,ring,uitsteek;
};

std::optional<Doorvoer> onderzoek(const Bewerking& a,const Bewerking& b,
                                 Soort op,bool wissel) {
    if (a.straal<=b.straal) return {};
    // Zonder R |cos(gamma)| > r kan zelfs een gecentreerde ellips
    // niet strikt binnen de cirkel liggen.
    Z n,m,h;
    for (int j=0;j<3;++j) {
        n+=Z(a.richting[j])*a.richting[j];
        m+=Z(b.richting[j])*b.richting[j];
        h+=Z(a.richting[j])*b.richting[j];
    }
    if (vergelijk(h*h*a.straal*a.straal,n*m*b.straal*b.straal)<=0) return {};
    auto u=vector(a.richting),v=vector(b.richting);
    u=u*(Q(1)/norm(u));
    v=v*(Q(1)/norm(v));
    const auto c=in(u,v);
    if (!c.teken()) return {};
    auto w=uit(u,v);
    if (!in(w,w).teken()) return {};
    const auto sinus=norm(w),secans=Q(1)/absq(c);
    auto x=w*(Q(1)/sinus),y=uit(u,x),z=uit(v,x)*Q(c.teken());
    const Q R=a.straal,r=b.straal;
    const auto uitslag=r*secans*sinus,ruimte=R-r*secans;
    if (ruimte.teken()<=0) return {};
    Doorvoer d{};
    d.secans=secans;
    d.om=c.teken()<0;
    d.schijf=op==Soort::snij;
    d.ring=op==Soort::plus || (op==Soort::min && !wissel);
    d.uitsteek=op==Soort::plus || (op==Soort::min && wissel);
    auto p=beginpunt(a),q=beginpunt(b);
    for (int k:{0,1}) {
        auto kap=p-u*Q(k ? -a.lengte : 0);
        auto t=in(u,kap-q)/c;
        // De uiterste beschrijvenden op de schuine kap zijn t ± r tan(gamma).
        if (vergelijk(t,uitslag)<=0 || vergelijk(t+uitslag,b.lengte)>=0) return {};
        auto midden=q-v*(-t);
        auto delta=midden-kap;
        // De grootste halve as van de geprojecteerde cirkel is r/|c|.
        // Tussen beide kappen volgt de insluiting uit convexiteit.
        if (vergelijk(in(delta,delta),kw(ruimte))>=0) return {};
        d.buiten[k]={kap,x*R,y*R};
        d.ellips[k]={midden,x*r,y*(r*secans)};
        d.einde[k]={q-v*Q((bool(k)!=d.om) ? -b.lengte : 0),x*r,z*r};
    }
    return d;
}

Id vlak(BRep& b,Id drager,int zin,Id schil) {
    Id index=Id(b.vlakken.size());
    Drager d{-1,0}; d.definitie=drager;
    b.vlakken.push_back({d,zin,schil,{}});
    b.schillen[schil].vlakken.push_back(index);
    return index;
}

Id kap(BRep& b,const Bewerking& a,int einde,int zin,Id schil) {
    auto& g=*b.vrij;
    Id drager=Id(g.dragers.size());
    Z d,n;
    for (int k=0;k<3;++k) {
        d+=Z(a.richting[k])*a.hoek[k];
        n+=Z(a.richting[k])*a.richting[k];
    }
    auto start=asbegin(a);
    if (start.teken()) {
        g.kappen.emplace(drager,Eindkap{a.richting,einde ? a.lengte : 0,{},{},start.breuk()});
    } else if (einde) {
        auto l=n.wortel_vloer();
        if (!vergelijk(l*l,n)) d+=l*a.lengte;
        else g.kappen.emplace(drager,Eindkap{a.richting,a.lengte,{},{}});
    }
    g.dragers.push_back(algebra::vlak(a.richting,d));
    return vlak(b,drager,zin,schil);
}

void omloop(BRep& b,const Omtrek& ring,Id plan,Id wand,bool vooruit,const V& verschuiving) {
    auto& g=*b.vrij;
    Id p=Id(g.knopen.size()),h=Id(b.halfribben.size());
    auto kapid=b.vlakken[plan].drager.definitie;
    auto kaart=g.kappen.find(kapid);
    Kromme c{-1};
    c.definitie=Id(g.krommen.size());
    g.krommen.emplace_back(g.dragers[kapid],g.dragers[b.vlakken[wand].drager.definitie]);
    auto lus=[&](Id f,Id j) {
        Id l=Id(b.lussen.size());
        b.vlakken[f].lussen.push_back(l);
        b.lussen.push_back({j,f});
        return l;
    };
    auto l=lus(vooruit ? plan : wand,h),r=lus(vooruit ? wand : plan,h+1);
    for (Id j=0;j<4;++j) {
        auto q=ring.knoop(j);
        g.knopen.push_back(radicaalpunt(q,{},Q(0)));
        if (kaart!=g.kappen.end())
            kaart->second.lokaal.emplace(p+j,radicaalpunt(q-verschuiving,{},Q(0)));
        Id a=p+j,e=p+(j+1)%4,v=Id(b.ribben.size()),i=h+2*j;
        b.ribben.push_back({a,e,i,i+1,c});
        b.halfribben.push_back({a,h+2*((j+1)%4),i+1,l,v});
        b.halfribben.push_back({e,h+2*((j+3)%4)+1,i,r,v});
    }
}

BRep maak(const Doorvoer& d,const Bewerking& a,const Bewerking& b) {
    BRep uit;
    uit.vrij=std::make_shared<Geometrie>();
    auto& g=*uit.vrij;
    g.dragers.push_back(algebra::cilinder(a.hoek,a.richting,a.straal));
    g.dragers.push_back(algebra::cilinder(b.hoek,b.richting,b.straal));
    bool los=!d.schijf && !d.ring;
    uit.schillen.resize(los ? 2 : 1);
    Id buiten=d.ring ? vlak(uit,0,1,0) : geen;
    Id binnen=d.uitsteek ? geen : vlak(uit,1,d.schijf?1:-1,0);
    for (int k:{0,1}) {
        Id schil=los ? Id(k) : 0;
        int zin=k ? 1 : -1;
        Id plan=kap(uit,a,k,los ? -zin : zin,schil);
        auto verschuiving=d.buiten[k].midden-vector(a.hoek);
        if (d.ring) omloop(uit,d.buiten[k],plan,buiten,k!=0,verschuiving);
        Id wand=binnen;
        if (d.uitsteek) {
            wand=vlak(uit,1,1,schil);
            int j=int(bool(k)!=d.om);
            Id vlakid=kap(uit,b,j,j?1:-1,schil);
            omloop(uit,d.einde[k],vlakid,wand,k!=0,d.einde[k].midden-vector(b.hoek));
        }
        omloop(uit,d.ellips[k],plan,wand,d.schijf==bool(k),verschuiving);
    }
    return uit;
}

Net bemonster(const Doorvoer& d,const Geometrie& g) {
    Net n;
    // Dezelfde hoek op de cirkel en de ellips duidt dezelfde
    // beschrijvende van de smalle cilinder aan.
    const Id aantal=4*Id(std::clamp(std::ceil(std::sqrt(double(g.dragers[0].r)/double(g.eenheid))/48),12.,96.));
    // Leg in elk kapvlak een hulpcirkel concentrisch om de ellips.
    // Voor ruimte s=R-r/|c| en centrumafstand d ligt (s²-d²)/(4s)
    // strikt tussen nul en s-d. De hulpcirkel past dus ook in de buitenring.
    const double pi=pi_d;
    Omtrek hulp[2];
    std::vector<double> naden{0.,pi/2,pi,3*pi/2,2*pi};
    if (d.ring) for (int k:{0,1}) {
        Q R=g.dragers[0].r,r=g.dragers[1].r*d.secans,s=R-r;
        auto delta=d.ellips[k].midden-d.buiten[k].midden;
        auto d2=in(delta,delta);
        auto f=(r+(kw(s)-d2)/(4*s))/R;
        hulp[k]={d.ellips[k].midden,d.buiten[k].x*f,d.buiten[k].y*f};
        // Bij veel excentriciteit nemen we de verschuivingsrichting op.
        // Dan past ook de ingeschreven veelhoek. In het andere geval
        // volstaat de apothema, want cos(π/n) > 1-5/n².
        if (vergelijk(d2,kw(R*(1-f)*(1-Q(5)/Q(aantal*aantal))))>=0) {
            double hoek=wis::atan2(in(delta,d.buiten[k].y).waarde(),in(delta,d.buiten[k].x).waarde());
            naden.push_back(hoek<0 ? hoek+2*pi : hoek);
        }
    }
    std::stable_sort(naden.begin(),naden.end());
    std::vector<double> hoeken;
    for (Id j=1;j<naden.size();++j) {
        const auto breedte=naden[j]-naden[j-1];
        Id stappen=Id(std::ceil(aantal*breedte/(2*pi)));
        for (Id i=0;i<stappen;++i) hoeken.push_back(naden[j-1]+breedte*i/stappen);
    }
    const Id m=Id(hoeken.size());
    auto voeg=[&](const V& v) {
        auto j=Id(n.monsters.size());
        n.monsters.push_back({v[0].waarde(),v[1].waarde(),v[2].waarde()});
        return j;
    };
    auto ring=[&](const Omtrek& o) {
        Id i=Id(n.monsters.size());
        M p,x,y;
        for (int k=0;k<3;++k) {
            p[k]=o.midden[k].waarde();
            x[k]=o.x[k].waarde();
            y[k]=o.y[k].waarde();
        }
        for (double t:hoeken) {
            auto& v=n.monsters.emplace_back();
            for (int k=0;k<3;++k) v[k]=p[k]+x[k]*wis::cos(t)+y[k]*wis::sin(t);
        }
        return i;
    };
    auto drie=[&](Id a,Id b,Id c,bool om) {
        if (om) std::swap(a,b);
        n.driehoeken.push_back({a,b,c});
    };
    auto brug=[&](Id a,Id b,bool om) {
        for (Id j=0;j<m;++j) {
            Id t=(j+1)%m;
            drie(a+j,a+t,b+t,om);
            drie(a+j,b+t,b+j,om);
        }
    };
    auto schijf=[&](Id a,const V& midden,bool om) {
        Id p=voeg(midden);
        for (Id j=0;j<m;++j) drie(p,a+j,a+(j+1)%m,om);
    };
    Id buiten[2]{},ellips[2];
    for (int k:{0,1}) {
        ellips[k]=ring(d.ellips[k]);
        if (d.ring) {
            buiten[k]=ring(d.buiten[k]);
            Id tussen=ring(hulp[k]);
            brug(buiten[k],tussen,!k);
            brug(tussen,ellips[k],!k);
        } else schijf(ellips[k],d.ellips[k].midden,d.schijf!=bool(k));
        if (d.uitsteek) {
            Id einde=ring(d.einde[k]);
            brug(einde,ellips[k],k!=0);
            schijf(einde,d.einde[k].midden,!k);
        }
    }
    if (d.ring) brug(buiten[0],buiten[1],false);
    if (!d.uitsteek) brug(ellips[0],ellips[1],!d.schijf);
    return n;
}
} // namespace

std::optional<BRep> doorvoer(const std::vector<Bewerking>& ops) {
    using namespace dwarsvlak;
    if (ops.size()!=2 || ops[0].vorm!=Vorm::cyl || ops[1].vorm!=Vorm::cyl) return {};
    auto op=ops[1].soort;
    if (op!=Soort::snij && op!=Soort::min && op!=Soort::plus) return {};
    bool wissel=ops[0].straal<ops[1].straal;
    const auto& a=ops[wissel];
    const auto& b=ops[!wissel];
    auto d=onderzoek(a,b,op,wissel);
    if (!d) return {};
    BRep grens=maak(*d,a,b);
    auto& g=*grens.vrij;
    g.net=[v=*d](const BRep& uit){return bemonster(v,*uit.vrij);};
    g.bereken=[secans=d->secans,op,wissel,R=a.straal,H=a.lengte,r=b.straal,h=b.lengte](std::size_t bits) {
        auto factor=i::grenzen(secans.reeel(),bits);
        auto basis=i::cilinder(r,H,bits);
        G snede{basis.laag*factor.laag,basis.hoog*factor.hoog,basis.noemer*factor.noemer};
        if (op==Soort::snij) return snede;
        auto v=(wissel ? i::cilinder(r,h,bits) : i::cilinder(R,H,bits))-snede;
        if (op==Soort::plus) v=v+(wissel ? i::cilinder(R,H,bits) : i::cilinder(r,h,bits));
        return v;
    };
    return grens;
}
} // namespace wkern::vrij
