// Ringtorussen met radiale sneden en aantoonbaar losse ringen: exacte B-rep en net.
#include "torusgroep.h"
#include "draaiblok.h"
#include "netinstelling.h"
#include "omwenteling.h"
#include "samen.h"
#include "vrij.h"
#include <algorithm>
#include <charconv>
#include "wis.h"

namespace wkern::vrij {
namespace {
bool ring(const Bewerking& b) {
    return b.vorm==Vorm::torus && b.straal>b.eindstraal && b.eindstraal>0 &&
           !vergelijk(Geheel(b.hoeken[1])-b.hoeken[0],360000);
}

BRep leeg() {
    BRep b;
    b.vrij=std::make_shared<Geometrie>();
    b.vrij->bereken=[](std::size_t){ return algebra::inhoud::Grenzen{}; };
    return b;
}

// De vier open kwadranten in volgorde van de azimut. Alleen bakzijden
// door de as mogen de mantel snijden. De overige zijden moeten het
// volledige bereik dekken of de hele torus uitsluiten.
std::optional<BRep> knip(Bewerking t,const Bewerking& bak,bool aftrekken) {
    if (!ring(t) || bak.vorm!=Vorm::box) return {};
    unsigned masker=15;
    for (int j=0;j<3;++j) {
        Geheel m=t.eindstraal;
        if (j<2) m+=t.straal;
        auto l=Geheel(bak.hoek[j])-t.hoek[j],h=l+bak.maten[j];
        if (vergelijk(l,m)>=0 || vergelijk(h,-m)<=0) { masker=0; break; }
        if (vergelijk(l,-m)>0) {
            if (j==2 || l.teken()) return {};
            masker&=j==0 ? 9:3;
        }
        if (vergelijk(h,m)<0) {
            if (j==2 || h.teken()) return {};
            masker&=j==0 ? 6:12;
        }
    }
    if (aftrekken) masker^=15;
    if (!masker) return leeg();
    if (masker!=15) {
        int begin=0;
        while (!(masker&(1u<<begin)) || (masker&(1u<<((begin+3)%4)))) ++begin;
        int eind=begin+1;
        while (masker&(1u<<(eind%4))) ++eind;
        t.hoeken={begin*90000,eind*90000};
    }
    t.soort=Soort::basis;
    return omwenteling({t});
}

struct Cirkelas {
    Punt p;
    int as;
    Maat R,r;
};

// Een volle ring hangt alleen af van middelpunt en aslijn. Neem een
// plaatsing uitsluitend over bij exact samenvallende intervalgrenzen.
std::optional<Cirkelas> ligging(const Bewerking& b,bool lokaal) {
    Cirkelas c{b.hoek,2,b.straal,b.eindstraal};
    if (lokaal || !b.draai) return c;
    const auto m=beweging(*b.draai,b.eenheid,128);
    c.as=-1;
    for (int j=0;j<3;++j) {
        const auto& z=m[4*j+2];
        if (vergelijk(z.laag,z.hoog)) return {};
        if (z.laag.teken()) {
            if (c.as>=0 || vergelijk(absoluut(z.laag),z.noemer)) return {};
            c.as=j;
        }
        auto t=m[4*j+3];
        for (int k=0;k<3;++k) if (b.hoek[k]) t=t+m[4*j+k]*b.hoek[k];
        if (vergelijk(t.laag,t.hoog) || (t.laag%t.noemer).teken()) return {};
        auto s=(t.laag/t.noemer).tekst();
        if (std::from_chars(s.data(),s.data()+s.size(),c.p[j]).ec!=std::errc{}) return {};
    }
    if (c.as<0) return {};
    return c;
}

bool los(const Cirkelas& a,const Cirkelas& b) {
    std::array<Geheel,3> d;
    for (int j=0;j<3;++j) d[j]=Geheel(b.p[j])-a.p[j];
    auto buis=Geheel(a.r)+b.r;
    if (a.as!=b.as) {
        if (d[a.as].teken() || d[b.as].teken()) return false;
        // De middelpunten liggen op de gemeenschappelijke snijlijn van
        // de cirkelvlakken. Voor projecties u,v daarop is de afstand²
        // (u-v-d)² + R1²-u² + R2²-v² bilineair. Het minimum ligt dus
        // in een hoek van [-R1,R1] × [-R2,R2].
        for (auto u:{a.R,-a.R}) for (auto v:{b.R,-b.R})
            if (vergelijk(absoluut(Geheel(u)-v-d[3-a.as-b.as]),buis)<=0) return false;
        return true;
    }
    // Evenwijdige cirkelvlakken. Tel de axiale afstand² op bij de
    // afstand² tussen de geprojecteerde cirkels. Kwadrateer alleen
    // als het linkerlid positief is.
    auto rest=buis*buis-d[a.as]*d[a.as];
    if (rest.teken()<0) return true;
    Geheel q;
    for (int j=0;j<3;++j) if (j!=a.as) q+=d[j]*d[j];
    auto R=Geheel(a.R)+b.R;
    if (vergelijk(q,R*R)<=0) {
        R=Geheel(a.R)-b.R;
        if (vergelijk(q,R*R)>=0) return false;
    }
    auto t=q+R*R-rest;
    return t.teken()>0 && vergelijk(t*t,4*q*R*R)>0;
}

BRep plaats(Bewerking b,Cirkelas c) {
    b.hoek={};
    b.draai.reset();
    b.soort=Soort::basis;
    auto deel=omwenteling({b});
    if (!deel) throw std::logic_error("ontbrekende volle torus");
    auto& g=*deel->vrij;
    g.eenheid=b.eenheid;
    Punt as{};
    as[c.as]=1;
    g.dragers.at(0)=algebra::torus(c.p,as,c.R,c.r);
    // De gewone bemonstering gebruikt lokale z. Een cyclische permutatie
    // brengt die naar de gekozen as met behoud van de oriëntatie.
    g.net=[maak=g.net,c](const BRep& grens) {
        auto n=maak(grens);
        for (auto& p:n.monsters) {
            const auto lokaal=p;
            for (int j=0;j<3;++j) {
                int k=(c.as+1+j)%3;
                p[k]=double(c.p[k])+lokaal[j];
            }
        }
        return n;
    };
    return std::move(*deel);
}

// Herken precies één snijvlak door het middelpunt. Alle overige
// vlakken liggen aan of buiten de omhullende doos van de ring.
bool halveer(const Bewerking& t,const Bewerking& bak,Punt& tekens) {
    if (bak.vorm!=Vorm::box) return false;
    int as=-1;
    for (int j=0;j<3;++j) {
        Geheel m=t.eindstraal;
        if (j<2) m+=t.straal;
        auto l=Geheel(bak.hoek[j])-t.hoek[j],h=l+bak.maten[j];
        if (vergelijk(l,-m)<=0 && vergelijk(h,m)>=0) continue;
        if (as>=0 || tekens[j]) return false;
        as=j;
        if (!l.teken() && vergelijk(h,m)>=0) tekens[j]=1;
        else if (!h.teken() && vergelijk(l,-m)<=0) tekens[j]=-1;
        else return false;
    }
    return as>=0;
}

// Rechtshandige assen met de gekozen radiale en axiale richting.
template<class T> std::array<T,3> richt(Punt h,T x,T y,T z) {
    return {x*int(h[0])-y*int(h[1]*h[2]),
            x*int(h[1])+y*int(h[0]*h[2]),z*int(h[2])};
}

Net deelnet(const Geometrie& g,Maat groot,Maat klein) {
    Net net;
    const double R=double(groot),r=double(klein),pi=pi_d;
    auto aantal=[&](double maat,double minimum,Id maximum) {
        auto k=std::ceil(pi*std::sqrt(maat/(1600.*g.eenheid))/4);
        return 2*Id(std::clamp(k,minimum,double(maximum)));
    };
    const Id n=aantal(R+r,detail::netminimum(4.,16.),96);
    const Id m=aantal(r,detail::netminimum(4.,12.),48);
    std::vector<Id> rooster(4*m*n,geen);
    auto id=[&](Id j,Id i)->Id& { return rooster[(j%(2*n))*2*m+i%(2*m)]; };
    for (Id j=0;j<2*n;++j) {
        double x=j==0 || j==n ? 0 : wis::sin(pi*j/n),y=-wis::cos(pi*j/n);
        for (Id i=0;i<=(j<=n?2*m-1:m);++i) {
            double rho=R+r*wis::cos(pi*i/m),z=i==m ? 0:r*wis::sin(pi*i/m);
            auto p=richt(g.torushelften,rho*x,rho*y,z);
            for (int k=0;k<3;++k) p[k]+=double(g.oorsprong[k]);
            id(j,i)=Id(net.monsters.size());
            net.monsters.push_back(p);
        }
    }
    auto vier=[&](Id a,Id b,Id c,Id d) {
        net.driehoeken.push_back({a,b,c});
        net.driehoeken.push_back({a,c,d});
    };
    for (Id j=0;j<2*n;++j) {
        for (Id i=0;i<(j<n?2*m:m);++i)
            vier(id(j,i),id(j+1,i),id(j+1,i+1),id(j,i+1));
        if (j>=n) vier(id(j+1,0),id(j,0),id(j,m),id(j+1,m));
    }
    for (Id i=m+1;i<2*m;++i) {
        net.driehoeken.push_back({id(0,m),id(0,i),id(0,i+1)});
        net.driehoeken.push_back({id(n,m),id(n,i+1),id(n,i)});
    }
    return net;
}

// De unie bevat in de ene axiale helft de hele ring en in de andere
// een halve ring. Hun gemeenschappelijke evenaar is een kaartnaad.
std::optional<BRep> helften(const std::vector<Bewerking>& ops) {
    if (ops[1].soort!=Soort::doorsnede || ops[2].soort!=Soort::plus ||
        ops[3].soort!=Soort::doorsnede) return {};
    int i=ops[0].vorm==Vorm::torus?0:1,j=ops[2].vorm==Vorm::torus?2:3;
    const auto& a=ops[i];
    const auto& b=ops[j];
    if (!ring(a) || !ring(b) || a.hoek!=b.hoek ||
        a.straal!=b.straal || a.eindstraal!=b.eindstraal) return {};
    Punt h{};
    if (!halveer(a,ops[1-i],h) || !halveer(b,ops[5-j],h) || !h[2]) return {};
    auto R=a.straal,r=a.eindstraal;
    if (R>INT64_MAX-r) return {};
    BRep uit;
    uit.vrij=std::make_shared<Geometrie>();
    auto& g=*uit.vrij;
    g.torushelften=h;
    g.oorsprong=a.hoek;
    g.bereken=[=](std::size_t bits) { return algebra::inhoud::torus(R,r,bits)*3/4; };
    g.net=[=](const BRep& grens){return deelnet(*grens.vrij,R,r);};
    g.dragers={algebra::torus({},{0,0,1},R,r),algebra::vlak({0,0,h[2]},0),
               algebra::vlak({h[0],h[1],0},0)};
    auto punt=[&](Maat x,Maat y,Maat z){g.knopen.emplace_back(richt(h,x,y,z));};
    for (auto s:{R+r,R-r}) {
        punt(0,-s,0); punt(s,0,0); punt(0,s,0); punt(-s,0,0);
    }
    punt(0,-R,-r); punt(0,R,-r);
    auto& schil=uit.schillen.emplace_back();
    auto vlak=[&](Id d,int zin) {
        schil.vlakken.push_back(Id(uit.vlakken.size()));
        Drager drager{-1,0};
        drager.definitie=d;
        uit.vlakken.push_back({drager,zin,0,{}});
    };
    std::map<std::pair<Id,Id>,Id> open;
    auto& rij=uit.halfribben;
    auto lus=[&](std::initializer_list<Id> knopen) {
        const auto l=Id(uit.lussen.size()),start=Id(rij.size()),n=Id(knopen.size());
        uit.vlakken.back().lussen.push_back(l);
        uit.lussen.push_back({start,Id(uit.vlakken.size()-1)});
        for (Id k=0;k<n;++k) {
            auto p=knopen.begin()[k],q=knopen.begin()[(k+1)%n],w=start+k;
            rij.push_back({p,start+(k+1)%n,geen,l,geen});
            auto t=open.find({q,p});
            if (t==open.end()) open.emplace(std::make_pair(p,q),w);
            else {
                Id v=t->second;
                rij[v].tegen=w;
                rij[w].tegen=v;
                rij[v].ribbe=rij[w].ribbe=Id(uit.ribben.size());
                uit.ribben.push_back({q,p,v,w,{-1}});
                open.erase(t);
            }
        }
    };
    // Vanaf de negatieve y-as in stappen van 90° rond de z-as.
    // Buiten 0..3, binnen 4..7, de twee laagste punten 8 en 9.
    vlak(0,1); lus({0,1,2,3}); lus({4,7,6,5});
    vlak(0,1); lus({4,5,6,9,2,1,0,8});
    vlak(1,-1); lus({0,3,2,6,7,4});
    vlak(2,-1); lus({4,8,0});
    vlak(2,-1); lus({2,9,6});
    if (!open.empty()) throw std::logic_error("onvolledige omloop van halve torussen");
    return uit;
}
}

std::optional<BRep> torusgroep(const std::vector<Bewerking>& ops,bool lokaal) {
    if (ops.size()<2) return {};
    const auto& a=ops[0];
    const auto& b=ops[1];
    if (a.vorm!=Vorm::torus && b.vorm!=Vorm::torus) return {};
    std::optional<BRep> uit;
    if (lokaal && ops.size()==4 && b.soort==Soort::doorsnede) {
        uit=helften(ops);
    } else if (lokaal && ops.size()==2 && (a.vorm==Vorm::box || b.vorm==Vorm::box)) {
        if (b.soort==Soort::snij || b.soort==Soort::doorsnede)
            uit=a.vorm==Vorm::box ? knip(b,a,false):knip(a,b,false);
        else if (b.soort==Soort::min) uit=knip(a,b,true);
    } else {
        std::vector<Cirkelas> cirkels;
        for (auto& op:ops) {
            if (!ring(op) || (&op!=&a && op.soort!=Soort::plus)) return {};
            auto c=ligging(op,lokaal);
            if (!c) return {};
            for (auto& ander:cirkels) if (!los(*c,ander)) return {};
            cirkels.push_back(*c);
        }
        uit=plaats(a,cirkels.front());
        for (std::size_t j=1;j<ops.size();++j)
            uit=voeg_schillen(std::move(*uit),plaats(ops[j],cirkels[j]),false);
    }
    if (uit) {
        uit->vrij->eenheid=a.eenheid;
        if (lokaal) uit->vrij->draai=a.draai;
    }
    return uit;
}
}
