// Drie loodrechte cilinders met gelijke straal door één punt: exacte B-rep en net.
#include "driekruising.h"
#include "boogflux.h"
#include "vrij.h"

#include <algorithm>
#include <cmath>

namespace wkern::vrij {
namespace {

using Z = algebra::Geheel;
using Q = algebra::Breuk;
using V = algebra::inhoud::Drie;
using Vec = std::array<double,3>;
using Index = std::pair<Q,Id>; // tan² van de booghoek vanaf de pool, knoopnummer
struct Boog {
    std::vector<Index> knopen;
    std::vector<Id> heen;
};
using Bogen = std::array<std::array<Boog,8>,3>; // poolas, octant

Z in(const V& u, const V& v) { return u[0]*v[0]+u[1]*v[1]+u[2]*v[2]; }
V kruis(const V& a, const V& b) {
    return {a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]};
}
V kort(const V& u) {
    auto d = ggd(u[0],ggd(u[1],u[2]));
    return {u[0]/d,u[1]/d,u[2]/d};
}
V geheel(const Punt& v) { return {v[0],v[1],v[2]}; }
Id bit(int i) { return Id(1)<<i; }
int zin(Id octant, int i) { return (octant&bit(i)) ? 1 : -1; }

// Het vlak normaal op as i door de beide andere assen heeft peil d.
// Bij loodrechte assen bestaan de drie zulke vlakken precies als de assen
// één punt gemeen hebben. De twee eindvlakken mogen de polen nog raken.
bool kies(const std::vector<Bewerking>& ops, Geometrie& g,
          std::array<algebra::Drager,3>& midden) {
    if (ops.size()!=3 || ops[0].soort!=Soort::basis || ops[1].soort!=Soort::snij ||
        ops[2].soort!=Soort::snij) return false;
    const Z R = ops[0].straal;
    std::array<V,3> as;
    for (int i=0;i<3;++i) {
        const auto& a=ops[i];
        if (a.vorm!=Vorm::cyl || a.straal<=0 || vergelijk(R,a.straal) ||
            a.richting==Punt{} || a.lengte<=a.straal) return false;
        as[i]=geheel(a.richting);
        for (int j=0;j<i;++j) if (in(as[i],as[j]).teken()) return false;
        g.dragers.push_back(algebra::cilinder(a.hoek,a.richting,a.straal));
    }
    for (int i=0;i<3;++i) {
        const auto& u=as[i];
        const auto d=in(u,geheel(ops[(i+1)%3].hoek)), n=in(u,u);
        if (vergelijk(d,in(u,geheel(ops[(i+2)%3].hoek)))) return false;
        const auto h=d-in(u,geheel(ops[i].hoek)), l=ops[i].lengte-R;
        if (h.teken()<0 || vergelijk(h*h,n*R*R)<0 || vergelijk(h*h,n*l*l)>0)
            return false;
        midden[i]=algebra::vlak(ops[i].richting,d);
    }
    if (in(kruis(as[0],as[1]),as[2]).teken()<0) {
        std::swap(g.dragers[1],g.dragers[2]);
        std::swap(midden[1],midden[2]);
    }
    return true;
}

void knopen(Geometrie& g, Bogen& bogen, const std::array<algebra::Drager,3>& midden) {
    const auto& d=g.dragers;
    auto hoek=algebra::snij(d[0],d[1],d[2]);
    if (hoek.component || hoek.punten.size()!=8) throw std::logic_error("driesneden verwacht");
    auto octant=[&](const algebra::Punt& p) {
        Id q=0;
        for (int i=0;i<3;++i) {
            int s=teken(midden[i],p);
            if (!s) throw std::logic_error("pool in open octant");
            if (s>0) q|=bit(i);
        }
        return q;
    };
    for (auto& p:hoek.punten) {
        const auto q=octant(p);
        for (auto& rij:bogen) rij[q].knopen.emplace_back(1,Id(g.knopen.size()));
        g.knopen.push_back(std::move(p));
    }
    for (int k=0;k<3;++k) {
        const int i=(k+1)%3, j=(k+2)%3;
        auto& m=g.krommen.emplace_back(d[i],d[j]);
        if (m.type()!=algebra::MillerType::twee_ellipsen)
            throw std::logic_error("twee ellipsen verwacht");
        auto polen=algebra::snij(midden[i],midden[j],d[i]);
        if (polen.component || polen.punten.size()!=2) throw std::logic_error("twee polen verwacht");
        for (auto& p:polen.punten) {
            const auto s=teken(midden[k],p);
            for (Id q=0;q<8;++q)
                if (zin(q,k)==s) bogen[k][q].knopen.emplace_back(0,Id(g.knopen.size()));
            g.knopen.push_back(std::move(p));
        }
        // De Miller-kaart heeft radiale richting U+tV. Op de naden t=-1
        // zijn de kwadraten van de tangenten rationaal, ook bij scheve basis.
        const auto n=geheel(d[i].as), a=geheel(d[j].as), b=geheel(d[k].as);
        V u=n[0].teken() || n[1].teken() ? kort({-n[1],n[0],0}) : V{1,0,0};
        V v=kort(kruis(n,u));
        for (int kaart=0;kaart<4;++kaart) {
            const V w{u[0]-v[0],u[1]-v[1],u[2]-v[2]};
            auto y=in(w,a), z=in(w,b);
            auto laag=y*y*in(b,b), hoog=z*z*in(a,a);
            // tan²=0 is de pool, tan²=1 is de gedeelde driesnede.
            if (laag.teken() && vergelijk(laag,hoog)<0) {
                for (int tak:{-1,1}) {
                    auto p=m.punt(kaart,-1,tak).punt;
                    if (teken(d[k],p)>=0) throw std::logic_error("kaartnaad buiten de derde cilinder");
                    bogen[k][octant(p)].knopen.emplace_back(Q(laag,hoog),Id(g.knopen.size()));
                    g.knopen.push_back(std::move(p));
                }
            }
            std::swap(u,v);
            for (auto& x:v) x=-x;
        }
    }
}

// Op elk van de drie cilinders zijn er vier stukken. De grens per
// kwadrant is -min(|y|,|z|) <= x <= min(|y|,|z|) in lokale coördinaten.
template<class F> void kwadranten(F maak) {
    for (int i=0;i<3;++i) {
        int j=(i+1)%3,k=(i+2)%3;
        for (Id q=0;q<8;++q) {
            if (zin(q,i)*zin(q,j)*zin(q,k)>0) continue;
            maak(i,j,k,q,q^bit(i));
        }
    }
}

void verbindingen(BRep& b, Bogen& bogen) {
    for (int k=0;k<3;++k) for (Id q=0;q<8;++q) {
        auto& boog=bogen[k][q];
        auto& v=boog.knopen;
        std::stable_sort(v.begin(),v.end(),[](auto& a,auto& e){return vergelijk(a.first,e.first)<0;});
        if (v.size()<2 || vergelijk(v.front().first,0) || vergelijk(v.back().first,1))
            throw std::logic_error("onvolledige ellipsboog");
        Kromme m{-1};
        m.definitie=Id(k);
        m.zin=-zin(q,(k+2)%3)*zin(q,k);
        for (std::size_t n=1;n<v.size();++n) {
            auto a=v[n-1].second, e=v[n].second;
            auto h=Id(b.halfribben.size()), r=Id(b.ribben.size());
            b.ribben.push_back({a,e,h,h+1,m});
            b.halfribben.push_back({a,geen,h+1,geen,r});
            b.halfribben.push_back({e,geen,h,geen,r});
            boog.heen.push_back(h);
        }
    }
    auto& schil=b.schillen.emplace_back();
    kwadranten([&](int i,int j,int k,Id q,Id s) {
        Id f=Id(b.vlakken.size()), l=Id(b.lussen.size());
        std::vector<Id> lus;
        auto voeg=[&](const Boog& a,const Boog& e) {
            for (Id h:a.heen) lus.push_back(h);
            for (auto h=e.heen.rbegin();h!=e.heen.rend();++h) lus.push_back(b.halfribben[*h].tegen);
        };
        voeg(bogen[j][q],bogen[k][q]);
        voeg(bogen[k][s],bogen[j][s]);
        for (std::size_t n=0;n<lus.size();++n) {
            auto& h=b.halfribben[lus[n]];
            h.lus=l;
            h.volgende=lus[(n+1)%lus.size()];
        }
        b.lussen.push_back({lus.front(),f});
        Drager d{-1,0};
        d.definitie=Id(i);
        b.vlakken.push_back({d,1,0,{l}});
        schil.vlakken.push_back(f);
    });
}

Net bemonster(const BRep& grens,const Bogen& bogen) {
    const auto& g=*grens.vrij;
    Net net;
    for (const auto& p:g.knopen) {
        auto vak=p.omsluit(64);
        Vec x;
        for (int i=0;i<3;++i) x[i]=((vak[i][0]+vak[i][1])/2).waarde();
        net.monsters.push_back(x);
    }
    std::array<Vec,3> basis;
    Vec centrum{};
    for (int i=0;i<3;++i) {
        const auto u=geheel(g.dragers[i].as);
        const auto d=in(u,geheel(g.dragers[(i+1)%3].p)), n=in(u,u);
        for (int j=0;j<3;++j) {
            basis[i][j]=u[j].benadering()/std::sqrt(n.benadering());
            centrum[j]+=rond_af(u[j]*d,n);
        }
    }
    const double r=double(g.dragers[0].r);
    const int m=int(std::clamp(std::ceil(std::sqrt(r/(1600.*double(g.eenheid)))),6.,48.));
    // Alle bogen krijgen hetzelfde hoekrooster, aangevuld met de kaartnaden.
    // De twee aanliggende vlakken gebruiken dezelfde indices per boog.
    std::vector<Q> rooster;
    for (int j=0;j<=m;++j) rooster.emplace_back(j*j,m*m);
    for (const auto& rij:bogen) for (const auto& boog:rij)
        for (const auto& knoop:boog.knopen) rooster.push_back(knoop.first);
    std::stable_sort(rooster.begin(),rooster.end(),[](const Q& a,const Q& b){return vergelijk(a,b)<0;});
    rooster.erase(std::unique(rooster.begin(),rooster.end(),
                  [](const Q& a,const Q& b){return vergelijk(a,b)==0;}),rooster.end());
    std::array<std::array<std::vector<Id>,8>,3> rijen;
    for (int k=0;k<3;++k) for (Id q=0;q<8;++q) {
        auto& rij=rijen[k][q];
        auto it=bogen[k][q].knopen.begin();
        for (const auto& t:rooster) {
            if (!vergelijk(it->first,t)) {
                rij.push_back(it++->second);
                continue;
            }
            auto p=centrum;
            double c=r/std::sqrt(1+t.waarde()), s=c*std::sqrt(t.waarde());
            for (int i=0;i<3;++i) for (int j=0;j<3;++j)
                p[j]+=zin(q,i)*(i==k ? c : s)*basis[i][j];
            rij.push_back(Id(net.monsters.size()));
            net.monsters.push_back(p);
        }
    }
    auto strook=[&](const std::vector<Id>& a,const std::vector<Id>& e) {
        for (std::size_t j=1;j<a.size();++j) {
            net.driehoeken.push_back({a[j-1],a[j],e[j]});
            if (j>1) net.driehoeken.push_back({a[j-1],e[j],e[j-1]});
        }
    };
    kwadranten([&](int,int j,int k,Id q,Id s) {
        strook(rijen[j][q],rijen[j][s]);
        strook(rijen[k][s],rijen[k][q]);
    });
    return net;
}

} // namespace

std::optional<BRep> driekruising(const std::vector<Bewerking>& ops) {
    if (ops.size()!=3) return std::nullopt;
    BRep b;
    b.vrij=std::make_shared<Geometrie>();
    auto& g=*b.vrij;
    std::array<algebra::Drager,3> midden{};
    if (!kies(ops,g,midden)) return std::nullopt;
    auto bogen=std::make_shared<Bogen>();
    knopen(g,*bogen,midden);
    verbindingen(b,*bogen);
    g.bereken=[r=ops[0].straal,bogen](std::size_t p){
        // Neem het gemeenschappelijke assenpunt als oorsprong. De
        // octantbogen hebben congruente gerichte mantelbijdragen.
        using namespace algebra::inhoud;
        const Reeks nul{p+32,{{}}};
        auto x=wortel(nul.constante(Z(r)*r)/2);
        Grenzen onder{x.c[0].l,x.c[0].h,Z(1).schuif(x.bits)};
        auto boog=boogflux(algebra::cilinder({},{1,0,0},r),algebra::cilinder({},{0,1,0},r),
                           1,1,onder,{r,r,1},0,3,p);
        Grenzen som;
        for (auto& as:*bogen) for (auto& e:as) if (!e.heen.empty()) som=som+boog;
        return som;
    };
    g.net=[bogen](const BRep& grens){return bemonster(grens,*bogen);};
    return b;
}

} // namespace wkern::vrij
