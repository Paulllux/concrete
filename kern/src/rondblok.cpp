// Blok vergroeid met een bol (afgeronde doos), eventueel met cilindrische uitsparingen in de kappen.
#include "rondblok.h"
#include "meridiaan.h"
#include "netinstelling.h"
#include "vrij.h"
#include <algorithm>
#include <cmath>
#include <limits>
#include <set>
#include <tuple>
#include "wis.h"

namespace wkern::vrij {
namespace {
namespace i = algebra::inhoud;
using D = algebra::Drager;
using S = algebra::Soort;

Punt as(int k, int teken = 1) {
    Punt n{};
    n[k] = teken;
    return n;
}

// Elke knoop is c + r*n met c een hoek van het binnenblok en n een
// getekende eenheidsvector. Ook de cirkelbogen hebben dus gehele eindpunten.
struct Knoop {
    Punt c, n;
};

// De vlakke rechthoek en de trechter delen de volledige buitenste ring.
// Iedere hoek ziet de hele kwartcirkel in zijn kwadrant doordat zijn
// beide coördinaatafstanden groter zijn dan de straal van het gat.
void kapnet(Net& net,const D& torus,int zin,const std::array<Id,4>& hoek) {
    const auto& c=torus.p;
    const auto r=double(torus.r);
    const int n=int(detail::netminimum(8,24)),aantal=4*n;
    const double stap=pi_d/(2*n);
    auto vlak=[&](Id a,Id b,Id d) {
        if (zin<0) std::swap(b,d);
        net.driehoeken.push_back({a,b,d});
    };
    auto ring=[&](int j) {
        auto start=Id(net.monsters.size());
        double rho=r*(1-wis::sin(j*stap)),z=double(c[2])+zin*r*wis::cos(j*stap);
        for (int k=0;k<aantal;++k)
            net.monsters.push_back({double(c[0])+rho*wis::cos(k*stap),double(c[1])+rho*wis::sin(k*stap),z});
        return start;
    };
    auto buiten=ring(0);
    for (int j=0;j<4;++j) {
        vlak(hoek[(j+3)%4],hoek[j],buiten+j*n);
        for (int k=j*n;k<(j+1)*n;++k)
            vlak(hoek[j],buiten+(k+1)%aantal,buiten+k);
    }
    for (int j=1;j<=n;++j) {
        Id binnen;
        if (j==n) {
            binnen=Id(net.monsters.size());
            net.monsters.push_back({double(c[0]),double(c[1]),double(c[2])});
        } else binnen=ring(j);
        for (int k=0;k<aantal;++k) {
            int t=(k+1)%aantal;
            vlak(buiten+k,buiten+t,j==n ? binnen:binnen+t);
            if (j<n) vlak(buiten+k,binnen+t,binnen+k);
        }
        buiten=binnen;
    }
}

Net bemonster(const BRep& b, const std::vector<Knoop>& punten, Maat r) {
    Net net;
    constexpr int N = 8; // onderverdeling per kwartcirkel, alleen voor het net
    auto monster = [&](const Punt& c, const Punt& n) {
        const auto id = Id(net.monsters.size());
        const double s = double(r) / std::sqrt(double(n[0]*n[0]+n[1]*n[1]+n[2]*n[2]));
        auto& p = net.monsters.emplace_back();
        for (int k = 0; k < 3; ++k) p[k] = double(c[k])+s*double(n[k]);
        return id;
    };
    for (const auto& p : punten) monster(p.c, p.n);
    std::vector<std::array<Id,N+1>> boog;
    for (const auto& e : b.ribben) {
        auto& rij = boog.emplace_back();
        if (e.a>=punten.size()) continue; // de trechter wordt ineens bemonsterd
        const auto& a = punten[e.a];
        const auto& z = punten[e.b];
        rij[0] = e.a;
        rij[N] = e.b;
        if (a.c != z.c) continue;
        for (int j = 1; j < N; ++j) {
            Punt n;
            for (int k = 0; k < 3; ++k) n[k] = (N-j)*a.n[k]+j*z.n[k];
            rij[j] = monster(a.c, n);
        }
    }
    for (const auto& v : b.vlakken) {
        const auto soort = b.vrij->dragers[v.drager.definitie].soort;
        if (soort==S::torus) continue;
        Id h = b.lussen[v.lussen.front()].begin;
        std::array<Id,4> zijde{};
        for (int j = 0; j < (soort == S::bol ? 3 : 4); ++j) {
            zijde[j] = h;
            h = b.halfribben[h].volgende;
        }
        auto rand = [&](int k, int j) {
            Id e = b.halfribben[zijde[k]].ribbe;
            return boog[e][b.ribben[e].heen == zijde[k] ? j : N-j];
        };
        if (v.lussen.size()==2) {
            auto t=b.halfribben[b.lussen[v.lussen[1]].begin].tegen;
            auto f=b.lussen[b.halfribben[t].lus].vlak;
            const auto& torus=b.vrij->dragers[b.vlakken[f].drager.definitie];
            std::array<Id,4> hoek{};
            for (auto k:zijde) {
                Id i=b.halfribben[k].begin;
                auto& p=punten[i].c;
                hoek[p[0]>torus.p[0] ? (p[1]>torus.p[1]?0:3) : (p[1]>torus.p[1]?1:2)]=i;
            }
            kapnet(net,torus,int(punten[hoek[0]].n[2]),hoek);
        } else if (soort != S::bol) {
            // Op de cilindervlakken zijn zijde 0 en 2 de beide bogen.
            int stap = soort == S::vlak ? N : 1;
            for (int j = 0; j < N; j += stap) {
                Id a = rand(0,j), p = rand(0,j+stap), q = rand(2,N-j-stap), d = rand(2,N-j);
                net.driehoeken.push_back({a,p,q});
                net.driehoeken.push_back({a,q,d});
            }
        } else {
            // Barycentrisch rooster in het octant. De drie randen gebruiken
            // dezelfde monsters als hun buren, ook bij een ingeklapt binnenblok.
            Id rooster[N+1][N+1];
            const auto& a = punten[rand(0,0)];
            const auto& p = punten[rand(1,0)];
            const auto& q = punten[rand(2,0)];
            for (int x = 0; x <= N; ++x) for (int y = 0; y <= N-x; ++y) {
                auto& id = rooster[x][y];
                if (!y) id = rand(0,x);
                else if (x+y == N) id = rand(1,y);
                else if (!x) id = rand(2,N-y);
                else {
                    Punt n;
                    for (int k = 0; k < 3; ++k)
                        n[k] = (N-x-y)*a.n[k]+x*p.n[k]+y*q.n[k];
                    id = monster(a.c, n);
                }
            }
            for (int x = 0; x < N; ++x) for (int y = 0; y < N-x; ++y) {
                Id p0 = rooster[x][y], p1 = rooster[x+1][y], p2 = rooster[x][y+1];
                net.driehoeken.push_back({p0,p1,p2});
                if (x+y+1 < N) net.driehoeken.push_back({p1,rooster[x+1][y+1],p2});
            }
        }
    }
    return net;
}

class Blok {
    const Maat r;
    BRep b;
    std::vector<Knoop> punten;
    std::map<Punt,Id> knopen;
    std::map<std::pair<Id,Id>,Id> ribben;
    std::map<std::pair<Punt,Punt>,Id> mantels;

    Id knoop(Punt c, int k, int teken) {
        Punt p = c;
        p[k] += teken*r;
        auto [it, nieuw] = knopen.emplace(p, Id(punten.size()));
        if (nieuw) {
            b.vrij->knopen.emplace_back(p);
            punten.push_back({c,as(k,teken)});
        }
        return it->second;
    }

    D naad(const Knoop& a, const Knoop& z) const {
        // Als een maat van het binnenblok nul is, delen twee aangrenzende
        // octanten of kwartcilinders een drager. Gebruik dan het vlak door de naad.
        if (a.c == z.c) {
            for (int k = 0; k < 3; ++k)
                if (!a.n[k] && !z.n[k]) return algebra::vlak(as(k), a.c[k]);
        }
        return algebra::vlak(a.n, Geheel(a.n[0])*a.c[0]+Geheel(a.n[1])*a.c[1]+
                                  Geheel(a.n[2])*a.c[2]+r);
    }

    void vlak(const D& d, std::vector<Id> lus, int zin) {
        auto& g = *b.vrij;
        Id f = Id(b.vlakken.size()), l = Id(b.lussen.size()), start = Id(b.halfribben.size());
        Drager drager{-1,0};
        Id nr = Id(g.dragers.size());
        if (d.soort != S::vlak) nr = mantels.emplace(std::make_pair(d.p,d.as),nr).first->second;
        if (nr == g.dragers.size()) g.dragers.push_back(d);
        drager.definitie = nr;
        b.vlakken.push_back({drager,1,0,{l}});
        b.schillen[0].vlakken.push_back(f);
        b.lussen.push_back({start,f});
        if (zin < 0) std::reverse(lus.begin(), lus.end());
        const auto n = Id(lus.size());
        for (Id j = 0; j < n; ++j) {
            Id a = lus[j], z = lus[(j+1)%n], h = start+j;
            auto [it, nieuw] = ribben.emplace(std::minmax(a,z), Id(b.ribben.size()));
            Id e = it->second, tegen = geen;
            if (nieuw) b.ribben.push_back({a,z,h,geen,{-1}});
            else {
                auto& rand = b.ribben[e];
                if (rand.terug != geen || rand.a != z || rand.b != a)
                    throw std::logic_error("onjuist gerichte rondblokribbe");
                rand.terug = h;
                tegen = rand.heen;
                b.halfribben[tegen].tegen = h;
                const Id buur = b.lussen[b.halfribben[tegen].lus].vlak;
                const Id id = b.vlakken[buur].drager.definitie;
                rand.kromme.definitie = Id(g.krommen.size());
                g.krommen.emplace_back(d,id == nr ? naad(punten[a],punten[z]) : g.dragers[id]);
            }
            b.halfribben.push_back({a,start+(j+1)%n,tegen,l,e});
        }
    }

public:
    explicit Blok(Maat straal) : r(straal) {
        b.vrij = std::make_shared<Geometrie>();
        b.schillen.emplace_back();
    }

    BRep maak(Punt c, Punt lengte) {
        for (int k = 0; k < 3; ++k) {
            if (lengte[k] <= 0 || r <= 0 || r > lengte[k]/2)
                throw std::invalid_argument("ongeldige straal voor blokafronding");
            if (c[k] > (std::numeric_limits<Maat>::max)()-lengte[k])
                throw NietOndersteund("eindpunt rondblok buiten 64 bits");
            c[k] += r;
            lengte[k] -= 2*r;
        }
        for (int mask = 0; mask < 8; ++mask) {
            Punt p = c;
            int s[3];
            for (int k = 0; k < 3; ++k) {
                s[k] = mask & (1<<k) ? 1 : -1;
                if (s[k] > 0) p[k] += lengte[k];
            }
            vlak(algebra::bol(p,r), {knoop(p,0,s[0]),knoop(p,1,s[1]),knoop(p,2,s[2])},
                 s[0]*s[1]*s[2]);
            for (int k = 0; k < 3; ++k) {
                int u = (k+1)%3, v = (k+2)%3;
                if (s[k] < 0 && lengte[k]) {
                    Punt q = p;
                    q[k] += lengte[k];
                    vlak(algebra::cilinder(p,as(k),r),
                         {knoop(p,u,s[u]),knoop(p,v,s[v]),knoop(q,v,s[v]),knoop(q,u,s[u])},
                         s[u]*s[v]);
                }
                if (s[u] < 0 && s[v] < 0 && lengte[u] && lengte[v]) {
                    Punt a = p, q = p;
                    a[u] += lengte[u];
                    q[v] += lengte[v];
                    Punt t = a;
                    t[v] += lengte[v];
                    int z = s[k];
                    vlak(algebra::vlak(as(k,z),Geheel(p[k])*z+r),
                         {knoop(p,k,z),knoop(a,k,z),knoop(t,k,z),knoop(q,k,z)},z);
                }
            }
        }
        // Binnenblok, zes vlakke lagen, vier kwartcilinders per as en acht boloctanten.
        Geheel x = lengte[0], y = lengte[1], z = lengte[2], straal = r;
        Geheel recht = x*y*z + 2*straal*(x*y+y*z+z*x);
        b.vrij->bereken = [=](std::size_t bits) {
            return i::Grenzen{recht,recht} + i::cilinder(straal,x+y+z,bits) + i::bol(straal,bits);
        };
        b.vrij->net = [p = std::move(punten), straal = r](const BRep& grens) {
            return bemonster(grens,p,straal);
        };
        return std::move(b);
    }
};

// De trechter eindigt op de as. De andere grens is de volledige
// raakcirkel van de vlakke kap met de binnenzijde van de hoorntorus.
void trechter(BRep& b,Punt p,Maat r,int zin) {
    auto& g=*b.vrij;
    Id kap=geen;
    for (Id j=0;j<b.vlakken.size();++j) {
        auto& d=g.dragers[b.vlakken[j].drager.definitie];
        if (d.soort==S::vlak && d.as==as(2,zin)) kap=j;
    }
    if (kap==geen) throw std::logic_error("ontbrekende kap van ronde plaat");
    Id f=Id(b.vlakken.size()),l=Id(b.lussen.size()),h=Id(b.halfribben.size());
    Id d=Id(g.dragers.size()),a=Id(g.knopen.size());
    g.dragers.push_back(algebra::torus(p,as(2),r,r));
    b.schillen.front().vlakken.push_back(f);
    b.vlakken.push_back({{-1,0,{},{},d},1,0,{l}});
    b.vlakken[kap].lussen.push_back(l+1);
    b.lussen.push_back({h,f});
    b.lussen.push_back({h+1,kap});
    p[2]+=zin*r;
    const auto cilinder=algebra::cilinder(p,as(2),r);
    for (Id j=0;j<4;++j) {
        auto q=p;
        q[j%2]+=(j<2?r:-r)*(j%2?zin:1);
        g.knopen.emplace_back(q);
        Id e=Id(b.ribben.size()),i=h+2*j,k=Id(g.krommen.size());
        g.krommen.emplace_back(cilinder,g.dragers[b.vlakken[kap].drager.definitie]);
        b.ribben.push_back({a+j,a+(j+1)%4,i,i+1,{-1,{},0,{},k}});
        b.halfribben.push_back({a+j,h+2*((j+1)%4),i+1,l,e});
        b.halfribben.push_back({a+(j+1)%4,h+1+2*((j+3)%4),i,l+1,e});
    }
    poolnaad(b,f,algebra::Punt(g.dragers[d].p));
}
}

// Erken de som van een blok en een bol via de drie uitgezette blokken,
// twaalf ribcilinders en acht hoekbollen, ongeacht hun invoervolgorde.
// Eén of beide vlakke kappen kunnen een cilindrische uitsparing met
// een ingeschreven hoorntorus krijgen.
std::optional<BRep> rondplaat(const std::vector<Bewerking>& ops) {
    constexpr std::size_t delen=3+12+8;
    if ((ops.size()!=delen+2 && ops.size()!=delen+4) || ops.front().soort!=Soort::basis) return {};
    const Maat r=ops.back().straal;
    constexpr auto limiet=(std::numeric_limits<Maat>::max)()/8;
    if (r<=0 || r>limiet) return {};
    Punt laag{limiet,limiet,limiet},hoog{-limiet,-limiet,-limiet};
    using Stuk=std::tuple<Vorm,Punt,Punt>;
    std::set<Stuk> stukken;
    for (std::size_t j=0;j<delen;++j) {
        const auto& b=ops[j];
        if (j && b.soort!=Soort::plus) return {};
        Punt maat{};
        if (b.vorm==Vorm::box) maat=b.maten;
        else if (b.straal!=r) return {};
        else if (b.vorm==Vorm::bol) {
            for (int k=0;k<3;++k) {
                if (b.hoek[k]<-limiet || b.hoek[k]>limiet) return {};
                laag[k]=std::min(laag[k],b.hoek[k]);
                hoog[k]=std::max(hoog[k],b.hoek[k]);
            }
        } else if (b.vorm==Vorm::cyl) {
            if (b.as<0 || b.as>2 || b.richting!=as(b.as)) return {};
            maat[b.as]=b.lengte;
        } else return {};
        if (!stukken.emplace(b.vorm,b.hoek,maat).second) return {};
    }
    Punt maat{},buiten{},lengte{};
    for (int k=0;k<3;++k) {
        if (laag[k]>=hoog[k]) return {};
        maat[k]=hoog[k]-laag[k];
        buiten[k]=laag[k]-r;
        lengte[k]=maat[k]+2*r;
    }
    for (int k=0;k<3;++k) {
        auto p=laag,m=maat;
        p[k]-=r;
        m[k]+=2*r;
        if (!stukken.count({Vorm::box,p,m})) return {};
    }
    for (int j=0;j<8;++j) {
        auto p=laag;
        for (int k=0;k<3;++k) if (j&(1<<k)) p[k]=hoog[k];
        if (!stukken.count({Vorm::bol,p,Punt{}})) return {};
        for (int k=0;k<3;++k) if (!(j&(1<<k))) {
            Punt m{};
            m[k]=maat[k];
            if (!stukken.count({Vorm::cyl,p,m})) return {};
        }
    }
    // De volledige torussen passen in het uitgezette blok. De ene
    // torus mag het gat op de tegenoverliggende kap niet opvullen.
    if (maat[2]<r) return {};
    std::map<int,Punt> gaten;
    auto aantal=(ops.size()-delen)/2;
    for (std::size_t j=delen+aantal;j<ops.size();++j) {
        auto& t=ops[j];
        if (t.soort!=Soort::plus || t.vorm!=Vorm::torus || t.straal!=r || t.eindstraal!=r ||
            vergelijk(Geheel(t.hoeken[1])-t.hoeken[0],360000)) return {};
        auto p=t.hoek;
        for (int k:{0,1}) if (p[k]<laag[k]+2*r || p[k]>hoog[k]-2*r) return {};
        const int zin=p[2]==hoog[2]?1:-1;
        if ((zin<0 && p[2]!=laag[2]) || !gaten.emplace(zin,p).second) return {};
        auto past=[&](const Bewerking& b) {
            if (b.soort!=Soort::min || b.vorm!=Vorm::cyl || b.richting!=as(2) ||
                b.straal!=r || b.lengte<r || b.hoek[0]!=p[0] || b.hoek[1]!=p[1]) return false;
            return zin>0 ? b.hoek[2]==p[2] : !vergelijk(Geheel(b.hoek[2])+b.lengte,p[2]);
        };
        if (std::none_of(ops.begin()+delen,ops.begin()+delen+aantal,past)) return {};
    }
    auto b=Blok(r).maak(buiten,lengte);
    for (auto& [zin,p]:gaten) trechter(b,p,r,zin);
    // Integreer per uitsparing pi (r - sqrt(r²-z²))² voor z van 0 tot r.
    b.vrij->bereken=[maak=b.vrij->bereken,r,n=int(aantal)](std::size_t bits) {
        auto gat=i::cilinder(r,r,bits)*5/3-i::torus(r,r,bits)/4;
        return maak(bits)-gat*n;
    };
    return b;
}

std::optional<BRep> rondblok(const std::vector<Bewerking>& ops) {
    if (ops.size() != 2 || ops[0].soort != Soort::basis || ops[0].vorm != Vorm::box ||
        ops[0].straal || !ops[0].profiel.empty() || ops[1].soort != Soort::afrond_alles)
        return std::nullopt;
    return Blok(ops[1].straal).maak(ops[0].hoek,ops[0].maten);
}
}
