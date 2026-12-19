// Twee cilinders met evenwijdige assen: exacte B-rep, inhoud en net.
#include "parallel.h"
#include "netinstelling.h"
#include "vrij.h"
#include <algorithm>
#include <cmath>
#include <map>
#include "wis.h"

namespace wkern::vrij {
namespace {
using Z=algebra::Geheel;
using Q=algebra::Breuk;
using X=algebra::Reeel;
using P=algebra::Poly;
using V=algebra::inhoud::Drie;
using G=algebra::inhoud::Grenzen;
using Vec=std::array<double,3>;
Z dot(const V& a,const V& b) {return a[0]*b[0]+a[1]*b[1]+a[2]*b[2];}
V vector(const Punt& p) {return {p[0],p[1],p[2]};}

struct Verbinding {
    std::vector<Id> rij;
    Id nieuw() {
        auto i=Id(rij.size());
        rij.push_back(i);
        return i;
    }
    Id zoek(Id i) {
        while (i!=rij[i]) {rij[i]=rij[rij[i]]; i=rij[i];}
        return i;
    }
    void koppel(Id i,Id j) {rij[zoek(i)]=zoek(j);}
};

// x is de fractie van de onderlinge asafstand. y = 0 op de
// lijn door de middelpunten, y = ±1 of ±2 op de twee cirkels.
// z is de projectie op de gemeenschappelijke (niet-genormeerde) as.
using Plaats=std::array<int,3>;
struct Wand {
    std::array<Id,4> v,e;
    std::array<Plaats,4> p;
    Id drager;
    int zin;
};

struct Hoogte { Z a; Maat b=0; }; // a+b sqrt(N)
int teken(const Z& a,const Z& b,const Z& n) {
    if (!b.teken() || a.teken()==b.teken()) return a.teken();
    if (!a.teken()) return b.teken();
    return a.teken()*vergelijk(a*a,b*b*n);
}

// Vul de oude gezamenlijke parameter in als rationale functie van de
// nieuwe wortel. De homogene graad is gelijk voor alle vier coördinaten.
P vervang(const P& p,int graad,const P& t,const P& d) {
    P f=p[graad],macht=1;
    for (int i=graad-1;i>=0;--i) {
        macht=macht*d;
        f=f*t+p[i]*macht;
    }
    return f;
}

struct Rooster {
    V a,n,u,w;
    Z N,W;
    std::array<P,2> q; // y²=q(x)/N
    std::array<Hoogte,2> laag,hoog;
    std::vector<X> x;
    std::vector<Hoogte> z;
    std::vector<Wand> wanden;
    std::vector<Plaats> posities;
    Verbinding knopen,ribben;
    std::map<std::vector<Plaats>,Wand> open;


    Plaats plek(Plaats p) const {
        auto& t=x[p[0]];
        if (p[1]) {
            if (!teken(q[std::abs(p[1])-1],t)) p[1]=0;
            else if (!teken(q[0]-q[1],t)) p[1]=p[1]<0 ? -1 : 1;
        }
        return p;
    }
    int cmp(const Hoogte& l,const Hoogte& h) const {
        return teken(l.a-h.a,Z(l.b)-h.b,N);
    }
    algebra::Punt punt(Plaats p,Geometrie& g,Id id) const {
        const auto& t=x[p[0]];
        const auto& h=z[p[2]];
        const int c=p[1],s=c<0?-1:1;
        // P=a+(z n+x u)/N + s w sqrt(q(x)/(N W)).
        auto r=c ? breid_uit(t,q[std::abs(c)-1]*(N*W)) :
                   algebra::Uitbreiding{t,P::x(),0,1};
        std::array<P,3> xyz;
        for (int j=0;j<3;++j) xyz[j]=((a[j]*N+h.a*n[j])*r.d+u[j]*r.t)*W+s*w[j]*r.w;
        auto d=r.d*(N*W);
        if (!h.b) return {r.y,xyz,d};
        g.kappen.at(Id(2+p[2])).lokaal.emplace(id,algebra::Punt(r.y,xyz,d));
        auto y=breid_uit(r.y,P(N));
        auto graad=std::max({d.graad(),xyz[0].graad(),xyz[1].graad(),xyz[2].graad()});
        d=vervang(d,graad,y.t,y.d);
        for (int j=0;j<3;++j)
            xyz[j]=vervang(xyz[j],graad,y.t,y.d)*N*y.d+n[j]*h.b*y.w*d;
        return {y.y,xyz,d*N*y.d};
    }

    // Alleen gelijke tweedimensionale celgrenzen verbinden materiaal.
    // Een los lijncontact houdt langs elke sector een eigen ribbe.
    void voeg(Wand f) {
        std::vector<Plaats> sleutel;
        for (int j=0;j<4;++j) if (f.e[j]!=geen) sleutel.push_back(posities[f.v[j]]);
        if (sleutel.size()<3) return;
        std::stable_sort(sleutel.begin(),sleutel.end());
        auto [it,nieuw]=open.emplace(sleutel,f);
        if (nieuw) return;
        auto& b=it->second;
        for (int i=0;i<4;++i) if (f.e[i]!=geen) {
            bool gekoppeld=false;
            for (int j=0;j<4;++j) if (b.e[j]!=geen &&
                    posities[f.v[i]]==posities[b.v[(j+1)%4]] &&
                    posities[f.v[(i+1)%4]]==posities[b.v[j]]) {
                knopen.koppel(f.v[i],b.v[(j+1)%4]);
                ribben.koppel(f.e[i],b.e[j]);
                gekoppeld=true;
            }
            if (!gekoppeld) throw std::logic_error("profielcel zonder buur");
        }
        open.erase(it);
    }

    void cel(int i,int j,int l,int h) {
        std::map<Plaats,Id> punten;
        std::map<std::pair<Id,Id>,Id> kanten;
        std::array<Plaats,8> p;
        std::array<Id,8> v;
        for (int k=0;k<8;++k) {
            p[k]={i+(k&1),(k&2)?h:l,j+(k>>2)};
            auto pos=plek(p[k]);
            auto [it,nieuw]=punten.emplace(pos,geen);
            if (nieuw) {
                it->second=knopen.nieuw();
                posities.push_back(pos);
            }
            v[k]=it->second;
        }
        auto wand=[&](std::array<int,4> volgorde,Id d,int zin) {
            Wand f{};
            f.drager=d; f.zin=zin;
            for (int k=0;k<4;++k) {
                int t=volgorde[k];
                f.p[k]=p[t];
                f.v[k]=v[t];
                auto a=v[t],b=v[volgorde[(k+1)%4]];
                f.e[k]=geen;
                if (a==b) continue;
                auto [it,nieuw]=kanten.emplace(std::minmax(a,b),geen);
                if (nieuw) it->second=ribben.nieuw();
                f.e[k]=it->second;
            }
            voeg(f);
        };
        wand({0,4,6,2},geen,0);
        wand({1,3,7,5},geen,0);
        wand({0,1,5,4},Id(std::abs(l)-1),l<0?1:-1);
        wand({6,7,3,2},Id(std::abs(h)-1),h>0?1:-1);
        wand({2,3,1,0},Id(2+j),-1);
        wand({4,5,7,6},Id(3+j),1);
    }

    void verdeel(Soort bewerking) {
        for (const auto& p:{q[0],q[1],q[0]-q[1]})
            if (p.graad()>0) for (auto& t:isoleer(p)) x.push_back(std::move(t));
        std::stable_sort(x.begin(),x.end(),[](auto& a,auto& b){return volgorde(a,b)<0;});
        x.erase(std::unique(x.begin(),x.end(),[](auto& a,auto& b){return !volgorde(a,b);}),x.end());
        // Splits een volle halve cirkel zonder tussenknopen. Vermijd
        // overbodige sneden vlak naast de gemeenschappelijke raakrichting.
        for (int i=0;i<2;++i)
            for (int j=1;j<int(x.size());++j)
                if (!teken(q[i],x[j-1]) && !teken(q[i],x[j])) {
                    x.emplace(x.begin()+j,i);
                    break;
                }
        z={laag[0],laag[1],hoog[0],hoog[1]};
        std::stable_sort(z.begin(),z.end(),[&](auto& l,auto& h){return cmp(l,h)<0;});
        z.erase(std::unique(z.begin(),z.end(),[&](auto& l,auto& h){return !cmp(l,h);}),z.end());
        for (int i=0;i+1<int(x.size());++i) {
            auto& a0=x[i]; auto& a1=x[i+1];
            while (vergelijk(a0.hoog(),a1.laag())>=0) {a0.verfijn();a1.verfijn();}
            X t((a0.hoog()+a1.laag())/2);
            std::vector<int> rij{0};
            for (int k=0;k<2;++k) if (teken(q[k],t)>0) rij.push_back(k+1);
            if (rij.size()==3) {
                int k=teken(q[0]-q[1],t);
                if (k>0) std::swap(rij[1],rij[2]);
                if (!k) rij.pop_back();
            }
            for (int j=0;j+1<int(z.size());++j) {
                for (int k=1;k<int(rij.size());++k) {
                    auto binnen=[&](int c) {
                        return cmp(z[j],laag[c])>=0 && cmp(z[j+1],hoog[c])<=0 &&
                               teken(q[c]-q[rij[k]-1],t)>=0;
                    };
                    bool l=binnen(0),r=binnen(1);
                    bool vol=bewerking==Soort::min ? l && !r : bewerking==Soort::plus ? l || r : l && r;
                    if (vol) {
                        cel(i,j,rij[k-1],rij[k]);
                        cel(i,j,-rij[k],-rij[k-1]);
                    }
                }
            }
        }
        for (auto& [sleutel,f]:open) {
            if (f.drager==geen) throw std::logic_error("open profielcel");
            for (auto& k:f.v) k=knopen.zoek(k);
            for (auto& k:f.e) if (k!=geen) k=ribben.zoek(k);
            wanden.push_back(f);
        }
        open.clear();
    }
    void grens(BRep& b) const {
        auto& g=*b.vrij;
        auto& h=b.halfribben;
        std::map<Id,Id> punten,kanten;
        std::map<std::pair<Id,Id>,Id> sneden;
        for (auto& f:wanden) {
            Id l=Id(b.lussen.size()),start=Id(h.size());
            b.lussen.push_back({start,Id(b.vlakken.size())});
            Drager d{-1,0}; d.definitie=f.drager;
            b.vlakken.push_back({d,f.zin,geen,{l}});
            for (int i=0;i<4;++i) {
                if (f.e[i]==geen) continue;
                auto [it,nieuw]=punten.emplace(f.v[i],Id(g.knopen.size()));
                if (nieuw) g.knopen.push_back(punt(posities[f.v[i]],g,it->second));
                Id j=Id(h.size());
                auto [kant,eerst]=kanten.emplace(f.e[i],j);
                h.push_back({it->second,j+1,geen,l,geen});
                if (eerst) continue;
                Id tegen=kant->second;
                h[j].tegen=tegen;
                h[tegen].tegen=j;
                h[j].ribbe=h[tegen].ribbe=Id(b.ribben.size());
                Id buur=b.vlakken[b.lussen[h[tegen].lus].vlak].drager.definitie;
                Kromme k{-1};
                if (buur!=f.drager) {
                    auto [s,vers]=sneden.emplace(std::minmax(buur,f.drager),Id(g.krommen.size()));
                    if (vers) g.krommen.emplace_back(g.dragers[buur],g.dragers[f.drager]);
                    k.definitie=s->second;
                }
                b.ribben.push_back({h[tegen].begin,it->second,tegen,j,k});
            }
            h.back().volgende=start;
        }
        for (Id i=0;i<b.vlakken.size();++i) if (b.vlakken[i].schil==geen) {
            Id id=Id(b.schillen.size());
            auto& schil=b.schillen.emplace_back();
            Id boven=geen;
            std::vector<Id> todo{i};
            while (!todo.empty()) {
                auto k=todo.back(); todo.pop_back();
                auto& f=b.vlakken[k];
                if (f.schil!=geen) continue;
                f.schil=id;
                schil.vlakken.push_back(k);
                if (f.drager.definitie>=2 &&
                    (boven==geen || f.drager.definitie>b.vlakken[boven].drager.definitie)) boven=k;
                auto begin=b.lussen[f.lussen.front()].begin,j=begin;
                do {
                    if (h[j].tegen==geen) throw std::logic_error("open parallelle ribbe");
                    todo.push_back(b.lussen[h[h[j].tegen].lus].vlak);
                    j=h[j].volgende;
                } while (j!=begin);
            }
            if (boven==geen) throw std::logic_error("schil zonder kap");
            schil.holte=b.vlakken[boven].zin<0;
        }
    }

    // Rij langs x; voor een eindstation delen de aanliggende stroken
    // de hele kolom. Een raaklijn krijgt één kolom per materiaalsector.
    Net net(const Geometrie& g) const {
        Net uit;
        double L=std::sqrt(N.benadering()),D=std::sqrt(W.benadering())/L;
        double straal=double(std::max(g.dragers[0].r,g.dragers[1].r))/double(g.eenheid);
        int standaard=int(std::clamp(std::ceil(3.2*std::sqrt(straal/1600)),detail::netminimum(6.,24.),192.));
        std::map<Id,Id> punten;
        std::map<std::pair<Id,int>,Id> boog;
        std::vector<double> afstanden;
        for (auto& t:x) { t.verfijn(98); afstanden.push_back(t.laag().waarde()*D); }
        auto voeg=[&](Vec p) {
            auto k=Id(uit.monsters.size());
            uit.monsters.push_back(p);
            return k;
        };
        Vec basis,ex,ey,ez;
        for (int i=0;i<3;++i) {
            basis[i]=a[i].benadering();
            ex[i]=u[i].benadering()/(N.benadering()*D);
            ey[i]=w[i].benadering()/std::sqrt(W.benadering());
            ez[i]=n[i].benadering()/L;
        }
        auto positie=[&](int c,int j,double t) {
            double hoogte=z[j].a.benadering()/L+double(z[j].b);
            double y=0;
            if (c) {
                auto r=double(g.dragers[std::abs(c)-1].r);
                double l=t-(q[1][1].teken() ? D*(std::abs(c)-1) : 0.);
                y=(c<0?-1.:1.)*std::sqrt(std::max(0.,(r-l)*(r+l)));
            }
            Vec p;
            for (int k=0;k<3;++k) p[k]=basis[k]+t*ex[k]+y*ey[k]+hoogte*ez[k];
            return p;
        };
        for (const auto& f:wanden) {
            Id vorig[3]{};
            // Bij een zeer smalle strook geeft de cosinusverdeling anders
            // meerdere tussenkolommen die in binary32 op de eindkolom vallen.
            const auto i=f.p[0][0];
            const int m=detail::fijn_net && afstanden[i+1]-afstanden[i] <
                1e-5*double(std::min(g.dragers[0].r,g.dragers[1].r)) ? 2 : standaard;
            for (int j=0;j<=m;++j) {
                Id nu[3]{};
                double s=(1-wis::cos(pi_d*j/m))/2;
                double t=(1-s)*afstanden[i]+s*afstanden[i+1];
                for (int r:{0,2}) {
                    if (!j || j==m) {
                        auto v=f.v[!r ? (j?1:0) : (j?2:3)];
                        auto [it,nieuw]=punten.emplace(v,Id(uit.monsters.size()));
                        auto& p=posities[v];
                        if (nieuw) voeg(positie(p[1],p[2],afstanden[p[0]]));
                        nu[r]=it->second;
                    } else {
                        auto [it,nieuw]=boog.emplace(std::make_pair(f.e[r],j),Id(uit.monsters.size()));
                        auto& p=f.p[r];
                        if (nieuw) voeg(positie(p[1],p[2],t));
                        nu[r]=it->second;
                    }
                }
                if (nu[0]==nu[2]) nu[1]=nu[0];
                else {
                    Vec pa=uit.monsters[nu[0]],pb=uit.monsters[nu[2]],p;
                    for (int k=0;k<3;++k) p[k]=(pa[k]+pb[k])/2;
                    if (j && j!=m) nu[1]=voeg(p);
                    else {
                        auto [it,nieuw]=boog.emplace(std::make_pair(f.e[j?1:3],0),Id(uit.monsters.size()));
                        if (nieuw) voeg(p);
                        nu[1]=it->second;
                    }
                }
                for (int k=0;j && k<2;++k) {
                    if (nu[k]!=nu[k+1]) uit.driehoeken.push_back({vorig[k],nu[k],nu[k+1]});
                    if (vorig[k]!=vorig[k+1]) uit.driehoeken.push_back({vorig[k],nu[k+1],vorig[k+1]});
                }
                for (int k=0;k<3;++k) vorig[k]=nu[k];
            }
        }
        return uit;
    }
};
} // namespace

std::optional<BRep> parallel(const std::vector<Bewerking>& ops) {
    if (ops.size()!=2 || ops[0].vorm!=Vorm::cyl || ops[1].vorm!=Vorm::cyl) return std::nullopt;
    auto& a=ops[0]; auto& b=ops[1];
    if (b.soort!=Soort::min && b.soort!=Soort::plus && b.soort!=Soort::snij) return std::nullopt;
    auto o=std::make_shared<Rooster>();
    auto& r=*o;
    r.n=vector(a.richting);
    V m=vector(b.richting);
    r.N=dot(r.n,r.n);
    auto c=dot(m,r.n);
    if (!c.teken() || vergelijk(c*c,r.N*dot(m,m))) return std::nullopt;
    auto L=r.N.wortel_vloer();
    const bool irrationaal=vergelijk(L*L,r.N)!=0;
    r.a=vector(a.hoek);
    auto v=vector(b.hoek);
    for (int i=0;i<3;++i) v[i]-=r.a[i];
    auto H=dot(v,r.n);
    // Bij samenvallende assen bepaalt een willekeurige niet-evenwijdige
    // vector de richting waarin het dwarsvlak in stroken wordt opgedeeld.
    bool coaxiaal=vergelijk(dot(v,v)*r.N,H*H)==0;
    if (coaxiaal) v=r.n[0].teken() ? V{0,1,0} : V{1,0,0};
    auto vn=dot(v,r.n);
    for (int i=0;i<3;++i) {
        int j=(i+1)%3,k=(i+2)%3;
        r.w[i]=r.n[j]*v[k]-r.n[k]*v[j];
        r.u[i]=r.N*v[i]-vn*r.n[i];
    }
    r.W=dot(r.w,r.w);
    auto kap=[&](Z begin,Maat h) {
        return irrationaal ? Hoogte{begin,h} : Hoogte{begin+L*h};
    };
    r.laag={Hoogte{0},Hoogte{H}};
    r.hoog={kap(0,a.lengte),kap(H,c.teken()*b.lengte)};
    if (c.teken()<0) std::swap(r.laag[1],r.hoog[1]);
    for (int i=0;i<2;++i) {
        P t=P::x()-(coaxiaal ? 0 : i);
        r.q[i]=r.N*ops[i].straal*ops[i].straal-r.W*t*t;
    }
    r.verdeel(b.soort);
    BRep uit;
    uit.vrij=std::make_shared<Geometrie>();
    auto& g=*uit.vrij;
    for (auto& p:ops) g.dragers.push_back(algebra::cilinder(p.hoek,p.richting,p.straal));
    for (auto& h:r.z) {
        if (h.b) g.kappen.emplace(Id(g.dragers.size()),Eindkap{a.richting,h.b,{}});
        g.dragers.push_back(algebra::vlak(a.richting,h.a+dot(r.n,r.a)));
    }
    r.grens(uit);
    g.bereken=[o,stralen=std::array<Maat,2>{a.straal,b.straal}](std::size_t bits) {
        // Gebruik het veld langs de gemeenschappelijke as met lengte z.
        // Alleen de gerichte sluitvlakken leveren flux. Hun oppervlakte
        // is de lusintegraal van -y dx. De verticale naden vallen weg.
        using namespace algebra::inhoud;
        const Reeks nul{bits+32,{{}}};
        const auto norm=wortel(nul.constante(o->N));
        const auto breedte=wortel(nul.constante(o->W)/o->N);
        std::vector<std::array<std::optional<Reeks>,2>> gereed(o->x.size());
        auto waarde=[&](int boog,int j) {
            if (!boog) return nul;
            const int k=std::abs(boog)-1;
            auto& w=gereed[j][k];
            if (!w) {
                const auto& t=o->x[j];
                const Z straal=stralen[k];
                auto u=nul.constante(grenzen(t,nul.bits));
                if (k && o->q[1][1].teken()) u=u-1;
                u=u*breedte;
                auto kw=straal*straal-u*u;
                if (kw.c[0].l.teken()<0) {
                    // Het eindpunt ligt per constructie op de halve
                    // cirkel. Bij een asextreem is de hoogte exact nul.
                    kw.c[0].l=0;
                    if (!teken(o->q[k],t)) kw.c[0].h=0;
                }
                const auto v=wortel(kw);
                // Tweemaal de primitieve van de positieve halve cirkel.
                w=u*v+atan(u/(straal+v))*(2*straal*straal);
            }
            return boog>0 ? *w:-*w;
        };
        auto som=nul;
        for (const auto& f:o->wanden) if (f.drager>=2) {
            const auto& h=o->z[f.p[0][2]];
            const auto z=nul.constante(h.a)/norm+h.b;
            auto rand=[&](int c) { return waarde(c,f.p[2][0])-waarde(c,f.p[0][0]); };
            // De twee lussen lopen al in tegengestelde zin.
            som=som+(rand(f.p[2][1])-rand(f.p[0][1]))*z;
        }
        return G{som.c[0].l,som.c[0].h,Z(2).schuif(nul.bits)};
    };
    g.net=[o](const BRep& grens){return o->net(*grens.vrij);};
    return uit;
}

} // namespace wkern::vrij
