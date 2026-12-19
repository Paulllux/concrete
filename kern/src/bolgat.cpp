// Boolean van een doos en een bol (plus, min of snij): exacte B-rep, inhoud en net.
#include "bolgat.h"
#include "netinstelling.h"
#include "vrij.h"

#include <algorithm>
#include <cmath>
#include <map>
#include "wis.h"

namespace wkern::vrij {
namespace {

namespace i = algebra::inhoud;
using Z = algebra::Geheel;
using V = i::Drie;
using X = algebra::Reeel;
using Vec = std::array<double,3>;
using Vier = std::array<Id,4>;
Z kw(const Z& x) { return x*x; }
Z klein(const Z& x,const Z& y) { return vergelijk(x,y)<0 ? x:y; }
Z groot(const Z& x,const Z& y) { return vergelijk(x,y)>0 ? x:y; }
Punt normaal(int k) { Punt u{}; u[k]=1; return u; }
Id bit(int k) { return Id(1)<<k; }

struct Cirkelrand {
    Z z; // gemeten vanaf het bolmiddelpunt
    int schijf=0; // uitwendige normaal van de eventuele eindschijf
};
struct Zone { Z laag,hoog; int zin; Id onder,boven; };
struct Vormdelen {
    Punt centrum;
    Z r;
    int as=2, blok=0;
    V lo,hi;
    std::array<Id,6> gaten{geen,geen,geen,geen,geen,geen};
    std::vector<Cirkelrand> ringen;
    std::vector<Zone> zones;

    i::Grenzen inhoud(std::size_t bits) const {
        Z v=(hi[0]-lo[0])*(hi[1]-lo[1])*(hi[2]-lo[2])*blok;
        i::Grenzen som{v,v};
        for (const auto& z:zones) som=som+i::bolzone(r,z.laag,z.hoog,bits)*z.zin;
        return som;
    }

    // Omlaag en omhoog langs k. Alleen de grootst mogelijke schijf in
    // deze strook moet strikt tussen de vier zijwanden passen.
    bool past(int k) const {
        Z a=lo[k]-centrum[k], b=hi[k]-centrum[k];
        Z d=groot(0,groot(a,-b)), w=kw(r)-kw(d);
        if (w.teken()<=0) return false;
        for (int j=0;j<3;++j) if (j!=k) {
            Z l=centrum[j]-lo[j], h=hi[j]-centrum[j];
            if (l.teken()<=0 || h.teken()<=0 ||
                vergelijk(kw(l),w)<=0 || vergelijk(kw(h),w)<=0) return false;
        }
        return true;
    }
};

struct Bouwer {
    BRep b;
    Vormdelen& o;
    Geometrie& g;
    Maat straal=0;
    std::array<Id,6> zijden{};
    std::map<std::pair<Id,Id>,Id> ribben;

    explicit Bouwer(Vormdelen& delen) : o(delen), g(*(b.vrij=std::make_shared<Geometrie>())) {}
    Id schil(bool hol=false) {
        Id s=Id(b.schillen.size());
        b.schillen.push_back({{},hol});
        return s;
    }
    Id vlak(Id s,Id drager,int zin) {
        Id f=Id(b.vlakken.size());
        Drager d{-1,0};
        d.definitie=drager;
        b.vlakken.push_back({d,zin,s,{}});
        b.schillen[s].vlakken.push_back(f);
        return f;
    }
    void lus(Id f,Vier rij,int zin,Id kromme=geen) {
        if (zin<0) std::swap(rij[1],rij[3]);
        Id l=Id(b.lussen.size()), start=Id(b.halfribben.size());
        b.vlakken[f].lussen.push_back(l);
        b.lussen.push_back({start,f});
        for (Id j=0;j<4;++j) {
            auto a=rij[j], e=rij[(j+1)%4];
            auto [it,nieuw]=ribben.emplace(std::minmax(a,e),Id(b.ribben.size()));
            Id h=start+j, tegen=geen;
            if (nieuw) {
                Kromme k{-1};
                k.definitie=kromme;
                b.ribben.push_back({a,e,h,geen,k});
            } else {
                auto& r=b.ribben[it->second];
                if (r.a!=e || r.b!=a || r.terug!=geen) throw std::logic_error("luszin bol en blok");
                tegen=r.heen;
                r.terug=h;
                auto& t=b.halfribben[tegen];
                t.tegen=h;
                if (r.kromme.definitie==geen) {
                    Id buur=b.lussen[t.lus].vlak;
                    r.kromme.definitie=Id(g.krommen.size());
                    g.krommen.emplace_back(g.dragers[b.vlakken[buur].drager.definitie],
                                           g.dragers[b.vlakken[f].drager.definitie]);
                }
            }
            b.halfribben.push_back({a,start+(j+1)%4,tegen,l,it->second});
        }
    }
    void blok(int zin) {
        o.blok=zin;
        Id s=schil(zin<0);
        for (Id q=0;q<8;++q) {
            std::array<algebra::Poly,3> p;
            for (int k=0;k<3;++k) p[k]=(q&bit(k) ? o.hi:o.lo)[k];
            g.knopen.emplace_back(X(0),std::move(p));
        }
        for (int k=0;k<3;++k) for (int boven=0;boven<2;++boven) {
            Id a=bit((k+1)%3),e=bit((k+2)%3),p=boven ? bit(k):0;
            int richting=boven ? zin:-zin;
            Id f=vlak(s,Id(g.dragers.size()),richting);
            zijden[2*k+boven]=f;
            g.dragers.push_back(algebra::vlak(normaal(k),(boven ? o.hi:o.lo)[k]));
            lus(f,{p,p+a,p+a+e,p+e},richting);
        }
    }
    Id ring(const Z& z,Id f,int zin,bool gat) {
        if (!vergelijk(absoluut(z),o.r)) return geen;
        int k=o.as,x=(k+1)%3,y=(k+2)%3;
        auto s=b.vlakken[f].schil;
        Id r=Id(o.ringen.size()), begin=Id(g.knopen.size()), grens;
        if (gat) {
            int j=2*k+int(!vergelijk(z,o.hi[k]-o.centrum[k]));
            grens=zijden[j];
            o.gaten[j]=r;
        } else {
            grens=vlak(s,Id(g.dragers.size()),-zin);
            g.dragers.push_back(algebra::vlak(normaal(k),z+o.centrum[k]));
        }
        o.ringen.push_back({z,gat ? 0:-zin});
        auto d=b.vlakken[f].drager.definitie;
        Id m=Id(g.krommen.size());
        g.krommen.emplace_back(g.dragers[d],g.dragers[b.vlakken[grens].drager.definitie]);
        const auto w=algebra::vierkantswortel(X(algebra::Breuk(kw(o.r)-kw(z))));
        for (int j=0;j<4;++j) {
            std::array<algebra::Poly,3> p{o.centrum[0],o.centrum[1],o.centrum[2]};
            int u=j%2 ? y:x;
            p[u]=p[u]+(j<2 ? 1:-1)*algebra::Poly::x();
            p[k]=z+o.centrum[k];
            g.knopen.emplace_back(w,std::move(p));
        }
        Vier rij{begin,begin+1,begin+2,begin+3};
        lus(f,rij,zin,m);
        lus(grens,rij,-zin,m);
        return r;
    }
    void zone(Z a,Z e,int zin,bool gat=false) {
        if (vergelijk(a,e)>=0) return;
        Id s=gat ? 0:schil(zin<0);
        Id f=vlak(s,Id(g.dragers.size()),zin);
        g.dragers.push_back(algebra::bol(o.centrum,straal));
        Id l=ring(a,f,zin,gat), h=ring(e,f,-zin,gat);
        o.zones.push_back({a,e,zin,l,h});
    }
    bool maak(const Bewerking& bak,const Bewerking& bol,Soort op,bool bol_eerst) {
        o.centrum=bol.hoek;
        straal=bol.straal;
        o.r=straal;
        if (straal<=0) throw std::invalid_argument("bolstraal");
        Z nabij,ver;
        bool omsloten=true;
        for (int k=0;k<3;++k) {
            if (bak.maten[k]<=0) throw std::invalid_argument("blokmaat");
            o.lo[k]=bak.hoek[k]; o.hi[k]=o.lo[k]+bak.maten[k];
            auto a=o.lo[k]-o.centrum[k], e=o.hi[k]-o.centrum[k];
            nabij+=kw(groot(0,groot(a,-e)));
            ver+=groot(kw(a),kw(e));
            if (vergelijk(a,-o.r)>0 || vergelijk(e,o.r)<0) omsloten=false;
        }
        bool plus=op==Soort::plus, snij=op==Soort::snij;
        bool bolmin=op==Soort::min && bol_eerst, blokmin=op==Soort::min && !bol_eerst;
        if (vergelijk(nabij,kw(o.r))>=0) {
            // Ook bij uitwendig puntcontact blijven de twee schillen afzonderlijk.
            if (plus || blokmin) blok(1);
            if (plus || bolmin) zone(-o.r,o.r,1);
        } else if (vergelijk(ver,kw(o.r))<=0) {
            if (snij || bolmin) blok(snij ? 1:-1);
            if (plus || bolmin) zone(-o.r,o.r,1);
        } else if (omsloten) {
            if (plus || blokmin) blok(1);
            if (snij || blokmin) zone(-o.r,o.r,snij ? 1:-1);
        } else {
            int k=0;
            while (k<3 && !o.past(k)) ++k;
            if (k==3) return false;
            o.as=k;
            auto l=groot(-o.r,o.lo[k]-o.centrum[k]),h=klein(o.r,o.hi[k]-o.centrum[k]);
            if (plus || blokmin) blok(1);
            if (snij || blokmin) zone(l,h,snij ? 1:-1,blokmin);
            if (plus || bolmin) {
                zone(-o.r,l,1,plus);
                zone(h,o.r,1,plus);
            }
        }
        return true;
    }
};

Net bemonster(const BRep& b,const Vormdelen& o) {
    Net n;
    const int k=o.as,x=(k+1)%3,y=(k+2)%3;
    const double r=o.r.benadering(), pi=pi_d;
    const Id m=4*Id(std::clamp(std::ceil(pi*std::sqrt(r/(1600.*double(b.vrij->eenheid)))/4),detail::netminimum(6.,16.),64.));
    auto punt=[&](Vec p) {
        n.monsters.push_back(p);
        return Id(n.monsters.size()-1);
    };
    auto drie=[&](Id a,Id e,Id c,int zin) {
        if (zin<0) std::swap(e,c);
        n.driehoeken.push_back({a,e,c});
    };
    if (o.blok) for (Id j=0;j<8;++j) {
        Vec p;
        for (int u=0;u<3;++u) p[u]=(j&bit(u) ? o.hi:o.lo)[u].benadering();
        punt(p);
    }
    struct Rij { Id a; bool pool; };
    auto ring=[&](double z,double rho,bool pool) {
        auto begin=Id(n.monsters.size());
        for (Id j=0;j<(pool ? 1:m);++j) {
            Vec p{};
            p[k]=double(o.centrum[k])+z;
            p[x]=double(o.centrum[x])+rho*wis::cos(2*pi*j/m);
            p[y]=double(o.centrum[y])+rho*wis::sin(2*pi*j/m);
            punt(p);
        }
        return Rij{begin,pool};
    };
    auto straal=[&](const Z& z) { return std::sqrt((kw(o.r)-kw(z)).benadering()); };
    std::vector<Rij> rijen;
    for (const auto& a:o.ringen) {
        auto t=ring(a.z.benadering(),straal(a.z),false);
        rijen.push_back(t);
        if (a.schijf) {
            Vec p{double(o.centrum[0]),double(o.centrum[1]),double(o.centrum[2])};
            p[k]+=a.z.benadering();
            Id c=punt(p);
            for (Id j=0;j<m;++j) drie(c,t.a+j,t.a+(j+1)%m,a.schijf);
        }
    }
    if (o.blok) for (int u=0;u<3;++u) for (int boven=0;boven<2;++boven) {
        auto a=bit((u+1)%3), e=bit((u+2)%3), p=boven ? bit(u):0;
        int zin=boven ? o.blok:-o.blok;
        auto gat=o.gaten[2*u+boven];
        if (gat==geen) {
            drie(p,p+a,p+a+e,zin);
            drie(p,p+a+e,p+e,zin);
        } else {
            // Iedere kwadrantboog ziet de bijbehorende hoek van de rechthoek.
            Vier hoek{p+a+e,p+e,p,p+a};
            Id begin=rijen[gat].a;
            for (Id j=0;j<m;++j) {
                auto q=j/(m/4);
                drie(begin+j,hoek[q],begin+(j+1)%m,zin);
                if (j%(m/4)==0) drie(begin+j,hoek[(q+3)%4],hoek[q],zin);
            }
        }
    }
    auto brug=[&](Rij a,Rij e,int zin) {
        for (Id j=0;j<m;++j) {
            Id v=(j+1)%m;
            if (!a.pool) drie(a.a+j,a.a+v,e.a+(e.pool ? 0:v),zin);
            if (!e.pool) drie(a.a+(a.pool ? 0:j),e.a+v,e.a+j,zin);
        }
    };
    for (const auto& z:o.zones) {
        auto a=z.onder==geen ? ring(-r,0,true):rijen[z.onder];
        auto e=z.boven==geen ? ring(r,0,true):rijen[z.boven];
        double l=wis::atan2(z.laag.benadering(),straal(z.laag));
        double h=wis::atan2(z.hoog.benadering(),straal(z.hoog));
        Id aantal=std::max(Id(detail::netminimum(2.,8.)),Id(std::ceil((h-l)*m/(2*pi))));
        double pool=0;
        if (detail::fijn_net && a.pool!=e.pool && !b.vrij->draai && !b.vrij->plaats) {
            const double mm=1000.*b.vrij->eenheid;
            pool=detail::poolhoek(n.monsters[a.pool ? a.a:e.a][k]/mm,n.monsters[a.pool ? e.a:a.a][k]/mm,
                                  straal(a.pool ? z.hoog:z.laag)/mm,r/mm);
            if (pool) aantal=2;
        }
        for (Id j=1;j<aantal;++j) {
            double hoek=pool ? (a.pool ? l+pool:h-pool) : l+(h-l)*j/aantal;
            auto t=ring(r*wis::sin(hoek),r*wis::cos(hoek),false);
            brug(a,t,z.zin);
            a=t;
        }
        brug(a,e,z.zin);
    }
    return n;
}

} // namespace

std::optional<BRep> bolgat(const std::vector<Bewerking>& ops) {
    if (ops.size()!=2 || ops[0].soort!=Soort::basis ||
        (ops[1].soort!=Soort::plus && ops[1].soort!=Soort::min && ops[1].soort!=Soort::snij))
        return std::nullopt;
    bool eerste=ops[0].vorm==Vorm::bol;
    const auto& bol=ops[eerste ? 0:1];
    const auto& bak=ops[eerste ? 1:0];
    if (bol.vorm!=Vorm::bol || bak.vorm!=Vorm::box || bak.straal || !bak.profiel.empty())
        return std::nullopt;
    auto o=std::make_shared<Vormdelen>();
    Bouwer bouwer(*o);
    if (!bouwer.maak(bak,bol,ops[1].soort,eerste)) return std::nullopt;
    bouwer.g.bereken=[o](std::size_t bits){return o->inhoud(bits);};
    bouwer.g.net=[o](const BRep& b){return bemonster(b,*o);};
    return std::move(bouwer.b);
}
} // namespace wkern::vrij
