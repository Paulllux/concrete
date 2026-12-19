// Coaxiale torussen, cilinders en omwentelingsprofielen, exact gesneden in het halfvlak (ρ, z).
#include "meridiaan.h"
#include "radicaal.h"
#include "meetveld.h"
#include <algorithm>
#include <set>
#include <tuple>
#include "wis.h"

namespace wkern::vrij {
// Sluit de parameterrechthoek via dezelfde meridiaan heen en terug.
// De pool is een echte grensvertex. Er is geen ribbe met straal nul.
void poolnaad(BRep& b,Id vlak,algebra::Punt pool) {
    Id l=b.vlakken.at(vlak).lussen.at(0),j=b.lussen.at(l).begin;
    Id slot=j;
    while (b.halfribben[slot].volgende!=j) slot=b.halfribben[slot].volgende;
    Id a=b.halfribben[j].begin,p=Id(b.vrij->knopen.size());
    b.vrij->knopen.push_back(std::move(pool));
    Id h=Id(b.halfribben.size()),r=Id(b.ribben.size());
    b.halfribben[slot].volgende=h;
    b.halfribben.push_back({a,h+1,h+1,l,r});
    b.halfribben.push_back({p,j,h,l,r});
    // Richt de meridiaan vanaf de pool naar de parallel.
    b.ribben.push_back({p,a,h+1,h,{-1}});
}
namespace {
using R=Radicaal;
using Q=algebra::Breuk;
using Z=Geheel;
using rand::S;
constexpr Punt z_as{0,0,1};
struct Punt2 {
    R x,y;
    bool operator<(const Punt2& b) const {
        int c=vergelijk(x,b.x);
        return c?c<0:vergelijk(y,b.y)<0;
    }
};
R kw(R a) { return a*a; }
struct Vorm2 {
    Soort op;
    Maat l,r,a,b; // rechthoek [l,r] x [a,b], of cirkel (l,a) met straal r
    bool rond;
};
struct Deel {
    Punt2 a,b;
    Maat x,y,r; // meridiaancirkel, r=0 voor een recht stuk
    int zin;
    bool verticaal() const { return !r && !vergelijk(a.x,b.x); }
};

struct Profiel {
    Punt oorsprong{};
    Maat vierkant=0;
    std::vector<Vorm2> vormen;
    std::vector<Deel> delen;
    bool lees(const std::vector<Bewerking>& ops) {
        auto it=std::find_if(ops.begin(),ops.end(),[](auto& b){return b.vorm==Vorm::torus;});
        if (it==ops.end()) return false;
        oorsprong={it->hoek[0],it->hoek[1],0};
        Maat bereik=0;
        for (auto& b:ops) {
            if (b.soort!=Soort::basis && b.soort!=Soort::plus && b.soort!=Soort::min &&
                b.soort!=Soort::snij && b.soort!=Soort::doorsnede) return false;
            if (b.fijn || b.plaats || b.straal<0) return false;
            // Twee optellingen van invoermaten en hun verschil passen
            // onder deze voorwaarde in een getekend 64-bits getal.
            auto past=[](Maat x){return x>=-(Maat(1)<<59) && x<=(Maat(1)<<59);};
            for (auto x:b.hoek) if (!past(x)) return false;
            if (!past(b.straal) || !past(b.eindstraal) || !past(b.lengte)) return false;
            if (b.vorm!=Vorm::box && (b.hoek[0]!=oorsprong[0] || b.hoek[1]!=oorsprong[1])) return false;
            Maat h=b.hoek[2];
            if (b.vorm==Vorm::torus) {
                if (b.eindstraal<=0 || b.straal<=0 || (b.eindstraal>=b.straal && ops.size()>1) ||
                    vergelijk(Z(b.hoeken[1])-b.hoeken[0],360000)) return false;
                vormen.push_back({b.soort,b.straal,b.eindstraal,h,0,true});
                bereik=std::max(bereik,b.straal+b.eindstraal);
                continue;
            }
            Maat l=0,r=b.straal,a=h,e=h;
            if (b.vorm==Vorm::cyl) {
                if (b.richting[0] || b.richting[1] || !b.richting[2] || b.lengte<=0) return false;
                if (b.richting[2]<0) a-=b.lengte; else e+=b.lengte;
            } else if (b.vorm==Vorm::omw) {
                auto& p=b.profiel;
                if (p.size()!=4 && !(p.size()==5 && p.front()==p.back())) return false;
                for (int j=0;j<4;++j) {
                    int k=(j%2)^(p[0][0]==p[1][0]?0:1);
                    if (p[j][k]!=p[(j+1)%4][k] || p[j][1-k]==p[(j+1)%4][1-k]) return false;
                    for (auto x:p[j]) if (!past(x)) return false;
                }
                l=std::min(p[0][0],p[2][0]); r=std::max(p[0][0],p[2][0]);
                a+=std::min(p[0][1],p[2][1]); e+=std::max(p[0][1],p[2][1]);
            } else if (b.vorm==Vorm::box) {
                // Een volledig omsluitende vierkante plaat wordt in de
                // buitenste strook tot de werkelijke omtrek doorgetrokken.
                if (ops.size()!=2 || ops.back().soort!=Soort::plus) return false;
                for (auto m:b.maten) if (!past(m) || m<=0) return false;
                vierkant=r=b.maten[0]/2;
                for (int j=0;j<2;++j) if (b.maten[j]!=2*r || b.hoek[j]+r!=oorsprong[j]) return false;
                e+=b.maten[2];
            } else return false;
            if (l<0 || l>=r || a>=e) return false;
            vormen.push_back({b.soort,l,r,a,e,false});
            bereik=std::max(bereik,r);
        }
        if (vierkant) {
            const auto& plaat=vormen[it==ops.begin()?1:0];
            if (vierkant<bereik || it->hoek[2]<=plaat.a || it->hoek[2]>=plaat.b) return false;
        }
        return true;
    }

    // Open cellen aan de linker- en rechterzijde van het deel. Bij
    // samenvallende rechte steunen worden alle bijdragen tegelijk gewisseld.
    bool materiaal(Punt2 p,R nx,R ny) const {
        auto neg=[](R x,R d){return x.teken()?x.teken()<0:d.teken()<0;};
        auto binnen=[&](const Vorm2& v) {
            if (!v.rond) return neg(v.l-p.x,-nx) && neg(p.x-v.r,nx) && neg(v.a-p.y,-ny) && neg(p.y-v.b,ny);
            auto x=p.x-v.l,y=p.y-v.a;
            return neg(kw(x)+kw(y)-kw(v.r),x*nx+y*ny);
        };
        bool m=false;
        for (std::size_t j=0;j<vormen.size();) {
            auto op=vormen[j].op;
            bool b=binnen(vormen[j++]);
            while (j<vormen.size() && vormen[j].op==Soort::doorsnede) {
                b=b && binnen(vormen[j]); ++j;
            }
            m=op==Soort::min?m&&!b:op==Soort::snij?m&&b:m||b;
        }
        return m;
    }

    void snij() {
        std::set<Maat> verticaal,horizontaal;
        verticaal.insert(0);
        std::set<std::tuple<Maat,Maat,Maat>> cirkels;
        for (auto& v:vormen) {
            if (v.rond) cirkels.emplace(v.l,v.a,v.r);
            else {
                verticaal.insert(v.l); verticaal.insert(v.r);
                horizontaal.insert(v.a); horizontaal.insert(v.b);
            }
        }
        using Lijst=std::vector<R>;
        std::map<Maat,Lijst> xsnede,ysnede;
        auto punt=[&](Maat x,Maat y){ xsnede[x].push_back(y); ysnede[y].push_back(x); };
        for (Maat x:verticaal) for (Maat y:horizontaal) punt(x,y);
        auto sorteer=[](Lijst& v) {
            std::stable_sort(v.begin(),v.end(),[](auto& a,auto& b){return vergelijk(a,b)<0;});
            v.erase(std::unique(v.begin(),v.end(),[](auto& a,auto& b){return !vergelijk(a,b);}),v.end());
        };
        for (auto [x,y,r]:cirkels) {
            std::vector<Punt2> knopen;
            for (Maat l:verticaal) {
                auto w=kw(r)-kw(R(l)-x);
                if (w.teken()<0) continue;
                auto d=R::wortel(w.breuk());
                for (auto h:{y+d,y-d}) { xsnede[l].push_back(h); knopen.push_back({l,h}); }
            }
            for (Maat h:horizontaal) {
                auto w=kw(r)-kw(R(h)-y);
                if (w.teken()<0) continue;
                auto d=R::wortel(w.breuk());
                for (auto l:{x+d,x-d}) { ysnede[h].push_back(l); knopen.push_back({l,h}); }
            }
            for (auto [u,v,s]:cirkels) {
                R a=u-x,b=v-y,d=kw(a)+kw(b);
                if (!d.teken()) continue;
                auto l=(kw(r)-kw(s)+d)/(2*d),q=kw(r)/d-kw(l);
                if (q.teken()<0) continue;
                auto h=R::wortel(q.breuk());
                for (auto w:{h,-h}) knopen.push_back({x+l*a-w*b,y+l*b+w*a});
            }
            // Vier rationale kwadrantkaarten met t = tan(phi/2).
            for (auto [i,j]:{std::pair{1,0},{0,1},{-1,0},{0,-1}}) {
                Lijst t{0,1};
                for (auto& p:knopen) {
                    auto a=(p.x-x)*i+(p.y-y)*j,b=(p.y-y)*i-(p.x-x)*j;
                    if (a.teken()>0 && b.teken()>0) t.push_back(b/(r+a));
                }
                sorteer(t);
                auto bij=[&](R u) {
                    auto a=r*(1-kw(u))/(1+kw(u)),b=2*r*u/(1+kw(u));
                    return Punt2{x+i*a-j*b,y+j*a+i*b};
                };
                for (std::size_t k=1;k<t.size();++k) {
                    // Een rationaal in het open interval vermijdt het
                    // delen door een som van onafhankelijke wortels.
                    Q l=0,h=1,m;
                    for (;;) {
                        m=(l+h)/2;
                        if (vergelijk(m,t[k-1])<=0) l=m;
                        else if (vergelijk(m,t[k])>=0) h=m;
                        else break;
                    }
                    auto p=bij(m);
                    // Alleen het deel van de meridiaanschijf met rho>0
                    // genereert de buitengrens van een spoeltorus.
                    if (p.x.teken()<=0) continue;
                    bool links=materiaal(p,x-p.x,y-p.y),rechts=materiaal(p,p.x-x,p.y-y);
                    if (links==rechts) continue;
                    auto a=bij(t[k-1]),b=bij(t[k]);
                    if (!links) std::swap(a,b);
                    delen.push_back({a,b,x,y,r,links?1:-1});
                }
            }
        }
        auto lijnen=[&](bool staand,Maat c,Lijst& rij) {
            sorteer(rij);
            auto bij=[&](R v){return staand?Punt2{c,v}:Punt2{v,c};};
            for (std::size_t i=1;i<rij.size();++i) {
                auto p=bij((rij[i-1]+rij[i])/2);
                bool min=materiaal(p,staand?-1:0,staand?0:-1),plus=materiaal(p,staand?1:0,staand?0:1);
                if (min==plus) continue;
                auto j=i;
                while (j+1<rij.size()) {
                    auto q=bij((rij[j]+rij[j+1])/2);
                    if (min!=materiaal(q,staand?-1:0,staand?0:-1) ||
                        plus!=materiaal(q,staand?1:0,staand?0:1)) break;
                    ++j;
                }
                auto a=bij(rij[i-1]),b=bij(rij[j]);
                if (min!=staand) std::swap(a,b);
                delen.push_back({a,b,staand?c:0,staand?0:c,0,min?1:-1});
                i=j;
            }
        };
        for (auto& [x,v]:xsnede) if (x) lijnen(true,x,v);
        for (auto& [y,v]:ysnede) lijnen(false,y,v);
    }
};


bool hoek(const Profiel& p,const Punt2& a) {
    return p.vierkant && !vergelijk(a.x,p.vierkant);
}

// Elke open strook loopt van a naar b met materiaal links. Daarom
// loopt de begincirkel tegen de klok in en de eindcirkel met de klok.
struct Grens {
    BRep b;
    const Profiel& p;
    std::map<Punt2,Id> ring;
    std::map<std::pair<Id,Id>,Id> open;
    explicit Grens(const Profiel& bron):p(bron) { b.vrij=std::make_shared<Geometrie>(); }
    Id vlak(algebra::Drager d,int zin) {
        Id i=Id(b.vlakken.size());
        b.vrij->dragers.push_back(std::move(d));
        Drager k{-1,0}; k.definitie=i;
        b.vlakken.push_back({k,zin,geen,{}});
        return i;
    }
    Id kring(const Punt2& q) {
        auto& knopen=b.vrij->knopen;
        auto [it,nieuw]=ring.emplace(q,Id(knopen.size()));
        if (nieuw) {
            R y=hoek(p,q)?q.x:R{};
            for (auto v:{Punt2{q.x,y},Punt2{-y,q.x},Punt2{-q.x,-y},Punt2{y,-q.x}})
                knopen.push_back(radicaalpunt({v.x,v.y,q.y},{},R{}));
        }
        return it->second;
    }
    void lus(Id f,std::array<Id,4> rij) {
        Id j=Id(b.halfribben.size()),l=Id(b.lussen.size());
        b.lussen.push_back({j,f});
        b.vlakken[f].lussen.push_back(l);
        for (Id i=0;i<4;++i) {
            auto a=rij[i],c=rij[(i+1)%4];
            Id h=j+i,r=Id(b.ribben.size());
            auto t=open.find({c,a});
            Id tegen=geen;
            if (t==open.end()) {
                if (!open.emplace(std::make_pair(a,c),h).second) throw NietOndersteund("meervoudige meridiaanrand");
                b.ribben.push_back({a,c,h,geen,{-1}});
            } else {
                tegen=t->second; open.erase(t);
                b.halfribben[tegen].tegen=h;
                r=b.halfribben[tegen].ribbe;
                b.ribben[r].terug=h;
            }
            b.halfribben.push_back({a,j+(i+1)%4,tegen,l,r});
        }
    }
    void strook(const Deel& d) {
        if (d.verticaal() && hoek(p,d.a)) {
            Id l=kring(d.a),h=kring(d.b);
            for (Id i=0;i<4;++i) {
                Punt n{}; n[1-i%2]=i==0 || i==3 ? 1:-1;
                Id f=vlak(algebra::vlak(n,p.vierkant),1),j=(i+1)%4;
                lus(f,{l+i,l+j,h+j,h+i});
            }
            return;
        }
        auto drager=d.r?algebra::torus({0,0,d.y},z_as,d.x,d.r):
                    d.verticaal()?algebra::cilinder({},z_as,d.x):algebra::vlak(z_as,d.y);
        auto f=vlak(std::move(drager),d.zin);
        if (d.a.x.teken()) { Id l=kring(d.a); lus(f,{l,l+1,l+2,l+3}); }
        if (d.b.x.teken()) { Id h=kring(d.b); lus(f,{h,h+3,h+2,h+1}); }
        if (d.r && (!d.a.x.teken() || !d.b.x.teken())) {
            auto& pool=d.a.x.teken()?d.b:d.a;
            poolnaad(b,f,radicaalpunt({0,0,pool.y},{},R{}));
        }
        auto& v=b.vlakken[f].lussen;
        if (!d.r && !d.verticaal() && v.size()==2 && vergelijk(d.a.x,d.b.x)<0) std::swap(v[0],v[1]);
    }
    void schillen() {
        if (!open.empty()) throw NietOndersteund("open meridiaanprofiel");
        for (Id f=0;f<b.vlakken.size();++f) if (b.vlakken[f].schil==geen) {
            Id s=Id(b.schillen.size());
            auto& rij=b.schillen.emplace_back().vlakken;
            b.vlakken[f].schil=s;
            rij.push_back(f);
            for (std::size_t j=0;j<rij.size();++j) for (Id l:b.vlakken[rij[j]].lussen) {
                Id begin=b.lussen[l].begin,h=begin;
                do {
                    auto& t=b.halfribben[h];
                    Id buur=b.lussen[b.halfribben[t.tegen].lus].vlak;
                    if (b.vlakken[buur].schil==geen) { b.vlakken[buur].schil=s; rij.push_back(buur); }
                    h=t.volgende;
                } while (h!=begin);
            }
        }
    }
};

S schijf(const R& r) {
    return r.rationaal()?rand::getal(r.breuk()):rand::ree(r.reeel());
}

// Integreer het radiale veld met divergentie 1 over elke strook.
// Bij een omloop geldt dV = pi rho² dz. De plaat heeft een vierkante
// buitenomtrek met doorsnede 4 a². De horizontale delen dragen nul bij.
rand::G volume(const Profiel& p,std::size_t bits) try {
    using namespace rand;
    if (bits>192) throw NietOndersteund("afronding van meridiaaninhoud");
    S som;
    for (auto& d:p.delen) {
        if (d.verticaal()) {
            som=som+(hoek(p,d.a)?S(4):pi())*getal(d.x)*getal(d.x)*schijf(d.b.y-d.a.y);
        } else if (d.r) {
            auto richting=[&](Punt2 u) {
                return V{schijf(u.x-d.x)/getal(d.r),schijf(u.y-d.y)/getal(d.r),0};
            };
            auto a=richting(d.a),b=richting(d.b);
            const S schaal=std::scalbn(1.,std::ilogb(double(d.x)));
            auto R0=getal(d.x)/schaal,r=getal(d.r)/schaal;
            // Op één kwadrant is 1+cos(delta) minstens 1.
            auto c=in(a,b);
            V v=(b-a*c)*(1/(1+c));
            auto q=in(v,v);
            auto integraal=rand::integraal([&](S u) {
                auto y=q*u*u,h=1/(1+y);
                auto rho=R0+r*((1-y)*a[0]+2*u*v[0])*h;
                auto dz=r*((1-y)*v[1]-2*q*u*a[1])*2*h*h;
                return rho*rho*dz;
            },bits>96);
            som=som+pi()*integraal*schaal*schaal*schaal;
        }
    }
    return bereik(som);
} catch (const rand::Splits&) {throw NietOndersteund("onbeslist meridiaaninterval");}

Net net(const Profiel& p) {
    Net n;
    constexpr Id aantal=128;
    const double pi=pi_d;
    std::map<Punt2,Id> ringen;
    auto voeg=[&](double x,double y,bool vierkant) {
        Id a=Id(n.monsters.size());
        for (Id j=0;j<(x? aantal:1);++j) {
            double t=pi*(.25+2.*j/aantal),u=wis::cos(t),v=wis::sin(t);
            double rho=vierkant?x/std::max(std::abs(u),std::abs(v)):x;
            n.monsters.push_back({double(p.oorsprong[0])+rho*u,double(p.oorsprong[1])+rho*v,y});
        }
        return a;
    };
    auto ring=[&](const Punt2& q) {
        // De twee waaiers bij de as van een hoorn hebben elk hun
        // eigen topologische pool, met dezelfde exacte positie.
        if (!q.x.teken()) return voeg(0,q.y.waarde(),false);
        auto [it,nieuw]=ringen.emplace(q,0);
        if (nieuw) it->second=voeg(q.x.waarde(),q.y.waarde(),hoek(p,q));
        return it->second;
    };
    auto verbind=[&](Id a,Id b,bool laag,bool hoog) {
        for (Id i=0;i<aantal;++i) {
            Id j=(i+1)%aantal;
            if (!laag) n.driehoeken.push_back({a+i,a+j,b+(hoog?0:j)});
            if (!hoog) n.driehoeken.push_back({a+(laag?0:i),b+j,b+i});
        }
    };
    for (auto& d:p.delen) {
        Id a=ring(d.a),b=ring(d.b);
        if (d.r) {
            auto fase=[&](Punt2 q){return wis::atan2((q.y-d.y).waarde(),(q.x-d.x).waarde());};
            double l=fase(d.a),h=fase(d.b);
            if ((h-l)*d.zin<0) h+=d.zin*2*pi;
            int m=std::max(2,int(std::ceil(std::abs(h-l)*32/pi)));
            for (int j=1;j<m;++j) {
                double t=l+(h-l)*j/m;
                Id v=voeg(double(d.x)+double(d.r)*wis::cos(t),double(d.y)+double(d.r)*wis::sin(t),false);
                verbind(a,v,j==1 && !d.a.x.teken(),false);
                a=v;
            }
        }
        verbind(a,b,!d.r && !d.a.x.teken(),!d.b.x.teken());
    }
    return n;
}
}

std::optional<BRep> meridiaan(const std::vector<Bewerking>& ops) {
    auto p=std::make_shared<Profiel>();
    if (!p->lees(ops)) return {};
    p->snij();
    Grens grens(*p);
    std::vector<Id> vlakken;
    for (auto& d:p->delen) {
        vlakken.push_back(Id(grens.b.vlakken.size()));
        grens.strook(d);
    }
    grens.schillen();
    if (grens.b.schillen.size()>1) {
        std::vector<Profiel> schillen(grens.b.schillen.size());
        for (auto& q:schillen) q.vierkant=p->vierkant;
        for (Id i=0;i<vlakken.size();++i)
            schillen[grens.b.vlakken[vlakken[i]].schil].delen.push_back(p->delen[i]);
        for (Id i=0;i<schillen.size();++i) {
            auto v=volume(schillen[i],96);
            if (v.laag.teken()<=0 && v.hoog.teken()>=0)
                throw NietOndersteund("onbesliste meridiaanschil");
            grens.b.schillen[i].holte=v.hoog.teken()<0;
        }
    }
    auto& g=*grens.b.vrij;
    g.meridiaan=true;
    g.eenheid=ops[0].eenheid;
    g.oorsprong=p->oorsprong;
    g.draai=ops[0].draai;
    g.bereken=[p](std::size_t bits){return volume(*p,bits);};
    g.net=[p](const BRep&){return net(*p);};
    return std::move(grens.b);
}
}
