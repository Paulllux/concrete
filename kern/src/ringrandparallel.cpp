// Rolrand: afronding van cirkelranden met een rolcirkel in het profiel, via offsetcirkels en raakpunten.
#include "ringrand.h"
#include "mal.h"
#include "radicaal.h"

#include <algorithm>
#include <cmath>
#include <map>
#include <numeric>
#include "wis.h"

namespace wkern::vrij {
namespace {
namespace i=algebra::inhoud;
using Z=Geheel;
using Q=algebra::Breuk;
using P=mal::Punt3;
using R=Radicaal;
using Rij=std::vector<Id>;
using Vec=std::array<double,3>;
constexpr Maat limiet=1000000000;

struct Boog {
    P p,c; // beginpunt en middelpunt in het loodvlak
    Maat r;
    int zin;
    Id bron;
};

struct Raak {
    P punt[2],midden;
    Maat d=0;
    Id op=geen;
};

struct Profiel {
    int k,u,v;
    Punt n{},a,b;
    Maat r,s,laag,hoog;
    Id onderbron=0,bovenbron=0;
    Soort soort;
    std::vector<Boog> bogen;

    // Snij de offsetcirkels zonder normalisatie van de verbindingslijn.
    // Het teken van de loodrechte coördinaat kiest de juiste beschrijvende.
    bool raak(Raak& q,int kant) const {
        const auto d=q.d;
        const auto l=soort==Soort::plus ? r+d:r-d;
        const auto h=soort==Soort::snij ? s-d:s+d;
        if (l<=0 || h<=0) return false;
        const Z x=Z(b[u])-a[u],y=Z(b[v])-a[v],w=x*x+y*y;
        const Z t=w+Z(l)*l-Z(h)*h,f=4*w*l*l-t*t;
        if (f.teken()<=0) return false;
        q.midden[u]=Wortel(2*w*a[u]+x*t,-kant*y,f,2*w);
        q.midden[v]=Wortel(2*w*a[v]+y*t,kant*x,f,2*w);
        for (auto j:{u,v}) {
            const auto& m=q.midden[j];
            auto projecteer=[&](Maat c,Maat straal,Maat afstand) {
                return Wortel(m.a*straal+m.d*c*(afstand-straal),m.b*straal,m.c,m.d*afstand);
            };
            q.punt[0][j]=projecteer(a[j],r,l);
            q.punt[1][j]=projecteer(b[j],s,h);
        }
        return true;
    }

    bool kies(const Bewerking& op,Id nr,const P& p) const {
        auto [van,tot]=op.randen[nr];
        if (op.schaal!=1 && op.schaal!=1000) throw std::invalid_argument("schaal randkeuze");
        if (van[k]>tot[k]) std::swap(van,tot);
        if (van[k]!=laag*op.schaal || tot[k]!=hoog*op.schaal) return false;
        for (int j:{u,v}) {
            if (van[j]!=tot[j] || van[j]<-limiet*op.schaal || van[j]>limiet*op.schaal) return false;
            const auto m=van[j]*(10000/op.schaal);
            if (vergelijk(p[j],Wortel(m-6,0,0,10000))<0 ||
                vergelijk(p[j],Wortel(m+6,0,0,10000))>0) return false;
        }
        return true;
    }

    bool maak(const std::vector<Bewerking>& ops,std::vector<Genegeerd>& gemist) {
        const auto& A=ops[0];
        const auto& B=ops[1];
        soort=B.soort;
        if (soort!=Soort::snij && soort!=Soort::plus && soort!=Soort::min) return false;
        for (const auto* op:{&A,&B})
            if (op->vorm!=Vorm::cyl || op->draai || op->plaats || op->eenheid!=1 ||
                op->straal<=0 || op->straal>limiet || op->lengte<=0 || op->lengte>limiet ||
                std::any_of(op->hoek.begin(),op->hoek.end(),[](auto x){return x<-limiet || x>limiet;}))
                return false;
        k=0;
        while (k<3 && !A.richting[k]) ++k;
        if (k==3 || !B.richting[k]) return false;
        u=(k+1)%3; v=(k+2)%3; n[k]=1;
        if (A.richting[u] || A.richting[v] || B.richting[u] || B.richting[v]) return false;
        a=A.hoek; b=B.hoek; r=A.straal; s=B.straal;
        if (A.richting[k]<0) a[k]-=A.lengte;
        if (B.richting[k]<0) b[k]-=B.lengte;
        const Maat h=a[k]+A.lengte,g=b[k]+B.lengte;
        if (soort==Soort::plus && (a[k]!=b[k] || h!=g)) return false;
        if (soort==Soort::min && (a[k]<b[k] || h>g)) return false;
        laag=std::max(a[k],b[k]);
        hoog=std::min(h,g);
        if (laag>=hoog) return false;
        if (b[k]>a[k]) onderbron=1;
        if (g<h) bovenbron=1;
        a[k]=b[k]=0;
        Raak start{},eind{};
        const int zij=soort==Soort::snij?-1:1;
        if (!raak(start,zij) || !raak(eind,-zij)) return false;
        for (Id j=2;j<ops.size();++j) {
            const auto& op=ops[j];
            if (op.soort!=Soort::afrond || op.keuze!=Keuze::randen ||
                op.straal<=0 || op.straal>limiet || op.eenheid!=1) return false;
            for (Id nr=0;nr<op.randen.size();++nr) {
                const bool l=kies(op,nr,start.midden),h0=kies(op,nr,eind.midden);
                if (l && h0) throw NietOndersteund("twee beschrijvenden in dezelfde afdrukcel");
                if (!l && !h0) {
                    gemist.push_back({j,nr,"geen gedeelde beschrijvende"});
                    continue;
                }
                auto& q=l?start:eind;
                if (q.op==geen) { q.op=j; q.d=op.straal; }
                else if (q.op!=j) gemist.push_back({j,nr,"rand al afgerond"});
            }
        }
        if (!start.d && !eind.d) return false;
        if (!raak(start,zij) || !raak(eind,-zij))
            throw NietOndersteund("afronding voorbij de raakgrens van beide cilinders");
        const int rol=soort==Soort::plus?-1:1;
        bogen.push_back({start.punt[0],{a[0],a[1],a[2]},r,1,0});
        if (eind.d) bogen.push_back({eind.punt[0],eind.midden,eind.d,rol,eind.op});
        bogen.push_back({eind.punt[1],{b[0],b[1],b[2]},s,soort==Soort::min?-1:1,1});
        if (start.d) bogen.push_back({start.punt[1],start.midden,start.d,rol,start.op});
        return true;
    }

    static R rad(const Wortel& x) {
        auto q=R(Q(x.a,x.d));
        if (x.b.teken()) q=q+R::wortel(x.c)*Q(x.b,x.d);
        return q;
    }

    static algebra::Punt punt(const P& p,const P& oorsprong={}) {
        std::array<R,3> c;
        for (int j=0;j<3;++j) c[j]=rad(p[j])-rad(oorsprong[j]);
        return radicaalpunt(c,{},R{});
    }

    // Flux van z n uit de beide kaplussen. Per gerichte cirkelboog
    // is tweemaal de oppervlaktebijdrage det(c,e-p) + r² Δθ.
    i::Grenzen flux(std::size_t bits) const {
        const i::Reeks nul{bits+32,{{}}};
        const auto pi=4*atan(nul.constante(1));
        auto getal=[&](const Wortel& x) {
            auto w=nul.constante(i::grenzen(Q(x.a,x.d)));
            if (x.b.teken()) w=w+wortel(nul.constante(x.c))*x.b/x.d;
            return w;
        };
        auto som=nul;
        for (Id j=0;j<bogen.size();++j) {
            const auto& boog=bogen[j];
            const auto& p=boog.p;
            const auto& e=bogen[(j+1)%bogen.size()].p;
            const auto& c=boog.c;
            const auto x=getal(c[u]),y=getal(c[v]);
            const auto a0=getal(p[u])-x,a1=getal(p[v])-y;
            const auto b0=getal(e[u])-x,b1=getal(e[v])-y;
            const auto ax=rad(p[u])-rad(c[u]),ay=rad(p[v])-rad(c[v]);
            const auto bx=rad(e[u])-rad(c[u]),by=rad(e[v])-rad(c[v]);
            const int s0=(ax*by-ay*bx).teken()*boog.zin,c0=(ax*bx+ay*by).teken();
            const auto sinus=(a0*b1-a1*b0)*boog.zin,cosinus=a0*b0+a1*b1;
            const Z r2=Z(boog.r)*boog.r;
            auto hoek=c0<0 ? pi-2*atan(sinus/(r2-cosinus)):2*atan(sinus/(r2+cosinus));
            if (c0>=0 && s0<0) hoek=hoek+2*pi;
            som=som+x*(b1-a1)-y*(b0-a0)+hoek*(r2*boog.zin);
        }
        return i::Grenzen{som.c[0].l,som.c[0].h,Z(2).schuif(nul.bits)}*(hoog-laag);
    }

    void grens(BRep& uit,Namen* namen) const {
        auto& g=*uit.vrij;
        auto& schil=uit.schillen.emplace_back();
        std::vector<P> knopen;
        const auto m=Id(bogen.size());
        for (auto z:{laag,hoog}) for (const auto& boog:bogen) {
            auto p=boog.p;
            p[k]=z;
            g.knopen.push_back(punt(p));
            knopen.push_back(p);
        }
        auto vlak=[&](algebra::Drager drager,int zin,std::string naam) {
            Drager d{-1,0};
            d.definitie=Id(g.dragers.size());
            schil.vlakken.push_back(d.definitie);
            uit.vlakken.push_back({d,zin,0,{}});
            g.dragers.push_back(std::move(drager));
            if (namen) namen->vlakken.push_back(std::move(naam));
        };
        for (Id j=0;j<m;++j) {
            const auto& boog=bogen[j];
            const auto maker=std::to_string(boog.bron);
            if (boog.bron<2) vlak(algebra::cilinder(boog.bron?b:a,n,boog.r),boog.zin,maker+":cyl:mantel");
            else {
                // In de lokale rolkaart blijft de as geheel. De
                // translatie en de twee raaklijnen zijn algebraïsch.
                vlak(algebra::cilinder({},n,boog.r),boog.zin,maker+":afrond:mantel");
                Eindkap kaart{n,0,{}};
                kaart.centrum=std::make_shared<const algebra::Punt>(punt(boog.c));
                for (Id r0:{j,(j+1)%m}) for (Id p:{r0,r0+m})
                    kaart.lokaal.emplace(p,punt(knopen[p],boog.c));
                g.kappen.emplace(j,std::move(kaart));
            }
        }
        vlak(algebra::vlak(n,laag),-1,std::to_string(onderbron)+":cyl-"+"xyz"[k]);
        vlak(algebra::vlak(n,hoog),1,std::to_string(bovenbron)+":cyl+"+"xyz"[k]);
        std::map<std::pair<Id,Id>,Id> open;
        auto& hh=uit.halfribben;
        auto lus=[&](Id f,const Rij& rij) {
            const auto l=Id(uit.lussen.size()),start=Id(hh.size());
            uit.lussen.push_back({start,f});
            uit.vlakken[f].lussen.push_back(l);
            for (Id j=0;j<rij.size();++j) {
                const auto p=rij[j],q=rij[(j+1)%rij.size()],h=Id(hh.size());
                hh.push_back({p,h+1,geen,l,geen});
                auto it=open.find({q,p});
                if (it==open.end()) {
                    open.emplace(std::pair{p,q},h);
                    continue;
                }
                const Id t=it->second;
                open.erase(it);
                hh[h].tegen=t;
                hh[t].tegen=h;
                hh[h].ribbe=hh[t].ribbe=Id(uit.ribben.size());
                Kromme c{-1};
                const auto buur=uit.lussen[hh[t].lus].vlak;
                if (f>=m || (!g.kappen.count(f) && !g.kappen.count(buur))) {
                    c.definitie=Id(g.krommen.size());
                    g.krommen.emplace_back(g.dragers[buur],g.dragers[f]);
                } else c.as=k; // rechte beschrijvende tussen de twee exacte raakpunten
                uit.ribben.push_back({q,p,t,h,c});
            }
            hh.back().volgende=start;
        };
        Rij onder(m),boven(m);
        for (Id j=0;j<m;++j) {
            const Id e=(j+1)%m;
            lus(j,{j,e,e+m,j+m});
            onder[m-1-j]=j;
            boven[j]=j+m;
        }
        lus(m,onder);
        lus(m+1,boven);
        if (!open.empty()) throw std::logic_error("open afgerond cilinderprofiel");
        if (namen) mal::benoem_ribben(uit,knopen,*namen);
    }

    Net net() const {
        Net uit;
        const double pi=pi_d;
        for (Id j=0;j<bogen.size();++j) {
            const auto& boog=bogen[j];
            const auto& e=bogen[(j+1)%bogen.size()].p;
            const double x=boog.c[u].waarde(),y=boog.c[v].waarde(),straal=double(boog.r);
            auto hoek=[&](const P& p){return wis::atan2(p[v].waarde()-y,p[u].waarde()-x);};
            const double begin=hoek(boog.p);
            double breedte=boog.zin*(hoek(e)-begin);
            if (breedte<=0) breedte+=2*pi;
            const Id stappen=std::max(Id(2),Id(std::ceil(breedte*std::max(8.,std::sqrt(straal)/80))));
            for (Id h=0;h<stappen;++h) {
                const double t=begin+boog.zin*breedte*h/stappen;
                Vec p{};
                p[u]=h?x+straal*wis::cos(t):boog.p[u].waarde();
                p[v]=h?y+straal*wis::sin(t):boog.p[v].waarde();
                p[k]=double(laag);
                uit.monsters.push_back(p);
            }
        }
        const Id m=Id(uit.monsters.size());
        for (Id j=0;j<m;++j) {
            auto p=uit.monsters[j];
            p[k]=double(hoog);
            uit.monsters.push_back(p);
            const auto e=(j+1)%m;
            uit.driehoeken.push_back({j,e,e+m});
            uit.driehoeken.push_back({j,e+m,j+m});
        }
        // Knip oren op het vlakke net. De holle rollen zijn deel van
        // dezelfde geordende contour als de oorspronkelijke bogen.
        Rij actief(m);
        std::iota(actief.begin(),actief.end(),0U);
        auto zijde=[&](Id p,Id q,Id r0) {
            const auto& o=uit.monsters[p];
            const auto& l=uit.monsters[q];
            const auto& h=uit.monsters[r0];
            return (l[u]-o[u])*(h[v]-o[v])-(l[v]-o[v])*(h[u]-o[u]);
        };
        while (actief.size()>2) {
            const auto n0=Id(actief.size());
            for (Id j=0;j<n0;++j) {
                Id p=actief[(j+n0-1)%n0],q=actief[j],t=actief[(j+1)%n0];
                if (zijde(p,q,t)<=0) continue;
                if (std::any_of(actief.begin(),actief.end(),[&](Id h) {
                    return h!=p && h!=q && h!=t && zijde(p,q,h)>=0 && zijde(q,t,h)>=0 && zijde(t,p,h)>=0;
                })) continue;
                uit.driehoeken.push_back({p,t,q});
                uit.driehoeken.push_back({p+m,q+m,t+m});
                actief.erase(actief.begin()+j);
                break;
            }
            if (actief.size()==n0) throw std::logic_error("kruisend profielnet na afronding");
        }
        return uit;
    }
};
} // namespace

std::optional<BRep> rolrand(const std::vector<Bewerking>& ops,Namen* namen) {
    if (ops.size()<3 || ops[0].vorm!=Vorm::cyl || ops[1].vorm!=Vorm::cyl) return {};
    auto profiel=std::make_shared<Profiel>();
    BRep b;
    if (!profiel->maak(ops,b.genegeerd)) return {};
    b.vrij=std::make_shared<Geometrie>();
    profiel->grens(b,namen);
    b.vrij->bereken=[profiel](std::size_t bits) { return profiel->flux(bits); };
    b.vrij->net=[profiel](const BRep&) { return profiel->net(); };
    return b;
}
} // namespace wkern::vrij
