#include <cstdio>
// Meting van een B-rep: oppervlakte, inhoud, zwaartepunt en traagheid met foutgrens.
#include "meting.h"
#include "meetveld.h"
#include "ringmaat.h"
#include "kruis.h"
#include "overname.h"
#include "draaiblok.h"

namespace wkern {
namespace meting {
using namespace vrij::rand;
using Type=algebra::Soort;
using Geo=vrij::Geometrie;

V punt(const algebra::Punt& p) {
    auto rij=p.omsluit(200);
    V v;
    for (int i=0;i<3;++i) {
        auto& a=rij[i][0]; auto& b=rij[i][1];
        v[i]=van({a.t*b.n,b.t*a.n,a.n*b.n});
    }
    return v;
}

struct Basis {
    V p{};
    std::array<V,3> kolom{as(0),as(1),as(2)};
    S schaal=1;
    V draai(const V& x) const {
        return kolom[0]*x[0]+kolom[1]*x[1]+kolom[2]*x[2];
    }
    V wereld(const V& x) const { return p+draai(x)*schaal; }
};

Basis ligging(const vrij::Geometrie::Deelkaart& k) {
    Basis a;
    a.schaal=getal(algebra::Breuk(1,k.maat));
    if (k.as!=Punt{0,0,1}) {
        auto z=een(vector(k.as)),x=dwars(z);
        a.kolom={x,kruis(z,x),z};
    }
    a.p=vector(k.oorsprong)+a.kolom[2]*getal(k.verschuiving);
    return a;
}

Basis plaatsing(const Plaatsing& d,Maat eenheid) {
    Basis a;
    const auto m=vrij::beweging(d,eenheid,200);
    for (int i=0;i<3;++i) {
        for (int j=0;j<3;++j) a.kolom[j][i]=van(m[4*i+j]);
        a.p[i]=van(m[4*i+3]);
    }
    return a;
}

struct Zijde {
    Veld f;
    S R;
};
struct Kaart {
    const BRep& b;
    const Geo& g;
    std::vector<V> punten;
    std::vector<Zijde> zijden;
    V oorsprong{};
    S schaal=1;
    bool fijn;
    Kaart(const BRep& grens,bool nauwkeurig):b(grens),g(*b.vrij),fijn(nauwkeurig) {
        if (g.ringsnede) {
            schaal=std::scalbn(1.,std::ilogb(g.ringsnede->R.h));
            return;
        }
        if (g.snijgrens) {
            auto& m=g.snijgrens->model;
            oorsprong=m.oorsprong;
            schaal=m.schaal;
            for (auto& d:m.d) {
                auto p=d.p;
                if (d.vorm==Vorm::kegel) p=p-d.w*(d.r/d.k);
                zijden.push_back({{d.vorm,p,d.w,d.r,d.k,d.pool}});
            }
            return;
        }
        if (g.polytoop) veelvlak(*g.polytoop);
        else algebraisch();
        if (g.torushelften!=Punt{} || g.bocht!=Punt{}) oorsprong=zijden.at(0).f.p;
        else if (!punten.empty()) oorsprong=punten[0];
        else if (!zijden.empty()) oorsprong=zijden[0].f.p;
        double maat=0;
        for (auto x:punten) for (auto t:x-oorsprong) maat=std::max(maat,abs(t.h));
        for (auto& d:zijden) maat=std::max(maat,d.f.r.h+d.R.h);
        if (maat>0) schaal=std::scalbn(1.,std::ilogb(maat));
        for (auto& p:punten) p=(p-oorsprong)*(1/schaal);
        for (auto& d:zijden) {
            d.f.p=(d.f.p-oorsprong)*(1/schaal);
            d.f.r=d.f.r/schaal;
            d.R=d.R/schaal;
        }
    }

    void veelvlak(const vrij::Polytoop& poly) {
        for (auto& op:poly.ops) {
            auto a=op.draai?plaatsing(*op.draai,g.eenheid):Basis{};
            for (int j=0;j<6;++j) {
                auto x=vector(op.hoek);
                if (j%2) x[j/2]=x[j/2]+getal(op.maten[j/2]);
                zijden.push_back({{Vorm::box,a.wereld(x),a.kolom[j/2]}});
            }
        }
        for (auto& rij:poly.knopen) {
            const auto& a=zijden[rij[0]].f;
            const auto& d=zijden[rij[1]].f;
            const auto& e=zijden[rij[2]].f;
            auto n=kruis(d.w,e.w);
            punten.push_back(a.p+(kruis(e.w,a.w)*in(d.w,d.p-a.p)+
                kruis(a.w,d.w)*in(e.w,e.p-a.p))*(1/in(a.w,n)));
        }
    }

    void algebraisch() {
        auto eerste=ligging({0,0,g.oorsprong,g.as,g.maat,g.verschuiving}),kaart=eerste;
        std::size_t j=0;
        for (auto& k:g.knopen) {
            while (j<g.kaarten.size() && g.kaarten[j].knoop<=punten.size())
                kaart=ligging(g.kaarten[j++]);
            punten.push_back(kaart.wereld(punt(k)));
        }
        j=0; kaart=eerste;
        for (auto& d:g.dragers) {
            Id i=Id(zijden.size());
            while (j<g.kaarten.size() && g.kaarten[j].drager<=i)
                kaart=ligging(g.kaarten[j++]);
            auto c=vector(d.p);
            if (auto t=g.kappen.find(i);t!=g.kappen.end()) {
                auto& k=t->second;
                if (k.centrum) c=c+punt(*k.centrum);
                if (k.extra.teken()) c=c+een(vector(k.as))*getal(k.extra);
            }
            V w{};
            if (d.as!=Punt{}) w=een(vector(d.as));
            if (auto t=g.radialen.find(i);t!=g.radialen.end())
                w=kruis(as(2),punt(t->second));
            Vorm soort=Vorm::box;
            S helling;
            switch (d.soort) {
            case Type::bol: soort=Vorm::bol; break;
            case Type::cilinder: soort=Vorm::cyl; break;
            case Type::torus: soort=Vorm::torus; break;
            case Type::kegel: soort=Vorm::kegel; helling=wortel(getal(d.tan2)); break;
            default: break;
            }
            zijden.push_back({{soort,kaart.wereld(c),kaart.draai(w),getal(d.r)*kaart.schaal,helling},
                              getal(d.R)*kaart.schaal});
        }
    }
    const Vlak& vlak(Id h) const { return b.vlakken[b.lussen[b.halfribben[h].lus].vlak]; }
    Id buur(Id h) const { return vlak(b.halfribben[h].tegen).drager.definitie; }
    V puntbij(Id h) const { return punten[b.halfribben[h].begin]; }
    Id volg(Id h) const { return b.halfribben[h].volgende; }
    Som snij(const Vlak& f,Veld veld) const;
    Som zijde(const Vlak& f) const;
    Som randstuk(const Veld& f,Id h) const;
    Som dwarsboog(const Veld& veld,const vrij::Kruisboog& k,bool heen) const;
    Som torus(const Vlak& f,const Zijde& d) const;
    Som torushelften() const;
    Som som() const {
        if (g.torushelften!=Punt{}) return torushelften();
        if (g.bocht!=Punt{}) return pijpbocht(g.bocht,schaal,fijn);
        if (g.ringsnede) return schuine_ring(*g.ringsnede,schaal,fijn);
        Som resultaat;
        for (auto& f:b.vlakken) {
            Som deel=g.snijgrens ? snij(f,zijden.at(f.drager.definitie).f) : zijde(f);
            deel.a=deel.a*f.zin;
            if (deel.a.teken()<0) throw NietOndersteund("negatieve gerichte vlakoppervlakte");
            resultaat=resultaat+deel;
        }
        return resultaat;
    }
};

// Halve meridiaanschijf in (u,z), met u=rho-R. De integralen van
// 1, u² (of z²), |z| en u²|z| zijn A, B, C en D. De Jacobiaan is
// R+u. In het gekozen z-halfvlak loopt de azimut over 2π, in het
// andere over π met integraal van de radiale eenheidsvector 2n.
Som Kaart::torushelften() const {
    if (b.schillen.size()!=1 || b.vlakken.size()!=5)
        throw NietOndersteund("samengestelde kaart van halve torussen");
    const auto& d=zijden.at(0);
    auto n=vector(g.torushelften);
    S R=d.R,r=d.f.r,p=pi(),r2=r*r;
    S A=p*r2*.5,B=A*r2*.25,C=2*r*r2/3,D=C*r2/5;
    Som s;
    // Drie kwart van de mantel, een halve sluitring en twee halve schijven.
    s.a=3*p*p*R*r+2*p*R*r+p*r2;
    // De gemeenschappelijke meetroute verwacht de fluxen 3V, 4M en 5Q.
    s.v=9*p*R*A;
    for (int j=0;j<2;++j) {
        s.m[j]=8*n[j]*(R*R*A+B);
        s.q[j][j]=7.5*p*R*(R*R*A+3*B);
        s.q[j][2]=s.q[2][j]=-10*n[j]*n[2]*(R*R*C+D);
    }
    s.m[2]=4*p*R*C*n[2];
    s.q[2][2]=15*p*R*B;
    return s;
}

Som Kaart::snij(const Vlak& f,Veld veld) const {
    if (f.lussen.empty()) return hele_bol(veld.p,veld.r,f.zin);
    Som som;
    for (auto l:f.lussen) {
        Id begin=b.lussen[l].begin,h=begin;
        do {
            auto r=b.halfribben[h].ribbe;
            auto& e=g.snijgrens->bogen[r];
            som=som+langs(veld,e,e.l,e.h,fijn)*(h==b.ribben[r].heen?1:-1);
            h=volg(h);
        } while (h!=begin);
    }
    return som;
}

// Elk wortelargument is een concave kwadratische of lineaire functie
// van x. In barycentrische coördinaten is het
// (1-t)Q0 + t Q1 + t(1-t)L². Verwijder een enkel nulpunt aan de
// linker- of rechtergrens met t=u² en splits als beide grenzen nul zijn.
Som Kaart::dwarsboog(const Veld& veld,const vrij::Kruisboog& k,bool heen) const {
    auto lees=[](const std::array<vrij::Radicaal,3>& v) {
        V p;
        for (int i=0;i<3;++i) p[i]=ree(v[i].reeel());
        return p;
    };
    auto u=lees(k.u),p=(lees(k.p)-oorsprong)*(1/schaal);
    auto R=ree(k.R.reeel())/schaal,r=ree(k.r.reeel())/schaal,d=ree(k.d.reeel())/schaal;
    S l=ree(k.x0)/schaal,h=ree(k.x1)/schaal;
    if (!heen) std::swap(l,h);
    struct Term { V c; S a,b,e; };
    std::vector<Term> rij;
    auto voeg=[&](V c,S a,S b,S e) {
        if (!nul(c)) rij.push_back({c,a,b,e});
    };
    auto A=[&](S x){return (R-x)*(R+x);};
    auto B=[&](S x){return (r-x+d)*(r+x-d);};
    voeg(lees(k.a),A(l),A(h),kw(h-l));
    voeg(lees(k.b),B(l),B(h),kw(h-l));
    voeg(lees(k.h),A(l)-B(l),A(h)-B(h),0);
    auto helft=[&](bool om) {
        auto begin=om?h:l,dx=(om?l-h:h-l)*.5;
        auto deel=integraal([&](S t) {
            auto x=p+u*(begin+dx*t*t),v=u*(2*dx*t);
            for (auto& z:rij) {
                auto a=om?z.b:z.a,b=om?z.a:z.b;
                auto q=(b-a+z.e*(1-t*t*.5))*.5;
                S w,dw;
                if (!a.teken()) {
                    auto y=wortel(q);
                    w=t*y; dw=y-z.e*t*t/(4*y);
                } else {
                    w=wortel(a+t*t*q); dw=t*(q-z.e*t*t*.25)/w;
                }
                x=x+z.c*w; v=v+z.c*dw;
            }
            return veld(x,v);
        },fijn);
        return deel*(om?-1:1);
    };
    return helft(false)+helft(true);
}

// Een volledige omloop van een trigonometrische veelterm tot graad 7
// wordt exact geïntegreerd met acht gelijk verdeelde richtingen.
template<class F> Som omloop(const V& x,const V& y,const F& f) {
    auto h=wortel(S(.5));
    Som s;
    for (auto v:{x,y,(x+y)*h,(x-y)*h}) s=s+f(v)+f(v*(-1));
    return s*(pi()*.25);
}

Som Kaart::torus(const Vlak& f,const Zijde& d) const {
    auto c=d.f.p,w=d.f.w;
    auto r=d.f.r,R=d.R;
    auto x=dwars(w),y=kruis(w,x);
    auto mon=[&](V u,S cosinus,S sinus) {
        auto n=u*cosinus+w*sinus,p=c+u*R+n*r;
        auto a=(R+r*cosinus)*r;
        return monsterflux(a*f.zin,a*in(p,n)*f.zin,p);
    };
    auto heel=[&](V u) {
        return omloop(as(0),as(1),[&](V t){return mon(u,t[0],t[1]);});
    };
    if (f.lussen.empty()) return omloop(x,y,heel);
    auto& drager=g.dragers[f.drager.definitie];
    if (f.lussen.size()==1 && drager.R<=drager.r) {
        // Aan de as is rho=0 en verdwijnt één grenscirkel. De
        // overblijvende lus bepaalt in welke helft de boog ligt.
        auto v=puntbij(b.lussen[f.lussen.front()].begin)-c;
        auto z=in(v,w)/r;
        if (!z.teken()) throw NietOndersteund("onbesliste toruspool");
        V l{(lengte(radiaal(v,w))-R)/r,z,0};
        V h{-R/r,drager.R==drager.r?S{}:wortel((r-R)*(r+R))/r*z.teken(),0};
        if (z.teken()<0) std::swap(l,h);
        return boog(l,h,[&](V t,V dt) {
            return omloop(x,y,[&](V u){return mon(u,t[0],t[1]);})*(t[0]*dt[1]-t[1]*dt[0]);
        },fijn);
    }
    if (f.lussen.size()!=2) throw NietOndersteund("onbekende torusbegrenzing");
    Id a=b.lussen[f.lussen[0]].begin,e=b.lussen[f.lussen[1]].begin;
    if (g.meridiaan) {
        auto richting=[&](Id h) {
            auto v=puntbij(h)-c;
            return V{(lengte(radiaal(v,w))-R)/r,in(v,w)/r,0};
        };
        // De boog volgt de materiaalgrens. mon verwerkt de normaalzin
        // al, dus neem hier de positieve hoekmaat van het kwadrantdeel.
        if (f.zin<0) std::swap(a,e);
        return boog(richting(a),richting(e),[&](V t,V dt) {
            return omloop(x,y,[&](V u){return mon(u,t[0],t[1]);})*(t[0]*dt[1]-t[1]*dt[0]);
        },fijn);
    }
    if (g.radialen.count(buur(a)) && g.radialen.count(buur(e))) {
        if (vlak(b.halfribben[a].tegen).zin>0) std::swap(a,e);
        auto u=een(radiaal(puntbij(a)-c,w)),v=een(radiaal(puntbij(e)-c,w));
        auto stuk=[&](V l,V h) {
            return boog(l,h,[&](V q,V dq){return heel(q)*in(w,kruis(q,dq));},fijn);
        };
        auto m=kruis(w,u);
        if (in(m,v).teken()<0)
            return omloop(x,y,heel)+stuk(v,u)*(-1);
        if (in(u,v).h<-.5) return stuk(u,m)+stuk(m,v);
        return stuk(u,v);
    }
    // Afronding van een volle cirkelrand. De evenaar ligt aan de
    // cilindermantel en een hoogte-extreem aan het sluitvlak.
    if (zijden[buur(a)].f.soort==Vorm::box) std::swap(a,e);
    if (zijden[buur(a)].f.soort!=Vorm::cyl || zijden[buur(e)].f.soort!=Vorm::box)
        throw NietOndersteund("onbekende raaklussen van torus");
    int i=(lengte(radiaal(puntbij(a)-c,w))-R).teken(),j=in(puntbij(e)-c,w).teken();
    if (!i || !j) throw NietOndersteund("onbepaald meridiaankwadrant");
    return boog(as(0),as(1),[&](V t,V dt) {
        return omloop(x,y,[&](V u){return mon(u,i*t[0],j*t[1]);})*(t[0]*dt[1]-t[1]*dt[0]);
    },fijn);
}

// Een volledige cirkel tussen twee evenwijdige profielgrenzen. Bij de
// kegel kan de as tussen beide lussen van dragerzin veranderen.
Som Kaart::zijde(const Vlak& f) const {
    auto& d=zijden.at(f.drager.definitie);
    auto veld=d.f;
    auto soort=veld.soort;
    if (soort==Vorm::torus) return torus(f,d);
    if (f.lussen.empty()) {
        if (soort!=Vorm::bol) throw NietOndersteund("ontbrekende randlus");
        return hele_bol(veld.p,veld.r,f.zin);
    }
    auto top=puntbij(b.lussen[f.lussen[0]].begin);
    if (soort==Vorm::box) veld.p=top;
    if (soort==Vorm::kegel) veld.k=veld.k*in(top-veld.p,veld.w).teken();
    Som s;
    if (soort==Vorm::bol) {
        V v{};
        for (auto l:f.lussen) {
            Id j=b.lussen[l].begin,h=j;
            do {
                v=v+(puntbij(h)-veld.p);
                // Een boltweelek kan slechts twee antipodale knopen
                // hebben. Neem ook het midden van de twee takken mee.
                if (auto t=vrij::kruispunt(b,b.halfribben[h].ribbe,.5)) {
                    V x{(*t)[0],(*t)[1],(*t)[2]};
                    v=v+((x-oorsprong)*(1/schaal)-veld.p);
                }
                h=volg(h);
            } while (h!=j);
        }
        veld.pool=nul(v)?as(0):een(v)*(-1);
    }
    for (Id l:f.lussen) {
        Id j=b.lussen[l].begin,h=j;
        auto& ander=zijden[buur(j)].f;
        bool cirkel=soort!=Vorm::box || ander.soort!=Vorm::box;
        Id n=0;
        do {
            cirkel=cirkel && buur(h)==buur(j);
            ++n; h=volg(h);
        } while (h!=j);
        if (cirkel && n==4) {
            V x=puntbij(j),y=puntbij(volg(j)),z=puntbij(volg(volg(j))),t=puntbij(volg(volg(volg(j))));
            V c=(x+z)*.5,u=x-c,v=y-c;
            if (nul((y+t)*.5-c) && !(in(u,u)-in(v,v)).teken() && !nul(kruis(u,v))) {
                auto w=een(kruis(u,v));
                bool dwars=true;
                for (auto* a:{&d.f,&ander})
                    if ((a->soort==Vorm::cyl || a->soort==Vorm::kegel) && !nul(kruis(a->w,w)))
                        dwars=false;
                if (dwars) {
                    if (soort==Vorm::bol) {
                        auto r=veld.r;
                        auto a=2*pi()*r*(r-in(c-veld.p,w));
                        s=s+rondveld(veld.p,veld.p,{},a,r);
                    }
                    // De eerste en de derde harmonische verdwijnen per
                    // diametraal paar, de tweede door de kwadrantstap.
                    auto v0=kruis(w,u);
                    for (auto q:{u,v0,u*(-1),v0*(-1)}) {
                        auto dx=kruis(w,q);
                        s=s+(soort==Vorm::bol ? rondveld(veld.p,c+q,dx,0,veld.r)
                                               : veld(c+q,dx))*(pi()*.5);
                    }
                    continue;
                }
            }
        }
        do { s=s+randstuk(veld,h); h=volg(h); } while (h!=j);
    }
    if (soort==Vorm::bol) {
        // De vrije pool bepaalt de ruimtehoek modulo 4π. Een begrensd
        // bolvlak met niet-lege rand heeft oppervlakte in (0,4πr²).
        auto vol=hele_bol(veld.p,veld.r,f.zin);
        for (std::size_t n=0;n<=f.lussen.size();++n) {
            if ((s.a*f.zin).teken()<0) s=s+vol;
            else if (((s.a-vol.a)*f.zin).teken()>0) s=s+vol*(-1);
            else break;
        }
    }
    return s;
}

Som Kaart::randstuk(const Veld& f,Id h) const {
    auto p=puntbij(h),q=puntbij(volg(h));
    auto& e=b.ribben[b.halfribben[h].ribbe];
    if (auto k=vrij::kruisboog(b,b.halfribben[h].ribbe))
        return dwarsboog(f,*k,e.heen==h);
    auto a=zijden[buur(h)].f;
    if (a.soort==Vorm::box) a.p=p;
    // Een paar cilinders met kruisende assen. De tak is gesplitst
    // waar één van beide wortels nul wordt.
    if (f.soort==Vorm::cyl && a.soort==Vorm::cyl && !nul(kruis(f.w,a.w))) {
        auto x=een(kruis(f.w,a.w)),y=kruis(f.w,x),z=kruis(a.w,x);
        auto l=in(x,p-f.p),r=in(x,q-f.p);
        auto v=in(y,p-f.p)+in(y,q-f.p),w=in(z,p-a.p)+in(z,q-a.p);
        if (!v.teken() || !w.teken()) throw NietOndersteund("onbepaalde tak van cilinderkruising");
        auto d=in(x,a.p-f.p),k=in(z,f.w);
        auto helft=[&](S u,S t) {
            auto dx=(t-u)*.5;
            auto breedte=[&](S s,S straal,S start,int zin) {
                auto c=(straal-start)*(straal+start),h0=-dx*(2*start+dx*s*s);
                S b,db;
                if (!c.teken()) {
                    auto m=wortel(h0);
                    b=s*m; db=m-dx*dx*s*s/m;
                } else {
                    b=wortel(c+s*s*h0); db=-2*dx*s*(start+dx*s*s)/b;
                }
                return std::pair{b*zin,db*zin};
            };
            return integraal([&](S s){
                auto [m,dm]=breedte(s,f.r,u,v.teken());
                auto [n,dn]=breedte(s,a.r,u-d,w.teken());
                auto X=f.p+x*(u+dx*s*s)+y*m,dX=x*(2*dx*s)+y*dm;
                return f(X+f.w*((n-in(z,X-a.p))/k),dX+f.w*((dn-in(z,dX))/k));
            },fijn);
        };
        return helft(l,r)+helft(r,l)*(-1);
    }
    if (f.soort==Vorm::bol || a.soort==Vorm::bol) {
        auto& bol=f.soort==Vorm::bol ? f:a;
        V c=bol.p;
        auto& ander=f.soort==Vorm::bol ? a:f;
        if (ander.soort==Vorm::box) c=c+ander.w*in(ander.w,p-c);
        else if (ander.soort==Vorm::bol && !g.dragers.empty()) {
            // De dwarsbogen op een bol liggen in een vlak loodrecht
            // op de verbindingslijn van het bolcentrum met de booras.
            for (auto& d:zijden) if (d.f.soort==Vorm::cyl) {
                auto ex=radiaal(d.f.p-c,d.f.w);
                if (!nul(ex) && !in(ex,p-q).teken()) {
                    c=c+ex*(in(ex,p-c)/in(ex,ex)); break;
                }
            }
        }
        auto r=lengte(p-c);
        return boog((p-c)*(1/r),(q-c)*(1/r),[&](V u,V v){return f(c+u*r,v*r);},fijn);
    }
    auto lijn=[&] {
        if (f.soort==Vorm::box) return driehoek(f.p,p,q,f.w);
        if (f.soort==Vorm::cyl) return Som{};
        return integraal([&](S t){return f(p+(q-p)*t,q-p);},fijn);
    };
    const auto& mantel=f.soort==Vorm::box ? a:f;
    if (mantel.soort==Vorm::box) return lijn();
    auto& vlakdeel=f.soort==Vorm::box ? f:a;
    if (mantel.soort==Vorm::torus) throw NietOndersteund("deelboog op torus");
    auto w=mantel.w,c=mantel.p;
    auto u=radiaal(p-c,w),v=radiaal(q-c,w);
    if (nul(u-v) || nul(u) || nul(v)) return lijn();
    if (vlakdeel.soort!=Vorm::box) {
        if (in(w,p-q).teken()) throw NietOndersteund("onbekende mantelnaad");
        auto m=c+w*in(w,p-c);
        auto r=lengte(u);
        return boog(een(u),een(v),[&](V t,V dt) {return f(m+t*r,dt*r);},fijn);
    }
    auto n=vlakdeel.w;
    if (!in(n,w).teken()) return lijn();
    auto k=mantel.k;
    if (mantel.soort==Vorm::kegel) k=(k.h<0?-k:k)*in(p-c,w).teken();
    return boog(een(u),een(v),[&](V t,V dt) {
        auto r=mantel.r;
        auto h0=in(n,w+t*k);
        auto z=in(n,p-c-t*r)/h0;
        auto dz=-(r+z*k)*in(n,dt)/h0;
        return f(c+t*(r+k*z)+w*z,dt*(r+k*z)+(w+t*k)*dz);
    },fijn);
}

bool oppervlak(S x,Breuk& resultaat) {
    auto g=bereik(x);
    auto l=rond_af(g.laag,g.noemer),h=rond_af(g.hoog,g.noemer);
    if (!std::isfinite(l) || l!=h) return false;
    resultaat={0,0,l,std::nextafter(rond_af(g.hoog-g.laag,g.noemer*2),INFINITY)};
    return true;
}

double met_fout(S x,double& fout) {
    if (!std::isfinite(x.norm())) throw NietOndersteund("onbegrensd moment");
    double y=x.teken() ? x.h:0;
    fout=(x-y).norm();
    return y;
}

Massameting bereken(const BRep& grens,const Breuk* volume) {
    if (grens.vlakken.empty()) return {};
    if (!grens.vrij) {
        BRep vrij;
        vrij.vrij=std::make_shared<Geo>();
        vrij::neem_grens_over(vrij,grens,{});
        return bereken(vrij,volume);
    }
    const auto& g=*grens.vrij;
    for (bool fijn:{false,true}) {
        Kaart kaart(grens,fijn);
        auto s=kaart.som();
        auto mm=1/(1000*getal(g.eenheid)),l=kaart.schaal*mm;
        Massameting m;
        if (!oppervlak(s.a*l*l,m.oppervlakte)) continue;
        if (!volume) return m;
        m.inhoud=*volume;
        if (s.v.teken()!=1) throw NietOndersteund("onbepaalde massa uit de randlussen");
        // De aparte inhoudsroute beslist de afronding van de inhoud.
        // De flux van de meting dient als onafhankelijke sluitcontrole.
        S v=s.v/3;
        auto y=volume->waarde();
        if ((v*l*l*l-y).norm()>std::abs(y)*1e-10+volume->fout)
            throw NietOndersteund("randmoment en inhoud verschillen");
        auto z=s.m*(1/(4*v));
        auto o=kaart.oorsprong;
        if (g.plaats) for (int j=0;j<3;++j)
            o[j]=o[j]+getal(algebra::Breuk(g.plaats->oorsprong[j],g.plaats->noemer));
        auto basis=g.draai?plaatsing(*g.draai,g.eenheid):Basis{};
        auto centrum=basis.wereld(o+z*kaart.schaal)*mm;
        std::array<V,3> q{};
        auto l5=l*l*l*l*l;
        for (int j=0;j<3;++j) {
            m.zwaartepunt[j]=met_fout(centrum[j],m.fout_zwaartepunt[j]);
            auto rij=basis.draai(s.q[j]*(S(1)/5)-z*(z[j]*v));
            for (int k=0;k<3;++k) q[k]=q[k]+rij*(basis.kolom[j][k]*l5);
        }
        for (int i=0;i<3;++i) for (int j=i;j<3;++j) {
            int k=(i+1)%3,t=(i+2)%3;
            auto x=i==j?q[k][k]+q[t][t]:-q[i][j];
            m.traagheid[i][j]=m.traagheid[j][i]=met_fout(x,m.fout_traagheid[i][j]);
            m.fout_traagheid[j][i]=m.fout_traagheid[i][j];
        }
        return m;
    }
    throw NietOndersteund("oppervlakte-interval beslist de afronding niet");
}
} // namespace meting

Massameting meet(const BRep& b) try {
    // Werk: 20 000 kwadraturen plus 4 000 per ribbe (de bank vraagt hoogstens 663 per ribbe, de golfbal 22 558 in
    // totaal). Een meting die verder deelt (een heel klein bolkapje bij een ribbe: honderdduizenden deelintervallen,
    // tientallen seconden) weigert zo binnen een seconde.
    vrij::rand::werk=0;
    vrij::rand::werk_grens=20000+4000*b.ribben.size();
    struct Terug { ~Terug() { vrij::rand::werk_grens=0; } } terug;
    auto volume=inhoud(b);
    auto m=meting::bereken(b,&volume);
    if (omgeving_gezet("WKERN_KWAD_TEL")) std::fprintf(stderr,"kwadraturen %zu\n",vrij::rand::werk);
    return m;
} catch (const vrij::rand::Splits&) { throw NietOndersteund("onbeslist momentinterval"); }
  catch (const NietOndersteund&) {
    if (omgeving_gezet("WKERN_KWAD_TEL")) std::fprintf(stderr,"kwadraturen %zu (geweigerd)\n",vrij::rand::werk);
    throw;
}

Breuk oppervlakte(const BRep& b) try {
    return meting::bereken(b,nullptr).oppervlakte;
} catch (const vrij::rand::Splits&) { throw NietOndersteund("onbeslist oppervlakte-interval"); }
} // namespace wkern
