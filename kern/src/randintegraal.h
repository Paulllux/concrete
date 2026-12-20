#pragma once
// Randintegralen met gegarandeerde fout: Gausskwadratuur met Chebyshevgrens en adaptieve halvering.
#include "snijkaart.h"
#include <type_traits>

namespace wkern::vrij::rand {
#include "gauss.inc"

// Werk van de meting (aantal kwadraturen over deelintervallen), over alle randintegralen van één meting (meet()):
// een vaste grens maakt van een meting die eindeloos blijft delen (een heel klein stuk rand) een snelle weigering.
// Telt deterministisch (geen klok). grens 0: geen grens.
inline thread_local std::size_t werk=0,werk_grens=0;
inline void tel_werk() {
    if (werk_grens && ++werk>werk_grens) throw NietOndersteund("te veel werk in de randintegraal (een heel klein stuk rand)");
    if (!werk_grens) ++werk;
}

// De Bernstein-ellips met parameter 3,5 ligt binnen de schijf |z|<=2.
// De Chebyshev-coëfficiënten zijn dus <=2 M/3,5^j. De integraal en
// de positieve kwadratuur hebben beide norm 2 en komen overeen t/m
// graad 2N-1. Ook de volledige staart gaat in de geretourneerde grens.
// Bij een afrondtwijfel gebruiken we |z|<=4 en rho=7,5. Ook het
// intervalmidden blijft ingesloten bij meer dan 52 halveringen.
template<class F> auto kwadratuur(const F& f,bool fijn,S midden,double h,int diepte) {
    tel_werk();
    double M=f(midden.ruim((fijn?4:2)*h)).norm();
    if (!std::isfinite(M) || (M>64 && diepte<7)) throw Splits{};
    decltype(f(midden)) som;
    for (auto& ab:regel) {
        S d=ab[0]*h;
        som=som+(f(midden+d)+f(midden-d))*ab[1];
    }
    return som.ruim(M*(fijn?0x1p-135:0x1p-82))*h;
}

template<class F> auto integraal(const F& f,bool fijn,S midden=.5,double h=.5,int diepte=0) -> decltype(f(midden)) {
    if constexpr (std::is_same_v<decltype(f(midden)),S>) {
        try { return kwadratuur(f,fijn,midden,h,diepte); }
        catch (const Splits&) {
            if (diepte>=70) throw NietOndersteund("onbesliste randintegraal");
            auto links=integraal(f,fijn,midden-h*.5,h*.5,diepte+1);
            return links+integraal(f,fijn,midden+h*.5,h*.5,diepte+1);
        }
    } else {
        // Bij de gezamenlijke momentintegralen kan één recursieniveau
        // tientallen vectoren bevatten. Bewaar alleen de deelintervallen.
        struct Vak { S m; double r; int n; };
        std::vector<Vak> stapel{{midden,h,diepte}};
        decltype(f(midden)) uit;
        std::size_t aantal=0;
        while (!stapel.empty()) {
            auto [m,r,n]=stapel.back();
            stapel.pop_back();
            if (++aantal>32768) throw NietOndersteund("te veel deellussen in de randintegraal");
            try { uit=uit+kwadratuur(f,fijn,m,r,n); }
            catch (const Splits&) {
                if (n>=70) throw NietOndersteund("onbesliste randintegraal");
                stapel.push_back({m+r*.5,r*.5,n+1});
                stapel.push_back({m-r*.5,r*.5,n+1});
            }
        }
        return uit;
    }
}

template<class F> auto langs(const F& bijdrage,const Boog& e,Grens l,Grens r,bool fijn,int richting=1) -> decltype(bijdrage(V{},V{})) {
    if (l.keer && r.keer) {
        Grens mid{(l.t+r.t)*.5};
        return langs(bijdrage,e,l,mid,fijn,richting)+langs(bijdrage,e,mid,r,fijn,richting);
    }
    bool om=r.keer;
    if (om) std::swap(l,r);
    auto& t=*e.tak;
    auto& a=t.kaart;
    auto delta=r.t-l.t;
    P q=l.keer?t.disc.deel(l.t):t.disc;
    bool dubbel=l.keer && !q(l.t).teken();
    if (dubbel) q=q.deel(l.t);
    // De afgeleiden veranderen niet tijdens de kwadratuur. Vorm de
    // coëfficiënten één keer voor alle intervallen van deze boog.
    const auto dq=q.afgeleide();
    const auto& g=t.f;
    const auto da=g.a.afgeleide(),db0=g.b.afgeleide(),dc=g.c.afgeleide();
    const auto dd0=a.d.afgeleide();
    VecP dp,dv;
    for (int j=0;j<3;++j) {
        dp[j]=a.p[j].afgeleide();
        if (t.hoogte) dv[j]=a.v[j].afgeleide();
    }
    auto f=[&](S u) {
        S x=l.t+delta*(l.keer?u*u:u);
        S dx=l.keer?2*delta*u:delta;
        S y,dy;
        if (t.hoogte) {
            S w,dw;
            if (!t.lineair) {
                if (dubbel) {
                    auto s=wortel(q(x));
                    auto d=delta.h<0?-delta:delta;
                    w=s*u*u*d;
                    dw=d*(2*s*u+u*u*dq(x)*dx/(2*s));
                } else if (l.keer) {
                    auto s=wortel(q(x)*delta);
                    w=s*u;
                    dw=s+u*delta*dq(x)*dx/(2*s);
                } else {
                    w=wortel(q(x)); dw=dq(x)*dx/(2*w);
                }
            }
            S b=g.b(x),db=db0(x)*dx;
            if (t.lineair) {
                S d=2*b;
                y=-g.c(x)/d;
                dy=-(dc(x)*dx+2*y*db)/d;
            } else {
                S d=b+w*e.z;
                if (d.marge()>0 && (b.h*e.z>=0 || !g.a(x).teken())) {
                    y=-g.c(x)/d;
                    dy=-(dc(x)*dx+y*(db+dw*e.z))/d;
                } else {
                    auto noemer=g.a(x);
                    y=(w*e.z-b)/noemer;
                    dy=(dw*e.z-db-y*da(x)*dx)/noemer;
                }
            }
        }
        auto inv=1/a.d(x),dd=dd0(x)*dx;
        V p,v;
        for (int j=0;j<3;++j) {
            if (t.hoogte) {
                auto h=a.v[j](x);
                p[j]=(a.p[j](x)+h*y)*inv;
                v[j]=((dp[j](x)+dv[j](x)*y)*dx+h*dy-dd*p[j])*inv;
            } else {
                p[j]=a.p[j](x)*inv;
                v[j]=(dp[j](x)*dx-dd*p[j])*inv;
            }
        }
        return bijdrage(p,v);
    };
    return integraal(f,fijn)*(om?-richting:richting);
}
}
