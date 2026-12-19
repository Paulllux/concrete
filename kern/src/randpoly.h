#pragma once
// Veeltermen van graad ≤ 16 in de halve hoek: resultant, tekens en wortels met foutgrens.
#include "telprofiel.h"
#include "horner.h"
#include "schijf.h"
#include <array>
#include <algorithm>

namespace wkern::vrij::rand {
// Twee kwadratische beperkingen op een beschrijvende hebben coëfficiënten
// van graad vier in de halve hoek. Hun resultant heeft graad hoogstens 16.
struct P {
    std::array<S,17> c;
    int n=0;
    P(S v=0) { c[0]=v; }
    P(S a,S b,S d):n(2) { c[0]=a; c[1]=b; c[2]=d; }
    bool nul() const {
        for (int j=0;j<=n;++j) if (c[j].teken()) return false;
        return true;
    }
    S operator()(S t) const {
        S r=c[n];
        for (int j=n;j-->0;) r=r*t+c[j];
        return r;
    }
    int teken(S t,bool tellen=false) const {
        auto schijf=[](const S& x) {
            return algebra::horner::Schijf{x.h,abs(x.m)+abs(x.l)+x.e};
        };
        auto v=algebra::horner::teken(n,[&](int i){return schijf(c[i]);},schijf(t));
        if (v.teken) {
            if (tellen) {
                if (v.trap==algebra::horner::Trap::dubbel) WK_TEL(polynoom,dubbel);
                else WK_TEL(polynoom,horner);
            }
            return v.teken;
        }
        int z=(*this)(t).teken();
        if (tellen) {
            if (z) WK_TEL(polynoom,interval); else WK_TEL(polynoom,twijfel);
        }
        return z;
    }
    S af(S t) const {
        S r=c[n]*n;
        for (int j=n-1;j>0;--j) r=r*t+c[j]*j;
        return r;
    }
    P deel(S x) const {
        // Synthetische deling bij een bekende wortel.
        P p;
        p.n=n-1;
        p.c[n-1]=c[n];
        for (int j=n-1;j>0;--j) p.c[j-1]=c[j]+x*p.c[j];
        return p;
    }
    P afgeleide() const {
        P p;
        p.n=std::max(n-1,0);
        for (int j=1;j<=n;++j) p.c[j-1]=c[j]*j;
        return p;
    }
};
inline P operator+(P a,const P& b) {
    a.n=std::max(a.n,b.n);
    for (int i=0;i<=b.n;++i) a.c[i]=a.c[i]+b.c[i];
    return a;
}
inline P operator-(P a,const P& b) {
    a.n=std::max(a.n,b.n);
    for (int i=0;i<=b.n;++i) a.c[i]=a.c[i]-b.c[i];
    return a;
}
inline P operator*(const P& a,const P& b) {
    P r;
    r.n=a.n+b.n;
    if (r.n>16) throw std::logic_error("graad van de snijveelterm");
    for (int i=0;i<=a.n;++i) for (int j=0;j<=b.n;++j)
        r.c[i+j]=r.c[i+j]+a.c[i]*b.c[j];
    return r;
}
inline P operator*(P a,S b) {
    for (int i=0;i<=a.n;++i) a.c[i]=a.c[i]*b;
    return a;
}
using Rij=std::array<S,17>;
inline constexpr auto pascal=[]() {
    std::array<std::array<int,17>,17> rij{};
    for (int i=0;i<=16;++i) {
        rij[i][0]=rij[i][i]=1;
        for (int j=1;j<i;++j) rij[i][j]=rij[i-1][j-1]+rij[i-1][j];
    }
    return rij;
}();

// Tekens van (1+x)^n p((x-1)/(x+1)). Een Pascalstap verdubbelt
// hoogstens de voorgaande fout en voegt een veelvoud <= 2^k toe
// van de coëfficiëntfout. Een onbeslist teken geeft -1.
inline int bernsteinwissels(const P& p) {
    double m=0,e=0;
    for (int j=0;j<=p.n;++j) {
        const auto& c=p.c[j];
        const double f=abs(c.m)+abs(c.l)+c.e;
        if (!(abs(c.h)<=0x1p960 && f<=0x1p960)) return -1;
        m=std::max(m,abs(c.h));
        e=std::max(e,f);
    }
    const double grens=((p.n+1)<<p.n)*(2*e+0x1p-46*m)+0x1p-960;
    double rij[17]{};
    rij[0]=p.c[p.n].h;
    for (int k=1;k<=p.n;++k) {
        for (int j=k;j>=0;--j)
            rij[j]=((j?rij[j-1]:0)-rij[j])+p.c[p.n-k].h*pascal[k][j];
    }
    int wissels=0;
    for (int j=0;j<=p.n;++j) {
        if (!(abs(rij[j])>grens)) return -1;
        if (j && (rij[j]<0)!=(rij[j-1]<0)) ++wissels;
    }
    return wissels;
}
// Eén tekenovergang. Zoek eerst snel een benadering en sluit daarna
// de exacte wortel in met interval-Newton, onafhankelijk van de start.
inline bool enkel(const P& p,double a,double b,S& wortel) {
    double l=a,r=b,x=(a+b)*.5;
    const int z=p.teken(a,true);
    if (!z) return false;
    for (int k=0;k<32;++k) {
        double v=p.c[p.n].h,d=0;
        for (int j=p.n;j-->0;) { d=d*x+v; v=v*x+p.c[j].h; }
        if (abs(v)<=1e-14*abs(d)) break;
        if (v*z>0) l=x; else r=x;
        double y=x-v/d;
        x=y>l && y<r ? y:(l+r)*.5;
    }
    S q=x;
    // Dicht bij twee vrijwel gelijke wortels convergeert Newton
    // aanvankelijk lineair. Verklein ook daar de opdracht aan de
    // intervalstap voordat de twee knopen worden vergeleken.
    const auto af=p.afgeleide();
    for (int j=0;;++j) {
        auto d=af(q);
        if (!d.teken()) return false;
        auto v=p(q),t=v/d;
        if (j==16 || t.norm()<1e-30) {
            double rad=2*t.norm()+1e-43;
            auto ruim=q.ruim(rad);
            d=af(ruim);
            if (!d.teken() || (v/d).norm()>=rad || q.h<a || q.h>b) return false;
            wortel=ruim;
            return true;
        }
        q=(q-t).midden();
    }
}

template<class F> void verdeel(const P& p,Rij rij,double l,double r,int diepte,F& geef) {
    int vorig=0,wissels=0;
    bool twijfel=false;
    for (int j=0;j<=p.n;++j) {
        int z=rij[j].teken();
        if (!z) { twijfel=true; continue; }
        if (vorig && vorig!=z) ++wissels;
        vorig=z;
    }
    if (!vorig) throw Splits{};
    if (twijfel) {
        auto eind=[&](S t) {
            auto d=p.af(t);
            if (d.teken()) {
                auto v=p(t);
                double rad=2*(v/d).norm()+1e-43;
                S x=t.ruim(rad);
                auto helling=p.af(x);
                if (!helling.teken() || (v/helling).norm()>=rad) throw Splits{};
                geef(x);
            } else geef(t);
        };
        if (!rij[0].teken()) eind(l);
        if (!rij[p.n].teken()) eind(r);
    }
    if (!wissels) return;
    S w;
    if (!twijfel && wissels==1 && enkel(p,l,r,w)) { geef(w); return; }
    // Rond een dubbel nulpunt kunnen twee tekenwissels overblijven
    // tot na de laatste deelbare binary64-grens. Een strikt monotone
    // afgeleide heeft daar slechts één extremum. Taylor begrenst de
    // afstand van beide mogelijke wortels tot dat extremum.
    if (wissels==2 && diepte>=12) {
        auto d=p.afgeleide();
        auto tweede=d.af(S((l+r)*.5).ruim(r-l));
        if (tweede.teken() && d.teken(l)*d.teken(r)<0 && enkel(d,l,r,w)) {
            auto v=p(w);
            if (!v.teken()) {
                geef(w.ruim(boven(std::sqrt(2*v.norm()/tweede.marge()))));
                return;
            }
        }
    }
    if (diepte>54) throw Splits{};
    Rij rechts;
    rechts[p.n]=rij[p.n];
    for (int i=1;i<=p.n;++i) {
        for (int j=p.n;j>=i;--j) rij[j]=(rij[j]+rij[j-1])*.5;
        rechts[p.n-i]=rij[p.n];
    }
    double m=(l+r)*.5;
    verdeel(p,rij,l,m,diepte+1,geef);
    verdeel(p,rechts,m,r,diepte+1,geef);
}

template<class F> void nulpunten(const P& p,F geef) {
    WK_TIJD(wortels);
    if (p.n==0 || p.nul()) return;
    const int aantal=bernsteinwissels(p);
    if (!aantal) return;
    S w;
    if (aantal==1 && enkel(p,-1,1,w)) { geef(w); return; }
    // Horner van (1+x)^n p((x-1)/(x+1)), dan naar Bernstein op [-1,1].
    Rij rij;
    rij[0]=p.c[p.n];
    for (int k=1;k<=p.n;++k) {
        for (int j=k;j>=0;--j) rij[j]=(j?rij[j-1]:S{})-rij[j]+p.c[p.n-k]*pascal[k][j];
    }
    for (int j=1;j<p.n;++j) rij[j]=rij[j]/pascal[p.n][j];
    verdeel(p,rij,-1,1,0,geef);
}
}
