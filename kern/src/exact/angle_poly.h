#pragma once
// Polynomials of degree ≤ 16 in the half angle: resultant, signs and roots with error bound.
#include "telprofiel.h"
#include "horner.h"
#include "exact/disk.h"
#include <array>
#include <algorithm>

namespace wkern::freeform::boundary {
// Two quadratic constraints on a ruling have coefficients of degree four in the half angle. Their resultant has
// degree at most 16.
struct P {
    std::array<S,17> c;
    int n=0;
    P(S v=0) { c[0]=v; }
    P(S a,S b,S d):n(2) { c[0]=a; c[1]=b; c[2]=d; }
    bool zero() const {
        for (int j=0;j<=n;++j) if (c[j].sign()) return false;
        return true;
    }
    S operator()(S t) const {
        S r=c[n];
        for (int j=n;j-->0;) r=r*t+c[j];
        return r;
    }
    int sign(S t,bool counts=false) const {
        auto disk=[](const S& x) {
            return algebra::horner::Disk{x.h,abs(x.m)+abs(x.l)+x.e};
        };
        auto v=algebra::horner::sign(n,[&](int i){return disk(c[i]);},disk(t));
        if (v.sign) {
            if (counts) {
                if (v.stage==algebra::horner::Stage::is_double) WK_COUNT(poly,is_double);
                else WK_COUNT(poly,horner);
            }
            return v.sign;
        }
        int z=(*this)(t).sign();
        if (counts) {
            if (z) WK_COUNT(poly,interval); else WK_COUNT(poly,doubt);
        }
        return z;
    }
    S off(S t) const {
        S r=c[n]*n;
        for (int j=n-1;j>0;--j) r=r*t+c[j]*j;
        return r;
    }
    P part(S x) const {
        // Synthetic division at a known root.
        P p;
        p.n=n-1;
        p.c[n-1]=c[n];
        for (int j=n-1;j>0;--j) p.c[j-1]=c[j]+x*p.c[j];
        return p;
    }
    P derivative() const {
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
    if (r.n>16) throw std::logic_error("degree of the intersection polynomial");
    for (int i=0;i<=a.n;++i) for (int j=0;j<=b.n;++j)
        r.c[i+j]=r.c[i+j]+a.c[i]*b.c[j];
    return r;
}
inline P operator*(P a,S b) {
    for (int i=0;i<=a.n;++i) a.c[i]=a.c[i]*b;
    return a;
}
using Row=std::array<S,17>;
inline constexpr auto pascal=[]() {
    std::array<std::array<int,17>,17> row{};
    for (int i=0;i<=16;++i) {
        row[i][0]=row[i][i]=1;
        for (int j=1;j<i;++j) row[i][j]=row[i-1][j-1]+row[i-1][j];
    }
    return row;
}();

// Signs of (1+x)^n p((x-1)/(x+1)). A Pascal step at most doubles the previous error and adds a multiple <= 2^k
// of the coefficient error. An undecided sign gives -1.
inline int bernstein_swaps(const P& p) {
    double m=0,e=0;
    for (int j=0;j<=p.n;++j) {
        const auto& c=p.c[j];
        const double f=abs(c.m)+abs(c.l)+c.e;
        if (!(abs(c.h)<=0x1p960 && f<=0x1p960)) return -1;
        m=std::max(m,abs(c.h));
        e=std::max(e,f);
    }
    const double bound=((p.n+1)<<p.n)*(2*e+0x1p-46*m)+0x1p-960;
    double row[17]{};
    row[0]=p.c[p.n].h;
    for (int k=1;k<=p.n;++k) {
        for (int j=k;j>=0;--j)
            row[j]=((j?row[j-1]:0)-row[j])+p.c[p.n-k].h*pascal[k][j];
    }
    int swaps=0;
    for (int j=0;j<=p.n;++j) {
        if (!(abs(row[j])>bound)) return -1;
        if (j && (row[j]<0)!=(row[j-1]<0)) ++swaps;
    }
    return swaps;
}
// One sign change. First find an approximation quickly, then enclose the exact root with interval Newton,
// independent of the start.
inline bool single(const P& p,double a,double b,S& root) {
    double l=a,r=b,x=(a+b)*.5;
    const int z=p.sign(a,true);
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
    // Close to two nearly equal roots Newton converges linearly at first. There too, shrink the interval step's
    // request before the two nodes are compared.
    const auto off=p.derivative();
    for (int j=0;;++j) {
        auto d=off(q);
        if (!d.sign()) return false;
        auto v=p(q),t=v/d;
        if (j==16 || t.norm()<1e-30) {
            double rad=2*t.norm()+1e-43;
            auto ample=q.ample(rad);
            d=off(ample);
            if (!d.sign() || (v/d).norm()>=rad || q.h<a || q.h>b) return false;
            root=ample;
            return true;
        }
        q=(q-t).middle();
    }
}

template<class F> void divide(const P& p,Row row,double l,double r,int depth,F& give) {
    int prior=0,swaps=0;
    bool doubt=false;
    for (int j=0;j<=p.n;++j) {
        int z=row[j].sign();
        if (!z) { doubt=true; continue; }
        if (prior && prior!=z) ++swaps;
        prior=z;
    }
    if (!prior) throw Split{};
    if (doubt) {
        auto end=[&](S t) {
            auto d=p.off(t);
            if (d.sign()) {
                auto v=p(t);
                double rad=2*(v/d).norm()+1e-43;
                S x=t.ample(rad);
                auto slope=p.off(x);
                if (!slope.sign() || (v/slope).norm()>=rad) throw Split{};
                give(x);
            } else give(t);
        };
        if (!row[0].sign()) end(l);
        if (!row[p.n].sign()) end(r);
    }
    if (!swaps) return;
    S w;
    if (!doubt && swaps==1 && single(p,l,r,w)) { give(w); return; }
    // Around a double zero two sign changes can remain until after the last divisible binary64 bound. A
    // strictly monotone derivative has only one extremum there. Taylor bounds the distance of both possible
    // roots to that extremum.
    if (swaps==2 && depth>=12) {
        auto d=p.derivative();
        auto second=d.off(S((l+r)*.5).ample(r-l));
        if (second.sign() && d.sign(l)*d.sign(r)<0 && single(d,l,r,w)) {
            auto v=p(w);
            if (!v.sign()) {
                give(w.ample(upper(std::sqrt(2*v.norm()/second.margin()))));
                return;
            }
        }
    }
    if (depth>54) throw Split{};
    Row right;
    right[p.n]=row[p.n];
    for (int i=1;i<=p.n;++i) {
        for (int j=p.n;j>=i;--j) row[j]=(row[j]+row[j-1])*.5;
        right[p.n-i]=row[p.n];
    }
    double m=(l+r)*.5;
    divide(p,row,l,m,depth+1,give);
    divide(p,right,m,r,depth+1,give);
}

template<class F> void zeros(const P& p,F give) {
    WK_TIME(roots);
    if (p.n==0 || p.zero()) return;
    const int count=bernstein_swaps(p);
    if (!count) return;
    S w;
    if (count==1 && single(p,-1,1,w)) { give(w); return; }
    // Horner of (1+x)^n p((x-1)/(x+1)), then to Bernstein on [-1,1].
    Row row;
    row[0]=p.c[p.n];
    for (int k=1;k<=p.n;++k) {
        for (int j=k;j>=0;--j) row[j]=(j?row[j-1]:S{})-row[j]+p.c[p.n-k]*pascal[k][j];
    }
    for (int j=1;j<p.n;++j) row[j]=row[j]/pascal[p.n][j];
    divide(p,row,-1,1,0,give);
}
}
