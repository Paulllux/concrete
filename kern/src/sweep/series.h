#pragma once
// A smooth vector function of one variable as a row of Chebyshev interpolants, each of the same degree on its own piece.
// Trefethen, Approximation Theory and Approximation Practice (2013), ch. 2-4 (interpolation in Chebyshev points), ch. 3
// (Clenshaw); the error is measured between the nodes, not estimated.
#include "core/instr.h"
#include "core/lanes.h"
#include "core/libm.h"
#include "core/types.h"
#include <algorithm>
#include <array>
#include <map>
#include <string>
#include <vector>

namespace wkern::body_sweep {
// The points cos(pi k / n), k = 0 .. n, on [0, 1], and the coefficients of the interpolant through values there.
struct Chebyshev {
    int n;
    std::vector<double> x;                  // from 0 to 1
    std::vector<double> m;                  // m[k * (n + 1) + j]: share of value j in coefficient k
    explicit Chebyshev(int n_):n(n_) {
        const double pi=3.14159265358979323846;
        for (int j=0;j<=n;++j) x.push_back(j==0?0:j==n?1:.5-.5*dmath::cos(pi*j/n));
        for (int k=0;k<=n;++k) for (int j=0;j<=n;++j) {
            const double w=(j==0 || j==n?.5:1)*(k==0 || k==n?.5:1)*2/n;
            m.push_back(w*dmath::cos(pi*((k*(n-j))%(2*n))/n));   // node j lies at cos(pi (n - j) / n) in [-1, 1]
        }
    }
    static const Chebyshev& of(int n);      // computed once per thread
};
inline const Chebyshev& Chebyshev::of(int n) {
    thread_local std::map<int,Chebyshev> known;
    const auto it=known.find(n);
    return it!=known.end()?it->second:known.emplace(n,Chebyshev(n)).first->second;
}
// Value and derivative with respect to z in [-1, 1] of sum c_k T_k(z); c(k, d) is component d.
// All components side by side: each waits for its own previous step, so together they take hardly longer than one.
template<int D,class C> void clenshaw(const C& c,int n,double z,std::array<double,D>& f,std::array<double,D>* df) {
    using lanes::Two;
    constexpr int L=(D+1)/2;                                // pairs; an odd last component stands in both lanes
    const auto at=[&](int k,int l) { return Two(c(k,2*l),c(k,std::min(2*l+1,D-1))); };
    const Two twice=2*z,once=z,two=2.;
    std::array<Two,std::size_t(L)> b1,b2,e1,e2;
    for (int k=n;k>0;--k) for (std::size_t l=0;l<std::size_t(L);++l) {
        if (df) { const Two e=twice*e1[l]-e2[l]+two*b1[l]; e2[l]=e1[l]; e1[l]=e; }
        const Two b=twice*b1[l]-b2[l]+at(k,int(l));
        b2[l]=b1[l]; b1[l]=b;
    }
    const auto put=[](std::array<double,D>& to,std::size_t l,Two x) { to[2*l]=x.low(); if (2*l+1<std::size_t(D)) to[2*l+1]=x.high(); };
    for (std::size_t l=0;l<std::size_t(L);++l) {
        put(f,l,once*b1[l]-b2[l]+at(0,int(l)));
        if (df) put(*df,l,b1[l]+once*e1[l]-e2[l]);
    }
}

template<int D> class Series {
public:
    using Value=std::array<double,D>;
    std::vector<double> cut;                 // piece i covers [cut[i], cut[i + 1]]
    double error=0;                          // largest measured deviation
    // Pieces between the given cuts are halved until the deviation is at most tol; pieces shorter than `least` of the whole may
    // keep a deviation up to `loose` (the function itself has small kinks there), beyond that it is refused.
    template<class F> static Series fit(const F& f,const std::vector<double>& cuts,double tol,double loose,const char* what) {
        Series s;
        s.cut.push_back(cuts.front());
        for (std::size_t i=0;i+1<cuts.size();++i) s.piece(f,cuts[i],cuts[i+1],tol,loose,0,what,{});
        return s;
    }
    Value operator()(double t) const { Value v; at(t,v,nullptr); return v; }
    // Component d becomes k times itself plus shift.
    void scale(std::size_t d,double k,double shift) {
        for (std::size_t i=0;i<c.size();++i) c[i][d]=c[i][d]*k+(i%std::size_t(n+1)?0:shift);
    }
    void operator()(double t,Value& v,Value& d) const { at(t,v,&d); }
    // Only the pieces between the cuts lo and hi, continued past them: at a kink this is the side of [lo, hi].
    void operator()(double t,double lo,double hi,Value& v,Value& d) const {
        const auto a=std::lower_bound(cut.begin(),cut.end(),lo),b=std::lower_bound(a,cut.end(),hi);
        at(t,v,&d,std::size_t(a-cut.begin())+1,std::size_t(b-cut.begin()));
    }
private:
    static constexpr int n=12;
    std::vector<Value> c;                    // n + 1 per piece
    void at(double t,Value& v,Value* d,std::size_t first=1,std::size_t last=~std::size_t(0)) const {
        std::size_t i=std::size_t(std::upper_bound(cut.begin(),cut.end(),t)-cut.begin());
        i=std::min(std::max(i,first),std::min(last,cut.size()-1))-1;
        const double h=.5*(cut[i+1]-cut[i]),z=(t-cut[i])/h-1;
        const Value* a=&c[i*std::size_t(n+1)];
        clenshaw<D>([&](int k,int q) { return a[k][std::size_t(q)]; },n,z,v,d);
        if (d) for (auto& q:*d) q/=h;
    }
    struct Known { double t=0; Value v{}; bool is=false; };
    // known: values of f at the ends of the piece, from the piece that it is a half of.
    template<class F> void piece(const F& f,double a,double b,double tol,double loose,int depth,const char* what,const std::array<Known,2>& known) {
        const auto& C=Chebyshev::of(n);
        std::array<Value,std::size_t(n+1)> y;
        std::array<double,std::size_t(n+1)> x;
        for (int j=0;j<=n;++j) {
            const double t=x[std::size_t(j)]=a+(b-a)*C.x[std::size_t(j)];
            const Known& k=known[j<n?0:1];
            y[std::size_t(j)]=k.is && k.t==t?k.v:f(t);
        }
        const std::size_t start=c.size();
        for (int k=0;k<=n;++k) {
            Value s{};
            for (int j=0;j<=n;++j) for (int d=0;d<D;++d) s[std::size_t(d)]+=C.m[std::size_t(k*(n+1)+j)]*y[std::size_t(j)][std::size_t(d)];
            c.push_back(s);
        }
        cut.push_back(b);
        double worst=0;
        for (int j=0;j<n && !(worst>loose);j+=(j==0 || j==n-2?1:2)) {
            const double t=a+(b-a)*.5*(C.x[std::size_t(j)]+C.x[std::size_t(j)+1]);
            const Value v=f(t),w=(*this)(t);
            for (int d=0;d<D;++d) worst=std::max(worst,instr::abs(v[std::size_t(d)]-w[std::size_t(d)]));
        }
        // A smooth curve with a sharp turn converges once its pieces are smaller than that turn; a kink never does. So `loose` counts up to a
        // depth of 12 only, and beyond it nothing but `tol`.
        if (worst<=tol || (depth>=8 && depth<=12 && worst<=loose)) { error=std::max(error,worst); return; }
        if (depth>=24) throw Unsupported(what+(": off by "+std::to_string(worst*1e9)+"e-9 between "+std::to_string(a)+" and "+std::to_string(b)));
        c.resize(start);
        cut.pop_back();
        const double m=.5*(a+b);
        const Known low{x[0],y[0],true},half{x[std::size_t(n/2)],y[std::size_t(n/2)],true},high{x[std::size_t(n)],y[std::size_t(n)],true};
        piece(f,a,m,tol,loose,depth+1,what,{low,half});
        piece(f,m,b,tol,loose,depth+1,what,{half,high});
    }
};
}
