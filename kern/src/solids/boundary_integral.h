#pragma once
// Boundary integrals with guaranteed error: Gauss quadrature with a Chebyshev bound and adaptive halving.
#include "solids/cut_chart.h"
#include <type_traits>

namespace wkern::freeform::boundary {
#include "solids/gauss24.inc"

// Work of the measurement (number of quadratures over subintervals), over all boundary integrals of one
// measurement (measure()): a fixed bound turns a measurement that keeps splitting forever (a very small piece
// of edge) into a quick refusal. Counts deterministically (no clock). work_bound 0: no bound.
inline thread_local std::size_t work=0,work_bound=0;
inline void count_work() {
    if (work_bound && ++work>work_bound) throw Unsupported("too much work in the boundary integral (a very small piece of edge)");
    if (!work_bound) ++work;
}

// The Bernstein ellipse with parameter 3.5 lies inside the disk |z|<=2. So the Chebyshev coefficients are <= 2
// M/3.5^j. The integral and the positive quadrature both have norm 2 and agree up to degree 2N-1. The full tail
// also goes into the returned bound. On a rounding doubt we use |z|<=4 and rho=7.5. The interval middle also
// stays enclosed with more than 52 halvings.
template<class F> auto quadrature(const F& f,bool fine,S middle,double h,int depth) {
    count_work();
    double M=f(middle.ample((fine?4:2)*h)).norm();
    if (!std::isfinite(M) || (M>64 && depth<7)) throw Split{};
    decltype(f(middle)) sum;
    for (auto& ab:gauss_rule) {
        S d=ab[0]*h;
        sum=sum+(f(middle+d)+f(middle-d))*ab[1];
    }
    return sum.ample(M*(fine?0x1p-135:0x1p-82))*h;
}

template<class F> auto integral(const F& f,bool fine,S middle=.5,double h=.5,int depth=0) -> decltype(f(middle)) {
    if constexpr (std::is_same_v<decltype(f(middle)),S>) {
        try { return quadrature(f,fine,middle,h,depth); }
        catch (const Split&) {
            if (depth>=70) throw Unsupported("undecided boundary integral");
            auto left=integral(f,fine,middle-h*.5,h*.5,depth+1);
            return left+integral(f,fine,middle+h*.5,h*.5,depth+1);
        }
    } else {
        // In the joint moment integrals one recursion level can hold dozens of vectors. Keep only the
        // subintervals.
        struct Cell { S m; double r; int n; };
        std::vector<Cell> stack{{middle,h,depth}};
        decltype(f(middle)) out;
        std::size_t count=0;
        while (!stack.empty()) {
            auto [m,r,n]=stack.back();
            stack.pop_back();
            if (++count>32768) throw Unsupported("too many part loops in the boundary integral");
            try { out=out+quadrature(f,fine,m,r,n); }
            catch (const Split&) {
                if (n>=70) throw Unsupported("undecided boundary integral");
                stack.push_back({m+r*.5,r*.5,n+1});
                stack.push_back({m-r*.5,r*.5,n+1});
            }
        }
        return out;
    }
}

template<class F> auto along(const F& contribution,const Arc& e,Bound l,Bound r,bool fine,int direction=1) -> decltype(contribution(V{},V{})) {
    if (l.times && r.times) {
        Bound mid{(l.t+r.t)*.5};
        return along(contribution,e,l,mid,fine,direction)+along(contribution,e,mid,r,fine,direction);
    }
    bool around=r.times;
    if (around) std::swap(l,r);
    auto& t=*e.branch;
    auto& a=t.chart;
    auto delta=r.t-l.t;
    P q=l.times?t.disc.part(l.t):t.disc;
    bool is_double=l.times && !q(l.t).sign();
    if (is_double) q=q.part(l.t);
    // The derivatives do not change during the quadrature. Form the coefficients once for all intervals of this
    // arc.
    const auto dq=q.derivative();
    const auto& g=t.f;
    const auto da=g.a.derivative(),db0=g.b.derivative(),dc=g.c.derivative();
    const auto dd0=a.d.derivative();
    VecP dp,dv;
    for (int j=0;j<3;++j) {
        dp[j]=a.p[j].derivative();
        if (t.height) dv[j]=a.v[j].derivative();
    }
    auto f=[&](S u) {
        S x=l.t+delta*(l.times?u*u:u);
        S dx=l.times?2*delta*u:delta;
        S y,dy;
        if (t.height) {
            S w,dw;
            if (!t.linear) {
                if (is_double) {
                    auto s=root(q(x));
                    auto d=delta.h<0?-delta:delta;
                    w=s*u*u*d;
                    dw=d*(2*s*u+u*u*dq(x)*dx/(2*s));
                } else if (l.times) {
                    auto s=root(q(x)*delta);
                    w=s*u;
                    dw=s+u*delta*dq(x)*dx/(2*s);
                } else {
                    w=root(q(x)); dw=dq(x)*dx/(2*w);
                }
            }
            S b=g.b(x),db=db0(x)*dx;
            if (t.linear) {
                S d=2*b;
                y=-g.c(x)/d;
                dy=-(dc(x)*dx+2*y*db)/d;
            } else {
                S d=b+w*e.z;
                if (d.margin()>0 && (b.h*e.z>=0 || !g.a(x).sign())) {
                    y=-g.c(x)/d;
                    dy=-(dc(x)*dx+y*(db+dw*e.z))/d;
                } else {
                    auto denominator=g.a(x);
                    y=(w*e.z-b)/denominator;
                    dy=(dw*e.z-db-y*da(x)*dx)/denominator;
                }
            }
        }
        auto inv=1/a.d(x),dd=dd0(x)*dx;
        V p,v;
        for (int j=0;j<3;++j) {
            if (t.height) {
                auto h=a.v[j](x);
                p[j]=(a.p[j](x)+h*y)*inv;
                v[j]=((dp[j](x)+dv[j](x)*y)*dx+h*dy-dd*p[j])*inv;
            } else {
                p[j]=a.p[j](x)*inv;
                v[j]=(dp[j](x)*dx-dd*p[j])*inv;
            }
        }
        return contribution(p,v);
    };
    return integral(f,fine)*(around?-direction:direction);
}
}
