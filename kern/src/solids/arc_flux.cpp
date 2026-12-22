// Flux and product integrals along the intersection arcs of two cylinders, with proven bounds.
#include "solids/arc_flux.h"
#include "solids/disk_integrals.h"

#include <algorithm>
#include <stdexcept>

namespace wkern::freeform {
namespace {

using Z = algebra::BigInt;
using V = algebra::volume::Three;
using G = algebra::volume::Bounds;
using I = algebra::volume::Series;

V integer(const algebra::Vector& a) { return {a[0],a[1],a[2]}; }
Z in(const V& a,const V& b) { return a[0]*b[0]+a[1]*b[1]+a[2]*b[2]; }
Z small(const Z& a,const Z& b) { return compare(a,b)<0 ? a:b; }
Z large(const Z& a,const Z& b) { return compare(a,b)>0 ? a:b; }
I minimum(I a,const I& b) {
    a.c[0].l=small(a.c[0].l,b.c[0].l);
    a.c[0].h=small(a.c[0].h,b.c[0].h);
    return a;
}
I maximum(I a,const I& b) {
    a.c[0].l=large(a.c[0].l,b.c[0].l);
    a.c[0].h=large(a.c[0].h,b.c[0].h);
    return a;
}
I positive(I a) {
    if (a.c[0].h.sign()<0) throw std::invalid_argument("arc outside cylinder");
    if (a.c[0].l.sign()<0) a.c[0].l=0;
    return a;
}

// Integral of sqrt(u(u+p)) for u from 0 to 1. Use in turn atanh(1/z) = 2 atanh(1/(z+sqrt(z²-1))) and the
// positive power series.
I first_moment(const I& p,const I& w) {
    if (p.c[0].l.sign()<=0) {
        // u <= sqrt(u(u+p)) <= u+p/2, also at a double zero.
        auto x=p.constant(1)/2;
        x.c[0].h+=(p.c[0].h+1).right_floor(1);
        return x;
    }
    auto z=w+root(p);
    Z factor=2;
    while (compare(z.c[0].l,Z(3).shift(p.bits))<0) {
        z=z+root(positive(z*z-1));
        factor=factor*2;
    }
    auto term=1/z, q=term*term, sum=term;
    for (Z j=3; ; j+=2) {
        term=term*q;
        if (compare(term.c[0].h,2)<=0) {
            sum.c[0].h+=2*term.c[0].h;
            break;
        }
        sum=sum+term/j;
    }
    return ((2+p)*w-p*p*factor*sum)/4;
}

// Between a zero of the quartic and a point in the near half overlap. Measure t toward the interior. The
// integral is
//   ∫_0^T sqrt(t(t+A)(B-t)(C-t)) dt, 0 <= A, 0 < T <= B/2 <= C/2.
// After t=T u, g²=F=(1-Tu/B)(1-Tu/C) remains, with an extra factor (1+Tu/A) if A is large enough. The remaining
// root is integrated per monomial.
I tail(I T,I A,I B,I C,const Z& Rr,std::size_t bits) {
    T=positive(T); A=positive(A);
    auto raw=[&]() {
        auto upper_bound=T*Rr;
        upper_bound.c[0].l=0;
        return upper_bound;
    };
    if (T.c[0].l.sign()<=0 || B.c[0].l.sign()<=0) return raw();
    auto h=T/B,k=T/C;
    const auto one=Z(1).shift(T.bits);
    const bool far=compare(A.c[0].l,2*T.c[0].h)>=0;
    const auto l=far ? T/A : T.constant(0);
    const auto rho=large(large(h.c[0].h,k.c[0].h),l.c[0].h);
    // The absolute sum of the binomial coefficients of sqrt(1-u) is 2. So for three factors the tail from N on
    // is <= 8 rho^N. The moments are smaller than 2, and (9/16)^5 < 1/16.
    if (compare(rho*16,9*one)>0) return raw();
    auto n=5*((bits+7)/4);
    if (compare(2*rho,one)<=0) {
        auto gain=(std::max)(std::size_t(1),T.bits-rho.bits());
        n=(bits+3+gain)/gain;
    }
    const std::array<I,3> f{l-h-k,h*k-l*(h+k),h*k*l};
    auto p=far ? T.constant(0):A/T;
    if (compare(p.c[0].h,3*one)>0) return raw();
    auto w=root(1+p);
    auto moment=far ? T.constant(2)/3:first_moment(p,w);
    auto end=w*(1+p);
    auto sum=moment;
    std::array<I,3> g{T.constant(1),T.constant(0),T.constant(0)};
    for (std::size_t j=1;j<n;++j) {
        // 2 F g' = F' g. Three previous coefficients suffice.
        Z m=2*std::int64_t(j);
        I c=g[(j-1)%3]*f[0]*(3-m);
        if (j>=2) c=c+g[(j-2)%3]*f[1]*(6-m);
        if (far && j>=3) c=c+g[(j-3)%3]*f[2]*(9-m);
        g[j%3]=c/m;
        // Integrate d[u^(j-1) (u(u+p))^(3/2)] for successive moments.
        if (far) moment=T.constant(2)/(m+3);
        else moment=(2*end-p*moment*(m+1))/(m+4);
        sum=sum+g[j%3]*moment;
    }
    auto error=Z(1).shift(T.bits-bits);
    sum.c[0].l-=error;
    sum.c[0].h+=error;
    return T*root(B*C)*(far ? root(A*T):T)*sum;
}

struct Primitive { I mixed, single; bool right; };

// Sign of x-k-d with d=D/sqrt(L). Squaring is only allowed once the two terms have the same sign. The Real
// stays unchanged.
int difference(const algebra::Real& x,const Z& k,const Z& D,const Z& L) {
    auto t=algebra::Poly::x()-k;
    int s=sign(t,x);
    if (!s) return -D.sign();
    if (s!=D.sign()) return s;
    return s*sign(t*t*L-D*D,x);
}

} // namespace

G product_integral(const algebra::Surface& a,const algebra::Surface& b,
                   const algebra::Real& x0,const algebra::Real& x1,
                   int zero0,int zero1,std::size_t bits) {
    if (a.kind!=algebra::Kind::cylinder || b.kind!=algebra::Kind::cylinder)
        throw std::invalid_argument("two cylinders expected");
    const auto u=integer(a.axis),v=integer(b.axis);
    const V w{u[1]*v[2]-u[2]*v[1],u[2]*v[0]-u[0]*v[2],u[0]*v[1]-u[1]*v[0]};
    const auto L=in(w,w),D=in(w,integer(b.p))-in(w,integer(a.p));
    if (!L.sign()) throw std::invalid_argument("product integral with parallel axes");
    const Z R=a.r,r=b.r;
    const int follow=algebra::compare(x0,x1);
    if (follow>0) throw std::invalid_argument("reversed bounds of product integral");
    if (!follow) return {};
    auto verify=[&](const algebra::Real& x,int mask) {
        int la=algebra::compare(x,algebra::Real(-a.r));
        int ha=algebra::compare(x,algebra::Real(a.r));
        int lb=difference(x,-r,D,L), hb=difference(x,r,D,L);
        if (la<0 || ha>0 || lb<0 || hb>0)
            throw std::invalid_argument("product integral outside the projection");
        const int exact=int(!lb || !hb)+2*int(!la || !ha);
        if (mask && mask!=exact) throw std::invalid_argument("wrong end mask of product integral");
        return exact;
    };
    zero0=verify(x0,zero0);
    zero1=verify(x1,zero1);
    if (!D.sign() && a.r==b.r) return disk_integrals(R,x0,x1,bits)[2];
    const I zero{bits+bits/2+32,{{}}};
    const auto nw=root(zero.constant(L)),d=D/nw;
    const auto l=maximum(zero.constant(-R),d-r), h=minimum(zero.constant(R),d+r);
    const auto outer_l=minimum(zero.constant(-R),d-r), outer_h=maximum(zero.constant(R),d+r);
    // Every antiderivative counts from the nearest zero. The choice of expansion point changes only the way of
    // computing, never the integral.
    auto value=[&](const algebra::Real& x,int mask,bool upper) -> std::pair<I,bool> {
        if (mask) return {zero,upper};
        const auto t=zero.constant(algebra::volume::bounds(x,zero.bits));
        if ((2*t-l-h).c[0].l.sign()>0)
            return {-tail(h-t,outer_h-h,h-l,h-outer_l,R*r,bits),true};
        return {tail(t-l,l-outer_l,h-l,outer_h-l,R*r,bits),false};
    };
    auto left=value(x0,zero0,false),right=value(x1,zero1,true);
    auto sum=right.first-left.first;
    if (left.second!=right.second) {
        // Join both local antiderivatives in the middle.
        const auto T=(h-l)/2;
        auto whole=tail(T,l-outer_l,h-l,outer_h-l,R*r,bits)
                 +tail(T,outer_h-h,h-l,h-outer_l,R*r,bits);
        sum=sum+whole*(right.second ? 1:-1);
    }
    return {sum.c[0].l,sum.c[0].h,Z(1).shift(sum.bits)};
}

G arc_flux(const algebra::Surface& a,const algebra::Surface& b,int sy,int sz,
           const G& x0,const G& x1,int zero0,int zero1,std::size_t bits) {
    if (a.kind!=algebra::Kind::cylinder || b.kind!=algebra::Kind::cylinder ||
        (sy!=1 && sy!=-1) || (sz!=1 && sz!=-1) || zero0<0 || zero0>3 || zero1<0 || zero1>3)
        throw std::invalid_argument("invalid branch for arc flux");
    const auto u=integer(a.axis),v=integer(b.axis),p=integer(a.p),q=integer(b.p);
    const V w{u[1]*v[2]-u[2]*v[1],u[2]*v[0]-u[0]*v[2],u[0]*v[1]-u[1]*v[0]};
    const auto N=in(u,u),M=in(v,v),L=in(w,w),D=in(u,v);
    if (!L.sign()) throw std::invalid_argument("arc flux with parallel axes");
    const Z R=a.r,r=b.r;
    const auto d0=in(w,q)-in(w,p);
    if (compare(d0*d0,(R+r)*(R+r)*L)>=0) return {};
    const I zero{bits+bits/2+32,{{}}};
    const auto nw=root(zero.constant(L));
    const auto d=d0/nw, alpha=in(w,p)/nw, delta=alpha+d;
    const auto cosec=root(zero.constant(N*M))/nw, cot=D/nw;
    // O is the foot of the common perpendicular on axis a. U = O·u, V0 = O·v with unit axes. beta and gamma are
    // the projections on the two radial directions perpendicular to w.
    const auto beta=(N*in(v,p)-D*in(u,p))/root(zero.constant(N*L));
    const auto gamma=(M*in(u,q)-D*in(v,q))/root(zero.constant(M*L));
    const auto U=gamma*cosec+beta*cot, V0=beta*cosec+gamma*cot;
    const auto l=maximum(zero.constant(-R),d-r), h=minimum(zero.constant(R),d+r);
    const auto outer_l=minimum(zero.constant(-R),d-r), outer_h=maximum(zero.constant(R),d+r);
    auto value=[&](const G& bound,int mask,bool upper) {
        const auto x=mask ? (upper ? h:l):zero.constant(bound);
        const auto t=x-d;
        const auto y=mask&1 ? zero:root(positive(r*r-t*t));
        const auto z=mask&2 ? zero:root(positive(R*R-x*x));
        // The mixed numerator over sqrt(P), P=y²z², is 2P-(x+alpha)P'/2. After integration by parts
        // 3∫sqrt(P)−(x+alpha)sqrt(P) remains.
        auto single=U*sz*(3*R*R*atan(x/(R+z))+(x/2-alpha)*z)
                   +V0*sy*(3*r*r*atan(t/(r+y))+(t/2-delta)*y)
                   +(U*beta+V0*gamma)*x+cot*((R*R+r*r)*x+(alpha*x*x+delta*t*t)/2);
        auto rest=-(x+alpha)*y*z;
        bool right=mask ? upper : compare((2*x-l-h).c[0].l,0)>0;
        if (!mask) {
            if (right) rest=rest-3*tail(h-x,outer_h-h,h-l,h-outer_l,R*r,bits);
            else rest=rest+3*tail(x-l,l-outer_l,h-l,outer_h-l,R*r,bits);
        }
        return Primitive{rest,single,right};
    };
    auto a0=value(x0,zero0,false), a1=value(x1,zero1,true);
    auto sum=((a1.mixed-a0.mixed)*cosec+(a1.single-a0.single)*(sy*sz))/3;
    if (a0.right!=a1.right) {
        const auto T=(h-l)/2;
        auto whole=tail(T,l-outer_l,h-l,outer_h-l,R*r,bits)
                 +tail(T,outer_h-h,h-l,h-outer_l,R*r,bits);
        sum=sum+whole*cosec*(a1.right ? 1:-1);
    }
    return {sum.c[0].l,sum.c[0].h,Z(1).shift(sum.bits)};
}

} // namespace wkern::freeform
