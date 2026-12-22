#pragma once
// Cross chart of two skew cylinders: coordinates along the common perpendicular.
#include "solids/radical.h"

namespace wkern::freeform::cross_face {
namespace i = algebra::volume;
using Z=algebra::BigInt;
using Q=Radical;
using X=algebra::Real;
using Poly=algebra::Poly;
using V=std::array<Q,3>;
using M=std::array<double,3>;
using G=i::Bounds;

inline Q kw(const Q& a) { return a*a; }
inline V vector(const Point& a) { return {a[0],a[1],a[2]}; }
inline V operator-(const V& a,const V& b) { return {a[0]-b[0],a[1]-b[1],a[2]-b[2]}; }
inline V operator*(const V& a,const Q& s) { return {a[0]*s,a[1]*s,a[2]*s}; }
inline Q axis_start(const Operation& b) {
    return b.axis_placement ? algebra::Fraction(b.axis_placement->parameter,b.axis_placement->denominator) : algebra::Fraction(0);
}
inline V start_point(const Operation& b) {
    return b.axis_placement ? vector(b.corner)-vector(b.direction)*(-axis_start(b)) : vector(b.corner);
}
inline Q in(const V& a,const V& b) { return a[0]*b[0]+a[1]*b[1]+a[2]*b[2]; }
inline V out(const V& a,const V& b) {
    return {a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]};
}
inline Q norm(const V& a) {
    const auto q=in(a,a);
    Q s=Q::root(q.fraction());
    if (!s.sign()) throw Unsupported("parallel axes");
    return s;
}
inline Q absq(Q x) { return x.sign()<0 ? -x : x; }
inline double is_double(const X& x) { x.refine(64); return x.low().value(); }

// x is the signed distance along the common perpendicular. y and z measure perpendicular distances to the
// second and the first axis. Point = o + x ex + (y u + z v)/sin, c = u.v. The two cylinders give rectangles in
// this skew section. The caps are straight lines.
struct Base {
    V o,ex,ey,ez;
    Q R,r,d,c,s,l,h,L,H;
    bool sphere=false, equal=false, trim=false, orthogonal=false;
    OpKind op;
    bool reversed=false;
    Q A(Q x) const { return kw(R)-kw(x); }
    Q B(Q x) const { return kw(r)-kw(x-d); }
    int choose(int part,bool inner) const {
        if (op==OpKind::cut) return inner;
        if (op==OpKind::plus) return !inner;
        return (part==0)!=reversed ? !inner : -int(inner);
    }
};

struct CapSlice : Unsupported {
    CapSlice() : Unsupported("cut through end cap") {}
};
int distance_pair(const Operation& a,const Operation& b,const Base& f);
inline Base base(const Operation& a,const Operation& b) {
    Base f{};
    f.R=a.radius; f.r=b.radius;
    auto p=start_point(a), q=start_point(b);
    auto v=vector(b.direction);
    v=v*(Q(1)/norm(v));
    f.sphere=a.shape==Shape::sphere;
    if (f.sphere) {
        f.o=p;
        f.s=1;
        f.L=in(q-p,v); f.H=f.L+b.length;
        auto w=q-p-v*f.L;
        f.d=norm(w);
        f.ex=w*(Q(1)/f.d); f.ey=out(v,f.ex); f.ez=v;
    } else {
        auto u=vector(a.direction);
        u=u*(Q(1)/norm(u));
        auto w=out(u,v);
        f.s=norm(w); f.c=in(u,v);
        f.ex=w*(Q(1)/f.s);
        f.ey=u*(Q(1)/f.s); f.ez=v*(Q(1)/f.s);
        f.d=in(q-p,f.ex);
        f.l=(f.c*in(q-p,v)-in(q-p,u))/f.s; f.h=f.l+f.s*a.length;
        f.L=(in(q-p,v)-f.c*in(q-p,u))/f.s; f.H=f.L+f.s*b.length;
        f.o=p-f.ey*f.l;
        f.equal=!f.d.sign() && a.radius==b.radius;
    }
    const Q m=f.R+absq(f.c)*f.r,n=f.r+absq(f.c)*f.R;
    if (distance_pair(a,b,f)<0 &&
        (compare(-f.L,m)<0 || compare(f.H,m)<0 ||
         (!f.sphere && (compare(-f.l,n)<0 || compare(f.h,n)<0)))) {
        if (!f.sphere && !f.c.sign()) f.orthogonal=true;
        else if (f.equal) f.trim=true;
        else throw CapSlice();
    }
    return f;
}

}
