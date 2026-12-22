#pragma once
// Disk numbers: complex disks with a multi-part center and an outward bounded radius.
#include "core/instr.h"
#include "filter.h"
#include "inhoud.h"
#include <cmath>
#include <stdexcept>
#if defined(_M_X64) && !defined(__clang__)
#ifdef _MSC_VER
#include <intrin.h>
#endif
#include <immintrin.h>
#endif

// Requires /fp:strict, FE_TONEAREST and gradual underflow.
namespace wkern::freeform::boundary {
using algebra::filter::sum;
using algebra::filter::binary;
using instr::abs;
struct Split {};
// Upper bound for a sum of fewer than 32 positive terms, including products, rounding of the individual terms
// and possible underflow.
inline double upper(double x) { return x*(1+0x1p-46)+0x1p-1000; }

// Complex disk with real center h+m+l. TwoSum and FMA keep the remainder terms of the first two levels. The
// third level and the input radii are bounded outward.
struct S {
    double h,m,l,e;
    S(double x=0,double y=0,double z=0,double radius=0):h(x),m(y),l(z),e(radius){}
    double norm() const { return upper(abs(h)+abs(m)+abs(l)+e); }
    double margin() const { return (abs(h)-upper(abs(m)+abs(l)+e))*(1-0x1p-48); }
    int sign() const { return margin()>0 ? (h>0 ? 1:-1) : 0; }
    S middle() const { return {h,m,l}; }
    S ample(double r) const { return {h,m,l,upper(e+r)}; }
    S operator-() const { return {-h,-m,-l,e}; }
};
inline S number(std::int64_t x) {
    double low;
    double high=sum(double(x/4294967296LL)*4294967296.,double(x%4294967296LL),low);
    return S(high,low);
}
inline S reduce(double a,double b,double c,double error) {
    double x,y,z;
    b=sum(b,c,x);
    a=sum(a,b,y);
    b=sum(y,x,z);
    return {a,b,z,upper(error)};
}
inline S operator+(S a,S b) {
    double u,v,w;
    double h=sum(a.h,b.h,u);
    double m=sum(a.m,b.m,v);
    m=sum(m,u,w);
    double l=(a.l+b.l)+(v+w);
    return reduce(h,m,l,a.e+b.e+0x1p-50*(abs(a.l)+abs(b.l)+abs(v)+abs(w)));
}
inline S operator-(S a,S b) { return a+(-b); }
#if defined(_M_X64) && !defined(__clang__)
// The strict MSVC build turns std::fma into a library call (gcc/clang: std::fma). The single instruction, also
// rounded once, is available only with support for FMA and saved XMM/YMM state.
inline const bool hardware_fma=[] {
    int info[4];
    __cpuid(info,1);
    return (info[2]&0x18001000)==0x18001000 && (_xgetbv(0)&6)==6;
}();
#endif
inline double product_remainder(double x,double y,double p) {
#if defined(_M_X64) && !defined(__clang__)
    if (hardware_fma)
        return _mm_cvtsd_f64(_mm_fmsub_sd(_mm_set_sd(x),_mm_set_sd(y),_mm_set_sd(p)));
#endif
    return std::fma(x,y,-p);
}
inline S operator*(S a,S b) {
    double h=a.h*b.h;
    double p=product_remainder(a.h,b.h,h);
    double q=a.h*b.m, r=a.m*b.h;
    double u,v;
    double m=sum(p,q,u);
    m=sum(m,r,v);
    double s=product_remainder(a.h,b.m,q),t=product_remainder(a.m,b.h,r);
    double x=a.h*b.l,y=a.l*b.h,z=a.m*b.m;
    double l=((s+t)+(u+v))+((x+y)+z);
    double error=(abs(a.h)+abs(a.m)+abs(a.l)+a.e)*b.e+(abs(b.h)+abs(b.m)+abs(b.l))*a.e
               +abs(a.l)*(abs(b.m)+abs(b.l))+abs(a.m)*abs(b.l)
               +0x1p-49*(abs(u)+abs(v)+abs(s)+abs(t)+abs(x)+abs(y)+abs(z));
    return reduce(h,m,l,error);
}
inline S operator/(S a,S b) {
    double d=b.margin();
    if (!(d>0)) throw Split{};
    double x=a.h/b.h;
    double y=(a-b*x).h/b.h;
    double z=(a-b*S(x,y)).h/b.h;
    S q=reduce(x,y,z,0);
    return q.ample((a-b*q).norm()/d);
}
inline S root(S a) {
    if (a.sign()!=1) throw Split{};
    double x=std::sqrt(a.h);
    double y=(a-S(x)*x).h/(2*x);
    double z=(a-S(x,y)*S(x,y)).h/(2*x);
    S w=reduce(x,y,z,0);
    // Re sqrt(a) >= 0. The whole disk stays in the right half-plane.
    return w.ample((a-w*w).norm()/w.margin());
}
// Both intervals must lie strictly between the same two rounding bounds. The distances of a finite double to
// its neighbors are exact.
inline bool one_blend(S a,S b) {
    const double m=a.h,l=std::nextafter(m,-INFINITY),h=std::nextafter(m,INFINITY);
    if (!std::isfinite(l) || !std::isfinite(h)) return false;
    for (auto x:{a,b}) {
        auto d=(x-m)*2;
        if ((d+(m-l)).sign()!=1 || (d-(h-m)).sign()!=-1) return false;
    }
    return true;
}

inline algebra::volume::Bounds range(S a) {
    if (!std::isfinite(a.norm())) throw std::runtime_error("unbounded edge contribution");
    auto c=binary(a.h)+binary(a.m)+binary(a.l),e=binary(a.e);
    return {c.t*e.n-e.t*c.n,c.t*e.n+e.t*c.n,c.n*e.n};
}
}
