#pragma once
// Fast sign filters in double: outward-rounded intervals and double-double numbers with an error bound.
#include "breuk.h"
#include <algorithm>
#include <cmath>
#include <cstring>
#include <limits>

// Requires binary IEEE 754, round to nearest, gradual underflow,
// no contraction or reassociation. See /fp:strict in bouw.cmd.
namespace algebra::filter {
constexpr double infinite = std::numeric_limits<double>::infinity();
constexpr double small = std::numeric_limits<double>::denorm_min();
inline double op(double a) {
    std::uint64_t w;
    std::memcpy(&w,&a,8);
    if ((w<<1) >= UINT64_C(0xffe0000000000000)) return infinite;
    if (!(w<<1)) return small;
    w += (w>>63) ? UINT64_MAX : 1;
    std::memcpy(&a,&w,8);
    return a;
}
inline double down(double a) { return -op(-a); }

struct Interval {
    double l,h;
    Interval() : l(0), h(0) {}
    Interval(double a,double b) : l(a), h(b) {}
    explicit Interval(std::int64_t a) : l(double(a)), h(l) {
        if (std::abs(l) >= 0x1p53) { l = down(l); h = op(h); }
    }
    explicit Interval(const BigInt& a) : l(a.approximation()), h(l) {
        if (a.bits()>53) { l = down(l); h = op(h); }
    }
    int sign() const { return l>0 ? 1 : h<0 ? -1 : 0; }
};
inline Interval operator+(Interval a,Interval b) { return {down(a.l+b.l),op(a.h+b.h)}; }
inline Interval operator-(Interval a,Interval b) { return {down(a.l-b.h),op(a.h-b.l)}; }
inline Interval operator*(Interval a,Interval b) {
    // On one side of zero two products suffice. An undefined product
    // (0 times infinity) is widened outward.
    if (a.l>=0) return {down((b.l<0 ? a.h:a.l)*b.l),op((b.h<0 ? a.l:a.h)*b.h)};
    if (a.h<=0) return {down((b.h<0 ? a.h:a.l)*b.h),op((b.l<0 ? a.l:a.h)*b.l)};
    if (b.l>=0) return {down(a.l*b.h),op(a.h*b.h)};
    if (b.h<=0) return {down(a.h*b.l),op(a.l*b.l)};
    return {down((std::min)(a.l*b.h,a.h*b.l)),op((std::max)(a.l*b.l,a.h*b.h))};
}

inline Fraction binary(double x) {
    if (x==0) return 0;
    int e;
    BigInt t = static_cast<std::int64_t>(std::ldexp(std::frexp(x,&e),53));
    return e>=53 ? Fraction(t.shift(e-53)) : Fraction(t,BigInt(1).shift(53-e));
}
inline double plus(double a,double b) { return op(a+b); }
inline double mul(double a,double b) { return op(a*b); }

// The two doubles h+l are the midpoint. e bounds the absolute error
// from above, and stays an absolute bound even after heavy cancellation.
struct DD {
    double h,l,e;
    DD(double x,double y,double radius) : h(x), l(y), e(radius) {}
    explicit DD(std::int64_t a) : h(double(a)), l(0), e(0) {
        if (std::abs(h)>=0x1p53) *this=DD(Fraction(a));
    }
    explicit DD(const BigInt& a) : DD(Fraction(a)) {}
    explicit DD(const Fraction& a) : h(a.value()), l(0), e(infinite) {
        if (!std::isfinite(h)) return;
        auto rest=a-binary(h);
        l=rest.value();
        if (std::isfinite(l)) e=op(std::abs((rest-binary(l)).value()));
    }
    DD(const Fraction& a,const Fraction& b) : DD(a) {
        e=plus(e,op((b-a).value()));
    }
    int sign() const {
        if (!(std::isfinite(h) && std::isfinite(l) && std::isfinite(e))) return 0;
        return down(h+l)>e ? 1 : op(h+l)<-e ? -1 : 0;
    }
};

inline double sum(double a,double b,double& rest) {
    const double s=a+b, v=s-a;
    rest=(a-(s-v)) + (b-v);
    return s;
}
inline DD operator+(DD a, DD b) {
    double x,y,z,l;
    const double h0=sum(a.h,b.h,x), l0=sum(a.l,b.l,y);
    const double low=sum(x,l0,z), high=sum(h0,low,l);
    return {high,l,plus(plus(a.e,b.e),plus(std::abs(y),std::abs(z)))};
}
inline DD operator-(DD a,DD b) { return a+DD(-b.h,-b.l,b.e); }
inline DD operator*(DD a,DD b) {
    double h=a.h*b.h;
    double l=std::fma(a.h,b.h,-h); // exact residual, except on underflow
    double e=plus(mul(a.e,plus(plus(std::abs(b.h),std::abs(b.l)),b.e)),
                  mul(b.e,plus(std::abs(a.h),std::abs(a.l))));
    e=plus(plus(e,small),mul(std::abs(a.l),std::abs(b.l)));
    // Rounding error of each FMA result is <= |result|·2^-52 + 2^-1074.
    l=std::fma(a.l,b.h,l);
    e=plus(e,plus(mul(std::abs(l),0x1p-52),small));
    l=std::fma(a.h,b.l,l);
    e=plus(e,plus(mul(std::abs(l),0x1p-52),small));
    double r;
    h=sum(h,l,r);
    return {h,r,e};
}
} // namespace algebra::filter
