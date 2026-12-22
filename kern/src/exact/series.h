#pragma once
// Taylor coefficients of a function at a point (double) or enclosed over a whole interval (Interval) or a rectangle in the complex
// plane (Rectangle), by the recurrences of automatic differentiation (Moore, Kearfott and Cloud, "Introduction to Interval
// Analysis", 2009, chapter 9; Griewank and Walther, "Evaluating Derivatives", 2008, chapter 13). Over a set T coefficient k
// encloses f^(k)(t) / k! for all t in T.
#include "core/libm.h"
#include "filter.h"
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <utility>

namespace wkern::exact {
using algebra::filter::Interval;

// Scalars. An interval that leaves the domain of a function becomes unbounded: nothing can be decided with it.
inline constexpr double unbounded=algebra::filter::infinite;
inline Interval widened(double l,double h) { // around values of the math library, good to about one unit in the last place
    for (int i=0;i<4;++i) { l=algebra::filter::down(l); h=algebra::filter::op(h); }
    return {l,h};
}
inline Interval operator/(Interval a,Interval b) {
    if (!(b.l>0 || b.h<0)) return {-unbounded,unbounded};
    return a*Interval(algebra::filter::down(1/b.h),algebra::filter::op(1/b.l));
}
inline Interval operator-(Interval a) { return {-a.h,-a.l}; }
inline Interval square(Interval a) {
    const Interval s=a*a;
    return {std::max(s.l,0.),s.h};
}
inline double square(double a) { return a*a; }
inline Interval root(Interval a) {
    if (!(a.h>=0)) return {-unbounded,unbounded};
    return {a.l>0?algebra::filter::down(std::sqrt(a.l)):0,algebra::filter::op(std::sqrt(a.h))};
}
inline double root(double a) { return std::sqrt(a); }
inline Interval exponential(Interval a) {
    const Interval e=widened(dmath::exp(a.l),dmath::exp(a.h));
    return {std::max(e.l,0.),e.h};
}
inline double exponential(double a) { return dmath::exp(a); }
inline Interval logarithm(Interval a) {
    if (!(a.l>0)) return {-unbounded,unbounded};
    return widened(dmath::log(a.l),dmath::log(a.h));
}
inline double logarithm(double a) { return dmath::log(a); }
// A wave of period 2 pi with its top 1 at a quarter turn (sine) or at 0 (cosine), from its values at both ends.
inline Interval wave(Interval a,double u,double v,double top) {
    const double turn=6.283185307179586,room=1e-9*(1+std::abs(a.l)+std::abs(a.h));
    if (!(a.h-a.l<turn) || room>1) return {-1,1};
    auto passes=[&](double p) { return p+turn*std::ceil((a.l-room-p)/turn)<=a.h+room; };
    const Interval w=widened(std::min(u,v),std::max(u,v));
    return {passes(top+turn/2)?-1:std::max(w.l,-1.),passes(top)?1:std::min(w.h,1.)};
}
inline Interval sine(Interval a) { return wave(a,dmath::sin(a.l),dmath::sin(a.h),1.5707963267948966); }
inline double sine(double a) { return dmath::sin(a); }
inline Interval cosine(Interval a) { return wave(a,dmath::cos(a.l),dmath::cos(a.h),0); }
inline double cosine(double a) { return dmath::cos(a); }
inline Interval hull(Interval a,Interval b) { return {std::min(a.l,b.l),std::max(a.h,b.h)}; }
inline double largest(Interval a) { return std::max(std::abs(a.l),std::abs(a.h)); }

// A rectangle of complex numbers. Every function below is analytic on it, or its value is unbounded; root and logarithm are
// the branches that are real on the positive axis.
struct Rectangle {
    Interval x,y;
    Rectangle()=default;
    explicit Rectangle(int k):x(std::int64_t(k)) {}
    explicit Rectangle(Interval a):x(a) {}
    Rectangle(Interval a,Interval b):x(a),y(b) {}
    static Rectangle undefined() { return {{-unbounded,unbounded},{-unbounded,unbounded}}; }
};
inline Rectangle operator+(const Rectangle& a,const Rectangle& b) { return {a.x+b.x,a.y+b.y}; }
inline Rectangle operator-(const Rectangle& a,const Rectangle& b) { return {a.x-b.x,a.y-b.y}; }
inline Rectangle operator*(const Rectangle& a,const Rectangle& b) { return {a.x*b.x-a.y*b.y,a.x*b.y+a.y*b.x}; }
inline Rectangle operator/(const Rectangle& a,const Rectangle& b) {
    const Interval n=square(b.x)+square(b.y);
    return {(a.x*b.x+a.y*b.y)/n,(a.y*b.x-a.x*b.y)/n};
}
inline Rectangle square(const Rectangle& a) { return {square(a.x)-square(a.y),Interval(2)*a.x*a.y}; }
inline double largest(const Rectangle& a) { return root(square(a.x)+square(a.y)).h; }
inline Rectangle root(const Rectangle& a) {
    const Interval u=root((root(square(a.x)+square(a.y))+a.x)/Interval(2)); // the real part
    if (!(u.l>0) || (!(a.x.l>0) && !(a.y.l>0) && !(a.y.h<0))) return Rectangle::undefined();
    return {u,a.y/(Interval(2)*u)};
}
inline Rectangle exponential(const Rectangle& a) {
    const Interval e=exponential(a.x);
    return {e*cosine(a.y),e*sine(a.y)};
}
inline Rectangle logarithm(const Rectangle& a) {
    if (!(a.x.l>0)) return Rectangle::undefined();
    const Interval slope=a.y/a.x;
    return {logarithm(square(a.x)+square(a.y))/Interval(2),widened(dmath::atan(slope.l),dmath::atan(slope.h))};
}
// cosh and sinh.
inline std::pair<Interval,Interval> hyperbolic(Interval a) {
    auto at=[](double t) {
        const Interval e=exponential(Interval(t,t)),f=Interval(1)/e;
        return std::pair{(e+f)/Interval(2),(e-f)/Interval(2)};
    };
    const auto l=at(a.l),h=at(a.h);
    const double low=a.l<=0 && a.h>=0?1:std::min(l.first.l,h.first.l);
    return {{low,std::max(l.first.h,h.first.h)},{l.second.l,h.second.h}};
}
inline Rectangle sine(const Rectangle& a) {
    const auto [c,s]=hyperbolic(a.y);
    return {sine(a.x)*c,cosine(a.x)*s};
}
inline Rectangle cosine(const Rectangle& a) {
    const auto [c,s]=hyperbolic(a.y);
    return {cosine(a.x)*c,Interval(0)-sine(a.x)*s};
}

// c[0] ... c[n]; both operands of an operation have the same n.
template<class T> struct Series {
    static constexpr int most=3;
    int n=0;
    std::array<T,most+1> c{};
    Series()=default;
    Series(T value,int order):n(order) { c[0]=value; }
    static Series variable(T value,int order) { Series s(value,order); if (order) s.c[1]=T(1); return s; }
    Series derivative() const { Series d; d.n=n-1; for (int k=0;k<n;++k) d.c[k]=T(k+1)*c[k+1]; return d; }
};
template<class T> Series<T> operator+(Series<T> a,const Series<T>& b) { for (int k=0;k<=a.n;++k) a.c[k]=a.c[k]+b.c[k]; return a; }
template<class T> Series<T> operator-(Series<T> a,const Series<T>& b) { for (int k=0;k<=a.n;++k) a.c[k]=a.c[k]-b.c[k]; return a; }
template<class T> Series<T> operator*(const Series<T>& a,const Series<T>& b) {
    Series<T> r(a.c[0]*b.c[0],a.n);
    for (int k=1;k<=a.n;++k) {
        T s=a.c[0]*b.c[k];
        for (int i=1;i<=k;++i) s=s+a.c[i]*b.c[k-i];
        r.c[k]=s;
    }
    return r;
}
template<class T> Series<T> square(const Series<T>& a) {
    Series<T> r=a*a;
    r.c[0]=square(a.c[0]);
    return r;
}
template<class T> Series<T> operator/(const Series<T>& a,const Series<T>& b) {
    Series<T> r(a.c[0]/b.c[0],a.n);
    for (int k=1;k<=a.n;++k) {
        T s=a.c[k];
        for (int i=1;i<=k;++i) s=s-b.c[i]*r.c[k-i];
        r.c[k]=s/b.c[0];
    }
    return r;
}
template<class T> Series<T> root(const Series<T>& a) {
    Series<T> r(root(a.c[0]),a.n);
    for (int k=1;k<=a.n;++k) {
        T s=a.c[k];
        for (int i=1;i<k;++i) s=s-r.c[i]*r.c[k-i];
        r.c[k]=s/(T(2)*r.c[0]);
    }
    return r;
}
// The sum of i a_i r_(k-i) over i = 1 ... k, divided by k: coefficient k of the integral of a' r.
template<class T> T moved(const Series<T>& a,const Series<T>& r,int k) {
    T s=a.c[1]*r.c[k-1];
    for (int i=2;i<=k;++i) s=s+T(i)*a.c[i]*r.c[k-i];
    return s/T(k);
}
template<class T> Series<T> exponential(const Series<T>& a) {
    Series<T> r(exponential(a.c[0]),a.n);
    for (int k=1;k<=a.n;++k) r.c[k]=moved(a,r,k);
    return r;
}
template<class T> Series<T> logarithm(const Series<T>& a) {
    Series<T> r(logarithm(a.c[0]),a.n);
    for (int k=1;k<=a.n;++k) {
        T s=T(k)*a.c[k];
        for (int i=1;i<k;++i) s=s-T(i)*r.c[i]*a.c[k-i];
        r.c[k]=s/(T(k)*a.c[0]);
    }
    return r;
}
template<class T> std::pair<Series<T>,Series<T>> sine_cosine(const Series<T>& a) {
    Series<T> s(sine(a.c[0]),a.n),c(cosine(a.c[0]),a.n);
    for (int k=1;k<=a.n;++k) { s.c[k]=moved(a,c,k); c.c[k]=T(0)-moved(a,s,k); }
    return {s,c};
}
}
