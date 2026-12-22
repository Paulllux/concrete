#pragma once
// The center of an arc in a sketch: two nodes a and b and a radius r. Exact where possible: if the center is rational
// in the input (a quarter circle from (r, 0) to (0, r), an arc through two grid points of a Pythagorean triple), it
// comes out as the nearest double (one rounding, mostly exact). In double the middle of the chord minus (dy / L) h
// gave a center 9e-16 beside (30, 0, 0): the surface of an extrusion then no longer lay exactly on the axis the input
// means, and an exact test for contact (a ball on the lateral face) failed.
#include "exact/orientation.h"
#include "core/integer.h"
#include "core/libm.h"
#include <array>
#include <charconv>
#include <cmath>
#include <cstdint>
#include <string>
#include "core/instr.h"

namespace wkern::sketch_arc {

// The numbers as integers on one common scale: g[i] = x[i] * S. Decimal (the shortest decimal that reads back as the
// same double, if each has at most 15 significant digits: a size from a script or a recipe; 5.1 and 3.1 then give
// exactly a chord of 2), S = 10^-low; otherwise the binary value itself, S = 2^-low. Once, deterministic; exact after
// that.
template<std::size_t N> struct Scaled { std::array<algebra::BigInt,N> g; bool decimal=true; int low=0; };
template<std::size_t N> Scaled<N> scaled(const std::array<double,N>& xs) {
    Scaled<N> s;
    std::int64_t dm[N];
    int the[N];
    for (std::size_t q=0;q<N && s.decimal;++q) {
        char t[64];
        const auto rs=std::to_chars(t,t+sizeof t,xs[q]);
        std::string w(t,rs.ptr);
        int ex=0;
        if (const auto pe=w.find_first_of("eE");pe!=std::string::npos) { ex=std::stoi(w.substr(pe+1)); w=w.substr(0,pe); }
        const bool neg=!w.empty() && w[0]=='-';
        if (neg) w=w.substr(1);
        if (const auto pp=w.find('.');pp!=std::string::npos) { ex-=int(w.size()-pp-1); w.erase(pp,1); }
        while (w.size()>1 && w[0]=='0') w.erase(0,1);
        s.decimal=w.size()<=15;
        if (s.decimal) { dm[q]=std::stoll(w)*(neg?-1:1); the[q]=ex; }
    }
    if (s.decimal) {
        s.low=the[0];
        for (std::size_t q=1;q<N;++q) s.low=std::min(s.low,the[q]);
        for (std::size_t q=0;q<N;++q) {
            s.g[q]=algebra::BigInt(dm[q]);
            for (int z=s.low;z<the[q];++z) s.g[q]=s.g[q]*algebra::BigInt(10);
        }
        return s;
    }
    std::int64_t m[N];
    int e[N];
    bool first=true;
    s.low=0;
    for (std::size_t q=0;q<N;++q) {
        exact::detail::split(xs[q],m[q],e[q]);
        if (m[q] && (first || e[q]<s.low)) { s.low=e[q]; first=false; }
    }
    for (std::size_t q=0;q<N;++q) s.g[q]=m[q]?algebra::BigInt(m[q]).shift(std::size_t(e[q]-s.low)):algebra::BigInt(0);
    return s;
}

// numerator / (denominator S) as the nearest double, with S the scale of s.
template<std::size_t N> double back(const Scaled<N>& s,algebra::BigInt numerator,algebra::BigInt denominator) {
    if (s.decimal) {
        for (int z=0;z<-s.low;++z) denominator=denominator*algebra::BigInt(10);
        for (int z=0;z<s.low;++z) numerator=numerator*algebra::BigInt(10);
    } else if (s.low<0) denominator=denominator.shift(std::size_t(-s.low));
    else if (s.low>0) numerator=numerator.shift(std::size_t(s.low));
    return algebra::round_off(numerator,denominator);
}

struct Arc {
    double mx=0,my=0;
    double h=0;          // distance from the center to the chord
    bool shorter=false;   // the arc is shorter than its chord (exact): no arc
    bool exact=false;    // the center is rational and given as the nearest double
};

// Arc from a to b with radius r > 0; left = 1: the center left of the chord a -> b, -1 right. D = 4 r² - |b - a|²
// exact; the center is m + left k (-dy, dx) with k = sqrt(D / |b - a|²) / 2: rational if D |b - a|² is a square.
// Otherwise in double (h = sqrt(D) / 2 from the exact D).
inline Arc center_point(double ax,double ay,double bx,double by,double r,double left) {
    Arc out;
    const auto s=scaled<5>({ax,ay,bx,by,r});
    const auto& g=s.g;
    const algebra::BigInt ex=g[2]-g[0],ey=g[3]-g[1];
    const algebra::BigInt L2=ex*ex+ey*ey;
    const algebra::BigInt D=algebra::BigInt(4)*g[4]*g[4]-L2;
    if (D.sign()<0) { out.shorter=true; return out; }
    const double dx=bx-ax,dy=by-ay,L=dmath::hypot(dx,dy);
    if (D.sign()>0) {
        const double d=D.approximation();
        out.h=instr::sqrt(s.decimal?d*dmath::pow(10.,2*s.low):std::ldexp(d,2*s.low))/2;
    }
    if (!L2.sign()) return out;
    const algebra::BigInt P=D*L2,w=P.root_floor();
    if (compare(w*w,P)==0) {
        // m + left (-dy, dx) w / (2 L2), all on the scale S: ((a + b) L2 -+ left e w) / (2 L2 S).
        const algebra::BigInt l(left>0?1:-1),n=algebra::BigInt(2)*L2;
        out.mx=back(s,(g[0]+g[2])*L2-l*ey*w,n);
        out.my=back(s,(g[1]+g[3])*L2+l*ex*w,n);
        out.exact=true;
        return out;
    }
    out.mx=(ax+bx)/2-dy/L*out.h*left;
    out.my=(ay+by)/2+dx/L*out.h*left;
    return out;
}

}
