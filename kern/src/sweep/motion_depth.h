#pragma once
// Depth of a point under a motion: the smallest value over the time interval of f(t), the distance of the point to the
// moving solid (negative inside). f is sampled at N+1 equidistant moments and the lowest local minima are refined
// between their neighboring moments.
//
// Most samples cannot take part. A distance changes no faster than its point moves, so if the solid passes the point
// at a speed of at most v, two consecutive samples differ by at most step = v dt, and between two known samples g steps
// apart no sample lies below (f_i + f_(i+g) - g step)/2 (the bound of Piyavskii and Shubert for a Lipschitz function,
// see proeven/kern/literatuur/sweeps.md). A refinement stays within one step of its sample. So a sample above lowest +
// step neither is the minimum nor becomes it by refinement, and a stretch that lies above that is left out. The
// outcome is the same number, bit for bit, as with all samples; step carries a margin for the rounding.
#include <algorithm>
#include <array>

namespace wkern::body_sweep {
template<int N> struct Samples {
    std::array<double,N+1> f;   // a value left out counts as 1e300; it lies above lowest + step
    double lowest=1e300;
    // Is sample i a local minimum? Certain for every sample up to lowest + step.
    bool valley(int i) const {return (i==0 || f[size_t(i)]<=f[size_t(i)-1]) && (i==N || f[size_t(i)]<=f[size_t(i)+1]);}
};
// Samples f(0) .. f(N). Whoever only wants to know whether the depth lies below `enough` gets, as soon as that is
// certain, a sample below it as `lowest`.
template<int N,class F> Samples<N> low_samples(const F& f,double step,double enough) {
    constexpr int G=16;
    static_assert(N%G==0);
    Samples<N> r;
    r.f.fill(1e300);
    auto take=[&](int i){r.lowest=std::min(r.lowest,r.f[size_t(i)]=f(i));};
    for(int i=0;i<=N && !(r.lowest<enough);i+=G) take(i);
    for(int g=G;g>1;g/=2) for(int i=0;i<N && !(r.lowest<enough);i+=g)
        if(.5*(r.f[size_t(i)]+r.f[size_t(i+g)]-g*step)<=r.lowest+step) take(i+g/2);
    return r;
}
}
