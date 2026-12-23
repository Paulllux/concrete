#pragma once
// Curves f(x, y) = 0 in the plane between known end points: traced with a predictor along the tangent and Newton across it (Allgower and
// Georg, Numerical Continuation Methods, ch. 2-6), and then given one smooth parameter.
#include "sweep/series.h"
#include <array>
#include <functional>
#include <vector>
#include "core/instr.h"

namespace wkern::body_sweep {
using Xy=std::array<double,2>;
using PlaneFunction=std::function<std::array<double,3>(double,double)>;    // f, f_x, f_y

// Zeros of f on (a, b), ascending. f gives value and derivative. The samples only find them: between two samples of the same sign the
// extreme value is looked up where the derivative says there is one.
template<class F> std::vector<double> zeros(const F& f,double a,double b,int samples) {
    std::vector<double> r;
    auto solve=[&](double lo,double hi,bool below) {     // sign change; below: f(lo) < 0
        for (int i=0;i<200 && hi-lo>4e-16*(std::max(instr::abs(lo),instr::abs(hi))+1e-300);++i) {
            const double m=.5*(lo+hi);
            if (m<=lo || m>=hi) break;
            // Newton from the middle, where it stays inside.
            const auto [v,d]=f(m);
            ((v<0)==below?lo:hi)=m;
            const double n=m-v/d;
            if (n>lo && n<hi) {
                const double w=std::max(4e-16*std::max(1.,instr::abs(n)),1e-3*instr::abs(n-m));
                for (double x:{n-w,n+w}) if (x>lo && x<hi) ((f(x).first<0)==below?lo:hi)=x;
            }
        }
        r.push_back(.5*(lo+hi));
    };
    double x0=a;
    auto [v0,d0]=f(a);
    for (int i=1;i<=samples;++i) {
        const double x1=i==samples?b:a+(b-a)*i/samples;
        const auto [v1,d1]=f(x1);
        if ((v0<0)!=(v1<0)) solve(x0,x1,v0<0);
        else if ((v0<0)==(d0>0) && (v0<0)==(d1<0)) {     // heading for zero and coming back
            double lo=x0,hi=x1;
            for (int k=0;k<60;++k) {
                const double m=.5*(lo+hi);
                const auto [v,d]=f(m);
                if ((v<0)!=(v0<0)) { solve(x0,m,v0<0); solve(m,x1,v<0); break; }
                ((d>0)==(d0>0)?lo:hi)=m;
            }
        }
        x0=x1; v0=v1; d0=d1;
    }
    return r;
}

// From nodes[from], heading along `inward`, to the first other node that the curve reaches; `to` is its number.
std::vector<Xy> trace(const PlaneFunction& f,const std::vector<Xy>& nodes,std::size_t from,Xy inward,double step,std::size_t& to);
// The traced curve with its arc length, from 0 to 1, as parameter. scale: the result is q[d] * scale[d] + shift[d].
Series<2> smooth_arc(const PlaneFunction& f,const std::vector<Xy>& points,Xy scale,Xy shift);
}
