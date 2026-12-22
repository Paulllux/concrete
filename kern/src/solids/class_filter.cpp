// Distance pairs of two cylinders for the classification filters.
#include "solids/cross_chart.h"
#include "solids/class_filter.h"
#include "telprofiel.h"

namespace wkern::freeform::cross_face {
int distance_pair(const Operation& a,const Operation& b,const Base& f) {
    // basis() has already checked the nonzero axis norms and, for two cylinders, non-parallelism. Displacement
    // along a cylinder axis does not affect the perpendicular distance.
    double x[3],p[3],n[3],m[3];
    for (int j=0;j<3;++j) {
        x[j]=double(a.corner[j]); p[j]=double(b.corner[j]);
        n[j]=double(b.direction[j]); m[j]=double(a.direction[j]);
    }
    namespace k=frans::kernel;
    auto fast=f.sphere ? k::lateral_pair(x,p,n,double(a.radius),double(b.radius),true)
                    : k::cross_pair(x,p,n,m,double(a.radius),double(b.radius),true);
    auto exact=[&] { return compare(absq(f.d),f.R+f.r); };
    if (fast.sign==2 || (f.sphere && a.axis_placement) || a.radius<0 || b.radius<0) {
        WK_COUNT(pairing,integer);
        return exact();
    }
    WK_EXACT(fast.sign,exact());
    if (fast.integer) WK_COUNT(pairing,integer_double); else WK_COUNT(pairing,semi);
    return fast.sign;
}
}
