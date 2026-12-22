#pragma once
// Fast classification filters: does a ball (point with radius) lie entirely inside or outside a sphere,
// cylinder or cone.
#include "core/types.h"
#include "filtercontrole.h"

namespace wkern::freeform {
// Same envelope as category(). -1 entirely inside, +1 entirely outside, 0 proves neither, 2 still asks for the
// exact computation.
inline frans::kernel::Decision sphere_category(const Operation& b,const Point& point,Coord radius) {
    namespace k=frans::kernel;
    if (radius<0 || b.radius<0 || b.end_radius<0 || b.length<0) return {2,false};
    double x[3],p[3],n[3];
    for (int j=0;j<3;++j) {
        x[j]=double(point[j]);
        p[j]=double(b.corner[j]);
        n[j]=double(b.direction[j]);
    }
    double r=double(radius),a=double(b.radius);
    if (b.shape==Shape::sphere) {
        auto outer=k::sphere_pair(x,p,a,r,true);
        if (outer.sign>0) return outer;
        if (b.radius<=radius) return {0,outer.integer};
        auto inner=k::sphere_pair(x,p,a,-r,true);
        if (inner.sign==2) return inner;
        return {inner.sign<0 ? -1:0,outer.integer && inner.integer};
    }
    if ((b.shape!=Shape::cyl && b.shape!=Shape::cone) || b.direction==Point{}) return {2,false};
    // d² = |x-p|² - h², h = n.(x-p)/|n|. Every quadratic equation is multiplied by the positive |n|².
    auto outer=k::lateral_pair(x,p,n,double((std::max)(b.radius,b.end_radius)),r,true);
    if (outer.sign>0) return outer;
    auto h=k::height(x,p,n,true);
    if (h.sign==2) return h;
    if (!h.sign) return {0,outer.integer && h.integer};
    auto low=k::cap(x,p,n,0,r,true);
    if (low.sign==2) return low;
    bool whole=outer.integer && h.integer && low.integer;
    if (h.sign<0) return {low.sign>0 ? 1:0,whole};
    auto high=k::cap(x,p,n,double(b.length),r,true);
    if (high.sign==2) return high;
    whole &= high.integer;
    if (high.sign>0) return {1,whole};
    Coord small=b.shape==Shape::cyl ? b.radius:(std::min)(b.radius,b.end_radius);
    if (low.sign<=0 || b.length<=radius || small<=radius) return {0,whole};
    auto cap=k::cap(x,p,n,double(b.length),-r,true);
    if (cap.sign==2) return cap;
    if (cap.sign>=0) return {0,whole && cap.integer};
    auto inner=k::lateral_pair(x,p,n,double(small),-r,true);
    if (inner.sign==2) return inner;
    return {inner.sign<0 ? -1:0,whole && cap.integer && inner.integer};
}
}
