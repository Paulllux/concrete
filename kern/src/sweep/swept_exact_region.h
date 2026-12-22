#pragma once
// Exact planar regions for the section of a workpiece with a sweep.
#include "core/instr.h"
#include "sweep/swept_family.h"
#include "exact/half_plane.h"
#include <algorithm>

namespace wkern::swept10 {

namespace vx = wkern::face_exact;

inline vx::Q to_q(double x) {
    if (!std::isfinite(x)) refuse("number not finite");
    if (x == 0) return vx::Q(0);
    int e;
    const double f = std::frexp(x, &e);
    const auto m = (long long)std::ldexp(f, 53);
    e -= 53;
    if (e >= 0) return vx::Q(algebra::BigInt(m).shift(std::size_t(e)));
    return vx::Q(algebra::BigInt(m), algebra::BigInt(1).shift(std::size_t(-e)));
}

struct FaceBuild {
    double U0;   // shift so that r = u + U0 > 0
    vx::Ex ex(double x) const { return vx::Ex(to_q(x)); }
    vx::Pt pt(const V2& q) const { return {ex(q[0] + U0), ex(q[1])}; }
    vx::Region disk(const V2& c, double R) const { return vx::circle_region(pt(c), ex(R)); }
    vx::Region ring(const V2& c, double R0, double R1) const { return vx::csg({disk(c, R1), disk(c, R0)}, {0, 2}); }
    vx::Region polygon(const std::vector<V2>& v) const {
        std::vector<vx::Pt> p;
        for (auto& q : v) p.push_back(pt(q));
        return vx::polygon(p);
    }
};

vx::Region shadow(const FaceBuild&,const Part&,const V3& dh,const V3& U,const V3& V);

} // namespace wkern::swept10
