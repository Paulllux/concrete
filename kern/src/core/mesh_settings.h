#pragma once
// Mesh settings: lower bound of the sampling and the latitude circle of a spherical cap in the STL.
#include <cmath>
#include <limits>
#include "core/libm.h"

namespace wkern::detail {

// Nested mesh building (compound shells) uses the same lower bound. Only triangulate_stl raises it, and only on its own
// thread.
inline thread_local bool fine_mesh = false;

inline double mesh_minimum(double plain, double fine) {
    return fine_mesh ? fine : plain;
}

// Spherical cap with its axis parallel to a world axis, all sizes in mm. If no other binary32 level fits between apex
// and rim, choose one latitude circle on the sphere that lands on the level of the apex in the STL. For cap height h,
// rim radius b and rounded height q the radius xb must then satisfy q b² (1 + x + x²) / 3 = h (3 b² + h²) / 6. This
// keeps the mean cross-section, apart from the chords. Returns the latitude angle from the pole, or zero for the plain
// sampling.
inline double pole_angle(double top, double edge, double b, double r) {
    const auto bound = std::numeric_limits<float>::max();
    if (!(std::abs(top) <= bound && std::abs(edge) <= bound && b > 0 && b <= r)) return 0;
    const float a = float(top), e = float(edge);
    if (a == e || std::nextafter(a,e) != e) return 0;
    const double h = std::abs(top-edge), q = std::abs(double(a)-e);
    const double sum = (h/q)*(3+(h/b)*(h/b))/2;
    if (!(h <= r && sum > 1 && sum < 3)) return 0;
    const double x = (std::sqrt(4*sum-3)-1)/2;
    const double angle = dmath::asin(x*b/r);
    const double height = r*(1-dmath::cos(angle));
    if (float(top+std::copysign(height,edge-top)) != a) return 0;
    return angle;
}

} // namespace wkern::detail
