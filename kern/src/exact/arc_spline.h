// A smooth free curve in the plane as circular arcs that join without a corner, within a proven distance of it.
#pragma once
#include "exact/half_plane.h"
#include <array>
#include <vector>

namespace wkern::face_exact {

// Control points and weights (all positive) of a rational Bezier curve.
struct Bezier { std::vector<std::array<double,2>> p; std::vector<double> w; };

struct ArcSpline {
    std::vector<Piece> pieces;   // from begin to end; neighbours share their end point and have the same tangent there
    double deviation = 0;        // every point of the curve lies this close to the arcs, and every point of the arcs to the curve
};
// spans: smooth where they join. begin and end are its end points made exact. Refused (std::runtime_error) at a cusp.
ArcSpline arc_spline(const std::vector<Bezier>& spans, const Pt& begin, const Pt& end, double tolerance);

} // namespace wkern::face_exact
