#pragma once
// Recipe and tool shapes for the body sweeps.
#include "sweep/swept.h"
#include "sweep/swept_internal.h"
#include <optional>
#include <vector>

namespace wkern::swept10 {

struct Motion {
    enum OpKind { shift, rotate, screw } kind = shift;
    V3 d{};            // translation
    V3 p{}, axis{};      // rotation/screw: a point of the axis and the unit direction
    double from = 0, until = 0;   // radians, right-handed about axis
    double given[2]{};            // the same in degrees, as given (for exact comparisons)
    double grow = 0, runout = 0; // quadratic rise term and radial retraction
    double pitch = 0;  // screw: rise along axis per full turn
};

Motion read_motion(const Json&);

struct Recipe {
    const Json* tool = nullptr;
    const Json* workpiece = nullptr;   // empty: the swept solid itself
    Motion motion;
};

// ---------------------------------------------------------------- shapes
// Box: o + s0 e0 + s1 e1 + s2 e2 with s_k in [lo_k, hi_k], e orthonormal and right-handed.
struct Box {
    V3 o{}; V3 e[3]{{1,0,0},{0,1,0},{0,0,1}};
    double lo[3]{}, hi[3]{};
    double size(int k) const { return hi[k] - lo[k]; }
    V3 point(double a, double b, double c) const { return o + a*e[0] + b*e[1] + c*e[2]; }
    std::vector<V3> angles() const;
};
bool is_kind(const Json& j, const char* kind);
Box read_box(const Json& j);

struct Torus { V3 c{}, axis{}; double R = 0, r = 0; };
Torus read_torus(const Json& j);

// Tool as a sum of simple solids (union of parts).
struct Part {
    enum OpKind { rev, torus, ellipsoid, box } kind = rev;
    // revolved: solid of revolution about the axis through p along a of a polygon (α, ρ), ρ >= 0
    V3 p{}, a{0,0,1};
    std::vector<V2> profile;
    Torus t;
    V3 c{}, half_axis{};          // ellipsoid: center and semi-axes along x, y, z
    Box d;
    double support(const V3& w) const;   // max x·w over the part (w a unit vector)
};
struct Tool {
    std::vector<Part> parts;
    double support(const V3& w) const;
};
Tool read_tool(const Json& j);

} // namespace wkern::swept10
