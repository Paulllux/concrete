#pragma once
// Miller: parametrized intersection curve of two natural quadrics, with critical points and arcs.

#include "punt.h"
#include <memory>
#include <optional>

namespace algebra {

// Geometric classification before solving. A category such as
// 'parallel_cylinders' can yield zero, one or two real lines.
enum class MillerType {
    empty, together, straight_line, circle_face, planar_slice, parallel_cylinders,
    two_ellipses, revolution, common_top, general
};

struct MillerData;
struct MillerPoint {
    std::shared_ptr<const MillerData> source;
    int chart;
    Real t;
    int branch;     // -1 / +1, 0 at a double root, 2 on a whole ruling
    Real s;     // only used for branch 2
    Point point;
};

struct Critical {
    int chart;
    Real t;
    bool is_double;   // two roots coincide
    bool degree_drop; // the leading coefficient vanishes
    bool line;     // every s is a solution
};

struct MillerArc {
    int chart, branch;
    std::optional<Real> from, until; // open interval, missing = unbounded
};

class Miller {
    std::shared_ptr<const MillerData> data_;
public:
    Miller(Surface a, Surface b); // natural quadrics and planes
    MillerType type() const;
    const Surface& first() const;
    const Surface& second() const;
    int charts() const; // 0 empty or together, 1 with real t, 4 with -1 <= t <= 1
    std::optional<Point> top() const; // shared cone apex, also when isolated
    std::vector<Critical> critical() const;
    std::vector<MillerArc> arcs() const;
    std::vector<int> branches(int chart, const Real& t) const;
    MillerPoint point(int chart, Real t, int branch, Real s = 0) const;
};

// In increasing parameter direction on the same branch of the same Miller.
int compare(const MillerPoint& a, const MillerPoint& b);

} // namespace algebra
