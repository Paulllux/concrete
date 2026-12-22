#pragma once
// Exact intersection points of three surfaces, turning points of two surfaces and sections at a fixed coordinate.
#include "punt.h"

namespace algebra {
struct Slice {
    std::vector<Point> points;
    // The three equations define a positive-dimensional set over C.
    // Then no finite list of all complex solutions exists.
    bool component = false;
};

// All distinct real solutions, tangent points counted once.
Slice cut(const Surface& a,const Surface& b,const Surface& c);
Slice turning_points(const Surface& a,const Surface& b,Vector direction);

// Section at fixed x, y or z. Lexicographic on the other axes
// (cyclic order). A branch number is local between swaps in that order.
struct CurvePoint {
    Surface a,b;
    int axis;
    Real t;
    std::size_t branch;
    Point point;
};
struct Section {
    std::vector<CurvePoint> points;
    bool component = false; // this projection is not finite, switch axis
};
Section section(const Surface& a,const Surface& b,int axis,const Real& t);
int compare(const CurvePoint& a,const CurvePoint& b);
} // namespace algebra
