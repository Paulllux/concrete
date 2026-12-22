#pragma once
// Plane regions bounded by polynomial curves with rational coefficients: validity, boundary and booleans, all decided
// exactly, whatever the order of contact of two curves where they meet.
#include "breuk.h"
#include <array>
#include <vector>

namespace wkern::exact {

using Q=algebra::Fraction;
using Point2=std::array<Q,2>;

// (x(t), y(t)) for 0 <= t <= 1: per coordinate the coefficients of 1, t, t^2, ...
struct PlaneCurve {
    std::array<std::vector<Q>,2> c;
    Point2 at(const Q& t) const;
    PlaneCurve part(const Q& from,const Q& to) const; // from > to turns it around
    std::vector<Point2> poles() const;                // of the Bezier curve
};
PlaneCurve bezier(const std::vector<Point2>& poles);
PlaneCurve segment(const Point2& a,const Point2& b);

// 1 if the polynomial rises over [0, 1] (its derivative is positive but for single points), -1 if it falls, 0 otherwise.
int trend(const std::vector<Q>& c);
// Is the polynomial positive over [0, 1]? Between: it may be zero at the ends.
bool positive(const std::vector<Q>& c);
bool positive_between(const std::vector<Q>& c);
// Does the whole curve lie farther than r from m?
bool farther(const PlaneCurve& c,const Point2& m,const Q& r);

using Loop2=std::vector<PlaneCurve>;  // closed: every curve begins where the one before it ends
using Region2=std::vector<Loop2>;     // the outer boundary and its holes, in either direction

// 1 if the closed curve goes counterclockwise, -1 clockwise, 0 without area.
int orientation(const Loop2& l);
// Does the point lie in the region? It may not lie on its boundary.
bool contains(const Region2& r,const Point2& p);

// The boundary of the first region combined in order with the others ('+' unite, '-' subtract, '*' intersect), counterclockwise
// around what is in. A side is a Bezier curve; neighbours share their end pole to the bit. Refused, with the reason: a region
// whose boundary crosses or touches itself, curves that touch without crossing, a result that touches itself in a point.
using Side=std::vector<std::array<double,2>>;
std::vector<std::vector<Side>> boundary(std::vector<Region2> regions,const std::vector<char>& operations={});

}
