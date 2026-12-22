// Exact geometry in the half-plane (r, t) of a solid of revolution.
//
// Numbers (Ex) are lazily exact: a directed graph of + - * / and roots over rational leaves. A sign query uses
// proven intervals and a separation bound for zero. If the bound is too expensive, algebra::Real is the exact
// fallback. Rational intermediate values are computed exactly at once. Equal subgraphs are shared, so x - x and
// v x v are zero without a sign query.
//
// A region is a set of cycles of pieces (segments and circular arcs) with the region on the left; pieces on r =
// 0 are the axis. New regions arise as a boolean combination of predicates: a given region, "within distance d
// of a set of edge pieces" and r >= 0. All candidate edges are intersected with each other; every part gets a
// sample on the piece itself and is classified left and right.
#pragma once
#include "breuk.h"
#include "inhoud.h"
#include <memory>
#include <utility>
#include <vector>

namespace wkern::face_exact {

using Q = algebra::Fraction;
struct Node;

struct Ex {
    std::shared_ptr<const Node> k;
    Ex();
    Ex(const Q& q);
    Ex(long long n);
    Ex(int n) : Ex((long long)n) {}
    explicit Ex(std::shared_ptr<const Node> p) : k(std::move(p)) {}
    const Q* rational() const;
};
Ex operator+(const Ex& a, const Ex& b);
Ex operator-(const Ex& a, const Ex& b);
Ex operator-(const Ex& a);
Ex operator*(const Ex& a, const Ex& b);
Ex operator/(const Ex& a, const Ex& b);
Ex root(const Ex& a);              // a is mathematically >= 0
int sign(const Ex& a);              // exact
int vgl(const Ex& a, const Ex& b);   // exact
double dbl(const Ex& a);             // approximation
struct Undetermined {};                 // interval too wide at this precision
// Enclosed value with 'bits' bits after the point; throws Undetermined.
algebra::volume::Series approximate(const Ex& a, std::size_t bits);

struct Pt { Ex r, t; };

struct Piece {
    bool arc = false;
    Pt p, q;          // from p to q, the region on the left
    Pt v;             // line: a positive multiple of q - p
    Pt c; Ex R;       // arc: center and radius
    bool ccw = true;  // arc counterclockwise (r to the right, t up)
};
using Cycle = std::vector<Piece>;
using Region = std::vector<Cycle>;
using Choice = std::vector<std::vector<bool>>;   // per cycle per piece

bool on_axis(const Piece& s);

// Consecutive pieces share their end point; pieces on the same surface are merged.
Region normal(const Region& g);
// For measuring: arcs with a center off the axis in pieces of at most a quarter circle.
Region for_measurement(const Region& g);

// Basic shapes in the half-plane (the region on the left, the axis downward).
Region cylinder(const Ex& t0, const Ex& t1, const Ex& r);
Region frustum(const Ex& t0, const Ex& t1, const Ex& r0, const Ex& r1);
Region sphere_disk(const Ex& c, const Ex& R);
Region circle_region(const Pt& c, const Ex& R);          // torus: disk off the axis (clipped at r >= 0)
Region polygon(std::vector<Pt> points);               // profile of revolution, both orientations
Region glue(const Ex& t0, const Ex& t1, const Ex& width);
// Boolean combination: feat 0 = base, 1 = add, 2 = subtract, 3 = intersect; clipped at r >= 0.
Region csg(const std::vector<Region>& shapes, const std::vector<int>& feat);
// Rounds the corners in (r, t) (circular edges of the solid) with radius rho: the arc touches both adjacent
// pieces, its center is the intersection of their surfaces shifted by rho.
Region fillet_edges(const Region& M, const std::vector<std::pair<double,double>>& angles, const Ex& rho, double tol);

// tan of k·3 degrees, exact with roots (3° = 18° − 15°); k = 1 .. 29.
Ex tan_three_degrees(long long k);
// Draft of cylinder faces (lines r = constant): pull = +1/-1 (along +z/-z), neutral plane t = n, slope
// tan_angle; the face tilts around its intersection circle with the neutral plane and runs inward (toward the
// material) in the pull direction. With separation only the part on the pull side. The adjacent faces must be
// perpendicular to the axis.
Region draft(const Region& M, const Choice& chosen, int pull, const Ex& n, const Ex& tan_angle, bool separation);

// Remove faces (direct edit): the gap is closed by the neighbors, each extended over its own surface until they
// meet; neighbors on the same surface become one piece again; if the gap borders the axis, the neighbor runs on
// to the axis.
Region remove(const Region& M, const Choice& chosen);
// Move faces over dt along the axis; the neighbors extend over their surface (or are shortened) to the moved
// surface, at the intersection point closest to the old corner.
Region displace(const Region& M, const Choice& chosen, const Ex& dt);

// Every point within distance d of the solid (d > 0), clipped at r >= 0.
Region grow(const Region& M, const Ex& d);
// Every point of the solid at distance at least d from the boundary (the axis is not a boundary).
Region shrink(const Region& M, const Ex& d);
// Shell with wall thickness t; 'open' = the faces that disappear. Inward: the wall lies in M and is every point
// of M within t of the remaining faces. Outward: the wall lies outside M, within t of the remaining faces and
// within the (extended) surfaces of the openings.
Region shell(const Region& M, const Choice& open, const Ex& t, bool outer);
// Thicken the chosen faces: every point p + s n, 0 <= s <= t, n the outward normal (side -1), inward (+1) or
// both (0); convex folds between chosen faces get a circular sector.
Region thicken(const Region& M, const Choice& chosen, const Ex& t, int side);
// The face through each point (r, t): the piece it lies on and the adjacent pieces on the same surface.
Choice choose(const Region& M, const std::vector<std::pair<double,double>>& points, double tol);

} // namespace wkern::face_exact
