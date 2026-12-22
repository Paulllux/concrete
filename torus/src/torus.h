#pragma once
// Torus and Cone as exact surfaces, their classification against a partner and the intersection curves as arcs.
#include "algebra.h"
#include <functional>
#include <variant>

namespace revolution {
using algebra::Fraction;
using algebra::BigInt;
using algebra::Coord;
using algebra::Vector;
using algebra::Point;
using algebra::Real;
using algebra::Surface;

struct Torus {
    Vector p, axis;
    Fraction R, r;
};
struct Cone {
    Vector p, axis; // center of the lower edge, direction from bottom to top
    Coord lower, upper, height;
};
using Partner = std::variant<Surface, Torus, Cone>;

enum class Type {
    unknown, unsupported, empty, together, touch_point, tangent_circle, circle,
    two_circles, villarceau, node, one_loop, two_loops, general,
    touch_points, touch_case, two_knots
};
struct Category {
    Type type = Type::unknown;
    bool filter = false;
};
Category category(const Torus&, const Partner&);
Category category(const Cone&, const Partner&);
const char* name(Type);

using Cell = std::array<std::array<Fraction,2>,3>;
struct TorusParameter {
    Torus surface;
    algebra::volume::Three u,v;
    int sector;
    bool behind;
    Real t,s;
};
struct EndPoint {
    std::function<Point()> make;
    std::function<Cell(int)> range;
    std::shared_ptr<const TorusParameter> torus;
    EndPoint(Point p) : make([p]{return p;}), range([p](int n){return p.enclose(n);}) {}
    EndPoint(std::function<Point()> m,std::function<Cell(int)> b)
        : make(std::move(m)),range(std::move(b)) {}
    operator Point() const { return make(); }
    Cell enclose(int bits) const { return range(bits); }
};
struct Node {
    EndPoint point;
    bool singular = false;
    bool turning_point = false;
    bool edge = false;
};
struct TorusEdge;
struct Arc {
    std::size_t from, until; // index into the nodes, by increasing parameter
    Real low, high;
    std::function<Point(const Fraction&)> sample_point; // open interval
    int chart = 0, branch = 0;
    int orientation = 1; // +1 in increasing direction, -1 in decreasing
    std::function<algebra::volume::Series(const algebra::volume::Series&)> height;
    algebra::volume::Three base{};
    std::shared_ptr<const TorusEdge> torus_edge;
    bool tangential = false;
};
struct Step {
    std::size_t arc;
    int direction;
};
struct Piece {
    std::vector<Step> steps;
    bool closed;
};
struct Place {
    std::size_t arc;
    Real parameter;
};
struct Slice {
    Type type = Type::general;
    std::vector<Node> knots;
    std::vector<Arc> arcs;
    std::vector<Piece> pieces;
};
// Joins arcs through the ordinary nodes and stops at branchings.
void connect(Slice&);
// The first step decides the seam. A node on two neighboring arcs counts once.
int compare(const Slice&,const Piece&,const Place&,const Place&);
Fraction between(const Real&, const Real&);
Slice cut(const Torus&, const Partner&);
Slice cut(const Cone&, const Partner&);
}
