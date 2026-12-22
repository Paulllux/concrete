#pragma once
// Mold: model of an operation sequence (parts, supports, conditions), boundary, names and choices.
#include "topology/round.h"
#include <unordered_map>

namespace wkern::mold {
using Point3 = std::array<Surd,3>;

struct CrossingLaterals : Unsupported {
    CrossingLaterals() : Unsupported("crossing cylinder laterals") {}
};

struct Box {
    Point a, b;
    bool cut(const Box& t);
    bool contains(const Point3& p) const;
};
struct Support { Surface d; Box box; };
struct Condition { Id i; int sign; };
struct Part {
    bool fills;
    std::vector<Condition> requirements;
};
struct Model {
    std::vector<Support> surfaces;
    std::vector<Part> parts;
    // Lookup table of the surfaces for append(): surface -> first index (filled up to surfaces.size()).
    std::unordered_map<std::uint64_t,std::vector<Id>> seen;
    std::size_t counted = 0;
    Condition face(Point n, Point p, int sign, Box range);
    Condition round(int axis, Point p, Coord r, int sign, Box range);
    void box(Box b, bool fills);
    void prism(int axis, const std::vector<std::array<Coord,2>>& profile, Coord a, Coord b, bool fills);
    void add(const Operation& op);
};
Model model_of(const std::vector<Operation>& ops,std::vector<Id>& source,
                std::vector<Ignored>& ignored,bool with_names);

struct Side { Id support; int sense; };
struct Flank {
    Id a, b;
    Side forward, back;
    Curve curve;
};
struct Bound {
    std::vector<Point3> points;
    std::vector<Flank> flanks;
    Id contact = none;
};

using Makers = std::vector<std::array<Id,2>>; // Per side the two parts that form the boundary.
Bound slices(const Model& m, Makers* makers = nullptr);
void label(const Model& m, const std::vector<Operation>& ops, const std::vector<Id>& source,
            const BRep& b, Names& names, const Makers* provenance = nullptr);
void label_edges(const BRep& b, const std::vector<Point3>& p, Names& names);
void choose(Model& m, const Operation& op, Id index, const BRep& b, const Names& names,
          std::vector<Ignored>& ignored);
Point3 point(const BRep& b, Id i);
Surface surface(Surface d);
Id face(const BRep& b, Id h);
void split_loops(BRep& b);
BRep connect(const Model& m, Bound g);
int rotate(const Point3& p, int k, const Surface& a, const Surface& b);
bool lies_on(const Point3& p, const Surface& d);

} // namespace wkern::mold
