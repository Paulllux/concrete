#pragma once
// Round routes: B-rep with circular edges, mold, names, mesh and integral.

#include "topology/skin.h"
#include <utility>

namespace wkern {

bool operator<(const SurdPoint& a, const SurdPoint& b);
bool operator==(const SurdPoint& a, const SurdPoint& b);
BRep build_round(const std::vector<Operation>& ops);
Fraction integral(const BRep& bound);
Mesh round_mesh(const BRep& bound);
Mesh round_mesh(const BRep& bound, Coord unit);
bool round_close(const Mesh& mesh);
BRep build_mold(const std::vector<Operation>& ops, Names* names);
void label(const std::vector<Operation>& ops, const BRep& bound, Names& names);
Fraction mold_volume(const BRep& bound);
Mesh mold_mesh(const BRep& bound);
Mesh mold_mesh(const BRep& bound, Coord unit);
std::string mold_check(const BRep& bound);

namespace detail {
bool mold_cavity(const BRep& bound, Id shell);
std::pair<Fraction,Fraction> mold_bounds(const BRep& bound, std::size_t p);

std::pair<Fraction,Fraction> volume_bounds(const BRep& bound, std::size_t p);
int compare(const Surd& a, Coord b);
int distance(const Circle& a, const Circle& b, int sense);
bool on_circle(const SurdPoint& p, const Circle& c);
bool correct_edge(const BRep& b, const Edge& r);
bool correct_surface(const BRep& b, const Face& v, Id h);
int loop_sense(const BRep& b, Id l);

// Axis 0 or 2 with sign for straight lines, otherwise the local arc.
struct Direction { int axis; int sense; Circle circle; };
bool earlier(const SurdPoint& p, const Direction& a, const Direction& b);

struct Trace {
    Id edge; // Profile edge, or none for y edges.
    Id rank; // Angular order around the node for y edges.
    Curve curve;
};

struct RoundedSkin {
    std::vector<SurdPoint> points;
    std::vector<Piece> pieces;
    std::vector<Step> steps;
    std::vector<Trace> traces;

    Curve curve(Id h) const { return traces[h].curve; }
    bool keep(Id h) const;
    bool same_sector(Id i, Id j) const;
};

BRep connect(const RoundedSkin& skin);

} // namespace detail
} // namespace wkern
