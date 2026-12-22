#pragma once
// Free route: geometry with a B-rep (surfaces, nodes, volume, mesh) and building it.
#include "core/types.h"
#include "algebra.h"
#include <map>

namespace wkern::freeform {
struct Polytope;
struct CutBound;
struct RingSection;
struct EndCap {
    Point axis;
    Coord height;
    // Nodes in the chart shifted over height along the normalized axis.
    std::map<Id,algebra::Point> local;
    algebra::Fraction extra; // additional rational shift along the axis
    algebra::Fraction axis_parameter; // along the unnormalized axis
    std::shared_ptr<const algebra::Point> center; // local origin for an algebraic translation
};
struct Geometry {
    std::vector<algebra::Point> knots;
    std::vector<algebra::Surface> surfaces;
    std::vector<algebra::Miller> curves;
    std::map<Id,algebra::Point> radians;
    algebra::volume::Computation compute;
    std::function<Mesh(const BRep&)> mesh;
    Point origin{}, axis{0,0,1};
    BigInt size = 1;
    Coord unit = 1;
    std::shared_ptr<const Placement> rotation;
    std::shared_ptr<const AxisPlacement> axis_placement;
    // After dividing local coordinates by size, before placement in the world.
    algebra::Fraction translation; // along the normalized local z axis
    std::map<Id,EndCap> caps;
    // From the given indices on a new local basis holds.
    struct PartChart {
        Id surface,node;
        Point origin,axis;
        BigInt size;
        algebra::Fraction translation;
    };
    std::vector<PartChart> charts;
    std::shared_ptr<const Polytope> polytope;
    std::shared_ptr<const CutBound> cut_bound;
    // Union of two half ring tori. The two nonzero signs give the chosen z half and the x or y half.
    Point torus_halves{};
    bool meridian=false;
    Point bend{}; // center radius, tube radius and length of both straight legs
    std::shared_ptr<const RingSection> ring_section;
};
BRep build(const std::vector<Operation>& ops);
std::string check(const BRep& b);
Fraction volume(const BRep& b);
Mesh triangulate(const BRep& b);
}
