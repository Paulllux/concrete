#pragma once
// Oriented volume of bounded torus and cone laterals from their edges (revolution::flux).
#include "torus.h"
#include <optional>

namespace revolution {

// A branch in one meridian and azimuth chart. For fixed t or s, f stays empty. Otherwise s is the root with the
// given rank in [-1,1] of sum f[j](t) s^j, counted from zero and without duplicates.
struct TorusEdge {
    algebra::volume::Three u,v;
    int sector;
    bool behind;
    Real t0,t1,s0,s1;
    std::vector<algebra::Poly> f;
    int rank;
    std::optional<Torus> source;
};

struct Directed {
    const Arc* arc;
    int direction;  // +1 from -> to, -1 to -> from
    // Subinterval in the increasing arc parameter, also for direction -1. A missing bound uses the
    // corresponding end of the arc.
    std::optional<Real> low = {},high = {};
};
using Edges = std::vector<Directed>;

// Oriented boundary of a region, material on the left seen from outside. The torus picks the representative
// with angular area between 0 and 4π². An explicit correction adds that many whole tori to the raw edge
// contribution.
algebra::volume::Bounds flux(const Torus&, const Edges&, std::size_t bits,
                               std::optional<BigInt> correction = {});
algebra::volume::Bounds flux(const Cone&, const Edges&, std::size_t bits);

// Freely given closed oriented loops in a single chart, with the parameters of algebra::volume::flux. Use this
// entry for your own trims too.
algebra::volume::Bounds chart_flux(const Torus&, const std::vector<algebra::volume::BoundaryFn>&,
                                    std::size_t bits, Vector base = {}, bool behind = false);
algebra::volume::Bounds chart_flux(const Cone&, const std::vector<algebra::volume::BoundaryFn>&,
                                    std::size_t bits, Vector base = {});

} // namespace revolution
