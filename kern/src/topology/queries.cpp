// Basic geometric queries on a B-rep: loop area, outer loop, cavity and volume.
#include "topology/round.h"
#include <stdexcept>

namespace wkern {
namespace detail {

Curve Skin::curve(Id h) const {
    const auto& a = points[steps[h].begin];
    const auto& b = points[steps[steps[h].next].begin];
    for (int k = 0; k < 3; ++k) if (a[k] != b[k]) return {k};
    throw std::logic_error("edge without length");
}

// With four sides, pair per material sector.
bool Skin::same_sector(Id i, Id j) const {
    const auto& a = pieces[steps[i].piece];
    const auto& b = pieces[steps[j].piece];
    if (a.surface.axis == b.surface.axis) return false;
    const int k = curve(i).axis;
    const Id ending = steps[steps[i].next].begin;
    int direction = points[ending][k] > points[steps[i].begin][k] ? 1 : -1;
    int cross = (a.surface.axis + 1) % 3 == k ? 1 : -1;
    return cross * a.sense * direction == -b.sense;
}

bool cavity(const BRep& bound, const Shell& shell) {
    Id left = none;
    const int axis = bound.round.empty() ? 0 : 1;
    for (Id i : shell.faces) {
        const auto& d = bound.faces[i].surface;
        if (d.axis == axis && (left == none || d.level < bound.faces[left].surface.level))
            left = i;
    }
    if (left == none) throw std::logic_error("shell without side wall");
    return bound.faces[left].sense > 0;
}

// Signed area from the line integral of u dv.
BigInt surface_area(const BRep& bound, Id loop) {
    const auto& l = bound.loops[loop];
    const int axis = bound.faces[l.face].surface.axis;
    const int u = (axis + 1) % 3, v = (axis + 2) % 3;
    BigInt sum;
    Id i = l.begin;
    do {
        const auto& h = bound.half_edges[i];
        const auto& a = bound.points[h.begin];
        i = h.next;
        const auto& b = bound.points[bound.half_edges[i].begin];
        if (b[v] != a[v]) sum += BigInt(a[u]) * (BigInt(b[v]) - a[v]);
    } while (i != l.begin);
    return sum;
}

bool outer_loop(const BRep& bound, Id loop) {
    if (!bound.round.empty()) {
        const auto& v = bound.faces[bound.loops[loop].face];
        return v.surface.axis != 3 && loop_sense(bound, loop) == v.sense;
    }
    return surface_area(bound, loop).sign() == bound.faces[bound.loops[loop].face].sense;
}

} // namespace detail

// The flux of (x,0,0) through the boundary gives the volume.
Fraction volume(const BRep& bound) {
    if (bound.freeform) return freeform::volume(bound);
    if (!bound.exact.empty()) return mold_volume(bound);
    if (!bound.round.empty()) return integral(bound);
    BigInt sum;
    for (const auto& face : bound.faces) {
        if (face.surface.axis != 0) continue;
        BigInt directed;
        for (Id l : face.loops) directed += detail::surface_area(bound, l);
        sum += directed * face.surface.level;
    }
    return {sum, 1000000000};
}

} // namespace wkern
