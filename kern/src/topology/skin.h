#pragma once
// Skin: boundary pieces with shared points, and connecting them into a B-rep.

#include "core/types.h"

namespace wkern::detail {

// Pieces share points and the same subdivision of their edges.
struct Piece {
    Surface surface;
    int sense;

    bool attach(const Piece& neighbor) const {
        return sense == neighbor.sense && surface.axis == neighbor.surface.axis && surface.level == neighbor.surface.level
            && (surface.axis != 3 || surface.circle == neighbor.surface.circle);
    }
};
struct Step { Id begin, next, piece; };

struct Skin {
    std::vector<Point> points;
    std::vector<Piece> pieces;
    std::vector<Step> steps;

    Curve curve(Id h) const;
    bool same_sector(Id i, Id j) const;

    void add(Surface surface, int sense, const std::vector<Id>& perimeter) {
        const Id piece = Id(pieces.size()), start = Id(steps.size());
        pieces.push_back({surface, sense});
        for (Id p : perimeter)
            steps.push_back({p, Id(steps.size()) + 1, piece});
        steps.back().next = start;
    }
};

BRep connect(const Skin& skin);
bool outer_loop(const BRep& bound, Id loop);
bool cavity(const BRep& bound, const Shell& shell);

} // namespace wkern::detail
