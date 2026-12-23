#pragma once
// Loose faces sewn into shells with a tolerance (definition and sources: proeven/kern/literatuur/sewing.md).
#include "blend/rolling_ball.h"
#include <cstddef>
#include <string>
#include <vector>

namespace wkern::sewing {
// Faces as loops of curves (rolling_ball::Piece), each with its own copy of its edges. Every loop runs with the face on its left,
// seen from the side `sense` names; neighbours may name opposite sides.
struct Shell {
    rolling_ball::Hull hull;
    std::vector<int> face; // per face of the hull its number in the faces given
    std::vector<int> free; // the edges with one face (from 1)
    bool closed() const { return free.empty(); }
};
// Two edges within the tolerance of each other that stay free, because the surfaces do not say where their shared edge would lie.
struct Apart { int a=0,b=0; double distance=0; std::string reason; };
struct Sewn {
    std::vector<Shell> shells;
    double moved=0;             // the largest distance between a shared edge and the two edges given
    std::vector<int> left_out;  // faces given twice (one of them stays) or without area
    std::vector<Apart> apart;
};
// The tolerance decides which edges are partners, the surfaces where their shared edge lies. Refused: edges with more than one
// possible partner, three faces at one edge, surfaces that miss each other at a vertex, faces without a common outside.
Sewn sew(const std::vector<rolling_ball::Piece>& faces,double tolerance);
}
