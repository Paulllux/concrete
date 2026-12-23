// The offset of paths of segments and circular arcs in the plane: the points at distance d from them, on one side or all round.
// Every decision is exact, and the result consists of segments and arcs again.
#pragma once
#include "exact/half_plane.h"
#include <stdexcept>
#include <string>
#include <vector>

namespace wkern::face_exact {

// A refusal with its place in the plane, for whoever knows where that plane lies.
struct RefusedAt : std::runtime_error {
    RefusedAt(const std::string& first, double x, double y, const std::string& last = "")
        : std::runtime_error(first + last), before(first), after(last), r(x), t(y) {}
    std::string before, after;
    double r, t;
};

// One open path, or closed paths: the boundary of a region, which lies on their left, first the outer one and then its holes. Pieces
// that follow each other share their end point (the same numbers). Closed paths may not meet themselves or each other.
struct Paths {
    std::vector<std::vector<Piece>> pieces;
    // Per path and piece a number of the caller. Two pieces with one number on the same line or circle give one piece again.
    std::vector<std::vector<int>> origin;
    bool closed = true;
};
struct OffsetPiece {
    Piece s;
    int index = 0;   // of the piece in a row of all paths
    // The origin of the piece to which this one is parallel; of a corner (a round join, or the end of an open path) that of the piece
    // before it, -1 at the begin of an open path.
    int origin = 0;
    bool corner = false;
};
struct OffsetPath { std::vector<OffsetPiece> pieces; bool closed = true; };

// d > 0. side: 1 left (of closed paths: inward), -1 right (outward), 0 all round (an open path only). An open path has round ends;
// its offset on one side runs along with it, all round it has the path on its left. The offset of closed paths runs along with them.
// sharp: at a corner that opens to the side of the offset, the two sides are extended until they meet; otherwise an arc about the
// corner joins them.
//
// The offset is the boundary of what is nearer to the paths than d (sharp: with the corners filled up). So it may fall apart, and
// where nothing is as far as d it is empty.
std::vector<OffsetPath> offset_paths(const Paths& paths, const Ex& d, int side, bool sharp);

} // namespace wkern::face_exact
