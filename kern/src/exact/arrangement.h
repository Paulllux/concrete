// Pieces of the plane (segments and circular arcs) with exact numbers, their arrangement, and the level lines of the distance to a
// set of pieces. Below it: the solids of revolution in their half plane (half_plane.cpp) and the offset of a path (path_offset.cpp).
#pragma once
#include "exact/half_plane.h"
#include <functional>
#include <optional>
#include <utility>
#include <vector>

namespace wkern::face_exact {

// Inside its scope a sign query that needs the exact fallback throws Speculative instead of computing exactly. Whoever catches it
// decides in another proven way.
struct Speculative {};
struct Without {
    Without();
    ~Without();
    Without(const Without&) = delete;
    Without& operator=(const Without&) = delete;
};

inline Pt operator+(const Pt& a, const Pt& b) { return {a.r+b.r,a.t+b.t}; }
inline Pt operator-(const Pt& a, const Pt& b) { return {a.r-b.r,a.t-b.t}; }
inline Pt operator*(const Pt& a, const Ex& k) { return {a.r*k,a.t*k}; }
inline Pt operator/(const Pt& a, const Ex& k) { return {a.r/k,a.t/k}; }
inline Pt neg(const Pt& a) { return {-a.r,-a.t}; }
inline Ex cross(const Pt& a, const Pt& b) { return a.r*b.t - a.t*b.r; }
inline Ex inw(const Pt& a, const Pt& b) { return a.r*b.r + a.t*b.t; }
inline Pt left(const Pt& v) { return {-v.t,v.r}; }
bool same(const Pt& a, const Pt& b);  // the same expression
bool equal(const Pt& a, const Pt& b);

int sense(const Piece& s);
Piece line(const Pt& p, const Pt& q, const Pt& v);
Piece line(const Pt& p, const Pt& q);
Piece arc(const Pt& c, const Ex& R, const Pt& p, const Pt& q, bool ccw);
Piece reversed(const Piece& s);
// Angle of u1 against u2, both measured from a in turning sense z.
int vgl_angle(const Pt& a, const Pt& u1, const Pt& u2, int z);
// Tangent at the start and end point (not normalized), and the unit normals to the left there.
Pt touch_p(const Piece& s);
Pt touch_q(const Piece& s);
std::pair<Pt,Pt> normals(const Piece& s);
bool same_surface(const Piece& a, const Piece& b);
// Common points of two pieces (not on the same surface), and of their full surfaces (line or circle); the other common point of the
// surfaces when x is one, unless they touch there.
void cut(const Piece& a, const Piece& b, std::vector<Pt>& out);
std::vector<Pt> cut_surfaces(const Piece& a, const Piece& b);
std::optional<Pt> other_common_point(const Piece& a, const Piece& b, const Pt& x);
// x on the surface of s: does x lie on the closed piece?
bool on_piece(const Piece& s, const Pt& x);
int order(const Piece& s, const Pt& x, const Pt& y);
Pt sample_point(const Piece& s, const Pt& a, const Pt& b); // halfway between a and b on s
// x lies past the end q of a (a line may not go back; a circle always runs on); order of x and y from there, forward.
bool past(const Piece& a, const Pt& x);
int after(const Piece& a, const Pt& x, const Pt& y);

struct Pred {
    enum OpKind { region, distance, right } kind = region;
    Region g;
    std::vector<Piece> opw;
    Ex d;
};
struct Cand {
    Piece s;
    int pred = 0;
    std::vector<int> own;        // generators of which this piece is the level line
    std::vector<int> skip;    // candidates with a known touch point in a shared end point
    int along = -1;              // an earlier candidate on the same line or circle by construction
    bool sector = false;           // circle around a vertex: check owners
    Pt mid;
};
using Shape = std::function<bool(const std::vector<bool>&)>;

// A part of a candidate on the boundary of the composed shape, the shape on its left, from vertex a to vertex b; members: all
// candidates that coincide there.
struct Edge { Piece s; int a, b, surface; std::vector<int> members; };
// first_fills: where the first predicate holds the other ones do not matter, and are not asked.
std::vector<Edge> arrange(const std::vector<Pred>& preds, std::vector<Cand> cand, const Shape& f, bool first_fills = false);
// Closed loops of edges. Neighbours for which `one` holds, on the same surface, become one edge. touching: loops may touch each other
// in a point; there the loop stays with the part of the shape it bounds. Otherwise that is refused.
std::vector<std::vector<Edge>> loops(const std::vector<Edge>& edges, const std::function<bool(const Edge&,const Edge&)>& one, bool touching);
// Both, as a region.
Region compose(const std::vector<Pred>& preds, std::vector<Cand> cand, const Shape& f);
void add_region(const Region& g, int pred, std::vector<Cand>& cand);
// A point where closed loops of pieces meet themselves or each other, apart from the ends that neighbours share.
std::optional<Pt> meets(const Region& loops);
std::optional<Pt> meets_itself(const Cycle& loop);
// Does the closed loop go around x (not on it)?
bool surrounds(const Cycle& loop, const Pt& x);

struct Chain { std::vector<int> pieces; bool is_closed = false, open_begin = false, open_end = false; };
// Level lines of distance d to the generators on side z (+1 left, -1 right), each oriented with the generator
// on the left.
void level_lines(const Pred& P, const std::vector<Chain>& chains, int z, int pred, std::vector<Cand>& cand);

} // namespace wkern::face_exact
