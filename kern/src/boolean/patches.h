#pragma once
#include "nurbs/box_tree.h"
#include "blend/rolling_ball.h"
#include "nurbs/nurbs.h"
#include <array>
#include <optional>
#include <string>
#include <utility>
#include <vector>

// Free-form solids from patches and their union.
//
//   ["patches", {"patches": [patch, ...]}]          a closed solid
//   ["add", ["patches", {"patches": [...]}]]       union with the solid so far
//
// A patch is a row of rows of control points [[x,y,z], ...] (Bézier, degree = count - 1) or a B-spline patch
// {"degree": [p, q], "knots": [[...], [...]], "poles": [[[x,y,z], ...], ...], "weights": ...}. Sewing: edges
// with the same control points become one edge, the patches get a consistent orientation and every remaining
// closed planar edge loop gets a face. The solid is directed outward.
//
// Union of two closed shells: intersection lines between every pair of faces (edge points of one on the surface
// of the other, then marching over both surfaces), split faces along those lines, classify every part by the
// winding number of the other shell, and cancel coincident planar faces with opposite normals. An intersection
// line may end in a vertex of both shells (touch point).
//
// General boolean of two closed shells (planar faces and rational B-splines, also with an analytic label): kind
// '+' union, '-' difference (a minus b), '*' intersection. Every face is split along the intersection lines
// into regions (a closed intersection line inside a face becomes a hole); a region stays if it lies outside
// (union), inside (intersection) or for a outside and for b inside (difference, b reversed) the other shell.
// Coincident faces: see patches.cpp.
namespace wkern::patches {
nurbs::Solid sew(const parameters::W& solid);
// Sew B-spline patches (also with knots) into a closed shell; free planar edge loops become faces.
nurbs::Solid sew_patches(const std::vector<free11::Patch>& laps);
// Ruled surfaces between consecutive closed sections, piece j of one to piece j of the next, closed by its planar ends.
nurbs::Solid loft(const std::vector<std::vector<nurbs::Curve>>& sections);
nurbs::Solid unite(const nurbs::Solid& a,const nurbs::Solid& b);
nurbs::Solid boolean(const nurbs::Solid& a,const nurbs::Solid& b,char kind);
// Operations on one solid keep the search trees of its patches for the next one. For a solid that is finished: drop those of this thread.
void forget_trees();
// The parts of k before and after t, and the boxes around the pieces of a patch (at least sixteen per direction).
std::pair<nurbs::Curve,nurbs::Curve> clip(nurbs::Curve k,double t);
std::vector<box_tree::Box> patch_boxes(const free11::Patch&);
// The same operation with options (the API, api/concrete_parity.cpp):
//   open_b    b may be an open set of faces (boundary edges without an opposite edge, outside a): '*' keeps the
//             part of a behind the faces (against their normal), '-' the part in front;
//   parts     the result may consist of separate shells (cavities are not assigned);
//   imprint   all regions of a stay, split along the intersection lines with b; nothing of b;
//   faces_a   intersect only these faces of a (empty: all).
//   on_b      (out) every face of a lies on the boundary of b, decided exactly (coincident with a face of b): for a
//             difference with the same sense a is then a part of b and the empty result is proven.
// difference: with '*', filled with a - b as well when both follow from the same regions (no coincident faces).
struct Options {
    bool open_b=false,parts=false,imprint=false;
    std::vector<int> faces_a;
    bool* on_b=nullptr;
    std::optional<nurbs::Solid>* difference=nullptr;
};
nurbs::Solid boolean(const nurbs::Solid& a,const nurbs::Solid& b,char kind,const Options&);
// Separate shells side by side in one solid (a tool of separate parts for booleans).
nurbs::Solid together(const std::vector<nurbs::Solid>& parts);
// The solid a cut along the boundaries of the tools: per piece in which of them it lies (boolean/cells.h). The volumes of the pieces
// add up to that of a, or it refuses.
struct Cell { nurbs::Solid solid; std::vector<bool> inside; };
std::vector<Cell> cells(const nurbs::Solid& a,const std::vector<nurbs::Solid>& tools);
// Does a lie on one side of a plane and b on the other (at most touching)? Then the intersection is empty
// (without volume). Exact: every pole of every edge and patch (positive weights) with orient3d against three
// exact points of the plane. Candidates: a plane perpendicular to a coordinate axis, the planes of the planar
// faces of both, and the plane through two straight edges (one of each) that lie in one plane. Nothing found:
// false (not proven, no verdict).
bool separated(const nurbs::Solid& a,const nurbs::Solid& b);
// If a seam of g (an edge between two faces on the same surface of revolution, a choice of the kernel) lies
// nearly but not exactly in the plane of a planar face of other, g rebuilt with its seams outside those planes
// (boolean/patches_seams.cpp); otherwise nothing. scale: the size of both solids.
std::optional<nurbs::Solid> move_seams(const nurbs::Solid& g,const nurbs::Solid& other,double scale);
// If g has cylinder faces without a patch (nurbs::Solid::cylinder, as the .brep reader makes them), g rebuilt
// with every curved face as an exact rational patch labeled with its surface (boolean/patches_seams.cpp);
// otherwise nothing.
std::optional<nurbs::Solid> as_patches(const nurbs::Solid& g);
// Two cylinders of equal radius whose axes cross (exact): they touch in two points and meet in two ellipses.
bool equal_crossing(const nurbs::Analytic& a,const nurbs::Analytic& b);
// The surface of a face, and whether its outside is that of the surface.
rolling_ball::Surface surface_of(const nurbs::Field& v,bool& sense);
// The cylinder of which a rational Bezier patch is a piece to within the rounding of its poles (boolean/patches_round.cpp).
std::optional<nurbs::Analytic> cylinder_of(const free11::Patch& l);
// g with that cylinder as the label of every patch that crosses an equal cylinder of other; nothing if there is none.
std::optional<nurbs::Solid> round_patches(const nurbs::Solid& g,const nurbs::Solid& other);
// The section of the plane (point c, normal n) with an analytic surface (sphere, cylinder, cone): a conic with
// an angle as parameter (boolean/patches_conic.cpp); nothing if it is not well determined (then march) or if
// there is none.
struct Conic {
    int kind=0;              // 1 cylinder, 2 cone, 3 sphere (as nurbs::Analytic)
    nurbs::P m,e1,e2,z,n,v;   // sphere: center, axes; cylinder: o and the base circle; cone: apex, units ⟂ z
    double cz=0,sign=1,k=0,h=0;
    nurbs::P point(double t) const;
    double angle(nurbs::P p) const;            // the angle of a point on the conic, in (-pi, pi]
    nurbs::Curve arc(double t0,double t1) const; // the piece from t0 to t1 > t0, exact
};
std::optional<Conic> face_slice(const nurbs::Analytic& a,nurbs::P c,nurbs::P n);
// The two circles of a torus in the plane through c across its axis; none if the plane passes beside the tube or (nearly) touches it.
std::vector<Conic> torus_slices(const nurbs::Analytic& a,nurbs::P c);
// Two surfaces of revolution about exactly one axis meet in at most two parallels (boolean/patches_coaxial.cpp): the distance to
// the axis and the height from the point of a along the axis. Nothing when the axes differ or the meridians nearly touch.
struct Parallel { double rho=0,h=0; };
std::optional<std::vector<Parallel>> coaxial_meets(const nurbs::Analytic& a,const nurbs::Analytic& b);
// Where such a parallel of a and b lies in a face on one of them: outside it, or on the edges given (their numbers); inside also
// when that cannot be told (a face with other edges than parallels and meridians).
struct ParallelPlace { enum Kind { inside,boundary,outside } kind=inside; std::vector<int> edges; };
ParallelPlace place_of(const nurbs::Solid& g,const nurbs::Field& v,const nurbs::Analytic& a,const nurbs::Analytic& b,Parallel q,double tol);
// Does a curve lie strictly outside (1) or inside (-1) a cylinder, cone or sphere, further than tol from it? from, to: it starts or
// ends on the surface, and only the part in between counts. 0: neither, or not decided (boolean/patches_side.cpp).
int side_of_surface(const nurbs::Analytic& f,const nurbs::Curve& k,bool from,bool to,double tol);
// Loop finder (boolean/patches_loops.cpp): the surface of one face implicit (plane linear, cylinder, cone and
// sphere as a quadratic form in homogeneous coordinates), composed with the patch of the other. loop_points
// gives points (u, v) on the patch through which every closed intersection loop must pass (on the bounds of a
// subdivision in which no loop fits inside one piece), or decided = false with the reason.
struct Implicit { bool linear=false; double n[4]={0,0,0,0}; double Q[4][4]={}; };
Implicit implicit_face(nurbs::P c,nurbs::P n);
std::optional<Implicit> implicit(const nurbs::Analytic&);
struct LoopOutcome { std::vector<std::array<double,2>> points; bool decided=true; std::string reason; };
LoopOutcome loop_points(const free11::Patch&,const Implicit&,double u0,double u1,double v0,double v1);
// The same for two patches without an implicit form. Every closed intersection loop crosses one of these parameter lines of the
// first patch: the curve, which parameter is fixed (0: u, 1: v), its value, and the range of the other. pieces: where the
// patches do meet; every such loop crosses a line inside one of them, and a crossing found elsewhere is rounding beside a touch point.
struct Region { double u0=0,u1=1,v0=0,v1=1; };
struct LoopLine { nurbs::Curve k; int axis=0; double fixed=0,t0=0,t1=1; };
struct LoopLines { std::vector<LoopLine> lines; std::vector<box_tree::Box> pieces; bool decided=true; std::string reason; };
LoopLines loop_lines(const free11::Patch& a,const Region& ra,const free11::Patch& b,const Region& rb);
nurbs::Solid build(const parameters::W& ops);
}
