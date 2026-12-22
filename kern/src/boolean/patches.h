#pragma once
#include "nurbs/box_tree.h"
#include "nurbs/nurbs.h"
#include <array>
#include <optional>
#include <string>
#include <utility>
#include <vector>

// Free-form solids from patches and their union.
//
//   ["lappen", {"lappen": [patch, ...]}]          a closed solid
//   ["plus", ["lappen", {"lappen": [...]}]]       union with the solid so far
//
// A patch is a row of rows of control points [[x,y,z], ...] (Bézier, degree = count - 1) or a B-spline patch
// {"graad": [p, q], "knopen": [[...], [...]], "polen": [[[x,y,z], ...], ...], "gewichten": ...}. Sewing: edges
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
nurbs::Solid unite(const nurbs::Solid& a,const nurbs::Solid& b);
nurbs::Solid boolean(const nurbs::Solid& a,const nurbs::Solid& b,char kind);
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
struct Options { bool open_b=false,parts=false,imprint=false; std::vector<int> faces_a; bool* on_b=nullptr; };
nurbs::Solid boolean(const nurbs::Solid& a,const nurbs::Solid& b,char kind,const Options&);
// Separate shells side by side in one solid (a tool of separate parts for booleans).
nurbs::Solid together(const std::vector<nurbs::Solid>& parts);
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
// Loop finder (boolean/patches_loops.cpp): the surface of one face implicit (plane linear, cylinder, cone and
// sphere as a quadratic form in homogeneous coordinates), composed with the patch of the other. loop_points
// gives points (u, v) on the patch through which every closed intersection loop must pass (on the bounds of a
// subdivision in which no loop fits inside one piece), or decided = false with the reason.
struct Implicit { bool linear=false; double n[4]={0,0,0,0}; double Q[4][4]={}; };
Implicit implicit_face(nurbs::P c,nurbs::P n);
std::optional<Implicit> implicit(const nurbs::Analytic&);
struct LoopOutcome { std::vector<std::array<double,2>> points; bool decided=true; std::string reason; };
LoopOutcome loop_points(const free11::Patch&,const Implicit&,double u0,double u1,double v0,double v1);
nurbs::Solid build(const parameters::W& ops);
}
