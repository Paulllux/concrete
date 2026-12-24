#pragma once
// Internals of the Allplan parity (api/concrete_parity.cpp, api/concrete_queries.cpp,
// api/concrete_polyhedron.cpp): conversions between the API and the general B-rep, parts with cavities, the
// mesh of a solid.
#include "concrete_internal.h"
#include "../src/boolean/patches.h"
#include "../src/blend/rolling_ball.h"
#include <functional>
#include <optional>
#include <string>
#include <vector>

namespace concrete::parity {
namespace nurbs=wkern::nurbs;
using NP=wkern::free11::P;

inline NP np(P p) { return {p.x,p.y,p.z}; }
inline P cp(NP p) { return {p.x,p.y,p.z}; }
inline P plus(P a,P b) { return {a.x+b.x,a.y+b.y,a.z+b.z}; }
inline P min(P a,P b) { return {a.x-b.x,a.y-b.y,a.z-b.z}; }
inline P mul(P a,double k) { return {a.x*k,a.y*k,a.z*k}; }
inline double inp(P a,P b) { return a.x*b.x+a.y*b.y+a.z*b.z; }
inline P uitp(P a,P b) { return {a.y*b.z-a.z*b.y,a.z*b.x-a.x*b.z,a.x*b.y-a.y*b.x}; }
double length(P a);
P unit(P a,const char* what);
void require(bool ok,const std::string& reason);

// Every error of the kernel as Error, prefixed with the operation.
template<class F> auto capture(const std::string& what,F f) -> decltype(f()) {
    try { return f(); }
    catch (const Error&) { throw; }
    catch (const std::exception& e) { throw Error(what+": "+e.what()); }
}

// The outward normal of the surface of a face where it is closest to a point near it, and that closest point (concrete_queries.cpp).
P face_normal(const nurbs::Solid&,int face,P near);
P face_foot(const nurbs::Solid&,int face,P near);
nurbs::Curve kernel(const Curve&);
wkern::rolling_ball::Surface kernel(const SurfaceShape&,const std::string& what);
std::vector<nurbs::Curve> kernel(const Path&);
Curve api(const nurbs::Curve&);
bool closed(const Path&);
// The curve cut at rising parameters in (0, 1); neighbouring pieces share their end pole.
std::vector<nurbs::Curve> cut(const nurbs::Curve&,const std::vector<double>& at);
// A free curve as one piece per span: across a knot it is only finitely smooth, and a fit converges slowly there.
std::vector<nurbs::Curve> spans(const nurbs::Curve&);
// A piece of a path without creases, with the center and radius when it is a circular arc; what is straight is a line.
struct Arc { nurbs::Curve c; std::optional<NP> m; double r=0; };
// The curve cut at its creases, and halfway when it is closed. size: of what it is part of.
std::vector<Arc> smooth_pieces(const nurbs::Curve&,double size);
// Closed paths in one plane: the first loop counterclockwise about its normal n, the others (holes) clockwise. c: a point of the
// plane, size: the largest distance from c.
struct PlanarLoops { std::vector<nurbs::Loop> loops; NP n,c; double size=0; };
PlanarLoops planar_loops(const std::vector<Path>&,const std::string& what);
// The solid that a planar profile sweeps along d between two sections: the maps take each point of the profile along the line
// with direction d through it, to the begin and to the end. Its last two faces are the caps (concrete_profile.cpp).
Solid prism(const std::vector<Path>& profile,P d,const std::function<NP(NP)>& from,const std::function<NP(NP)>& to);
// The solid inside a surface other than a plane, long enough to cover everything within `size` of its center; of a cone the nappe on
// the side of its axis (concrete_limits.cpp).
Solid inside(const SurfaceShape&,double size);
// A closed or open profile carried along a path with a rotation-minimizing frame, wherever it lies; its last two faces are the
// caps (concrete_parity.cpp). at_end: where the motion takes a point.
Solid carried(const Path& profile,const Path& path,const std::string& what,std::function<NP(NP)>* at_end=nullptr);
std::vector<nurbs::Curve> sketch_curves(const Sketch&); // concrete.cpp
// Same, with per curve the center of an arc (nothing for a segment), exact where possible
// (src/sweep/sketch_arc.h).
std::vector<nurbs::Curve> sketch_curves(const Sketch&,std::vector<std::optional<nurbs::P>>& center_points);
std::shared_ptr<State> exact_recipe(std::vector<ExactOp>); // concrete.cpp: recipe through the exact kernel

// A solid from the general B-rep; open: a sheet solid (edges with a single face).
Solid free_solid(nurbs::Solid g,bool open=false);
// The general B-rep of a solid (exact solids via their STEP, once).
const nurbs::Solid& shape(const Solid&,const char* what);
// The hull of a B-rep (STEP round trip in memory), for the rolling-ball and offset routes.
wkern::rolling_ball::Hull hull(const nurbs::Solid&);
// Connected parts, each with the cavities inside it (inward-oriented shells).
std::vector<nurbs::Solid> split(nurbs::Solid);
// Result of a boolean with separate shells: one part with cavities, or separate parts without.
nurbs::Solid pack(nurbs::Solid,const char* what);
// Signed volume from a mesh (sign: oriented outward or inward).
double directed_volume(const nurbs::Solid&);
// Area and centroid of an open sheet solid: planar faces (Green along the boundary) and full patches exactly
// with Gauss-Legendre; of trimmed curved faces the area by quadrature along their edges and the centroid from a fine mesh.
void open_size(const nurbs::Solid&,Mass&);
// A box as B-rep with planar faces: corner o, edges along the (orthonormal) axes ex, ey, ez.
nurbs::Solid box(P o,P ex,P ey,P ez,double a,double b,double c);
}
