#pragma once
// Internals of the Allplan parity (api/concrete_parity.cpp, api/concrete_queries.cpp,
// api/concrete_polyhedron.cpp): conversions between the API and the general B-rep, parts with cavities, the
// mesh of a solid.
#include "concrete_internal.h"
#include "../src/boolean/patches.h"
#include "../src/blend/rolling_ball.h"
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

nurbs::Curve kernel(const Curve&);
std::vector<nurbs::Curve> kernel(const Path&);
Curve api(const nurbs::Curve&);
bool closed(const Path&);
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
std::vector<nurbs::Solid> split(const nurbs::Solid&);
// Result of a boolean with separate shells: one part with cavities, or separate parts without.
nurbs::Solid pack(const nurbs::Solid&,const char* what);
// Signed volume from a mesh (sign: oriented outward or inward).
double directed_volume(const nurbs::Solid&);
// Area and centroid of an open sheet solid: planar faces (Green along the boundary) and full patches exactly
// with Gauss-Legendre; trimmed curved faces from a fine mesh.
void open_size(const nurbs::Solid&,Mass&);
// A box as B-rep with planar faces: corner o, edges along the (orthonormal) axes ex, ey, ez.
nurbs::Solid box(P o,P ex,P ey,P ez,double a,double b,double c);
}
