#pragma once
// Concrete: the C++ API on the kernel. Solids as value objects, operations as functions.
//
//   using namespace concrete;
//   Solid put = Solid::block({0,0,0},{2000,1500,1800})
//             - Solid::block({150,150,150},{1700,1200,1700})
//             - Solid::cylinder({-10,750,900},{1,0,0},250,200);
//   put = put.chamfered({put.edge_at({1000,0,1800})}, 30);
//   Mass m = put.mass();
//   Display w = put.display(0.5);   // mesh per face for the viewport
//   put.write_step("put.step");
//
// Lengths in mm, angles in degrees. A solid is immutable: every operation returns a new solid; copying
// is cheap (shared state). An operation the kernel cannot do exactly throws concrete::Error with the
// reason; a different solid never comes out silently.
//
// Behind the scenes: as long as a solid consists of primitives, booleans and edge operations, it keeps
// its recipe for the exact kernel (integer µm, exact measures); free forms (extruded sketch, loft, sweep)
// and whatever the exact kernel refuses go to the general B-rep with NURBS faces (booleans, fillets with
// the rolling ball). See native/kern/docs/API.md.
#include <array>
#include <cstdint>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>

namespace concrete {

struct P {
    double x=0,y=0,z=0;
};

struct Error : std::runtime_error {
    using std::runtime_error::runtime_error;
};

// A closed planar sketch in the plane through o with perpendicular axes u and v. The nodes run
// counter-clockwise about u x v. Each node starts the piece to the next node (the last closes on the first):
// a line, or a circular arc with radius |r| (r > 0 counter-clockwise, less than a half circle unless large).
struct Sketch {
    struct Node { double x=0,y=0,r=0; bool large=false; };
    P o{0,0,0},u{1,0,0},v{0,1,0};
    std::vector<Node> nodes;
    Sketch& line(double x,double y) { nodes.push_back({x,y}); return *this; }
    Sketch& arc(double x,double y,double r,bool large=false) { nodes.push_back({x,y,r,large}); return *this; }
    static Sketch rectangle(P o,P u,P v,double width,double height);
    static Sketch circle(P center_point,P u,P v,double radius);
};

enum class FaceKind { plane, cylinder, cone, sphere, torus, bspline };
const char* name(FaceKind);

struct Mass {
    double volume=0,total_area=0;           // mm³, mm²
    double volume_error=0,area_error=0; // absolute error bound
    P centroid;                           // mm
    std::array<std::array<double,3>,3> inertia{}; // central, density 1, mm^5
    bool exact=true; // false: centroid and inertia from the fine mesh (free forms)
};

// Mesh for the viewport. Own vertices per face (normals per face), triangles contiguous per face.
struct Display {
    std::vector<float> points;          // x,y,z per vertex, mm
    std::vector<float> normals;        // x,y,z per vertex, unit, outward
    std::vector<std::uint32_t> triangles; // three vertices per triangle, counter-clockwise seen from outside
    // Triangles [first, first+count); inner: a point on the face, away from its edges.
    struct Face { int id; FaceKind kind; std::uint32_t first,count; P inner; };
    std::vector<Face> faces;
    struct Edge { int id; int face_a,face_b; std::vector<float> points; }; // polyline x,y,z
    std::vector<Edge> edges;
    std::vector<int> face_per_triangle() const;
};

struct State;

class Solid {
public:
    Solid(); // empty
    // Primitives. axis: a direction (need not be a unit vector).
    static Solid block(P corner,P sizes);
    static Solid cylinder(P base,P axis,double radius,double height);
    static Solid cone(P base,P axis,double radius_lower,double radius_upper,double height);
    static Solid sphere(P center,double radius);
    static Solid torus(P center,P axis,double large_radius,double tube_radius);
    // Sketch over depth along -(u x v), with draft in degrees (positive: walls outward).
    static Solid extrusion(const Sketch&,double depth,double draft=0);
    // Polygon (radius, height) about the axis through base, full revolution.
    static Solid revolution(const std::vector<std::array<double,2>>& profile,P base,P axis);
    // Profile (closed polygon in 3D, or circle: center + radius) along a polygonal path
    // (at least three nodes), with mitred or rounded corners.
    static Solid sweep(const std::vector<P>& profile,const std::vector<P>& path,bool rounded_corners=false);
    static Solid sweep_circle(P center_point,double radius,const std::vector<P>& path,bool rounded_corners=false);
    // Ruled surfaces between consecutive sections with equal node counts (segments and arcs pairwise).
    static Solid loft(const std::vector<Sketch>& sections);

    Solid fuse(const Solid&) const;
    Solid difference(const Solid&) const;
    Solid section(const Solid&) const;
    Solid operator+(const Solid& b) const { return fuse(b); }
    Solid operator-(const Solid& b) const { return difference(b); }
    Solid operator*(const Solid& b) const { return section(b); }
    Solid shifted(P d) const;
    Solid rotated(P point,P axis,double degrees) const;

    // Edge operations (ids from display() or edge_at()).
    Solid chamfered(const std::vector<int>& edges,double distance) const;
    Solid filleted(const std::vector<int>& edges,double radius) const;
    // Hollow with wall thickness; the chosen faces become openings. Offset: d > 0 grows.
    Solid shell(const std::vector<int>& open_faces,double thickness) const;
    Solid offset(double distance) const;

    bool empty() const;
    int num_faces() const;
    int num_edges() const;
    FaceKind face_kind(int face) const;
    int edge_at(P point) const; // closest edge
    int face_at(P point) const;  // closest face
    P point_in_face(int face) const;
    P middle_of_edge(int edge) const;

    Mass mass() const; // the empty solid: all 0
    // chord: largest distance between mesh and face in mm.
    Display display(double chord=0.5) const;
    void write_step(const std::string& path) const;
    void write_stl(const std::string& path) const;
    std::string recipe() const; // recipe for the exact kernel (JSON), empty for a free form
    std::string route() const;  // "exact" or "nurbs"

    explicit Solid(std::shared_ptr<const State>);
    const std::shared_ptr<const State>& state() const { return t_; }
private:
    std::shared_ptr<const State> t_;
};

// =====================================================================================================
// Allplan parity: Allplan's 3D operations (NemAll_Python_Geometry: BRep3D, Polyhedron3D and the free
// functions) on this kernel. Overview with the Allplan name and the status per operation:
// docs/ALLPLAN_API.md. Source: api/concrete_parity.cpp, api/concrete_queries.cpp, api/concrete_polyhedron.cpp.
// =====================================================================================================

// Space curve: clamped rational B-spline on [0, 1]. Line, polyline and circular arc are exact.
struct Curve {
    int degree=1;
    std::vector<double> knots;    // full vector (degree+1 times 0 ... degree+1 times 1); empty: uniform spans
    std::vector<P> poles;
    std::vector<double> weights; // empty: all 1
    static Curve line(P a,P b);
    // Circular arc about center m in the plane perpendicular to axis, from begin over degrees (counter-clockwise
    // about axis).
    static Curve arc(P m,P axis,P begin,double degrees);
    static Curve spline(int degree,std::vector<P> poles,std::vector<double> knots={},std::vector<double> weights={});
    P point(double t) const;
    P begin() const { return poles.front(); }
    P ending() const { return poles.back(); }
};
// Connected curves (Allplan Path3D, Polyline3D, Polygon3D); closed when the end is the begin.
using Path=std::vector<Curve>;
Path polyline(const std::vector<P>& points,bool closed=false);
Path as_path(const Sketch&);

// ---------------------------------------------------------------- building
// CreateFrustumOfPyramid: rectangle length x width in the plane (o, u, v), top face at height along
// u x v, indented inward on every side.
Solid pyramid_frustum(P o,P u,P v,double length,double width,double height,double indent);
// CreateRevolvedBRep3D: sketch about the axis through o over degrees (0 < degrees <= 360).
Solid revolution(const Sketch& profile,P o,P axis,double degrees);
// CreateLoftedBRep3D with inner profiles: the loft of the outer profiles minus that of the inner profiles.
Solid loft(const std::vector<Sketch>& outer,const std::vector<Sketch>& inner);
// Same with the sections as closed paths in space (Allplan passes Polyline3D): the points enter the kernel
// exactly, without the detour through a sketch plane (o + u x + v y rounds: a section at x = -120 landed
// on -119.99999999999999 and no longer coincided with a face at x = -120).
Solid loft(const std::vector<Path>& outer,const std::vector<Path>& inner);
// CreatePlanarBRep3D: a planar face inside a closed path, with holes: an open sheet solid.
Solid face_piece(const Path& edge,const std::vector<Path>& holes={});
// CreatePatchBRep3D: one patch per closed path. Planar path: a planar face; otherwise a Coons patch from four
// (or three) polynomial boundary curves. Open sheet solids.
std::vector<Solid> patches_from_edges(const std::vector<Path>& edges);
// A ruled surface between two paths with equal piece counts (open sheet solid), e.g. as a cutting surface.
Solid ruled_face(const Path& a,const Path& b);
// CreateRailSweptBRep3D: the profile (closed: capped into a solid) along one rail (translated in parallel)
// or two rails (begin and end of the profile follow rail 1 and rail 2: rotate and, with scale_by, scale
// uniformly). Rails start at the begin and end point of the profile.
Solid rail_sweep(const Path& profile,const Path& rail1,const Path& rail2={},bool scale_by=true);
// CreateSweptBRep3D along a curve: the profile along the path, co-rotating with a rotation-minimizing frame
// (or translated in parallel). The path starts at the profile.
Solid sweep_along(const Path& profile,const Path& path,bool corotate=true);
// Open sheet solid (face, patch, ruled surface) or closed solid.
bool is_open(const Solid&);
// CreateBRep3D(brep, faceindex): one face of a solid as an open sheet solid.
Solid face_loose(const Solid&,int face);
// Mirror and scale (Transform): mirror in the plane through point with normal; scale about center.
Solid mirrored(const Solid&,P point,P normal);
Solid scaled(const Solid&,double factor,P center={0,0,0});

// ---------------------------------------------------------------- booleans with lists
Solid fuse(const Solid& a,const std::vector<Solid>& b);
Solid difference(const Solid& a,const std::vector<Solid>& b);
Solid section(const Solid& a,const std::vector<Solid>& b);

// ---------------------------------------------------------------- cutting and splitting
// GetParts: the connected parts, each with its cavities.
std::vector<Solid> parts(const Solid&);
// CutBrepWithPlane: (part on the side of the normal, part behind it); an empty side is Solid().
std::pair<Solid,Solid> cut_with_face(const Solid&,P point,P normal);
// MakeSectionWithSurfaces: the solid cut by an open sheet solid that passes all the way through it;
// first the parts behind the faces (against their normal), then those in front.
std::vector<Solid> cut_with_faces(const Solid&,const Solid& faces);

// ---------------------------------------------------------------- face operations
// ImprintProfileOnFaces: the profile imprinted on the chosen faces perpendicular to its plane (or along
// direction); the faces are split, the shape stays. new_faces: the faces that came from the chosen ones.
struct Imprint { Solid solid; std::vector<int> new_faces; };
Imprint imprinting(const Solid&,const std::vector<int>& faces,const Path& profile,P direction={0,0,0});
// FaceShell: hollow with wall thickness inward; the chosen faces become openings (curved walls too:
// exact kernel, or a 2.5D solid on the general B-rep).
Solid shell(const Solid&,const std::vector<int>& open_faces,double thickness);
// FaceOffset: the chosen faces moved by distance along their outward normal; the neighbors follow.
Solid faces_shifted(const Solid&,const std::vector<int>& faces,double distance);
// DeleteFace(s) with healing: the neighbors are extended until they close the hole.
Solid faces_away(const Solid&,const std::vector<int>& faces);

// ---------------------------------------------------------------- queries
// Colliding: the interiors overlap (touching is no collision). Intersecting: overlap or touch.
bool collide(const Solid&,const Solid&);
bool cutting(const Solid&,const Solid&);
// FindMinDistancePoint: the closest point of the boundary.
struct FootPoint { P point; double distance=0; int face=-1; };
FootPoint closest_point(const Solid&,P);
// IntersectRayBRep / PickFace: first hit along the ray (t >= 0); negative_first: first t <= 0.
struct Hit { bool touch=false; P point,normal; int face=-1; double t=0; };
Hit radius(const Solid&,P origin,P direction,bool negative_first=false);
// PickEdge(s): edges within search_radius of the ray, closest first (distance to the ray).
struct EdgeChoice { int edge=-1; double distance=0; P point; };
std::vector<EdgeChoice> choose_edges(const Solid&,P origin,P direction,double search_radius);
// CalcMinMax and CalcProjectedMinMax (in orthonormal axes ex, ey, ez): exact bounding box.
struct Box { P low,high; };
Box bounds(const Solid&);
Box bounds(const Solid&,P ex,P ey,P ez);
// CalculateNormal: outward normal of the boundary at the closest point.
P normal(const Solid&,P point);
// PickVertex: vertices within search_radius of the ray, closest first.
struct AngleChoice { int point=-1; double distance=0; P place; };
std::vector<AngleChoice> choose_vertices(const Solid&,P origin,P direction,double search_radius);
// DeterminePosition: -1 inside, 0 on the boundary (within tol), 1 outside.
int location(const Solid&,P point,double tol=1e-9);

// ---------------------------------------------------------------- between mesh and B-rep
// Polyhedron3D: points and faces (polygons, counter-clockwise seen from outside), shared vertices.
struct Polyhedron { std::vector<P> points; std::vector<std::vector<int>> faces; };
Polyhedron polyhedron(const Solid&); // BRep -> Polyhedron: the kernel's closed mesh, planar faces whole
Solid from_polyhedron(const Polyhedron&);                // Polyhedron -> exact B-rep, coplanar neighbors merged

// ---------------------------------------------------------------- face-by-face builder (BRep3DBuilder)
// A solid from its boundary: vertices, edges (line, circle, ellipse, B-spline between two vertices),
// faces with a surface (plane, cylinder, cone, sphere, torus, B-spline) and loops. For reading B-reps
// from other programs (Parasolid, STEP): the input must be exact; done() checks that (every edge and every
// vertex on the surfaces of its faces up to rounding noise, closed and oriented) and refuses otherwise with
// the reason. Nothing is glued together "tolerantly".
//
// Natural normal of a surface: plane: axis; cylinder, cone, torus: away from the axis; sphere: away from the
// center; B-spline: du x dv. sense = true: the outward normal of the face is the natural normal.
struct SurfaceShape {
    FaceKind kind=FaceKind::plane;
    P o{0,0,0};            // plane: a point; otherwise the center (on the axis)
    P axis{0,0,1};           // plane: normal; otherwise the axis
    P x{0,0,0};            // x axis (perpendicular to axis; zero: arbitrary)
    double radius=0;       // cylinder, sphere; cone: radius in the plane through o; torus: tube radius
    double large_radius=0; // torus: radius of the center circle
    double half_angle=0;   // cone, degrees (-90, 90): the radius grows along axis with tan(half_angle)
    int degree_u=0,degree_v=0;                    // B-spline (clamped, knots on every interval)
    std::vector<double> knots_u,knots_v;      // full vectors
    std::vector<std::vector<P>> poles;          // [u][v]
    std::vector<std::vector<double>> weights; // empty: all 1
};
// Shape of an edge between two vertices (from == to: closed edge, e.g. a full circle).
struct EdgeShape {
    enum OpKind { line, circle, ellipse, spline } kind=line;
    P o{0,0,0},axis{0,0,1},x{0,0,0}; // circle, ellipse: center, normal, major axis; the edge runs CCW about axis
    double radius=0,small_radius=0; // circle: radius; ellipse: semi-major (along x) and semi-minor axis
    // spline: clamped (rational) B-spline on an arbitrary knot interval; the edge is the piece between the
    // foot points of the two vertices (in the direction from -> to).
    int degree=0;
    std::vector<double> knots;
    std::vector<P> poles;
    std::vector<double> weights;
};
class Builder {
public:
    int vertex(P);                                   // AddVertex: index from 0
    int edge(int from,int to,const EdgeShape&);      // AddEdge: index from 1
    int face(const SurfaceShape&,bool sense=true);             // AddFace: index from 0
    // AddLoop: edge indices, negative = against the edge. Every loop runs with the face on its left,
    // seen from outside (outer loop counter-clockwise, holes clockwise).
    void loop(int face,const std::vector<int>& edges);
    // Validity without building: empty = valid, otherwise one line per problem.
    std::vector<std::string> validation() const;
    Solid done() const; // Complete: validation, then the solid (or Error with the first reason)
    double bound() const;  // rounding bound of the validation in mm (1e-10 of the size of the solid)
private:
    struct Edge_ { int from,to; EdgeShape shape; };
    struct Face_ { SurfaceShape surface; bool sense; std::vector<std::vector<int>> loops; };
    std::vector<P> points_;
    std::vector<Edge_> edges_;
    std::vector<Face_> faces_;
};
// Volume, area and centroid from the kernel's quadrature, also for free forms (where the centroid of
// mass() comes from the mesh). No inertia (zero).
Mass mass_quadrature(const Solid&);

} // namespace concrete

#include "model.h" // editable model: build tree with stable names (docs/API.md)
