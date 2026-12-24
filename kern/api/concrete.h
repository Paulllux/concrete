#pragma once
// Concrete: the C++ API on the kernel. Solids as value objects, operations as functions.
//
//   using namespace concrete;
//   Solid manhole = Solid::block({0,0,0},{2000,1500,1800})
//             - Solid::block({150,150,150},{1700,1200,1700})
//             - Solid::cylinder({-10,750,900},{1,0,0},250,200);
//   manhole = manhole.chamfered({manhole.edge_at({1000,0,1800})}, 30);
//   Mass m = manhole.mass();
//   Display w = manhole.display(0.5);   // mesh per face for the viewport
//   manhole.write_step("manhole.step");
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
    static Sketch circle(P center,P u,P v,double radius);
};

enum class FaceKind { plane, cylinder, cone, sphere, torus, bspline };
const char* name(FaceKind);

struct Mass {
    double volume=0,area=0;           // mm³, mm²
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
    std::vector<int> triangle_faces() const;
};

// Chamfer of one edge (and of the tangent chain it belongs to). The contact line on a side face lies at a distance from the
// edge, measured straight in the plane perpendicular to the edge.
struct Chamfer {
    int edge=-1;
    double distance=0; // on the reference face
    double second=0;   // on the other face; 0: the same as distance
    double degrees=0;  // instead of second: the angle between the chamfer and the reference face
    int face=-1;       // the reference face, one of the two at the edge; not needed when both distances are equal
};

// Draft of one face: planar, or a cylinder or cone along the pull direction. The face turns about its section with the neutral
// plane (through point, perpendicular to normal) until its outward normal n has n . pull = sin(degrees); positive: the body gets
// narrower along the pull. Faces tangent to it take the same draft.
struct Draft {
    int face=-1;
    double degrees=0;
    P point,normal{0,0,1};
};

struct State;

class Solid {
public:
    Solid(); // empty
    // Primitives. axis: a direction (need not be a unit vector).
    static Solid block(P corner,P sizes);
    static Solid cylinder(P base,P axis,double radius,double height);
    static Solid cone(P base,P axis,double radius_bottom,double radius_top,double height);
    static Solid sphere(P center,double radius);
    static Solid torus(P center,P axis,double major_radius,double tube_radius);
    // Sketch over depth along -(u x v), with draft in degrees (positive: walls outward).
    static Solid extrusion(const Sketch&,double depth,double draft=0);
    // Polygon (radius, height) about the axis through base, full revolution.
    static Solid revolution(const std::vector<std::array<double,2>>& profile,P base,P axis);
    // Profile (closed polygon in 3D, or circle: center + radius) along a polygonal path
    // (at least three nodes), with mitred or rounded corners.
    static Solid sweep(const std::vector<P>& profile,const std::vector<P>& path,bool rounded_corners=false);
    static Solid sweep_circle(P center,double radius,const std::vector<P>& path,bool rounded_corners=false);
    // Ruled surfaces between consecutive sections with equal node counts (segments and arcs pairwise).
    static Solid loft(const std::vector<Sketch>& sections);

    Solid fuse(const Solid&) const;
    Solid difference(const Solid&) const;
    Solid intersection(const Solid&) const;
    Solid operator+(const Solid& b) const { return fuse(b); }
    Solid operator-(const Solid& b) const { return difference(b); }
    Solid operator*(const Solid& b) const { return intersection(b); }
    Solid translated(P d) const;
    Solid rotated(P point,P axis,double degrees) const;

    // Edge operations (ids from display() or edge_at()).
    Solid chamfered(const std::vector<int>& edges,double distance) const;
    // Every edge with its own distances: two distances, or a distance and an angle.
    Solid chamfered(const std::vector<Chamfer>&) const;
    Solid filleted(const std::vector<int>& edges,double radius) const;
    // Faces with a draft angle for a mould that opens along pull; the edges and vertices follow.
    Solid drafted(const std::vector<Draft>&,P pull={0,0,1}) const;
    // Hollow with wall thickness; the chosen faces become openings. Offset: d > 0 grows.
    Solid shell(const std::vector<int>& open_faces,double thickness) const;
    Solid offset(double distance) const;

    bool empty() const;
    int face_count() const;
    int edge_count() const;
    FaceKind face_kind(int face) const;
    int edge_at(P point) const; // closest edge
    int face_at(P point) const;  // closest face
    P point_in_face(int face) const;
    P edge_midpoint(int edge) const;
    std::array<int,2> faces_at_edge(int edge) const; // left and right of the edge, seen from outside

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
    // Circular arc about center m in the plane perpendicular to axis, from start over degrees (counter-clockwise
    // about axis).
    static Curve arc(P m,P axis,P start,double degrees);
    static Curve spline(int degree,std::vector<P> poles,std::vector<double> knots={},std::vector<double> weights={});
    P point(double t) const;
    P start() const { return poles.front(); }
    P end() const { return poles.back(); }
};
// Connected curves (Allplan Path3D, Polyline3D, Polygon3D); closed when the end is the begin.
using Path=std::vector<Curve>;
Path polyline(const std::vector<P>& points,bool closed=false);
Path as_path(const Sketch&);
double length(const Path&);

// The path at a distance from a planar path (build123d: offset_2d): concrete cover, formwork, the axis of a bar beside an edge.
// Every point of the result has exactly that distance to the path and nothing of the path is nearer, so it may fall apart into
// several paths, and where nothing is that far from the path it is empty.
//   closed path: outward for a positive distance, inward for a negative one; the results run along with the path.
//   open path:   all round with round ends (both), or beside it on the left or right side, seen against `normal`; these run along with
//                the path. A negative distance is the other side.
// kind: what joins two sides at a corner that opens to the side of the offset: an arc about the corner, or (intersection) the two
// sides extended until they meet; refused where they never do. A piece of the path gives one piece of the result, or more where
// another piece lies between.
// Lines and arcs give lines and arcs, decided exactly. A free curve is replaced by arcs within `tolerance` that join smoothly, and
// their offset is exact. Refused at a cusp of the curve, and where the number of resulting paths depends on the tolerance.
enum class Kind { arc, intersection };
enum class Side { both, left, right };
struct OffsetPaths {
    std::vector<Path> paths;
    // The distance of the path to any point of the result differs by no more than this from the one asked for (proven); 0 for lines
    // and arcs.
    double deviation=0;
};
OffsetPaths offset_2d(const Path& path,double distance,Kind kind=Kind::arc,Side side=Side::both,P normal={0,0,1},
                      double tolerance=1e-3);
// The same for the boundary of a region, the outer path and then its holes: grown for a positive distance, shrunk for a negative one.
OffsetPaths offset_2d(const std::vector<Path>& region,double distance,Kind kind=Kind::arc,double tolerance=1e-3);

// ---------------------------------------------------------------- building
// CreateFrustumOfPyramid: rectangle length x width in the plane (o, u, v), top face at height along
// u x v, indented inward on every side.
Solid pyramid_frustum(P o,P u,P v,double length,double width,double height,double indent);
// CreateRevolvedBRep3D: sketch about the axis through o over degrees (0 < degrees <= 360).
Solid revolution(const Sketch& profile,P o,P axis,double degrees);
// A planar profile of any curves (the outer boundary, then its holes) moved along `by`, in any direction outside its plane, or
// turned about an axis in its plane (0 < degrees <= 360). Lines, and arcs that sweep a cylinder, cone, sphere or torus, give those.
Solid extrusion(const std::vector<Path>& profile,P by);
Solid revolution(const std::vector<Path>& profile,P o,P axis,double degrees);
// CreateLoftedBRep3D with inner profiles: the loft of the outer profiles minus that of the inner profiles.
Solid loft(const std::vector<Sketch>& outer,const std::vector<Sketch>& inner);
// Same with the sections as closed paths in space (Allplan passes Polyline3D): the points enter the kernel
// exactly, without the detour through a sketch plane (o + u x + v y rounds: a section at x = -120 landed
// on -119.99999999999999 and no longer coincided with a face at x = -120).
Solid loft(const std::vector<Path>& outer,const std::vector<Path>& inner);
// CreatePlanarBRep3D: a planar face inside a closed path, with holes: an open sheet solid.
Solid planar_face(const Path& edge,const std::vector<Path>& holes={});
// CreatePatchBRep3D: one patch per closed path. Planar path: a planar face; otherwise a Coons patch from four
// (or three) polynomial boundary curves. Open sheet solids.
std::vector<Solid> patches(const std::vector<Path>& edges);
// A ruled surface between two paths with equal piece counts (open sheet solid), e.g. as a cutting surface.
Solid ruled_face(const Path& a,const Path& b);
// CreateRailSweptBRep3D: the profile (closed: capped into a solid) along one rail (translated in parallel)
// or two rails (begin and end of the profile follow rail 1 and rail 2: rotate and, unless scale is false, scale
// uniformly). Rails start at the begin and end point of the profile.
Solid rail_sweep(const Path& profile,const Path& rail1,const Path& rail2={},bool scale=true);
// CreateSweptBRep3D along a curve: the profile along the path, co-rotating with a rotation-minimizing frame
// (or translated in parallel). The path starts at the profile.
Solid sweep_along(const Path& profile,const Path& path,bool follow=true);
// A planar profile (closed boundaries: the outer one, holes) carried along a path, wherever the profile lies; it turns with the
// path and never about it. Straight pieces and circular arcs are exact, a corner between two straight pieces is a mitre; other
// curves are fitted. A closed path gives a ring. Refused where the solid would run into itself.
Solid sweep(const std::vector<Path>& profile,const Path& path);
// Open sheet solid (face, patch, ruled surface) or closed solid.
bool is_open(const Solid&);
// CreateBRep3D(brep, faceindex): one face of a solid as an open sheet solid.
Solid single_face(const Solid&,int face);
// Mirror and scale (Transform): mirror in the plane through point with normal; scale about center.
Solid mirrored(const Solid&,P point,P normal);
Solid scaled(const Solid&,double factor,P center={0,0,0});

// ---------------------------------------------------------------- booleans with lists
Solid fuse(const Solid& a,const std::vector<Solid>& b);
Solid difference(const Solid& a,const std::vector<Solid>& b);
Solid intersection(const Solid& a,const std::vector<Solid>& b);

// ---------------------------------------------------------------- cutting and splitting
// GetParts: the connected parts, each with its cavities.
std::vector<Solid> parts(const Solid&);
// CutBrepWithPlane: (part on the side of the normal, part behind it); an empty side is Solid().
std::pair<Solid,Solid> cut_with_plane(const Solid&,P point,P normal);
// MakeSectionWithSurfaces: the solid cut by an open sheet solid that passes all the way through it;
// first the parts behind the faces (against their normal), then those in front.
std::vector<Solid> cut_with_sheet(const Solid&,const Solid& faces);

// ---------------------------------------------------------------- drawings
// A view of solids along a direction, in the axes of the drawing: x along `right`, y along `up`, through `origin`; the viewer
// looks from the side of right x up.
struct View {
    P origin{0,0,0},right{1,0,0},up{0,0,1};
    bool section=false;  // the plane of the drawing cuts the solids: what lies on the side of the viewer is taken away
    double crease=1;     // degrees: faces that meet at a smaller angle run on into each other, without a line
    bool inner_outlines=false; // also the outlines that only their own solid hides, such as the sides of a hole in a wall; a
                               // drawing usually leaves those out and shows the ends of the hole
    bool areas=false;    // also which face is seen where, for a shaded view
};
struct ViewLine {
    enum Kind { line, arc, polyline } kind=line;       // arc: a circle seen along its axis; polyline: any other curve, chord 0.02 mm
    enum Source { edge, outline, section } source=edge; // outline: where a curved face turns away; section: an edge of a cut face
    bool visible=true;
    int solid=0,id=-1;                                 // the edge, or for an outline the face, in that solid
    std::vector<std::array<double,2>> points;          // from begin to end
    std::array<double,2> center{};                     // arc: counterclockwise from angle begin to angle end (radians)
    double radius=0,begin=0,end=0;
};
struct CutFace { int solid=0,face=-1; std::vector<std::vector<std::array<double,2>>> loops; }; // the outer loop, then the holes
// What the drawing shows of one face without a visible line through it: the outer loop, then the holes; normal: out of the solid, at
// a point inside.
struct ViewArea { int solid=0,face=-1; P normal; std::vector<std::vector<std::array<double,2>>> loops; };
struct Drawing { std::vector<ViewLine> lines; std::vector<CutFace> cuts; std::vector<ViewArea> areas; };
// Lines that coincide in the drawing come once, visible before hidden. The solids may touch; where they overlap, a line that
// enters another solid halfway keeps one visibility. Edge and face numbers of a section are those of the solid that was cut.
Drawing drawing(const std::vector<Solid>& solids,const View& view);

// ---------------------------------------------------------------- face operations
// ImprintProfileOnFaces: the profile imprinted on the chosen faces perpendicular to its plane (or along
// direction); the faces are split, the shape stays. new_faces: the faces that came from the chosen ones.
struct Imprint { Solid solid; std::vector<int> new_faces; };
Imprint imprint(const Solid&,const std::vector<int>& faces,const Path& profile,P direction={0,0,0});
// FaceShell: hollow with wall thickness inward; the chosen faces become openings (curved walls too:
// exact kernel, or a 2.5D solid on the general B-rep).
Solid shell(const Solid&,const std::vector<int>& open_faces,double thickness);
// FaceOffset: the chosen faces moved by distance along their outward normal; the neighbors follow.
Solid offset_faces(const Solid&,const std::vector<int>& faces,double distance);
// DeleteFace(s) with healing: the neighbors are extended until they close the hole.
Solid delete_faces(const Solid&,const std::vector<int>& faces);

// ---------------------------------------------------------------- queries
// Colliding: the interiors overlap (touching is no collision). Intersecting: overlap or touch.
bool overlaps(const Solid&,const Solid&);
bool intersects(const Solid&,const Solid&);
// FindMinDistancePoint: the closest point of the boundary.
struct FootPoint { P point; double distance=0; int face=-1; };
FootPoint closest_point(const Solid&,P);
// IntersectRayBRep / PickFace: first hit along the ray (t >= 0); negative_first: first t <= 0.
struct Hit { bool hit=false; P point,normal; int face=-1; double t=0; };
Hit cast_ray(const Solid&,P origin,P direction,bool negative_first=false);
// PickEdge(s): edges within search_radius of the ray, closest first (distance to the ray).
struct EdgePick { int edge=-1; double distance=0; P point; };
std::vector<EdgePick> pick_edges(const Solid&,P origin,P direction,double search_radius);
// CalcMinMax and CalcProjectedMinMax (in orthonormal axes ex, ey, ez): exact bounding box.
struct Box { P low,high; };
Box bounds(const Solid&);
Box bounds(const Solid&,P ex,P ey,P ez);
// CalculateNormal: outward normal of the boundary at the closest point.
P normal(const Solid&,P point);
// PickVertex: vertices within search_radius of the ray, closest first.
struct VertexPick { int vertex=-1; double distance=0; P point; };
std::vector<VertexPick> pick_vertices(const Solid&,P origin,P direction,double search_radius);
// DeterminePosition: -1 inside, 0 on the boundary (within tol), 1 outside.
int classify(const Solid&,P point,double tol=1e-9);

// ---------------------------------------------------------------- between mesh and B-rep
// Polyhedron3D: points and faces (polygons, counter-clockwise seen from outside), shared vertices.
struct Polyhedron { std::vector<P> points; std::vector<std::vector<int>> faces; };
Polyhedron polyhedron(const Solid&); // BRep -> Polyhedron: the kernel's closed mesh, planar faces whole
Solid from_polyhedron(const Polyhedron&);                // Polyhedron -> exact B-rep, coplanar neighbors merged

// ---------------------------------------------------------------- face-by-face builder (BRep3DBuilder)
// A solid from its boundary: vertices, edges (line, circle, ellipse, B-spline between two vertices),
// faces with a surface (plane, cylinder, cone, sphere, torus, B-spline) and loops. For reading B-reps
// from other programs (Parasolid, STEP): the input must be exact; build() checks that (every edge and every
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
    double major_radius=0; // torus: radius of the center circle; negative: the inner part of a spindle torus (radius > -major_radius)
    double half_angle=0;   // cone, degrees (-90, 90): the radius grows along axis with tan(half_angle)
    int degree_u=0,degree_v=0;                    // B-spline (clamped, knots on every interval)
    std::vector<double> knots_u,knots_v;      // full vectors
    std::vector<std::vector<P>> poles;          // [u][v]
    std::vector<std::vector<double>> weights; // empty: all 1
};
// Shape of an edge between two vertices (from == to: closed edge, e.g. a full circle).
struct EdgeShape {
    enum Kind { line, circle, ellipse, spline } kind=line;
    P o{0,0,0},axis{0,0,1},x{0,0,0}; // circle, ellipse: center, normal, major axis; the edge runs CCW about axis
    double radius=0,minor_radius=0; // circle: radius; ellipse: semi-major (along x) and semi-minor axis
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
    std::vector<std::string> problems() const;
    Solid build() const; // Complete: problems(), then the solid (or Error with the first reason)
    double bound() const;  // rounding bound of that check in mm (1e-10 of the size of the solid)
private:
    struct Edge_ { int from,to; EdgeShape shape; };
    struct Face_ { SurfaceShape surface; bool sense; std::vector<std::vector<int>> loops; };
    std::vector<P> points_;
    std::vector<Edge_> edges_;
    std::vector<Face_> faces_;
};

// ---------------------------------------------------------------- sewing
// A face on its own, as imported files give them: its surface, the side of it that is outside, and its loops of curves, each with the
// face on its left seen from that side. Neighbours each have their own copy of an edge, and may name opposite sides.
struct LooseFace { SurfaceShape surface; bool sense=true; std::vector<Path> loops; };
struct SewnShell {
    Solid solid;            // closed: a solid, its outside chosen by its volume; otherwise an open sheet solid
    std::vector<int> face;  // the faces in it, by their number in what was given
    Path free_edges;        // the edges with one face, in no order: empty when closed
    bool closed() const { return free_edges.empty(); }
};
struct Sewn {
    std::vector<SewnShell> shells;
    double moved=0;            // the largest distance between a shared edge and the two copies given
    std::vector<int> left_out; // faces given twice (one of them stays) and faces without area
    // Edges within the tolerance of each other that stay free: the surfaces of the faces a and b do not say where the shared edge lies.
    struct Apart { int a=0,b=0; double distance=0; std::string reason; };
    std::vector<Apart> apart;
};
// Faces that meet within the tolerance become shells (build123d: Face.sew_faces). The tolerance only decides which edges belong
// together: the nearest, when the gap is at most half of what else is near, and never across a hole. Where the shared edge lies
// follows from the two surfaces; of two faces on one surface the edge of one of them stays. The result does not depend on the order
// of the faces. Refused, naming the faces: an edge with more than one possible partner, surfaces that miss each other at a vertex or
// become tangent on their edge, a boundary that touches itself, faces without a common outside.
Sewn sew_faces(const std::vector<LooseFace>& faces,double tolerance);
// The same for the faces of solids and open sheets; the faces count on over the solids.
Sewn sew_faces(const std::vector<Solid>& solids,double tolerance);

// ---------------------------------------------------------------- sweeps between limits
// Where a sweep begins or ends: at an amount from the profile along the sweep (mm, or degrees of a revolution), past the whole of
// `target`, or at a surface: that of a face, extended. The sweep goes from its begin towards the surface, on whichever side it lies:
// up to where it first meets the surface (a boss), or through the body that the surface bounds to where it leaves it (a pocket).
struct Limit {
    enum Kind { amount, past, surface } kind=amount;
    double value=0;
    SurfaceShape shape;
    bool leaving=false; // of a surface that is not a plane
    static Limit at(double value) { Limit l; l.value=value; return l; }
    static Limit beyond() { Limit l; l.kind=past; return l; }
    static Limit up_to(const SurfaceShape& s) { Limit l; l.kind=surface; l.shape=s; return l; }
    static Limit through(const SurfaceShape& s) { Limit l=up_to(s); l.leaving=true; return l; }
};
// The surface of a face; for a plane `o` lies on the side of the face of every line that the face does not cross.
SurfaceShape surface_of(const Solid&,int face);
// A revolution up to a plane through its axis ends in the half of that plane on the side of `o`; with `o` on the axis in the first
// half it meets.
// The solid between two limits; joined to or cut from the target it is a boss or a pocket. Refused when a surface does not close the
// whole profile, or crosses the begin. taper (degrees, only square to the profile): the sides lean about the plane of the profile,
// inwards along the direction when it is positive.
Solid extrusion(const std::vector<Path>& profile,P direction,const Limit& from,const Limit& until,const Solid& target,double taper=0);
Solid revolution(const std::vector<Path>& profile,P o,P axis,const Limit& from,const Limit& until);

// ---------------------------------------------------------------- pieces of space
// The space inside a set of solids, cut along the boundaries of all of them into pieces that do not overlap: one for every way to lie
// in some of the solids and outside the others (inside[i]: in solid i), perhaps of separate parts. A union, difference or
// intersection is a choice of these pieces.
struct Cell { Solid solid; std::vector<bool> inside; };
std::vector<Cell> cells(const std::vector<Solid>&);
// Some of the pieces of cells(solids) as one solid, without the boundaries between them.
Solid joined(const std::vector<Solid>& solids,const std::vector<Cell>& pieces,const std::vector<int>& chosen);
// The pieces of space that unlimited surfaces close off: planes, cylinders, cones (the nappe along the axis), spheres, tori. Pieces
// with a vertex more than 20 m from the mean of the points `o` count as open; pieces thinner than 1e-8 mm are left out (surfaces meant
// to pass through one curve do so up to rounding).
std::vector<Solid> enclosed(const std::vector<SurfaceShape>&);

// Volume, area and centroid from the kernel's quadrature, also for free forms (where the centroid of
// mass() comes from the mesh). No inertia (zero).
Mass mass_quadrature(const Solid&);

} // namespace concrete

#include "model.h" // editable model: build tree with stable names (docs/API.md)
