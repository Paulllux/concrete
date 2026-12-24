#pragma once
#include "nurbs/nurbs.h"
#include <array>
#include <functional>
#include <memory>
#include <mutex>
#include <optional>
#include <string>
#include <vector>

// Filleting with a rolling ball on a B-rep with analytic surfaces and B-splines.
//
//   ["round", {"solid": [operations ...]}],
//   ["fillet", {"kind": "edges", "list": [[low, high], ...]}, radius], ...
//   ["fillet", {"kind": "points", "list": [[x, y, z], ...]}, radius]   edge through each point
//   ["chamfer", choice, distance]                                       chamfer at equal distance
// With "radii": [r, ...] next to "list" every edge gets its own radius. Where three fillets of different radius
// meet, each goes smoothly (C7) over a length 4 |R - r| to the largest radius R of the corner, which closes with a
// ball R (setback corner piece).
//
// The solid comes from the exact kernel. Its own STEP output is read as hull: faces with a surface (plane, cylinder,
// cone, sphere, torus or B-spline) and edges as rational curves (line, circle, ellipse exact). Every fillet chooses
// edges by their bounding box and follows tangent chains. Along each edge a ball of the given radius rolls on both
// faces: its center lies on the intersection line of the two offset surfaces (the spine), the touch points on the
// surfaces are the contact curves.
//
// The rolling-ball face is the envelope of the balls along the spine. If that is a line the face is a cylinder; a
// circle gives a torus, a point a sphere. Otherwise a rational B-spline follows: quadratic across (exact circular arcs
// between the contact points) and cubic along the spine, refined until the measured error is within the bound.
//
// Corners: a tangent chain continues; three fillets at one corner get a ball corner; a fillet that runs out on a face
// that is not chosen ends on its intersection with that face. Other corners the kernel refuses with the reason.
namespace wkern::parameters { struct W; }
namespace wkern::rolling_ball {
using free11::P;
using free11::Patch;
using free11::Row;
using nurbs::Curve;

struct Surface {
    enum Kind { plane, cylinder, cone, sphere, torus, spline };
    Kind kind=plane;
    P o,z{0,0,1},x{1,0,0};
    double r=0;    // radius; cone: radius in the plane through o; torus: tube radius
    double R=0;    // torus: radius of the center circle
    double angle=0; // cone: half apex angle
    double v0=0;   // torus: the tube angle v runs within (v0 - pi, v0 + pi] (the seam away from the face)
    Patch patch;       // B-spline
    // Grid of patch points where the foot point search starts: computed once per patch, shared by copies and made anew
    // if the patch changes. p: 17 x 17 patch points; tree and axis: a k-d tree over them for the closest point. With
    // it the last foot points: a fillet asks for the same one several times (roll, row, touch), and several threads at once.
    // They belong to the grid, so to exactly this patch.
    struct Grid {
        Patch patch; std::vector<P> p; std::vector<int> tree; std::vector<unsigned char> axis;
        bool closed_u=false,closed_v=false; // closed patch: the boundary rows u = 0 and 1 (v = 0 and 1) coincide
        double lo_u=-.25,hi_u=1.25,lo_v=-.25,hi_v=1.25; // where a foot point may lie: beyond a side the patch continues
        struct Foot { P q,s,n; double u=0,v=0; }; // of q: the point, the normal and the parameters, also past the sides
        std::optional<Foot> known(P q) const;
        void keep(const Foot&) const;
    private:
        mutable std::mutex lock;
        mutable std::array<std::optional<Foot>,8> last;
    };
    mutable std::shared_ptr<const Grid> grid;
    // The grid already compared with this patch (a copy inherits it: same patch). Whoever replaces the patch resets
    // grid and checked (only when making a surface).
    mutable const Grid* checked=nullptr;
    // Foot point on the unbounded surface and the natural unit normal there. The hint chooses the direction where the
    // projection is undetermined (on the axis). place: of a patch the parameters there, also past its sides.
    P foot(P q,P& n,P hint,std::array<double,2>* place=nullptr) const;
    // Makes the grid; after that several threads may ask for foot points.
    void prepare() const { P n; if (kind==spline) foot(o,n,o); }
    // A patch continued as far as the foot points of q lie past its sides; any other surface, or one that reaches them, as it is.
    Surface reaching(const std::vector<P>& q) const;
};
struct HullEdge { int a,b; Curve k; };
struct Face {
    Surface d;
    bool sense=true; // outward normal = natural normal of the surface
    std::vector<std::vector<int>> loops; // edges from 1, negative = against the curve
};
// Tangency by construction: two surfaces that touch because the operation that made them built it so (a rolling-ball
// face and the two faces the ball rolls on, a ball corner and the fillets that run into it). In doubles such a
// tangency is mostly not exact (the axis at c - r, with c and r exact decimal input, is not a double), so an exact
// check on the surfaces cannot prove it; the construction does. The fact is about the two surfaces (not about an
// edge): it stays true through boolean operations, STEP and new subdivisions as long as the surfaces are the same
// (same_surface, exact).
struct Touch { Surface a,b; };
struct Hull {
    std::vector<P> points;
    std::vector<HullEdge> edges;
    std::vector<Face> faces;
    double deviation=0; // largest measured error of approximated rolling-ball faces and intersection lines in mm
    bool parts=false;   // separate parts allowed (an offset that splits the solid)
    std::vector<Touch> touch; // tangency by construction (see Touch)
    // Two different points lie closer than the distance at which points are otherwise taken as one: they are different by
    // construction (sew with names), and whoever takes this hull apart has to go by point and edge number.
    bool close_points=false;
    bool hollow=false; // some of the shells are cavities
    void mark_close_points();
    double size() const;
};
// The surface with the outward side of a face on it (not a patch, not a lemon).
nurbs::Analytic analytic(const Surface& d,bool sense);
// Three points of a plane (point, point plus x, point plus z x x).
std::array<std::array<double,3>,3> three_points(const nurbs::Analytic& a);
// Is a the same surface as d (exact, no tolerance): a plane with parallel normal through the point of d, a cylinder
// with the same radius and axis, a sphere or torus with the same center, axis and radii, a cone given by the same
// numbers. A patch or a lemon does not count (no fact, so the usual exact check).
bool same_surface(const nurbs::Analytic& a,const Surface& d);
// Do the faces on a and b go on into each other smoothly: exactly on their numbers (touch_exactly: plane and cylinder,
// two pieces of one surface, cylinder and sphere of the same radius with the center on the axis) or by construction (a
// fact in r.touch, in either order: a rounding touches the faces its ball rolled on, even where that does not come out
// exact in doubles)?
bool touch_exactly(const nurbs::Analytic& a,const nurbs::Analytic& b);
bool touch_through_construction(const Hull& r,const nurbs::Analytic& a,const nurbs::Analytic& b);
inline bool tangent(const Hull& r,const nurbs::Analytic& a,const nurbs::Analytic& b) {
    return touch_exactly(a,b) || touch_through_construction(r,a,b);
}
// Add the facts of r that u still lacks (after an operation that made u from r).
void inherit_touch(Hull& u,const Hull& r);
// A face as loops of curves; filleting builds the new hull from these.
struct Piece {
    Surface d;
    bool sense=true;
    std::vector<nurbs::Loop> loops;
};
// STEP text. multiple: more than one shell allowed; voids: cavities too, their faces turned inward (Hull::hollow).
Hull read_step_text(const std::string& text,bool multiple=false,bool voids=false);
std::vector<Hull> parts(const Hull&,std::vector<std::vector<int>>* faces=nullptr); // connected parts, and the faces in each
// The face with its other side out.
void turn(Face&);
// The loops of a face without its seams, the edges that run back and forth in one loop: a lateral with a seam becomes a band with
// two loops. seams: how many there were.
std::vector<std::vector<int>> without_seams(std::vector<std::vector<int>> loops,int& seams);
// Directions for a free axis: those of the surface and the diagonals between them.
std::vector<P> free_axes(const Surface&);
// The axis of a sphere is free: that of the surface or one of those given, if every edge is a parallel about it. Otherwise one of
// these or the other two of the surface, whichever stays furthest from the boundary of the face (the first on a tie). If they all run
// close past it: a diagonal between them too.
void choose_sphere_axis(Face&,const Hull&,const std::vector<P>& also);
// A face added to a hull; a whole sphere, bounded by its seam only, as two halves.
void add_face(Hull&,Face);
// The hull of faces given by their boundary curves. If every curve names its ends (Curve::a, b), points and edges are
// matched by those names (edges between the same two points by Curve::id, or else by their middle); otherwise by distance.
Hull sew(const std::vector<Piece>&);
// Vertices with exactly two edges, between the same two faces and running on smoothly, are removed. closed: also in a loop
// that has no other vertices (one of them stays).
Hull simplify(const Hull&,double tol,bool closed=false);
std::vector<Piece> pieces(const Hull&);
Piece piece(const Hull&,const Face&); // one face, its edges as they are
std::vector<Piece> pieces(const Hull&,bool stick); // snap: end poles onto the shared vertices
// Cut a shared edge that was cut in one face (a vertex of another face lies on it) in the neighbors too.
void clip_shared(std::vector<Piece>&);
// An edge chosen by its bounding box (low, high) or, with point, as the edge through low. radius > 0: own radius for
// this edge (and its tangent chain), otherwise that of the operation.
// setback: own chamfer distances of this edge (chamfer_edges without a distance).
// The contact of a chamfer on a side face lies in the plane perpendicular to the edge, at the straight distance left or right
// from it; left is the face to the left of the edge, seen from outside, when the edge is followed in direction along. With
// degrees > 0 only one of the two is given (the reference face, the other 0): the chamfer makes that angle with it.
struct Setback { P along; double left=0,right=0,degrees=0; };
struct Choice { P low,high; bool point=false; double radius=0; std::optional<Setback> setback={}; };
Hull fillet_edges(const Hull&,const std::vector<Choice>&,double radius);
// All edges of a convex polyhedron with one radius: the opening (shrinking and growing by r,
// blend/rolling_ball_opening.cpp). No value if the shape is not a convex polyhedron or if the rolling ball makes the
// same faces (the same faces, edges and vertices in the shrunk polyhedron, every vertex with three edges); then with a
// reason if the shrunk polyhedron is empty or flat or does not decide a tangency.
std::optional<Hull> opening(const Hull&,double radius,std::string& reason);
// The intersection of the half-spaces of planar faces (surface and sense; duplicates once), each shifted inward by a
// >= 0, grown by b >= 0 (b = 0: the polyhedron itself): with the same exact decisions as the opening
// (blend/rolling_ball_opening.cpp). No value, with a reason, if the intersection is empty or flat or has an edge
// shorter than the rounding error of its vertices. open (per face, or empty): a plane that is neither shifted nor
// grown. The body ends on it, as if the faces next to it, which must be exactly perpendicular to it (b = 0: not lean over
// it), went on beyond it: the part of a cavity below the face it opens in.
std::optional<Hull> half_spaces(const std::vector<Face>& faces,double a,double b,double size,std::string& reason,
                                const std::vector<char>& open={});
// The body r minus the cavity c, where c lies inside r and touches its boundary only in planar faces of its own that lie in
// (the same surface) and inside planar faces of r: no intersection to compute. Each such face of c becomes a hole in that
// face of r, the other faces of c bound the result the other way round, and every point and edge stays what it was.
Hull open_cavity(const Hull& r,const Hull& c);
// Filleting with a variation: [point, radius] per vertex of the chosen edges (and per kink inside an edge, which is
// split there); linear along a straight edge, with sections perpendicular to the edge.
Hull fillet_edges(const Hull&,const std::vector<Choice>&,const std::vector<std::pair<P,double>>& course);
// The same along one straight edge between two planes, as the envelope of the rolling ball itself: a cone with its apex where
// the radius is zero. law: two points on the line of the edge with their radii (blend/ball_cone.cpp).
Hull ball_fillet(const Hull&,const Choice&,const std::array<std::pair<P,double>,2>& law);
// Chamfering at equal distance from the edge: the chord of the rolling ball (plane, cone or ruled B-spline face). All
// chosen edges with the same angle between their faces; corners: tangent chain or perpendicular end face.
Hull chamfer_edges(const Hull&,const std::vector<Choice>&,double distance);
// Chamfer with own distances per edge: every choice by a point, with its setback. A tangent chain takes over the distances of
// the chosen edge; two chamfers that meet in a vertex end where their contact curves on the shared face meet; three chamfers
// close the corner with the plane through those three points.
Hull chamfer_edges(const Hull&,const std::vector<Choice>&);
// Milling a chamber in a planar face:
//   ["chamber", {"o": point, "u": direction, "v": direction, "sketch": [vertex, ...], "depth": d}]
// vertex: [x, y] (line to the next), [x, y, r] (arc to the next, r > 0 counter-clockwise about u x v, smaller than a
// semicircle), [x, y, r, "large"] (the same, larger than a semicircle). u x v is the outward normal of the host face;
// the chamber goes in against it over d.
struct Chamber {
    struct Node { double x=0,y=0,r=0; bool large=false; };
    P o,u,v;
    std::vector<Node> sketch;
    double depth=0;
};
Hull chamber(const Hull&,const Chamber&);
// Extrusion of a planar sketch (lines, arcs or an ellipse) with draft as a closed shell, tool for ["add" | "subtract" |
// "intersect", ["extrusion", {...}]] after the solid (see sweep/sketch_extrude.cpp). After the solid also ["add" | "subtract" |
// "intersect", {"solid": [operations ...]}] and ["patches", {...}]: the general boolean operation on the nurbs shell
// (patches::boolean), then a hull again. labels: walls of lines as plane and of arcs without draft as cylinder in STEP
// (the solid of the route; as a tool still without, so that existing results stay the same).
nurbs::Solid extrusion(const parameters::W&,bool labels=false);
nurbs::Solid solid(const Hull&);
// The same, with planes (point, unit normal) in which no seam may lie: the meridians along which a band or a wide face
// is divided stay out of them (a free choice of the kernel, the shape stays the same).
nurbs::Solid solid(const Hull&,const std::vector<std::pair<P,P>>& avoid);
// Thickening a region of a face along its normal (offset/thicken.cpp): the tool (upper face = offset of the region,
// side wall = ruled surface along the normal) and in kind the operation ('+' thicken, '-' recess).
//   ["thicken", {"regions": [{"face": point, "o": point, "axis": direction, "radius": r}, ...], "distance": d}]
nurbs::Solid thickening(const Hull&,const parameters::W&,char& kind);
nurbs::Solid build_route(const parameters::W& ops);
// Convex hull of two circles: ["round", {"convex_hull": [circle, circle]}] (sweep/circle_hull.cpp).
Hull envelope(const parameters::W& circles);
// Revolution of a planar sketch about an axis over an angle: ["revolution", {...}] (sweep/sketch_revolve.cpp). A
// torus with negative large radius is the inner part of a spindle torus (a lemon).
Hull revolution(const parameters::W& w);
// A solid sewn from faces given by their parameter ranges on surfaces of revolution: ["round", {"faces": [...]}]
// (boolean/sewn_faces.cpp).
Hull sewn_faces(const parameters::W& faces);
// Union of two solids that touch only in coincident planar faces (boolean/glue.cpp).
Hull glue(const Hull& solid,const Hull& tool);

// Helper for all parts: circular arc about the unit normal n from a to b (counter-clockwise), in equal rational
// quarter pieces like nurbs::rotate. For a == b a full circle.
Curve arc(P c,P n,P a,P b);
// Like arc, for an arc from a sketch: the middle pole of a piece as the intersection of the tangents at the end points
// (exact for integer input: a quarter circle from (r, 0) to (0, r) about the origin gets (r, r), not r (1 + 4e-16)),
// and a semicircle (b - c = -(a - c) exact) in two quarters with the middle c + n x (a - c).
Curve sketch_arc(P c,P n,P a,P b);
Curve subcurve(const Curve&,double t0,double t1);
// A part of an edge: a circular arc rebuilt from its end points (arc), otherwise subcurve.
Curve sub_edge(const Curve&,double t0,double t1);
bool is_circular_arc(const Curve&); // rational quadratic and on one circle
Curve extend_begin(const Curve&,P q); // extended along its first cell to the point closest to q
double closest(const Curve&,P q); // parameter of the closest point
// Curves from sampled points (blend/rolling_ball_curves.cpp). What the samples are: a point, a line or a circular arc (kind 0, 1,
// 2; otherwise -1), and that line or arc from a to b, turning by way of mid.
struct Shape { int kind=-1; P c,n; double R=0; };
Shape recognize(const std::vector<P>&,double tol);
Curve make(const Shape&,P a,P b,P mid);
// The curve f over [0, 1] from p0 to p1 as an exact line, arc or conic, if it is planar: false when it is not. res: the distance of
// a point from the surfaces it has to lie on; every sample must stay within ok, error is the largest distance measured.
bool planar_slice(const std::function<P(double)>& f,P p0,P p1,const std::function<double(P)>& res,double tol,double ok,
                  Curve& out,double& error);
// The curve f over [0, 1] as a B-spline within tol, or a refusal. breaks (with 0 and 1): where f is continuous only.
Curve fit_curve(const std::function<P(double)>& f,double tol,P begin,P end,double& error,const std::vector<double>& breaks={});

// Spline interpolation of a vector function over [0,1] of degree p (odd) in the Greville points: few spans,
// smooth up to derivative p-1, spans doubled until the measured error between the knots is within tol (or nmax).
struct Fitting { Row knots; std::vector<std::vector<double>> poles; double error=0; int g=3; };
Fitting fit_degree(const std::function<std::vector<double>(double)>& f,
                  const std::function<double(const std::vector<double>&,const std::vector<double>&)>& distance,
                  double tol,int p,int n=2,int nmax=512);
// The same per piece between breaks in [0,1] (0 and 1 included), joined with C0 seams: for a function that is only
// piecewise smooth (a guide extended beyond its edge). A piece narrower than narrow starts with one cell (its knots
// then stay a knot distance apart).
Fitting fit_pieces(const std::function<std::vector<double>(double)>& f,
                    const std::function<double(const std::vector<double>&,const std::vector<double>&)>& distance,
                    double tol,int p,const std::vector<double>& fractions,double narrow=0);
}
