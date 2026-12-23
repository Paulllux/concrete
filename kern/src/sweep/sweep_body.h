#pragma once
#include "sweep/swept_family.h"
#include <array>
#include <functional>
#include <map>
#include <string>
#include <vector>

// Oriented boundary of a solid. All sizes in mm. The domains of edges and rectangular pieces are [0,1] and [0,1]^2.
namespace wkern::body_sweep {
using namespace swept10;
using swept10::Recipe;
using Curve = std::function<V3(double)>;
using Loop = std::vector<Curve>;
using Field = std::function<V3(double,double)>;
inline Curve line(V3 a,V3 b) {return [=](double t){return a+t*(b-a);};}
inline Curve around(Curve f) {return [=](double t){return f(1-t);};}
inline Loop around(Loop l) {Loop r; for(auto i=l.rbegin();i!=l.rend();++i) r.push_back(around(*i)); return r;}
inline Loop poly(const std::vector<V3>& p) {
    Loop r;
    for(size_t i=0;i<p.size();++i) r.push_back(line(p[i],p[(i+1)%p.size()]));
    return r;
}
struct Surface {
    std::string type="spline";
    V3 c{},axis{};
    double r=0,s=0;
};
inline Surface cylinder(V3 c,V3 axis,double r){return {"cylinder",c,unit(axis),r};}
inline Surface sphere(V3 c,double r){return {"sphere",c,{0,0,1},r};}
inline Surface torus(V3 c,V3 axis,double R,double r){return {"torus",c,unit(axis),R,r};}
// Radius r at the height of c. Angle in radians, positive for a radius increasing along axis.
inline Surface cone(V3 c,V3 axis,double r,double angle){return {"cone",c,unit(axis),r,angle};}
inline Surface flat(){return {"plane"};}

// For whoever wants many places of a surface with one v: the place for u, and both derivatives unless they are null, with the bits of the
// surface itself. slopes: whether derivatives will be asked.
using Isoline=std::function<void(double u,V3&,V3*,V3*)>;
using IsolineOf=std::function<Isoline(double v,bool slopes)>;
struct Face {
    int part;
    Surface d;
    bool positive;
    std::vector<std::vector<int>> loops; // oriented edges from 1
    Field f;
    std::array<int,4> sides{}; // also zero at a pole
    // Trimmed free face: f is the surface on [0,1]^2 and uv gives every edge of the loops in the parameters of f,
    // collapsed ones (a pole) too. uv_edge gives per side the place in loops, or -1 for a collapsed side.
    std::vector<std::vector<std::function<V2(double)>>> uv;
    std::vector<std::vector<int>> uv_edge;
    // Optional for a free face: f with both derivatives. Without it the measurement takes differences of f.
    std::function<void(double,double,V3&,V3&,V3&)> jet;
    // Optional: the same places along a line of constant v.
    IsolineOf line;
    // Optional for a free face: a smooth outward normal in the parameters of f. Where a fold runs through the surface
    // outside the region, dot(du x dv, normal) is the smooth continuation of |du x dv|.
    std::function<V3(double,double)> normal;
    // Optional: points in the parameters of f where the surface degenerates (the tip of a swallowtail on the boundary):
    // there the map doubles the angles.
    std::vector<V2> apex;
    // Optional: the writer checks whether the surface is linear in one of its parameters (a ruled surface) and then
    // writes the control net exactly linear in that direction.
    bool rule_check=false;
    // Optional: the face has a corner in a node where the result is not a manifold (sweep/nonmanifold_nodes.cpp). The
    // mesh then puts no chord between two different edges: the face across the wedge has the same boundary nodes.
    bool pinch=false;
    // Optional: a surface of its own for the STEP, the patch over the region of the face itself
    // (sweep/dovetail_surface.cpp). Mesh and measurement keep using f and uv.
    Field own;
    std::array<std::vector<double>,2> own_kinks{};   // lines of its parameters across which it is only continuous
    // Optional: ask for a surface of its own without an apex too: the surface f contains a fold outside the region (a
    // patch with an edge of regression), where a measuring tool that projects the edges back onto the surface finds a
    // second place.
    bool fold=false;
    // Optional: the surface is strongly skewed (du and dv almost opposite, as a patch of an envelope where the
    // characteristic almost slides along itself). The mesh (uv mesh) then flips on the angles in the parameters after
    // a fixed linear map that makes the surface conformal on average, instead of on the angles in space.
    bool skew_mesh=false;
};
// kinks: where in (0,1) f changes from one formula to another, so that only its place is sure to be continuous there.
struct Edge {int a,b; Curve f; std::vector<double> kinks{};};
// Names for the ends of an edge of a new face and for the edge itself, from a maker that knows its neighbors: equal names are one node and
// one edge, also where two faces draw them a little apart; the name of an edge that is one point starts with -1. Without names the shell
// compares places. A name says which edge is meant, not that it fits: a face farther than `apart` from its edge or vertex is refused.
// kinks: those of the edge, in the direction of the loop.
struct Named {int a,b; std::array<int,5> edge; std::vector<double> kinks{};};
struct Names {
    std::map<int,int> node;                 // name -> number in the shell
    std::map<std::array<int,5>,int> edge;
    double apart=0;                         // allowed distance
    double worst=0;                         // largest one found
    // Side j of loop q of a face, still to be compared with its edge (number from 0; along: in the same direction).
    struct Fit {int face,q,j,edge; bool along; Curve f; std::vector<double> kinks;};
    std::vector<Fit> open;
};
struct Shell {
    int part=0; // 0 main solid, -1 cavity in it, 1 another solid
    std::vector<V3> points;
    std::vector<Edge> edges;
    std::vector<Face> faces;
    // Outer loop counter-clockwise seen from outside, holes opposite.
    void face(Loop outer,std::vector<Loop> holes={});
    // du x dv outward, unless flip=true. Edges are coupled automatically. No full circle as one edge, preferably
    // divide into semicircles.
    void piece(Field f,Surface d={},bool times=false);
    // Arbitrarily trimmed analytic face. Positive for an outward surface normal.
    void trim(Surface d,bool positive,Loop outer,std::vector<Loop> holes={},const std::vector<std::vector<Named>>& name={},Names* names=nullptr);
    // Free surface f with du x dv outward, bounded by arbitrary loops. The first loop is the outer boundary. uv gives
    // every edge in the parameters of f.
    void freeform(Field f,std::vector<Loop> loops,std::vector<std::vector<std::function<V2(double)>>> uv,const std::vector<std::vector<Named>>& name={},Names* names=nullptr);
    // Compares the faces made with names with their edges. Whoever hands over names calls it after the last face.
    void fit(Names&) const;
    void validation() const;
private:
    void append(Face v,std::vector<Loop> loops,const std::vector<std::vector<Named>>& name={},Names* names=nullptr);
};
struct Coord {double volume=0,area=0;};
Coord measure(const Shell&);
// du x dv of a free face, and its point.
V3 area_vector(const Face&,double u,double v,V3& point);
// A flat face as a trimmed free one: its plane over a rectangle around its loops, with every edge in the parameters of it.
Face charted(const Shell&,const Face&);
Mesh mesh(const Shell&);
// Closed too, but fine only near the places: as the mesh, it goes around each of them as often as the shell does. For that alone; its sides may
// occur more than twice.
Mesh rough_mesh(const Shell&,const std::vector<V3>& places);
Shell sweep(const Json& command);
void unite(Shell&,const Json&);
void intersecting(Shell&,const Json&);
void worm(Shell&,const Json&);
void loop_path(Shell&,const Json&);
Coord cone_size(const Shell&,const Face&,int,V3 origin);
void face_path(Shell&,const Json&);
void along_path(Shell&,const Json&);
// A body given by its own operations ([["round", ...], ...]) under a chain of turns and a shift.
void free_body(Shell&,const Json& tool,const Json& motion);
void shift(Shell&,const Recipe&);
void rotate(Shell&,const Recipe&);
void screw(Shell&,const Recipe&);
// A ring sector (as a workpiece: ["ring_sector", [r0, r1], [z0, z1], [a0, a1]], degrees) screwed about its own axis.
void free_sector(Shell&,const Motion&,const Json& tool);
// Planar profile along an unbounded screw, with profiles of revolution and prisms.
void wire_sweep(Shell&,const Json&);
// Slanted tracks of an upright ball-nose cutter: lower envelope, subtracted from a box.
void tracks(Shell&,const Json&);
// Workpiece minus the tracks of a series of cutters in sequence, if the result is star-shaped from the center of the
// floor (with bores along rays). False: the chain does not fit that form.
bool star(Shell&,const Json&);
// Trimmed face on a sphere, cylinder or torus: measurement with Green in the parameter plane, and mesh.
Coord trim_size(const Shell&,const Face&,int,V3 origin);
void trim_mesh(const Shell&,const Face&,const std::vector<std::vector<Id>>&,Gauze&);
}
