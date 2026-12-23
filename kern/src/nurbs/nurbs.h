#pragma once
#include "nurbs/patch.h"
#include "core/recipe_json.h"
#include "nurbs/spline.h"
#include <map>
#include <memory>
#include <optional>

namespace wkern::nurbs {
using namespace free11;
Jet continued_patch(const Patch&,double u,double v);               // the patch with its outermost cells run on past [0, 1]
Patch wider(const Patch&,double u0,double u1,double v0,double v1); // that surface over a wider region, again from 0 to 1

// Clamped rational B-splines on [0,1]. Poles in mm, not homogeneous.
struct Curve {
    int g;
    Row k;
    std::vector<P> p;
    Row w;
    // Identity as its producer knows it, between that producer and the sewing: the names of the end points (a at t = 0,
    // b at t = 1) and of the edge this curve is or is a piece of (negative: traversed against it). 0 is unknown, and
    // then the sewing goes by distance. Curves with names are matched by name only, so that two vertices 1e-10 mm apart
    // stay two vertices (Hoffmann, Hopcroft and Karasick 1989: incidence is decided once, symbolically; see
    // proeven/kern/literatuur/hull_identity.md). A stored edge has no names: they mean nothing outside their producer.
    int a=0,b=0,id=0;
    Curve nameless() const { Curve c=*this; c.a=c.b=c.id=0; return c; }
    P operator()(double t) const;
    double weight(double t) const;
    std::pair<P,P> touch(double t) const;
};
Curve bezier(std::vector<P> p,Row w={});
Curve line(P a,P b);
Curve times(Curve);
Curve edge(const Patch&,int i); // from (0,0), counterclockwise
// The same curve in another parametrization, in either direction (e.g. a rolling ball arc of two pieces): every sample of a lies on
// b within the resolution of a solid (nearest point: grid, then Newton).
bool same_shape(const Curve& a,const Curve& b);
using Loop=std::vector<Curve>;
Curve chain(const Loop& pieces);
Loop times(Loop);
Patch ruled(const Curve& a,const Curve& b);
Patch rotate(const Curve& profile,double a,double b); // about z, angle in radians
// Like rotate(profile, first pi / 2, (first + k) pi / 2) for 1 <= k <= 4 quarters, with the angles exact: the
// end poles of every quarter on the axes (cos and sin exactly 0 or +-1, also the seam after a full revolution)
// and the middle poles on (+-1, +-1) times the radius.
Patch rotate_quarters(const Curve& profile,int first,int k);

// A directed shell. Every loop uses the numbers of the shared edges from 1 on, with a minus sign for use
// against the curve.
struct NurbsEdge { Id a,b; Curve curve; };
// Optional exact surface for STEP; measurement and mesh stay on the patch. kind 1 cylinder, 2 cone (k = tangent
// of half the apex angle), 3 sphere, 4 torus (k = major radius).
struct Analytic { int kind=0; P o,z,x; double r=0,k=0; bool sense=true; };
struct Field {
    std::vector<std::vector<int>> loops;
    Patch patch;
    P c,n; // for plane and cylinder
    double radius=0;
    bool around=false,complete=false;
    std::array<int,4> side{}; // full patch, 0 at a collapsed side
    std::shared_ptr<const Analytic> analytic;
    // The patch is a full turn of its first row about the line through this point along z, and STEP gets it as such: a reader
    // then finds the angle of a point apart from its place on the meridian, also where the meridian stands still at the axis.
    std::optional<P> turned;
};
struct Solid {
    static constexpr double resolution=1e-8; // points this close (mm) are one point, unless they have different names
    std::vector<P> points;
    std::vector<NurbsEdge> edges;
    std::vector<Field> fields;
    // First field of every inward directed closed cavity.
    std::vector<Id> cavities;
    // Separate parts allowed (without cavities): every connected part its own solid in STEP.
    bool parts=false;
    double deviation=0; // largest measured deviation on approximated faces in mm
    void scale(double factor,P center={});
    void stretch(P factor); // each axis by its own factor
    // names: the boundary of the face (counterclockwise from outside) whose curves carry names; the sides of the patch take them.
    void append(const Patch&,bool around=false,Loop names={});
    // The outer loop runs counterclockwise seen from outside, also with around=true.
    void face(const Loop& outer,const std::vector<Loop>& holes={});
    void trim(const Patch&,const Loop& outer,const std::vector<Loop>& holes={},bool around=false);
    void cylinder(P origin,P axis,double radius,const Loop& outer,bool around=false);
    void check() const;
    bool drop_collapsed(); // see there; whether a face was left out
    // Without mesh: only the quadrature. any_sense: also a shell with its inside out, whose volume comes out negative.
    Build measure_and_triangulate(bool with_mesh=true,bool any_sense=false) const;
    Build measure_faces() const; // the sum over the faces, also of an open sheet (then only the area means something)
    void move(P by);
    P moment() const; // first moments (integral of x, y, z over the volume), quadrature as in the measurement
private:
    std::map<int,Id> named;                     // name of a point -> its number, while building
    std::map<std::array<int,3>,int> edge_names; // (edge name > 0, end names along it) -> edge number, while building
    Id point(P p,int name);
    int edge_number(const Curve& k);
    void limit(Field&,const Loop& loop);
    void close_poles(Field&) const;
};

struct Chart {
    const Field& v;
    P x,y;
    double tol=1e-7; // largest distance from an edge point to the patch in uv()
    mutable std::vector<P> grid; // the 7 x 7 start points of uv() on the patch, computed once
    Chart(const Field&,P anchor);
    P uv(P p) const;
    Jet surface_area(double u,double v) const;
};
Mesh triangulate(const Solid& g);
// Refuses a solid with a face whose edges cross or touch outside their common vertices, or a planar face that is inside out
// (loop_check.cpp). Solid::check looks at the topology only.
void check_loops(const Solid& g);
bool quadric(Solid&,const parameters::W& ops);
void offset_block(Solid&,P low,P high,double distance,P bore={},double radius=0);
void cut_radial_lower(Solid&,const Patch&,P floor,double radius,P height);
void roll_roof(Solid&,const Patch&,double floor_slab,int edge_number,double radius);
bool connecting(Solid&,const parameters::W&);
bool drafting(Solid&,const parameters::W&);
void close_prisms(Solid&,const std::vector<std::pair<P,P>>& blocks,double degrees,double outer,double inner);
struct Transition {
    double width,height;
    enum OpKind { arc,segment,conical,g2,given } kind=arc;
    double rho=0;
    std::vector<std::array<double,2>> poles; // given: (1, 0) at the end of height, (0, 1) at that of width, (0, 0) the edge
};
void edit_edge(Solid&,const Solid&,const std::string& choice,Transition);
void edit_angle(Solid&,P low,P high,int direction,int side1,int side2,Transition);
void offset_prism(Solid&,const Solid&,double distance);
void offset_revolution(Solid&,const Solid&,double distance,bool cavity=false);
// What is at least t inside the ellipsoid of revolution about z with half axes a (equator) and b and center c, also past its
// least radius of curvature. False (nothing done) where t is well below that radius.
bool shrink_spheroid(Solid&,const algebra::Fraction& a,const algebra::Fraction& b,P c,const algebra::Fraction& t,bool cavity);
void thicken(Solid&,const Patch&,double distance);
void guides(Solid&,const spline11::Command&);
// From a to z at an even pace, meanwhile turned about the z axis by an angle in radians (loft.cpp).
Curve spiral(P a,P z,double angle);
void cut_lower_face(Solid&,const Patch&,P height); // z <= height.x + height.y*x + height.z*y
void subtract_block(Solid&,const Patch&,P low,P high);
void subtract_cylinder(Solid&,const Patch&,P base,double radius,double top);
void limit_radial(Solid&,const Patch&,P floor,double radius,double hole=0);
void cross_roofs(Solid&,const Patch&,double degrees,double floor);
void unite_plates(Solid&,const Patch&,const Patch&,double floor_slab,double top);
void cut_rounded_patches(Solid&,const Patch&,P displacement);
void unite_coaxial(Solid&,P base,double r,double top,const Patch& inner,
                      P outer,double R,double end);
Solid make(const parameters::W& ops);
Solid make(const spline11::Command&);
}
