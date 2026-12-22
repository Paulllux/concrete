#pragma once
// Internals of noffset: planar geometry (line segments and arcs), ordering by distance, layers.
#include "offset/offset.h"
#include <functional>
#include <memory>
#include <string>
#include <vector>

namespace wkern::noffset {
using free11::P;
using rolling_ball::Hull;
using rolling_ball::Surface;

struct Q { double x=0,y=0; };
inline Q operator+(Q a,Q b) { return {a.x+b.x,a.y+b.y}; }
inline Q operator-(Q a,Q b) { return {a.x-b.x,a.y-b.y}; }
inline Q operator*(Q a,double k) { return {a.x*k,a.y*k}; }
inline double dot(Q a,Q b) { return a.x*b.x+a.y*b.y; }
inline double cross(Q a,Q b) { return a.x*b.y-a.y*b.x; }
double length(Q a);
inline Q right(Q t) { return {t.y,-t.x}; } // right normal of a direction

// Line segment or circular arc from a to b. Arc: center c, radius r, start angle h0, signed sweep dh (dh > 0
// counterclockwise). The region lies to the left of the direction of travel.
struct El {
    bool arc=false;
    Q a,b,c;
    double r=0,h0=0,dh=0;
    long long key=-1; // generator (see Expr)
    bool around=false;        // against the direction of the generator
    bool reverse_side=false; // offset past the center: the generator lies to the right
    Q point(double t) const;
    Q touch(double t) const; // unit tangent
    double length() const;
    double param(Q q) const; // parameter of the foot point (unbounded)
    El part(Q p,Q q) const;  // part from p to q in the same turning direction
    El times() const;
};
El segment(Q a,Q b);
El circular_arc(Q c,double r,Q a,Q b,int sense); // a == b: full circle
double distance(const El&,Q);
using Loop=std::vector<El>;
bool inner(const std::vector<Loop>&,Q);
double edge_distance(const std::vector<Loop>&,Q);
double surface_area(const Loop&);
// Intersection points of two elements (also touching points and end points; overlap: the end points of the
// overlap).
struct Cut { double ta,tb; Q p; };
void intersection_points(const El&,const El&,std::vector<Cut>&,double tol,bool unbounded=false);
// Cut all candidates against each other; a piece stays if the membership on its two sides differs, oriented
// with the region on the left.
std::vector<El> orders(const std::vector<El>& raw,const std::function<bool(Q)>& in,double tol,double test);
// The same with a class per piece (part of raw[i] from t0 to t1): +1 region left, -1 right, 0 no boundary.
using Category=std::function<int(const El& raw,double t0,double t1)>;
std::vector<El> orders(const std::vector<El>& raw,const Category& category,double tol);
int test_category(const std::function<bool(Q)>& in,const El& e,double t0,double t1,double test);
std::vector<Loop> loops(std::vector<El> pieces,double tol);
std::vector<El> split(const El&,const std::vector<Q>& points,double tol);

// 2.5D: axis a, plane (e1, e2), layers [z0, z1] x region.
struct Layer { double z0=0,z1=0; std::vector<Loop> loops; std::vector<std::vector<int>> face; };
struct Layers {
    P e1{1,0,0},e2{0,1,0},a{0,0,1};
    std::vector<Layer> layers;
    double size=1;
    P three(Q q,double z) const { return e1*q.x+e2*q.y+a*z; }
    P direction(Q q) const { return e1*q.x+e2*q.y; }
    Q two(P p) const { return {free11::dot(p,e1),free11::dot(p,e2)}; }
    double height(P p) const { return free11::dot(p,a); }
};
Layers layers_from(const Hull&,const P* axis=nullptr); // axis: imposed axis (draft)
// The layer at height z (side -1: just below, +1: just above); -1 outside the solid.
int low_on(const Layers&,double z,int side,double tol);

// A section expression: per height candidate elements with a generator, a membership, and per generator the
// element at each height and its surface in space.
struct Expr {
    virtual ~Expr()=default;
    double test_size=1e-7; // distance of the test points beside a piece
    virtual void raw(double z,int side,std::vector<El>& out) const=0;
    virtual bool in(Q x,double z,int side) const=0;
    // Does the piece from t0 to t1 of a candidate lie on the boundary? +1 region left, -1 right, 0 not.
    virtual int edge(const El& e,double t0,double t1,double z,int side) const;
    virtual El element(long long key,double z) const=0;
    virtual Surface surface(long long key) const=0;
    virtual void height_list(std::vector<double>& out) const=0;
};
// Distance sheet: layers grown (shrink = false) or the complement grown and then inverted.
std::unique_ptr<Expr> distance_sheet(const Layers&,double d,bool shrink,int sheet);
std::unique_ptr<Expr> solid_sheet(const Layers&,int sheet);
std::unique_ptr<Expr> difference(std::unique_ptr<Expr> a,std::unique_ptr<Expr> b,int sheet_b);
// The part of a below (or above) the height z0; within tolz of it z0 is the only bound height.
std::unique_ptr<Expr> half_sheet(std::unique_ptr<Expr> a,double z0,bool below,double tolz);
std::unique_ptr<Expr> draft_sheet(const Layers&,const std::vector<char>& chosen,double k,double z0,int sheet);
// Tangency by construction after that draft: two neighboring walls that touch in r and get the same draft move by the same
// distance at every height, so they touch again, all along their line.
std::vector<rolling_ball::Touch> draft_touch(const Hull& r,const Layers&,const std::vector<char>& chosen,double k,double z0);
// Chosen walls (per face of the hull) shifted parallel by d, or removed (the neighbors extended).
std::unique_ptr<Expr> shifted_sheet(const Layers&,const std::vector<char>& chosen,double d,int sheet);
std::unique_ptr<Expr> without_sheet(const Layers&,const std::vector<char>& chosen,int sheet);
// The hull of an expression (sections, events, faces, sewing).
Hull build(const Expr&,const Layers&);
}
