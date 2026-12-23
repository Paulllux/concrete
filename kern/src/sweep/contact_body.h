#pragma once
// A B-rep solid as the envelope of its motion sees it: faces cut into panels on which the surface is smooth, rims (the edges of
// the solid and the cuts) with their feet and normals on both sides, and at every vertex one normal per group of faces that meet
// smoothly there.
//
// The function that carries everything is g = n . V, normal times velocity. It is evaluated from a panel, from a rim or from a
// vertex, and the three must agree where they meet, or the pieces of the envelope do not close. So the rim takes its normal from
// the faces, with a correction that is linear between its vertices and makes it exactly the vertex normal there. The correction is
// of the size of the angle between faces that count as smooth (below smooth_angle); the contact point it moves stays in the tangent plane, so the
// surface of the envelope changes by the square of it only.
#include "nurbs/nurbs.h"
#include "sweep/series.h"
#include <array>
#include <map>
#include <optional>
#include <vector>

namespace wkern::body_sweep {
using free11::P;

inline constexpr double smooth_angle=1e-5;

struct Jet2 { P p,u,v,uu,uv,vv; };

// One polynomial piece of a rational tensor B-spline in its local coordinates x, y in [-1, 1]. Outside that square the
// polynomial simply continues.
class SurfaceCell {
public:
    // Span (iu, iv): the cells between consecutive different knots, counted from 0.
    SurfaceCell(const free11::Patch& l,int iu,int iv);
    // A plane or cylinder over the rectangle [u0, u1] x [v0, v1] of its chart.
    SurfaceCell(P c,P x,P y,P n,double radius,std::array<double,4> rectangle);
    Jet2 operator()(double u,double v) const;   // derivatives with respect to u and v
    // The whole side (0: v = v0, 1: u = u1, 2: v = v1, 3: u = u0) is the point pole. The smooth s with S = pole + rho s, where rho is the
    // distance to the side in the parameter; exact, a division of polynomials.
    SurfaceCell without_pole(P pole,int side) const;
    std::array<double,4> box{};                 // u0, u1, v0, v1
private:
    enum Kind { polynomial,plane,cylinder } kind=polynomial;
    P c,ex,ey,n;                                // plane and cylinder
    double radius=0;
    int gu=0,gv=0;
    bool rational=false;
    std::vector<std::array<double,4>> a;        // a[i * (gv + 1) + j]: coefficient of x^i y^j, homogeneous
};

// The distinct knots of a clamped knot row.
std::vector<double> distinct(const free11::Row& k);

using Uv=std::array<double,2>;
using Span=std::array<int,4>;                    // cells [first u, last u] x [first v, last v]

// A face with parameters in millimeters: the arc length along the middle line of the patch in either direction. A fillet
// patch may change its pace at a knot while its shape stays smooth; by arc length only the shape counts.
class FaceSurface {
public:
    explicit FaceSurface(const nurbs::Field& f);
    struct Point { P p,u,v,n,nu,nv; };           // n: unit normal, outward; defined at a pole too
    Point operator()(Uv q,const Span& s) const;
    P place(Uv q) const;
    Span whole() const { return {0,int(knots[0].size())-2,0,int(knots[1].size())-2}; }
    // Nearest point: Newton from q. side >= 0: q stays on that side of the patch. Nothing if that does not converge.
    std::optional<Uv> find_foot(P p,Uv q,int side=-1) const;
    Uv foot(P p,Uv q,int side=-1) const;          // refuses instead
    bool flat() const { return is_flat; }
    Uv from_patch(double u,double v) const;      // parameters of the patch -> of the face
    std::array<std::vector<double>,2> knots;     // borders of the cells
    std::array<std::vector<double>,2> cuts;      // those where the shape itself has a jump in its second derivative
    std::array<std::vector<double>,2> bends;     // those with a jump too small for a cut
    double low(int d) const { return knots[std::size_t(d)].front(); }
    double high(int d) const { return knots[std::size_t(d)].back(); }
    int flip=1;                                  // outward normal = flip * S_u x S_v
    int pole=-1;                                 // the side that is one point
private:
    struct Local { std::size_t cell; double u,v,du,dv; int iu,iv; };   // parameters of the patch and their pace
    Local local(Uv q,const Span& s) const;
    Jet2 jet(const Local& l) const;              // with respect to the face parameters, without the change of pace in uu and vv
    void set_pace(const free11::Patch& l);
    void find_cuts(const free11::Patch& l);
    bool is_flat=false;
    P tip;
    std::array<std::vector<double>,2> own;       // the same borders in the parameters of the patch
    std::array<Series<1>,2> pace;                // face parameter -> patch parameter
    std::vector<SurfaceCell> cells,tips;         // tips: without the pole, empty without one
};

// A curve on the solid between two vertices, parameter 0 .. 1.
struct Rim {
    int a=-1,b=-1;                               // vertices
    int edge=-1;                                 // edge of the solid; -1: a cut inside a face, or a pole
    bool smooth=false;                           // both sides have the same tangent plane: one normal, no strip
    bool pole=false;                             // one point of space, a whole side of its patch
    bool exact=false;                            // the intersection of its two faces, to rounding; otherwise the edge as the solid gives it
    double length=0;
    Series<3> p;
    struct Side { int face=-1; Series<2> uv; Series<3> n; } side[2];   // the loop of side 0 runs with the curve
    // Vertices in between, where a cut of a face on side 0 (mask 1) or 1 (mask 2) ends.
    struct Break { double t; int vertex; int mask; };
    std::vector<Break> breaks;
    P place(double t) const { const auto v=p(t); return {v[0],v[1],v[2]}; }
    P normal(int s,double t) const { const auto v=side[smooth?0:s].n(t); return {v[0],v[1],v[2]}; }
};
struct HalfRim { int rim,side; double from,to; };   // walked from -> to; the face lies on the left seen from outside
using HalfRims=std::vector<HalfRim>;
struct Panel {
    int face;
    Span span;
    HalfRims loop;
    std::vector<HalfRims> holes;                     // only while the panels are made; see open_holes
};

struct ContactBody {
    explicit ContactBody(const nurbs::Solid& g);
    std::vector<FaceSurface> faces;
    std::vector<Rim> rims;
    std::vector<Panel> panels;
    std::vector<P> vertices;
    struct Corner { int vertex; P n; };          // a vertex with one group of smoothly joined faces
    std::vector<Corner> corners;
    int corner(int vertex,int face) const { return corner_of.at({vertex,face}); }
    double size=0;                               // half diagonal of the box, for tolerances
private:
    std::map<std::pair<int,int>,int> corner_of;
    void edge_rims(const nurbs::Solid& g);
    void common_vertices();
    void exact_rims();
    void loops(const nurbs::Solid& g);
    void cut(std::vector<Panel>& list,int direction,double at);
    bool around(const HalfRims& loop,Uv q) const;
    void open_holes(std::vector<Panel>& list);
    bool kink(const Rim& r,double t) const;
    void cut_at_kinks();
    void smooth_rims();
    void normals();
    int break_at(int rim,double t,int side);
};
}
