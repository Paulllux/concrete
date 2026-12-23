#pragma once
// The parameters (angle about the axis, second parameter) on a surface of revolution, and the edges of a face in them. For the
// division of such a face into patches (blend/rolling_ball_body.cpp, blend/rolling_ball_grid.cpp).
#include "blend/rolling_ball.h"
#include "core/libm.h"
#include <cmath>
#include <functional>
#include <optional>
#include <utility>
#include <vector>

namespace wkern::rolling_ball {
constexpr double pi=3.14159265358979323846;
// Parameters (angle about the axis, second parameter) on a surface of revolution.
struct UV { double u,v; };
inline P local_y(const Surface& d) { return cross(d.z,d.x); }
inline UV param(const Surface& d,P q) {
    P e=q-d.o,y=local_y(d);
    double h=dot(e,d.z);
    double px=dot(e,d.x),py=dot(e,y),rho=dmath::hypot(px,py);
    double u=dmath::atan2(py,px);
    switch (d.kind) {
    case Surface::cylinder: case Surface::cone: return {u,h};
    case Surface::sphere: return {u,dmath::atan2(h,rho)};
    case Surface::torus: {
        double v=dmath::atan2(h,rho-d.R);
        while (v-d.v0>pi) v-=2*pi;
        while (v-d.v0<=-pi) v+=2*pi;
        return {u,v};
    }
    default: break;
    }
    return {0,0};
}
inline bool revolution(const Surface& d) {
    return d.kind==Surface::cylinder || d.kind==Surface::cone || d.kind==Surface::sphere || d.kind==Surface::torus;
}
inline double rotate_at(double a,double ref) {
    while (a-ref>pi) a-=2*pi;
    while (a-ref<-pi) a+=2*pi;
    return a;
}
// At the pole of a sphere or the apex of a cone the angle is undetermined.
inline bool pole(const Surface& d,P p) {
    P e=p-d.o;
    double h=dot(e,d.z),rho=norm(e-d.z*h);
    if (d.kind==Surface::sphere) return rho<1e-9*d.r+1e-15*norm(p); // the rounding of the coordinates counts on a tiny one
    if (d.kind==Surface::cone) return rho<1e-9*(1+std::abs(d.r));
    if (d.kind==Surface::torus) return rho<1e-9*(1+std::abs(d.R)); // apex of a spindle torus (r > |R|), also a lemon (R < 0)
    return false;
}
// Samples along a loop, n per edge, the angle unrolled continuously from near ref. sense: that of the face, for a loop through two
// poles.
std::vector<UV> unroll(const Surface&,bool sense,const nurbs::Loop&,double ref,int n=24);
// Winding about the axis; poles do not count, the jump across them takes the short way. A loop that passes a pole once
// does not wind about the axis (the pole lies on its boundary).
double circuit(const Surface&,const nurbs::Loop&);
// The point with these parameters.
P at(const Surface&,UV);
// The meridian from p to q (one of them may be a pole). An arc is always made with rising v: the faces on both sides of it have the
// same curve.
Curve meridian(const Surface&,P p,P q);
// Does the face lie to the left (1) or to the right (-1) of its edges in the plane of the parameters?
int side_of_edges(const Piece&);
// The local maxima of f between 0 and 1, also beside the ends: seen in n steps, the turning point itself by golden section.
std::vector<double> peaks(const std::function<double(double)>& f,int n);
// The parameters (0: the angle about the axis, 1: the other) at which an edge turns back, and those of its ends. Without jumps, from ref.
std::vector<double> turns(const Surface&,const Curve&,int axis,double ref);
// The least and the greatest angle about the axis of a loop.
std::pair<double,double> reach(const Surface&,bool sense,const nurbs::Loop&);
// The meridian of a cylinder at angle u: a vertex of the face that lies on it, otherwise the point at height 0.
P meridian_anchor(const Piece&,double u);
// Is k a circle about the axis of cylinder d (all poles exactly at the same height)?
bool circle_around_axis(const Surface& d,const Curve& k);
// Where the meridian of cylinder d through the anchor meets that circle, taken from the surface.
P on_meridian(const Surface& d,P anchor,const Curve& k);
// Is k a circular arc (rational quadratic)? Then center and sense of rotation.
bool circular_arc(const Curve& k,P& c,P& n);
// The piece s of k keeps the name of the edge, and the name of an end it shares with k.
Curve piece_of(const Curve& k,bool first,bool last,Curve s);
// The parts of k between the rising parameters ts (the first 0, the last 1). anchors: on a cylinder those of the meridians that cut k,
// one per cut, or empty.
std::vector<Curve> cut_at(const Surface& d,const Curve& k,const std::vector<double>& ts,const std::vector<P>& anchors);
// The faces that loops bound that do not go round the axis: every outer loop with the holes in it. mid: an angle in their middle; side:
// see side_of_edges.
std::vector<Piece> by_outer_loop(const Surface&,bool sense,const std::vector<nurbs::Loop>&,double mid,int side);

// Planes in which no seam may lie (see body(hull, avoid)): point and unit normal.
using Avoid=std::vector<std::pair<P,P>>;
bool meridian_avoided(const Surface&,double u,double v0,double v1,const Avoid*);

// Does the face go round so far that no window of one turn in the plane of the parameters holds it: is it what lies outside its edges
// on a sphere or torus, do they run round the tube, or do they wind past their own beginning (a strip along a helix)? The band between
// two edges round the axis, or with a pole or apex on one side, is no such face.
bool goes_all_round(const Piece&);
// The middle tube angle of a torus face inside one loop, if the seam opposite its v0 runs through it.
std::optional<double> tube_middle(const Piece&);
// A face laid on the cells of a grid of meridians and parallels, whatever it covers (blend/rolling_ball_grid.cpp).
std::vector<Piece> part_grid(const Piece&,const Avoid* =nullptr);
}
