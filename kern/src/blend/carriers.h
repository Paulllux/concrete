#pragma once
// Points and curves on the surfaces that carry the faces of a hull: where several surfaces meet, and the curve two of them share.
// Used where faces move and their edges have to follow (offset/draft_faces.cpp) and where edges are found again (boolean/sewing.cpp).
#include "blend/rolling_ball.h"
#include <functional>
#include <optional>
#include <vector>

namespace wkern::rolling_ball {
// The plane through o with normal z (any length).
Surface plane_through(P o,P z);
// Signed distance to an unbounded surface, and its unit normal there.
double distance(const Surface&,P q,P& n);
// Are a and b the same unbounded surface (within tol)? Never for free-form faces.
bool same_carrier(const Surface& a,const Surface& b,double tol);
// Something a point has to satisfy besides lying on surfaces, as a distance to go against the unit normal n.
using Condition=std::function<double(P q,P& n)>;
// The plane a spline patch lies in, when all its poles do (within tol); its normal is that of the patch.
std::optional<Surface> plane_of(const Surface&,double tol);
// The point nearest to x (by Newton steps) that lies on all the surfaces and satisfies the conditions. False when they do not
// determine a point there.
bool meet(const std::vector<Surface>&,P& x,double size,const std::vector<Condition>& also={});

// A family of planes that cuts an edge once each while the edge moves in steps, for a parameter that depends on the shape and not
// on the old curve (whose speed may vanish): planes across the chord, or through the axis of one of the faces.
struct Fan {
    P o,axis,x,y;            // through the axis; the angle from x to y
    bool turns=false;        // otherwise across the chord
    std::vector<P> a,b;      // the ends of the edge per step
    std::vector<double> from,to; // their angles per step
    std::vector<double> key; // rising from 0 to 1, per point of the old edge
    std::vector<P> on;
    double angle(P q) const;
    Surface plane(double u,int step) const;
    P start(double u) const; // on the old edge
};
// a, b: the ends of the edge per step, the first of them those of the old curve. about: the surfaces whose axis may serve.
std::optional<Fan> fan_of(const Curve& old,bool closed,std::vector<P> a,std::vector<P> b,const std::vector<Surface>& about,double size);
// The curve f over [0, 1] from a to b: exact as one line, arc or conic, or as two conics (half an ellipse and more), otherwise
// fitted. off: the distance of a point from the surfaces it has to lie on. old: the curve whose parameter f follows, if any (f is
// smooth between its knots only).
Curve curve_through(const std::function<P(double)>& f,const Curve* old,P a,P b,const std::function<double(P)>& off,double size,
                    double& error);
}
