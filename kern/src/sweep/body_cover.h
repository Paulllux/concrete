#pragma once
// How deep a point lies inside what a moving solid sweeps.
//
// pose() and contains(): certainly inside, from bounds alone. depth(): the exact number, for the choice between neighbors.
//
// The solid at rest is a distance field over its own patches. A point is followed through time in the frame of the solid. As long as it is
// at least s away from the wanted depth, it cannot get there before it has covered s, so time advances by s over its highest speed
// (the sphere tracing of Hart 1996, here along the path of the point instead of a ray). Moments come from a table; whatever falls
// between two of them can only keep a point that could have gone, never drop one that should stay.
#include "sweep/contact_patches.h"
#include "sweep/distance_field.h"
#include <memory>

namespace wkern::body_sweep {
class BodyCover {
public:
    // flat: deviation of the triangles from the solid; finest: smallest cell of the distance field; o: how
    // exact the patches of the solid are.
    BodyCover(const ContactComplex& c,double flat,double finest,int poses,const PatchOptions& o={});
    // Where to look first: in the pose that was right for the last point and in the deepest one seen near here.
    // triangles: at the best pose also the distance to the triangles counts, not the bounds of the field alone; triangle: the last nearest one.
    struct Search { int near=-1,deepest=-1; bool triangles=false; int triangle=-1; };
    // Number of a pose in which x lies more than `deeper` inside the solid, or -1.
    int pose(P x,double deeper,Search& w) const;
    // Does a piece of surface over the unit square certainly lie inside as a whole? Divided until every part fits in a ball around its
    // middle that some pose of the solid contains; no if that takes parts smaller than `smallest`.
    bool contains(const std::function<P(double,double)>& piece,double smallest) const;
    // The same with the exact depth where the bounds of the field do not reach, for what lies closer to the surface.
    bool contains_exactly(const std::function<P(double,double)>& piece,double smallest) const;
    // The lowest signed distance of x to the solid over the motion, as far as it is negative: 0 for a point that never comes inside, -enough or
    // less as soon as that is certain. Exact but for the patches of the solid (2e-8).
    // when: optional, in: a moment to try first, taken from a point nearby; out: the moment at which x lies that deep, or unchanged.
    // longest: number of poses between two moments, at most. Another face can come nearer and leave again between them, and then a valley is
    // missed, never made: with 64 for 1 in 15,000 points of a hull, with 4 for none.
    double depth(P x,double enough,double* when=nullptr,int longest=4) const;
    // A proof that x lies at no moment deeper than `slack` inside the solid, and how near the solid comes to it. No moment is skipped: at every
    // stop a ball is measured that is free of the solid, and the path of the point certainly stays in it until the next stop.
    // outward: the direction in space away from the solid where it touches x. It only makes the balls larger there.
    struct Clear {
        enum { proven,inside,unsettled } end=unsettled;
        double least=1e300,when=0;                     // the lowest distance met, and its moment
        int stops=0;
    };
    Clear clear(P x,P outward,double slack) const;
    // Does the solid certainly stay r away from x all the time (0.99 r between two moments)? met: in, a moment to try first; out, if not, one
    // at which that has no proof.
    bool away(P x,double r,double& met) const;
    box_tree::Box reach() const;                       // a box around all the solid comes to
    // The signed distance of a point in the frame of the solid. near: in, a triangle to begin with or -1; out, the nearest one. up: the
    // direction in which it grows.
    double distance(P p,int& near,P* up=nullptr) const;
    const DistanceField& field() const { return *field_; }
    double time(int pose) const { return from_+step_*pose; }
private:
    struct Pose { P x,y,z,b; };                        // columns of the rotation and the shift
    const BodyMotion& motion_;
    std::vector<ContactPatch> patches_;                // of the solid, in its own frame
    struct Origin { int patch; std::array<std::array<double,2>,3> corner; };   // of a triangle: its corners in the parameters of its patch
    std::vector<Origin> origin_;
    double deviation_=0;                               // of the triangles from the solid, at most
    std::vector<double> deviations_;                   // the same per patch
    std::unique_ptr<const DistanceField> field_;
    std::vector<Pose> poses_;
    double from_=0,step_=0,turn_=0,shift_=0;           // highest angular speed and highest speed of the origin
    // The motion as clear() needs it: bounds on w and v with their first two derivatives, and on the place b of the solid.
    struct Bounds { double w=0,v=0,dw=0,dv=0,ddw=0,ddv=0,b=0; } most_;
    double size_=0;                                    // of the solid
    double jerk(P x) const;                            // bound on the third derivative of the path of x in the frame of the solid
    // The dividing of both. deeper(x, r): does some pose certainly hold the ball of radius r around x?
    template<class F> bool covered(const std::function<P(double,double)>& piece,double smallest,bool triangles,const F& deeper) const;
    P body(P x,const Pose& p) const { const P d=x-p.b; return {dot(p.x,d),dot(p.y,d),dot(p.z,d)}; }
};
}
