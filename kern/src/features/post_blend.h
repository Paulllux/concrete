#pragma once
// Rolling ball transition from a post to a curved base.
#include "features/feature_model.h"

namespace wkern::feat {
// The top of the base is the positive part of the sphere or of the x cylinder with center c and radius R. All
// sizes in mm.
struct Roll {
    bool sphere;
    P c; R radius;
    R left,right; // x cylinder from x=left to x=right
    R foot,outer;  // sphere on z cylinder, bottom z=foot, radius outer
    R a,b,y,s,top;  // base of the post = line (a,y) to (b,y) + disk s
    R r;            // radius of the rolling ball
};
// Recognition and sizes of the base and the post, without rolling strip.
bool roll_base9(const Ops&,Model&,Roll&);
// Add the area and the vertical flux of the rolling strip.
void roll_size9(const Roll&,Model&);
bool roll9(const Ops&,Model&);
}
