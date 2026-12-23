#pragma once
// The last word on the solid that a free body sweeps, after the bounding and apart from it: is the closed shell the boundary of all the
// places where the body comes? The body itself says so, by its distance to points of the shell; nothing of how the shell was found counts.
#include "sweep/body_envelope.h"
#include <cstddef>

namespace wkern::body_sweep {
// What was looked at.
struct EnvelopeCheck {
    std::size_t points=0,stops=0,most_stops=0;
    double deepest=0,farthest=0;                       // of a point: the nearest the solid comes to it
    double cell=0;                                     // of the grid for voids
    std::size_t pockets=0;                             // of free space, not reached from outside in that grid
};
// Refuses, with the place, if a point of a face lies inside the swept solid at some moment, is never reached by the body, or has the body on the
// outer side of its face; or if the shell is full where the body never comes. On every face `rows` points, each halfway the widest stretch of the
// face on a line through its parameters, and the middle of every edge: a face cut off in the wrong place has its edge in the wrong place.
EnvelopeCheck check(const Shell& shell,const BodyEnvelope& e,int rows=3);
}
