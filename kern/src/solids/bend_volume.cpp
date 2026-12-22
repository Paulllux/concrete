// Volume of a pipe bend with a center radius smaller than the tube radius, with proven bounds.
#include "solids/bend.h"
#include "solids/surface_integrals.h"

namespace wkern::freeform {
// The two full cylinders have a common part. At fixed y this is a square with side sqrt(r²-y²)-R up to |y|=h.
// In the positive quadrant a quarter revolution of a circle segment is added.
boundary::G bend_volume(Point sizes,std::size_t bits) try {
    using namespace boundary;
    if (bits>192) throw Unsupported("rounding of the bend volume");
    S scale=std::scalbn(1.,std::ilogb(double(sizes[1])));
    auto R=number(sizes[0])/scale,r=number(sizes[1])/scale,L=number(sizes[2])/scale;
    auto h=root((r-R)*(r+R)),t=h/(R+r);
    // beta = acos(R/r) = 2 atan(t).
    auto beta=integral([&](S u) {return 2*t/(1+kw(u*t));},bits>96);
    auto segment=r*r*beta-R*h;
    auto overlap=4*h*h*h/3-2*R*segment;
    auto sector=pi()*.5*(2*h*h*h/3+R*(pi()*r*r-segment));
    return range((2*pi()*r*r*L+sector-overlap)*scale*scale*scale);
} catch (const boundary::Split&) { throw Unsupported("undecided bend interval"); }
}
