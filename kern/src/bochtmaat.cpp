// Inhoud van een pijpbocht met kleinere middenstraal dan buisstraal, met bewezen grenzen.
#include "bocht.h"
#include "meetveld.h"

namespace wkern::vrij {
// De twee volle cilinders hebben een gemeenschappelijk deel. Bij vaste y
// is dat een vierkant met zijde sqrt(r²-y²)-R tot aan |y|=h. In het
// positieve kwadrant komt een kwartomwenteling van een cirkelsegment.
rand::G bochtinhoud(Punt maten,std::size_t bits) try {
    using namespace rand;
    if (bits>192) throw NietOndersteund("afronding van bochtinhoud");
    S schaal=std::scalbn(1.,std::ilogb(double(maten[1])));
    auto R=getal(maten[0])/schaal,r=getal(maten[1])/schaal,L=getal(maten[2])/schaal;
    auto h=wortel((r-R)*(r+R)),t=h/(R+r);
    // beta = acos(R/r) = 2 atan(t).
    auto beta=integraal([&](S u) {return 2*t/(1+kw(u*t));},bits>96);
    auto segment=r*r*beta-R*h;
    auto overlap=4*h*h*h/3-2*R*segment;
    auto sector=pi()*.5*(2*h*h*h/3+R*(pi()*r*r-segment));
    return bereik((2*pi()*r*r*L+sector-overlap)*schaal*schaal*schaal);
} catch (const rand::Splits&) { throw NietOndersteund("onbeslist bochtinterval"); }
}
