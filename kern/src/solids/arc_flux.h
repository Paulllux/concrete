#pragma once
// Flux and product integrals along the intersection arcs of two cylinders.

#include "inhoud.h"

namespace wkern::freeform {

// w = (u × v)/|u × v|, d = (b.p-a.p)·w, x = position along w from axis a. y = sy sqrt(b.r²-(x-d)²), z = sz
// sqrt(a.r²-x²), x0 < x1. Masks per end point have bit 1 at y=0 and bit 2 at z=0. Both lateral contributions
// with the orientation of the intersection.
algebra::volume::Bounds arc_flux(
    const algebra::Surface& a,const algebra::Surface& b,int sy,int sz,
    const algebra::volume::Bounds& x0,const algebra::volume::Bounds& x1,
    int zero0,int zero1,std::size_t bits);

// Integral of |y z| dx in the same coordinate system. For x0 < x1 both end points must lie within the common
// projection. A nonzero mask is checked. A missing mask is determined.
algebra::volume::Bounds product_integral(
    const algebra::Surface& a,const algebra::Surface& b,
    const algebra::Real& x0,const algebra::Real& x1,
    int zero0,int zero1,std::size_t bits);

} // namespace wkern::freeform
