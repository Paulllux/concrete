#pragma once
// Volume of the intersection of two surfaces, and related integrals.

#include "inhoud.h"

namespace wkern::freeform {

// Antiderivatives of 1, sqrt(r²-x²) and r²-x² respectively, evaluated between x0 and x1.
std::array<algebra::volume::Bounds,3> disk_integrals(
    const algebra::BigInt& r, const algebra::Real& x0, const algebra::Real& x1,
    std::size_t bits);

} // namespace wkern::freeform
