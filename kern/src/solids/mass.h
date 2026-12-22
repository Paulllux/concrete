#pragma once
// Mass measurement of a B-rep: area, centroid and inertia with error bound.
#include "core/types.h"

namespace wkern {
// Area in mm². For a Fraction the error is the half interval width before the last, uniquely determined
// binary64 rounding.
Fraction total_area(const BRep& bound);

struct MassMeasurement {
    Fraction volume, total_area;
    // Unit density. Centroid in mm and central inertia in mm^5. These absolute error bounds also cover the
    // rounding of the result.
    std::array<double,3> centroid{}, error_centroid{};
    std::array<std::array<double,3>,3> inertia{}, error_inertia{};
};
MassMeasurement measure(const BRep& bound);
}
