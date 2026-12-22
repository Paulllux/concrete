#pragma once
// Sizes of a pipe bend and a slanted ring section.
#include "solids/surface_integrals.h"
#include "solids/ring_section.h"

namespace wkern::measurement {
freeform::boundary::Sum pipe_bend(Point sizes,freeform::boundary::S scale,bool fine);
freeform::boundary::Sum slanted_ring(const freeform::RingSection& ring,freeform::boundary::S scale,bool fine);
}
