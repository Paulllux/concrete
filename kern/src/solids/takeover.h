#pragma once
// Takeover of a boundary into the free representation.
#include "core/types.h"
#include "drager.h"

namespace wkern::freeform {
std::optional<BRep> takeover(const std::vector<Operation>& ops);
// Surfaces with axis=-1 use the exact definition in the additional list. Without curves the intersection curves
// of the edges stay empty. Only for readers that derive the edges from the surfaces themselves, such as the
// STEP output.
void adopt_bound(BRep& b,const BRep& source,
                     const std::vector<algebra::Surface>& supplementary = {},
                     bool curves = true);
}
