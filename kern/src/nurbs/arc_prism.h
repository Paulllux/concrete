#pragma once
// Prism on an arc outline as a directed NURBS shell.
#include "nurbs/nurbs.h"
#include "solids/revolved.h"
#include <optional>

namespace wkern::nurbs {
// Directed shell of a (drafted) prism on an arc outline; empty with a crown.
std::optional<Solid> arc_prism(const revolved::ArcPrismShape&);
}
