#pragma once
// Merging of separate or nested shells.
#include "core/types.h"

namespace wkern::freeform {
// Requires proven separate boundaries, with the second inside the first for a cavity.
BRep add_shells(BRep a,BRep b,bool cavity);
std::optional<BRep> together(const std::vector<Operation>& ops);
}
