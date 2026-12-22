#pragma once
// Input check and construction of a solid for export.
#include "core/types.h"

namespace wkern {

// Strict input for export. The older recipe format may fold a signed profile over the axis. Here profiles are
// simple loops with r >= 0.
void check_input(const std::vector<Operation>& ops);
BRep build_for_export(const std::vector<Operation>& ops);

} // namespace wkern
