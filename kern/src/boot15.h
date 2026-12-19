#pragma once
// Lichaam uit een B-rep in tabelvorm, met zijn net, zwaartepunt en traagheid.
#include "vrij11.h"

namespace wkern::boot15 {
using Drie=std::array<double,3>;
struct Boot {
    vrij11::Bouw bouw;
    Drie centrum{},dc{};
    std::array<Drie,3> tensor{},di{};
};
Boot maak(std::string_view recept);
}
