#pragma once
// Maten van een pijpbocht en een schuine ringsnede.
#include "meetveld.h"
#include "ringsnede.h"

namespace wkern::meting {
vrij::rand::Som pijpbocht(Punt maten,vrij::rand::S schaal,bool fijn);
vrij::rand::Som schuine_ring(const vrij::Ringsnede& ring,vrij::rand::S schaal,bool fijn);
}
