#pragma once
// Net van een vlak uit gesloten lussen in zijn parametergebied.
#include "vrij11.h"

namespace wkern::boot15 {
using vrij11::P;

struct Knoop { double u,v; Id id; };
// Gesloten lussen zonder herhaald eindpunt. Aan weerszijden van een
// periodieke naad hebben verschillende (u,v) dezelfde ruimtelijke Id.
void maas(vrij11::Bouw& b, std::vector<std::vector<Knoop>> lussen, bool keer,
          const std::function<vrij11::Jet(double,double)>& vlak, double tolerantie);
}
