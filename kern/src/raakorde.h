#pragma once
// Cyclische orde van halfribben rond een knoop.
#include "snijkaart.h"

namespace wkern::vrij::rand {
// Drie van de knoop af gerichte halfribben. Volgt a vóór b bij een
// omloop met de klok mee vanaf de omgekeerde inkomende halfribbe?
bool eerder(const Snijgrens& grens,Id vlak,int zin,Id knoop,Id terug,Id a,Id b);
}
