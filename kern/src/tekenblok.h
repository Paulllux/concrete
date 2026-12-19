#pragma once
// Tekenblok: tekens van vlak- en kwadriekafstanden voor vier punten tegelijk.
#include "kern.h"

namespace wkern::vrij {
struct Tekenblok {
    double p[3][4]{},n[3][4]{},r[4]{},k[4]{};
    int vlak=0;
    double afstand=1,normaal=1,helling=1;
};
bool heeft_avx2();
// Twee maskers per viertal. Geen bit betekent nader te bepalen.
unsigned tekenblok(const Tekenblok& b,const double x[3],double vlakgrens,double kwadriekgrens);
}
