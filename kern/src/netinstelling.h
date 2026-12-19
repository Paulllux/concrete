#pragma once
// Netinstellingen: ondergrens van de bemonstering en de breedtecirkel van een bolkap in de STL.
#include <cmath>
#include <limits>
#include "wis.h"

namespace wkern::detail {

// Ook geneste netbouw (samengestelde schillen) gebruikt dezelfde ondergrens.
// Alleen trianguleer_stl verhoogt die, uitsluitend op zijn eigen draad.
inline thread_local bool fijn_net = false;

inline double netminimum(double gewoon, double fijn) {
    return fijn_net ? fijn : gewoon;
}

// Bolkap met as evenwijdig aan een wereldas, alle maten in mm. Past er
// tussen top en rand geen ander binary32-peil, kies één breedtecirkel
// op de bol die in de STL op het peil van de top terechtkomt. Voor
// kaphoogte h, randstraal b en afgeronde hoogte q moet de straal xb
// dan voldoen aan q b² (1 + x + x²) / 3 = h (3 b² + h²) / 6.
// Zo blijft de gemiddelde doorsnede behouden, afgezien van de koorden.
// Geef de breedtehoek vanaf de pool, of nul voor de gewone bemonstering.
inline double poolhoek(double top, double rand, double b, double r) {
    const auto grens = std::numeric_limits<float>::max();
    if (!(std::abs(top) <= grens && std::abs(rand) <= grens && b > 0 && b <= r)) return 0;
    const float a = float(top), e = float(rand);
    if (a == e || std::nextafter(a,e) != e) return 0;
    const double h = std::abs(top-rand), q = std::abs(double(a)-e);
    const double som = (h/q)*(3+(h/b)*(h/b))/2;
    if (!(h <= r && som > 1 && som < 3)) return 0;
    const double x = (std::sqrt(4*som-3)-1)/2;
    const double hoek = wis::asin(x*b/r);
    const double hoogte = r*(1-wis::cos(hoek));
    if (float(top+std::copysign(hoogte,rand-top)) != a) return 0;
    return hoek;
}

} // namespace wkern::detail
