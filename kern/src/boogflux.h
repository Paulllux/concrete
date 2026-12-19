#pragma once
// Flux en productintegralen langs de snijbogen van twee cilinders.

#include "../../algebra/src/inhoud.h"

namespace wkern::vrij {

// w = (u × v)/|u × v|, d = (b.p-a.p)·w, x = positie langs w vanaf as a.
// y = sy sqrt(b.r²-(x-d)²), z = sz sqrt(a.r²-x²), x0 < x1.
// Maskers per eindpunt hebben bit 1 bij y=0 en bit 2 bij z=0.
// Beide mantelbijdragen met de oriëntatie van de doorsnede.
algebra::inhoud::Grenzen boogflux(
    const algebra::Drager& a,const algebra::Drager& b,int sy,int sz,
    const algebra::inhoud::Grenzen& x0,const algebra::inhoud::Grenzen& x1,
    int nul0,int nul1,std::size_t bits);

// Integraal van |y z| dx in hetzelfde coördinatenstelsel. Voor x0 < x1
// moeten beide eindpunten binnen de gemeenschappelijke projectie liggen.
// Een niet-nul masker wordt gecontroleerd. Een ontbrekend masker wordt bepaald.
algebra::inhoud::Grenzen productintegraal(
    const algebra::Drager& a,const algebra::Drager& b,
    const algebra::Reeel& x0,const algebra::Reeel& x1,
    int nul0,int nul1,std::size_t bits);

} // namespace wkern::vrij
