#pragma once
// Ringtorus gesneden door een scheef vlak door het middelpunt.
#include "vrij.h"
#include "schijf.h"

namespace wkern::vrij {
// Rechtshandige vlakbasis (cosinus,0,sinus), (0,1,0). De torus heeft
// centrum 0 en as z. Het materiaal ligt onder het vlak, n.X <= 0.
// R en r zijn in invoereenheden. De gehele maten en de plaatsing
// bepalen de geometrie. De schijven dienen voor meting en weergave.
struct Ringsnede {
    rand::S R,r,cosinus,sinus;
    Maat groot,klein;
    Plaatsing plaatsing;
    // Richting (u,v) in de vlakbasis, met u²+v²=1.
    // Straal sqrt(R²-r²+d²) + tak*d, d²=r²-R²*sinus²*u².
    struct Knoop { int u,v,tak; };
    std::array<Knoop,8> knopen;
};

std::optional<BRep> ringsnede(const std::vector<Bewerking>& ops);
std::string toets_ringsnede(const BRep& b);
std::size_t ringknopen(const BRep& b);
}
