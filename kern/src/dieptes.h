#pragma once
// Dieptes: welke bewerking in een open profielcel op welke diepte het materiaal bepaalt.

#include "kern.h"
#include <algorithm>
#include <utility>

namespace wkern::detail {

// De ordening van de dieptegrenzen moet vastliggen op de open profielcel.
template<class Grens>
class Dieptes {
    std::vector<std::pair<Grens, Id>> grenzen;
    std::vector<unsigned char> actief, vult;

public:
    explicit Dieptes(std::size_t aantal) : actief(aantal), vult(aantal) {}

    void voeg_toe(Id i, Grens laag, Grens hoog, bool materiaal) {
        grenzen.emplace_back(laag, i);
        grenzen.emplace_back(hoog, i);
        vult[i] = materiaal;
    }

    std::vector<Grens> wissels() {
        std::stable_sort(grenzen.begin(), grenzen.end());
        std::vector<Grens> rij;
        bool vol = false;
        Id laatste = 0;
        for (auto g = grenzen.begin(); g != grenzen.end();) {
            const Grens& y = g->first;
            do {
                actief[g->second] ^= 1;
                laatste = std::max(laatste, g->second + 1);
            } while (++g != grenzen.end() && g->first == y);
            // De laatste actieve bewerking beslist.
            while (laatste && !actief[laatste - 1]) --laatste;
            const bool nieuw = laatste && vult[laatste - 1];
            if (nieuw != vol) rij.push_back(y);
            vol = nieuw;
        }
        grenzen.clear();
        return rij;
    }
};

} // namespace wkern::detail
