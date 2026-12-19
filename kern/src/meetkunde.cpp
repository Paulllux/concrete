// Meetkundige basisvragen op een B-rep: lusoppervlak, buitenlus, holte en inhoud.
#include "rond.h"
#include <stdexcept>

namespace wkern {
namespace detail {

Kromme Huid::kromme(Id h) const {
    const auto& a = punten[stappen[h].begin];
    const auto& b = punten[stappen[stappen[h].volgende].begin];
    for (int k = 0; k < 3; ++k) if (a[k] != b[k]) return {k};
    throw std::logic_error("ribbe zonder lengte");
}

// Bij vier zijden koppelen we per materiaalsector.
bool Huid::zelfde_sector(Id i, Id j) const {
    const auto& a = stukken[stappen[i].stuk];
    const auto& b = stukken[stappen[j].stuk];
    if (a.drager.as == b.drager.as) return false;
    const int k = kromme(i).as;
    const Id einde = stappen[stappen[i].volgende].begin;
    int richting = punten[einde][k] > punten[stappen[i].begin][k] ? 1 : -1;
    int kruis = (a.drager.as + 1) % 3 == k ? 1 : -1;
    return kruis * a.zin * richting == -b.zin;
}

bool holte(const BRep& grens, const Schil& schil) {
    Id links = geen;
    const int as = grens.rond.empty() ? 0 : 1;
    for (Id i : schil.vlakken) {
        const auto& d = grens.vlakken[i].drager;
        if (d.as == as && (links == geen || d.peil < grens.vlakken[links].drager.peil))
            links = i;
    }
    if (links == geen) throw std::logic_error("schil zonder zijwand");
    return grens.vlakken[links].zin > 0;
}

// Gerichte oppervlakte uit de lijnintegraal van u dv.
Geheel oppervlak(const BRep& grens, Id lus) {
    const auto& l = grens.lussen[lus];
    const int as = grens.vlakken[l.vlak].drager.as;
    const int u = (as + 1) % 3, v = (as + 2) % 3;
    Geheel som;
    Id i = l.begin;
    do {
        const auto& h = grens.halfribben[i];
        const auto& a = grens.punten[h.begin];
        i = h.volgende;
        const auto& b = grens.punten[grens.halfribben[i].begin];
        if (b[v] != a[v]) som += Geheel(a[u]) * (Geheel(b[v]) - a[v]);
    } while (i != l.begin);
    return som;
}

bool buitenlus(const BRep& grens, Id lus) {
    if (!grens.rond.empty()) {
        const auto& v = grens.vlakken[grens.lussen[lus].vlak];
        return v.drager.as != 3 && luszin(grens, lus) == v.zin;
    }
    return oppervlak(grens, lus).teken() == grens.vlakken[grens.lussen[lus].vlak].zin;
}

} // namespace detail

// De flux van (x,0,0) door de grens geeft de inhoud.
Breuk inhoud(const BRep& grens) {
    if (grens.vrij) return vrij::inhoud(grens);
    if (!grens.exact.empty()) return malinhoud(grens);
    if (!grens.rond.empty()) return integraal(grens);
    Geheel som;
    for (const auto& vlak : grens.vlakken) {
        if (vlak.drager.as != 0) continue;
        Geheel gericht;
        for (Id l : vlak.lussen) gericht += detail::oppervlak(grens, l);
        som += gericht * vlak.drager.peil;
    }
    return {som, 1000000000};
}

} // namespace wkern
