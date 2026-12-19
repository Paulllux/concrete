#pragma once
// Miller: geparametriseerde snijkromme van twee natuurlijke kwadrieken, met kritieke punten en bogen.

#include "punt.h"
#include <memory>
#include <optional>

namespace algebra {

// Geometrische herkenning vóór het oplossen. Een categorie zoals
// 'parallelle_cilinders' kan nul, één of twee reële lijnen opleveren.
enum class MillerType {
    leeg, samen, rechte, cirkelvlak, vlakke_snede, parallelle_cilinders,
    twee_ellipsen, omwenteling, gemeenschappelijke_top, algemeen
};

struct MillerData;
struct MillerPunt {
    std::shared_ptr<const MillerData> bron;
    int kaart;
    Reeel t;
    int tak;     // -1 / +1, 0 bij dubbele wortel, 2 op een hele beschrijvende
    Reeel s;     // enkel in gebruik voor tak 2
    Punt punt;
};

struct Kritiek {
    int kaart;
    Reeel t;
    bool dubbel;   // twee wortels vallen samen
    bool graadval; // de leidende coëfficiënt verdwijnt
    bool lijn;     // alle s zijn oplossingen
};

struct MillerBoog {
    int kaart, tak;
    std::optional<Reeel> van, tot; // open interval, ontbrekend = onbegrensd
};

class Miller {
    std::shared_ptr<const MillerData> data_;
public:
    Miller(Drager a, Drager b); // natuurlijke kwadrieken en vlakken
    MillerType type() const;
    const Drager& eerste() const;
    const Drager& tweede() const;
    int kaarten() const; // 0 leeg of samen, 1 met t reëel, 4 met -1 <= t <= 1
    std::optional<Punt> top() const; // gedeelde kegeltop, ook indien geïsoleerd
    std::vector<Kritiek> kritiek() const;
    std::vector<MillerBoog> bogen() const;
    std::vector<int> takken(int kaart, const Reeel& t) const;
    MillerPunt punt(int kaart, Reeel t, int tak, Reeel s = 0) const;
};

// In stijgende parameterrichting op dezelfde tak van dezelfde Miller.
int vergelijk(const MillerPunt& a, const MillerPunt& b);

} // namespace algebra
