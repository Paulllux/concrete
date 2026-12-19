#pragma once
// Huid: grensstukken met gedeelde punten, en het verbinden ervan tot een B-rep.

#include "kern.h"

namespace wkern::detail {

// Stukken delen punten en dezelfde opdeling van hun randen.
struct Stuk {
    Drager drager;
    int zin;

    bool sluit_aan(const Stuk& buur) const {
        return zin == buur.zin && drager.as == buur.drager.as && drager.peil == buur.drager.peil
            && (drager.as != 3 || drager.cirkel == buur.drager.cirkel);
    }
};
struct Stap { Id begin, volgende, stuk; };

struct Huid {
    std::vector<Punt> punten;
    std::vector<Stuk> stukken;
    std::vector<Stap> stappen;

    Kromme kromme(Id h) const;
    bool zelfde_sector(Id i, Id j) const;

    void voeg_toe(Drager drager, int zin, const std::vector<Id>& omtrek) {
        const Id stuk = Id(stukken.size()), start = Id(stappen.size());
        stukken.push_back({drager, zin});
        for (Id p : omtrek)
            stappen.push_back({p, Id(stappen.size()) + 1, stuk});
        stappen.back().volgende = start;
    }
};

BRep verbind(const Huid& huid);
bool buitenlus(const BRep& grens, Id lus);
bool holte(const BRep& grens, const Schil& schil);

} // namespace wkern::detail
