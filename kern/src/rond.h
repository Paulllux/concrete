#pragma once
// Ronde routes: B-rep met cirkelranden, mal, namen, net en integraal.

#include "huid.h"
#include <utility>

namespace wkern {

bool operator<(const Knooppunt& a, const Knooppunt& b);
bool operator==(const Knooppunt& a, const Knooppunt& b);
BRep bouw_rond(const std::vector<Bewerking>& ops);
Breuk integraal(const BRep& grens);
Net rondnet(const BRep& grens);
Net rondnet(const BRep& grens, Maat eenheid);
bool ronddicht(const Net& net);
BRep bouw_mal(const std::vector<Bewerking>& ops, Namen* namen);
void benoem(const std::vector<Bewerking>& ops, const BRep& grens, Namen& namen);
Breuk malinhoud(const BRep& grens);
Net malnet(const BRep& grens);
Net malnet(const BRep& grens, Maat eenheid);
std::string maltoets(const BRep& grens);

namespace detail {
bool malholte(const BRep& grens, Id schil);
std::pair<Breuk,Breuk> malgrenzen(const BRep& grens, std::size_t p);

std::pair<Breuk,Breuk> inhoudsgrenzen(const BRep& grens, std::size_t p);
int vergelijk(const Wortel& a, Maat b);
int afstand(const Cirkel& a, const Cirkel& b, int zin);
bool op_cirkel(const Knooppunt& p, const Cirkel& c);
bool juiste_ribbe(const BRep& b, const Ribbe& r);
bool juiste_drager(const BRep& b, const Vlak& v, Id h);
int luszin(const BRep& b, Id l);

// As 0 of 2 met teken voor rechten, anders de lokale boog.
struct Richting { int as; int zin; Cirkel cirkel; };
bool eerder(const Knooppunt& p, const Richting& a, const Richting& b);

struct Spoor {
    Id rand; // Profielrand of geen bij y-ribben.
    Id rang; // Hoekvolgorde om de knoop bij y-ribben.
    Kromme kromme;
};

struct RondeHuid {
    std::vector<Knooppunt> punten;
    std::vector<Stuk> stukken;
    std::vector<Stap> stappen;
    std::vector<Spoor> sporen;

    Kromme kromme(Id h) const { return sporen[h].kromme; }
    bool behoud(Id h) const;
    bool zelfde_sector(Id i, Id j) const;
};

BRep verbind(const RondeHuid& huid);

} // namespace detail
} // namespace wkern
