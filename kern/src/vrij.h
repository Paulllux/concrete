#pragma once
// Vrije route: geometrie bij een B-rep (dragers, knopen, inhoud, net) en de bouw ervan.
#include "kern.h"
#include "algebra.h"
#include <map>

namespace wkern::vrij {
struct Polytoop;
struct Snijgrens;
struct Ringsnede;
struct Eindkap {
    Punt as;
    Maat hoogte;
    // Knopen in de kaart die over hoogte langs de genormaliseerde as verschoven is.
    std::map<Id,algebra::Punt> lokaal;
    algebra::Breuk extra; // aanvullende rationale verschuiving langs de as
    algebra::Breuk asparameter; // langs de ongenormaliseerde as
    std::shared_ptr<const algebra::Punt> centrum; // lokale oorsprong bij een algebraïsche translatie
};
struct Geometrie {
    std::vector<algebra::Punt> knopen;
    std::vector<algebra::Drager> dragers;
    std::vector<algebra::Miller> krommen;
    std::map<Id,algebra::Punt> radialen;
    algebra::inhoud::Berekening bereken;
    std::function<Net(const BRep&)> net;
    Punt oorsprong{}, as{0,0,1};
    Geheel maat = 1;
    Maat eenheid = 1;
    std::shared_ptr<const Plaatsing> draai;
    std::shared_ptr<const Asplaats> plaats;
    // Na deling van lokale coördinaten door maat, vóór plaatsing in de wereld.
    algebra::Breuk verschuiving; // langs de genormaliseerde lokale z-as
    std::map<Id,Eindkap> kappen;
    // Vanaf de gegeven indices geldt een nieuwe lokale basis.
    struct Deelkaart {
        Id drager,knoop;
        Punt oorsprong,as;
        Geheel maat;
        algebra::Breuk verschuiving;
    };
    std::vector<Deelkaart> kaarten;
    std::shared_ptr<const Polytoop> polytoop;
    std::shared_ptr<const Snijgrens> snijgrens;
    // Unie van twee halve ringtorussen. De twee niet-nulle tekens
    // geven de gekozen z-helft en de x- of y-helft aan.
    Punt torushelften{};
    bool meridiaan=false;
    Punt bocht{}; // middenstraal, buisstraal en lengte van beide rechte benen
    std::shared_ptr<const Ringsnede> ringsnede;
};
BRep bouw(const std::vector<Bewerking>& ops);
std::string toets(const BRep& b);
Breuk inhoud(const BRep& b);
Net trianguleer(const BRep& b);
}
