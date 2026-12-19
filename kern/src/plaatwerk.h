#pragma once
#include "model9.h"
#include "../tools/parameters.h"

// Plaatwerk als vereniging van vlakke schetsextrusies die elkaar alleen in naden raken.
//
//   ["plaatwerk", {"dikte": t, "stukken": [stuk, ...]}]
//
// Een stuk ligt in het assenstelsel (o, u, v) en wordt over "diepte" (standaard t) langs u x v
// geëxtrudeerd. Het is een schets met gaten of een zetting:
//   {"o": punt, "u": richting, "v": richting, "schets": [knoop, ...], "gaten": [gat, ...]}
//   {"o": punt, "u": richting, "v": richting, "diepte": b, "zet": {"straal": r, "eind": [a, b]}}
// knoop: [x, y] (lijn naar de volgende), [x, y, r] (boog naar de volgende, r > 0 linksom),
//        ["naad", x, y] (rechte naad naar de volgende: daar sluit een ander stuk aan, geen zijvlak).
// gat:   [x, y, r] (rond) of [x, y, r, slag] (sleuf langs v).
// zet:   ringsector met binnenstraal r en buitenstraal r + t, van de u-as tot de richting (a, b),
//        met een naad aan beide einden.
// punt:  [x, y, z] of {"p": [x, y, z], "langs": [[lengte, richting], ...]}.
// Richtingen worden exact op lengte één gebracht. Iedere naad moet een even grote naad van een
// ander stuk tegenover zich hebben; anders weigert de kern.
namespace wkern::plaatwerk {
bew::Model bouw(const parameters::W& opdracht);
}
