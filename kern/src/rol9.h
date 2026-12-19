#pragma once
// Rolbolovergang van een paal naar een gekromde basis.
#include "model9.h"

namespace wkern::bew {
// De bovenzijde van de basis is het positieve deel van de bol
// of de x-cilinder met centrum c en straal R. Alle maten in mm.
struct Rol {
    bool bol;
    P c; R straal;
    R links,rechts; // x-cilinder van x=links tot x=rechts
    R voet,buiten;  // bol op z-cilinder, bodem z=voet, straal buiten
    R a,b,y,s,top;  // paalgrondvlak = lijn (a,y) tot (b,y) + schijf s
    R r;            // straal rolbol
};
// Herkenning en maten voor de basis en de paal, zonder rolstrook.
bool rolbasis9(const Ops&,Model&,Rol&);
// Tel de oppervlakte en de verticale flux van de rolstrook erbij.
void rolmaat9(const Rol&,Model&);
bool rol9(const Ops&,Model&);
}
