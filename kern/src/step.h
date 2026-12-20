#pragma once
// STEP-uitvoer (AP214).
#include "kern.h"

namespace wkern {
// AP214 in mm. Een niet eenduidig te begrenzen vlak weigert het hele bestand.
namespace lichaam {struct Schil;}
double schrijf_step(const lichaam::Schil&,const std::string& pad);
void schrijf_step(const BRep& grens,const std::string& pad);
namespace nurbs { struct Lichaam; }
void schrijf_step(const nurbs::Lichaam& grens,const std::string& pad);
void schrijf_step_open(const nurbs::Lichaam& grens,const std::string& pad); // open vlakkenlichaam
// Dezelfde uitvoer als tekst (zonder bestand).
std::string step_tekst(const BRep& grens);
std::string step_tekst(const nurbs::Lichaam& grens);
}
