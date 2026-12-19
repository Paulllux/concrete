#pragma once
// STL-net van een B-rep en het schrijven als binaire STL.
#include "kern.h"

namespace wkern {

// Extra hoekmonsters op kleine gebogen vlakken, met de bestaande netbouw.
Net trianguleer_stl(const BRep& grens);

// Binaire STL in mm. Vergelijk desgewenst ook de inhoud van de afgeronde
// driehoeken met de eigen B-rep-inhoud in mm³.
void schrijf_stl(const Net& net, const std::string& pad, std::optional<double> volume = {});

} // namespace wkern
