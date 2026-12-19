#pragma once
// Veeg van een profiel langs een pad: recept, lichaam en modellen.
#include "model9.h"

namespace wkern::veeg {

// Maten in mm. Een lus is een veelhoek of één middelpunt met positieve straal.
struct Lus10 {
    std::vector<bew::P> punten;
    bew::R straal;
};

struct Recept {
    std::vector<Lus10> profiel, eindprofiel;
    std::string soort, hoek, einde = "vlak", stand = "loodrecht";
    // Knopen in padvolgorde, of een punt op de as en de asrichting.
    std::vector<bew::P> pad;
    bew::R graden, spoed, windingen;
    std::optional<bew::Op> toevoeging;
};

struct Lichaam {
    bew::Model model;
    Net net; // eigen bemonstering indien de standaardhuid niet volstaat
};
Lichaam bouw(const Recept& o, bool met_step);
// Fijn net en STEP na een geslaagde deelomwenteling.
bew::Model boogmodel(const Recept& o);

void veelhoekpad(const Recept& o, bew::Model& m);
void veranderlijk(const Recept& o, bew::Model& m);
void schroeflijn(const Recept& o, bew::Model& m, Net& net, bool met_step);

} // namespace wkern::veeg
