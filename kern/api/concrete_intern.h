#pragma once
// Binnenkant van de API: de toestand van een lichaam en de brug naar de routes van de kern.
#include "concrete.h"
#include "../src/kern.h"
#include "../src/nurbs.h"
#include <optional>

namespace wkern::bew { struct Model; }

namespace concrete {

// Eén bewerking van het recept voor de exacte kern (zelfde taal als de recepten van brep-bench).
struct ExactOp {
    std::string soort; // basis, min, plus, snij, afschuin, afrond, schil, offset
    std::string vorm;  // JSON van de vorm bij basis/min/plus/snij
    std::vector<std::array<P,2>> randen; // afschuin/afrond: omhullende per ribbe
    std::vector<P> vlakpunten;           // schil: een punt binnen elk open vlak
    double maat=0;                       // afstand, straal, dikte
    std::string json() const;
};

struct Toestand {
    // Recept voor de exacte kern; leeg bij een vrije vorm (alleen de schil hieronder).
    std::vector<ExactOp> ops;
    // Uitkomst van de exacte kern (een van beide) ...
    std::shared_ptr<const wkern::BRep> brep;
    std::shared_ptr<const wkern::bew::Model> model;
    // ... en de algemene B-rep met NURBS-vlakken: bij een vrije vorm meteen, anders bij de eerste vraag
    // (net, ribben, vlakken, bewerking buiten de exacte kern).
    mutable std::shared_ptr<const wkern::nurbs::Lichaam> schil;
    mutable std::shared_ptr<const Massa> massa;
    mutable std::shared_ptr<const Weergave> weergave; // laatst gevraagde, met haar koorde
    mutable double koorde=0;
};

const wkern::nurbs::Lichaam& schil_van(const Toestand&);

// Net voor de viewport (concrete_net.cpp).
Weergave vernet(const wkern::nurbs::Lichaam&,double koorde);
// Punten langs een ribbe binnen koorde (beide uiteinden inbegrepen).
std::vector<wkern::nurbs::P> bemonster(const wkern::nurbs::Kromme&,double koorde);

} // namespace concrete
