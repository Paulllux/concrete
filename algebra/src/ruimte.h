#pragma once
// Ruimte: eindige algebra met vermenigvuldigingsmatrices; zet_om geeft een primitief element (Vorm).
#include "veelterm.h"
#include <array>

namespace algebra::detail {
using Rij = std::vector<Geheel>;
using Matrix = std::vector<Rij>; // per kolom
struct Ruimte {
    std::array<Matrix,3> m; // vermenigvuldiging met x,y,z in een eindige algebra
    Geheel d; // gemeenschappelijke noemer
};
struct Vorm {
    Poly f;
    std::array<Poly,3> p;
    Geheel d;
    Geheel k; // parameter x+k*y+k²*z
};
Rij pas_toe(const Matrix& m, const Rij& v);
Geheel kgv(const Geheel& a, const Geheel& b);
// Alleen bij een scheidende projectie slaagt de omzetting.
// Optioneel eerst projecteren op de quotientruimte modulo het nilradicaal.
bool zet_om(const Ruimte& r, Geheel k, Vorm& uit, const Matrix& spoor = {});
} // namespace algebra::detail
