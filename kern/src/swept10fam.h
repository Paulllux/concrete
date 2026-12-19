#pragma once
// Recept en gereedschapsvormen voor de lichaamsvegen.
#include "swept10.h"
#include "swept10in.h"
#include <optional>
#include <vector>

namespace wkern::swept10 {

struct Beweging {
    enum Soort { schuif, draai, schroef } soort = schuif;
    V3 d{};            // schuif
    V3 p{}, as{};      // draai/schroef: een punt van de as en de eenheidsrichting
    double van = 0, tot = 0;   // radialen, rechtshandig om as
    double groei = 0, uitloop = 0; // kwadratische stijgterm en radiale terugtrekking
    double spoed = 0;  // schroef: stijging langs as per volle draai
};

Beweging lees_beweging(const Json&);

struct Recept {
    const Json* gereedschap = nullptr;
    const Json* werkstuk = nullptr;   // leeg: het geveegde lichaam zelf
    Beweging beweging;
};

// ---------------------------------------------------------------- vormen
// Doos: o + s0 e0 + s1 e1 + s2 e2 met s_k in [lo_k, hi_k], e orthonormaal en rechtshandig.
struct Doos {
    V3 o{}; V3 e[3]{{1,0,0},{0,1,0},{0,0,1}};
    double lo[3]{}, hi[3]{};
    double maat(int k) const { return hi[k] - lo[k]; }
    V3 punt(double a, double b, double c) const { return o + a*e[0] + b*e[1] + c*e[2]; }
    std::vector<V3> hoeken() const;
};
bool is_soort(const Json& j, const char* soort);
Doos lees_doos(const Json& j);

struct Torus { V3 c{}, as{}; double R = 0, r = 0; };
Torus lees_torus(const Json& j);

// Gereedschap als som van eenvoudige lichamen (unie van delen).
struct Deel {
    enum Soort { omw, torus, ellipsoide, doos } soort = omw;
    // omw: omwentelingslichaam om de as door p langs a van een veelhoek (α, ρ), ρ >= 0
    V3 p{}, a{0,0,1};
    std::vector<V2> profiel;
    Torus t;
    V3 c{}, halfas{};          // ellipsoide: middelpunt en halve assen langs x, y, z
    Doos d;
    double steun(const V3& w) const;   // max x·w over het deel (w een eenheidsvector)
};
struct Gereedschap {
    std::vector<Deel> delen;
    double steun(const V3& w) const;
};
Gereedschap lees_gereedschap(const Json& j);

// Dekvlak: groepeer lussen (gebied links) in buitenranden met gaten en trianguleer.
void dekvlak(Gaas& g, const std::vector<std::vector<V2>>& lussen, const std::vector<std::vector<Id>>& knopen, bool omkeren);

} // namespace wkern::swept10
