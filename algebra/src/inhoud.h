#pragma once
// Bewezen intervalgrenzen (Grenzen) en inhouden, reeksen en randflux van kwadrieken in µm en µm³.

#include "drager.h"
#include "veelterm.h"
#include <array>
#include <functional>
#include <utility>

namespace algebra::inhoud {

// Gesloten interval in µm³ (bij K en E dimensieloos). Tel bijdragen vóór afronding op.
struct Grenzen {
    Geheel laag, hoog, noemer = 1;
};
Grenzen operator+(const Grenzen& a, const Grenzen& b);
Grenzen operator-(const Grenzen& a, const Grenzen& b);
Grenzen operator*(const Grenzen& a, const Geheel& k);
Grenzen operator/(const Grenzen& a, const Geheel& k);
inline Grenzen grenzen(const Breuk& q) { return {q.t,q.t,q.n}; }
Grenzen grenzen(const Reeel& x, std::size_t p);

struct Bewijs {
    Grenzen bereik;             // in µm³
    std::size_t bits;
    double waarde;              // in de gekozen eenheid
    Geheel eenheden;            // rechtstreeks afgerond, zonder tussenstap via double
};
using Berekening = std::function<Grenzen(std::size_t)>;
Bewijs rond(const Berekening& bereken, const Geheel& eenheid = 1000000000,
            std::size_t maximum = 3072);

Grenzen kegel(Geheel onder, Geheel boven, Geheel hoogte, std::size_t p);
Grenzen cilinder(Geheel straal, Geheel hoogte, std::size_t p);
Grenzen bolzone(Geheel straal, Geheel z0, Geheel z1, std::size_t p);
Grenzen bol(Geheel straal, std::size_t p);
Grenzen torus(Geheel R, Geheel r, std::size_t p);

struct Elliptisch { Grenzen K, E; };
Elliptisch elliptisch(Geheel a, Geheel R, std::size_t p); // modulus a/R in [0,1)
Grenzen kruising(Geheel R, Geheel a, std::size_t p);     // loodrecht en centraal
Grenzen wandgat(Geheel buiten, Geheel binnen, Geheel a, std::size_t p);
using Drie = std::array<Geheel,3>;
// Oneindige cilinders, niet-parallelle assen. Verschil van twee aspunten.
Grenzen kruising(Geheel R, Geheel a, const Drie& as1, const Drie& as2,
                 const Drie& verschil, std::size_t p);
Grenzen kruising(const Drager& cil1, const Drager& cil2, std::size_t p);
// Twee evenwijdige cilinders, over de opgegeven lengte langs de as.
Grenzen parallel(const Drager& cil1, const Drager& cil2, Geheel lengte, std::size_t p);
// Doorsnede van coaxiale bollen, (dubbele) kegels en cilinders.
// De as loopt van oorsprong + t0*as tot oorsprong + t1*as.
Grenzen coaxiaal(const std::vector<Drager>& dragers, Vector oorsprong, Vector as,
                 const Reeel& t0, const Reeel& t1, std::size_t p);

// Taylorcoëfficiënten van een trimrand. Gebruik t.constante(...) voor een
// constante in dezelfde precisie. Alle bewerkingen ronden het interval naar buiten.
struct Reeks {
    struct Band { Geheel l, h; };
    std::size_t bits;
    std::vector<Band> c;
    Reeks constante(const Geheel& n) const;
    Reeks constante(const Grenzen& g) const;
};
Reeks operator+(const Reeks& a, const Reeks& b);
Reeks operator-(const Reeks& a, const Reeks& b);
Reeks operator*(const Reeks& a, const Reeks& b);
Reeks operator/(const Reeks& a, const Reeks& b);
Reeks operator+(Reeks a, const Geheel& b);
Reeks operator-(Reeks a, const Geheel& b);
Reeks operator*(Reeks a, const Geheel& b);
Reeks operator/(Reeks a, const Geheel& b);
Reeks operator-(Reeks a);
inline Reeks operator+(const Geheel& a, Reeks b) { return std::move(b) + a; }
inline Reeks operator-(const Geheel& a, Reeks b) { return -std::move(b) + a; }
inline Reeks operator*(const Geheel& a, Reeks b) { return std::move(b) * a; }
Reeks operator/(const Geheel& a, const Reeks& b);
Reeks wortel(const Reeks& x);
Reeks atan(const Reeks& x);

// In het lokale rechtshandige assenstelsel is de z-richting 'as' en volgt
// x de projectie van 'basis' op het vlak loodrecht op 'as'.
struct Mantel {
    enum Soort { vlak, recht, rond, kegel } soort;
    Geheel R = 0, r = 0, h = 1; // recht: straal R bij z=0, r bij z=h
                                // kegel: top in centrum, tan²=|r|/h, teken r kiest helft
    Drie centrum{}, as{0,0,1}, basis{1,0,0};
    bool achter = false; // rond: tel π op bij de meridiaanhoek
    Geheel peil = 0;     // vlak: as·(X-centrum) = peil
};
Mantel mantel(const Drager& drager, Vector basis = {}, int helft = 1);

// Vlak: u=x, v=y. Recht: u=tan(θ/2), v=z. Rond: u=tan(θ/2), v=tan(φ/2),
// straal R+r cos φ, z=r sin φ. Gerichte lussen, t van 0 naar 1 per rand.
using Rand = std::function<std::pair<Reeks,Reeks>(const Reeks&)>;
Grenzen flux(const Mantel& m, const std::vector<Rand>& randen, std::size_t p);
// Rechthoek in dezelfde kaart. Voor de volle omloop over θ dient omloop().
Grenzen vak(const Mantel& m, const Grenzen& u0, const Grenzen& u1,
            const Grenzen& v0, const Grenzen& v1, std::size_t p);
Grenzen omloop(const Mantel& m, const Grenzen& v0, const Grenzen& v1, std::size_t p);

} // namespace algebra::inhoud
