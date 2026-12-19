#pragma once
// Punt: exact algebraïsch punt via een parameter en een kwadratische uitbreiding; teken van een drager erin.
#include "drager.h"
#include "veelterm.h"
#include <memory>

namespace algebra {

struct Uitbreiding {
    Reeel y;
    Poly t,w,d; // oude parameter en positieve wortel zijn t(y)/d(y) en w(y)/d(y)
};
Uitbreiding breid_uit(const Reeel& t, const Poly& rad);

struct Definitie {
    std::vector<Drager> dragers;
    Vector richting{}; // bij keerpunt het lineaire projectiefunctionaal
};
struct PuntGegevens;
// Kopieën delen de eenmaal berekende grenzen en coördinaten.
class Punt {
    std::shared_ptr<PuntGegevens> g_;
public:
    Punt(Reeel t, std::array<Poly,3> xyz, Poly noemer = 1,
         std::shared_ptr<const Definitie> bron = {});
    explicit Punt(Vector p);
    const Reeel& parameter() const;
    const Definitie* definitie() const;
    std::array<double,2> grenzen(int i) const;
    std::array<std::array<Breuk,2>,3> omsluit(int bits) const;
    friend int teken(const Drager&,const Punt&);
    friend bool op_drager(const Drager&,const Punt&);
    friend int teken_exact(const Drager&,const Punt&);
    friend bool gelijk(const Punt&,const Punt&);
    friend Reeel coordinaat(const Punt&,int);
    friend int langs(const Punt&,const Punt&,int);
};
Reeel coordinaat(const Punt& p, int i);
int teken(const Drager& d, const Punt& p);
bool op_drager(const Drager& d, const Punt& p);
int teken_exact(const Drager& d, const Punt& p);
bool gelijk(const Punt& a, const Punt& b);
int volgorde(const Reeel& a, const Reeel& b);
int langs(const Punt& a, const Punt& b, int i); // op een in i stijgende tak
inline bool binnen(const Drager& d, const Punt& p) { return teken(d,p) <= 0; }

enum class Stap { dubbel, dubbeldubbel, exact };
Stap laatste_stap() noexcept;

} // namespace algebra
