#pragma once
// Maten van een tabel-B-rep: oppervlakte, inhoud en momenten.
#include "boot15.h"
#include "boot15geom.h"

namespace wkern::boot15 {
// Oppervlakte, inhoud, eerste momenten, kwadraten en gemengde producten.
using Term=std::array<double,11>;
struct Som {
    Term m{},fout{};
    void tel(const Som& t,double factor=1);
    void voltooi(P oorsprong,Boot& boot) const;
};
struct Integraal {
    const Drager& s;
    P o;
    double basis;
    Som langs(const Kromme* k,double t0,UV a,double t1,UV b,int diepte=0) const;
};
}
