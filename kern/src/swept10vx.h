#pragma once
// Exacte vlakgebieden voor de doorsnede van een werkstuk met een veeg.
#include "instructie.h"
#include "swept10fam.h"
#include "vlakexact.h"
#include <algorithm>

namespace wkern::swept10 {

namespace vx = wkern::vlakexact;

inline vx::Q naar_q(double x) {
    if (!std::isfinite(x)) weiger("getal niet eindig");
    if (x == 0) return vx::Q(0);
    int e;
    const double f = std::frexp(x, &e);
    const auto m = (long long)std::ldexp(f, 53);
    e -= 53;
    if (e >= 0) return vx::Q(algebra::Geheel(m).schuif(std::size_t(e)));
    return vx::Q(algebra::Geheel(m), algebra::Geheel(1).schuif(std::size_t(-e)));
}

struct Vlakbouw {
    double U0;   // verschuiving zodat r = u + U0 > 0
    vx::Ex ex(double x) const { return vx::Ex(naar_q(x)); }
    vx::Pt pt(const V2& q) const { return {ex(q[0] + U0), ex(q[1])}; }
    vx::Gebied schijf(const V2& c, double R) const { return vx::cirkelgebied(pt(c), ex(R)); }
    vx::Gebied ring(const V2& c, double R0, double R1) const { return vx::csg({schijf(c, R1), schijf(c, R0)}, {0, 2}); }
    vx::Gebied veelhoek(const std::vector<V2>& v) const {
        std::vector<vx::Pt> p;
        for (auto& q : v) p.push_back(pt(q));
        return vx::veelhoek(p);
    }
};

vx::Gebied schaduw(const Vlakbouw&,const Deel&,const V3& dh,const V3& U,const V3& V);

} // namespace wkern::swept10
