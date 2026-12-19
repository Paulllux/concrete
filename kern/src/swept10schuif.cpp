// Lees het gereedschap of werkstuk in zijn beginstand.
#include "instructie.h"
#include "swept10fam.h"
#include <algorithm>

namespace wkern::swept10 {

bool is_soort(const Json& j, const char* soort) {
    return j.soort == Json::lijst && j.size() >= 1 && j[0].soort == Json::tekst && j[0].s == soort;
}

std::vector<V3> Doos::hoeken() const {
    std::vector<V3> h;
    for (int i = 0; i < 8; ++i)
        h.push_back(punt(i & 1 ? hi[0] : lo[0], i & 2 ? hi[1] : lo[1], i & 4 ? hi[2] : lo[2]));
    return h;
}

Doos lees_doos(const Json& j) {
    Doos d;
    if (j.size() == 3) {
        const V3 a = j[1].v3(), b = j[2].v3();
        for (int k = 0; k < 3; ++k) { d.lo[k] = std::min(a[k], b[k]); d.hi[k] = std::max(a[k], b[k]); }
    } else if (j.size() == 4) {
        d.o = j[1].v3();
        for (int k = 0; k < 3; ++k) {
            d.e[k] = eenheid(j[2][k].v3());
            d.lo[k] = j[3][k][0].num(); d.hi[k] = j[3][k][1].num();
        }
        for (int k = 0; k < 3; ++k)
            for (int l = k+1; l < 3; ++l)
                if (instr::abs(dot(d.e[k], d.e[l])) > 1e-12) weiger("doos: assen niet loodrecht");
        if (dot(kruis(d.e[0], d.e[1]), d.e[2]) < 0) weiger("doos: assen niet rechtshandig");
    } else weiger("doos: onbekende vorm");
    for (int k = 0; k < 3; ++k) if (!(d.hi[k] > d.lo[k])) weiger("doos: lege maat");
    return d;
}

Torus lees_torus(const Json& j) {
    // ["torus", middelpunt, as, R, r]
    if (j.size() != 5) weiger("torus: onbekende vorm");
    Torus t{j[1].v3(), eenheid(j[2].v3()), j[3].num(), j[4].num()};
    if (!(t.r > 0 && t.R > t.r)) weiger("torus: alleen ringtorussen (R > r > 0)");
    return t;
}

} // namespace wkern::swept10
