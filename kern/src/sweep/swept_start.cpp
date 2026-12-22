// Read the tool or workpiece in its starting position.
#include "core/instr.h"
#include "sweep/swept_family.h"
#include <algorithm>

namespace wkern::swept10 {

bool is_kind(const Json& j, const char* kind) {
    return j.kind == Json::list && j.size() >= 1 && j[0].kind == Json::text && j[0].s == kind;
}

std::vector<V3> Box::angles() const {
    std::vector<V3> h;
    for (int i = 0; i < 8; ++i)
        h.push_back(point(i & 1 ? hi[0] : lo[0], i & 2 ? hi[1] : lo[1], i & 4 ? hi[2] : lo[2]));
    return h;
}

Box read_box(const Json& j) {
    Box d;
    if (j.size() == 3) {
        const V3 a = j[1].v3(), b = j[2].v3();
        for (int k = 0; k < 3; ++k) { d.lo[k] = std::min(a[k], b[k]); d.hi[k] = std::max(a[k], b[k]); }
    } else if (j.size() == 4) {
        d.o = j[1].v3();
        for (int k = 0; k < 3; ++k) {
            d.e[k] = unit(j[2][k].v3());
            d.lo[k] = j[3][k][0].num(); d.hi[k] = j[3][k][1].num();
        }
        for (int k = 0; k < 3; ++k)
            for (int l = k+1; l < 3; ++l)
                if (instr::abs(dot(d.e[k], d.e[l])) > 1e-12) refuse("box: axes not perpendicular");
        if (dot(cross(d.e[0], d.e[1]), d.e[2]) < 0) refuse("box: axes not right-handed");
    } else refuse("box: unknown shape");
    for (int k = 0; k < 3; ++k) if (!(d.hi[k] > d.lo[k])) refuse("box: size of length zero");
    return d;
}

Torus read_torus(const Json& j) {
    // ["torus", center, axis, R, r]
    if (j.size() != 5) refuse("torus: unknown shape");
    Torus t{j[1].v3(), unit(j[2].v3()), j[3].num(), j[4].num()};
    if (!(t.r > 0 && t.R > t.r)) refuse("torus: only ring tori (R > r > 0)");
    return t;
}

} // namespace wkern::swept10
