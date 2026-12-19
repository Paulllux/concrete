// Gereedschapsdelen, steunfuncties en projecties op een vlak.
#include "instructie.h"
#include "swept10fam.h"
#include "swept10vx.h"
#include <algorithm>

namespace wkern::swept10 {


// ---------------------------------------------------------------- gereedschap
namespace {
Deel omw_deel(const V3& p0, const V3& p1, std::vector<V2> profiel) {
    Deel d;
    d.soort = Deel::omw;
    d.p = p0;
    d.a = eenheid(p1 - p0);
    d.profiel = std::move(profiel);
    return d;
}
void lees_delen(const Json& j, std::vector<Deel>& uit) {
    if (is_soort(j, "unie")) {
        for (std::size_t i = 1; i < j.size(); ++i) lees_delen(j[i], uit);
        return;
    }
    if (is_soort(j, "omw")) {
        Deel d;
        d.p = j[1].v3(); d.a = eenheid(j[2].v3());
        for (auto& q : j[3].a) {
            d.profiel.push_back({q[0].num(), q[1].num()});
            if (d.profiel.back()[1] < 0) weiger("omw: straal negatief");
        }
        if (d.profiel.size() < 3) weiger("omw: profiel te kort");
        uit.push_back(d);
        return;
    }
    if (is_soort(j, "cilinder")) {
        const V3 p0 = j[1].v3(), p1 = j[2].v3();
        const double L = norm(p1 - p0), r = j[3].num();
        uit.push_back(omw_deel(p0, p1, {{0, 0}, {0, r}, {L, r}, {L, 0}}));
        return;
    }
    if (is_soort(j, "kegel")) {
        const V3 p0 = j[1].v3(), p1 = j[2].v3();
        const double L = norm(p1 - p0), r0 = j[3].num(), r1 = j[4].num();
        std::vector<V2> pr{{0, 0}};
        if (r0 > 0) pr.push_back({0, r0});
        if (r1 > 0) pr.push_back({L, r1});
        pr.push_back({L, 0});
        uit.push_back(omw_deel(p0, p1, pr));
        return;
    }
    if (is_soort(j, "buis")) {
        const V3 p0 = j[1].v3(), p1 = j[2].v3();
        const double L = norm(p1 - p0), r0 = j[3].num(), r1 = j[4].num();
        if (!(r1 > r0 && r0 > 0)) weiger("buis: stralen");
        uit.push_back(omw_deel(p0, p1, {{0, r0}, {0, r1}, {L, r1}, {L, r0}}));
        return;
    }
    if (is_soort(j, "torus")) {
        Deel d; d.soort = Deel::torus; d.t = lees_torus(j); uit.push_back(d);
        return;
    }
    if (is_soort(j, "ellipsoide")) {
        Deel d; d.soort = Deel::ellipsoide; d.c = j[1].v3(); d.halfas = j[2].v3();
        for (double x : d.halfas) if (!(x > 0)) weiger("ellipsoide: halve as niet positief");
        uit.push_back(d);
        return;
    }
    if (is_soort(j, "doos")) {
        Deel d; d.soort = Deel::doos; d.d = lees_doos(j); uit.push_back(d);
        return;
    }
    weiger("onbekende vorm van het gereedschap");
}
}

Gereedschap lees_gereedschap(const Json& j) {
    Gereedschap g;
    lees_delen(j, g.delen);
    return g;
}

double Deel::steun(const V3& w) const {
    switch (soort) {
    case omw: {
        const double s = instr::sqrt(std::max(0.0, 1 - dot(a, w)*dot(a, w)));
        double m = -1e300;
        for (auto& q : profiel) m = std::max(m, dot(p + q[0]*a, w) + q[1]*s);
        return m;
    }
    case torus: {
        const double s = instr::sqrt(std::max(0.0, 1 - dot(t.as, w)*dot(t.as, w)));
        return dot(t.c, w) + t.R*s + t.r;
    }
    case ellipsoide:
        return dot(c, w) + instr::sqrt(halfas[0]*halfas[0]*w[0]*w[0] + halfas[1]*halfas[1]*w[1]*w[1] +
                                     halfas[2]*halfas[2]*w[2]*w[2]);
    case doos: {
        double m = -1e300;
        for (auto& q : d.hoeken()) m = std::max(m, dot(q, w));
        return m;
    }
    }
    return 0;
}

double Gereedschap::steun(const V3& w) const {
    double m = -1e300;
    for (auto& d : delen) m = std::max(m, d.steun(w));
    return m;
}

// ---------------------------------------------------------------- netten
void dekvlak(Gaas& g, const std::vector<std::vector<V2>>& lussen, const std::vector<std::vector<Id>>& knopen, bool omkeren) {
    std::vector<double> opp(lussen.size());
    for (std::size_t i = 0; i < lussen.size(); ++i) opp[i] = opp2(lussen[i]);
    auto binnen = [](const std::vector<V2>& l, const V2& q) {
        bool in = false;
        for (std::size_t i = 0, j = l.size() - 1; i < l.size(); j = i++) {
            if ((l[i][1] > q[1]) != (l[j][1] > q[1]) &&
                q[0] < (l[j][0] - l[i][0])*(q[1] - l[i][1])/(l[j][1] - l[i][1]) + l[i][0]) in = !in;
        }
        return in;
    };
    std::vector<std::vector<std::size_t>> groep(lussen.size());
    for (std::size_t h = 0; h < lussen.size(); ++h) {
        if (opp[h] >= 0) continue;
        std::size_t beste = std::size_t(-1);
        for (std::size_t b = 0; b < lussen.size(); ++b)
            if (opp[b] > 0 && binnen(lussen[b], lussen[h][0]) && (beste == std::size_t(-1) || opp[b] < opp[beste])) beste = b;
        if (beste == std::size_t(-1)) weiger("dekvlak: gat zonder buitenrand");
        groep[beste].push_back(h);
    }
    for (std::size_t b = 0; b < lussen.size(); ++b) {
        if (opp[b] <= 0) continue;
        std::vector<std::vector<std::pair<V2, Id>>> l;
        for (std::size_t k : std::vector<std::size_t>{b}) {
            l.emplace_back();
            for (std::size_t i = 0; i < lussen[k].size(); ++i) l.back().push_back({lussen[k][i], knopen[k][i]});
        }
        for (std::size_t k : groep[b]) {
            l.emplace_back();
            for (std::size_t i = 0; i < lussen[k].size(); ++i) l.back().push_back({lussen[k][i], knopen[k][i]});
        }
        for (auto d : trianguleer(l)) {
            if (omkeren) g.drie(d[0], d[2], d[1]);
            else g.drie(d[0], d[1], d[2]);
        }
    }
}

// ---------------------------------------------------------------- exacte vlakgebieden
// Schaduw van een deel langs dh op het vlak (U, V) als exact gebied (lijnen en cirkelbogen).
vx::Gebied schaduw(const Vlakbouw& b, const Deel& d, const V3& dh, const V3& U, const V3& V) {
    auto vlak = [&](const V3& x) { return V2{dot(x, U), dot(x, V)}; };
    switch (d.soort) {
    case Deel::omw: {
        const double c = dot(d.a, dh);
        if (instr::abs(instr::abs(c) - 1) < 1e-12) {
            double lo = 1e300, hi = 0;
            for (auto& q : d.profiel) { lo = std::min(lo, q[1]); hi = std::max(hi, q[1]); }
            if (lo <= 1e-12*hi) return b.schijf(vlak(d.p), hi);
            return b.ring(vlak(d.p), lo, hi);
        }
        if (instr::abs(c) > 1e-12) weiger("omwentelingsas schuin op de schuif");
        // loodrecht: {(α, h): |h| <= ρmax(α)}, ρmax de bovenomhullende van het profiel
        const V3 e = eenheid(kruis(d.a, dh));
        const auto& pr = d.profiel;
        std::vector<double> as;
        for (auto& q : pr) as.push_back(q[0]);
        std::stable_sort(as.begin(), as.end());
        as.erase(std::unique(as.begin(), as.end()), as.end());
        std::vector<V2> boven;   // (α, ρ)
        auto top = [&](double a0, double a1) -> std::pair<double, double> {
            const double m = (a0 + a1)/2;
            double best = -1, v0 = 0, v1 = 0;
            for (std::size_t i = 0; i < pr.size(); ++i) {
                const V2 A = pr[i], B = pr[(i+1)%pr.size()];
                if (std::min(A[0], B[0]) > a0 || std::max(A[0], B[0]) < a1 || A[0] == B[0]) continue;
                auto op = [&](double x) { return A[1] + (B[1] - A[1])*(x - A[0])/(B[0] - A[0]); };
                if (op(m) > best) { best = op(m); v0 = op(a0); v1 = op(a1); }
            }
            if (best < 0) weiger("profiel met een gat langs de as");
            return {v0, v1};
        };
        for (std::size_t i = 0; i + 1 < as.size(); ++i) {
            auto [v0, v1] = top(as[i], as[i+1]);
            if (boven.empty() || boven.back()[0] != as[i] || boven.back()[1] != v0) boven.push_back({as[i], v0});
            boven.push_back({as[i+1], v1});
        }
        std::vector<V2> v;
        // boven heen, onder terug; een punt op de as (ρ = 0) maar één keer
        for (auto& q : boven) v.push_back(vlak(d.p + q[0]*d.a + q[1]*e));
        for (auto it = boven.rbegin(); it != boven.rend(); ++it)
            if ((*it)[1] > 0) v.push_back(vlak(d.p + (*it)[0]*d.a - (*it)[1]*e));
        return b.veelhoek(v);
    }
    case Deel::torus: {
        const double c = dot(d.t.as, dh);
        if (instr::abs(instr::abs(c) - 1) < 1e-12) return b.ring(vlak(d.t.c), d.t.R - d.t.r, d.t.R + d.t.r);
        if (instr::abs(c) > 1e-12) weiger("torusas schuin op de schuif");
        const V3 e = eenheid(kruis(d.t.as, dh)), n = kruis(dh, e);
        const V3 a = d.t.c + d.t.R*e, z = d.t.c - d.t.R*e;
        auto rh = b.veelhoek({vlak(a + d.t.r*n), vlak(z + d.t.r*n), vlak(z - d.t.r*n), vlak(a - d.t.r*n)});
        return vx::csg({rh, b.schijf(vlak(a), d.t.r), b.schijf(vlak(z), d.t.r)}, {0, 1, 1});
    }
    case Deel::doos: {
        std::vector<V2> p;
        for (auto& q : d.d.hoeken()) p.push_back(vlak(q));
        return b.veelhoek(romp2(p));
    }
    case Deel::ellipsoide:
        weiger("schaduw van een ellipsoide is geen lijn of cirkel");
    }
    weiger("schaduw");
}

} // namespace wkern::swept10
