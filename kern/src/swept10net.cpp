// Netten van de swept-route: veelhoeken met gaten (oren afknippen, gaten met een brug),
// convexe rompen in 2D en 3D, en de omzetting naar een wkern::Net.
#include "instructie.h"
#include "swept10in.h"
#include <algorithm>
#include <limits>
#include <numeric>
#include <unordered_map>
#include "wis.h"

namespace wkern::swept10 {

void weiger(const std::string& reden) { throw NietOndersteund("geveegd: " + reden); }

void basis_loodrecht(const V3& n0, V3& u, V3& v) {
    const V3 n = eenheid(n0);
    const V3 h = instr::abs(n[0]) < 0.6 ? V3{1,0,0} : instr::abs(n[1]) < 0.6 ? V3{0,1,0} : V3{0,0,1};
    u = eenheid(kruis(h, n));
    v = kruis(n, u);
}

// ---------------------------------------------------------------- Gaas
void Gaas::voeg_toe(const Gaas& g) {
    const Id k = Id(p.size());
    p.insert(p.end(), g.p.begin(), g.p.end());
    for (auto d : g.t) t.push_back({d[0]+k, d[1]+k, d[2]+k});
}

double Gaas::inhoud() const {
    double s = 0;
    for (auto& d : t) s += dot(p[d[0]], kruis(p[d[1]], p[d[2]]));
    return s / 6;
}

void Gaas::keer_om() {
    for (auto& d : t) std::swap(d[1], d[2]);
}

Net Gaas::net() const {
    Net n;
    std::vector<Id> nieuw(p.size(), geen);
    for (auto& d : t)
        for (Id i : d)
            if (nieuw[i] == geen) {
                nieuw[i] = Id(n.monsters.size());
                n.monsters.push_back({p[i][0]*1000, p[i][1]*1000, p[i][2]*1000});
            }
    n.driehoeken.reserve(t.size());
    for (auto& d : t) n.driehoeken.push_back({nieuw[d[0]], nieuw[d[1]], nieuw[d[2]]});
    return n;
}

// ---------------------------------------------------------------- 2D
double opp2(const std::vector<V2>& l) {
    double s = 0;
    for (std::size_t i = 0, n = l.size(); i < n; ++i) {
        const auto& a = l[i]; const auto& b = l[(i+1)%n];
        s += a[0]*b[1] - a[1]*b[0];
    }
    return s / 2;
}

double omtrek2(const std::vector<V2>& l) {
    double s = 0;
    for (std::size_t i = 0, n = l.size(); i < n; ++i)
        s += wis::hypot(l[(i+1)%n][0]-l[i][0], l[(i+1)%n][1]-l[i][1]);
    return s;
}

namespace {
double kruis2(const V2& o, const V2& a, const V2& b) {
    return (a[0]-o[0])*(b[1]-o[1]) - (a[1]-o[1])*(b[0]-o[0]);
}
}

std::vector<V2> romp2(std::vector<V2> p) {
    std::stable_sort(p.begin(), p.end());
    p.erase(std::unique(p.begin(), p.end()), p.end());
    if (p.size() < 3) return p;
    std::vector<V2> h(2*p.size());
    std::size_t k = 0;
    for (std::size_t i = 0; i < p.size(); ++i) {
        while (k >= 2 && kruis2(h[k-2], h[k-1], p[i]) <= 0) --k;
        h[k++] = p[i];
    }
    for (std::size_t i = p.size()-1, t = k+1; i-- > 0;) {
        while (k >= t && kruis2(h[k-2], h[k-1], p[i]) <= 0) --k;
        h[k++] = p[i];
    }
    h.resize(k-1);
    return h;
}

// ---------------------------------------------------------------- oren afknippen
std::vector<std::array<Id, 3>> trianguleer(std::vector<std::vector<std::pair<V2, Id>>> lussen) {
    struct K { V2 p; Id id; };
    auto opp = [](const std::vector<std::pair<V2, Id>>& l) {
        double s = 0;
        for (std::size_t i = 0, n = l.size(); i < n; ++i) {
            const auto& a = l[i].first; const auto& b = l[(i+1)%n].first;
            s += a[0]*b[1] - a[1]*b[0];
        }
        return s / 2;
    };
    lussen.erase(std::remove_if(lussen.begin(), lussen.end(), [](auto& l) { return l.size() < 3; }), lussen.end());
    if (lussen.empty()) return {};
    std::size_t buiten = 0;
    for (std::size_t i = 1; i < lussen.size(); ++i)
        if (instr::abs(opp(lussen[i])) > instr::abs(opp(lussen[buiten]))) buiten = i;
    std::vector<K> poly;
    {
        auto l = lussen[buiten];
        if (opp(l) < 0) std::reverse(l.begin(), l.end());
        for (auto& [q, id] : l) poly.push_back({q, id});
    }
    std::vector<std::vector<K>> gaten;
    for (std::size_t i = 0; i < lussen.size(); ++i) {
        if (i == buiten) continue;
        auto l = lussen[i];
        if (opp(l) > 0) std::reverse(l.begin(), l.end());
        std::vector<K> g;
        for (auto& [q, id] : l) g.push_back({q, id});
        gaten.push_back(std::move(g));
    }
    auto maxx = [](const std::vector<K>& g) {
        std::size_t m = 0;
        for (std::size_t i = 1; i < g.size(); ++i)
            if (g[i].p[0] > g[m].p[0] || (g[i].p[0] == g[m].p[0] && g[i].p[1] < g[m].p[1])) m = i;
        return m;
    };
    std::stable_sort(gaten.begin(), gaten.end(), [&](const auto& a, const auto& b) {
        return a[maxx(a)].p[0] > b[maxx(b)].p[0];
    });
    for (const auto& g : gaten) {
        const std::size_t m = maxx(g);
        const V2 M = g[m].p;
        // straal naar +x: dichtste snijpunt met een rand van de veelhoek
        double beste = std::numeric_limits<double>::infinity();
        std::size_t rand = geen, hoekpunt = geen;
        const std::size_t n = poly.size();
        for (std::size_t i = 0; i < n; ++i) {
            const V2 a = poly[i].p, b = poly[(i+1)%n].p;
            if (a[1] == M[1]) {
                if (a[0] >= M[0] && a[0] - M[0] < beste) { beste = a[0] - M[0]; hoekpunt = i; rand = geen; }
                continue;
            }
            if (b[1] == M[1]) continue;   // eindpunt op de straal: komt als hoekpunt aan bod
            if ((a[1] < M[1]) == (b[1] < M[1])) continue;
            const double x = a[0] + (M[1]-a[1])*(b[0]-a[0])/(b[1]-a[1]);
            if (x >= M[0] && x - M[0] < beste) { beste = x - M[0]; rand = i; hoekpunt = geen; }
        }
        std::size_t P;
        if (hoekpunt != geen) P = hoekpunt;
        else {
            if (rand == geen) weiger("triangulatie: gat zonder brug");
            const V2 I{M[0]+beste, M[1]};
            const std::size_t a = rand, b = (rand+1)%n;
            P = poly[a].p[0] > poly[b].p[0] ? a : b;
            // bolle-hoek-test: een holle hoek binnen de driehoek M, I, P krijgt de voorkeur
            const V2 Pp = poly[P].p;
            double hoek = std::numeric_limits<double>::infinity(), afst = hoek;
            for (std::size_t i = 0; i < n; ++i) {
                if (i == P) continue;
                const V2 q = poly[i].p;
                const V2 v = poly[(i+n-1)%n].p, w = poly[(i+1)%n].p;
                if (kruis2(v, q, w) > 0) continue;     // bol
                const double s1 = kruis2(M, I, q), s2 = kruis2(I, Pp, q), s3 = kruis2(Pp, M, q);
                const bool binnen = (s1 >= 0 && s2 >= 0 && s3 >= 0) || (s1 <= 0 && s2 <= 0 && s3 <= 0);
                if (!binnen || q[0] < M[0]) continue;
                const double dx = q[0]-M[0], dy = q[1]-M[1];
                const double h = instr::abs(wis::atan2(dy, dx)), d = wis::hypot(dx, dy);
                if (h < hoek || (h == hoek && d < afst)) { hoek = h; afst = d; P = i; }
            }
        }
        std::vector<K> nieuw;
        nieuw.reserve(n + g.size() + 2);
        for (std::size_t i = 0; i <= P; ++i) nieuw.push_back(poly[i]);
        for (std::size_t j = 0; j <= g.size(); ++j) nieuw.push_back(g[(m+j)%g.size()]);
        for (std::size_t i = P; i < n; ++i) nieuw.push_back(poly[i]);
        poly = std::move(nieuw);
    }
    // oren afknippen
    const std::size_t n = poly.size();
    std::vector<std::size_t> vorige(n), volgende(n);
    for (std::size_t i = 0; i < n; ++i) { vorige[i] = (i+n-1)%n; volgende[i] = (i+1)%n; }
    std::vector<std::array<Id, 3>> uit;
    uit.reserve(n);
    std::size_t over = n, i = 0, mislukt = 0;
    auto gelijk = [](const V2& a, const V2& b) { return a[0] == b[0] && a[1] == b[1]; };
    // een (bijna) gestrekte hoek is pas een oor als er geen ander meer is: anders een driehoek
    // zonder oppervlak, die na afronding omklapt. Eerst alleen oren die minstens 1e-5 van de
    // maat van de veelhoek hoog zijn, dan oren met een hoek boven 1e-9, dan elk bol oor.
    double maat = 0;
    {
        V2 lo = poly[0].p, hi = poly[0].p;
        for (auto& k : poly) for (int j = 0; j < 2; ++j) { lo[j] = std::min(lo[j], k.p[j]); hi[j] = std::max(hi[j], k.p[j]); }
        maat = wis::hypot(hi[0] - lo[0], hi[1] - lo[1]);
    }
    int streng = 2;
    while (over > 3) {
        const std::size_t a = vorige[i], b = volgende[i];
        const V2 A = poly[a].p, B = poly[i].p, C = poly[b].p;
        const double kr3 = kruis2(A, B, C);
        bool oor = kr3 > 0;
        if (oor && streng == 2) {
            if (kr3 <= 1e-5*maat*wis::hypot(C[0] - A[0], C[1] - A[1])) oor = false;
        } else if (oor && streng == 1) {
            const double ab = wis::hypot(B[0] - A[0], B[1] - A[1]), bc = wis::hypot(C[0] - B[0], C[1] - B[1]);
            if (kr3 <= 1e-9*ab*bc) oor = false;
        }
        if (oor) {
            for (std::size_t j = volgende[b]; j != a; j = volgende[j]) {
                const V2 q = poly[j].p;
                if (gelijk(q, A) || gelijk(q, B) || gelijk(q, C)) continue;
                if (kruis2(poly[vorige[j]].p, q, poly[volgende[j]].p) > 0) continue;   // bolle hoeken niet
                if (kruis2(A, B, q) >= 0 && kruis2(B, C, q) >= 0 && kruis2(C, A, q) >= 0) { oor = false; break; }
            }
        }
        if (oor) {
            uit.push_back({poly[a].id, poly[i].id, poly[b].id});
            volgende[a] = b; vorige[b] = a;
            --over; mislukt = 0; streng = 2;
            i = a;
        } else {
            i = volgende[i];
            if (++mislukt > over) {
                if (streng == 0) weiger("triangulatie: geen oor");
                --streng; mislukt = 0;
            }
        }
    }
    {
        const std::size_t a = vorige[i], b = volgende[i];
        if (kruis2(poly[a].p, poly[i].p, poly[b].p) <= 0) weiger("triangulatie: ontaarde rest");
        uit.push_back({poly[a].id, poly[i].id, poly[b].id});
    }
    return uit;
}

// ---------------------------------------------------------------- convexe romp in 3D
void romp(Gaas& g, const std::vector<V3>& pt) {
    const std::size_t n = pt.size();
    if (n < 4) weiger("romp: te weinig punten");
    V3 lo = pt[0], hi = pt[0];
    for (auto& q : pt) for (int k = 0; k < 3; ++k) { lo[k] = std::min(lo[k], q[k]); hi[k] = std::max(hi[k], q[k]); }
    const double schaal = norm(hi - lo), eps = 1e-12 * schaal;
    // begin-viervlak
    std::size_t i0 = 0, i1 = 0, i2 = 0, i3 = 0;
    for (std::size_t i = 0; i < n; ++i) if (norm(pt[i]-pt[i0]) > norm(pt[i1]-pt[i0])) i1 = i;
    double best = -1;
    for (std::size_t i = 0; i < n; ++i) {
        const double d = norm(kruis(pt[i1]-pt[i0], pt[i]-pt[i0]));
        if (d > best) { best = d; i2 = i; }
    }
    best = -1;
    const V3 nn = kruis(pt[i1]-pt[i0], pt[i2]-pt[i0]);
    for (std::size_t i = 0; i < n; ++i) {
        const double d = instr::abs(dot(nn, pt[i]-pt[i0]));
        if (d > best) { best = d; i3 = i; }
    }
    if (best <= eps * norm(nn)) weiger("romp: vlakke puntenwolk");
    struct F { std::size_t a, b, c; V3 n; double d; bool leeft; };
    std::vector<F> f;
    std::unordered_map<std::uint64_t, std::size_t> rand;   // gerichte rand (a,b) -> vlak
    auto sleutel = [](std::size_t a, std::size_t b) { return (std::uint64_t(a) << 32) | std::uint64_t(b); };
    auto maak = [&](std::size_t a, std::size_t b, std::size_t c) {
        F x{a, b, c, eenheid(kruis(pt[b]-pt[a], pt[c]-pt[a])), 0, true};
        x.d = dot(x.n, pt[a]);
        f.push_back(x);
        const std::size_t k = f.size() - 1;
        rand[sleutel(a,b)] = k; rand[sleutel(b,c)] = k; rand[sleutel(c,a)] = k;
    };
    if (dot(nn, pt[i3]-pt[i0]) > 0) std::swap(i1, i2);
    maak(i0, i1, i2); maak(i0, i3, i1); maak(i1, i3, i2); maak(i2, i3, i0);
    std::vector<std::size_t> zicht;
    std::vector<std::pair<std::size_t, std::size_t>> horizon;
    for (std::size_t i = 0; i < n; ++i) {
        if (i == i0 || i == i1 || i == i2 || i == i3) continue;
        zicht.clear();
        for (std::size_t k = 0; k < f.size(); ++k)
            if (f[k].leeft && dot(f[k].n, pt[i]) - f[k].d > eps) zicht.push_back(k);
        if (zicht.empty()) continue;
        for (auto k : zicht) f[k].leeft = false;
        horizon.clear();
        for (auto k : zicht) {
            const std::size_t r[3] = {f[k].a, f[k].b, f[k].c};
            for (int j = 0; j < 3; ++j) {
                const std::size_t u = r[j], v = r[(j+1)%3];
                auto it = rand.find(sleutel(v, u));
                if (it == rand.end()) weiger("romp: open rand");
                if (f[it->second].leeft) horizon.push_back({u, v});
            }
        }
        for (auto k : zicht) {
            rand.erase(sleutel(f[k].a, f[k].b)); rand.erase(sleutel(f[k].b, f[k].c)); rand.erase(sleutel(f[k].c, f[k].a));
        }
        for (auto [u, v] : horizon) maak(u, v, i);
    }
    std::vector<Id> nieuw(n, geen);
    for (auto& x : f) {
        if (!x.leeft) continue;
        Id d[3];
        const std::size_t r[3] = {x.a, x.b, x.c};
        for (int j = 0; j < 3; ++j) {
            if (nieuw[r[j]] == geen) nieuw[r[j]] = g.punt(pt[r[j]]);
            d[j] = nieuw[r[j]];
        }
        g.drie(d[0], d[1], d[2]);
    }
}

} // namespace wkern::swept10
