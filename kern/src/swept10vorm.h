#pragma once
// Gereedschap in het stelsel van een draaias (z = de as) voor de draaifamilies: per hoogte het
// ρ-bereik van de doorsnede met afgeleiden, en een bedekking voor het hoekvenster.
#include "instructie.h"
#include "swept10fam.h"
#include <algorithm>
#include <memory>
#include "wis.h"

namespace wkern::swept10::dv {


struct Stelsel {
    V3 p{}, u{}, v{}, a{};
    V3 naar(const V3& x) const { const V3 y = x - p; return {dot(y, u), dot(y, v), dot(y, a)}; }
    V3 richting(const V3& x) const { return {dot(x, u), dot(x, v), dot(x, a)}; }
    V3 terug(const V3& q) const { return p + q[0]*u + q[1]*v + q[2]*a; }
};
inline Stelsel stelsel(const V3& p, const V3& as) {
    Stelsel s;
    s.p = p;
    s.a = eenheid(as);
    V3 x{1, 0, 0};
    if (instr::abs(dot(x, s.a)) > 0.9) x = {0, 1, 0};
    s.u = eenheid(x - dot(x, s.a)*s.a);
    s.v = kruis(s.a, s.u);
    return s;
}

inline double kr(const V2& a, const V2& b) { return a[0]*b[1] - a[1]*b[0]; }
inline double in2(const V2& a, const V2& b) { return a[0]*b[0] + a[1]*b[1]; }
inline V2 min2(const V2& a, const V2& b) { return {a[0] - b[0], a[1] - b[1]}; }

// Doorsnedepunt op hoogte z met zijn afgeleide naar z en een vaste naam (voor de wisselpunten).
struct Hp { V2 p, dp; int id; };
// ρ-bereik [a, b] van de doorsnede met afgeleiden; ib = naam van het verste punt.
struct Rho {
    bool leeg = true;
    double a = 0, da = 0, b = 0, db = 0;
    int ib = -1;
    V2 pa{}, pb{};   // het dichtste en het verste punt van de doorsnede (voor hun hoek)
};

inline std::vector<Hp> romp_hp(std::vector<Hp> h) {
    std::stable_sort(h.begin(), h.end(), [](const Hp& x, const Hp& y) { return x.p < y.p; });
    if (h.size() < 3) return h;
    std::vector<Hp> r(2*h.size());
    std::size_t k = 0;
    for (std::size_t i = 0; i < h.size(); ++i) {
        while (k >= 2 && kr(min2(r[k-1].p, r[k-2].p), min2(h[i].p, r[k-2].p)) <= 0) --k;
        r[k++] = h[i];
    }
    for (std::size_t i = h.size() - 1, t = k + 1; i-- > 0;) {
        while (k >= t && kr(min2(r[k-1].p, r[k-2].p), min2(h[i].p, r[k-2].p)) <= 0) --k;
        r[k++] = h[i];
    }
    r.resize(k - 1);
    return r;
}

// Afstand van de oorsprong tot het lijnstuk [P, Q] met afgeleide.
inline void afstand_stuk(const Hp& P, const Hp& Q, double& d, double& dd, V2& X) {
    const V2 e = min2(Q.p, P.p), de = min2(Q.dp, P.dp);
    const double L2 = in2(e, e);
    const double t = L2 > 0 ? -in2(P.p, e)/L2 : 0;
    auto punt = [&](const Hp& Y) {
        d = wis::hypot(Y.p[0], Y.p[1]);
        dd = d > 0 ? in2(Y.p, Y.dp)/d : 0;
        X = Y.p;
    };
    if (L2 == 0 || t <= 0) return punt(P);
    if (t >= 1) return punt(Q);
    const double L = instr::sqrt(L2), c = kr(e, P.p);
    const double dc = kr(de, P.p) + kr(e, P.dp), dL = in2(e, de)/L;
    d = instr::abs(c)/L;
    dd = (c < 0 ? -1 : 1)*(dc*L - c*dL)/L2;
    X = {P.p[0] + t*e[0], P.p[1] + t*e[1]};
}

inline Rho rho_veelhoek(std::vector<Hp> h) {
    Rho r;
    if (h.empty()) return r;
    r.leeg = false;
    h = romp_hp(std::move(h));
    double best = -1;
    for (auto& x : h) {
        const double n = wis::hypot(x.p[0], x.p[1]);
        if (n > best) { best = n; r.b = n; r.db = n > 0 ? in2(x.p, x.dp)/n : 0; r.ib = x.id; r.pb = x.p; }
    }
    if (h.size() >= 3) {
        bool binnen = true;
        for (std::size_t i = 0; i < h.size() && binnen; ++i) {
            const auto& P = h[i]; const auto& Q = h[(i+1) % h.size()];
            if (kr(min2(Q.p, P.p), {-P.p[0], -P.p[1]}) < 0) binnen = false;
        }
        if (binnen) { r.a = 0; r.da = 0; return r; }
    }
    double bestd = 1e300;
    const std::size_t n = h.size();
    for (std::size_t i = 0; i < (n >= 3 ? n : n - 1 + (n == 1)); ++i) {
        double d, dd;
        V2 X;
        afstand_stuk(h[i], h[(i+1) % n], d, dd, X);
        if (d < bestd) { bestd = d; r.a = d; r.da = dd; r.pa = X; }
    }
    return r;
}

// Hoek van de cirkel met straal ρ op de rand van een convexe veelhoek (zonder de oorsprong):
// teken = +1 de grootste, -1 de kleinste, gemeten rond hm. Takstuk: op [r0, r1] ligt dat uiterste
// op zijde ie (van h[ie] naar h[ie+1]) bij parameter t0 .. t1; tussen de stralen van hoekpunten en
// voetpunten wisselt de zijde niet, een wissel daarbinnen wordt opgezocht (bisectie).
struct Takstuk { int ie; double t0, t1; };
inline double hoek_rond(const V2& X, double hm) {
    const V2 m{wis::cos(hm), wis::sin(hm)};
    return hm + wis::atan2(kr(m, X), in2(m, X));
}
inline bool uiterste_hoek(const std::vector<Hp>& h, double q, double hm, int teken, double& v, int& ie, int& sg) {
    const std::size_t n = h.size();
    double best = -1e300;
    ie = -1; sg = 0;
    for (std::size_t i = 0; i < n; ++i) {
        const V2 P = h[i].p, E = min2(h[(i+1)%n].p, P);
        const double A2 = in2(E, E);
        if (A2 == 0) continue;
        const double B = in2(P, E), k = kr(P, E);
        double d = A2*q*q - k*k;   // = B² - A2(|P|² - q²)
        if (d < 0) { if (d > -1e-12*A2*q*q) d = 0; else continue; }
        for (int g : {-1, 1}) {
            const double t = (-B + g*instr::sqrt(d))/A2;
            if (t < -1e-12 || t > 1 + 1e-12) continue;
            const double tc = std::clamp(t, 0.0, 1.0);
            const double a = hoek_rond({P[0] + tc*E[0], P[1] + tc*E[1]}, hm);
            if (teken*a > best) { best = teken*a; v = a; ie = int(i); sg = g; }
        }
    }
    return ie >= 0;
}
inline std::vector<Takstuk> takken_hoek(const std::vector<Hp>& h, double r0, double r1, double hm, int teken) {
    std::vector<Takstuk> uit;
    const std::size_t n = h.size();
    std::vector<double> br{r0, r1};
    for (std::size_t i = 0; i < n; ++i) {
        const double q = wis::hypot(h[i].p[0], h[i].p[1]);
        if (q > r0 && q < r1) br.push_back(q);
        const V2 E = min2(h[(i+1)%n].p, h[i].p);
        const double A2 = in2(E, E);
        if (A2 == 0) continue;
        const double t = -in2(h[i].p, E)/A2;
        if (t > 0 && t < 1) {
            const double f = instr::abs(kr(h[i].p, E))/instr::sqrt(A2);
            if (f > r0 && f < r1) br.push_back(f);
        }
    }
    std::stable_sort(br.begin(), br.end());
    br.erase(std::unique(br.begin(), br.end()), br.end());
    auto tak = [&](double q, int& ie, int& sg) { double v; uiterste_hoek(h, q, hm, teken, v, ie, sg); };
    auto t_op = [&](int ie, int sg, double q) {
        const V2 P = h[std::size_t(ie)].p, E = min2(h[(std::size_t(ie)+1)%n].p, P);
        // bij een voetpunt (raakcirkel) is d op afronding na nul: dan precies het voetpunt, anders
        // kost de wortel uit die afronding tot 1e-8 langs de zijde
        const double A2 = in2(E, E), k = kr(P, E);
        double d = A2*q*q - k*k;
        if (d <= 1e-13*A2*q*q) d = 0;
        return std::clamp((-in2(P, E) + sg*instr::sqrt(d))/A2, 0.0, 1.0);
    };
    for (std::size_t k = 0; k + 1 < br.size(); ++k) {
        std::vector<double> rr{br[k]};
        const int NP = 6;
        int ip, sp;
        tak(br[k] + (br[k+1] - br[k])/(2*NP), ip, sp);
        for (int j = 1; j < NP; ++j) {
            const double q = br[k] + (br[k+1] - br[k])*(j + 0.5)/NP;
            int ie, sg;
            tak(q, ie, sg);
            if (ie != ip || sg != sp) {
                double lo = br[k] + (br[k+1] - br[k])*(j - 0.5)/NP, hi = q;
                for (int it = 0; it < 200; ++it) {
                    const double mq = (lo + hi)/2;
                    if (mq <= lo || mq >= hi) break;
                    int i2, s2;
                    tak(mq, i2, s2);
                    (i2 == ip && s2 == sp ? lo : hi) = mq;
                }
                rr.push_back((lo + hi)/2);
                ip = ie; sp = sg;
            }
        }
        rr.push_back(br[k+1]);
        for (std::size_t j = 0; j + 1 < rr.size(); ++j) {
            int ie, sg;
            tak((rr[j] + rr[j+1])/2, ie, sg);
            if (ie < 0) weiger("cirkel mist de doorsnede");
            const double t0 = t_op(ie, sg, rr[j]), t1 = t_op(ie, sg, rr[j+1]);
            if (t0 != t1) uit.push_back({ie, t0, t1});
        }
    }
    return uit;
}

// ---------------------------------------------------------------- vormen in het stelsel van de as
struct Vorm {
    double zlo = 0, zhi = 0;
    std::vector<double> knik;       // breekpunten binnen (zlo, zhi)
    std::vector<V3> omhulling;      // hoekpunten van een convex lichaam dat het gereedschap bevat
    std::vector<std::pair<V3, double>> bollen;   // of: bollen die samen het gereedschap bedekken
    std::vector<std::pair<V3, double>> bedekking() const {
        auto b = bollen;
        for (auto& q : omhulling) b.push_back({q, 0.0});
        return b;
    }
    virtual ~Vorm() = default;
    // kant: -1 de limiet van onder, +1 van boven, 0 binnen een glad stuk
    virtual Rho rho(double z, int kant) const = 0;
    // de doorsnede als convexe veelhoek (tegen de klok in), als het gereedschap er een heeft
    virtual std::vector<Hp> veelhoek(double, int) const { return {}; }
    bool aanwezig(double z, int kant) const {
        if (kant < 0) return z > zlo && z <= zhi;
        if (kant > 0) return z >= zlo && z < zhi;
        return z >= zlo && z <= zhi;
    }
};

// Convex veelvlak {x : n·x <= d}.
struct Veelvlak : Vorm {
    std::vector<V3> hp;
    std::vector<std::pair<int, int>> ribben;   // niet-horizontaal, z(eerste) < z(tweede)
    explicit Veelvlak(const std::vector<std::array<double, 4>>& vl) {
        double schaal = 1;
        for (auto& v : vl) schaal = std::max(schaal, instr::abs(v[3]));
        const double tol = 1e-9*schaal;
        std::vector<std::vector<int>> actief;
        const int n = int(vl.size());
        for (int i = 0; i < n; ++i)
            for (int j = i+1; j < n; ++j)
                for (int k = j+1; k < n; ++k) {
                    const V3 a{vl[i][0], vl[i][1], vl[i][2]}, b{vl[j][0], vl[j][1], vl[j][2]}, c{vl[k][0], vl[k][1], vl[k][2]};
                    const double det = dot(a, kruis(b, c));
                    if (instr::abs(det) < 1e-12*norm(a)*norm(b)*norm(c)) continue;
                    const V3 x = (1/det)*(vl[i][3]*kruis(b, c) + vl[j][3]*kruis(c, a) + vl[k][3]*kruis(a, b));
                    bool ok = true;
                    for (auto& v : vl) if (v[0]*x[0] + v[1]*x[1] + v[2]*x[2] > v[3] + tol*norm(V3{v[0], v[1], v[2]})) { ok = false; break; }
                    if (!ok) continue;
                    bool dubbel = false;
                    for (auto& q : hp) if (norm(q - x) <= tol) { dubbel = true; break; }
                    if (dubbel) continue;
                    hp.push_back(x);
                    std::vector<int> act;
                    for (int m = 0; m < n; ++m)
                        if (instr::abs(vl[m][0]*x[0] + vl[m][1]*x[1] + vl[m][2]*x[2] - vl[m][3]) <= tol*norm(V3{vl[m][0], vl[m][1], vl[m][2]}))
                            act.push_back(m);
                    actief.push_back(act);
                }
        if (hp.size() < 4) weiger("veelvlak: geen lichaam");
        zlo = 1e300; zhi = -1e300;
        for (auto& q : hp) { zlo = std::min(zlo, q[2]); zhi = std::max(zhi, q[2]); }
        for (std::size_t i = 0; i < hp.size(); ++i)
            for (std::size_t j = i+1; j < hp.size(); ++j) {
                int gemeen = 0;
                for (int x : actief[i]) if (std::find(actief[j].begin(), actief[j].end(), x) != actief[j].end()) ++gemeen;
                if (gemeen < 2) continue;
                if (hp[i][2] == hp[j][2]) continue;
                ribben.push_back(hp[i][2] < hp[j][2] ? std::pair<int,int>{int(i), int(j)} : std::pair<int,int>{int(j), int(i)});
            }
        for (auto& q : hp) if (q[2] > zlo && q[2] < zhi) knik.push_back(q[2]);
        omhulling = hp;
    }
    std::vector<Hp> veelhoek(double z, int kant) const override {
        if (!aanwezig(z, kant)) return {};
        std::vector<Hp> h;
        for (std::size_t e = 0; e < ribben.size(); ++e) {
            const V3& P = hp[ribben[e].first];
            const V3& Q = hp[ribben[e].second];
            const bool act = kant > 0 ? (P[2] <= z && z < Q[2]) : kant < 0 ? (P[2] < z && z <= Q[2]) : (P[2] <= z && z <= Q[2]);
            if (!act) continue;
            const double hz = Q[2] - P[2], t = (z - P[2])/hz;
            h.push_back({{P[0] + t*(Q[0] - P[0]), P[1] + t*(Q[1] - P[1])}, {(Q[0] - P[0])/hz, (Q[1] - P[1])/hz}, int(e)});
        }
        return romp_hp(std::move(h));
    }
    Rho rho(double z, int kant) const override {
        if (!aanwezig(z, kant)) return {};
        return rho_veelhoek(veelhoek(z, kant));
    }
};

// Cilinder met een horizontale as (loodrecht op de draaias): elke doorsnede is een rechthoek.
struct Liggend : Vorm {
    V3 P0{}, P1{};
    double r = 0;
    V2 n{};
    Liggend(const V3& a, const V3& b, double r_) : P0(a), P1(b), r(r_) {
        const V2 e{b[0] - a[0], b[1] - a[1]};
        const double L = wis::hypot(e[0], e[1]);
        n = {-e[1]/L, e[0]/L};
        zlo = a[2] - r; zhi = a[2] + r;
        for (const V3& P : {P0, P1})
            for (double s : {-r, r})
                for (double t : {-r, r}) omhulling.push_back({P[0] + s*n[0], P[1] + s*n[1], P[2] + t});
    }
    std::vector<Hp> veelhoek(double z, int kant) const override {
        if (!aanwezig(z, kant)) return {};
        const double dz = z - P0[2], w = instr::sqrt(std::max(0.0, r*r - dz*dz)), dw = w > 0 ? -dz/w : 0;
        std::vector<Hp> h;
        int id = 0;
        for (const V3& P : {P0, P1})
            for (double s : {-1.0, 1.0})
                h.push_back({{P[0] + s*w*n[0], P[1] + s*w*n[1]}, {s*dw*n[0], s*dw*n[1]}, id++});
        return romp_hp(std::move(h));
    }
    Rho rho(double z, int kant) const override {
        if (!aanwezig(z, kant)) return {};
        return rho_veelhoek(veelhoek(z, kant));
    }
};

// Ring om een staande as (evenwijdig aan de draaias) met stralen rin(z) <= rout(z).
struct Staand : Vorm {
    V2 c{};
    double D = 0;
    std::function<void(double, double&, double&, double&, double&)> stralen;
    Rho rho(double z, int kant) const override {
        if (!aanwezig(z, kant)) return {};
        double ri, dri, ro, dro;
        stralen(z, ri, dri, ro, dro);
        Rho r;
        r.leeg = false;
        r.b = D + ro; r.db = dro; r.ib = 0;
        r.a = 0; r.da = 0;
        if (D - ro > r.a) { r.a = D - ro; r.da = -dro; }
        if (ri - D > r.a) { r.a = ri - D; r.da = dri; }
        if (D > 0) {
            r.pa = {c[0]/D*(D - ro), c[1]/D*(D - ro)};
            r.pb = {c[0]/D*r.b, c[1]/D*r.b};
        }
        return r;
    }
};

// Staande cilinder, gehalveerd door het vlak door zijn as en de draaias: de helft met n·(x - c) <= 0.
// De doorsnede is een halve schijf; zijn middellijn ligt op de straal door c, dus het ρ-bereik is
// [D - r, D + r] met beide uiterste punten op die straal.
struct Halfstaand : Vorm {
    V2 c{}, n{};
    double D = 0, r = 0;
    Halfstaand(const V3& a, const V3& b, double r_, const V3& nw) : r(r_) {
        c = {a[0], a[1]};
        D = wis::hypot(c[0], c[1]);
        const double nn = wis::hypot(nw[0], nw[1]);
        if (!(nn > 0) || instr::abs(nw[2]) > 1e-12*norm(nw)) weiger("halve cilinder: snijvlak niet staand");
        n = {nw[0]/nn, nw[1]/nn};
        if (!(D > r) || instr::abs(in2(n, c)) > 1e-12*D) weiger("halve cilinder: snijvlak niet door de draaias");
        zlo = std::min(a[2], b[2]); zhi = std::max(a[2], b[2]);
        for (double z : {zlo, zhi})
            for (double s : {-r, r}) for (double t : {-r, r}) omhulling.push_back({c[0] + s, c[1] + t, z});
    }
    Rho rho(double z, int kant) const override {
        if (!aanwezig(z, kant)) return {};
        Rho q;
        q.leeg = false;
        q.a = D - r; q.b = D + r; q.ib = 0;
        q.pa = {c[0]/D*q.a, c[1]/D*q.a};
        q.pb = {c[0]/D*q.b, c[1]/D*q.b};
        return q;
    }
};

// Torus met een schuine as. De buis is de verzameling punten binnen r van de middencirkel q(θ); op
// hoogte z geeft elk q met |z - q_z| <= r een schijf met middelpunt q_h en straal w = √(r² - (z - q_z)²),
// met ρ-bereik [max(0, |q_h| - w), |q_h| + w]. Dus b(z) = max_θ (|q_h| + w), a(z) = min_θ (|q_h| - w)⁺,
// en b'(z) = ∂w/∂z in het optimum (envelopstelling). Is R·sin(kanteling) <= r, dan is de verzameling
// toegelaten θ een boog (of de hele cirkel): de intervallen hangen continu aan een samenhangende
// parameter, dus hun vereniging is één interval.
struct SchuineTorus : Vorm {
    V3 c{}, e1{}, e2{};
    double R = 0, r = 0;
    SchuineTorus(const V3& c_, const V3& n, double R_, double r_) : c(c_), R(R_), r(r_) {
        basis_loodrecht(n, e1, e2);
        const double A = R*instr::sqrt(std::max(0.0, 1 - n[2]*n[2]));
        if (A > r) weiger("schuine torus: doorsnede niet samenhangend bewezen (R sin kanteling > r)");
        zlo = c[2] - A - r; zhi = c[2] + A + r;
        // bollen rond M punten van de middencirkel met straal r + R·π/M: elk punt van de boog ligt
        // binnen R·π/M van het dichtste monster
        const int M = 720;
        for (int k = 0; k < M; ++k) {
            const double t = 2*PI*k/M;
            bollen.push_back({c + (R*wis::cos(t))*e1 + (R*wis::sin(t))*e2, r + R*PI/M});
        }
    }
    // f = |q_h| ± w en zijn afgeleide naar θ; geldig = binnen de buis op hoogte z
    bool waarde(double z, double t, int teken, double& f, double& df, double& dz) const {
        const double ct = wis::cos(t), st = wis::sin(t);
        const V3 q = c + (R*ct)*e1 + (R*st)*e2;
        const V3 dq = (-R*st)*e1 + (R*ct)*e2;
        const double h = z - q[2], w2 = r*r - h*h;
        if (w2 < 0) return false;
        const double w = instr::sqrt(w2), qh = wis::hypot(q[0], q[1]);
        const double dqh = qh > 0 ? (q[0]*dq[0] + q[1]*dq[1])/qh : 0;
        const double dw = w > 0 ? h*dq[2]/w : 0;
        f = qh + teken*w; df = dqh + teken*dw;
        dz = w > 0 ? -teken*h/w : 0;
        return true;
    }
    // max (teken +1) of min (teken -1, dan -f maximaliseren) over θ
    bool optimum(double z, int teken, double& best, double& dbest, int& id) const {
        const int M = 64;
        double fb = -1e300, tb = 0;
        int kb = -1;
        for (int k = 0; k < M; ++k) {
            double f, df, dz;
            const double t = 2*PI*k/M;
            if (!waarde(z, t, teken, f, df, dz)) continue;
            if (teken*f > fb) { fb = teken*f; tb = t; kb = k; }
        }
        if (kb < 0) return false;
        // Newton op f'(θ) = 0 met een numerieke tweede afgeleide
        double t = tb;
        for (int it = 0; it < 30; ++it) {
            double f, df, dz, f2, df2, dz2;
            const double h = 1e-6;
            if (!waarde(z, t, teken, f, df, dz) || !waarde(z, t + h, teken, f2, df2, dz2)) break;
            const double dd = (df2 - df)/h;
            if (!(teken*dd < 0)) break;
            double stap = -df/dd;
            stap = std::clamp(stap, -2*PI/M, 2*PI/M);
            double fn, dfn, dzn;
            if (!waarde(z, t + stap, teken, fn, dfn, dzn)) break;
            t += stap;
            if (instr::abs(stap) < 1e-15) break;
        }
        double f, df, dz;
        if (!waarde(z, t, teken, f, df, dz) || teken*f < fb) weiger("schuine torus: optimum niet gevonden");
        // een optimum op de rand van de toegelaten boog (w = 0) heeft geen envelopafgeleide
        const double h = z - (c + (R*wis::cos(t))*e1 + (R*wis::sin(t))*e2)[2];
        if (r*r - h*h < 1e-10*r*r && zlo < z && z < zhi) weiger("schuine torus: optimum op de rand van de buis");
        best = f; dbest = dz;
        id = int(std::floor(std::fmod(t + 4*PI, 2*PI)/(2*PI)*16));
        return true;
    }
    Rho rho(double z, int kant) const override {
        if (!aanwezig(z, kant)) return {};
        Rho r_;
        int id;
        if (!optimum(z, 1, r_.b, r_.db, id)) weiger("schuine torus: lege doorsnede binnen het bereik");
        r_.ib = id;
        double a, da;
        int ia;
        optimum(z, -1, a, da, ia);
        if (a <= 0) { a = 0; da = 0; }
        r_.a = a; r_.da = da;
        r_.leeg = false;
        return r_;
    }
};

inline std::unique_ptr<Vorm> lees_vorm(const Json& j, const Stelsel& S) {
    if (is_soort(j, "doos") || is_soort(j, "veelvlak")) {
        std::vector<std::array<double, 4>> vl;
        auto voeg = [&](const V3& nw, double d) {
            const V3 nl = S.richting(nw);
            vl.push_back({nl[0], nl[1], nl[2], d - dot(nw, S.p)});
        };
        if (is_soort(j, "doos")) {
            const Doos d = lees_doos(j);
            for (int k = 0; k < 3; ++k) {
                voeg(d.e[k], dot(d.o, d.e[k]) + d.hi[k]);
                voeg(-1*d.e[k], -(dot(d.o, d.e[k]) + d.lo[k]));
            }
        } else {
            for (auto& v : j[1].a) voeg({v[0].num(), v[1].num(), v[2].num()}, v[3].num());
        }
        return std::make_unique<Veelvlak>(vl);
    }
    if (is_soort(j, "cilinder")) {
        const V3 a = S.naar(j[1].v3()), b = S.naar(j[2].v3());
        const double r = j[3].num();
        const V3 e = eenheid(b - a);
        if (instr::abs(e[2]) <= 1e-12) return std::make_unique<Liggend>(a, V3{b[0], b[1], a[2]}, r);
        if (instr::abs(instr::abs(e[2]) - 1) <= 1e-12) {
            auto v = std::make_unique<Staand>();
            v->c = {a[0], a[1]};
            v->D = wis::hypot(a[0], a[1]);
            v->zlo = std::min(a[2], b[2]); v->zhi = std::max(a[2], b[2]);
            v->stralen = [r](double, double& ri, double& dri, double& ro, double& dro) { ri = 0; dri = 0; ro = r; dro = 0; };
            for (double z : {v->zlo, v->zhi})
                for (double s : {-r, r}) for (double t : {-r, r}) v->omhulling.push_back({a[0] + s, a[1] + t, z});
            return v;
        }
        weiger("cilinder schuin op de draaias: nog niet");
    }
    if (is_soort(j, "halve_cilinder")) {
        const V3 a = S.naar(j[1].v3()), b = S.naar(j[2].v3());
        const V3 e = eenheid(b - a);
        if (instr::abs(instr::abs(e[2]) - 1) > 1e-12) weiger("halve cilinder: as niet evenwijdig aan de draaias");
        return std::make_unique<Halfstaand>(a, b, j[3].num(), S.richting(j[4].v3()));
    }
    if (is_soort(j, "staand")) {
        // ["staand", punt, as, [stuk, ...]]: omwentelingslichaam om een as evenwijdig aan de draaias,
        // straal r(h) langs de as (h vanaf punt): ["lijn", [h0, r0], [h1, r1]] of
        // ["boog", [h0, r0], [h1, r1], [hc, rc], R] (r = rc ± √(R² - (h - hc)²)).
        const V3 p = S.naar(j[1].v3()), as = S.richting(eenheid(j[2].v3()));
        if (instr::abs(as[2] - 1) > 1e-12) weiger("staand: as niet langs de draaias");
        struct Stuk { bool boog; double h0, r0, h1, r1, hc, rc, R, s; };
        std::vector<Stuk> st;
        for (auto& q : j[3].a) {
            Stuk x{};
            x.boog = q[0].s == "boog";
            x.h0 = q[1][0].num(); x.r0 = q[1][1].num(); x.h1 = q[2][0].num(); x.r1 = q[2][1].num();
            if (!(x.h1 > x.h0) || x.r0 < 0 || x.r1 < 0) weiger("staand: stuk");
            if (x.boog) {
                x.hc = q[3][0].num(); x.rc = q[3][1].num(); x.R = q[4].num();
                x.s = (x.r0 + x.r1)/2 >= x.rc ? 1 : -1;
                for (auto [h, r] : {std::pair<double,double>{x.h0, x.r0}, {x.h1, x.r1}}) {
                    const double v = x.rc + x.s*instr::sqrt(std::max(0.0, x.R*x.R - (h - x.hc)*(h - x.hc)));
                    if (instr::abs(v - r) > 1e-9*std::max(1.0, x.R)) weiger("staand: boog past niet");
                }
            }
            if (!st.empty() && (st.back().h1 != x.h0 || instr::abs(st.back().r1 - x.r0) > 1e-12*std::max(1.0, x.r0)))
                weiger("staand: profiel niet aaneengesloten");
            st.push_back(x);
        }
        if (st.empty()) weiger("staand: leeg profiel");
        auto v = std::make_unique<Staand>();
        v->c = {p[0], p[1]};
        v->D = wis::hypot(p[0], p[1]);
        v->zlo = p[2] + st.front().h0; v->zhi = p[2] + st.back().h1;
        for (std::size_t i = 1; i < st.size(); ++i) v->knik.push_back(p[2] + st[i].h0);
        const double pz = p[2];
        v->stralen = [st, pz](double z, double& ri, double& dri, double& ro, double& dro) {
            const double h = z - pz;
            std::size_t i = 0;
            while (i + 1 < st.size() && h > st[i].h1) ++i;
            const Stuk& x = st[i];
            ri = 0; dri = 0;
            if (!x.boog) {
                const double k = (x.r1 - x.r0)/(x.h1 - x.h0);
                ro = x.r0 + k*(h - x.h0); dro = k;
            } else {
                const double w = instr::sqrt(std::max(0.0, x.R*x.R - (h - x.hc)*(h - x.hc)));
                ro = x.rc + x.s*w; dro = w > 0 ? -x.s*(h - x.hc)/w : 0;
            }
        };
        double rmax = 0;
        for (auto& x : st) {
            rmax = std::max({rmax, x.r0, x.r1});
            if (x.boog && x.s > 0 && x.hc > x.h0 && x.hc < x.h1) rmax = std::max(rmax, x.rc + x.R);
        }
        for (double z : {v->zlo, v->zhi})
            for (double s : {-rmax, rmax}) for (double t : {-rmax, rmax}) v->omhulling.push_back({p[0] + s, p[1] + t, z});
        return v;
    }
    if (is_soort(j, "torus")) {
        const Torus t = lees_torus(j);
        const V3 c = S.naar(t.c), as = S.richting(t.as);
        if (instr::abs(instr::abs(as[2]) - 1) > 1e-12) return std::make_unique<SchuineTorus>(c, as, t.R, t.r);
        auto v = std::make_unique<Staand>();
        v->c = {c[0], c[1]};
        v->D = wis::hypot(c[0], c[1]);
        v->zlo = c[2] - t.r; v->zhi = c[2] + t.r;
        const double R = t.R, r = t.r, cz = c[2];
        v->stralen = [R, r, cz](double z, double& ri, double& dri, double& ro, double& dro) {
            const double dz = z - cz, w = instr::sqrt(std::max(0.0, r*r - dz*dz)), dw = w > 0 ? -dz/w : 0;
            ri = R - w; dri = -dw; ro = R + w; dro = dw;
        };
        const double m = R + r;
        for (double z : {v->zlo, v->zhi})
            for (double s : {-m, m}) for (double q : {-m, m}) v->omhulling.push_back({c[0] + s, c[1] + q, z});
        return v;
    }
    weiger("onbekende vorm van het gereedschap");
}

// Hoekvenster [pmin, pmax] van het gereedschap om de as (uit de bedekking); weigert als de
// projectie de as kan omvatten.
inline void venster(const Vorm& T, double& pmin, double& pmax) {
    const auto bed = T.bedekking();
    V2 m{0, 0};
    for (auto& [q, rq] : bed) {
        const double n = wis::hypot(q[0], q[1]);
        if (!(n > rq)) weiger("gereedschap op de draaias");
        m[0] += q[0]/n; m[1] += q[1]/n;
    }
    const double mn = wis::hypot(m[0], m[1]);
    if (!(mn > 0)) weiger("gereedschap rond de draaias");
    m = {m[0]/mn, m[1]/mn};
    const double hm = wis::atan2(m[1], m[0]);
    pmin = 1e300; pmax = -1e300;
    for (auto& [q, rq] : bed) {
        const V2 p{q[0], q[1]};
        const double n = wis::hypot(p[0], p[1]), z = wis::asin(std::min(1.0, rq/n));
        const double h = wis::atan2(kr(m, p), in2(m, p));
        if (instr::abs(h) + z >= PI/2) weiger("gereedschap rond de draaias");
        pmin = std::min(pmin, hm + h - z); pmax = std::max(pmax, hm + h + z);
    }
}

} // namespace wkern::swept10::dv
