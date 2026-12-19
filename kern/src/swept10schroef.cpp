// Gereedschap als raakkrommen bij een schroefbeweging (swept10kromme.h), voor meting en B-rep van een schroefveeg.
#include "instructie.h"
#include "swept10kromme.h"
#include <algorithm>
#include <array>
#include <functional>
#include <string>
#include "wis.h"

namespace wkern::swept10 {
using namespace dv;
namespace {

V3 loodrecht(const V3& d) {
    const V3 z{0, 0, 1};
    const V3 c = kruis(z, d);
    return norm(c) > 1e-6 ? eenheid(c) : eenheid(kruis(V3{1, 0, 0}, d));
}

// stomp van een kegel of cilinder: as P0 -> P1, stralen r0, r1
void kromme_stomp(std::vector<Kromme>& K, V3 P0, V3 P1, double r0, double r1, double h) {
    const double T = norm(P1 - P0);
    const V3 d = (1/T)*(P1 - P0), e1 = loodrecht(d), e2 = kruis(d, e1), Z{0, 0, 1};
    const double rp = (r1 - r0)/T;
    auto zx = [&](const V3& q) { return V3{-q[1], q[0], 0}; };   // ẑ x q
    auto coefs = [=](double t, double& A, double& B, double& C, double& dA, double& dB) {
        const V3 q = P0 + t*d, zq = zx(q), zd = zx(d);
        const double rr = r0 + rp*t;
        auto coef = [&](const V3& e) { return dot(e, zq) - rr*rp*dot(Z, kruis(e, d)) + h*e[2]; };
        A = coef(e1); B = coef(e2);
        C = -rp*dot(d, zq) - h*rp*d[2];
        dA = dot(e1, zd) - rp*rp*dot(Z, kruis(e1, d));
        dB = dot(e2, zd) - rp*rp*dot(Z, kruis(e2, d));
    };
    auto disc = [&](double t) { double A, B, C, dA, dB; coefs(t, A, B, C, dA, dB); return A*A + B*B - C*C; };
    // deelintervallen waar de raakkromme bestaat
    const int N = 64;
    std::vector<std::pair<double, double>> iv;
    double begin = disc(0) > 0 ? 0.0 : -1.0;
    for (int i = 1; i <= N; ++i) {
        const double ta = T*(i - 1)/N, tb = T*i/N;
        const bool a_in = disc(ta) > 0, b_in = disc(tb) > 0;
        if (a_in != b_in) {
            double lo = ta, hi = tb;
            for (int it = 0; it < 200; ++it) { const double m = (lo + hi)/2; if (m <= lo || m >= hi) break; ((disc(m) > 0) == a_in ? lo : hi) = m; }
            if (a_in) { iv.push_back({begin, lo}); begin = -1; } else begin = hi;
        }
    }
    if (begin >= 0) iv.push_back({begin, T});
    for (auto [ta, tb] : iv)
        for (int sg : {-1, 1})
            K.push_back({[=](double t, V3& p, V3& dp) {
                double A, B, C, dA, dB;
                coefs(t, A, B, C, dA, dB);
                const double n = instr::sqrt(A*A + B*B);
                const double al = wis::atan2(B, A) + sg*wis::acos(std::clamp(-C/n, -1.0, 1.0));
                const double ca = wis::cos(al), sa = wis::sin(al), rr = r0 + rp*t;
                const V3 u = ca*e1 + sa*e2, ul = (-sa)*e1 + ca*e2;
                const double Fa = -A*sa + B*ca, Ft = dA*ca + dB*sa;
                const double dal = Fa != 0 ? -Ft/Fa : 0;
                p = P0 + t*d + rr*u;
                dp = d + rp*u + (rr*dal)*ul;
            }, ta, tb});
    // randcirkels en raaklijnen op de eindvlakken
    for (int e = 0; e < 2; ++e) {
        const double te = e == 0 ? 0 : T, re = e == 0 ? r0 : r1;
        if (!(re > 1e-12*T)) continue;
        const V3 q = P0 + te*d;
        K.push_back({[=](double b, V3& p, V3& dp) {
            const double cb = wis::cos(b), sb = wis::sin(b);
            p = q + re*(cb*e1 + sb*e2);
            dp = re*((-sb)*e1 + cb*e2);
        }, 0, 2*PI});
        const double a = dot(Z, kruis(e1, d)), b = dot(Z, kruis(e2, d)), c = -h*d[2] - dot(Z, kruis(q, d));
        const double ab = a*a + b*b;
        if (ab < 1e-24) continue;
        const double x0 = a*c/ab, y0 = b*c/ab, d0 = wis::hypot(x0, y0);
        if (!(d0 < re)) continue;
        const double l = instr::sqrt(re*re - d0*d0), dx = -b/instr::sqrt(ab), dy = a/instr::sqrt(ab);
        K.push_back({[=](double s, V3& p, V3& dp) {
            p = q + (x0 + s*dx)*e1 + (y0 + s*dy)*e2;
            dp = dx*e1 + dy*e2;
        }, -l, l});
    }
}

// torus: buis met straal r rond de cirkel met straal Rt om C, as A; op de meridiaan β ligt het
// raakpunt waar α cos t + (δ - Rt γ) sin t = 0 (lineair in cos t, sin t)
void kromme_torus(std::vector<Kromme>& K, V3 C, V3 A, double Rt, double r, double h) {
    const V3 e1 = loodrecht(A), e2 = kruis(A, e1), Z{0, 0, 1};
    const double de = dot(Z, kruis(C, A)) + h*A[2];
    // ontaarde meridianen: α = 0 en δ - Rt γ = 0 tegelijk (het wiel ligt daar langs de
    // schroeflijn); dan raakt de hele meridiaancirkel, en de twee takken lopen erin uit
    const double a1 = kruis(C, e1)[2] + h*e1[2], a2 = kruis(C, e2)[2] + h*e2[2];
    const double g1 = kruis(A, e1)[2], g2 = kruis(A, e2)[2];
    std::vector<double> ontaard;
    if (wis::hypot(a1, a2) > 0)
        for (double b : {wis::atan2(-a1, a2), wis::atan2(a1, -a2)}) {
            const double B = de - Rt*(wis::cos(b)*g1 + wis::sin(b)*g2);
            if (instr::abs(B) <= 1e-9*(instr::abs(de) + Rt)) ontaard.push_back(b < 0 ? b + 2*PI : b);
        }
    std::stable_sort(ontaard.begin(), ontaard.end());
    for (double b : ontaard) {
        const V3 u = wis::cos(b)*e1 + wis::sin(b)*e2;
        K.push_back({[=](double t, V3& p, V3& dp) {
            p = C + (Rt + r*wis::cos(t))*u + (r*wis::sin(t))*A;
            dp = (-r*wis::sin(t))*u + (r*wis::cos(t))*A;
        }, 0, 2*PI});
    }
    std::vector<std::pair<double, double>> bereik;
    const double eps = 1e-7;
    if (ontaard.empty()) bereik.push_back({0, 2*PI});
    else for (std::size_t i = 0; i < ontaard.size(); ++i)
        bereik.push_back({ontaard[i] + eps, (i + 1 < ontaard.size() ? ontaard[i+1] : ontaard[0] + 2*PI) - eps});
    for (auto [ba, bb] : bereik)
    for (int tak = 0; tak < 2; ++tak)
        K.push_back({[=](double b, V3& p, V3& dp) {
            const double cb = wis::cos(b), sb = wis::sin(b);
            const V3 u = cb*e1 + sb*e2, ul = (-sb)*e1 + cb*e2;
            const double al = dot(Z, kruis(C, u)) + h*u[2], B = de - Rt*dot(Z, kruis(A, u));
            const double dal = dot(Z, kruis(C, ul)) + h*ul[2], dB = -Rt*dot(Z, kruis(A, ul));
            const double t = tak == 0 ? wis::atan2(-al, B) : wis::atan2(al, -B);
            const double ct = wis::cos(t), st = wis::sin(t);
            const double Ft = -al*st + B*ct, dt = Ft != 0 ? -(dal*ct + dB*st)/Ft : 0;
            p = C + (Rt + r*ct)*u + (r*st)*A;
            dp = (Rt + r*ct)*ul + (-r*st*dt)*u + (r*ct*dt)*A;
        }, ba, bb});
}

void kromme_bol(std::vector<Kromme>& K, V3 C, double r, double h) {
    const V3 m = eenheid(V3{-C[1], C[0], h});
    const V3 e1 = loodrecht(m), e2 = kruis(m, e1);
    K.push_back({[=](double b, V3& p, V3& dp) {
        const double cb = wis::cos(b), sb = wis::sin(b);
        p = C + r*(cb*e1 + sb*e2);
        dp = r*((-sb)*e1 + cb*e2);
    }, 0, 2*PI});
}

// gesloten uniforme kubische B-spline (X, Z), periodiek met n stukken
struct Spline {
    std::vector<V2> P;
    void op(double s, V2& x, V2& dx, V2& ddx) const {
        const int n = int(P.size());
        double fl = std::floor(s);
        int i = int(fl) % n; if (i < 0) i += n;
        const double u = s - fl, v = 1 - u;
        const double b[4] = {v*v*v/6, (3*u*u*u - 6*u*u + 4)/6, (-3*u*u*u + 3*u*u + 3*u + 1)/6, u*u*u/6};
        const double db[4] = {-v*v/2, (3*u*u - 4*u)/2, (-3*u*u + 2*u + 1)/2, u*u/2};
        const double ddb[4] = {v, 3*u - 2, -3*u + 1, u};
        x = dx = ddx = V2{0, 0};
        for (int k = 0; k < 4; ++k) {
            const V2& c = P[std::size_t((i + k) % n)];
            for (int j = 0; j < 2; ++j) { x[j] += b[k]*c[j]; dx[j] += db[k]*c[j]; ddx[j] += ddb[k]*c[j]; }
        }
    }
};

// prisma met een spline als doorsnede: p = O + X F + Z ẑ + y E, y in [y0, y1], F = E x ẑ
void kromme_spline(std::vector<Kromme>& K, const Spline& sp, V3 O, V3 E, double y0, double y1, double h) {
    const V3 Z{0, 0, 1}, F = kruis(E, Z);
    const double n = double(sp.P.size());
    const double k = kruis(O, F)[2], m = kruis(E, F)[2];
    // raakkromme: normaal ∥ (Z', -X') in (F, ẑ), dus Z'(k + y m) - hX' = 0
    auto yv = [=](double s) { V2 x, dx, ddx; sp.op(s, x, dx, ddx); return (h*dx[0] - dx[1]*k)/(dx[1]*m); };
    auto binnen = [&](double s) {
        V2 x, dx, ddx; sp.op(s, x, dx, ddx);
        if (instr::abs(dx[1]) < 1e-300) return false;
        const double y = yv(s);
        return y > y0 && y < y1;
    };
    const int N = int(n)*64;
    double begin = binnen(0) ? 0.0 : -1.0;
    for (int i = 1; i <= N; ++i) {
        const double sa = n*(i - 1)/N, sb = n*i/N;
        const bool a_in = binnen(sa), b_in = binnen(sb);
        if (a_in != b_in) {
            double lo = sa, hi = sb;
            for (int it = 0; it < 200; ++it) { const double mm = (lo + hi)/2; if (mm <= lo || mm >= hi) break; (binnen(mm) == a_in ? lo : hi) = mm; }
            if (a_in) { if (begin >= 0) K.push_back({{}, begin, lo}); begin = -1; } else begin = hi;
        }
    }
    if (begin >= 0) K.push_back({{}, begin, n});
    for (auto& kr_ : K)
        if (!kr_.f)
            kr_.f = [=](double s, V3& p, V3& dp) {
                V2 x, dx, ddx;
                sp.op(s, x, dx, ddx);
                const double y = (h*dx[0] - dx[1]*k)/(dx[1]*m);
                const double dy = h*(ddx[0]*dx[1] - dx[0]*ddx[1])/(dx[1]*dx[1]*m);
                p = O + x[0]*F + x[1]*Z + y*E;
                dp = dx[0]*F + dx[1]*Z + dy*E;
            };
    for (double ye : {y0, y1})
        K.push_back({[=](double s, V3& p, V3& dp) {
            V2 x, dx, ddx;
            sp.op(s, x, dx, ddx);
            p = O + x[0]*F + x[1]*Z + ye*E;
            dp = dx[0]*F + dx[1]*Z;
        }, 0, n});
}

// omwentelingsstuk met meridiaan (a(t), ρ(t)) om de as P0 + a d; mer geeft a, ρ en hun eerste en
// tweede afgeleide. Raakvoorwaarde n·(ẑ x X + h ẑ) = 0 met n ∝ a' u - ρ' d is lineair in (cos α, sin α):
// A cos α + B sin α + C = 0, A = a'(e1·(ẑ x q) + h e1_z) - ρρ' ẑ·(e1 x d), C = -ρ'(d·(ẑ x q) + h d_z).
using Meridiaan = std::function<void(double, double&, double&, double&, double&, double&, double&)>;
void kromme_meridiaan(std::vector<Kromme>& K, V3 P0, V3 d, Meridiaan mer, double t0, double t1, double h) {
    const V3 e1 = loodrecht(d), e2 = kruis(d, e1), Z{0, 0, 1};
    auto zx = [](const V3& q) { return V3{-q[1], q[0], 0}; };
    auto coefs = [=](double t, double& A, double& B, double& C, double& dA, double& dB, double& dC) {
        double a, r, a1, r1, a2, r2;
        mer(t, a, r, a1, r1, a2, r2);
        const V3 q = P0 + a*d, zq = zx(q), zd = zx(d);
        auto coef = [&](const V3& e) { return a1*(dot(e, zq) + h*e[2]) - r*r1*dot(Z, kruis(e, d)); };
        auto dcoef = [&](const V3& e) { return a2*(dot(e, zq) + h*e[2]) + a1*a1*dot(e, zd) - (r1*r1 + r*r2)*dot(Z, kruis(e, d)); };
        A = coef(e1); B = coef(e2); C = -r1*(dot(d, zq) + h*d[2]);
        dA = dcoef(e1); dB = dcoef(e2); dC = -r2*(dot(d, zq) + h*d[2]);
    };
    auto disc = [&](double t) { double A, B, C, dA, dB, dC; coefs(t, A, B, C, dA, dB, dC); return A*A + B*B - C*C; };
    const int N = 96;
    std::vector<std::pair<double, double>> iv;
    double begin = disc(t0) > 0 ? t0 : NAN;
    for (int i = 1; i <= N; ++i) {
        const double ta = t0 + (t1 - t0)*(i - 1)/N, tb = t0 + (t1 - t0)*i/N;
        const bool a_in = disc(ta) > 0, b_in = disc(tb) > 0;
        if (a_in != b_in) {
            double lo = ta, hi = tb;
            for (int it = 0; it < 200; ++it) { const double m = (lo + hi)/2; if (m <= lo || m >= hi) break; ((disc(m) > 0) == a_in ? lo : hi) = m; }
            if (a_in) { iv.push_back({begin, lo}); begin = NAN; } else begin = hi;
        }
    }
    if (!std::isnan(begin)) iv.push_back({begin, t1});
    for (auto [ta, tb] : iv)
        for (int sg : {-1, 1})
            K.push_back({[=](double t, V3& p, V3& dp) {
                double A, B, C, dA, dB, dC, a, r, a1, r1, a2, r2;
                coefs(t, A, B, C, dA, dB, dC);
                mer(t, a, r, a1, r1, a2, r2);
                const double n = instr::sqrt(A*A + B*B);
                const double al = wis::atan2(B, A) + sg*wis::acos(std::clamp(-C/n, -1.0, 1.0));
                const double ca = wis::cos(al), sa = wis::sin(al);
                const V3 u = ca*e1 + sa*e2, ul = (-sa)*e1 + ca*e2;
                const double Fa = -A*sa + B*ca, Ft = dA*ca + dB*sa + dC;
                const double dal = Fa != 0 ? -Ft/Fa : 0;
                p = P0 + a*d + r*u;
                dp = a1*d + r1*u + (r*dal)*ul;
            }, ta, tb});
}

// rand (scherpe cirkel) en, bij een eindvlak, de raaklijn op dat vlak
void kromme_rand(std::vector<Kromme>& K, V3 q, V3 d, double re, double h, bool vlak) {
    const V3 e1 = loodrecht(d), e2 = kruis(d, e1), Z{0, 0, 1};
    K.push_back({[=](double b, V3& p, V3& dp) {
        const double cb = wis::cos(b), sb = wis::sin(b);
        p = q + re*(cb*e1 + sb*e2);
        dp = re*((-sb)*e1 + cb*e2);
    }, 0, 2*PI});
    if (!vlak) return;
    const double a = dot(Z, kruis(e1, d)), b = dot(Z, kruis(e2, d)), c = -h*d[2] - dot(Z, kruis(q, d));
    const double ab = a*a + b*b;
    if (ab < 1e-24) return;
    const double x0 = a*c/ab, y0 = b*c/ab, d0 = wis::hypot(x0, y0);
    if (!(d0 < re)) return;
    const double l = instr::sqrt(re*re - d0*d0), dx = -b/instr::sqrt(ab), dy = a/instr::sqrt(ab);
    K.push_back({[=](double s, V3& p, V3& dp) {
        p = q + (x0 + s*dx)*e1 + (y0 + s*dy)*e2;
        dp = dx*e1 + dy*e2;
    }, -l, l});
}

// Eén boog per cirkel voor een convex omwentelingslichaam K, symmetrisch onder de halve draai om een
// horizontale lijn ℓ door de schroefas (as ⊥ ℓ, midden M op ℓ op afstand xc, profiel gespiegeld om M).
// De projectie P op het xy-vlak is convex, symmetrisch om ℓ en bevat F = M. Ligt elk punt van K
// minstens R²/xc ver langs ℓ, dan geldt |p|² <= R² <= xc p_ℓ voor p in P met |p| <= R: de lijnstukken
// F-p(±ψ0) gaan niet de schijf |p| < c in, dus ligt de boog van p(-ψ0) naar p(ψ0) in de driehoek
// F p(ψ0) p(-ψ0) en in P. Ψ_c is dan een symmetrisch interval en de doorsnede met de cilinder ρ = c
// (verticale stukken boven Ψ_c) samenhangend.
std::string symmetrisch_bewijs(V3 M, V3 d, double rmax, double R) {
    const double xc = wis::hypot(M[0], M[1]);
    if (!(xc > 0)) return "midden op de schroefas";
    const V3 e{M[0]/xc, M[1]/xc, 0};
    if (instr::abs(dot(e, d)) > 1e-12) return "as niet loodrecht op de lijn door het midden";
    if (!(xc - rmax >= R*R/xc*(1 + 1e-12))) return "gereedschap te dicht bij de as voor het symmetriebewijs";
    return "";
}

} // namespace

// een_boog (waarom leeg): bewezen dat elke cirkel ρ <= R het gereedschap in één boog snijdt (dan
// is de doorsnede met de cilinder samenhangend)
std::vector<Kromme> lees_krommen(const Json& j, const Stelsel& S, double h, double R, std::string& waarom) {
    std::vector<Kromme> K;
    waarom.clear();
    if (is_soort(j, "cilinder") || is_soort(j, "kegel")) {
        const bool kegel = is_soort(j, "kegel");
        const V3 P0 = S.naar(j[1].v3()), P1 = S.naar(j[2].v3());
        const double r0 = j[3].num(), r1 = kegel ? j[4].num() : r0;
        kromme_stomp(K, P0, P1, r0, r1, h);
        // één boog: as horizontaal en door de schroefas, helemaal aan één kant; dan is elke
        // doorsnede {x in [x0, x1], |y| <= √(r(x)² - z²)} en stijgt |X|² = x² + r² - z² weg van x0
        // als x0 + r(x0)r' > 0; de verre rand x1 telt alleen als x1 < R
        const V3 d = eenheid(P1 - P0);
        const double sch = std::max({1.0, norm(P0), norm(P1)});
        const double s0 = dot(P0, d), s1 = dot(P1, d);
        if (instr::abs(d[2]) > 1e-12 || instr::abs(kruis(P0, d)[2]) > 1e-12*sch) waarom = "as niet horizontaal door de schroefas";
        else {
            const bool om = instr::abs(s1) < instr::abs(s0);
            const double x0 = om ? -s1 : s0, x1 = om ? -s0 : s1, rn = om ? r1 : r0, rf = om ? r0 : r1;
            const double rpx = (rf - rn)/(x1 - x0);
            if (!(x0 > 0 && x1 > x0)) waarom = "gereedschap niet aan één kant van de as";
            else if (!(x0 + rn*std::min(rpx, 0.0) > 0)) waarom = "doorsnede keert terug naar de as";
            else if (!(x1 >= R)) waarom = "verre einde binnen de staaf";
        }
        return K;
    }
    if (is_soort(j, "bol")) {
        const V3 C = S.naar(j[1].v3());
        const double r = j[2].num();
        if (!(wis::hypot(C[0], C[1]) > r)) waarom = "bol raakt de as";
        kromme_bol(K, C, r, h);
        return K;   // een schijf snijdt een cirkel altijd in één boog
    }
    if (is_soort(j, "torus")) {
        const V3 C = S.naar(j[1].v3()), A = eenheid(S.richting(j[2].v3()));
        const double Rt = j[3].num(), r = j[4].num();
        if (!(Rt > r && r > 0)) weiger("torus: maten");
        kromme_torus(K, C, A, Rt, r, h);
        // één boog: de massieve torus is de unie van bollen met straal r op de middencirkel γ; een
        // bol snijdt de cilinder ρ samenhangend, en de bollen die hem raken (|ρ(γ(s)) - ρ| <= r)
        // vormen één boog van γ als ρ(γ(s)) op de cirkel één minimum m heeft en R - r <= m
        const V3 e1 = loodrecht(A), e2 = kruis(A, e1);
        auto rg = [&](double t) { const V3 q = C + Rt*(wis::cos(t)*e1 + wis::sin(t)*e2); return wis::hypot(q[0], q[1]); };
        const int N = 1440;
        int minima = 0;
        double m = 1e300;
        for (int i = 0; i < N; ++i) {
            const double a = rg(2*PI*(i - 1)/N), b = rg(2*PI*i/N), c = rg(2*PI*(i + 1)/N);
            if (b <= a && b < c) ++minima;
            m = std::min(m, b);
        }
        if (minima != 1) waarom = "middencirkel heeft meer dan één dichtste punt";
        else if (!(R - r <= m - 1e-9*R)) waarom = "torusbuis te diep in de staaf";
        return K;
    }
    if (is_soort(j, "spline_staaf")) {
        Spline sp;
        for (std::size_t i = 0; i < j[4].size(); ++i) sp.P.push_back({j[4][i][0].num(), j[4][i][1].num()});
        if (sp.P.size() < 4) weiger("spline: te weinig punten");
        const V3 O = S.naar(j[1].v3()), E = eenheid(S.richting(j[2].v3()));
        const double y0 = j[3][0].num(), y1 = j[3][1].num();
        if (instr::abs(E[2]) > 1e-12) weiger("spline_staaf: richting niet horizontaal");
        kromme_spline(K, sp, O, E, y0, y1, h);
        // één boog: doorsnede op hoogte z is een rechthoek [X1, X2] x [y0, y1] in (F, E); de
        // controleveelhoek is strikt bol (dan ook de spline), X > 0 en het hoogste en laagste punt
        // liggen buiten R: dan is X2 >= R waar X1 <= R (X2 is hol) en is (X1, 0) het enige
        // lokale minimum van |X| onder R
        const V3 F = kruis(E, V3{0, 0, 1});
        const std::size_t n = sp.P.size();
        double s = 0;
        for (std::size_t i = 0; i < n; ++i) s += kr(sp.P[i], sp.P[(i+1)%n]);
        bool bol = true;
        for (std::size_t i = 0; i < n; ++i)
            if (s*kr(min2(sp.P[(i+1)%n], sp.P[i]), min2(sp.P[(i+2)%n], sp.P[(i+1)%n])) <= 0) bol = false;
        double xmin = 1e300;
        for (auto& c : sp.P) xmin = std::min(xmin, c[0]);
        if (instr::abs(kruis(O, F)[2]) > 1e-12*std::max(1.0, norm(O)) || instr::abs(dot(O, E)) > 1e-12*std::max(1.0, norm(O)))
            waarom = "doorsnede niet in een vlak door de schroefas";
        else if (!bol) waarom = "doorsnede niet bol";
        else if (!(xmin + dot(O, F) > 0)) waarom = "doorsnede raakt de as";
        else if (!(y0 < 0 && y1 > 0)) waarom = "staaf niet over de as heen";
        else {
            // hoogste en laagste punt: Z'(u) = 0 per stuk (kwadratisch)
            for (std::size_t i = 0; i < n && waarom.empty(); ++i) {
                const double c0 = sp.P[i][1], c1 = sp.P[(i+1)%n][1], c2 = sp.P[(i+2)%n][1], c3 = sp.P[(i+3)%n][1];
                // Z'(u) = -(1-u)²/2 c0 + (3u² - 4u)/2 c1 + (-3u² + 2u + 1)/2 c2 + u²/2 c3
                const double qa = (-c0 + 3*c1 - 3*c2 + c3)/2, qb = (2*c0 - 4*c1 + 2*c2)/2, qc = (-c0 + c2)/2;
                std::vector<double> us;
                if (instr::abs(qa) < 1e-300) { if (qb != 0) us.push_back(-qc/qb); }
                else {
                    const double D = qb*qb - 4*qa*qc;
                    if (D >= 0) { us.push_back((-qb - instr::sqrt(D))/(2*qa)); us.push_back((-qb + instr::sqrt(D))/(2*qa)); }
                }
                for (double u : us) {
                    if (u < 0 || u > 1) continue;
                    V2 x, dx, ddx;
                    sp.op(double(i) + u, x, dx, ddx);
                    if (!(x[0] + dot(O, F) > R)) waarom = "hoogste of laagste punt binnen de staaf";
                }
            }
        }
        return K;
    }
    if (is_soort(j, "staand") || is_soort(j, "spheroide")) {
        // ["staand", punt, as, stukken(, boring)]: omwentelingslichaam om een willekeurige as met
        // profiel ρ(h) van lijnen en bogen, eindvlakken waar ρ > 0; met een boring (straal ri) is het
        // een ring. ["spheroide", midden, as, a, c]: ellips met halve as a dwars en c langs de as.
        const V3 C = S.naar(j[1].v3()), d = eenheid(S.richting(j[2].v3()));
        if (is_soort(j, "spheroide")) {
            const double ae = j[3].num(), ce = j[4].num();
            if (!(ae > 0 && ce > 0)) weiger("spheroide: maten");
            kromme_meridiaan(K, C, d, [=](double t, double& a, double& r, double& a1, double& r1, double& a2, double& r2) {
                a = -ce*wis::cos(t); r = ae*wis::sin(t); a1 = ce*wis::sin(t); r1 = ae*wis::cos(t); a2 = -a; r2 = -r;
            }, 0, PI, h);
            waarom = symmetrisch_bewijs(C, d, ae, R);
            return K;
        }
        struct St { bool boog; double h0, r0, h1, r1, hc, rc, Rt, b0, b1; };
        std::vector<St> st;
        double sch = 0;
        for (auto& q : j[3].a) {
            St s{};
            s.boog = q[0].s == "boog";
            s.h0 = q[1][0].num(); s.r0 = q[1][1].num(); s.h1 = q[2][0].num(); s.r1 = q[2][1].num();
            if (!(s.h1 > s.h0) || s.r0 < 0 || s.r1 < 0) weiger("staand: profiel niet stijgend in h");
            if (s.boog) {
                s.hc = q[3][0].num(); s.rc = q[3][1].num(); s.Rt = q[4].num();
                s.b0 = wis::atan2(s.r0 - s.rc, s.h0 - s.hc); s.b1 = wis::atan2(s.r1 - s.rc, s.h1 - s.hc);
            } else {
                const double l = wis::hypot(s.h1 - s.h0, s.r1 - s.r0);
                s.b0 = s.b1 = wis::atan2((s.h1 - s.h0)/l, -(s.r1 - s.r0)/l);
            }
            if (!st.empty() && (instr::abs(st.back().h1 - s.h0) > 1e-12 || instr::abs(st.back().r1 - s.r0) > 1e-12))
                weiger("staand: profiel niet aaneengesloten");
            sch = std::max({sch, instr::abs(s.h0), instr::abs(s.h1), s.r0, s.r1});
            st.push_back(s);
        }
        if (st.empty()) weiger("staand: leeg profiel");
        const double ri = j.size() > 4 ? j[4].num() : 0;
        double rmax = 0, rmin = 1e300;
        for (auto& s : st) {
            if (!s.boog)
                kromme_meridiaan(K, C, d, [=](double t, double& a, double& r, double& a1, double& r1, double& a2, double& r2) {
                    a = s.h0 + t*(s.h1 - s.h0); r = s.r0 + t*(s.r1 - s.r0); a1 = s.h1 - s.h0; r1 = s.r1 - s.r0; a2 = r2 = 0;
                }, 0, 1, h);
            else
                kromme_meridiaan(K, C, d, [=](double t, double& a, double& r, double& a1, double& r1, double& a2, double& r2) {
                    a = s.hc + s.Rt*wis::cos(t); r = s.rc + s.Rt*wis::sin(t);
                    a1 = -s.Rt*wis::sin(t); r1 = s.Rt*wis::cos(t); a2 = -s.Rt*wis::cos(t); r2 = -s.Rt*wis::sin(t);
                }, std::min(s.b0, s.b1), std::max(s.b0, s.b1), h);
            rmax = std::max({rmax, s.r0, s.r1});
            rmin = std::min({rmin, s.r0, s.r1});
            if (s.boog && s.b1 < PI/2 && s.b0 > PI/2) rmax = std::max(rmax, s.rc + s.Rt);
        }
        for (std::size_t m = 0; m + 1 < st.size(); ++m)
            if (instr::abs(st[m].b1 - st[m+1].b0) > 1e-12 && st[m].r1 > 0) kromme_rand(K, C + st[m].h1*d, d, st[m].r1, h, false);
        if (st.front().r0 > 0) kromme_rand(K, C + st.front().h0*d, d, st.front().r0, h, true);
        if (st.back().r1 > 0) kromme_rand(K, C + st.back().h1*d, d, st.back().r1, h, true);
        // één boog: convex (normaalhoek dalend van π naar 0), gespiegeld om het midden, symmetrisch
        // bewijs; een boring telt niet als ze nergens binnen R van de schroefas komt
        bool convex = true;
        double vorige = PI;
        for (auto& s : st) {
            if (s.b0 > vorige + 1e-12 || s.b1 > s.b0 + 1e-12 || s.b1 < -1e-12) convex = false;
            vorige = s.b1;
        }
        const double hm = (st.front().h0 + st.back().h1)/2;
        bool spiegel = true;
        for (std::size_t m = 0; m < st.size(); ++m) {
            const St &s = st[m], &t = st[st.size() - 1 - m];
            const double tl = 1e-12*std::max(1.0, sch);
            if (s.boog != t.boog || instr::abs(s.h0 - (2*hm - t.h1)) > tl || instr::abs(s.r0 - t.r1) > tl ||
                (s.boog && (instr::abs(s.hc - (2*hm - t.hc)) > tl || instr::abs(s.rc - t.rc) > tl || instr::abs(s.Rt - t.Rt) > tl)))
                spiegel = false;
        }
        if (!convex) waarom = "staand: profiel niet convex";
        else if (!spiegel) waarom = "staand: profiel niet gespiegeld om het midden";
        else waarom = symmetrisch_bewijs(C + hm*d, d, rmax, R);
        if (waarom.empty() && ri > 0) {
            // afstand van de schroefas tot het asstuk min ri
            const double ha = st.front().h0, hb = st.back().h1;
            const double dd = d[0]*d[0] + d[1]*d[1];
            double t = dd > 0 ? -(C[0]*d[0] + C[1]*d[1])/dd : ha;
            t = std::clamp(t, ha, hb);
            const V3 q = C + t*d;
            if (!(ri <= rmin + 1e-12*sch)) waarom = "staand: boring groter dan het profiel";
            else if (!(wis::hypot(q[0], q[1]) - ri > R*(1 + 1e-9))) waarom = "staand: boring komt in de staaf";
        }
        return K;
    }
    if (is_soort(j, "sleuf")) {
        // ["sleuf", p0, p1, r0, r1, v]: kegelstomp p0 -> p1 (stralen r0, r1) ⊕ lijnstuk [0, v], v ⊥ as
        // (een schuine sleuf). Rand: de twee stompen, de band tussen hun beschrijvenden met normaal ⊥ v
        // (vlakken), en de eindvlakken (schijf ⊕ lijnstuk).
        const V3 P0 = S.naar(j[1].v3()), P1 = S.naar(j[2].v3()), v = S.richting(j[5].v3());
        const double r0 = j[3].num(), r1 = j[4].num(), T = norm(P1 - P0), lv = norm(v);
        if (!(T > 0 && lv > 0 && r0 > 0 && r1 > 0)) weiger("sleuf: maten");
        const V3 d = (1/T)*(P1 - P0);
        if (instr::abs(dot(v, d)) > 1e-12*lv) weiger("sleuf: lijnstuk niet loodrecht op de as");
        kromme_stomp(K, P0, P1, r0, r1, h);
        kromme_stomp(K, P0 + v, P1 + v, r0, r1, h);
        const double rp = (r1 - r0)/T;
        const V3 w = kruis(d, (1/lv)*v), Z{0, 0, 1};
        auto zx = [](const V3& q) { return V3{-q[1], q[0], 0}; };
        auto lijnstuk = [&](V3 A, V3 B) {
            if (!(norm(B - A) > 0)) return;
            K.push_back({[=](double s, V3& p, V3& dp) { p = A + s*(B - A); dp = B - A; }, 0, 1});
        };
        for (double sg : {1.0, -1.0}) {
            const V3 us = sg*w, ns = us - rp*d;
            auto L = [&](double t) { return P0 + t*d + (r0 + rp*t)*us; };
            lijnstuk(L(0), L(0) + v);
            lijnstuk(L(T), L(T) + v);
            // raakpunten op de band X = L(t) + λv: ns·(ẑ x X) + h ns_z = g00 + gt t + gl λ = 0
            auto g = [&](double t, double lam) { return dot(ns, zx(L(t) + lam*v)) + h*ns[2]; };
            const double g00 = g(0, 0), gt = (g(T, 0) - g00)/T, gl = g(0, 1) - g00;
            if (instr::abs(gl) > 1e-14*(instr::abs(g00) + instr::abs(gt)*T + 1)) {
                double ta = 0, tb = T;
                for (double lam : {0.0, 1.0}) {   // λ(t) = -(g00 + gt t)/gl in [0, 1]
                    if (gt == 0) { const double l = -g00/gl; if (l < 0 || l > 1) { ta = 1; tb = 0; } continue; }
                    const double tl = -(g00 + gl*lam)/gt;
                    const bool stijgt = (-gt/gl) > 0;   // dλ/dt
                    if ((lam == 0) == stijgt) ta = std::max(ta, tl); else tb = std::min(tb, tl);
                }
                if (tb > ta) lijnstuk(L(ta) + (-(g00 + gt*ta)/gl)*v, L(tb) + (-(g00 + gt*tb)/gl)*v);
            } else if (instr::abs(gt) > 0) {
                const double t = -g00/gt;
                if (t >= 0 && t <= T) lijnstuk(L(t), L(t) + v);
            }
        }
        // eindvlakken: raaklijn in het vlak, geknipt op schijf(re) ⊕ [0, v]
        const V3 e1 = loodrecht(d), e2 = kruis(d, e1);
        for (int e = 0; e < 2; ++e) {
            const V3 q = e == 0 ? P0 : P1;
            const double re = e == 0 ? r0 : r1;
            const double a = dot(Z, kruis(e1, d)), b = dot(Z, kruis(e2, d)), c = -h*d[2] - dot(Z, kruis(q, d));
            const double ab = a*a + b*b;
            if (ab < 1e-24) continue;
            const double x0 = a*c/ab, y0 = b*c/ab, dx = -b/instr::sqrt(ab), dy = a/instr::sqrt(ab);
            auto pt = [&](double s) { return q + (x0 + s*dx)*e1 + (y0 + s*dy)*e2; };
            auto f = [&](double s) {
                const V3 x = pt(s) - q;
                const double l = std::clamp(dot(x, v)/(lv*lv), 0.0, 1.0);
                return norm(x - l*v) - re;
            };
            double lo = -(re + lv + wis::hypot(x0, y0)), hi = -lo;
            for (int it = 0; it < 200; ++it) {   // minimum van de convexe f
                const double m1 = lo + (hi - lo)/3, m2 = hi - (hi - lo)/3;
                (f(m1) < f(m2) ? hi : lo) = (f(m1) < f(m2) ? m2 : m1);
            }
            const double sm = (lo + hi)/2;
            if (!(f(sm) < 0)) continue;
            auto rand = [&](double buiten) {
                double a_ = sm, b_ = buiten;
                for (int it = 0; it < 200; ++it) { const double m = (a_ + b_)/2; if (m == a_ || m == b_) break; (f(m) < 0 ? a_ : b_) = m; }
                return a_;
            };
            const double sa = rand(-(re + lv + wis::hypot(x0, y0)) - 1), sb = rand(re + lv + wis::hypot(x0, y0) + 1);
            lijnstuk(pt(sa), pt(sb));
        }
        // één boog: het lichaam is symmetrisch onder de halve draai om zijn middenas; ligt die
        // horizontaal door de schroefas, dan het bewijs van symmetrisch_bewijs met de middenas als ℓ
        const V3 M0 = P0 + 0.5*v;
        const double sch = std::max({1.0, norm(P0), norm(P1)});
        if (instr::abs(d[2]) > 1e-12 || instr::abs(M0[0]*d[1] - M0[1]*d[0]) > 1e-12*sch) waarom = "sleuf: middenas niet horizontaal door de schroefas";
        else {
            const double t0 = P0[0]*d[0] + P0[1]*d[1], t1 = P1[0]*d[0] + P1[1]*d[1];   // langs ℓ
            const double ver = std::max(instr::abs(t0), instr::abs(t1)), dicht = std::min(instr::abs(t0), instr::abs(t1));
            if (!(t0*t1 > 0)) waarom = "sleuf: over de schroefas heen";
            else if (!(dicht >= R*R/ver*(1 + 1e-12))) waarom = "sleuf: te dicht bij de as voor het symmetriebewijs";
        }
        return K;
    }
    if (is_soort(j, "unie")) {
        // de uitersten van ζ over de unie liggen op de krommen van de delen; samenhang bewijst R2 zelf
        for (std::size_t i = 1; i < j.size(); ++i) {
            std::string w;
            const std::vector<Kromme> Ki = lees_krommen(j[i], S, h, R, w);
            K.insert(K.end(), Ki.begin(), Ki.end());
        }
        waarom = "unie: geen bewijs van één boog";
        return K;
    }
    weiger("schroef: dit gereedschap nog niet");
}

// ρ-monotone stukken; stukken met vaste ρ (verticaal in (ρ, ζ)) tellen niet mee
std::vector<Stuk> stukken(const std::vector<Kromme>& K) {
    std::vector<Stuk> uit;
    for (std::size_t k = 0; k < K.size(); ++k) {
        const Kromme& c = K[k];
        auto dr = [&](double s) { V3 p, dp; c.f(s, p, dp); return (p[0]*dp[0] + p[1]*dp[1])/wis::hypot(p[0], p[1]); };
        auto rho = [&](double s) { V3 p, dp; c.f(s, p, dp); return wis::hypot(p[0], p[1]); };
        const int N = 96;
        std::vector<double> sn{c.s0};
        double fa = dr(c.s0);
        for (int i = 1; i <= N; ++i) {
            const double sa = c.s0 + (c.s1 - c.s0)*(i - 1)/N, sb = c.s0 + (c.s1 - c.s0)*i/N;
            const double fb = dr(sb);
            if (fb == 0) {   // precies een uiterste op een monster (bv. een symmetrisch lijnstuk)
                if (i < N) sn.push_back(sb);
                fa = fb;
                continue;
            }
            if ((fa > 0 && fb < 0) || (fa < 0 && fb > 0)) {
                double lo = sa, hi = sb;
                for (int it = 0; it < 200; ++it) { const double m = (lo + hi)/2; if (m <= lo || m >= hi) break; ((dr(m) > 0) == (fa > 0) ? lo : hi) = m; }
                sn.push_back((lo + hi)/2);
            }
            fa = fb;
        }
        sn.push_back(c.s1);
        double schaal = 0;
        for (double s : sn) schaal = std::max(schaal, rho(s));
        for (std::size_t i = 0; i + 1 < sn.size(); ++i) {
            const double r0 = rho(sn[i]), r1 = rho(sn[i+1]);
            if (instr::abs(r1 - r0) > 1e-12*schaal) uit.push_back({k, sn[i], sn[i+1], r0, r1});
        }
    }
    return uit;
}

} // namespace wkern::swept10
