#pragma once
// Gereedschap als raakkrommen bij een schroefbeweging.
#include "instructie.h"
#include "swept10vorm.h"
#include <functional>
#include <string>
#include "wis.h"

namespace wkern::swept10 {
using namespace dv;

// ---------------------------------------------------------------- gereedschap als raakkrommen
// Het uiterste van ζ = z - hφ op de doorsnede van het gereedschap met de cilinder ρ ligt op een
// scherpe rand of op een raakkromme: waar de normaal loodrecht staat op het snelheidsveld
// v(p) = ẑ x p + hẑ van de schroef (Lagrange). Al die krommen, met hun afgeleide naar hun eigen
// parameter σ, geven de rand van Ŝ als boven- en ondergrens in ρ; integralen in σ zijn glad.

struct Kromme { std::function<void(double, V3&, V3&)> f; double s0, s1; };
struct Stuk { std::size_t k; double s0, s1, r0, r1; };
struct Envelop { std::size_t s; double q0, q1; };

// leest het gereedschap als raakkrommen; waarom leeg: bewezen dat elke cirkel ρ <= R het
// gereedschap in één boog snijdt
std::vector<Kromme> lees_krommen(const Json& j, const Stelsel& S, double h, double R, std::string& waarom);
// ρ-monotone stukken; stukken met vaste ρ (verticaal in (ρ, ζ)) tellen niet mee
std::vector<Stuk> stukken(const std::vector<Kromme>& K);

struct Schaduw {
    const std::vector<Kromme>& K;
    const std::vector<Stuk>& S;
    double h, hm;
    double sigma(const Stuk& s, double q) const {
        const bool stijgt = s.r1 > s.r0;
        if (q <= std::min(s.r0, s.r1)) return stijgt ? s.s0 : s.s1;
        if (q >= std::max(s.r0, s.r1)) return stijgt ? s.s1 : s.s0;
        double lo = s.s0, hi = s.s1, m = (lo + hi)/2;
        for (int it = 0; it < 100; ++it) {
            V3 p, dp; K[s.k].f(m, p, dp);
            const double r = wis::hypot(p[0], p[1]), d = (p[0]*dp[0] + p[1]*dp[1])/r;
            if (r == q) return m;
            ((r < q) == stijgt ? lo : hi) = m;
            double n = m - (r - q)/d;
            if (!(n > std::min(lo, hi) && n < std::max(lo, hi))) n = (lo + hi)/2;
            if (n == m || instr::abs(hi - lo) <= 1e-16*std::max(1.0, instr::abs(m))) return n;
            m = n;
        }
        return m;
    }
    void zeta(std::size_t k, double s, double& r, double& dr, double& z, double& dz) const {
        V3 p, dp; K[k].f(s, p, dp);
        r = wis::hypot(p[0], p[1]);
        dr = (p[0]*dp[0] + p[1]*dp[1])/r;
        z = p[2] - h*hoek_rond({p[0], p[1]}, hm);
        dz = dp[2] - h*(p[0]*dp[1] - p[1]*dp[0])/(r*r);
    }
    bool uiterst(double q, int teken, double& z, std::size_t& is) const {
        double best = -1e300;
        bool ok = false;
        for (std::size_t i = 0; i < S.size(); ++i) {
            const Stuk& s = S[i];
            if (q < std::min(s.r0, s.r1) || q > std::max(s.r0, s.r1)) continue;
            double r, dr, zz, dz;
            zeta(s.k, sigma(s, q), r, dr, zz, dz);
            if (teken*zz > best) { best = teken*zz; z = zz; is = i; ok = true; }
        }
        return ok;
    }
    std::vector<Envelop> envelop(double a, double b, int teken) const {
        std::vector<double> br{a, b};
        for (auto& s : S) for (double r : {s.r0, s.r1}) if (r > a && r < b) br.push_back(r);
        std::stable_sort(br.begin(), br.end());
        br.erase(std::unique(br.begin(), br.end()), br.end());
        std::vector<Envelop> uit;
        auto arg = [&](double q) { double z; std::size_t i = std::size_t(-1); if (!uiterst(q, teken, z, i)) weiger("schroef: cirkel mist het gereedschap"); return i; };
        for (std::size_t k = 0; k + 1 < br.size(); ++k) {
            const double L = br[k+1] - br[k];
            if (!(L > 1e-13*b)) continue;
            std::vector<double> rr{br[k]};
            const int NP = 8;
            std::size_t ip = arg(br[k] + L/(2*NP));
            for (int j = 1; j < NP; ++j) {
                const double q = br[k] + L*(j + 0.5)/NP;
                const std::size_t ie = arg(q);
                if (ie != ip) {
                    double lo = br[k] + L*(j - 0.5)/NP, hi = q;
                    for (int it = 0; it < 200; ++it) { const double m = (lo + hi)/2; if (m <= lo || m >= hi) break; (arg(m) == ip ? lo : hi) = m; }
                    rr.push_back((lo + hi)/2);
                    ip = ie;
                }
            }
            rr.push_back(br[k+1]);
            for (std::size_t j = 0; j + 1 < rr.size(); ++j)
                if (rr[j+1] > rr[j]) uit.push_back({arg((rr[j] + rr[j+1])/2), rr[j], rr[j+1]});
        }
        return uit;
    }
};

} // namespace wkern::swept10
