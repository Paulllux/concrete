#pragma once
// Tool as contact curves in a screw motion.
#include "core/instr.h"
#include "sweep/swept_axis_shape.h"
#include <functional>
#include <string>
#include "core/libm.h"

namespace wkern::swept10 {
using namespace dv;

// ---------------------------------------------------------------- tool as contact curves
// The extreme of ζ = z - hφ on the section of the tool with the cylinder ρ lies on a sharp edge or on a contact curve:
// where the normal is perpendicular to the velocity field v(p) = ẑ x p + hẑ of the screw (Lagrange). All those curves,
// with their derivative to their own parameter σ, give the boundary of Ŝ as upper and lower bound in ρ; integrals in σ
// are smooth.

struct Curve { std::function<void(double, V3&, V3&)> f; double s0, s1; };
struct Piece { std::size_t k; double s0, s1, r0, r1; };
struct Envelope { std::size_t s; double q0, q1; };

// reads the tool as contact curves; why empty: proven that every circle ρ <= R cuts the tool in one arc
std::vector<Curve> read_curves(const Json& j, const System& S, double h, double R, std::string& why);
// ρ-monotone pieces; pieces of fixed ρ (vertical in (ρ, ζ)) do not count
std::vector<Piece> pieces(const std::vector<Curve>& K);

struct Shadow {
    const std::vector<Curve>& K;
    const std::vector<Piece>& S;
    double h, hm;
    double sigma(const Piece& s, double q) const {
        const bool rises = s.r1 > s.r0;
        if (q <= std::min(s.r0, s.r1)) return rises ? s.s0 : s.s1;
        if (q >= std::max(s.r0, s.r1)) return rises ? s.s1 : s.s0;
        double lo = s.s0, hi = s.s1, m = (lo + hi)/2;
        for (int it = 0; it < 100; ++it) {
            V3 p, dp; K[s.k].f(m, p, dp);
            const double r = dmath::hypot(p[0], p[1]), d = (p[0]*dp[0] + p[1]*dp[1])/r;
            if (r == q) return m;
            ((r < q) == rises ? lo : hi) = m;
            double n = m - (r - q)/d;
            if (!(n > std::min(lo, hi) && n < std::max(lo, hi))) n = (lo + hi)/2;
            if (n == m || instr::abs(hi - lo) <= 1e-16*std::max(1.0, instr::abs(m))) return n;
            m = n;
        }
        return m;
    }
    void zeta(std::size_t k, double s, double& r, double& dr, double& z, double& dz) const {
        V3 p, dp; K[k].f(s, p, dp);
        r = dmath::hypot(p[0], p[1]);
        dr = (p[0]*dp[0] + p[1]*dp[1])/r;
        z = p[2] - h*angle_round({p[0], p[1]}, hm);
        dz = dp[2] - h*(p[0]*dp[1] - p[1]*dp[0])/(r*r);
    }
    bool utmost(double q, int sign, double& z, std::size_t& is) const {
        double best = -1e300;
        bool ok = false;
        for (std::size_t i = 0; i < S.size(); ++i) {
            const Piece& s = S[i];
            if (q < std::min(s.r0, s.r1) || q > std::max(s.r0, s.r1)) continue;
            double r, dr, zz, dz;
            zeta(s.k, sigma(s, q), r, dr, zz, dz);
            if (sign*zz > best) { best = sign*zz; z = zz; is = i; ok = true; }
        }
        return ok;
    }
    std::vector<Envelope> envelope(double a, double b, int sign) const {
        std::vector<double> br{a, b};
        for (auto& s : S) for (double r : {s.r0, s.r1}) if (r > a && r < b) br.push_back(r);
        std::stable_sort(br.begin(), br.end());
        br.erase(std::unique(br.begin(), br.end()), br.end());
        std::vector<Envelope> out;
        auto arg = [&](double q) { double z; std::size_t i = std::size_t(-1); if (!utmost(q, sign, z, i)) refuse("screw: circle misses the tool"); return i; };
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
                if (rr[j+1] > rr[j]) out.push_back({arg((rr[j] + rr[j+1])/2), rr[j], rr[j+1]});
        }
        return out;
    }
};

} // namespace wkern::swept10
