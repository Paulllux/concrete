#include "instructie.h"
#include "pad12veld.h"
#include "wis.h"

// Sluiting (K ⊕ B_ρ) ⊖ B_ρ van twee gekruiste, gelost oplopende balken met afgeronde ribben.
//
// Elke balk is (P_i ⊖ B_r) ⊕ B_r = Q_i ⊕ B_r, met Q_i het frustum P_i ingekrompen met r (zes vlakken
// elk r naar binnen). Dan is U = K ⊕ B_ρ = A_1 ∪ A_2 met A_i = Q_i ⊕ B_R, R = r + ρ, en is de sluiting
// U ⊖ B_ρ = { x : dist(x, E) ≥ ρ }, E = A_1ᶜ ∩ A_2ᶜ. Het veld is f = ρ − dist(x, E): binnen ≤ 0.
//
// dist(x, E) voor x buiten beide Q_i. ∂A_i is C¹; het enige punt van ∂A_i op een buitennormaal door x
// is y_i = π_i(x) + R·u_i (π_i de projectie op Q_i, u_i de eenheidsrichting van π_i(x) naar x). Elk
// ander kritiek punt ligt op afstand ≥ R. Het minimum over ∂A_i ∩ A_jᶜ is dus y_i als y_i buiten A_j
// ligt, en anders ligt het op de rand C' = ∂A_1 ∩ ∂A_2. Zo is dist(x, E) = min(m_1, m_2) met
// m_i = |R − d_i| als d_j(y_i) ≥ R, anders dist(x, C'). Alleen waar dist ≥ R zou een ver kritiek punt
// nog dichter kunnen liggen; daar is f ≤ ρ − R < 0 hoe dan ook, het teken klopt dus overal. Het veld is
// continu (bij de wissel ligt y_i op C') en stuksgewijs 1-Lipschitz, dus 1-Lipschitz: ver van het
// nulvlak mag een stuk scanlijn worden overgeslagen.
//
// Balk 2 is balk 1 met x en y verwisseld (een kwartslag gedraaid, balk 1 is spiegelsymmetrisch). Op
// de vlakken x = ±y is d_1 = d_2, dus C' is daar de vlakke doorsnede {d_1 = R} van ∂A_1; die wordt
// als dichte gesloten polylijn bepaald (bisectie langs stralen uit het midden). De overige punten
// van C' liggen op de samenvallende boven- en ondervlakken van A_1 en A_2; daar zijn y_1 en y_2 zelf
// toegelaten, die zitten al in m_1 en m_2.

namespace wkern::pad12 {
namespace {

struct Veelvlak {
    P n[6]; double c[6]; P v[8]; int e[12][2];
    double schaal = 1;
    double afstand(P x, P& q) const {
        bool binnen = true;
        for (int j = 0; j < 6; ++j) if (dot(n[j],x) > c[j]) { binnen = false; break; }
        if (binnen) { q = x; return 0; }
        double best = 1e300;
        for (int j = 0; j < 6; ++j) {
            const double s = dot(n[j],x) - c[j];
            if (s <= 0) continue;
            const P p = x - n[j]*s;
            bool ok = true;
            for (int k = 0; k < 6 && ok; ++k) if (k != j && dot(n[k],p) > c[k] + 1e-13*schaal) ok = false;
            if (ok && s < best) { best = s; q = p; }
        }
        for (const auto& r : e) {
            const P a = v[r[0]], d = v[r[1]] - a;
            const double t = std::clamp(dot(x - a,d)/dot(d,d),0.0,1.0);
            const P p = a + d*t;
            const double l = norm(x - p);
            if (l < best) { best = l; q = p; }
        }
        return best;
    }
};

// Frustum met voet [−ax, ax] × [−ay, ay] op z = 0, hoogte H, wanden tan δ naar binnen, ingekrompen met r.
Veelvlak frustum(double ax, double ay, double H, double delta, double r) {
    Veelvlak q;
    const double co = wis::cos(delta), si = wis::sin(delta), ta = wis::tan(delta);
    const double zb = r, zt = H - r;
    q.n[0] = {0,0,-1}; q.c[0] = -zb;
    q.n[1] = {0,0,1};  q.c[1] = zt;
    q.n[2] = {co,0,si};  q.c[2] = ax*co - r;
    q.n[3] = {-co,0,si}; q.c[3] = ax*co - r;
    q.n[4] = {0,co,si};  q.c[4] = ay*co - r;
    q.n[5] = {0,-co,si}; q.c[5] = ay*co - r;
    auto X = [&](double z) { return ax - r/co - z*ta; };
    auto Y = [&](double z) { return ay - r/co - z*ta; };
    eis(zt > zb && X(zt) > 0 && Y(zt) > 0,"sluiting: ingekrompen balk is leeg");
    // hoekpunten: bit 0 = +x, bit 1 = +y, bit 2 = boven
    for (int k = 0; k < 8; ++k) {
        const double z = (k & 4) ? zt : zb;
        q.v[k] = {(k & 1) ? X(z) : -X(z),(k & 2) ? Y(z) : -Y(z),z};
    }
    int m = 0;
    for (int k = 0; k < 8; ++k) for (int b = 0; b < 3; ++b) if (!(k & (1 << b))) { q.e[m][0] = k; q.e[m][1] = k | (1 << b); ++m; }
    q.schaal = ax + ay + H;
    return q;
}

// afstand van (t, z) tot een gesloten polylijn: grof elke 16de knoop, dan fijn rond de beste
double afstand2d(const std::vector<std::array<double,2>>& k, double t, double z) {
    const std::size_t N = k.size();
    std::size_t beste = 0; double bd = 1e300;
    for (std::size_t i = 0; i < N; i += 16) {
        const double d = (k[i][0] - t)*(k[i][0] - t) + (k[i][1] - z)*(k[i][1] - z);
        if (d < bd) { bd = d; beste = i; }
    }
    double m = 1e300;
    for (long j = -48; j < 48; ++j) {
        const std::size_t a = (beste + N + std::size_t(j + long(N)))%N, b = (a + 1)%N;
        const double ex = k[b][0] - k[a][0], ez = k[b][1] - k[a][1];
        const double l2 = ex*ex + ez*ez;
        double s = l2 > 0 ? ((t - k[a][0])*ex + (z - k[a][1])*ez)/l2 : 0;
        s = std::clamp(s,0.0,1.0);
        const double dx = k[a][0] + s*ex - t, dz = k[a][1] + s*ez - z;
        m = std::min(m,dx*dx + dz*dz);
    }
    return instr::sqrt(m);
}

} // namespace

// d = [ax, ay, H, lossing (graden), r (ribafronding), ρ (sluitstraal), h (roosterstap)]
Bouw sluiting(const Rij& d) {
    eis(d.size() == 7,"sluiting: zeven maten verwacht");
    const double ax = d[0], ay = d[1], H = d[2], delta = d[3]*vrij11::pi/180, r = d[4], rho = d[5], h = d[6];
    eis(ax > 0 && ay > 0 && H > 0 && delta >= 0 && delta < vrij11::pi/4 && r > 0 && rho > 0 && h > 0,"sluiting: ongeldige maten");
    const double R = r + rho;
    const Veelvlak q1 = frustum(ax,ay,H,delta,r), q2 = frustum(ay,ax,H,delta,r);
    // doorsnede van ∂A_1 met het vlak x = y: (t, z) ↔ (t/√2, t/√2, z)
    std::vector<std::array<double,2>> kromme;
    {
        const int N = 16384;
        const double zc = H/2, s2 = instr::sqrt(0.5);
        P dummy;
        auto G = [&](double t, double z) { return q1.afstand({t*s2,t*s2,z},dummy); };
        const double ver = 4*(ax + ay + H + R);
        for (int i = 0; i < N; ++i) {
            const double th = 2*vrij11::pi*i/N, ct = wis::cos(th), st = wis::sin(th);
            double lo = 0, hi = ver;
            eis(G(hi*ct,zc + hi*st) > R,"sluiting: straal te kort");
            for (int it = 0; it < 80; ++it) {
                const double m = (lo + hi)/2;
                (G(m*ct,zc + m*st) < R ? lo : hi) = m;
            }
            kromme.push_back({lo*ct,zc + lo*st});
        }
    }
    const double s2 = instr::sqrt(0.5);
    auto veld = [&](P x) {
        P p1, p2;
        const double d1 = q1.afstand(x,p1), d2 = q2.afstand(x,p2);
        if (d1 == 0 || d2 == 0) return rho - R;
        if (d1 >= R && d2 >= R) return rho;                          // x in E
        double m = 1e300;
        bool beide = true;
        {
            const P y = p1 + (x - p1)*(R/d1);
            P w; if (q2.afstand(y,w) >= R*(1 - 1e-13)) { m = std::min(m,instr::abs(R - d1)); beide = false; }
        }
        {
            const P y = p2 + (x - p2)*(R/d2);
            P w; if (q1.afstand(y,w) >= R*(1 - 1e-13)) { m = std::min(m,instr::abs(R - d2)); beide = false; }
        }
        if (beide) {
            for (int s : {1,-1}) {
                const double t = (x.x + s*x.y)*s2, w = (x.x - s*x.y)*s2;
                const double a = afstand2d(kromme,t,x.z);
                m = std::min(m,instr::sqrt(w*w + a*a));
            }
        }
        return rho - m;
    };
    const double L = std::max(ax,ay);
    auto net = [&](double h) {
    Veld g;
    g.x = asrij(-L - 2*h,L + 2*h,h); g.y = g.x; g.z = asrij(-2*h,H + 2*h,h);
    const std::size_t aantal = g.x.size()*g.y.size()*g.z.size();
    eis(aantal < 24000000,"sluiting: te groot veld");
    g.f.resize(aantal);
    // Het lichaam is spiegelsymmetrisch in x en in y, het rooster ook (asrij van −a tot a): reken het
    // kwart x, y ≥ 0 uit en spiegel. Index i hoort bij nx − 1 − i.
    const std::size_t nx = g.x.size(), ny = g.y.size(), mx = (nx - 1)/2, my = (ny - 1)/2;
    for (std::size_t k = 0; k < g.z.size(); ++k) for (std::size_t j = my; j < ny; ++j) {
        for (std::size_t i = mx; i < nx;) {
            const double f = veld({g.x[i],g.y[j],g.z[k]});
            std::size_t n = std::size_t(std::max(1.0,instr::abs(f)/h - 1));
            n = std::min(n,nx - i);
            std::fill_n(g.f.begin() + g.index(i,j,k),n,f);
            i += n;
        }
        for (std::size_t i = mx; i < nx; ++i) {
            const double f = g.f[g.index(i,j,k)];
            g.f[g.index(nx - 1 - i,j,k)] = f;
            g.f[g.index(i,ny - 1 - j,k)] = f;
            g.f[g.index(nx - 1 - i,ny - 1 - j,k)] = f;
        }
    }
    Bouw b;
    g.net(b);
    b.vlakken["other"] = 1;
    return b;
    };
    // Het net convergeert als h²: de afwijking tot het net op 2h, gedeeld door 3, schat de fout.
    Bouw b = net(h);
    const M fijn = netmaat(b.net), grof = netmaat(net(2*h).net);
    b.m.dv = instr::abs(fijn.v - grof.v)/3; b.m.da = instr::abs(fijn.a - grof.a)/3;
    return b;
}

} // namespace wkern::pad12
