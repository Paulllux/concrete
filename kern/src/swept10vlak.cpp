// Kwadratuur van de swept-route: Gauss-Legendre (vaste orde, voor gladde integranden op stukken
// tussen bekende breekpunten) en adaptief Gauss-Kronrod 7-15 als controle.
#include "instructie.h"
#include "swept10in.h"
#include <mutex>
#include "wis.h"

namespace wkern::swept10 {

namespace {
struct Knopen { std::vector<double> x, w; };
const Knopen& knopen(int n) {
    static std::map<int, Knopen> cache;
    static std::mutex slot;
    std::lock_guard<std::mutex> l(slot);
    auto it = cache.find(n);
    if (it != cache.end()) return it->second;
    Knopen k;
    k.x.resize(n); k.w.resize(n);
    for (int i = 0; i < (n+1)/2; ++i) {
        double z = wis::cos(PI*(i+0.75)/(n+0.5)), pp = 0;
        for (int it2 = 0; it2 < 100; ++it2) {
            double p1 = 1, p2 = 0;
            for (int j = 1; j <= n; ++j) { const double p3 = p2; p2 = p1; p1 = ((2*j-1)*z*p2 - (j-1)*p3)/j; }
            pp = n*(z*p1 - p2)/(z*z - 1);
            const double z1 = z;
            z = z1 - p1/pp;
            if (instr::abs(z - z1) < 1e-16) break;
        }
        // eindwaarde met de afgeleide in het laatste punt
        double p1 = 1, p2 = 0;
        for (int j = 1; j <= n; ++j) { const double p3 = p2; p2 = p1; p1 = ((2*j-1)*z*p2 - (j-1)*p3)/j; }
        pp = n*(z*p1 - p2)/(z*z - 1);
        k.x[i] = -z; k.x[n-1-i] = z;
        k.w[i] = k.w[n-1-i] = 2/((1 - z*z)*pp*pp);
    }
    return cache.emplace(n, std::move(k)).first->second;
}
}

double gl(const std::function<double(double)>& f, double a, double b, int n) {
    const auto& k = knopen(n);
    const double h = (b - a)/2, m = (a + b)/2;
    double s = 0;
    for (int i = 0; i < n; ++i) s += k.w[i]*f(m + h*k.x[i]);
    return s*h;
}

namespace {
const double xk[8] = {0.991455371120812639206854697526329, 0.949107912342758524526189684047851,
                      0.864864423359769072789712788640926, 0.741531185599394439863864773280788,
                      0.586087235467691130294144845693013, 0.405845151377397166906606412076961,
                      0.207784955007898467600689403773245, 0.000000000000000000000000000000000};
const double wk[8] = {0.022935322010529224963732008058970, 0.063092092629978553290700663189204,
                      0.104790010322250183839876322541518, 0.140653259715525918745189590510238,
                      0.169004726639267902826583426598550, 0.190350578064785409913256402421014,
                      0.204432940075298892414161999234649, 0.209482141084727828012999174891714};
const double wg[4] = {0.129484966168869693270611432679082, 0.279705391489276667901467771423780,
                      0.381830050505118944950369775488975, 0.417959183673469387755102040816327};

double gk_stap(const std::function<double(double)>& f, double a, double b, double& fout) {
    const double h = (b - a)/2, m = (a + b)/2;
    const double fm = f(m);
    double k = wk[7]*fm, g = wg[3]*fm;
    for (int j = 0; j < 7; ++j) {
        const double f1 = f(m - h*xk[j]), f2 = f(m + h*xk[j]);
        k += wk[j]*(f1 + f2);
        if (j % 2 == 1) g += wg[j/2]*(f1 + f2);
    }
    fout = instr::abs((k - g)*h);
    return k*h;
}
double gk_rec(const std::function<double(double)>& f, double a, double b, double tol, int diepte, double& schaal, long& budget) {
    if (--budget < 0) weiger("kwadratuur: te veel deelintervallen");
    double fout;
    const double s = gk_stap(f, a, b, fout);
    schaal = std::max(schaal, instr::abs(s));
    if (fout <= tol*schaal || instr::abs(b - a) <= 1e-14*std::max(1.0, instr::abs(a))) return s;
    if (diepte > 60) weiger("kwadratuur convergeert niet");
    const double m = (a + b)/2;
    return gk_rec(f, a, m, tol, diepte+1, schaal, budget) + gk_rec(f, m, b, tol, diepte+1, schaal, budget);
}
}

double gk(const std::function<double(double)>& f, double a, double b, double tol) {
    if (a == b) return 0;
    double schaal = 0, fout;
    schaal = instr::abs(gk_stap(f, a, b, fout));
    long budget = 4000;
    return gk_rec(f, a, b, tol, 0, schaal, budget);
}

} // namespace wkern::swept10
