// Quadrature of the swept route: Gauss-Legendre (fixed order, for smooth integrands on pieces between known breaks)
// and adaptive Gauss-Kronrod 7-15 as a check.
#include "core/instr.h"
#include "sweep/swept_internal.h"
#include <mutex>
#include "core/libm.h"

namespace wkern::swept10 {

namespace {
struct Knots { std::vector<double> x, w; };
const Knots& knots(int n) {
    static std::map<int, Knots> cache;
    static std::mutex slot;
    std::lock_guard<std::mutex> l(slot);
    auto it = cache.find(n);
    if (it != cache.end()) return it->second;
    Knots k;
    k.x.resize(n); k.w.resize(n);
    for (int i = 0; i < (n+1)/2; ++i) {
        double z = dmath::cos(PI*(i+0.75)/(n+0.5)), pp = 0;
        for (int it2 = 0; it2 < 100; ++it2) {
            double p1 = 1, p2 = 0;
            for (int j = 1; j <= n; ++j) { const double p3 = p2; p2 = p1; p1 = ((2*j-1)*z*p2 - (j-1)*p3)/j; }
            pp = n*(z*p1 - p2)/(z*z - 1);
            const double z1 = z;
            z = z1 - p1/pp;
            if (instr::abs(z - z1) < 1e-16) break;
        }
        // end value with the derivative at the last point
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
    const auto& k = knots(n);
    const double h = (b - a)/2, m = (a + b)/2;
    double s = 0;
    for (int i = 0; i < n; ++i) s += k.w[i]*f(m + h*k.x[i]);
    return s*h;
}

} // namespace wkern::swept10
