// Biarcs with rational numbers only. Between two points with a tangent there are infinitely many pairs of arcs that touch both and
// each other (Bolton 1975); one of them follows from two rational unit vectors by rational operations. So all centers, radii and
// joints are exact, and the offset of the arcs needs no root before it is cut. Sources: proeven/kern/literatuur/path_offset.md.
#include "exact/arc_spline.h"
#include "exact/arrangement.h"
#include "exact/path_offset.h"
#include "core/libm.h"
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <optional>
#include <stdexcept>
#include <utility>

namespace wkern::face_exact {
namespace {
using V = std::array<double,2>;
V operator-(V a, V b) { return {a[0]-b[0],a[1]-b[1]}; }
double dot(V a, V b) { return a[0]*b[0] + a[1]*b[1]; }
double length(V a) { return std::sqrt(dot(a,a)); }
V turned(V a) { return {-a[1],a[0]}; }
V rounded(const Pt& p) { return {dbl(p.r),dbl(p.t)}; }

// x on the grid of 2^-bits.
Ex on_grid(double x, int bits) {
    const double n = std::nearbyint(std::ldexp(x,bits));
    if (!(std::abs(n) < 0x1p62)) throw std::runtime_error("a curve too large for its tolerance");
    return Ex(Q(algebra::BigInt(std::int64_t(n)),algebra::BigInt(1).shift(std::size_t(bits))));
}
// A rational unit vector within 2^-bits of the direction v, by the tangent of half the angle; along the axes it is exact.
Pt unit(V v, int bits) {
    int quarter = 0;
    while (!(v[0] > 0 && std::abs(v[1]) <= v[0])) {
        if (++quarter > 3) throw std::runtime_error("a curve without a direction");
        v = {v[1],-v[0]};
    }
    const Ex s = on_grid(v[1]/(v[0] + length(v)),bits), n = Ex(1) + s*s;
    Pt u{(Ex(1) - s*s)/n,Ex(2)*s/n};
    for (; quarter; --quarter) u = left(u);
    return u;
}

std::array<Bezier,2> cut_at(const Bezier& b, double t) { // de Casteljau
    const std::size_t n = b.p.size();
    std::vector<std::array<double,3>> h;
    for (std::size_t i = 0; i < n; ++i) h.push_back({b.p[i][0]*b.w[i],b.p[i][1]*b.w[i],b.w[i]});
    std::array<Bezier,2> out;
    auto take = [](Bezier& to, const std::array<double,3>& e) { to.p.push_back({e[0]/e[2],e[1]/e[2]}); to.w.push_back(e[2]); };
    take(out[0],h.front()); take(out[1],h.back());
    for (std::size_t k = n; k-- > 1;) {
        for (std::size_t i = 0; i < k; ++i) for (std::size_t c = 0; c < 3; ++c) h[i][c] = h[i][c]*(1 - t) + h[i+1][c]*t;
        take(out[0],h[0]); take(out[1],h[k-1]);
    }
    std::reverse(out[1].p.begin(),out[1].p.end()); std::reverse(out[1].w.begin(),out[1].w.end());
    return out;
}
V point(const Bezier& b, double t) { return cut_at(b,t)[1].p.front(); }
// Where the curve passes the line through q perpendicular to t; it runs along t.
double passes(const Bezier& b, V q, V t) {
    double from = 0, to = 1;
    for (int i = 0; i < 60 && to - from > 1e-16; ++i) {
        const double m = (from + to)/2;
        (dot(point(b,m) - q,t) < 0 ? from : to) = m;
    }
    return (from + to)/2;
}
double extent(const Bezier& b) {
    double m = 0;
    for (auto& p : b.p) m = std::max(m,length(p - b.p[0]));
    return m;
}
V direction(const Bezier& b, bool at_end) { // of the tangent: toward the nearest control point that differs
    const std::size_t n = b.p.size();
    const double small = 1e-9*extent(b);
    for (std::size_t i = 1; i < n; ++i) {
        const V v = at_end ? b.p[n-1] - b.p[n-1-i] : b.p[i] - b.p[0];
        if (length(v) > small) return v;
    }
    throw std::runtime_error("a free curve without length");
}

// The largest value of a product of two polynomials in Bernstein form (a sum of products is one call per term): coefficients.
class Product {
public:
    explicit Product(std::size_t degree) : n(degree), sum(2*degree + 1,0), row(degree + 1,1) {
        for (std::size_t i = 1; i <= n; ++i) row[i] = row[i-1]*double(n - i + 1)/double(i);
    }
    template<class F, class G> void add(F f, G g, double k) {
        for (std::size_t i = 0; i <= n; ++i) for (std::size_t j = 0; j <= n; ++j) sum[i+j] += k*f(i)*g(j)*row[i]*row[j];
    }
    double largest() const {
        double m = 0, c = 1; // c: 2n over i
        for (std::size_t i = 0; i <= 2*n; ++i) {
            m = std::max(m,std::abs(sum[i])/c);
            c = c*double(2*n - i)/double(i + 1);
        }
        return m;
    }
private:
    std::size_t n;
    std::vector<double> sum, row;
};

// How far the curve may lie from the arc or line s that begins and ends beside it, or nothing when that is not proven.
//
// With y = B(t) - p, n the normal at p toward the center and k = 1/(2 R): g = k |y|^2 - y.n is zero on the circle, and the distance
// of a point to the circle is at most |g| (1 + |g|/R) while |g| <= R/4. The numerator of g is a polynomial, bounded by its Bernstein
// coefficients. The curve runs forward along the arc between the two radii through its ends, so the nearest point of the circle
// lies on the arc; and because it runs from one end to the other, every point of the arc is the nearest one for some point of it,
// but for the piece beside an end of the curve, which is no farther from it than the end of the arc is. What the ends lie outside
// the radii (rounding, and the grid of the nodes) is added.
std::optional<double> apart(const Bezier& b, const Piece& s, double noise) {
    const V p = rounded(s.p), q = rounded(s.q);
    const auto [begin,end] = normals(s);
    const V left_p = rounded(begin), left_q = rounded(end);
    const V tp{left_p[1],-left_p[0]}, tq{left_q[1],-left_q[0]};
    const double R = s.arc ? dbl(s.R) : 0, k = s.arc ? 1/(2*R) : 0, z = s.arc && !s.ccw ? -1 : 1;
    if (!(dot(tp,tq) > .2 && dot(q - p,tp) > 0)) return std::nullopt; // at most a quarter turn or so
    double least = b.w[0], beside = 0;
    for (std::size_t i = 0; i < b.p.size(); ++i) {
        least = std::min(least,b.w[i]);
        beside = std::max({beside,-dot(b.p[i] - p,tp),dot(b.p[i] - q,tq)});
        if (i && dot(b.p[i] - b.p[i-1],tp) < -noise) return std::nullopt;
    }
    Product g(b.p.size() - 1);
    auto y = [&](int c) { return [&b,p,c](std::size_t i) { return (b.p[i][std::size_t(c)] - p[std::size_t(c)])*b.w[i]; }; };
    auto w = [&](std::size_t i) { return b.w[i]; };
    for (int c : {0,1}) {
        if (k > 0) g.add(y(c),y(c),k);
        g.add(y(c),w,-z*left_p[std::size_t(c)]);
    }
    const double most = g.largest()/(least*least) + noise;
    if (s.arc && !(most <= R/4 && beside <= R/4)) return std::nullopt;
    const double whole = (s.arc ? most*(1 + most/R) + beside*(1 + beside/R) : most + beside) + noise;
    return std::max({whole,length(b.p.front() - p),length(b.p.back() - q)});
}

// The arc from p to q with the unit tangent t in p; a line when q lies straight ahead.
Piece tangent_arc(const Pt& p, const Pt& t, const Pt& q) {
    const Pt v = q - p;
    const Ex h = cross(t,v);
    const int side = sign(h);
    if (!side) return line(p,q);
    const Ex r = inw(v,v)/(Ex(2)*h); // signed: positive to the left
    return arc(p + left(t)*r,side > 0 ? r : -r,p,q,side > 0);
}
// The two arcs from p with tangent t to q with tangent u. With complex numbers and h = 1 + u/t the joint is p + v/(1 + r h): for
// every r > 0 the direction from p to the joint and that from there to q differ by half the angle between t and u, and that is when
// the arcs touch. r = 1/2 gives two about equally long.
std::array<Piece,2> biarc(const Pt& p, const Pt& t, const Pt& q, const Pt& u) {
    const Pt v = q - p, w{Ex(1) + (Ex(1) + inw(t,u))/Ex(2),cross(t,u)/Ex(2)};
    const Ex n = inw(w,w);
    const Pt joint = p + Pt{inw(w,v)/n,cross(w,v)/n};
    const Piece second = tangent_arc(q,neg(u),joint);
    return {tangent_arc(p,t,joint),reversed(second)};
}

class Fit {
public:
    Fit(double most, double size) : tolerance(most), noise(1e-14*std::max(1.,size)),
        bits(std::clamp(int(std::ceil(dmath::log2(4096/most))),20,48)) {}
    ArcSpline out;

    Pt node(V p) const { return {on_grid(p[0],bits),on_grid(p[1],bits)}; }
    // Of a node within the curve: no more digits than the tolerance can feel over a piece of this length.
    Pt tangent(const Bezier& b, bool at_end) const {
        return unit(direction(b,at_end),std::clamp(int(std::ceil(dmath::log2(1024*extent(b)/tolerance))),12,48));
    }
    void run(const Bezier& b, const Pt& p, const Pt& t, const Pt& q, const Pt& u, int depth = 0) {
        if (fits(b,p,t,q,u)) return;
        if (depth >= 40 || extent(b) <= 100*noise) { // however short, it does not run on in one direction
            throw RefusedAt("a free curve with a cusp at ",b.p[0][0],b.p[0][1]);
        }
        const auto [first,second] = cut_at(b,.5);
        const Pt mid = node(second.p.front()), along = tangent(second,false);
        run(first,p,t,mid,along,depth + 1);
        run(second,mid,along,q,u,depth + 1);
    }

private:
    const double tolerance, noise;
    const int bits;

    bool fits(const Bezier& b, const Pt& p, const Pt& t, const Pt& q, const Pt& u) {
        const V v = rounded(q) - rounded(p);
        if (!(dot(v,rounded(t)) > .5*length(v) && dot(v,rounded(u)) > .5*length(v))) return false;
        const auto arcs = biarc(p,t,q,u);
        const V forward = rounded(neg(left(normals(arcs[1]).first)));
        const auto [first,second] = cut_at(b,passes(b,rounded(arcs[0].q),forward));
        const auto one = apart(first,arcs[0],noise), two = apart(second,arcs[1],noise);
        if (!one || !two || std::max(*one,*two) > tolerance) return false;
        out.deviation = std::max({out.deviation,*one,*two});
        for (auto& s : arcs) out.pieces.push_back(s);
        return true;
    }
};
} // namespace

ArcSpline arc_spline(const std::vector<Bezier>& spans, const Pt& begin, const Pt& end, double tolerance) {
    double size = 0;
    for (auto& b : spans) for (auto& p : b.p) size = std::max({size,std::abs(p[0]),std::abs(p[1])});
    Fit fit(tolerance,size);
    constexpr int fine = 48;
    const V first = direction(spans.front(),false), last_v = direction(spans.back(),true);
    const Pt start = unit(first,fine);
    // Closed and smooth: the same tangent at the seam.
    const bool ring = same(begin,end) && dot(first,last_v) > 0 && std::abs(dot(first,turned(last_v))) <= 1e-9*length(first)*length(last_v);
    Pt p = begin, t = start;
    for (std::size_t i = 0; i < spans.size(); ++i) {
        const bool last = i + 1 == spans.size();
        const Bezier& b = spans[i];
        const Pt q = last ? end : fit.node(b.p.back());
        const Pt u = !last ? fit.tangent(b,true) : ring ? start : unit(direction(b,true),fine);
        fit.run(b,p,t,q,u);
        p = q; t = u;
    }
    return std::move(fit.out);
}

} // namespace wkern::face_exact
