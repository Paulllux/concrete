// Exact volume of a B-rep with straight and round profiles, with proven bounds.
#include "topology/round.h"

#include <cmath>
#include <stdexcept>
#include <utility>

namespace wkern {
namespace {

// Closed bounds with a common, implicit denominator.
struct Range { BigInt low, high; };

Range operator+(const Range& a, const Range& b) {
    return {a.low + b.low, a.high + b.high};
}

Range operator-(const Range& a, const Range& b) {
    return {a.low - b.high, a.high - b.low};
}

Range operator*(const Range& a, const BigInt& b) {
    if (b.sign() < 0) return {a.high * b, a.low * b};
    return {a.low * b, a.high * b};
}

Range mul(const Range& a, const Range& b) {
    if (!(a.high - a.low).sign()) return b * a.low;
    if (!(b.high - b.low).sign()) return a * b.low;
    auto v = b * a.low;
    auto w = b * a.high;
    if ((w.low - v.low).sign() < 0) v.low = std::move(w.low);
    if ((w.high - v.high).sign() > 0) v.high = std::move(w.high);
    return v;
}

// Numerator of (a+b√c)/d with denominator d·2^p.
Range numerator(const Surd& t, std::size_t p) {
    auto a = t.a.shift(p);
    if (!t.b.sign() || !t.c.sign()) return {a, a};
    const auto c = t.c.shift(2 * p);
    auto w = c.root_floor();
    a += t.b * w;
    if (!(w * w - c).sign()) return {a, a};
    if (t.b.sign() < 0) return {a + t.b, a};
    return {a, a + t.b};
}

Range size(const Surd& t, std::size_t p) {
    auto b = numerator(t, p);
    if (!(t.d - 1).sign()) return b;
    return {b.low.part_floor(t.d), -(-b.high).part_floor(t.d)};
}

// 0 ≤ a/b ≤ 1/2. After each step power encloses the next odd power.
Range atan_small(const BigInt& a, const BigInt& b, std::size_t p) {
    if (!a.sign()) return {};
    const auto x = a.shift(p).part_floor(b);
    const auto square = x * x;
    Range power{x, x};
    Range sum{0, 1}; // atan' ≤ 1, so at most one unit for the division.
    bool plus = true;
    for (BigInt k = 1; ; k += 2) {
        if ((power.high - 1).sign() <= 0) {
            // The alternating remainder fits within the next term.
            if (plus) sum.high += power.high;
            else sum.low -= power.high;
            return sum;
        }
        Range term{power.low.part_floor(k), -(-power.high).part_floor(k)};
        sum = plus ? sum + term : sum - term;
        plus = !plus;
        power.low = (power.low * square).right_floor(2 * p);
        power.high = -(-power.high * square).right_floor(2 * p);
    }
}

Range pi_fourth(std::size_t p) {
    return atan_small(1, 5, p) * 4 - atan_small(1, 239, p);
}

// atan2(s,c) in the first quadrant.
Range angle(const BigInt& s, const BigInt& c, const Range& k, std::size_t p) {
    if (!s.sign() && !c.sign()) return {0, k.high * 2};
    if ((s * 2 - c).sign() <= 0) return atan_small(s, c, p);
    if ((c * 2 - s).sign() <= 0) return k * 2 - atan_small(c, s, p);
    if ((s - c).sign() >= 0) return k + atan_small(s - c, s + c, p);
    return k - atan_small(c - s, s + c, p);
}

struct Position { Range x, z; };

struct Angles {
    std::size_t p;
    Range k;
    BigInt quarters;

    Range arc(const Position& a, const Position& b, const Circle& c, int sense, const BigInt& weight) {
        const auto x = BigInt(c.x).shift(p), z = BigInt(c.z).shift(p);
        auto u = a.x - Range{x, x}, v = a.z - Range{z, z};
        auto w = b.x - Range{x, x}, t = b.z - Range{z, z};
        auto cosine = mul(u, w) + mul(v, t);
        if (!cosine.low.sign() && !cosine.high.sign()) {
            quarters += weight;
            return {};
        }
        auto sine = mul(u, t) - mul(v, w);
        if (sense < 0) sine = sine * -1;
        if (cosine.high.sign() < 0 || sine.high.sign() < 0)
            throw std::logic_error("arc outside the quadrant");
        if (cosine.low.sign() < 0) cosine.low = 0;
        if (sine.low.sign() < 0) sine.low = 0;
        auto lower = angle(sine.low, cosine.high, k, p);
        if ((sine.high - sine.low).sign() || (cosine.high - cosine.low).sign())
            lower.high = angle(sine.high, cosine.low, k, p).high;
        return lower * weight;
    }
};

// Twice the flux of (0,y,0), with scale 2^(2p).
Range flux(const BRep& bound, std::size_t p) {
    std::vector<Position> points;
    points.reserve(bound.round.size());
    for (const auto& v : bound.round)
        points.push_back({size(v.x, p), size(v.z, p)});
    static const Range first = pi_fourth(96);
    Angles angles{p, p == 96 ? first : pi_fourth(p), {}};
    Range sum;
    for (const auto& face : bound.faces) {
        if (face.surface.axis != 1 || !face.surface.level) continue;
        const BigInt y = face.surface.level;
        for (auto loop : face.loops) {
            Id h = bound.loops[loop].begin;
            do {
                const auto& half = bound.half_edges[h];
                const auto& edge = bound.edges[half.edge];
                const auto& curve = edge.curve;
                const auto& a = points[half.begin];
                const auto& b = points[bound.half_edges[half.next].begin];
                if (curve.axis != 3) {
                    sum = sum + (mul(a.z, b.x) - mul(a.x, b.z)) * y;
                } else {
                    // ∫ z dx - x dz = cz Δx - cx Δz - r² Δφ.
                    const auto& c = curve.circle;
                    auto straight = (b.x - a.x) * c.z - (b.z - a.z) * c.x;
                    const int sense = h == edge.forward ? curve.sense : -curve.sense;
                    const auto weight = y.shift(p) * c.r * c.r * sense;
                    sum = sum + straight * y.shift(p) - angles.arc(a, b, c, sense, weight);
                }
                h = half.next;
            } while (h != bound.loops[loop].begin);
        }
    }
    return sum - angles.k * (angles.quarters * 2);
}

using Space = std::array<Range, 3>;

Range part(Range b, BigInt d) {
    if (d.sign() < 0) {
        d = -d;
        b = {-b.high, -b.low};
    }
    if (!(d - 1).sign()) return b;
    return {b.low.part_floor(d), -(-b.high).part_floor(d)};
}

// Planar arc minus chord, plus the flux over the adjacent lateral.
Range arc_contribution(const Space& a, const Space& b, const Surface& face,
                    const Curve& curve, int sense, std::size_t p, const Range& quarter) {
    const int t = curve.axis - 5, u = (t + 1) % 3, v = (t + 2) % 3;
    const auto& c = curve.circle;
    const auto& n = face.normal;
    const BigInt d = face.level, r2 = BigInt(c.r) * c.r;
    const auto h = d - BigInt(n[u]) * c.x - BigInt(n[v]) * c.z;
    const auto x = BigInt(c.x).shift(p), y = BigInt(c.z).shift(p);
    const auto U = a[u] - Range{x,x}, V = a[v] - Range{y,y};
    const auto W = b[u] - Range{x,x}, Z = b[v] - Range{y,y};

    // t = (h - nᵤU - nᵥV)/nₜ. Along the planar arc this adds 2∫t(r² + c·(U,V)) dθ.
    auto sum = (mul(V,W) - mul(U,Z)) * d;
    if (h.sign()) {
        Angles angles{p, quarter, {}};
        const auto weight = (h * r2 * (3 * sense)).shift(p);
        sum = sum + angles.arc({a[u],a[v]}, {b[u],b[v]}, c, sense, weight);
        if (angles.quarters.sign()) sum = sum + quarter * (angles.quarters * 2);
    }
    if (n[u] || n[v])
        sum = sum + ((W - U) * n[v] - (Z - V) * n[u]) * (r2 * 2).shift(p);
    if (c.x || c.z) {
        const auto la = V * c.x - U * c.z, lb = Z * c.x - W * c.z;
        sum = sum + (lb - la) * h.shift(p) + (mul(b[t],lb) - mul(a[t],la)) * n[t];
    }
    return part(std::move(sum), n[t]);
}

// Six times the volume via the flux of 2(x,y,z), scaled by 2^(2p).
Range mold_flux(const BRep& bound, std::size_t p, Id shell = none) {
    std::vector<Space> points;
    points.reserve(bound.exact.size());
    for (const auto& a : bound.exact)
        points.push_back({size(a[0],p), size(a[1],p), size(a[2],p)});
    static const Range first = pi_fourth(96);
    const auto quarter = p == 96 ? first : pi_fourth(p);
    Range sum;
    for (const auto& face : bound.faces) {
        const auto& d = face.surface;
        if (shell != none && face.shell != shell) continue;
        if (d.axis != 4) continue;
        int t = 0;
        while (t < 3 && !d.normal[t]) ++t;
        if (t == 3) throw std::logic_error("zero normal on face");
        const int u = (t + 1) % 3, v = (t + 2) % 3;
        Range chords;
        for (auto loop : face.loops) {
            Id h = bound.loops[loop].begin;
            do {
                const auto& half = bound.half_edges[h];
                const auto& r = bound.edges[half.edge];
                const auto& a = points[half.begin];
                const auto& b = points[bound.half_edges[half.next].begin];
                if (d.level) chords = chords + (mul(a[u],b[v]) - mul(a[v],b[u]));
                if (r.curve.axis >= 5) {
                    const int sense = h == r.forward ? r.curve.sense : -r.curve.sense;
                    sum = sum + arc_contribution(a, b, d, r.curve, sense, p, quarter);
                }
                h = half.next;
            } while (h != bound.loops[loop].begin);
        }
        if (d.level) sum = sum + part(chords * d.level, d.normal[t]);
    }
    // On the angle seam the two opposite face segments cancel.
    auto surface = [&](Id h) -> const Surface& {
        return bound.faces[bound.loops[bound.half_edges[h].loop].face].surface;
    };
    for (const auto& r : bound.edges) {
        if (r.curve.axis < 5) continue;
        if (shell != none && bound.faces[bound.loops[bound.half_edges[r.forward].loop].face].shell != shell)
            continue;
        const auto& forward = surface(r.forward);
        const auto& back = surface(r.back);
        if (forward.axis < 5 || back.axis < 5 || forward.axis == back.axis) continue;
        const auto k = mold_arc(r.curve, forward), l = mold_arc(r.curve, back);
        sum = sum + arc_contribution(points[r.b], points[r.a], r.curve.face, k, -k.sense, p, quarter)
                  + arc_contribution(points[r.a], points[r.b], r.curve.face, l, l.sense, p, quarter);
    }
    return sum;
}

// Exact tie for rational polyhedra with non-dyadic vertices.
std::optional<Fraction> tetrahedra(const BRep& bound) {
    for (const auto& r : bound.edges)
        if (r.curve.axis >= 5) return {};
    BigInt scale = 1;
    for (const auto& p : bound.exact)
        for (const auto& x : p)
            if ((scale - scale.part_floor(x.d) * x.d).sign()) scale = scale * x.d;
    std::vector<std::array<BigInt,3>> points(bound.exact.size());
    for (Id i = 0; i < points.size(); ++i) {
        for (int j = 0; j < 3; ++j) {
            const auto& x = bound.exact[i][j];
            auto a = x.a;
            if (x.b.sign()) {
                const auto w = x.c.root_floor();
                if ((w*w - x.c).sign()) return {};
                a += x.b * w;
            }
            points[i][j] = a * scale.part_floor(x.d);
        }
    }
    BigInt sum;
    for (const auto& loop : bound.loops) {
        Id h = loop.begin;
        const auto& a = points[bound.half_edges[h].begin];
        do {
            const auto& b = points[bound.half_edges[h].begin];
            h = bound.half_edges[h].next;
            const auto& c = points[bound.half_edges[h].begin];
            for (int t = 0; t < 3; ++t) {
                const int u = (t + 1) % 3, v = (t + 2) % 3;
                sum += a[t] * (b[u] * c[v] - b[v] * c[u]);
            }
        } while (h != loop.begin);
    }
    return Fraction{std::move(sum), scale * scale * scale * 6000000000LL};
}

// Round positive half-width up.
double upper_bound(const BigInt& a, const BigInt& d) {
    if (!a.sign()) return 0;
    const auto x = round_off(a, d);
    int e;
    const auto m = Coord(std::ldexp(std::frexp(x, &e), 53));
    const auto difference = e < 53 ? a.shift(53 - e) - d * m : a - (d * m).shift(e - 53);
    return difference.sign() > 0 ? std::nextafter(x, INFINITY) : x;
}

} // namespace

double Surd::value() const {
    if (low == high) return low;
    if (!b.sign() || !c.sign()) return round_off(a, d);
    for (std::size_t p = 96; ; p *= 2) {
        const auto t = numerator(*this, p);
        const auto denominator = d.shift(p);
        const auto l = round_off(t.low, denominator), h = round_off(t.high, denominator);
        if (l == h && std::signbit(l) == std::signbit(h)) return l;
    }
}

namespace detail {
bool mold_cavity(const BRep& bound, Id shell) {
    for (std::size_t p = 96; p <= 3072; p *= 2) {
        const auto sign = mold_flux(bound,p,shell);
        if (sign.high.sign() < 0) return true;
        if (sign.low.sign() > 0) return false;
    }
    throw std::logic_error("shell without decidable orientation");
}
std::pair<Fraction,Fraction> mold_bounds(const BRep& bound, std::size_t p) {
    auto b = mold_flux(bound, p);
    auto d = BigInt(6000000000LL).shift(2 * p);
    return {Fraction{std::move(b.low), d}, Fraction{std::move(b.high), std::move(d)}};
}

std::pair<Fraction,Fraction> volume_bounds(const BRep& bound, std::size_t p) {
    auto b = flux(bound, p);
    auto d = BigInt(2000000000).shift(2 * p);
    return {Fraction{std::move(b.low), d}, Fraction{std::move(b.high), std::move(d)}};
}
}

Fraction integral(const BRep& bound) {
    for (std::size_t p = 96; p <= 3072; p *= 2) {
        auto [lower,upper] = detail::volume_bounds(bound, p);
        const auto width = upper.numerator - lower.numerator;
        if (!width.sign()) return lower;
        const auto l = lower.value(), h = upper.value();
        if (l == h) return {{}, {}, h, upper_bound(width, lower.denominator * 2)};
    }
    throw std::runtime_error("rounding of the volume undecided after 3072 fraction bits");
}

Fraction mold_volume(const BRep& bound) {
    for (std::size_t p = 96; p <= 3072; p *= 2) {
        auto [lower,upper] = detail::mold_bounds(bound, p);
        const auto width = upper.numerator - lower.numerator;
        if (!width.sign()) return lower;
        const auto l = lower.value(), h = upper.value();
        if (l == h) return {{}, {}, h, upper_bound(width, lower.denominator * 2)};
        if (p == 192) {
            if (auto exact = tetrahedra(bound)) return *exact;
        }
    }
    throw std::runtime_error("rounding of the mold volume undecided after 3072 fraction bits");
}

} // namespace wkern
