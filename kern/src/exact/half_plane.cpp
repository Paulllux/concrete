// Exact geometry in the half-plane (r, t): lazy exact numbers, pieces, booleans, offsets and draft.
#include "exact/half_plane.h"
#include "veelterm.h"
#include <algorithm>
#include <cmath>
#include <functional>
#include <limits>
#include <map>
#include <optional>
#include <stdexcept>
#include <unordered_map>
#include "core/libm.h"

namespace wkern::face_exact {
namespace ah = algebra::volume;
using Z = algebra::BigInt;

struct Node {
    enum Op : unsigned char { could, plus, min, mul, part, root } op = could;
    Q q;
    std::shared_ptr<const Node> a, b;
    mutable std::size_t bits = 0;
    mutable ah::Series g;
    mutable bool window = false;
    mutable double lo = 0, hi = 0;
    mutable std::shared_ptr<const algebra::Real> exact;
    mutable signed char tk = 2;      // the sign, once proven outside the double window (2 = unknown)
};

namespace {
std::shared_ptr<const Node> could(const Q& q) {
    auto k = std::make_shared<Node>();
    k->q = q;
    return k;
}
const std::shared_ptr<const Node>& zero() {
    static thread_local const auto z = could(Q(0));
    return z;
}

// Shared nodes: the same operation on the same children gives the same node. A live node keeps its children
// alive, so a key with the addresses of live children is unambiguous.
struct Key {
    int op; const Node* a; const Node* b;
    bool operator==(const Key& o) const { return op == o.op && a == o.a && b == o.b; }
};
struct Hash {
    std::size_t operator()(const Key& s) const {
        return std::hash<const void*>()(s.a)*1000003u ^ std::hash<const void*>()(s.b)*31u ^ std::size_t(s.op);
    }
};
std::unordered_map<Key,std::weak_ptr<const Node>,Hash>& table() {
    static thread_local std::unordered_map<Key,std::weak_ptr<const Node>,Hash> t;
    return t;
}
Ex node(Node::Op op, Ex a, Ex b = Ex()) {
    if ((op == Node::plus || op == Node::mul) && b.k.get() < a.k.get()) std::swap(a,b);
    auto& t = table();
    const Key s{int(op),a.k.get(),b.k.get()};
    auto i = t.find(s);
    if (i != t.end())
        if (auto p = i->second.lock()) return Ex(std::move(p));
    if (t.size() > (1u << 20)) {
        for (auto j = t.begin(); j != t.end();) j = j->second.expired() ? t.erase(j) : std::next(j);
    }
    auto k = std::make_shared<Node>();
    k->op = op; k->a = a.k; k->b = op == Node::root ? nullptr : b.k;
    t[s] = k;
    return Ex(std::shared_ptr<const Node>(k));
}

// One Newton step after a start value with half the bits. The result is the floor or ceiling of the root. Only
// the outermost step must round.
Z newton(const Z& n) {
    if (n.bits() <= 64) return n.root_floor();
    const std::size_t k = (n.bits()-1)/4;
    const Z r = newton(n.right_floor(2*k));
    return r.shift(k-1) + n.right_floor(k+1)/r;
}

ah::Series::Band root_band(const ah::Series::Band& c, std::size_t bits) {
    if (c.h.sign() < 0) throw std::logic_error("root of a negative number");
    // Newton gives floor or ceiling; the loops below make the bounds correct even without that claim: a =
    // floor(root(l)) and b = ceiling(root(h)).
    const Z h = c.h.shift(bits);
    Z b = newton(h);
    while (b.sign() > 0 && compare((b-1)*(b-1),h) >= 0) b = b-1;
    while (compare(b*b,h) < 0) b = b+1;
    Z a(0);
    if (c.l.sign() > 0) {
        const Z l = c.l.shift(bits);
        a = compare(c.l,c.h) ? newton(l) : b;
        while (a.sign() > 0 && compare(a*a,l) > 0) a = a-1;
        while (compare((a+1)*(a+1),l) <= 0) a = a+1;
    }
    return {std::move(a),std::move(b)};
}

ah::Series series(const Q& q, std::size_t bits) {
    ah::Series b{bits,{ah::Series::Band{Z(0),Z(0)}}};
    return b.constant(ah::Bounds{q.t,q.t,q.n});
}
const ah::Series& value(const Node& k, std::size_t bits) {
    if (k.bits == bits) return k.g;
    ah::Series x;
    switch (k.op) {
    case Node::could: x = series(k.q,bits); break;
    case Node::plus: x = value(*k.a,bits) + value(*k.b,bits); break;
    case Node::min: x = value(*k.a,bits) - value(*k.b,bits); break;
    case Node::mul: x = value(*k.a,bits) * value(*k.b,bits); break;
    case Node::part: {
        const auto& n = value(*k.b,bits);
        if (n.c[0].l.sign() <= 0 && n.c[0].h.sign() >= 0) throw Undetermined{};
        x = value(*k.a,bits) / n;
        break;
    }
    case Node::root:
        x = {bits,{root_band(value(*k.a,bits).c[0],bits)}};
        break;
    }
    k.g = std::move(x);
    k.bits = bits;
    return k.g;
}

// x = A/B with A and B algebraic integers. All conjugates are at most 2^u and 2^v in absolute value. Only query
// this for an undecided subgraph.
constexpr std::size_t limit = 8192;
struct Height { std::size_t u, v; };
Height sheet(const Q& q) {
    return {q.t.bits(),q.n.bits() == 1 ? 0 : q.n.bits()};
}
struct Factors { const Node* x; const Q* q; };
Factors factors(const Node& k) {
    if (k.op == Node::mul) {
        if (k.a->op == Node::could) return {k.b.get(),&k.a->q};
        if (k.b->op == Node::could) return {k.a.get(),&k.b->q};
    }
    return {&k,nullptr};
}
struct Separation {
    std::unordered_map<const Node*,Height> handled;
    std::vector<const Q*> radicands;
    unsigned roots = 0;

    void count_root(const Node& radicand) {
        if (radicand.op == Node::could) {
            for (const Q* q : radicands) if (!compare(*q,radicand.q)) return;
            radicands.push_back(&radicand.q);
        }
        if (++roots > 15) throw Undetermined{};
    }

    Height determine(const Node& k) {
        if (k.op == Node::could) return sheet(k.q);
        // Simplify only for the bound. (±q√c)² and x·q - x·q are rational and bring no root into the number
        // field.
        if (k.op == Node::mul && k.a == k.b) {
            const Node* y = k.a.get();
            if (y->op == Node::min && y->a->op == Node::could && !y->a->q.sign()) y = y->b.get();
            const auto [w,q] = factors(*y);
            if (w->op == Node::root && w->a->op == Node::could)
                return sheet(q ? (*q)*(*q)*w->a->q : w->a->q);
        }
        if (k.op == Node::min) {
            const auto a = factors(*k.a), b = factors(*k.b);
            if (a.x == b.x && a.q && b.q && !compare(*a.q,*b.q)) return {0,0};
        }
        const auto a = height(*k.a);
        if (k.op == Node::root) {
            count_root(*k.a);
            // C = B√x is integral (C² = AB). Choose C/B or, if x is nonzero, A/C.
            const auto m = (a.u+a.v+1)/2;
            return {std::min(a.u,m),std::min(a.v,m)};
        }
        const auto b = height(*k.b);
        if (k.op == Node::mul) return {a.u+b.u,a.v+b.v};
        if (k.op == Node::part) return {a.u+b.v,a.v+b.u};
        return {1+std::max(a.u+b.v,b.u+a.v),a.v+b.v};
    }
    Height height(const Node& k) {
        if (auto i = handled.find(&k); i != handled.end()) return i->second;
        const auto h = determine(k);
        if (h.u > limit || h.v > limit) throw Undetermined{};
        handled.emplace(&k,h);
        return h;
    }
    std::size_t bound(const Node& k) {
        const auto h = height(k);
        // The norm of A is an integer. If A != 0, then |x| >= 2^(-bound).
        return ((std::size_t(1)<<roots)-1)*h.u + h.v;
    }
};

const algebra::Real& exact(const Node& k) {
    if (!k.exact) {
        algebra::Real r;
        switch (k.op) {
        case Node::could: r = algebra::Real(k.q); break;
        case Node::plus: r = exact(*k.a) + exact(*k.b); break;
        case Node::min: r = exact(*k.a) - exact(*k.b); break;
        case Node::mul: r = exact(*k.a) * exact(*k.b); break;
        case Node::part: r = exact(*k.a) / exact(*k.b); break;
        case Node::root: r = algebra::square_root(exact(*k.a)); break;
        }
        k.exact = std::make_shared<const algebra::Real>(std::move(r));
    }
    return *k.exact;
}
constexpr double INFINITE = std::numeric_limits<double>::infinity();
void window(const Node& k) {
    if (k.window) return;
    if (k.op == Node::could) {
        const double v = k.q.value();
        k.lo = std::nextafter(std::nextafter(v,-INFINITE),-INFINITE);
        k.hi = std::nextafter(std::nextafter(v,INFINITE),INFINITE);
    } else {
        try {
            const auto& c = value(k,96).c[0];
            const Z n = Z(1).shift(96);
            k.lo = std::nextafter(std::nextafter(algebra::round_off(c.l,n),-INFINITE),-INFINITE);
            k.hi = std::nextafter(std::nextafter(algebra::round_off(c.h,n),INFINITE),INFINITE);
        } catch (Undetermined&) { k.lo = -INFINITE; k.hi = INFINITE; }
    }
    k.window = true;
}
} // namespace

Ex::Ex() : k(zero()) {}
Ex::Ex(const Q& q) : k(could(q)) {}
Ex::Ex(long long n) : k(could(Q(n))) {}
const Q* Ex::rational() const { return k->op == Node::could ? &k->q : nullptr; }

Ex operator+(const Ex& a, const Ex& b) {
    const Q *x = a.rational(), *y = b.rational();
    if (x && y) return Ex(*x + *y);
    if (x && !x->sign()) return b;
    if (y && !y->sign()) return a;
    return node(Node::plus,a,b);
}
Ex operator-(const Ex& a, const Ex& b) {
    if (a.k == b.k) return Ex();
    const Q *x = a.rational(), *y = b.rational();
    if (x && y) return Ex(*x - *y);
    if (y && !y->sign()) return a;
    return node(Node::min,a,b);
}
Ex operator-(const Ex& a) { return Ex() - a; }
Ex operator*(const Ex& a, const Ex& b) {
    const Q *x = a.rational(), *y = b.rational();
    if (x && y) return Ex(*x * *y);
    if ((x && !x->sign()) || (y && !y->sign())) return Ex();
    if (x && !compare(*x,Q(1))) return b;
    if (y && !compare(*y,Q(1))) return a;
    return node(Node::mul,a,b);
}
Ex operator/(const Ex& a, const Ex& b) {
    const Q *x = a.rational(), *y = b.rational();
    if (y && !y->sign()) throw std::domain_error("division by zero");
    if (x && y) return Ex(*x / *y);
    if (x && !x->sign()) return Ex();
    if (y && !compare(*y,Q(1))) return a;
    if (a.k == b.k) return Ex(1);
    return node(Node::part,a,b);
}
Ex root(const Ex& a) {
    if (const Q* x = a.rational()) {
        if (x->sign() < 0) throw std::domain_error("root of a negative number");
        if (!x->sign()) return Ex();
        const Z t = x->t.root_floor(), n = x->n.root_floor();
        if (!compare(t*t,x->t) && !compare(n*n,x->n)) return Ex(Q(t,n));
    }
    return node(Node::root,a);
}
namespace {
// Speculative decision: inside a Without block a sign query that needs the exact fallback throws Speculative
// instead of computing exactly. Whoever catches it decides in another proven way.
struct Speculative {};
thread_local int speculation = 0;
struct Without {
    Without() { ++speculation; }
    ~Without() { --speculation; }
    Without(const Without&) = delete;
    Without& operator=(const Without&) = delete;
};
template<class F> auto fast(F f) -> std::optional<decltype(f())> {
    Without z;
    try { return f(); } catch (Speculative&) { return std::nullopt; }
}
// The sign of "c() ? yes() : no()". If the case choice c can only be decided exactly and yes and no (each
// exact) give the same sign, that is the answer, whatever c is; otherwise c is decided exactly after all. This
// pays off where both formulas give the same value on the boundary of c: an equality in c then needs no proof.
template<class C, class J, class N> int case_(C c, J yes, N no) {
    if (auto b = fast(c)) return *b ? yes() : no();
    const int a = yes(), n = no();
    if (a == n) return a;
    return c() ? a : n;
}
}
int sign(const Ex& x) {
    const Node& k = *x.k;
    if (k.op == Node::could) return k.q.sign();
    window(k);
    if (k.lo > 0) return 1;
    if (k.hi < 0) return -1;
    if (k.tk != 2) return k.tk;
    std::optional<std::size_t> bound;
    for (std::size_t b = 192;;) {
        try {
            const auto& c = value(k,b).c[0];
            if (c.l.sign() > 0) return k.tk = 1;
            if (c.h.sign() < 0) return k.tk = -1;
            const auto loss = std::max(c.l.bits(),c.h.bits());
            if (!loss) return k.tk = 0;
            if (!bound) bound = Separation{}.bound(k);
            // Both ends strictly inside (-2^-bound, 2^-bound).
            if (b >= *bound && loss <= b-*bound) return k.tk = 0;
            if (*bound <= limit && b < limit) {
                // The loss can change. The estimate only chooses the next precision.
                b = std::min(limit,std::max(2*b,*bound+loss+16));
                continue;
            }
        } catch (Undetermined&) {}
        if (b >= 768) break;
        b = 768;
    }
    if (speculation) throw Speculative{};
    return k.tk = (signed char)algebra::compare(exact(k),algebra::Real(0));
}
namespace {
// A sign fixed by the construction (a theorem about the construction, not about the numbers), e.g. that a
// fillet arc touches the adjacent piece. It is stored at the node: the same expression (shared nodes) is
// decided later without an exact proof. The table of shared nodes holds only weak references, so the last nodes
// are kept alive here. If one drops out, only the usual (exact) proof follows again. A claim that contradicts
// the proven double window is an error in the construction.
void known_sign(const Ex& e, int s) {
    const Node& k = *e.k;
    if (k.op == Node::could) {
        if (k.q.sign() != s) throw std::logic_error("known sign is wrong");
        return;
    }
    window(k);
    if ((k.lo > 0 && s <= 0) || (k.hi < 0 && s >= 0) || (k.tk != 2 && k.tk != s))
        throw std::logic_error("known sign is wrong");
    k.tk = (signed char)s;
    static thread_local std::vector<std::shared_ptr<const Node>> fixed;
    if (fixed.size() >= 4096) fixed.erase(fixed.begin(),fixed.begin() + 2048);
    fixed.push_back(e.k);
}
}
int vgl(const Ex& a, const Ex& b) {
    if (a.k == b.k) return 0;
    const Q *x = a.rational(), *y = b.rational();
    if (x && y) return compare(*x,*y);
    window(*a.k); window(*b.k);
    if (a.k->hi < b.k->lo) return -1;
    if (b.k->hi < a.k->lo) return 1;
    return sign(a - b);
}
// A double with a small relative error. The value is approximated in fixed point: a very small intermediate
// result (a small fraction times a large root) then loses everything at few bits. So refine until the interval
// is relatively narrow (or absolutely negligible, for a value that is zero).
double dbl(const Ex& a) {
    if (const Q* x = a.rational()) return x->value();
    window(*a.k);
    const auto narrow = [](double l, double h) {
        return std::isfinite(l) && std::isfinite(h) && (h - l <= 1e-13*std::max(std::abs(l),std::abs(h)) || h - l <= 1e-25);
    };
    if (narrow(a.k->lo,a.k->hi)) return (a.k->lo + a.k->hi)/2;
    double last = std::numeric_limits<double>::quiet_NaN();
    for (std::size_t b = 192; b <= 6144; b *= 2) {
        try {
            const auto& c = value(*a.k,b).c[0];
            const Z denominator = Z(1).shift(b);
            const double l = algebra::round_off(c.l,denominator), h = algebra::round_off(c.h,denominator);
            last = algebra::round_off(c.l+c.h,Z(1).shift(b+1));
            if (narrow(l,h)) return last;
        } catch (Undetermined&) {}
    }
    if (std::isfinite(last)) return last;
    throw std::logic_error("number cannot be approximated");
}
ah::Series approximate(const Ex& a, std::size_t bits) { return value(*a.k,bits); }

// =========================================================================== pieces
namespace {
Pt operator+(const Pt& a, const Pt& b) { return {a.r+b.r,a.t+b.t}; }
Pt operator-(const Pt& a, const Pt& b) { return {a.r-b.r,a.t-b.t}; }
Pt operator*(const Pt& a, const Ex& k) { return {a.r*k,a.t*k}; }
Pt operator/(const Pt& a, const Ex& k) { return {a.r/k,a.t/k}; }
Pt neg(const Pt& a) { return {-a.r,-a.t}; }
Ex cross(const Pt& a, const Pt& b) { return a.r*b.t - a.t*b.r; }
Ex inw(const Pt& a, const Pt& b) { return a.r*b.r + a.t*b.t; }
Pt left(const Pt& v) { return {-v.t,v.r}; }
bool same(const Pt& a, const Pt& b) { return a.r.k == b.r.k && a.t.k == b.t.k; }
bool equal(const Pt& a, const Pt& b) { return same(a,b) || (!vgl(a.r,b.r) && !vgl(a.t,b.t)); }
int sense(const Piece& s) { return s.ccw ? 1 : -1; }

Piece line(const Pt& p, const Pt& q, const Pt& v) { Piece s; s.p = p; s.q = q; s.v = v; return s; }
Piece line(const Pt& p, const Pt& q) { return line(p,q,q-p); }
Piece arc(const Pt& c, const Ex& R, const Pt& p, const Pt& q, bool ccw) {
    Piece s; s.arc = true; s.c = c; s.R = R; s.p = p; s.q = q; s.ccw = ccw; return s;
}
Piece reversed(const Piece& s) {
    Piece x = s;
    std::swap(x.p,x.q);
    if (s.arc) x.ccw = !s.ccw; else x.v = neg(s.v);
    return x;
}

// Half of the direction u, measured from a in turning sense z: 0 = [0, pi), 1 = [pi, 2 pi).
int half(const Pt& a, const Pt& u, int z) {
    const int k = z*sign(cross(a,u));
    if (k > 0) return 0;
    if (k < 0) return 1;
    return sign(inw(a,u)) > 0 ? 0 : 1;
}
// Angle of u1 against u2, both measured from a in turning sense z.
int vgl_angle(const Pt& a, const Pt& u1, const Pt& u2, int z) {
    const int h1 = half(a,u1,z), h2 = half(a,u2,z);
    if (h1 != h2) return h1 < h2 ? -1 : 1;
    return -z*sign(cross(u1,u2));
}
// Tangent at the start and end point (not normalized).
Pt touch_p(const Piece& s) {
    if (!s.arc) return s.v;
    const Pt u = left(s.p - s.c);
    return s.ccw ? u : neg(u);
}
Pt touch_q(const Piece& s) {
    if (!s.arc) return s.v;
    const Pt u = left(s.q - s.c);
    return s.ccw ? u : neg(u);
}
// x on the surface of s: does x lie on the closed piece?
bool on_piece(const Piece& s, const Pt& x) {
    if (same(x,s.p) || same(x,s.q)) return true;
    if (!s.arc) {
        const Ex k = inw(x - s.p,s.v);
        return sign(k) >= 0 && vgl(k,inw(s.q - s.p,s.v)) <= 0;
    }
    return vgl_angle(s.p - s.c,x - s.c,s.q - s.c,sense(s)) <= 0;
}
int order(const Piece& s, const Pt& x, const Pt& y) {
    if (!s.arc) return vgl(inw(x - s.p,s.v),inw(y - s.p,s.v));
    return vgl_angle(s.p - s.c,x - s.c,y - s.c,sense(s));
}
Pt sample_point(const Piece& s, const Pt& a, const Pt& b) {
    if (!s.arc) return {(a.r+b.r)/Ex(2),(a.t+b.t)/Ex(2)};
    const Pt u = a - s.c, w = b - s.c;
    const int z = sense(s), k = z*sign(cross(u,w));
    Pt m;
    if (k > 0) m = u + w;
    else if (k < 0) m = neg(u + w);
    else m = z > 0 ? left(u) : neg(left(u));
    return s.c + m*(s.R/root(inw(m,m)));
}
bool same_surface(const Piece& a, const Piece& b) {
    if (a.arc != b.arc) return false;
    if (a.arc) return equal(a.c,b.c) && !vgl(a.R,b.R);
    return !sign(cross(a.v,b.v)) && !sign(cross(b.p - a.p,a.v));
}

void cut(const Piece& a, const Piece& b, std::vector<Pt>& out) {
    if (!a.arc && !b.arc) {
        const Ex den = cross(a.v,b.v);
        if (!sign(den)) return;      // parallel; coincident is handled elsewhere
        const Ex s = cross(b.p - a.p,b.v)/den;
        const Pt x = a.p + a.v*s;
        if (on_piece(a,x) && on_piece(b,x)) out.push_back(x);
        return;
    }
    if (a.arc && b.arc) {
        const Pt w = b.c - a.c;
        const Ex dd = inw(w,w);
        if (!sign(dd)) return;
        const Ex al = (a.R*a.R - b.R*b.R + dd)/(Ex(2)*dd);
        const Ex h2 = a.R*a.R/dd - al*al;
        const int sh = sign(h2);
        if (sh < 0) return;
        const Pt m = a.c + w*al;
        std::vector<Pt> k;
        if (!sh) k.push_back(m);
        else {
            const Pt l = left(w)*root(h2);
            k.push_back(m + l); k.push_back(m - l);
        }
        for (const auto& x : k) if (on_piece(a,x) && on_piece(b,x)) out.push_back(x);
        return;
    }
    const Piece& l = a.arc ? b : a;
    const Piece& c = a.arc ? a : b;
    const Pt f = l.p - c.c;
    const Ex A = inw(l.v,l.v), B = inw(l.v,f), C = inw(f,f) - c.R*c.R;
    const Ex D = B*B - A*C;
    const int sd = sign(D);
    if (sd < 0) return;
    std::vector<Ex> ss;
    if (!sd) ss.push_back(-B/A);
    else {
        const Ex w = root(D);
        ss.push_back((-B-w)/A); ss.push_back((-B+w)/A);
    }
    for (const auto& s : ss) {
        const Pt x = l.p + l.v*s;
        if (on_piece(l,x) && on_piece(c,x)) out.push_back(x);
    }
}

// sign(distance(x, s) - d) for the closed piece s. 'known' is an end point of s whose distance to x is exactly
// d (not checked again).
int distance_sign(const Pt& x, const Piece& s, const Ex& d, const Pt* known) {
    const Ex d2 = d*d;
    auto end = [&](const Pt& e) { return known && same(*known,e) ? 0 : vgl(inw(x - e,x - e),d2); };
    // On the boundary between two cases both formulas give the same distance: if the foot of x falls exactly on
    // an end point of the segment, or x lies on the ray through an end point of the arc, the distance to the
    // surface is the distance to that end point. So case_() may skip the case choice when both give the same
    // sign.
    if (!s.arc) {
        const Pt w = x - s.p;
        const Ex k = inw(w,s.v);
        const auto perpendicular = [&] { const Ex kr = cross(s.v,w); return vgl(kr*kr,d2*inw(s.v,s.v)); };
        return case_([&] { return sign(k) <= 0; }, [&] { return end(s.p); }, [&] {
            return case_([&] { return vgl(k,inw(s.q - s.p,s.v)) >= 0; }, [&] { return end(s.q); }, perpendicular);
        });
    }
    const Pt u = x - s.c;
    const Ex uu = inw(u,u);
    if (!sign(uu)) return vgl(s.R,d);
    const auto radial = [&] {
        const Ex b = s.R + d;
        const int s1 = vgl(uu,b*b);
        if (s1 >= 0) return s1;
        const Ex o = s.R - d;
        if (sign(o) <= 0) return -1;
        return vgl(o*o,uu);
    };
    return case_([&] { return vgl_angle(s.p - s.c,u,s.q - s.c,sense(s)) <= 0; }, radial,
                 [&] { return std::min(end(s.p),end(s.q)); });
}

// Ray from x in direction +r: does it cross the piece (half-open rule in t)?
int crossings(const Piece& s, const Pt& x) {
    auto segment = [&](const Pt& p, const Pt& q) {
        const bool a = sign(p.t - x.t) > 0, b = sign(q.t - x.t) > 0;
        if (a == b) return 0;
        const int n = sign(cross(q - p,x - p));
        if (!n) throw std::logic_error("sample on an edge");
        return n*(b ? 1 : -1) > 0 ? 1 : 0;
    };
    if (!s.arc) return segment(s.p,s.q);
    // into pieces that are monotone in t
    std::vector<Pt> clip{s.p};
    std::vector<Pt> utmost;
    for (int k : {1,-1}) {
        const Pt e{s.c.r,s.c.t + s.R*Ex(k)};
        if (!equal(e,s.p) && !equal(e,s.q) && on_piece(s,e)) utmost.push_back(e);
    }
    if (utmost.size() == 2 && order(s,utmost[1],utmost[0]) < 0) std::swap(utmost[0],utmost[1]);
    for (auto& e : utmost) clip.push_back(e);
    clip.push_back(s.q);
    int n = 0;
    for (std::size_t i = 0; i+1 < clip.size(); ++i) {
        const Pt &a = clip[i], &b = clip[i+1];
        const bool ba = sign(a.t - x.t) > 0, bb = sign(b.t - x.t) > 0;
        if (ba == bb) continue;
        int flank = sign(a.r - s.c.r);
        if (!flank) flank = sign(b.r - s.c.r);
        if (!flank) flank = (sign(a.t - b.t) > 0) == s.ccw ? -1 : 1;
        const Ex D = s.R*s.R - (x.t - s.c.t)*(x.t - s.c.t);
        const Ex w = x.r - s.c.r;
        bool right;
        if (flank > 0) right = sign(w) < 0 || vgl(D,w*w) > 0;
        else right = sign(w) < 0 && vgl(D,w*w) < 0;
        if (right) ++n;
    }
    return n;
}
bool inner(const Region& g, const Pt& x) {
    int n = 0;
    for (const auto& c : g) for (const auto& s : c) n += crossings(s,x);
    return n % 2;
}

// =========================================================================== compose
struct Pred {
    enum OpKind { region, distance, right } kind = region;
    Region g;
    std::vector<Piece> opw;
    Ex d;
};
struct Cand {
    Piece s;
    int pred = 0;
    std::vector<int> own;        // generators of which this piece is the level line
    std::vector<int> skip;    // candidates with a known touch point in a shared end point
    bool sector = false;           // circle around a vertex: check owners
    Pt mid;
};
struct Frame { double r0, r1, t0, t1; };
Frame frame(const Piece& s) {
    auto v = [](const Ex& e) { return dbl(e); };
    if (s.arc) {
        const double r = v(s.R), cr = v(s.c.r), ct = v(s.c.t);
        return {cr-r,cr+r,ct-r,ct+r};
    }
    const double a = v(s.p.r), b = v(s.q.r), c = v(s.p.t), e = v(s.q.t);
    return {std::min(a,b),std::max(a,b),std::min(c,e),std::max(c,e)};
}

using Shape = std::function<bool(const std::vector<bool>&)>;

Region compose(const std::vector<Pred>& preds, std::vector<Cand> cand, const Shape& f) {
    // the axis as candidate of every right-hand predicate
    double tmin = 0, tmax = 0, scale = 1;
    bool first = true;
    for (const auto& k : cand) {
        const Frame b = frame(k.s);
        if (first) { tmin = b.t0; tmax = b.t1; first = false; }
        tmin = std::min(tmin,b.t0); tmax = std::max(tmax,b.t1);
        scale = std::max({scale,std::abs(b.r0),std::abs(b.r1),std::abs(b.t0),std::abs(b.t1)});
    }
    for (int i = 0; i < int(preds.size()); ++i)
        if (preds[i].kind == Pred::right) {
            Cand k;
            k.s = line({Ex(),Ex((long long)std::ceil(tmax)+1)},{Ex(),Ex((long long)std::floor(tmin)-1)},{Ex(),Ex(-1)});
            k.pred = i;
            cand.push_back(k);
        }
    const double tol = 1e-9*scale;
    const int n = int(cand.size());

    // surfaces
    std::vector<int> surface(n);
    std::vector<int> surface_rep;
    for (int i = 0; i < n; ++i) {
        surface[i] = -1;
        for (int j : surface_rep) {
            const Piece &a = cand[i].s, &b = cand[j].s;
            if (a.arc != b.arc) continue;
            if (a.arc) {
                if (std::abs(dbl(a.R)-dbl(b.R)) > tol || std::abs(dbl(a.c.r)-dbl(b.c.r)) > tol ||
                    std::abs(dbl(a.c.t)-dbl(b.c.t)) > tol) continue;
            }
            if (same_surface(a,b)) { surface[i] = surface[j]; break; }
        }
        if (surface[i] < 0) { surface[i] = int(surface_rep.size()); surface_rep.push_back(i); }
    }
    // vertices
    struct HP { Pt x; double r, t; };
    std::vector<HP> hp;
    auto vertex = [&](const Pt& x) {
        for (int i = 0; i < int(hp.size()); ++i) if (same(hp[i].x,x)) return i;
        const double r = dbl(x.r), t = dbl(x.t);
        for (int i = 0; i < int(hp.size()); ++i) {
            if (std::abs(hp[i].r - r) > tol || std::abs(hp[i].t - t) > tol) continue;
            if (equal(hp[i].x,x)) return i;
        }
        hp.push_back({x,r,t});
        return int(hp.size())-1;
    };
    std::vector<std::vector<int>> op(n);
    std::vector<Frame> kd(n);
    for (int i = 0; i < n; ++i) {
        kd[i] = frame(cand[i].s);
        op[i].push_back(vertex(cand[i].s.p));
        op[i].push_back(vertex(cand[i].s.q));
    }
    for (int i = 0; i < n; ++i)
        for (int j = i+1; j < n; ++j) {
            const Cand &a = cand[i], &b = cand[j];
            if (kd[i].r1 < kd[j].r0 - tol || kd[j].r1 < kd[i].r0 - tol ||
                kd[i].t1 < kd[j].t0 - tol || kd[j].t1 < kd[i].t0 - tol) continue;
            if (a.pred == b.pred && preds[a.pred].kind != Pred::distance) continue;
            if (std::find(a.skip.begin(),a.skip.end(),j) != a.skip.end() ||
                std::find(b.skip.begin(),b.skip.end(),i) != b.skip.end()) continue;
            if (surface[i] == surface[j]) {
                for (const Pt* x : {&b.s.p,&b.s.q}) if (on_piece(a.s,*x)) op[i].push_back(vertex(*x));
                for (const Pt* x : {&a.s.p,&a.s.q}) if (on_piece(b.s,*x)) op[j].push_back(vertex(*x));
                continue;
            }
            std::vector<Pt> x;
            cut(a.s,b.s,x);
            for (const auto& p : x) {
                const int h = vertex(p);
                op[i].push_back(h); op[j].push_back(h);
            }
        }
    // parts
    struct Part { int cand, a, b; Pt mon; };
    std::vector<Part> parts;
    for (int i = 0; i < n; ++i) {
        auto& v = op[i];
        const Piece& s = cand[i].s;
        // The own end points are the extremes of the piece, and for the rest use their own expressions s.p and
        // s.q: the representative of the vertex can be another expression of the same point, and then every
        // comparison needs an exact proof of an equality.
        const int ip = v[0], iq = v[1];
        const auto pt = [&](int h) -> const Pt& { return h == ip ? s.p : h == iq ? s.q : hp[h].x; };
        std::stable_sort(v.begin(),v.end());
        v.erase(std::unique(v.begin(),v.end()),v.end());
        std::stable_sort(v.begin(),v.end(),[&](int a, int b) {
            if (a == b) return false;
            if (ip != iq) {
                if (a == ip || b == iq) return true;
                if (b == ip || a == iq) return false;
            }
            return order(s,pt(a),pt(b)) < 0;
        });
        for (std::size_t k = 0; k+1 < v.size(); ++k)
            parts.push_back({i,v[k],v[k+1],sample_point(s,pt(v[k]),pt(v[k+1]))});
    }
    // groups of coincident parts
    std::map<std::tuple<int,int,int>,std::vector<std::vector<int>>> groups;
    for (int i = 0; i < int(parts.size()); ++i) {
        const auto& d = parts[i];
        auto& list = groups[{surface[d.cand],std::min(d.a,d.b),std::max(d.a,d.b)}];
        bool placed = false;
        for (auto& g : list) {
            const Part& r = parts[g[0]];
            const Piece& rs = cand[r.cand].s;
            if (rs.arc) {
                Piece x = arc(rs.c,rs.R,hp[r.a].x,hp[r.b].x,rs.ccw);
                if (!on_piece(x,d.mon)) continue;
            }
            g.push_back(i); placed = true; break;
        }
        if (!placed) list.push_back({i});
    }
    // classify
    struct LocalEdge { Piece s; int a, b, surface; };
    std::vector<LocalEdge> edges;
    std::vector<bool> L(preds.size()), R(preds.size());
    for (const auto& [key,list] : groups)
        for (const auto& g : list) {
            const Part& r = parts[g[0]];
            for (int p = 0; p < int(preds.size()); ++p) {
                std::vector<int> members;
                for (int i : g) if (cand[parts[i].cand].pred == p) members.push_back(i);
                if (members.empty()) {
                    bool m = false;
                    const Pred& P = preds[p];
                    if (P.kind == Pred::region) m = inner(P.g,r.mon);
                    else if (P.kind == Pred::right) m = sign(r.mon.r) >= 0;
                    else for (const auto& o : P.opw) if (distance_sign(r.mon,o,P.d,nullptr) <= 0) { m = true; break; }
                    L[p] = R[p] = m;
                    continue;
                }
                bool inside = false;
                if (preds[p].kind == Pred::distance) {
                    const Pred& P = preds[p];
                    std::vector<int> own;
                    for (int i : members) {
                        const Cand& k = cand[parts[i].cand];
                        for (int e : k.own) {
                            own.push_back(e);
                            if (k.sector && !inside && distance_sign(r.mon,P.opw[e],P.d,&k.mid) < 0) inside = true;
                        }
                    }
                    for (int e = 0; e < int(P.opw.size()) && !inside; ++e)
                        if (std::find(own.begin(),own.end(),e) == own.end() &&
                            distance_sign(r.mon,P.opw[e],P.d,nullptr) < 0) inside = true;
                }
                if (inside) { L[p] = R[p] = true; continue; }
                bool plus = false, min = false;
                for (int i : members) (parts[i].a == r.a ? plus : min) = true;
                if (plus && min) { L[p] = R[p] = true; continue; }
                L[p] = plus; R[p] = min;
            }
            const bool l = f(L), rr = f(R);
            if (l == rr) continue;
            const Piece& ks = cand[r.cand].s;
            Piece s;
            if (ks.arc) s = arc(ks.c,ks.R,hp[r.a].x,hp[r.b].x,ks.ccw);
            else s = line(hp[r.a].x,hp[r.b].x,ks.v);
            if (l) edges.push_back({s,r.a,r.b,surface[r.cand]});
            else edges.push_back({reversed(s),r.b,r.a,surface[r.cand]});
        }
    // chain
    Region out;
    std::vector<bool> used(edges.size());
    for (std::size_t s0 = 0; s0 < edges.size(); ++s0) {
        if (used[s0]) continue;
        std::vector<int> c;
        int k = int(s0);
        for (;;) {
            used[k] = true;
            c.push_back(k);
            const int e = edges[k].b;
            std::vector<int> further;
            for (int j = 0; j < int(edges.size()); ++j)
                if (edges[j].a == e && (j == int(s0) || !used[j])) further.push_back(j);
            if (further.empty()) throw std::runtime_error("open edge");
            int next = further[0];
            if (further.size() > 1) {
                const Pt back = neg(touch_q(edges[k].s));
                for (std::size_t j = 1; j < further.size(); ++j) {
                    const int h = vgl_angle(back,touch_p(edges[further[j]].s),touch_p(edges[next].s),-1);
                    if (!h) throw std::runtime_error("touch point in the edge");
                    if (h < 0) next = further[j];
                }
            }
            if (next == int(s0)) break;
            k = next;
        }
        // merge on the same surface
        std::vector<LocalEdge> z;
        for (int i : c) {
            const LocalEdge& x = edges[i];
            if (!z.empty() && z.back().surface == x.surface && z.back().a != x.b &&
                (!x.s.arc || z.back().s.ccw == x.s.ccw)) {
                z.back().s.q = x.s.q; z.back().b = x.b;
            } else z.push_back(x);
        }
        while (z.size() > 1 && z.back().surface == z.front().surface && z.back().a != z.front().b &&
               (!z.front().s.arc || z.back().s.ccw == z.front().s.ccw) && !(z.size() == 2 && z.front().s.arc)) {
            z.back().s.q = z.front().s.q; z.back().b = z.front().b;
            z.erase(z.begin());
        }
        Cycle cy;
        for (auto& x : z) cy.push_back(x.s);
        out.push_back(std::move(cy));
    }
    return out;
}

// =========================================================================== building blocks Unit normal to
// the left of s at its start and end point.
std::pair<Pt,Pt> normals(const Piece& s) {
    if (!s.arc) {
        const Pt n = left(s.v)/root(inw(s.v,s.v));
        return {n,n};
    }
    const Pt a = (s.p - s.c)/s.R, b = (s.q - s.c)/s.R;
    return s.ccw ? std::pair<Pt,Pt>{neg(a),neg(b)} : std::pair<Pt,Pt>{a,b};
}
struct Chain { std::vector<int> pieces; bool is_closed = false, open_begin = false, open_end = false; };

// Level lines of distance d to the generators on side z (+1 left, -1 right), each oriented with the generator
// on the left.
void level_lines(const Pred& P, const std::vector<Chain>& chains, int z, int pred, std::vector<Cand>& cand) {
    const auto& opw = P.opw;
    const Ex& d = P.d;
    const Ex zd = Ex(z)*d;
    const int m = int(opw.size());
    std::vector<Pt> offp(m), offq(m), np(m), nq(m);
    std::vector<int> off(m,-1);
    for (int g = 0; g < m; ++g) {
        std::tie(np[g],nq[g]) = normals(opw[g]);
        offp[g] = opw[g].p + np[g]*zd;
        offq[g] = opw[g].q + nq[g]*zd;
    }
    // An arc that the shift shrinks to its center (R = d toward the center): the shifted neighbors meet exactly
    // in that center. Give them that point itself, so the equality needs no proof (the expressions differ, with
    // nested roots).
    std::vector<char> degenerate(m,0);
    for (int g = 0; g < m; ++g) {
        const Piece& e = opw[g];
        if (e.arc && ((z == 1) == e.ccw) && !sign(e.R - d)) degenerate[g] = 1;
    }
    // corners: convex corner on side z = sector; smooth transition = the same shifted point
    struct Angle { int e1, e2; bool sector; };
    std::vector<Angle> angles;
    for (const auto& kt : chains) {
        const auto& s = kt.pieces;
        const int ns = int(s.size());
        for (int i = 0; i + (kt.is_closed ? 0 : 1) < ns; ++i) {
            const int e1 = s[i], e2 = s[(i+1) % ns];
            const Pt t1 = touch_q(opw[e1]), t2 = touch_p(opw[e2]);
            const int kk = sign(cross(t1,t2)), ip = sign(inw(t1,t2));
            if (z*kk < 0 || (!kk && ip < 0)) angles.push_back({e1,e2,true});
            else if (!kk && ip > 0) {
                if (degenerate[e2]) offq[e1] = offp[e2] = opw[e2].c;
                else if (degenerate[e1]) offp[e2] = opw[e1].c;
                else offp[e2] = offq[e1];
                angles.push_back({e1,e2,false});
            }
        }
    }
    for (int g = 0; g < m; ++g) {
        const Piece& e = opw[g];
        Cand k;
        k.pred = pred; k.own = {g};
        if (!e.arc) {
            k.s = line(offp[g],offq[g],e.v);
            if (z > 0) k.s = reversed(k.s);
        } else {
            const bool to_middle = (z == 1) == e.ccw;
            const Ex R = to_middle ? e.R - d : e.R + d;
            if (to_middle && sign(R) <= 0) continue;
            k.s = arc(e.c,R,offp[g],offq[g],e.ccw);
            if (e.ccw == to_middle) k.s = reversed(k.s);
        }
        off[g] = int(cand.size());
        cand.push_back(k);
    }
    auto sector = [&](const Pt& v, const Pt& n1, const Pt& n2, std::vector<int> own) {
        Cand k;
        k.pred = pred; k.own = own; k.sector = true; k.mid = v;
        k.s = z < 0 ? arc(v,d,n1,n2,true) : arc(v,d,n2,n1,true);
        const int i = int(cand.size());
        for (int g : own) if (off[g] >= 0) { k.skip.push_back(off[g]); cand[off[g]].skip.push_back(i); }
        cand.push_back(k);
    };
    for (const auto& h : angles) {
        if (h.sector) sector(opw[h.e1].q,offq[h.e1],offp[h.e2],{h.e1,h.e2});
        else if (off[h.e1] >= 0 && off[h.e2] >= 0) {
            cand[off[h.e1]].skip.push_back(off[h.e2]);
            cand[off[h.e2]].skip.push_back(off[h.e1]);
        }
    }
    for (const auto& kt : chains) {
        const auto& s = kt.pieces;
        const int ns = int(s.size());
        for (int i = 0; i < ns; ++i) {
            if (!degenerate[s[i]] || (!kt.is_closed && (i == 0 || i == ns - 1))) continue;
            const int a = s[(i + ns - 1) % ns], b = s[(i + 1) % ns];
            if (opw[a].arc || opw[b].arc || off[a] < 0 || off[b] < 0) continue;
            cand[off[a]].skip.push_back(off[b]);
            cand[off[b]].skip.push_back(off[a]);
        }
    }
    for (const auto& kt : chains) {
        const auto& s = kt.pieces;
        if (!kt.is_closed) {
            const int a = s.front(), b = s.back();
            sector(opw[a].p,opw[a].p - np[a]*zd,offp[a],{a});
            sector(opw[b].q,offq[b],opw[b].q - nq[b]*zd,{b});
        }
    }
}

// A face that borders an opening runs on past the opening: a line over the length L (in units of the largest
// component of v), an arc with its center on the axis up to the axis.
Piece extend(const Piece& s, bool begin, double L) {
    if (!s.arc) {
        const double m = std::max(std::abs(dbl(s.v.r)),std::abs(dbl(s.v.t)));
        const Ex f((long long)std::ceil(L/m) + 1);
        Piece x = s;
        if (begin) x.p = s.p - s.v*f; else x.q = s.q + s.v*f;
        return x;
    }
    const Q* cr = s.c.r.rational();
    if (!cr || cr->sign()) throw std::runtime_error("opening next to an arc off the axis");
    const bool upper = begin != s.ccw;
    const Pt a{Ex(),s.c.t + (upper ? s.R : -s.R)};
    Piece x = s;
    if (begin) { if (!equal(s.p,a)) x.p = a; }
    else if (!equal(s.q,a)) x.q = a;
    return x;
}

// Chains of the pieces that take part (not on the axis and not excluded), in the order of the cycles.
std::vector<Chain> chains(const Region& M, const Choice& along, std::vector<Piece>& opw) {
    std::vector<Chain> out;
    for (std::size_t c = 0; c < M.size(); ++c) {
        const auto& cy = M[c];
        const int n = int(cy.size());
        int start = -1;
        for (int i = 0; i < n; ++i) if (!along[c][i]) { start = i; break; }
        if (start < 0) {
            Chain k; k.is_closed = true;
            for (int i = 0; i < n; ++i) { k.pieces.push_back(int(opw.size())); opw.push_back(cy[i]); }
            out.push_back(k);
            continue;
        }
        Chain k;
        int previous = start;
        for (int j = 1; j <= n; ++j) {
            const int i = (start + j) % n;
            if (along[c][i]) {
                if (k.pieces.empty()) k.open_begin = !on_axis(cy[previous]);
                k.pieces.push_back(int(opw.size())); opw.push_back(cy[i]);
            } else {
                if (!k.pieces.empty()) { k.open_end = !on_axis(cy[i]); out.push_back(k); k = Chain(); }
                previous = i;
            }
        }
        if (!k.pieces.empty()) out.push_back(k);
    }
    return out;
}
Choice not_axis(const Region& M) {
    Choice k(M.size());
    for (std::size_t c = 0; c < M.size(); ++c)
        for (const auto& s : M[c]) k[c].push_back(!on_axis(s));
    return k;
}
void add_region(const Region& g, int pred, std::vector<Cand>& cand) {
    for (const auto& c : g) for (const auto& s : c) { Cand k; k.s = s; k.pred = pred; cand.push_back(k); }
}
// When growing and shrinking, every boundary point of M lies strictly inside the distance zone (distance 0 <
// d): the boundary of M never becomes boundary of the result, and its intersection points with the level lines
// do not change the classification. Only the axis pieces stay, as owner of M along the axis.
void add_axis(const Region& g, int pred, std::vector<Cand>& cand) {
    for (const auto& c : g) for (const auto& s : c) if (on_axis(s)) { Cand k; k.s = s; k.pred = pred; cand.push_back(k); }
}
Region circle_disk(const Pt& c, const Ex& R) {
    const Pt o{c.r,c.t - R}, b{c.r,c.t + R};
    return {{arc(c,R,o,b,true),arc(c,R,b,o,true)}};
}
// Ring sector between the radii R0 < R1, counterclockwise from direction a to direction b (units).
Cycle ring_sector(const Pt& c, const Ex& R0, const Ex& R1, const Pt& a, const Pt& b) {
    const Pt a1 = c + a*R1, b1 = c + b*R1;
    if (!sign(R0)) return {arc(c,R1,a1,b1,true),line(b1,c),line(c,a1)};
    const Pt a0 = c + a*R0, b0 = c + b*R0;
    return {arc(c,R1,a1,b1,true),line(b1,b0),arc(c,R0,b0,a0,false),line(a0,a1)};
}
} // namespace

// =========================================================================== operations
bool on_axis(const Piece& s) {
    if (s.arc) return false;
    const Q *a = s.p.r.rational(), *b = s.q.r.rational();
    return a && b && !a->sign() && !b->sign();
}

Region normal(const Region& g) {
    Region out;
    for (const auto& c0 : g) {
        Cycle c;
        for (const auto& s : c0) {
            if (!c.empty() && c.back().arc == s.arc && same_surface(c.back(),s) &&
                (!s.arc || (c.back().ccw == s.ccw && !equal(c.back().p,s.q)))) {
                c.back().q = s.q;
                continue;
            }
            c.push_back(s);
        }
        while (c.size() > 2 && c.back().arc == c.front().arc && same_surface(c.back(),c.front()) &&
               (!c.front().arc || (c.back().ccw == c.front().ccw && !equal(c.back().p,c.front().q)))) {
            c.front().p = c.back().p;
            c.pop_back();
        }
        for (std::size_t i = 0; i < c.size(); ++i) c[(i+1) % c.size()].p = c[i].q;
        for (auto& s : c) if (!s.arc && on_axis(s)) s.v = {Ex(),Ex(sign(s.q.t - s.p.t))};
        out.push_back(std::move(c));
    }
    return out;
}

Region for_measurement(const Region& g) {
    Region out;
    for (const auto& c : g) {
        Cycle n;
        for (const auto& s : c) {
            const Q* cr = s.c.r.rational();
            if (!s.arc || (cr && !cr->sign())) { n.push_back(s); continue; }
            std::vector<Pt> k;
            for (auto [dr,dt] : {std::pair<int,int>{1,0},{0,1},{-1,0},{0,-1}}) {
                const Pt e{s.c.r + s.R*Ex(dr),s.c.t + s.R*Ex(dt)};
                if (!equal(e,s.p) && !equal(e,s.q) && on_piece(s,e)) k.push_back(e);
            }
            std::stable_sort(k.begin(),k.end(),[&](const Pt& a, const Pt& b) { return order(s,a,b) < 0; });
            Pt p = s.p;
            for (const auto& e : k) { n.push_back(arc(s.c,s.R,p,e,s.ccw)); p = e; }
            n.push_back(arc(s.c,s.R,p,s.q,s.ccw));
        }
        out.push_back(std::move(n));
    }
    return out;
}

Region grow(const Region& M0, const Ex& d) {
    const Region M = normal(M0);
    std::vector<Pred> P(3);
    P[0].g = M;
    P[1].kind = Pred::distance; P[1].d = d;
    P[2].kind = Pred::right;
    const auto kt = chains(M,not_axis(M),P[1].opw);
    std::vector<Cand> cand;
    add_axis(M,0,cand);
    level_lines(P[1],kt,-1,1,cand);
    return compose(P,cand,[](const std::vector<bool>& b) { return (b[0] || b[1]) && b[2]; });
}

Region shrink(const Region& M0, const Ex& d) {
    const Region M = normal(M0);
    std::vector<Pred> P(3);
    P[0].g = M;
    P[1].kind = Pred::distance; P[1].d = d;
    P[2].kind = Pred::right;
    const auto kt = chains(M,not_axis(M),P[1].opw);
    std::vector<Cand> cand;
    add_axis(M,0,cand);
    level_lines(P[1],kt,1,1,cand);
    return compose(P,cand,[](const std::vector<bool>& b) { return b[0] && !b[1] && b[2]; });
}

Region shell(const Region& M0, const Choice& open, const Ex& t, bool outer) {
    const Region M = normal(M0);
    if (M.size() != M0.size()) throw std::logic_error("shell: cycles changed");
    Choice along = not_axis(M);
    for (std::size_t c = 0; c < M.size(); ++c) {
        if (M[c].size() != M0[c].size()) throw std::runtime_error("shell: face in pieces");
        for (std::size_t i = 0; i < M[c].size(); ++i) if (open[c][i]) along[c][i] = false;
    }
    std::vector<Pred> P(3);
    P[0].g = M;
    P[1].kind = Pred::distance; P[1].d = t;
    P[2].kind = Pred::right;
    const auto kt = chains(M,along,P[1].opw);
    // the shifted faces run on to the surface of an opening
    double L = 1;
    for (const auto& cy : M) for (const auto& y : cy) for (const Ex* e : {&y.p.r,&y.p.t,&y.q.r,&y.q.t})
        L = std::max(L,std::abs(dbl(*e)));
    L = 4*(L + dbl(t)) + 4;
    for (const auto& k : kt) {
        if (k.open_begin) P[1].opw[k.pieces.front()] = extend(P[1].opw[k.pieces.front()],true,L);
        if (k.open_end) P[1].opw[k.pieces.back()] = extend(P[1].opw[k.pieces.back()],false,L);
    }
    std::vector<Cand> cand;
    add_region(M,0,cand);
    level_lines(P[1],kt,outer ? -1 : 1,1,cand);
    if (!outer)
        return compose(P,cand,[](const std::vector<bool>& b) { return b[0] && b[1] && b[2]; });
    // outward: bounded by the extended surfaces of the openings
    for (std::size_t c = 0; c < M.size(); ++c)
        for (std::size_t i = 0; i < M[c].size(); ++i) {
            if (!open[c][i]) continue;
            const Piece& s = M[c][i];
            Pred x;
            if (s.arc) {
                if (!s.ccw) throw std::runtime_error("outward shell with a concave opening");
                x.g = circle_disk(s.c,s.R);
            } else {
                // half-plane left of the line, bounded by an ample rectangle
                double m = 1;
                for (const auto& cy : M) for (const auto& y : cy) for (const Ex* e : {&y.p.r,&y.p.t,&y.q.r,&y.q.t})
                    m = std::max(m,std::abs(dbl(*e)));
                const Ex length((long long)(4*(m + dbl(t))) + 4);
                const Pt u = s.v/root(inw(s.v,s.v));
                const Pt a = s.p - u*length, b = s.p + u*length, n = left(u)*length;
                x.g = {{line(a,b,s.v),line(b,b+n),line(b+n,a+n,neg(s.v)),line(a+n,a)}};
            }
            const int pi = int(P.size());
            add_region(x.g,pi,cand);
            P.push_back(std::move(x));
        }
    const int np = int(P.size());
    return compose(P,cand,[np](const std::vector<bool>& b) {
        if (b[0] || !b[1] || !b[2]) return false;
        for (int i = 3; i < np; ++i) if (!b[i]) return false;
        return true;
    });
}

Region thicken(const Region& M0, const Choice& chosen, const Ex& t, int side) {
    const Region M = normal(M0);
    Choice along = not_axis(M);
    for (std::size_t c = 0; c < M.size(); ++c) {
        if (M[c].size() != M0[c].size()) throw std::runtime_error("thicken: face in pieces");
        for (std::size_t i = 0; i < M[c].size(); ++i) along[c][i] = along[c][i] && chosen[c][i];
    }
    std::vector<Piece> opw;
    const auto kt = chains(M,along,opw);
    std::vector<Pred> P(1);
    P[0].kind = Pred::right;
    std::vector<Cand> cand;
    auto prim = [&](Cycle c) {
        Pred x; x.g = {std::move(c)};
        add_region(x.g,int(P.size()),cand);
        P.push_back(std::move(x));
    };
    std::vector<int> sides;
    if (side) sides.push_back(side); else sides = {-1,1};
    for (int z : sides) {
        const Ex zt = Ex(z)*t;
        std::vector<Pt> np(opw.size()), nq(opw.size());
        for (std::size_t g = 0; g < opw.size(); ++g) {
            const Piece& e = opw[g];
            std::tie(np[g],nq[g]) = normals(e);
            if (!e.arc) {
                const Pt o = np[g]*zt;
                if (z > 0) prim({line(e.p,e.q,e.v),line(e.q,e.q+o),line(e.q+o,e.p+o,neg(e.v)),line(e.p+o,e.p)});
                else prim({line(e.p,e.p+o),line(e.p+o,e.q+o,e.v),line(e.q+o,e.q),line(e.q,e.p,neg(e.v))});
                continue;
            }
            const Pt a0 = (e.p - e.c)/e.R, b0 = (e.q - e.c)/e.R;
            const Pt a = e.ccw ? a0 : b0, b = e.ccw ? b0 : a0;
            const bool to_middle = (z == 1) == e.ccw;
            if (!to_middle) { prim(ring_sector(e.c,e.R,e.R + t,a,b)); continue; }
            const Ex R0 = e.R - t;
            const int s = sign(R0);
            if (s > 0) prim(ring_sector(e.c,R0,e.R,a,b));
            else {
                prim(ring_sector(e.c,Ex(),e.R,a,b));
                if (s < 0) prim(ring_sector(e.c,Ex(),t - e.R,neg(a),neg(b)));
            }
        }
        for (const auto& k : kt) {
            const int ns = int(k.pieces.size());
            for (int i = 0; i + (k.is_closed ? 0 : 1) < ns; ++i) {
                const int e1 = k.pieces[i], e2 = k.pieces[(i+1) % ns];
                const Pt t1 = touch_q(opw[e1]), t2 = touch_p(opw[e2]);
                const int kk = sign(cross(t1,t2));
                if (z*kk < 0 || (!kk && sign(inw(t1,t2)) < 0)) {
                    const Pt n1 = nq[e1]*Ex(z), n2 = np[e2]*Ex(z);
                    prim(z < 0 ? ring_sector(opw[e1].q,Ex(),t,n1,n2) : ring_sector(opw[e1].q,Ex(),t,n2,n1));
                }
            }
        }
    }
    const int np = int(P.size());
    return compose(P,cand,[np](const std::vector<bool>& b) {
        if (!b[0]) return false;
        for (int i = 1; i < np; ++i) if (b[i]) return true;
        return false;
    });
}

// =========================================================================== basic shapes
Region cylinder(const Ex& t0, const Ex& t1, const Ex& r) { return frustum(t0,t1,r,r); }
Region frustum(const Ex& t0, const Ex& t1, const Ex& r0, const Ex& r1) {
    const Pt a{Ex(),t0}, b{r0,t0}, c{r1,t1}, d{Ex(),t1};
    Cycle cy{line(d,a,{Ex(),Ex(-1)})};
    if (sign(r0)) cy.push_back(line(a,b,{Ex(1),Ex()}));
    cy.push_back(line(sign(r0) ? b : a,sign(r1) ? c : d));
    if (sign(r1)) cy.push_back(line(c,d,{Ex(-1),Ex()}));
    return {cy};
}
Region sphere_disk(const Ex& c, const Ex& R) {
    const Pt o{Ex(),c - R}, b{Ex(),c + R};
    return {{line(b,o,{Ex(),Ex(-1)}),arc({Ex(),c},R,o,b,true)}};
}
Region circle_region(const Pt& c, const Ex& R) { return circle_disk(c,R); }
Region polygon(std::vector<Pt> v) {
    Ex area;
    for (std::size_t i = 0; i < v.size(); ++i) area = area + cross(v[i],v[(i+1) % v.size()]);
    if (!sign(area)) throw std::runtime_error("degenerate profile");
    if (sign(area) < 0) std::reverse(v.begin(),v.end());
    Cycle cy;
    for (std::size_t i = 0; i < v.size(); ++i) {
        Piece s = line(v[i],v[(i+1) % v.size()]);
        if (on_axis(s)) s.v = {Ex(),Ex(sign(s.q.t - s.p.t))};
        cy.push_back(s);
    }
    return {cy};
}
Region glue(const Ex& t0, const Ex& t1, const Ex& b) {
    const Pt a{Ex(),t0}, c{b,t0}, d{b,t1}, e{Ex(),t1};
    return {{line(e,a,{Ex(),Ex(-1)}),line(a,c,{Ex(1),Ex()}),line(c,d,{Ex(),Ex(1)}),line(d,e,{Ex(-1),Ex()})}};
}
Region csg(const std::vector<Region>& shapes, const std::vector<int>& feat) {
    std::vector<Pred> P(shapes.size()+1);
    std::vector<Cand> cand;
    for (std::size_t i = 0; i < shapes.size(); ++i) {
        P[i].g = shapes[i];
        add_region(shapes[i],int(i),cand);
    }
    P.back().kind = Pred::right;
    const std::size_t n = shapes.size();
    return normal(compose(P,cand,[n,&feat](const std::vector<bool>& b) {
        bool x = false;
        for (std::size_t i = 0; i < n; ++i)
            switch (feat[i]) {
            case 0: x = b[i]; break;
            case 1: x = x || b[i]; break;
            case 2: x = x && !b[i]; break;
            case 3: x = x && b[i]; break;
            }
        return x && b[n];
    }));
}

// =========================================================================== fillet
namespace {
// The surface of e, shifted by distance rho to side z, as a long piece or full circle.
std::vector<Piece> shifted_surface(const Piece& e, int z, const Ex& rho, double L) {
    if (!e.arc) {
        const Pt n = left(e.v)/root(inw(e.v,e.v));
        const Pt p = e.p + n*(Ex(z)*rho);
        const double m = std::max(std::abs(dbl(e.v.r)),std::abs(dbl(e.v.t)));
        const Ex f((long long)std::ceil(L/m) + 1);
        return {line(p - e.v*f,p + e.v*f,e.v)};
    }
    const Ex R = e.R - Ex(z*(e.ccw ? 1 : -1))*rho;
    if (sign(R) <= 0) return {};
    const Pt o{e.c.r,e.c.t - R}, b{e.c.r,e.c.t + R};
    return {arc(e.c,R,o,b,true),arc(e.c,R,b,o,true)};
}
Pt foot_point(const Piece& e, const Pt& C, int z, const Ex& rho) {
    if (!e.arc) {
        const Pt n = left(e.v)/root(inw(e.v,e.v));
        return C - n*(Ex(z)*rho);
    }
    const Ex R = e.R - Ex(z*(e.ccw ? 1 : -1))*rho;
    return e.c + (C - e.c)*(e.R/R);
}
} // namespace

Region fillet_edges(const Region& M0, const std::vector<std::pair<double,double>>& angles, const Ex& rho, double tol) {
    Region M = normal(M0);
    double L = 1;
    for (const auto& cy : M) for (const auto& y : cy) for (const Ex* e : {&y.p.r,&y.p.t,&y.q.r,&y.q.t})
        L = std::max(L,std::abs(dbl(*e)));
    L = 4*(L + dbl(rho)) + 4;
    for (auto [r,t] : angles) {
        int ci = -1, ii = -1;
        for (std::size_t c = 0; c < M.size(); ++c)
            for (std::size_t i = 0; i < M[c].size(); ++i)
                if (dmath::hypot(dbl(M[c][i].q.r) - r,dbl(M[c][i].q.t) - t) <= tol) {
                    if (ci >= 0) throw std::runtime_error("chosen edge not unambiguous");
                    ci = int(c); ii = int(i);
                }
        if (ci < 0) throw std::runtime_error("chosen circle is not an edge of the solid");
        auto& cy = M[ci];
        const int n = int(cy.size()), jj = (ii+1) % n;
        const Piece e1 = cy[ii], e2 = cy[jj];
        if (on_axis(e1) || on_axis(e2)) throw std::runtime_error("fillet at the axis");
        const int kk = sign(cross(touch_q(e1),touch_p(e2)));
        if (!kk) throw std::runtime_error("no corner to fillet");
        const int z = kk > 0 ? 1 : -1;     // convex corner: center in the solid
        std::vector<Pt> C;
        for (const auto& a : shifted_surface(e1,z,rho,L))
            for (const auto& b : shifted_surface(e2,z,rho,L)) {
                std::vector<Pt> x;
                cut(a,b,x);
                for (auto& p : x) {
                    bool is_double = false;
                    for (auto& q : C) if (equal(p,q)) is_double = true;
                    if (!is_double) C.push_back(p);
                }
            }
        int best = -1;
        double bd = 0;
        Pt T1, T2;
        for (int k = 0; k < int(C.size()); ++k) {
            const Pt a = foot_point(e1,C[k],z,rho), b = foot_point(e2,C[k],z,rho);
            if (!on_piece(e1,a) || !on_piece(e2,b)) continue;
            const double d = dmath::hypot(dbl(C[k].r) - r,dbl(C[k].t) - t);
            if (best < 0 || d < bd) { best = k; bd = d; T1 = a; T2 = b; }
        }
        if (best < 0) throw std::runtime_error("fillet does not fit on the adjacent faces");
        if (equal(T1,e1.p) || equal(T2,e2.q)) throw std::runtime_error("fillet consumes a face");
        Piece a = e1, b = e2;
        a.q = T1; b.p = T2;
        const Piece f = arc(C[best],rho,T1,T2,z > 0);
        // The arc touches both pieces by construction: T1 and T2 are the feet of the center, so the tangents in
        // T1 and T2 are parallel (and point the same way, the region stays on the left). Record that: the
        // corner classification of these smooth transitions (level lines, thicken) then proves no equality.
        known_sign(cross(touch_q(a),touch_p(f)),0);
        known_sign(cross(touch_q(f),touch_p(b)),0);
        cy[ii] = a;
        cy[jj] = b;
        cy.insert(cy.begin() + ii + 1,f);
    }
    return normal(M);
}

// =========================================================================== direct edits
namespace {
// Intersection points of the full surfaces (line or circle) of a and b.
std::vector<Pt> cut_surfaces(const Piece& a, const Piece& b) {
    std::vector<Pt> out;
    if (!a.arc && !b.arc) {
        const Ex den = cross(a.v,b.v);
        if (!sign(den)) return out;
        out.push_back(a.p + a.v*(cross(b.p - a.p,b.v)/den));
        return out;
    }
    if (a.arc && b.arc) {
        const Pt w = b.c - a.c;
        const Ex dd = inw(w,w);
        if (!sign(dd)) return out;
        const Ex al = (a.R*a.R - b.R*b.R + dd)/(Ex(2)*dd);
        const Ex h2 = a.R*a.R/dd - al*al;
        const int sh = sign(h2);
        if (sh < 0) return out;
        const Pt m = a.c + w*al;
        if (!sh) { out.push_back(m); return out; }
        const Pt l = left(w)*root(h2);
        out.push_back(m + l); out.push_back(m - l);
        return out;
    }
    const Piece& l = a.arc ? b : a;
    const Piece& c = a.arc ? a : b;
    const Pt f = l.p - c.c;
    const Ex A = inw(l.v,l.v), B = inw(l.v,f), C = inw(f,f) - c.R*c.R;
    const Ex D = B*B - A*C;
    const int sd = sign(D);
    if (sd < 0) return out;
    if (!sd) { out.push_back(l.p + l.v*(-B/A)); return out; }
    const Ex w = root(D);
    out.push_back(l.p + l.v*((-B - w)/A)); out.push_back(l.p + l.v*((-B + w)/A));
    return out;
}
// x lies past the end q of a (a line may not go back; a circle always runs on).
bool past(const Piece& a, const Pt& x) { return a.arc || sign(inw(x - a.q,a.v)) >= 0; }
// Order of x and y from the end q of a, forward.
int after(const Piece& a, const Pt& x, const Pt& y) {
    if (!a.arc) return vgl(inw(x - a.q,a.v),inw(y - a.q,a.v));
    return vgl_angle(a.q - a.c,x - a.c,y - a.c,sense(a));
}
void verify(const Piece& s) {
    if (!s.arc && sign(inw(s.q - s.p,s.v)) <= 0) throw std::runtime_error("the operation consumes a face");
}
} // namespace

Region remove(const Region& M, const Choice& odd) {
    Region out;
    for (std::size_t c = 0; c < M.size(); ++c) {
        const auto& cy = M[c];
        const int n = int(cy.size());
        int start = -1;
        for (int i = 0; i < n; ++i) if (!odd[c][std::size_t(i)]) { start = i; break; }
        if (start < 0) throw std::runtime_error("all faces of a loop removed");
        std::vector<Piece> rest;
        std::vector<char> hole;
        for (int j = 0; j < n; ++j) {
            const int i = (start + j) % n;
            if (odd[c][std::size_t(i)]) { hole.back() = 1; continue; }
            rest.push_back(cy[std::size_t(i)]);
            hole.push_back(0);
        }
        const int m = int(rest.size());
        for (int k = 0; k < m; ++k) {
            if (!hole[std::size_t(k)]) continue;
            Piece& a = rest[std::size_t(k)];
            Piece& b = rest[std::size_t((k + 1) % m)];
            if (&a == &b) throw std::runtime_error("removal leaves a loop with one face");
            if (same_surface(a,b)) { a.q = b.p; continue; }   // normal() merges them
            if (on_axis(a) && on_axis(b)) throw std::runtime_error("removal between two axis pieces");
            // the neighbor that extends: a forward, or b backward if a lies on the axis
            const bool backward = on_axis(a);
            const Piece runner = backward ? reversed(b) : a;
            const Piece& other = backward ? a : b;
            const Piece other_r = backward ? other : reversed(other);   // also forward as seen from the corner
            std::optional<Pt> best;
            for (const Pt& x : cut_surfaces(runner,other)) {
                if (!past(runner,x)) continue;
                if (!on_axis(other) && !past(other_r,x)) continue;
                if (sign(x.r) < 0) continue;
                if (!best || after(runner,x,*best) < 0) best = x;
            }
            if (!best) throw std::runtime_error("the neighbors of a removed face do not meet");
            a.q = *best;
            b.p = *best;
            if (!on_axis(a)) verify(a);
            if (!on_axis(b)) verify(b);
        }
        out.push_back(rest);
    }
    return normal(out);
}

Region displace(const Region& M, const Choice& odd, const Ex& dt) {
    const Pt d{Ex(),dt};
    Region out = M;
    for (std::size_t c = 0; c < M.size(); ++c) {
        auto& cy = out[c];
        const int n = int(cy.size());
        for (int i = 0; i < n; ++i) if (odd[c][std::size_t(i)]) {
            auto& s = cy[std::size_t(i)];
            if (on_axis(s)) throw std::runtime_error("moving the axis");
            s.p = s.p + d; s.q = s.q + d;
            if (s.arc) s.c = s.c + d;
        }
        for (int i = 0; i < n; ++i) {
            const int j = (i + 1) % n;
            const bool gi = odd[c][std::size_t(i)], gj = odd[c][std::size_t(j)];
            if (gi == gj) continue;
            const Piece& mv = gi ? cy[std::size_t(i)] : cy[std::size_t(j)];
            const Pt old = M[c][std::size_t(i)].q;
            std::optional<Pt> best;
            Ex bd;
            for (const Pt& x : cut_surfaces(mv,gi ? cy[std::size_t(j)] : cy[std::size_t(i)])) {
                if (sign(x.r) < 0) continue;
                const Ex dx = inw(x - old,x - old);
                if (!best || vgl(dx,bd) < 0) { best = x; bd = dx; }
            }
            if (!best) throw std::runtime_error("the neighbor does not reach the moved face");
            cy[std::size_t(i)].q = *best;
            cy[std::size_t(j)].p = *best;
        }
        for (const auto& s : cy) if (!on_axis(s)) verify(s);
    }
    return normal(out);
}

// =========================================================================== draft
Ex tan_three_degrees(long long k) {
    if (k < 1 || k > 29) throw std::runtime_error("draft angle out of range");
    const Ex w2 = root(Ex(2)), w5 = root(Ex(5)), w6 = root(Ex(6));
    const Ex s18 = (w5 - Ex(1))/Ex(4), c18 = root(Ex(10) + Ex(2)*w5)/Ex(4);
    const Ex s15 = (w6 - w2)/Ex(4), c15 = (w6 + w2)/Ex(4);
    const Ex c3 = c18*c15 + s18*s15, s3 = s18*c15 - c18*s15;
    Ex c = c3, s = s3;
    for (long long i = 1; i < k; ++i) {
        const Ex c2 = c*c3 - s*s3;
        s = s*c3 + c*s3;
        c = c2;
    }
    return s/c;
}

Region draft(const Region& M0, const Choice& chosen, int pull, const Ex& n, const Ex& tg, bool separation) {
    Region M = M0;
    for (std::size_t c = 0; c < M.size(); ++c) {
        auto& cy = M[c];
        for (int i = int(cy.size()) - 1; i >= 0; --i) {
            if (!chosen[c][std::size_t(i)]) continue;
            const Piece s = cy[std::size_t(i)];
            if (s.arc || on_axis(s) || sign(s.v.r) != 0) throw std::runtime_error("draft only of a cylinder face");
            // normal out of the material: the region lies on the left, so running up = material at smaller r
            const int nr = sign(s.v.t) > 0 ? 1 : -1;
            const Ex R = s.p.r;
            auto flank = [&](const Ex& t) { return sign((t - n)*Ex(pull)); };
            auto shifted = [&](const Ex& t) { return Pt{R - Ex(nr*pull)*(t - n)*tg, t}; };
            std::vector<Piece> created;
            const int kp = flank(s.p.t), kq = flank(s.q.t);
            if (!separation || (kp >= 0 && kq >= 0)) {
                if (separation && kp == 0 && kq == 0) continue;
                created.push_back(line(shifted(s.p.t),shifted(s.q.t)));
            } else if (kp <= 0 && kq <= 0) {
                continue;
            } else {
                const Pt m{R,n};
                if (kp > 0) { created.push_back(line(shifted(s.p.t),m)); created.push_back(line(m,s.q,s.v)); }
                else { created.push_back(line(s.p,m,s.v)); created.push_back(line(m,shifted(s.q.t))); }
            }
            const int nn = int(cy.size());
            Piece& prior = cy[std::size_t((i + nn - 1) % nn)];
            Piece& follow = cy[std::size_t((i + 1) % nn)];
            auto adjust = [&](Piece& neighbor, bool end, const Pt& x) {
                const Pt& old = end ? neighbor.q : neighbor.p;
                if (equal(old,x)) return;
                if (neighbor.arc || sign(neighbor.v.t) != 0) throw std::runtime_error("draft next to a face that is not perpendicular to the axis");
                if (sign(x.r) < 0) throw std::runtime_error("draft past the axis");
                Piece b = neighbor;
                (end ? b.q : b.p) = x;
                if (sign(inw(b.q - b.p,neighbor.v)) <= 0) throw std::runtime_error("draft consumes a face");
                neighbor = b;
            };
            adjust(prior,true,created.front().p);
            adjust(follow,false,created.back().q);
            cy.erase(cy.begin() + i);
            cy.insert(cy.begin() + i,created.begin(),created.end());
        }
    }
    return normal(M);
}

Choice choose(const Region& M, const std::vector<std::pair<double,double>>& points, double tol) {
    Choice k(M.size());
    for (std::size_t c = 0; c < M.size(); ++c) k[c].assign(M[c].size(),false);
    auto distance = [](const Piece& s, double r, double t) {
        if (!s.arc) {
            const double pr = dbl(s.p.r), pt = dbl(s.p.t), qr = dbl(s.q.r), qt = dbl(s.q.t);
            const double vr = qr-pr, vt = qt-pt, l2 = vr*vr + vt*vt;
            double u = l2 > 0 ? ((r-pr)*vr + (t-pt)*vt)/l2 : 0;
            u = std::clamp(u,0.,1.);
            return dmath::hypot(r-pr-u*vr,t-pt-u*vt);
        }
        const double cr = dbl(s.c.r), ct = dbl(s.c.t), R = dbl(s.R);
        const double a0 = dmath::atan2(dbl(s.p.t)-ct,dbl(s.p.r)-cr), a1 = dmath::atan2(dbl(s.q.t)-ct,dbl(s.q.r)-cr);
        const double a = dmath::atan2(t-ct,r-cr);
        const double pi2 = 2*dmath::acos(-1.);
        auto sweep = [&](double x) { double y = s.ccw ? x - a0 : a0 - x; y = std::fmod(y,pi2); return y < 0 ? y + pi2 : y; };
        if (sweep(a) <= sweep(a1)) return std::abs(dmath::hypot(r-cr,t-ct) - R);
        return std::min(dmath::hypot(r-dbl(s.p.r),t-dbl(s.p.t)),dmath::hypot(r-dbl(s.q.r),t-dbl(s.q.t)));
    };
    for (auto [r,t] : points) {
        int bc = -1, bi = -1;
        double best = tol;
        for (std::size_t c = 0; c < M.size(); ++c)
            for (std::size_t i = 0; i < M[c].size(); ++i) {
                if (on_axis(M[c][i])) continue;
                const double a = distance(M[c][i],r,t);
                if (a <= best) { best = a; bc = int(c); bi = int(i); }
            }
        if (bc < 0) throw std::runtime_error("chosen face not found");
        k[bc][bi] = true;
    }
    // adjacent pieces on the same surface belong to the same face
    for (std::size_t c = 0; c < M.size(); ++c) {
        const int n = int(M[c].size());
        for (bool changed = true; changed;) {
            changed = false;
            for (int i = 0; i < n; ++i) {
                if (!k[c][i]) continue;
                for (int j : {(i+1) % n,(i+n-1) % n})
                    if (!k[c][j] && !on_axis(M[c][j]) && same_surface(M[c][i],M[c][j])) { k[c][j] = true; changed = true; }
            }
        }
    }
    return k;
}

} // namespace wkern::face_exact
