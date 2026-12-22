// Volumes and integrals with proven bounds: intersections of quadrics, elliptic integrals, series and flux.
#include "inhoud.h"
#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>

namespace algebra::volume {
namespace {

using Band = Series::Band;
using Bit = std::size_t;

void validation(bool valid) {
    if (!valid) throw std::invalid_argument("invalid size or interval for a volume");
}

void valid(const Bounds& a) {
    validation(a.denominator.sign() > 0 && compare(a.low,a.high) <= 0);
}
bool same_number(const Bounds& a, const Bounds& b) {
    valid(a);
    valid(b);
    return !compare(a.low,a.high) && !compare(b.low,b.high)
           && !compare(a.low*b.denominator,b.low*a.denominator);
}

BigInt integer_off(const BigInt& t, const BigInt& d) {
    auto q = t.part_floor(d);
    int s = compare((t-q*d)*2,d);
    if (s > 0 || (!s && (q%2).sign())) q += 1;
    return q;
}

Band point(const BigInt& n) { return {n,n}; }
Band operator-(const Band& a) { return {-a.h,-a.l}; }
Band operator+(const Band& a, const Band& b) { return {a.l+b.l,a.h+b.h}; }
Band operator-(const Band& a, const Band& b) { return {a.l-b.h,a.h-b.l}; }
Band operator*(const Band& a, const BigInt& n) {
    return n.sign() < 0 ? Band{a.h*n,a.l*n} : Band{a.l*n,a.h*n};
}
Band operator/(const Band& a, const BigInt& n) {
    if (n.sign() < 0) return -a/(-n);
    return {a.l.part_floor(n),-(-a.h).part_floor(n)};
}
Band back(const Band& a, Bit p) {
    return {a.l.right_floor(p),-(-a.h).right_floor(p)};
}
Band product(const Band& a, const Band& b) {
    if (!compare(a.l,a.h)) return b*a.l;
    if (!compare(b.l,b.h)) return a*b.l;
    if (a.l.sign() >= 0) return {b.l.sign() < 0 ? a.h*b.l : a.l*b.l,
                                  b.h.sign() < 0 ? a.l*b.h : a.h*b.h};
    if (a.h.sign() <= 0) return -product(-a,b);
    if (b.l.sign() >= 0) return a*b.h;
    if (b.h.sign() <= 0) return a*b.l;
    auto x = a*b.l, y = a*b.h;
    return {compare(x.l,y.l) < 0 ? x.l : y.l, compare(x.h,y.h) > 0 ? x.h : y.h};
}
// A too wide subinterval can contain zero even when the function is regular.
struct Refine {};
Band part(const Band& a, const Band& b, Bit p) {
    if (b.h.sign() < 0) return part(-a,-b,p);
    if (b.l.sign() <= 0) throw Refine{};
    return {a.l.shift(p).part_floor(a.l.sign() < 0 ? b.l : b.h),
            -(-a.h.shift(p)).part_floor(a.h.sign() < 0 ? b.h : b.l)};
}
Band root_band(const Band& a, Bit p) {
    if (a.l.sign() < 0) throw Refine{};
    auto lo = a.l.shift(p).root_floor();
    auto hi = compare(a.l,a.h) ? a.h.shift(p).root_floor() : lo;
    if (compare(hi*hi,a.h.shift(p))) hi += 1;
    return {lo,hi};
}
Bounds gr(const Band& a, Bit p) { return {a.l,a.h,BigInt(1).shift(p)}; }
Band band(const Bounds& g, Bit p) {
    valid(g);
    return Band{g.low.shift(p),g.high.shift(p)}/g.denominator;
}

// 0 <= t/n <= 1/2. On the enclosed x, |atan'| <= 1.
Band small(const BigInt& t, const BigInt& n, Bit p) {
    if (!t.sign()) return {};
    BigInt x = t.shift(p).part_floor(n), x2 = x*x;
    Band power = point(x), sum{0,1};
    bool plus = true;
    for (BigInt i = 1; compare(power.h,1) > 0; i += 2) {
        sum = sum + power/(plus ? i : -i);
        plus = !plus;
        power = back(power*x2,2*p);
    }
    // Alternating series. The next power bounds the tail.
    if (plus) sum.h += power.h;
    else sum.l -= power.h;
    return sum;
}

Band machin(Bit p) { return small(1,5,p)*16 - small(1,239,p)*4; }
Band pi(Bit p) {
    static const Band p96 = machin(96);
    static const Band p128 = machin(128);
    static const Band p192 = machin(192);
    return p == 96 ? p96 : p == 128 ? p128 : p == 192 ? p192 : machin(p);
}
Band angle(const BigInt& t, const BigInt& n, Bit p) {
    if (t.sign() < 0) return -angle(-t,n,p);
    if (compare(t*2,n) <= 0) return small(t,n,p);
    if (compare(t,n*2) >= 0) return pi(p)/2 - small(n,t,p);
    return pi(p)/4 + (compare(t,n) > 0 ? small(t-n,t+n,p) : -small(n-t,n+t,p));
}

} // namespace

Bounds operator+(const Bounds& a, const Bounds& b) {
    valid(a);
    valid(b);
    if (!compare(a.denominator,b.denominator))
        return {a.low+b.low,a.high+b.high,a.denominator};
    auto d = gcd(a.denominator,b.denominator), x = b.denominator/d, y = a.denominator/d;
    return {a.low*x+b.low*y,a.high*x+b.high*y,a.denominator*x};
}
Bounds operator-(const Bounds& a, const Bounds& b) {
    return a+Bounds{-b.high,-b.low,b.denominator};
}
Bounds operator*(const Bounds& a, const BigInt& k) {
    return k.sign() < 0 ? Bounds{a.high*k,a.low*k,a.denominator}
                          : Bounds{a.low*k,a.high*k,a.denominator};
}
Bounds operator/(const Bounds& a, const BigInt& k) {
    validation(k.sign() != 0);
    return k.sign() < 0 ? Bounds{-a.high,-a.low,-a.denominator*k}
                          : Bounds{a.low,a.high,a.denominator*k};
}
Bounds bounds(const Real& x, Bit p) {
    validation(p <= Bit((std::numeric_limits<int>::max)()));
    x.refine(int(p));
    const auto& l = x.low();
    const auto& h = x.high();
    if (!compare(l.n,h.n)) return {l.t,h.t,l.n};
    return {l.t*h.n,h.t*l.n,l.n*h.n};
}

Proof round(const Computation& compute, const BigInt& unit, Bit maximum) {
    validation(unit.sign() > 0 && maximum >= 96);
    for (Bit p = 96; ; p = p > maximum/2 ? maximum : 2*p) {
        auto g = compute(p);
        valid(g);
        auto d = g.denominator*unit;
        double l = round_off(g.low,d), h = round_off(g.high,d);
        if (l == h && std::signbit(l) == std::signbit(h)) {
            auto n = integer_off(g.low,d);
            if (!compare(n,integer_off(g.high,d))) return {std::move(g),p,l,std::move(n)};
        }
        if (p == maximum) throw std::runtime_error("the volume interval does not decide the rounding yet");
    }
}

Bounds cone(BigInt a, BigInt b, BigInt h, Bit p) {
    validation(a.sign() >= 0 && b.sign() >= 0 && h.sign() >= 0);
    return gr(pi(p)*((a*a+a*b+b*b)*h),p)/3;
}
Bounds cylinder(BigInt r, BigInt h, Bit p) { return cone(r,r,h,p); }
Bounds sphere_zone(BigInt r, BigInt z0, BigInt z1, Bit p) {
    validation(compare(-r,z0) <= 0 && compare(z0,z1) <= 0 && compare(z1,r) <= 0);
    return gr(pi(p)*((z1-z0)*(3*r*r-z0*z0-z0*z1-z1*z1)),p)/3;
}
Bounds sphere(BigInt r, Bit p) { return sphere_zone(r,-r,r,p); }
Bounds torus(BigInt R, BigInt r, Bit p) {
    // For a spindle torus too this gives the volume of the region with F < 0.
    validation(R.sign() >= 0 && r.sign() >= 0);
    auto x = pi(p);
    return gr(product(x,x)*(2*R*r*r),2*p);
}

Elliptic elliptic(BigInt a, BigInt R, Bit p) {
    validation(a.sign() >= 0 && compare(a,R) < 0);
    // For nearly equal radii the initial bound for b must be strictly positive.
    p = (std::max)({p,R.bits()+1,Bit(32)});
    const BigInt r2 = R*R, k2 = a*a;
    Band A = point(BigInt(1).shift(p));
    Band B = root_band(point((r2-k2).shift(p))/r2,p);
    Band S = point(k2.shift(p))/(2*r2);
    // M lies between B and A. S = k²/2 + sum 2^n c_{n+1}², c_{n+1}=(A_n-B_n)/2.
    for (Bit n = 0; ; ++n) {
        auto d = A-B;
        if (d.l.sign() < 0) d.l = 0;
        if (compare(d.l,1) <= 0 || n >= p) {
            // c_{n+2} <= c_{n+1}/2. The tail is at most twice the first term.
            S.h += back(point((d.h*d.h).shift(n)),p+1).h;
            break;
        }
        S = S + back(product(d,d)*BigInt(1).shift(n),p+2);
        auto old = A;
        A = (A+B)/2;
        B = root_band(product(old,B),0);
    }
    auto K = part(pi(p),Band{B.l*2,A.h*2},p);
    auto E = product(K,point(BigInt(1).shift(p))-S);
    return {gr(K,p),gr(back(E,p),p)};
}

Bounds crossing(BigInt R, BigInt a, Bit p) {
    if (compare(R,a) < 0) std::swap(R,a);
    validation(a.sign() >= 0);
    if (!a.sign()) return {};
    if (!compare(R,a)) {
        auto n = 16*R*R*R;
        return {n,n,3};
    }
    auto [K,E] = elliptic(a,R,p);
    return (E*(R*R+a*a)-K*(R*R-a*a))*(8*R)/3;
}

Bounds wall_hole(BigInt outer, BigInt inner, BigInt a, Bit p) {
    validation(compare(outer,inner) >= 0 && inner.sign() >= 0 && a.sign() >= 0);
    if (!compare(outer,inner)) return {};
    return (crossing(outer,a,p)-crossing(inner,a,p))/2;
}

namespace {

Series zero(Bit p, Bit count) {
    return {p,std::vector<Band>(count)};
}
void same(const Series& a, const Series& b) {
    validation(a.bits == b.bits && !a.c.empty() && a.c.size() == b.c.size());
}
bool not_zero(const Band& x) { return x.l.sign() || x.h.sign(); }
Band convolution(const Series& a, const Series& b, Bit k, Bit begin, Bit end) {
    Band sum;
    for (Bit j = begin; j < end; ++j) {
        if (not_zero(a.c[j]) && not_zero(b.c[k-j]))
            sum = sum + product(a.c[j],b.c[k-j]);
    }
    return back(sum,a.bits);
}
// Differentiation drops the last coefficient, hence always one extra order.
Series derivative(const Series& a) {
    auto b = zero(a.bits,a.c.size());
    for (Bit j = 1; j < b.c.size(); ++j)
        b.c[j-1] = a.c[j]*BigInt(std::int64_t(j));
    return b;
}

} // namespace

Series Series::constant(const BigInt& n) const {
    auto b = zero(bits,c.size());
    b.c.at(0) = point(n.shift(bits));
    return b;
}
Series Series::constant(const Bounds& g) const {
    auto b = zero(bits,c.size());
    b.c.at(0) = band(g,bits);
    return b;
}

Series operator+(const Series& a, const Series& b) {
    same(a,b);
    auto x = zero(a.bits,a.c.size());
    for (Bit k = 0; k < x.c.size(); ++k) x.c[k] = a.c[k]+b.c[k];
    return x;
}
Series operator-(const Series& a, const Series& b) {
    same(a,b);
    auto x = zero(a.bits,a.c.size());
    for (Bit k = 0; k < x.c.size(); ++k) x.c[k] = a.c[k]-b.c[k];
    return x;
}
Series operator*(const Series& a, const Series& b) {
    same(a,b);
    auto x = zero(a.bits,a.c.size());
    for (Bit k = 0; k < x.c.size(); ++k) x.c[k] = convolution(a,b,k,0,k+1);
    if (&a == &b && x.c[0].l.sign() < 0) x.c[0].l = 0;
    return x;
}
Series operator/(const Series& a, const Series& b) {
    same(a,b);
    auto x = zero(a.bits,a.c.size());
    for (Bit k = 0; k < x.c.size(); ++k)
        x.c[k] = part(a.c[k]-convolution(x,b,k,0,k),b.c[0],x.bits);
    return x;
}
Series operator+(Series a, const BigInt& b) {
    a.c.at(0) = a.c[0]+point(b.shift(a.bits));
    return a;
}
Series operator-(Series a, const BigInt& b) { return std::move(a)+(-b); }
Series operator*(Series a, const BigInt& b) {
    for (auto& x : a.c) x = x*b;
    return a;
}
Series operator/(Series a, const BigInt& b) {
    for (auto& x : a.c) x = x/b;
    return a;
}
Series operator/(const BigInt& a, const Series& b) { return b.constant(a)/b; }
Series operator-(Series a) {
    for (auto& x : a.c) x = -x;
    return a;
}

Series root(const Series& a) {
    auto x = zero(a.bits,a.c.size());
    x.c.at(0) = root_band(a.c.at(0),a.bits);
    auto d = x.c[0]*2;
    for (Bit k = 1; k < x.c.size(); ++k)
        x.c[k] = part(a.c[k]-convolution(x,x,k,1,k),d,x.bits);
    return x;
}
Series atan(const Series& a) {
    auto x = zero(a.bits,a.c.size());
    auto one = BigInt(1).shift(a.bits);
    const auto& t = a.c.at(0);
    x.c[0] = angle(t.l,one,a.bits);
    if (compare(t.l,t.h)) x.c[0].h = angle(t.h,one,a.bits).h;
    if (x.c.size() > 1) {
        auto d = derivative(a)/(1+a*a);
        for (Bit k = 1; k < x.c.size(); ++k) x.c[k] = d.c[k-1]/BigInt(std::int64_t(k));
    }
    return x;
}

namespace {

// Integrate over [0,1]. On [m-h,m+h] the remainder coefficient f^(N)/N! is enclosed on the whole interval. Only
// the even powers contribute.
template<class F> Band integrate(const F& f, Bit target, Bit p) {
    const Bit N = 2*((target+7)/8);
    struct Part { BigInt middle; Bit depth; };
    std::vector<Part> stack{{BigInt(1).shift(p-1),1}};
    Band sum;
    while (!stack.empty()) {
        auto [m,d] = std::move(stack.back());
        stack.pop_back();
        BigInt h = BigInt(1).shift(p-d);
        auto t = zero(p,N+2);
        t.c[0] = {m-h,m+h};
        t.c[1] = point(BigInt(1).shift(p));
        try {
            auto range = f(t);
            same(t,range);
            const auto& x = range.c[0];
            const auto& rest = range.c[N];
            const Bit scale = (std::max)({p,x.l.bits(),x.h.bits()});
            // Steer the step by the remainder. The remainder itself is always counted.
            if ((std::max)(rest.l.bits(),rest.h.bits()) + target <= scale + d*N + 16) {
                t.c[0] = point(m);
                auto middle = f(t);
                same(t,middle);
                auto y = rest/BigInt(std::int64_t(N+1));
                for (Bit k = N; k > 0; k -= 2)
                    y = back(y,2*d) + middle.c[k-2]/BigInt(std::int64_t(k-1));
                sum = sum + back(y,d-1);
                continue;
            }
        } catch (const Refine&) {
            // Split to remove a zero from the denominator or a negative radicand bound.
        }
        if (d >= p) throw std::domain_error("singular trim edge or too little working precision");
        auto half = h.right_floor(1);
        stack.push_back({m+half,d+1});
        stack.push_back({m-half,d+1});
    }
    return sum;
}

BigInt in(const Three& a, const Three& b) {
    return a[0]*b[0]+a[1]*b[1]+a[2]*b[2];
}
Three cross(const Three& a, const Three& b) {
    return {a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]};
}
Three three(Vector a) { return {a[0],a[1],a[2]}; }
Three difference_of(Vector a, Vector b) {
    return {BigInt(a[0])-b[0],BigInt(a[1])-b[1],BigInt(a[2])-b[2]};
}
bool zero_vector(const Three& a) { return !a[0].sign() && !a[1].sign() && !a[2].sign(); }

// sqrt(n/d), with exact recognition of rational cases.
Bounds ratio(BigInt n, BigInt d, Bit p) {
    auto g = gcd(n,d);
    n = n/g;
    d = d/g;
    auto a = n.root_floor(), b = d.root_floor();
    if (!compare(a*a,n) && !compare(b*b,d)) return {a,a,b};
    return gr(root_band(point(n.shift(2*p))/d,0),p);
}

} // namespace

Bounds crossing(BigInt R, BigInt a, const Three& axis1, const Three& axis2,
                 const Three& difference, Bit p) {
    if (compare(R,a) < 0) std::swap(R,a);
    validation(a.sign() >= 0);
    if (!a.sign()) return {};
    auto n = cross(axis1,axis2);
    auto Q = in(n,n), u = in(difference,n);
    if (!Q.sign()) {
        validation(!zero_vector(axis1) && !zero_vector(axis2));
        auto v = cross(axis1,difference);
        if (compare(in(v,v),(R+a)*(R+a)*in(axis1,axis1)) >= 0) return {};
        throw std::domain_error("infinite volume, use parallel with a bounded length");
    }
    if (compare(u*u,(R+a)*(R+a)*Q) >= 0) return {};
    const auto factor = ratio(in(axis1,axis1)*in(axis2,axis2),Q,p);
    Bounds V;
    if (!u.sign()) {
        V = crossing(R,a,p);
    } else {
        // The roots in increasing order are -R, d-a, min(R,d+a), max(R,d+a). x = d-a + width*sin²(θ). Both
        // roots at the ends vanish.
        p = (std::max)(p,Bit(32));
        Bit q = p+Q.bits()+R.bits()+8;
        auto d = ratio(u*u,Q,q);
        int touch = compare(u*u,(R-a)*(R-a)*Q);
        auto integral = integrate([&](const Series& t) {
            auto D = t.constant(d);
            auto width = touch <= 0 ? t.constant(2*a) : R+a-D;
            auto g = D+(R-a);
            auto c = (1-t*t)/(1+t*t), s = 2*t/(1+t*t);
            auto left = root(g+width*(s*s));
            auto right = touch == 0 ? root(width)*c
                : root((touch > 0 ? D-(R-a) : (R-a)-D)+width*(c*c));
            auto z = width*s*c;
            return 16*(z*z)*left*right/(1+t*t);
        },p,q);
        V = gr(integral,q);
    }
    auto x = product({V.low,V.high},{factor.low,factor.high});
    return {x.l,x.h,V.denominator*factor.denominator};
}

Bounds crossing(const Surface& a, const Surface& b, Bit p) {
    validation(a.kind == Kind::cylinder && b.kind == Kind::cylinder);
    return crossing(a.r,b.r,three(a.axis),three(b.axis),difference_of(a.p,b.p),p);
}

Bounds parallel(const Surface& x, const Surface& y, BigInt length, Bit p) {
    validation(x.kind == Kind::cylinder && y.kind == Kind::cylinder && length.sign() >= 0);
    auto u = three(x.axis), v = three(y.axis);
    validation(!zero_vector(u) && !zero_vector(v) && zero_vector(cross(u,v)));
    auto n = cross(u,difference_of(y.p,x.p));
    BigInt A = in(n,n), B = in(u,u), R = x.r, a = y.r;
    // d² = A/B. On tangency choose the same outcome as for empty or full overlap.
    auto upper = (R+a)*(R+a)*B-A, lower = A-(R-a)*(R-a)*B;
    if (upper.sign() <= 0) return {};
    if (lower.sign() <= 0) return cylinder((std::min)(x.r,y.r),length,p);
    auto s = root_band(point((upper*lower).shift(2*p)),0);
    auto alpha = [&](const BigInt& z) {
        if (!z.sign()) return pi(p)/2;
        auto d = absolute(z).shift(p);
        Band t{angle(s.l,d,p).l,angle(s.h,d,p).h};
        return z.sign() > 0 ? t : pi(p)-t;
    };
    auto t = B*(R*R-a*a);
    return gr((alpha(A+t)*(R*R)+alpha(A-t)*(a*a)-s/(2*B))*length,p);
}

Bounds coaxial(const std::vector<Surface>& surfaces, Vector origin, Vector axis,
                 const Real& t0, const Real& t1, Bit p) {
    auto u = three(axis);
    BigInt Q = in(u,u);
    validation(!surfaces.empty() && Q.sign() && compare(t0,t1) <= 0);
    struct Profile { Poly q; BigInt n; }; // square of the radius = q(t)/n
    std::vector<Profile> profiles;
    std::vector<Real> knots{t0,t1};
    auto split = [&](const Poly& q) {
        if (q.degree() <= 0) return;
        for (auto& t : isolate(q))
            if (compare(t0,t) < 0 && compare(t,t1) < 0) knots.push_back(std::move(t));
    };
    for (const auto& d : surfaces) {
        validation(d.kind == Kind::sphere || d.kind == Kind::cylinder || d.kind == Kind::cone);
        auto v = difference_of(d.p,origin);
        validation(zero_vector(cross(u,v)) && zero_vector(cross(u,three(d.axis))));
        auto z = Poly::x()*Q-in(u,v);
        auto r2 = BigInt(d.r)*d.r;
        Profile profile{r2,1};
        if (d.kind == Kind::sphere) profile = {Q*r2-z*z,Q};
        if (d.kind == Kind::cone) profile = {z*z*d.tan2.t,Q*d.tan2.n};
        split(profile.q);
        for (const auto& b : profiles) split(profile.q*b.n-b.q*profile.n);
        profiles.push_back(std::move(profile));
    }
    std::sort(knots.begin(),knots.end(),[](const auto& a, const auto& b) {
        return compare(a,b) < 0;
    });
    Band sum;
    for (Bit j = 1; j < knots.size(); ++j) {
        const auto& a = knots[j-1];
        const auto& b = knots[j];
        if (!compare(a,b)) continue;
        while (compare(a.high(),b.low()) >= 0) { a.refine(); b.refine(); }
        auto t = (a.high()+b.low())/2;
        const Profile* k = &profiles.front();
        for (const auto& f : profiles)
            if (sign(f.q*k->n-k->q*f.n,t) < 0) k = &f;
        if (sign(k->q,t) <= 0) continue;
        auto integral = [&](const Real& x) {
            auto z = band(bounds(x,p),p);
            auto v = z*(2*k->q[2])+point((3*k->q[1]).shift(p));
            v = back(product(v,z),p)+point((6*k->q[0]).shift(p));
            return back(product(v,z),p)/(6*k->n);
        };
        sum = sum+integral(b)-integral(a);
    }
    auto factor = product(pi(p),root_band(point(Q.shift(2*p)),0));
    return gr(product(sum,factor),3*p);
}

Lateral lateral(const Surface& d, Vector base, int half) {
    Lateral m{Lateral::plane};
    m.center = three(d.p);
    if (d.kind != Kind::sphere) m.axis = three(d.axis);
    if (base != Vector{}) m.base = three(base);
    else if (zero_vector(cross(m.axis,m.base))) m.base = {0,1,0};
    validation(!zero_vector(cross(m.axis,m.base)));
    switch (d.kind) {
    case Kind::plane: m.level = d.d; break;
    case Kind::cylinder: m.kind = Lateral::straight; m.R = m.r = d.r; break;
    case Kind::cone:
        validation(half == 1 || half == -1);
        m.kind = Lateral::cone;
        m.r = d.tan2.t*half;
        m.h = d.tan2.n;
        break;
    case Kind::sphere:
    case Kind::torus: m.kind = Lateral::round; m.R = d.R; m.r = d.r; break;
    }
    return m;
}

namespace {

struct System {
    Bounds x,y,z,slope;
};

System system(const Lateral& m, Bit p) {
    auto v = cross(m.axis,m.base), u = cross(v,m.axis);
    auto projection = [&](const Three& direction, BigInt level = 0) {
        auto d = in(direction,direction), n = in(m.center,direction)+level;
        validation(d.sign() > 0);
        return ratio(n*n,d,p)*n.sign();
    };
    System s{projection(u),projection(v),projection(m.axis,m.level),{}};
    if (m.kind == Lateral::cone) {
        validation(m.h.sign() > 0 && m.r.sign());
        s.slope = ratio(absolute(m.r),m.h,p)*m.r.sign();
    } else if (m.kind == Lateral::straight) {
        validation(m.h.sign() > 0 && m.R.sign() >= 0 && m.r.sign() >= 0);
    } else if (m.kind == Lateral::round) {
        validation(m.R.sign() >= 0 && m.r.sign() > 0);
    }
    return s;
}

Series sine(const Series& t) { return 2*t/(1+t*t); }
Series cosine(const Series& t) { return (1-t*t)/(1+t*t); }

// Antiderivative of X·(X_θ × X_v)/3 in v. A = 1 and B = C·e(θ), or their integrals over the requested angle
// interval.
Series primitive(const Lateral& m, const System& st, const Series& A, const Series& B,
                 const Series& v) {
    auto W = v.constant(st.z);
    if (m.kind == Lateral::plane) return W*A*v/3;
    if (m.kind == Lateral::cone) {
        auto k = v.constant(st.slope);
        return (B*k-A*W*absolute(m.r)/m.h)*(v*v)/6;
    }
    const auto& R = m.R;
    const auto& r = m.r;
    if (m.kind == Lateral::straight) {
        const auto& h = m.h;
        auto l = r-R;
        return (A*(R*h-W*l)+B*h)*(v*(2*R*h)+(v*v)*l)/(6*h*h);
    }
    auto s = sine(v), c = cosine(v);
    if (m.behind) { s = -s; c = -c; }
    auto phi = 2*atan(v), T = A*R+B;
    return (A*(r*R)*phi+(A*(r*r)+T*R)*s+T*r*(phi+s*c)/2
            + W*A*((s*s)*r/2-c*R))*r/3;
}

Bounds strip(const Lateral& m, const System& st, const Series& A, const Series& B,
               const Bounds& v0, const Bounds& v1) {
    if (same_number(v0,v1)) return {};
    auto x = primitive(m,st,A,B,A.constant(v1))-primitive(m,st,A,B,A.constant(v0));
    return gr(x.c[0],x.bits);
}

} // namespace

Bounds flux(const Lateral& m, const std::vector<BoundaryFn>& edges, Bit p) {
    p = (std::max)(p,Bit(32));
    const Bit q = p+32;
    auto st = system(m,q);
    Band sum;
    for (const auto& edge : edges) {
        sum = sum + integrate([&](const Series& t) {
            auto [u,v] = edge(t);
            same(t,u);
            same(t,v);
            auto du = derivative(u);
            if (std::none_of(du.c.begin(),du.c.end(),not_zero)) return du;
            auto B = t.constant(0);
            if (m.kind != Lateral::plane) {
                B = t.constant(st.x)*cosine(u)+t.constant(st.y)*sine(u);
                du = 2*du/(1+u*u);
            }
            return -primitive(m,st,t.constant(1),B,v)*du;
        },p,q);
    }
    return gr(sum,q);
}

Bounds cell(const Lateral& m, const Bounds& u0, const Bounds& u1,
            const Bounds& v0, const Bounds& v1, Bit p) {
    auto st = system(m,p);
    if (same_number(u0,u1)) return {};
    auto t = zero(p,1), a = t.constant(u0), b = t.constant(u1);
    if (m.kind == Lateral::plane) return strip(m,st,b-a,t,v0,v1);
    auto A = 2*(atan(b)-atan(a));
    auto B = t.constant(st.x)*(sine(b)-sine(a))-t.constant(st.y)*(cosine(b)-cosine(a));
    return strip(m,st,A,B,v0,v1);
}

Bounds circuit(const Lateral& m, const Bounds& v0, const Bounds& v1, Bit p) {
    validation(m.kind != Lateral::plane);
    auto t = zero(p,1);
    return strip(m,system(m,p),t.constant(gr(pi(p)*2,p)),t,v0,v1);
}

} // namespace algebra::volume
