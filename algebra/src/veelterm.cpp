// Integer polynomials: pseudo-division, subresultants, gcd, resultant and exact isolation of real roots.
#include "telprofiel.h"
#include "horner.h"
#include "veelterm.h"

#include <algorithm>
#include <cstdint>
#include <stdexcept>

namespace algebra {
namespace {
using Row = std::vector<BigInt>;

bool zero(const BigInt& x) { return !x.sign(); }
bool zero(const Poly& x) { return x.degree() < 0; }

BigInt divisible(const BigInt& x, const BigInt& y) {
    if (!compare(y,1)) return x;
    if (!compare(y,-1)) return -x;
    auto q = x / y;
    if (compare(q*y, x)) throw std::domain_error("no exact division");
    return q;
}

Poly divisible(const Poly& x, const Poly& y) { return part_exact(x,y); }

template<class T> void short_len(std::vector<T>& a) {
    while (!a.empty() && zero(a.back())) a.pop_back();
}

// For a primitive divisor, divisibility over Q is divisibility over Z. Test directly, so that an exact zero
// creates no powers of lc(b).
bool parts(const Poly& a, const Poly& b, Row* out) {
    if (zero(a)) return true;
    if (b.degree() > a.degree()) return false;
    if (out) out->resize(std::size_t(a.degree()-b.degree())+1);
    Row r = a.terms();
    const auto& d = b[b.degree()];
    while (r.size() >= b.terms().size()) {
        const auto k = r.size() - b.terms().size();
        BigInt q;
        if (d.bits() == 1) q = d.sign() > 0 ? r.back() : -r.back();
        else {
            q = r.back()/d;
            if (compare(q*d,r.back())) return false;
        }
        r.pop_back();
        for (int j = 0; j < b.degree(); ++j) if (!zero(b[j])) r[k+j] -= q*b[j];
        if (out) (*out)[k] = std::move(q);
        short_len(r);
    }
    return r.empty();
}

template<class T> T power(T x, int n) {
    if (!n) return T(1);
    if (n == 1) return x;
    T y = power(x*x, n/2);
    return (n & 1) ? x*y : std::move(y);
}

// Pseudo-remainder lc(b)^(m-n+1) * (a mod b). On a degree jump the skipped factors must be in the result too.
template<class T> void pseudo_remainder(std::vector<T>& a, const std::vector<T>& b) {
    const int n = int(b.size()) - 1;
    int steps = int(a.size()) - n;
    while (a.size() >= b.size()) {
        const auto k = a.size() - b.size();
        T top = std::move(a.back());
        a.pop_back();
        for (auto& t : a) if (!zero(t)) t = t * b.back();
        for (int j = 0; j < n; ++j)
            if (!zero(b[j])) a[k+j] = a[k+j] - b[j]*top;
        short_len(a);
        --steps;
    }
    if (steps && !a.empty()) {
        const T f = power(b.back(), steps);
        for (auto& t : a) t = t * f;
    }
}

// Subresultants (Brown-Traub). The same recursion in Z and Z[x]. The last nonzero remainder is the gcd up to
// content. On a final degree jump > 1 the constant remainder itself is not yet the resultant.
template<class T> T prs(std::vector<T> a, std::vector<T> b, std::vector<T>* divisor = nullptr) {
    short_len(a);
    short_len(b);
    bool reverse = false;
    if (a.size() < b.size()) {
        reverse = !(a.size() & 1) && !(b.size() & 1);
        a.swap(b);
    }
    if (b.empty()) {
        if (divisor) *divisor = std::move(a);
        return T();
    }
    int n = int(b.size()) - 1;
    int d = int(a.size() - b.size());
    T c = -power(b.back(),d);
    T beta((d & 1) ? 1 : -1);
    while (n > 0) {
        pseudo_remainder(a,b);
        if (a.empty()) {
            if (divisor) *divisor = std::move(b);
            return T();
        }
        for (auto& t : a) if (!zero(t)) t = divisible(t,beta);
        a.swap(b);
        d = int(a.size() - b.size());
        n -= d;
        if (!n && divisor) break;
        if (n) beta = -a.back()*power(c,d);
        c = d == 1 ? -b.back() : divisible(power(-b.back(),d),power(c,d-1));
    }
    if (divisor) *divisor = {T(1)};
    return reverse ? c : -c;
}

// One prime suffices as certificate of coprimality, provided both degrees are preserved. Otherwise the full
// computation follows.
bool coprime(const Poly& x, const Poly& y) {
    using U = std::uint64_t;
    constexpr U p = 1000000007;
    const auto image = [&](const Poly& f) {
        std::vector<U> r;
        r.reserve(f.terms().size());
        for (const auto& c : f.terms()) {
            const auto v = static_cast<std::int64_t>((c % BigInt(p)).approximation());
            r.push_back(v < 0 ? U(v) + p : U(v));
        }
        return r;
    };
    auto a = image(x), b = image(y);
    if (!a.back() || !b.back()) return false;
    if (a.size() < b.size()) a.swap(b);
    while (b.size() > 1) {
        while (a.size() >= b.size()) {
            auto k = a.size() - b.size();
            auto t = a.back();
            a.pop_back();
            for (std::size_t j = 0; j < k; ++j) a[j] = a[j]*b.back() % p;
            for (std::size_t j = k; j < a.size(); ++j)
                a[j] = (a[j]*b.back() + p*p - t*b[j-k]) % p;
            while (!a.empty() && !a.back()) a.pop_back();
        }
        if (a.empty()) return false;
        a.swap(b);
    }
    return true;
}
} // namespace

Poly operator+(const Poly& a, const Poly& b) {
    Row r = a.terms();
    if (b.degree() > a.degree()) r.resize(b.terms().size());
    for (int i = 0; i <= b.degree(); ++i) r[i] += b[i];
    return Poly(std::move(r));
}

Poly operator-(const Poly& a, const Poly& b) {
    Row r = a.terms();
    if (b.degree() > a.degree()) r.resize(b.terms().size());
    for (int i = 0; i <= b.degree(); ++i) r[i] -= b[i];
    return Poly(std::move(r));
}
Poly operator-(const Poly& a) { return Poly() - a; }

Poly operator*(const Poly& a, const Poly& b) {
    if (zero(a) || zero(b)) return {};
    Row r(std::size_t(a.degree()) + b.degree() + 1);
    for (int i = 0; i <= a.degree(); ++i) if (!zero(a[i]))
        for (int j = 0; j <= b.degree(); ++j) if (!zero(b[j]))
            r[i+j] += a[i]*b[j];
    return Poly(std::move(r));
}

Poly derivative(const Poly& a) {
    Row r;
    for (int i = 1; i <= a.degree(); ++i) r.push_back(BigInt(i)*a[i]);
    return Poly(std::move(r));
}

Poly prim(const Poly& a) {
    if (zero(a)) return {};
    BigInt g;
    for (const auto& t : a.terms()) {
        g = gcd(g,t);
        if (!compare(g,1)) return a[a.degree()].sign() > 0 ? a : -a;
    }
    if (a[a.degree()].sign() < 0) g = -g;
    Row r = a.terms();
    for (auto& t : r) t = t/g;
    return Poly(std::move(r));
}

Poly gcd(const Poly& a, const Poly& b) {
    if (zero(a)) return prim(b);
    if (zero(b)) return prim(a);
    if (!a.degree() || !b.degree() || coprime(a,b)) return 1;
    Row r;
    prs(prim(a).terms(),prim(b).terms(),&r);
    return prim(Poly(std::move(r)));
}

Poly part_exact(const Poly& a, const Poly& b) {
    if (zero(b)) throw std::domain_error("division by the zero polynomial");
    Row q;
    if (!parts(a,b,&q)) throw std::domain_error("polynomial not divisible");
    return Poly(std::move(q));
}

Poly squarefree(const Poly& a) {
    auto q = prim(a);
    if (q.degree() <= 1) return q;
    auto g = gcd(q,derivative(q));
    return g.degree() ? part_exact(q,g) : q;
}

BigInt resultant(const Poly& a, const Poly& b) { return prs(a.terms(),b.terms()); }
Poly resultant(std::vector<Poly> a, std::vector<Poly> b) {
    return prs(std::move(a),std::move(b));
}

namespace {
using Exp = std::int64_t;

// An isolating cell [u, u+1] * 2^-k. For integer bounds k can be negative.
Fraction grid_point(const BigInt& u, Exp k) {
    if (k <= 0) return Fraction(u.shift(-k));
    if (!u.sign()) return Fraction();
    // Make the denominator canonical without a general gcd at every refinement.
    auto t = u;
    while (k && t.sign()) {
        const auto half = t.right_floor(1);
        if (compare(half + half,t)) break;
        t = half;
        --k;
    }
    Fraction b(std::move(t));
    b.n = BigInt(1).shift(k);
    return b;
}

struct Grid {
    BigInt u;
    Exp k;
    explicit Grid(const Real& x) {
        const auto& l = x.low();
        const auto& h = x.high();
        const auto d = std::max(l.n.bits(),h.n.bits());
        auto left = l.t.shift(d - l.n.bits());
        auto right = h.t.shift(d - h.n.bits());
        const auto z = (right-left).bits() - 1;
        u = left.right_floor(z);
        k = Exp(d) - 1 - Exp(z);
    }
};

// Evaluation with the positive factor 2^(degree * max(k,0)).
BigInt value(const Poly& p, const BigInt& u, Exp k) {
    if (!u.sign() || p.degree() <= 0)
        return p[0].shift(k > 0 && p.degree() > 0 ? k*p.degree() : 0);
    auto y = p[p.degree()];
    if (k <= 0) {
        const auto t = u.shift(-k);
        for (int i = p.degree()-1; i >= 0; --i) y = y*t + p[i];
    } else {
        for (int i = p.degree()-1; i >= 0; --i)
            y = y*u + p[i].shift(k*(p.degree()-i));
    }
    return y;
}

// An integer computation also delivers the value for the next secant. For a filtered sign the given zero stays.
int grid_sign(const Poly& p,const BigInt& u,Exp k,BigInt* complete=nullptr) {
    if (p.degree()<=horner::maximum && k>=-384 && k<=384) {
        const double t=u.approximation();
        if (std::abs(t)<0x1p53) {
            double x=std::ldexp(t,-int(k));
            if (k<=0 && std::abs(x)<0x1p53) {
                // An integer that rounds to |d| < 2^53 is d itself.
                double r=0;
                int j=p.degree();
                for (;j>=0;--j) {
                    double a=p[j].approximation(),q=r*x;
                    if (!(std::abs(a)<0x1p53 && std::abs(q)<0x1p53)) break;
                    r=q+a;
                    if (!(std::abs(r)<0x1p53)) break;
                }
                if (j<0) {
                    WK_COUNT(polynomial,integer_double);
                    if (complete) *complete=BigInt(std::int64_t(r)); // k <= 0, scale 1
                    return (r>0)-(r<0);
                }
            }
            auto v=horner::sign(p,{x,0});
            if (v.sign) {
                if (v.stage==horner::Stage::is_double) WK_COUNT(polynomial,is_double);
                else WK_COUNT(polynomial,horner);
                return v.sign;
            }
        }
    }
    WK_COUNT(polynomial,integer);
    auto y=value(p,u,k);
    int s=y.sign();
    if (complete) *complete=std::move(y);
    return s;
}

// Replace z by 1 + z via Pascal.
void plus_one(Row& a) {
    for (std::size_t j = 1; j < a.size(); ++j)
        for (auto i = a.size(); i-- > j;) a[i-1] += a[i];
}

int swaps(const Row& a) {
    int s = 0, n = 0;
    for (const auto& t : a) if (const int v = t.sign()) {
        if (s && s != v && ++n > 1) return n;
        s = v;
    }
    return n;
}

// q(z) = (1+z)^n * p((l+h*z)/(1+z)), up to a positive scale. The right half becomes q(1+2z), the left half the
// same on the reversed row.
void right_half(Row& q) {
    plus_one(q);
    for (std::size_t i = 1; i < q.size(); ++i) q[i] = q[i].shift(i);
}

// Every non-leading term satisfies |a_i/a_n| <= 2^(e*(n-i)). The sum of the ratios to the leading term is
// strictly < 1 from 2^(e+1).
Exp bound(const Poly& p) {
    const int n = p.degree();
    const Exp b = Exp(p[n].bits());
    Exp e = 0;
    for (int i = 0; i < n; ++i) if (p[i].sign()) {
        const auto d = n-i;
        e = std::max(e, (Exp(p[i].bits())-b+d)/d);
    }
    return e+1;
}
} // namespace

Real::Real(const Fraction& q)
    : p_(std::make_shared<Poly>(Row{-q.t,q.n})), l_(q), h_(q), left_(0) {}

std::vector<Real> isolate(const Poly& f) {
    WK_TIME(roots);
    if (zero(f)) throw std::invalid_argument("the zero polynomial has infinitely many roots");
    if (!f.degree()) return {};
    auto p = std::make_shared<const Poly>(squarefree(f));
    const int n = p->degree();
    if (n == 1) return {Real(Fraction(-(*p)[0],(*p)[1]))};
    std::vector<Real> out;
    out.reserve(n);
    const Exp e = bound(*p);
    struct Cell { BigInt u; Exp k; Row q; };
    std::vector<Cell> stack;
    Row pos, neg;
    for (int i = 0; i <= n; ++i) {
        pos.push_back((*p)[i].shift(e*i));
        neg.push_back((i & 1) ? -pos.back() : pos.back());
    }
    std::reverse(pos.begin(),pos.end());
    plus_one(pos);
    std::reverse(pos.begin(),pos.end());
    std::reverse(neg.begin(),neg.end());
    plus_one(neg);
    stack.push_back({0,-e,std::move(pos)});
    if (!(*p)[0].sign()) stack.push_back({0,0,{}});
    stack.push_back({-1,-e,std::move(neg)});
    while (!stack.empty()) {
        auto v = std::move(stack.back());
        stack.pop_back();
        if (v.q.empty()) {
            out.emplace_back(grid_point(v.u,v.k));
            continue;
        }
        const int count = swaps(v.q);
        if (!count) continue;
        if (count == 1 && v.q.front().sign() && v.q.back().sign()) {
            out.push_back(Real(p,grid_point(v.u,v.k),grid_point(v.u+1,v.k),
                                 v.q.front().sign()));
            continue;
        }
        auto right = v.q;
        right_half(right);
        const bool middle = !right.front().sign();
        std::reverse(v.q.begin(),v.q.end());
        right_half(v.q);
        std::reverse(v.q.begin(),v.q.end());
        v.u += v.u;
        ++v.k;
        stack.push_back({v.u+1,v.k,std::move(right)});
        if (middle) stack.push_back({v.u+1,v.k,{}});
        stack.push_back(std::move(v));
    }
    return out;
}

void Real::refine() const {
    if (!left_) return;
    window_known_=false;
    auto r = Grid(*this);
    auto m = r.u+r.u+1;
    const auto s = grid_sign(*p_,m,r.k+1);
    auto b = grid_point(m,r.k+1);
    if (!s) {
        left_ = 0;
        l_ = h_ = b;
    } else if (s == left_) l_ = std::move(b);
    else h_ = std::move(b);
}

void Real::refine(int bits) const {
    if (!left_) return;
    // In [u,u+1] * 2^-k one of the two numerators is odd. For k > 0 the largest canonical denominator thus has
    // exactly k+1 bits.
    if (bits>0 && std::max(l_.n.bits(),h_.n.bits())>std::size_t(bits)) return;
    auto r = Grid(*this);
    if (r.k >= bits) return;
    window_known_=false;
    // Quadratic interval refinement (QIR). The secant estimates a subcell of width 2^-step. Only an exactly
    // proven sign change counts.
    Exp step = 2;
    BigInt a, b;
    bool known = false;
    while (r.k < bits) {
        step = std::min(step, bits-r.k);
        auto left = r.u.shift(step);
        BigInt i;
        if (step > 1) {
            if (!known) {
                a = value(*p_,r.u,r.k);
                b = value(*p_,r.u+1,r.k);
                known = true;
            }
            i = a.shift(step)/(a-b);
        }
        auto t = left+i;
        const auto k = r.k+step;
        BigInt first,second;
        const auto s = i.sign() ? grid_sign(*p_,t,k,&first) : left_;
        if (!s) {
            l_ = h_ = grid_point(t,k);
            left_ = 0;
            return;
        }
        const auto other = s == left_ ? t+1 : t-1;
        const auto sign2 = grid_sign(*p_,other,k,&second);
        if (!sign2) {
            l_ = h_ = grid_point(other,k);
            left_ = 0;
            return;
        }
        if (step == 1 || sign2 != s) {
            if (step == 1) r.u = sign2 == left_ ? other : t;
            else r.u = s == left_ ? t : other;
            r.k = k;
            // Both new bounds have the same positive scale 2^(degree*max(k,0)). The secant needs exactly these
            // values. A true zero was already handled above.
            known = k<bits && first.sign() && second.sign();
            if (known) {
                a=std::move(s==left_ ? first : second);
                b=std::move(s==left_ ? second : first);
            }
            step *= 2;
        } else {
            step /= 2;
        }
    }
    l_ = grid_point(r.u,r.k);
    h_ = grid_point(r.u+1,r.k);
}

int sign(const Poly& p, const Fraction& q) {
    if (p.degree() <= 0 || !q.sign()) return p[0].sign();
    const auto k = q.n.bits() - 1;
    if (!compare(q.n,BigInt(1).shift(k))) return grid_sign(p,q.t,Exp(k));
    if (auto z=horner::sign(p,horner::point(q)).sign) return z;
    auto y = p[p.degree()], d = q.n;
    for (int i = p.degree()-1; i >= 0; --i) {
        y = y*q.t + p[i]*d;
        if (i) d = d*q.n;
    }
    return y.sign();
}

namespace {
// Horner at the integer ends, always with the same denominator.
int interval_sign(const Poly& p, const Real& x) {
    const auto& l = x.low();
    const auto& h = x.high();
    // Test the whole isolation around the approximation of the left bound. The sign at the middle alone would
    // not suffice here.
    auto left=horner::point(l),right=horner::point(h);
    left.e=(std::abs(right.h-left.h)+(left.e+right.e))*(1+0x1p-49);
    if (auto z=horner::sign(p,left).sign) return z;
    const auto k = std::max(l.n.bits(),h.n.bits()) - 1;
    auto u = l.t.shift(k+1-l.n.bits()), v = h.t.shift(k+1-h.n.bits());
    auto a = p[p.degree()], b = a;
    for (int i = p.degree()-1; i >= 0; --i) {
        // The cell lies on one side of zero. For negative parameters the lower and upper multiplication factors
        // swap.
        if (u.sign() < 0) std::swap(a,b);
        auto aa = a*(a.sign() < 0 ? v : u);
        auto bb = b*(b.sign() < 0 ? u : v);
        auto t = p[i].shift(k*(p.degree()-i));
        a = aa+t;
        b = bb+t;
    }
    return a.sign() > 0 ? 1 : b.sign() < 0 ? -1 : 0;
}

void narrower(const Real& x) {
    if (x.exact_rational()) return;
    const auto k = Grid(x).k;
    x.refine(int(std::max<Exp>(8,k*2)));
}
} // namespace

int sign(const Poly& p, const Real& x) {
    if (p.degree() <= 0) return p[0].sign();
    if (&p == &x.poly()) return 0;
    bool tested = false;
    while (!x.exact_rational()) {
        if (const int s = interval_sign(p,x)) return s;
        if (!tested) {
            if (parts(p,x.poly(),nullptr)) return 0;
            // The gcd divides a square-free polynomial with exactly one root in the closed interval. A sign
            // change proves zero.
            const auto g = gcd(p,x.poly());
            if (g.degree() && sign(g,x.low()) != sign(g,x.high())) return 0;
            tested = true;
        }
        narrower(x);
    }
    return sign(p,x.low());
}

int compare(const Real& a, const Real& b) {
    if (&a == &b) return 0;
    bool tested = false;
    for (;;) {
        if (a.exact_rational() && b.exact_rational()) return compare(a.low(),b.low());
        if (compare(a.high(),b.low()) <= 0) return -1;
        if (compare(b.high(),a.low()) <= 0) return 1;
        // Copies of the same isolation can overlap only for the same root. Refinement can only shrink those
        // intervals.
        if (&a.poly() == &b.poly()) return 0;
        if (a.exact_rational()) return -sign(Poly(Row{-a.low().t,a.low().n}),b);
        if (b.exact_rational()) return sign(Poly(Row{-b.low().t,b.low().n}),a);
        if (!tested) {
            const auto g = gcd(a.poly(),b.poly());
            if (g.degree()) {
                const auto& l = compare(a.low(),b.low()) >= 0 ? a.low() : b.low();
                const auto& h = compare(a.high(),b.high()) <= 0 ? a.high() : b.high();
                if (sign(g,l) != sign(g,h)) return 0;
            }
            tested = true;
        }
        narrower(a);
        narrower(b);
    }
}

namespace {
enum class Operation { plus, min, mul, part };

Fraction apply_map(Operation op, const Fraction& a, const Fraction& b) {
    switch (op) {
    case Operation::plus: return a+b;
    case Operation::min: return a-b;
    case Operation::mul: return a*b;
    case Operation::part: return a/b;
    }
    throw std::logic_error("unknown operation");
}

Poly definition(const Real& x) {
    if (x.exact_rational()) return Poly(Row{-x.low().t,x.low().n});
    return x.poly();
}

// Let y=b and x the result. After substituting a, its definition is A(x-y), A(x+y), y^m A(x/y) or A(x*y),
// respectively.
Poly eliminate(Operation op, const Poly& a, const Poly& b) {
    const int m = a.degree();
    std::vector<Poly> f, g;
    for (const auto& c : b.terms()) g.emplace_back(c);
    if (op == Operation::plus || op == Operation::min) {
        const Poly x = Poly::x();
        f.emplace_back(a[m]);
        for (int i = m-1; i >= 0; --i) {
            f.emplace_back();
            for (int j = m-i; j > 0; --j)
                f[j] = f[j]*x + (op == Operation::plus ? -f[j-1] : f[j-1]);
            f[0] = f[0]*x + a[i];
        }
    } else {
        f.resize(m+1);
        for (int i = 0; i <= m; ++i) {
            Row r(i+1);
            r.back() = a[i];
            f[op == Operation::mul ? m-i : i] = Poly(std::move(r));
        }
        // y=0 can be a side root of b. In a division this factor must never contribute; with A(0)=0 it would
        // make the resultant identically zero.
        if (op == Operation::part && !b[0].sign()) g.erase(g.begin());
    }
    return resultant(std::move(f),std::move(g));
}

Real calc(Operation op, const Real& a, const Real& b) {
    if (op == Operation::part) {
        if (!sign(Poly::x(),b)) throw std::domain_error("division by zero");
        while (b.low().sign()*b.high().sign() <= 0) narrower(b);
    }
    if (a.exact_rational() && b.exact_rational())
        return Real(apply_map(op,a.low(),b.low()));
    if (op == Operation::min && &a == &b) return 0;
    if (op == Operation::part && &a == &b) return 1;
    auto candidates = isolate(eliminate(op,definition(a),definition(b)));
    while (candidates.size() > 1) {
        Fraction l = apply_map(op,a.low(),b.low()), h = l;
        for (auto u : {&a.low(),&a.high()}) for (auto v : {&b.low(),&b.high()}) {
            auto t = apply_map(op,*u,*v);
            if (compare(t,l) < 0) l = t;
            if (compare(t,h) > 0) h = t;
        }
        auto away = [&](const Real& t) {
            return compare(t.high(),l) < 0 || compare(t.low(),h) > 0;
        };
        candidates.erase(std::remove_if(candidates.begin(),candidates.end(),away),candidates.end());
        if (candidates.size() > 1) {
            narrower(a);
            narrower(b);
            for (auto& t : candidates) narrower(t);
        }
    }
    if (candidates.empty()) throw std::logic_error("no root for the algebraic operation");
    return std::move(candidates.front());
}
} // namespace

Real operator+(const Real& a, const Real& b) { return calc(Operation::plus,a,b); }
Real operator-(const Real& a, const Real& b) { return calc(Operation::min,a,b); }
Real operator-(const Real& a) { return Real(0)-a; }
Real operator*(const Real& a, const Real& b) { return calc(Operation::mul,a,b); }
Real operator/(const Real& a, const Real& b) { return calc(Operation::part,a,b); }

Real square_root(const Real& a) {
    const auto x = Poly::x();
    const auto s = sign(x,a);
    if (s < 0) throw std::domain_error("negative radicand");
    if (!s) return 0;
    if (a.exact_rational()) {
        auto t = a.low().t.root_floor(), n = a.low().n.root_floor();
        if (!compare(t*t,a.low().t) && !compare(n*n,a.low().n))
            return Real(Fraction(t,n));
    }
    auto p = definition(a);
    Row c(2*p.degree()+1);
    for (int i = 0; i <= p.degree(); ++i) c[2*i] = p[i];
    auto l = x*x*a.low().n-a.low().t;
    auto h = x*x*a.high().n-a.high().t;
    for (auto& w : isolate(Poly(std::move(c))))
        if (sign(x,w) > 0 && sign(l,w) >= 0 && sign(h,w) <= 0) return w;
    throw std::logic_error("no positive square root");
}

} // namespace algebra
