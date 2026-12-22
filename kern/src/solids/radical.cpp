// Computing with linear combinations of roots: add, multiply, divide and compare exactly.
#include "telprofiel.h"
#include "solids/radical.h"
#include "filter.h"
#include <cmath>

namespace wkern::freeform {
using Z=BigInt;
using Q=algebra::Fraction;
using X=algebra::Real;
using P=algebra::Poly;
using R=Radical;

void R::append(const Z& w,const Q& a) {
    if (!a.sign()) return;
    if (w.bits()==1) { base=base+a; return; }
    for (auto it=terms.begin();it!=terms.end();++it) {
        const auto& d=it->first;
        Q f=1;
        if (compare(w,d)) {
            const Z t=w*d,u=t.root_floor();
            if (compare(t,u*u)) continue;
            f=Q(u,d);
        }
        it->second=it->second+a*f;
        if (!it->second.sign()) terms.erase(it);
        return;
    }
    auto s=w.root_floor();
    if (compare(w,s*s)) terms.emplace_back(w,a);
    else base=base+a*s;
}
R R::root(const Q& a) {
    if (a.sign()<0) throw std::domain_error("negative radicand");
    R r;
    if (a.sign()) r.append(a.t*a.n,Q(1,a.n));
    return r;
}
R R::operator-() const {
    R r(-base);
    for (auto& t:terms) r.terms.emplace_back(t.first,-t.second);
    return r;
}
R operator+(const R& a,const R& b) {
    if (a.rational()) {
        R r=b;
        if (a.base.sign()) r.base=r.base+a.base;
        return r;
    }
    R r=a;
    if (b.base.sign()) r.base=r.base+b.base;
    for (auto& t:b.terms) r.append(t.first,t.second);
    return r;
}
R operator-(const R& a,const R& b) {
    if (b.rational()) {
        R r=a;
        if (b.base.sign()) r.base=r.base-b.base;
        return r;
    }
    return a+(-b);
}
R operator*(const R& a,const R& b) {
    // Rational scaling does not change the square classes. Avoid repeated integer root extractions for the same
    // direction.
    if (a.rational() || b.rational()) {
        const auto& q=a.rational()?a.base:b.base;
        if (!q.sign()) return R{};
        const auto& x=a.rational()?b:a;
        if (q.n.bits()==1 && q.t.bits()==1) return q.sign()>0 ? x:-x;
        R r;
        if (x.base.sign()) r.base=x.base*q;
        for (auto& t:x.terms) r.terms.emplace_back(t.first,t.second*q);
        return r;
    }
    R r(a.base*b.base);
    if (a.base.sign()) for (auto& t:b.terms) r.terms.emplace_back(t.first,t.second*a.base);
    for (auto& t:a.terms) {
        if (b.base.sign()) r.append(t.first,t.second*b.base);
        for (auto& u:b.terms) {
            if (!compare(t.first,u.first)) r.base=r.base+t.second*u.second*t.first;
            else {
                auto g=gcd(t.first,u.first);
                r.append((t.first/g)*(u.first/g),t.second*u.second*g);
            }
        }
    }
    return r;
}
R operator/(const R& a,const R& b) {
    if (b.rational()) {
        R r(a.base/b.base);
        for (auto& t:a.terms) r.terms.emplace_back(t.first,t.second/b.base);
        return r;
    }
    if (b.terms.size()!=1) throw Unsupported("multiple root divisor");
    const auto& t=b.terms[0];
    R v=b;
    v.terms[0].second=-t.second;
    return (a*v)/R(b.base*b.base-t.first*t.second*t.second);
}

// Write this number as k + m w if both numbers belong to the same quadratic field. Also compare different
// representations of the same square class without factoring the radicands.
bool R::linear(const R& w,Q& k,Q& m) const {
    if (rational()) { k=base; m=0; return true; }
    if (terms.size()!=1 || w.terms.size()!=1) return false;
    auto& a=terms[0];
    auto& b=w.terms[0];
    Q factor=1;
    if (compare(a.first,b.first)) {
        Z v=a.first*b.first,s=v.root_floor();
        if (compare(s*s,v)) return false;
        factor=Q(s,b.first);
    }
    m=a.second*factor/b.second;
    k=base-m*w.base;
    return true;
}

int R::sign() const {
    if (rational()) return base.sign();
    if (terms.size()==1 && (!base.sign() || terms[0].second.sign()==base.sign()))
        return terms[0].second.sign();
    using namespace algebra::filter;
    auto ven=[](const Q& q) { auto x=q.value(); return Interval(down(x),op(x)); };
    auto sum=ven(base);
    for (auto& t:terms) {
        Interval w(t.first);
        sum=sum+ven(t.second)*Interval(down(std::sqrt(w.l)),op(std::sqrt(w.h)));
    }
    if (int s=sum.sign()) { WK_COUNT(radical,interval); return s; }
    WK_COUNT(radical,integer);
    if (terms.size()==1) {
        auto& t=terms[0];
        return base.sign()*compare(base*base,t.second*t.second*t.first);
    }
    // The remaining square classes are linearly independent over Q.
    for (std::size_t bits=96;;bits*=2) {
        auto l=base,h=base;
        for (auto& t:terms) {
            auto a=t.first.shift(2*bits).root_floor(),n=Z(1).shift(bits);
            int k=t.second.sign()>0 ? 0:1;
            l=l+t.second*Q(a+k,n);
            h=h+t.second*Q(a+(1-k),n);
        }
        if (l.sign()>0 || h.sign()<0) return l.sign();
    }
}
double R::value() const {
    double r=base.value();
    for (auto& t:terms) r+=std::sqrt(t.first.approximation())*t.second.value();
    return r;
}
X R::real() const {
    X x(base);
    for (auto& t:terms) x=x+square_root(X(Q(t.first)))*X(t.second);
    return x;
}

namespace {
// Integer polynomial divided by a positive integer.
struct Expression { P p; Z d=1; };
Expression take(const Expression& a,const algebra::Extension& u) {
    int n=a.p.degree();
    P v(a.p[n]);
    Z d=1;
    for (int j=n-1;j>=0;--j) {
        d=d*u.d[0];
        v=v*u.t+a.p[j]*d;
    }
    // Reduce in Q[t]/(f). The chosen t is kept in the extension.
    auto& f=u.y.poly();
    int m=f.degree();
    while (v.degree()>=m) {
        std::vector<Z> row(v.degree()-m+1);
        row.back()=v[v.degree()];
        v=v*f[m]-P(std::move(row))*f;
        d=d*f[m];
    }
    d=d*a.d;
    Z g=d;
    for (auto& c:v.terms()) g=gcd(g,c);
    if (g.bits()>1) { d=d/g; v=part_exact(v,P(g)); }
    if (d.sign()<0) return {-v,-d};
    return {v,d};
}
}

algebra::Point radical_point(std::array<R,3> a,std::array<R,3> b,R w) {
    // The common parameter covers only the roots that actually occur in this point. Introduce the nested root
    // last. A normal vector often has one common irrational factor. Include it in the last root, so the degree
    // does not double needlessly.
    for (auto& m:b) if (m.terms.size()==1 && !m.base.sign()) {
        R t=m;
        if (t.sign()<0) t=-t;
        auto e=b;
        for (auto& x:e) x=x/t;
        if (e[0].rational() && e[1].rational() && e[2].rational()) {
            w=w*(t*t);
            b=std::move(e);
        }
        break;
    }
    if (w.rational()) {
        auto t=R::root(w.fraction());
        for (int j=0;j<3;++j) a[j]=a[j]+b[j]*t;
        b={}; w=0;
    }
    if (!b[0].sign() && !b[1].sign() && !b[2].sign()) w=0;
    X y(0);
    std::vector<Z> rad{1};
    std::vector<Expression> p{{P(1),1}};
    auto find=[&](const Z& v)->std::pair<std::size_t,Q> {
        for (std::size_t j=0;j<rad.size();++j) {
            auto u=v*rad[j],s=u.root_floor();
            if (!compare(u,s*s)) return {j,Q(s,rad[j])};
        }
        return {rad.size(),1};
    };
    auto widen=[&](const R& r) {
        for (auto& t:r.terms) {
            if (find(t.first).first<rad.size()) continue;
            auto u=extend(y,P(t.first));
            for (auto& e:p) e=take(e,u);
            auto n=p.size();
            for (std::size_t j=0;j<n;++j) {
                rad.push_back(rad[j]*t.first);
                p.push_back({p[j].p*u.w,p[j].d*u.d[0]});
            }
            y=std::move(u.y);
        }
    };
    for (auto& t:a) widen(t);
    for (auto& t:b) widen(t);
    widen(w);
    auto shape=[&](const R& r) {
        Expression e{P(r.base.t),r.base.n};
        for (auto& t:r.terms) {
            auto [j,f]=find(t.first);
            auto q=t.second*f;
            auto n=q.n*p[j].d;
            e.p=e.p*n+p[j].p*(q.t*e.d);
            e.d=e.d*n;
        }
        auto g=e.d;
        for (auto& c:e.p.terms()) g=gcd(g,c);
        if (g.bits()>1) { e.p=part_exact(e.p,P(g)); e.d=e.d/g; }
        return e;
    };
    std::array<Expression,3> v;
    for (int j=0;j<3;++j) v[j]=shape(a[j]);
    if (w.sign()) {
        auto r=shape(w);
        auto u=extend(y,r.p*r.d);
        for (int j=0;j<3;++j) {
            auto m=take(v[j],u),n=take(shape(b[j]),u);
            Z d=n.d*r.d*u.d[0];
            v[j]={m.p*d+n.p*u.w*m.d,m.d*d};
        }
        y=std::move(u.y);
    }
    Z d=1;
    for (auto& e:v) d=(d/gcd(d,e.d))*e.d;
    std::array<P,3> xyz;
    for (int j=0;j<3;++j) xyz[j]=v[j].p*(d/v[j].d);
    return algebra::Point(y,std::move(xyz),P(d));
}
}
