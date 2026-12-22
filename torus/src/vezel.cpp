// Bivariate integer polynomials in (t, s): differentiation, reduction, specialization and elimination along
// fibers.
#include "vezel.h"
#include "filter.h"
#include <algorithm>
#include <stdexcept>
namespace revolution::detail {
using algebra::sign;
using algebra::isolate;
using algebra::part_exact;
using algebra::prim;

void short_len(Biv& f) {
    while (!f.empty() && f.back().degree()<0) f.pop_back();
}
Biv mul(const Biv& a,const Biv& b) {
    if (a.empty() || b.empty()) return {};
    Biv c(a.size()+b.size()-1);
    for (size_t i=0;i<a.size();++i)
        for (size_t j=0;j<b.size();++j) c[i+j]=c[i+j]+a[i]*b[j];
    short_len(c);
    return c;
}
Biv min(Biv a,const Biv& b) {
    if (a.size()<b.size()) a.resize(b.size());
    for (size_t i=0;i<b.size();++i) a[i]=a[i]-b[i];
    short_len(a);
    return a;
}
Biv ds(const Biv& a) {
    Biv r;
    for (size_t j=1;j<a.size();++j) r.push_back(a[j]*Poly(j));
    short_len(r);
    return r;
}
Biv dt(Biv a) {
    for (auto& x:a) x=derivative(x);
    short_len(a);
    return a;
}
Poly volume(const Biv& a) {
    Poly g;
    for (auto& x:a) {
        g=gcd(g,x);
        if (!g.degree()) break;
    }
    return g;
}
static Biv clean(Biv a) {
    short_len(a);
    if (a.empty()) return a;
    auto d=volume(a);
    if (d.degree()>0) for (auto& x:a) x=part_exact(x,d);
    BigInt g;
    for (auto& x:a) for (auto& c:x.terms()) g=gcd(g,c);
    if (g.bits()>1) for (auto& x:a) x=part_exact(x,g);
    return a;
}
static void short_at(Biv& a,const Real* t) {
    while (!a.empty() && (t ? !sign(a.back(),*t) : a.back().degree()<0)) a.pop_back();
}
// Pseudo-division over Q(t), or specialized at an isolated root.
static Biv part(Biv a,const Biv& b,const Real* t=nullptr,bool quotient=false) {
    if (b.empty()) throw std::logic_error("empty divisor");
    Biv q;
    if (quotient && a.size()>=b.size()) q.resize(a.size()-b.size()+1);
    while (a.size()>=b.size()) {
        auto k=a.size()-b.size();
        auto top=a.back(); a.pop_back();
        if (quotient) {
            for (auto& x:q) x=x*b.back();
            q[k]=top;
        }
        for (auto& x:a) x=x*b.back();
        for (size_t i=0;i+1<b.size();++i) a[i+k]=a[i+k]-top*b[i];
        short_at(a,t);
    }
    if (quotient && !a.empty()) throw std::logic_error("remainder after factorization");
    return clean(quotient ? q : a);
}
static Biv divisor(Biv a,Biv b,const Real* t=nullptr) {
    while (b.size()>1) {
        Biv r=part(a,b,t);
        a=std::move(b); b=std::move(r);
    }
    return b.empty() ? a : Biv{1};
}
Biv reduce(Biv a) {
    a=clean(a);
    if (a.size()<=1) return a;
    if (resultant(a,ds(a)).degree()<0) a=part(a,divisor(a,ds(a)),nullptr,true);
    return a;
}

Poly fill(const Poly& f,const Poly& x,const Poly& y,int n) {
    if (f.degree()<0) return {};
    Poly p=f[n],d=1;
    for (int j=n-1;j>=0;--j) {
        d=d*y;
        p=p*x+f[j]*d;
    }
    return p;
}
static int height(const Biv& a) {
    int m=-1;
    for (auto& x:a) m=std::max(m,x.degree());
    return m;
}
Poly fill_s(const Biv& f, const Fraction& s) {
    Poly r;
    BigInt d=1;
    for (size_t i=f.size();i--;) {
        r=r*s.t+f[i]*d;
        d=d*s.n;
    }
    return r;
}
Poly fill_t(const Biv& f,const Fraction& t) {
    int n=height(f);
    std::vector<BigInt> c;
    for (auto& p:f) c.push_back(fill(p,t.t,t.n,n)[0]);
    return Poly(std::move(c));
}
Poly fill(const Biv& f,const Pair& a) {
    int n=height(f);
    Poly p,d=1;
    for (size_t i=f.size();i--;) {
        p=p*a.S+fill(f[i],a.T,a.D,n)*d;
        d=d*a.E;
    }
    return p;
}
Pair fixed(const Real& t,const Real& s) {
    if (t.exact_rational()) return {t,s,s,t.low().t,t.low().n,Poly::x(),1};
    if (s.exact_rational()) return {t,s,t,Poly::x(),1,s.low().t,s.low().n};
    throw std::logic_error("two independent parameters");
}
static bool in_cell(const Real& s) {
    return compare(s,-1)>=0 && compare(s,1)<=0;
}
// Substitute z=s+k*t in F. The coefficients are now in Z[z], ascending in t.
static Biv shift(const Biv& f,int k) {
    Biv r;
    for (size_t i=f.size();i--;) {
        r=mul(r,{Poly::x(),-k});
        if (r.size()<f[i].terms().size()) r.resize(f[i].terms().size());
        for (int j=0;j<=f[i].degree();++j) r[j]=r[j]+f[i][j];
        short_len(r);
    }
    return r;
}
static Poly power(const Poly& p,int n) {
    if (!n) return 1;
    if (n==1) return p;
    auto m=power(p*p,n/2);
    return n%2 ? m*p : m;
}
// The penultimate subresultant gives the linear relation between t and z. The scaling follows the same
// Brown-Traub recursion as algebra::resultant.
static Biv relation(Biv a,Biv b) {
    if (a.size()<b.size()) a.swap(b);
    if (b.size()<=2) return b;
    int d=int(a.size()-b.size());
    Poly c=-power(b.back(),d),beta=d%2 ? 1 : -1;
    while (b.size()>2) {
        int n=int(a.size()-b.size())+1;
        while (a.size()>=b.size()) {
            auto k=a.size()-b.size();
            auto top=a.back(); a.pop_back();
            for (auto& x:a) x=x*b.back();
            for (size_t i=0;i+1<b.size();++i) a[i+k]=a[i+k]-b[i]*top;
            short_len(a); --n;
        }
        if (a.empty()) return {};
        auto factor=power(b.back(),n);
        for (auto& x:a) x=part_exact(x*factor,beta);
        a.swap(b);
        d=int(a.size()-b.size());
        if (b.size()<=2) break;
        beta=-a.back()*power(c,d);
        c=d==1 ? -b.back() : part_exact(power(-b.back(),d),power(c,d-1));
    }
    return b;
}
static bool same(const Real& t,const Poly& a,const Poly& d,const Real& x) {
    return sign(a*t.low().n-d*t.low().t,x)>=0 &&
           sign(a*t.high().n-d*t.high().t,x)<=0;
}
static void combination(std::vector<Pair>& out,const Real& t,Biv f,const Real& chosen) {
    short_at(f,&t);
    if (f.size()<=1) return;
    if (f.size()==2) {
        int sense=sign(f[1],t);
        auto a=-f[0]*sense,d=f[1]*sense;
        if (same(chosen,a,d,t)) out.push_back({t,chosen,t,Poly::x(),1,a,d});
        return;
    }
    for (int i:{0,-1,1}) {
        if (!sign(fill_s(f,i),t) && compare(chosen,i)) {
            combination(out,t,part(f,{-i,1},&t,true),chosen);
            return;
        }
    }
    // Split common roots before choosing the primitive element.
    auto discr=resultant(f,ds(f));
    if (!sign(discr,t)) {
        auto g=divisor(f,ds(f),&t);
        if (g.size()<=1) throw std::logic_error("missing multiple root");
        combination(out,t,g,chosen);
        if (out.empty()) combination(out,t,part(f,g,&t,true),chosen);
        return;
    }
    if (t.exact_rational()) {
        for (auto& s:isolate(fill_t(f,t.low()))) if (in_cell(s)) out.push_back(fixed(t,s));
        return;
    }
    auto q=part_exact(t.poly(),gcd(t.poly(),discr));
    if (q.degree()==1) {
        combination(out,Real(Fraction(-q[0],q[1])),f,chosen);
        return;
    }
    Biv a;
    for (auto& c:q.terms()) a.emplace_back(c);
    for (int k=0;;++k) {
        Biv b=shift(f,k);
        auto p=prim(resultant(a,b));
        if (p.degree()!=q.degree()*int(f.size()-1) || gcd(p,derivative(p)).degree()>0) continue;
        auto l=relation(a,b);
        if (l.size()!=2 || gcd(l[1],p).degree()>0) continue;
        auto g=gcd(l[0],l[1]);
        auto A=part_exact(-l[0],g), D=part_exact(l[1],g);
        for (auto& z:isolate(p)) {
            auto T=A,d=D;
            if (sign(d,z)<0) { T=-T; d=-d; }
            if (!same(t,T,d,z)) continue;
            auto S=Poly::x()*d-T*k;
            if (!same(chosen,S,d,z)) continue;
            out.push_back({t,chosen,z,T,d,S,d});
            return;
        }
        return;
    }
}
// A Cauchy index over an isolated s root gives the sign of g at that root. All coefficients are evaluated at
// the same t.
static void shrink(Biv& a,const Real& t) {
    auto& p=t.poly();
    for (int j=height(a);j>=p.degree();--j) {
        std::vector<BigInt> c(j-p.degree());
        c.insert(c.end(),p.terms().begin(),p.terms().end());
        Poly h(std::move(c));
        for(auto& x:a) x=x*p[p.degree()]-h*x[j];
    }
    short_at(a,&t);
    BigInt g;
    for (auto& x:a) for (auto& y:x.terms()) {
        g=gcd(g,y);
        if (g.bits()==1) return;
    }
    if (g.sign()) for (auto& x:a) x=part_exact(x,g);
}
static Biv rest(Biv a,const Biv& b,const Real& t) {
    int sign_factor=1;
    const auto s=sign(b.back(),t);
    while (a.size()>=b.size()) {
        auto k=a.size()-b.size();
        auto top=a.back(); a.pop_back();
        for (auto& x:a) x=x*b.back();
        for (size_t j=0;j+1<b.size();++j) a[k+j]=a[k+j]-top*b[j];
        sign_factor*=s;
        shrink(a,t);
    }
    if (sign_factor<0) for (auto& x:a) x=-x;
    return a;
}
static std::vector<Biv> chain(Biv a,Biv b,const Real& t) {
    shrink(a,t); shrink(b,t);
    if (a.empty()) throw std::logic_error("vertical component");
    b=rest(b,a,t);
    std::vector<Biv> row{a};
    while (!b.empty()) {
        row.push_back(b);
        auto r=rest(a,b,t);
        for (auto& x:r) x=-x;
        a=std::move(b); b=std::move(r);
    }
    return row;
}
static int swap_ends(const std::vector<Biv>& row,const Real& t,const Fraction& s) {
    int n=0,prior=0;
    for (auto& f:row) {
        int i=sign(fill_s(f,s),t);
        if (i && prior && i!=prior) ++n;
        if (i) prior=i;
    }
    return n;
}
int sign_at(const Biv& f,const Biv& g,const Pair& a) {
    if (g.empty()) return 0;
    if (a.s.exact_rational()) return sign(fill_s(g,a.s.low()),a.t);
    if (a.t.exact_rational()) return sign(fill_t(g,a.t.low()),a.s);
    if (g.size()==1) return sign(g.front(),a.t);
    using algebra::filter::Interval;
    auto band=[](const Real& x) {
        x.refine(64);
        auto b=x.approximation();
        return Interval(algebra::filter::down(b.first),algebra::filter::op(b.second));
    };
    auto t=band(a.t),s=band(a.s);
    Interval v(0);
    for (size_t j=g.size();j--;) {
        Interval w(0);
        for (int i=g[j].degree();i>=0;--i) w=w*t+Interval(g[j][i]);
        v=v*s+w;
    }
    if (std::isfinite(v.l) && std::isfinite(v.h) && v.sign()) return v.sign();
    if (!a.coupled) return sign(fill(g,a),a.x);
    auto row=chain(f,mul(ds(f),g),a.t);
    return swap_ends(row,a.t,a.s.low())-swap_ends(row,a.t,a.s.high());
}
Pair unite(const Biv& f,const Pair& a) {
    if (!a.coupled) return a;
    if (a.t.exact_rational() || a.s.exact_rational()) return fixed(a.t,a.s);
    // When s itself already separates the wanted solution, the linear subresultant gives t without a new
    // elimination with z=s+k*t.
    Biv p;
    for (auto& c:a.t.poly().terms()) p.emplace_back(c);
    auto l=relation(p,shift(f,0));
    if (l.size()==2 && sign(l[1],a.s)) {
        auto g=gcd(l[0],l[1]);
        auto t=part_exact(-l[0],g),d=part_exact(l[1],g);
        if (sign(d,a.s)<0) { t=-t; d=-d; }
        auto x=a.s;
        auto h=gcd(x.poly(),l[1]);
        if (h.degree()>0) {
            for (auto& s:isolate(part_exact(x.poly(),h))) {
                if (!compare(s,x)) { x=s; break; }
            }
        }
        return {a.t,a.s,x,t,d,Poly::x(),1};
    }
    std::vector<Pair> candidates;
    combination(candidates,a.t,f,a.s);
    for (auto& candidate:candidates) if (!compare(candidate.s,a.s)) return candidate;
    throw std::logic_error("no common primitive element");
}
std::vector<Pair> fiber(const Biv& f,const Real& t) {
    std::vector<Pair> out;
    if (t.exact_rational()) {
        for (auto& s:isolate(fill_t(f,t.low()))) if (in_cell(s)) out.push_back(fixed(t,s));
        return out;
    }
    auto row=chain(f,ds(f),t);
    if (swap_ends(row,t,-1)==swap_ends(row,t,1) && sign(fill_s(f,-1),t)) return out;
    auto q=t.poly();
    auto special=[&](const Poly& g) {
        if (g.degree()<1) return;
        auto d=gcd(q,g);
        if (d.degree()>0) q=sign(d,t) ? part_exact(q,d) : d;
    };
    special(f.back());
    special(fill_s(f,-1));
    special(fill_s(f,1));
    Biv linear;
    if (row.back().size()==2) {
        auto r=clean(relation(f,ds(f)));
        if (r.size()==2 && sign(r[1],t)) {
            if (sign(r[1],t)<0) { r[0]=-r[0]; r[1]=-r[1]; }
            Pair candidate{t,0,t,Poly::x(),1,-r[0],r[1]};
            if (!sign(fill(f,candidate),t) && !sign(fill(ds(f),candidate),t)) linear=r;
        }
    }
    Biv a;
    for (auto& c:q.terms()) a.emplace_back(c);
    auto p=resultant(a,shift(f,0));
    // Remove the known double factors before isolating roots. The common divisor holds for all specializations
    // described by q where the degrees of the remainder sequence are preserved.
    if (row.back().size()>1) {
        auto h=prim(resultant(a,shift(linear.empty()?row.back():linear,0)));
        if (h.degree()>0) {
            try { auto restp=part_exact(p,h); part_exact(restp,h); p=std::move(restp); }
            catch (const std::domain_error&) { /* another specialization in q */ }
        }
    }
    for (auto& s:isolate(p)) {
        if (!in_cell(s)) continue;
        if (s.exact_rational()) {
            if (!sign(fill_s(f,s.low()),t)) out.push_back(fixed(t,s));
        } else if (swap_ends(row,t,s.low())>swap_ends(row,t,s.high())) {
            if (!linear.empty() && same(s,-linear[0],linear[1],t))
                out.push_back({t,s,t,Poly::x(),1,-linear[0],linear[1]});
            else out.push_back({t,s,0,{},{},{},{},true});
        }
    }
    return out;
}
}
