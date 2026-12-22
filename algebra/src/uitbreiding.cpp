// Quadratic extension Q[x,w]/(p, w² - rad) and the parameter y = t + k·√rad(t) of a point.
#include "punt.h"
#include "ruimte.h"

namespace algebra {
namespace {
using namespace detail;

// Multiplication by x and by w, respectively, in Q[x,w]/(p,w²-rad).
Space quadratic(const Poly& p,const Poly& rad) {
    const int n=p.degree(), m=2*n;
    Space r{{},1};
    for (auto& a:r.m) a=Matrix(m,Row(m));
    std::vector<std::pair<Poly,BigInt>> columns;
    auto add=[&](Poly a, BigInt d) {
        while (a.degree()>=n) {
            const auto v=a[a.degree()], h=p[n], g=gcd(h,v);
            Row b(a.degree()-n+1);
            b.back()=v/g;
            d=d*(h/g);
            a=a*(h/g)-p*Poly(std::move(b));
        }
        auto g=d;
        for (const auto& c:a.terms()) g=gcd(g,c);
        if (g.bits()>1) { d=d/g; a=part_exact(a,Poly(g)); }
        columns.emplace_back(a,d);
        r.d=lcm(r.d,d);
    };
    Row xn(n+1); xn[n]=1;
    add(Poly(std::move(xn)),1);
    add(rad,1);
    for (int i=1;i<n;++i)
        add(columns.back().first*Poly::x(),columns.back().second);
    for (int j=0;j<n;++j) {
        r.m[1][j][n+j]=r.d;
        auto& c=columns[j+1];
        for (int i=0;i<n;++i)
            r.m[1][n+j][i]=c.first[i]*(r.d/c.second);
        for (int b:{0,n}) {
            if (j<n-1) r.m[0][b+j][b+j+1]=r.d;
            else for (int i=0;i<n;++i)
                r.m[0][b+j][b+i]=columns[0].first[i]*(r.d/columns[0].second);
        }
    }
    return r;
}
}

Extension extend(const Real& t, const Poly& rad) {
    const int s=sign(rad,t);
    if (s<0) throw std::domain_error("negative radicand");
    if (!s) return {t,Poly::x(),0,1};
    if (rad.degree()==0) {
        BigInt w=rad[0].root_floor();
        if (!compare(w*w,rad[0])) return {t,Poly::x(),w,1};
    }
    auto p=t.exact_rational() ? Poly::x()*t.low().n-t.low().t : t.poly();
    // Remove zeros where w=0. The chosen t is not one of them.
    p=part_exact(p,gcd(p,rad));
    const auto space=quadratic(p,rad);
    Shape v;
    BigInt k=1;
    while (!convert(space,k,v)) k+=1;
    // The parameter is y=t+k*sqrt(rad(t)), with k positive.
    auto rel=[&](const Fraction& a) {
        Poly u=Poly::x()*a.n-a.t;
        if (sign(u,t)>=0) return 1;
        return sign(rad*(k*k*a.n*a.n)-u*u,t);
    };
    for (auto& y:isolate(v.f)) {
        if (rel(y.low())>=0 && rel(y.high())<=0)
            return {y,v.p[0],v.p[1],v.d};
    }
    throw std::logic_error("missing primitive element");
}
} // namespace algebra
