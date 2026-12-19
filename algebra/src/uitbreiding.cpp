// Kwadratische uitbreiding Q[x,w]/(p, w² - rad) en de parameter y = t + k·√rad(t) van een punt.
#include "punt.h"
#include "ruimte.h"

namespace algebra {
namespace {
using namespace detail;

// Vermenigvuldiging met x respectievelijk w in Q[x,w]/(p,w²-rad).
Ruimte kwadratisch(const Poly& p,const Poly& rad) {
    const int n=p.graad(), m=2*n;
    Ruimte r{{},1};
    for (auto& a:r.m) a=Matrix(m,Rij(m));
    std::vector<std::pair<Poly,Geheel>> kolommen;
    auto voeg_toe=[&](Poly a, Geheel d) {
        while (a.graad()>=n) {
            const auto v=a[a.graad()], h=p[n], g=ggd(h,v);
            Rij b(a.graad()-n+1);
            b.back()=v/g;
            d=d*(h/g);
            a=a*(h/g)-p*Poly(std::move(b));
        }
        auto g=d;
        for (const auto& c:a.termen()) g=ggd(g,c);
        if (g.bits()>1) { d=d/g; a=deel_exact(a,Poly(g)); }
        kolommen.emplace_back(a,d);
        r.d=kgv(r.d,d);
    };
    Rij xn(n+1); xn[n]=1;
    voeg_toe(Poly(std::move(xn)),1);
    voeg_toe(rad,1);
    for (int i=1;i<n;++i)
        voeg_toe(kolommen.back().first*Poly::x(),kolommen.back().second);
    for (int j=0;j<n;++j) {
        r.m[1][j][n+j]=r.d;
        auto& c=kolommen[j+1];
        for (int i=0;i<n;++i)
            r.m[1][n+j][i]=c.first[i]*(r.d/c.second);
        for (int b:{0,n}) {
            if (j<n-1) r.m[0][b+j][b+j+1]=r.d;
            else for (int i=0;i<n;++i)
                r.m[0][b+j][b+i]=kolommen[0].first[i]*(r.d/kolommen[0].second);
        }
    }
    return r;
}
}

Uitbreiding breid_uit(const Reeel& t, const Poly& rad) {
    const int s=teken(rad,t);
    if (s<0) throw std::domain_error("negatief worteltal");
    if (!s) return {t,Poly::x(),0,1};
    if (rad.graad()==0) {
        Geheel w=rad[0].wortel_vloer();
        if (!vergelijk(w*w,rad[0])) return {t,Poly::x(),w,1};
    }
    auto p=t.exact_rationaal() ? Poly::x()*t.laag().n-t.laag().t : t.polynoom();
    // Verwijder nulpunten waar w=0. De gekozen t is er geen van.
    p=deel_exact(p,ggd(p,rad));
    const auto ruimte=kwadratisch(p,rad);
    Vorm v;
    Geheel k=1;
    while (!zet_om(ruimte,k,v)) k+=1;
    // De parameter is y=t+k*sqrt(rad(t)), met k positief.
    auto tov=[&](const Breuk& a) {
        Poly u=Poly::x()*a.n-a.t;
        if (teken(u,t)>=0) return 1;
        return teken(rad*(k*k*a.n*a.n)-u*u,t);
    };
    for (auto& y:isoleer(v.f)) {
        if (tov(y.laag())>=0 && tov(y.hoog())<=0)
            return {y,v.p[0],v.p[1],v.d};
    }
    throw std::logic_error("ontbrekend primitief element");
}
} // namespace algebra
