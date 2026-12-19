// Rekenen met lineaire combinaties van wortels: optellen, vermenigvuldigen, delen en exact vergelijken.
#include "telprofiel.h"
#include "radicaal.h"
#include "filter.h"
#include <cmath>

namespace wkern::vrij {
using Z=Geheel;
using Q=algebra::Breuk;
using X=algebra::Reeel;
using P=algebra::Poly;
using R=Radicaal;

void R::voeg(const Z& w,const Q& a) {
    if (!a.teken()) return;
    if (w.bits()==1) { basis=basis+a; return; }
    for (auto it=termen.begin();it!=termen.end();++it) {
        const auto& d=it->first;
        Q f=1;
        if (vergelijk(w,d)) {
            const Z t=w*d,u=t.wortel_vloer();
            if (vergelijk(t,u*u)) continue;
            f=Q(u,d);
        }
        it->second=it->second+a*f;
        if (!it->second.teken()) termen.erase(it);
        return;
    }
    auto s=w.wortel_vloer();
    if (vergelijk(w,s*s)) termen.emplace_back(w,a);
    else basis=basis+a*s;
}
R R::wortel(const Q& a) {
    if (a.teken()<0) throw std::domain_error("negatief worteltal");
    R r;
    if (a.teken()) r.voeg(a.t*a.n,Q(1,a.n));
    return r;
}
R R::operator-() const {
    R r(-basis);
    for (auto& t:termen) r.termen.emplace_back(t.first,-t.second);
    return r;
}
R operator+(const R& a,const R& b) {
    if (a.rationaal()) {
        R r=b;
        if (a.basis.teken()) r.basis=r.basis+a.basis;
        return r;
    }
    R r=a;
    if (b.basis.teken()) r.basis=r.basis+b.basis;
    for (auto& t:b.termen) r.voeg(t.first,t.second);
    return r;
}
R operator-(const R& a,const R& b) {
    if (b.rationaal()) {
        R r=a;
        if (b.basis.teken()) r.basis=r.basis-b.basis;
        return r;
    }
    return a+(-b);
}
R operator*(const R& a,const R& b) {
    // Rationaal schalen verandert de vierkantsklassen niet. Voorkom
    // herhaalde gehele worteltrekkingen voor dezelfde richting.
    if (a.rationaal() || b.rationaal()) {
        const auto& q=a.rationaal()?a.basis:b.basis;
        if (!q.teken()) return R{};
        const auto& x=a.rationaal()?b:a;
        if (q.n.bits()==1 && q.t.bits()==1) return q.teken()>0 ? x:-x;
        R r;
        if (x.basis.teken()) r.basis=x.basis*q;
        for (auto& t:x.termen) r.termen.emplace_back(t.first,t.second*q);
        return r;
    }
    R r(a.basis*b.basis);
    if (a.basis.teken()) for (auto& t:b.termen) r.termen.emplace_back(t.first,t.second*a.basis);
    for (auto& t:a.termen) {
        if (b.basis.teken()) r.voeg(t.first,t.second*b.basis);
        for (auto& u:b.termen) {
            if (!vergelijk(t.first,u.first)) r.basis=r.basis+t.second*u.second*t.first;
            else {
                auto g=ggd(t.first,u.first);
                r.voeg((t.first/g)*(u.first/g),t.second*u.second*g);
            }
        }
    }
    return r;
}
R operator/(const R& a,const R& b) {
    if (b.rationaal()) {
        R r(a.basis/b.basis);
        for (auto& t:a.termen) r.termen.emplace_back(t.first,t.second/b.basis);
        return r;
    }
    if (b.termen.size()!=1) throw NietOndersteund("meervoudige worteldeler");
    const auto& t=b.termen[0];
    R v=b;
    v.termen[0].second=-t.second;
    return (a*v)/R(b.basis*b.basis-t.first*t.second*t.second);
}

// Schrijf dit getal als k + m w als beide getallen tot hetzelfde
// kwadratische lichaam behoren. Vergelijk ook verschillende representaties
// van dezelfde vierkantsklasse zonder de worteltallen te factoriseren.
bool R::lineair(const R& w,Q& k,Q& m) const {
    if (rationaal()) { k=basis; m=0; return true; }
    if (termen.size()!=1 || w.termen.size()!=1) return false;
    auto& a=termen[0];
    auto& b=w.termen[0];
    Q factor=1;
    if (vergelijk(a.first,b.first)) {
        Z v=a.first*b.first,s=v.wortel_vloer();
        if (vergelijk(s*s,v)) return false;
        factor=Q(s,b.first);
    }
    m=a.second*factor/b.second;
    k=basis-m*w.basis;
    return true;
}

int R::teken() const {
    if (rationaal()) return basis.teken();
    if (termen.size()==1 && (!basis.teken() || termen[0].second.teken()==basis.teken()))
        return termen[0].second.teken();
    using namespace algebra::filter;
    auto ven=[](const Q& q) { auto x=q.waarde(); return Interval(neer(x),op(x)); };
    auto som=ven(basis);
    for (auto& t:termen) {
        Interval w(t.first);
        som=som+ven(t.second)*Interval(neer(std::sqrt(w.l)),op(std::sqrt(w.h)));
    }
    if (int s=som.teken()) { WK_TEL(radicaal,interval); return s; }
    WK_TEL(radicaal,geheel);
    if (termen.size()==1) {
        auto& t=termen[0];
        return basis.teken()*vergelijk(basis*basis,t.second*t.second*t.first);
    }
    // De overblijvende vierkantsklassen zijn lineair onafhankelijk over Q.
    for (std::size_t bits=96;;bits*=2) {
        auto l=basis,h=basis;
        for (auto& t:termen) {
            auto a=t.first.schuif(2*bits).wortel_vloer(),n=Z(1).schuif(bits);
            int k=t.second.teken()>0 ? 0:1;
            l=l+t.second*Q(a+k,n);
            h=h+t.second*Q(a+(1-k),n);
        }
        if (l.teken()>0 || h.teken()<0) return l.teken();
    }
}
double R::waarde() const {
    double r=basis.waarde();
    for (auto& t:termen) r+=std::sqrt(t.first.benadering())*t.second.waarde();
    return r;
}
X R::reeel() const {
    X x(basis);
    for (auto& t:termen) x=x+vierkantswortel(X(Q(t.first)))*X(t.second);
    return x;
}

namespace {
// Gehele veelterm gedeeld door een positief geheel getal.
struct Uitdrukking { P p; Z d=1; };
Uitdrukking neem(const Uitdrukking& a,const algebra::Uitbreiding& u) {
    int n=a.p.graad();
    P v(a.p[n]);
    Z d=1;
    for (int j=n-1;j>=0;--j) {
        d=d*u.d[0];
        v=v*u.t+a.p[j]*d;
    }
    // Reduceer in Q[t]/(f). De gekozen t is bewaard bij de uitbreiding.
    auto& f=u.y.polynoom();
    int m=f.graad();
    while (v.graad()>=m) {
        std::vector<Z> rij(v.graad()-m+1);
        rij.back()=v[v.graad()];
        v=v*f[m]-P(std::move(rij))*f;
        d=d*f[m];
    }
    d=d*a.d;
    Z g=d;
    for (auto& c:v.termen()) g=ggd(g,c);
    if (g.bits()>1) { d=d/g; v=deel_exact(v,P(g)); }
    if (d.teken()<0) return {-v,-d};
    return {v,d};
}
}

algebra::Punt radicaalpunt(std::array<R,3> a,std::array<R,3> b,R w) {
    // De gemeenschappelijke parameter omvat uitsluitend de wortels die
    // werkelijk in dit punt voorkomen. Introduceer de geneste wortel laatst.
    // Een normaalvector heeft vaak één gemeenschappelijke irrationale
    // factor. Neem deze in de laatste wortel op, zodat er geen overbodige
    // verdubbeling van de graad ontstaat.
    for (auto& m:b) if (m.termen.size()==1 && !m.basis.teken()) {
        R t=m;
        if (t.teken()<0) t=-t;
        auto e=b;
        for (auto& x:e) x=x/t;
        if (e[0].rationaal() && e[1].rationaal() && e[2].rationaal()) {
            w=w*(t*t);
            b=std::move(e);
        }
        break;
    }
    if (w.rationaal()) {
        auto t=R::wortel(w.breuk());
        for (int j=0;j<3;++j) a[j]=a[j]+b[j]*t;
        b={}; w=0;
    }
    if (!b[0].teken() && !b[1].teken() && !b[2].teken()) w=0;
    X y(0);
    std::vector<Z> rad{1};
    std::vector<Uitdrukking> p{{P(1),1}};
    auto zoek=[&](const Z& v)->std::pair<std::size_t,Q> {
        for (std::size_t j=0;j<rad.size();++j) {
            auto u=v*rad[j],s=u.wortel_vloer();
            if (!vergelijk(u,s*s)) return {j,Q(s,rad[j])};
        }
        return {rad.size(),1};
    };
    auto breid=[&](const R& r) {
        for (auto& t:r.termen) {
            if (zoek(t.first).first<rad.size()) continue;
            auto u=breid_uit(y,P(t.first));
            for (auto& e:p) e=neem(e,u);
            auto n=p.size();
            for (std::size_t j=0;j<n;++j) {
                rad.push_back(rad[j]*t.first);
                p.push_back({p[j].p*u.w,p[j].d*u.d[0]});
            }
            y=std::move(u.y);
        }
    };
    for (auto& t:a) breid(t);
    for (auto& t:b) breid(t);
    breid(w);
    auto vorm=[&](const R& r) {
        Uitdrukking e{P(r.basis.t),r.basis.n};
        for (auto& t:r.termen) {
            auto [j,f]=zoek(t.first);
            auto q=t.second*f;
            auto n=q.n*p[j].d;
            e.p=e.p*n+p[j].p*(q.t*e.d);
            e.d=e.d*n;
        }
        auto g=e.d;
        for (auto& c:e.p.termen()) g=ggd(g,c);
        if (g.bits()>1) { e.p=deel_exact(e.p,P(g)); e.d=e.d/g; }
        return e;
    };
    std::array<Uitdrukking,3> v;
    for (int j=0;j<3;++j) v[j]=vorm(a[j]);
    if (w.teken()) {
        auto r=vorm(w);
        auto u=breid_uit(y,r.p*r.d);
        for (int j=0;j<3;++j) {
            auto m=neem(v[j],u),n=neem(vorm(b[j]),u);
            Z d=n.d*r.d*u.d[0];
            v[j]={m.p*d+n.p*u.w*m.d,m.d*d};
        }
        y=std::move(u.y);
    }
    Z d=1;
    for (auto& e:v) d=(d/ggd(d,e.d))*e.d;
    std::array<P,3> xyz;
    for (int j=0;j<3;++j) xyz[j]=v[j].p*(d/v[j].d);
    return algebra::Punt(y,std::move(xyz),P(d));
}
}
