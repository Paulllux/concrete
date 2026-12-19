// Exacte algebraïsche punten: coördinaten als rationale functies van een geïsoleerde wortel, en hun tekens.
#include "telprofiel.h"
#include "punt.h"
#include "../../frans/src/filtercontrole.h"
#include "filter.h"
#include <optional>

namespace algebra {
namespace {
using namespace filter;
thread_local Stap stap;
struct Grens { Breuk l,h; };
struct Vak { Geheel l,h,n; };
using Trio = std::array<Grens,3>;

// Horner met gemeenschappelijke noemer aan de beide uiteinden.
Vak evalueer(const Poly& f,const Vak& t) {
    Vak a{f[f.graad()],f[f.graad()],1};
    for (int j=f.graad()-1;j>=0;--j) {
        auto lo=a.l*t.l, hi=lo;
        for (auto& v:{a.h*t.l,a.l*t.h,a.h*t.h}) {
            if (vergelijk(v,lo)<0) lo=v;
            if (vergelijk(v,hi)>0) hi=v;
        }
        a.n=a.n*t.n;
        auto extra=f[j]*a.n;
        a.l=lo+extra;
        a.h=hi+extra;
    }
    return a;
}
Grens quotient(Vak a, Vak b) {
    if (b.l.teken()<0) {
        b={-b.h,-b.l,b.n};
        a={-a.h,-a.l,a.n};
    }
    return {{a.l*b.n,a.n*(a.l.teken()<0? b.l:b.h)},
            {a.h*b.n,a.n*(a.h.teken()<0? b.h:b.l)}};
}
Interval venster(const Breuk& l,const Breuk& h) {
    return {neer(l.waarde()),op(h.waarde())};
}
Interval schat(const Poly& f,Interval t) {
    Interval y(f[f.graad()]);
    for (int j=f.graad()-1;j>=0;--j) y=y*t+Interval(f[j]);
    return y;
}
}

struct PuntGegevens {
    Reeel t;
    std::array<Poly,3> xyz;
    Poly d;
    std::shared_ptr<const Definitie> bron;
    mutable std::optional<std::array<Interval,3>> snel;
    mutable std::optional<std::array<DD,3>> fijn;
    mutable std::array<std::optional<Reeel>,3> exact;

    Trio grenzen(int bits) const {
        for (;;) {
            t.verfijn(bits);
            const auto& l=t.laag();
            const auto& h=t.hoog();
            Vak v{l.t*h.n,h.t*l.n,l.n*h.n};
            if (!vergelijk(l.n,h.n)) v={l.t,h.t,l.n};
            auto b=evalueer(d,v);
            if (b.l.teken()*b.h.teken()>0)
                return {quotient(evalueer(xyz[0],v),b),quotient(evalueer(xyz[1],v),b),
                        quotient(evalueer(xyz[2],v),b)};
            bits*=2;
        }
    }
    const std::array<Interval,3>& dubbel() const {
        if (!snel) {
            t.verfijn(64);
            auto b=t.benadering();
            Interval ven(neer(b.first),op(b.second));
            auto deler=schat(d,ven);
            if (deler.teken()) {
                Interval inv(neer(1/deler.h),op(1/deler.l));
                std::array<Interval,3> a{schat(xyz[0],ven)*inv,
                                         schat(xyz[1],ven)*inv,schat(xyz[2],ven)*inv};
                bool smal=true;
                for (auto v:a) {
                    if (!(v.h-v.l <= 1e-12*(1+std::abs(v.l))) || !std::isfinite(v.l)) smal=false;
                }
                // De breedte stuurt alleen de keuze van de rekenweg.
                // Geen tekenbeslissing gebruikt deze grens.
                if (smal) { snel=a; return *snel; }
            }
            auto a=grenzen(64);
            snel=std::array<Interval,3>{venster(a[0].l,a[0].h),venster(a[1].l,a[1].h),
                                        venster(a[2].l,a[2].h)};
        }
        return *snel;
    }
    const std::array<DD,3>& dd() const {
        if (!fijn) {
            auto a=grenzen(128);
            fijn=std::array<DD,3>{DD(a[0].l,a[0].h),DD(a[1].l,a[1].h),DD(a[2].l,a[2].h)};
        }
        return *fijn;
    }
    const Reeel& as(int i) const {
        auto& getal=exact.at(i);
        if (!getal) {
            const auto& p=xyz.at(i);
            if (t.exact_rationaal() || (p.graad()<=0 && d.graad()==0)) {
                getal=Reeel(grenzen(0)[i].l);
            } else if (p.graad()==1 && !p[0].teken() && d.graad()==0 && !vergelijk(p[1],d[0])) {
                getal=t;
            } else {
                // Elimineer t uit f(t)=0 en p(t)-X*d(t)=0.
                auto f=deel_exact(t.polynoom(),ggd(t.polynoom(),d));
                std::vector<Poly> a,b;
                for (auto& c:f.termen()) a.emplace_back(c);
                for (int j=0;j<=(std::max)(d.graad(),p.graad());++j)
                    b.push_back(Poly(p[j])-Poly::x()*d[j]);
                const int s=teken(d,t);
                auto tov=[&](const Breuk& q) { return s*teken(p*q.n-d*q.t,t); };
                for (auto& y:isoleer(resultant(a,b))) {
                    if (tov(y.laag())>=0 && tov(y.hoog())<=0) {
                        getal=y;
                        break;
                    }
                }
                if (!getal) throw std::logic_error("ontbrekende coordinaat");
            }
        }
        return *getal;
    }
};

Punt::Punt(Reeel t,std::array<Poly,3> xyz,Poly d,std::shared_ptr<const Definitie> bron) {
    if (!teken(d,t)) throw std::invalid_argument("punt op oneindig");
    g_=std::make_shared<PuntGegevens>(PuntGegevens{std::move(t),std::move(xyz),std::move(d),
                                                   std::move(bron),{},{},{}});
}
Punt::Punt(Vector p):Punt(0,{p[0],p[1],p[2]}) {
    g_->snel=std::array<Interval,3>{Interval(p[0]),Interval(p[1]),Interval(p[2])};
}
const Reeel& Punt::parameter() const { return g_->t; }
const Definitie* Punt::definitie() const { return g_->bron.get(); }
std::array<double,2> Punt::grenzen(int i) const {
    const auto& a=g_->dubbel().at(i);
    return {a.l,a.h};
}
Reeel coordinaat(const Punt& p,int i) { return p.g_->as(i); }
std::array<std::array<Breuk,2>,3> Punt::omsluit(int bits) const {
    if (bits<0) throw std::invalid_argument("negatieve precisie");
    const Breuk maat(1,Geheel(1).schuif(bits));
    for (int n=bits+8;; n*=2) {
        auto b=g_->grenzen(n);
        std::array<std::array<Breuk,2>,3> uit;
        bool goed=true;
        for (int i=0;i<3;++i) {
            if (vergelijk(b[i].h-b[i].l,maat)>0) goed=false;
            uit[i]={b[i].l,b[i].h};
        }
        if (goed) return uit;
    }
}
Stap laatste_stap() noexcept { return stap; }

int teken_exact(const Drager& d,const Punt& p) {
    stap=Stap::exact;
    auto& a=*p.g_;
    auto f=impliciet(d,a.xyz,a.d);
    return teken(f,a.t)*(d.soort==Soort::vlak ? teken(a.d,a.t):1);
}
namespace {
frans::kern::Besluit zijde(const Drager& d,const std::array<Interval,3>& punt) {
    double x[3],p[3],n[3],fout=0;
    bool rooster=true;
    for (int j=0;j<3;++j) {
        const auto& a=punt[j];
        if (!(a.l<=a.h)) return {2,false};
        x[j]=a.l;
        p[j]=double(d.p[j]);
        n[j]=double(d.as[j]);
        if (a.l!=a.h) fout=(std::max)(fout,op(a.h-a.l));
        rooster &= a.l==a.h && a.l==std::trunc(a.l);
    }
    namespace k=frans::kern;
    switch (d.soort) {
        case Soort::vlak: return k::vlak(x,1,n,d.d.benadering(),fout,rooster,0);
        case Soort::bol: return k::bol(x,p,double(d.r),fout,rooster);
        case Soort::cilinder: return k::cilinder(x,p,n,double(d.r),fout,rooster);
        case Soort::kegel: return k::kegel(x,p,n,d.tan2.t.benadering(),d.tan2.n.benadering(),fout,rooster);
        default: return {2,false};
    }
}
int vraag(const Drager& d,const Punt& p,const PuntGegevens& a,bool alleen_nul) {
    stap=Stap::dubbel;
    const auto& x=a.dubbel();
    auto snel=zijde(d,x);
    if (snel.teken!=2) {
        WK_EXACT(snel.teken,teken_exact(d,p));
        stap=Stap::dubbel;
        if (snel.geheel) WK_TEL(drager,geheeldouble); else WK_TEL(drager,semi);
        return snel.teken;
    }
    if (int s=impliciet(d,x,Interval(1)).teken()) { WK_TEL(drager,dubbel); return s; }
    if (alleen_nul) {
        // Bij de randtoets ligt de knoop doorgaans precies op de drager.
        // DD bewijst geen nul. De constructor heeft d(t) != 0 bewezen,
        // dus ook voor een vlak volstaat de nulvraag over de teller.
        stap=Stap::exact;
        WK_TEL(drager,geheel);
        return teken(impliciet(d,a.xyz,a.d),a.t);
    }
    stap=Stap::dubbeldubbel;
    if (int s=impliciet(d,a.dd(),DD(1)).teken()) { WK_TEL(drager,interval); return s; }
    WK_TEL(drager,geheel);
    return teken_exact(d,p);
}
}
int teken(const Drager& d,const Punt& p) { return vraag(d,p,*p.g_,false); }
bool op_drager(const Drager& d,const Punt& p) { return !vraag(d,p,*p.g_,true); }
bool gelijk(const Punt& a,const Punt& b) {
    stap=Stap::dubbel;
    for (int i=0;i<3;++i)
        if ((a.g_->dubbel()[i]-b.g_->dubbel()[i]).teken()) return false;
    stap=Stap::dubbeldubbel;
    for (int i=0;i<3;++i)
        if ((a.g_->dd()[i]-b.g_->dd()[i]).teken()) return false;
    stap=Stap::exact;
    if (a.g_==b.g_) return true;
    if (!vergelijk(a.g_->t,b.g_->t)) {
        for (int i=0;i<3;++i)
            if (teken(a.g_->xyz[i]*b.g_->d-b.g_->xyz[i]*a.g_->d,a.g_->t)) return false;
        return true;
    }
    for (int i=0;i<3;++i) if (vergelijk(a.g_->as(i),b.g_->as(i))) return false;
    return true;
}
int langs(const Punt& a,const Punt& b,int i) {
    stap=Stap::dubbel;
    if (int s=(a.g_->dubbel().at(i)-b.g_->dubbel().at(i)).teken()) return s;
    stap=Stap::dubbeldubbel;
    if (int s=(a.g_->dd()[i]-b.g_->dd()[i]).teken()) return s;
    stap=Stap::exact;
    if (a.g_==b.g_) return 0;
    if (!vergelijk(a.g_->t,b.g_->t))
        return teken(a.g_->xyz[i]*b.g_->d-b.g_->xyz[i]*a.g_->d,a.g_->t)
             * teken(a.g_->d,a.g_->t)*teken(b.g_->d,b.g_->t);
    return vergelijk(a.g_->as(i),b.g_->as(i));
}
int volgorde(const Reeel& a,const Reeel& b) {
    stap=Stap::dubbel;
    auto l=a.benadering(), r=b.benadering();
    if (op(l.second)<neer(r.first)) return -1;
    if (op(r.second)<neer(l.first)) return 1;
    stap=Stap::dubbeldubbel;
    a.verfijn(110);
    b.verfijn(110);
    if (int s=(DD(a.laag(),a.hoog())-DD(b.laag(),b.hoog())).teken()) return s;
    stap=Stap::exact;
    return vergelijk(a,b);
}
} // namespace algebra
