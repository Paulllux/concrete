#pragma once
// Dwarskaart van twee kruisende cilinders: coördinaten langs de gemeenschappelijke loodlijn.
#include "radicaal.h"

namespace wkern::vrij::dwarsvlak {
namespace i = algebra::inhoud;
using Z=algebra::Geheel;
using Q=Radicaal;
using X=algebra::Reeel;
using Poly=algebra::Poly;
using V=std::array<Q,3>;
using M=std::array<double,3>;
using G=i::Grenzen;

inline Q kw(const Q& a) { return a*a; }
inline V vector(const Punt& a) { return {a[0],a[1],a[2]}; }
inline V operator-(const V& a,const V& b) { return {a[0]-b[0],a[1]-b[1],a[2]-b[2]}; }
inline V operator*(const V& a,const Q& s) { return {a[0]*s,a[1]*s,a[2]*s}; }
inline Q asbegin(const Bewerking& b) {
    return b.plaats ? algebra::Breuk(b.plaats->parameter,b.plaats->noemer) : algebra::Breuk(0);
}
inline V beginpunt(const Bewerking& b) {
    return b.plaats ? vector(b.hoek)-vector(b.richting)*(-asbegin(b)) : vector(b.hoek);
}
inline Q in(const V& a,const V& b) { return a[0]*b[0]+a[1]*b[1]+a[2]*b[2]; }
inline V uit(const V& a,const V& b) {
    return {a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]};
}
inline Q norm(const V& a) {
    const auto q=in(a,a);
    Q s=Q::wortel(q.breuk());
    if (!s.teken()) throw NietOndersteund("evenwijdige assen");
    return s;
}
inline Q absq(Q x) { return x.teken()<0 ? -x : x; }
inline double dubbel(const X& x) { x.verfijn(64); return x.laag().waarde(); }

// x is de getekende afstand langs de gemeenschappelijke loodlijn.
// y en z meten loodrechte afstanden tot de tweede en de eerste as.
// Punt = o + x ex + (y u + z v)/sin, c = u.v. De twee cilinders
// geven rechthoeken in deze scheve doorsnede. De kappen zijn rechte lijnen.
struct Basis {
    V o,ex,ey,ez;
    Q R,r,d,c,s,l,h,L,H;
    bool bol=false, gelijk=false, trim=false, haaks=false;
    Soort op;
    bool omgekeerd=false;
    Q A(Q x) const { return kw(R)-kw(x); }
    Q B(Q x) const { return kw(r)-kw(x-d); }
    int kies(int deel,bool binnen) const {
        if (op==Soort::snij) return binnen;
        if (op==Soort::plus) return !binnen;
        return (deel==0)!=omgekeerd ? !binnen : -int(binnen);
    }
};

struct KapSnede : NietOndersteund {
    KapSnede() : NietOndersteund("snede door eindkap") {}
};
int afstandspaar(const Bewerking& a,const Bewerking& b,const Basis& f);
inline Basis basis(const Bewerking& a,const Bewerking& b) {
    Basis f{};
    f.R=a.straal; f.r=b.straal;
    auto p=beginpunt(a), q=beginpunt(b);
    auto v=vector(b.richting);
    v=v*(Q(1)/norm(v));
    f.bol=a.vorm==Vorm::bol;
    if (f.bol) {
        f.o=p;
        f.s=1;
        f.L=in(q-p,v); f.H=f.L+b.lengte;
        auto w=q-p-v*f.L;
        f.d=norm(w);
        f.ex=w*(Q(1)/f.d); f.ey=uit(v,f.ex); f.ez=v;
    } else {
        auto u=vector(a.richting);
        u=u*(Q(1)/norm(u));
        auto w=uit(u,v);
        f.s=norm(w); f.c=in(u,v);
        f.ex=w*(Q(1)/f.s);
        f.ey=u*(Q(1)/f.s); f.ez=v*(Q(1)/f.s);
        f.d=in(q-p,f.ex);
        f.l=(f.c*in(q-p,v)-in(q-p,u))/f.s; f.h=f.l+f.s*a.lengte;
        f.L=(in(q-p,v)-f.c*in(q-p,u))/f.s; f.H=f.L+f.s*b.lengte;
        f.o=p-f.ey*f.l;
        f.gelijk=!f.d.teken() && a.straal==b.straal;
    }
    const Q m=f.R+absq(f.c)*f.r,n=f.r+absq(f.c)*f.R;
    if (afstandspaar(a,b,f)<0 &&
        (vergelijk(-f.L,m)<0 || vergelijk(f.H,m)<0 ||
         (!f.bol && (vergelijk(-f.l,n)<0 || vergelijk(f.h,n)<0)))) {
        if (!f.bol && !f.c.teken()) f.haaks=true;
        else if (f.gelijk) f.trim=true;
        else throw KapSnede();
    }
    return f;
}

}
