#pragma once
// Schijfgetallen: complexe schijven met meerdelig centrum en naar buiten begrensde straal.
#include "instructie.h"
#include "filter.h"
#include "inhoud.h"
#include <cmath>
#include <stdexcept>
#if defined(_M_X64) && !defined(__clang__)
#ifdef _MSC_VER
#include <intrin.h>
#endif
#include <immintrin.h>
#endif

// Vereist /fp:strict, FE_TONEAREST en geleidelijke onderloop.
namespace wkern::vrij::rand {
using algebra::filter::som;
using algebra::filter::binair;
using instr::abs;
struct Splits {};
// Bovengrens voor een som van minder dan 32 positieve termen, inclusief
// producten, afronding van de afzonderlijke termen en eventuele onderloop.
inline double boven(double x) { return x*(1+0x1p-46)+0x1p-1000; }

// Complexe schijf met reëel centrum h+m+l. TwoSum en FMA houden de
// resttermen van de eerste twee niveaus vast. Het derde niveau en de
// invoerstralen worden naar buiten begrensd.
struct S {
    double h,m,l,e;
    S(double x=0,double y=0,double z=0,double straal=0):h(x),m(y),l(z),e(straal){}
    double norm() const { return boven(abs(h)+abs(m)+abs(l)+e); }
    double marge() const { return (abs(h)-boven(abs(m)+abs(l)+e))*(1-0x1p-48); }
    int teken() const { return marge()>0 ? (h>0 ? 1:-1) : 0; }
    S midden() const { return {h,m,l}; }
    S ruim(double r) const { return {h,m,l,boven(e+r)}; }
    S operator-() const { return {-h,-m,-l,e}; }
};
inline S getal(std::int64_t x) {
    double laag;
    double hoog=som(double(x/4294967296LL)*4294967296.,double(x%4294967296LL),laag);
    return S(hoog,laag);
}
inline S herleid(double a,double b,double c,double fout) {
    double x,y,z;
    b=som(b,c,x);
    a=som(a,b,y);
    b=som(y,x,z);
    return {a,b,z,boven(fout)};
}
inline S operator+(S a,S b) {
    double u,v,w;
    double h=som(a.h,b.h,u);
    double m=som(a.m,b.m,v);
    m=som(m,u,w);
    double l=(a.l+b.l)+(v+w);
    return herleid(h,m,l,a.e+b.e+0x1p-50*(abs(a.l)+abs(b.l)+abs(v)+abs(w)));
}
inline S operator-(S a,S b) { return a+(-b); }
#if defined(_M_X64) && !defined(__clang__)
// De strikte MSVC-bouw vertaalt std::fma naar een bibliotheekaanroep (gcc/clang: std::fma).
// Alleen bij ondersteuning van FMA en opgeslagen XMM/YMM-toestand is
// de ene, eveneens eenmaal afgeronde instructie beschikbaar.
inline const bool hardware_fma=[] {
    int info[4];
    __cpuid(info,1);
    return (info[2]&0x18001000)==0x18001000 && (_xgetbv(0)&6)==6;
}();
#endif
inline double productrest(double x,double y,double p) {
#if defined(_M_X64) && !defined(__clang__)
    if (hardware_fma)
        return _mm_cvtsd_f64(_mm_fmsub_sd(_mm_set_sd(x),_mm_set_sd(y),_mm_set_sd(p)));
#endif
    return std::fma(x,y,-p);
}
inline S operator*(S a,S b) {
    double h=a.h*b.h;
    double p=productrest(a.h,b.h,h);
    double q=a.h*b.m, r=a.m*b.h;
    double u,v;
    double m=som(p,q,u);
    m=som(m,r,v);
    double s=productrest(a.h,b.m,q),t=productrest(a.m,b.h,r);
    double x=a.h*b.l,y=a.l*b.h,z=a.m*b.m;
    double l=((s+t)+(u+v))+((x+y)+z);
    double fout=(abs(a.h)+abs(a.m)+abs(a.l)+a.e)*b.e+(abs(b.h)+abs(b.m)+abs(b.l))*a.e
               +abs(a.l)*(abs(b.m)+abs(b.l))+abs(a.m)*abs(b.l)
               +0x1p-49*(abs(u)+abs(v)+abs(s)+abs(t)+abs(x)+abs(y)+abs(z));
    return herleid(h,m,l,fout);
}
inline S operator/(S a,S b) {
    double d=b.marge();
    if (!(d>0)) throw Splits{};
    double x=a.h/b.h;
    double y=(a-b*x).h/b.h;
    double z=(a-b*S(x,y)).h/b.h;
    S q=herleid(x,y,z,0);
    return q.ruim((a-b*q).norm()/d);
}
inline S wortel(S a) {
    if (a.teken()!=1) throw Splits{};
    double x=std::sqrt(a.h);
    double y=(a-S(x)*x).h/(2*x);
    double z=(a-S(x,y)*S(x,y)).h/(2*x);
    S w=herleid(x,y,z,0);
    // Re sqrt(a) >= 0. De gehele schijf blijft in het rechterhalfvlak.
    return w.ruim((a-w*w).norm()/w.marge());
}
// Beide intervallen moeten strikt tussen dezelfde twee afrondingsgrenzen
// liggen. De afstanden van een eindige double tot zijn buren zijn exact.
inline bool een_afronding(S a,S b) {
    const double m=a.h,l=std::nextafter(m,-INFINITY),h=std::nextafter(m,INFINITY);
    if (!std::isfinite(l) || !std::isfinite(h)) return false;
    for (auto x:{a,b}) {
        auto d=(x-m)*2;
        if ((d+(m-l)).teken()!=1 || (d-(h-m)).teken()!=-1) return false;
    }
    return true;
}

inline algebra::inhoud::Grenzen bereik(S a) {
    if (!std::isfinite(a.norm())) throw std::runtime_error("onbegrensde randbijdrage");
    auto c=binair(a.h)+binair(a.m)+binair(a.l),e=binair(a.e);
    return {c.t*e.n-e.t*c.n,c.t*e.n+e.t*c.n,c.n*e.n};
}
}
