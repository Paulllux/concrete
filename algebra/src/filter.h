#pragma once
// Snelle tekenfilters in double: naar buiten afgeronde intervallen en dubbel-dubbelgetallen met foutgrens.
#include "breuk.h"
#include <algorithm>
#include <cmath>
#include <cstring>
#include <limits>

// Vereist binaire IEEE 754, normale afronding naar dichtstbij, geleidelijke
// onderloop, geen contractie of herschikking. Zie /fp:strict in bouw.cmd.
namespace algebra::filter {
constexpr double oneindig = std::numeric_limits<double>::infinity();
constexpr double klein = std::numeric_limits<double>::denorm_min();
inline double op(double a) {
    std::uint64_t w;
    std::memcpy(&w,&a,8);
    if ((w<<1) >= UINT64_C(0xffe0000000000000)) return oneindig;
    if (!(w<<1)) return klein;
    w += (w>>63) ? UINT64_MAX : 1;
    std::memcpy(&a,&w,8);
    return a;
}
inline double neer(double a) { return -op(-a); }

struct Interval {
    double l,h;
    Interval(double a,double b) : l(a), h(b) {}
    explicit Interval(std::int64_t a) : l(double(a)), h(l) {
        if (std::abs(l) >= 0x1p53) { l = neer(l); h = op(h); }
    }
    explicit Interval(const Geheel& a) : l(a.benadering()), h(l) {
        if (a.bits()>53) { l = neer(l); h = op(h); }
    }
    int teken() const { return l>0 ? 1 : h<0 ? -1 : 0; }
};
inline Interval operator+(Interval a,Interval b) { return {neer(a.l+b.l),op(a.h+b.h)}; }
inline Interval operator-(Interval a,Interval b) { return {neer(a.l-b.h),op(a.h-b.l)}; }
inline Interval operator*(Interval a,Interval b) {
    // Aan één kant van nul volstaan twee producten. Een eventueel
    // onbepaald product (0 maal oneindig) wordt naar buiten verruimd.
    if (a.l>=0) return {neer((b.l<0 ? a.h:a.l)*b.l),op((b.h<0 ? a.l:a.h)*b.h)};
    if (a.h<=0) return {neer((b.h<0 ? a.h:a.l)*b.h),op((b.l<0 ? a.l:a.h)*b.l)};
    if (b.l>=0) return {neer(a.l*b.h),op(a.h*b.h)};
    if (b.h<=0) return {neer(a.h*b.l),op(a.l*b.l)};
    return {neer((std::min)(a.l*b.h,a.h*b.l)),op((std::max)(a.l*b.l,a.h*b.h))};
}

inline Breuk binair(double x) {
    if (x==0) return 0;
    int e;
    Geheel t = static_cast<std::int64_t>(std::ldexp(std::frexp(x,&e),53));
    return e>=53 ? Breuk(t.schuif(e-53)) : Breuk(t,Geheel(1).schuif(53-e));
}
inline double plus(double a,double b) { return op(a+b); }
inline double maal(double a,double b) { return op(a*b); }

// De twee doubles h+l zijn het midden. e begrenst de absolute fout
// naar boven. Ook na sterke opheffing blijft e een absolute grens.
struct DD {
    double h,l,e;
    DD(double x,double y,double straal) : h(x), l(y), e(straal) {}
    explicit DD(std::int64_t a) : h(double(a)), l(0), e(0) {
        if (std::abs(h)>=0x1p53) *this=DD(Breuk(a));
    }
    explicit DD(const Geheel& a) : DD(Breuk(a)) {}
    explicit DD(const Breuk& a) : h(a.waarde()), l(0), e(oneindig) {
        if (!std::isfinite(h)) return;
        auto rest=a-binair(h);
        l=rest.waarde();
        if (std::isfinite(l)) e=op(std::abs((rest-binair(l)).waarde()));
    }
    DD(const Breuk& a,const Breuk& b) : DD(a) {
        e=plus(e,op((b-a).waarde()));
    }
    int teken() const {
        if (!(std::isfinite(h) && std::isfinite(l) && std::isfinite(e))) return 0;
        return neer(h+l)>e ? 1 : op(h+l)<-e ? -1 : 0;
    }
};

inline double som(double a,double b,double& rest) {
    const double s=a+b, v=s-a;
    rest=(a-(s-v)) + (b-v);
    return s;
}
inline DD operator+(DD a, DD b) {
    double x,y,z,l;
    const double h0=som(a.h,b.h,x), l0=som(a.l,b.l,y);
    const double laag=som(x,l0,z), hoog=som(h0,laag,l);
    return {hoog,l,plus(plus(a.e,b.e),plus(std::abs(y),std::abs(z)))};
}
inline DD operator-(DD a,DD b) { return a+DD(-b.h,-b.l,b.e); }
inline DD operator*(DD a,DD b) {
    double h=a.h*b.h;
    double l=std::fma(a.h,b.h,-h); // exact residu, behalve bij onderloop
    double e=plus(maal(a.e,plus(plus(std::abs(b.h),std::abs(b.l)),b.e)),
                  maal(b.e,plus(std::abs(a.h),std::abs(a.l))));
    e=plus(plus(e,klein),maal(std::abs(a.l),std::abs(b.l)));
    // Afrondingsfout van elk FMA-resultaat is <= |resultaat|·2^-52 + 2^-1074.
    l=std::fma(a.l,b.h,l);
    e=plus(e,plus(maal(std::abs(l),0x1p-52),klein));
    l=std::fma(a.h,b.l,l);
    e=plus(e,plus(maal(std::abs(l),0x1p-52),klein));
    double r;
    h=som(h,l,r);
    return {h,r,e};
}
} // namespace algebra::filter
