// Injectiviteitstoets voor een veeg langs een kubische Bézier, met naar buiten afgeronde intervallen.
#include "instructie.h"
#include "spline11.h"
#include <limits>

namespace wkern::spline11 {
namespace {

// Naar buiten afgeronde intervallen voor de globale injectiviteitstoets.
// Alleen som, verschil en product. De diagonaal u=v vereist geen deling.
constexpr double oneindig=std::numeric_limits<double>::infinity();
struct I {
    double l,h;
    I(double a,double b) : l(a),h(b) {}
    I(double a) : l(a),h(a) {}
};
I om(double a,double b) { return {std::nextafter(a,-oneindig),std::nextafter(b,oneindig)}; }
I operator+(I a,I b) { return om(a.l+b.l,a.h+b.h); }
I operator-(I a,I b) { return om(a.l-b.h,a.h-b.l); }
I operator*(I a,I b) {
    auto k=std::minmax({a.l*b.l,a.l*b.h,a.h*b.l,a.h*b.h});
    return om(k.first,k.second);
}
I kw(I a) {
    I b=a*a;
    if (b.l<0) b.l=0;
    return b;
}
struct Vak {
    I x,y,z;
    Vak(I a,I b,I c):x(a),y(b),z(c) {}
    explicit Vak(V p):x(p.x),y(p.y),z(p.z) {}
};
Vak operator+(Vak a,Vak b) { return {a.x+b.x,a.y+b.y,a.z+b.z}; }
Vak operator-(Vak a,Vak b) { return {a.x-b.x,a.y-b.y,a.z-b.z}; }
Vak operator*(Vak a,I b) { return {a.x*b,a.y*b,a.z*b}; }
I inproduct(Vak a,Vak b) { return a.x*b.x+a.y*b.y+a.z*b.z; }
I kruis_kw(Vak a,Vak b) {
    return kw(a.x*b.y-a.y*b.x)+kw(a.x*b.z-a.z*b.x)+kw(a.z*b.y-a.y*b.z);
}

struct Pad {
    Vak A,B,C; // D(t) = c'(t) = A + Bt + Ct²
    I r2;
    int budget=100000;

    // Q is de gedeelde differentie van c op u,v. Een punt van de
    // doorsnede op u kan alleen in het normaalvlak op v liggen als
    // |Q.D(v)| |D(u)| <= r |D(u) x (B+C(u+v))|. In het vlakke geval
    // draagt de verticale component van het vierkant niets bij.
    // De strikte omgekeerde ongelijkheid op de diagonaal geeft r*k < 1.
    bool gescheiden(I u,I v,int diepte) {
        if (--budget<0) return false;
        const Vak U=A+(B+C*u)*u,W=A+(B+C*v)*v;
        const Vak Q=(U+W)*0.5-C*(kw(v-u)*om(1./6,1./6));
        const I langs=inproduct(Q,W),vlak=kw(U.x)+kw(U.y);
        if (vlak.l>0 && langs.l>0 &&
            (kw(langs)*(vlak+kw(U.z))).l>(r2*kruis_kw(U,B+C*(u+v))).h) return true;
        if (diepte==0) return false;
        if (u.h-u.l>=v.h-v.l) {
            double m=(u.l+u.h)/2;
            return gescheiden({u.l,m},v,diepte-1) && gescheiden({m,u.h},v,diepte-1);
        }
        double m=(v.l+v.h)/2;
        return gescheiden(u,{v.l,m},diepte-1) && gescheiden(u,{m,v.h},diepte-1);
    }
};
}

void toets_normaalpad(const std::vector<V>& p,double straal) {
    eis(p.size()==4 && straal>0,"verwacht kubisch normaalpad en positieve straal");
    Vak d0=(Vak(p[1])-Vak(p[0]))*3,d1=(Vak(p[2])-Vak(p[1]))*3,d2=(Vak(p[3])-Vak(p[2]))*3;
    Pad pad{d0,(d1-d0)*2,d2-d1*2+d0,kw(straal)};
    eis(pad.gescheiden({0,1},{0,1},28),"regelmaat en scheiding van normaaldoorsneden niet bewezen");
}

} // namespace wkern::spline11
