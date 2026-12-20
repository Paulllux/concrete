#pragma once
// Exacte ligging van punten met double-coördinaten: het teken van een determinant, eerst in double met
// een foutgrens (Shewchuk 1997, de statische filters van orient2d en orient3d), bij twijfel exact met gehele
// getallen van willekeurige grootte (elke double is m 2^e met een geheel m; alle getallen op de kleinste
// exponent geschaald). Geen tolerantie: 0 betekent precies op de lijn of in het vlak.
#include "geheel.h"
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>

namespace wkern::exact {

namespace detail {
// x = m 2^e met een geheel m (hoogstens 53 bits); 0 geeft m = 0.
inline void splits(double x,std::int64_t& m,int& e) {
    if (x==0) { m=0; e=0; return; }
    int k;
    const double f=std::frexp(x,&k);
    m=std::int64_t(std::ldexp(f,53));
    e=k-53;
}
// De getallen als gehele getallen op één gemeenschappelijke schaal 2^(kleinste exponent).
template<std::size_t N> std::array<algebra::Geheel,N> geheel(const std::array<double,N>& x) {
    std::array<std::int64_t,N> m{};
    std::array<int,N> e{};
    int laag=0;
    bool eerste=true;
    for (std::size_t i=0;i<N;++i) {
        splits(x[i],m[i],e[i]);
        if (m[i] && (eerste || e[i]<laag)) { laag=e[i]; eerste=false; }
    }
    std::array<algebra::Geheel,N> g;
    for (std::size_t i=0;i<N;++i) g[i]=m[i]?algebra::Geheel(m[i]).schuif(std::size_t(e[i]-laag)):algebra::Geheel(0);
    return g;
}
}

// Teken van (b - a) x (c - a) in het vlak: 1 links (tegen de klok in), -1 rechts, 0 op één lijn.
inline int orient2d(const double a[2],const double b[2],const double c[2]) {
    const double l=(b[0]-a[0])*(c[1]-a[1]),r=(b[1]-a[1])*(c[0]-a[0]),d=l-r;
    const double grens=(3.0+16.0*0x1p-53)*0x1p-53*(std::abs(l)+std::abs(r));
    if (d>grens) return 1;
    if (-d>grens) return -1;
    const auto g=detail::geheel<6>({a[0],a[1],b[0],b[1],c[0],c[1]});
    return ((g[2]-g[0])*(g[5]-g[1])-(g[3]-g[1])*(g[4]-g[0])).teken();
}

// Teken van det[u, v, b - a] (exact): 0 als de lijnen a + s u en b + t v in één vlak liggen.
inline int det_lijnen(const double u[3],const double v[3],const double a[3],const double b[3]) {
    const auto g=detail::geheel<12>({u[0],u[1],u[2],v[0],v[1],v[2],a[0],a[1],a[2],b[0],b[1],b[2]});
    const algebra::Geheel wx=g[9]-g[6],wy=g[10]-g[7],wz=g[11]-g[8];
    return (g[0]*(g[4]*wz-g[5]*wy)+g[1]*(g[5]*wx-g[3]*wz)+g[2]*(g[3]*wy-g[4]*wx)).teken();
}
// Zijn u en v precies evenwijdig (u x v = 0, exact)?
inline bool evenwijdig(const double u[3],const double v[3]) {
    const auto g=detail::geheel<6>({u[0],u[1],u[2],v[0],v[1],v[2]});
    return !(g[1]*g[5]-g[2]*g[4]).teken() && !(g[2]*g[3]-g[0]*g[5]).teken() && !(g[0]*g[4]-g[1]*g[3]).teken();
}

// Raakt de cilinder (as o + t z, straal r) het vlak door a, b en c langs een beschrijvende (as evenwijdig aan
// het vlak op afstand precies r)? Dan 1 of -1: de kant van het vlak waar de cilinder ligt (het teken van
// det[b - a, c - a, o - a]); anders 0. Exact: (n.(o - a))² = r² |n|² en n.z = 0 met n = (b - a) x (c - a).
inline int cilinder_raakt_vlak(const double a[3],const double b[3],const double c[3],const double o[3],
                                const double z[3],double r) {
    const auto g=detail::geheel<16>({a[0],a[1],a[2],b[0],b[1],b[2],c[0],c[1],c[2],o[0],o[1],o[2],z[0],z[1],z[2],r});
    const algebra::Geheel ux=g[3]-g[0],uy=g[4]-g[1],uz=g[5]-g[2],vx=g[6]-g[0],vy=g[7]-g[1],vz=g[8]-g[2];
    const algebra::Geheel nx=uy*vz-uz*vy,ny=uz*vx-ux*vz,nz=ux*vy-uy*vx;
    if ((nx*g[12]+ny*g[13]+nz*g[14]).teken()) return 0;
    const algebra::Geheel d=nx*(g[9]-g[0])+ny*(g[10]-g[1])+nz*(g[11]-g[2]);
    if ((d*d-g[15]*g[15]*(nx*nx+ny*ny+nz*nz)).teken()) return 0;
    return d.teken();
}

// Raken zonder te snijden, exact op de dragers (gehele getallen, geen tolerantie). Het vlak door a, b en c;
// bol (middelpunt c, straal r); cilinder en torus met as o + t z (z hoeft geen eenheid te zijn); torus met grote
// straal R en buisstraal r. Twee dragers die elkaar zo raken (in een punt of langs een kromme) snijden elkaar
// nergens: hun paar krijgt geen snijlijn.
namespace detail {
inline algebra::Geheel kw(const algebra::Geheel& x) { return x*x; }
// |u x v|²
inline algebra::Geheel kruis_kw(const algebra::Geheel* u,const algebra::Geheel* v) {
    return kw(u[1]*v[2]-u[2]*v[1])+kw(u[2]*v[0]-u[0]*v[2])+kw(u[0]*v[1]-u[1]*v[0]);
}
inline algebra::Geheel kw3(const algebra::Geheel* u) { return kw(u[0])+kw(u[1])+kw(u[2]); }
}
// Bol en vlak: de afstand van het middelpunt tot het vlak is r.
inline bool bol_raakt_vlak(const double a[3],const double b[3],const double c[3],const double m[3],double r) {
    const auto g=detail::geheel<13>({a[0],a[1],a[2],b[0],b[1],b[2],c[0],c[1],c[2],m[0],m[1],m[2],r});
    const algebra::Geheel u[3]={g[3]-g[0],g[4]-g[1],g[5]-g[2]},v[3]={g[6]-g[0],g[7]-g[1],g[8]-g[2]};
    const algebra::Geheel n[3]={u[1]*v[2]-u[2]*v[1],u[2]*v[0]-u[0]*v[2],u[0]*v[1]-u[1]*v[0]};
    const algebra::Geheel d=n[0]*(g[9]-g[0])+n[1]*(g[10]-g[1])+n[2]*(g[11]-g[2]);
    return detail::kw3(n).teken() && !(d*d-g[12]*g[12]*detail::kw3(n)).teken();
}
// Torus en vlak: het vlak staat loodrecht op de as op afstand r van het middenvlak (raakt langs een cirkel).
inline bool torus_raakt_vlak(const double a[3],const double b[3],const double c[3],const double o[3],
                             const double z[3],double r) {
    const auto g=detail::geheel<16>({a[0],a[1],a[2],b[0],b[1],b[2],c[0],c[1],c[2],o[0],o[1],o[2],z[0],z[1],z[2],r});
    const algebra::Geheel u[3]={g[3]-g[0],g[4]-g[1],g[5]-g[2]},v[3]={g[6]-g[0],g[7]-g[1],g[8]-g[2]};
    const algebra::Geheel n[3]={u[1]*v[2]-u[2]*v[1],u[2]*v[0]-u[0]*v[2],u[0]*v[1]-u[1]*v[0]};
    const algebra::Geheel zz[3]={g[12],g[13],g[14]};
    if (!detail::kw3(n).teken() || detail::kruis_kw(n,zz).teken()) return false;
    const algebra::Geheel d=n[0]*(g[9]-g[0])+n[1]*(g[10]-g[1])+n[2]*(g[11]-g[2]);
    return !(d*d-g[15]*g[15]*detail::kw3(n)).teken();
}
// Twee bollen: |m1 - m2| = r1 + r2 (buiten) of |r1 - r2| (binnen); niet dezelfde bol.
inline bool bollen_raken(const double m1[3],double r1,const double m2[3],double r2) {
    const auto g=detail::geheel<8>({m1[0],m1[1],m1[2],r1,m2[0],m2[1],m2[2],r2});
    const algebra::Geheel d[3]={g[4]-g[0],g[5]-g[1],g[6]-g[2]};
    const auto dd=detail::kw3(d);
    if (!dd.teken()) return false;
    return !(dd-detail::kw(g[3]+g[7])).teken() || !(dd-detail::kw(g[3]-g[7])).teken();
}
// Bol en cilinder: afstand van het middelpunt tot de as rc + rs (buiten), of rc - rs met rs <= rc (binnen; bij
// rs = rc ligt het middelpunt op de as en raakt de bol de mantel langs een grote cirkel).
inline bool bol_raakt_cilinder(const double m[3],double rs,const double o[3],const double z[3],double rc) {
    const auto g=detail::geheel<11>({m[0],m[1],m[2],rs,o[0],o[1],o[2],z[0],z[1],z[2],rc});
    const algebra::Geheel w[3]={g[0]-g[4],g[1]-g[5],g[2]-g[6]},zz[3]={g[7],g[8],g[9]};
    const auto d=detail::kruis_kw(w,zz),n=detail::kw3(zz);
    if (!(d-detail::kw(g[10]+g[3])*n).teken()) return true;
    return vergelijk(g[3],g[10])<=0 && !(d-detail::kw(g[10]-g[3])*n).teken();
}
// Twee cilinders: evenwijdige assen op afstand r1 + r2 of |r1 - r2| (niet dezelfde cilinder), of kruisende
// assen op afstand r1 + r2 (raken in één punt).
inline bool cilinders_raken(const double o1[3],const double z1[3],double r1,const double o2[3],const double z2[3],
                            double r2) {
    const auto g=detail::geheel<14>({o1[0],o1[1],o1[2],z1[0],z1[1],z1[2],r1,o2[0],o2[1],o2[2],z2[0],z2[1],z2[2],r2});
    const algebra::Geheel a[3]={g[3],g[4],g[5]},b[3]={g[10],g[11],g[12]},w[3]={g[7]-g[0],g[8]-g[1],g[9]-g[2]};
    const algebra::Geheel m[3]={a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]};
    if (!detail::kw3(m).teken()) {
        const auto d=detail::kruis_kw(w,a),n=detail::kw3(a);
        if (!d.teken()) return false;
        return !(d-detail::kw(g[6]+g[13])*n).teken() || !(d-detail::kw(g[6]-g[13])*n).teken();
    }
    const algebra::Geheel t=m[0]*w[0]+m[1]*w[1]+m[2]*w[2];
    return !(t*t-detail::kw(g[6]+g[13])*detail::kw3(m)).teken();
}
// De rechte door a en b raakt de bol (middelpunt m, straal r): haar afstand tot m is precies r, |d x (m - a)|² =
// r² |d|² met d = b - a (a != b). Ze raakt de bol dan in één punt, de voet van de loodlijn uit m.
inline bool lijn_raakt_bol(const double a[3],const double b[3],const double m[3],double r) {
    const auto g=detail::geheel<10>({a[0],a[1],a[2],b[0],b[1],b[2],m[0],m[1],m[2],r});
    const algebra::Geheel d[3]={g[3]-g[0],g[4]-g[1],g[5]-g[2]},w[3]={g[6]-g[0],g[7]-g[1],g[8]-g[2]};
    const auto dd=detail::kw3(d);
    return dd.teken() && !(detail::kruis_kw(d,w)-detail::kw(g[9])*dd).teken();
}
// De rechte door a en b raakt de cilinder (as o + t z, straal r) in één punt: ze is niet evenwijdig aan de as en
// haar afstand tot de as is precies r, ((d x z).(a - o))² = r² |d x z|² met d = b - a.
inline bool lijn_raakt_cilinder(const double a[3],const double b[3],const double o[3],const double z[3],double r) {
    const auto g=detail::geheel<13>({a[0],a[1],a[2],b[0],b[1],b[2],o[0],o[1],o[2],z[0],z[1],z[2],r});
    const algebra::Geheel d[3]={g[3]-g[0],g[4]-g[1],g[5]-g[2]},zz[3]={g[9],g[10],g[11]};
    const algebra::Geheel n[3]={d[1]*zz[2]-d[2]*zz[1],d[2]*zz[0]-d[0]*zz[2],d[0]*zz[1]-d[1]*zz[0]};
    const auto nn=detail::kw3(n);
    if (!nn.teken()) return false;
    const algebra::Geheel t=n[0]*(g[0]-g[6])+n[1]*(g[1]-g[7])+n[2]*(g[2]-g[8]);
    return !(t*t-detail::kw(g[12])*nn).teken();
}
// Teken van ((b - a) x (c - a)) . ((q1 - q0) x (q2 - q1)): de draaizin van de veelhoek q0 q1 q2 om de normaal van het
// vlak door a, b en c (1 tegen de klok in, -1 met de klok mee, 0 op één rechte of het vlak ontaard).
inline int draaizin(const double a[3],const double b[3],const double c[3],const double q0[3],const double q1[3],
                    const double q2[3]) {
    const auto g=detail::geheel<18>({a[0],a[1],a[2],b[0],b[1],b[2],c[0],c[1],c[2],q0[0],q0[1],q0[2],q1[0],q1[1],q1[2],
                                     q2[0],q2[1],q2[2]});
    const algebra::Geheel u[3]={g[3]-g[0],g[4]-g[1],g[5]-g[2]},v[3]={g[6]-g[0],g[7]-g[1],g[8]-g[2]};
    const algebra::Geheel s[3]={g[12]-g[9],g[13]-g[10],g[14]-g[11]},t[3]={g[15]-g[12],g[16]-g[13],g[17]-g[14]};
    const algebra::Geheel n[3]={u[1]*v[2]-u[2]*v[1],u[2]*v[0]-u[0]*v[2],u[0]*v[1]-u[1]*v[0]};
    const algebra::Geheel m[3]={s[1]*t[2]-s[2]*t[1],s[2]*t[0]-s[0]*t[2],s[0]*t[1]-s[1]*t[0]};
    return (n[0]*m[0]+n[1]*m[1]+n[2]*m[2]).teken();
}
// De tak van een spiltorus (middelpunt o, grote straal R > 0, buisstraal r) waar het punt p het dichtst bij ligt: het
// teken van S = |p - o|² + R² - r². Op de buitenste tak ((rho - R)² + h² = r²) is S = 2 R rho > 0, op de binnenste
// ((rho + R)² + h² = r²) is S = -2 R rho < 0; dichter bij de ene dan de andere tak betekent hetzelfde teken
// (|S - 2 R rho| < |S + 2 R rho| precies als S rho > 0). 0: op de as of in een zelfsnijpunt, onbeslist.
inline int torus_tak(const double p[3],const double o[3],double R,double r) {
    const auto g=detail::geheel<8>({p[0],p[1],p[2],o[0],o[1],o[2],R,r});
    const algebra::Geheel d[3]={g[0]-g[3],g[1]-g[4],g[2]-g[5]};
    return (detail::kw3(d)+detail::kw(g[6])-detail::kw(g[7])).teken();
}
// Torus en cilinder met dezelfde as: rc = R - r (in het gat) of R + r (eromheen).
inline bool torus_raakt_cilinder(const double o[3],const double z[3],double R,double r,const double oc[3],
                                 const double zc[3],double rc) {
    const auto g=detail::geheel<15>({o[0],o[1],o[2],z[0],z[1],z[2],R,r,oc[0],oc[1],oc[2],zc[0],zc[1],zc[2],rc});
    const algebra::Geheel a[3]={g[3],g[4],g[5]},b[3]={g[11],g[12],g[13]},w[3]={g[8]-g[0],g[9]-g[1],g[10]-g[2]};
    if (detail::kruis_kw(a,b).teken() || detail::kruis_kw(w,a).teken()) return false;
    return !(g[14]-g[6]+g[7]).teken() || !(g[14]-g[6]-g[7]).teken();
}
// Torus en cilinder met dezelfde as en rc = R: ze snijden elkaar langs de twee cirkels op hoogte -r en r van het
// middelpunt van de torus (de boven- en ondercirkel van de buis).
inline bool torus_cilinder_middencirkel(const double o[3],const double z[3],double R,const double oc[3],const double zc[3],
                                        double rc) {
    const auto g=detail::geheel<14>({o[0],o[1],o[2],z[0],z[1],z[2],R,oc[0],oc[1],oc[2],zc[0],zc[1],zc[2],rc});
    const algebra::Geheel a[3]={g[3],g[4],g[5]},b[3]={g[10],g[11],g[12]},w[3]={g[7]-g[0],g[8]-g[1],g[9]-g[2]};
    if (detail::kruis_kw(a,b).teken() || detail::kruis_kw(w,a).teken()) return false;
    return !(g[13]-g[6]).teken();
}
// Teken van de hoogte van p langs de as (o, z) min h: dot(p - o, z) - h |z|.
inline int hoogte_min(const double p[3],const double o[3],const double z[3],double h) {
    const auto g=detail::geheel<10>({p[0],p[1],p[2],o[0],o[1],o[2],z[0],z[1],z[2],h});
    const algebra::Geheel w[3]={g[0]-g[3],g[1]-g[4],g[2]-g[5]},zz[3]={g[6],g[7],g[8]};
    const auto t=w[0]*zz[0]+w[1]*zz[1]+w[2]*zz[2];
    const int st=t.teken(),sh=g[9].teken();
    if (st!=sh) return st>sh?1:-1;
    if (st==0) return 0;
    // Zelfde teken: vergelijk t^2 met h^2 |z|^2.
    const int s=(detail::kw(t)-detail::kw(g[9])*detail::kw3(zz)).teken();
    return st>0?s:-s;
}
// Torus en bol met het middelpunt op de as: rs = D - r of D + r, met D de afstand tot de middencirkel.
inline bool torus_raakt_bol(const double o[3],const double z[3],double R,double r,const double m[3],double rs) {
    const auto g=detail::geheel<12>({o[0],o[1],o[2],z[0],z[1],z[2],R,r,m[0],m[1],m[2],rs});
    const algebra::Geheel a[3]={g[3],g[4],g[5]},w[3]={g[8]-g[0],g[9]-g[1],g[10]-g[2]};
    if (detail::kruis_kw(w,a).teken()) return false;
    const auto n=detail::kw3(a),h=w[0]*a[0]+w[1]*a[1]+w[2]*a[2];
    const auto D2n=detail::kw(g[6])*n+h*h;  // D² |z|²
    if ((g[11]+g[7]).teken()>=0 && !(detail::kw(g[11]+g[7])*n-D2n).teken()) return true;
    return (g[11]-g[7]).teken()>=0 && !(detail::kw(g[11]-g[7])*n-D2n).teken();
}

// Staat z precies loodrecht op b - a?
inline bool loodrecht(const double z[3],const double a[3],const double b[3]) {
    const auto g=detail::geheel<9>({z[0],z[1],z[2],a[0],a[1],a[2],b[0],b[1],b[2]});
    return !(g[0]*(g[6]-g[3])+g[1]*(g[7]-g[4])+g[2]*(g[8]-g[5])).teken();
}

// Teken van det[b - a, c - a, d - a]: 0 als de vier punten precies in één vlak liggen.
inline int orient3d(const double a[3],const double b[3],const double c[3],const double d[3]) {
    const double bx=b[0]-a[0],by=b[1]-a[1],bz=b[2]-a[2];
    const double cx=c[0]-a[0],cy=c[1]-a[1],cz=c[2]-a[2];
    const double dx=d[0]-a[0],dy=d[1]-a[1],dz=d[2]-a[2];
    const double t1=bx*(cy*dz-cz*dy),t2=by*(cz*dx-cx*dz),t3=bz*(cx*dy-cy*dx);
    const double det=t1+t2+t3;
    const double perm=std::abs(bx)*(std::abs(cy*dz)+std::abs(cz*dy))+std::abs(by)*(std::abs(cz*dx)+std::abs(cx*dz))+
                      std::abs(bz)*(std::abs(cx*dy)+std::abs(cy*dx));
    const double grens=(7.0+56.0*0x1p-53)*0x1p-53*perm;
    if (det>grens) return 1;
    if (-det>grens) return -1;
    const auto g=detail::geheel<12>({a[0],a[1],a[2],b[0],b[1],b[2],c[0],c[1],c[2],d[0],d[1],d[2]});
    const algebra::Geheel ex=g[3]-g[0],ey=g[4]-g[1],ez=g[5]-g[2];
    const algebra::Geheel fx=g[6]-g[0],fy=g[7]-g[1],fz=g[8]-g[2];
    const algebra::Geheel hx=g[9]-g[0],hy=g[10]-g[1],hz=g[11]-g[2];
    return (ex*(fy*hz-fz*hy)+ey*(fz*hx-fx*hz)+ez*(fx*hy-fy*hx)).teken();
}

}
