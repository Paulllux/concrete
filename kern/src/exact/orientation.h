#pragma once
// Exact position of points with double coordinates: the sign of a determinant, first in double with an error
// bound (Shewchuk 1997, the static filters of orient2d and orient3d), when in doubt exactly with arbitrary-size
// integers (every double is m 2^e with an integer m; all numbers scaled to the smallest exponent). No
// tolerance: 0 means exactly on the line or in the plane.
#include "core/integer.h"
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>

namespace wkern::exact {

namespace detail {
// x = m 2^e with an integer m (at most 53 bits); 0 gives m = 0.
inline void split(double x,std::int64_t& m,int& e) {
    if (x==0) { m=0; e=0; return; }
    int k;
    const double f=std::frexp(x,&k);
    m=std::int64_t(std::ldexp(f,53));
    e=k-53;
}
// The numbers as integers on one common scale 2^(smallest exponent).
template<std::size_t N> std::array<algebra::BigInt,N> integer(const std::array<double,N>& x) {
    std::array<std::int64_t,N> m{};
    std::array<int,N> e{};
    int low=0;
    bool first=true;
    for (std::size_t i=0;i<N;++i) {
        split(x[i],m[i],e[i]);
        if (m[i] && (first || e[i]<low)) { low=e[i]; first=false; }
    }
    std::array<algebra::BigInt,N> g;
    for (std::size_t i=0;i<N;++i) g[i]=m[i]?algebra::BigInt(m[i]).shift(std::size_t(e[i]-low)):algebra::BigInt(0);
    return g;
}
}

// Sign of u . v, exact: three rounded products and two rounded sums are off by less than 4u (|u||v|), u = 2^-53.
inline int dot_sign(const double u[3],const double v[3]) {
    const double x=u[0]*v[0],y=u[1]*v[1],z=u[2]*v[2],s=x+y+z;
    const double bound=4*0x1p-53*(std::abs(x)+std::abs(y)+std::abs(z));
    if (s>bound) return 1;
    if (-s>bound) return -1;
    const auto g=detail::integer<6>({u[0],u[1],u[2],v[0],v[1],v[2]});
    return (g[0]*g[3]+g[1]*g[4]+g[2]*g[5]).sign();
}

// Sign of (b - a) x (c - a) in the plane: 1 left (counterclockwise), -1 right, 0 on one line.
inline int orient2d(const double a[2],const double b[2],const double c[2]) {
    const double l=(b[0]-a[0])*(c[1]-a[1]),r=(b[1]-a[1])*(c[0]-a[0]),d=l-r;
    const double bound=(3.0+16.0*0x1p-53)*0x1p-53*(std::abs(l)+std::abs(r));
    if (d>bound) return 1;
    if (-d>bound) return -1;
    const auto g=detail::integer<6>({a[0],a[1],b[0],b[1],c[0],c[1]});
    return ((g[2]-g[0])*(g[5]-g[1])-(g[3]-g[1])*(g[4]-g[0])).sign();
}

// Sign of det[u, v, b - a] (exact): 0 if the lines a + s u and b + t v lie in one plane.
inline int det_lines(const double u[3],const double v[3],const double a[3],const double b[3]) {
    const auto g=detail::integer<12>({u[0],u[1],u[2],v[0],v[1],v[2],a[0],a[1],a[2],b[0],b[1],b[2]});
    const algebra::BigInt wx=g[9]-g[6],wy=g[10]-g[7],wz=g[11]-g[8];
    return (g[0]*(g[4]*wz-g[5]*wy)+g[1]*(g[5]*wx-g[3]*wz)+g[2]*(g[3]*wy-g[4]*wx)).sign();
}
// Are u and v exactly parallel (u x v = 0, exact)?
inline bool parallel(const double u[3],const double v[3]) {
    const auto g=detail::integer<6>({u[0],u[1],u[2],v[0],v[1],v[2]});
    return !(g[1]*g[5]-g[2]*g[4]).sign() && !(g[2]*g[3]-g[0]*g[5]).sign() && !(g[0]*g[4]-g[1]*g[3]).sign();
}

// Does the cylinder (axis o + t z, radius r) touch the plane through a, b and c along a ruling (axis parallel
// to the plane at distance exactly r)? Then 1 or -1: the side of the plane where the cylinder lies (the sign of
// det[b - a, c - a, o - a]); otherwise 0. Exact: (n.(o - a))² = r² |n|² and n.z = 0 with n = (b - a) x (c - a).
inline int cylinder_touches_face(const double a[3],const double b[3],const double c[3],const double o[3],
                                const double z[3],double r) {
    const auto g=detail::integer<16>({a[0],a[1],a[2],b[0],b[1],b[2],c[0],c[1],c[2],o[0],o[1],o[2],z[0],z[1],z[2],r});
    const algebra::BigInt ux=g[3]-g[0],uy=g[4]-g[1],uz=g[5]-g[2],vx=g[6]-g[0],vy=g[7]-g[1],vz=g[8]-g[2];
    const algebra::BigInt nx=uy*vz-uz*vy,ny=uz*vx-ux*vz,nz=ux*vy-uy*vx;
    if ((nx*g[12]+ny*g[13]+nz*g[14]).sign()) return 0;
    const algebra::BigInt d=nx*(g[9]-g[0])+ny*(g[10]-g[1])+nz*(g[11]-g[2]);
    if ((d*d-g[15]*g[15]*(nx*nx+ny*ny+nz*nz)).sign()) return 0;
    return d.sign();
}

// Touching without intersecting, exact on the surfaces (integers, no tolerance). The plane through a, b and c;
// sphere (center c, radius r); cylinder and torus with axis o + t z (z need not be a unit vector); torus with
// large radius R and tube radius r. Two surfaces that touch each other this way (at a point or along a curve)
// intersect nowhere: their pair gets no intersection line.
namespace detail {
inline algebra::BigInt kw(const algebra::BigInt& x) { return x*x; }
// |u x v|²
inline algebra::BigInt cross_kw(const algebra::BigInt* u,const algebra::BigInt* v) {
    return kw(u[1]*v[2]-u[2]*v[1])+kw(u[2]*v[0]-u[0]*v[2])+kw(u[0]*v[1]-u[1]*v[0]);
}
inline algebra::BigInt kw3(const algebra::BigInt* u) { return kw(u[0])+kw(u[1])+kw(u[2]); }
}
// Sphere and plane: the distance from the center to the plane is r.
inline bool sphere_touches_face(const double a[3],const double b[3],const double c[3],const double m[3],double r) {
    const auto g=detail::integer<13>({a[0],a[1],a[2],b[0],b[1],b[2],c[0],c[1],c[2],m[0],m[1],m[2],r});
    const algebra::BigInt u[3]={g[3]-g[0],g[4]-g[1],g[5]-g[2]},v[3]={g[6]-g[0],g[7]-g[1],g[8]-g[2]};
    const algebra::BigInt n[3]={u[1]*v[2]-u[2]*v[1],u[2]*v[0]-u[0]*v[2],u[0]*v[1]-u[1]*v[0]};
    const algebra::BigInt d=n[0]*(g[9]-g[0])+n[1]*(g[10]-g[1])+n[2]*(g[11]-g[2]);
    return detail::kw3(n).sign() && !(d*d-g[12]*g[12]*detail::kw3(n)).sign();
}
// Torus and plane: the plane is perpendicular to the axis at distance r from the middle plane (touches along a
// circle).
inline bool torus_touches_face(const double a[3],const double b[3],const double c[3],const double o[3],
                             const double z[3],double r) {
    const auto g=detail::integer<16>({a[0],a[1],a[2],b[0],b[1],b[2],c[0],c[1],c[2],o[0],o[1],o[2],z[0],z[1],z[2],r});
    const algebra::BigInt u[3]={g[3]-g[0],g[4]-g[1],g[5]-g[2]},v[3]={g[6]-g[0],g[7]-g[1],g[8]-g[2]};
    const algebra::BigInt n[3]={u[1]*v[2]-u[2]*v[1],u[2]*v[0]-u[0]*v[2],u[0]*v[1]-u[1]*v[0]};
    const algebra::BigInt zz[3]={g[12],g[13],g[14]};
    if (!detail::kw3(n).sign() || detail::cross_kw(n,zz).sign()) return false;
    const algebra::BigInt d=n[0]*(g[9]-g[0])+n[1]*(g[10]-g[1])+n[2]*(g[11]-g[2]);
    return !(d*d-g[15]*g[15]*detail::kw3(n)).sign();
}
// Two spheres: |m1 - m2| = r1 + r2 (outside) or |r1 - r2| (inside); not the same sphere.
inline bool spheres_touch(const double m1[3],double r1,const double m2[3],double r2) {
    const auto g=detail::integer<8>({m1[0],m1[1],m1[2],r1,m2[0],m2[1],m2[2],r2});
    const algebra::BigInt d[3]={g[4]-g[0],g[5]-g[1],g[6]-g[2]};
    const auto dd=detail::kw3(d);
    if (!dd.sign()) return false;
    return !(dd-detail::kw(g[3]+g[7])).sign() || !(dd-detail::kw(g[3]-g[7])).sign();
}
// Sphere and cylinder: distance from the center to the axis rc + rs (outside), or rc - rs with rs <= rc
// (inside; at rs = rc the center lies on the axis and the sphere touches the lateral along a great circle).
inline bool sphere_touches_cylinder(const double m[3],double rs,const double o[3],const double z[3],double rc) {
    const auto g=detail::integer<11>({m[0],m[1],m[2],rs,o[0],o[1],o[2],z[0],z[1],z[2],rc});
    const algebra::BigInt w[3]={g[0]-g[4],g[1]-g[5],g[2]-g[6]},zz[3]={g[7],g[8],g[9]};
    const auto d=detail::cross_kw(w,zz),n=detail::kw3(zz);
    if (!(d-detail::kw(g[10]+g[3])*n).sign()) return true;
    return compare(g[3],g[10])<=0 && !(d-detail::kw(g[10]-g[3])*n).sign();
}
// Two cylinders: parallel axes at distance r1 + r2 or |r1 - r2| (not the same cylinder), or skew axes at
// distance r1 + r2 (touching at one point).
inline bool cylinders_touch(const double o1[3],const double z1[3],double r1,const double o2[3],const double z2[3],
                            double r2) {
    const auto g=detail::integer<14>({o1[0],o1[1],o1[2],z1[0],z1[1],z1[2],r1,o2[0],o2[1],o2[2],z2[0],z2[1],z2[2],r2});
    const algebra::BigInt a[3]={g[3],g[4],g[5]},b[3]={g[10],g[11],g[12]},w[3]={g[7]-g[0],g[8]-g[1],g[9]-g[2]};
    const algebra::BigInt m[3]={a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]};
    if (!detail::kw3(m).sign()) {
        const auto d=detail::cross_kw(w,a),n=detail::kw3(a);
        if (!d.sign()) return false;
        return !(d-detail::kw(g[6]+g[13])*n).sign() || !(d-detail::kw(g[6]-g[13])*n).sign();
    }
    const algebra::BigInt t=m[0]*w[0]+m[1]*w[1]+m[2]*w[2];
    return !(t*t-detail::kw(g[6]+g[13])*detail::kw3(m)).sign();
}
// The line through a and b touches the sphere (center m, radius r): its distance to m is exactly r, |d x (m -
// a)|² = r² |d|² with d = b - a (a != b). It then touches the sphere at one point, the foot of the
// perpendicular from m.
inline bool line_touches_sphere(const double a[3],const double b[3],const double m[3],double r) {
    const auto g=detail::integer<10>({a[0],a[1],a[2],b[0],b[1],b[2],m[0],m[1],m[2],r});
    const algebra::BigInt d[3]={g[3]-g[0],g[4]-g[1],g[5]-g[2]},w[3]={g[6]-g[0],g[7]-g[1],g[8]-g[2]};
    const auto dd=detail::kw3(d);
    return dd.sign() && !(detail::cross_kw(d,w)-detail::kw(g[9])*dd).sign();
}
// The line through a and b touches the cylinder (axis o + t z, radius r) at one point: it is not parallel to
// the axis and its distance to the axis is exactly r, ((d x z).(a - o))² = r² |d x z|² with d = b - a.
inline bool line_touches_cylinder(const double a[3],const double b[3],const double o[3],const double z[3],double r) {
    const auto g=detail::integer<13>({a[0],a[1],a[2],b[0],b[1],b[2],o[0],o[1],o[2],z[0],z[1],z[2],r});
    const algebra::BigInt d[3]={g[3]-g[0],g[4]-g[1],g[5]-g[2]},zz[3]={g[9],g[10],g[11]};
    const algebra::BigInt n[3]={d[1]*zz[2]-d[2]*zz[1],d[2]*zz[0]-d[0]*zz[2],d[0]*zz[1]-d[1]*zz[0]};
    const auto nn=detail::kw3(n);
    if (!nn.sign()) return false;
    const algebra::BigInt t=n[0]*(g[0]-g[6])+n[1]*(g[1]-g[7])+n[2]*(g[2]-g[8]);
    return !(t*t-detail::kw(g[12])*nn).sign();
}
// Sign of ((b - a) x (c - a)) . ((q1 - q0) x (q2 - q1)): the turning sense of the polygon q0 q1 q2 around the
// normal of the plane through a, b and c (1 counterclockwise, -1 clockwise, 0 on one line or the plane is
// degenerate).
inline int rotation_sense(const double a[3],const double b[3],const double c[3],const double q0[3],const double q1[3],
                    const double q2[3]) {
    const auto g=detail::integer<18>({a[0],a[1],a[2],b[0],b[1],b[2],c[0],c[1],c[2],q0[0],q0[1],q0[2],q1[0],q1[1],q1[2],
                                     q2[0],q2[1],q2[2]});
    const algebra::BigInt u[3]={g[3]-g[0],g[4]-g[1],g[5]-g[2]},v[3]={g[6]-g[0],g[7]-g[1],g[8]-g[2]};
    const algebra::BigInt s[3]={g[12]-g[9],g[13]-g[10],g[14]-g[11]},t[3]={g[15]-g[12],g[16]-g[13],g[17]-g[14]};
    const algebra::BigInt n[3]={u[1]*v[2]-u[2]*v[1],u[2]*v[0]-u[0]*v[2],u[0]*v[1]-u[1]*v[0]};
    const algebra::BigInt m[3]={s[1]*t[2]-s[2]*t[1],s[2]*t[0]-s[0]*t[2],s[0]*t[1]-s[1]*t[0]};
    return (n[0]*m[0]+n[1]*m[1]+n[2]*m[2]).sign();
}
// The branch of a spindle torus (center o, large radius R > 0, tube radius r) closest to the point p: the sign
// of S = |p - o|² + R² - r². On the outer branch ((rho - R)² + h² = r²) S = 2 R rho > 0, on the inner one ((rho
// + R)² + h² = r²) S = -2 R rho < 0; closer to one branch than to the other means the same sign (|S - 2 R rho|
// < |S + 2 R rho| exactly when S rho > 0). 0: on the axis or at a self-intersection point, undecided.
inline int torus_branch(const double p[3],const double o[3],double R,double r) {
    const auto g=detail::integer<8>({p[0],p[1],p[2],o[0],o[1],o[2],R,r});
    const algebra::BigInt d[3]={g[0]-g[3],g[1]-g[4],g[2]-g[5]};
    return (detail::kw3(d)+detail::kw(g[6])-detail::kw(g[7])).sign();
}
// Torus and cylinder with the same axis: rc = R - r (in the hole) or R + r (around it).
inline bool torus_touches_cylinder(const double o[3],const double z[3],double R,double r,const double oc[3],
                                 const double zc[3],double rc) {
    const auto g=detail::integer<15>({o[0],o[1],o[2],z[0],z[1],z[2],R,r,oc[0],oc[1],oc[2],zc[0],zc[1],zc[2],rc});
    const algebra::BigInt a[3]={g[3],g[4],g[5]},b[3]={g[11],g[12],g[13]},w[3]={g[8]-g[0],g[9]-g[1],g[10]-g[2]};
    if (detail::cross_kw(a,b).sign() || detail::cross_kw(w,a).sign()) return false;
    return !(g[14]-g[6]+g[7]).sign() || !(g[14]-g[6]-g[7]).sign();
}
// Torus and cylinder with the same axis and rc = R: they intersect along the two circles at height -r and r
// from the center of the torus (the top and bottom circle of the tube).
inline bool torus_cylinder_middle_circle(const double o[3],const double z[3],double R,const double oc[3],const double zc[3],
                                        double rc) {
    const auto g=detail::integer<14>({o[0],o[1],o[2],z[0],z[1],z[2],R,oc[0],oc[1],oc[2],zc[0],zc[1],zc[2],rc});
    const algebra::BigInt a[3]={g[3],g[4],g[5]},b[3]={g[10],g[11],g[12]},w[3]={g[7]-g[0],g[8]-g[1],g[9]-g[2]};
    if (detail::cross_kw(a,b).sign() || detail::cross_kw(w,a).sign()) return false;
    return !(g[13]-g[6]).sign();
}
// Sign of the height of p along the axis (o, z) minus h: dot(p - o, z) - h |z|.
inline int height_min(const double p[3],const double o[3],const double z[3],double h) {
    const auto g=detail::integer<10>({p[0],p[1],p[2],o[0],o[1],o[2],z[0],z[1],z[2],h});
    const algebra::BigInt w[3]={g[0]-g[3],g[1]-g[4],g[2]-g[5]},zz[3]={g[6],g[7],g[8]};
    const auto t=w[0]*zz[0]+w[1]*zz[1]+w[2]*zz[2];
    const int st=t.sign(),sh=g[9].sign();
    if (st!=sh) return st>sh?1:-1;
    if (st==0) return 0;
    // Same sign: compare t^2 with h^2 |z|^2.
    const int s=(detail::kw(t)-detail::kw(g[9])*detail::kw3(zz)).sign();
    return st>0?s:-s;
}
// Torus and sphere with the center on the axis: rs = D - r or D + r, with D the distance to the center circle.
inline bool torus_touches_sphere(const double o[3],const double z[3],double R,double r,const double m[3],double rs) {
    const auto g=detail::integer<12>({o[0],o[1],o[2],z[0],z[1],z[2],R,r,m[0],m[1],m[2],rs});
    const algebra::BigInt a[3]={g[3],g[4],g[5]},w[3]={g[8]-g[0],g[9]-g[1],g[10]-g[2]};
    if (detail::cross_kw(w,a).sign()) return false;
    const auto n=detail::kw3(a),h=w[0]*a[0]+w[1]*a[1]+w[2]*a[2];
    const auto D2n=detail::kw(g[6])*n+h*h;  // D² |z|²
    if ((g[11]+g[7]).sign()>=0 && !(detail::kw(g[11]+g[7])*n-D2n).sign()) return true;
    return (g[11]-g[7]).sign()>=0 && !(detail::kw(g[11]-g[7])*n-D2n).sign();
}

// Is z exactly perpendicular to b - a?
inline bool perpendicular(const double z[3],const double a[3],const double b[3]) {
    const auto g=detail::integer<9>({z[0],z[1],z[2],a[0],a[1],a[2],b[0],b[1],b[2]});
    return !(g[0]*(g[6]-g[3])+g[1]*(g[7]-g[4])+g[2]*(g[8]-g[5])).sign();
}

// Sign of det[b - a, c - a, d - a]: 0 if the four points lie exactly in one plane.
inline int orient3d(const double a[3],const double b[3],const double c[3],const double d[3]) {
    const double bx=b[0]-a[0],by=b[1]-a[1],bz=b[2]-a[2];
    const double cx=c[0]-a[0],cy=c[1]-a[1],cz=c[2]-a[2];
    const double dx=d[0]-a[0],dy=d[1]-a[1],dz=d[2]-a[2];
    const double t1=bx*(cy*dz-cz*dy),t2=by*(cz*dx-cx*dz),t3=bz*(cx*dy-cy*dx);
    const double det=t1+t2+t3;
    const double perm=std::abs(bx)*(std::abs(cy*dz)+std::abs(cz*dy))+std::abs(by)*(std::abs(cz*dx)+std::abs(cx*dz))+
                      std::abs(bz)*(std::abs(cx*dy)+std::abs(cy*dx));
    const double bound=(7.0+56.0*0x1p-53)*0x1p-53*perm;
    if (det>bound) return 1;
    if (-det>bound) return -1;
    const auto g=detail::integer<12>({a[0],a[1],a[2],b[0],b[1],b[2],c[0],c[1],c[2],d[0],d[1],d[2]});
    const algebra::BigInt ex=g[3]-g[0],ey=g[4]-g[1],ez=g[5]-g[2];
    const algebra::BigInt fx=g[6]-g[0],fy=g[7]-g[1],fz=g[8]-g[2];
    const algebra::BigInt hx=g[9]-g[0],hy=g[10]-g[1],hz=g[11]-g[2];
    return (ex*(fy*hz-fz*hy)+ey*(fz*hx-fx*hz)+ez*(fx*hy-fy*hx)).sign();
}

}
