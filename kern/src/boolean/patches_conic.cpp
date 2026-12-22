// The section of a plane with an analytic surface in closed form: a conic, exact as a rational quadratic curve
// (up to the rounding of the numbers), instead of a marched approximation. Parametrized by an angle t:
//   sphere    the circle m + e1 cos t + e2 sin t (e1, e2 perpendicular to n, length the radius of the circle);
//   cylinder  the image of the base circle o + x cos t + y sin t under the parallel projection along the axis onto
//             the plane (affine: an ellipse);
//   cone      the image of the directions d(t) = s z + |k| (x cos t + y sin t) from the apex A under the central
//             projection onto the plane, A + d h / (n.d) (an ellipse if the plane cuts every ruling of the half
//             cone): poles A + h d_i / (n.d_i), weights w_i (n.d_i);
//   torus     across its axis only: two circles about the axis.
// A piece between two angles is built from its end angles (arcs of at most 90 degrees, 45 for the cone), never
// cut from a full curve: a cut right next to a knot leaves a span of length zero.
//
// Only where that form is well determined: a plane (nearly) parallel to the axis of a cylinder, through the
// apex of a cone or parallel to a ruling goes to the marching (the conic would degenerate or become unbounded);
// no tolerance, a choice of method.
#include "boolean/patches.h"
#include "core/libm.h"
#include <cmath>

namespace wkern::patches {
using nurbs::Analytic;
using nurbs::Curve;
using free11::P;

namespace {
P unit_vec(P a) { return a/norm(a); }
// A unit vector perpendicular to n.
P transverse(P n) {
    const P h=std::abs(n.x)<.9?P{1,0,0}:P{0,1,0};
    return unit_vec(h-n*dot(h,n));
}
}

P Conic::point(double t) const {
    const double c=dmath::cos(t),s=dmath::sin(t);
    switch (kind) {
    case 3: return m+e1*c+e2*s;
    case 1: { const P q=m+e1*c+e2*s; return q-z*(dot(n,q-v)/cz); }
    default: { const P d=z*sign+(e1*c+e2*s)*k; return m+d*(h/dot(n,d)); }
    }
}
double Conic::angle(P p) const {
    P w=p-m;
    if (kind==1 || kind==2) w=w-z*dot(w,z);
    return dmath::atan2(dot(w,e2)/dot(e2,e2),dot(w,e1)/dot(e1,e1));
}
Curve Conic::arc(double t0,double t1) const {
    const double step=kind==2?wkern::pi_d/4:wkern::pi_d/2;
    const int N=std::max(1,int(std::ceil((t1-t0)/step-1e-9)));
    std::vector<Curve> st;
    for (int i=0;i<N;++i) {
        const double a=t0+(t1-t0)*i/N,b=i+1==N?t1:t0+(t1-t0)*(i+1)/N,mid=(a+b)/2,cw=dmath::cos((b-a)/2);
        const double ca=dmath::cos(a),sa=dmath::sin(a),cb=dmath::cos(b),sb=dmath::sin(b),cm=dmath::cos(mid)/cw,sm=dmath::sin(mid)/cw;
        if (kind==3) { st.push_back(nurbs::bezier({m+e1*ca+e2*sa,m+e1*cm+e2*sm,m+e1*cb+e2*sb},{1,cw,1})); continue; }
        if (kind==1) {
            auto to=[&](P q) { return q-z*(dot(n,q-v)/cz); };
            st.push_back(nurbs::bezier({to(m+e1*ca+e2*sa),to(m+e1*cm+e2*sm),to(m+e1*cb+e2*sb)},{1,cw,1}));
            continue;
        }
        const P d0=z*sign+(e1*ca+e2*sa)*k,d1=z*sign+(e1*cm+e2*sm)*k,d2=z*sign+(e1*cb+e2*sb)*k;
        const double n0=dot(n,d0),n1=dot(n,d1),n2=dot(n,d2);
        const double w0=std::abs(n0),w1=cw*std::abs(n1),w2=std::abs(n2);
        st.push_back(nurbs::bezier({m+d0*(h/n0),m+d1*(h/n1),m+d2*(h/n2)},{1,w1/std::sqrt(w0*w2),1}));
    }
    return nurbs::chain(st);
}

std::optional<Conic> face_slice(const Analytic& a,P c,P n) {
    n=unit_vec(n);
    const P z=unit_vec(a.z);
    Conic ks;
    ks.kind=a.kind; ks.n=n; ks.z=z; ks.v=c;
    switch (a.kind) {
    case 3: {
        // Sphere: the circle with center o - n d and radius sqrt(r² - d²).
        const double d=dot(a.o-c,n);
        // touches or misses (decided exactly in the boolean): no intersection line
        if (!(std::abs(d)<a.r)) return std::nullopt;
        const double rho=std::sqrt((a.r-d)*(a.r+d));
        ks.m=a.o-n*d; ks.e1=transverse(n)*rho; ks.e2=cross(n,transverse(n))*rho;
        return ks;
    }
    case 1: {
        // Cylinder: the base circle through o, projected along the axis onto the plane.
        ks.cz=dot(n,z);
        if (!(std::abs(ks.cz)>=1e-3)) return std::nullopt;
        ks.m=a.o; ks.e1=transverse(z)*a.r; ks.e2=cross(z,transverse(z))*a.r;
        return ks;
    }
    case 2: {
        // Cone: every direction d(t) (also the middle directions of arcs up to 45 degrees, length up to 1 / cos
        // 22.5 degrees) must cut the plane on the side of the half cone: n.d everywhere with the sign of h and
        // well away from zero.
        if (!(std::abs(a.k)>0)) return std::nullopt;
        ks.sign=a.k>0?1.:-1.; ks.k=std::abs(a.k);
        ks.m=a.o-z*(a.r/a.k);
        ks.h=dot(n,c-ks.m);
        ks.e1=transverse(z); ks.e2=cross(z,ks.e1);
        const double nz=dot(n,z)*ks.sign,ns=dmath::hypot(dot(n,ks.e1),dot(n,ks.e2));
        const double low=std::abs(nz)-ks.k*ns/dmath::cos(wkern::pi_d/8);
        if (!(low>=1e-3*(1+ks.k)) || !(nz*ks.h>0)) return std::nullopt;
        return ks;
    }
    default: return std::nullopt;
    }
}

std::vector<Conic> torus_slices(const Analytic& a,P c) {
    const P z=unit_vec(a.z);
    const double h=dot(c-a.o,z);
    std::vector<Conic> out;
    if (!(a.k>a.r) || !(std::abs(h)<a.r*(1-1e-9))) return out;
    const double w=std::sqrt((a.r-h)*(a.r+h));
    for (double rho:{a.k-w,a.k+w}) {
        Conic k;
        k.kind=3; k.n=k.z=z; k.v=c; k.m=a.o+z*h;
        k.e1=transverse(z)*rho; k.e2=cross(z,transverse(z))*rho;
        out.push_back(k);
    }
    return out;
}
}
