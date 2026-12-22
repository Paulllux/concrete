// Sizes of the rolling ball strip between post and base, with disk arithmetic and a Gauss rule.
#include "features/post_blend.h"
#include "solids/boundary_integral.h"

// The disk arithmetic and the Gauss rule require /fp:strict.
namespace wkern::feat {
namespace {
namespace disk=freeform::boundary;
using disk::S;
using disk::Split;

S to_disk(const R& x) {
    auto& t=x.i.c.front();
    return disk::from({t.l,t.h,Z(1).shift(x.i.bits)});
}
R to_series(S x) { return R(R(0).i.constant(disk::range(x))); }

struct Contribution {
    S area,volume;
    Contribution operator+(const Contribution& b) const { return {area+b.area,volume+b.volume}; }
    Contribution operator*(S s) const { return {area*s,volume*s}; }
    double norm() const { return std::max(area.norm(),volume.norm()); }
    Contribution ample(double e) const { return {area.ample(e),volume.ample(e)}; }
};

// Halving asin(q) twice gives atan(v). The analytic series converges on the whole complex disk. For |v|<=1/4
// (1/4)^61 / (61*(1-1/16)) bounds the remainder after thirty terms.
S outer_angle(S q,S s) {
    S u=q/(1+s),v=u/(1+root(1+u*u));
    if (!(v.norm()<=.25)) throw Split{};
    static const S half_pi=to_disk(pi()/2);
    static const auto coef=[] {
        std::array<S,30> c;
        for (int j=0;j<30;++j) c[j]=S(1)/(2*j+1);
        return c;
    }();
    S x=-v*v,p=coef[29];
    for (int j=28;j>=0;--j) p=coef[j]+x*p;
    return half_pi-4*(p*v).ample(0x1p-126);
}

struct RollingTrack {
    bool sphere;
    S r,R,z0,a,b,y,rho;

    // x,y are the horizontal coordinates relative to the axis or the sphere center. T is the unit tangent in
    // the ground plane and k the curvature there.
    Contribution strip(S x,S h,S nx,S ny,S tx,S ty,S k) const {
        S g=root(R*R-h*h-(sphere?x*x:S(0)));
        S dz=-(h*ty+(sphere?x*tx:S(0)))/g;
        S ll=1+dz*dz;
        S q=(h*ny+(sphere?x*nx:S(0)))/R;
        S s=root(1-q*q);
        S gamma=outer_angle(q,s);
        // The arc direction U=n cos(beta) + B sin(beta) with B=(w-q*n)/s has U'.C'=k cos(beta)+j sin(beta).
        S j=((sphere?ll:ty*ty+dz*dz)/R-q*k)/s;
        // Positive Jacobian on the whole strip, including the end arcs.
        if ((ll*ll-r*r*(k*k+j*j)).sign()!=1) throw Split{};
        S a1=1-q,a2=(gamma-s*q)*.5,a3=a1*a1*(2+q)/3;
        // J_i = integral sin(beta)^i (|C'|² - r U'.C') d beta.
        S J0=ll*gamma-r*(k*s+j*a1);
        S J1=ll*a1-r*(k*s*s*.5+j*a2);
        S J2=ll*a2-r*(k*s*s*s/3+j*a3);
        S bz=g/(R*s);
        return Contribution{J0,bz*((z0+g)*J1-r*bz*J2)}*(1/root(ll));
    }

    Contribution measure() const {
        Contribution out;
        // Integration over the ground arc length. On the four quarter arcs t = tan(phi/2) runs through the unit
        // interval. The integrals do not depend on the chosen direction.
        for (int sy:{-1,1}) {
            if ((b-a).sign()) {
                out=out+disk::integral([&](S t) {
                    return strip(a+t*(b-a),y+sy*rho,0,sy,1,0,0);
                },false)*(b-a);
            }
            for (int sx:{-1,1}) {
                out=out+disk::integral([&](S t) {
                    S d=1/(1+t*t),c=(1-t*t)*d,s=2*t*d;
                    S nx=sx*c,ny=sy*s;
                    auto x=(sx<0?a:b)+rho*nx;
                    return strip(x,y+rho*ny,nx,ny,-sx*s,sy*c,1/rho)*(2*d);
                },false)*rho;
            }
        }
        return out*r;
    }
};
}

void roll_size9(const Roll& l,Model& m) {
    R a=l.a-l.c[0],b=l.b-l.c[0],y=l.y-l.c[1];
    auto bound=l.radius-l.s;
    if (l.r<=0 || l.s<=0 || a>b || bound<=0 ||
        (l.sphere?std::max(a*a,b*b):R(0))+y*y>=bound*bound)
        throw Unsupported("rolling strip up to the equator");
    RollingTrack track{l.sphere,to_disk(l.r),to_disk(l.radius+l.r),to_disk(l.c[2]),
              to_disk(a),to_disk(b),to_disk(y),to_disk(l.s+l.r)};
    if (a!=b && (track.b-track.a).sign()!=1)
        throw Unsupported("undecided length of the rolling path");
    auto sum=track.measure();
    m.area=m.area+to_series(sum.area);
    m.volume=m.volume+to_series(sum.volume);
}
}
