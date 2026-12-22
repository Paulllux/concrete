// Sizes of a pipe bend and a slanted ring section with disk arithmetic.
#include "solids/ring_mass.h"

namespace wkern::measurement {
using namespace freeform::boundary;

// Cut at y=r sin(t). The two rectangles of the straight legs share a square if s=r cos(t)>R. In the first
// quadrant lies the ring sector [a,b]. Integrate over 0<=t<=pi/2 and mirror in y=0.
Sum pipe_bend(Point sizes,S scale,bool fine) {
    auto R=number(sizes[0])/scale,r=number(sizes[1])/scale,L=number(sizes[2])/scale;
    V clip{R/r,root((r-R)*(r+R))/r,0};
    auto part=[&](V begin,V end,bool overlap) {
        return arc(begin,end,[&](V t,V dt) {
            S s=r*t[0],y=r*t[1],b=R+s;
            S a=overlap?S{}:R-s,q=overlap?s-R:S{};
            S a2=a*a,b2=b*b,q2=q*q;
            S v=4*L*s-q2+pi()*(b2-a2)/4;
            S m=2*L*s*(R-L/2)+q2*q/2+(b2*b-a2*a)/3;
            S xx=2*L*s*(R*R+(s*s+L*L)/3)-q2*q2/3+pi()*(b2*b2-a2*a2)/16;
            S xz=-2*L*L*s*R-q2*q2/4+(b2*b2-a2*a2)/8;
            // On the lateral the area measure is r dt times the length of the visible sides and circular arcs
            // in the section.
            Sum z;
            z.a=r*(4*L-2*q+pi()*(a+b)/2);
            z.v=3*s*v;
            z.m[0]=z.m[2]=4*s*m;
            z.q[0][0]=z.q[2][2]=5*s*xx;
            z.q[0][2]=z.q[2][0]=5*s*xz;
            z.q[1][1]=5*s*y*y*v;
            return z*(2*(t[0]*dt[1]-t[1]*dt[0]));
        },fine);
    };
    auto z=part(axis(0),clip,true)+part(clip,axis(1),false);
    z.a=z.a+2*pi()*r*r;
    return z;
}

// For a central cut all even moments are kept exactly for half by point symmetry. In polar direction phi the
// planar section has radii sqrt(delta+d²) ± d, with d²=q+R² sin²(alpha) sin²(phi).
Sum slanted_ring(const freeform::RingSection& ring,S scale,bool fine) {
    auto R=ring.R/scale,r=ring.r/scale,s=ring.sine,c=ring.cosine;
    auto r2=r*r,R2=R*R,delta=(R-r)*(R+r),q=(r-R*s)*(r+R*s);
    if (q.sign()!=1) throw Unsupported("undecided torus section");
    auto z=arc(axis(0),axis(1),[&](V t,V dt) {
        auto u=t[0],v=t[1];
        auto d2=q+kw(R*s*v);
        Sum part;
        part.a=8*root(d2)*root(delta+d2);
        // At fixed azimuth the section in (rho-R,z) is a truncated disk, with normal n and distance a from the
        // middle. The half chord b follows without subtraction from the positive clearance q.
        auto l=root(c*c+kw(s*u)),nx=-s*u/l,nz=c/l,a=-R*nx;
        auto b=root(q+delta*kw(s*v))/l;
        auto b3=b*b*b,ab=a*b;
        // Only deviations from a half disk remain in the first moment. The terms with asin(a/r) together have
        // the factor (R²+r²/4)r² cos(phi) for x. Integration by parts removes asin.
        auto i1=-2*b3/3,nn=ab*(2*a*a-r2)/4,tt=(r2*ab-nn)/3;
        auto angle=kw(v)*R*s*c*c/(l*l*l*b);
        auto x=u*(R2*ab+2*R*nx*i1+nn*nx*nx+tt*nz*nz)+(R2+r2/4)*r2*angle;
        auto height=R*nz*i1+nx*nz*(nn-tt);
        part.m[0]=16*x;
        part.m[2]=16*height;
        return part*(u*dt[1]-v*dt[0]);
    },fine);
    auto volume=pi()*pi()*R*r2;
    z.a=z.a+2*pi()*pi()*R*r;
    z.v=3*volume;
    z.q[0][0]=z.q[1][1]=5*volume*(R2+3*r2/4)/2;
    z.q[2][2]=5*volume*r2/4;
    return z;
}
}
