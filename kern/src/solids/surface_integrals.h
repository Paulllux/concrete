#pragma once
// Boundary integrals over plane, cylinder, cone and sphere with disk numbers: flux and moments.
#include "solids/boundary_integral.h"

// All computations in this chart use the outward bounded disks of the cut edge. Compile with /fp:strict.
namespace wkern::freeform::boundary {
inline S pi() {
    static const S p=from(algebra::volume::cylinder(1,1,192));
    return p;
}
inline S number(const algebra::Fraction& q) { return from(algebra::volume::bounds(q)); }
inline S ree(const algebra::Real& x) { return from(algebra::volume::bounds(x,200)); }
inline S kw(S a) { return a*a; }
inline S length(const V& p) { return root(in(p,p)); }
inline V radial(const V& p,const V& w) { return p-w*in(w,p); }

// Signed area, flux of X, of X_i X and of X_i X_j X. The divisors from the divergence theorem are 3, 4 and 5
// respectively.
struct Sum {
    S a,v;
    V m{};
    std::array<V,3> q{};
    Sum operator+(const Sum& b) const {
        Sum t{a+b.a,v+b.v,m+b.m};
        for (int i=0;i<3;++i) t.q[i]=q[i]+b.q[i];
        return t;
    }
    Sum operator*(S s) const {
        Sum t{a*s,v*s,m*s};
        for (int i=0;i<3;++i) t.q[i]=q[i]*s;
        return t;
    }
    double norm() const {
        double n=std::max(a.norm(),v.norm());
        for (int i=0;i<3;++i) {
            n=std::max(n,m[i].norm());
            for (auto k:q[i]) n=std::max(n,k.norm());
        }
        return n;
    }
    Sum ample(double r) const {
        Sum t=*this;
        t.a=a.ample(r); t.v=v.ample(r);
        for (int i=0;i<3;++i) {
            t.m[i]=m[i].ample(r);
            for (int j=0;j<3;++j) t.q[i][j]=q[i][j].ample(r);
        }
        return t;
    }
};

inline Sum sample_flux(S a,S v,const V& p) {
    Sum s{a,v,p*v};
    for (int i=0;i<3;++i) s.q[i]=s.m*p[i];
    return s;
}

// Integrate over the fan from c to the directed edge on a plane. For a straight side the barycentric moments
// are known directly.
inline Sum triangle(const V& c,const V& p,const V& q,const V& w) {
    S a=in(w,cross(p-c,q-c))*.5,v=a*in(c,w);
    V u=c+p+q;
    Sum s{a,v,u*(v/3)};
    for (int i=0;i<3;++i)
        s.q[i]=(u*u[i]+c*c[i]+p*p[i]+q*q[i])*(v/12);
    return s;
}

// For cone and sphere (X-C).n is constant, zero and r respectively. For a homogeneous f of degree k: curl(f
// C×X) = (k+2)f C - X (C.grad f). This gives the flux of f X recursively from the boundary and the area. On the
// unit sphere the first two spherical harmonics give integral n = N and integral nn' = (A I + n N' + N n') / 3
// under the boundary integral sign, with N = (X-C)×dX/2.
inline Sum round_field(const V& c,const V& x,const V& dx,S a,S r=0) {
    V u=x-c,N=cross(u,dx)*.5;
    S b=in(c,cross(x,dx));
    Sum s{a,b*.5+r*a};
    s.m=(x*b+c*s.v)*(S(1)/3)+(c*a+N*r)*r;
    for (int i=0;i<3;++i) {
        s.q[i]=(x*(x[i]*b)+s.m*c[i]+c*s.m[i])*.25
               +(c*(a*c[i])+(c*N[i]+N*c[i])*r
                 +(axis(i)*(a*r)+u*N[i]+N*u[i])*(r/3))*r;
    }
    return s;
}

// Plane, cylinder, cone and sphere share the same directed edge parameter. On the cylinder -z r dθ is an
// antiderivative. On the cone the apparent pole of dθ vanishes through r² before integrating.
struct Field {
    Shape kind;
    V p,w; // point on plane, axis point, apex or sphere center and unit axis
    S r,k; // radius or signed radial slope
    V pole{};
    Sum operator()(const V& x,const V& dx) const {
        V u=x-p;
        if (kind==Shape::sphere) {
            S a=-r*in(pole,cross(u,dx))/(r-in(pole,u));
            return round_field(p,x,dx,a,r);
        }
        auto det=in(w,cross(u,dx));
        if (kind==Shape::cone)
            return round_field(p,x,dx,-det*root(1+k*k)/(2*k));
        if (kind==Shape::box) {
            S a=det*.5,v=a*in(p,w);
            Sum s{a,v,(p+u*(S(2)/3))*v};
            for (int i=0;i<3;++i)
                s.q[i]=(p*p[i]+(p*u[i]+u*p[i])*(S(2)/3)+u*(u[i]*.5))*v;
            return s;
        }
        S z=in(w,u),a=-z*det/r;
        V e=u-w*z,h=w*z,mid=x-h*.5;
        S v=a*(r+in(p,e)/r);
        Sum s=sample_flux(a,v,mid);
        for (int i=0;i<3;++i) s.q[i]=s.q[i]+h*(h[i]*v/12);
        return s;
    }
};

// Circular arc in a right-handed pair of axes. Take tan(angle/2) as parameter. The calling code splits before
// the antipode.
template<class F> Sum arc(V a,V b,const F& f,bool fine,int depth=0) {
    auto c=in(a,b);
    auto v=b-a*c;
    if (c.h<-.25) {
        if (depth>4) throw Unsupported("undetermined arc sense");
        auto m=one(a+b);
        return arc(a,m,f,fine,depth+1)+arc(m,b,f,fine,depth+1);
    }
    // v/(1+c) has length tan(angle/2). This also works for very small angles, without the subtraction 1-c.
    v=v*(1/(1+c));
    auto r=in(v,v);
    return integral([&](S u) {
        auto y=r*u*u,inv=1/(1+y);
        auto p=(a*(1-y)+v*(2*u))*inv;
        auto dp=(v*(1-y)-a*(2*r*u))*(2*inv*inv);
        return f(p,dp);
    },fine);
}

inline Sum whole_sphere(V c,S r,int sense) {
    return round_field(c,c,{},4*pi()*r*r*sense,r);
}
}
