#include "nurbs/nurbs_mass.h"
#include "core/libm.h"
#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <vector>

// Volume, area and first moments over a face of a cylinder, cone, sphere or torus from its boundary alone. In the angle a about the axis
// and the height h the face is a region of the plane; along a meridian the integrand has an antiderivative in closed form, G(a, h), and
// Green's theorem leaves the contour integral of -G da: one integral along the edges instead of two over the face (Gonzalez-Ochoa,
// McCammon and Peters 1998, computing moments of objects by their boundary; Sommariva and Vianello 2009, Green cubature).
namespace wkern::nurbs {
namespace {
// A point of a meridian: distance to the axis, height along it, for a torus the angle about the centre of the tube.
struct Meridian { double rho,h,v=0; };
// Integrals over the height, from a fixed start to a point of the meridian: s[i][j] of rho^i h^j; area without the angle.
struct Sums { std::array<std::array<double,3>,4> s{}; double area=0; };

class Revolved {
public:
    // No value where the label does not describe the patch, or the patch goes all the way round.
    static std::optional<Revolved> of(const Field& v) {
        if (!v.analytic || !v.patch.gu || v.analytic->kind<cylinder || v.analytic->kind>torus) return std::nullopt;
        Revolved r(*v.analytic);
        r.size_=extent(v.patch);
        return r.fits(v.patch) && !r.goes_round(v.patch)?std::optional<Revolved>(r):std::nullopt;
    }
    // The integrals start at the pole of the surface that the boundary runs through: there it jumps from one meridian to another, and
    // that piece is then zero.
    void start(const std::vector<P>& corners) {
        for (P c:corners) if (distance(c)<=1e-6*size_) { from(c); return; }
    }
    // Is what lies between the end of one piece of the boundary and the beginning of the next nothing? In a pole the angle there is unknown.
    bool meets(P a,P b) const {
        const double tiny=1e-12*size_;
        double turn=pi_d;
        if (distance(a)>tiny && distance(b)>tiny) {
            const P e=direction(a),f=direction(b);
            turn=dmath::atan2(norm(cross(e,f)),dot(e,f));
        }
        return turn*std::abs(sums(at(a)).area-zero_.area)<=Solid::resolution*size_;
    }
    // The integrand along a boundary with the outside of the face on its right: -G da/dt at point p with derivative d.
    M along(P p,P d) const {
        const P q=p-a_.o;
        const double x=dot(q,a_.x),y=dot(q,y_),rho2=x*x+y*y;
        if (!(rho2>0)) return {};
        const double turn=(y*dot(d,a_.x)-x*dot(d,y_))/rho2; // -da/dt
        return turn==0?M{}:stacked(direction(p),at(p))*turn;
    }
    // How large the rounding of that integrand can be: x and y carry that of the coordinates. Along a meridian da/dt is zero and only this
    // is left, times G. A bound for the quadrature to stop at, not a tolerance on the result.
    double rounding(P p,P d) const {
        const double rho=distance(p);
        if (!(rho>1e-12*size_)) return 0;
        const M g=stacked(direction(p),at(p));
        return 16*std::numeric_limits<double>::epsilon()*size_*norm(d)/rho*(std::abs(g.v)+std::abs(g.a)+(moment_scale>0?M::sum(g.m):0));
    }
private:
    enum { cylinder=1,cone,sphere,torus };
    Analytic a_;
    P y_;
    double middle_=0; // torus: the angle about the tube in the middle of the patch
    double size_=1;
    Sums zero_; // at the start of the integrals
    Meridian base_{};

    explicit Revolved(const Analytic& a):a_(a),y_(cross(a.z,a.x)) {}
    P across(P p) const { const P q=p-a_.o; return a_.x*dot(q,a_.x)+y_*dot(q,y_); } // from the axis
    double distance(P p) const { return norm(across(p)); }
    P direction(P p) const { const P q=across(p); return q/norm(q); }
    void from(P p) { base_=at(p); zero_=sums(base_); }
    // The meridian point of the surface closest to p (an edge follows the surface only within its deviation).
    Meridian at(P p) const {
        const P q=p-a_.o;
        const double h=dot(q,a_.z),x=dot(q,a_.x),y=dot(q,y_),rho=std::sqrt(x*x+y*y);
        switch (a_.kind) {
        case cylinder: return {a_.r,h};
        case cone: {
            const double foot=h+(rho-a_.r-a_.k*h)*a_.k/(1+a_.k*a_.k);
            return {a_.r+a_.k*foot,foot};
        }
        case sphere: {
            const double f=a_.r/std::sqrt(rho*rho+h*h);
            return {rho*f,h*f};
        }
        default: {
            double v=dmath::atan2(h,rho-a_.k);
            if (v-middle_>pi_d) v-=2*pi_d;
            if (v-middle_<-pi_d) v+=2*pi_d;
            return {a_.k+a_.r*dmath::cos(v),a_.r*dmath::sin(v),v};
        }
        }
    }
    Sums sums(const Meridian& m) const {
        const double r=a_.r,h=m.h,h2=h*h,h3=h2*h,h4=h2*h2;
        Sums t;
        auto& s=t.s;
        if (a_.kind==cylinder || a_.kind==cone) {
            const double k=a_.kind==cone?a_.k:0;
            s[1][0]=r*h+k*h2/2;
            s[2][0]=r*r*h+r*k*h2+k*k*h3/3;
            s[3][0]=r*r*r*h+1.5*r*r*k*h2+r*k*k*h3+k*k*k*h4/4;
            s[1][1]=r*h2/2+k*h3/3;
            s[2][1]=r*r*h2/2+2*r*k*h3/3+k*k*h4/4;
            s[1][2]=r*h3/3+k*h4/4;
            t.area=std::sqrt(1+k*k)*s[1][0];
        } else if (a_.kind==sphere) {
            const double q=m.rho,q3=q*q*q;
            s[1][0]=(h*q+r*r*dmath::atan2(h,q))/2;
            s[2][0]=r*r*h-h3/3;
            s[3][0]=h*q3/4+.75*r*r*s[1][0];
            s[1][1]=-q3/3;
            s[2][1]=r*r*h2/2-h4/4;
            s[1][2]=-h*q3/4+r*r/4*s[1][0];
            t.area=r*h;
        } else {
            const double R=a_.k,c=dmath::cos(m.v),n=dmath::sin(m.v),c2=(m.v+n*c)/2,c3=n-n*n*n/3,c4=c*c*c*n/4+.75*c2;
            s[1][0]=r*(R*n+r*c2);
            s[2][0]=r*(R*R*n+2*R*r*c2+r*r*c3);
            s[3][0]=r*(R*R*R*n+3*R*R*r*c2+3*R*r*r*c3+r*r*r*c4);
            s[1][1]=r*r*(R*n*n/2-r*c*c*c/3);
            s[2][1]=r*r*(R*R*n*n/2-2*R*r*c*c*c/3-r*r*c*c*c*c/4);
            s[1][2]=r*r*r*(R*n*n*n/3+r*(m.v-n*c*(c*c-n*n))/8);
            t.area=r*(R*m.v+r*n);
        }
        return t;
    }
    // G: the integrals of area, X.N / 3 and X_k^2 N_k / 2 along the meridian in direction e, from its start. X = o + rho e + h z and
    // N = rho (e dh - z drho); the integrals over rho follow from those over h by parts.
    M stacked(P e,const Meridian& m) const {
        const Sums t=sums(m);
        auto s=t.s;
        for (std::size_t i=0;i<s.size();++i) for (std::size_t j=0;j<s[i].size();++j) s[i][j]-=zero_.s[i][j];
        const double p2=m.rho*m.rho,b2=base_.rho*base_.rho,p3=p2*m.rho,b3=b2*base_.rho;
        const double t10=(p2-b2)/2,t20=(p3-b3)/3,t30=(p2*p2-b2*b2)/4;
        const double t11=(p2*m.h-b2*base_.h-s[2][0])/2,t21=(p3*m.h-b3*base_.h-s[3][0])/3,t12=(p2*m.h*m.h-b2*base_.h*base_.h)/2-s[2][1];
        const P o=a_.o,z=a_.z;
        auto moment=[&](double o,double e,double z) {
            const double height=o*o*s[1][0]+2*o*e*s[2][0]+2*o*z*s[1][1]+e*e*s[3][0]+2*e*z*s[2][1]+z*z*s[1][2];
            const double radius=o*o*t10+2*o*e*t20+2*o*z*t11+e*e*t30+2*e*z*t21+z*z*t12;
            return (e*height-z*radius)/2;
        };
        return {(dot(o,e)*s[1][0]+s[2][0]-dot(o,z)*t10-t11)/3,t.area-zero_.area,0,0,P{moment(o.x,e.x,z.x),moment(o.y,e.y,z.y),moment(o.z,e.z,z.z)}};
    }
    // Does the patch lie on the labelled surface, on the side of the axis where the formulas hold?
    bool fits(const Patch& l) {
        if (!(a_.r>0 || a_.kind==cone) || (a_.kind==torus && !(a_.k>a_.r)) || (a_.kind==cone && a_.k==0)) return false;
        const P c=l(.5,.5).p-a_.o;
        if (a_.kind==torus) middle_=dmath::atan2(dot(c,a_.z),norm(c-a_.z*dot(c,a_.z))-a_.k);
        for (double u:{0.,.31,1.}) for (double v:{0.,.43,1.}) {
            const P p=l(u,v).p,q=p-a_.o;
            const double h=dot(q,a_.z);
            const Meridian m=at(p);
            if (!(std::abs(norm(q-a_.z*h)-m.rho)+std::abs(h-m.h)<=1e-9*size_)) return false;
        }
        from(l(.5,.5).p);
        return true;
    }
    // Opposite sides of the patch that coincide: a boundary could go round without an end in the angle.
    bool goes_round(const Patch& l) const {
        auto same=[&](P a,P b) { return norm(a-b)<=1e-9*size_; };
        return same(l(0,.5).p,l(1,.5).p) || same(l(.5,0).p,l(.5,1).p);
    }
};
}

std::optional<M> revolved(const Solid& g,const Field& v) {
    auto face=Revolved::of(v);
    if (!face) return std::nullopt;
    // The boundary in pieces: a knot span of an edge or of a side of the patch, against the clock seen from outside.
    struct Piece { double a,b,sense; std::function<std::pair<P,P>(double)> at; };
    std::vector<std::vector<Piece>> loops;
    auto add=[](std::vector<Piece>& loop,const Row& k,bool forward,const std::function<std::pair<P,P>(double)>& at) {
        const std::size_t begin=loop.size();
        for (std::size_t i=1;i<k.size();++i) if (k[i]>k[i-1]) loop.push_back({k[i-1],k[i],forward?1.:-1.,at});
        if (!forward) std::reverse(loop.begin()+std::ptrdiff_t(begin),loop.end());
    };
    const Patch& l=v.patch;
    if (v.complete) {
        auto& loop=loops.emplace_back();
        auto side=[&](bool along_u,double fixed,bool forward) {
            add(loop,along_u?l.ku:l.kv,forward,[&l,along_u,fixed](double t) {
                const Jet j=along_u?l(t,fixed):l(fixed,t);
                return std::pair<P,P>(j.p,along_u?j.du:j.dv);
            });
        };
        side(true,0,true); side(false,1,true); side(true,1,false); side(false,0,false);
        if (v.around) { std::reverse(loop.begin(),loop.end()); for (auto& x:loop) x.sense=-x.sense; }
    } else for (auto& ids:v.loops) {
        auto& loop=loops.emplace_back();
        for (int id:ids) {
            const Curve& k=g.edges[std::size_t(std::abs(id)-1)].curve;
            add(loop,k.k,id>0,[&k](double t) { return k.touch(t); });
        }
    }
    auto begin=[](const Piece& x) { return x.at(x.sense>0?x.a:x.b).first; };
    auto end=[](const Piece& x) { return x.at(x.sense>0?x.b:x.a).first; };
    std::vector<P> corners;
    for (auto& loop:loops) for (auto& x:loop) corners.push_back(begin(x));
    face->start(corners);
    M s;
    for (auto& loop:loops) for (std::size_t i=0;i<loop.size();++i) {
        const Piece& x=loop[i];
        if (!face->meets(end(x),begin(loop[(i+1)%loop.size()]))) return std::nullopt;
        double noise=0;
        for (double f:{.25,.5,.75}) {
            const auto [p,d]=x.at(x.a+(x.b-x.a)*f);
            noise=std::max(noise,face->rounding(p,d));
        }
        s+=boundary_integral(x.a,x.b,[&](double t) {
            const auto [p,d]=x.at(t);
            return face->along(p,d);
        },0,noise)*x.sense;
    }
    return s.a<0?M{s.v,-s.a,s.dv,s.da,s.m,s.dm}:s; // the label does not say which side is outside
}
}
