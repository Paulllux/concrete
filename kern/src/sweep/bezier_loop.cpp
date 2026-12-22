// A symmetric cubic Bézier with one loop. For an upright rotary cutter exactly the parallel set of the path is needed
// at every height. Limit every normal first to the first place where another path position comes equally close. That
// also trims the folds of the inner parallel curve on the fillet.
#include "sweep/sweep_body.h"
#include <algorithm>
#include <cmath>
#include "core/libm.h"

namespace wkern::body_sweep {
namespace {
constexpr V3 Z{0,0,1};

template<class F> double root(double a,double b,F f) {
    double l=f(a),h=f(b);
    if (l==0) return a;
    if (h==0) return b;
    if (!(l*h<0)) refuse("contact on the loop path lies outside the search interval");
    for (int i=0;i<52;++i) {
        double m=(a+b)/2;
        if ((f(m)<0)==(l<0)) a=m; else b=m;
    }
    return (a+b)/2;
}

// Local coordinates with the symmetry axis along y. For -1 <= t <= 1:
//    C(t) = (B t³ - A t, H (1 - t²)).
struct LoopArc {
    V3 o,x,y;
    double A,B,H;
    V3 path(double t) const {return o+t*(B*t*t-A)*x+H*(1-t*t)*y;}
    V3 off(double t) const {return (3*B*t*t-A)*x-2*H*t*y;}
    V3 normal(double t) const {return unit(cross(Z,off(t)));}
    V3 op(double t,double r) const {return path(t)+r*normal(t);}
    V3 touch(double t,double r) const {
        double d=norm(off(t));
        return (1-r*2*H*(A+3*B*t*t)/(d*d*d))*off(t);
    }
    double crossing() const {return std::sqrt(A/B);}
    double as_contact(double t) const {return (A-B*t*t)*norm(off(t))/(2*H);}

    // The signed distance along N(t) to the center of a circle through C(t) and C(v), tangent at t. Divide numerator
    // and denominator by (v-t)², so that the formula also gives the radius of curvature as v goes to t.
    double contact(double t,double v) const {
        double q=B*(t*t+t*v+v*v)-A,d=A+B*t*t+2*B*t*v;
        return norm(off(t))*(q*q+H*H*(t+v)*(t+v))/(2*H*d);
    }
    // Extremes in v are the places of double contact. The numerator of the derivative is a positive multiple of (v+t)
    // times this cubic.
    double is_double(double t,double v) const {
        return 3*B*B*B*t*v*(t*t+t*v+v*v)+2*A*B*B*(t*t+v*v)
            +B*(H*H-A*B)*t*v+A*(H*H-2*A*B);
    }
    // For AB < H² < 2AB there is exactly one non-negative solution up to the triple junction is_double(t,0)=0.
    double bound() const {return std::sqrt((2*A*B-H*H)/(2*B*B));}
    double other(double t) const {
        return root(0,1,[&](double v){return is_double(t,v);});
    }
    // Check the other stationary points and the end positions too. At radius r on the chosen normal no path point may
    // be closer.
    void validation(double t,double r) const {
        auto check=[&](double v){
            if (norm(op(t,r)-path(v))<std::abs(r)-1e-9) refuse("extra contact on the loop path");
        };
        check(-t);
        std::vector<double> k{-1,1};
        double a=9*B*B*B*t,b=6*B*B*B*t*t+4*A*B*B,c=B*t*(3*B*B*t*t+H*H-A*B);
        double d=b*b-4*a*c;
        if (d>=0 && a!=0) for (double z:{-1.,1.}) {
            double q=(-b+z*std::sqrt(d))/(2*a);
            if (std::abs(q)<1) k.push_back(q);
        }
        std::stable_sort(k.begin(),k.end());
        auto f=[&](double v){return is_double(t,v);};
        for (size_t j=0;j<k.size();++j) {
            check(k[j]);
            if (j>0 && f(k[j-1])*f(k[j])<0) check(root(k[j-1],k[j],f));
        }
    }

    // The outer branches switch on the axis and where the left and right parallel of the two crossing branches
    // intersect.
    V3 swap_ends(double r) const {
        double a=crossing(),u=a,v=-a;
        for (int i=0;i<24;++i) {
            V3 error=op(v,-r)-op(u,r),p=touch(u,r),q=touch(v,-r);
            double det=cross(p,q)[2];
            if (std::abs(det)<1e-10) refuse("tangent branches of the outer contour");
            u+=cross(error,q)[2]/det;
            v+=cross(error,p)[2]/det;
            if (norm(error)<1e-12) break;
        }
        double t=root(a,1,[&](double m){return as_contact(m)+r;});
        if (!(u>a && u<t && t<1 && v<0 && v>-a && norm(op(v,-r)-op(u,r))<1e-10))
            refuse("uncertain crossing of outer contours");
        return {t,u,v};
    }
};

LoopArc read_loop(const Json& j) {
    if (j.size()!=4) refuse("loop path requires four control points");
    V3 p=j[0].v3(),q=j[1].v3(),r=j[2].v3(),s=j[3].v3();
    V3 o=.5*(p+s),x=unit(s-p),y=cross(Z,x);
    double b=dot(s-p+3*(q-r),x)/8,a=b-.5*norm(s-p),h=.75*dot(q-o,y);
    if (!(norm(.5*(q+r)-o-(4*h/3)*y)<1e-10 && std::abs(dot(q-r,y))<1e-10 &&
        std::abs(q[2]-r[2])<1e-10 && std::abs(x[2])<1e-12 && a>0 && b>a && h>0 &&
        h*h>a*b && h*h<2*a*b))
        refuse("loop path requires a mirror-symmetric cubic with two separate curvature maxima");
    return {o,x,y,a,b,h};
}

struct MillLoop {
    LoopArc l;
    double R,r,z;
    // The effective radius on the fillet is R-r+r sin(alpha).
    double angle(double radius) const {
        return dmath::asin(std::clamp((radius-(R-r))/r,0.,1.));
    }
    V3 point(double t,double a) const {
        return l.op(t,R-r+r*dmath::sin(a))+(z-r*dmath::cos(a))*Z;
    }
    Loop island(Shell& s) const {
        const double g=l.bound();
        const double times=root(0,g,[&](double t){return l.is_double(t,t);});
        if (!(l.contact(times,times)>R-r && l.as_contact(g)>R-r && l.as_contact(g)<R))
            refuse("inner fold outside the range of the fillet");
        double end=root(g,l.crossing(),[&](double t){return l.as_contact(t)-(R-r);});
        for (int i=0;i<=256;++i) {
            double t=g+(end-g)*i/256.;
            if (l.as_contact(t)>=R) refuse("island continues into the cylinder lateral");
            l.validation(t,l.as_contact(t));
            t=times*i/256.;
            l.validation(t,l.contact(t,l.other(t)));
        }
        auto mill=*this;
        Loop hole;
        for (double sense:{1.,-1.}) {
            Loop half;
            for (int k=0;k<3;++k) {
                // Two branches join the same arc, from the triple point to the turning point. The third branch ends on
                // the axis and joins the mirrored half there.
                auto f=[=](double u,double v) {
                    double t,a;
                    if (k==2) {
                        t=g+(end-g)*u;
                        a=mill.angle(mill.l.as_contact(t));
                    } else {
                        double x=times*(k==0?u:1-u),y=mill.l.other(x);
                        a=mill.angle(mill.l.contact(x,y));
                        t=k==0?x:y;
                    }
                    return mill.point(sense*t,a*v);
                };
                s.piece(f,{},sense<0);
                half.push_back([=](double u){return f(u,0);});
            }
            if (sense>0) half=around(half);
            hole.insert(hole.end(),half.begin(),half.end());
        }
        return hole;
    }
};

} // namespace

void loop_path(Shell& s,const Json& o) {
    auto w=o.field("werkstuk");
    auto& j=*o.field("gereedschap");
    auto& m=*o.field("beweging");
    if (!w || !is_kind(*w,"doos") || w->size()!=3 || !is_kind(j,"cilinder_met_voetronding")
        || !is_kind(m,"bezier_raaklijn")) refuse("self-crossing requires a rounded cylinder and a box");
    auto b=read_box(*w);
    auto l=read_loop(m[1]);
    V3 p=j[1].v3(),q=j[2].v3();
    double R=j[3].num(),r=j[4].num(),z=p[2]+r;
    if (!(R>r && r>0 && z<0 && q[2]>0 && p[0]==0 && p[1]==0 && q[0]==0 && q[1]==0 &&
          l.o[2]==b.hi[2] && p[2]+b.hi[2]>b.lo[2]))
        refuse("loop path requires an upright rounded cutter above the floor");
    for (int i=0;i<=256;++i) {
        double t=2*i/256.-1;
        V3 a=l.path(t);
        for (int k:{0,1}) if (a[k]-R<=b.lo[k] || a[k]+R>=b.hi[k])
            refuse("loop path touches the side boundary");
    }
    for (int i=0;i<=32;++i) {
        double d=R-r+r*i/32.;
        V3 c=l.swap_ends(d);
        for (int k=0;k<=64;++k) {
            double u=k/64.;
            l.validation(c[0]+u*(1-c[0]),-d);
            l.validation(c[1]+u*(1-c[1]),d);
            l.validation(c[2]*(1-u),-d);
        }
    }
    auto island=MillLoop{l,R,r,z}.island(s);
    auto cache=std::make_shared<std::map<double,V3>>();
    Loop top,floor;
    for (double sense:{1.,-1.}) {
        Loop cap,face;
        for (int k=0;k<4;++k) {
            auto edge=[=](double u,double d) {
                auto i=cache->try_emplace(d,V3{});
                if (i.second) i.first->second=l.swap_ends(d);
                auto c=i.first->second;
                if (k==0) return l.op(sense*(c[0]+u*(1-c[0])),-d);
                if (k==1) return l.path(sense)+d*(sense*dmath::sin(PI*u)*unit(l.off(sense))-dmath::cos(PI*u)*l.normal(sense));
                if (k==2) return l.op(sense*(1-u*(1-c[1])),d);
                return l.op(sense*c[2]*(1-u),-d);
            };
            auto round=[=](double u,double v) {
                double a=PI*v/2;
                return edge(u,R-r+r*dmath::sin(a))+(z-r*dmath::cos(a))*Z;
            };
            auto straight=[=](double u,double v){return edge(u,R)+(1-v)*z*Z;};
            s.piece(round,k==1?torus(l.path(sense)+z*Z,Z,R-r,r):Surface{},sense>0);
            s.piece(straight,k==1?cylinder(l.path(sense),Z,R):Surface{},sense>0);
            cap.push_back([=](double u){return straight(u,1);});
            face.push_back([=](double u){return round(u,0);});
        }
        if (sense<0) {cap=around(cap);face=around(face);}
        top.insert(top.end(),cap.begin(),cap.end());
        floor.insert(floor.end(),face.begin(),face.end());
    }
    s.face(floor,{island});
    auto h=b.angles();
    for (int k=0;k<3;++k) for (int i=0;i<2;++i) {
        int a=i<<k,u=1<<((k+1)%3),v=1<<((k+2)%3);
        if (!i) std::swap(u,v);
        auto loop=poly({h[a],h[a|u],h[a|u|v],h[a|v]});
        if (k==2 && i) s.face(loop,{around(top)}); else s.face(loop);
    }
}
} // namespace wkern::body_sweep
