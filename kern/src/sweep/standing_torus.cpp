// A standing torus with its axis perpendicular to the tangent plane through the track tangent and the vertical. Take
// the local frame (T,N,Z). The torus profile has rho=R+r cos(a), y=r sin(a), rho²=x²+(z-h)². When traveling along a
// planar track with curvature k the normal component of the velocity is proportional to
//     x (rho-R+k R y).
// The section x=0 and the contact at a fixed angle are both needed. With decreasing curvature they bound each other
// through double contact in two positions. The other bounds come from the start and end position and the block.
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
    if (!(l*h<0)) refuse("double contact of the torus lies outside the search interval");
    for (int i=0;i<50;++i) {
        double m=(a+b)/2;
        if ((f(m)<0)==(l<0)) a=m; else b=m;
    }
    return (a+b)/2;
}

struct Position { double m,mp,q,k,y,rho,xc; };
struct Slice {
    double t,x,a;         // first position
    double u,X,A;         // second position
    double f;             // deviation of the second torus
};
struct Wheel {
    V3 o,e,n;
    double L,M,R,r,h;
    V3 path(double t) const {return o+L*t*e+L*M*t*t*(.5-t/3)*n;}
    Position orientation(double t) const {
        double m=M*t*(1-t),mp=M*(1-2*t),q=std::sqrt(1+m*m);
        double k=mp/(L*q*q*q),dk=(-2*M*q*q-3*m*mp*mp)/(L*L*q*q*q*q*q*q);
        double y=-r/std::sqrt(1+k*k*R*R),rho=R*(1-k*y);
        // Where the derivative with respect to the track position itself has a zero again.
        return {m,mp,q,k,y,rho,dk*R*R*y/(1+k*k*R*R)};
    }
    double wide(double rho) const {return std::sqrt(rho*rho-h*h);}
    double angle(double t) const {auto s=orientation(t);return dmath::atan2(s.y,s.rho-R);}
    double edge(double a) const {return wide(R+r*dmath::cos(a));}
    V3 point(double t,double x,double a) const {
        auto s=orientation(t);
        double y=r*dmath::sin(a),rho=R+r*dmath::cos(a);
        return path(t)+((x-s.m*y)/s.q)*e+((s.m*x+y)/s.q)*n+(h-std::sqrt(rho*rho-x*x))*Z;
    }
    // Given a characteristic point in position t, determine its place in position t+d. Write the implicit torus
    // equation there divided by d². Divide small differences algebraically beforehand, also when d goes to zero.
    // S=sin(turn angle)/d, C=(cos(turn angle)-1)/d², D=(X-x)/d.
    Slice compare(double t,double d,double x,bool middle=false,double a=0) const {
        auto [m,mp,q,k,y,rho,xc]=orientation(t);
        double c=mp-M*d,b=mp/2-M*d/3,Q=std::sqrt(1+(m+d*c)*(m+d*c));
        double l=L*(q+d*b*m/q),B=L*b/q,S=c/(q*Q),cs=(1+m*(m+d*c))/(q*Q),C=-S*S/(1+cs);
        double W=-M/(q*Q)-mp*(2*m*c+d*c*c)/(q*q*Q*(q+Q))-k*L*m*b/q;
        bool freeform=a!=0;
        if (freeform) {y=r*dmath::sin(a);rho=R+r*dmath::cos(a);}
        else a=dmath::atan2(y,rho-R);
        if (middle) x=d*(l-(y-d*d*B)*S/cs);
        double D=-l*cs+y*S-d*d*B*S+d*C*x,G=R/rho*(y*W-d*(l*C+B*S)+C*x);
        double X=x+d*D,Y=(y-d*d*B)*cs-(x-d*l)*d*S;
        double p2=rho*rho+d*D*(2*x+d*D);
        if (p2<=0) return {t,x,a,t+d,X,0,1e100};
        double p=std::sqrt(p2),E=D*(2*x+d*D)/(rho+p);
        double F;
        if (freeform) F=l*l-2*y*B+d*d*B*B-R/rho*D*D;
        else {
            // rho=R(1-ky), so the remaining difference also has a factor d.
            double v=b*m/q;
            F=d*(y*(k*L*L*(2*b*m+d*v*v)+2*L*M/(3*q))+d*B*B-G*(D-l*(1-k*y)));
        }
        F+=R/rho*E*E-2*x*G;
        return {t,x,a,t+d,X,dmath::atan2(Y,p-R),F};
    }
    Slice middle(double t) const {
        auto s=orientation(t);
        double step=s.xc/(L*s.q);
        double d=root(step/4,4*step,[&](double v){return compare(t,v,0,true).f;});
        return compare(t,d,0,true);
    }
    Slice cap(double t,bool end) const {
        double d=(end?1.:0.)-t;
        if (t==0 && !end) return compare(0,0,0);
        // The root farthest from the axis. Start at equal and opposite longitudinal coordinates, with the correction
        // for the fold at the end.
        double b=compare(t,d,0).X;
        double x=-b/(1+compare(t,d,1).X-b)+(end?orientation(t).xc/2:0);
        auto f=[&](double l){return compare(t,d,l).f;};
        if (!(f(x)<0)) refuse("no single visible contact with a torus cap");
        double z=2.2*x;
        while (std::abs(z-x)>std::abs(x)*.1 && f((x+z)/2)>0) z=(x+z)/2;
        auto sn=compare(t,d,root(x,z,f));
        if (std::abs(sn.f)>1e-8*L*L) refuse("uncertain intersection line on a torus cap");
        return sn;
    }
    Slice begin(double t) const {
        double a=angle(t);
        double v=root(a-.25,a+.25,[&](double b){return compare(t,-t,0,false,b).f;});
        return compare(t,-t,0,false,v);
    }
};

using Bound=std::function<Slice(double)>;
Bound remember(Bound g) {
    auto cache=std::make_shared<std::map<double,Slice>>();
    return [=](double t) {
        auto [it,created]=cache->try_emplace(t,Slice{});
        if (created) it->second=g(t);
        return it->second;
    };
}

Wheel read_wheel(const Json& j,const Json& m,const Box& b) {
    if (!is_kind(m,"bezier_raaklijn") || m[1].size()!=4) refuse("torus requires a cubic tangent path");
    auto tor=read_torus(j);
    V3 p=m[1][0].v3(),q=m[1][1].v3(),s=m[1][2].v3(),t=m[1][3].v3();
    V3 e=unit(q-p),n=cross(Z,e);
    double L=3*norm(q-p),M=6*dot(t-p,n)/L,h=tor.c[2]+p[2]-b.hi[2];
    if (!(L>0 && M>0 && std::abs(e[2])<1e-12 && norm(t-s-(q-p))<1e-10 &&
        norm(t-p-L*e-(L*M/6)*n)<1e-10))
        refuse("torus requires a planar symmetric S-bend with uniform longitudinal spacing");
    if (!(tor.c[0]==0 && tor.c[1]==0 && std::abs(tor.axis[1])==1 &&
          tor.R>tor.r && tor.r>0 && h>=tor.r && h<tor.R-tor.r && b.size(2)>tor.R+tor.r-h))
        refuse("torus axis must lie transverse to the path and above the block, the torus must stay clear of the bottom");
    if (!(L>8*tor.R && M/L*(tor.R+tor.r)<.5))
        refuse("the torus is too large for the length or curvature of the path");
    for (V3 a:{p,q,s,t}) for (int i=0;i<2;++i)
        if (a[i]-tor.R-tor.r<=b.lo[i] || a[i]+tor.R+tor.r>=b.hi[i]) refuse("torus can touch a side face");
    return {p+(b.hi[2]-p[2])*Z,e,n,L,M,tor.R,tor.r,h};
}
} // namespace

void wheel_path(Shell& s,const Json& o) {
    auto work=o.field("werkstuk");
    if (!work || !is_kind(*work,"doos") || work->size()!=3) refuse("torus on a path requires a horizontal block");
    auto b=read_box(*work);
    auto w=read_wheel(*o.field("gereedschap"),*o.field("beweging"),b);
    auto central=remember([=](double t){return w.middle(t);});
    auto begin=remember([=](double t){return w.begin(t);});
    auto min=remember([=](double t){return w.cap(t,false);});
    auto plus=remember([=](double t){return w.cap(t,true);});
    double a0=w.angle(0),a1=w.angle(1);
    auto c=central(0);
    double t0=c.u,j=c.x/w.edge(a0);
    double tf=root(0,1,[&](double t){return central(t).u-1;});
    double tm=root(0,tf,[&](double t){return central(t).u+t0-1;});
    double tn=root(0,2*w.orientation(0).rho/w.L,[&](double t){return min(t).x+w.edge(w.angle(t));});
    auto frac=[=](Slice g){return g.X/w.edge(g.A);};
    double tj=root(0,tn,[&](double t){return frac(min(t))-j;});
    double k=frac(plus(1));
    if (!(t0>0 && t0<.5 && tn<tf && k>0 && k<1 && j>0 && j<1))
        refuse("overlapping intersection lines of the torus caps");
    Loop top;
    V3 core=w.path(.5);
    // The negative y half. The other half follows from the point symmetry of the path, half a turn in the horizontal
    // plane.
    for (bool mirror:{false,true}) {
        auto rotate=[=](V3 p){return mirror?2*core-p+2*(p[2]-core[2])*Z:p;};
        auto piece=[&](Field f,Surface d=Surface{},bool times=false){
            if (d.type=="torus") d.c=rotate(d.c);
            Field g=[=](double u,double v){return rotate(f(u,v));};
            s.piece(g,d,times);
            return g;
        };
        auto start=torus(w.path(0)+w.h*Z,w.n,w.R,w.r);
        auto end=torus(w.path(1)+w.h*Z,w.n,w.R,w.r);
        // From the lowest point of the torus to the rearmost contact line.
        auto spine=piece([=](double u,double v){
            double a=a0*(1-v);
            return w.point(0,(u-1)*w.edge(a),a);
        },start);
        top.push_back([=](double u){return spine(0,1-u);});

        // The rearmost characteristic ends at double contact with the start cap. A narrow strip of that cap stays
        // visible.
        for (bool second:{false,true}) {
            auto gu=[=](double u){return min(second?tj+(tn-tj)*u:tj*u);};
            auto behind=piece([=](double u,double v){
                auto g=gu(u);
                return w.point(g.t,(v-1)*w.edge(g.a)+v*g.x,g.a);
            });
            top.push_back([=](double u){return behind(u,0);});
            auto strip=piece([=](double u,double v) {
                auto g=gu(u);
                auto l=second?Slice{}:begin(t0*u);
                double a=(1-v)*g.A+v*(second?a0:l.A);
                double x=(1-v)*frac(g)+v*(second?j+u*(1-j):frac(l));
                return w.point(0,x*w.edge(a),a);
            },start);
            if (second) top.push_back([=](double u){return strip(1,u);});
        }

        // The front characteristic first borders on the middle part x=0 of another position and then on the end cap.
        // Divide the center line also opposite the end of the mirrored start cap.
        piece([=](double u,double v){return w.point(t0*u,0,(1-v)*begin(t0*u).a);});
        for (int i=0;i<3;++i) {
            double l=i==0?0:i==1?tm:tf,h=i==0?tm:i==1?tf:1;
            auto gu=[=](double u){return (i==2?plus:central)(l+(h-l)*u);};
            auto before=piece([=](double u,double v){
                auto g=gu(u);
                return w.point(g.t,(1-v)*g.x+v*w.edge(g.a),g.a);
            },{},true);
            top.push_back([=](double u){return before(u,1);});
            if (i<2) piece([=](double u,double v){
                auto g=gu(u); return w.point(g.u,0,(1-v)*g.A);
            });
        }
        // Double contact runs out on the end cap. Both cap parts join the start cap of the rotated half at the bottom.
        piece([=](double u,double v) {
            auto g=plus(tf+(1-tf)*u);
            double a=(1-v)*g.A;
            return w.point(1,(1-v)*frac(g)*w.edge(a),a);
        },end);
        auto nose=piece([=](double u,double v) {
            double a=(1-v)*a1;
            return w.point(1,(u+(1-u)*(1-v)*k)*w.edge(a),a);
        },end);
        top.push_back([=](double u){return nose(1,u);});
    }
    auto h=b.angles();
    for (int axis=0;axis<3;++axis) for (int i=0;i<2;++i) {
        int a=i<<axis,u=1<<((axis+1)%3),v=1<<((axis+2)%3);
        if (!i) std::swap(u,v);
        auto loop=poly({h[a],h[a|u],h[a|u|v],h[a|v]});
        if (axis==2 && i) s.face(loop,{around(top)}); else s.face(loop);
    }
}
} // namespace wkern::body_sweep
