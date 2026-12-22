// Union of a screw sweep (disk in a meridian plane) with a cylinder. Find free cut loops on the parameter domain of
// the sweep. Give both surfaces the same cut edges. The outlines of the strips outside them join the uncut parts of
// both lateral faces.
#include "sweep/sweep_body.h"
#include <algorithm>
#include <cmath>
#include "core/libm.h"

namespace wkern::body_sweep {
namespace {

struct ScrewSurface {
    V3 o,x,y,z;
    double R,r,h,t0,t1;

    V3 radius(double t) const {return dmath::cos(t)*x+dmath::sin(t)*y;}
    V3 point(double t,double u) const {
        return o+(R+r*dmath::cos(u))*radius(t)+(h*t+r*dmath::sin(u))*z;
    }
    V3 dt(double t,double u) const {return (R+r*dmath::cos(u))*cross(z,radius(t))+h*z;}
    V3 du(double t,double u) const {return -r*dmath::sin(u)*radius(t)+r*dmath::cos(u)*z;}
};

struct Bar {
    V3 a,d,e,f;
    double L,b;
    V3 point(double th,double l) const {return a+l*d+b*(dmath::cos(th)*e+dmath::sin(th)*f);}
    V3 radial(V3 p) const {return p-a-dot(p-a,d)*d;}
    double angle(V3 p) const {return dmath::atan2(dot(p-a,f),dot(p-a,e));}
    double level(V3 p) const {return dot(p-a,d);}
};

struct Slice {
    ScrewSurface v;
    Bar c;
    double t,u,w; // search window [t-w,t+w] x [u-pi,u+pi]
    double angle=0,lo=0,hi=0;

    // Bound the image of a parameter rectangle by a ball of radius E. At the possible zeros the radial derivative of
    // the squared distance to the axis must be strictly positive. Every ray from the center of the window then has
    // exactly one intersection point.
    void check(double x,double y,double dx,double dy,int depth=0) const {
        V3 p=v.point(x,y),q=c.radial(p);
        double dt=dmath::hypot(v.R+v.r,v.h)*dx,du=v.r*dy,E=dt+du+1e-10;
        if (norm(q)>c.b+E) return;
        double l=c.level(p);
        if (w>0 && std::abs(x-t)+dx<w-1e-12 && std::abs(y-u)+dy<PI-1e-12 && l>E && l+E<c.L) {
            if (norm(q)+E<c.b) return;
            V3 m=(x-t)*v.dt(x,y)+(y-u)*v.du(x,y);
            double error=E+std::abs(x-t)*(dt+du)+std::abs(y-u)*v.r*(dx+dy);
            if (dot(q,m)>E*norm(m)+c.b*error+1e-9) return;
        }
        if (depth>=30) refuse("cut loop not clear of the ends or not star-shaped in the screw parameters");
        for (double z:{-1.,1.}) {
            if (dt>du) check(x+z*dx/2,y,dx/2,dy,depth+1);
            else check(x,y+z*dy/2,dx,dy/2,depth+1);
        }
    }

    // From the middle to a point (a,b) on the normalized rectangle.
    double cut(double a,double b) const {
        double left=0,right=1;
        for (int i=0;i<48;++i) {
            double k=(left+right)/2;
            V3 q=c.radial(v.point(t+k*a*w,u+k*b*PI));
            if (dot(q,q)<c.b*c.b) left=k; else right=k;
        }
        return (left+right)/2;
    }
    V2 on_bar(double a,double b) const {
        double k=cut(a,b);
        V3 p=v.point(t+k*a*w,u+k*b*PI);
        if (std::abs(norm(c.radial(p))-c.b)>1e-10) refuse("uncertain cut loop on the bar");
        return {angle+std::remainder(c.angle(p)-angle,2*PI),c.level(p)};
    }
};

// Only predictors of the windows come from a grid. The space between them is then verified too, over the whole
// parameter domain.
std::vector<Slice> windows(ScrewSurface v,Bar c) {
    double elapsed=v.t1-v.t0;
    double resolution=4*elapsed*dmath::hypot(v.R+v.r,v.h)/std::min(v.r,c.b);
    if (!(resolution<20000)) refuse("screw track too long for the intersection with a cylinder");
    int n=std::max(32,int(std::ceil(resolution)));
    double dt=elapsed/n;
    auto distance=[&](double t,double u){return norm(c.radial(v.point(t,u)));};
    std::vector<Slice> out;
    int start=-1;
    double tx=0,ux=0,best=c.b;
    for (int i=0;i<=n;++i) {
        double t=v.t0+dt*i;
        bool inner=false;
        for (int j=0;j<64;++j) {
            double u=2*PI*j/64;
            double m=distance(t,u);
            if (m<c.b) inner=true;
            if (m<best) {best=m;tx=t;ux=u;}
        }
        if (inner && start<0) start=i;
        if (inner || start<0) continue;
        // Search locally for the point that lies deepest in the cylinder.
        for (double z=1;z>1e-8;z*=.5) for (double a:{-z,0.,z}) for (double b:{-z,0.,z}) {
            double t1=tx+a*dt,u1=ux+b*PI/32,m=distance(t1,u1);
            if (m<best) {best=m;tx=t1;ux=u1;}
        }
        double w=1.5*std::max(tx-v.t0-(start-1)*dt,t-tx);
        out.push_back({v,c,tx,ux,w});
        start=-1;best=c.b;
    }
    if (out.empty() || start>=0) refuse("no separate cut loops between screw and cylinder");
    double begin=v.t0;
    auto check_free=[&](double ending) {
        if (ending<=begin) refuse("overlapping windows on the lateral face of the screw");
        Slice{v,c,0,0,0}.check((begin+ending)/2,PI,(ending-begin)/2,PI);
    };
    double axis=0;
    for (auto& g:out) {
        check_free(g.t-g.w);
        g.check(g.t,g.u,g.w,PI);
        begin=g.t+g.w;
        // Choose one axial seam for all strips of the bar.
        if (&g==&out.front()) axis=c.angle(v.point(g.t,g.u));
        g.angle=axis+PI*std::round((c.angle(v.point(g.t,g.u))-axis)/PI);
        g.lo=c.L;g.hi=0;
        for (int j=0;j<96;++j) {
            double a=dmath::cos(2*PI*j/96),b=dmath::sin(2*PI*j/96);
            double m=std::max(std::abs(a),std::abs(b));
            auto p=g.on_bar(a/m,b/m);
            g.lo=std::min(g.lo,p[1]);g.hi=std::max(g.hi,p[1]);
        }
        double margin=(g.hi-g.lo)/2;
        g.lo=std::max(0.,g.lo-margin);g.hi=std::min(c.L,g.hi+margin);
    }
    check_free(v.t1);
    return out;
}

// One meridian seam per half circumference. On the sweep the parameter runs counter-clockwise around the hole, on the
// lateral face of the cylinder clockwise.
void cut_strips(Shell& s,Slice g) {
    auto c=g.c;
    double z=(g.hi+g.lo)/2,h=(g.hi-g.lo)/2;
    double sense=g.on_bar(1,0)[0]>g.on_bar(-1,0)[0]?1.:-1.;
    auto surface=cylinder(c.a,c.d,c.b);
    constexpr V2 edge[]={{-1,-1},{1,-1},{1,0},{1,1},{-1,1},{-1,0},{-1,-1}};
    for (int i=0;i<6;++i) {
        V2 p=edge[i],q=edge[i+1];
        // In the surface fit and the measurement many points return on the same parameter ray. Solve for the radius of
        // the cut only once.
        auto cache=std::make_shared<std::map<double,double>>();
        auto inner=[=](double u) {
            double x=p[0]+u*(q[0]-p[0]),y=p[1]+u*(q[1]-p[1]);
            auto it=cache->try_emplace(u,0.);
            if (it.second) it.first->second=g.cut(x,y);
            return V3{x,y,it.first->second};
        };
        s.piece([=](double u,double v) {
            auto a=inner(u);
            double k=(1-v)*a[2]+v;
            return g.v.point(g.t+k*a[0]*g.w,g.u+k*a[1]*PI);
        },{},true);
        // Connect the cut arc with a side of the rectangle on the developed cylinder. The Jacobian is linear across
        // the width.
        auto face=[=](double u,double v){
            auto a=inner(u);
            V3 b=g.v.point(g.t+a[2]*a[0]*g.w,g.u+a[2]*a[1]*PI);
            double th=std::remainder(c.angle(b)-g.angle,2*PI);
            return V3{g.angle+(1-v)*th+v*sense*PI/2*a[0],(1-v)*c.level(b)+v*(z-sense*h*a[1]),0};
        };
        for (int k=0;k<=128;++k) {
            double u=k/128.;
            auto a=face(u,0),b=face(u,1);
            if (!(std::abs(a[0]-g.angle)<PI/2 && std::abs(a[1]-z)<h))
                refuse("cut loop outside the cylinder window");
            for (double v:{0.,1.}) {
                V3 du=face(u+1e-5,v)-face(u-1e-5,v);
                if (cross(du,b-a)[2]<=1e-12) refuse("folded connecting strip on the cylinder");
            }
        }
        s.piece([=](double u,double v){
            auto a=face(u,v);
            return c.point(a[0],a[1]);
        },surface);
    }
    for (double i:{-1.,0.}) s.piece([=](double u,double v){
        return c.point(g.angle+PI*(.5+u),z+h*(i+v));
    },surface);
}

void skin(Shell& s,ScrewSurface v,Bar c,std::vector<Slice> window) {
    auto cap=[&](Curve f,bool invert){
        Loop l{[=](double t){return f(PI*(t-1));},[=](double t){return f(PI*t);}};
        s.face(invert?around(l):l);
    };
    double begin=v.t0,seam=window.front().u;
    cap([=](double u){return v.point(begin,seam+u);},false);
    auto band=[&](double end,double phase){
        double rotate=std::remainder(phase-seam,2*PI);
        for (double i:{-1.,0.}) s.piece([=](double x,double y){
            return v.point(begin+(end-begin)*x,seam+rotate*x+PI*(i+y));
        });
    };
    for (auto& g:window) {
        band(g.t-g.w,g.u);
        cut_strips(s,g);
        begin=g.t+g.w;seam=g.u;
    }
    band(v.t1,seam);
    cap([=](double u){return v.point(v.t1,seam+u);},true);

    std::stable_sort(window.begin(),window.end(),[](auto& a,auto& b){return a.lo<b.lo;});
    double th=window.front().angle-PI/2;
    double l=0;
    auto freeform=[&](double hi) {
        if (hi==l) return;
        if (hi<l) refuse("overlapping windows on the lateral face of the cylinder");
        for (double i:{0.,1.}) s.piece([=](double u,double w){
            return c.point(th+PI*(i+u),l+(hi-l)*w);
        },cylinder(c.a,c.d,c.b));
    };
    for (auto& g:window) {freeform(g.lo);l=g.hi;}
    freeform(c.L);
    cap([=](double u){return c.point(th+u,0);},true);
    cap([=](double u){return c.point(th+u,c.L);},false);
}
} // namespace

void unite(Shell& s,const Json& o) {
    const auto& g=*o.field("gereedschap");
    auto w=o.field("werkstuk");
    auto m=read_motion(*o.field("beweging"));
    if (!(w && is_kind(*w,"cilinder_as") && is_kind(g,"schijf") &&
          m.kind==Motion::screw && !m.grow && !m.runout))
        refuse("union requires a screw sweep of a disk and a cylinder");
    Bar c{(*w)[1].v3(),unit((*w)[2].v3()),{},{},(*w)[3].num(),(*w)[4].num()};
    base_perpendicular(c.d,c.e,c.f);
    V3 p=g[1].v3(),a=m.p+dot(p-m.p,m.axis)*m.axis,x=unit(p-a),y=cross(m.axis,x);
    ScrewSurface v{a,x,y,m.axis,norm(p-a),g[3].num(),m.pitch/(2*PI),std::min(m.from,m.until),std::max(m.from,m.until)};
    if (!(norm(cross(unit(g[2].v3()),y))<1e-10 && v.r>0 && v.R>v.r && c.L>0 && c.b>0 &&
          v.t1>v.t0 && std::abs(m.pitch)>2*v.r))
        refuse("screw sweep requires a meridian disk and free turns");
    for (double t:{v.t0,v.t1}) {
        V3 middle=a+v.R*v.radius(t)+(v.h*t)*m.axis;
        if (norm(c.radial(middle))<=c.b+v.r) refuse("cylinder can touch the end disk of the screw sweep");
    }
    // If a disk nowhere passes through the other lateral face, one outside point is enough to rule out full enclosure.
    for (double l:{0.,c.L}) {
        bool outer=false;
        for (int j=0;j<16;++j) {
            V3 q=c.point(j*PI/8,l)-a;
            if (std::abs(norm(q-dot(q,m.axis)*m.axis)-v.R)>v.r) outer=true;
        }
        if (!outer) refuse("cylinder cap possibly enclosed in the screw sweep");
    }
    skin(s,v,c,windows(v,c));
}
} // namespace wkern::body_sweep
