// Points and curves on the surfaces of a hull (see blend/carriers.h).
#include "blend/carriers.h"
#include "core/types.h"
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <functional>
#include <optional>
#include <utility>
#include <vector>
#include "core/libm.h"

namespace wkern::rolling_ball {
using free11::dot;
using free11::cross;
using free11::norm;
namespace {
constexpr double pi=3.14159265358979323846;
P unit_of(P a) { const double l=norm(a); require(l>0,"zero direction"); return a/l; }
}

Surface plane_through(P o,P z) {
    Surface d;
    d.o=o; d.z=unit_of(z);
    d.x=unit_of(cross(d.z,std::abs(d.z.z)<.75?P{0,0,1}:P{1,0,0}));
    return d;
}
double distance(const Surface& d,P q,P& n) { const P f=d.foot(q,n,q); return dot(q-f,n); }

std::optional<Surface> plane_of(const Surface& d,double tol) {
    if (d.kind!=Surface::spline) return std::nullopt;
    const auto j=d.patch(.5,.5);
    P n=cross(j.du,j.dv);
    if (!(norm(n)>0)) return std::nullopt;
    n=n/norm(n);
    for (auto& row:d.patch.p) for (P p:row) if (!(std::abs(dot(p-j.p,n))<=tol)) return std::nullopt;
    Surface e;
    e.kind=Surface::plane; e.o=j.p; e.z=n; e.x=unit_of(j.du);
    return e;
}

bool same_carrier(const Surface& a,const Surface& b,double tol) {
    if (a.kind!=b.kind || a.kind==Surface::spline) return false;
    const P d=b.o-a.o;
    if (a.kind==Surface::sphere) return norm(d)<=tol && std::abs(a.r-b.r)<=tol;
    if (!(norm(cross(a.z,b.z))<=1e-9)) return false;
    const double height=dot(d,a.z);
    if (a.kind==Surface::plane) return std::abs(height)<=tol;
    if (!(norm(d-a.z*height)<=tol)) return false;
    if (a.kind==Surface::torus) return std::abs(height)<=tol && std::abs(a.r-b.r)<=tol && std::abs(a.R-b.R)<=tol;
    if (a.kind==Surface::cylinder) return std::abs(a.r-b.r)<=tol;
    const double turn=dot(a.z,b.z)>0?1:-1;
    return std::abs(a.angle-turn*b.angle)<=1e-9 && std::abs(a.r+height*dmath::tan(a.angle)-b.r)<=tol;
}

bool meet(const std::vector<Surface>& d,P& x,double size,const std::vector<Condition>& also) {
    for (int it=0;it<60;++it) {
        double a[3][3]={},b[3]={};
        auto add=[&](double h,P n) {
            const double v[3]={n.x,n.y,n.z};
            for (int i=0;i<3;++i) { b[i]-=h*v[i]; for (int j=0;j<3;++j) a[i][j]+=v[i]*v[j]; }
        };
        P n;
        for (auto& s:d) { const double h=distance(s,x,n); add(h,n); }
        for (auto& c:also) { const double h=c(x,n); add(h,n); }
        const P r0{a[0][0],a[0][1],a[0][2]},r1{a[1][0],a[1][1],a[1][2]},r2{a[2][0],a[2][1],a[2][2]};
        const double det=dot(r0,cross(r1,r2));
        if (!(det>1e-16)) return false;
        const P step=(cross(r1,r2)*b[0]+cross(r2,r0)*b[1]+cross(r0,r1)*b[2])/det;
        x=x+step;
        if (!std::isfinite(norm(x))) return false;
        if (norm(step)<=1e-15*size) break;
    }
    P n;
    return std::all_of(d.begin(),d.end(),[&](const Surface& s) { return std::abs(distance(s,x,n))<=1e-9*size; }) &&
           std::all_of(also.begin(),also.end(),[&](const Condition& c) { return std::abs(c(x,n))<=1e-9*size; });
}

double Fan::angle(P q) const { return dmath::atan2(dot(q-o,y),dot(q-o,x)); }
Surface Fan::plane(double u,int step) const {
    const std::size_t j=std::size_t(step);
    if (!turns) return plane_through(a[j]*(1-u)+b[j]*u,b[j]-a[j]);
    const double v=from[j]+(to[j]-from[j])*u;
    return plane_through(o,x*-dmath::sin(v)+y*dmath::cos(v));
}
P Fan::start(double u) const {
    const std::size_t i=std::size_t(std::clamp<std::ptrdiff_t>(std::upper_bound(key.begin(),key.end(),u)-key.begin(),1,
                                                               std::ptrdiff_t(key.size())-1));
    const double w=std::clamp((u-key[i-1])/(key[i]-key[i-1]),0.,1.);
    return on[i-1]*(1-w)+on[i]*w;
}

std::optional<Fan> fan_of(const Curve& old,bool closed,std::vector<P> a,std::vector<P> b,const std::vector<Surface>& about,double size) {
    Fan base;
    base.a=std::move(a); base.b=std::move(b);
    for (int i=0;i<=256;++i)
        if (const P q=old(i/256.);base.on.empty() || norm(q-base.on.back())>1e-6*size) base.on.push_back(q);
    const auto& m=base.on;
    if (m.size()<2) return std::nullopt;
    // The keys must rise along the old edge by at least a fifth of the length travelled.
    auto accept=[&](Fan& fan,const std::function<double(P,P)>& travel) {
        fan.key={0};
        for (std::size_t i=1;i<m.size();++i) {
            const double step=travel(m[i-1],m[i]),arm=fan.turns?norm(cross(m[i]-fan.o,fan.axis)):1;
            if (!(step*arm>.2*norm(m[i]-m[i-1]))) return false;
            fan.key.push_back(fan.key.back()+step);
        }
        const double whole=fan.key.back();
        for (double& k:fan.key) k/=whole;
        if (!fan.turns) return true;
        double from=fan.angle(m.front()),to=from+whole; // each step near the one before
        auto near_to=[](double v,double k) { return v+2*pi*std::round((k-v)/(2*pi)); };
        for (std::size_t j=0;j<fan.a.size();++j) {
            fan.from.push_back(from=near_to(fan.angle(fan.a[j]),from));
            fan.to.push_back(to=near_to(fan.angle(fan.b[j]),to));
            if (!(to>from)) return false;
        }
        return true;
    };
    if (!closed) {
        Fan fan=base;
        const P x=unit_of(m.back()-m.front());
        if (accept(fan,[&](P p,P q) { return dot(q-p,x); })) return fan;
    }
    for (auto& s:about) {
        if (s.kind==Surface::plane || s.kind==Surface::spline) continue;
        for (double sense:{1.,-1.}) {
            Fan fan=base;
            fan.turns=true; fan.o=s.o; fan.axis=s.z*sense; fan.x=plane_through(s.o,s.z).x; fan.y=cross(fan.axis,fan.x);
            if (accept(fan,[&](P p,P q) {
                    const double t=fan.angle(q)-fan.angle(p);
                    return t>pi?t-2*pi:t<-pi?t+2*pi:t;
                })) return fan;
        }
    }
    return std::nullopt;
}

Curve curve_through(const std::function<P(double)>& f,const Curve* old,P a,P b,const std::function<double(P)>& off,double size,
                    double& error) {
    const double tol=1e-10*size,ok=1e-9*size;
    Curve k;
    if (planar_slice(f,a,b,off,tol,ok,k,error)) return k;
    // A conic in parts: the tangents at the ends of a piece must meet, which those of half an ellipse do not.
    for (int n:{2,4}) {
        nurbs::Loop parts;
        double worst=0;
        P from=a;
        for (int i=0;i<n;++i) {
            const P to=i+1<n?f(double(i+1)/n):b;
            Curve part;
            double e=0;
            if (!planar_slice([&](double u) { return f((i+u)/n); },from,to,off,tol,ok,part,e) || part.g!=2 || part.p.size()!=3) break;
            parts.push_back(part);
            worst=std::max(worst,e);
            from=to;
        }
        if (int(parts.size())<n) continue;
        error=worst;
        return nurbs::chain(parts);
    }
    std::vector<double> breaks;
    if (old) for (double t:old->k) if (breaks.empty() || t>breaks.back()) breaks.push_back(t);
    // Between surfaces at a small angle the points themselves are less certain than the first bound.
    try { return fit_curve(f,1e-11*size,a,b,error,breaks); } catch (const Unsupported&) {}
    return fit_curve(f,tol,a,b,error,breaks);
}
}
