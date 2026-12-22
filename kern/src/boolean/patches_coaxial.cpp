// Two faces on surfaces of revolution about one axis (see patches.h): they meet in parallels only, where their meridians meet.
//
// In the half plane (rho, h) through the axis the meridian of a cylinder or cone is a line, that of a sphere or torus a circle, so
// there are at most two of those points (proeven/kern/literatuur/face_editing.md, section 4). That the axes are one is decided on
// integers. A meeting in which the meridians nearly touch is not decided here.
#include "boolean/patches.h"
#include "exact/orientation.h"
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdlib>
#include "core/libm.h"

namespace wkern::patches {
using nurbs::Analytic;
using nurbs::Field;
using nurbs::P;
using nurbs::Solid;
using nurbs::dot;
using nurbs::norm;
namespace {
constexpr double pi=3.14159265358979323846;
struct Meridian { bool round; double rho,h,r,slope; }; // a circle about (rho, h), or the line rho + slope (x - h)

bool one_axis(const Analytic& a,const Analytic& b) {
    const double za[3]={a.z.x,a.z.y,a.z.z},zb[3]={b.z.x,b.z.y,b.z.z},oa[3]={a.o.x,a.o.y,a.o.z},ob[3]={b.o.x,b.o.y,b.o.z};
    return (a.kind==3 || b.kind==3 || exact::parallel(za,zb)) &&
           exact::sphere_touches_cylinder(a.kind==3?oa:ob,0,a.kind==3?ob:oa,a.kind==3?zb:za,0);
}
P axis_of(const Analytic& a) { return a.z/norm(a.z); }
Meridian meridian(const Analytic& a,P o,P z) {
    const double h=dot(a.o-o,z);
    if (a.kind>=3) return {true,a.kind==4?a.k:0,h,a.r,0};
    return {false,a.r,h,0,a.kind==2?(dot(a.z,z)>0?a.k:-a.k):0};
}
}

std::optional<std::vector<Parallel>> coaxial_meets(const Analytic& a,const Analytic& b) {
    if (a.kind<1 || a.kind>4 || b.kind<1 || b.kind>4 || !one_axis(a,b)) return std::nullopt;
    const P z=axis_of(a.kind==3?b:a);
    Meridian m=meridian(a,a.o,z),n=meridian(b,a.o,z);
    if (m.round && !n.round) std::swap(m,n);
    const double size=std::max({1.,m.rho,n.rho,m.r,n.r,std::abs(m.h),std::abs(n.h)}),near=1e-6*size;
    std::vector<Parallel> out;
    auto add=[&](double rho,double h) { if (rho>0) out.push_back({rho,h}); return std::abs(rho)>near; };
    if (!n.round) { // two lines
        const double k=m.slope-n.slope,d=(n.rho-n.slope*n.h)-(m.rho-m.slope*m.h);
        if (std::abs(k)<1e-9) { if (std::abs(d)<near) return std::nullopt; return out; }
        const double h=d/k;
        if (!add(m.rho+m.slope*(h-m.h),h)) return std::nullopt;
        return out;
    }
    // The foot of the center of n on the line, or on the common chord of two circles, and half that chord.
    double fr,fh,dr,dh,half2,scale;
    if (!m.round) {
        const double l=dmath::hypot(m.slope,1.);
        dr=m.slope/l; dh=1/l;
        const double t=(n.rho-m.rho)*dr+(n.h-m.h)*dh;
        fr=m.rho+t*dr; fh=m.h+t*dh;
        const double d=dmath::hypot(n.rho-fr,n.h-fh);
        half2=(n.r-d)*(n.r+d); scale=n.r;
    } else {
        const double x=n.rho-m.rho,y=n.h-m.h,d=dmath::hypot(x,y);
        if (d<near) { if (std::abs(m.r-n.r)<near) return std::nullopt; return out; }
        const double t=(d*d+m.r*m.r-n.r*n.r)/(2*d);
        fr=m.rho+t*x/d; fh=m.h+t*y/d; dr=-y/d; dh=x/d;
        half2=(m.r-t)*(m.r+t); scale=std::min(m.r,n.r);
    }
    if (std::abs(half2)<1e-6*scale*scale) return std::nullopt;
    if (half2<0) return out;
    const double half=std::sqrt(half2);
    for (double s:{-half,half}) if (!add(fr+s*dr,fh+s*dh)) return std::nullopt;
    return out;
}

ParallelPlace place_of(const Solid& g,const Field& v,const Analytic& first,const Analytic& second,Parallel q,double tol) {
    ParallelPlace out;
    if (!v.analytic || v.loops.size()!=1) return out;
    const P z=axis_of(first.kind==3?second:first);
    const Meridian m=meridian(*v.analytic,first.o,z);
    auto along=[&](double rho,double h) { return m.round?dmath::atan2(h-m.h,rho-m.rho):h; };
    auto at=[&](P p) { const P e=p-first.o; const double h=dot(e,z); return Parallel{norm(e-z*h),h}; };
    const double step=m.round?tol/m.r:tol;
    double lo=1e300,hi=-1e300,previous=0;
    bool begun=false;
    struct Edge { int id; double at; };
    std::vector<Edge> parallels;
    for (int id:v.loops.front()) {
        const auto& k=g.edges[std::size_t(std::abs(id)-1)].curve;
        constexpr int n=8;
        double first_at=0,spread=0;
        P e0;
        bool level=true;
        for (int i=0;i<=n;++i) {
            const P p=k(id>0?double(i)/n:1-double(i)/n);
            const Parallel w=at(p);
            if (w.rho<=tol) return out; // through the axis: no parallel, and the angle of a meridian is undetermined
            double x=along(w.rho,w.h);
            if (begun && m.round) x+=2*pi*std::round((previous-x)/(2*pi));
            const P e=(p-first.o-z*w.h)/w.rho;
            if (!i) { first_at=x; e0=e; }
            level=level && std::abs(x-first_at)<=step;
            spread=std::max(spread,norm(e-e0));
            lo=std::min(lo,x); hi=std::max(hi,x);
            previous=x; begun=true;
        }
        if (!level && spread>1e-9) return out; // neither a parallel nor a meridian: the bounds above may miss its extreme
        if (level) parallels.push_back({std::abs(id),first_at});
    }
    double x=along(q.rho,q.h);
    if (m.round) x+=2*pi*std::ceil((lo-step-x)/(2*pi));
    if (x<lo-step || x>hi+step) { out.kind=ParallelPlace::outside; return out; }
    if (m.round && x+2*pi<=hi+step) return out;
    if (x>lo+step && x<hi-step) return out;
    for (auto& e:parallels) if (std::abs(e.at-x)<=2*step) out.edges.push_back(e.id);
    if (!out.edges.empty()) out.kind=ParallelPlace::boundary;
    return out;
}
}
