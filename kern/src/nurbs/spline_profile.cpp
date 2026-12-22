// Profiles with quartic corner replacement (G2): corner edge, gutter and sweep along y.
#include "core/instr.h"
#include "nurbs/spline.h"
#include "core/libm.h"

namespace wkern::spline11 {
namespace {

// Quartic corner replacement, the profile runs clockwise in xz (normal +y).
Result angle_edge(const Recipe& r,const std::vector<V>& p) {
    const auto& block=r.at("blok");
    require(r.size()==2 && block.size()==3 && p.size()==5,"G2 edge expects block and quartic");
    const double x=block[0],y=block[1],z=block[2];
    require(y>0 && 0<p[0].x && p[0].x<p[1].x && p[1].x<x &&
        0<p[4].z && p[4].z<p[3].z && p[3].z<z &&
        p[0].z==z && p[1].z==z && p[2].z==z && p[2].x==x && p[3].x==x && p[4].x==x,
        "no monotone quartic with zero curvature at both ends");
    // The three collinear points per end ensure G2. x increases, z decreases and the rest of the section stays
    // outside the corner.
    double face=p[0].x*z+integral([&](double t) {
        return bezier(p,t).z*derivative(p,t).x;
    });
    double perimeter=x+z+p[0].x+p[4].z+integral([&](double t) { return norm(derivative(p,t)); });
    Result out;
    out.volume=face*y;
    out.total_area=2*face+y*perimeter;
    out.face=6;
    out.remaining=1;
    Ring before,behind;
    for (double v:{0.,y}) {
        Ring& row=v==0 ? before : behind;
        row={point(out.mesh,{0,v,0}),point(out.mesh,{0,v,z})};
        for (int i=0;i<=256;++i) {
            V q=bezier(p,i/256.);
            row.push_back(point(out.mesh,{q.x,v,q.z}));
        }
        row.push_back(point(out.mesh,{x,v,0}));
        fan(out.mesh,row,row.front(),v==0);
    }
    connect(out.mesh,before,behind);
    return out;
}

Result gutter(const Recipe& r,const std::vector<V>& p) {
    const auto& ys=r.at("y");
    const auto& d=r.at("naar_binnen");
    require(r.size()==3 && p.size()==3 && ys.size()==2 && d.size()==1,"incomplete gutter profile");
    const double b=p[2].x,a=p[2].z,h=ys[1]-ys[0],s=d[0];
    require(b>0 && a>0 && h>0 && s>0 && p[0].x==-b && p[0].z==a && p[1].x==0 && p[1].z==-a,
        "no symmetric parabolic gutter");
    const double m=2*a/b;
    // At every normal distance u up to s dx_u/dx = 1-u*kappa is positive. At fixed x_u z_u increases strictly
    // with u. The ends shift inward so the domains in x_u stay nested.
    require(s*m<0.999999*b,"thickening can get a cusp");
    double length=b*(dmath::hypot(1.,m)+dmath::asinh(m)/m);
    double angle=2*dmath::atan(m),face=s*(length-s*angle/2);
    Result out;
    out.volume=h*face;
    out.total_area=2*face+h*(2*length-s*angle+2*s);
    out.face=4;
    out.remaining=2;
    Ring cap[2];
    for (int k=0;k<2;++k) {
        Ring low,high;
        for (int i=0;i<=512;++i) {
            V q=bezier(p,i/512.),v=derivative(p,i/512.);
            q.y=ys[k];
            low.push_back(point(out.mesh,q));
            high.push_back(point(out.mesh,q+V{-v.z,0,v.x}*(s/norm(v))));
            if (i) {
                if (k) quad(out.mesh,low[i],low[i-1],high[i-1],high[i]);
                else quad(out.mesh,low[i-1],low[i],high[i],high[i-1]);
            }
        }
        cap[k]=std::move(low);
        cap[k].insert(cap[k].end(),high.rbegin(),high.rend());
    }
    connect(out.mesh,cap[1],cap[0]);
    return out;
}
}

Result along_y(const Recipe& r,bool g2) {
    const auto& xy=r.at("bezier_xz");
    require(xy.size()==(g2?10u:6u),"unexpected degree in xz profile");
    std::vector<V> p;
    for (std::size_t i=0;i<xy.size();i+=2) p.push_back({xy[i],0,xy[i+1]});
    return g2?angle_edge(r,p):gutter(r,p);
}

} // namespace wkern::spline11
