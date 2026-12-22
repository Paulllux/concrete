// Offset of a block (rounded edges and corners) as a NURBS shell, optionally with a bore.
#include "nurbs/nurbs.h"

namespace wkern::nurbs {
namespace {
// The normal field on an edge runs through a quarter circle between the two face normals. At the vertex it
// covers a sphere octant.
Curve quarter(P c,P u,P v) {
    return bezier({c+u,c+u+v,c+v},{1,std::sqrt(.5),1});
}
Patch octant(P c,P u,P v,P z) {
    auto k=quarter(c,u,v);
    Patch l{2,2,k.k,k.k,{},{}};
    for (std::size_t i=0;i<k.p.size();++i) {
        P p=k.p[i];
        double w=k.w[i];
        l.p.push_back({p,p+z,c+z});
        l.w.push_back({w,w*std::sqrt(.5),w});
    }
    return l;
}

// The planar ends keep an inner loop, also if the cylindrical inner wall disappears. Then cut the circular arc
// at the axis, before the returning branch of the torus. The tangents at the two ends determine the middle
// pole, half the opening angle determines the weight.
void inner_wall(Solid& g,P a,P b,P axis,double r,double d,std::vector<Loop>& lower,
                std::vector<Loop>& upper) {
    if (r==0) return;
    require(r<std::min({axis.x-a.x,b.x-axis.x,axis.y-a.y,b.y-axis.y}),"bore touches the side wall after offset");
    auto roll=[&](const Curve& k,bool around) {
        auto l=rotate(k,0,2*pi);
        for (auto& row:l.p) for (P& p:row) p=p+P{axis.x,axis.y,0};
        g.append(l,around);
        return l;
    };
    if (r>d) {
        auto l=roll(line({r-d,0,a.z},{r-d,0,b.z}),true);
        if (d==0) {
            lower.push_back({edge(l,0)});
            upper.push_back({edge(l,2)});
        }
    }
    if (d==0) return;
    const double q=d>r?std::sqrt((d-r)*(d+r)):0;
    const double x=std::max(r-d,0.),m=d>r?r*(q/(d+q)):x;
    auto edge_arc=[&](double z,double sign) {
        auto k=bezier({{r,0,z+sign*d},{m,0,z+sign*d},{x,0,z+sign*q}},
                      {1,std::sqrt((1+q/d)/2),1});
        return edge(roll(k,sign<0),0);
    };
    lower.push_back({edge_arc(a.z,-1)});
    upper.push_back({times(edge_arc(b.z,1))});
}
}

void offset_block(Solid& g,P low,P high,double distance,P bore,double radius) {
    require(radius>=0,"negative bore radius");
    // When shrinking, the displaced faces intersect at right angles again. For the through bore then only
    // enlarge the radius.
    const double shrink=std::max(0.,-distance),d=std::max(0.,distance);
    const P in{shrink,shrink,shrink},a=low+in,b=high-in;
    require(a.x<b.x && a.y<b.y && a.z<b.z,"no positive block after offset");
    std::vector<Loop> lower,upper;
    inner_wall(g,a,b,bore,radius>0?radius+shrink:0,d,lower,upper);

    const P p[]={a,{b.x,a.y,a.z},{b.x,b.y,a.z},{a.x,b.y,a.z},a};
    const P n[]={{0,-d,0},{d,0,0},{0,d,0},{-d,0,0}};
    const P h{0,0,b.z-a.z},z{0,0,d};
    Loop floor_slab,roof;
    for (int i=0;i<4;++i) {
        const P u=n[(i+3)%4],v=n[i],s=p[i],t=p[i+1];
        const P l=s+v,r=t+v;
        g.face({line(l,r),line(r,r+h),line(r+h,l+h),line(l+h,l)});
        floor_slab.push_back(line(s-z,t-z));
        roof.push_back(line(s+h+z,t+h+z));
        if (d==0) continue;
        g.append(ruled(quarter(s,u,v),quarter(s+h,u,v)));
        g.append(ruled(quarter(s,v,z*-1),quarter(t,v,z*-1)));
        g.append(ruled(quarter(s+h,v,z),quarter(t+h,v,z)),true);
        g.append(octant(s,u,v,z*-1),true);
        g.append(octant(s+h,u,v,z));
    }
    g.face(times(floor_slab),lower);
    g.face(roof,upper);
}
}
