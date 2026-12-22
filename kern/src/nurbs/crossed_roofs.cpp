// Crossed roofs: common part of two extrusions of a symmetric arc, as a NURBS shell.
#include "nurbs/nurbs.h"
#include "core/libm.h"

namespace wkern::nurbs {
namespace {
using Polygon=std::vector<P>;
constexpr double eps=1e-10;

// Clip a convex polygon with n.p >= h. A corner on the cut line stays one corner, also if two edge lines
// coincide there.
Polygon clip(const Polygon& v,P n,double h) {
    Polygon r;
    for (std::size_t i=0;i<v.size();++i) {
        P p=v[i],q=v[(i+1)%v.size()];
        double a=dot(p,n)-h,b=dot(q,n)-h;
        if (a>=-eps) r.push_back(p);
        if ((a>eps && b<-eps) || (a<-eps && b>eps)) r.push_back(p+(q-p)*(a/(a-b)));
    }
    return r;
}

// Clip the homogeneous control polygon of a rational Bézier curve on [a,b].
Curve piece(Curve k,double a,double b) {
    if (b<a) return times(piece(k,b,a));
    require(a<b,"empty parameter interval in the roof edge");
    auto mix=[&](int i,int j,double t) {
        double s=(1-t)*k.w[i],r=t*k.w[j];
        k.p[i]=(k.p[i]*s+k.p[j]*r)/(s+r);
        k.w[i]=s+r;
    };
    for (int n=k.g;n>0;--n) for (int i=0;i<n;++i) mix(i,i+1,a);
    for (int n=1;n<=k.g;++n) for (int i=k.g;i>=n;--i) mix(i,i-1,(1-b)/(1-a));
    return k;
}

// Profile in the y,z direction, extruded along x. Symmetry and monotonicity make the height strictly decreasing
// with the distance to the x axis. The arc need not be a circle nor the foot a square.
Curve profile(const Patch& l,double floor) {
    require(l.gu==1 && l.p.size()==2 && l.p.front().size()==std::size_t(l.gv+1),
        "crossed roofs need a straight extruded Bezier arc");
    auto k=edge(l,1);
    double a=l.p[0][0].x,b=l.p[1][0].x;
    require(a<0 && b>0 && k.p.front().z>floor,"rotation axis not inside the foot, or profile below the floor");
    for (int j=0;j<=k.g;++j) {
        P p=k.p[j],q=k.p[k.g-j];
        require(p.x==b && l.p[0][j]==P{a,p.y,p.z} && l.w[0][j]==k.w[j],
            "roof is not a translation of a profile along x");
        require(p.y==-q.y && p.z==q.z && k.w[j]==k.w[k.g-j] && (!j || p.y>k.p[j-1].y),
            "profile not symmetric or not single-valued along y");
    }
    // With positive weights a decreasing control polygon on the second half suffices. At the top the first
    // tangent is horizontal.
    auto half=piece(k,.5,1);
    require(half.p.front().z>half.p.back().z+eps,"planar profile without a unique intersection line");
    for (int i=1;i<=half.g;++i)
        require(half.p[i].z<=half.p[i-1].z+1e-13,"profile not proven to decrease from the axis");
    return k;
}

// Lift a straight boundary in the ground plane onto the extruded arc. Except on a ruling the position along the
// boundary is affine in the transverse coordinate of the profile. So the weights stay valid.
Curve lift(const Curve& k,P y,P a,P b) {
    auto parameter=[&](double d) {
        require(d>=k.p.front().y-eps && d<=k.p.back().y+eps,"ground line outside the roof arc");
        double s=0,t=1;
        for (int i=0;i<55;++i) {
            double m=(s+t)*.5;
            if (k(m).y<d) s=m;
            else t=m;
        }
        return (s+t)*.5;
    };
    double u=dot(y,a),v=dot(y,b);
    if (std::abs(v-u)<eps) {
        P h{0,0,k(parameter(u)).z};
        return line(a+h,b+h);
    }
    auto r=piece(k,parameter(u),parameter(v));
    for (P& p:r.p) p=a+(b-a)*((p.y-u)/(v-u))+P{0,0,p.z};
    return r;
}

// The unpaired edges of the top bound the upright walls. There must be one closed perimeter, also with a skew
// crossing.
void close_sides(Solid& b,Loop outer,double floor) {
    require(outer.size()>=3,"no closed roof perimeter");
    auto foot=[&](P p){return P{p.x,p.y,floor};};
    Loop floor_slab;
    P begin=outer.front().p.front(),current=begin;
    while (!outer.empty()) {
        auto i=std::find_if(outer.begin(),outer.end(),[&](const Curve& k) {
            return norm(k.p.front()-current)<eps;
        });
        require(i!=outer.end(),"interrupted roof perimeter");
        P q=i->p.back(),u=foot(current),v=foot(q);
        floor_slab.push_back(line(u,v));
        b.face({floor_slab.back(),line(v,q),times(*i),line(current,u)});
        current=q;
        outer.erase(i);
    }
    require(norm(current-begin)<eps,"open roof perimeter");
    b.face(times(floor_slab));
}
}

// Common part of two extrusions of a symmetric arc at the same height. The lowest roof is the one with the
// largest absolute transverse coordinate. So the separating lines follow from the two directions, whatever the
// arc shape.
void cross_roofs(Solid& b,const Patch& first,double degrees,double floor) {
    first.check();
    auto k=profile(first,floor);
    double t=degrees*pi/180,cs=dmath::cos(t),sn=dmath::sin(t);
    require(std::abs(sn)>1e-8,"parallel or nearly parallel roof axes");
    const P x[]={{1,0,0},{cs,sn,0}},y[]={{0,1,0},{-sn,cs,0}};
    double a=first.p[0][0].x,c=first.p[1][0].x,h=k.p.back().y;
    Polygon foot{{a,-h,0},{c,-h,0},{c,h,0},{a,h,0}};
    foot=clip(foot,x[1],a);
    foot=clip(foot,x[1]*(-1),-c);
    for (int s:{-1,1}) foot=clip(foot,y[1]*s,-h);
    Loop outer;
    for (int i:{0,1}) {
        auto l=first;
        for (auto& row:l.p) for (P& p:row) p=x[i]*p.x+y[i]*p.y+P{0,0,p.z};
        for (int s:{-1,1}) {
            auto part=clip(foot,y[i]*s-y[1-i],0);
            part=clip(part,y[i]*s+y[1-i],0);
            require(part.size()>=3,"degenerate roof sector");
            Loop r;
            for (std::size_t j=0;j<part.size();++j) {
                P p=part[j],q=part[(j+1)%part.size()];
                r.push_back(lift(k,y[i],p,q));
                auto same=std::find_if(outer.begin(),outer.end(),[&](const Curve& e) {
                    return norm(e.p.back()-r.back().p.front())<eps && norm(e.p.front()-r.back().p.back())<eps;
                });
                if (same!=outer.end()) outer.erase(same);
                else outer.push_back(r.back());
            }
            b.trim(l,r);
        }
    }
    close_sides(b,outer,floor);
}
} // namespace wkern::nurbs
