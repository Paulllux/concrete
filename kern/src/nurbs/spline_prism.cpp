// Prism on a periodic cubic spline, optionally filleted: mesh and sizes.
#include "core/instr.h"
#include "nurbs/spline.h"
#include "core/libm.h"

namespace wkern::spline11 {
namespace {

using Arc=std::vector<V>;
double det(V a,V b) { return a.x*b.y-a.y*b.x; }

// Uniform periodic cubic, one Bézier piece from knot i to knot i+1.
Arc span(const Arc& p,std::size_t i) {
    const auto n=p.size();
    const V a=p[(i+n-1)%n],b=p[i],c=p[(i+1)%n],d=p[(i+2)%n];
    return {(a+4*b+c)/6,(2*b+c)/3,(b+2*c)/3,(b+4*c+d)/6};
}

// Alternative to a star-shaped section. The upper half runs strictly to the left with y>0, the lower half is
// its mirror image. This allows a self-crossing control polygon, also with a thin neck.
bool mirrored(const Arc& p) {
    const auto n=p.size();
    if (n%2 || p[0].y!=0 || p[n/2].y!=0) return false;
    for (std::size_t i=0;i<n/2;++i) {
        V q=p[(n-i)%n];
        if (p[i].x!=q.x || p[i].y!=-q.y || p[i].x<=p[i+1].x) return false;
        auto b=span(p,i);
        for (int j=0;j<=3;++j) {
            if ((i || j) && (i+1!=n/2 || j!=3) && !(b[j].y>1e-8)) return false;
        }
    }
    return true;
}

// Sufficient conditions for the whole strip C+sN, N the left normal:
//   det(C,C') > s |C'|  and  s |C''| < |C'|².
// The first makes the polar angle strictly increasing, the second keeps the direction of the tangent and the
// positive Jacobian. So the rings cannot intersect each other either (at a fixed angle the radius decreases
// with s). Bernstein envelopes, on shorter pieces where needed. Within a proven piece all points lie in the
// open half-plane det(p,d[0])>0.
double star(const Arc& b,double r,int depth) {
    V d[3];
    for (int i=0;i<3;++i) d[i]=3*(b[i+1]-b[i]);
    double fast=0,min2=dot(d[0],d[0]),support=det(b[0],d[0]);
    for (V v:d) {
        fast=std::max(fast,norm(v));
        for (V w:d) min2=std::min(min2,dot(v,w));
        for (V p:b) support=std::min(support,det(p,v));
    }
    double acceleration=2*std::max(norm(d[1]-d[0]),norm(d[2]-d[1]));
    if (support>r*fast+1e-8 && min2>r*acceleration+1e-8)
        return dmath::atan2(det(b[0],b[3]),dot(b[0],b[3]));
    require(depth>0,"regular simple parallel curve not proven");
    V a=(b[0]+b[1])/2,c=(b[1]+b[2])/2,e=(b[2]+b[3])/2;
    V l=(a+c)/2,h=(c+e)/2,m=(l+h)/2;
    return star({b[0],a,l,m},r,depth-1)+star({m,h,e,b[3]},r,depth-1);
}

void close(Mesh& mesh,const Ring& edge,double z,bool mirror,bool floor) {
    if (!mirror) {
        fan(mesh,edge,point(mesh,{0,0,z}),floor);
        return;
    }
    auto n=edge.size();
    for (std::size_t i=0;i<n/2;++i) {
        Id a=edge[i],b=edge[i+1],c=edge[n-i-1],d=edge[(n-i)%n];
        if (floor) quad(mesh,d,c,b,a);
        else quad(mesh,a,b,c,d);
    }
}

void prism_mesh(Mesh& mesh,const std::vector<Arc>& pieces,double h,double r,bool round,bool mirror) {
    struct Sample { V p,n; };
    std::vector<Sample> perimeter;
    for (auto& b:pieces) for (int j=0;j<128;++j) {
        double t=j/128.;
        V d=derivative(b,t);
        perimeter.push_back({bezier(b,t),V{-d.y,d.x,0}/norm(d)});
    }
    auto low=[&](double z,double s) {
        Ring edge;
        for (auto& a:perimeter) edge.push_back(point(mesh,a.p+a.n*s+V{0,0,z}));
        return edge;
    };
    auto floor=low(0,0),prior=low(h-r,0);
    close(mesh,floor,0,mirror,true);
    connect(mesh,floor,prior);
    if (r>0) {
        const int n=round?48:1;
        for (int i=1;i<=n;++i) {
            double angle=pi*i/(2*n);
            Ring row=i==n?low(h,r):low(h-r+r*dmath::sin(angle),r*(1-dmath::cos(angle)));
            connect(mesh,prior,row);
            prior.swap(row);
        }
    }
    close(mesh,prior,h,mirror,false);
}
}

void check_profile(const std::vector<V>& p) {
    require(p.size()>=4,"too few poles for periodic cubic");
    if (mirrored(p)) return;
    double angle=0;
    for (std::size_t i=0;i<p.size();++i) angle+=star(span(p,i),0,10);
    require(instr::abs(angle-2*pi)<1e-10,"spline does not wind once around the origin");
}

Result prism(const Recipe& sizes) {
    const auto& xy=sizes.at("periodiek3");
    const auto& height=sizes.at("hoogte");
    const bool round=sizes.count("afronding")!=0,slanted=sizes.count("afschuining")!=0;
    require(height.size()==1 && xy.size()%2==0 && xy.size()>=8 && xy.size()<=128 &&
        sizes.size()==(round||slanted?3u:2u),"invalid periodic section or edge operation");
    const double h=height[0];
    double r=0;
    if (round || slanted) {
        auto& d=sizes.at(round?"afronding":"afschuining");
        require(d.size()==1 && d[0]>0,"invalid edge size");
        r=d[0];
    }
    require(r<h,"edge operation reaches the floor");
    Arc p;
    for (std::size_t i=0;i<xy.size();i+=2) p.push_back({xy[i],xy[i+1],0});
    bool mirror=r==0 && mirrored(p);
    double angle=0,face=0,l=0;
    std::vector<Arc> pieces;
    for (std::size_t i=0;i<p.size();++i) {
        auto b=span(p,i);
        if (!mirror) angle+=star(b,r,10);
        face+=integral([&](double t) { return det(bezier(b,t),derivative(b,t))/2; });
        l+=integral([&](double t) { return norm(derivative(b,t)); });
        pieces.push_back(std::move(b));
    }
    require(mirror || instr::abs(angle-2*pi)<1e-10,"spline does not wind once around the origin");
    // The simple C² curve turns 2*pi net. At distance s its length and area are L-2*pi*s and A-s*L+pi*s².
    // Integrate over z in the edge strip, for the fillet s=r(1-cos t), z=h-r+r sin t.
    const double j1=r*r*(round?1-pi/4:0.5),j2=r*r*r*(round?5./3-pi/2:1./3);
    const double strip=round?r*(pi*l/2-2*pi*r*(pi/2-1)):instr::sqrt(2.)*r*(l-pi*r);
    Result out;
    out.volume=h*face-j1*l+pi*j2;
    out.total_area=2*face+(h-2*r)*l+pi*r*r+strip;
    out.face=2;
    out.remaining=r>0?2:1;
    prism_mesh(out.mesh,pieces,h,r,round,mirror);
    return out;
}

} // namespace wkern::spline11
