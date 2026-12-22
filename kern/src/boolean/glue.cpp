// Union of two solids that touch only in coincident planar faces (route "round"):
//
//   ["glue", tool]
//
// Two planar faces coincide if they lie in the same plane with opposite outward normals and have the same edge
// (every edge point of one on the edge of the other, to 1e-7 of the size). Such a pair drops; every edge of the
// dropped face of the solid is replaced in the other faces by the corresponding edge of the tool, so that the
// faces of both sides share one edge (also where they touch there, like a sphere and a lemon along a meridian).
// A planar face may also be a B-spline patch with all poles in one plane.
//
// The kernel checks that the pieces do not overlap: the volume of the union is the sum of the two volumes (to
// 1e-9), and the shell is closed (every edge twice, in opposite directions). Otherwise it refuses: then it is
// an ordinary boolean union.
#include "blend/rolling_ball.h"
#include "core/types.h"
#include <algorithm>
#include <cmath>
#include "core/libm.h"

namespace wkern::rolling_ball {
namespace {
struct PlaneSurface { bool face=false; P n,o; };

PlaneSurface plane_surface(const Piece& s,double tol) {
    PlaneSurface v;
    if (s.d.kind==Surface::plane) {
        v.face=true;
        P z=s.d.z/norm(s.d.z);
        v.n=s.sense?z:z*-1.; v.o=s.d.o;
        return v;
    }
    if (s.d.kind!=Surface::spline) return v;
    const auto& l=s.d.patch;
    std::vector<P> p;
    for (auto& row:l.p) for (P q:row) p.push_back(q);
    if (p.size()<3) return v;
    // Three poles far apart.
    P a=p.front(),b=a;
    for (P q:p) if (norm(q-a)>norm(b-a)) b=q;
    P c=a;
    double best=0;
    for (P q:p) { double x=norm(cross(b-a,q-a)); if (x>best) { best=x; c=q; } }
    if (!(best>0)) return v;
    P n=cross(b-a,c-a);
    n=n/norm(n);
    for (P q:p) if (std::abs(dot(q-a,n))>tol) return v;
    // Direction: the natural normal of the patch, with the sense of the face.
    auto j=l(.5,.5);
    P ln=cross(j.du,j.dv);
    if (dot(ln,n)<0) n=n*-1.;
    v.face=true; v.n=s.sense?n:n*-1.; v.o=a;
    return v;
}

// Distance from q to a loop (nearest point per curve).
double distance(const nurbs::Loop& loop,P q) {
    double best=1e300;
    for (auto& k:loop) best=std::min(best,norm(k(closest(k,q))-q));
    return best;
}
bool same_edge(const nurbs::Loop& a,const nurbs::Loop& b,double tol) {
    for (auto& k:a) for (int i=0;i<=16;++i) if (!(distance(b,k(i/16.))<=tol)) return false;
    for (auto& k:b) for (int i=0;i<=16;++i) if (!(distance(a,k(i/16.))<=tol)) return false;
    return true;
}
// Same curve (in either direction): -1 opposite, 1 equal, 0 different.
int same_curve(const Curve& a,const Curve& b,double tol) {
    auto mid=[&](const Curve& x,const Curve& y) {
        for (double t:{.25,.5,.75}) if (!(norm(x(closest(x,y(t)))-y(t))<=tol)) return false;
        return true;
    };
    if (norm(a(0)-b(0))<=tol && norm(a(1)-b(1))<=tol && mid(a,b)) return 1;
    if (norm(a(0)-b(1))<=tol && norm(a(1)-b(0))<=tol && mid(a,b)) return -1;
    return 0;
}
double volume(const Hull& r) { return solid(r).measure_and_triangulate(false).m.v; }
}

Hull glue(const Hull& a,const Hull& b) {
    double size=1;
    for (auto* r:{&a,&b}) for (P p:r->points) size=std::max({size,std::abs(p.x),std::abs(p.y),std::abs(p.z)});
    const double tol=1e-7*size;
    auto sa=pieces(a),sb=pieces(b);
    std::vector<char> away_a(sa.size(),0),away_b(sb.size(),0);
    std::vector<std::pair<Curve,Curve>> replace; // edge of the solid -> edge of the tool
    int pairs=0;
    for (std::size_t i=0;i<sa.size();++i) {
        auto va=plane_surface(sa[i],tol);
        if (!va.face || sa[i].loops.size()!=1) continue;
        for (std::size_t j=0;j<sb.size();++j) if (!away_b[j]) {
            auto vb=plane_surface(sb[j],tol);
            if (!vb.face || sb[j].loops.size()!=1) continue;
            if (!(dot(va.n,vb.n)<-1+1e-9) || !(std::abs(dot(vb.o-va.o,va.n))<=tol)) continue;
            if (!same_edge(sa[i].loops[0],sb[j].loops[0],tol)) continue;
            for (auto& ka:sa[i].loops[0]) {
                bool found=false;
                for (auto& kb:sb[j].loops[0]) {
                    int z=same_curve(ka,kb,tol);
                    if (!z) continue;
                    replace.push_back({ka,z>0?kb:nurbs::times(kb)});
                    found=true;
                    break;
                }
                require(found,"glue: the edges of two coincident faces are divided differently");
            }
            away_a[i]=away_b[j]=1;
            ++pairs;
            break;
        }
    }
    require(pairs>0,"glue: no coincident planar faces");
    std::vector<Piece> out;
    for (std::size_t i=0;i<sa.size();++i) if (!away_a[i]) {
        Piece s=sa[i];
        for (auto& l:s.loops) for (auto& k:l) for (auto& [x,y]:replace) {
            int z=same_curve(k,x,tol);
            if (z) { k=z>0?y:nurbs::times(y); break; }
        }
        out.push_back(std::move(s));
    }
    for (std::size_t j=0;j<sb.size();++j) if (!away_b[j]) out.push_back(sb[j]);
    Hull r=sew(out);
    // Closed: every edge exactly twice, in opposite directions.
    std::vector<int> forward(r.edges.size(),0),back(r.edges.size(),0);
    for (auto& v:r.faces) for (auto& l:v.loops) for (int id:l) ++(id>0?forward:back)[std::abs(id)-1];
    for (std::size_t i=0;i<r.edges.size();++i)
        require(forward[i]==1 && back[i]==1,"glue: the union is not a closed shell");
    r.deviation=std::max(a.deviation,b.deviation);
    // No overlap: the volumes add up.
    const double va=volume(a),vb=volume(b),vr=volume(r);
    require(va>0 && vb>0 && std::abs(vr-va-vb)<=1e-9*(va+vb),"glue: the solids overlap (volumes do not add up)");
    return r;
}
}
