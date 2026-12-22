// Convex hulls and Minkowski sums of polyhedra with rational vertices.
//
// The face of A + B with outward normal n is the sum of the faces of A and of B with that normal (Schneider 2014, Convex
// Bodies: The Brunn-Minkowski Theory, theorem 1.7.5; each may be a vertex or an edge). So a facet of A + B has the normal of
// a facet of A, that of a facet of B, or one square to an edge of each (Lozano-Perez 1983, Spatial planning: a configuration
// space approach, IEEE Trans. Computers 32(2), section 5; Guibas and Seidel 1987, Computing convolutions by reciprocal search).
// Every candidate is tried: exact numbers decide which points are the farthest in its direction.
#include "exact/polyhedron.h"
#include "core/types.h"
#include <algorithm>
#include <map>
#include <set>
#include <vector>

namespace wkern::exact {

Point3 operator+(const Point3& a,const Point3& b) { return {a[0]+b[0],a[1]+b[1],a[2]+b[2]}; }
Point3 operator-(const Point3& a,const Point3& b) { return {a[0]-b[0],a[1]-b[1],a[2]-b[2]}; }
Point3 operator*(const Point3& a,const Q& f) { return {a[0]*f,a[1]*f,a[2]*f}; }
Q dot(const Point3& a,const Point3& b) { return a[0]*b[0]+a[1]*b[1]+a[2]*b[2]; }
Point3 cross(const Point3& a,const Point3& b) { return {a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]}; }

namespace {
struct Before {
    bool operator()(const Point3& a,const Point3& b) const {
        for (int k=0;k<3;++k) if (const int c=compare(a[k],b[k])) return c<0;
        return false;
    }
};
bool zero(const Point3& a) { return !a[0].sign() && !a[1].sign() && !a[2].sign(); }
// Whole numbers without a common factor, in the same direction.
Point3 primitive(Point3 a) {
    algebra::BigInt n(1),t(0);
    for (auto& q:a) n=n*(q.n/gcd(n,q.n));
    for (auto& q:a) { q=q*Q(n); t=gcd(t,q.t); }
    for (auto& q:a) q=q/Q(t);
    return a;
}
std::vector<Point3> farthest(const std::vector<Point3>& points,const Point3& n) {
    std::vector<Point3> out;
    Q best;
    for (auto& p:points) {
        const Q d=dot(p,n);
        const int c=out.empty()?1:compare(d,best);
        if (c>0) { out.clear(); best=d; }
        if (c>=0) out.push_back(p);
    }
    return out;
}
// The corners of the convex hull of points in one plane, counterclockwise around n (Andrew 1979, monotone chain).
std::vector<Point3> polygon(std::vector<Point3> p,const Point3& n) {
    const int k=n[2].sign()?2:n[1].sign()?1:0,u=(k+1)%3,v=(k+2)%3,s=n[k].sign();
    std::stable_sort(p.begin(),p.end(),[&](auto& a,auto& b) { const int c=compare(a[u],b[u]); return c?c<0:compare(a[v],b[v])<0; });
    std::vector<Point3> out;
    for (int side=0;side<2;++side) {
        const std::size_t begin=out.size();
        for (auto& q:p) {
            while (out.size()>=begin+2) {
                const auto &a=out[out.size()-2],&b=out.back();
                if (((b[u]-a[u])*(q[v]-a[v])-(b[v]-a[v])*(q[u]-a[u])).sign()>0) break;
                out.pop_back();
            }
            out.push_back(q);
        }
        out.pop_back();
        std::reverse(p.begin(),p.end());
    }
    if (s<0) std::reverse(out.begin(),out.end());
    return out;
}

struct Builder {
    Polyhedron out;
    std::map<Point3,int,Before> number;
    std::set<Point3,Before> tried;
    // The face in this direction, when it is one: its points are those farthest that way.
    template<class Far> void face(const Point3& direction,Far&& far) {
        if (zero(direction)) return;
        const auto n=primitive(direction);
        if (!tried.insert(n).second) return;
        const auto corners=polygon(far(n),n);
        if (corners.size()<3) return;
        out.normals.push_back(n);
        auto& f=out.faces.emplace_back();
        for (auto& p:corners) {
            const auto [it,created]=number.emplace(p,int(out.points.size()));
            if (created) out.points.push_back(p);
            f.push_back(it->second);
        }
    }
};
std::vector<Point3> edges(const Polyhedron& k) {
    std::set<Point3,Before> out; // directions, one sign each
    for (auto& f:k.faces) for (std::size_t i=0;i<f.size();++i) {
        const int a=f[i],b=f[(i+1)%f.size()];
        if (a<b) { const auto e=primitive(k.points[b]-k.points[a]); if (!out.count(e*Q(-1))) out.insert(e); }
    }
    return {out.begin(),out.end()};
}
}

Polyhedron convex_hull(const std::vector<Point3>& points) {
    require(points.size()>=4 && points.size()<=64,"polyhedron: 4 to 64 points expected");
    Builder b;
    for (std::size_t i=0;i<points.size();++i) for (std::size_t j=i+1;j<points.size();++j) for (std::size_t k=j+1;k<points.size();++k) {
        const auto n=cross(points[j]-points[i],points[k]-points[i]);
        const Q d=dot(n,points[i]);
        int low=0,high=0;
        for (auto& p:points) {
            const int c=compare(dot(n,p),d);
            (c<0?low:high)+=c!=0;
            if (low && high) break;
        }
        require(low || high || zero(n),"polyhedron: its points lie in one plane");
        if (!(low && high) && !zero(n)) b.face(n*Q(high?-1:1),[&](const Point3& m) { return farthest(points,m); });
    }
    require(b.out.faces.size()>=4,"polyhedron: its points lie in one plane");
    return b.out;
}

Polyhedron minkowski_sum(const Polyhedron& a,const Polyhedron& b) {
    Builder r;
    auto far=[&](const Point3& n) {
        std::vector<Point3> out;
        const auto p=farthest(a.points,n),q=farthest(b.points,n);
        for (auto& x:p) for (auto& y:q) out.push_back(x+y);
        return out;
    };
    for (auto* k:{&a,&b}) for (auto& n:k->normals) r.face(n,far);
    const auto e=edges(a),f=edges(b);
    for (auto& x:e) for (auto& y:f) {
        const auto n=cross(x,y);
        r.face(n,far);
        r.face(n*Q(-1),far);
    }
    return r.out;
}
}
