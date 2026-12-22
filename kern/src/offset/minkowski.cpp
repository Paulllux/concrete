// The Minkowski sum of convex polyhedra, each possibly grown by a ball (route "round"):
//
//   ["round", {"minkowski": [BODY, BODY, ...]}]
//   BODY   {"box": [corner, sizes]}, {"center": c, "axes": [u, v, w], "sizes": [a, b, c]} (full sizes along the axes), or
//          {"points": [p, ...]} (their convex hull); with "grown": r all points within r of it, with "reflected": true mirrored
//          in the origin. A number is a JSON number or a fraction in a text ("8/9").
//
// A plus the reflected B holds the positions of B's reference point where A and B have a point in common (Lozano-Perez 1983).
// The sum of the polyhedra is exact (exact/polyhedron.h). The balls together are one ball, as rB + sB = (r + s)B
// (Schneider 2014, Convex Bodies: The Brunn-Minkowski Theory, section 3.1), and the convex offset adds it.
#include "exact/polyhedron.h"
#include "nurbs/region_body.h"
#include "offset/offset.h"
#include <algorithm>
#include <array>
#include <cmath>
#include <map>
#include <utility>
#include <vector>

namespace wkern::noffset {
namespace {
using exact::Point3;
using exact::Q;
using exact::operator+;
using exact::operator-;
using exact::operator*;
using exact::dot;
using exact::cross;
using free11::dot;
using free11::cross;
using free11::norm;
using free11::P;
using parameters::W;

Point3 point3(const W& w) {
    require(w.kind=='[' && w.a.size()==3,"minkowski: three numbers expected");
    return {nurbs::fraction(w.a[0]),nurbs::fraction(w.a[1]),nurbs::fraction(w.a[2])};
}
exact::Polyhedron read(const W& w) {
    std::vector<Point3> p;
    auto corners=[&](const Point3& c,const std::array<Point3,3>& e) {
        for (int i=0;i<8;++i) {
            Point3 q=c;
            for (int k=0;k<3;++k) if (i>>k&1) q=q+e[std::size_t(k)];
            p.push_back(q);
        }
    };
    auto sizes=[&](const W& s) {
        const auto a=point3(s);
        for (auto& x:a) require(x.sign()>0,"minkowski: positive sizes expected");
        return a;
    };
    if (const W* box=w.field("box")) {
        require(box->a.size()==2,"minkowski: box with corner and sizes expected");
        const auto a=sizes(box->a[1]);
        corners(point3(box->a[0]),{Point3{a[0],0,0},Point3{0,a[1],0},Point3{0,0,a[2]}});
    } else if (const W* c=w.field("center")) {
        const W *axes=w.field("axes"),*s=w.field("sizes");
        require(axes && s && axes->a.size()==3,"minkowski: center, three axes and sizes expected");
        const auto a=sizes(*s);
        std::array<Point3,3> e;
        Point3 low=point3(*c);
        for (std::size_t k=0;k<3;++k) {
            const auto u=point3(axes->a[k]);
            require(!compare(dot(u,u),Q(1)),"minkowski: an axis is not a unit vector");
            e[k]=u*a[k]; low=low-e[k]*Q(1,2);
        }
        corners(low,e);
    } else {
        const W* l=w.field("points");
        require(l && l->kind=='[',"minkowski: a box, a center or points expected");
        for (auto& q:l->a) p.push_back(point3(q));
    }
    if (const W* m=w.field("reflected"); m && m->s=="true") for (auto& q:p) q=q*Q(-1);
    return exact::convex_hull(p);
}
rolling_ball::Hull hull(const exact::Polyhedron& k) {
    rolling_ball::Hull out;
    auto rounded=[](const Point3& p) { return P{p[0].value(),p[1].value(),p[2].value()}; };
    for (auto& p:k.points) out.points.push_back(rounded(p));
    // The hull and the offset take points and directions this close as one.
    for (std::size_t i=0;i<out.points.size();++i) for (std::size_t j=0;j<i;++j)
        require(norm(out.points[i]-out.points[j])>1e-7,"minkowski: two corners below the resolution");
    std::map<std::pair<int,int>,std::pair<int,int>> number; // edge -> its number and its first face
    for (std::size_t f=0;f<k.faces.size();++f) {
        const auto& l=k.faces[f];
        rolling_ball::Face face;
        const P n=rounded(k.normals[f]);
        face.d.o=out.points[std::size_t(l[0])];
        face.d.z=n/norm(n);
        const P x=out.points[std::size_t(l[1])]-face.d.o,y=x-face.d.z*dot(x,face.d.z);
        face.d.x=y/norm(y);
        auto& loop=face.loops.emplace_back();
        for (std::size_t i=0;i<l.size();++i) {
            const int a=l[i],b=l[(i+1)%l.size()];
            const auto [it,created]=number.try_emplace({std::min(a,b),std::max(a,b)},int(out.edges.size())+1,int(f));
            if (created) out.edges.push_back({a,b,nurbs::line(out.points[std::size_t(a)],out.points[std::size_t(b)])});
            else {
                const Point3 &m=k.normals[std::size_t(it->second.second)],c=cross(m,k.normals[f]);
                require(norm(rounded(c))>1e-6*norm(rounded(m))*norm(n),"minkowski: an edge between two faces almost in line");
            }
            loop.push_back(created?it->second.first:-it->second.first);
        }
        out.faces.push_back(std::move(face));
    }
    return out;
}
}

rolling_ball::Hull minkowski(const W& bodies) {
    require(bodies.kind=='[' && bodies.a.size()>=2,"minkowski: two or more bodies expected");
    exact::Polyhedron sum;
    Q radius;
    for (std::size_t i=0;i<bodies.a.size();++i) {
        const auto body=read(bodies.a[i]);
        sum=i?exact::minkowski_sum(sum,body):body;
        if (const W* r=bodies.a[i].field("grown")) {
            const Q q=nurbs::fraction(*r);
            require(q.sign()>=0,"minkowski: a body can only be grown");
            radius=radius+q;
        }
    }
    const auto core=hull(sum);
    return radius.sign()?convex_offset(core,radius.value()):core;
}
}
