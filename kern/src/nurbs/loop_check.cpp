// Do the loops of the faces bound a surface: no two edges of a face cross or touch outside their common vertices, and in a
// planar face every loop has the face on its left (the outer loop around, the holes inside it). Solid::check looks at the
// topology only; an operation that keeps the topology and moves the edges (a chamfer, a draft) asks this as well.
//
// The edges are compared as Bézier pieces: a piece with positive weights lies in the box of its poles (convex hull property,
// Farin 1997, "Curves and Surfaces for CAGD", chapter 13), so disjoint boxes prove that two pieces do not meet, and halving
// brings the boxes of two pieces apart as long as the curves are apart. Pieces that are still not apart at the size `near` count
// as touching, except next to a common vertex.
#include "nurbs/box_tree.h"
#include "nurbs/nurbs.h"
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <vector>

namespace wkern::nurbs {
namespace {
using box_tree::Box;
struct Pole { P p; double w; }; // w p and w
Pole between(const Pole& a,const Pole& b,double t) { return {a.p*(1-t)+b.p*t,a.w*(1-t)+b.w*t}; }

struct Piece {
    std::vector<Pole> pole;
    Box box;
    explicit Piece(std::vector<Pole> v):pole(std::move(v)) { for (auto& q:pole) box.take(q.p/q.w); }
    double size() const { return norm(box.hi-box.lo); }
    std::array<Piece,2> halves() const { // de Casteljau at 1/2
        std::vector<Pole> v=pole,a,b;
        for (std::size_t n=v.size();n>0;--n) {
            a.push_back(v.front());
            b.push_back(v[n-1]);
            for (std::size_t i=0;i+1<n;++i) v[i]=between(v[i],v[i+1],.5);
        }
        std::reverse(b.begin(),b.end());
        return {Piece(std::move(a)),Piece(std::move(b))};
    }
};
// The Bézier pieces of a curve: pole i of the span [u, v] is the blossom at u (g - i times) and v (i times).
std::vector<Piece> spans(const Curve& c) {
    const int g=c.g;
    std::vector<Piece> out;
    for (std::size_t s=std::size_t(g);s+1<c.p.size()+1;++s) {
        const double u=c.k[s],v=c.k[s+1];
        if (!(v>u)) continue;
        std::vector<Pole> row;
        for (int i=0;i<=g;++i) {
            std::vector<Pole> d;
            for (int j=0;j<=g;++j) { const std::size_t n=s-std::size_t(g)+std::size_t(j); d.push_back({c.p[n]*c.w[n],c.w[n]}); }
            for (int r=1;r<=g;++r) for (int j=g;j>=r;--j) {
                const double lo=c.k[s-std::size_t(g)+std::size_t(j)],hi=c.k[s+std::size_t(j-r)+1],x=r<=g-i?u:v;
                d[std::size_t(j)]=between(d[std::size_t(j-1)],d[std::size_t(j)],(x-lo)/(hi-lo));
            }
            row.push_back(d[std::size_t(g)]);
        }
        out.emplace_back(std::move(row));
    }
    return out;
}
[[noreturn]] void refuse(const char* what,P at) {
    char b[160];
    std::snprintf(b,sizeof b,"%s, near (%.6g, %.6g, %.6g)",what,at.x,at.y,at.z);
    throw Unsupported(b);
}
// Do two pieces come within `near` of each other, outside the balls of radius r around the common vertices? Then at: the place.
bool meet(const Piece& a,const Piece& b,const std::vector<P>& common,double r,double near,P& at) {
    if (!box_tree::touches(a.box,b.box,0)) return false;
    for (P v:common) {
        auto inside=[&](const Piece& x) { return std::all_of(x.pole.begin(),x.pole.end(),[&](const Pole& q) { return norm(q.p/q.w-v)<=r; }); };
        if (inside(a) || inside(b)) return false;
    }
    const double sa=a.size(),sb=b.size();
    if (std::max(sa,sb)<=near) { at=a.box.lo; return true; }
    for (auto& h:(sa>=sb?a:b).halves()) if (sa>=sb?meet(h,b,common,r,near,at):meet(a,h,common,r,near,at)) return true;
    return false;
}

// The winding number of closed polygons around a point of their plane.
int winding(const std::vector<std::vector<P>>& rings,P q) {
    int n=0;
    for (auto& ring:rings) for (std::size_t i=0;i<ring.size();++i) {
        const P a=ring[i],b=ring[(i+1)%ring.size()];
        const double side=(b.x-a.x)*(q.y-a.y)-(b.y-a.y)*(q.x-a.x);
        if (a.y<=q.y && b.y>q.y && side>0) ++n;
        if (a.y>q.y && b.y<=q.y && side<0) --n;
    }
    return n;
}
void check_nesting(const Solid& g,const Field& v) {
    const Chart chart(v,v.c);
    std::vector<std::vector<P>> rings;
    for (auto& loop:v.loops) {
        auto& ring=rings.emplace_back();
        for (int id:loop) {
            const Curve& c=g.edges[std::size_t(std::abs(id)-1)].curve;
            const int n=c.g==1?int(c.p.size())-1:8*int(c.p.size());
            for (int i=0;i<n;++i) ring.push_back(chart.uv(c(id>0?double(i)/n:1-double(i)/n)));
        }
    }
    for (auto& ring:rings) {
        // The longest chord: a point just left of its middle lies in the face, a point just right of it does not.
        std::size_t best=0;
        double length=0;
        for (std::size_t i=0;i<ring.size();++i) if (const double l=norm(ring[(i+1)%ring.size()]-ring[i]);l>length) { length=l; best=i; }
        const P a=ring[best],b=ring[(best+1)%ring.size()],m=(a+b)/2,left=P{a.y-b.y,b.x-a.x,0}*1e-6;
        if (winding(rings,m+left)!=1 || winding(rings,m-left)!=0)
            refuse("a face is turned inside out, or one of its holes lies outside it",v.c);
    }
}
}

void check_loops(const Solid& g) {
    double size=1;
    for (P p:g.points) size=std::max(size,norm(p-g.points.front()));
    const double near=1e-7*size;
    std::vector<std::vector<Piece>> pieces(g.edges.size());
    std::vector<Box> box(g.edges.size());
    for (std::size_t i=0;i<g.edges.size();++i) {
        pieces[i]=spans(g.edges[i].curve);
        for (auto& x:pieces[i]) box[i].take(x.box);
    }
    for (auto& v:g.fields) {
        std::vector<std::size_t> own;
        for (auto& loop:v.loops) for (int id:loop) own.push_back(std::size_t(std::abs(id)-1));
        std::stable_sort(own.begin(),own.end());
        own.erase(std::unique(own.begin(),own.end()),own.end());
        for (std::size_t x=0;x<own.size();++x) for (std::size_t y=x+1;y<own.size();++y) {
            const std::size_t i=own[x],j=own[y];
            if (!box_tree::touches(box[i],box[j],0)) continue;
            const auto &e=g.edges[i],&f=g.edges[j];
            std::vector<P> common;
            for (Id a:{e.a,e.b}) if (a==f.a || a==f.b) common.push_back(g.points[a]);
            const double r=std::max(10*near,1e-3*std::min(norm(box[i].hi-box[i].lo),norm(box[j].hi-box[j].lo)));
            P at;
            for (auto& a:pieces[i]) for (auto& b:pieces[j]) if (meet(a,b,common,r,near,at)) refuse("two edges of a face cross or touch",at);
        }
        if (!v.patch.gu && v.radius==0) check_nesting(g,v);
    }
}
}
