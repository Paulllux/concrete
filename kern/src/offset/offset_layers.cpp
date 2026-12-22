// A hull as a 2.5D solid: the axis, the heights of the caps and per layer the planar region from the sections
// of the walls.
#include "offset/offset_internal.h"
#include "core/types.h"
#include <algorithm>
#include <cmath>
#include "core/libm.h"

namespace wkern::noffset {
namespace {
P unit(P a) { double l=free11::norm(a); require(l>0,"offset: zero direction"); return a/l; }
}

int low_on(const Layers& L,double z,int side,double tol) {
    for (std::size_t i=0;i<L.layers.size();++i) {
        const auto& l=L.layers[i];
        if (z>l.z0+tol && z<l.z1-tol) return int(i);
        if (std::abs(z-l.z0)<=tol && side>=0) return int(i);
        if (std::abs(z-l.z1)<=tol && side<0) return int(i);
    }
    return -1;
}

Layers layers_from(const Hull& r,const P* axis) {
    Layers L;
    L.size=std::max(1.,r.size());
    const double tol=1e-9*L.size;
    using free11::dot;
    // The axis: the normal of a planar face to which every face is perpendicular or parallel; with several
    // choices the one with the fewest cap heights (the fewest layers), on a tie the last coordinate axis.
    bool found=false;
    std::size_t least=0;
    auto heights=[&](P n) {
        std::vector<double> z;
        for (auto& v:r.faces) if (v.d.kind==Surface::plane && std::abs(dot(unit(v.d.z),n))>.5) z.push_back(dot(v.d.o,n));
        std::stable_sort(z.begin(),z.end());
        std::size_t k=0;
        for (std::size_t i=0;i<z.size();++i) if (!i || z[i]-z[i-1]>tol) ++k;
        return k;
    };
    for (auto& v:r.faces) {
        if (v.d.kind!=Surface::plane) continue;
        P n=unit(v.d.z);
        double m=std::max({std::abs(n.x),std::abs(n.y),std::abs(n.z)});
        if ((std::abs(n.x)==m && n.x<0) || (std::abs(n.y)==m && std::abs(n.x)<m && n.y<0) ||
            (std::abs(n.z)==m && std::abs(n.x)<m && std::abs(n.y)<m && n.z<0)) n=n*-1.;
        if (axis && std::abs(dot(n,*axis))<1-1e-12) continue;
        bool ok=true;
        for (auto& w:r.faces) {
            double c=std::abs(dot(unit(w.d.z),n));
            if (w.d.kind==Surface::plane) ok=ok && (c>1-1e-12 || c<1e-12);
            else if (w.d.kind==Surface::cylinder) ok=ok && c>1-1e-12;
            else ok=false;
        }
        if (!ok) continue;
        std::size_t k=heights(n);
        if (!found || k<least || (k==least && 4*std::abs(n.z)+2*std::abs(n.y)+std::abs(n.x)>4*std::abs(L.a.z)+2*std::abs(L.a.y)+std::abs(L.a.x)+1e-12)) {
            L.a=n; least=k; found=true;
        }
    }
    if (!found)
        throw Unsupported("offset: solid not 2.5D (every face must be perpendicular or parallel to one axis, "
                              "with only planar and cylindrical walls); offset of a general B-rep not supported yet");
    P x{1,0,0};
    if (std::abs(L.a.x)>=std::abs(L.a.y) && std::abs(L.a.x)>=std::abs(L.a.z)) x={0,1,0};
    L.e1=unit(x-L.a*dot(x,L.a));
    L.e2=free11::cross(L.a,L.e1);
    // Heights of the caps.
    std::vector<double> z;
    for (auto& v:r.faces) if (v.d.kind==Surface::plane && std::abs(dot(unit(v.d.z),L.a))>.5) z.push_back(L.height(v.d.o));
    std::stable_sort(z.begin(),z.end());
    std::vector<double> h;
    for (double t:z) if (h.empty() || t-h.back()>tol) h.push_back(t);
    require(h.size()>=2,"offset: solid without two caps");
    for (std::size_t i=0;i+1<h.size();++i) {
        const double mid=(h[i]+h[i+1])/2;
        std::vector<El> el;
        for (std::size_t f=0;f<r.faces.size();++f) {
            const auto& v=r.faces[f];
            if (v.d.kind==Surface::plane && std::abs(dot(unit(v.d.z),L.a))>.5) continue;
            const bool cyl=v.d.kind==Surface::cylinder;
            P nuit=unit(v.d.z)*(v.sense?1.:-1.);
            P tau=free11::cross(L.a,nuit);
            Q c=L.two(v.d.o);
            struct Kr { double t; bool op; Q q; };
            std::vector<Kr> kr;
            for (auto& loop:v.loops) for (int id:loop) {
                const auto& e=r.edges.at(std::abs(id)-1);
                P A=r.points[e.a],B=r.points[e.b];
                if (id<0) std::swap(A,B);
                double za=L.height(A),zb=L.height(B);
                if (!((za-mid)*(zb-mid)<0)) continue;
                Q qa=L.two(A),qb=L.two(B);
                require(length(qa-qb)<=tol && length(L.two(e.k(.5))-qa)<=tol,"offset: wall edge slanted to the axis");
                double t=cyl?dmath::atan2(qa.y-c.y,qa.x-c.x)*(v.sense?1.:-1.):dot(L.direction(qa),tau);
                kr.push_back({t,zb>za,qa});
            }
            if (kr.empty()) {
                // A full cylinder (two circumferential boundary loops, no upright edge) over this height.
                if (!cyl) continue;
                double lo=1e300,hi=-1e300;
                for (auto& loop:v.loops) for (int id:loop) {
                    const auto& e=r.edges.at(std::abs(id)-1);
                    for (P y:{r.points[e.a],r.points[e.b]}) { lo=std::min(lo,L.height(y)); hi=std::max(hi,L.height(y)); }
                }
                if (!(lo<mid && mid<hi)) continue;
                Q q{c.x+v.d.r,c.y};
                El e=circular_arc(c,v.d.r,q,q,v.sense?1:-1);
                e.key=(long long)f;
                el.push_back(e);
                continue;
            }
            std::stable_sort(kr.begin(),kr.end(),[](const Kr& a,const Kr& b) { return a.t<b.t; });
            const std::size_t n=kr.size();
            require(n%2==0,"offset: wall with an odd number of edges at one height");
            std::size_t s=0;
            while (s<n && kr[s].op) ++s;
            require(s<n,"offset: wall without a start at one height");
            for (std::size_t j=0;j<n;j+=2) {
                const Kr& d=kr[(s+j)%n];
                const Kr& o=kr[(s+j+1)%n];
                require(!d.op && o.op,"offset: wall with an unexpected section");
                El e;
                if (cyl) e=circular_arc(c,v.d.r,d.q,o.q,v.sense?1:-1);
                else {
                    require(cyl || ((s+j+1)%n>(s+j)%n),"offset: wall with an unexpected section");
                    e=segment(d.q,o.q);
                }
                e.key=(long long)f;
                el.push_back(e);
            }
        }
        Layer lg;
        lg.z0=h[i]; lg.z1=h[i+1];
        lg.loops=loops(el,tol);
        for (auto& l:lg.loops) {
            auto& v=lg.face.emplace_back();
            for (auto& e:l) { v.push_back(int(e.key)); }
        }
        for (auto& l:lg.loops) for (auto& e:l) e.key=-1;
        L.layers.push_back(std::move(lg));
    }
    return L;
}
}
