// Neighbouring faces on one surface as one face (see offset/openings.h).
#include "offset/openings.h"
#include "core/types.h"
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <map>
#include <utility>
#include <vector>
#include "core/libm.h"

namespace wkern::noffset {
using rolling_ball::Hull;
using rolling_ball::Surface;
using free11::P;
using free11::dot;
using free11::cross;
using free11::norm;

bool same_carrier(const Surface& a,const Surface& b,double tol) {
    if (a.kind!=b.kind || a.kind==Surface::spline) return false;
    const P d=b.o-a.o;
    if (a.kind==Surface::sphere) return norm(d)<=tol && std::abs(a.r-b.r)<=tol;
    if (!(norm(cross(a.z,b.z))<=1e-9)) return false;
    const double height=dot(d,a.z);
    if (a.kind==Surface::plane) return std::abs(height)<=tol;
    if (!(norm(d-a.z*height)<=tol)) return false;
    if (a.kind==Surface::torus) return std::abs(height)<=tol && std::abs(a.r-b.r)<=tol && std::abs(a.R-b.R)<=tol;
    if (a.kind==Surface::cylinder) return std::abs(a.r-b.r)<=tol;
    const double turn=dot(a.z,b.z)>0?1:-1;
    return std::abs(a.angle-turn*b.angle)<=1e-9 && std::abs(a.r+height*dmath::tan(a.angle)-b.r)<=tol;
}

// The loops go on past a removed edge along the loop on its other side.
Hull joined(const Hull& r,Join join,std::vector<int>& face,const std::vector<char>& with) {
    const std::size_t nf=r.faces.size(),ne=r.edges.size();
    std::vector<std::array<int,2>> at(ne,{-1,-1});
    std::vector<int> group(nf),after(2*ne+1,0); // after: the next edge in the loop, per edge number shifted by ne
    auto place=[&](int id) { return std::size_t(id+int(ne)); };
    for (std::size_t f=0;f<nf;++f) {
        group[f]=int(f);
        for (auto& l:r.faces[f].loops) for (std::size_t i=0;i<l.size();++i) {
            at[std::size_t(std::abs(l[i])-1)][l[i]>0?0:1]=int(f);
            after[place(l[i])]=l[(i+1)%l.size()];
        }
    }
    auto root=[&](int f) { while (group[std::size_t(f)]!=f) f=group[std::size_t(f)]; return f; };
    const double tol=1e-9*std::max(1.,r.size());
    std::vector<char> seam(ne,0);
    for (std::size_t e=0;e<ne;++e) {
        const auto [a,b]=at[e];
        if (a<0 || b<0) continue;
        const auto &x=r.faces[std::size_t(a)],&y=r.faces[std::size_t(b)];
        P n,m;
        const P q=r.edges[e].k(.5);
        x.d.foot(q,n,q); y.d.foot(q,m,q);
        const bool straight=x.d.kind==Surface::plane || x.d.kind==Surface::cylinder || x.d.kind==Surface::cone;
        seam[e]=(join==Join::all || (join==Join::straight && straight)) && same_carrier(x.d,y.d,tol) && dot(n,m)*(x.sense==y.sense?1:-1)>0;
    }
    for (std::size_t e=0;e<ne;++e) if (seam[e]) group[std::size_t(root(at[e][0]))]=root(at[e][1]);
    std::vector<int> own(nf),left(nf,0); // the group of a face, and per group the edges that stay
    for (std::size_t f=0;f<nf;++f) own[f]=root(int(f));
    if (!with.empty()) {
        std::vector<char> wanted(nf,0);
        for (std::size_t f=0;f<nf;++f) if (with[f]) wanted[std::size_t(own[f])]=1;
        for (std::size_t e=0;e<ne;++e) if (seam[e] && !wanted[std::size_t(own[std::size_t(at[e][0])])]) seam[e]=0;
        for (std::size_t f=0;f<nf;++f) if (!wanted[std::size_t(own[f])]) own[f]=int(f);
    }
    for (std::size_t e=0;e<ne;++e) if (!seam[e]) for (int f:at[e]) if (f>=0) ++left[std::size_t(own[std::size_t(f)])];
    for (std::size_t e=0;e<ne;++e) if (seam[e] && !left[std::size_t(own[std::size_t(at[e][0])])]) seam[e]=0;
    Hull out=r;
    out.faces.clear();
    face.assign(nf,-1);
    std::vector<char> done(2*ne+1,0);
    std::vector<int> number(nf,-1);
    for (std::size_t f=0;f<nf;++f) {
        const std::size_t g=left[std::size_t(own[f])]?std::size_t(own[f]):f;
        if (number[g]<0) { number[g]=int(out.faces.size()); out.faces.push_back({r.faces[f].d,r.faces[f].sense,{}}); }
        face[f]=number[g];
        for (auto& l:r.faces[f].loops) for (int id:l) {
            if (seam[std::size_t(std::abs(id)-1)] || done[place(id)]) continue;
            std::vector<int> loop;
            for (int x=id;!done[place(x)];) {
                done[place(x)]=1;
                loop.push_back(x);
                x=after[place(x)];
                while (seam[std::size_t(std::abs(x)-1)]) x=after[place(-x)];
            }
            out.faces[std::size_t(number[g])].loops.push_back(std::move(loop));
        }
    }
    std::vector<int> kept(ne,0);
    out.edges.clear();
    for (std::size_t e=0;e<ne;++e) if (!seam[e]) { out.edges.push_back(r.edges[e]); kept[e]=int(out.edges.size()); }
    for (auto& f:out.faces) for (auto& l:f.loops) for (int& id:l) id=(id>0?1:-1)*kept[std::size_t(std::abs(id)-1)];
    return out;
}

Hull hull_of(const Hull& r,std::vector<rolling_ball::Face> faces,const char* what) {
    Hull u;
    u.deviation=r.deviation;
    u.parts=r.parts;
    std::map<int,int> edge_new,point_new;
    auto point=[&](int i) {
        const auto [it,created]=point_new.try_emplace(i,int(u.points.size()));
        if (created) u.points.push_back(r.points[std::size_t(i)]);
        return it->second;
    };
    std::vector<int> times,sense;
    for (auto& w:faces) {
        for (auto& l:w.loops) for (int& id:l) {
            const int e=std::abs(id);
            auto it=edge_new.find(e);
            if (it==edge_new.end()) {
                const auto& k=r.edges[std::size_t(e-1)];
                const int a=point(k.a),b=point(k.b);
                u.edges.push_back({a,b,k.k});
                times.push_back(0); sense.push_back(0);
                it=edge_new.emplace(e,int(u.edges.size())).first;
            }
            ++times[std::size_t(it->second-1)];
            sense[std::size_t(it->second-1)]+=id>0?1:-1;
            id=id>0?it->second:-it->second;
        }
        u.faces.push_back(std::move(w));
    }
    if (what) for (std::size_t e=0;e<u.edges.size();++e) require(times[e]==2 && sense[e]==0,what);
    return u;
}
}
