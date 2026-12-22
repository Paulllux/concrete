// Allplan parity: between a mesh (Polyhedron3D) and the exact B-rep (BRep3D).
//   polyhedron:      the display mesh with shared vertices; a planar face without holes stays one polygon.
//   from_polyhedron: neighbors in the same plane become one face; the boundary between two faces is one edge
//                    per straight piece (points without a kink drop out); the solid is exactly the
//                    polyhedron (no approximation).
#include "concrete_parity.h"
#include <algorithm>
#include <cmath>
#include <map>
#include <set>

namespace concrete {
using namespace parity;

Polyhedron polyhedron(const Solid& l) {
    require(!l.empty(),"polyhedron: empty solid");
    require(!is_open(l),"polyhedron: open sheet solid");
    const auto& g=shape(l,"polyhedron");
    // The kernel's closed mesh (as for STL and the measurement): shared edge samples, watertight.
    const wkern::Mesh mesh=capture("polyhedron",[&]{ return nurbs::triangulate(g); });
    Polyhedron v;
    std::map<std::array<double,3>,int> ordinal;
    std::vector<int> to(mesh.samples.size());
    for (std::size_t i=0;i<to.size();++i) {
        auto [it,created]=ordinal.try_emplace(mesh.samples[i],int(v.points.size()));
        if (created) v.points.push_back({mesh.samples[i][0]*1e-3,mesh.samples[i][1]*1e-3,mesh.samples[i][2]*1e-3}); // net in µm
        to[i]=it->second;
    }
    std::vector<std::array<int,3>> three;
    for (auto& d:mesh.triangles) {
        const std::array<int,3> x{to[d[0]],to[d[1]],to[d[2]]};
        if (x[0]!=x[1] && x[1]!=x[2] && x[2]!=x[0]) three.push_back(x);
    }
    // Adjacent triangles in the same plane become one polygon (when their boundary is one loop).
    double scale=0;
    for (auto& p:v.points) scale=std::max(scale,length(min(p,v.points.front())));
    const double tol=1e-12*std::max(1.,scale);
    const std::size_t nd=three.size();
    std::vector<P> n(nd);
    std::vector<double> h(nd);
    std::map<std::pair<int,int>,std::size_t> side;
    for (std::size_t t=0;t<nd;++t) {
        const P a=v.points[std::size_t(three[t][0])],b=v.points[std::size_t(three[t][1])],c=v.points[std::size_t(three[t][2])];
        const P x=uitp(min(b,a),min(c,a));
        const double lx=length(x);
        n[t]=lx>0?mul(x,1/lx):x;
        h[t]=inp(n[t],a);
        for (int k=0;k<3;++k) side[{three[t][std::size_t(k)],three[t][std::size_t((k+1)%3)]}]=t;
    }
    for (auto& [e,t]:side) require(side.count({e.second,e.first})==1,"polyhedron: mesh not closed");
    std::vector<std::size_t> gb(nd);
    for (std::size_t t=0;t<nd;++t) gb[t]=t;
    auto locate=[&](std::size_t i){ while (gb[i]!=i) i=gb[i]=gb[gb[i]]; return i; };
    for (auto& [e,t]:side) {
        const std::size_t u=side.at({e.second,e.first});
        if (length(min(n[t],n[u]))<=1e-12 && std::abs(h[t]-h[u])<=tol) {
            const auto a=locate(t),b=locate(u);
            if (a!=b) gb[std::max(a,b)]=std::min(a,b);
        }
    }
    std::map<std::size_t,std::vector<std::size_t>> region;
    for (std::size_t t=0;t<nd;++t) region[locate(t)].push_back(t);
    for (auto& [w,ts]:region) {
        std::map<int,int> next;
        bool ok=true;
        for (auto t:ts) for (int k=0;k<3;++k) {
            const int a=three[t][std::size_t(k)],b=three[t][std::size_t((k+1)%3)];
            if (locate(side.at({b,a}))==w) continue;
            if (next.count(a)) ok=false;
            next[a]=b;
        }
        if (ok && ts.size()>1) {
            std::vector<int> loop{next.begin()->first};
            while (loop.size()<=next.size()) {
                const int x=next[loop.back()];
                if (x==loop.front()) break;
                loop.push_back(x);
            }
            if (loop.size()==next.size()) { v.faces.push_back(loop); continue; }
        }
        for (auto t:ts) v.faces.push_back({three[t][0],three[t][1],three[t][2]});
    }
    return v;
}

Solid from_polyhedron(const Polyhedron& v) {
    require(v.points.size()>=4 && v.faces.size()>=4,"from polyhedron: too few points or faces");
    return capture("from polyhedron",[&]{
        const int np_=int(v.points.size());
        double scale=0;
        for (auto& p:v.points) for (auto& q:{v.points.front()}) scale=std::max(scale,length(min(p,q)));
        require(scale>0,"from polyhedron: all points equal");
        const double tol=1e-9*scale;
        // Normal (Newell) and planarity per polygon.
        const std::size_t nf=v.faces.size();
        std::vector<P> n(nf);
        std::vector<double> h(nf);
        std::map<std::pair<int,int>,std::size_t> edge; // oriented edge -> face
        for (std::size_t f=0;f<nf;++f) {
            const auto& r=v.faces[f];
            require(r.size()>=3,"from polyhedron: face with fewer than three points");
            P s{};
            for (std::size_t i=0;i<r.size();++i) {
                require(r[i]>=0 && r[i]<np_,"from polyhedron: unknown point");
                const P a=v.points[std::size_t(r[i])],b=v.points[std::size_t(r[(i+1)%r.size()])];
                s=plus(s,uitp(a,b));
                require(edge.emplace(std::pair<int,int>{r[i],r[(i+1)%r.size()]},f).second,"from polyhedron: edge twice in the same direction (not oriented or not a manifold)");
            }
            n[f]=unit(s,"from polyhedron (face without area)");
            h[f]=inp(n[f],v.points[std::size_t(r[0])]);
            for (int i:r) require(std::abs(inp(n[f],v.points[std::size_t(i)])-h[f])<=tol,"from polyhedron: face not planar");
        }
        for (auto& [e,f]:edge) require(edge.count({e.second,e.first})==1,"from polyhedron: mesh not closed");
        // Regions: neighbors in the same plane.
        std::vector<std::size_t> gb(nf);
        for (std::size_t f=0;f<nf;++f) gb[f]=f;
        auto locate=[&](std::size_t i){ while (gb[i]!=i) i=gb[i]=gb[gb[i]]; return i; };
        for (auto& [e,f]:edge) {
            const std::size_t g=edge.at({e.second,e.first});
            if (length(min(n[f],n[g]))<=1e-12 && std::abs(h[f]-h[g])<=tol) {
                const auto a=locate(f),b=locate(g);
                if (a!=b) gb[std::max(a,b)]=std::min(a,b);
            }
        }
        // Boundary edges (between two regions) and the regions around every point.
        std::map<int,std::set<std::size_t>> round;
        std::map<int,std::vector<std::pair<int,int>>> out; // point -> outgoing boundary edges
        std::vector<std::pair<int,int>> bound;
        for (auto& [e,f]:edge) {
            round[e.first].insert(locate(f));
            if (locate(f)!=locate(edge.at({e.second,e.first}))) { bound.push_back(e); out[e.first].push_back(e); }
        }
        auto kink=[&](int p) { return round[p].size()!=2 || out[p].size()!=2; };
        // Chains: boundary edges between kink points with the same pair of regions; straight pieces together.
        auto pairing=[&](std::pair<int,int> e){ return std::pair<std::size_t,std::size_t>{locate(edge.at(e)),locate(edge.at({e.second,e.first}))}; };
        std::map<std::pair<int,int>,std::vector<int>> chain; // first oriented edge -> points
        std::set<std::pair<int,int>> handled;
        auto follow=[&](std::pair<int,int> e) {
            std::vector<int> pt{e.first};
            const auto pr=pairing(e);
            while (true) {
                handled.insert(e);
                pt.push_back(e.second);
                if (kink(e.second) || e.second==pt.front()) break;
                std::pair<int,int> nx{-1,-1};
                for (auto& x:out[e.second]) if (pairing(x)==pr) nx=x;
                require(nx.first>=0,"from polyhedron: boundary without continuation");
                e=nx;
            }
            return pt;
        };
        for (auto& e:bound) if (!handled.count(e) && kink(e.first)) chain[e]=follow(e);
        // Closed without a kink: begin at the corner with the smallest number (the same in both directions).
        for (auto& e:bound) if (!handled.count(e)) {
            auto pt=follow(e);
            pt.pop_back();
            const std::size_t m=pt.size();
            std::size_t s=m;
            for (std::size_t i=0;i<m;++i) {
                const P a=v.points[std::size_t(pt[(i+m-1)%m])],b=v.points[std::size_t(pt[i])],c=v.points[std::size_t(pt[(i+1)%m])];
                const bool angle=length(uitp(min(b,a),min(c,b)))>1e-12*length(min(b,a))*length(min(c,b));
                if (angle && (s==m || pt[i]<pt[s])) s=i;
            }
            require(s<m,"from polyhedron: closed boundary without a corner");
            std::rotate(pt.begin(),pt.begin()+std::ptrdiff_t(s),pt.end());
            pt.push_back(pt.front());
            chain[{pt[0],pt[1]}]=pt;
        }
        // Straight pieces: only the points where the direction changes (same choice for both directions).
        auto straight=[&](const std::vector<int>& pt) {
            std::vector<int> r{pt.front()};
            for (std::size_t i=1;i+1<pt.size();++i) {
                const P a=v.points[std::size_t(r.back())],b=v.points[std::size_t(pt[i])],c=v.points[std::size_t(pt[i+1])];
                const P x=uitp(min(b,a),min(c,b));
                if (length(x)>1e-12*length(min(b,a))*length(min(c,b))) r.push_back(pt[i]);
            }
            r.push_back(pt.back());
            return r;
        };
        std::map<std::pair<int,int>,std::vector<int>> pieces;
        for (auto& [e,pt]:chain) {
            const std::pair<int,int> back{pt[pt.size()-1],pt[pt.size()-2]};
            auto it=pieces.find(back);
            if (it!=pieces.end()) { auto r=it->second; std::reverse(r.begin(),r.end()); pieces[e]=r; }
            else pieces[e]=straight(pt);
        }
        // Per region the loops of chains.
        std::map<std::size_t,std::vector<std::pair<int,int>>> per_region;
        for (auto& [e,pt]:chain) per_region[pairing(e).first].push_back(e);
        nurbs::Solid g;
        for (auto& [region,chains]:per_region) {
            std::multimap<int,std::pair<int,int>> begin;
            for (auto& e:chains) begin.emplace(e.first,e);
            std::set<std::pair<int,int>> done;
            std::vector<nurbs::Loop> loops;
            std::vector<double> area;
            for (auto& e0:chains) if (!done.count(e0)) {
                nurbs::Loop loop;
                std::vector<P> poly;
                auto e=e0;
                while (true) {
                    done.insert(e);
                    const auto& pt=pieces.at(e);
                    for (std::size_t i=0;i+1<pt.size();++i) {
                        loop.push_back(nurbs::line(np(v.points[std::size_t(pt[i])]),np(v.points[std::size_t(pt[i+1])])));
                        poly.push_back(v.points[std::size_t(pt[i])]);
                    }
                    const int end=chain.at(e).back();
                    if (end==e0.first) break;
                    auto [a,b]=begin.equal_range(end);
                    require(std::distance(a,b)==1,"from polyhedron: region touches itself in a point");
                    e=a->second;
                    require(!done.count(e),"from polyhedron: loop does not close");
                }
                P s{};
                for (std::size_t i=0;i<poly.size();++i) s=plus(s,uitp(poly[i],poly[(i+1)%poly.size()]));
                area.push_back(inp(s,n[region]));
                loops.push_back(std::move(loop));
            }
            std::size_t outer=0;
            for (std::size_t i=0;i<loops.size();++i) if (area[i]>area[outer]) outer=i;
            require(area[outer]>0,"from polyhedron: region without outer boundary");
            std::vector<nurbs::Loop> holes;
            for (std::size_t i=0;i<loops.size();++i) if (i!=outer) {
                require(area[i]<0,"from polyhedron: region with two outer boundaries");
                holes.push_back(loops[i]);
            }
            g.face(loops[outer],holes);
        }
        require(directed_volume(g)>0,"from polyhedron: faces oriented inward");
        return free_solid(std::move(g));
    });
}

} // namespace concrete
