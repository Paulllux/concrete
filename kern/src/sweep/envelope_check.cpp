// See envelope_check.h.
#include "sweep/envelope_check.h"
#include "core/libm.h"
#include "core/threads.h"
#include "sweep/phase_clock.h"
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <functional>
#include <numeric>
#include <string>
#include <utility>
#include <vector>
#include "core/instr.h"

namespace wkern::body_sweep {
namespace {
P in(V3 v) { return {v[0],v[1],v[2]}; }
constexpr double grid_cells=2e5;                       // on the sides of the box around the swept solid: decides what the grid costs
std::string place(P p) {
    char text[100];
    std::snprintf(text,sizeof text,"(%.6g, %.6g, %.6g)",p.x,p.y,p.z);
    return text;
}
// A face as a region of the plane: its edges there, and the place and outward normal over a point of it.
struct Region {
    std::vector<std::function<V2(double)>> edge;
    std::vector<char> own;                             // per edge: here it is walked forward; its other face walks it back
    std::function<void(V2,P& x,P& normal)> at;
};
Region region(const Shell& s,const Face& face) {
    if (face.uv.empty() && face.d.type!="plane") throw Unsupported("swept solid: a face that the check does not know ("+face.d.type+")");
    Region r;
    const Face v=face.uv.empty()?charted(s,face):face;
    for (std::size_t l=0;l<v.uv.size();++l) for (std::size_t k=0;k<v.uv[l].size();++k) {
        const int place=v.uv_edge.at(l).at(k);
        r.edge.push_back(v.uv[l][k]);
        r.own.push_back(place>=0 && v.loops[l][std::size_t(place)]>0);
    }
    r.at=[v](V2 q,P& x,P& n) { V3 p; n=in(area_vector(v,q[0],q[1],p)); x=in(p); };
    return r;
}
// Points certainly inside a region: on `rows` lines of constant v the middle of the widest stretch between two edges. The edges are met exactly,
// by bisection on the edge itself: a chord of a narrow face can lie beyond its other side.
std::vector<V2> inner_points(const Region& v,int rows) {
    constexpr int n=32;
    double lo=1e300,hi=-1e300;
    std::vector<std::array<double,n+1>> height;
    for (const auto& edge:v.edge) {
        height.emplace_back();
        for (int i=0;i<=n;++i) {
            const double y=height.back()[std::size_t(i)]=edge(double(i)/n)[1];
            lo=std::min(lo,y); hi=std::max(hi,y);
        }
    }
    std::vector<V2> r;
    for (int row=0;row<rows;++row) {
        const double y=lo+(hi-lo)*(row+.5)/rows;
        std::vector<double> met;
        std::size_t k=0;
        for (const auto& edge:v.edge) {
            const auto& h=height[k++];
            for (int i=0;i<n;++i) if ((h[std::size_t(i)]>y)!=(h[std::size_t(i)+1]>y)) {
                double a=double(i)/n,b=double(i+1)/n;
                const bool up=h[std::size_t(i)]>y;
                for (int s=0;s<50;++s) { const double m=.5*(a+b); ((edge(m)[1]>y)==up?a:b)=m; }
                met.push_back(edge(.5*(a+b))[0]);
            }
        }
        if (met.empty() || met.size()%2) continue;
        std::stable_sort(met.begin(),met.end());
        std::size_t best=0;
        for (std::size_t i=2;i+1<met.size();i+=2) if (met[i+1]-met[i]>met[best+1]-met[best]) best=i;
        r.push_back({.5*(met[best]+met[best+1]),y});
    }
    return r;
}
// How often the shell goes around x: 1 inside, 0 outside. Its triangles say it, so x has to lie farther from the shell than they do.
double around(const Mesh& shell,P x) {
    const auto at=[&](Id i) { const auto& p=shell.samples[i]; return P{p[0],p[1],p[2]}*1e-3-x; };
    double sum=0;
    for (const auto& t:shell.triangles) sum+=solid_angle(at(t[0]),at(t[1]),at(t[2]));
    return sum/(4*3.14159265358979323846);
}
// The free space around the swept solid as a grid of cells. A cell is open if at no moment the solid comes
// within half a cell of its center. The free balls of two open cells beside one another touch, so all that is reached from the border of the grid
// is certainly outside. One center of every pocket of open cells that is not.
struct Grid {
    P origin;
    double cell=0;
    std::array<int,3> n{};
    std::vector<char> open;
    std::size_t at(int i,int j,int k) const { return (std::size_t(k)*std::size_t(n[1])+std::size_t(j))*std::size_t(n[0])+std::size_t(i); }
    P center(int i,int j,int k) const { return origin+P{i+.5,j+.5,k+.5}*cell; }
};
Grid free_space(const BodyCover& cover) {
    constexpr int block=16;
    Grid g;
    const auto box=cover.reach();
    const P d=box.hi-box.lo;
    g.cell=instr::sqrt(2*(d.x*d.y+d.y*d.z+d.z*d.x)/grid_cells);
    // One more block than the solid needs: the border is open.
    const auto blocks=[&](double length) { return int(length/(block*g.cell))+2; };
    const std::array<int,3> b{blocks(d.x),blocks(d.y),blocks(d.z)};
    g.n={b[0]*block,b[1]*block,b[2]*block};
    g.origin=(box.lo+box.hi)*.5-P{double(g.n[0]),double(g.n[1]),double(g.n[2])}*(.5*g.cell);
    g.open.assign(g.at(0,0,g.n[2]),0);
    threads::for_all(std::size_t(b[0]*b[1]*b[2]),[&](std::size_t q) {
        const int i0=int(q)%b[0],j0=int(q)/b[0]%b[1],k0=int(q)/b[0]/b[1];
        BodyCover::Search near;
        double met=0;                                  // the solid came too near to the cell before, so likely to this one
        // Cells i .. i+m-1 in all directions: all open, none of them, or divided.
        const auto look=[&](auto&& self,int i,int j,int k,int m)->void {
            const P c=g.origin+P{i+.5*m,j+.5*m,k+.5*m}*g.cell;
            const double far=.5*instr::sqrt(3.)*(m-1)*g.cell;               // of the centers of the cells
            if (cover.away(c,far+.5*g.cell,met)) {
                for (int z=0;z<m;++z) for (int y=0;y<m;++y) for (int x=0;x<m;++x) g.open[g.at(i+x,j+y,k+z)]=1;
                return;
            }
            if (m==1 || cover.pose(c,far-.5*g.cell,near)>=0) return;
            const int h=m/2;
            for (int z:{0,h}) for (int y:{0,h}) for (int x:{0,h}) self(self,i+x,j+y,k+z,h);
        };
        look(look,i0*block,j0*block,k0*block,block);
    });
    return g;
}
std::vector<P> pockets(Grid& g) {
    std::vector<std::array<int,3>> todo;
    const auto reach=[&](int i,int j,int k) {
        if (i<0 || j<0 || k<0 || i>=g.n[0] || j>=g.n[1] || k>=g.n[2] || !g.open[g.at(i,j,k)]) return;
        g.open[g.at(i,j,k)]=0;
        todo.push_back({i,j,k});
    };
    const auto flood=[&](int i,int j,int k) {
        reach(i,j,k);
        while (!todo.empty()) {
            const auto [x,y,z]=todo.back();
            todo.pop_back();
            reach(x-1,y,z); reach(x+1,y,z); reach(x,y-1,z); reach(x,y+1,z); reach(x,y,z-1); reach(x,y,z+1);
        }
    };
    flood(0,0,0);
    std::vector<P> r;
    for (int k=0;k<g.n[2];++k) for (int j=0;j<g.n[1];++j) for (int i=0;i<g.n[0];++i) if (g.open[g.at(i,j,k)]) {
        r.push_back(g.center(i,j,k));
        flood(i,j,k);
    }
    return r;
}
// One closed surface: then the solid is connected at every moment, and so is all it sweeps.
void in_one_piece(const ContactBody& b) {
    std::vector<int> of(b.faces.size());
    std::iota(of.begin(),of.end(),0);
    const auto find=[&](int f) { while (of[std::size_t(f)]!=f) f=of[std::size_t(f)]; return f; };
    for (const Rim& r:b.rims) if (r.side[0].face>=0 && r.side[1].face>=0) of[std::size_t(find(r.side[0].face))]=find(r.side[1].face);
    for (std::size_t f=0;f<of.size();++f) if (find(int(f))!=find(0)) throw Unsupported("swept solid: a body of several parts or with a cavity");
}
// Refuses if the solid leaves a space free inside the shell.
void no_void(const Shell& shell,const BodyCover& cover,EnvelopeCheck& r) {
    Grid g=free_space(cover);
    r.cell=g.cell;
    const auto free=pockets(g);
    r.pockets=free.size();
    if (free.empty()) return;
    std::vector<V3> places;
    for (P x:free) places.push_back({x.x,x.y,x.z});
    const Mesh m=rough_mesh(shell,places);
    for (P x:free) if (around(m,x)>.5) throw Unsupported("swept solid: the solid never comes near "+place(x)+", but the shell has no void there");
}
}

EnvelopeCheck check(const Shell& shell,const BodyEnvelope& e,int rows) {
    const PhaseClock clock("check");
    in_one_piece(e.complex().body);
    const double S=e.size(),slack=BodyEnvelope::inside*S;
    struct Seen { std::string fault; EnvelopeCheck sum; };
    std::vector<Seen> seen(shell.faces.size());
    threads::for_all(seen.size(),[&](std::size_t i) {
        const Region v=region(shell,shell.faces[i]);
        Seen& r=seen[i];
        auto points=inner_points(v,rows);
        if (points.empty()) { r.fault="face "+std::to_string(i)+" without a point inside its loops"; return; }
        const std::size_t inner=points.size();
        for (std::size_t k=0;k<v.edge.size();++k) if (v.own[k]) points.push_back(v.edge[k](.5));
        for (std::size_t q=0;q<points.size();++q) {
            P x,n;
            v.at(points[q],x,n);
            if (q>=inner && !(norm(n)>0)) continue;    // an edge through a pole
            const P outward=n/norm(n);
            const auto c=e.cover().clear(x,outward,slack);
            ++r.sum.points;
            r.sum.stops+=std::size_t(c.stops);
            r.sum.most_stops=std::max(r.sum.most_stops,std::size_t(c.stops));
            r.sum.deepest=std::min(r.sum.deepest,c.least);
            r.sum.farthest=std::max(r.sum.farthest,c.least);
            const std::string of=(q<inner?"face ":"edge of face ")+std::to_string(i)+" at "+place(x)+": ",when=" at t "+std::to_string(c.when);
            char depth[40];
            std::snprintf(depth,sizeof depth,"%.3g mm",instr::abs(c.least));
            if (c.end==BodyCover::Clear::inside) r.fault=of+"lies "+depth+" inside the solid"+when;
            else if (c.end==BodyCover::Clear::unsettled) r.fault=of+"no proof that it stays outside, nearest "+depth+when;
            else if (c.least>slack) r.fault=of+"the solid comes no nearer than "+depth+when;
            else if (q<inner) {
                // Where the solid touches the point, just outside the face must be free of it.
                const auto m=e.complex().motion(c.when);
                int near=-1;
                if (!(e.cover().distance(m.body(x+outward*(100*slack)),near)>0)) r.fault=of+"the solid lies on the outer side"+when;
            }
            if (!r.fault.empty()) return;
        }
    });
    EnvelopeCheck all;
    for (const Seen& r:seen) {
        if (!r.fault.empty()) throw Unsupported("swept solid: "+r.fault);
        all.points+=r.sum.points; all.stops+=r.sum.stops;
        all.most_stops=std::max(all.most_stops,r.sum.most_stops);
        all.deepest=std::min(all.deepest,r.sum.deepest);
        all.farthest=std::max(all.farthest,r.sum.farthest);
    }
    clock("faces");
    no_void(shell,e.cover(),all);
    clock("voids");
    return all;
}
}
