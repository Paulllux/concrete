// The areas that lines enclose in the plane. Every line gives two half-edges; a walk that turns as far to the left as it can at
// every node goes round one area, on its left hand (de Berg et al., Computational Geometry, ch. 2: the doubly-connected edge
// list). A walk that runs clockwise is the inner border of the area around that part of the graph.
#include "concrete_areas.h"
#include "core/libm.h"
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <map>

namespace concrete::areas {
namespace {
namespace dmath=wkern::dmath;
D2 minus(D2 a,D2 b) { return {a[0]-b[0],a[1]-b[1]}; }
double cross(D2 a,D2 b) { return a[0]*b[1]-a[1]*b[0]; }
double size(D2 a) { return dmath::hypot(a[0],a[1]); }

double distance(D2 q,const std::vector<D2>& line) {
    double least=1e300;
    for (std::size_t i=0;i+1<line.size();++i) {
        const D2 d=minus(line[i+1],line[i]),r=minus(q,line[i]);
        const double l=d[0]*d[0]+d[1]*d[1],f=l>0?std::clamp((r[0]*d[0]+r[1]*d[1])/l,0.,1.):0;
        least=std::min(least,size({r[0]-f*d[0],r[1]-f*d[1]}));
    }
    return least;
}
double reach(const std::vector<D2>& line,D2 from) {
    double r=0;
    for (auto& q:line) r=std::max(r,size(minus(q,from)));
    return r;
}
double area(const std::vector<D2>& ring) {
    double a=0;
    for (std::size_t i=0;i<ring.size();++i) a+=cross(minus(ring[i],ring[0]),minus(ring[(i+1)%ring.size()],ring[0]));
    return a/2;
}
bool inside(D2 q,const std::vector<D2>& ring) {
    bool in=false;
    for (std::size_t i=0,j=ring.size()-1;i<ring.size();j=i++)
        if ((ring[i][1]>q[1])!=(ring[j][1]>q[1]) &&
            q[0]<ring[i][0]+(ring[j][0]-ring[i][0])*(q[1]-ring[i][1])/(ring[j][1]-ring[i][1])) in=!in;
    return in;
}
// The middle of the widest stretch that some horizontal lines have inside the loops, measured against the height as well.
D2 middle(const std::vector<std::vector<D2>>& loops) {
    std::vector<double> heights;
    for (auto& l:loops) for (auto& q:l) heights.push_back(q[1]);
    std::sort(heights.begin(),heights.end());
    struct Band { double height,y; };
    std::vector<Band> bands;
    for (std::size_t i=0;i+1<heights.size();++i) if (heights[i+1]>heights[i]) bands.push_back({heights[i+1]-heights[i],(heights[i]+heights[i+1])/2});
    std::stable_sort(bands.begin(),bands.end(),[](const Band& a,const Band& b) { return a.height>b.height; });
    if (bands.size()>12) bands.resize(12);
    D2 best{};
    double most=-1;
    for (auto& b:bands) {
        std::vector<double> x;
        for (auto& l:loops) for (std::size_t i=0,j=l.size()-1;i<l.size();j=i++)
            if ((l[i][1]>b.y)!=(l[j][1]>b.y)) x.push_back(l[i][0]+(l[j][0]-l[i][0])*(b.y-l[i][1])/(l[j][1]-l[i][1]));
        std::sort(x.begin(),x.end());
        for (std::size_t i=0;i+1<x.size();i+=2)
            if (const double w=std::min(x[i+1]-x[i],b.height);w>most) { most=w; best={(x[i]+x[i+1])/2,b.y}; }
    }
    return best;
}
} // namespace

std::vector<Area> enclosed(std::vector<std::vector<D2>> lines,double same) {
    // The nodes: ends within `same` of each other are one.
    std::vector<D2> node;
    std::map<std::array<long long,2>,int> grid;
    auto node_of=[&](D2 q) {
        const long long x=std::llround(q[0]/same),y=std::llround(q[1]/same);
        for (long long i=-1;i<=1;++i) for (long long j=-1;j<=1;++j)
            if (auto it=grid.find({x+i,y+j});it!=grid.end()) return it->second;
        node.push_back(q);
        return grid[{x,y}]=int(node.size())-1;
    };
    struct Line { int from,to; std::vector<D2> p; };
    std::vector<Line> all;
    std::map<std::array<int,2>,std::vector<int>> between;
    for (auto& p:lines) {
        if (p.size()<2 || reach(p,p[0])<=2*same) continue;
        Line l{node_of(p.front()),node_of(p.back()),std::move(p)};
        l.p.front()=node[std::size_t(l.from)]; l.p.back()=node[std::size_t(l.to)];
        auto& others=between[{std::min(l.from,l.to),std::max(l.from,l.to)}];
        bool twice=false;
        for (int o:others) {
            double most=0;
            for (std::size_t i=0;i+1<l.p.size();++i) {
                const D2 m{(l.p[i][0]+l.p[i+1][0])/2,(l.p[i][1]+l.p[i+1][1])/2};
                most=std::max(most,distance(m,all[std::size_t(o)].p));
            }
            twice=twice || most<=.05; // twice the chord of the samples
        }
        if (twice) continue;
        others.push_back(int(all.size()));
        all.push_back(std::move(l));
    }
    // Half-edge 2 i runs along line i, 2 i + 1 against it. Round a node they are sorted by where they cross a small circle, so
    // that lines with a common tangent come in the right order too.
    auto start=[&](int h) { const auto& l=all[std::size_t(h/2)]; return h%2?l.to:l.from; };
    std::vector<std::vector<int>> out(node.size());
    for (int h=0;h<int(2*all.size());++h) out[std::size_t(start(h))].push_back(h);
    std::vector<int> next(2*all.size());
    for (std::size_t n=0;n<node.size();++n) {
        double r=1e300;
        for (int h:out[n]) r=std::min(r,reach(all[std::size_t(h/2)].p,node[n])/4);
        std::vector<std::pair<double,int>> round;
        for (int h:out[n]) {
            const auto& p=all[std::size_t(h/2)].p;
            const std::size_t m=p.size();
            auto at=[&](std::size_t i) { return minus(h%2?p[m-1-i]:p[i],node[n]); };
            std::size_t i=1;
            while (i+1<m && size(at(i))<r) ++i;
            const D2 a=at(i-1),b=at(i);
            double lo=0,hi=1;
            for (int k=0;k<50;++k) { const double f=(lo+hi)/2; (size({a[0]+f*(b[0]-a[0]),a[1]+f*(b[1]-a[1])})<r?lo:hi)=f; }
            round.push_back({dmath::atan2(a[1]+hi*(b[1]-a[1]),a[0]+hi*(b[0]-a[0])),h});
        }
        std::sort(round.begin(),round.end());
        for (std::size_t k=0;k<round.size();++k) // coming in along the twin of k: go out by the one clockwise from it
            next[std::size_t(round[k].second^1)]=round[(k+round.size()-1)%round.size()].second;
    }
    struct Ring { std::vector<D2> p; double area; int part; };
    std::vector<Ring> rings;
    std::vector<int> part(node.size(),-1);
    for (std::size_t n=0,parts=0;n<node.size();++n) if (part[n]<0) {
        std::vector<std::size_t> todo{n};
        part[n]=int(parts);
        while (!todo.empty()) {
            const std::size_t k=todo.back();
            todo.pop_back();
            for (int h:out[k]) if (const auto to=std::size_t(start(h^1));part[to]<0) { part[to]=int(parts); todo.push_back(to); }
        }
        ++parts;
    }
    std::vector<char> done(next.size());
    for (std::size_t h=0;h<next.size();++h) if (!done[h]) {
        Ring r{{},0,part[std::size_t(start(int(h)))]};
        for (std::size_t g=h;!done[g];g=std::size_t(next[g])) {
            done[g]=1;
            const auto& p=all[g/2].p;
            if (g%2) r.p.insert(r.p.end(),p.rbegin(),p.rend()-1);
            else r.p.insert(r.p.end(),p.begin(),p.end()-1);
        }
        r.area=area(r.p);
        rings.push_back(std::move(r));
    }
    std::vector<Area> found;
    std::vector<std::size_t> ring_of;
    for (std::size_t i=0;i<rings.size();++i) if (rings[i].area>same) { found.push_back({{rings[i].p},{}}); ring_of.push_back(i); }
    for (auto& r:rings) if (r.area<-same) {
        std::size_t around=found.size();
        for (std::size_t i=0;i<found.size();++i) {
            const auto& o=rings[ring_of[i]];
            if (o.part!=r.part && (around==found.size() || o.area<rings[ring_of[around]].area) && inside(r.p[0],o.p)) around=i;
        }
        if (around<found.size()) found[around].loops.push_back(r.p);
    }
    for (auto& a:found) a.inside=middle(a.loops);
    return found;
}
} // namespace concrete::areas
