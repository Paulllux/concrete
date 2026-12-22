// Nodes where the result is not a manifold.
//
// If two solids touch at a point on the same side (a saddle point of two envelopes in a difference), the result there
// consists of wedges that touch each other only at that point. Around such a node the faces form more than one fan.
// Every fan gets a node of its own (same point), so that every shell is a closed manifold; the pieces that then meet
// only at such points become separate solids (Face::part), each its own MANIFOLD_SOLID_BREP in the STEP.
#include "sweep/sweep_body.h"
#include <algorithm>
#include <cstdlib>
#include <iostream>
#include <numeric>
#include "core/instr.h"

namespace wkern::body_sweep {
namespace {
struct Groups {
    std::vector<int> parent;
    explicit Groups(size_t n):parent(n) {std::iota(parent.begin(),parent.end(),0);}
    int find(int a) {while(parent[a]!=a) a=parent[a]=parent[parent[a]];return a;}
    void append(int a,int b) {a=find(a);b=find(b);if(a!=b) parent[std::max(a,b)]=std::min(a,b);}
};
}

// Returns the number of split nodes. A fan is a cycle of corners (a face that arrives at and leaves v) that border
// each other through the edges at v; a face that passes v twice has two corners, possibly in different fans.
int knots_loose(Shell& s,size_t first) {
    const size_t nv=s.faces.size();
    if(nv<=first) return 0;
    std::vector<std::vector<int>> use(s.edges.size());
    for(size_t f=first;f<nv;++f) for(auto& l:s.faces[f].loops) for(int k:l) use[instr::abs(k)-1].push_back(int(f-first));
    auto head=[&](int id){const auto& e=s.edges[instr::abs(id)-1];return id>0?e.b:e.a;};
    // corners per node: (arriving edge id, leaving edge id), oriented in the face
    struct Angle {int in,out;};
    std::vector<std::vector<Angle>> angles(s.points.size());
    for(size_t f=first;f<nv;++f) for(auto& l:s.faces[f].loops) for(size_t k=0;k<l.size();++k) {
        const int in=l[k],out=l[(k+1)%l.size()];
        angles[head(in)].push_back({in,out});
    }
    int split_parts=0;
    std::vector<int> marked;   // arriving edges of corners at a split node
    const size_t np=s.points.size();
    for(size_t v=0;v<np;++v) {
        const auto& h=angles[v];
        if(h.size()<4) continue;
        // corners i and j belong to the same fan if the leaving edge of i is the arriving edge of j (opposite
        // orientation: the neighboring face)
        Groups g(h.size());
        for(size_t i=0;i<h.size();++i) for(size_t j=0;j<h.size();++j)
            if(h[i].out==-h[j].in) g.append(int(i),int(j));
        std::vector<int> kinds;
        for(size_t i=0;i<h.size();++i) kinds.push_back(g.find(int(i)));
        std::vector<int> loose=kinds;
        std::stable_sort(loose.begin(),loose.end());
        loose.erase(std::unique(loose.begin(),loose.end()),loose.end());
        if(loose.size()<2) continue;
        for(size_t i=0;i<h.size();++i) if(kinds[i]==loose[0]) marked.push_back(h[i].in);
        for(size_t w=1;w<loose.size();++w) {
            const int created=int(s.points.size());
            s.points.push_back(s.points[v]);
            for(size_t i=0;i<h.size();++i) {
                if(kinds[i]!=loose[w]) continue;
                marked.push_back(h[i].in);
                for(int id:{h[i].in,h[i].out}) {
                    auto& e=s.edges[instr::abs(id)-1];
                    if(e.a==e.b) continue;
                    if(e.a==int(v)) e.a=created;
                    if(e.b==int(v)) e.b=created;
                }
            }
            ++split_parts;
        }
    }
    if(!split_parts) return 0;
    for(size_t f=first;f<nv;++f) for(auto& l:s.faces[f].loops) for(int k:l)
        if(std::find(marked.begin(),marked.end(),k)!=marked.end()) s.faces[f].pinch=true;
    // connected pieces: faces connected by edges
    Groups g(nv-first);
    for(size_t r=0;r<s.edges.size();++r) for(size_t i=1;i<use[r].size();++i) g.append(use[r][0],use[r][i]);
    std::vector<int> ordinal(nv-first,-1);
    int pieces=0;
    const int base=s.faces[first].part;
    for(size_t f=0;f<nv-first;++f) {
        const int w=g.find(int(f));
        if(ordinal[w]<0) ordinal[w]=pieces++;
        s.faces[first+f].part=ordinal[w]==0?base:base+ordinal[w];
    }
    if(std::getenv("WKERN_TRIM_TRACE")) std::cerr<<"nodes: "<<split_parts<<" non-manifold nodes split, "<<pieces<<" solids\n";
    return split_parts;
}
}
