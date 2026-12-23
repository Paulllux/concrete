// See triangle_tree.h.
#include "sweep/triangle_tree.h"
#include <algorithm>
#include <emmintrin.h>
#include <limits>
#include <numeric>
#include "core/instr.h"

namespace wkern::body_sweep {
// Ericson 2005, 5.1.5: the region of the plane in which the foot lies.
double squared_distance(P p,const Triangle& t,std::array<double,2>* place) {
    const P ab=t[1]-t[0],ac=t[2]-t[0],ap=p-t[0];
    auto to=[&](P q,double v,double w) { const P e=p-q; if (place) *place={v,w}; return dot(e,e); };
    const double d1=dot(ab,ap),d2=dot(ac,ap);
    if (d1<=0 && d2<=0) return to(t[0],0,0);
    const P bp=p-t[1];
    const double d3=dot(ab,bp),d4=dot(ac,bp);
    if (d3>=0 && d4<=d3) return to(t[1],1,0);
    const double vc=d1*d4-d3*d2;
    if (vc<=0 && d1>=0 && d3<=0) return to(t[0]+ab*(d1/(d1-d3)),d1/(d1-d3),0);
    const P cp=p-t[2];
    const double d5=dot(ab,cp),d6=dot(ac,cp);
    if (d6>=0 && d5<=d6) return to(t[2],0,1);
    const double vb=d5*d2-d1*d6;
    if (vb<=0 && d2>=0 && d6<=0) return to(t[0]+ac*(d2/(d2-d6)),0,d2/(d2-d6));
    const double va=d3*d6-d5*d4;
    if (va<=0 && d4>=d3 && d5>=d6) { const double w=(d4-d3)/((d4-d3)+(d5-d6)); return to(t[1]+(t[2]-t[1])*w,1-w,w); }
    const double s=va+vb+vc;
    return to(t[0]+ab*(vb/s)+ac*(vc/s),vb/s,vc/s);
}

TriangleTree::TriangleTree(const std::vector<Triangle>& triangles):number_(triangles.size()) {
    if (triangles.empty()) return;
    std::vector<box_tree::Box> box(triangles.size());
    double most=0;                                     // coordinate
    for (std::size_t i=0;i<box.size();++i) for (P p:triangles[i]) {
        box[i].take(p);
        most=std::max({most,instr::abs(p.x),instr::abs(p.y),instr::abs(p.z)});
    }
    std::iota(number_.begin(),number_.end(),0);
    nodes_.reserve(triangles.size()/2+1);
    // The margin holds the rounding of a box, and of a point up to 4 times as far away as the solid reaches. That of a point beyond is small
    // against its distance: see `room`.
    build(box,0,int(box.size()),2e-6*most);
    nodes_.shrink_to_fit();
    triangle_.reserve(triangles.size());
    for (int i:number_) triangle_.push_back(triangles[std::size_t(i)]);
}
// Halves a stretch along the longest axis of the middles of its boxes; where the second half begins.
int TriangleTree::halve(const std::vector<box_tree::Box>& box,int from,int until) {
    if (until-from<2) return until;
    box_tree::Box mid;
    for (int i=from;i<until;++i) { const auto& b=box[std::size_t(number_[std::size_t(i)])]; mid.take(b.lo+b.hi); }
    const P e=mid.hi-mid.lo;
    const auto axis=e.x>=e.y && e.x>=e.z?&P::x:e.y>=e.z?&P::y:&P::z;
    std::stable_sort(number_.begin()+from,number_.begin()+until,[&](int a,int b) {
        return box[std::size_t(a)].lo.*axis+box[std::size_t(a)].hi.*axis<box[std::size_t(b)].lo.*axis+box[std::size_t(b)].hi.*axis;
    });
    return (from+until)/2;
}
int TriangleTree::build(const std::vector<box_tree::Box>& box,int from,int until,double margin) {
    const int id=int(nodes_.size()),half=halve(box,from,until),end[5]={from,halve(box,from,half),half,halve(box,half,until),until};
    nodes_.emplace_back();
    for (int k=0;k<4;++k) {
        box_tree::Box all;
        for (int i=end[k];i<end[k+1];++i) all.take(box[std::size_t(number_[std::size_t(i)])]);
        const bool none=end[k]==end[k+1];              // farther away than anything
        const double lo[3]={all.lo.x,all.lo.y,all.lo.z},hi[3]={all.hi.x,all.hi.y,all.hi.z};
        constexpr float far=std::numeric_limits<float>::infinity();
        for (int d=0;d<3;++d) {
            nodes_[std::size_t(id)].lo[d][k]=none?far:float(lo[d]-margin);
            nodes_[std::size_t(id)].hi[d][k]=none?-far:float(hi[d]+margin);
        }
        const int child=end[k+1]-end[k]>1?build(box,end[k],end[k+1],margin):~end[k];
        nodes_[std::size_t(id)].child[k]=child;
    }
    return id;
}
int TriangleTree::nearest(P p,double& least,int near,double beyond,std::vector<std::pair<int,double>>* close) const {
    // The squared distance within which a triangle counts, and the same for the boxes: more by all that single precision loses.
    double limit=0;
    float room=0;
    const auto narrow=[&] {
        limit=least;
        if (close) { const double r=instr::sqrt(least)+beyond; limit=r*r; }
        room=float(std::min(limit*(1+4e-6),1e30));
    };
    narrow();
    if (nodes_.empty()) return near;
    const __m128 at[3]={_mm_set1_ps(float(p.x)),_mm_set1_ps(float(p.y)),_mm_set1_ps(float(p.z))};
    struct Todo { float d; int child; };
    Todo stack[128];                                   // three more per level, and a level is a quarter of the one above
    int n=0;
    stack[n++]={0,0};
    while (n) {
        const Todo w=stack[--n];
        if (w.d>room) continue;
        if (w.child<0) {
            const int place=~w.child,i=number_[std::size_t(place)];
            const double d=squared_distance(p,triangle_[std::size_t(place)]);
            if (close && d<=limit) close->push_back({i,d});
            if (d<least) { least=d; near=i; narrow(); }
            continue;
        }
        const Node& k=nodes_[std::size_t(w.child)];
        __m128 sum=_mm_setzero_ps();
        for (int d=0;d<3;++d) {
            const __m128 e=_mm_max_ps(_mm_max_ps(_mm_sub_ps(_mm_load_ps(k.lo[d]),at[d]),_mm_sub_ps(at[d],_mm_load_ps(k.hi[d]))),_mm_setzero_ps());
            sum=_mm_add_ps(sum,_mm_mul_ps(e,e));
        }
        alignas(16) float away[4];
        _mm_store_ps(away,sum);
        const int first=n;
        for (int c=0;c<4;++c) if (away[c]<=room) {     // the nearest one on top
            int i=n++;
            for (;i>first && stack[i-1].d<away[c];--i) stack[i]=stack[i-1];
            stack[i]={away[c],k.child[c]};
        }
    }
    return near;
}
}
