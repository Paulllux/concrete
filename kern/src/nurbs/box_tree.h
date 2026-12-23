#pragma once
// Bounding boxes and a tree over them: which boxes lie at a point or touch another box. The boolean on the
// NURBS shell uses them to look only at the faces, edges and pieces of a patch that can touch the other solid;
// the rest stays untouched.
//
// A box "touches" another at margin m if per axis they are at most m apart; a point lies "at" a box if it lies
// in the box enlarged by m per axis.
#include "nurbs/patch.h"
#include <algorithm>
#include <utility>
#include <vector>

namespace wkern::box_tree {
using free11::P;

struct Box {
    P lo{1e300,1e300,1e300},hi{-1e300,-1e300,-1e300};
    void take(P p) {
        lo={std::min(lo.x,p.x),std::min(lo.y,p.y),std::min(lo.z,p.z)};
        hi={std::max(hi.x,p.x),std::max(hi.y,p.y),std::max(hi.z,p.z)};
    }
    void take(const Box& d) { take(d.lo); take(d.hi); }
};
inline bool touches(const Box& a,const Box& b,double m) {
    return a.lo.x<=b.hi.x+m && b.lo.x<=a.hi.x+m && a.lo.y<=b.hi.y+m && b.lo.y<=a.hi.y+m &&
           a.lo.z<=b.hi.z+m && b.lo.z<=a.hi.z+m;
}
inline bool at(const Box& d,P p,double m) {
    return !(p.x<d.lo.x-m || p.x>d.hi.x+m || p.y<d.lo.y-m || p.y>d.hi.y+m || p.z<d.lo.z-m || p.z>d.hi.z+m);
}

// Squared distance from p to a box.
inline double away(const Box& d,P p) {
    const double x=std::max({d.lo.x-p.x,0.,p.x-d.hi.x}),y=std::max({d.lo.y-p.y,0.,p.y-d.hi.y}),z=std::max({d.lo.z-p.z,0.,p.z-d.hi.z});
    return x*x+y*y+z*z;
}

// Every node encloses its children; split along the longest axis of the middles. The result of a query does not
// depend on the shape of the tree.
class Tree {
public:
    Tree()=default;
    explicit Tree(std::vector<Box> boxes):sheet_(std::move(boxes)) {
        if (sheet_.empty()) return;
        std::vector<int> ix(sheet_.size());
        for (std::size_t i=0;i<ix.size();++i) ix[i]=int(i);
        knots_.reserve(2*sheet_.size());
        build(ix,0,int(ix.size()));
    }
    std::size_t magnitude() const { return sheet_.size(); }
    const Box& box(std::size_t i) const { return sheet_[i]; }
    // Does p lie at one of the boxes?
    bool at(P p,double m) const { return !knots_.empty() && at(0,p,m); }
    // Does one of the boxes touch d?
    bool touches(const Box& d,double m) const { return !knots_.empty() && touches(0,d,m); }
    // The indices of the boxes that touch d, ascending.
    std::vector<std::size_t> all(const Box& d,double m) const {
        std::vector<std::size_t> out;
        std::vector<int> stack;
        if (!knots_.empty()) stack.push_back(0);
        while (!stack.empty()) {
            const Node& k=knots_[stack.back()];
            stack.pop_back();
            if (!box_tree::touches(k.d,d,m)) continue;
            if (k.sheet>=0) out.push_back(std::size_t(k.sheet));
            else { stack.push_back(k.a); stack.push_back(k.b); }
        }
        std::stable_sort(out.begin(),out.end());
        return out;
    }
    // The nearest element to p: squared(i) is its squared distance, no less than that of its box. Elements at `least` (a squared distance)
    // or farther are left out; -1 if none is nearer. `near`: an element to begin with, or -1.
    template<class F> int nearest(P p,double& least,const F& squared,int near=-1) const {
        return nearest(p,least,squared,near,[](double d) { return d; },[](int,double) {});
    }
    // The same, and seen(i, d) gets every element with a squared distance d of at most reach(least), and maybe others: as `least` still falls
    // while they come by, the caller has to look again. reach(least) >= least, and grows with it.
    template<class F,class R,class G> int nearest(P p,double& least,const F& squared,int near,const R& reach,const G& seen) const {
        if (near>=0) { const double d=squared(std::size_t(near)); if (d<least) least=d; else near=-1; }
        if (knots_.empty()) return near;
        double limit=reach(least);
        int stack[96],n=0;
        stack[n++]=0;
        while (n) {
            const Node& k=knots_[std::size_t(stack[--n])];
            if (k.sheet>=0) {
                const double d=squared(std::size_t(k.sheet));
                if (d<=limit) seen(k.sheet,d);
                if (d<least) { least=d; near=k.sheet; limit=reach(least); }
                continue;
            }
            const double a=away(knots_[std::size_t(k.a)].d,p),b=away(knots_[std::size_t(k.b)].d,p);
            const bool first=a<=b;                     // the nearer one on top
            if ((first?b:a)<=limit) stack[n++]=first?k.b:k.a;
            if ((first?a:b)<=limit) stack[n++]=first?k.a:k.b;
        }
        return near;
    }
    // Does a box of this tree touch a box of the other?
    bool touches(const Tree& b,double m) const {
        std::vector<std::pair<int,int>> stack;
        if (!knots_.empty() && !b.knots_.empty()) stack.push_back({0,0});
        while (!stack.empty()) {
            auto [i,j]=stack.back();
            stack.pop_back();
            const Node& x=knots_[i];
            const Node& y=b.knots_[j];
            if (!box_tree::touches(x.d,y.d,m)) continue;
            if (x.sheet>=0 && y.sheet>=0) return true;
            // Descend into the larger of the two (or into the only one that is not a leaf).
            if (y.sheet>=0 || (x.sheet<0 && size(x.d)>=size(y.d))) { stack.push_back({x.a,j}); stack.push_back({x.b,j}); }
            else { stack.push_back({i,y.a}); stack.push_back({i,y.b}); }
        }
        return false;
    }
private:
    struct Node { Box d; int a=-1,b=-1,sheet=-1; };
    std::vector<Box> sheet_;
    std::vector<Node> knots_;
    // The tree is balanced, so the recursion is at most as deep as the logarithm of the number of boxes.
    bool at(int i,P p,double m) const {
        const Node& k=knots_[i];
        return box_tree::at(k.d,p,m) && (k.sheet>=0 || at(k.b,p,m) || at(k.a,p,m));
    }
    bool touches(int i,const Box& d,double m) const {
        const Node& k=knots_[i];
        return box_tree::touches(k.d,d,m) && (k.sheet>=0 || touches(k.b,d,m) || touches(k.a,d,m));
    }
    static double size(const Box& d) { return (d.hi.x-d.lo.x)+(d.hi.y-d.lo.y)+(d.hi.z-d.lo.z); }
    int build(std::vector<int>& ix,int from,int until) {
        const int id=int(knots_.size());
        knots_.emplace_back();
        Box d,mid;
        for (int i=from;i<until;++i) {
            d.take(sheet_[ix[i]]);
            mid.take((sheet_[ix[i]].lo+sheet_[ix[i]].hi)*.5);
        }
        knots_[id].d=d;
        if (until-from==1) { knots_[id].sheet=ix[from]; return id; }
        const P e=mid.hi-mid.lo;
        const int axis=e.x>=e.y && e.x>=e.z?0:e.y>=e.z?1:2;
        auto c=[&](int i){ const P q=sheet_[i].lo+sheet_[i].hi; return axis==0?q.x:axis==1?q.y:q.z; };
        std::stable_sort(ix.begin()+from,ix.begin()+until,[&](int a,int b){ return c(a)<c(b); });
        const int m=(from+until)/2;
        const int a=build(ix,from,m),b=build(ix,m,until);
        knots_[id].a=a; knots_[id].b=b;
        return id;
    }
};
}
