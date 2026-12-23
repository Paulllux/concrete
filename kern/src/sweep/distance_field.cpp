// See distance_field.h.
#include "sweep/distance_field.h"
#include "core/libm.h"
#include "core/threads.h"
#include <algorithm>
#include <cmath>
#include <numeric>
#include "core/instr.h"

namespace wkern::body_sweep {
namespace {
// Squared distance from p to a triangle (Ericson 2005, 5.1.5: the region of the plane in which its foot lies). place: optional, where that
// foot lies between the corners: t0 + v (t1 - t0) + w (t2 - t0).
double squared_distance(P p,const std::array<P,3>& t,std::array<double,2>* place=nullptr) {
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
constexpr double half_diagonal=.86602540378443864676;
constexpr int depth=3;                                 // halvings of the coarsest cells
}

DistanceField::DistanceField(std::vector<std::array<P,3>> triangles,double deviation,double finest)
    :triangle_(std::move(triangles)),size_(finest*(1<<depth)),deviation_(deviation) {
    std::vector<box_tree::Box> boxes(triangle_.size());
    box_tree::Box all;
    for (std::size_t i=0;i<triangle_.size();++i) { for (P p:triangle_[i]) boxes[i].take(p); all.take(boxes[i]); }
    tree_=box_tree::Tree(std::move(boxes));
    lo=all.lo; hi=all.hi;
    origin_=lo-P{size_,size_,size_};
    const P e=hi-origin_;
    n_[0]=int(e.x/size_)+2; n_[1]=int(e.y/size_)+2; n_[2]=int(e.z/size_)+2;
    // Per row of coarse cells its own list; joined in order, so the cells do not depend on the threads.
    const std::size_t rows=std::size_t(n_[0])*std::size_t(n_[1]),long_=std::size_t(n_[2]);
    require(triangle_.size()<(std::size_t(1)<<29),"distance field: too many triangles");
    std::vector<std::vector<Cell>> below(rows);
    std::vector<std::vector<P>> centers(rows);
    std::vector<P> center(rows*long_);
    cells_.resize(rows*long_);
    threads::for_all(rows,[&](std::size_t row) {
        auto& list=below[row];
        auto& middles=centers[row];
        int near=-1;
        for (std::size_t k=0;k<long_;++k) {
            Cell& top=cells_[row*long_+k];
            const P coarse=center[row*long_+k]=middle(int(row/std::size_t(n_[1])),int(row%std::size_t(n_[1])),int(k));
            top.d=distance(coarse,near);
            top.nearest=near;
            // Divide while the surface may pass within the cell or next to it; numbers within the list for now.
            struct Todo { int cell; int level; };
            std::vector<Todo> todo{{-1,0}};
            while (!todo.empty()) {
                const Todo w=todo.back();
                todo.pop_back();
                const Cell here=w.cell<0?top:list[std::size_t(w.cell)];
                const P c=w.cell<0?coarse:middles[std::size_t(w.cell)];
                const double h=size_/(1<<w.level);
                if (w.level==depth || here.d>1.5*half_diagonal*h) continue;
                const int first=int(list.size());
                (w.cell<0?top:list[std::size_t(w.cell)]).child=first;
                for (int i=0;i<8;++i) {
                    Cell q;
                    middles.push_back(part(c,h,i));
                    q.d=distance(middles.back(),near);
                    q.nearest=near;
                    list.push_back(q);
                    todo.push_back({first+i,w.level+1});
                }
            }
        }
    });
    for (std::size_t row=0;row<rows;++row) {
        const int base=int(cells_.size());
        for (std::size_t k=0;k<long_;++k) if (cells_[row*long_+k].child>=0) cells_[row*long_+k].child+=base;
        for (Cell q:below[row]) { if (q.child>=0) q.child+=base; cells_.push_back(q); }
        center.insert(center.end(),centers[row].begin(),centers[row].end());
    }
    sides(center);
}
double DistanceField::distance(P x,int& near) const {
    double least=1e300;
    near=tree_.nearest(x,least,[&](std::size_t i) { return squared_distance(x,triangle_[i]); },near);
    return instr::sqrt(least);
}
double DistanceField::distance(P x,int& near,double beyond,std::vector<std::pair<int,double>>& close) const {
    auto reach=[&](double squared) { const double r=instr::sqrt(squared)+beyond; return r*r; };
    double least=1e300;
    close.clear();
    near=tree_.nearest(x,least,[&](std::size_t i) { return squared_distance(x,triangle_[i]); },near,reach,[&](int i,double d) { close.push_back({i,d}); });
    const double limit=reach(least);
    close.erase(std::remove_if(close.begin(),close.end(),[&](const auto& c) { return !(c.second<=limit); }),close.end());
    std::sort(close.begin(),close.end());              // no two with the same number, and no memory of its own
    for (auto& c:close) c.second=instr::sqrt(c.second);
    return instr::sqrt(least);
}
std::array<double,2> DistanceField::place(P x,int triangle) const {
    std::array<double,2> r;
    squared_distance(x,triangle_[std::size_t(triangle)],&r);
    return r;
}
int DistanceField::find(P x,P& center) const {
    const P e=(x-origin_)*(1/size_);
    if (!(e.x>=0 && e.y>=0 && e.z>=0 && e.x<n_[0] && e.y<n_[1] && e.z<n_[2])) return -1;
    int c=(int(e.x)*n_[1]+int(e.y))*n_[2]+int(e.z);
    center=middle(int(e.x),int(e.y),int(e.z));
    for (double h=size_;cells_[std::size_t(c)].child>=0;h/=2) {
        const int i=(x.x>center.x?1:0)+(x.y>center.y?2:0)+(x.z>center.z?4:0);
        c=cells_[std::size_t(c)].child+i;
        center=part(center,h,i);
    }
    return c;
}
DistanceField::Bound DistanceField::at(P x) const {
    P center;
    const int c=find(x,center);
    if (c<0) {                                         // outside the grid: at least as far as the box of the surface
        const double d=instr::sqrt(box_tree::away({lo,hi},x)),far=norm(hi-lo);
        return {d-deviation_,d+far+deviation_};
    }
    const Cell& q=cells_[std::size_t(c)];
    const double e=norm(x-center)+deviation_;
    if (q.side>0) return {q.d-e,q.d+e};
    // No point lies farther from the surface than from the triangle nearest to the center. Along the surface that hardly changes, while
    // the distance to the center counts in full.
    const double most=std::min(q.d+e,instr::sqrt(squared_distance(x,triangle_[std::size_t(q.nearest)]))+deviation_);
    return {-most,q.side?e-q.d:most};
}
double solid_angle(P a,P b,P c) {
    const double A=norm(a),B=norm(b),C=norm(c);
    return 2*dmath::atan2(dot(a,cross(b,c)),A*B*C+dot(a,b)*C+dot(b,c)*A+dot(c,a)*B);
}
// Sum of the solid angles of the triangles over 4 pi: 1 inside, 0 outside.
double DistanceField::winding(P x) const {
    double sum=0;
    for (const auto& t:triangle_) sum+=solid_angle(t[0]-x,t[1]-x,t[2]-x);
    return sum/(4*3.14159265358979323846);
}
void DistanceField::sides(const std::vector<P>& center) {
    std::vector<int> up(cells_.size());
    std::iota(up.begin(),up.end(),0);
    auto root=[&](int i) { while (up[std::size_t(i)]!=i) i=up[std::size_t(i)]=up[std::size_t(up[std::size_t(i)])]; return i; };
    auto join=[&](int a,int b) {
        const Cell &p=cells_[std::size_t(a)],&q=cells_[std::size_t(b)];
        if (p.d+q.d>norm(center[std::size_t(a)]-center[std::size_t(b)])+2*deviation_) { const int x=root(a),y=root(b); if (x!=y) up[std::size_t(std::max(x,y))]=std::min(x,y); }
    };
    const int top=n_[0]*n_[1]*n_[2];
    for (int i=0;i<top;++i) {
        if ((i+1)%n_[2]) join(i,i+1);
        if (i/n_[2]%n_[1]+1<n_[1]) join(i,i+n_[2]);
        if (i+n_[1]*n_[2]<top) join(i,i+n_[1]*n_[2]);
    }
    struct Item { int cell; double h; };
    std::vector<Item> todo;
    for (int i=0;i<top;++i) todo.push_back({i,size_});
    for (std::size_t w=0;w<todo.size();++w) {
        const auto [i,h]=todo[w];
        const Cell& q=cells_[std::size_t(i)];
        if (q.child>=0) {
            for (int k=0;k<8;++k) {
                join(i,q.child+k);
                for (int axis=1;axis<8;axis*=2) if (!(k&axis)) join(q.child+k,q.child+k+axis);
                todo.push_back({q.child+k,h/2});
            }
        } else if (h<size_) {                          // to the cell on the other side of each face
            for (int axis=0;axis<6;++axis) {
                const double s=axis%2?h:-h;
                P there;
                const int n=find(center[std::size_t(i)]+P{axis/2==0?s:0,axis/2==1?s:0,axis/2==2?s:0},there);
                if (n>=0) join(i,n);
            }
        }
    }
    // The deepest center of every group decides for the whole group.
    std::vector<int> deepest(cells_.size(),-1);
    for (int i=0;i<int(cells_.size());++i) { int& b=deepest[std::size_t(root(i))]; if (b<0 || cells_[std::size_t(i)].d>cells_[std::size_t(b)].d) b=i; }
    std::vector<int> groups;
    for (int i=0;i<int(cells_.size());++i) if (up[std::size_t(i)]==i && cells_[std::size_t(deepest[std::size_t(i)])].d>.5*size_/(1<<depth)+deviation_) groups.push_back(i);
    std::vector<signed char> side(cells_.size(),0);
    threads::for_all(groups.size(),[&](std::size_t g) {
        const double w=winding(center[std::size_t(deepest[std::size_t(groups[g])])]);
        side[std::size_t(groups[g])]=instr::abs(w-1)<.1?-1:instr::abs(w)<.1?1:0;
    });
    for (int i=0;i<int(cells_.size());++i) { cells_[std::size_t(i)].side=side[std::size_t(root(i))]; unknown+=cells_[std::size_t(i)].side==0; }
}
}
