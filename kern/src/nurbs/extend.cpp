// A patch as surface beyond its parameter region: continuation of the first or last cell.
#include "nurbs/nurbs.h"
#include <algorithm>

namespace wkern::nurbs {
namespace {
// The basis of the first or last cell, also slightly outside [0, 1]: the continued polynomial or rational piece
// (for a conic the same conic).
struct SpanBasis {
    int first;
    double b[16]{1},d[16]{};
    SpanBasis(double t,int g,const Row& k) {
        require(g<16,"degree too high");
        const double c=std::clamp(t,0.,1.);
        const int s=int(std::upper_bound(k.begin(),k.end()-g-1,c)-k.begin())-1;
        first=s-g;
        for (int h=1;h<=g;++h) {
            double over=0,prior=0;
            for (int j=0;j<h;++j) {
                const double a=k[s+j+1-h],z=k[s+j+1];
                const double q=b[j]/(z-a);
                b[j]=over+(z-t)*q;
                over=(t-a)*q;
                if (h==g) d[j]=g*(prior-q);
                prior=q;
            }
            b[h]=over;
            if (h==g) d[h]=g*prior;
        }
    }
};
}

// The patch as surface beyond its parameter region: the first or last cell continued in every direction (the
// polynomial or rational piece of that cell; within [0, 1] equal to the patch).
Jet continued_patch(const Patch& l,double u,double v) {
    SpanBasis a(u,l.gu,l.ku),b(v,l.gv,l.kv);
    P s,su,sv;
    double h=0,hu=0,hv=0;
    for (int i=0;i<=l.gu;++i) {
        P r,rv;
        double z=0,zv=0;
        for (int j=0;j<=l.gv;++j) {
            const P q=l.p[a.first+i][b.first+j];
            const double k=l.w[a.first+i][b.first+j];
            const double t=k*b.b[j],tv=k*b.d[j];
            z+=t; zv+=tv;
            r=r+q*t; rv=rv+q*tv;
        }
        h+=z*a.b[i]; hu+=z*a.d[i]; hv+=zv*a.b[i];
        s=s+r*a.b[i]; su=su+r*a.d[i]; sv=sv+rv*a.b[i];
    }
    require(h>0,"patch degenerate outside its region");
    s=s/h;
    return {s,(su-s*hu)/h,(sv-s*hv)/h};
}
// A patch slightly outside its parameter region: a trim edge that runs just outside the patch of a trimmed
// surface between its samples. Only for small excesses.
Jet outer_patch(const Patch& l,double u,double v) {
    require(u>=-1e-3 && u<=1+1e-3 && v>=-1e-3 && v<=1+1e-3,"far outside the parameter region");
    return continued_patch(l,u,v);
}
namespace {
struct Weighted { P p; double w; }; // a control point times its weight
// The spline with these poles over [-a, 1] instead of [0, 1]: the poles of the first cell are the blossom of that cell at the new
// knots (Ramshaw 1989), the others stay.
void continue_begin(std::vector<Weighted>& c,Row& k,int g,double a) {
    if (!(a>0)) return;
    const auto n=std::size_t(g);
    Row knot(k);
    std::fill_n(knot.begin(),n+1,-a);
    std::vector<Weighted> made(n+1);
    for (std::size_t i=0;i<=n;++i) {
        std::vector<Weighted> d(c.begin(),c.begin()+std::ptrdiff_t(n)+1);
        for (std::size_t r=1;r<=n;++r) {
            const double t=knot[i+r];
            for (std::size_t j=n;j>=r;--j) {
                const double s=(t-k[j])/(k[j+n+1-r]-k[j]);
                d[j]={d[j-1].p*(1-s)+d[j].p*s,d[j-1].w*(1-s)+d[j].w*s};
            }
        }
        made[i]=d[n];
    }
    std::copy(made.begin(),made.end(),c.begin());
    for (double& x:knot) x=(x+a)/(1+a);
    k=std::move(knot);
}
void turn_about(std::vector<Weighted>& c,Row& k) {
    std::reverse(c.begin(),c.end());
    std::reverse(k.begin(),k.end());
    for (double& x:k) x=1-x;
}
void continue_both(std::vector<Weighted>& c,Row& k,int g,double lo,double hi) {
    const double a=std::max(0.,-lo),b=std::max(0.,hi-1);
    continue_begin(c,k,g,a);
    turn_about(c,k);
    continue_begin(c,k,g,b/(1+a));
    turn_about(c,k);
}
}
// The patch over a wider region: the same surface, its outermost cells continued (as continued_patch) and its parameters over the
// new region again from 0 to 1.
Patch wider(const Patch& l,double u0,double u1,double v0,double v1) {
    Patch r=l;
    const std::size_t n=l.p.size(),m=l.p.front().size();
    auto direction=[&](std::size_t lines,std::size_t poles,Row& knots,int g,double lo,double hi,auto at) {
        const Row old=knots;
        for (std::size_t i=0;i<lines;++i) {
            std::vector<Weighted> c;
            for (std::size_t j=0;j<poles;++j) { auto [p,w]=at(i,j); c.push_back({*p**w,*w}); }
            knots=old;
            continue_both(c,knots,g,lo,hi);
            for (std::size_t j=0;j<poles;++j) { auto [p,w]=at(i,j); require(c[j].w>0,"patch degenerate outside its region"); *p=c[j].p/c[j].w; *w=c[j].w; }
        }
    };
    direction(m,n,r.ku,r.gu,u0,u1,[&](std::size_t j,std::size_t i) { return std::pair{&r.p[i][j],&r.w[i][j]}; });
    direction(n,m,r.kv,r.gv,v0,v1,[&](std::size_t i,std::size_t j) { return std::pair{&r.p[i][j],&r.w[i][j]}; });
    r.check();
    return r;
}
}
