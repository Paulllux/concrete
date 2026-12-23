#include "nurbs/nurbs_mass.h"
#include "core/shuffle.h"
#include "core/libm.h"
#include <algorithm>
#include <chrono>
#include <cstdio>
#include <utility>
#include <vector>

namespace wkern::free11 {
M high_integral(const std::function<M(double)>& f);
}
namespace wkern::nurbs {
Jet outer_patch(const Patch&,double u,double v);
namespace {
bool tracing() { static const bool on=environment_set("WKERN_FAN_TRACE"); return on; }
P unit(P p) {
    require(norm(p)>0,"zero direction of surface");
    return p/norm(p);
}
// On a degenerate side of the patch (the pole of a sphere, the apex of a cone: a whole side is one point) the
// tangent plane is singular and the first parameter undetermined. If p lies there, that point is the answer;
// otherwise Newton starts a twelfth of the side inward. Only where local() would otherwise refuse.
bool degenerate_point(const Jet& j) { const P n=cross(j.du,j.dv); return !(dot(n,n)>1e-30); }
P from_side(P q) {
    auto in=[](double x) { return x<=0?1./12:x>=1?11./12:x; };
    return {in(q.x),in(q.y),0};
}
// Least squares in the tangent plane, also for a spatial trim.
P local(Jet j,P d) {
    auto n=cross(j.du,j.dv);
    require(dot(n,n)>1e-30,"singular tangent plane at trim");
    return {dot(cross(d,j.dv),n)/dot(n,n),dot(cross(j.du,d),n)/dot(n,n),0};
}
}

Chart::Chart(const Field& field,P anchor):v(field) {
    if (v.patch.gu) return;
    if (v.radius) {
        auto d=anchor-v.c;
        x=unit(d-v.n*dot(d,v.n));
    } else x=unit(cross(v.n,std::abs(v.n.z)<.75?P{0,0,1}:P{1,0,0}));
    y=cross(v.n,x);
}

Jet Chart::surface_area(double a,double b) const {
    auto inner=[](double t){ return t>=-1e-14 && t<=1+1e-14; };
    if (v.patch.gu) return inner(a) && inner(b) ? v.patch(a,b) : outer_patch(v.patch,a,b);
    if (!v.radius) return {v.c+x*a+y*b,x,y};
    P r=(x*dmath::cos(a)+y*dmath::sin(a))*v.radius;
    return {v.c+r+v.n*b,cross(v.n,r),v.n};
}
P Chart::uv(P p) const {
    if (!v.patch.gu) {
        P d=p-v.c;
        if (v.radius) return {dmath::atan2(dot(y,d),dot(x,d)),dot(v.n,d),0};
        return {dot(x,d),dot(y,d),0};
    }
    // Project from the nearest grid spot. Keep every Newton step on the trimmed surface, also against an edge.
    if (grid.empty())
        for (int i=0;i<=6;++i) for (int j=0;j<=6;++j) grid.push_back(v.patch(i/6.,j/6.).p);
    double best=1e100;
    P q;
    for (int i=0;i<=6;++i) for (int j=0;j<=6;++j) {
        double error=norm(grid[std::size_t(i*7+j)]-p);
        if (error<best) { best=error; q=P{i/6.,j/6.,0}; }
    }
    {
        // If the nearest grid point is a degenerate side (pole, apex: several grid points in one place, up to
        // rounding noise), it says nothing about the first parameter: then start at the nearest grid point next
        // to the pole. So Newton starts on the right side of the patch (from the wrong side it got stuck
        // against the pole: there the first tangent vector is almost zero and every step is clamped to the
        // edge).
        const P pole=grid[std::size_t(int(q.x*6+.5)*7+int(q.y*6+.5))];
        const double eps=1e-12*(1+norm(pole));
        int together=0;
        for (const P& r:grid) together+=norm(r-pole)<=eps;
        if (together>1 && !(norm(p-pole)<=eps)) {
            double best2=1e100;
            P q2=q;
            for (int i=0;i<=6;++i) for (int k=0;k<=6;++k) {
                const P r=grid[std::size_t(i*7+k)];
                if (norm(r-pole)<=eps) continue;
                const double error=norm(r-p);
                if (error<best2) { best2=error; q2=P{i/6.,k/6.,0}; }
            }
            q=q2;
        }
    }
    for (int i=0;i<24;++i) {
        auto j=v.patch(q.x,q.y);
        if (degenerate_point(j)) {
            if (norm(p-j.p)<=1e-12*(1+norm(p))) break;
            q=from_side(q);
            continue;
        }
        P d=local(j,p-j.p);
        q.x=std::clamp(q.x+d.x,0.,1.);
        q.y=std::clamp(q.y+d.y,0.,1.);
        if (norm(d)<1e-14) break;
    }
    if (!(norm(v.patch(q.x,q.y).p-p)<1e-7)) {
        // Second attempt of the measurement: an edge point may lie up to tol off the patch.
        if (norm(v.patch(q.x,q.y).p-p)<tol) return q;
        // A trim edge can run just outside the patch between the samples of the trimming: then search further
        // on the continued patch.
        P r=q;
        for (int i=0;i<24;++i) {
            auto j=surface_area(r.x,r.y);
            P d=local(j,p-j.p);
            r.x=std::clamp(r.x+d.x,-1e-3,1+1e-3);
            r.y=std::clamp(r.y+d.y,-1e-3,1+1e-3);
            if (norm(d)<1e-14) break;
        }
        if (norm(surface_area(r.x,r.y).p-p)<1e-7) return r;
        // The 7 x 7 grid can start beside the right valley: a patch with many cells (a curled contour), or one whose two ends
        // lie close together (6 radians round a tube). Then start in every valley of a grid with four samples per cell, the
        // nearest first.
        auto cells=[](const Row& k){ int n=0; for (std::size_t i=1;i<k.size();++i) n+=k[i]>k[i-1]; return n; };
        const int t_now=4*cells(v.patch.ku),nv=4*cells(v.patch.kv);
        Row error;
        for (int i=0;i<=t_now;++i) for (int j=0;j<=nv;++j) error.push_back(norm(v.patch(double(i)/t_now,double(j)/nv).p-p));
        std::vector<std::pair<double,P>> valleys;
        for (int i=0;i<=t_now;++i) for (int j=0;j<=nv;++j) {
            const double e=error[std::size_t(i*(nv+1)+j)];
            bool lowest=true;
            for (int a=std::max(0,i-1);a<=std::min(t_now,i+1);++a) for (int b=std::max(0,j-1);b<=std::min(nv,j+1);++b)
                lowest=lowest && e<=error[std::size_t(a*(nv+1)+b)];
            if (lowest) valleys.push_back({e,P{double(i)/t_now,double(j)/nv,0}});
        }
        std::stable_sort(valleys.begin(),valleys.end(),[](auto& a,auto& b) { return a.first<b.first; });
        for (auto& valley:valleys) {
            P s=valley.second;
            for (int i=0;i<24;++i) {
                auto j=surface_area(s.x,s.y);
                P d=local(j,p-j.p);
                s.x=std::clamp(s.x+d.x,-1e-3,1+1e-3);
                s.y=std::clamp(s.y+d.y,-1e-3,1+1e-3);
                if (norm(d)<1e-14) break;
            }
            if (norm(surface_area(s.x,s.y).p-p)<1e-7) return s;
        }
    }
    if (!(norm(v.patch(q.x,q.y).p-p)<tol) && environment_set("WKERN_CLOCK"))
        std::fprintf(stderr,"projection: p (%.17g,%.17g,%.17g) q (%.17g,%.17g) distance %g\n",p.x,p.y,p.z,q.x,q.y,norm(v.patch(q.x,q.y).p-p));
    require(norm(v.patch(q.x,q.y).p-p)<tol,"projection of trim on patch failed");
    return q;
}

namespace {
// Integrate on the oriented boundary of the solid. V = 1/3 ∫ p.n dA. The second component is positive by the
// outward orientation. First moments: the boundary integral of x_k^2 / 2 n_k (divergence of (x_k^2 / 2) e_k = x_k).
M flux(const Jet& j,bool around) {
    const P n=cross(j.du,j.dv);
    return {dot(j.p,n)/3,around?-norm(n):norm(n),0,0,P{j.p.x*j.p.x*n.x,j.p.y*j.p.y*n.y,j.p.z*j.p.z*n.z}*.5};
}
template<class F> M cells(const Row& k,const F& f) {
    M m;
    for (std::size_t i=1;i<k.size();++i)
        if (k[i]>k[i-1]) m+=integral(k[i-1],k[i],f);
    return m;
}
M complete(const Field& v) {
    auto& l=v.patch;
    // Make the absolute stop bound independent of the length unit. In particular the flux on a patch can change
    // sign.
    double scale=0;
    for (auto& row:l.p) for (P p:row) scale=std::max(scale,norm(p));
    require(scale>0,"patch without dimensions");
    const double a=scale*scale,b=a*scale,c=b*scale;
    auto sum=[](const Row& k,int g,const std::function<M(double)>& f) {
        if (g>=10 && k.size()==std::size_t(2*g+2)) return high_integral(f);
        return cells(k,f);
    };
    M m=sum(l.ku,l.gu,[&](double u){
        return sum(l.kv,l.gv,[&](double t){
            M f=flux(l(u,t),v.around);
            return M{f.v/b,f.a/a,0,0,f.m*(1/c)};
        });
    })*(v.around?-1:1);
    return {m.v*b,m.a*a,m.dv*b,m.da*a,m.m*c,m.dm*c};
}
// Because of the projection of the edge, halving further makes no sense at rounding noise. Compare two
// independent Gauss rules per subinterval. Work of the plain fan on a patch with inner knots: there it can
// refine across the knot lines for long before giving up. Above the bound it gives up at once (then the split
// fan).
thread_local long long edge_work=0,edge_bound=-1;
// noise: an absolute lower bound per unit of the parameter (only as a second attempt, see bounded). The
// integrand is pure (the result depends only on x, see EdgeChart) and is computed once per point: the coarse
// sum of a half is the fine half of the parent (the same numbers, the same result). The computations are in a
// fixed order, from left to right (C++ does not fix the order of the operands of +). The shuffle test
// (core/shuffle.h) computes the points in another order and adds them in the fixed order: the result must stay
// equal.
M halving(double a,double b,const std::function<M(double)>& f,int depth,double noise,const M* known) {
    if (edge_bound>=0 && ++edge_work>edge_bound) throw Unsupported("trim quadrature: too much work for the plain fan");
    constexpr double x[]={.1834346424956498,.525532409916329,.7966664774136267,.9602898564975363};
    constexpr double w[]={.362683783378362,.3137066458778873,.2223810344533745,.1012285362903763};
    auto sum=[&](double p,double q) {
        double h=(q-p)/2,m=(p+q)/2;
        M y[8];
        if (shake::on()) for (std::size_t k:shake::order(8)) y[k]=f(k&1?m+x[k/2]*h:m-x[k/2]*h);
        else for (int k=0;k<8;++k) y[k]=f(k&1?m+x[k/2]*h:m-x[k/2]*h);
        M s;
        for (int i=0;i<4;++i) s+=(y[2*i]+y[2*i+1])*w[i];
        return s*h;
    };
    double t=(a+b)*.5;
    M coarse,left,right;
    const bool g=known!=nullptr;
    if (g) coarse=*known;
    if (shake::on()) {
        for (std::size_t k:shake::order(3)) {
            if (k==0 && !g) coarse=sum(a,b);
            if (k==1) left=sum(a,t);
            if (k==2) right=sum(t,b);
        }
    } else {
        if (!g) coarse=sum(a,b);
        left=sum(a,t);
        right=sum(t,b);
    }
    M fine=left+right;
    const double dv=std::abs(coarse.v-fine.v),da=std::abs(coarse.a-fine.a),dm=M::sum(coarse.m-fine.m);
    const bool moments=!(moment_scale>0) || dm<=1e-10*(b-a+M::sum(fine.m)+moment_scale*std::abs(fine.a))+noise*(b-a);
    if (dv+da<=1e-10*(b-a+std::abs(fine.v)+std::abs(fine.a))+noise*(b-a) && moments) {
        fine.dv+=dv; fine.da+=da; fine.dm+=dm;
        return fine;
    }
    if (depth>=14 && environment_set("WKERN_QUADRATURE_TRACE"))
        std::fprintf(stderr,"quadrature: [%.17g, %.17g] coarse (%.17g, %.17g) fine (%.17g, %.17g) noise %g\n",a,b,coarse.v,coarse.a,fine.v,fine.a,noise);
    require(depth<14,"trim quadrature does not converge sufficiently");
    M l,r;
    if (shake::coin()) {
        r=halving(t,b,f,depth+1,noise,&right);
        l=halving(a,t,f,depth+1,noise,&left);
    } else {
        l=halving(a,t,f,depth+1,noise,&left);
        r=halving(t,b,f,depth+1,noise,&right);
    }
    return l+r;
}
}
M boundary_integral(double a,double b,const std::function<M(double)>& f,int depth,double noise) {
    return halving(a,b,f,depth,noise,nullptr);
}
namespace {
// Inner knots of a knot vector (each once).
Row inner_knots(const Row& k) {
    Row out;
    for (double x:k) if (x>k.front() && x<k.back() && (out.empty() || x>out.back())) out.push_back(x);
    return out;
}
// Projection of a point of an edge on the patch, from a fixed table along the edge: n + 1 points computed in
// order, each with Newton from the previous one (like Chart::uv, without the 7 x 7 grid; if that fails within
// 1e-9, then Chart::uv). A query at parameter t starts at the nearest table point. So the result depends only
// on t and not on what the quadrature asked earlier: the integrand is pure (starting from the previously
// queried point would make the last bit depend on the order of the computations, which can differ per
// compiler).
struct EdgeChart {
    const Chart& chart;
    double t0=0,t1=1;
    std::vector<P> table;
    std::vector<char> good;
    P newton(P r,P p) const {
        for (int i=0;i<24;++i) {
            // A table point can lie just outside [0, 1] (on the continued patch): then start there.
            auto j=chart.surface_area(r.x,r.y);
            if (degenerate_point(j)) {
                if (norm(p-j.p)<=1e-12*(1+norm(p))) break;
                r=from_side(r);
                continue;
            }
            P d=local(j,p-j.p);
            r.x=std::clamp(r.x+d.x,0.,1.);
            r.y=std::clamp(r.y+d.y,0.,1.);
            if (norm(d)<1e-14) break;
        }
        return r;
    }
    bool op(P r,P p) const { return norm(chart.v.patch(r.x,r.y).p-p)<1e-9; }
    EdgeChart(const Chart& chart_,const Curve& k):chart(chart_) {
        t0=k.k.front(); t1=k.k.back();
        int cells=0;
        for (std::size_t i=1;i<k.k.size();++i) cells+=k.k[i]>k.k[i-1];
        const int n=t1>t0?std::max(16,8*cells):0;
        table.resize(std::size_t(n)+1);
        good.assign(std::size_t(n)+1,0);
        int prior=-1;
        for (int i=0;i<=n;++i) {
            const P p=k(i==n?t1:t0+(t1-t0)*i/n);
            P r;
            bool ok=false;
            if (prior>=0) { r=newton(table[std::size_t(prior)],p); ok=op(r,p); }
            if (!ok) {
                try { r=chart.uv(p); ok=true; }
                catch (const Unsupported&) {}
            }
            if (ok) { table[std::size_t(i)]=r; good[std::size_t(i)]=1; prior=i; }
        }
        if (n>0) { leave_pole(k,0,1); leave_pole(k,n,n-1); }
    }
    // In a pole the parameter along the collapsed side is undetermined, and any value of it passes: there the table gets the one at
    // which the edge arrives, that of a point just before it. With another one the searches near the pole start on another line of
    // the patch, and where p has no component along that side they stay there: the integrand then has a jump that is not in the edge.
    void leave_pole(const Curve& k,int i,int next) {
        const auto at=std::size_t(i),beside=std::size_t(next);
        if (!good[at] || !good[beside]) return;
        const Jet j=chart.surface_area(table[at].x,table[at].y);
        const double du=norm(j.du),dv=norm(j.dv);
        if (std::min(du,dv)>1e-12*std::max(du,dv)) return; // control points in one place, up to rounding
        const P p=k(i?t1-1e-5*(t1-t0):t0+1e-5*(t1-t0)),q=newton(table[beside],p);
        if (!op(q,p)) return;
        if (du<dv) table[at].x=q.x; else table[at].y=q.y;
    }
    // Start on the line between the two surrounding table points (or at the nearest good one).
    P uv(double t,P p) const {
        const int n=int(table.size())-1;
        P r;
        bool start=false;
        if (n>0) {
            const double x=std::clamp((t-t0)/(t1-t0)*n,0.,double(n));
            const int i=std::min(int(x),n-1);
            const double f=x-i;
            if (good[std::size_t(i)] && good[std::size_t(i)+1]) {
                const P a=table[std::size_t(i)],b=table[std::size_t(i)+1];
                r=P{a.x+(b.x-a.x)*f,a.y+(b.y-a.y)*f,0};
                start=true;
            } else if (good[std::size_t(f<.5?i:i+1)]) { r=table[std::size_t(f<.5?i:i+1)]; start=true; }
        } else if (good[0]) { r=table[0]; start=true; }
        if (start) {
            r=newton(r,p);
            if (op(r,p)) return r;
        }
        return chart.uv(p);
    }
};
M along_degenerate_sides(const Solid& g,const Field& v,const Chart& chart,P o,const Row* ku,const Row* kv);
// A patch with inner knots is only finitely smooth across a knot line: the fan is then split where a ray
// crosses a knot line (inner integral) and where the edge crosses a knot line or the ray passes through a
// crossing of knot lines (boundary integral). Every piece is then smooth.
M bounded_knots(const Solid& g,const Field& v) {
    auto curve=[&](int i)->const Curve& {return g.edges[std::abs(i)-1].curve;};
    Chart chart(v,curve(v.loops.front().front())(.5));
    const Row ku=inner_knots(v.patch.ku),kv=inner_knots(v.patch.kv);
    const P o{.5,.5,0};
    double floor_slab=0; // second attempt: absolute lower bound per piece of a ray
    M s;
    for (auto& loop:v.loops) for (int id:loop) {
        auto& k=curve(id);
        const EdgeChart rk(chart,k);
        auto term=[&](double t) {
            auto [p,d]=k.touch(t);
            auto q=rk.uv(t,p),r=local(chart.surface_area(q.x,q.y),d);
            auto u=q-o;
            double jac=cross(u,r).z*(id>0?1:-1);
            Row h{0,1};
            for (double x:ku) if (u.x!=0) { double a=(x-o.x)/u.x; if (a>1e-12 && a<1-1e-12) h.push_back(a); }
            for (double y:kv) if (u.y!=0) { double a=(y-o.y)/u.y; if (a>1e-12 && a<1-1e-12) h.push_back(a); }
            std::stable_sort(h.begin(),h.end());
            M m;
            for (std::size_t i=1;i<h.size();++i) if (h[i]>h[i-1])
                m+=boundary_integral(h[i-1],h[i],[&](double x) {
                    P a=o+u*x;
                    return flux(chart.surface_area(a.x,a.y),v.around)*(x*jac);
                },0,floor_slab/(h[i]-h[i-1]));
            return m;
        };
        // Sign changes of: edge minus knot line, and the ray relative to every crossing.
        auto values=[&](double t) {
            P q=rk.uv(t,k(t));
            Row f;
            for (double x:ku) f.push_back(q.x-x);
            for (double y:kv) f.push_back(q.y-y);
            for (double x:ku) for (double y:kv) f.push_back((x-o.x)*(q.y-o.y)-(y-o.y)*(q.x-o.x));
            return f;
        };
        for (std::size_t j=1;j<k.k.size();++j) {
            const double a=k.k[j-1],b=k.k[j];
            if (!(a<b)) continue;
            Row fraction{a,b};
            constexpr int n=16;
            Row prior=values(a);
            for (int i=1;i<=n;++i) {
                const double t0=a+(b-a)*(i-1)/n,t1=i==n?b:a+(b-a)*i/n;
                Row t_now=values(t1);
                for (std::size_t c=0;c<t_now.size();++c) {
                    if (!((prior[c]<0 && t_now[c]>0) || (prior[c]>0 && t_now[c]<0))) continue;
                    double lo=t0,hi=t1;
                    const bool rises=t_now[c]>0;
                    for (int it=0;it<50;++it) {
                        const double m=(lo+hi)/2;
                        ((values(m)[c]>0)==rises?hi:lo)=m;
                    }
                    const double w=(lo+hi)/2;
                    if (w>a+1e-12*(b-a) && w<b-1e-12*(b-a)) fraction.push_back(w);
                }
                prior=std::move(t_now);
            }
            std::stable_sort(fraction.begin(),fraction.end());
            for (std::size_t i=1;i<fraction.size();++i)
                if (fraction[i]>fraction[i-1]) {
                    try { s+=boundary_integral(fraction[i-1],fraction[i],term); }
                    catch (const Unsupported&) {
                        // Second attempt, as in the plain fan: on a very short cell of the edge (a rolling ball
                        // face with a narrow piece between two knot lines) the rounding noise of the inner
                        // integrals and of the derivative of the edge (a fit through points 1e-5 apart) stays
                        // above the relative bound. Lower bound 1e-10 of the magnitude of the integrand, and
                        // for the whole cell 1e-13 of the size cubed.
                        double magnitude=0,size=1;
                        for (int c=0;c<=32;++c) {
                            const double tc=fraction[i-1]+(fraction[i]-fraction[i-1])*c/32;
                            auto [p,d]=k.touch(tc);
                            size=std::max(size,1+norm(p));
                            auto q=rk.uv(tc,p),r=local(chart.surface_area(q.x,q.y),d);
                            auto u=q-o;
                            const double jj=std::abs(u.x*r.y)+std::abs(u.y*r.x);
                            for (double h:{0.,.5,1.}) {
                                M f=flux(chart.surface_area(o.x+u.x*h,o.y+u.y*h),v.around);
                                magnitude=std::max(magnitude,(std::abs(f.v)+std::abs(f.a))*jj);
                            }
                        }
                        const double length=fraction[i]-fraction[i-1];
                        // A ray that crosses a narrow cell of the patch (same cause: the derivative of the
                        // patch is noise there at 1e-8): per piece of the ray 1e-12 of the size cubed.
                        floor_slab=1e-12*size*size*size;
                        struct Back { double& x; ~Back() { x=0; } } back{floor_slab};
                        s+=boundary_integral(fraction[i-1],fraction[i],term,0,std::max(1e-10*magnitude,1e-13*size*size*size/length));
                    }
                }
        }
    }
    // The piece along a degenerate side (a loop through the pole), as in the plain fan: without that piece the
    // split fan silently measured a trimmed quarter of a sphere with the pole as corner a quarter too small
    // (found by the self-check of cutting with a plane).
    s+=along_degenerate_sides(g,v,chart,o,&ku,&kv);
    return s;
}
// Strips instead of a fan, for a patch with many knot lines in one direction (a rolling ball face along a long
// edge, a ruled surface): a ray of the fan crosses nearly all of them, a strip along the other direction none.
// With G(u, v) = the integral of the flux along the strip from the middle (dG/dv = flux) the integral over the
// face is the contour integral of -G du (Green); in the other direction +G dv. The edge breaks where it crosses
// a knot line. A cell of the patch or of the edge narrower than 1e-4 is rounding noise in the derivative (a fit
// through points 1e-5 apart): there an absolute lower bound holds (1e-12 of the size cubed per piece of a
// strip, 1e-13 per piece of the edge) next to the relative bound. If a piece of the edge still fails, a second
// attempt with that lower bound for all its strips.
M bounded_strips(const Solid& g,const Field& v) {
    auto curve=[&](int i)->const Curve& {return g.edges[std::abs(i)-1].curve;};
    Chart chart(v,curve(v.loops.front().front())(.5));
    const Row ku=inner_knots(v.patch.ku),kv=inner_knots(v.patch.kv);
    const bool along_v=ku.size()>=kv.size(); // the strip runs along v (fixed u)
    const Row& transverse=along_v?ku:kv;          // knots of the fixed parameter
    const Row& along=along_v?kv:ku;          // knots that a strip crosses
    constexpr double middle=.5,narrow=1e-4;
    double size=1;
    for (auto& row:v.patch.p) for (P p:row) size=std::max(size,1+norm(p));
    const double ground=1e-12*size*size*size;
    bool everywhere=false; // second attempt: the lower bound for every piece
    // Width of the knot span of the fixed parameter around x.
    auto cell=[&](double x) {
        auto it=std::upper_bound(transverse.begin(),transverse.end(),x);
        const double hi=it==transverse.end()?1.:*it,lo=it==transverse.begin()?0.:*std::prev(it);
        return hi-lo;
    };
    M s;
    for (auto& loop:v.loops) for (int id:loop) {
        auto& k=curve(id);
        const EdgeChart rk(chart,k);
        auto term=[&](double t) {
            auto [p,d]=k.touch(t);
            auto q=rk.uv(t,p),r=local(chart.surface_area(q.x,q.y),d);
            const double fixed=along_v?q.x:q.y,end=along_v?q.y:q.x;
            // Integrate ascending; from the middle downward the sign reverses.
            const double factor=(along_v?-r.x:r.y)*(id>0?1:-1)*(end<middle?-1:1);
            Row h{middle,end};
            for (double x:along) if ((x-middle)*(x-end)<0) h.push_back(x);
            std::stable_sort(h.begin(),h.end());
            const bool noise=everywhere || cell(fixed)<narrow;
            M m;
            for (std::size_t i=1;i<h.size();++i) if (h[i]>h[i-1]) {
                const double w=h[i]-h[i-1];
                m+=boundary_integral(h[i-1],h[i],[&](double x) {
                    return flux(along_v?chart.surface_area(fixed,x):chart.surface_area(x,fixed),v.around)*factor;
                },0,noise || w<narrow?ground/w:0.);
            }
            return m;
        };
        auto values=[&](double t) {
            P q=rk.uv(t,k(t));
            Row f;
            for (double x:ku) f.push_back(q.x-x);
            for (double y:kv) f.push_back(q.y-y);
            return f;
        };
        for (std::size_t j=1;j<k.k.size();++j) {
            const double a=k.k[j-1],b=k.k[j];
            if (!(a<b)) continue;
            Row fraction{a,b};
            constexpr int n=16;
            Row prior=values(a);
            for (int i=1;i<=n;++i) {
                const double t0=a+(b-a)*(i-1)/n,t1=i==n?b:a+(b-a)*i/n;
                Row t_now=values(t1);
                for (std::size_t c=0;c<t_now.size();++c) {
                    if (!((prior[c]<0 && t_now[c]>0) || (prior[c]>0 && t_now[c]<0))) continue;
                    double lo=t0,hi=t1;
                    const bool rises=t_now[c]>0;
                    for (int it=0;it<50;++it) {
                        const double m=(lo+hi)/2;
                        const P q=rk.uv(m,k(m));
                        const double f=c<ku.size()?q.x-ku[c]:q.y-kv[c-ku.size()];
                        ((f>0)==rises?hi:lo)=m;
                    }
                    const double w=(lo+hi)/2;
                    if (w>a+1e-12*(b-a) && w<b-1e-12*(b-a)) fraction.push_back(w);
                }
                prior=std::move(t_now);
            }
            std::stable_sort(fraction.begin(),fraction.end());
            for (std::size_t i=1;i<fraction.size();++i) if (fraction[i]>fraction[i-1]) {
                const double length=fraction[i]-fraction[i-1];
                const double tm=(fraction[i-1]+fraction[i])/2;
                const P q=rk.uv(tm,k(tm));
                if (b-a<narrow || cell(along_v?q.x:q.y)<narrow) {
                    s+=boundary_integral(fraction[i-1],fraction[i],term,0,.1*ground/length);
                    continue;
                }
                try { s+=boundary_integral(fraction[i-1],fraction[i],term); }
                catch (const Unsupported&) {
                    everywhere=true;
                    struct Back { bool& x; ~Back() { x=false; } } back{everywhere};
                    s+=boundary_integral(fraction[i-1],fraction[i],term,0,4*ground);
                }
            }
        }
    }
    return s;
}
}
double extent(const Patch& l) {
    double size=1;
    for (auto& row:l.p) for (P q:row) size=std::max(size,norm(q));
    return size;
}
std::vector<Side> degenerate_sides(const Patch& l,double size) {
    const std::size_t nu=l.p.size(),nv=l.p.front().size();
    std::vector<Side> out;
    auto check=[&](int axis,std::size_t fixed,double w) {
        auto at=[&](std::size_t i) { return axis==0?l.p[fixed][i]:l.p[i][fixed]; };
        for (std::size_t i=1;i<(axis==0?nv:nu);++i) if (norm(at(i)-at(0))>1e-12*size) return;
        out.push_back({axis,w,at(0)});
    };
    check(0,0,0); check(0,nu-1,1); check(1,0,0); check(1,nv-1,1);
    return out;
}
namespace {
// On the patch every edge starts where the one before it ends, except in a degenerate side. A jump elsewhere is a piece of the boundary
// that no edge covers (the apex of a cone whose control points lie apart: the solid is open there), and the fan would leave out the
// region behind it.
void require_closed(const Solid& g,const Field& v) {
    const double size=extent(v.patch);
    const auto poles=degenerate_sides(v.patch,size);
    auto curve=[&](int i)->const Curve& {return g.edges[std::abs(i)-1].curve;};
    Chart chart(v,curve(v.loops.front().front())(.5));
    for (auto& loop:v.loops) for (std::size_t i=0;i<loop.size();++i) {
        const int a=loop[i],b=loop[(i+1)%loop.size()];
        const Curve &ka=curve(a),&kb=curve(b);
        const P p=a>0?ka.p.back():ka.p.front();
        if (std::any_of(poles.begin(),poles.end(),[&](const Side& z){return norm(p-z.point)<=1e-9*size;})) continue;
        auto beside=[&](const Curve& k,bool end) { const double t0=k.k.front(),t1=k.k.back(); return chart.uv(k(end?t1-1e-5*(t1-t0):t0+1e-5*(t1-t0))); };
        const P q=beside(ka,a>0),r=beside(kb,b<0)-q;
        if (norm(r)<=1e-2) continue;
        // The area of the sector of the fan that is left out. Across a strip narrower than the resolution the parameter means nothing.
        const P o{.5,.5,0};
        double most=0;
        for (double s:{0.,.5,1.}) for (double t:{.25,.5,.75}) {
            const P x=o+(q+r*s-o)*t;
            const Jet j=chart.surface_area(x.x,x.y);
            most=std::max(most,norm(cross(j.du,j.dv)));
        }
        const double area=std::abs(cross(q-o,r).z)/2*most;
        if (tracing()) std::fprintf(stderr,"fan: jump %g, area %g between edges %d and %d\n",norm(r),area,a,b);
        require(area<=Solid::resolution*size,"boundary of a face does not close on its surface: a side of the patch without an edge");
    }
}
// A loop through a degenerate side of the patch (the pole of a sphere or the apex of a cone, where a whole side
// of the patch is one point): there the chart jumps from the parameter at which one edge arrives to the one at
// which the next leaves. In the chart the boundary of the region then runs along that side; that piece counts
// in the fan (the flux is zero there, the rays toward it are not). Without a jump nothing changes. With knots
// (the split fan): every ray split where it crosses an inner knot of the patch, as there.
M along_degenerate_sides(const Solid& g,const Field& v,const Chart& chart,P o,const Row* ku=nullptr,const Row* kv=nullptr) {
    const auto& l=v.patch;
    const double size=extent(l);
    const auto degenerate=degenerate_sides(l,size);
    M s;
    if (degenerate.empty()) return s;
    auto curve=[&](int i)->const Curve& {return g.edges[std::abs(i)-1].curve;};
    // Parameter in the chart at which an edge arrives in its end point (end) or start point: extrapolated
    // linearly from two points just before it (in the point itself the chart is undetermined).
    auto bound=[&](const Curve& k,bool end) {
        const double h1=1e-5,h2=2e-5;
        const P a=chart.uv(k(end?1-h1:h1)),b=chart.uv(k(end?1-h2:h2));
        return a*2.-b;
    };
    // For a short edge (a piece of 6e-7 mm to the pole, from an intersection point close to the pole) those
    // points lie so close to the pole that every first parameter satisfies the projection: the chart says
    // nothing there any more, and the fan silently measured a wrong piece. Then take the parameter from the
    // tangent direction of the edge in the pole: along the degenerate side the derivative across the side is a
    // direction in the tangent plane that turns with the parameter along the side (on a surface of revolution
    // the meridian); the edge arrives where that direction is its own. If that fails, refuse.
    auto via_tangent=[&](const Curve& k,bool end,const Side& z)->P {
        P T=k.touch(end?1.:0.).second*(end?-1.:1.);
        require(norm(T)>0,"trim: edge without direction in a pole");
        auto D=[&](double s) {
            const Jet j=z.axis==0?l(z.w,s):l(s,z.w);
            const P d=z.axis==0?j.du:j.dv;
            return z.w==0?d:d*-1.;
        };
        const P d0=D(0),dm=D(.5);
        P n=cross(d0,dm);
        require(norm(d0)>0 && norm(n)>0,"trim: chart undetermined in a pole");
        n=n/norm(n);
        const P e1=d0/norm(d0),e2=cross(n,e1);
        auto angle=[&](P d) { return dmath::atan2(dot(d,e2),dot(d,e1)); };
        const double target=angle(T),end_angle=angle(D(1));
        require(target>=-1e-12 && target<=end_angle+1e-12 && end_angle>0,
            "trim: edge arrives in a pole outside the patch");
        double lo=0,hi=1;
        for (int it=0;it<60;++it) { const double m=(lo+hi)/2; (angle(D(m))<target?lo:hi)=m; }
        const double s=(lo+hi)/2;
        return z.axis==0?P{z.w,s,0}:P{s,z.w,0};
    };
    auto arrival=[&](const Curve& k,bool end,const Side& z) {
        if (norm(k(end?1-2e-5:2e-5)-z.point)<1e-10*size) return via_tangent(k,end,z);
        return bound(k,end);
    };
    for (auto& loop:v.loops) for (std::size_t i=0;i<loop.size();++i) {
        const int a=loop[i],b=loop[(i+1)%loop.size()];
        const Curve& ka=curve(a);
        const P p=a>0?ka.p.back():ka.p.front();
        for (auto& z:degenerate) {
            if (norm(p-z.point)>1e-9*size) continue;
            P qa=arrival(ka,a>0,z),qb=arrival(curve(b),b<0,z);
            (z.axis==0?qa.x:qa.y)=z.w;
            (z.axis==0?qb.x:qb.y)=z.w;
            qa.z=qb.z=0;
            const P r=qb-qa;
            if (!(norm(r)>1e-9)) break;
            if (tracing())
                std::fprintf(stderr,"fan: degenerate side %d=%g from (%.6f,%.6f) to (%.6f,%.6f)\n",z.axis,z.w,qa.x,qa.y,qb.x,qb.y);
            s+=boundary_integral(0,1,[&](double t) {
                const P q=qa+r*t,u=q-o;
                const double jac=cross(u,r).z;
                Row h{0,1};
                if (ku) for (double x:*ku) if (u.x!=0) { double a=(x-o.x)/u.x; if (a>1e-12 && a<1-1e-12) h.push_back(a); }
                if (kv) for (double y:*kv) if (u.y!=0) { double a=(y-o.y)/u.y; if (a>1e-12 && a<1-1e-12) h.push_back(a); }
                std::stable_sort(h.begin(),h.end());
                M m;
                for (std::size_t i=1;i<h.size();++i) if (h[i]>h[i-1])
                    m+=boundary_integral(h[i-1],h[i],[&](double x) {
                        const P a=o+u*x;
                        return flux(chart.surface_area(a.x,a.y),v.around)*(x*jac);
                    });
                return m;
            });
            break;
        }
    }
    return s;
}
// A planar face, per unit of the parameter of an edge at q with derivative r: volume and area by the fan. First moments without one:
// X = c + x a + y b is linear in the chart, so the integrand X_k^2 / 2 n_k is a polynomial with an antiderivative in a, F(a, b) =
// n_k / 2 * a (B² + A a B + A² a² / 3) with A = x_k, B = c_k + y_k b. Green: the integral over the face is the contour integral of F db.
M planar(const Chart& chart,const Field& v,P q,P r,double sense) {
    const Jet j=chart.surface_area(q.x,q.y);
    M f=flux(j,v.around)*(cross(q,r).z*sense*.5);
    const P n=cross(chart.x,chart.y),B=v.c+chart.y*q.y,&A=chart.x;
    const double a=q.x;
    auto F=[&](double A,double B,double n) { return a*(B*B+A*a*B+A*A*a*a/3)*n/2; };
    f.m=P{F(A.x,B.x,n.x),F(A.y,B.y,n.y),F(A.z,B.z,n.z)}*(r.y*sense);
    return f;
}
M bounded(const Solid& g,const Field& v) {
    auto curve=[&](int i)->const Curve& {return g.edges[std::abs(i)-1].curve;};
    Chart chart(v,curve(v.loops.front().front())(.5));
    M s;
    // A directed fan in the parameter chart. Sectors that overlap outside the loop cancel too, as do the holes.
    P o=v.patch.gu?P{.5,.5,0}:P{};
    const bool flat=!v.patch.gu && !v.radius;
    for (auto& loop:v.loops) for (int id:loop) {
        auto& k=curve(id);
        auto term=[&](double t) {
            auto [p,d]=k.touch(t);
            auto q=chart.uv(p),r=local(chart.surface_area(q.x,q.y),d);
            if (flat) return planar(chart,v,q,r,id>0?1:-1);
            auto u=q-o;
            double jac=cross(u,r).z*(id>0?1:-1);
            return boundary_integral(0,1,[&](double h) {
                P a=o+u*h;
                return flux(chart.surface_area(a.x,a.y),v.around)*(h*jac);
            });
        };
        // Second attempt if a cell does not converge. The integrand is a difference of products (u x r): where
        // it becomes zero, the rounding noise of those products remains. Lower bound 1e-10 of their magnitude.
        // A cell that contributes nothing is only noise: an edge that in the chart runs straight through the
        // center of the fan (u parallel to r), or a knot span in which the edge stays at one point (a span of
        // 1e-16 after clipping), or a cell whose contribution stays below 1e-12 of the size cubed (a nearly
        // degenerate piece of a marched intersection line: there the integrand is noise on noise). An edge
        // point may then lie up to 1e-6 off the patch (fitting error of an approximated rolling ball face), and
        // the ray of the fan is split where it crosses an inner knot of the patch (a seam with a kink in the
        // derivative).
        auto term_knots=[&](double t) {
            auto [p,d]=k.touch(t);
            auto q=chart.uv(p),r=local(chart.surface_area(q.x,q.y),d);
            if (flat) return planar(chart,v,q,r,id>0?1:-1);
            auto u=q-o;
            double jac=cross(u,r).z*(id>0?1:-1);
            std::vector<double> h{0,1};
            if (v.patch.gu) for (int axis=0;axis<2;++axis) {
                const double c=axis?o.y:o.x,du=axis?u.y:u.x;
                if (du!=0) for (double kn:axis?v.patch.kv:v.patch.ku) {
                    const double x=(kn-c)/du;
                    if (kn>0 && kn<1 && x>0 && x<1) h.push_back(x);
                }
            }
            std::stable_sort(h.begin(),h.end());
            M sum;
            for (std::size_t i=1;i<h.size();++i) if (h[i]>h[i-1])
                sum+=boundary_integral(h[i-1],h[i],[&](double x) {
                    P a=o+u*x;
                    return flux(chart.surface_area(a.x,a.y),v.around)*(x*jac);
                });
            return sum;
        };
        auto second=[&](double a,double b) {
            chart.tol=1e-6;
            bool radial=true,point=true;
            double magnitude=0,size=1;
            const P p0=k(a);
            for (int i=0;i<=32;++i) {
                auto [p,d]=k.touch(a+(b-a)*i/32);
                auto q=chart.uv(p),r=local(chart.surface_area(q.x,q.y),d);
                auto u=q-o;
                const double j=std::abs(u.x*r.y)+std::abs(u.y*r.x);
                radial=radial && std::abs(cross(u,r).z)<=1e-9*j;
                point=point && norm(p-p0)<=1e-12*(1+norm(p0));
                size=std::max(size,1+norm(p));
                for (double h:{0.,.5,1.}) {
                    M f=flux(chart.surface_area(o.x+u.x*h,o.y+u.y*h),v.around);
                    magnitude=std::max(magnitude,(std::abs(f.v)+std::abs(f.a))*j);
                }
            }
            const bool nothing=radial || point || (b-a)*magnitude<=1e-12*size*size*size;
            // The first moments of a planar face come from the contour, not from the fan: there such an edge does count.
            M m;
            if (!nothing || flat) m=boundary_integral(a,b,term_knots,0,nothing?INFINITY:1e-10*magnitude);
            if (nothing) m=M{0,0,0,0,m.m,m.dm};
            chart.tol=1e-7;
            return m;
        };
        // The first moments of a planar face, when they count: the integrand F(a, b) db/dt carries the rounding of its terms, and along an
        // edge where a or db/dt is exactly zero (an edge through the origin of the chart, or parallel to a) it is only that noise, above
        // the fixed lower bound of the quadrature (1e-10 per unit of the parameter). Lower bound here: 1e-13 of the magnitude of the
        // terms, (|c| + w + 1)² w |r| with w = |a| + |b| + 1, sampled per cell (the rounding of the integrand with an ample margin, not a
        // tolerance on the result).
        for (std::size_t j=1;j<k.k.size();++j)
            if (k.k[j-1]<k.k[j]) {
                M m;
                if (flat && moment_scale>0) {
                    double magnitude=0;
                    for (int i=0;i<=16;++i) {
                        auto [p,d]=k.touch(k.k[j-1]+(k.k[j]-k.k[j-1])*i/16);
                        const P q=chart.uv(p),r=local(chart.surface_area(q.x,q.y),d);
                        const double w=std::abs(q.x)+std::abs(q.y)+1;
                        const double X=norm(v.c)+w+1;
                        magnitude=std::max(magnitude,X*X*w*norm(r));
                    }
                    m=boundary_integral(k.k[j-1],k.k[j],term,0,1e-13*magnitude);
                } else {
                    try { m=boundary_integral(k.k[j-1],k.k[j],term); }
                    catch (const Unsupported&) { m=second(k.k[j-1],k.k[j]); }
                }
                if (tracing()) {
                    const P a=chart.uv(k(k.k[j-1])),b=chart.uv(k(k.k[j]));
                    std::fprintf(stderr,"fan: edge %d span %zu uv (%.6f,%.6f)->(%.6f,%.6f) v %.9g a %.9g\n",id,j,a.x,a.y,b.x,b.y,m.v,m.a);
                }
                s+=m;
            }
    }
    if (v.patch.gu) s+=along_degenerate_sides(g,v,chart,o);
    return s;
}
}
namespace {
const Curve& edges_curve(const Solid& g,int id) { return g.edges[std::abs(id)-1].curve; }
// Does face v lie on both sides of an inner knot line of its patch? Then rays of the fan cross that line, and the integrand
// has a kink there (a patch is only finitely smooth over a knot line). Two Gauss rules can then agree while both are
// wrong: the half turn of a ring of 190 degrees got an area 1.5e-6 off (relative), ten times the bound that was reported.
bool spans_knot_line(const Solid& g,const Field& v) {
    const Row ku=inner_knots(v.patch.ku),kv=inner_knots(v.patch.kv);
    if (ku.empty() && kv.empty()) return false;
    constexpr double far=1e300,beside=1e-9;
    P lo{far,far,0},hi{-far,-far,0};
    Chart chart(v,edges_curve(g,v.loops.front().front())(.5));
    for (auto& loop:v.loops) for (int id:loop) {
        const auto& k=edges_curve(g,id);
        for (std::size_t j=1;j<k.k.size();++j) {
            const double a=k.k[j-1],b=k.k[j];
            if (!(a<b)) continue;
            constexpr int n=16;
            for (int i=0;i<=n;++i) {
                P q;
                try { q=chart.uv(k(a+(b-a)*i/n)); } catch (const Unsupported&) { return false; } // the plain fan decides
                lo.x=std::min(lo.x,q.x); hi.x=std::max(hi.x,q.x);
                lo.y=std::min(lo.y,q.y); hi.y=std::max(hi.y,q.y);
            }
        }
    }
    for (double x:ku) if (lo.x<x-beside && hi.x>x+beside) return true;
    for (double y:kv) if (lo.y<y-beside && hi.y>y+beside) return true;
    return false;
}
// Does the only loop of a patch follow exactly the boundary of the patch (through the four corners, every edge
// point on a side)? Then the face is the whole patch, also if the edge curves are other curves (exact circles
// on a fitted ruled surface). Only as a fallback: a corner with a cusp (the derivative of the patch zero) makes
// the boundary integral of the fan singular, the quadrature over the patch not.
bool loop_is_edge(const Solid& g,const Field& v) {
    if (!v.patch.gu || v.loops.size()!=1) return false;
    double size=1;
    for (auto& row:v.patch.p) for (P q:row) size=std::max({size,std::abs(q.x),std::abs(q.y),std::abs(q.z)});
    const double tol=1e-9*size;
    Chart chart(v,edges_curve(g,v.loops.front().front())(.5));
    int angles=0;
    for (double u:{0.,1.}) for (double w:{0.,1.}) {
        P c=v.patch(u,w).p;
        for (int id:v.loops.front()) {
            const auto& k=edges_curve(g,id);
            if (norm(k(0)-c)<=tol || norm(k(1)-c)<=tol) { ++angles; break; }
        }
    }
    if (angles!=4) return false;
    for (int id:v.loops.front()) {
        const auto& k=edges_curve(g,id);
        for (int i=0;i<=16;++i) {
            P q=k(i/16.),w=chart.uv(q);
            const double z=std::min({std::abs(w.x),std::abs(1-w.x),std::abs(w.y),std::abs(1-w.y)});
            if (!(z<=1e-9) || !(norm(v.patch(w.x,w.y).p-q)<=tol)) return false;
        }
    }
    return true;
}
}
namespace { Build sum_of_faces(const Solid&); }
Build Solid::measure_and_triangulate(bool with_mesh,bool any_sense) const {
    check();
    const bool time=environment_set("WKERN_CLOCK");
    const auto t0=std::chrono::steady_clock::now();
    auto since=[](auto t){ return std::chrono::duration<double>(std::chrono::steady_clock::now()-t).count(); };
    Build b=measure_faces();
    require((any_sense || b.m.v>0) && std::isfinite(b.m.v+b.m.a),"shell without positive volume");
    if (time) std::fprintf(stderr,"measurement: quadrature %.3f s\n",since(t0));
    if (with_mesh) b.mesh=triangulate(*this);
    if (time) std::fprintf(stderr,"measurement: with mesh %.3f s\n",since(t0));
    return b;
}
Build Solid::measure_faces() const {
    // What two faces leave open along their edge, within its deviation, counts times the distance to the point the integrals are taken
    // about. That is the origin, except for a solid farther from it than its own size: then a whole point in its middle (whole, so that
    // moving it there is exact).
    P lo{1e300,1e300,1e300},hi=lo*-1.;
    for (auto& e:edges) for (P p:e.curve.p) {
        lo={std::min(lo.x,p.x),std::min(lo.y,p.y),std::min(lo.z,p.z)};
        hi={std::max(hi.x,p.x),std::max(hi.y,p.y),std::max(hi.z,p.z)};
    }
    if (const P c=(lo+hi)*.5; !edges.empty() && norm(c)>norm(hi-lo)) {
        const P whole{std::nearbyint(c.x),std::nearbyint(c.y),std::nearbyint(c.z)};
        Solid near=*this;
        near.move(whole*-1.);
        Build b=sum_of_faces(near);
        b.m.m=b.m.m+whole*b.m.v;
        b.m.dm+=norm(whole)*b.m.dv;
        return b;
    }
    return sum_of_faces(*this);
}
namespace {
Build sum_of_faces(const Solid& g) {
    const auto& fields=g.fields;
    Build b;
    const bool time=environment_set("WKERN_CLOCK");
    auto since=[](auto t){ return std::chrono::duration<double>(std::chrono::steady_clock::now()-t).count(); };
    // The shuffle test measures the faces in another order; the sum stays in the order of the faces.
    std::vector<M> per_face(fields.size());
    std::vector<const char*> route(fields.size(),"fan");
    for (std::size_t vi:shake::order(fields.size())) {
        auto& v=fields[vi];
        auto tv=std::chrono::steady_clock::now();
        M m;
        try {
        try {
        std::optional<M> along_edges;
        try { along_edges=revolved(g,v); }
        catch (const Unsupported& x) { // then as any other patch
            if (time) std::fprintf(stderr,"measurement: face %zu along its edges: %s\n",vi,x.what());
        }
        if (!along_edges && v.patch.gu && !v.complete) require_closed(g,v);
        if (along_edges) { m=*along_edges; route[vi]="edges"; }
        else if (v.complete) { m=complete(v); route[vi]="full"; }
        else if (v.patch.gu && (!inner_knots(v.patch.ku).empty() || !inner_knots(v.patch.kv).empty())) {
            // Many knot lines in one direction (a rolling ball face along a long edge, a ruled surface): at
            // once strips along the other direction (see bounded_strips); the fan refines there for long across
            // the knot lines before giving up. Otherwise first the plain fan (existing results stay equal),
            // then the split one. Work bound of the plain fan: the cases of the bank that succeed with it need
            // at most a few hundred partial integrals; above that it gives up (the split fan follows).
            struct Bound { Bound() { edge_work=0; edge_bound=2000; } ~Bound() { edge_bound=-1; } };
            bool succeeded=false;
            const std::size_t t_now=inner_knots(v.patch.ku).size(),nv=inner_knots(v.patch.kv).size();
            if (std::max(t_now,nv)>=12 && std::min(t_now,nv)<=2) {
                try { m=bounded_strips(g,v); succeeded=true; route[vi]="strips"; }
                catch (const Unsupported& x) {
                    if (time) std::fprintf(stderr,"measurement: face %zu strips: %s\n",std::size_t(&v-&fields[0]),x.what());
                }
            }
            // A knot line through the face: the split fan at once (see spans_knot_line).
            if (!succeeded && spans_knot_line(g,v)) {
                // If the split fan refuses (a projection of the edge), then the plain one.
                try { m=bounded_knots(g,v); succeeded=true; route[vi]="knots"; }
                catch (const Unsupported&) {}
            }
            if (!succeeded) {
                Bound bound;
                try { m=bounded(g,v); succeeded=true; }
                catch (const Unsupported&) {}
            }
            if (!succeeded) { m=bounded_knots(g,v); route[vi]="knots"; }
        } else m=bounded(g,v);
        } catch (const Unsupported&) {
            if (!loop_is_edge(g,v)) throw;
            m=complete(v);
        }
        } catch (const std::exception& x) {
            if (time) {
                std::fprintf(stderr,"measurement: face %zu %s fails: %s; patch %dx%d poles %zux%zu knots %zu %zu\n",std::size_t(&v-&fields[0]),
                             v.patch.gu?"patch":v.radius?"cylinder":"plane",x.what(),v.patch.gu,v.patch.gv,v.patch.p.size(),
                             v.patch.p.empty()?0:v.patch.p[0].size(),v.patch.ku.size(),v.patch.kv.size());
                for (auto& l:v.loops) for (int id:l) {
                    auto& k=edges_curve(g,id);
                    std::fprintf(stderr,"   edge %d degree %d poles %zu (%.4f,%.4f,%.4f)-(%.4f,%.4f,%.4f)\n",id,k.g,k.p.size(),
                                 k.p.front().x,k.p.front().y,k.p.front().z,k.p.back().x,k.p.back().y,k.p.back().z);
                }
            }
            throw;
        }
        if (tracing())
            std::fprintf(stderr,"measurement: face %zu %s route %s v %.9g a %.9g full %d\n",vi,v.patch.gu?"patch":v.radius?"cylinder":"plane",
                         route[vi],m.v,m.a,int(v.complete));
        require(m.a>0,"the edges of a face run the wrong way round on its surface, or bound no area");
        if (time && since(tv)>.02) {
            std::size_t cells=0,edges=0;
            for (auto& l:v.loops) for (int id:l) {
                auto& k=edges_curve(g,id);
                ++edges;
                for (std::size_t j=1;j<k.k.size();++j) cells+=k.k[j]>k.k[j-1];
            }
            std::fprintf(stderr,"measurement: face %zu %s %.3f s area %.3f, %zu edges with %zu spans\n",std::size_t(&v-&fields[0]),
                         v.patch.gu?"patch":v.radius?"cylinder":"plane",since(tv),m.a,edges,cells);
            if (environment_set("WKERN_CLOCK_EDGES")) for (auto& l:v.loops) for (int id:l) {
                auto& k=edges_curve(g,id);
                std::size_t n=0;
                for (std::size_t j=1;j<k.k.size();++j) n+=k.k[j]>k.k[j-1];
                std::fprintf(stderr,"   edge %d degree %d spans %zu poles %zu (%.3f,%.3f,%.3f)-(%.3f,%.3f,%.3f)\n",id,k.g,n,k.p.size(),
                             k.p.front().x,k.p.front().y,k.p.front().z,k.p.back().x,k.p.back().y,k.p.back().z);
            }
        }
        per_face[vi]=m;
        static const char* analytic[]={"plane","cylinder","cone","sphere","torus"};
        ++b.faces[v.analytic?analytic[v.analytic->kind]:v.patch.gu?"bspline":v.radius?"cylinder":"plane"];
    }
    for (auto& m:per_face) b.m+=m;
    if (environment_set("WKERN_SHUFFLE_FACES"))
        for (std::size_t i=0;i<per_face.size();++i)
            std::fprintf(stderr,"face %zu %s %s %a %a\n",i,fields[i].patch.gu?"patch":fields[i].radius?"cylinder":"plane",route[i],per_face[i].v,per_face[i].a);
    return b;
}
}

// First moments of the solid (the integral of x, y and z over the volume), with the quadrature stopping by them as well.
P Solid::moment() const {
    double far=0;
    for (auto& e:edges) for (P p:e.curve.p) far=std::max(far,norm(p));
    for (auto& v:fields) far=std::max(far,extent(v.patch));
    struct Back { ~Back() { moment_scale=0; } } back;
    moment_scale=far*far/2+1;
    return measure_and_triangulate(false,true).m.m;
}
}
