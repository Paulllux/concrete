#include "blend/rolling_ball_chart.h"
#include "core/threads.h"
#include <optional>
#include <algorithm>
#include <cmath>
#include <limits>
#include <map>
#include <memory>
#include <cstdio>
#include <cstdint>
#include <cstring>
#include "core/libm.h"
#include "exact/orientation.h"

// Hull to nurbs::Solid: planar faces directly, curved faces as an exact rational patch over their parameter region
// with the analytic surface as STEP label. A face that makes a full turn about its axis (a band) is first divided in
// two along two meridians.
namespace wkern::rolling_ball {
namespace {
P one(P a) { double l=norm(a); require(l>0,"fillet: zero direction"); return a/l; }

// Homogeneous knot insertion (Boehm) in a rational curve.
void add_node(Curve& k,double t) {
    int g=k.g;
    std::size_t s=g;
    while (s+1<k.p.size() && k.k[s+1]<=t) ++s;
    std::vector<P> p; Row w;
    for (std::size_t i=0;i<=k.p.size();++i) {
        if (i+g<=s) { p.push_back(k.p[i]); w.push_back(k.w[i]); continue; }
        if (i>s) { p.push_back(k.p[i-1]); w.push_back(k.w[i-1]); continue; }
        double a=(t-k.k[i])/(k.k[i+g]-k.k[i]);
        double wi=(1-a)*k.w[i-1]+a*k.w[i];
        // Relative to the previous pole: a coordinate both poles share stays exact.
        p.push_back(k.p[i-1]+(k.p[i]-k.p[i-1])*(a*k.w[i]/wi));
        w.push_back(wi);
    }
    k.k.insert(k.k.begin()+s+1,t);
    k.p=std::move(p); k.w=std::move(w);
}
int multiple_of(const Curve& k,double t) { return int(std::count(k.k.begin(),k.k.end(),t)); }
}

Curve arc(P c,P n,P a,P b) {
    n=one(n);
    P x=a-c;
    double rho=norm(x);
    require(rho>0,"fillet: arc without radius");
    P ex=x/rho,ey=cross(n,ex);
    P d=b-c;
    double angle=dmath::atan2(dot(d,ey),dot(d,ex));
    if (angle<=1e-14) angle+=2*pi;
    int m=std::max(1,int(std::ceil(angle/(pi/2)-1e-13)));
    double h=angle/(2*m),w=dmath::cos(h);
    nurbs::Loop parts;
    P previous=a;
    for (int i=0;i<m;++i) {
        double t=2*h*i;
        P mid=c+(ex*dmath::cos(t+h)+ey*dmath::sin(t+h))*(rho/w);
        P end=i+1==m?b:c+(ex*dmath::cos(t+2*h)+ey*dmath::sin(t+2*h))*rho;
        parts.push_back(nurbs::bezier({previous,mid,end},{1,w,1}));
        previous=end;
    }
    return nurbs::chain(parts);
}

Curve sketch_arc(P c,P n,P a,P b) {
    const Curve k=arc(c,n,a,b);
    // Middle pole of the piece from p to q: p + tp l with tp = n x (p - c) and l = ((q - p) x tq).n / (tp x tq).n.
    const P e=one(n);
    auto pole=[&](P p,P q)->std::optional<P> {
        const P tp=cross(e,p-c),tq=cross(e,q-c);
        const double denominator=dot(cross(tp,tq),e);
        if (!(std::abs(denominator)>0)) return std::nullopt;
        return p+tp*(dot(cross(q-p,tq),e)/denominator);
    };
    if (k.p.size()==3) {
        if (auto m=pole(a,b)) { Curve r=k; r.p[1]=*m; return r; }
        return k;
    }
    const P da=a-c,db=b-c;
    if (k.p.size()==5 && da.x==-db.x && da.y==-db.y && da.z==-db.z) {
        const P mid=c+cross(e,da);
        const auto m0=pole(a,mid),m1=pole(mid,b);
        if (!m0 || !m1) return k;
        Curve r=k;
        r.p[1]=*m0; r.p[2]=mid; r.p[3]=*m1;
        return r;
    }
    return k;
}

Curve subcurve(const Curve& k0,double t0,double t1) {
    // A knot inside the part, within the rounding of a parameter from its end, is that end: the cell between the two has no length.
    constexpr double rounding=8*std::numeric_limits<double>::epsilon();
    for (double s:k0.k) if (s>t0 && s<=t0+rounding) t0=s;
    for (double s:k0.k) if (s<t1 && s>=t1-rounding) { t1=s; break; }
    require(t0<t1,"fillet: partial curve too short");
    Curve k=k0;
    for (double t:{t0,t1}) if (t>0 && t<1) while (multiple_of(k,t)<k.g) add_node(k,t);
    std::size_t a=0,b=k.p.size()-1;
    if (t0>0) { a=std::find(k.k.begin(),k.k.end(),t0)-k.k.begin()-1; }
    if (t1<1) { b=std::find(k.k.begin(),k.k.end(),t1)-k.k.begin()-1; }
    Curve r;
    r.g=k.g;
    r.p.assign(k.p.begin()+a,k.p.begin()+b+1);
    r.w.assign(k.w.begin()+a,k.w.begin()+b+1);
    r.k.assign(k.k.begin()+a,k.k.begin()+b+k.g+2);
    // On [0, 1] between the new end knots; the outermost knot plays no part in a clamped curve.
    double lo=r.k[r.g],hi=r.k[r.k.size()-1-r.g];
    for (double& t:r.k) t=(t-lo)/(hi-lo);
    for (int i=0;i<=r.g;++i) { r.k[i]=0; r.k[r.k.size()-1-i]=1; }
    return r;
}

// The curve extended at its start along the polynomial (or rational piece) of its first cell, to the point closest to
// q: the same curve on a longer domain (the poles of the first cell are the blossom of that cell in the new knots),
// again on [0, 1]. Moving a pole would bend it.
Curve extend_begin(const Curve& k,P q) {
    const int g=k.g;
    require(int(k.p.size())>g && k.k.size()==k.p.size()+std::size_t(g)+1,"fillet: curve without a cell to extend");
    struct H { P p; double w; };
    auto poles=[&](double a) {
        std::vector<H> exit_index;
        for (int i=0;i<=g;++i) {
            std::vector<H> d;
            for (int j=0;j<=g;++j) d.push_back({k.p[std::size_t(j)]*k.w[std::size_t(j)],k.w[std::size_t(j)]});
            for (int r=1;r<=g;++r) {
                const double u=r<=g-i?a:k.k[std::size_t(g+r-(g-i))];
                for (int j=g;j>=r;--j) {
                    const double lo=k.k[std::size_t(j)],hi=k.k[std::size_t(j+g-r+1)];
                    const double al=(u-lo)/(hi-lo);
                    d[std::size_t(j)]={d[std::size_t(j-1)].p*(1-al)+d[std::size_t(j)].p*al,d[std::size_t(j-1)].w*(1-al)+d[std::size_t(j)].w*al};
                }
            }
            exit_index.push_back(d[std::size_t(g)]);
        }
        return exit_index;
    };
    auto point=[&](double a) { auto h=poles(a).front(); return h.p/h.w; };
    const double cell=k.k[std::size_t(g)+1]-k.k[std::size_t(g)];
    auto [p0,d0]=k.touch(0);
    require(norm(d0)>0 && cell>0,"fillet: curve without a tangent to extend");
    double a=dot(q-p0,d0)/dot(d0,d0);
    for (int i=0;i<40;++i) {
        const double h=1e-6*cell;
        const P x=point(a),d=(point(a+h)-point(a-h))/(2*h),dd=(point(a+h)-x*2+point(a-h))/(h*h);
        const double denominator=dot(d,d)+dot(x-q,dd);
        if (!(std::abs(denominator)>0)) break;
        const double st=-dot(x-q,d)/denominator;
        a+=st;
        if (std::abs(st)<1e-14*cell) break;
    }
    require(a<0 && (g==1 || a>-2*cell),"fillet: extension of an edge beyond its first cell");
    Curve r=k;
    auto h=poles(a);
    for (int i=0;i<=g;++i) { r.p[std::size_t(i)]=h[std::size_t(i)].p/h[std::size_t(i)].w; r.w[std::size_t(i)]=h[std::size_t(i)].w; }
    for (int i=0;i<=g;++i) r.k[std::size_t(i)]=a;
    const double lo=a,hi=r.k.back();
    for (double& t:r.k) t=(t-lo)/(hi-lo);
    for (int i=0;i<=g;++i) { r.k[std::size_t(i)]=0; r.k[r.k.size()-1-std::size_t(i)]=1; }
    return r;
}

bool circular_arc(const Curve& k,P& c,P& n) {
    if (k.g!=2) return false;
    P a=k(0),m=k(.5),b=k(1);
    P u=m-a,w=b-a;
    if (norm(w)<1e-12*(1+norm(a))) { w=k(.25)-a; u=k(.75)-a; }
    P nn=cross(u,w);
    if (norm(nn)<1e-300) return false;
    double uu=dot(u,u),ww=dot(w,w),uw=dot(u,w),det=uu*ww-uw*uw;
    if (std::abs(det)<1e-300) return false;
    double al=(ww*uu-uw*ww)/(2*det),be=(uu*ww-uw*uu)/(2*det);
    c=a+u*al+w*be;
    double R=norm(a-c);
    for (int i=1;i<16;++i) if (std::abs(norm(k(i/16.)-c)-R)>1e-9*(1+R)) return false;
    // Of a (nearly) full circle a and m are opposite and only their rounding would say how it lies: then the normal from the quarter.
    const P half=cross(a-c,m-c),quarter=cross(a-c,k(.25)-c);
    n=one(norm(half)>=norm(quarter)?half:quarter);
    return true;
}
Curve piece_of(const Curve& k,bool first,bool last,Curve s) {
    s.id=k.id; s.a=first?k.a:0; s.b=last?k.b:0;
    return s;
}
// A part of an edge. A circular arc stays a circular arc in the fixed parametrization of arc(): shared edges then have
// the same curve in both faces and coincide with the edges of a complete patch.
Curve sub_edge(const Curve& k,double t0,double t1) {
    P c,n;
    if (circular_arc(k,c,n)) {
        P a=k(t0),b=k(t1);
        if (norm(a-b)>1e-12*(1+norm(a-c))) return piece_of(k,t0==0,t1==1,arc(c,n,a,b));
    }
    return piece_of(k,t0==0,t1==1,subcurve(k,t0,t1));
}
bool is_circular_arc(const Curve& k) { P c,n; return circular_arc(k,c,n); }

double closest(const Curve& k,P q) {
    double best=1e300,t=0;
    const int n=64;
    for (int i=0;i<=n;++i) {
        double s=double(i)/n,d=norm(k(s)-q);
        if (d<best) { best=d; t=s; }
    }
    for (int i=0;i<40;++i) {
        auto [p,d]=k.touch(t);
        double h=1e-6;
        auto [p2,d2]=k.touch(std::min(1.,t+h));
        double dd=dot(d,d)+dot(p-q,(d2-d)/h);
        if (!(std::abs(dd)>0)) break;
        double st=-dot(p-q,d)/dd;
        double nt=std::clamp(t+st,0.,1.);
        if (std::abs(nt-t)<1e-15) { t=nt; break; }
        t=nt;
    }
    return t;
}

// Foot point of q on a patch (s, su, sv from E) with the full Newton step: the gradient of |s - q|^2 / 2 and its
// Hessian with the second derivatives from differenced first derivatives. The usual step in the tangent plane neglects
// the curvature; at a distance equal to the radius of curvature (the ball of a fillet on a cylinder of the same
// radius) it overshoots by the same amount every time and does not settle. The difference e = q - s is perpendicular
// to both tangent vectors (a real foot point).
bool perpendicular(P e,P su,P sv) {
    const double l=norm(e);
    if (l<=1e-11) return true; // q on the patch
    return std::abs(dot(e,su))<=1e-9*l*norm(su) && std::abs(dot(e,sv))<=1e-9*l*norm(sv);
}
namespace {
bool on_end(double w) { return w<=1e-9 || w>=1-1e-9; }
// No tangent plane, m the product of the derivatives: next to the longest of the two the product is rounding (the control points
// of a collapsed side from another program coincide to 1e-14, not exactly).
bool singular(P su,P sv,P m) {
    const double mm=dot(m,m),l=std::max(dot(su,su),dot(sv,sv));
    return !(mm>1e-30) || mm<=1e-24*l*l;
}
// Normal of a patch (any length), also on a side that is collapsed into a point: there the derivative along the side is zero, and
// the normal is the limit from inside, extrapolated from two steps.
P normal_of(const Patch& patch,double u,double v) {
    const auto j=patch(u,v);
    const P m=cross(j.du,j.dv);
    if (!singular(j.du,j.dv,m) || (!on_end(u) && !on_end(v))) return m;
    const bool across_u=on_end(u) && (!on_end(v) || norm(j.dv)<=norm(j.du));
    auto inside=[&](double h) {
        const auto k=across_u?patch(u<.5?u+h:u-h,v):patch(u,v<.5?v+h:v-h);
        return one(cross(k.du,k.dv));
    };
    return inside(5e-6)*2-inside(1e-5);
}
// How far a foot point may continue past each side of the patch: not at all in a closed direction, nor past a side that is
// collapsed into a point (the continuation is folded back there, with the opposite normal).
void stop_at_poles(Surface::Grid& r) {
    const auto& p=r.patch.p;
    if (r.closed_u) { r.lo_u=0; r.hi_u=1; }
    if (r.closed_v) { r.lo_v=0; r.hi_v=1; }
    auto collapsed=[&](bool row,std::size_t at) {
        const P a=row?p[at][0]:p[0][at];
        for (std::size_t i=0;i<(row?p[at].size():p.size());++i) if (!(norm((row?p[at][i]:p[i][at])-a)<=1e-12*(1+norm(a)))) return false;
        return true;
    };
    if (collapsed(true,0)) r.lo_u=0;
    if (collapsed(true,p.size()-1)) r.hi_u=1;
    if (collapsed(false,0)) r.lo_v=0;
    if (collapsed(false,p[0].size()-1)) r.hi_v=1;
}
// At a singular point of a patch, e from q: true when that is a pole and q lies there. Otherwise the search goes on from inside,
// along the line of the patch that leaves the pole in the direction of q: at the pole itself the parameter along the collapsed
// side says nothing.
template<class E> bool pole_reached(const E& eval,P e,P q,double& u,double& v) {
    require(on_end(u) || on_end(v),"fillet: singular spline face");
    if (norm(e)<=1e-10*(1+norm(q))) return true;
    P s,su,sv;
    eval(u,v,s,su,sv);
    const bool along_u=on_end(u) && (!on_end(v) || norm(sv)<=norm(su)); // the lines that leave the pole
    double& from=along_u?u:v;
    double& which=along_u?v:u;
    const double inward=from<.5?1:-1;
    double most=0,step=1./12,line=std::clamp(which,1./12,11./12);
    for (int i=0;i<=16;++i) {
        eval(along_u?u:i/16.,along_u?i/16.:v,s,su,sv);
        const P d=(along_u?su:sv)*inward;
        if (!(norm(d)>0)) continue;
        if (const double w=dot(e,d)/norm(d);w>most) { most=w; line=i/16.; step=std::clamp(w/norm(d),1e-12,.5); }
    }
    from=from<.5?step:1-step; which=line;
    return false;
}
}
template<class E> bool foot_newton(const E& eval,P q,double& bu,double& bv,double lo,double hi) {
    const double h=1e-6;
    for (int i=0;i<50;++i) {
        P s,su,sv,a,au,av,b,bu2,bv2;
        eval(bu,bv,s,su,sv);
        const P e=s-q;
        const double g1=dot(su,e),g2=dot(sv,e);
        eval(std::clamp(bu+h,lo,hi),bv,a,au,av);
        eval(std::clamp(bu-h,lo,hi),bv,b,bu2,bv2);
        const double hu=std::clamp(bu+h,lo,hi)-std::clamp(bu-h,lo,hi);
        const P suu=(au-bu2)/hu,suv1=(av-bv2)/hu;
        eval(bu,std::clamp(bv+h,lo,hi),a,au,av);
        eval(bu,std::clamp(bv-h,lo,hi),b,bu2,bv2);
        const double hv=std::clamp(bv+h,lo,hi)-std::clamp(bv-h,lo,hi);
        const P svv=(av-bv2)/hv,suv2=(au-bu2)/hv,suv=(suv1+suv2)*.5;
        const double a11=dot(su,su)+dot(suu,e),a12=dot(su,sv)+dot(suv,e),a22=dot(sv,sv)+dot(svv,e);
        const double det=a11*a22-a12*a12;
        if (!(std::abs(det)>1e-300)) return false;
        const double du=-(a22*g1-a12*g2)/det,dv=-(a11*g2-a12*g1)/det;
        const double t_now=std::clamp(bu+du,lo,hi),nv=std::clamp(bv+dv,lo,hi);
        const bool done=std::abs(t_now-bu)+std::abs(nv-bv)<1e-14;
        bu=t_now; bv=nv;
        if (done) break;
    }
    P s,su,sv;
    eval(bu,bv,s,su,sv);
    return perpendicular(q-s,su,sv);
}
namespace {
// The closest grid point (closest_grid_point), at equal distance the first (as in a pass in order), with a k-d tree: a
// branch is dropped only if its distance to the splitting plane already exceeds the best distance (the computed
// distance to a point is never smaller than the computed difference in one coordinate).
double coord(P p,int a) { return a==0?p.x:a==1?p.y:p.z; }
void build_tree(Surface::Grid& r,int lo,int hi) {
    if (hi-lo<=1) return;
    P mn=r.p[std::size_t(r.tree[lo])],mx=mn;
    for (int i=lo;i<hi;++i) {
        const P q=r.p[std::size_t(r.tree[i])];
        mn={std::min(mn.x,q.x),std::min(mn.y,q.y),std::min(mn.z,q.z)};
        mx={std::max(mx.x,q.x),std::max(mx.y,q.y),std::max(mx.z,q.z)};
    }
    const P d=mx-mn;
    const int a=d.x>=d.y && d.x>=d.z ? 0 : d.y>=d.z ? 1 : 2;
    const int mid=(lo+hi)/2;
    std::nth_element(r.tree.begin()+lo,r.tree.begin()+mid,r.tree.begin()+hi,[&](int x,int y) {
        const double cx=coord(r.p[std::size_t(x)],a),cy=coord(r.p[std::size_t(y)],a);
        return cx<cy || (cx==cy && x<y);
    });
    r.axis[std::size_t(mid)]=static_cast<unsigned char>(a);
    build_tree(r,lo,mid);
    build_tree(r,mid+1,hi);
}
void build_tree(Surface::Grid& r) {
    r.tree.resize(r.p.size());
    for (std::size_t i=0;i<r.p.size();++i) r.tree[i]=int(i);
    r.axis.assign(r.p.size(),0);
    build_tree(r,0,int(r.p.size()));
}
void find_closest(const Surface::Grid& r,int lo,int hi,P q,double& best,int& bi) {
    if (hi<=lo) return;
    const int mid=(lo+hi)/2,k=r.tree[std::size_t(mid)];
    const double d=norm(r.p[std::size_t(k)]-q);
    if (d<best || (d==best && k<bi)) { best=d; bi=k; }
    if (hi-lo==1) return;
    const int a=r.axis[std::size_t(mid)];
    const double v=coord(q,a)-coord(r.p[std::size_t(k)],a);
    if (v<0) { find_closest(r,lo,mid,q,best,bi); if (!(-v>best)) find_closest(r,mid+1,hi,q,best,bi); }
    else { find_closest(r,mid+1,hi,q,best,bi); if (!(v>best)) find_closest(r,lo,mid,q,best,bi); }
}
int closest_grid_point(const Surface::Grid& r,P q) {
    double best=1e300;
    int bi=0;
    find_closest(r,0,int(r.p.size()),q,best,bi);
    return bi;
}
}

namespace {
bool same_q(P a,P b) { return std::memcmp(&a,&b,sizeof a)==0; }
std::size_t slot(P q,std::size_t count) {
    std::uint64_t h=0;
    for (double x:{q.x,q.y,q.z}) { std::uint64_t b; std::memcpy(&b,&x,sizeof b); h=(h^b)*0x9E3779B97F4A7C15u; }
    return std::size_t(h>>32)%count;
}
}
std::optional<Surface::Grid::Foot> Surface::Grid::known(P q) const {
    const auto& f=last[slot(q,last.size())];
    const std::lock_guard<std::mutex> hold(lock);
    return f && same_q(f->q,q)?f:std::nullopt;
}
void Surface::Grid::keep(const Foot& f) const {
    const std::lock_guard<std::mutex> hold(lock);
    last[slot(f.q,last.size())]=f;
}
P Surface::foot(P q,P& n,P hint,std::array<double,2>* place) const {
    P d=q-o;
    auto radial=[&](P v,double& h) {
        h=dot(v,z);
        P r=v-z*h;
        if (norm(r)<1e-11*(1+norm(v))) {
            P w=hint-o;
            r=w-z*dot(w,z);
            if (norm(r)<1e-300) r=x;
        }
        return one(r);
    };
    double h;
    switch (kind) {
    case plane: n=z; return q-z*dot(d,z);
    case cylinder: { P e=radial(d,h); n=e; return o+z*h+e*r; }
    case sphere: {
        if (norm(d)<1e-11*(1+norm(q))) d=hint-o;
        n=one(d); return o+n*r;
    }
    case cone: {
        P e=radial(d,h);
        double rho=dot(d,e);
        double sa=dmath::sin(angle),ca=dmath::cos(angle);
        double s=(rho-r)*sa+h*ca;
        n=e*ca-z*sa;
        return o+e*(r+s*sa)+z*(s*ca);
    }
    case torus: {
        P e=radial(d,h);
        double rho=dot(d,e);
        double a=rho-R,b=h,l=dmath::hypot(a,b);
        if (l<1e-11*(1+R)) {
            P w=hint-o; double hh=dot(w,z); P ew=w-z*hh;
            a=norm(ew)-R; b=hh; l=dmath::hypot(a,b);
            require(l>0,"fillet: projection onto the torus center");
        }
        a/=l; b/=l;
        n=e*a+z*b;
        return o+e*(R+r*a)+z*(r*b);
    }
    case spline: {
        // A Bézier patch (one piece in both directions) continues as a polynomial past its boundary: a foot point just
        // across the seam with the neighboring piece then stays exact.
        const bool bezier=patch.ku.size()==std::size_t(2*(patch.gu+1)) && patch.kv.size()==std::size_t(2*(patch.gv+1));
        auto same_grid=[&] {
            if (!grid) return false;
            if (checked==grid.get()) return true;
            const Patch& a=grid->patch;
            const bool same=a.gu==patch.gu && a.gv==patch.gv && a.ku==patch.ku && a.kv==patch.kv && a.p==patch.p && a.w==patch.w;
            if (same) checked=grid.get();
            return same;
        };
        auto answer=[&](const Grid::Foot& f) { n=f.n; if (place) *place={f.u,f.v}; return f.s; };
        auto found=[&](P s,double u,double v) { const Grid::Foot f{q,s,n,u,v}; grid->keep(f); return answer(f); };
        if (bezier) {
            auto bern=[](int g,double t,double* b,double* d) {
                // Bernstein of degree g and their derivatives (from those of degree g - 1), also outside [0, 1].
                double tp[17],sp[17];
                tp[0]=sp[0]=1;
                for (int i=1;i<=g;++i) { tp[i]=tp[i-1]*t; sp[i]=sp[i-1]*(1-t); }
                double c=1,e[16];
                for (int i=0;i<=g;++i) {
                    if (i) c=c*(g-i+1)/i;
                    b[i]=c*tp[i]*sp[g-i];
                }
                c=1;
                for (int i=0;i<g;++i) { if (i) c=c*(g-i)/i; e[i]=c*tp[i]*sp[g-1-i]; }
                for (int i=0;i<=g;++i) d[i]=g*((i?e[i-1]:0)-(i<g?e[i]:0));
            };
            auto evaluate=[&](double u,double v,P& s,P& su,P& sv) {
                double bu[16],du[16],bv[16],dv[16];
                bern(patch.gu,u,bu,du); bern(patch.gv,v,bv,dv);
                P a,au,av; double h=0,hu=0,hv=0;
                for (int i=0;i<=patch.gu;++i) for (int j=0;j<=patch.gv;++j) {
                    const double w=patch.w[i][j];
                    a=a+patch.p[i][j]*(w*bu[i]*bv[j]); au=au+patch.p[i][j]*(w*du[i]*bv[j]); av=av+patch.p[i][j]*(w*bu[i]*dv[j]);
                    h+=w*bu[i]*bv[j]; hu+=w*du[i]*bv[j]; hv+=w*bu[i]*dv[j];
                }
                s=a/h; su=(au-s*hu)/h; sv=(av-s*hv)/h;
            };
            if (!same_grid()) {
                auto created=std::make_shared<Grid>();
                created->patch=patch;
                stop_at_poles(*created);
                for (int i=0;i<=16;++i) for (int j=0;j<=16;++j) {
                    P s,su,sv;
                    evaluate(i/16.,j/16.,s,su,sv);
                    created->p.push_back(s);
                }
                build_tree(*created);
                grid=created;
                checked=grid.get();
            }
            const Grid& ro=*grid;
            if (const auto f=ro.known(q)) return answer(*f);
            const int k=closest_grid_point(*grid,q);
            double bu=(k/17)/16.,bv=(k%17)/16.;
            P s,su,sv;
            bool rest=false,pole=false;
            for (int i=0;i<60;++i) {
                evaluate(bu,bv,s,su,sv);
                P m=cross(su,sv);
                double mm=dot(m,m);
                P e=q-s;
                if (singular(su,sv,m) && (on_end(bu) || on_end(bv) || !(mm>1e-30))) {
                    if (pole_reached(evaluate,e,q,bu,bv)) { rest=pole=true; break; }
                    continue;
                }
                double du=dot(cross(e,sv),m)/mm,dv=dot(cross(su,e),m)/mm;
                double t_now=std::clamp(bu+du,ro.lo_u,ro.hi_u),nv=std::clamp(bv+dv,ro.lo_v,ro.hi_v);
                bool done=std::abs(t_now-bu)+std::abs(nv-bv)<1e-14;
                bu=t_now; bv=nv;
                if (done) { rest=true; break; }
            }
            if (!pole && (!rest || (evaluate(bu,bv,s,su,sv),!perpendicular(q-s,su,sv)))) {
                // Not settled, or settled clamped at the bound of the search region after a step that overshot further
                // and further.
                double au=bu,av=bv;
                if (foot_newton(evaluate,q,au,av,-.25,1.25) && au>=ro.lo_u && au<=ro.hi_u && av>=ro.lo_v && av<=ro.hi_v) { bu=au; bv=av; }
            }
            evaluate(bu,bv,s,su,sv);
            n=one(pole?normal_of(patch,bu,bv):cross(su,sv));
            return found(s,bu,bv);
        }
        if (!same_grid()) {
            auto created=std::make_shared<Grid>();
            created->patch=patch;
            for (int i=0;i<=16;++i) for (int j=0;j<=16;++j) created->p.push_back(patch(i/16.,j/16.).p);
            // Closed in u (or v): every pole of the first row coincides with that of the last, with the same weight (a
            // tube or a periodic face from another program, clamped).
            const std::size_t t_now=patch.p.size(),nv=t_now?patch.p[0].size():0;
            auto same_pole=[&](std::size_t i,std::size_t j,std::size_t k,std::size_t l) {
                const P a=patch.p[i][j],b=patch.p[k][l];
                return norm(a-b)<=1e-12*(1+norm(a)) && patch.w[i][j]==patch.w[k][l];
            };
            bool du_=t_now>1,dv_=nv>1;
            for (std::size_t j=0;j<nv && du_;++j) du_=same_pole(0,j,t_now-1,j);
            for (std::size_t i=0;i<t_now && dv_;++i) dv_=same_pole(i,0,i,nv-1);
            created->closed_u=du_; created->closed_v=dv_;
            stop_at_poles(*created);
            build_tree(*created);
            grid=created;
            checked=grid.get();
        }
        const Grid& ro=*grid;
        if (const auto f=ro.known(q)) return answer(*f);
        const int k=closest_grid_point(*grid,q);
        double bu=(k/17)/16.,bv=(k%17)/16.;
        bool rest=false;
        auto inner=[&](double u,double v,P& s,P& su,P& sv) { auto jt=patch(u,v); s=jt.p; su=jt.du; sv=jt.dv; };
        // Settled if the step falls below 1e-14 (like the projection in the boolean; 1e-15 lay in the noise of the
        // step and cost the last steps).
        auto newton=[&](double& au,double& av) {
            for (int i=0;i<60;++i) {
                auto jt=patch(au,av);
                P m=cross(jt.du,jt.dv);
                double mm=dot(m,m);
                P e=q-jt.p;
                if (singular(jt.du,jt.dv,m) && (on_end(au) || on_end(av) || !(mm>1e-30))) {
                    if (pole_reached(inner,e,q,au,av)) return true;
                    continue;
                }
                double du=dot(cross(e,jt.dv),m)/mm,dv=dot(cross(jt.du,e),m)/mm;
                double t_now=std::clamp(au+du,0.,1.),nv=std::clamp(av+dv,0.,1.);
                bool done=std::abs(t_now-au)+std::abs(nv-av)<1e-14;
                au=t_now; av=nv;
                if (done) return true;
            }
            return false;
        };
        rest=newton(bu,bv);
        auto outer=[&](double u,double v,P& s,P& su,P& sv) { auto jt=nurbs::continued_patch(patch,u,v); s=jt.p; su=jt.du; sv=jt.dv; };
        if (!rest) {
            double au=bu,av=bv;
            if (foot_newton(inner,q,au,av,0.,1.)) { bu=au; bv=av; }
        }
        // Closed patch, clamped against the seam: the foot point can lie on the other side of the seam (at equal
        // distance the grid chooses the first of two coincident rows). So also start on the other side; the closest
        // foot point counts. A closed direction has no continuation.
        if ((ro.closed_u && (bu==0 || bu==1)) || (ro.closed_v && (bv==0 || bv==1))) {
            double au=(ro.closed_u && (bu==0 || bu==1))?1-bu:bu,av=(ro.closed_v && (bv==0 || bv==1))?1-bv:bv;
            if (!newton(au,av)) foot_newton(inner,q,au,av,0.,1.);
            if (norm(patch(au,av).p-q)<norm(patch(bu,bv).p-q)) { bu=au; bv=av; }
        }
        const bool edge_u=(bu==0 && ro.lo_u<0) || (bu==1 && ro.hi_u>1),edge_v=(bv==0 && ro.lo_v<0) || (bv==1 && ro.hi_v>1);
        if (edge_u || edge_v) {
            // Clamped at the boundary of the domain: if the foot point lies outside, it is on the continuation of the
            // boundary cell (as a Bézier patch continues as a polynomial). A fillet whose guide extends past the end
            // of its edge then rolls on smoothly over the surface.
            double au=bu,av=bv;
            bool done=false;
            for (int i=0;i<60 && !done;++i) {
                auto jt=nurbs::continued_patch(patch,au,av);
                P m=cross(jt.du,jt.dv);
                double mm=dot(m,m);
                if (!(mm>1e-30)) break;
                P e=q-jt.p;
                double du=dot(cross(e,jt.dv),m)/mm,dv=dot(cross(jt.du,e),m)/mm;
                double t_now=std::clamp(au+du,ro.lo_u,ro.hi_u),nv=std::clamp(av+dv,ro.lo_v,ro.hi_v);
                done=std::abs(t_now-au)+std::abs(nv-av)<1e-14;
                au=t_now; av=nv;
            }
            if (!done && !ro.closed_u && !ro.closed_v) { au=bu; av=bv; done=foot_newton(outer,q,au,av,-.25,1.25); }
            const double far=std::max({-au,au-1,-av,av-1});
            if (done && far>1e-12 && au>=ro.lo_u && au<=ro.hi_u && av>=ro.lo_v && av<=ro.hi_v) {
                auto jt=nurbs::continued_patch(patch,au,av);
                n=one(cross(jt.du,jt.dv));
                return found(jt.p,au,av);
            }
        }
        auto jt=patch(bu,bv);
        n=one(normal_of(patch,bu,bv));
        return found(jt.p,bu,bv);
    }
    }
    return q;
}

Surface Surface::reaching(const std::vector<P>& q) const {
    if (kind!=spline) return *this;
    double u0=0,u1=1,v0=0,v1=1;
    for (P p:q) {
        P n;
        std::array<double,2> x{};
        foot(p,n,p,&x);
        u0=std::min(u0,x[0]); u1=std::max(u1,x[0]); v0=std::min(v0,x[1]); v1=std::max(v1,x[1]);
    }
    const double least=5e-4; // so much past its sides a patch answers by itself (nurbs::outer_patch)
    if (std::max({-u0,u1-1,-v0,v1-1})<=least) return *this;
    Surface r=*this;
    r.patch=nurbs::wider(patch,1.01*u0,1+1.01*(u1-1),1.01*v0,1+1.01*(v1-1));
    r.grid=nullptr; r.checked=nullptr;
    return r;
}

std::vector<Piece> pieces(const Hull& r) { return pieces(r,false); }
Piece piece(const Hull& r,const Face& f) {
    Piece t{f.d,f.sense,{}};
    for (auto& l:f.loops) {
        auto& loop=t.loops.emplace_back();
        for (int i:l) { const auto& k=r.edges[std::size_t(std::abs(i)-1)].k; loop.push_back(i>0?k:nurbs::times(k)); }
    }
    return t;
}

// snap: an end pole further than 1e-8 (the point bound of the nurbs solid) from the shared vertex of the hull is put
// on that point (two fillets that meet in a touch point compute it with a difference up to 1e-9 of the size); other
// curves stay unchanged.
std::vector<Piece> pieces(const Hull& r,bool stick) {
    std::vector<Piece> s;
    for (auto& v:r.faces) {
        Piece t{v.d,v.sense,{}};
        for (auto& l:v.loops) {
            auto& loop=t.loops.emplace_back();
            for (int i:l) {
                const auto& e=r.edges.at(std::abs(i)-1);
                Curve k=e.k;
                if (stick) {
                    if (norm(k.p.front()-r.points[e.a])>1e-8) k.p.front()=r.points[e.a];
                    if (norm(k.p.back()-r.points[e.b])>1e-8) k.p.back()=r.points[e.b];
                    if (r.close_points) { k.a=e.a+1; k.b=e.b+1; k.id=std::abs(i); }
                }
                loop.push_back(i>0?k:nurbs::times(k));
            }
        }
        s.push_back(std::move(t));
    }
    return s;
}

Hull sew(const std::vector<Piece>& s) {
    Hull r;
    double size=1;
    for (auto& t:s) for (auto& l:t.loops) for (auto& k:l) size=std::max({size,std::abs(k.p.front().x),
        std::abs(k.p.front().y),std::abs(k.p.front().z)});
    const double tol=1e-9*size;
    bool named=true;
    for (auto& t:s) for (auto& l:t.loops) for (auto& k:l) named=named && k.a && k.b;
    std::map<int,int> number; // name -> point
    auto point=[&](P p,int name) {
        if (named) { if (auto it=number.find(name); it!=number.end()) return it->second; }
        else for (std::size_t i=0;i<r.points.size();++i) if (norm(r.points[i]-p)<=tol) return int(i);
        r.points.push_back(p);
        number[name]=int(r.points.size()-1);
        return int(r.points.size()-1);
    };
    std::vector<int> names; // per edge the name its producer gave it
    for (auto& t:s) {
        Face v{t.d,t.sense,{}};
        for (auto& l:t.loops) {
            std::vector<int> ids;
            for (auto& k:l) {
                int a=point(k.p.front(),k.a),b=point(k.p.back(),k.b);
                if (a==b) {
                    bool zero=true;
                    for (int i=1;i<8;++i) zero=zero && norm(k(i/8.)-k.p.front())<=tol;
                    if (zero) continue;
                }
                P m=k(.5);
                int id=0;
                for (std::size_t i=0;i<r.edges.size() && !id;++i) {
                    auto& e=r.edges[i];
                    if (named && k.id && names[i]) {
                        if (k.id==names[i]) id=int(i+1);
                        else if (k.id==-names[i]) id=-int(i+1);
                    }
                    // A closed curve runs through the same middle in both directions: a quarter of the way tells them apart.
                    else if (a==b && e.a==a && e.b==a && norm(e.k(.5)-m)<=10*tol)
                        id=norm(e.k(.25)-k(.75))<norm(e.k(.25)-k(.25))?-int(i+1):int(i+1);
                    else if (e.a==a && e.b==b && norm(e.k(.5)-m)<=10*tol) id=int(i+1);
                    else if (e.a==b && e.b==a && norm(e.k(.5)-m)<=10*tol) id=-int(i+1);
                }
                if (!id) { r.edges.push_back({a,b,k.nameless()}); names.push_back(k.id); id=int(r.edges.size()); }
                ids.push_back(id);
            }
            if (!ids.empty()) v.loops.push_back(ids);
        }
        if (!v.loops.empty()) r.faces.push_back(std::move(v));
    }
    if (named) r.mark_close_points();
    return r;
}

void turn(Face& f) {
    f.sense=!f.sense;
    for (auto& l:f.loops) { std::reverse(l.begin(),l.end()); for (int& id:l) id=-id; }
}
// Seams: A n B -n C becomes (C A) and (B).
std::vector<std::vector<int>> without_seams(std::vector<std::vector<int>> loops,int& seams) {
    for (bool more=true;more;) {
        more=false;
        for (std::size_t l=0;l<loops.size() && !more;++l) {
            const std::vector<int> loop=loops[l];
            for (std::size_t i=0;i<loop.size() && !more;++i)
                for (std::size_t j=i+1;j<loop.size();++j) if (loop[j]==-loop[i]) {
                    std::vector<int> b(loop.begin()+std::ptrdiff_t(i)+1,loop.begin()+std::ptrdiff_t(j));
                    std::vector<int> ca(loop.begin()+std::ptrdiff_t(j)+1,loop.end());
                    ca.insert(ca.end(),loop.begin(),loop.begin()+std::ptrdiff_t(i));
                    loops.erase(loops.begin()+std::ptrdiff_t(l));
                    if (!ca.empty()) loops.push_back(ca);
                    if (!b.empty()) loops.push_back(b);
                    ++seams;
                    more=true;
                    break;
                }
        }
    }
    return loops;
}
// A half sphere from another system sometimes has its poles exactly on its boundary circle.
std::vector<P> free_axes(const Surface& d) {
    const P x=d.x,y=cross(d.z,d.x),z=d.z;
    std::vector<P> axis{z,x,y};
    for (P a:{z+x,z-x,z+y,z-y,x+y,x-y,z+x+y,z-x+y,z+x-y,z-x-y}) axis.push_back(a/norm(a));
    return axis;
}
void choose_sphere_axis(Face& w,const Hull& r,const std::vector<P>& also) {
    std::vector<P> axis=free_axes(w.d),q;
    axis.insert(axis.begin()+1,also.begin(),also.end());
    for (auto& loop:w.loops) for (int id:loop) for (int i=0;i<16;++i) q.push_back(r.edges[std::size_t(std::abs(id)-1)].k(i/16.));
    double best=-1;
    P pick=w.d.z;
    // Every edge a parallel (16 points of each in a row): sides of patches, however near the pole they run.
    auto parallels=[&](P a) {
        for (std::size_t i=0;i<q.size();++i) if (!(std::abs(dot(q[i]-q[i/16*16],a))<=1e-9*w.d.r)) return false;
        return true;
    };
    const auto own=std::find_if(axis.begin(),axis.begin()+std::ptrdiff_t(also.size())+1,parallels);
    if (own!=axis.begin()+std::ptrdiff_t(also.size())+1) axis={*own};
    for (std::size_t i=0;i<axis.size();++i) {
        if (i==also.size()+3 && best>.05*w.d.r) break;
        const P a=axis[i];
        double m=1e300;
        for (P p:q) {
            const P d=p-w.d.o;
            m=std::min(m,norm(d-a*dot(d,a)));
        }
        if (m>best*(1+1e-9)) { best=m; pick=a; }
    }
    if (pick==w.d.z) return;
    w.d.z=pick;
    P x=w.d.x-pick*dot(w.d.x,pick);
    if (!(norm(x)>1e-12*(1+norm(w.d.x)))) x=cross(std::abs(pick.x)<.9?P{1,0,0}:P{0,1,0},pick);
    w.d.x=x*(1/norm(x));
}

void Hull::mark_close_points() {
    double size=1;
    for (P p:points) size=std::max({size,std::abs(p.x),std::abs(p.y),std::abs(p.z)});
    const double tol=std::max(1e-9*size,nurbs::Solid::resolution);
    // Two points that close lie as close along any direction: sorted along one (skew, so that the vertices of a box do not
    // share a place on it) only the next few can be.
    std::vector<std::pair<double,std::size_t>> row;
    for (std::size_t i=0;i<points.size();++i) row.push_back({dot(points[i],P{.36,.48,.8}),i});
    std::stable_sort(row.begin(),row.end());
    close_points=false;
    for (std::size_t i=0;i<row.size() && !close_points;++i)
        for (std::size_t j=i+1;j<row.size() && row[j].first-row[i].first<=2*tol && !close_points;++j)
            close_points=norm(points[row[i].second]-points[row[j].second])<=tol;
}

namespace {
Curve segment(P a,P b) { return nurbs::line(a,b); }

// The rational patch of a surface of revolution over [u0,u1] x [v0,v1]. One rational quadratic piece for an arc below
// 170 degrees: no interior knot, so that the boundary quadrature of a trimmed patch sees no kink in the integrand.
constexpr double large_piece=170*pi/180;
double arc_angle(P c,P n,P a,P b) {
    n=one(n);
    P x=a-c;
    P ex=x/norm(x),ey=cross(n,ex),d=b-c;
    double angle=dmath::atan2(dot(d,ey),dot(d,ex));
    if (angle<0) angle+=2*pi;
    return angle;
}
Curve arc1(P c,P n,P a,P b) {
    n=one(n);
    P x=a-c;
    double rho=norm(x);
    P ex=x/rho,ey=cross(n,ex),d=b-c;
    double angle=dmath::atan2(dot(d,ey),dot(d,ex));
    if (angle<0) angle+=2*pi;
    require(angle<170*pi/180,"fillet: arc too large for one piece");
    double h=angle/2,w=dmath::cos(h);
    P mid=c+(ex*dmath::cos(h)+ey*dmath::sin(h))*(rho/w);
    return nurbs::bezier({a,mid,b},{1,w,1});
}

// The rational patch of a surface of revolution over [u0,u1] x [v0,v1]. With single: one piece per direction (trimmed
// faces), otherwise quarter pieces like the edges (complete patches).
Patch cover(const Surface& d,double u0,double u1,double v0,double v1,bool single) {
    Curve profile;
    const P n{0,-1,0};
    // A profile arc of 170 degrees or more (a torus face over half the tube, a sphere face from pole to pole) also
    // gets quarter pieces in a trimmed face: one rational quadratic piece cannot do it.
    auto arc_3p=[&](P c,P a,P b) { return single && arc_angle(c,n,a,b)<large_piece?arc1(c,n,a,b):arc(c,n,a,b); };
    switch (d.kind) {
    case Surface::cylinder: profile=segment({d.r,0,v0},{d.r,0,v1}); break;
    case Surface::cone: {
        double t=dmath::tan(d.angle);
        profile=segment({std::max(0.,d.r+v0*t),0,v0},{std::max(0.,d.r+v1*t),0,v1});
        break;
    }
    case Surface::sphere:
        profile=arc_3p({},{d.r*dmath::cos(v0),0,d.r*dmath::sin(v0)},{d.r*dmath::cos(v1),0,d.r*dmath::sin(v1)});
        break;
    case Surface::torus:
        profile=arc_3p({d.R,0,0},{d.R+d.r*dmath::cos(v0),0,d.r*dmath::sin(v0)},{d.R+d.r*dmath::cos(v1),0,d.r*dmath::sin(v1)});
        break;
    default: throw Unsupported("fillet: not a surface of revolution");
    }
    for (auto& p:profile.p) { if (std::abs(p.y)<1e-300) p.y=0; if (p.x<0 && p.x>-1e-12) p.x=0; }
    Patch l;
    if (!single) {
        // A region of (up to rounding noise) k quarter turns gets k quarter pieces, like arc().
        double k=std::round((u1-u0)/(pi/2));
        if (k>=1 && std::abs(u1-u0-k*pi/2)<1e-9) { double m=(u0+u1)/2; u0=m-k*pi/4; u1=m+k*pi/4; }
        l=nurbs::rotate(profile,u0,u1);
    }
    else {
        require(u1-u0<large_piece,"a round face of 170 degrees or more that no seam divides");
        double h=(u1-u0)/2,w=dmath::cos(h);
        l=Patch{2,profile.g,{0,0,0,1,1,1},profile.k,{},{}};
        for (int i=0;i<3;++i) {
            double a=u0+h*i,s=i==1?1/w:1;
            auto& row=l.p.emplace_back();
            auto& gew=l.w.emplace_back();
            for (std::size_t j=0;j<profile.p.size();++j) {
                P p=profile.p[j];
                row.push_back({p.x*dmath::cos(a)*s,p.x*dmath::sin(a)*s,p.z});
                gew.push_back((i==1?w:1)*profile.w[j]);
            }
        }
    }
    P y=local_y(d);
    for (auto& row:l.p) for (auto& p:row) p=d.o+d.x*p.x+y*p.y+d.z*p.z;
    return l;
}

// Height range of a piece on its surface (like region()).
std::pair<double,double> height_list(const Piece& s) {
    double v0=1e300,v1=-1e300;
    const double ref=param(s.d,s.loops.front().front().p.front()).u;
    for (auto& l:s.loops) for (auto& q:unroll(s.d,s.sense,l,ref,24)) { v0=std::min(v0,q.v); v1=std::max(v1,q.v); }
    return {v0,v1};
}

// Two meridians, in rising order, a third and two thirds across the widest gap that the ends of the holes (the loops that are no band) leave.
std::vector<double> in_widest_gap(const Piece& s,const std::vector<int>& band) {
    const auto& loops=s.loops;
    std::vector<std::pair<double,double>> taken; // by its beginning in (-pi, pi], and how wide
    for (std::size_t i=0;i<loops.size();++i) if (std::find(band.begin(),band.end(),int(i))==band.end()) {
        double lo=1e300,hi=-1e300;
        for (auto& q:unroll(s.d,s.sense,loops[i],0,256)) { lo=std::min(lo,q.u); hi=std::max(hi,q.u); }
        const double from=rotate_at(lo,0);
        taken.push_back({from,hi-lo});
        taken.push_back({from+2*pi,hi-lo});
    }
    std::stable_sort(taken.begin(),taken.end());
    double most=0,at=0,reached=-1e300,before=-1e300; // before: how far the holes of the turn before reach
    for (auto& [from,wide]:taken) if (from<=pi) before=std::max(before,from+wide-2*pi);
    for (auto& [from,wide]:taken) {
        const double end=std::max(reached,before);
        if (reached>-1e300 && from-end>most) { most=from-end; at=end; }
        reached=std::max(reached,from+wide);
    }
    if (!(most>1e-3)) return {}; // the ends come from samples
    const double a=rotate_at(at+most/3,0),b=rotate_at(at+most*2/3,0);
    return {std::min(a,b),std::max(a,b)};
}
// Divide a band along N meridians u + j 2pi/N: two halves between two winding loops, four quarters around an apex or
// pole (a cone with its apex or a sphere cap with its pole in the face). Intersections at existing vertices are
// preferred: every side then stays one edge. No meridian in a plane to avoid (vm). Where a hole takes in so much of the way round
// that no two opposite meridians are free, two others that are. No value where the edges leave no such meridians.
std::optional<std::vector<Piece>> part_band(const Piece& s,const Avoid* vm=nullptr) {
    const auto& d=s.d;
    std::vector<int> band;
    for (std::size_t i=0;i<s.loops.size();++i)
        if (std::abs(circuit(d,s.loops[i]))>pi) band.push_back(int(i));
    if (band.empty()) return std::vector<Piece>{s};
    if (band.size()>2) return std::nullopt;
    // One winding loop: a cone with its apex or a sphere cap with its pole in the face.
    P top{};
    if (band.size()==1) {
        if (d.kind==Surface::cone) top=d.o-d.z*(d.r/dmath::tan(d.angle));
        else if (d.kind==Surface::torus && d.r>=d.R) {
            // Spindle or horn torus: the apex on the axis on the side of the face.
            const double h=std::sqrt(d.r*d.r-d.R*d.R);
            top=d.o+d.z*(dot(s.loops[band[0]].front().p.front()-d.o,d.z)>=0?h:-h);
        } else {
            require(d.kind==Surface::sphere,d.kind==Surface::cylinder?"a face with one edge round its cylinder: it has no other end":"a face with one edge round its torus: it has no other end");
            bool north=(circuit(d,s.loops[band[0]])>0)==s.sense;
            top=d.o+d.z*(north?d.r:-d.r);
        }
    }
    const int N=band.size()==1?4:2;
    const double step=2*pi/N;
    auto on_one=[&](double a,double u,double tol) {
        for (int j=0;j<N;++j) { double m=u+j*step; if (std::abs(rotate_at(a,m)-m)<tol) return true; }
        return false;
    };
    // Candidates: vertex angles of the bands; otherwise the middle between vertices.
    std::vector<double> candidates;
    for (int b:band) for (auto& k:s.loops[b]) candidates.push_back(param(d,k.p.front()).u);
    std::vector<std::pair<double,double>> holes;
    for (std::size_t i=0;i<s.loops.size();++i)
        if (std::find(band.begin(),band.end(),int(i))==band.end()) holes.push_back(reach(d,s.sense,s.loops[i]));
    auto free_of_holes=[&](double u,int N) {
        for (auto& [lo,hi]:holes) for (int j=0;j<N;++j) { // the first turn of the meridian past the beginning of the hole
            const double w=u+j*step;
            if (w+2*pi*std::ceil((lo-1e-9-w)/(2*pi))<hi+1e-9) return false;
        }
        return true;
    };
    auto score=[&](double u) {
        int n=0;
        for (int b:band) for (auto& k:s.loops[b]) {
            double a=param(d,k.p.front()).u;
            if (on_one(a,u,1e-9)) ++n;
        }
        return n;
    };
    // A meridian on which an edge lies (the tangent line of a fillet on a cylinder) cannot be a seam.
    auto along_edge=[&](double u,int N) {
        auto on_one=[&](double a,double u,double tol) {
            for (int j=0;j<N;++j) { double m=u+j*step; if (std::abs(rotate_at(a,m)-m)<tol) return true; }
            return false;
        };
        for (auto& l:s.loops) for (auto& k:l) {
            bool op=true;
            for (double t:{.25,.5,.75}) {
                P p=k(t);
                if (pole(d,p)) continue;
                double a=param(d,p).u;
                op=op && on_one(a,u,1e-7);
            }
            if (op) return true;
        }
        return false;
    };
    std::pair<double,double> vb{0,0};
    if (vm && !vm->empty()) vb=height_list(s);
    auto avoided=[&](double u,int N) {
        for (int j=0;j<N;++j) if (meridian_avoided(d,u+j*step,vb.first,vb.second,vm)) return true;
        return false;
    };
    double best=0; int bs=-1;
    auto free=[&](double u,int n) { return free_of_holes(u,n) && !along_edge(u,n) && !avoided(u,n); };
    for (double u:candidates) if (free(u,N) && score(u)>bs) { bs=score(u); best=u; }
    std::vector<double> width(std::size_t(N),step); // of the sectors
    if (bs<0) {
        std::vector<double> alone; // free by themselves
        for (int i=0;i<64 && bs<0;++i) {
            double u=-pi+2*pi*(i+.5)/64;
            if (free(u,N)) { bs=0; best=u; }
            else if (N==2 && free(u,1)) alone.push_back(u);
        }
        // The holes may leave less than a step free: then both in the widest gap between them.
        if (bs<0 && alone.size()<2) alone=in_widest_gap(s,band);
        double most=0;
        for (std::size_t i=0;i<alone.size() && bs<0;++i) for (std::size_t j=i+1;j<alone.size();++j) {
            const double w=alone[j]-alone[i],least=std::min(w,2*pi-w);
            if (least>most+1e-9) { most=least; best=alone[i]; width={w,2*pi-w}; }
        }
        if (bs<0 && !(most>0)) return std::nullopt;
    }
    auto seam_at=[&](int j) { return width[0]==step?best+j*step:j?best+width[0]:best; };
    // Cut every band loop at both meridians.
    auto cut=[&](nurbs::Loop l,double u) {
        nurbs::Loop r;
        for (auto& k:l) {
            const int n=64;
            double ref=param(d,k.p.front()).u;
            std::vector<double> a(n+1);
            for (int i=0;i<=n;++i) { a[i]=rotate_at(param(d,k(double(i)/n)).u,ref); ref=a[i]; }
            double target=rotate_at(u,a[0]);
            bool was_cut=false;
            for (int i=0;i<n && !was_cut;++i) {
                double lo=a[i]-target,hi=a[i+1]-target;
                for (double kk:{0.,2*pi,-2*pi}) {
                    double l1=lo+kk,h1=hi+kk;
                    if ((l1<0 && h1>=0) || (l1>0 && h1<=0)) {
                        double t0=double(i)/n,t1=double(i+1)/n,f0=l1;
                        for (int it=0;it<80;++it) {
                            double tm=(t0+t1)/2;
                            double fm=rotate_at(param(d,k(tm)).u,target-kk)-(target-kk);
                            if ((fm<0)==(f0<0)) { t0=tm; f0=fm; } else t1=tm;
                        }
                        double t=(t0+t1)/2;
                        // A cut in a vertex is no cut. Asked of the point too: a curve that comes to rest at its end is there
                        // long before its parameter is (the vertex of a hyperbola gave a face of 4.5e-15 mm wide).
                        const P at=k(t);
                        const double same=nurbs::Solid::resolution;
                        if (t>1e-9 && t<1-1e-9 && norm(at-k.p.front())>same && norm(at-k.p.back())>same) {
                            const auto anchor=d.kind==Surface::cylinder?std::vector<P>{meridian_anchor(s,u)}:std::vector<P>{};
                            for (auto& x:cut_at(d,k,{0,t,1},anchor)) r.push_back(std::move(x));
                            was_cut=true;
                        }
                        break;
                    }
                }
            }
            if (!was_cut) r.push_back(k);
        }
        return r;
    };
    std::vector<nurbs::Loop> loops=s.loops;
    for (int b:band) for (int j=0;j<N;++j) loops[b]=cut(loops[b],seam_at(j));
    // Distribute the pieces of the bands over the sectors.
    auto sector=[&](double u) {
        double w=rotate_at(u,best+pi)-best;
        if (width[0]!=step) return w<width[0]?0:1;
        return std::clamp(int(std::floor(w/step)),0,N-1);
    };
    auto half_of=[&](const Curve& k) { return sector(param(d,k(.5)).u); };
    auto on_meridian=[&](P p,double u) { return std::abs(rotate_at(param(d,p).u,u)-u)<1e-7; };
    std::vector<Piece> exit_index(N,Piece{d,s.sense,{}});
    for (int h=0;h<N;++h) {
        double ub=seam_at(h),ue=ub+width[std::size_t(h)];
        // Every band gives one continuous piece inside the half.
        std::vector<nurbs::Loop> parts;
        for (int b:band) {
            auto& l=loops[b];
            int n=int(l.size()),start=-1;
            for (int i=0;i<n;++i) if (half_of(l[i])==h && half_of(l[(i+n-1)%n])!=h) start=i;
            if (start<0 && environment_set("WKERN_ROUND_TRACE")) {
                std::fprintf(stderr,"band cannot be divided: kind %d o=(%g,%g,%g) N %d sector %d best %g pieces",int(d.kind),d.o.x,d.o.y,d.o.z,N,h,best);
                for (auto& k:l) std::fprintf(stderr," [u %g..%g s%d]",param(d,k(0)).u,param(d,k(1)).u,half_of(k));
                std::fprintf(stderr,"\n");
            }
            if (start<0) return std::nullopt;
            nurbs::Loop piece;
            for (int i=0;i<n;++i) { auto& k=l[(start+i)%n]; if (half_of(k)!=h) break; piece.push_back(k); }
            if (std::count_if(l.begin(),l.end(),[&](auto& k) { return half_of(k)==h; })!=std::ptrdiff_t(piece.size())) return std::nullopt; // it comes back over its meridian
            parts.push_back(piece);
        }
        nurbs::Loop loop;
        if (band.size()==1) {
            auto& a=parts[0];
            loop.insert(loop.end(),a.begin(),a.end());
            P p=a.back().p.back(),q=a.front().p.front();
            if (!on_meridian(p,ub) && !on_meridian(p,ue)) return std::nullopt;
            loop.push_back(meridian(d,p,top));
            loop.push_back(meridian(d,top,q));
        }
        for (int i=0;i<2 && band.size()==2;++i) {
            auto& a=parts[i];
            auto& b=parts[1-i];
            loop.insert(loop.end(),a.begin(),a.end());
            P p=a.back().p.back(),q=b.front().p.front();
            if (!on_meridian(p,ub) && !on_meridian(p,ue)) return std::nullopt;
            loop.push_back(meridian(d,p,q));
        }
        exit_index[h].loops.push_back(loop);
        for (std::size_t i=0;i<loops.size();++i) {
            if (std::find(band.begin(),band.end(),int(i))!=band.end()) continue;
            if (sector(param(d,loops[i].front()(.5)).u)==h) exit_index[h].loops.push_back(loops[i]);
        }
    }
    return exit_index;
}

// Region of a loop in (u,v), unrolled around the angle of the first point.
struct Region { double u0,u1,v0,v1; };
Region region(const Piece& s) {
    double ref=param(s.d,s.loops.front().front().p.front()).u;
    Region g{1e300,-1e300,1e300,-1e300};
    for (auto& l:s.loops) {
        if (&l!=&s.loops.front() && g.u1-g.u0>pi) ref=(g.u0+g.u1)/2; // a hole more than half a turn from the first point
        auto m=unroll(s.d,s.sense,l,ref,48);
        if (&l!=&s.loops.front()) { // the whole loop in the turn of the others, not only its first point (a hole of 300 degrees)
            const auto [lo,hi]=std::minmax_element(m.begin(),m.end(),[](UV a,UV b) { return a.u<b.u; });
            const double turns=2*pi*std::round(((g.u0+g.u1)-(lo->u+hi->u))/(4*pi));
            if (turns!=0) for (auto& q:m) q.u+=turns;
        }
        std::size_t j=0;
        for (auto& k:l) for (int i=0;i<48;++i,++j) {
            auto q=m[j];
            if (!pole(s.d,k(i/48.))) { g.u0=std::min(g.u0,q.u); g.u1=std::max(g.u1,q.u); }
            g.v0=std::min(g.v0,q.v); g.v1=std::max(g.v1,q.v);
        }
    }
    // Include vertices exactly.
    for (auto& l:s.loops) for (auto& k:l) for (P p:{k.p.front(),k.p.back()}) {
        if (pole(s.d,p)) continue;
        auto q=param(s.d,p);
        q.u=rotate_at(q.u,(g.u0+g.u1)/2);
        g.u0=std::min(g.u0,q.u); g.u1=std::max(g.u1,q.u);
    }
    return g;
}
// The samples of region() can miss the extreme of a curved edge (by up to (1/48)^2/8 of its second derivative, for a
// fillet edge more than the margin of the patch). If the real extreme (golden section around the highest samples) lies
// outside the patch with its margin, the patch is widened to it: every edge lies on its face.
Region cover_edges(const Piece& s,Region g) {
    const double mu=std::max(1e-7,(g.u1-g.u0)*1e-6),mv=std::max(1e-7*(1+std::abs(g.v1)),(g.v1-g.v0)*1e-6);
    const double mid_u=(g.u0+g.u1)/2,mid_v=(g.v0+g.v1)/2;
    Region r=g;
    for (auto& l:s.loops) for (auto& k:l) for (int axis=0;axis<2;++axis) {
        auto value=[&](double t,bool& valid) {
            P p=k(t);
            auto q=param(s.d,p);
            valid=axis==1 || !pole(s.d,p);
            if (axis==0) return rotate_at(q.u,mid_u);
            return s.d.kind==Surface::torus?rotate_at(q.v,mid_v):q.v;
        };
        for (int sense:{-1,1}) {
            // A pole does not count: the angle is undetermined there (a meridian ending in the pole gave an arbitrary
            // angle, and the patch was widened to it: "trimmed face too wide for one piece").
            const auto top=peaks([&](double t) { bool valid; const double w=sense*value(t,valid); return valid?w:-1e300; },48);
            const double most=*std::max_element(top.begin(),top.end());
            if (!(most>-1e300)) continue;
            const double x=sense*most;
            if (axis==0 && sense>0 && x>g.u1+mu) r.u1=std::max(r.u1,x);
            if (axis==0 && sense<0 && x<g.u0-mu) r.u0=std::min(r.u0,x);
            if (axis==1 && sense>0 && x>g.v1+mv) r.v1=std::max(r.v1,x);
            if (axis==1 && sense<0 && x<g.v0-mv) r.v0=std::min(r.v0,x);
        }
    }
    return r;
}
bool rectangle(const Piece& s,const Region& g) {
    if (s.loops.size()!=1) return false;
    double mu=(g.u0+g.u1)/2;
    double su=std::max(1e-9,(g.u1-g.u0)*1e-9),sv=std::max(1e-9,(g.v1-g.v0)*1e-9);
    int sides=0;
    for (auto& k:s.loops.front()) {
        double u0=1e300,u1=-1e300,v0=1e300,v1=-1e300;
        for (int i=0;i<=8;++i) {
            P p=k(i/8.);
            auto q=param(s.d,p);
            q.u=rotate_at(q.u,mu);
            bool pole=(s.d.kind==Surface::sphere && std::abs(std::abs(q.v)-pi/2)<1e-9) ||
                      (s.d.kind==Surface::cone && std::abs(s.d.r+q.v*dmath::tan(s.d.angle))<1e-9) ||
                      (s.d.kind==Surface::torus && rolling_ball::pole(s.d,p));
            if (!pole) { u0=std::min(u0,q.u); u1=std::max(u1,q.u); }
            v0=std::min(v0,q.v); v1=std::max(v1,q.v);
        }
        bool fixed_u=u1-u0<su && (std::abs(u0-g.u0)<su || std::abs(u0-g.u1)<su);
        bool fixed_v=v1-v0<sv && (std::abs(v0-g.v0)<sv || std::abs(v0-g.v1)<sv);
        if (!fixed_u && !fixed_v) return false;
        ++sides;
    }
    return sides<=4;
}
}

// A rectangular face that is the complete patch over its region: every loop edge is a side of that patch, with the
// same parametrization. A rational quadratic arc of one piece in standard form (weights 1 at the end points, w /
// sqrt(w0 w2) in the middle): the same curve, the parametrization of arc() and cover(). A piece of a longer arc (cut
// in a boolean operation) has other weights at its end points.
Curve standard(Curve k) {
    if (k.g==2 && k.p.size()==3 && k.w.size()==3 && k.w[0]>0 && k.w[2]>0) {
        k.w={1.,k.w[1]/std::sqrt(k.w[0]*k.w[2]),1.};
    }
    return k;
}
// Does the face have a vertex in an apex or pole of its surface?
bool with_top(const Piece& s) {
    for (auto& l:s.loops) for (auto& k:l) for (P p:{k.p.front(),k.p.back()}) if (pole(s.d,p)) return true;
    return false;
}

static bool has_names(const Piece& s) { // also a piece of which only the edges have one: all its corners are cuts
    for (auto& l:s.loops) for (auto& k:l) if (k.a || k.b || k.id) return true;
    return false;
}

bool complete_patch(const Piece& s,const Region& gb) {
    // The sides of a patch have no names: a face with names keeps its own curves, unless its top needs a complete patch.
    if (has_names(s) && !with_top(s)) return false;
    if (!rectangle(s,gb)) return false;
    Patch patch=cover(s.d,gb.u0,gb.u1,gb.v0,gb.v1,false);
    // Not wider than the distance at which the shell takes two vertices as one (1e-8 mm): a complete patch takes the
    // sides of the patch as edges, and a neighbor that keeps its own edge must end at the same vertices.
    double sch=std::min(1e-8,1e-9*std::max(1.,norm(s.d.o)+s.d.r+s.d.R));
    // A face with an apex is only possible as a complete patch (the parametrization is singular in the apex): its
    // edges compared in standard form.
    const bool top=with_top(s);
    std::vector<Curve> sides; // each followed by itself turned round
    for (int i=0;i<4;++i) { sides.push_back(nurbs::edge(patch,i)); sides.push_back(nurbs::times(sides.back())); }
    for (auto& k0:s.loops.front()) {
        std::optional<Curve> standard_form;
        if (top) standard_form=standard(k0);
        const Curve& k=top?*standard_form:k0;
        bool found=false;
        for (int i=0;i<4 && !found;++i) {
            for (bool around:{false,true}) {
                const Curve& q=sides[std::size_t(2*i+around)];
                bool same=true;
                for (double tt:{0.,.25,.5,.75,1.}) same=same && norm(q(tt)-k(tt))<sch;
                // With an apex: the same curve in another structure (an arc in two pieces) counts too; the patch side
                // becomes the edge and the neighbor finds it as the same edge in another parametrization. Decided
                // exactly: the same vertices (the distance at which the shell takes two vertices as one) and the curve
                // lies on the same isoline of the surface: for a side along v (a meridian) every pole in the plane
                // through the axis and an end point off the axis (orient3d), for a side along u (a parallel) every
                // pole in the plane perpendicular to the axis through the first (exact::perpendicular); positive
                // weights. A curve of the face lies on the surface, so then it is that arc.
                if (!same && top && norm(q(0)-k(0))<sch && norm(q(1)-k(1))<sch) {
                    bool pos=true;
                    for (double w:k.w) pos=pos && w>0;
                    const double z[3]={s.d.z.x,s.d.z.y,s.d.z.z};
                    if (pos && i%2) {
                        const P a=pole(s.d,k.p.front())?k.p.back():k.p.front();
                        const P b=s.d.o+s.d.z;
                        const double o3[3]={s.d.o.x,s.d.o.y,s.d.o.z},b3[3]={b.x,b.y,b.z},a3[3]={a.x,a.y,a.z};
                        same=!pole(s.d,a);
                        for (P x:k.p) { const double x3[3]={x.x,x.y,x.z}; same=same && exact::orient3d(o3,b3,a3,x3)==0; }
                    } else if (pos) {
                        const double a3[3]={k.p[0].x,k.p[0].y,k.p[0].z};
                        same=true;
                        for (P x:k.p) { const double x3[3]={x.x,x.y,x.z}; same=same && exact::perpendicular(z,a3,x3); }
                    }
                }
                found=found || same;
            }
        }
        if (!found) {
            if (environment_set("WKERN_ROUND_TRACE")) {
                std::fprintf(stderr,"no patch side: kind %d u %.17g..%.17g v %g..%g curve g%d n%zu (%g,%g,%g)->(%g,%g,%g) m(%g,%g,%g)\n",int(s.d.kind),gb.u0,gb.u1,gb.v0,gb.v1,
                             k.g,k.p.size(),k(0).x,k(0).y,k(0).z,k(1).x,k(1).y,k(1).z,k(.5).x,k(.5).y,k(.5).z);
                for (int i=0;i<4;++i) { const Curve& r=sides[std::size_t(2*i)]; std::fprintf(stderr,"   side %d g%d n%zu (%g,%g,%g)->(%g,%g,%g) m(%g,%g,%g)\n",i,r.g,r.p.size(),r(0).x,r(0).y,r(0).z,r(1).x,r(1).y,r(1).z,r(.5).x,r(.5).y,r(.5).z); }
            }
            return false;
        }
    }
    return true;
}

// A complete patch takes its sides as edges (Solid::add). Those sides become the curves of the loop itself
// (complete_patch: the same parametrization within 1e-8): vertices and poles are then those of the hull, derived from
// the surfaces, and not the cos and sin of the angles of the patch (a vertex at (-10, -8, 2) came as (-10, -8,
// 1.9999999999999998) from r cos(pi/2)). A curve of another structure (degree, knots, number of poles) gives only its
// end points to the corners of the patch.
void stick_sides(Patch& patch,const nurbs::Loop& loop0,double sch,bool top) {
    nurbs::Loop loop=loop0;
    if (top) for (auto& k:loop) k=standard(k);
    const std::size_t t_now=patch.p.size(),nv=patch.p.front().size();
    // Side i forward: 0 v = 0 along u, 1 u = 1 along v, 2 v = 1 along u, 3 u = 0 along v.
    auto pole=[&](int i,std::size_t j)->std::pair<std::size_t,std::size_t> {
        switch (i) {
        case 0: return {j,0};
        case 1: return {t_now-1,j};
        case 2: return {j,nv-1};
        default: return {0,j};
        }
    };
    auto side=[&](int i) {
        Curve k{i%2?patch.gv:patch.gu,i%2?patch.kv:patch.ku,{},{}};
        const std::size_t n=i%2?nv:t_now;
        for (std::size_t j=0;j<n;++j) { auto [a,b]=pole(i,j); k.p.push_back(patch.p[a][b]); k.w.push_back(patch.w[a][b]); }
        return k;
    };
    // Every side once: in a face that runs round in one direction two sides coincide (the seam, twice in the loop),
    // and the second time the curve must get the other side, not the same one reversed again.
    bool used[4]={false,false,false,false};
    // A degenerate side (the apex or pole of the surface: all poles within sch of each other, no curve of the loop):
    // after snapping the corners all its poles get the vertex, so that it stays exactly degenerate.
    bool degenerate[4];
    for (int i=0;i<4;++i) {
        const Curve r=side(i);
        degenerate[i]=true;
        for (P q:r.p) degenerate[i]=degenerate[i] && norm(q-r.p.front())<sch;
    }
    for (auto& k:loop) for (int i=0;i<4;++i) {
        if (used[i]) continue;
        const Curve r=side(i);
        bool done=false;
        for (bool around:{false,true}) {
            const Curve q=around?nurbs::times(k):k;
            bool same=true;
            for (double tt:{0.,.25,.5,.75,1.}) same=same && norm(q(tt)-r(tt))<sch;
            if (!same) continue;
            if (q.g==r.g && q.k==r.k && q.p.size()==r.p.size()) {
                for (std::size_t j=0;j<q.p.size();++j) { auto [a,b]=pole(i,j); patch.p[a][b]=q.p[j]; patch.w[a][b]=q.w[j]; }
            } else {
                auto [a0,b0]=pole(i,0);
                auto [a1,b1]=pole(i,r.p.size()-1);
                patch.p[a0][b0]=q.p.front(); patch.p[a1][b1]=q.p.back();
            }
            done=true;
            used[i]=true;
            break;
        }
        if (done) break;
    }
    for (int i=0;i<4;++i) if (degenerate[i]) {
        const std::size_t n=i%2?nv:t_now;
        auto [a0,b0]=pole(i,0);
        const P angle=patch.p[a0][b0];
        for (std::size_t j=1;j<n;++j) { auto [a,b]=pole(i,j); patch.p[a][b]=angle; }
    }
}

// Divide a face (not a band) along meridian u = uc into two sides. Every loop is cut at the meridian; along the
// meridian the intersections lie alternately below and above the face and are joined in pairs with a seam. Holes go to
// the outer loop that contains them.
std::vector<Piece> part_meridian(const Piece& s,double mid,double uc) {
    const auto& d=s.d;
    auto u_of=[&](P p) { return rotate_at(param(d,p).u,mid); };
    const int sense=side_of_edges(s);
    struct Cut { P p; double v; int loop; std::size_t piece; int direction; };
    std::vector<nurbs::Loop> loops;
    std::vector<Cut> slices;
    const P anchor=d.kind==Surface::cylinder?meridian_anchor(s,uc):P{};
    for (std::size_t li=0;li<s.loops.size();++li) {
        nurbs::Loop exit_index;
        for (auto& k:s.loops[li]) {
            const int n=96;
            std::vector<double> ts{0};
            double previous=u_of(k(0))-uc;
            for (int i=1;i<=n;++i) {
                double ti=double(i)/n,f=u_of(k(ti))-uc;
                if ((previous<0)!=(f<0) && std::abs(f-previous)<pi) {
                    double t0=double(i-1)/n,t1=ti,f0=previous;
                    for (int it=0;it<80;++it) {
                        double tm=(t0+t1)/2,fm=u_of(k(tm))-uc;
                        if ((fm<0)==(f0<0)) { t0=tm; f0=fm; } else t1=tm;
                    }
                    double tm=(t0+t1)/2;
                    require(tm>1e-9 && tm<1-1e-9,"a round face of 170 degrees or more: the seam to divide it runs through one of its vertices");
                    ts.push_back(tm);
                }
                previous=f;
            }
            ts.push_back(1);
            const auto parts=cut_at(d,k,ts,ts.size()==3 && d.kind==Surface::cylinder?std::vector<P>{anchor}:std::vector<P>{});
            for (std::size_t i=1;i<ts.size();++i) {
                const Curve& piece=parts[i-1];
                exit_index.push_back(piece);
                if (i+1<ts.size()) {
                    P p=piece.p.back();
                    int r=u_of(piece(.5))<uc?1:-1; // from side A (u<uc) to B
                    slices.push_back({p,param(d,p).v,int(li),exit_index.size()-1,r});
                }
            }
        }
        loops.push_back(exit_index);
    }
    require(slices.size()%2==0,"the edges of a round face do not close on its surface");
    if (slices.empty()) return {s};
    std::vector<int> order(slices.size());
    for (std::size_t i=0;i<order.size();++i) order[i]=int(i);
    std::stable_sort(order.begin(),order.end(),[&](int a,int b) { return slices[a].v<slices[b].v; });
    std::vector<int> pairing(slices.size(),-1);
    for (std::size_t i=0;i+1<order.size();i+=2) {
        auto& a=slices[order[i]];
        auto& b=slices[order[i+1]];
        // Lower edge: the face lies above it.
        require(a.direction*sense>0 && b.direction*sense<0,"the edges of a round face cross each other, or run the wrong way round");
        pairing[order[i]]=order[i+1];
        pairing[order[i+1]]=order[i];
    }
    // Intersection after piece (loop, index): the end point of that piece.
    std::map<std::pair<int,std::size_t>,int> after;
    for (std::size_t i=0;i<slices.size();++i) after[{slices[i].loop,slices[i].piece}]=int(i);
    std::vector<std::vector<bool>> used(loops.size());
    for (std::size_t i=0;i<loops.size();++i) used[i].assign(loops[i].size(),false);
    std::vector<nurbs::Loop> created[2];
    for (std::size_t li=0;li<loops.size();++li) for (std::size_t si=0;si<loops[li].size();++si) {
        if (used[li][si]) continue;
        bool crosses=false;
        for (auto& sn:slices) crosses=crosses || sn.loop==int(li);
        int side=u_of(loops[li][si](.5))<uc?0:1;
        nurbs::Loop loop;
        if (!crosses) {
            for (std::size_t j=0;j<loops[li].size();++j) used[li][j]=true;
            created[side].push_back(loops[li]);
            continue;
        }
        int l=int(li); std::size_t k=si;
        for (int step=0;step<100000;++step) {
            if (used[l][k]) break;
            used[l][k]=true;
            loop.push_back(loops[l][k]);
            auto it=after.find({l,k});
            if (it==after.end()) { k=(k+1)%loops[l].size(); continue; }
            int j=pairing[it->second];
            loop.push_back(meridian(d,slices[it->second].p,slices[j].p));
            l=slices[j].loop; k=(slices[j].piece+1)%loops[l].size();
        }
        created[side].push_back(loop);
    }
    std::vector<Piece> exit_index;
    for (auto& side:created) for (auto& x:by_outer_loop(d,s.sense,side,mid,sense)) exit_index.push_back(std::move(x));
    return exit_index;
}

namespace {
// Does a trimmed face of revolution fit in one rational piece (cover with single)? The region with the widening of
// cover_edges (the extreme of a curved edge between the samples) and the margin of the patch stays below 170 degrees.
// If not, it is divided instead of refused ("trimmed face too wide for one piece").
bool in_one_piece(const Piece& t,const Region& gb) {
    if (!(gb.u1-gb.u0<large_piece-1e-3)) return false;
    if (gb.u1-gb.u0<large_piece-.2) return true;  // amply below: the widening is a fraction of a sample step
    const Region gd=cover_edges(t,gb);
    const double mu=std::max(1e-7,(gd.u1-gd.u0)*1e-6);
    return gd.u1-gd.u0+2*mu<large_piece;
}
// Divide a face of revolution until every piece is within 170 degrees or a complete patch. No meridian in a plane to
// avoid (vm).
void part_wide(std::vector<Piece> work,std::vector<Piece>& all,const Avoid* vm=nullptr) {
    while (!work.empty()) {
        Piece t=work.back(); work.pop_back();
        auto gb=region(t);
        if (in_one_piece(t,gb) || complete_patch(t,gb)) { all.push_back(t); continue; }
        if (environment_set("WKERN_ROUND_TRACE"))
            std::fprintf(stderr,"wide: kind %d u %g..%g v %g..%g loops %zu curves %zu o=(%g,%g,%g)\n",int(t.d.kind),
                         gb.u0,gb.u1,gb.v0,gb.v1,t.loops.size(),t.loops.front().size(),t.d.o.x,t.d.o.y,t.d.o.z);
        double mid=(gb.u0+gb.u1)/2,uc=mid;
        // Away from vertices, and from the seams between the pieces of an edge that is not a circular arc: that one is
        // cut by knot insertion (subcurve), and a cut close to an existing knot leaves a cell of length zero (a
        // circular arc is rebuilt from its end points). The meridian is a free choice: it ends up in general position
        // against the edge.
        // Also away from where an edge turns back: it would cross the meridian twice between two samples (part_meridian: 96 on an edge,
        // up to 5.4e-4 of the half width of a circle).
        std::vector<double> seams,back;
        for (auto& l:t.loops) for (auto& k:l) {
            for (double u:turns(t.d,k,0,mid)) back.push_back(u);
            P c,n;
            if (circular_arc(k,c,n)) continue;
            for (std::size_t i=1;i+1<k.k.size();++i)
                if (k.k[i]>0 && k.k[i]<1 && k.k[i]!=k.k[i-1]) seams.push_back(param(t.d,k(k.k[i])).u);
        }
        for (int trial=0;trial<20;++trial) {
            bool freeform=true;
            for (auto& l:t.loops) for (auto& k:l)
                freeform=freeform && std::abs(rotate_at(param(t.d,k.p.front()).u,mid)-uc)>1e-4;
            for (double u:seams) freeform=freeform && std::abs(rotate_at(u,mid)-uc)>1e-4;
            for (double u:back) freeform=freeform && std::abs(rotate_at(u,mid)-uc)>1e-3;
            freeform=freeform && !meridian_avoided(t.d,uc,gb.v0,gb.v1,vm);
            if (freeform) break;
            uc=mid+(gb.u1-gb.u0)*0.0123*(trial+1)*(trial%2?1:-1);
        }
        auto parts=part_meridian(t,mid,uc);
        require(parts.size()>=2,"a round face of 170 degrees or more that no seam divides");
        for (auto& x:parts) work.push_back(x);
    }
}
// A spline face with a collapsed edge (a three-sided face with an apex) whose loop consists of exactly the other edges
// of its patch: the complete patch, because the apex is a singular point of the parametrization and cannot lie in a
// trim loop. A full torus: one face bounded only by its two seams (a parallel about the axis and a meridian around the
// tube, each there and back, all four closed at the same point). It runs round in both directions and fits in no
// patch; it becomes a grid of 4 x 4 rectangles in (u, v) with circular arcs as edges (each 90 degrees about the axis
// and 90 degrees around the tube). The vertices lie on the surface, the first is the point of the seams itself; every
// edge is made once and used by both neighbors.
bool part_full_torus(const Piece& s,std::vector<Piece>& exit_index) {
    const auto& d=s.d;
    if (d.kind!=Surface::torus || !(d.R>d.r) || !(d.r>0) || s.loops.size()!=1 || s.loops[0].size()!=4) return false;
    const double size=d.R+d.r;
    for (auto& k:s.loops[0]) if (norm(k.p.front()-k.p.back())>1e-9*size) return false;
    for (auto& k:s.loops[0]) if (norm(k.p.front()-s.loops[0][0].p.front())>1e-9*size) return false;
    constexpr int N=4;
    const P q=s.loops[0][0].p.front();
    const UV a=param(d,q);
    const P y=local_y(d);
    std::array<std::array<P,N>,N> p;
    for (int i=0;i<N;++i) for (int j=0;j<N;++j) {
        if (!i && !j) { p[0][0]=q; continue; }
        const double u=a.u+2*pi*i/N,v=a.v+2*pi*j/N;
        const P er=d.x*dmath::cos(u)+y*dmath::sin(u);
        p[i][j]=d.o+er*(d.R+d.r*dmath::cos(v))+d.z*(d.r*dmath::sin(v));
    }
    // par[i][j]: parallel at v_j from u_i to u_i+1; mer[i][j]: meridian at u_i from v_j to v_j+1.
    std::array<std::array<Curve,N>,N> par,mer;
    for (int i=0;i<N;++i) for (int j=0;j<N;++j) {
        const double v=a.v+2*pi*j/N,u=a.u+2*pi*i/N;
        par[i][j]=arc(d.o+d.z*(d.r*dmath::sin(v)),d.z,p[i][j],p[(i+1)%N][j]);
        const P er=d.x*dmath::cos(u)+y*dmath::sin(u);
        mer[i][j]=arc(d.o+er*d.R,cross(er,d.z),p[i][j],p[i][(j+1)%N]);
    }
    for (int i=0;i<N;++i) for (int j=0;j<N;++j) {
        nurbs::Loop l{par[i][j],mer[(i+1)%N][j],nurbs::times(par[i][(j+1)%N]),nurbs::times(mer[i][j])};
        if (!s.sense) l=nurbs::times(l);
        exit_index.push_back(Piece{d,s.sense,{l}});
    }
    return true;
}

bool patch_with_top(const Piece& s) {
    if (s.d.kind!=Surface::spline || s.loops.size()!=1) return false;
    const auto& patch=s.d.patch;
    double size=1;
    for (auto& row:patch.p) for (P q:row) size=std::max({size,std::abs(q.x),std::abs(q.y),std::abs(q.z)});
    const double tol=1e-9*size;
    std::vector<Curve> edges;
    for (int i=0;i<4;++i) {
        Curve k=nurbs::edge(patch,i);
        bool zero=true;
        for (P q:k.p) zero=zero && norm(q-k.p.front())<=tol;
        if (!zero) edges.push_back(k);
    }
    const auto& loop=s.loops.front();
    if (edges.size()==4 || edges.size()!=loop.size()) return false;
    for (auto& k:loop) {
        bool found=false;
        for (auto& e:edges) {
            const bool forward=norm(k.p.front()-e.p.front())<=tol && norm(k.p.back()-e.p.back())<=tol;
            const bool back=norm(k.p.front()-e.p.back())<=tol && norm(k.p.back()-e.p.front())<=tol;
            if ((forward || back) && norm(k(.5)-e(.5))<=tol) found=true;
        }
        if (!found) return false;
    }
    return true;
}
// A cone or sphere piece with its apex or pole as vertex is only possible as a complete patch (the apex is a singular
// point of every parametrization). If the boundary opposite the apex has more than one curve, the piece is divided
// into sectors per curve, with seams from every vertex to the apex. So is one too wide for a patch, halfway that curve, or halfway
// between its two meridians if they meet again in the other pole.
bool part_top(const Piece& s,std::vector<Piece>& exit_index) {
    // Also the apex of a spindle or horn torus (r >= R: the tube touches or cuts the axis).
    const bool torus_top=s.d.kind==Surface::torus && s.d.r>=s.d.R;
    if (s.loops.size()!=1 || (s.d.kind!=Surface::cone && s.d.kind!=Surface::sphere && !torus_top)) return false;
    auto& l=s.loops.front();
    const int n=int(l.size());
    auto fits=[&] { const auto g=region(s); return in_one_piece(s,g) || complete_patch(s,g); };
    if (n<=3 && fits()) return false;
    int in=-1;
    for (int i=0;i<n;++i) if (pole(s.d,l[i].p.back())) in=i;
    if (in<0) return false;
    const auto& d=s.d;
    P top=l[in].p.back();
    const int out=(in+1)%n;
    // The two sides at the apex, of one or more edges along a meridian, and the edges between them.
    auto along=[&](const Curve& k,const Curve& side) {
        const double u=param(d,side(.5)).u;
        for (double t:{0.,.25,.5,.75,1.}) if (const P p=k(t);!pole(d,p) && std::abs(rotate_at(param(d,p).u,u)-u)>1e-9) return false;
        return true;
    };
    nurbs::Loop first{l[out]},last{l[in]},chain;
    int i=(out+1)%n,end=in;
    for (;i!=end && !pole(d,l[i].p.front()) && along(l[i],l[out]);i=(i+1)%n) first.push_back(l[i]);
    for (;i!=end && !pole(d,l[(end+n-1)%n].p.back()) && along(l[(end+n-1)%n],l[in]);end=(end+n-1)%n) last.insert(last.begin(),l[(end+n-1)%n]);
    for (;i!=end;i=(i+1)%n) chain.push_back(l[i]);
    if (chain.size()<2 && fits()) return false;
    if (chain.empty()) {
        const P far=first.back().p.back();
        if (!pole(d,far)) return false;
        const auto g=region(s);
        const P mid=at(d,{(g.u0+g.u1)/2,(g.v0+g.v1)/2});
        first.push_back(meridian(d,far,mid)); first.push_back(meridian(d,mid,top));
        last.insert(last.begin(),{meridian(d,top,mid),meridian(d,mid,far)});
        exit_index.push_back(Piece{d,s.sense,{std::move(first)}});
        exit_index.push_back(Piece{d,s.sense,{std::move(last)}});
        return true;
    }
    if (chain.size()==1) { const Curve k=chain[0]; chain={sub_edge(k,0,.5),sub_edge(k,.5,1)}; chain[0].p.back()=chain[1].p.front(); }
    for (std::size_t j=0;j<chain.size();++j) {
        nurbs::Loop x=j==0?first:nurbs::Loop{meridian(d,top,chain[j].p.front())};
        x.push_back(chain[j]);
        if (j+1<chain.size()) x.push_back(meridian(d,chain[j].p.back(),top));
        else x.insert(x.end(),last.begin(),last.end());
        exit_index.push_back(Piece{d,s.sense,{std::move(x)}});
    }
    return true;
}

// The middle tube angle of a torus face between two loops that go round the axis, if v0 does not lie between them, clear of both. With the
// outward side up, the face lies to the left of a loop: on the side of rising v if the loop runs with rising u.
std::optional<double> band_middle(const Piece& s) {
    std::array<double,2> bound{};
    std::array<bool,2> has{};
    for (auto& l:s.loops) {
        const double turn=circuit(s.d,l)*(s.sense?1:-1);
        if (std::abs(turn)<=pi) continue;
        const int k=turn>0?0:1;
        if (has[k]) return std::nullopt;
        has[k]=true;
        double c=0,sn=0;
        for (auto& e:l) for (int i=0;i<8;++i) { const double v=param(s.d,e(i/8.)).v; c+=dmath::cos(v); sn+=dmath::sin(v); }
        bound[k]=dmath::atan2(sn,c);
    }
    if (!has[0] || !has[1]) return std::nullopt;
    auto from=[&](double v) { const double x=std::fmod(v-bound[0],2*pi); return x<0?x+2*pi:x; };
    const double width=from(bound[1]);
    if (const double at=from(s.d.v0);at>1e-3*width && at<(1-1e-3)*width) return std::nullopt;
    return bound[0]+width/2;
}

}
// Names for the points where a named edge was cut: one name per edge and place (its two faces may cut it in the same place).
// A seam between two such points takes the names of its neighbors in the loop.
struct CutNames {
    double tol; // two cuts of one edge this close are one, as in clip_shared
    double apart; // vertices of the solid lie further apart than this: a second cut that close moves to the first
    int next;
    const Hull& hull;
    std::map<int,std::vector<std::pair<P,int>>> cuts; // edge name -> its cuts
    int at(const Curve& k,P p) {
        auto& row=cuts[std::abs(k.id)];
        for (auto& [q,name]:row) if (norm(p-q)<=std::max(tol,apart)) return name;
        row.push_back({p,++next});
        return next;
    }
    // A piece of which a cut lies further than tol from the first cut of that name is cut from its edge again, there.
    void move(Curve& k) const {
        P to[2]={k.p.front(),k.p.back()};
        bool moved=false;
        const auto row=cuts.find(std::abs(k.id));
        if (row==cuts.end()) return;
        for (auto& [q,name]:row->second) for (int i:{0,1}) if ((i?k.b:k.a)==name && norm(q-to[i])>tol) { to[i]=q; moved=true; }
        if (!moved) return;
        const auto& e=hull.edges[std::size_t(std::abs(k.id)-1)];
        const Curve whole=k.id>0?e.k:nurbs::times(e.k);
        const int first=(k.id>0?e.a:e.b)+1,last=(k.id>0?e.b:e.a)+1;
        Curve r=sub_edge(whole,k.a==first?0:closest(whole,to[0]),k.b==last?1:closest(whole,to[1]));
        r.p.front()=to[0]; r.p.back()=to[1];
        r.id=k.id; r.a=k.a; r.b=k.b;
        k=std::move(r);
    }
    void give(std::vector<Piece>& all) {
        for (auto& s:all) if (has_names(s)) for (auto& l:s.loops) {
            for (auto& k:l) if (k.id) {
                if (!k.a) k.a=at(k,k.p.front());
                if (!k.b) k.b=at(k,k.p.back());
                move(k);
            }
            const std::size_t n=l.size();
            for (std::size_t i=0;i<n;++i) if (!l[i].id) {
                const Curve &before=l[(i+n-1)%n],&after=l[(i+1)%n];
                if (!l[i].a) l[i].a=before.b;
                if (!l[i].b) l[i].b=after.a;
                if (before.id && norm(l[i].p.front()-before.p.back())>tol) l[i].p.front()=before.p.back();
                if (after.id && norm(l[i].p.back()-after.p.front())>tol) l[i].p.back()=after.p.front();
            }
        }
    }
};
// Cut a shared edge that was cut in one face in its neighbors too.
void clip_shared(std::vector<Piece>& all) {
    struct Knot { P p; int name,before,after; }; // the names of the point and of the two edges that meet there in the loop
    std::vector<Knot> knots;
    double size=1;
    for (auto& s:all) for (auto& l:s.loops) for (std::size_t i=0;i<l.size();++i) {
        const Curve& k=l[i];
        knots.push_back({k.p.front(),k.a,std::abs(l[(i+l.size()-1)%l.size()].id),std::abs(k.id)});
        size=std::max({size,std::abs(k.p.front().x),std::abs(k.p.front().y),std::abs(k.p.front().z)});
    }
    const double tol=1e-9*size;
    for (auto& s:all) for (auto& l:s.loops) {
        nurbs::Loop exit_index;
        for (auto& k0:l) {
            std::vector<Curve> stack;
            stack.push_back(std::move(k0));
            while (!stack.empty()) {
                Curve k=std::move(stack.back()); stack.pop_back();
                P lo=k.p.front(),hi=lo;
                for (P q:k.p) {
                    lo={std::min(lo.x,q.x),std::min(lo.y,q.y),std::min(lo.z,q.z)};
                    hi={std::max(hi.x,q.x),std::max(hi.y,q.y),std::max(hi.z,q.z)};
                }
                bool clipped=false;
                for (const Knot& q:knots) {
                    const P v=q.p;
                    // A named edge is cut where a piece of that same edge ends, and nowhere else.
                    const int id=std::abs(k.id);
                    if (id && ((q.before!=id && q.after!=id) || q.name==k.a || q.name==k.b)) continue;
                    if (v.x<lo.x-tol || v.y<lo.y-tol || v.z<lo.z-tol || v.x>hi.x+tol || v.y>hi.y+tol || v.z>hi.z+tol) continue;
                    if (norm(v-k.p.front())<=tol || norm(v-k.p.back())<=tol) continue;
                    double tv=closest(k,v);
                    if (tv<=1e-9 || tv>=1-1e-9 || norm(k(tv)-v)>tol) continue;
                    Curve a=sub_edge(k,0,tv),b=sub_edge(k,tv,1);
                    a.p.back()=v; b.p.front()=v;
                    a.b=b.a=q.name;
                    stack.push_back(std::move(b)); stack.push_back(std::move(a));
                    clipped=true;
                    break;
                }
                if (!clipped) exit_index.push_back(std::move(k));
            }
        }
        l=std::move(exit_index);
    }
}

nurbs::Analytic analytic(const Surface& d,bool sense) {
    nurbs::Analytic a;
    a.kind=d.kind==Surface::plane?0:d.kind==Surface::cylinder?1:d.kind==Surface::cone?2:d.kind==Surface::sphere?3:4;
    a.o=d.o; a.z=d.z; a.x=d.x; a.sense=sense;
    if (a.kind) a.r=d.r;
    a.k=a.kind==4?d.R:a.kind==2?dmath::tan(d.angle):0;
    return a;
}
std::array<std::array<double,3>,3> three_points(const nurbs::Analytic& a) {
    const P b=a.o+a.x,c=a.o+cross(a.z,a.x);
    return {{{a.o.x,a.o.y,a.o.z},{b.x,b.y,b.z},{c.x,c.y,c.z}}};
}
bool same_surface(const nurbs::Analytic& a,const Surface& d) {
    const double ao[3]={a.o.x,a.o.y,a.o.z},az[3]={a.z.x,a.z.y,a.z.z},dz[3]={d.z.x,d.z.y,d.z.z},dor[3]={d.o.x,d.o.y,d.o.z};
    const bool same_o=a.o.x==d.o.x && a.o.y==d.o.y && a.o.z==d.o.z;
    switch (d.kind) {
    case Surface::plane: return a.kind==0 && exact::parallel(az,dz) && exact::perpendicular(az,ao,dor);
    case Surface::cylinder:
        return a.kind==1 && a.r==d.r && exact::parallel(az,dz) && exact::sphere_touches_cylinder(dor,0,ao,az,0);
    case Surface::sphere: return a.kind==3 && a.r==d.r && same_o;
    case Surface::torus: return a.kind==4 && d.R>=0 && a.r==d.r && a.k==d.R && same_o && exact::parallel(az,dz);
    case Surface::cone: return a.kind==2 && a.r==d.r && a.k==dmath::tan(d.angle) && same_o && a.z==d.z;
    default: return false;
    }
}
bool touch_exactly(const nurbs::Analytic& a,const nurbs::Analytic& b) {
    const nurbs::Analytic *x=&a,*y=&b;
    if (x->kind>y->kind) std::swap(x,y);
    const double xo[3]={x->o.x,x->o.y,x->o.z},xz[3]={x->z.x,x->z.y,x->z.z},yo[3]={y->o.x,y->o.y,y->o.z},yz[3]={y->z.x,y->z.y,y->z.z};
    // Two pieces of one plane with the same outward side (a union that left a wall and its extension side by side).
    if (x->kind==0 && y->kind==0)
        return (dot(x->z,y->z)>0)==(x->sense==y->sense) && exact::parallel(xz,yz) && exact::perpendicular(xz,xo,yo);
    if (x->kind==0 && y->kind==1) {
        const auto p=three_points(*x);
        return exact::cylinder_touches_face(p[0].data(),p[1].data(),p[2].data(),yo,yz,y->r)!=0;
    }
    if (x->kind==1 && y->kind==3) return x->r==y->r && exact::sphere_touches_cylinder(yo,0,xo,xz,0);
    // The same cylinder: equal radius, parallel axes, the point of one on the axis of the other.
    if (x->kind==1 && y->kind==1) return x->r==y->r && exact::parallel(xz,yz) && exact::sphere_touches_cylinder(yo,0,xo,xz,0);
    if (x->kind==3 && y->kind==3) return x->o==y->o && x->r==y->r;
    return x->kind==y->kind && x->o==y->o && x->z==y->z && x->r==y->r && x->k==y->k; // two pieces of one cone or torus
}
bool touch_through_construction(const Hull& r,const nurbs::Analytic& a,const nurbs::Analytic& b) {
    for (auto& x:r.touch)
        if ((same_surface(a,x.a) && same_surface(b,x.b)) || (same_surface(a,x.b) && same_surface(b,x.a))) return true;
    return false;
}
void inherit_touch(Hull& u,const Hull& r) {
    auto equal=[](const Surface& x,const Surface& y) {
        return x.kind==y.kind && x.o==y.o && x.z==y.z && x.r==y.r && x.R==y.R && x.angle==y.angle;
    };
    for (auto& f:r.touch) {
        bool al=false;
        for (auto& g:u.touch) al=al || (equal(f.a,g.a) && equal(f.b,g.b));
        if (!al) u.touch.push_back(f);
    }
}

nurbs::Solid solid(const Hull& hull) { return solid(hull,{}); }

nurbs::Solid solid(const Hull& hull,const std::vector<std::pair<P,P>>& avoid) {
    const Avoid* vm=avoid.empty()?nullptr:&avoid;
    std::vector<Piece> all;
    for (auto& s:pieces(hull,true)) {
        if (s.d.kind==Surface::torus) {
            // The seam of the tube angle opposite the middle of the face.
            double c=0,sn=0;
            for (auto& l:s.loops) for (auto& k:l) for (int i=0;i<8;++i) {
                P e=k(i/8.)-s.d.o,y=cross(s.d.z,s.d.x);
                double h=dot(e,s.d.z),rho=dmath::hypot(dot(e,s.d.x),dot(e,y));
                double v=dmath::atan2(h,rho-s.d.R);
                c+=dmath::cos(v); sn+=dmath::sin(v);
            }
            if (dmath::hypot(c,sn)>1e-9) s.d.v0=dmath::atan2(sn,c);
            // A band between two loops about the axis: the middle has to lie between them, on the side of the face. The mean
            // above cancels for two loops opposite each other on the tube, and lies on the far side for a band wider than that.
            if (const auto m=band_middle(s)) s.d.v0=*m;
        }
        if (part_full_torus(s,all)) continue;
        if (s.d.kind==Surface::torus) if (const auto t=tube_middle(s)) s.d.v0=*t;
        if (revolution(s.d)) {
            std::optional<std::vector<Piece>> band;
            if (!goes_all_round(s)) band=part_band(s,vm);
            part_wide(band?std::move(*band):part_grid(s,vm),all,vm);
        }
        else all.push_back(s);
    }
    // Cutting in the neighbors can break a complete patch: then divide after all, and cut again.
    CutNames names{1e-9*std::max(1.,hull.size()),nurbs::Solid::resolution,int(hull.points.size()),hull,{}};
    for (int rounded=0;;++rounded) {
        if (hull.close_points) names.give(all);
        clip_shared(all);
        std::vector<Piece> created;
        bool more=false;
        for (auto& t:all) {
            if (revolution(t.d) && part_top(t,created)) { more=true; continue; }
            if (revolution(t.d)) {
                auto gb=region(t);
                if (!in_one_piece(t,gb) && !complete_patch(t,gb)) { part_wide({t},created,vm); more=true; continue; }
            }
            created.push_back(t);
        }
        all=std::move(created);
        if (!more) break;
        require(rounded<6,"a round face of 170 degrees or more after every cut at the vertices of its neighbours");
    }
    // The geometry of the faces, each on its own; they are added to the solid in order afterwards.
    struct Made { Patch patch; bool full=false,around=false; std::size_t outer=0; };
    std::vector<Made> made(all.size());
    const bool trace=environment_set("WKERN_ROUND_TRACE");
    auto make_face=[&](std::size_t nr) {
        Piece& s=all[nr];
        Made& m=made[nr];
        auto& d=s.d;
        if (d.kind==Surface::plane) {
            P nrm=d.z*(s.sense?1.:-1.);
            for (std::size_t i=0;i<s.loops.size();++i) {
                P a{};
                P c=s.loops[i].front().p.front();
                P previous=c;
                for (auto& k:s.loops[i]) for (int j=1;j<=16;++j) { P q=k(j/16.); a=a+cross(previous-c,q-c); previous=q; }
                if (dot(a,nrm)>0) { m.outer=i; break; }
            }
            return;
        }
        Patch& patch=m.patch;
        bool& full=m.full;
        if (d.kind==Surface::spline) { patch=d.patch; full=patch_with_top(s); }
        else {
            auto gb=region(s);
            require(gb.u1-gb.u0<2*pi-1e-9,"a round face that goes all the way round its axis and that no seam divides");
            full=complete_patch(s,gb);
            auto make=[&](Region gb) {
                double mu=full?0:std::max(1e-7,(gb.u1-gb.u0)*1e-6),mv=full?0:std::max(1e-7*(1+std::abs(gb.v1)),(gb.v1-gb.v0)*1e-6);
                if (d.kind==Surface::sphere) { gb.v0=std::max(-pi/2,gb.v0-mv); gb.v1=std::min(pi/2,gb.v1+mv); }
                else if (d.kind==Surface::cone) {
                    double t=dmath::tan(d.angle),apex=-d.r/t;
                    gb.v0-=mv; gb.v1+=mv;
                    if (t>0) gb.v0=std::max(gb.v0,apex); else if (t<0) gb.v1=std::min(gb.v1,apex);
                } else if (d.kind==Surface::torus && d.r>=std::abs(d.R) && d.R!=0) {
                    // Spindle or horn torus, also its inner part (R < 0): not past the tube angle of the apex on the axis (R + r cos v = 0), like
                    // the apex of a cone: otherwise the patch runs across the axis and the boundary of the face
                    // measures wrongly there. A vertex in the apex: up to exactly there (the samples of region() do
                    // not reach the end point).
                    const double va=dmath::acos(-d.R/d.r);
                    gb.v0-=mv; gb.v1+=mv;
                    if (gb.v1<=va+mv && gb.v0>=-va-mv) {
                        gb.v0=std::max(gb.v0,-va); gb.v1=std::min(gb.v1,va);
                        // Which side: the bound closest to the apex (for a horn torus the apex lies at height 0).
                        for (auto& l:s.loops) for (auto& k:l) for (P p:{k.p.front(),k.p.back()})
                            if (pole(d,p)) { if (std::abs(gb.v1-va)<=std::abs(gb.v0+va)) gb.v1=va; else gb.v0=-va; }
                    }
                } else { gb.v0-=mv; gb.v1+=mv; }
                return cover(d,gb.u0-mu,gb.u1+mu,gb.v0,gb.v1,!full);
            };
            const Region gd=full?gb:cover_edges(s,gb);
            if (trace)
                std::fprintf(stderr,"region u [%.17g, %.17g] v [%.17g, %.17g], after the edges u [%.17g, %.17g] v [%.17g, %.17g]\n",
                             gb.u0,gb.u1,gb.v0,gb.v1,gd.u0,gd.u1,gd.v0,gd.v1);
            patch=make(gd);
            // Only for a cylinder (the fillets between planes): for a sphere or torus the snapping changed the
            // decisions about tangency in the union (OCCT degeneracy cases c58, c68), without the offset needing it.
            if (full && d.kind==Surface::cylinder) stick_sides(patch,s.loops.front(),std::min(1e-8,1e-9*std::max(1.,norm(d.o)+d.r+d.R)),with_top(s));
        }
        // Orientation of the patch against the outward normal.
        auto j=patch(.5,.5);
        P ln=cross(j.du,j.dv),nn;
        d.foot(j.p,nn,j.p);
        if (!s.sense) nn=nn*-1.;
        const bool around=m.around=dot(ln,nn)<0;
        if (trace) {
            std::fprintf(stderr,"face %zu kind %d loops %zu full %d rev %d curves",nr,int(d.kind),
                         s.loops.size(),int(full),int(around));
            for (auto& l:s.loops) std::fprintf(stderr," %zu",l.size());
            std::fprintf(stderr," o=(%g,%g,%g) z=(%g,%g,%g) r=%g\n",d.o.x,d.o.y,d.o.z,d.z.x,d.z.y,d.z.z,d.r);
        }
        if (!full && trace) {
            nurbs::Field v; v.patch=patch;
            nurbs::Chart chart(v,s.loops.front().front()(.5));
            double jump=0,error=0;
            for (auto& l:s.loops) for (auto& k:l) {
                try {
                    P previous=chart.uv(k(0));
                    for (int i=1;i<=200;++i) {
                        P q=k(i/200.),w=chart.uv(q);
                        jump=std::max(jump,norm(w-previous));
                        error=std::max(error,norm(patch(w.x,w.y).p-q));
                        previous=w;
                    }
                } catch (const std::exception& x) {
                    std::fprintf(stderr,"   curve g%d n%zu (%g,%g,%g)->(%g,%g,%g): %s\n",k.g,k.p.size(),k(0).x,k(0).y,k(0).z,
                                 k(1).x,k(1).y,k(1).z,x.what());
                    for (int i=0;i<=200;++i) {
                        P q=k(i/200.);
                        double best=1e100; P w;
                        for (int a=0;a<=40;++a) for (int b=0;b<=40;++b) {
                            double f=norm(patch(a/40.,b/40.).p-q);
                            if (f<best) { best=f; w={a/40.,b/40.,0}; }
                        }
                        for (int it=0;it<200;++it) {
                            auto j=patch(w.x,w.y);
                            P nn=cross(j.du,j.dv),d=q-j.p;
                            double du=dot(cross(d,j.dv),nn)/dot(nn,nn),dv=dot(cross(j.du,d),nn)/dot(nn,nn);
                            w.x=std::clamp(w.x+du,0.,1.); w.y=std::clamp(w.y+dv,0.,1.);
                        }
                        double f=norm(patch(w.x,w.y).p-q);
                        if (f>1e-8) std::fprintf(stderr,"      i %d q (%.9g,%.9g,%.9g) uv (%g,%g) distance %g\n",i,q.x,q.y,q.z,w.x,w.y,f);
                    }
                }
            }
            std::fprintf(stderr,"   jump %g error %g\n",jump,error);
            if (environment_set("WKERN_ROUND_CURVES")) for (auto& l:s.loops) for (auto& k:l) {
                P a=chart.uv(k(0)),b=chart.uv(k(1));
                std::fprintf(stderr,"      g%d n%zu (%.4f,%.4f)->(%.4f,%.4f) xyz (%.3f,%.3f,%.3f)->(%.3f,%.3f,%.3f)\n",k.g,k.p.size(),
                             a.x,a.y,b.x,b.y,k(0).x,k(0).y,k(0).z,k(1).x,k(1).y,k(1).z);
            }
        }
        if (!full && s.loops.size()>1) {
            double best=-1;
            nurbs::Field temporary; temporary.patch=patch;
            for (std::size_t i=0;i<s.loops.size();++i) {
                double lo[2]={1e300,1e300},hi[2]={-1e300,-1e300};
                for (auto& k:s.loops[i]) for (int t=0;t<8;++t) {
                    nurbs::Chart chart(temporary,k(.5));
                    P q=chart.uv(k(t/8.));
                    lo[0]=std::min(lo[0],q.x); hi[0]=std::max(hi[0],q.x);
                    lo[1]=std::min(lo[1],q.y); hi[1]=std::max(hi[1],q.y);
                }
                double a=(hi[0]-lo[0])*(hi[1]-lo[1]);
                if (a>best) { best=a; m.outer=i; }
            }
        }
    };
    threads::for_all_when(!trace && all.size()>=64,all.size(),make_face);
    nurbs::Solid g;
    g.deviation=hull.deviation;
    for (std::size_t nr=0;nr<all.size();++nr) {
        auto& s=all[nr];
        const Made& m=made[nr];
        const auto& d=s.d;
        std::vector<nurbs::Loop> holes;
        if (!m.full) for (std::size_t i=0;i<s.loops.size();++i) if (i!=m.outer) holes.push_back(s.loops[i]);
        if (d.kind==Surface::plane) g.face(s.loops[m.outer],holes);
        else if (m.full) g.append(m.patch,m.around,has_names(s)?s.loops.front():nurbs::Loop{});
        else g.trim(m.patch,s.loops[m.outer],holes,m.around);
        // The surface itself (point, normal and direction from STEP, exact) stays with the face: a decision about position in that
        // face is later made on the surface, not on the rounded points of its edges. A lemon (torus with R < 0) has no torus surface
        // in STEP: the exact rational patch.
        if (d.kind!=Surface::spline && !(d.kind==Surface::torus && d.R<0))
            g.fields.back().analytic=std::make_shared<nurbs::Analytic>(analytic(d,s.sense));
    }
    if (environment_set("WKERN_ROUND_TRACE")) {
        std::vector<int> forward(g.edges.size(),-1),back(g.edges.size(),-1);
        for (std::size_t j=0;j<g.fields.size();++j) for (auto& l:g.fields[j].loops) for (int id:l) {
            int& z=(id>0?forward:back)[std::abs(id)-1];
            if (z>=0) {
                auto& e=g.edges[std::abs(id)-1];
                P m=e.curve(.5);
                std::fprintf(stderr,"DOUBLE edge %d in face %d and %zu m(%.4f,%.4f,%.4f)\n",std::abs(id)-1,z,j,m.x,m.y,m.z);
            }
            z=int(j);
        }
        for (std::size_t j=0;j<g.fields.size();++j) for (auto& l:g.fields[j].loops) for (std::size_t q=0;q<l.size();++q) {
            auto& e=g.edges[std::abs(l[q])-1];
            auto& f=g.edges[std::abs(l[(q+1)%l.size()])-1];
            const auto end=l[q]>0?e.b:e.a,begin=l[(q+1)%l.size()]>0?f.a:f.b;
            if (end!=begin) {
                P x=g.points[end],y=g.points[begin];
                std::fprintf(stderr,"OPEN loop in face %zu after edge %d: (%.9g,%.9g,%.9g) to (%.9g,%.9g,%.9g)\n",j,std::abs(l[q])-1,
                             x.x,x.y,x.z,y.x,y.y,y.z);
            }
        }
        for (std::size_t i=0;i<g.edges.size();++i) if (forward[i]<0 || back[i]<0) {
            auto& e=g.edges[i];
            P a=g.points[e.a],b=g.points[e.b],m=e.curve(.5);
            std::fprintf(stderr,"LOOSE edge %zu forward %d back %d g%d (%.4f,%.4f,%.4f)-(%.4f,%.4f,%.4f) m(%.4f,%.4f,%.4f)\n",i,forward[i],back[i],
                         e.curve.g,a.x,a.y,a.z,b.x,b.y,b.z,m.x,m.y,m.z);
        }
    }
    return g;
}
}
