#include <cstring>
#include "boolean/patches.h"
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <deque>
#include <functional>
#include <chrono>
#include <cstdint>
#include <map>
#include <memory>
#include <optional>
#include <set>
#include <tuple>
#include <utility>
#include "nurbs/box_tree.h"
#include "exact/orientation.h"
#include "blend/rolling_ball.h"
#include "core/libm.h"
#include "core/threads.h"

namespace wkern::patches {
using namespace nurbs;
using nurbs::Curve;
using nurbs::Loop;
using nurbs::Solid;
using nurbs::Field;
using free11::Patch;
using free11::Jet;
using free11::P;
using W=parameters::W;
namespace {
using Q2=std::array<double,2>;
constexpr double tau=6.283185307179586;

double number(const W& w) { require(w.kind=='#',"number expected in patch"); return std::stod(w.s); }
P point(const W& w) {
    require(w.kind=='[' && w.a.size()==3,"point with three numbers expected");
    return {number(w.a[0]),number(w.a[1]),number(w.a[2])};
}

// B-spline patch: {"degree": [p, q], "knots": [[u...], [v...]], "poles": [[[x,y,z], ...], ...]} (clamped knot
// vectors on [0, 1], optionally "weights": [[w, ...], ...]).
Patch spline_patch(const W& w) {
    const W* g=w.field("degree");
    const W* k=w.field("knots");
    const W* p=w.field("poles");
    require(g && g->kind=='[' && g->a.size()==2 && k && k->kind=='[' && k->a.size()==2 && p && p->kind=='[',
        "patch: degree, knots and poles expected");
    Patch l;
    l.gu=int(number(g->a[0])); l.gv=int(number(g->a[1]));
    require(l.gu>=1 && l.gu<=15 && l.gv>=1 && l.gv<=15,"patch: degree 1 to 15");
    for (auto& x:k->a[0].a) l.ku.push_back(number(x));
    for (auto& x:k->a[1].a) l.kv.push_back(number(x));
    for (auto& row:p->a) {
        auto& r=l.p.emplace_back();
        for (auto& q:row.a) r.push_back(point(q));
        require(r.size()==l.p.front().size(),"patch: rows of equal length expected");
    }
    require(l.ku.size()==l.p.size()+l.gu+1 && l.kv.size()==l.p.front().size()+l.gv+1,"patch: knots do not match the poles");
    const W* gw=w.field("weights");
    for (std::size_t i=0;i<l.p.size();++i) {
        l.w.emplace_back(l.p[i].size(),1.);
        if (gw) for (std::size_t j=0;j<l.p[i].size();++j) l.w[i][j]=number(gw->a.at(i).a.at(j));
    }
    l.check();
    return l;
}

Patch bezier_patch(const W& w) {
    if (w.kind=='{') return spline_patch(w);
    require(w.kind=='[' && w.a.size()>=2 && w.a.size()<=16,"patch: 2 to 16 rows of control points expected");
    Patch l;
    l.gu=int(w.a.size())-1;
    for (auto& row:w.a) {
        require(row.kind=='[' && row.a.size()>=2 && row.a.size()<=16 && row.a.size()==w.a[0].a.size(),
            "patch: rows of equal length expected");
        auto& r=l.p.emplace_back();
        for (auto& q:row.a) r.push_back(point(q));
        l.w.emplace_back(row.a.size(),1.);
    }
    l.gv=int(w.a[0].a.size())-1;
    l.ku.assign(l.gu+1,0.); l.ku.resize(2*(l.gu+1),1.);
    l.kv.assign(l.gv+1,0.); l.kv.resize(2*(l.gv+1),1.);
    l.check();
    return l;
}

bool degenerate(const Curve& k) {
    for (auto& p:k.p) if (norm(p-k.p.front())>1e-12) return false;
    return true;
}
// 1: the same control points, -1: reversed, 0: different.
int compare_edge(const Curve& a,const Curve& b) {
    if (a.p.size()!=b.p.size()) return 0;
    bool z=true,t=true;
    const auto n=a.p.size();
    for (std::size_t i=0;i<n;++i) {
        z=z && norm(a.p[i]-b.p[i])<=1e-12;
        t=t && norm(a.p[i]-b.p[n-1-i])<=1e-12;
    }
    return z?1:t?-1:0;
}

Solid shell(const std::vector<Patch>& laps,const std::vector<char>& around) {
    Solid g;
    for (std::size_t i=0;i<laps.size();++i) g.append(laps[i],around[i]);
    std::vector<int> forward(g.edges.size()),back(g.edges.size());
    for (auto& v:g.fields) for (auto& l:v.loops) for (int id:l) ++(id>0?forward:back)[std::abs(id)-1];
    // The closing face traverses a free edge in the opposite sense.
    std::vector<std::pair<std::size_t,bool>> freeform;
    for (std::size_t i=0;i<g.edges.size();++i) {
        require(forward[i]<=1 && back[i]<=1,"edge shared by more than two patches");
        if (forward[i]+back[i]==1) freeform.push_back({i,back[i]==1});
    }
    auto begin=[&](std::size_t k){auto& e=g.edges[freeform[k].first]; return freeform[k].second?e.a:e.b;};
    auto end=[&](std::size_t k){auto& e=g.edges[freeform[k].first]; return freeform[k].second?e.b:e.a;};
    std::vector<bool> done(freeform.size());
    std::vector<Loop> caps;
    for (std::size_t s=0;s<freeform.size();++s) if (!done[s]) {
        Loop loop;
        std::size_t k=s;
        while (true) {
            done[k]=true;
            auto& e=g.edges[freeform[k].first];
            loop.push_back(freeform[k].second?e.curve:times(e.curve));
            if (end(k)==begin(s)) break;
            std::size_t next=freeform.size();
            for (std::size_t j=0;j<freeform.size();++j) if (!done[j] && begin(j)==end(k)) { next=j; break; }
            require(next<freeform.size(),"open edge loop in sewing");
            k=next;
        }
        caps.push_back(std::move(loop));
    }
    for (auto& loop:caps) g.face(loop);
    g.check();
    return g;
}

// Directed volume (1/3 of the flux of p), coarsely sampled: only for the sense of the shell.
double directed_volume(const Solid& g) {
    double v=0;
    for (auto& f:g.fields) {
        if (f.patch.gu) {
            double s=0;
            for (int i=0;i<24;++i) for (int j=0;j<24;++j) {
                Jet x=f.patch((i+.5)/24,(j+.5)/24);
                s+=dot(x.p,cross(x.du,x.dv));
            }
            v+=(f.around?-1:1)*s/(24.*24*3);
        } else {
            P a{};
            for (auto& l:f.loops) for (int id:l) {
                auto& k=g.edges[std::abs(id)-1].curve;
                for (int j=0;j<64;++j) {
                    double t0=j/64.,t1=(j+1)/64.;
                    if (id<0) { t0=1-t0; t1=1-t1; }
                    a=a+cross(k(t0),k(t1))*.5;
                }
            }
            v+=dot(f.c,a)/3;
        }
    }
    return v;
}

int cells(const Curve& k) {
    int n=0;
    for (std::size_t i=1;i<k.k.size();++i) if (k.k[i]>k.k[i-1]) ++n;
    return n;
}

// Insert one knot, in homogeneous coordinates.
Curve add_node(const Curve& k,double t) {
    const int g=k.g;
    const int n=int(k.p.size());
    int s=g;
    while (s<n-1 && k.k[s+1]<=t) ++s;
    Curve r{g,{},{},{}};
    for (int i=0;i<=n;++i) {
        if (i<=s-g) { r.p.push_back(k.p[i]); r.w.push_back(k.w[i]); }
        else if (i<=s) {
            const double a=(t-k.k[i])/(k.k[i+g]-k.k[i]);
            const double w=(1-a)*k.w[i-1]+a*k.w[i];
            // Relative to the previous pole: a coordinate that both poles share stays exact.
            r.p.push_back(k.p[i-1]+(k.p[i]-k.p[i-1])*(a*k.w[i]/w));
            r.w.push_back(w);
        } else { r.p.push_back(k.p[i-1]); r.w.push_back(k.w[i-1]); }
    }
    r.k=k.k;
    r.k.insert(r.k.begin()+s+1,t);
    return r;
}
}
std::pair<Curve,Curve> clip(Curve k,double t) {
    require(t>0 && t<1,"cut outside the curve");
    while (std::count(k.k.begin(),k.k.end(),t)<k.g) k=add_node(k,t);
    const int g=k.g;
    const int m=int(std::find(k.k.begin(),k.k.end(),t)-k.k.begin());
    const int c=m-1;
    Curve a{g,{},{k.p.begin(),k.p.begin()+c+1},{k.w.begin(),k.w.begin()+c+1}};
    Curve b{g,{},{k.p.begin()+c,k.p.end()},{k.w.begin()+c,k.w.end()}};
    for (int i=0;i<m;++i) a.k.push_back(k.k[i]/t);
    a.k.insert(a.k.end(),g+1,1.);
    b.k.assign(g+1,0.);
    for (std::size_t i=m+g;i<k.k.size();++i) b.k.push_back((k.k[i]-t)/(1-t));
    for (auto* x:{&a,&b}) { x->k.front()=0; x->k.back()=1; for (int i=0;i<=g;++i) { x->k[i]=0; x->k[x->k.size()-1-i]=1; } }
    return {a,b};
}
namespace {

// ---------------------------------------------------------------- surfaces and faces
// The surface of a planar face gives three exact points (o, o + x, o + z x x) if its axes lie along the
// coordinate axes; a slanted axis (0.6, 0.8) is already rounded in double, then the vertices are better.
bool axes_exact(const Analytic& a) {
    for (double c:{a.x.x,a.x.y,a.x.z,a.z.x,a.z.y,a.z.z}) if (c!=0 && c!=1 && c!=-1) return false;
    return true;
}
// Two analytic surfaces that are the same surface (exact, integers; the representation may differ: another
// point on the axis, the axis reversed, another x direction). Cylinder: equal radius, the axes on one line;
// sphere: same center and radius; torus: same center, parallel axes, equal radii; cone: only the same
// representation (apex and apex angle are not exact in the data).
bool same_surface_geometry(const Analytic& a,const Analytic& b) {
    if (a.kind!=b.kind || a.r!=b.r) return false;
    const double za[3]={a.z.x,a.z.y,a.z.z},zb[3]={b.z.x,b.z.y,b.z.z};
    switch (a.kind) {
    case 1: {
        if (!exact::parallel(za,zb)) return false;
        // o_b - o_a parallel to the axis, exact on the coordinates (the difference itself would round).
        const auto g=exact::detail::integer<9>({a.o.x,a.o.y,a.o.z,b.o.x,b.o.y,b.o.z,za[0],za[1],za[2]});
        const algebra::BigInt d[3]={g[3]-g[0],g[4]-g[1],g[5]-g[2]},z[3]={g[6],g[7],g[8]};
        return !exact::detail::cross_kw(d,z).sign();
    }
    case 3: return a.o==b.o;
    case 4: return a.o==b.o && a.k==b.k && exact::parallel(za,zb);
    case 2: return a.o==b.o && a.z==b.z && a.k==b.k;
    default: return false;
    }
}
// The same patch (degrees, knots, poles and weights exactly equal).
bool same_patch(const Patch& a,const Patch& b) {
    return a.gu==b.gu && a.gv==b.gv && a.ku==b.ku && a.kv==b.kv && a.p==b.p && a.w==b.w;
}
// Bernstein basis with derivative, also outside [0,1]: a Bézier patch continues as a polynomial.
void bernstein(int g,double t,double* b,double* d) {
    double c[16];
    c[0]=1;
    for (int i=1;i<=g;++i) c[i]=c[i-1]*(g-i+1)/i;
    double pt[16],ps[16];                 // the same powers, once per exponent
    for (int i=0;i<=g;++i) { pt[i]=dmath::pow(t,i); ps[i]=dmath::pow(1-t,i); }
    for (int i=0;i<=g;++i) {
        b[i]=c[i]*pt[i]*ps[g-i];
        d[i]=c[i]*((i?i*pt[i-1]*ps[g-i]:0)-(g-i?(g-i)*pt[i]*ps[g-i-1]:0));
    }
}
struct Area {
    bool face=false;
    Patch l;
    P c,x,y;
    mutable std::vector<P> grid;  // the 13 x 13 start points of start_point(), computed once
    bool bezier() const { return l.ku.size()==std::size_t(2*(l.gu+1)) && l.kv.size()==std::size_t(2*(l.gv+1)); }
    Jet operator()(double u,double v) const {
        if (face) return {c+x*u+y*v,x,y};
        if (!bezier()) return l(std::clamp(u,0.,1.),std::clamp(v,0.,1.));
        double bu[16],du[16],bv[16],dv[16];
        bernstein(l.gu,u,bu,du); bernstein(l.gv,v,bv,dv);
        P s,su,sv;
        double h=0,hu=0,hv=0;
        for (int i=0;i<=l.gu;++i) for (int j=0;j<=l.gv;++j) {
            const double w=l.w[i][j];
            s=s+l.p[i][j]*(w*bu[i]*bv[j]); su=su+l.p[i][j]*(w*du[i]*bv[j]); sv=sv+l.p[i][j]*(w*bu[i]*dv[j]);
            h+=w*bu[i]*bv[j]; hu+=w*du[i]*bv[j]; hv+=w*bu[i]*dv[j];
        }
        s=s/h;
        return {s,(su-s*hu)/h,(sv-s*hv)/h};
    }
};

void start_point(const Area& o,P p,double& u,double& v) {
    if (o.face) { u=dot(p-o.c,o.x); v=dot(p-o.c,o.y); return; }
    if (o.grid.empty())
        for (int i=0;i<=12;++i) for (int j=0;j<=12;++j) o.grid.push_back(o(i/12.,j/12.).p);
    double best=1e300;
    for (int i=0;i<=12;++i) for (int j=0;j<=12;++j) {
        const double d=norm(o.grid[std::size_t(i*13+j)]-p);
        if (d<best) { best=d; u=i/12.; v=j/12.; }
    }
}
double project(const Area& o,P p,double& u,double& v) {
    if (o.face) { u=dot(p-o.c,o.x); v=dot(p-o.c,o.y); return std::abs(dot(p-o.c,cross(o.x,o.y))); }
    // Done when the step drops below 1e-14 (the noise of the step itself is around 1e-16; with 1e-16 as bound a
    // third of the projections ran to 60 steps). Every step depends only on (u, v). If the state returns bit
    // for bit (a cycle in the last bit), the state after the 60 steps is already fixed: it is taken at once.
    double hu[61],hv[61];
    hu[0]=u; hv[0]=v;
    auto same=[](double x,double y) { return std::memcmp(&x,&y,sizeof x)==0; };
    for (int i=0;i<60;++i) {
        Jet j=o(u,v);
        P r=p-j.p;
        const double a=dot(j.du,j.du),b=dot(j.du,j.dv),c=dot(j.dv,j.dv),d=a*c-b*b;
        if (!(d>1e-300)) break;
        const double e=dot(j.du,r),f=dot(j.dv,r);
        const double du=(c*e-b*f)/d,dv=(a*f-b*e)/d;
        const double u0=u,v0=v;
        u=std::clamp(u+du,-.3,1.3); v=std::clamp(v+dv,-.3,1.3);
        if (std::abs(du)+std::abs(dv)<1e-14) break;
        // Standstill (also against the bound): further steps give the same.
        if (u==u0 && v==v0) break;
        const int n=i+1;
        hu[n]=u; hv[n]=v;
        // Compared with the three previous states and with those after 1, 2, 4, 8, 16 and 32 steps: this also
        // finds a cycle with a long period, without comparing all pairs.
        int s=-1;
        for (int q=n-2;q>=n-4 && q>=0 && s<0;--q) if (same(u,hu[q]) && same(v,hv[q])) s=q;
        for (int q=1;q<=32 && q<=n-5 && s<0;q*=2) if (same(u,hu[q]) && same(v,hv[q])) s=q;
        if (s>=0) {
            // x(m) = x(s + (m - s) mod (n - s)) for m >= s.
            const int k=s+(60-s)%(n-s);
            u=hu[k]; v=hv[k];
            return norm(p-o(u,v).p);
        }
    }
    return norm(p-o(u,v).p);
}

// Projection with a second chance: if Newton ran away from the nearest grid point (at a degenerate side of the
// patch, a pole, the first parameter is undetermined and the step unbounded) or landed outside the patch, try
// again from the eight nearest grid points; the smallest distance wins (at equal distance a point inside the
// patch). Deterministic; a successful first projection stays unchanged.
double project_certain(const Area& o,P p,double& u,double& v) {
    start_point(o,p,u,v);
    double d=project(o,p,u,v);
    if (o.face) return d;
    auto inner=[](double a,double b){ return a>=-1e-9 && a<=1+1e-9 && b>=-1e-9 && b<=1+1e-9; };
    const double small=1e-12*(1+norm(p));
    if (d<=small && inner(u,v)) return d;
    std::vector<std::pair<double,int>> row;
    for (int i=0;i<=12;++i) for (int j=0;j<=12;++j) row.push_back({norm(o.grid[std::size_t(i*13+j)]-p),i*13+j});
    std::stable_sort(row.begin(),row.end(),[](auto& a,auto& b){ return a.first<b.first; });
    for (std::size_t k=0;k<8 && k<row.size();++k) {
        double a=(row[k].second/13)/12.,b=(row[k].second%13)/12.;
        const double e=project(o,p,a,b);
        const bool better=e<d-small || (e<=d+small && inner(a,b) && !inner(u,v));
        if (better) { d=e; u=a; v=b; }
    }
    return d;
}

bool loose3(const P& a,const P& b,const P& c,const P& r,P& x) {
    const double d=dot(a,cross(b,c));
    if (!(std::abs(d)>1e-300)) return false;
    x={dot(r,cross(b,c))/d,dot(a,cross(r,c))/d,dot(a,cross(b,r))/d};
    return true;
}
bool loose4(double m[4][5],double x[4]) {
    for (int k=0;k<4;++k) {
        int p=k;
        for (int i=k+1;i<4;++i) if (std::abs(m[i][k])>std::abs(m[p][k])) p=i;
        if (!(std::abs(m[p][k])>1e-300)) return false;
        for (int j=0;j<5;++j) std::swap(m[k][j],m[p][j]);
        for (int i=k+1;i<4;++i) {
            const double f=m[i][k]/m[k][k];
            for (int j=k;j<5;++j) m[i][j]-=f*m[k][j];
        }
    }
    for (int k=3;k>=0;--k) {
        double s=m[k][4];
        for (int j=k+1;j<4;++j) s-=m[k][j]*x[j];
        x[k]=s/m[k][k];
    }
    return true;
}

bool in_polygon(const std::vector<std::vector<Q2>>& poly,Q2 q,double tol) {
    bool inner=false;
    for (auto& l:poly) for (std::size_t i=0;i<l.size();++i) {
        const Q2 a=l[i],b=l[(i+1)%l.size()];
        const double ex=b[0]-a[0],ey=b[1]-a[1],L=ex*ex+ey*ey;
        const double t=L>0?std::clamp(((q[0]-a[0])*ex+(q[1]-a[1])*ey)/L,0.,1.):0.;
        const double dx=a[0]+t*ex-q[0],dy=a[1]+t*ey-q[1];
        if (tol>0 && dx*dx+dy*dy<=tol*tol) return true;
        if ((a[1]>q[1])!=(b[1]>q[1]) && q[0]<a[0]+(q[1]-a[1])*ex/ey) inner=!inner;
    }
    return inner;
}

// Per loop of a polygon: the bounding box and the edges per strip in v (cells over the height), so that
// in_polygon checks only the edges that can contribute (same result).
struct PolygonIndex {
    // The sides of strip k: side[from[k]] up to side[from[k+1]], rising.
    struct Loop { double x0,x1,y0,y1,h=1; std::vector<std::uint32_t> from,side; };
    struct Sides {
        const std::uint32_t *first=nullptr,*last=nullptr;
        const std::uint32_t* begin() const { return first; }
        const std::uint32_t* end() const { return last; }
    };
    std::vector<Loop> loops;
    explicit PolygonIndex(const std::vector<std::vector<Q2>>& poly) {
        for (auto& l:poly) {
            Loop u{1e300,-1e300,1e300,-1e300};
            for (auto& q:l) { u.x0=std::min(u.x0,q[0]); u.x1=std::max(u.x1,q[0]); u.y0=std::min(u.y0,q[1]); u.y1=std::max(u.y1,q[1]); }
            const std::size_t n=l.size(),m=std::max<std::size_t>(1,std::min<std::size_t>(4096,n/4));
            u.h=(u.y1-u.y0)/double(m);
            u.from.assign(m+1,0);
            auto in_strips=[&](const auto& take) {
                for (std::size_t i=0;i<n;++i) {
                    const Q2 a=l[i],b=l[(i+1)%n];
                    const std::size_t last=strip(u,std::max(a[1],b[1]));
                    for (std::size_t k=strip(u,std::min(a[1],b[1]));k<=last;++k) take(k,std::uint32_t(i));
                }
            };
            in_strips([&](std::size_t k,std::uint32_t) { ++u.from[k+1]; });
            for (std::size_t k=0;k<m;++k) u.from[k+1]+=u.from[k];
            u.side.resize(u.from[m]);
            std::vector<std::uint32_t> next(u.from.begin(),u.from.end()-1);
            in_strips([&](std::size_t k,std::uint32_t i) { u.side[next[k]++]=i; });
            loops.push_back(std::move(u));
        }
    }
    static std::size_t strip(const Loop& u,double y) {
        if (!(u.h>0)) return 0;
        const double k=std::floor((y-u.y0)/u.h);
        return std::size_t(std::clamp(k,0.,double(u.from.size()-2)));
    }
    // The sides of loop li, in order, that can lie within band of q or cross the ray from q; none when q lies outside its box. Those of
    // one strip as they are, those of several put together in merged.
    Sides near(std::size_t li,Q2 q,double band,std::vector<std::uint32_t>& merged) const {
        const Loop& u=loops[li];
        const double margin=band+1e-12*(1+std::abs(u.x0)+std::abs(u.x1)+std::abs(u.y0)+std::abs(u.y1));
        if (q[0]<u.x0-margin || q[0]>u.x1+margin || q[1]<u.y0-margin || q[1]>u.y1+margin) return {};
        const std::size_t k0=strip(u,q[1]-margin),k1=strip(u,q[1]+margin);
        const std::uint32_t *first=u.side.data()+u.from[k0],*last=u.side.data()+u.from[k1+1];
        if (k0==k1) return {first,last};
        merged.assign(first,last);
        std::sort(merged.begin(),merged.end()); // plain numbers: equal ones cannot be told apart
        merged.erase(std::unique(merged.begin(),merged.end()),merged.end());
        return {merged.data(),merged.data()+merged.size()};
    }
};

struct Vl {
    int s=0;
    Id i=0;
    Area o;
    bool around=false,complete=false;
    std::vector<std::vector<int>> loops;
    const Solid* g=nullptr;
    P lo,hi;
    double size=1;
    Q2 q(double u,double v) const { return {u,around?-v:v}; }
    Q2 uv(Q2 x) const { return {x[0],around?-x[1]:x[1]}; }
    bool inner(double u,double v,double tol) const {
        if (!o.face && (u<-tol || u>1+tol || v<-tol || v>1+tol)) return false;
        if (!o.face && complete) return true;
        return inner_q(q(u,v),tol*size);
    }
    // Does q (chart coordinates) lie in the face, or within tol of its edge? Checked against the real edge
    // curves, not against the polygon of their samples: see inner_q.
    bool inner_q(Q2 q,double tol) const;
    // Does q lie within tol of the real edge (with the lenses of inner_q)?
    bool on_edge_q(Q2 q,double tol) const;
    // The edges in the parameter chart and the boxes of the pieces of the surface: made only when needed (a
    // face far from the other solid never gets them).
    const std::vector<std::vector<Q2>>& poly() const;
    const box_tree::Tree& tree() const;
    bool known_tree() const;                                                 // there already, or in the memory of this thread
    void remember_tree(std::shared_ptr<const box_tree::Tree>) const;
    box_tree::Box box() const { return {lo,hi}; }
private:
    // Per corner of the polygon: the edge, the sense, the parameter on the edge and the index of the loop
    // piece.
    struct Angle { std::size_t rib; bool back; double t; std::size_t piece; };
    // The lens of a side: three points of the real edge in between (at 1/4, 1/2, 3/4) and their largest
    // distance to the side. Computed only when a point close to that side is checked.
    struct Lens { bool done=false; std::array<Q2,3> m{}; double dev=0; };
    mutable std::vector<std::vector<Q2>> poly_;
    mutable std::vector<std::vector<Angle>> angle_;
    mutable std::vector<std::vector<Lens>> lens_;
    mutable std::vector<double> longest_; // longest side per loop
    mutable bool poly_done_=false;
    mutable std::shared_ptr<const box_tree::Tree> tree_;
    mutable std::shared_ptr<const PolygonIndex> index_;
    Q2 image(P p,Q2 warm) const;
    double t_end(std::size_t li,std::size_t i) const;
    const Lens& lens(std::size_t li,std::size_t i) const;
    std::pair<bool,double> refine(const Curve& k,double t0,double t1,Q2 a,Q2 b,const std::array<Q2,3>* m,Q2 q,
                                   double tol,double small,int depth,int& budget) const;
};

std::vector<Q2> follow(const Vl& f,const Curve& k,int n,bool back) {
    std::vector<Q2> out;
    out.reserve(std::size_t(n)+1);
    double u=.5,v=.5;
    const double bound=1e-9*std::max(1e-9,norm(f.hi-f.lo));
    for (int j=0;j<=n;++j) {
        double t=double(j)/n;
        if (back) t=1-t;
        const P p=k(t);
        if (!j) start_point(f.o,p,u,v);
        const double distance=project(f.o,p,u,v);
        // From the previous sample Newton runs away at a degenerate side of the patch (a pole or apex: there
        // the first parameter is undetermined and the step unbounded). Then again from the nearest point of the
        // grid.
        if (!f.o.face && distance>bound) {
            double u2=.5,v2=.5;
            start_point(f.o,p,u2,v2);
            if (project(f.o,p,u2,v2)<distance) { u=u2; v=v2; }
        }
        out.push_back(f.q(u,v));
    }
    return out;
}

const std::vector<std::vector<Q2>>& Vl::poly() const {
    if (poly_done_) return poly_;
    for (auto& l:loops) {
        auto& p=poly_.emplace_back();
        auto& h=angle_.emplace_back();
        std::size_t piece=0,total=0;
        auto samples=[](const Curve& k) { return std::max(32,16*cells(k)); };
        for (int id:l) total+=std::size_t(samples(g->edges[std::abs(id)-1].curve));
        p.reserve(total); h.reserve(total);
        for (int id:l) {
            auto& k=g->edges[std::abs(id)-1].curve;
            const int n=samples(k);
            auto row=follow(*this,k,n,id<0);
            p.insert(p.end(),row.begin(),row.end()-1);
            for (int j=0;j<n;++j) h.push_back({std::size_t(std::abs(id)-1),id<0,id<0?1-double(j)/n:double(j)/n,piece});
            ++piece;
        }
        double longest=0;
        for (std::size_t i=0;i<p.size();++i) {
            const Q2 a=p[i],b=p[(i+1)%p.size()];
            longest=std::max(longest,dmath::hypot(b[0]-a[0],b[1]-a[1]));
        }
        longest_.push_back(longest);
    }
    lens_.resize(poly_.size());
    for (std::size_t li=0;li<poly_.size();++li) lens_[li].resize(poly_[li].size());
    poly_done_=true;
    return poly_;
}

// Distance from q to the side a b, and does the half-line from q to the right (+u) cross the side (as in
// in_polygon)?
double distance_side(Q2 q,Q2 a,Q2 b) {
    const double ex=b[0]-a[0],ey=b[1]-a[1],L=ex*ex+ey*ey;
    const double t=L>0?std::clamp(((q[0]-a[0])*ex+(q[1]-a[1])*ey)/L,0.,1.):0.;
    return dmath::hypot(a[0]+t*ex-q[0],a[1]+t*ey-q[1]);
}
bool crosses_side(Q2 q,Q2 a,Q2 b) {
    return (a[1]>q[1])!=(b[1]>q[1]) && q[0]<a[0]+(q[1]-a[1])*(b[0]-a[0])/(b[1]-a[1]);
}

// The image of a point of an edge in the chart, Newton from a nearby chart point (as follow()).
Q2 Vl::image(P p,Q2 warm) const {
    const Q2 w=uv(warm);
    double u=w[0],v=w[1];
    project(o,p,u,v);
    return q(u,v);
}
// Parameter on the edge at the end of side i (the start of the next side, or the end of the edge).
double Vl::t_end(std::size_t li,std::size_t i) const {
    const auto& h=angle_[li];
    if (i+1<h.size() && h[i+1].piece==h[i].piece) return h[i+1].t;
    return h[i].back?0.:1.;
}
const Vl::Lens& Vl::lens(std::size_t li,std::size_t i) const {
    Lens& L=lens_[li][i];
    if (L.done) return L;
    const auto& h=angle_[li][i];
    const Curve& k=g->edges[h.rib].curve;
    const double t0=h.t,t1=t_end(li,i);
    const Q2 a=poly_[li][i],b=poly_[li][(i+1)%poly_[li].size()];
    for (int s=0;s<3;++s) {
        L.m[std::size_t(s)]=image(k(t0+(t1-t0)*(s+1)/4.),a);
        L.dev=std::max(L.dev,distance_side(L.m[std::size_t(s)],a,b));
    }
    L.done=true;
    return L;
}
// The contribution of the piece of the real edge between t0 and t1 (chord a b) to the parity of the half-line
// from q, and the distance from q to that piece. If q lies outside the lens between the chord and the edge
// (farther from the chord than 1.5 times the largest distance of three edge points to it), the half-line
// crosses the edge and the chord equally often (together a closed curve with q outside): the chord counts.
// Otherwise in four pieces.
std::pair<bool,double> Vl::refine(const Curve& k,double t0,double t1,Q2 a,Q2 b,const std::array<Q2,3>* m0,Q2 q,
                                   double tol,double small,int depth,int& budget) const {
    const double d=distance_side(q,a,b);
    std::array<Q2,3> m;
    double dev=0;
    for (int s=0;s<3;++s) {
        m[std::size_t(s)]=m0?(*m0)[std::size_t(s)]:image(k(t0+(t1-t0)*(s+1)/4.),a);
        dev=std::max(dev,distance_side(m[std::size_t(s)],a,b));
    }
    // A lens wider than its chord is not an arc but a jump of the chart (an edge across the side of a patch):
    // there the polygon counts. Also when the work for this query is used up (every level costs three
    // projections).
    const double chord=dmath::hypot(b[0]-a[0],b[1]-a[1]);
    if (depth>=30 || !(t1!=t0) || dev<=small || (tol>0 && 1.5*dev<=tol) || d>1.5*dev+tol+small || dev>chord ||
        --budget<0)
        return {crosses_side(q,a,b),d};
    const Q2 p[5]={a,m[0],m[1],m[2],b};
    bool cross=false;
    double distance=1e300;
    for (int s=0;s<4;++s) {
        const auto [x,y]=refine(k,t0+(t1-t0)*s/4.,t0+(t1-t0)*(s+1)/4.,p[s],p[s+1],nullptr,q,tol,small,depth+1,budget);
        cross=cross!=x;
        distance=std::min(distance,y);
    }
    return {cross,distance};
}
// Like in_polygon with the index, but exact against the real edge: at a curved edge the polygon of the samples
// deviates by its sagitta (a circle in 64 pieces: 1.2e-3 of the radius), and a point in between would fall on
// the wrong side (an intersection line leaving a circular edge at a slant would not enter the faces). A side
// close to q (within the longest side of the loop) gets its lens; if q lies in it, the real edge counts
// (refined until q lies outside or on the edge). Without q in a lens: the same result as the polygon.
bool Vl::inner_q(Q2 q,double tol) const {
    const auto& p=poly();
    if (!index_) index_=std::make_shared<const PolygonIndex>(p);
    const double small=1e-13*(o.face?size:1.);
    tol=std::max(tol,0.);
    bool inner=false;
    int budget=256; // refinements per query (an ordinary refinement toward a point on the edge costs a few dozen)
    std::vector<std::uint32_t> merged;
    for (std::size_t li=0;li<p.size();++li) {
        auto& l=p[li];
        const double band=tol+longest_[li];
        const std::size_t n=l.size();
        for (std::uint32_t i:index_->near(li,q,band,merged)) {
            const Q2 a=l[i],b=l[(i+1)%n];
            const double d=distance_side(q,a,b);
            if (d<=band) {
                const Lens& L=lens(li,i);
                if (L.dev>small && L.dev<=dmath::hypot(b[0]-a[0],b[1]-a[1]) && d<=1.5*L.dev+tol+small) {
                    const auto& h=angle_[li][i];
                    const auto [cross,distance]=refine(g->edges[h.rib].curve,h.t,t_end(li,i),a,b,&L.m,q,tol,small,0,budget);
                    if (tol>0 && distance<=tol) return true;
                    if (cross) inner=!inner;
                    continue;
                }
            }
            if (tol>0 && d<=tol) return true;
            if (crosses_side(q,a,b)) inner=!inner;
        }
    }
    return inner;
}

bool Vl::on_edge_q(Q2 q,double tol) const {
    const auto& p=poly();
    if (!index_) index_=std::make_shared<const PolygonIndex>(p);
    const double small=1e-13*(o.face?size:1.);
    int budget=256;
    std::vector<std::uint32_t> merged;
    for (std::size_t li=0;li<p.size();++li) {
        auto& l=p[li];
        const std::size_t n=l.size();
        for (std::uint32_t i:index_->near(li,q,tol+longest_[li],merged)) {
            const Q2 a=l[i],b=l[(i+1)%n];
            const double d=distance_side(q,a,b);
            if (d<=tol) return true;
            if (d>tol+longest_[li]) continue;
            const Lens& L=lens(li,i);
            if (L.dev>small && L.dev<=dmath::hypot(b[0]-a[0],b[1]-a[1]) && d<=1.5*L.dev+tol+small) {
                const auto& h=angle_[li][i];
                const auto [cross,distance]=refine(g->edges[h.rib].curve,h.t,t_end(li,i),a,b,&L.m,q,tol,small,0,budget);
                (void)cross;
                if (distance<=tol) return true;
            }
        }
    }
    return false;
}

// A refined knot vector: per new pole the first of the old poles it is made of and their gu + 1 shares (Oslo algorithm: Cohen, Lyche
// and Riesenfeld 1980), in one piece of memory.
struct Refined {
    int g;
    Row k;
    std::vector<int> first;
    Row share;
    Refined(const Row& old,int degree,int cells):g(degree),k(old) {
        for (int i=1;i<cells;++i) k.push_back(double(i)/cells);
        std::sort(k.begin(),k.end());
        for (int i=1;i<cells;++i) { // a knot that was there already stays as it was
            const double x=double(i)/cells;
            if (std::binary_search(old.begin(),old.end(),x)) k.erase(std::lower_bound(k.begin(),k.end(),x));
        }
        const int n=int(k.size())-g-1,last=int(old.size())-g-2;
        const std::size_t width=std::size_t(g)+1;
        first.resize(std::size_t(n)); share.resize(std::size_t(n)*width);
        Row d(width*width);
        for (int i=0,m=g;i<n;++i) {
            while (m<last && old[std::size_t(m)+1]<=k[std::size_t(i)]) ++m;
            std::fill(d.begin(),d.end(),0.);
            for (std::size_t r=0;r<width;++r) d[r*width+r]=1;
            for (int s=1;s<=g;++s) for (int r=g;r>=s;--r) {
                const double lo=old[std::size_t(m-g+r)],hi=old[std::size_t(m+r-s+1)],a=(k[std::size_t(i+s)]-lo)/(hi-lo);
                for (std::size_t c=0;c<width;++c) d[std::size_t(r)*width+c]=(1-a)*d[std::size_t(r-1)*width+c]+a*d[std::size_t(r)*width+c];
            }
            first[std::size_t(i)]=m-g;
            std::copy(d.end()-std::ptrdiff_t(width),d.end(),share.begin()+std::ptrdiff_t(std::size_t(i)*width));
        }
    }
};
}
// The boxes of the pieces of a patch: knots inserted up to at least sixteen cells per direction; the piece over
// a cell lies in the convex hull of its (gu+1) x (gv+1) poles (with positive weights). Otherwise one box around
// all poles.
std::vector<box_tree::Box> patch_boxes(const Patch& l) {
    bool positive=true;
    for (auto& row:l.w) for (double w:row) positive=positive && w>0;
    box_tree::Box everything;
    for (auto& row:l.p) for (P p:row) everything.take(p);
    if (!positive) return {everything};
    constexpr int N=16;
    const Refined u(l.ku,l.gu,N),v(l.kv,l.gv,N);
    const std::size_t nu=u.first.size(),nv=v.first.size(),old=l.p[0].size();
    struct H { double x=0,y=0,z=0,w=0; void add(const H& b,double s) { x+=b.x*s; y+=b.y*s; z+=b.z*s; w+=b.w*s; } };
    std::vector<H> half(nu*old);
    for (std::size_t i=0;i<nu;++i) for (std::size_t j=0;j<old;++j) for (std::size_t r=0;r<=std::size_t(l.gu);++r) {
        const std::size_t c=std::size_t(u.first[i])+r;
        const P p=l.p[c][j];
        const double w=l.w[c][j];
        half[i*old+j].add({p.x*w,p.y*w,p.z*w,w},u.share[i*(std::size_t(l.gu)+1)+r]);
    }
    std::vector<P> poles(nu*nv);
    for (std::size_t i=0;i<nu;++i) for (std::size_t j=0;j<nv;++j) {
        H h;
        for (std::size_t r=0;r<=std::size_t(l.gv);++r) h.add(half[i*old+std::size_t(v.first[j])+r],v.share[j*(std::size_t(l.gv)+1)+r]);
        poles[i*nv+j]={h.x/h.w,h.y/h.w,h.z/h.w};
    }
    std::vector<box_tree::Box> out;
    out.reserve(std::size_t(N)*N);
    for (std::size_t a=std::size_t(l.gu);a<nu;++a) if (u.k[a]<u.k[a+1])
        for (std::size_t b=std::size_t(l.gv);b<nv;++b) if (v.k[b]<v.k[b+1]) {
            box_tree::Box d;
            for (std::size_t i=a-std::size_t(l.gu);i<=a;++i) for (std::size_t j=b-std::size_t(l.gv);j<=b;++j) d.take(poles[i*nv+j]);
            out.push_back(d);
        }
    if (out.empty()) out.push_back(everything);
    return out;
}
namespace {

// The tree of a patch depends only on the patch. A patch often returns unchanged in successive operations (the route around it
// reads the solid from its own STEP after every operation: bit for bit equal), so the trees are remembered per patch (found by a
// hash, compared on the full content), until a few operations go by without them. Per thread: only the thread that runs the
// operations of a solid asks here.
class TreeMemory {
    struct Item { Patch patch; std::shared_ptr<const box_tree::Tree> tree; int used; };
    std::map<std::uint64_t,std::vector<Item>> memory;
    int operation=0;
    static std::uint64_t hash(const Patch& l) {
        std::uint64_t h=1469598103934665603ULL;
        auto take=[&](const void* d,std::size_t n) {
            const auto* b=static_cast<const unsigned char*>(d);
            for (std::size_t i=0;i<n;++i) { h^=b[i]; h*=1099511628211ULL; }
        };
        take(&l.gu,sizeof l.gu); take(&l.gv,sizeof l.gv);
        take(l.ku.data(),l.ku.size()*sizeof(double)); take(l.kv.data(),l.kv.size()*sizeof(double));
        for (auto& row:l.p) take(row.data(),row.size()*sizeof(P));
        for (auto& row:l.w) take(row.data(),row.size()*sizeof(double));
        return h;
    }
    static bool equal(const Patch& a,const Patch& l) {
        auto bits_equal=[](const auto& x,const auto& y) {
            return x.size()==y.size() && (x.empty() || std::memcmp(x.data(),y.data(),x.size()*sizeof x[0])==0);
        };
        if (a.gu!=l.gu || a.gv!=l.gv || !bits_equal(a.ku,l.ku) || !bits_equal(a.kv,l.kv) || a.p.size()!=l.p.size() || a.w.size()!=l.w.size())
            return false;
        for (std::size_t i=0;i<a.p.size();++i) if (!bits_equal(a.p[i],l.p[i])) return false;
        for (std::size_t i=0;i<a.w.size();++i) if (!bits_equal(a.w[i],l.w[i])) return false;
        return true;
    }
public:
    std::shared_ptr<const box_tree::Tree> find(const Patch& l) {
        const auto it=memory.find(hash(l));
        if (it!=memory.end()) for (auto& x:it->second) if (equal(x.patch,l)) { x.used=operation; return x.tree; }
        return nullptr;
    }
    void keep(const Patch& l,std::shared_ptr<const box_tree::Tree> tree) { memory[hash(l)].push_back({l,std::move(tree),operation}); }
    void next_operation() {
        ++operation;
        for (auto it=memory.begin();it!=memory.end();) {
            auto& list=it->second;
            list.erase(std::remove_if(list.begin(),list.end(),[&](const Item& x) { return operation-x.used>2; }),list.end());
            it=list.empty()?memory.erase(it):std::next(it);
        }
    }
    void clear() { memory.clear(); }
};
TreeMemory& tree_memory() { thread_local TreeMemory m; return m; }
std::shared_ptr<const box_tree::Tree> make_tree(const Patch& l) { return std::make_shared<const box_tree::Tree>(patch_boxes(l)); }
std::shared_ptr<const box_tree::Tree> patch_tree(const Patch& l) {
    if (auto known=tree_memory().find(l)) return known;
    auto tree=make_tree(l);
    tree_memory().keep(l,tree);
    return tree;
}

const box_tree::Tree& Vl::tree() const {
    if (!tree_) tree_=o.face?std::make_shared<const box_tree::Tree>(std::vector<box_tree::Box>{box()}):patch_tree(o.l);
    return *tree_;
}
bool Vl::known_tree() const { return tree_ || (tree_=tree_memory().find(o.l)); }
void Vl::remember_tree(std::shared_ptr<const box_tree::Tree> t) const { tree_memory().keep(o.l,t); tree_=std::move(t); }

std::vector<Vl> read_faces(const Solid& g,int s) {
    std::vector<Vl> out;
    for (Id i=0;i<g.fields.size();++i) {
        auto& v=g.fields[i];
        require(!v.radius,"cylinder face in union of free forms not supported");
        Vl f;
        f.s=s; f.i=i; f.loops=v.loops; f.around=v.around; f.complete=v.complete; f.g=&g;
        f.lo={1e300,1e300,1e300}; f.hi=f.lo*-1;
        auto take=[&](P p) {
            f.lo={std::min(f.lo.x,p.x),std::min(f.lo.y,p.y),std::min(f.lo.z,p.z)};
            f.hi={std::max(f.hi.x,p.x),std::max(f.hi.y,p.y),std::max(f.hi.z,p.z)};
        };
        if (v.patch.gu) {
            f.o.l=v.patch;
            for (auto& row:v.patch.p) for (P p:row) take(p);
        } else {
            f.o.face=true; f.around=false; f.o.c=v.c;
            const P n=v.n,a=std::abs(n.x)<.9?P{1,0,0}:P{0,1,0};
            f.o.x=cross(a,n); f.o.x=f.o.x/norm(f.o.x); f.o.y=cross(n,f.o.x);
        }
        for (auto& l:v.loops) for (int id:l) for (P p:g.edges[std::abs(id)-1].curve.p) take(p);
        if (f.o.face) f.size=std::max(1e-9,norm(f.hi-f.lo));
        out.push_back(std::move(f));
    }
    return out;
}

bool overlap(const Vl& a,const Vl& b,double margin) {
    return a.lo.x<=b.hi.x+margin && b.lo.x<=a.hi.x+margin && a.lo.y<=b.hi.y+margin && b.lo.y<=a.hi.y+margin &&
           a.lo.z<=b.hi.z+margin && b.lo.z<=a.hi.z+margin;
}

// ---------------------------------------------------------------- intersecting
struct Hit { double t,u,v; P p; };

std::vector<Hit> curve_on_face(const Curve& k,const Vl& f,double scale) {
    std::vector<Hit> out;
    const int n=std::max(96,48*cells(k));
    auto newton=[&](double t,double u,double v)->std::optional<Hit> {
        for (int i=0;i<60;++i) {
            auto [p,dp]=k.touch(std::clamp(t,0.,1.));
            Jet s=f.o(u,v);
            const P F=s.p-p;
            if (norm(F)<1e-15*scale) break;
            P x;
            if (!loose3(dp,s.du*-1,s.dv*-1,F,x)) return std::nullopt;
            const double t0=t,u0=u,v0=v;
            t+=x.x; u+=x.y; v+=x.z;
            if (!(std::abs(t)<10 && (f.o.face || (std::abs(u)<10 && std::abs(v)<10)))) return std::nullopt;
            if (t==t0 && u==u0 && v==v0) break;
        }
        if (norm(k(std::clamp(t,0.,1.))-f.o(u,v).p)>1e-11*scale || t<-1e-12 || t>1+1e-12 || !f.inner(u,v,1e-9))
            return std::nullopt;
        t=std::clamp(t,0.,1.);
        return Hit{t,u,v,k(t)};
    };
    // Newton from every sample; a root counts only from a nearby sample. A sample far outside the bounding
    // boxes of the pieces of the surface is not projected.
    const auto& tree=f.tree();
    double u=.5,v=.5;
    bool warm=false;
    for (int j=0;j<=n;++j) {
        const double t=double(j)/n;
        const P p=k(t);
        const double step=norm(k(std::min(1.,t+1./n))-k(std::max(0.,t-1./n)));
        const double m=4*step+1e-9*scale;
        if (!tree.at(p,m)) {
            warm=false;
            continue;
        }
        if (!warm) { start_point(f.o,p,u,v); warm=true; }
        double distance=project(f.o,p,u,v);
        if (distance>.2*scale) { start_point(f.o,p,u,v); distance=project(f.o,p,u,v); }
        if (distance>4*step+1e-9*scale) continue;
        auto x=f.o.face?newton(t,u,v):newton(t,std::clamp(u,0.,1.),std::clamp(v,0.,1.));
        if (x && std::abs(x->t-t)<=1.5/n) out.push_back(*x);
        // An end point that lies on the surface, also without intersecting (touch point).
        if ((j==0 || j==n) && distance<1e-10*scale && f.inner(u,v,1e-9)) out.push_back({t,u,v,p});
    }
    std::stable_sort(out.begin(),out.end(),[](auto& a,auto& b){return a.t<b.t;});
    // If an end point touches the surface, rounding noise right next to it gives spurious sign changes.
    std::vector<Hit> end;
    for (auto& x:out) if (x.t==0 || x.t==1) end.push_back(x);
    std::vector<Hit> distinct;
    for (auto& x:out) {
        bool away=!distinct.empty() && norm(x.p-distinct.back().p)<=1e-9*scale;
        if (x.t!=0 && x.t!=1) for (auto& e:end) away=away || norm(x.p-e.p)<=1e-5*scale;
        if (!away) distinct.push_back(x);
    }
    return distinct;
}

// Does p lie on the curve? Gives the parameter or nothing.
std::optional<double> on_curve(const Curve& k,P p,double tol) {
    const int n=std::max(64,32*cells(k));
    int best=0;
    double d=1e300;
    for (int j=0;j<=n;++j) { const double e=norm(k(double(j)/n)-p); if (e<d) { d=e; best=j; } }
    auto nearest=[&](double t)->std::optional<double> {
        for (int i=0;i<50;++i) {
            auto [q,dq]=k.touch(t);
            const double l=dot(dq,dq);
            if (!(l>0)) break;
            const double dt=dot(p-q,dq)/l;
            t=std::clamp(t+dt,0.,1.);
            if (std::abs(dt)<1e-16) break;
        }
        if (norm(k(t)-p)>tol) return std::nullopt;
        return t;
    };
    auto t=nearest(double(best)/n);
    // The nearest sample of a closed curve can be its start while the point lies just before its end, or the reverse.
    if (!t && (best==0 || best==n) && norm(k.p.front()-k.p.back())<=tol) t=nearest(best?0.:1.);
    return t;
}

// Crossings of two curves in one plane with normal n: (t1, t2) per intersection point, and where an end point
// of one lies on the other. Sampled in the plane, then Newton on both parameters.
std::vector<std::pair<double,double>> crossings(const Curve& k1,const Curve& k2,P n,double tol) {
    const P a=std::abs(n.x)<.9?P{1,0,0}:P{0,1,0};
    P ex=cross(a,n);
    ex=ex/norm(ex);
    const P ey=cross(n,ex)/norm(n);
    auto two=[&](P p) { return Q2{dot(p,ex),dot(p,ey)}; };
    const int n1=std::max(64,32*cells(k1)),n2=std::max(64,32*cells(k2));
    std::vector<Q2> m1(n1+1),m2(n2+1);
    for (int i=0;i<=n1;++i) m1[i]=two(k1(double(i)/n1));
    for (int j=0;j<=n2;++j) m2[j]=two(k2(double(j)/n2));
    std::vector<std::pair<double,double>> out;
    auto take=[&](double t1,double t2) {
        for (auto& x:out) if (norm(k1(x.first)-k1(t1))<=tol) return;
        out.push_back({t1,t2});
    };
    auto newton=[&](double t1,double t2) {
        for (int it=0;it<60;++it) {
            auto [p1,d1]=k1.touch(std::clamp(t1,0.,1.));
            auto [p2,d2]=k2.touch(std::clamp(t2,0.,1.));
            const P F=p1-p2;
            const double a11=dot(d1,ex),a12=-dot(d2,ex),a21=dot(d1,ey),a22=-dot(d2,ey),det=a11*a22-a12*a21;
            if (!(std::abs(det)>1e-300)) return;
            const double f1=-dot(F,ex),f2=-dot(F,ey);
            const double o1=t1,o2=t2;
            t1+=(f1*a22-a12*f2)/det; t2+=(a11*f2-a21*f1)/det;
            if (!(t1>-.5 && t1<1.5 && t2>-.5 && t2<1.5)) return;
            if (t1==o1 && t2==o2) break;
        }
        if (t1<-1e-12 || t1>1+1e-12 || t2<-1e-12 || t2>1+1e-12) return;
        t1=std::clamp(t1,0.,1.); t2=std::clamp(t2,0.,1.);
        if (!(norm(k1(t1)-k2(t2))<=tol)) return;
        // Inside a coincident piece (two arcs on the same circle, the shared edge of coincident faces: k1 lies
        // on k2 on both sides of t1) there is no crossing; the samples cross everywhere there. The ends of such
        // a piece are end points of one of the two curves (below, first).
        const double h=.5/n1;
        if (on_curve(k2,k1(std::max(0.,t1-h)),tol) && on_curve(k2,k1(std::min(1.,t1+h)),tol)) return;
        take(t1,t2);
    };
    for (int e=0;e<2;++e) {
        if (auto t=on_curve(k2,k1(e),tol)) take(e,*t);
        if (auto t=on_curve(k1,k2(e),tol)) take(*t,e);
    }
    for (int i=0;i<n1;++i) for (int j=0;j<n2;++j) {
        const Q2 p=m1[i],r={m1[i+1][0]-p[0],m1[i+1][1]-p[1]},q=m2[j],s={m2[j+1][0]-q[0],m2[j+1][1]-q[1]};
        const double d=r[0]*s[1]-r[1]*s[0];
        if (!(std::abs(d)>1e-300)) continue;
        const double w0=q[0]-p[0],w1=q[1]-p[1];
        const double u=(w0*s[1]-w1*s[0])/d,v=(w0*r[1]-w1*r[0])/d;
        if (u>-.25 && u<1.25 && v>-.25 && v<1.25) newton((i+std::clamp(u,0.,1.))/n1,(j+std::clamp(v,0.,1.))/n2);
    }
    return out;
}

// Crossings of two curves on the same surface (the surface of f): sampled in the chart of f, then Newton in
// space on both parameters (least squares; the curves lie on one surface and cross transversally), and the end
// points of one on the other (first: those are exact). No points inside a coincident piece.
// Certainly more than tol apart: with positive weights a curve stays in the box around its poles.
bool far_apart(const Curve& a,const Curve& b,double tol) {
    auto around=[](const Curve& k)->std::optional<box_tree::Box> {
        box_tree::Box d;
        for (P p:k.p) d.take(p);
        return std::all_of(k.w.begin(),k.w.end(),[](double w) { return w>0; })?std::optional(d):std::nullopt;
    };
    const auto x=around(a),y=around(b);
    return x && y && !box_tree::touches(*x,*y,2*tol);
}
std::vector<std::pair<double,double>> crossings_on(const Vl& f,const Curve& k1,const Curve& k2,double tol,bool coincident) {
    if (far_apart(k1,k2,tol)) return {};
    const int n1=std::max(64,32*cells(k1)),n2=std::max(64,32*cells(k2));
    const auto m1=follow(f,k1,n1,false),m2=follow(f,k2,n2,false);
    std::vector<std::pair<double,double>> out;
    auto take=[&](double t1,double t2) {
        for (auto& x:out) if (norm(k1(x.first)-k1(t1))<=tol) return;
        out.push_back({t1,t2});
    };
    auto newton=[&](double t1,double t2) {
        for (int it=0;it<60;++it) {
            auto [p1,d1]=k1.touch(std::clamp(t1,0.,1.));
            auto [p2,d2]=k2.touch(std::clamp(t2,0.,1.));
            const P F=p1-p2;
            const double a11=dot(d1,d1),a12=-dot(d1,d2),a22=dot(d2,d2),det=a11*a22-a12*a12;
            if (!(std::abs(det)>1e-300)) return;
            const double b1=-dot(d1,F),b2=dot(d2,F);
            const double o1=t1,o2=t2;
            t1+=(b1*a22-a12*b2)/det; t2+=(a11*b2-a12*b1)/det;
            if (!(t1>-.5 && t1<1.5 && t2>-.5 && t2<1.5)) return;
            if (t1==o1 && t2==o2) break;
        }
        if (t1<-1e-12 || t1>1+1e-12 || t2<-1e-12 || t2>1+1e-12) return;
        t1=std::clamp(t1,0.,1.); t2=std::clamp(t2,0.,1.);
        if (!(norm(k1(t1)-k2(t2))<=tol)) return;
        // Inside a coincident piece (the shared edge of two partners on a cylinder: k1 lies on k2 on both sides
        // of t1) there is no crossing; the samples of both curves cross everywhere there. The ends of such a
        // piece are end points of one of the two curves (above). Only on a cylinder: on a sphere this breaks
        // the partition of coincident spheres.
        const double h=.5/n1;
        if (coincident && on_curve(k2,k1(std::max(0.,t1-h)),tol) && on_curve(k2,k1(std::min(1.,t1+h)),tol)) return;
        take(t1,t2);
    };
    for (int e=0;e<2;++e) {
        if (auto t=on_curve(k2,k1(e),tol)) take(e,*t);
        if (auto t=on_curve(k1,k2(e),tol)) take(*t,e);
    }
    for (int i=0;i<n1;++i) for (int j=0;j<n2;++j) {
        const Q2 p=m1[std::size_t(i)],r={m1[std::size_t(i+1)][0]-p[0],m1[std::size_t(i+1)][1]-p[1]};
        const Q2 q=m2[std::size_t(j)],s={m2[std::size_t(j+1)][0]-q[0],m2[std::size_t(j+1)][1]-q[1]};
        const double d=r[0]*s[1]-r[1]*s[0];
        if (!(std::abs(d)>1e-300)) continue;
        const double w0=q[0]-p[0],w1=q[1]-p[1];
        const double u=(w0*s[1]-w1*s[0])/d,v=(w0*r[1]-w1*r[0])/d;
        if (u>-.25 && u<1.25 && v>-.25 && v<1.25) newton((i+std::clamp(u,0.,1.))/n1,(j+std::clamp(v,0.,1.))/n2);
    }
    return out;
}

struct Knots {
    std::vector<P> p;
    double tol;
    Id id(P q) {
        for (Id i=0;i<p.size();++i) if (norm(p[i]-q)<=tol) return i;
        p.push_back(q);
        return Id(p.size()-1);
    }
};

struct Point4 { P p; double u,v,s,r; P t; };
struct Line {
    Id va=0,vb=0;
    std::size_t fa=0,fb=0;  // face of A and of B
    std::vector<Point4> p;
    Curve k;
    bool single=false;       // only a chord of fa: an edge of fb that lies in the face fa
};

struct Pair {
    const Vl& a;
    const Vl& b;
    double scale;
    bool same(double& u,double& v,double& s,double& r,P Q,P T) const {
        for (int i=0;i<60;++i) {
            Jet A=a.o(u,v),B=b.o(s,r);
            const P F=A.p-B.p;
            const double g=dot(A.p-Q,T);
            if (norm(F)<1e-15*scale && std::abs(g)<1e-15*scale) return true;
            double m[4][5]={{A.du.x,A.dv.x,-B.du.x,-B.dv.x,-F.x},{A.du.y,A.dv.y,-B.du.y,-B.dv.y,-F.y},
                            {A.du.z,A.dv.z,-B.du.z,-B.dv.z,-F.z},{dot(T,A.du),dot(T,A.dv),0,0,-g}};
            double x[4];
            if (!loose4(m,x)) return false;
            const double u0=u,v0=v,s0=s,r0=r;
            u+=x[0]; v+=x[1]; s+=x[2]; r+=x[3];
            // A planar face has parameters in mm; only patch parameters are bounded.
            if (!((a.o.face || (std::abs(u)<10 && std::abs(v)<10)) && (b.o.face || (std::abs(s)<10 && std::abs(r)<10))))
                return false;
            if (u==u0 && v==v0 && s==s0 && r==r0) break;
        }
        Jet A=a.o(u,v),B=b.o(s,r);
        return norm(A.p-B.p)<1e-12*scale && std::abs(dot(A.p-Q,T))<1e-11*scale;
    }
    P touch(double u,double v,double s,double r) const {
        Jet A=a.o(u,v),B=b.o(s,r);
        P t=cross(cross(A.du,A.dv),cross(B.du,B.dv));
        const double l=norm(t);
        require(l>1e-14,"touching surfaces along an intersection line");
        return t/l;
    }
};

// March from one edge point to the next. Empty if the line does not enter the faces.
std::optional<Line> march(const Pair& pr,const Point4& start,const std::vector<Point4>& targets,
                             std::vector<bool>& occupied,std::size_t self_index,double step0) {
    auto inner=[&](const Point4& x,double tol){return pr.a.inner(x.u,x.v,tol) && pr.b.inner(x.s,x.r,tol);};
    Point4 h=start;
    h.t=pr.touch(h.u,h.v,h.s,h.r);
    int direction=0;
    for (int z:{1,-1}) {
        Point4 x=h;
        const P T=h.t*double(z);
        if (!pr.same(x.u,x.v,x.s,x.r,h.p+T*(step0*.05),T)) continue;
        if (inner(x,0)) { direction=z; break; }
    }
    if (!direction) return std::nullopt;
    h.t=h.t*double(direction);
    Line line;
    line.p.push_back(h);
    double step=step0;
    for (int n=0;n<200000;++n) {
        // A target right ahead closes the line exactly.
        std::size_t best=targets.size();
        double distance=1e300;
        for (std::size_t j=0;j<targets.size();++j) if (j!=self_index && !occupied[j]) {
            const double d=norm(targets[j].p-h.p);
            if (d<=step*1.01 && dot(targets[j].p-h.p,h.t)>0 && d<distance) { distance=d; best=j; }
        }
        if (best<targets.size()) {
            Point4 e=targets[best];
            e.t=pr.touch(e.u,e.v,e.s,e.r);
            if (dot(e.t,h.t)<0) e.t=e.t*-1.;
            line.p.push_back(e);
            occupied[best]=true;
            return line;
        }
        Point4 x=h;
        if (!pr.same(x.u,x.v,x.s,x.r,h.p+h.t*step,h.t)) {
            step/=2;
            require(step>1e-9*pr.scale,"intersection line: marching does not converge");
            continue;
        }
        x.p=pr.a.o(x.u,x.v).p;
        x.t=pr.touch(x.u,x.v,x.s,x.r);
        if (dot(x.t,h.t)<0) x.t=x.t*-1.;
        if (dot(x.t,h.t)<dmath::cos(.06)) {
            step/=2;
            require(step>1e-9*pr.scale,"intersection line: curvature too strong");
            continue;
        }
        if (!inner(x,1e-12)) {
            step/=2;
            if (!(step>1e-9*pr.scale) && environment_set("WKERN_ROUND_TRACE")) {
                std::fprintf(stderr,"marching: leaves the faces at (%.17g,%.17g,%.17g) after %zu points, a %d (%g,%g) b %d (%g,%g); targets:",
                             h.p.x,h.p.y,h.p.z,line.p.size(),int(pr.a.inner(x.u,x.v,1e-12)),x.u,x.v,int(pr.b.inner(x.s,x.r,1e-12)),x.s,x.r);
                for (std::size_t j=0;j<targets.size();++j) std::fprintf(stderr," (%g,%g,%g)%s",targets[j].p.x,targets[j].p.y,targets[j].p.z,occupied[j]?"*":"");
                std::fprintf(stderr,"\n");
            }
            require(step>1e-9*pr.scale,"intersection line leaves the faces away from a known edge point");
            continue;
        }
        line.p.push_back(x);
        h=x;
        step=std::min(step*1.5,step0);
    }
    throw Unsupported("intersection line: too many steps");
}

// Hermite pieces with the true tangent direction; refine until the middle lies on both surfaces. Length of the
// tangent arms of a Hermite piece with chord L and unit tangents ta, tb: that of the circular arc through both
// end points with those tangents (L/3 for a straight piece). A piece then follows a curve with slowly varying
// curvature to sixth order instead of fourth.
double arm(P ta,P tb,double L) {
    const double c=std::clamp(dot(ta,tb),-1.,1.);
    return 2*L/(3*(1+std::sqrt((1+c)/2)));
}

// Does the Hermite piece from p[i] to p[k] (with the true tangent directions) follow the march points in
// between within tol? Every point in between against the nearest point of the piece (Newton from the arc
// length).
bool follows(const std::vector<Point4>& p,std::size_t i,std::size_t k,double tol) {
    const P a=p[i].p,b=p[k].p;
    const double L=norm(b-a);
    if (!(L>0) || dot(p[i].t,p[k].t)<dmath::cos(.5)) return false;
    const double al=arm(p[i].t,p[k].t,L);
    const P c1=a+p[i].t*al,c2=b-p[k].t*al;
    auto h=[&](double s){ const double r=1-s; return a*(r*r*r)+c1*(3*r*r*s)+c2*(3*r*s*s)+b*(s*s*s); };
    auto dh=[&](double s){ const double r=1-s; return (c1-a)*(3*r*r)+(c2-c1)*(6*r*s)+(b-c2)*(3*s*s); };
    auto ddh=[&](double s){ return (c2-c1*2.+a)*(6*(1-s))+(b-c2*2.+c1)*(6*s); };
    double total=0;
    for (std::size_t m=i;m<k;++m) total+=norm(p[m+1].p-p[m].p);
    double l=0;
    for (std::size_t m=i+1;m<k;++m) {
        l+=norm(p[m].p-p[m-1].p);
        double s=l/total;
        for (int it=0;it<8;++it) {
            const P e=h(s)-p[m].p,d=dh(s);
            const double f=dot(e,d),df=dot(d,d)+dot(e,ddh(s));
            if (!(df>0)) break;
            s=std::clamp(s-f/df,0.,1.);
        }
        if (norm(h(s)-p[m].p)>tol) return false;
    }
    return true;
}

Curve fit(const Pair& pr,std::vector<Point4> p) {
    const double tol=1e-10*pr.scale;
    // March points that a longer piece does not need are dropped (the march places a point per small step;
    // every cell of the edge costs time later in measuring and intersecting). The refinement below then guards
    // the middle of every piece.
    {
        std::vector<Point4> q{p.front()};
        for (std::size_t i=0;i+1<p.size();) {
            std::size_t j=i+1;
            for (std::size_t k=i+2;k<p.size() && k<=i+64 && follows(p,i,k,tol);++k) j=k;
            q.push_back(p[j]);
            i=j;
        }
        p=std::move(q);
    }
    for (std::size_t i=0;i+1<p.size();) {
        const P a=p[i].p,b=p[i+1].p;
        const double L=norm(b-a);
        const P m=(a+b)*.5+(p[i].t-p[i+1].t)*(arm(p[i].t,p[i+1].t,L)*3/8);
        Point4 x=p[i];
        x.u=(p[i].u+p[i+1].u)/2; x.v=(p[i].v+p[i+1].v)/2; x.s=(p[i].s+p[i+1].s)/2; x.r=(p[i].r+p[i+1].r)/2;
        require(pr.same(x.u,x.v,x.s,x.r,m,(b-a)/L),"intersection line: middle cannot be projected");
        x.p=pr.a.o(x.u,x.v).p;
        if (norm(x.p-m)<=tol || L<1e-7*pr.scale) { ++i; continue; }
        x.t=pr.touch(x.u,x.v,x.s,x.r);
        if (dot(x.t,b-a)<0) x.t=x.t*-1.;
        p.insert(p.begin()+i+1,x);
        require(p.size()<200000,"intersection line: refinement does not end");
    }
    Loop pieces;
    for (std::size_t i=0;i+1<p.size();++i) {
        const P a=p[i].p,b=p[i+1].p;
        const double L=norm(b-a);
        const double al=arm(p[i].t,p[i+1].t,L);
        pieces.push_back(bezier({a,a+p[i].t*al,b-p[i+1].t*al,b}));
    }
    return chain(pieces);
}

// Intersection line of a translated patch with a planar face, exact. The patch has degree 1 in v with row 1 =
// row 0 + D (equal weights): an extrusion, also a cylinder or cone of the kernel without apex angle. If row 0
// lies in a plane parallel to the cutting plane, the intersection line is the isoline v = s: the same knots,
// the poles of row 0 shifted. So a letter or a bore in a flat wall gets its own curve as edge instead of
// hundreds of Hermite pieces.
std::optional<double> isoline(const Vl& patch,const Vl& f,double scale) {
    if (patch.o.face || !f.o.face) return std::nullopt;
    const Patch& l=patch.o.l;
    if (l.gv!=1 || l.kv.size()!=4 || l.p.empty() || l.p[0].size()!=2) return std::nullopt;
    P n=cross(f.o.x,f.o.y);
    n=n/norm(n);
    const P D=l.p[0][1]-l.p[0][0];
    const double nD=dot(n,D);
    if (!(std::abs(nD)>1e-6*norm(D))) return std::nullopt;
    const double h0=dot(n,l.p[0][0]-f.o.c);
    for (std::size_t i=0;i<l.p.size();++i) {
        if (norm(l.p[i][1]-l.p[i][0]-D)>1e-12*scale || l.w[i][0]!=l.w[i][1]) return std::nullopt;
        if (std::abs(dot(n,l.p[i][0]-f.o.c)-h0)>1e-12*scale) return std::nullopt;
    }
    const double s=-h0/nD;
    if (!(s>-1e-9 && s<1+1e-9)) return std::nullopt;
    return s;
}
// The piece of the isoline v = s from u0 to u1 (also backward), with exact end points.
Curve iso_piece(const Patch& l,double s,double u0,double u1,P a,P b) {
    Curve k{l.gu,l.ku,{},{}};
    for (std::size_t i=0;i<l.p.size();++i) { k.p.push_back(l.p[i][0]+(l.p[i][1]-l.p[i][0])*s); k.w.push_back(l.w[i][0]); }
    const bool back=u0>u1;
    double lo=std::clamp(std::min(u0,u1),0.,1.),hi=std::clamp(std::max(u0,u1),0.,1.);
    if (hi<1-1e-12) { k=clip(k,hi).first; lo/=hi; }
    if (lo>1e-12) k=clip(k,lo).second;
    if (back) k=times(k);
    k.p.front()=a; k.p.back()=b;
    return k;
}

// Winding number of a closed mesh.
double winding(const Mesh& mesh,P q) {
    q=q*1000.;  // the mesh is in µm
    double s=0;
    for (auto& d:mesh.triangles) {
        P a{mesh.samples[d[0]][0]-q.x,mesh.samples[d[0]][1]-q.y,mesh.samples[d[0]][2]-q.z};
        P b{mesh.samples[d[1]][0]-q.x,mesh.samples[d[1]][1]-q.y,mesh.samples[d[1]][2]-q.z};
        P c{mesh.samples[d[2]][0]-q.x,mesh.samples[d[2]][1]-q.y,mesh.samples[d[2]][2]-q.z};
        const double la=norm(a),lb=norm(b),lc=norm(c),det=dot(a,cross(b,c));
        // A point in the plane of the triangle (and outside it) sees no solid angle.
        if (std::abs(det)<=1e-13*la*lb*lc) continue;
        s+=2*dmath::atan2(det,la*lb*lc+dot(a,b)*lc+dot(a,c)*lb+dot(b,c)*la);
    }
    return s/(2*tau);
}

struct Half {
    Id from,to;
    const Curve* k;     // of a part edge, an intersection line or one of them turned round
    std::vector<Q2> q;
    bool chord=false;
    int s=-1,r=-1,j=-1; // part edge (shell, edge, part) of a boundary half-edge
    int line=-1;        // intersection line of a chord
};
Q2 probe(const std::vector<Q2>& q,bool behind) {
    double total=0;
    for (std::size_t i=1;i<q.size();++i) total+=dmath::hypot(q[i][0]-q[i-1][0],q[i][1]-q[i-1][1]);
    const double bound=std::max(total*.02,1e-300);
    const Q2 o=behind?q.back():q.front();
    double l=0;
    for (std::size_t j=1;j<q.size();++j) {
        const Q2 a=behind?q[q.size()-j]:q[j-1],b=behind?q[q.size()-1-j]:q[j];
        l+=dmath::hypot(b[0]-a[0],b[1]-a[1]);
        if (l>=bound || j+1==q.size()) return {b[0]-o[0],b[1]-o[1]};
    }
    return {0,0};
}
double total_area(const std::vector<Q2>& q) {
    double s=0;
    for (std::size_t i=0;i<q.size();++i) {
        const Q2 a=q[i],b=q[(i+1)%q.size()];
        s+=a[0]*b[1]-a[1]*b[0];
    }
    return s/2;
}
}

Solid sew(const W& solid) {
    const W* list=solid.field("patches");
    require(list && list->kind=='[' && !list->a.empty(),"patches missing");
    std::vector<Patch> laps;
    for (auto& w:list->a) laps.push_back(bezier_patch(w));
    // Optional "translate": [dx, dy, dz]: the solid translated as a whole (a rigid motion).
    if (const W* d=solid.field("translate")) {
        const P v=point(*d);
        for (auto& l:laps) for (auto& row:l.p) for (auto& q:row) q=q+v;
    }
    return sew_patches(laps);
}

Solid sew_patches(const std::vector<Patch>& laps) {
    require(!laps.empty(),"patches missing");
    const std::size_t n=laps.size();
    struct Side { std::size_t patch; Curve k; };
    std::vector<Side> sides;
    for (std::size_t i=0;i<n;++i) for (int s=0;s<4;++s) {
        auto k=edge(laps[i],s);
        if (!degenerate(k)) sides.push_back({i,k});
    }
    std::vector<std::vector<std::pair<std::size_t,int>>> neighbors(n);
    for (std::size_t a=0;a<sides.size();++a) for (std::size_t b=a+1;b<sides.size();++b)
        if (sides[a].patch!=sides[b].patch) if (int c=compare_edge(sides[a].k,sides[b].k)) {
            neighbors[sides[a].patch].push_back({sides[b].patch,c});
            neighbors[sides[b].patch].push_back({sides[a].patch,c});
        }
    // Two equally oriented patches traverse their shared edge in opposite sense.
    std::vector<int> around(n,-1);
    around[0]=0;
    std::vector<std::size_t> row{0};
    for (std::size_t q=0;q<row.size();++q) for (auto [j,c]:neighbors[row[q]]) {
        const int f=around[row[q]]^int(c==1);
        if (around[j]<0) { around[j]=f; row.push_back(j); }
        else require(around[j]==f,"patches cannot be oriented consistently");
    }
    require(row.size()==n,"patches do not form a connected solid");
    std::vector<char> o(around.begin(),around.end());
    auto g=shell(laps,o);
    if (directed_volume(g)<0) {
        for (auto& x:o) x=!x;
        g=shell(laps,o);
    }
    return g;
}

Solid loft(const std::vector<std::vector<Curve>>& sections) {
    require(sections.size()>=2,"loft: at least two sections");
    std::vector<Patch> laps;
    for (std::size_t i=0;i+1<sections.size();++i) {
        const auto &a=sections[i],&b=sections[i+1];
        require(a.size()==b.size(),"loft: sections with a different number of pieces");
        for (std::size_t j=0;j<a.size();++j) {
            require(a[j].g==b[j].g && a[j].k==b[j].k,"loft: different curves at the same place in two sections");
            laps.push_back(nurbs::ruled(a[j],b[j]));
        }
    }
    return sew_patches(laps);
}

Solid boolean(const Solid& A,const Solid& B,char kind) { return boolean(A,B,kind,Options{}); }

// A patch of degree 1 x 1 whose four poles lie exactly in one plane (positive weights) is a piece of that
// plane: a face of OCCT after nurbsconvert, the side of an extrusion along a straight line. If all poles of its
// edges also lie exactly in that plane (orient3d), it becomes a planar face with the same edges: the operation
// then decides coincidence exactly (three vertices in the plane of the other) instead of refusing because one
// of the two is a patch. No approximation: the same points, only the surface is the plane itself. Only a patch
// that (preselection in doubles, as for coincidence: parallel to 1e-12, in each other's plane to 1e-9 of the
// size, the boxes touch) can coincide with a planar face or planar patch of the other solid: elsewhere the
// patch stays a patch (as a planar face a cut close to a corner of an extrusion came out differently). Nothing
// changed: nothing.
std::optional<Solid> planar_patches(const Solid& g,const Solid& other,double scale,std::vector<char>& converted) {
    converted.assign(g.fields.size(),0);
    // The planar faces and planar patches of the other solid: normal, point and box.
    struct Face { P n,c,lo,hi; };
    std::vector<Face> faces;
    for (auto& w:other.fields) {
        Face x;
        if (!w.patch.gu && !w.radius) { x.n=w.n; x.c=w.c; }
        else if (w.patch.gu==1 && w.patch.gv==1 && w.patch.p.size()==2 && w.patch.p[0].size()==2) {
            const P k=cross(w.patch.p[1][0]-w.patch.p[0][0],w.patch.p[0][1]-w.patch.p[0][0]);
            if (!(norm(k)>0)) continue;
            x.n=k/norm(k); x.c=w.patch.p[0][0];
        } else continue;
        if (!(norm(x.n)>0)) continue;
        x.n=x.n/norm(x.n);
        x.lo={1e300,1e300,1e300}; x.hi=x.lo*-1.;
        for (auto& l:w.loops) for (int id:l) for (P q:other.edges[std::size_t(std::abs(id)-1)].curve.p) {
            x.lo={std::min(x.lo.x,q.x),std::min(x.lo.y,q.y),std::min(x.lo.z,q.z)};
            x.hi={std::max(x.hi.x,q.x),std::max(x.hi.y,q.y),std::max(x.hi.z,q.z)};
        }
        faces.push_back(x);
    }
    std::optional<Solid> out;
    for (std::size_t i=0;i<g.fields.size();++i) {
        const Field& v=g.fields[i];
        const Patch& l=v.patch;
        if (l.gu!=1 || l.gv!=1 || l.p.size()!=2 || l.p[0].size()!=2 || l.p[1].size()!=2 || v.radius) continue;
        bool pos=true;
        for (auto& row:l.w) for (double w:row) pos=pos && w>0;
        if (!pos) continue;
        auto arr=[](P x){ return std::array<double,3>{x.x,x.y,x.z}; };
        const auto a=arr(l.p[0][0]),b=arr(l.p[1][0]),c=arr(l.p[0][1]);
        // Three poles not on one line: a point off it does not lie in their 'plane'.
        bool degenerate=true;
        for (P e:{P{1,0,0},P{0,1,0},P{0,0,1}}) {
            const auto d=arr(l.p[0][0]+e);
            degenerate=degenerate && exact::orient3d(a.data(),b.data(),c.data(),d.data())==0;
        }
        if (degenerate) continue;
        bool in=true;
        auto check=[&](P x) { const auto q=arr(x); in=in && exact::orient3d(a.data(),b.data(),c.data(),q.data())==0; };
        check(l.p[1][1]);
        for (auto& loop:v.loops) for (int id:loop) for (P x:g.edges[std::size_t(std::abs(id)-1)].curve.p) check(x);
        if (!in) continue;
        {
            P k=cross(l.p[1][0]-l.p[0][0],l.p[0][1]-l.p[0][0]);
            k=k/norm(k);
            P lo{1e300,1e300,1e300},hi=lo*-1.;
            for (auto& loop:v.loops) for (int id:loop) for (P q:g.edges[std::size_t(std::abs(id)-1)].curve.p) {
                lo={std::min(lo.x,q.x),std::min(lo.y,q.y),std::min(lo.z,q.z)};
                hi={std::max(hi.x,q.x),std::max(hi.y,q.y),std::max(hi.z,q.z)};
            }
            const double m=1e-9*scale;
            bool can=false;
            for (auto& x:faces)
                can=can || (std::abs(std::abs(dot(k,x.n))-1)<=1e-12 && std::abs(dot(x.n,l.p[0][0]-x.c))<=m &&
                            lo.x<=x.hi.x+m && x.lo.x<=hi.x+m && lo.y<=x.hi.y+m && x.lo.y<=hi.y+m && lo.z<=x.hi.z+m && x.lo.z<=hi.z+m);
            if (!can) continue;
        }
        // The normal from the outer loop (counterclockwise seen from outside, as Solid::face).
        P n{};
        const P o=g.edges[std::size_t(std::abs(v.loops.front().front())-1)].curve.p.front();
        for (int id:v.loops.front()) {
            const Curve k=id>0?g.edges[std::size_t(id-1)].curve:times(g.edges[std::size_t(-id-1)].curve);
            P prior=k.p.front()-o;
            for (int j=1;j<=16;++j) { const P q=k(j/16.)-o; n=n+cross(prior,q); prior=q; }
        }
        if (!(norm(n)>0)) continue;
        if (!out) out=g;
        converted[i]=1;
        Field& w=out->fields[i];
        w.patch=Patch{}; w.around=false; w.complete=false; w.side={};
        w.c=l.p[0][0]; w.n=n/norm(n);
        if (!w.analytic) {
            auto x=std::make_shared<Analytic>();
            x->kind=0; x->o=w.c; x->z=w.n;
            const P r=l.p[1][0]-l.p[0][0];
            x->x=(r-w.n*dot(r,w.n))/norm(r-w.n*dot(r,w.n));
            w.analytic=x;
        }
    }
    return out;
}

void forget_trees() { tree_memory().clear(); }

Solid boolean(const Solid& A0,const Solid& B0,char kind,const Options& options) {
    require(kind=='+' || kind=='-' || kind=='*',"unknown boolean operation");
    tree_memory().next_operation();
    const bool trace=environment_set("WKERN_ROUND_TRACE"),time=environment_set("WKERN_CLOCK");
    const auto t0=std::chrono::steady_clock::now();
    auto clock=[&](const char* what) {
        if (trace || time) std::fprintf(stderr,"boolean: %s na %.3f s\n",what,
            std::chrono::duration<double>(std::chrono::steady_clock::now()-t0).count());
    };
    A0.check();
    // First move the seams of surfaces of revolution (a choice of the kernel) that nearly lie in a face of the
    // other solid (boolean/patches_seams.cpp): otherwise the intersection line would run along an edge.
    std::optional<Solid> A1,B1;
    std::vector<char> converted[2];  // per face: a planar patch that became a planar face here (planar_patches)
    {
        P lo{1e300,1e300,1e300},hi=lo*-1.;
        for (const Solid* g:{&A0,&B0}) for (auto& r:g->edges) for (P p:r.curve.p) {
            lo={std::min(lo.x,p.x),std::min(lo.y,p.y),std::min(lo.z,p.z)};
            hi={std::max(hi.x,p.x),std::max(hi.y,p.y),std::max(hi.z,p.z)};
        }
        const double s=std::max(1e-9,norm(hi-lo));
        // Cylinder faces without a patch (.brep read in): first as an exact patch with a label.
        if (options.faces_a.empty()) A1=as_patches(A0);
        if (!options.open_b) B1=as_patches(B0);
        // Round patches against an equal cylinder that crosses them, as that cylinder (boolean/patches_round.cpp).
        if (options.faces_a.empty()) if (auto x=round_patches(A1?*A1:A0,B1?*B1:B0)) A1=std::move(x);
        if (!options.open_b) if (auto x=round_patches(B1?*B1:B0,A1?*A1:A0)) B1=std::move(x);
        if (options.faces_a.empty()) if (auto x=move_seams(A1?*A1:A0,B1?*B1:B0,s)) A1=std::move(x);
        if (!options.open_b) if (auto x=move_seams(B1?*B1:B0,A1?*A1:A0,s)) B1=std::move(x);
        // Planar patches of degree 1 x 1 as planar faces (exact in their plane), where they can coincide with a
        // face of the other (after moving the seams: the face indices then stay those of converted).
        {
            const Solid& a0=A1?*A1:A0;
            const Solid& b0=B1?*B1:B0;
            auto a2=options.faces_a.empty()?planar_patches(a0,b0,s,converted[0]):std::nullopt;
            auto b2=planar_patches(b0,a0,s,converted[1]);
            if (!a2) converted[0].clear();
            if (!b2) converted[1].clear();
            if (a2) A1=std::move(a2);
            if (b2) B1=std::move(b2);
        }
    }
    const Solid& A=A1?*A1:A0;
    const Solid& B=B1?*B1:B0;
    if (A1) A.check();
    // The tool may consist of separate shells (a series of bores): only paired edges.
    {
        std::vector<int> forward(B.edges.size()),back(B.edges.size());
        for (auto& v:B.fields) for (auto& l:v.loops) for (int id:l) ++(id>0?forward:back)[std::abs(id)-1];
        for (std::size_t i=0;i<B.edges.size();++i)
            require((forward[i]==1 && back[i]==1) || (options.open_b && forward[i]+back[i]==1),"tool: edge without opposite edge");
    }
    std::vector<Vl> vl=read_faces(A,0);
    const std::size_t nA=vl.size();
    for (auto& f:read_faces(B,1)) vl.push_back(std::move(f));
    const Solid* source[2]={&A,&B};
    clock("faces read");
    P lo{1e300,1e300,1e300},hi=lo*-1;
    for (auto& f:vl) {
        lo={std::min(lo.x,f.lo.x),std::min(lo.y,f.lo.y),std::min(lo.z,f.lo.z)};
        hi={std::max(hi.x,f.hi.x),std::max(hi.y,f.hi.y),std::max(hi.z,f.hi.z)};
    }
    const double scale=std::max(1e-9,norm(hi-lo));
    Knots knots{{},1e-9*scale};
    // Largest distance of an approximated intersection line (marched and fitted, see fit) to the true one: the
    // error bound of the measurement counts it (Solid::deviation). Closed forms (isoline, ellipses, chords) are
    // exact.
    double approximation=0;

    std::vector<char> away(vl.size());
    std::vector<std::vector<std::pair<int,std::vector<int>>>> extra(vl.size()); // holes from the other shell
    // Work locally: per face of A only the faces of B whose bounding box touches its own (a tree over the boxes
    // of B), ascending like the full double loop.
    std::vector<std::vector<std::size_t>> candidates(nA);
    {
        std::vector<box_tree::Box> boxes;
        for (std::size_t j=nA;j<vl.size();++j) boxes.push_back(vl[j].box());
        const box_tree::Tree treeB(std::move(boxes));
        std::vector<char> chosen(nA,options.faces_a.empty());
        for (int f:options.faces_a) for (std::size_t i=0;i<nA;++i) if (vl[i].i==std::size_t(f)) chosen[i]=1;
        for (std::size_t i=0;i<nA;++i) if (chosen[i])
            for (std::size_t j:treeB.all(vl[i].box(),1e-9*scale)) candidates[i].push_back(nA+j);
    }
    // Coincident planar faces with opposite normals: one lies inside the other. With the same normal in a
    // union: partners (see below). A face can have several planar partners (a face of one solid that coincides
    // with two planar strips of the other), like the curved ones (lateral).
    std::vector<std::vector<std::size_t>> partners(vl.size());
    // General coincident pair (not the classic union with the same normal): both faces are split along each
    // other's edge; the piece of A that covers B stays or drops by the operation and the sense (same: on the
    // same side; otherwise facing each other), the piece of B there always drops (A carries it).
    // The sense is that of the pair: a cutting plane may run along faces that look forward and faces that look back.
    std::vector<char> general(vl.size(),0);
    std::map<std::pair<std::size_t,std::size_t>,char> planar_sense; // (i, j), i in A: 1 same sense, 0 opposite
    auto couple=[&](std::size_t i,std::size_t j,char alg,char same) {
        for (std::size_t x:{i,j})
            if (!partners[x].empty() && general[x]!=alg)
                throw Unsupported("face with coincident planar faces of different kinds");
        partners[i].push_back(j); partners[j].push_back(i);
        general[i]=general[j]=alg;
        planar_sense[{i,j}]=same;
    };
    auto same_sense=[&](std::size_t x,std::size_t y) { return planar_sense.at({std::min(x,y),std::max(x,y)})!=0; };
    // The last pair of planar faces that only rounding keeps apart (two end faces rotated separately): the cause if a face
    // cannot be divided, because their edges then cut each other's faces along themselves.
    std::string nearly_coplanar;
    std::set<std::pair<std::size_t,std::size_t>> side_by_side;  // face and planar patch side by side in one plane
    for (std::size_t i=0;i<nA;++i) for (std::size_t j:candidates[i]) {
        auto& a=vl[i];
        auto& b=vl[j];
        if (!overlap(a,b,1e-9*scale)) continue;
        // A planar face, or a patch of degree 1 x 1 with four poles in one plane (the side of an extrusion
        // along a straight line): outward normal and a point.
        auto flat=[&](const Vl& f,P& n,P& c) {
            if (f.o.face) { n=cross(f.o.x,f.o.y); c=f.o.c; return true; }
            const Patch& l=f.o.l;
            if (l.gu!=1 || l.gv!=1 || l.p.size()!=2 || l.p[0].size()!=2) return false;
            const P w=cross(l.p[1][0]-l.p[0][0],l.p[0][1]-l.p[0][0]);
            const double lw=norm(w);
            if (!(lw>1e-12*scale*scale)) return false;
            n=w/lw; c=l.p[0][0];
            if (std::abs(dot(n,l.p[1][1]-c))>1e-12*scale) return false;
            if (f.around) n=n*-1.;
            return true;
        };
        // Two patches: no face that can carry the holes.
        if (!a.o.face && !b.o.face) continue;
        P after,nb,ca,cb;
        if (!flat(a,after,ca) || !flat(b,nb,cb)) continue;
        if (std::abs(std::abs(dot(after,nb))-1)>1e-12 || std::abs(dot(nb,ca-cb))>1e-9*scale) continue;
        auto in=[&](const Vl& x,const Vl& y) {
            for (auto& l:y.poly()) for (Q2 q:l) {
                const P p=y.o(q[0],q[1]).p;
                double u,v;
                project(x.o,p,u,v);
                if (!in_polygon(x.poly(),{u,v},-1)) return false;
            }
            return true;
        };
        auto loose=[&](const Vl& x,const Vl& y) {
            for (auto& l:y.poly()) for (Q2 q:l) {
                const P p=y.o(q[0],q[1]).p;
                double u,v;
                project(x.o,p,u,v);
                if (in_polygon(x.poly(),{u,v},-1)) return false;
            }
            return true;
        };
        const bool b_in_a=in(a,b),a_in_b=!b_in_a && in(b,a);
        // Side by side in the same plane: no interaction.
        if (!b_in_a && !a_in_b && loose(a,b) && loose(b,a)) {
            if (!a.o.face || !b.o.face) side_by_side.insert({i,j});
            continue;
        }
        // In a difference b is reversed: one face then lies inside the other if their normals are equal (the
        // mouth of a chamber in the face where it starts).
        const bool opposite=dot(after,nb)<0;
        if (kind=='+' && !opposite && a.o.face && b.o.face) {
            couple(i,j,0,1);
            continue;
        }
        // Coincidence is exact: three points of one face lie exactly in the plane of the other (the check above
        // is only a preselection). Otherwise it is no coincidence; the intersection logic decides. emergency:
        // the surface had exact axes but no x direction (a surface from data with only a normal); then the
        // poles of the edges.
        bool emergency=false;
        auto three_of=[&](const Vl& f,std::array<P,3>& d)->bool {
            const Field& v=source[f.s]->fields[f.i];
            if (v.analytic && v.analytic->kind==0 && axes_exact(*v.analytic)) {
                const auto& x=*v.analytic;
                d={x.o,x.o+x.x,x.o+cross(x.z,x.x)};
                if (norm(cross(d[1]-d[0],d[2]-d[0]))>0) return true;
                emergency=true;
            }
            // All poles of the edges (the intermediate poles of a polygonal edge also lie in the plane).
            std::vector<P> q;
            for (auto& l:f.loops) for (int id:l) for (P x:source[f.s]->edges[std::size_t(std::abs(id)-1)].curve.p) q.push_back(x);
            if (q.size()<3) return false;
            std::size_t b2=0,c2=0;
            double lb=0,lc=0;
            for (std::size_t k=1;k<q.size();++k) if (norm(q[k]-q[0])>lb) { lb=norm(q[k]-q[0]); b2=k; }
            for (std::size_t k=1;k<q.size();++k) if (norm(cross(q[b2]-q[0],q[k]-q[0]))>lc) { lc=norm(cross(q[b2]-q[0],q[k]-q[0])); c2=k; }
            d={q[0],q[b2],q[c2]};
            return lc>0;
        };
        bool exact_together=false;
        if (a.o.face && b.o.face) {
            std::array<P,3> da,db;
            if (three_of(a,da) && three_of(b,db)) {
                auto arr=[](P x){ return std::array<double,3>{x.x,x.y,x.z}; };
                const auto a0=arr(da[0]),a1=arr(da[1]),a2=arr(da[2]);
                exact_together=true;
                for (auto& x:db) { const auto q=arr(x); exact_together=exact_together && exact::orient3d(a0.data(),a1.data(),a2.data(),q.data())==0; }
                // Exactly not in one plane: no coincidence, the intersection logic decides. On the emergency
                // path (see emergency) this is input that rounding puts right next to a coincidence (OCCT data:
                // two faces 3e-13 mm apart, parallel, overlapping): refuse there, with the distance. The
                // intersection logic would give two shells with a gap of 3e-13 mm instead of one solid. The
                // same if one of the two was a planar patch (planar_patches): there the intersection logic
                // silently gave a wrong union for a prism 4e-16 mm off the front face of a block.
                const bool was_patch=(a.i<converted[a.s].size() && converted[a.s][a.i]) || (b.i<converted[b.s].size() && converted[b.s][b.i]);
                if (!exact_together) {
                    char b[200];
                    std::snprintf(b,sizeof b,"nearly coincident planar faces (%.1e mm apart: by rounding, not exactly)",
                                  std::abs(dot(nb,ca-cb)));
                    if (emergency || was_patch) throw Unsupported(b);
                    nearly_coplanar=b;
                    continue;
                }
            }
        }
        if (trace) std::fprintf(stderr,"boolean: coincident pair %zu %zu: face %d %d, exact %d, opposite %d, b_in_a %d, a_in_b %d\n",
                                i,j-nA,int(a.o.face),int(b.o.face),int(exact_together),int(opposite),int(b_in_a),int(a_in_b));
        // The general path for two planar faces that coincide exactly: intersection, difference facing each
        // other, or a union or difference in which neither contains the other.
        if (exact_together && (kind=='*' || (kind=='-' && opposite) || (!b_in_a && !a_in_b))) {
            couple(i,j,1,!opposite);
            continue;
        }
        require(kind=='+' ? opposite : true,"coincident planar faces with the same normal");
        if (kind=='*' || (kind=='-' && opposite)) throw Unsupported("coincident planar faces in difference or intersection");
        auto reversed=[&](std::vector<int> l) {
            if (opposite) return l;
            std::reverse(l.begin(),l.end());
            for (int& id:l) id=-id;
            return l;
        };
        // The loops of the inner face become holes in the outer one: that must be a planar face.
        if (b_in_a && !a.o.face) throw Unsupported("coincident face in a planar patch");
        if (a_in_b && !b.o.face) throw Unsupported("coincident face in a planar patch");
        if (b_in_a) { away[j]=1; for (auto& l:b.loops) extra[i].push_back({1,reversed(l)}); }
        else if (a_in_b) { away[i]=1; for (auto& l:a.loops) extra[j].push_back({0,reversed(l)}); }
        else throw Unsupported("partly coincident planar faces");
    }

    // Coincident curved faces: on the same surface (the same analytic surface, exact: same_surface_geometry, or
    // the same patch). Like the planar ones in the general case: every face is split along the edge of its
    // partners; in the overlap only the piece of A stays (by the operation and the sense), the piece of B
    // drops; the rest follows the winding number. A face can have several partners (the seams of both lie
    // elsewhere). Such a pair gets no intersection line (the surfaces touch everywhere).
    std::vector<std::vector<std::size_t>> lateral(vl.size());
    std::map<std::pair<std::size_t,std::size_t>,char> lateral_sense; // (i, j), i in A: 1 same sense, 0 opposite
    for (std::size_t i=0;i<nA;++i) for (std::size_t j:candidates[i]) {
        if (vl[i].o.face || vl[j].o.face || away[i] || away[j] || !overlap(vl[i],vl[j],1e-9*scale)) continue;
        const Field& vi=source[vl[i].s]->fields[vl[i].i];
        const Field& vj=source[vl[j].s]->fields[vl[j].i];
        char sense=-1;
        if (vi.analytic && vj.analytic) {
            if (same_surface_geometry(*vi.analytic,*vj.analytic)) sense=vi.analytic->sense==vj.analytic->sense;
        } else if (!vi.analytic && !vj.analytic && same_patch(vi.patch,vj.patch)) sense=vi.around==vj.around;
        if (sense<0) continue;
        lateral[i].push_back(j); lateral[j].push_back(i);
        lateral_sense[{i,j}]=sense;
        if (trace) std::fprintf(stderr,"boolean: coincident patches %zu %zu, same sense %d\n",i,j-nA,int(sense));
    }
    // Edge points: edges of one shell on the faces of the other.
    std::map<std::pair<int,int>,std::vector<double>> clip_on;
    // Intersection points of an edge with a face: every edge borders two faces, compute once.
    std::map<std::tuple<int,int,std::size_t>,std::vector<Hit>> hits;
    const double ample=1e-6*scale;  // margin for the boxes of the pieces of a patch
    // Coincident planar faces with the same normal in a union (partly overlapping, or one inside the other):
    // the face of A stays whole, that of B is split along the edge of A's and loses the part inside it, so the
    // shared piece stays once. Both edges are clipped where they cross. A face of the other shell that lies
    // entirely on one side of the shared plane only touches it (along the edge): that pair is not intersected.
    std::set<std::pair<std::size_t,std::size_t>> touches_only;
    auto one_flank=[&](const Vl& x,P c,P n) {
        double lo=1e300,hi=-1e300;
        const Solid& g=*source[x.s];
        const Field& v=g.fields[x.i];
        auto take=[&](P p) { const double d=dot(p-c,n); lo=std::min(lo,d); hi=std::max(hi,d); };
        // The edge (poles of the edge curves) and the patch: for a full patch its poles, for a trimmed patch
        // (larger than the face) a grid of points inside the face.
        for (auto& l:x.loops) for (int id:l) {
            const auto& k=g.edges[std::abs(id)-1].curve;
            for (double w:k.w) if (!(w>0)) return false;
            for (P p:k.p) take(p);
        }
        if (v.patch.gu && x.complete) {
            for (auto& row:v.patch.w) for (double w:row) if (!(w>0)) return false;
            for (auto& row:v.patch.p) for (P p:row) take(p);
        } else if (v.patch.gu) {
            constexpr int N=16;
            for (int a=0;a<=N;++a) for (int b=0;b<=N;++b)
                if (x.inner(double(a)/N,double(b)/N,0)) take(x.o(double(a)/N,double(b)/N).p);
        }
        return lo>=-1e-9*scale || hi<=1e-9*scale;
    };
    for (std::size_t i=0;i<nA;++i) for (std::size_t j:partners[i]) {
        const P n=cross(vl[i].o.x,vl[i].o.y),c=vl[i].o.c;
        for (std::size_t x:candidates[i]) if (x!=j && one_flank(vl[x],c,n)) touches_only.insert({i,x});
        for (std::size_t y=0;y<nA;++y)
            if (y!=i && overlap(vl[y],vl[j],1e-9*scale) && one_flank(vl[y],c,n)) touches_only.insert({y,j});
        if (trace) {
            std::fprintf(stderr,"boolean: coincident face %zu with %zu, touching pairs",i,j-nA);
            for (auto [x,y]:touches_only) std::fprintf(stderr," (%zu,%zu)",x,y-nA);
            std::fprintf(stderr,"\n");
        }
        for (auto& la:vl[i].loops) for (int ida:la) for (auto& lb:vl[j].loops) for (int idb:lb) {
            const int ra=std::abs(ida)-1,rb=std::abs(idb)-1;
            for (auto [t1,t2]:crossings(A.edges[ra].curve,B.edges[rb].curve,n,1e-9*scale)) {
                if (t1>1e-12 && t1<1-1e-12) clip_on[{0,ra}].push_back(t1);
                if (t2>1e-12 && t2<1-1e-12) clip_on[{1,rb}].push_back(t2);
            }
        }
    }
    for (auto& m:lateral_sense) {
        const std::size_t i=m.first.first,j=m.first.second;
        const Field& vi=source[vl[i].s]->fields[vl[i].i];
        for (auto& la:vl[i].loops) for (int ida:la) for (auto& lb:vl[j].loops) for (int idb:lb) {
            const int ra=std::abs(ida)-1,rb=std::abs(idb)-1;
            for (auto [t1,t2]:crossings_on(vl[i],A.edges[std::size_t(ra)].curve,B.edges[std::size_t(rb)].curve,1e-9*scale,
                                            vi.analytic && vi.analytic->kind==1)) {
                if (t1>1e-12 && t1<1-1e-12) clip_on[{0,ra}].push_back(t1);
                if (t2>1e-12 && t2<1-1e-12) clip_on[{1,rb}].push_back(t2);
            }
        }
    }
    // Does p lie in the planar face f (strictly: not on the edge), or in or on the face.
    auto in_face_q=[&](const Vl& f,Q2 q,bool strict) {
        const double tol=1e-7*f.size;
        // In or on the face: against the real edge (inner_q), not the polygon of its samples. A point on a
        // circular edge lies up to the sagitta of a chord outside that polygon: a part edge on the edge of a
        // coincident face would not count as 'on the other shell' and would pass its position on to the
        // neighboring face (a smooth bend on a tube then vanished completely from the union).
        if (!strict) return f.inner_q(q,tol);
        // Strictly inside: not within tol of the real edge (a point on a circular edge lies up to the sagitta
        // of a chord off the polygon: a coincident edge would become a chord inside the face, duplicating the
        // edge itself).
        if (f.on_edge_q(q,tol)) return false;
        return f.inner_q(q,0);
    };
    auto in_face=[&](const Vl& f,P p,bool strict) {
        double u=0,v=0;
        project(f.o,p,u,v);
        return in_face_q(f,f.q(u,v),strict);
    };
    // Like in_face for a coincident face on the same surface: only if p also lies on the surface of f (a point
    // outside the region of a patch projects onto its edge), and with a start point from the grid of the patch
    // (Newton from a corner of a spherical patch runs to the wrong side).
    auto on_partner=[&](const Vl& f,P p,bool strict) {
        double u=.5,v=.5;
        start_point(f.o,p,u,v);
        if (project(f.o,p,u,v)>1e-9*scale) return false;
        // A full patch is its whole region [0, 1]²: its edge in the chart is no polygon if a seam occurs twice
        // in the loop (a full revolution); there the polygon would degenerate.
        if (f.complete && !f.o.face) {
            const double m=strict?1e-9:-1e-9;
            return u>=m && u<=1-m && v>=m && v<=1-m;
        }
        return in_face_q(f,f.q(u,v),strict);
    };
    // Edges that lie exactly in the plane of a planar face of the other shell (shell, edge, that face): they do
    // not cross that plane but lie in it; only their end points are edge points (see the pair below).
    std::set<std::tuple<int,int,std::size_t>> in_face_rib;
    // A straight edge that touches the sphere or cylinder of the other face (decided exactly on the surfaces,
    // integers) touches that surface at one point T: for the sphere the foot of the perpendicular from the
    // center, for the cylinder the point of the line closest to the axis. There the root finder has a double
    // root: the distance grows quadratically, and a point up to sqrt(2 r 1e-11 scale) from T counts as a root.
    // A second root 6e-7 mm beside the pole of a sphere would clip the meridians close to the pole. All hits in
    // that neighborhood become T; if T lies outside the edge, the edge does not touch the surface and none
    // remains.
    auto touch_point_line=[&](const Curve& k,const Vl& f,std::vector<Hit>& tr) {
        if (tr.empty() || f.o.face || k.p.size()!=2 || k.g!=1) return;
        const Field& vf=source[f.s]->fields[f.i];
        if (!vf.analytic) return;
        const Analytic& A=*vf.analytic;
        const double a[3]={k.p[0].x,k.p[0].y,k.p[0].z},b[3]={k.p[1].x,k.p[1].y,k.p[1].z};
        const double o[3]={A.o.x,A.o.y,A.o.z},z[3]={A.z.x,A.z.y,A.z.z};
        const P d=k.p[1]-k.p[0];
        double s=0;
        if (A.kind==3 && exact::line_touches_sphere(a,b,o,A.r)) s=dot(A.o-k.p[0],d)/dot(d,d);
        else if (A.kind==1 && exact::line_touches_cylinder(a,b,o,z,A.r)) {
            const P w=k.p[0]-A.o;
            const double a11=dot(d,d),a12=dot(d,A.z),a22=dot(A.z,A.z),b1=dot(d,w),b2=dot(A.z,w);
            s=(a12*b2-a22*b1)/(a11*a22-a12*a12);
        } else return;
        P T=k.p[0]+d*s;
        const double noise=4*std::sqrt(2*A.r*1e-11*scale)+1e-9*scale;
        for (auto& x:tr) if (norm(x.p-T)>noise) return; // a hit far from T: not from the touching, nothing changed
        // A touch point in an end point of the edge is that end point (the foot as a double lies at most a
        // rounding off it).
        double t;
        if (norm(T-k.p[0])<=1e-9*scale) { T=k.p[0]; t=0; }
        else if (norm(T-k.p[1])<=1e-9*scale) { T=k.p[1]; t=1; }
        else if (s>0 && s<1) {
            const auto x=on_curve(k,T,1e-9*scale);
            if (!x) return;
            t=*x;
        } else { tr.clear(); return; }
        double u=tr.front().u,v=tr.front().v;
        project(f.o,T,u,v);
        tr.assign(1,Hit{t,u,v,T});
    };
    // An edge that touches neither the bounding box of a face nor a box of a piece of its patch does not meet it.
    auto may_meet=[&](const Curve& k,const Vl& f) {
        box_tree::Box d;
        for (P q:k.p) d.take(q);
        const double m=1e-9*scale;
        if (d.lo.x>f.hi.x+m || d.hi.x<f.lo.x-m || d.lo.y>f.hi.y+m || d.hi.y<f.lo.y-m || d.lo.z>f.hi.z+m || d.hi.z<f.lo.z-m) return false;
        return f.o.face || f.tree().touches(d,ample);
    };
    auto roots=[&](const Curve& k,const Vl& f) {
        auto r=curve_on_face(k,f,scale);
        touch_point_line(k,f,r);
        return r;
    };
    // The roots of all edges on all faces that they may meet, side by side per face: the tables that a face fills on first use are
    // then filled by one thread. An edge that fails is left out; its pair then meets the same reason in its own turn.
    auto roots_side_by_side=[&]() {
        std::vector<std::vector<std::size_t>> against(vl.size());
        std::size_t pairs=0;
        for (std::size_t i=0;i<nA;++i) for (std::size_t j:candidates[i])
            if (!away[i] && !away[j] && overlap(vl[i],vl[j],1e-9*scale)) { against[i].push_back(j); against[j].push_back(i); ++pairs; }
        if (pairs<256) return;   // too little to wake other threads for
        std::vector<std::size_t> without;
        for (std::size_t f=0;f<vl.size();++f) if (!against[f].empty() && !vl[f].o.face && !vl[f].known_tree()) without.push_back(f);
        std::vector<std::shared_ptr<const box_tree::Tree>> trees(without.size());
        threads::for_all(without.size(),[&](std::size_t k) { trees[k]=make_tree(vl[without[k]].o.l); });
        for (std::size_t k=0;k<without.size();++k) vl[without[k]].remember_tree(std::move(trees[k]));
        std::vector<std::map<std::tuple<int,int,std::size_t>,std::vector<Hit>>> found(vl.size());
        threads::for_all(vl.size(),[&](std::size_t f) {
            for (std::size_t o:against[f]) for (auto& l:vl[o].loops) for (int id:l) {
                const int r=std::abs(id)-1;
                const Curve& k=source[vl[o].s]->edges[std::size_t(r)].curve;
                if (found[f].count({vl[o].s,r,f}) || !may_meet(k,vl[f])) continue;
                try { found[f][{vl[o].s,r,f}]=roots(k,vl[f]); } catch (const std::exception&) {}
            }
        });
        for (auto& m:found) hits.merge(m);
    };
    auto edge_points=[&](std::size_t fi,std::size_t fj,std::vector<Point4>& out) {
        const Vl& rib_face=vl[fi];
        const Vl& other=vl[fj];
        const Solid& g=*source[rib_face.s];
        std::vector<int> seen;
        for (auto& l:rib_face.loops) for (int id:l) {
            const int r=std::abs(id)-1;
            if (std::find(seen.begin(),seen.end(),r)!=seen.end()) continue;
            seen.push_back(r);
            if (in_face_rib.count({rib_face.s,r,fj})) {
                const auto& k=g.edges[r].curve;
                for (P q:{k.p.front(),k.p.back()}) {
                    Point4 x{q,0,0,0,0,{}};
                    double u=.5,v=.5,su=.5,sv=.5;
                    start_point(rib_face.o,q,u,v); project(rib_face.o,q,u,v);
                    start_point(other.o,q,su,sv); project(other.o,q,su,sv);
                    if (rib_face.s==0) { x.u=u; x.v=v; x.s=su; x.r=sv; }
                    else { x.u=su; x.v=sv; x.s=u; x.r=v; }
                    out.push_back(x);
                }
                continue;
            }
            if (!may_meet(g.edges[r].curve,other)) continue;
            auto [it,created]=hits.try_emplace({rib_face.s,r,fj});
            if (created) it->second=roots(g.edges[r].curve,other);
            for (auto& t:it->second) {
                Point4 x{t.p,0,0,0,0,{}};
                double u=.5,v=.5;
                start_point(rib_face.o,t.p,u,v);
                project(rib_face.o,t.p,u,v);
                if (rib_face.s==0) { x.u=u; x.v=v; x.s=t.u; x.r=t.v; }
                else { x.u=t.u; x.v=t.v; x.s=u; x.r=v; }
                if (t.t>1e-12 && t.t<1-1e-12) clip_on[{rib_face.s,r}].push_back(t.t);
                out.push_back(x);
            }
        }
    };
    // Two cylinders of equal radius whose axes intersect, decided exactly on the analytic surfaces (equal
    // radius, axes not parallel and in one plane: exact determinants). The laterals touch at two points S- and
    // S+ (on the common perpendicular of the axes, at distance r from their intersection point) and the
    // intersection curve splits into two ellipses in the bisector planes of the axes, which cross in S- and S+
    // (Steinmetz). Marching through a touch point is impossible; the ellipses in closed form are not (rational
    // quadratic, four quarters, S- and S+ as seams).
    struct Equal { P x0,e,s[2],n[2]; Curve ellipse[2]; double r=0,noise=0; };
    auto equal_cylinders=[&](const Vl& a,const Vl& b)->std::optional<Equal> {
        const auto& va=source[a.s]->fields[a.i];
        const auto& vb=source[b.s]->fields[b.i];
        if (!va.analytic || !vb.analytic) return std::nullopt;
        const Analytic &A=*va.analytic,&B=*vb.analytic;
        if (!equal_crossing(A,B)) return std::nullopt;
        Equal g;
        g.r=A.r;
        const P z1=A.z/norm(A.z),z2=B.z/norm(B.z),w=B.o-A.o;
        const double c=dot(z1,z2);
        g.x0=A.o+z1*((dot(w,z1)-c*dot(w,z2))/(1-c*c));
        g.e=cross(z1,z2);
        const double sine=norm(g.e);
        g.e=g.e/sine;
        g.s[0]=g.x0-g.e*g.r; g.s[1]=g.x0+g.e*g.r;
        // A touch point (an edge that touches a lateral in S) is found by the root finder only to this distance
        // from S: the distance to the lateral grows quadratically there (curvature 1/r, difference sin² of the
        // axis angle), and a root is accepted up to 1e-11 scale.
        g.noise=4*std::sqrt(2*g.r*1e-11*scale)/std::max(sine,1e-3);
        const double h=std::sqrt(.5);
        for (int k=0;k<2;++k) {
            P n=z1+z2*(k?-1.:1.);
            n=n/norm(n);
            g.n[k]=n;
            P m=cross(n,g.e);
            m=m/norm(m);
            const double cm=dot(m,z1);
            const P M=m*(g.r/std::sqrt(1-cm*cm)),E=g.e*g.r;
            const P q0=g.s[0],q1=g.x0+M,q2=g.s[1],q3=g.x0-M;
            g.ellipse[k]=chain({bezier({q0,q1-E,q1},{1,h,1}),bezier({q1,q1+E,q2},{1,h,1}),
                               bezier({q2,q3+E,q3},{1,h,1}),bezier({q3,q3-E,q0},{1,h,1})});
        }
        return g;
    };
    // S- and S+ of every pair of equal cylinders, with the noise of the roots
    std::vector<std::pair<P,double>> touch_points;
    for (std::size_t i=0;i<nA;++i) for (std::size_t j:candidates[i])
        if (auto g=equal_cylinders(vl[i],vl[j])) for (P q:g->s) {
            bool al=false;
            for (auto& [x,r]:touch_points) al=al || (x.x==q.x && x.y==q.y && x.z==q.z);
            if (!al) touch_points.push_back({q,g->noise});
        }
    std::vector<Line> lines;
    // An edge of one face that lies exactly in the plane of a planar face of the other shell (decided exactly:
    // every pole in the plane through three vertices, orient3d). If that face also lies entirely on one side of
    // that plane (all poles, exact), both faces touch only along those edges: the piece of the edge inside the
    // planar face is a chord of that face, the edge itself is clipped where it crosses the edge of the planar
    // face (straight pieces exactly with orient2d), and there is no marching (an intersection line along the
    // edge of a face leaves that face at every step). A part edge in the planar face lies on the other shell:
    // no neighbor across it in the classification.
    struct Three { std::array<double,3> a{},b{},c{}; bool ok=false; int axis=0; };
    std::map<std::size_t,Three> three_of;
    auto three=[&](std::size_t gi)->const Three& {
        auto [it,created]=three_of.try_emplace(gi);
        if (!created) return it->second;
        Three& d=it->second;
        const Solid& g=*source[vl[gi].s];
        // A face with its exact surface (point o, axes x and z x y): three points on the surface itself. The
        // edges are computed and can be rounded (an edge in y = 730 at 730.00000000000023).
        const Field& vd=g.fields[vl[gi].i];
        if (vd.analytic && vd.analytic->kind==0 && axes_exact(*vd.analytic)) {
            const auto& a=*vd.analytic;
            const P b=a.o+a.x,c=a.o+cross(a.z,a.x);
            const P n=cross(b-a.o,c-a.o);
            if (norm(n)>0) {
                d.a={a.o.x,a.o.y,a.o.z}; d.b={b.x,b.y,b.z}; d.c={c.x,c.y,c.z};
                d.axis=std::abs(n.x)>=std::abs(n.y) && std::abs(n.x)>=std::abs(n.z)?0:std::abs(n.y)>=std::abs(n.z)?1:2;
                d.ok=true;
                return d;
            }
        }
        std::vector<P> q;
        for (auto& l:vl[gi].loops) for (int id:l) for (P x:g.edges[std::size_t(std::abs(id)-1)].curve.p) q.push_back(x);
        if (q.size()<3) return d;
        std::size_t b=0,c=0;
        double lb=0,lc=0;
        for (std::size_t k=1;k<q.size();++k) if (norm(q[k]-q[0])>lb) { lb=norm(q[k]-q[0]); b=k; }
        for (std::size_t k=1;k<q.size();++k) if (norm(cross(q[b]-q[0],q[k]-q[0]))>lc) { lc=norm(cross(q[b]-q[0],q[k]-q[0])); c=k; }
        if (!(lc>0)) return d;
        d.a={q[0].x,q[0].y,q[0].z}; d.b={q[b].x,q[b].y,q[b].z}; d.c={q[c].x,q[c].y,q[c].z};
        const P n=cross(q[b]-q[0],q[c]-q[0]);
        d.axis=std::abs(n.x)>=std::abs(n.y) && std::abs(n.x)>=std::abs(n.z)?0:std::abs(n.y)>=std::abs(n.z)?1:2;
        d.ok=true;
        return d;
    };
    auto side_of=[](const Three& d,P q) { const double x[3]={q.x,q.y,q.z}; return exact::orient3d(d.a.data(),d.b.data(),d.c.data(),x); };
    // Does face f lie (exactly) entirely on one side of plane d (at most touching)? 1 or -1; 2: in the plane;
    // 0: on both sides or undecidable. A cylinder lateral that touches the plane (axis parallel at distance r,
    // exact), otherwise the poles of the surface (or of the edge for a planar face; positive weights).
    auto flank=[&](std::size_t f,const Three& d)->int {
        const Vl& F=vl[f];
        const Solid& gf=*source[F.s];
        const Field& v=gf.fields[F.i];
        if (v.analytic && v.analytic->kind==1) {
            const auto& a=*v.analytic;
            const double o[3]={a.o.x,a.o.y,a.o.z},z[3]={a.z.x,a.z.y,a.z.z};
            if (const int r=exact::cylinder_touches_face(d.a.data(),d.b.data(),d.c.data(),o,z,a.r)) return r;
        }
        // A sphere or torus that touches the plane exactly lies on one side as a whole, the side of its center.
        if (v.analytic && (v.analytic->kind==3 || v.analytic->kind==4)) {
            const auto& a=*v.analytic;
            const double o[3]={a.o.x,a.o.y,a.o.z},z[3]={a.z.x,a.z.y,a.z.z};
            if (a.kind==3?exact::sphere_touches_face(d.a.data(),d.b.data(),d.c.data(),o,a.r)
                         :exact::torus_touches_face(d.a.data(),d.b.data(),d.c.data(),o,z,a.r)) return side_of(d,a.o);
        }
        int upper=0,lower=0;
        bool positive=true;
        auto take=[&](P q) { const int z=side_of(d,q); upper+=z>0; lower+=z<0; };
        // A cylinder or cone face with its axis perpendicular to the plane (exact): the height is linear along
        // every ruling, the face reaches its extremes on its edge. Then take the edge, not the patch (which
        // extends a margin beyond the face).
        bool along_axis=false;
        if (v.analytic && (v.analytic->kind==1 || v.analytic->kind==2)) {
            const auto& a=*v.analytic;
            const double z[3]={a.z.x,a.z.y,a.z.z};
            // Exact: the axis is perpendicular to the plane if it is perpendicular to two directions in the
            // plane.
            along_axis=exact::perpendicular(z,d.a.data(),d.b.data()) && exact::perpendicular(z,d.a.data(),d.c.data());
        }
        // A cylinder face whose edge lies on one side of the plane: the part of the (unbounded) cylinder on the
        // other side is connected and unbounded, the face bounded, and the edge does not enter it; so the face
        // lies entirely outside it. Likewise a face that touches the plane only along a seam (a ruling).
        if (v.patch.gu && !along_axis && v.analytic && v.analytic->kind==1) {
            int rb=0,ro=0;
            bool pos=true;
            for (auto& l:F.loops) for (int id:l) {
                const auto& k=gf.edges[std::size_t(std::abs(id)-1)].curve;
                for (P q:k.p) { const int z=side_of(d,q); rb+=z>0; ro+=z<0; }
                for (double w:k.w) pos=pos && w>0;
            }
            if (pos && (rb>0)!=(ro>0)) return rb>0?1:-1;
        }
        // A sphere face whose edge (poles of the edge curves, positive weights) lies on one side of the plane
        // and with an edge entirely in the plane (the end arc of a fillet on the face of its end strip). The
        // open cap on the other side is connected and the edge does not enter it: it lies entirely in the
        // sphere face or entirely outside. It lies outside if the sphere face next to that edge runs to the
        // side of the boundary (the face lies left of its edge about the outward normal). The patch itself
        // extends a margin beyond the face and decides nothing.
        if (v.patch.gu && !along_axis && v.analytic && v.analytic->kind==3) {
            int rb=0,ro=0;
            bool pos=true;
            int in=0;
            for (auto& l:F.loops) for (int id:l) {
                const auto& k=gf.edges[std::size_t(std::abs(id)-1)].curve;
                bool all_zero=true;
                for (P q:k.p) { const int z=side_of(d,q); rb+=z>0; ro+=z<0; all_zero=all_zero && z==0; }
                for (double w:k.w) pos=pos && w>0;
                if (all_zero && !in) in=id;
            }
            if (pos && in && (rb>0)!=(ro>0)) {
                // Exact: the edge is an arc of the intersection circle of the plane with the sphere; next to it
                // the sphere face runs (left of the edge about the outward normal nb) in direction nb x t. With
                // t = k n x (q - o) (the tangent to the circle, n the normal of the plane) n.(nb x t) = sense k
                // |n x (q - o)|²: the sign is the sense of the sphere face times the turning sense of the arc
                // about n, and that follows from the first three poles (positive weights, an arc of a circle:
                // the polygon turns along).
                const auto& a=*v.analytic;
                const Curve e=in>0?gf.edges[std::size_t(in-1)].curve:nurbs::times(gf.edges[std::size_t(-in-1)].curve);
                if (e.g==2 && e.p.size()>=3) {
                    const double q0[3]={e.p[0].x,e.p[0].y,e.p[0].z},q1[3]={e.p[1].x,e.p[1].y,e.p[1].z},
                                 q2[3]={e.p[2].x,e.p[2].y,e.p[2].z};
                    const int z=exact::rotation_sense(d.a.data(),d.b.data(),d.c.data(),q0,q1,q2)*(a.sense?1:-1);
                    if (z!=0) return (z>0)==(rb>0)?(rb>0?1:-1):0;
                }
            }
        }
        if (v.patch.gu && !along_axis) {
            for (auto& row:v.patch.p) for (P q:row) take(q);
            for (auto& row:v.patch.w) for (double w:row) positive=positive && w>0;
        } else for (auto& l:F.loops) for (int id:l) {
            const auto& k=gf.edges[std::size_t(std::abs(id)-1)].curve;
            for (P q:k.p) take(q);
            for (double w:k.w) positive=positive && w>0;
        }
        if (!positive || (upper && lower)) return 0;
        return upper?1:lower?-1:2;
    };
    // The other face (index in vl) at edge r of face f.
    auto neighbor=[&](std::size_t f,int r)->std::optional<std::size_t> {
        const Solid& g=*source[vl[f].s];
        for (std::size_t k=0;k<g.fields.size();++k) if (k!=vl[f].i)
            for (auto& l:g.fields[k].loops) for (int id:l) if (std::abs(id)-1==r) return (vl[f].s?nA:0)+k;
        return std::nullopt;
    };
    // A cylinder lateral that touches the plane of a planar face (axis parallel to the plane at distance
    // exactly r: cylinder_touches_face) does not intersect that plane: they touch along one ruling. Such a pair
    // gets no intersection line (the position is the same on both sides of the tangent line). An edge of the
    // planar face that crosses the tangent line touches the lateral there: the point follows exactly in the
    // plane (two curves in one plane cross transversally); in space the root finder finds it only up to the
    // noise of a double zero, and those roots become that point.
    std::set<std::pair<std::size_t,std::size_t>> touches_face;
    for (std::size_t i=0;i<nA;++i) for (std::size_t j:candidates[i]) for (int z=0;z<2;++z) {
        const std::size_t gi=z?j:i,fi=z?i:j;
        if (!vl[gi].o.face || away[gi] || away[fi] || !overlap(vl[gi],vl[fi],1e-9*scale)) continue;
        const Field& v=source[vl[fi].s]->fields[vl[fi].i];
        if (!v.analytic || v.analytic->kind!=1) continue;
        const Three& d=three(gi);
        if (!d.ok) continue;
        const auto& a=*v.analytic;
        const double o[3]={a.o.x,a.o.y,a.o.z},zz[3]={a.z.x,a.z.y,a.z.z};
        const int touches=exact::cylinder_touches_face(d.a.data(),d.b.data(),d.c.data(),o,zz,a.r);
        if (trace && !touches) std::fprintf(stderr,"boolean: lateral %zu and face %zu: o (%.17g,%.17g,%.17g) z (%.17g,%.17g,%.17g) r %.17g; plane (%.17g,%.17g,%.17g) (%.17g,%.17g,%.17g) (%.17g,%.17g,%.17g)\n",
                                          fi,gi,o[0],o[1],o[2],zz[0],zz[1],zz[2],a.r,d.a[0],d.a[1],d.a[2],d.b[0],d.b[1],d.b[2],d.c[0],d.c[1],d.c[2]);
        if (!touches) continue;
        touches_face.insert({i,j});
        const P A{d.a[0],d.a[1],d.a[2]},B{d.b[0],d.b[1],d.b[2]},C{d.c[0],d.c[1],d.c[2]};
        P n=cross(B-A,C-A);
        n=n/norm(n);
        const P axis=a.z/norm(a.z),foot=a.o-n*dot(a.o-A,n);
        const Curve line=nurbs::line(foot-axis*(2*scale),foot+axis*(2*scale));
        const Solid& gg=*source[vl[gi].s];
        for (auto& lg:vl[gi].loops) for (int idg:lg) {
            const Curve& kg=gg.edges[std::size_t(std::abs(idg)-1)].curve;
            for (auto [t1,t2]:crossings(line,kg,n,1e-9*scale)) {
                const P q=kg(t2);
                auto [x,dg]=kg.touch(t2);
                const double sine=norm(cross(axis,dg))/std::max(1e-300,norm(dg));
                const double noise=4*std::sqrt(2*a.r*1e-11*scale)/std::max(sine,1e-3);
                bool al=false;
                for (auto& [y,r]:touch_points) al=al || norm(y-q)<=r;
                if (!al) touch_points.push_back({q,noise});
                if (trace) std::fprintf(stderr,"boolean: lateral %zu touches face %zu; edge touches the lateral at (%.17g,%.17g,%.17g)\n",fi,gi,q.x,q.y,q.z);
            }
        }
    }
    // Other pairs of analytic surfaces that touch exactly without intersecting (sphere and plane, torus and
    // plane, two spheres, sphere and cylinder, two cylinders, torus and cylinder or sphere on the same axis):
    // no intersection line either. The position is the same on both sides of the touch point or touch curve;
    // the faces are classified like any face without an intersection line.
    for (std::size_t i=0;i<nA;++i) for (std::size_t j:candidates[i]) {
        if (touches_face.count({i,j}) || away[i] || away[j] || !overlap(vl[i],vl[j],1e-9*scale)) continue;
        const Field& vi=source[vl[i].s]->fields[vl[i].i];
        const Field& vj=source[vl[j].s]->fields[vl[j].i];
        auto surface=[&](std::size_t f,const Field& v)->int {
            if (vl[f].o.face) return three(f).ok?0:-1;
            return v.analytic?v.analytic->kind:-1;
        };
        const int si=surface(i,vi),sj=surface(j,vj);
        if (si<0 || sj<0 || (si==0 && sj==0)) continue;
        auto three_d=[](const std::array<double,3>& x){ return x.data(); };
        auto touching=[&](std::size_t f,const Field& v,int sf,std::size_t h,const Field& w,int sh)->bool {
            if (sf==0) {
                const Three& d=three(f);
                const auto& b=*w.analytic;
                const double o[3]={b.o.x,b.o.y,b.o.z},z[3]={b.z.x,b.z.y,b.z.z};
                if (sh==3) return exact::sphere_touches_face(three_d(d.a),three_d(d.b),three_d(d.c),o,b.r);
                if (sh==4) return exact::torus_touches_face(three_d(d.a),three_d(d.b),three_d(d.c),o,z,b.r);
                return false;
            }
            if (sh==0 || !v.analytic || !w.analytic) return false;
            const auto& a=*v.analytic;
            const auto& b=*w.analytic;
            const double oa[3]={a.o.x,a.o.y,a.o.z},za[3]={a.z.x,a.z.y,a.z.z};
            const double ob[3]={b.o.x,b.o.y,b.o.z},zb[3]={b.z.x,b.z.y,b.z.z};
            if (sf==3 && sh==3) return exact::spheres_touch(oa,a.r,ob,b.r);
            if (sf==3 && sh==1) return exact::sphere_touches_cylinder(oa,a.r,ob,zb,b.r);
            if (sf==1 && sh==1) return exact::cylinders_touch(oa,za,a.r,ob,zb,b.r);
            if (sf==4 && sh==1) return exact::torus_touches_cylinder(oa,za,a.k,a.r,ob,zb,b.r);
            if (sf==4 && sh==3) return exact::torus_touches_sphere(oa,za,a.k,a.r,ob,b.r);
            return false;
        };
        // A cylinder and a torus with the same axis and the radius of the center circle intersect only in the
        // top and bottom circle of the tube (height -r and r). If the edge of the cylinder face (poles,
        // positive weights) lies between those heights, the face touches those circles at most on its edge (the
        // height is linear on the cylinder, its extremes lie on the edge): no intersection line. Such is a
        // strip of a sweep along a circular edge against the torus about that edge.
        auto along_edge=[&](std::size_t f,const Field& v,int sf,const Field& w,int sh)->bool {
            if (sf!=1 || sh!=4) return false;
            const auto& a=*v.analytic;
            const auto& b=*w.analytic;
            const double oa[3]={a.o.x,a.o.y,a.o.z},za[3]={a.z.x,a.z.y,a.z.z};
            const double ob[3]={b.o.x,b.o.y,b.o.z},zb[3]={b.z.x,b.z.y,b.z.z};
            if (!exact::torus_cylinder_middle_circle(ob,zb,b.k,oa,za,a.r)) return false;
            // For a spindle torus with 2R <= r the cylinder also cuts the inner branch (distance to the axis
            // -(R + r cos v)), at height sqrt(r^2 - 4R^2). A torus face on the outer branch (a cap up to the
            // apex) does not touch it. The branch of the face: the exact sign of |p - o|² + R² - r² at a point
            // p of the patch (exact::torus_branch: 2 R rho on the outer branch, -2 R rho on the inner one).
            if (!(2*b.k>b.r)) {
                if (!w.patch.gu || !(b.k>0)) return false;
                const P q=w.patch(.5,.5).p;
                const double qq[3]={q.x,q.y,q.z};
                if (exact::torus_branch(qq,ob,b.k,b.r)<=0) return false;
            }
            const Solid& g=*source[vl[f].s];
            for (auto& l:vl[f].loops) for (int id:l) {
                const auto& k=g.edges[std::size_t(std::abs(id)-1)].curve;
                for (double x:k.w) if (!(x>0)) return false;
                for (P q:k.p) {
                    const double qq[3]={q.x,q.y,q.z};
                    if (exact::height_min(qq,ob,zb,b.r)>0 || exact::height_min(qq,ob,zb,-b.r)<0) return false;
                }
            }
            return true;
        };
        const bool edge=along_edge(i,vi,si,vj,sj) || along_edge(j,vj,sj,vi,si);
        if (!edge && !touching(i,vi,si,j,vj,sj) && !touching(j,vj,sj,i,vi,si)) continue;
        touches_face.insert({i,j});
        if (trace) std::fprintf(stderr,"boolean: faces %zu and %zu %s (surfaces %d and %d), no intersection line\n",
                                i,j-nA,edge?"intersect only on the edge of the cylinder face":"touch exactly",si,sj);
    }
    // On which side of the plane d of a planar face does face f leave its edge r, which lies in that plane? 1 or -1; 2: the
    // face lies in the plane; 0: the edge is no edge of f. A face that lies on one side as a whole: exact (flank). Another
    // one crosses the plane elsewhere, and only its direction at the edge counts: into the face, square to the edge
    // (outward normal x edge direction, the face lies left of its edges). Where it leaves the plane at an angle too small
    // to read its sign from the computed normal the side is not decided (undecided).
    constexpr int undecided=3;
    auto side_at_edge=[&](std::size_t f,int r,const Three& d)->int {
        if (const int whole=flank(f,d)) return whole;
        const Vl& F=vl[f];
        int sense=0;
        for (auto& l:F.loops) for (int id:l) if (std::abs(id)-1==r) sense=id>0?1:-1;
        if (!sense) return 0;
        const P a{d.a[0],d.a[1],d.a[2]},b{d.b[0],d.b[1],d.b[2]},c{d.c[0],d.c[1],d.c[2]};
        const P n=cross(b-a,c-a);
        const auto [x,dx]=source[F.s]->edges[std::size_t(r)].curve.touch(.5);
        double u=.5,v=.5;
        start_point(F.o,x,u,v);
        project(F.o,x,u,v);
        const auto J=F.o(u,v);
        const P into=cross(cross(J.du,J.dv)*(F.around?-1.:1.),dx*double(sense));
        const double height=dot(into,n)/(norm(into)*norm(n));
        if (!(std::abs(height)>1e-6)) return undecided;
        return height>0?1:-1; // the sign of orient3d: along (b - a) x (c - a)
    };
    std::set<std::tuple<std::size_t,int,int>> edge_done;
    std::vector<std::tuple<int,int,std::size_t>> edge_in;  // (shell, edge, face): part edges in that face
    auto edge_in_face=[&](std::size_t gi,std::size_t fi)->bool {
        const Vl& G=vl[gi];
        const Vl& F=vl[fi];
        if (!G.o.face) return false;
        const Three& d=three(gi);
        if (!d.ok) return false;
        const Solid& gf=*source[F.s];
        std::vector<int> edges;
        for (auto& l:F.loops) for (int id:l) {
            const int r=std::abs(id)-1;
            if (std::find(edges.begin(),edges.end(),r)!=edges.end()) continue;
            const auto& k=gf.edges[std::size_t(r)].curve;
            bool in=true;
            for (P q:k.p) in=in && side_of(d,q)==0;
            for (double w:k.w) in=in && w>0;
            if (in) edges.push_back(r);
        }
        if (edges.empty()) return false;
        // A face that also crosses the plane elsewhere gets its chords along these edges too, each with its own side; the
        // rest of its section with the plane still has to be found (false).
        const int whole=flank(fi,d);
        if (whole==2) return false;
        const Solid& gg=*source[G.s];
        const int ax=(d.axis+1)%3,ay=(d.axis+2)%3;
        auto two=[&](P q) { const double c[3]={q.x,q.y,q.z}; return std::array<double,2>{c[ax],c[ay]}; };
        const P nG=cross(G.o.x,G.o.y);
        const P d0{d.a[0],d.a[1],d.a[2]},d1{d.b[0],d.b[1],d.b[2]},d2{d.c[0],d.c[1],d.c[2]};
        const int outward=dot(nG,cross(d1-d0,d2-d0))>0?1:-1;
        for (int r:edges) {
            if (!edge_done.insert({gi,F.s,r}).second) continue;
            // If the two faces at the edge lie on the same side, the solid touches the plane only along the
            // edge: no chord, and the position simply carries across the edge (both sides are equal).
            const auto b=neighbor(fi,r);
            const int kF=side_at_edge(fi,r,d),kB=b?side_at_edge(*b,r,d):0;
            // A union of faces in one plane with the same normal keeps the face of A whole and removes the piece of B. Where
            // B goes from that plane to the outside, its solid lies on the rest of the face of A: cut A there as well.
            const bool covers=kB==2 && G.s==0 && !partners[gi].empty() && !general[gi] && kF==outward;
            const bool open=kF==undecided || kB==undecided;
            if (kB!=-kF && !covers && !open) continue;
            const Curve& k=gf.edges[std::size_t(r)].curve;
            const bool straight=k.p.size()==2;
            std::vector<double> ts{0,1};
            std::vector<std::pair<int,double>> cuts; // (edge of G, parameter)
            for (auto& l:G.loops) for (int idg:l) {
                const int rg=std::abs(idg)-1;
                const Curve& kg=gg.edges[std::size_t(rg)].curve;
                if (straight && kg.p.size()==2) {
                    const auto a=two(k.p[0]),b=two(k.p[1]),c=two(kg.p[0]),e=two(kg.p[1]);
                    const int o1=exact::orient2d(a.data(),b.data(),c.data()),o2=exact::orient2d(a.data(),b.data(),e.data());
                    const int o3=exact::orient2d(c.data(),e.data(),a.data()),o4=exact::orient2d(c.data(),e.data(),b.data());
                    // Parameter of q on the piece p0 p1 (q lies on it).
                    auto par=[](const std::array<double,2>& p0,const std::array<double,2>& p1,const std::array<double,2>& q) {
                        const double dx=p1[0]-p0[0],dy=p1[1]-p0[1];
                        return ((q[0]-p0[0])*dx+(q[1]-p0[1])*dy)/(dx*dx+dy*dy);
                    };
                    // Does q (on the surface of p0 p1) lie strictly between p0 and p1? Exact on the
                    // coordinates.
                    auto between=[](const std::array<double,2>& p0,const std::array<double,2>& p1,const std::array<double,2>& q) {
                        const int i=p0[0]!=p1[0]?0:1;
                        return (p0[i]<q[i] && q[i]<p1[i]) || (p1[i]<q[i] && q[i]<p0[i]);
                    };
                    if (o1*o2<0 && o3*o4<0) {
                        const double ux=b[0]-a[0],uy=b[1]-a[1],vx=e[0]-c[0],vy=e[1]-c[1];
                        const double den=ux*vy-uy*vx;
                        const double t=((c[0]-a[0])*vy-(c[1]-a[1])*vx)/den,t2=((c[0]-a[0])*uy-(c[1]-a[1])*ux)/den;
                        ts.push_back(std::clamp(t,0.,1.));
                        cuts.push_back({rg,std::clamp(t2,0.,1.)});
                        continue;
                    }
                    if (o1==0 && between(a,b,c)) ts.push_back(par(a,b,c));
                    if (o2==0 && between(a,b,e)) ts.push_back(par(a,b,e));
                    if (o3==0 && between(c,e,a)) cuts.push_back({rg,par(c,e,a)});
                    if (o4==0 && between(c,e,b)) cuts.push_back({rg,par(c,e,b)});
                } else for (auto [t1,t2]:crossings(k,kg,nG,1e-9*scale)) {
                    ts.push_back(t1);
                    if (t2>1e-12 && t2<1-1e-12) cuts.push_back({rg,t2});
                }
            }
            std::stable_sort(ts.begin(),ts.end());
            ts.erase(std::unique(ts.begin(),ts.end()),ts.end());
            if (open) { // the side counts only where the edge runs through the inside of G
                for (std::size_t m=1;m<ts.size();++m) if (in_face(G,k((ts[m-1]+ts[m])/2),true))
                    throw Unsupported("a face leaves the plane of a face of the other solid along its own edge, tangent to it");
                continue;
            }
            edge_in.push_back({F.s,r,gi});
            for (auto [rg,t]:cuts) clip_on[{G.s,rg}].push_back(t);
            for (double t:ts) if (t>0 && t<1) clip_on[{F.s,r}].push_back(t);
            for (std::size_t m=1;m<ts.size();++m) {
                const double t0=ts[m-1],t1=ts[m];
                if (!in_face(G,k((t0+t1)/2),true)) continue;
                Curve piece=k;
                if (t1<1) piece=clip(piece,t1).first;
                if (t0>0) piece=clip(piece,t0/t1).second;
                piece.p.front()=t0>0?k(t0):k.p.front();
                piece.p.back()=t1<1?k(t1):k.p.back();
                Line ln;
                ln.fa=gi; ln.fb=fi; ln.single=true; ln.k=piece;
                const int n=std::max(8,8*cells(piece));
                double u=.5,v=.5,su=.5,sv=.5;
                for (int q=0;q<=n;++q) {
                    const double t=double(q)/n;
                    auto [x,dx]=piece.touch(t);
                    if (q==0) { x=piece.p.front(); start_point(G.o,x,u,v); start_point(F.o,x,su,sv); }
                    if (q==n) x=piece.p.back();
                    project(G.o,x,u,v);
                    project(F.o,x,su,sv);
                    const double l=norm(dx);
                    ln.p.push_back({x,u,v,su,sv,l>0?dx/l:dx});
                }
                ln.va=knots.id(ln.p.front().p);
                ln.vb=knots.id(ln.p.back().p);
                lines.push_back(std::move(ln));
            }
        }
        if (environment_set("WKERN_ROUND_TRACE"))
            std::fprintf(stderr,"boolean: %zu edges of face %zu in the plane of face %zu, %s\n",edges.size(),fi,gi,
                         whole?"nothing else in common":"and it crosses the plane elsewhere");
        return whole!=0;
    };
    // A planar face G with a loop of which every edge is also an edge of a face on the same surface as F (a cylinder, cone or
    // sphere, exact: same_surface_geometry): the plane cuts the surface in one closed conic at most, so that loop is all they
    // share, and it already lies as a chord in F (the edge of its coincident partners). No second intersection line over it.
    // Is edge r (from 1) of G also an edge of another face of its shell, on the same surface as F?
    auto shared_with_partner=[&](std::size_t fi,std::size_t gi,int r) {
        const Analytic& f=*source[vl[fi].s]->fields[vl[fi].i].analytic;
        const Solid& gg=*source[vl[gi].s];
        for (std::size_t k=0;k<gg.fields.size();++k) {
            const Field& w=gg.fields[k];
            if (k==vl[gi].i || !w.analytic || !same_surface_geometry(f,*w.analytic)) continue;
            for (auto& l:w.loops) for (int q:l) if (std::abs(q)==r) return true;
        }
        return false;
    };
    // Or some edges of G are such edges and the rest of its boundary lies strictly on the side of the surface to which G lies
    // along them (a window wall that ends on the surface). Another meeting would have to leave G through its boundary, or run on
    // from the end of a shared edge into G, on the far side of the next edge of G; neither is possible. A plane cuts a quadric in
    // no closed curve beside the one that holds the shared edge.
    auto edge_on_partners=[&](std::size_t fi,std::size_t gi) {
        if (!vl[gi].o.face || vl[fi].o.face || lateral[fi].empty()) return false;
        const Field& vf=source[vl[fi].s]->fields[vl[fi].i];
        if (!vf.analytic || vf.analytic->kind<1 || vf.analytic->kind>3) return false;
        const Solid& gg=*source[vl[gi].s];
        const Field& G=gg.fields[vl[gi].i];
        const Analytic& f=*vf.analytic;
        std::vector<char> shared;
        std::set<Id> ends;
        int side=0;
        for (auto& l:G.loops) {
            bool whole=true;
            for (int id:l) {
                const auto& e=gg.edges[std::size_t(std::abs(id)-1)];
                shared.push_back(shared_with_partner(fi,gi,std::abs(id)));
                if (!shared.back()) { whole=false; continue; }
                ends.insert(e.a); ends.insert(e.b);
                auto [p,t]=e.curve.touch(.5);
                const P inward=cross(G.n,id>0?t:t*-1.),z=f.z/norm(f.z);
                P m=p-f.o; // the gradient of the quadric
                if (f.kind!=3) m=m-z*(dot(m,z)+(f.kind==2?f.k*(f.r+f.k*dot(m,z)):0));
                const double c=dot(inward,m)/(norm(inward)*norm(m));
                const int here=c>1e-6?1:c<-1e-6?-1:0;
                if (!here || (side && here!=side)) side=2; else side=here;
            }
            if (whole) return true;
        }
        if (ends.empty() || side==2) return false;
        std::size_t place=0;
        for (auto& l:G.loops) for (int id:l) if (!shared[place++]) {
            const auto& e=gg.edges[std::size_t(std::abs(id)-1)];
            if (side_of_surface(f,e.curve,ends.count(e.a)>0,ends.count(e.b)>0,1e-9*scale)!=side) return false;
        }
        return true;
    };
    // The same for two curved faces about one axis (exact): they meet in parallels only (coaxial_meets), and each of those lies
    // outside one of the faces or is an edge of one of them that it shares with a partner of the other.
    auto coaxial_on_partners=[&](std::size_t i,std::size_t j) {
        if (vl[i].o.face || vl[j].o.face || (lateral[i].empty() && lateral[j].empty())) return false;
        const Field &vi=source[vl[i].s]->fields[vl[i].i],&vj=source[vl[j].s]->fields[vl[j].i];
        if (!vi.analytic || !vj.analytic) return false;
        const auto meets=coaxial_meets(*vi.analytic,*vj.analytic);
        if (!meets) return false;
        for (const Parallel q:*meets) {
            const auto a=place_of(*source[vl[i].s],vi,*vi.analytic,*vj.analytic,q,1e-9*scale);
            const auto b=place_of(*source[vl[j].s],vj,*vi.analytic,*vj.analytic,q,1e-9*scale);
            if (a.kind==ParallelPlace::outside || b.kind==ParallelPlace::outside) continue;
            auto covered=[&](const ParallelPlace& p,std::size_t g,std::size_t f) {
                return p.kind==ParallelPlace::boundary &&
                       std::all_of(p.edges.begin(),p.edges.end(),[&](int r) { return shared_with_partner(f,g,r); });
            };
            if (!covered(a,i,j) && !covered(b,j,i)) return false;
        }
        if (trace) std::fprintf(stderr,"boolean: pair %zu %zu about one axis: they meet in shared edges at most\n",i,j-nA);
        return true;
    };
    // Two faces on either side of a plane P (exact: flank, all poles with positive weights, or the edge for a
    // lateral with its axis perpendicular to P) do not intersect transversally: everything they share lies in
    // P, on their edge or where they touch P (a smooth connection: a bend on a straight tube along their common
    // end circle, a half sphere on a cylinder). Such a pair gets no intersection line; marching along that edge
    // is impossible (the surfaces touch there) and the loop finder finds a critical point there. P: the plane
    // of a planar face next to one of the two.
    std::map<std::pair<std::size_t,std::size_t>,int> flank_of;
    auto flank_c=[&](std::size_t f,std::size_t face)->int {
        auto [it,created]=flank_of.try_emplace({f,face},0);
        if (created) it->second=flank(f,three(face));
        return it->second;
    };
    std::map<std::size_t,std::vector<std::size_t>> planar_neighbors;
    auto neighbors=[&](std::size_t f)->const std::vector<std::size_t>& {
        auto [it,created]=planar_neighbors.try_emplace(f);
        if (!created) return it->second;
        for (auto& l:vl[f].loops) for (int id:l) if (auto b=neighbor(f,std::abs(id)-1))
            if (vl[*b].o.face && three(*b).ok && std::find(it->second.begin(),it->second.end(),*b)==it->second.end())
                it->second.push_back(*b);
        return it->second;
    };
    auto separated=[&](std::size_t i,std::size_t j) {
        if (vl[i].o.face && vl[j].o.face) return false;
        for (std::size_t f:{i,j}) for (std::size_t b:neighbors(f)) {
            const int ki=flank_c(i,b);
            if (ki!=1 && ki!=-1) continue;
            if (flank_c(j,b)==-ki) return true;
        }
        return false;
    };
    // Exact: lies face f strictly on one side of the plane d (not one point on it)? A rational patch or curve with
    // positive weights lies in the convex hull of its control points (Piegl and Tiller, The NURBS Book, 4.2), so all
    // control points strictly on one side decide it. For a cylinder or cone whose axis is perpendicular to the plane the
    // height is linear along each generator, so the boundary decides (the patch itself reaches a margin beyond the face).
    // A face 1e-9 mm from the plane is then apart from it, also where the root finder below would see a touch within its
    // margin (a grown bore whose seam lies just above the top face of a shrunk block).
    std::map<std::pair<std::size_t,std::size_t>,bool> loose_of;
    auto loose=[&](std::size_t f,std::size_t face)->bool {
        auto [it,created]=loose_of.try_emplace({f,face},false);
        if (!created) return it->second;
        const Three& d=three(face);
        if (!d.ok) return false;
        const Vl& F=vl[f];
        const Solid& gf=*source[F.s];
        const Field& v=gf.fields[F.i];
        bool along_axis=false;
        if (v.analytic && (v.analytic->kind==1 || v.analytic->kind==2)) {
            const double z[3]={v.analytic->z.x,v.analytic->z.y,v.analytic->z.z};
            along_axis=exact::perpendicular(z,d.a.data(),d.b.data()) && exact::perpendicular(z,d.a.data(),d.c.data());
        }
        int upper=0,lower=0,op=0;
        bool positive=true;
        auto take=[&](P q) { const int z=side_of(d,q); upper+=z>0; lower+=z<0; op+=z==0; };
        if (v.patch.gu && !along_axis) {
            for (auto& row:v.patch.p) for (P q:row) take(q);
            for (auto& row:v.patch.w) for (double w:row) positive=positive && w>0;
        } else for (auto& l:F.loops) for (int id:l) {
            const auto& k=gf.edges[std::size_t(std::abs(id)-1)].curve;
            for (P q:k.p) take(q);
            for (double w:k.w) positive=positive && w>0;
        }
        it->second=positive && !op && (!upper || !lower);
        return it->second;
    };
    // The sections of a curved face with a planar one in closed form (none: march): a conic, or two circles of a torus.
    auto sections_of=[&](std::size_t fi,std::size_t gi) {
        const Field& v=source[vl[fi].s]->fields[vl[fi].i];
        std::vector<Conic> out;
        if (!v.analytic) return out;
        const P c=vl[gi].o.c,n=cross(vl[gi].o.x,vl[gi].o.y);
        if (v.analytic->kind==4) {
            const Three& d=three(gi);
            const double z[3]={v.analytic->z.x,v.analytic->z.y,v.analytic->z.z};
            if (d.ok && exact::perpendicular(z,d.a.data(),d.b.data()) && exact::perpendicular(z,d.a.data(),d.c.data()))
                return torus_slices(*v.analytic,c);
        } else if (auto k=face_slice(*v.analytic,c,n)) out.push_back(*k);
        return out;
    };
    // A plane that touches a bilinear patch (degree 1 x 1, equal weights: a piece of a hyperbolic paraboloid) inside it. The height
    // above the plane is bilinear in (u, v); it is a product of (u - u0) and (v - v0), and so zero on the two rulings through the
    // touch point, if the heights of the corners satisfy h00 h11 = h10 h01 (exact, integers). Inside: opposite corners on one side,
    // the two pairs on different sides.
    struct Tangent { std::array<std::pair<P,P>,2> rulings; P touch; };
    auto tangent_rulings=[&](std::size_t fi,std::size_t gi)->std::optional<Tangent> {
        const Patch& l=vl[fi].o.l;
        if (l.gu!=1 || l.gv!=1 || l.p.size()!=2 || l.p[0].size()!=2 || !three(gi).ok) return std::nullopt;
        for (auto& row:l.w) for (double w:row) if (!(w>0) || w!=l.w[0][0]) return std::nullopt;
        const Three& d=three(gi);
        const P q[4]={l.p[0][0],l.p[1][0],l.p[0][1],l.p[1][1]};
        std::array<double,21> x{d.a[0],d.a[1],d.a[2],d.b[0],d.b[1],d.b[2],d.c[0],d.c[1],d.c[2]};
        for (std::size_t k=0;k<4;++k) { x[9+3*k]=q[k].x; x[10+3*k]=q[k].y; x[11+3*k]=q[k].z; }
        const auto g=exact::detail::integer<21>(x);
        const algebra::BigInt ux=g[3]-g[0],uy=g[4]-g[1],uz=g[5]-g[2],vx=g[6]-g[0],vy=g[7]-g[1],vz=g[8]-g[2];
        const algebra::BigInt n[3]={uy*vz-uz*vy,uz*vx-ux*vz,ux*vy-uy*vx};
        std::array<algebra::BigInt,4> h;
        for (std::size_t k=0;k<4;++k) h[k]=n[0]*(g[9+3*k]-g[0])+n[1]*(g[10+3*k]-g[1])+n[2]*(g[11+3*k]-g[2]);
        const int s=h[0].sign();
        if (!s || h[3].sign()!=s || h[1].sign()!=-s || h[2].sign()!=-s || (h[0]*h[3]-h[1]*h[2]).sign()) return std::nullopt;
        const P A{d.a[0],d.a[1],d.a[2]},m=cross(P{d.b[0],d.b[1],d.b[2]}-A,P{d.c[0],d.c[1],d.c[2]}-A);
        const double h0=dot(q[0]-A,m),u0=h0/(h0-dot(q[1]-A,m)),v0=h0/(h0-dot(q[2]-A,m));
        const P t=l(u0,v0).p,du=q[1]+(q[3]-q[1])*v0-(q[0]+(q[2]-q[0])*v0),dv=q[2]+(q[3]-q[2])*u0-(q[0]+(q[1]-q[0])*u0);
        return Tangent{{{{t,du/norm(du)},{t,dv/norm(dv)}}},t};
    };
    // Intersection lines along two straight lines (point, unit direction) that a plane and a curved face share, between the edge
    // points on them and the point in which the lines cross, if given. chord_exists: a piece through this point has its line already.
    // Nothing if an edge point lies on neither.
    auto along_rulings=[&](std::size_t i,std::size_t j,const std::array<std::pair<P,P>,2>& rulings,const std::vector<Point4>& ends,const P* crossing,auto&& chord_exists) {
        std::vector<std::pair<double,P>> op[2];
        for (auto& x:ends) {
            bool found=false;
            for (int h=0;h<2 && !found;++h) {
                const auto& [L,z]=rulings[std::size_t(h)];
                const P q=x.p-L;
                if (norm(q-z*dot(q,z))<=1e-7*scale) { op[h].push_back({dot(q,z),x.p}); found=true; }
            }
            if (!found) return false;
        }
        for (int h=0;h<2;++h) {
            auto& row=op[h];
            if (crossing) row.push_back({dot(*crossing-rulings[std::size_t(h)].first,rulings[std::size_t(h)].second),*crossing});
            std::stable_sort(row.begin(),row.end(),[](auto& p1,auto& p2){ return p1.first<p2.first; });
            for (std::size_t m=1;m<row.size();++m) {
                if (!(row[m].first>row[m-1].first)) continue;
                const P mid=(row[m-1].second+row[m].second)*.5;
                if (chord_exists(mid)) continue;
                double u=.5,v=.5,su=.5,sv=.5;
                start_point(vl[i].o,mid,u,v); project(vl[i].o,mid,u,v);
                start_point(vl[j].o,mid,su,sv); project(vl[j].o,mid,su,sv);
                if (!vl[i].inner(u,v,1e-9) || !vl[j].inner(su,sv,1e-9)) continue;
                Line ln;
                ln.fa=i; ln.fb=j; ln.k=nurbs::line(row[m-1].second,row[m].second);
                const int nn=16;
                u=v=su=sv=.5;
                for (int q=0;q<=nn;++q) {
                    auto [x,dx]=ln.k.touch(double(q)/nn);
                    if (q==0) { start_point(vl[i].o,x,u,v); start_point(vl[j].o,x,su,sv); }
                    project(vl[i].o,x,u,v);
                    project(vl[j].o,x,su,sv);
                    const double l=norm(dx);
                    ln.p.push_back({x,u,v,su,sv,l>0?dx/l:dx});
                }
                ln.va=knots.id(ln.p.front().p);
                ln.vb=knots.id(ln.p.back().p);
                lines.push_back(std::move(ln));
            }
        }
        return true;
    };
    // Time per part (only with WKERN_CLOCK).
    double t_edge=0,t_clip=0,t_mar=0;
    auto t_now=[]{ return std::chrono::steady_clock::now(); };
    auto since=[&](auto a){ return std::chrono::duration<double>(t_now()-a).count(); };
    const auto t_roots=t_now();
    if (threads::count()>1) roots_side_by_side();
    t_edge+=since(t_roots);
    for (std::size_t i=0;i<nA;++i) for (std::size_t j:candidates[i]) {
        if (away[i] || away[j] || !overlap(vl[i],vl[j],1e-9*scale)) continue;
        if (side_by_side.count({i,j})) continue;
        // A face next to a coincident face (or opposite a face with holes from the other shell) touches the
        // other face only along the edge: do not intersect. But if an edge of that face lies in the face with
        // its neighbor on the other side (a smooth connection in the plane: a bend on a tube, cut in their
        // common end circle), that edge lies on the other shell (edge_in_face): the position may not carry
        // across it to the neighboring face.
        // Only a face that stays on one side of that plane: another one goes through it somewhere else (an arch with one foot
        // on a block and the other in it), and there it is cut like any other. Skipping it gave a wrong solid silently.
        auto one_side=[&](std::size_t g,std::size_t f) { return !extra[g].empty() && (!three(g).ok || flank(f,three(g))!=0); };
        if (one_side(i,j) || one_side(j,i) || (!touches_only.empty() && touches_only.count({i,j}))) {
            if (!edge_in_face(i,j)) edge_in_face(j,i);
            continue;
        }
        if (vl[i].o.face && vl[j].o.face) {
            const P after=cross(vl[i].o.x,vl[i].o.y),nb=cross(vl[j].o.x,vl[j].o.y);
            if (norm(cross(after,nb))<1e-12) continue;
        }
        // No piece of one surface touches a piece of the other: no intersection points.
        else if (!vl[i].tree().touches(vl[j].tree(),ample)) continue;
        if (touches_face.count({i,j})) continue;
        if (lateral_sense.count({i,j})) continue;
        if (edge_on_partners(i,j) || edge_on_partners(j,i) || coaxial_on_partners(i,j)) continue;
        if (edge_in_face(i,j) || edge_in_face(j,i)) continue;
        if (separated(i,j)) {
            if (trace) std::fprintf(stderr,"boolean: pair %zu %zu on either side of a plane, no intersection line\n",i,j-nA);
            continue;
        }
        if (vl[i].o.face!=vl[j].o.face && (vl[i].o.face?loose(j,i):loose(i,j))) {
            if (trace) std::fprintf(stderr,"boolean: pair %zu %zu: strictly on one side of the plane (exact), no intersection\n",i,j-nA);
            continue;
        }
        // An edge exactly in the plane of the other (planar) face, while its own face lies on both sides
        // (otherwise edge_in_face already took the pair): it lies in the intersection line. No roots along it
        // (it touches the plane everywhere), only its end points; the marching continues from there over the
        // rest of the intersection line. The same for an edge of a planar face that it shares with a partner of the other, curved
        // face (the wall of a pocket that ends on the surface it began in): it lies on that surface and is a chord there already.
        for (int z=0;z<2;++z) {
            const std::size_t fi=z?j:i,fj=z?i:j;
            if (!vl[fj].o.face) {
                if (vl[fi].o.face && !lateral[fj].empty() && source[vl[fj].s]->fields[vl[fj].i].analytic)
                    for (auto& l:vl[fi].loops) {
                        std::vector<int> on;
                        for (int id:l) if (shared_with_partner(fj,fi,std::abs(id))) on.push_back(std::abs(id)-1);
                        // A loop wholly on the surface (the end of a part of a torus) leaves no edge to march on from.
                        if (on.size()<l.size()) for (int r:on) in_face_rib.insert({vl[fi].s,r,fj});
                    }
                continue;
            }
            const Three& d=three(fj);
            if (!d.ok) continue;
            const Solid& gf=*source[vl[fi].s];
            for (auto& l:vl[fi].loops) for (int id:l) {
                const int r=std::abs(id)-1;
                const auto& k=gf.edges[std::size_t(r)].curve;
                bool in=true;
                for (P q:k.p) in=in && side_of(d,q)==0;
                for (double w:k.w) in=in && w>0;
                if (in) in_face_rib.insert({vl[fi].s,r,fj});
            }
        }
        // The edges of one face in the other: their chords exist already (edge_in_face, or the partner), so a piece of the section
        // along one of them is not a second chord.
        std::vector<const Curve*> in_plane;
        for (std::size_t z:{i,j}) for (auto& l:vl[z].loops) for (int id:l)
            if (in_face_rib.count({vl[z].s,std::abs(id)-1,z==i?j:i})) in_plane.push_back(&source[vl[z].s]->edges[std::size_t(std::abs(id)-1)].curve);
        auto along_edge_in_plane=[&](P middle) {
            for (const Curve* k:in_plane) if (on_curve(*k,middle,1e-9*scale)) return true;
            return false;
        };
        std::vector<Point4> pt;
        auto ta=t_now();
        edge_points(i,j,pt);
        edge_points(j,i,pt);
        t_edge+=since(ta);
        // An edge point at a touch point of equal cylinders is that touch point (see equal_cylinders).
        for (auto& x:pt) for (auto& [q,noise]:touch_points) if (norm(x.p-q)<=noise) {
            x.p=q;
            double u=.5,v=.5;
            start_point(vl[i].o,q,u,v); project(vl[i].o,q,u,v); x.u=u; x.v=v;
            u=v=.5;
            start_point(vl[j].o,q,u,v); project(vl[j].o,q,u,v); x.s=u; x.r=v;
        }
        std::vector<Point4> distinct;
        for (auto& x:pt) {
            bool is_double=false;
            for (auto& y:distinct) is_double=is_double || norm(x.p-y.p)<=1e-9*scale;
            if (!is_double) distinct.push_back(x);
        }
        if (environment_set("WKERN_ROUND_TRACE")) {
            std::fprintf(stderr,"boolean: pair %zu %zu edge points %zu\n",i,j-nA,distinct.size());
            for (std::size_t f:{i,j}) std::fprintf(stderr,"   face %zu: %s box (%g,%g,%g)-(%g,%g,%g)\n",f,vl[f].o.face?"plane":"patch",
                                                    vl[f].lo.x,vl[f].lo.y,vl[f].lo.z,vl[f].hi.x,vl[f].hi.y,vl[f].hi.z);
            for (std::size_t k=0;k<distinct.size() && k<8;++k)
                std::fprintf(stderr,"   edge point (%.17g,%.17g,%.17g)\n",distinct[k].p.x,distinct[k].p.y,distinct[k].p.z);
        }
        // Closed intersection loops without an edge point (boolean/patches_loops.cpp): the surface of one face
        // implicit, the patch of the other subdivided until no loop fits inside one piece; the crossings with
        // the bounds of the pieces are start points. A planar face is implicitly its plane; otherwise a patch
        // with label cylinder, cone or sphere. Two patches without a label: on their normals (loop_lines).
        std::vector<Point4> loopp;
        // A planar face against a sphere: decided exactly (integers) whether the plane touches or misses the
        // sphere; then no intersection line (a touch point is no curve).
        if (vl[i].o.face!=vl[j].o.face) {
            const std::size_t gi=vl[i].o.face?i:j,fi=vl[i].o.face?j:i;
            const Field& vf=source[vl[fi].s]->fields[vl[fi].i];
            if (vf.analytic && vf.analytic->kind==3 && three(gi).ok) {
                const Three& d=three(gi);
                const auto& a=*vf.analytic;
                const auto g=exact::detail::integer<13>({d.a[0],d.a[1],d.a[2],d.b[0],d.b[1],d.b[2],d.c[0],d.c[1],d.c[2],a.o.x,a.o.y,a.o.z,a.r});
                const algebra::BigInt ux=g[3]-g[0],uy=g[4]-g[1],uz=g[5]-g[2],vx=g[6]-g[0],vy=g[7]-g[1],vz=g[8]-g[2];
                const algebra::BigInt nx=uy*vz-uz*vy,ny=uz*vx-ux*vz,nz=ux*vy-uy*vx;
                const algebra::BigInt h=nx*(g[9]-g[0])+ny*(g[10]-g[1])+nz*(g[11]-g[2]);
                if ((h*h-g[12]*g[12]*(nx*nx+ny*ny+nz*nz)).sign()>=0) {
                    if (trace) std::fprintf(stderr,"boolean: pair %zu %zu: the plane touches or misses the sphere (exact)\n",i,j-nA);
                    continue;
                }
            }
        }
        // A plane against a conic in closed form: continue also without an edge point (a closed conic entirely
        // inside both faces, see below; e.g. a sphere sticking out below a face whose intersection circle
        // crosses no edge of the spherical patch).
        bool cone_own=false;
        {
            std::size_t fi=nA+vl.size(),gi=fi; // fi: the patch, gi: the implicit face
            std::optional<Implicit> f;
            // Pairs with their own exact route do not need the loop finder: plane against a conic in closed
            // form (which also finds a closed conic), equal cylinders (Steinmetz).
            bool own=false;
            if (vl[i].o.face!=vl[j].o.face) {
                const std::size_t g2=vl[i].o.face?i:j,f2=vl[i].o.face?j:i;
                const Field& vf=source[vl[f2].s]->fields[vl[f2].i];
                own=vf.analytic && !sections_of(f2,g2).empty();
                cone_own=own;
            }
            own=own || equal_cylinders(vl[i],vl[j]).has_value();
            if (vl[i].o.face!=vl[j].o.face) own=own || tangent_rulings(vl[i].o.face?j:i,vl[i].o.face?i:j).has_value();
            if (own) {}
            else if (vl[i].o.face!=vl[j].o.face) {
                gi=vl[i].o.face?i:j; fi=vl[i].o.face?j:i;
                f=implicit_face(vl[gi].o.c,cross(vl[gi].o.x,vl[gi].o.y));
            } else if (!vl[i].o.face) {
                for (std::size_t z:{j,i}) {
                    const Field& v=source[vl[z].s]->fields[vl[z].i];
                    if (!f && v.analytic) if ((f=implicit(*v.analytic))) { gi=z; fi=z==i?j:i; }
                }
            }
            // The part of the patch that the face covers. A curved edge bulges past the polygon by far less than a hundredth of the face.
            auto region=[](const Vl& F) {
                Region r;
                if (F.complete) return r;
                r={1e300,-1e300,1e300,-1e300};
                for (auto& l:F.poly()) for (Q2 q:l) {
                    const Q2 w=F.uv(q);
                    r.u0=std::min(r.u0,w[0]); r.u1=std::max(r.u1,w[0]); r.v0=std::min(r.v0,w[1]); r.v1=std::max(r.v1,w[1]);
                }
                const double mu=1e-9+.01*(r.u1-r.u0),mv=1e-9+.01*(r.v1-r.v0);
                return Region{std::max(0.,r.u0-mu),std::min(1.,r.u1+mu),std::max(0.,r.v0-mv),std::min(1.,r.v1+mv)};
            };
            if (f) {
                const Vl& F=vl[fi];
                const Region r=region(F);
                const auto lu=loop_points(F.o.l,*f,r.u0,r.u1,r.v0,r.v1);
                if (!lu.decided) throw Unsupported(lu.reason);
                for (auto uv:lu.points) {
                    const P q=F.o(uv[0],uv[1]).p;
                    double a=.5,b=.5;
                    start_point(vl[gi].o,q,a,b);
                    if (project(vl[gi].o,q,a,b)>1e-9*scale) continue;
                    if (!F.inner(uv[0],uv[1],0) || !vl[gi].inner(a,b,0)) continue;
                    Point4 x{q,0,0,0,0,{}};
                    if (fi==i) { x.u=uv[0]; x.v=uv[1]; x.s=a; x.r=b; } else { x.u=a; x.v=b; x.s=uv[0]; x.r=uv[1]; }
                    loopp.push_back(x);
                }
            } else if (!own && !vl[i].o.face && !vl[j].o.face) {
                const auto found=loop_lines(vl[i].o.l,region(vl[i]),vl[j].o.l,region(vl[j]));
                if (!found.decided) throw Unsupported(found.reason);
                for (auto& x:found.lines) for (const Hit& h:curve_on_face(x.k,vl[j],scale)) {
                    if (std::none_of(found.pieces.begin(),found.pieces.end(),[&](const box_tree::Box& t) { return box_tree::at(t,h.p,1e-11*scale); })) continue;
                    const double t=x.t0+(x.t1-x.t0)*h.t,u=x.axis==0?x.fixed:t,v=x.axis==0?t:x.fixed;
                    if (vl[i].inner(u,v,0) && vl[j].inner(h.u,h.v,0)) loopp.push_back({h.p,u,v,h.u,h.v,{}});
                }
                if (trace) std::fprintf(stderr,"boolean: pair %zu %zu: %zu lines that a closed loop has to cross\n",i,j-nA,found.lines.size());
            }
            if (trace && !loopp.empty()) std::fprintf(stderr,"boolean: pair %zu %zu: %zu points on possible closed loops\n",i,j-nA,loopp.size());
        }
        if (distinct.empty() && loopp.empty() && !cone_own) continue;
        // An edge point on an edge of one of the two faces clips that edge (also where two edges cross).
        ta=t_now();
        for (std::size_t f:{i,j}) for (auto& l:vl[f].loops) for (int id:l) {
            const int r=std::abs(id)-1;
            const auto& k=source[vl[f].s]->edges[r].curve;
            // A point outside the box of the poles does not lie on the edge (positive weights).
            box_tree::Box d;
            bool positive=true;
            for (P q:k.p) d.take(q);
            for (double w:k.w) positive=positive && w>0;
            for (auto& x:distinct) if (!positive || box_tree::at(d,x.p,1e-9*scale)) if (auto t=on_curve(k,x.p,1e-9*scale))
                if (*t>1e-12 && *t<1-1e-12) clip_on[{vl[f].s,r}].push_back(*t);
        }
        t_clip+=since(ta);
        ta=t_now();
        if (auto g=equal_cylinders(vl[i],vl[j])) {
            // Every ellipse clipped in S-, S+ and the edge points on it; a piece inside both faces is an
            // intersection line.
            for (P q:g->s) for (std::size_t f:{i,j}) for (auto& l:vl[f].loops) for (int id:l) {
                const int r=std::abs(id)-1;
                if (auto t=on_curve(source[vl[f].s]->edges[std::size_t(r)].curve,q,1e-9*scale))
                    if (*t>1e-12 && *t<1-1e-12) clip_on[{vl[f].s,r}].push_back(*t);
            }
            for (int k=0;k<2;++k) {
                const Curve& el=g->ellipse[k];
                std::vector<std::pair<double,P>> ts{{0.,g->s[0]},{.5,g->s[1]},{1.,g->s[0]}};
                for (auto& x:distinct) {
                    if (x.p==g->s[0] || x.p==g->s[1]) continue;
                    const double d0=std::abs(dot(x.p-g->x0,g->n[k])),d1=std::abs(dot(x.p-g->x0,g->n[1-k]));
                    if (d0>d1) continue;
                    auto t=on_curve(el,x.p,1e-7*scale);
                    if (!t) throw Unsupported("equal cylinders: edge point not on the ellipse");
                    ts.push_back({*t,x.p});
                }
                std::stable_sort(ts.begin(),ts.end(),[](auto& a,auto& b){ return a.first<b.first; });
                for (std::size_t m=1;m<ts.size();++m) {
                    const double t0=ts[m-1].first,t1=ts[m].first;
                    if (!(t1>t0)) continue;
                    const P mid=el((t0+t1)/2);
                    double u=.5,v=.5,su=.5,sv=.5;
                    start_point(vl[i].o,mid,u,v); project(vl[i].o,mid,u,v);
                    start_point(vl[j].o,mid,su,sv); project(vl[j].o,mid,su,sv);
                    if (!vl[i].inner(u,v,1e-9) || !vl[j].inner(su,sv,1e-9)) continue;
                    Curve piece=el;
                    if (t1<1) piece=clip(piece,t1).first;
                    if (t0>0) piece=clip(piece,t0/t1).second;
                    piece.p.front()=ts[m-1].second;
                    piece.p.back()=ts[m].second;
                    Line ln;
                    ln.fa=i; ln.fb=j; ln.k=piece;
                    const int n=std::max(16,8*cells(piece));
                    u=v=su=sv=.5;
                    for (int q=0;q<=n;++q) {
                        auto [x,dx]=piece.touch(double(q)/n);
                        if (q==0) { x=piece.p.front(); start_point(vl[i].o,x,u,v); start_point(vl[j].o,x,su,sv); }
                        if (q==n) x=piece.p.back();
                        project(vl[i].o,x,u,v);
                        project(vl[j].o,x,su,sv);
                        const double l=norm(dx);
                        ln.p.push_back({x,u,v,su,sv,l>0?dx/l:dx});
                    }
                    ln.va=knots.id(ln.p.front().p);
                    ln.vb=knots.id(ln.p.back().p);
                    lines.push_back(std::move(ln));
                }
            }
            if (trace) std::fprintf(stderr,"boolean: pair %zu %zu equal cylinders, intersection of the axes at (%g,%g,%g)\n",i,j-nA,g->x0.x,g->x0.y,g->x0.z);
            t_mar+=since(ta);
            continue;
        }
        // A planar face against a sphere, cylinder or cone: the conic in closed form
        // (boolean/patches_conic.cpp), clipped in the edge points; a piece inside both faces is an intersection
        // line (as with equal cylinders). Exact up to rounding, and without the limits of marching (a pole, an
        // apex, an edge along the intersection line). If an edge point does not lie on the conic, or there is
        // only one, then march. A plane exactly parallel to the axis of a cylinder (exact: n.z = 0 with n from
        // three vertices): the section is two rulings at distance sqrt(r² - d²) from the foot of the axis,
        // exact as segments between the edge points on them. Marching between two nearly tangent surfaces (a
        // cut 5e-4 mm into the lateral) could jump from one line to the other: silently a face too narrow.
        if (vl[i].o.face!=vl[j].o.face) {
            const std::size_t gi=vl[i].o.face?i:j,fi=vl[i].o.face?j:i;
            const Field& vf=source[vl[fi].s]->fields[vl[fi].i];
            if (vf.analytic && vf.analytic->kind==1 && three(gi).ok && !distinct.empty()) {
                const Three& d=three(gi);
                const auto& a=*vf.analytic;
                const auto g=exact::detail::integer<12>({d.a[0],d.a[1],d.a[2],d.b[0],d.b[1],d.b[2],d.c[0],d.c[1],d.c[2],a.z.x,a.z.y,a.z.z});
                const algebra::BigInt ux=g[3]-g[0],uy=g[4]-g[1],uz=g[5]-g[2],vx=g[6]-g[0],vy=g[7]-g[1],vz=g[8]-g[2];
                const algebra::BigInt nx=uy*vz-uz*vy,ny=uz*vx-ux*vz,nz=ux*vy-uy*vx;
                if (!(nx*g[9]+ny*g[10]+nz*g[11]).sign()) {
                    const P A{d.a[0],d.a[1],d.a[2]},B{d.b[0],d.b[1],d.b[2]},C{d.c[0],d.c[1],d.c[2]};
                    P n=cross(B-A,C-A);
                    n=n/norm(n);
                    const P z=a.z/norm(a.z);
                    const double dist=dot(a.o-A,n);
                    if (std::abs(dist)<a.r) {
                        const double w=std::sqrt((a.r-dist)*(a.r+dist));
                        const P F=a.o-n*dist,e=cross(n,z);
                        if (along_rulings(i,j,{{{F+e*-w,z},{F+e*w,z}}},distinct,nullptr,along_edge_in_plane)) {
                            if (trace) std::fprintf(stderr,"boolean: pair %zu %zu: plane parallel to the cylinder axis, two rulings exact\n",i,j-nA);
                            t_mar+=since(ta);
                            continue;
                        }
                    }
                }
            }
            // A plane that touches a bilinear patch cuts it in the two rulings through that point.
            if (const auto x=tangent_rulings(fi,gi); x && along_rulings(i,j,x->rulings,distinct,&x->touch,along_edge_in_plane)) {
                if (trace) std::fprintf(stderr,"boolean: pair %zu %zu: plane touches a bilinear patch in (%g,%g,%g), two rulings exact\n",i,j-nA,x->touch.x,x->touch.y,x->touch.z);
                t_mar+=since(ta);
                continue;
            }
        }
        if (vl[i].o.face!=vl[j].o.face) {
            const std::size_t gi=vl[i].o.face?i:j,fi=vl[i].o.face?j:i;
            auto conics=sections_of(fi,gi);
            std::vector<std::vector<std::pair<double,P>>> on(conics.size()); // per conic its edge points
            // Does a point of the conic lie in both faces? Also on the patch itself: from the far side of a sphere the nearest point of
            // the patch is one on its edge, and that counts as inside.
            auto in_both=[&](P q) {
                for (std::size_t f:{i,j}) {
                    double u=.5,v=.5;
                    if (!(project_certain(vl[f].o,q,u,v)<=1e-7*scale) || !vl[f].inner(u,v,1e-9)) return false;
                }
                return true;
            };
            for (auto& x:distinct) {
                bool found=false;
                for (std::size_t c=0;c<conics.size() && !found;++c) {
                    const double t=conics[c].angle(x.p);
                    found=norm(conics[c].point(t)-x.p)<=1e-7*scale;
                    if (found) on[c].push_back({t,x.p});
                }
                if (found || conics.empty()) continue;
                if (trace) std::fprintf(stderr,"boolean: pair %zu %zu edge point not on the conic: marching\n",i,j-nA);
                conics.clear();
            }
            for (std::size_t c=0;c<conics.size();++c) {
            const Conic* K=&conics[c];
            auto& ts=on[c];
            if (ts.empty()) {
                // A closed conic without an edge point: it lies entirely inside both faces or entirely outside.
                // Inside: two arcs between t = 0 and t = pi (exact), with those points as vertices.
                const P a=K->point(0),b=K->point(wkern::pi_d);
                if (in_both(K->point(wkern::pi_d/2))) {
                    for (int h=0;h<2;++h) {
                        Curve piece=K->arc(h*wkern::pi_d,(h+1)*wkern::pi_d);
                        piece.p.front()=h?b:a; piece.p.back()=h?a:b;
                        Line ln;
                        ln.fa=i; ln.fb=j; ln.k=piece;
                        const int n=std::max(16,8*cells(piece));
                        double u=.5,v=.5,su=.5,sv=.5;
                        for (int q=0;q<=n;++q) {
                            auto [x,dx]=piece.touch(double(q)/n);
                            if (q==0) { x=piece.p.front(); start_point(vl[i].o,x,u,v); start_point(vl[j].o,x,su,sv); }
                            if (q==n) x=piece.p.back();
                            project(vl[i].o,x,u,v);
                            project(vl[j].o,x,su,sv);
                            const double l=norm(dx);
                            ln.p.push_back({x,u,v,su,sv,l>0?dx/l:dx});
                        }
                        ln.va=knots.id(ln.p.front().p);
                        ln.vb=knots.id(ln.p.back().p);
                        lines.push_back(std::move(ln));
                    }
                    if (trace) std::fprintf(stderr,"boolean: pair %zu %zu closed conic inside both faces\n",i,j-nA);
                }
                continue;
            }
            // One edge point: the closed conic touches the edge of a face there (a circle through the pole of a
            // sphere, next to a face that rests on the sphere there with an edge). Then two arcs, to the
            // opposite point and back, each inside both faces or outside; if they differ, the conic crosses the
            // edge somewhere without an edge point, and that is undecided. Marching is impossible in the pole
            // (the tangent plane of the patch is singular there).
            if (ts.size()==1) {
                const double t2=ts[0].first+wkern::pi_d;
                bool in[2];
                for (int h=0;h<2;++h) in[h]=in_both(K->point(ts[0].first+(2*h+1)*wkern::pi_d/2));
                if (in[0]!=in[1]) throw Unsupported("conic touches the edge of a face at one point, position undecided");
                if (!in[0]) {
                    if (trace) std::fprintf(stderr,"boolean: pair %zu %zu conic touches the edge at one point, outside the faces\n",i,j-nA);
                    continue;
                }
                ts.push_back({t2,K->point(t2)});
            }
            if (ts.size()>=2) {
                std::stable_sort(ts.begin(),ts.end(),[](auto& a,auto& b){ return a.first<b.first; });
                for (std::size_t m=0;m<ts.size();++m) {
                    const bool round=m+1==ts.size();
                    const double t0=ts[m].first,t1=round?ts.front().first+2*wkern::pi_d:ts[m+1].first;
                    if (!(t1>t0)) continue;
                    const P mid=K->point((t0+t1)/2);
                    if (along_edge_in_plane(mid) || !in_both(mid)) continue;
                    Curve piece=K->arc(t0,t1);
                    piece.p.front()=ts[m].second;
                    piece.p.back()=round?ts.front().second:ts[m+1].second;
                    Line ln;
                    ln.fa=i; ln.fb=j; ln.k=piece;
                    const int n=std::max(16,8*cells(piece));
                    double u=.5,v=.5,su=.5,sv=.5;
                    for (int q=0;q<=n;++q) {
                        auto [x,dx]=piece.touch(double(q)/n);
                        if (q==0) { x=piece.p.front(); start_point(vl[i].o,x,u,v); start_point(vl[j].o,x,su,sv); }
                        if (q==n) x=piece.p.back();
                        project(vl[i].o,x,u,v);
                        project(vl[j].o,x,su,sv);
                        const double l=norm(dx);
                        ln.p.push_back({x,u,v,su,sv,l>0?dx/l:dx});
                    }
                    ln.va=knots.id(ln.p.front().p);
                    ln.vb=knots.id(ln.p.back().p);
                    lines.push_back(std::move(ln));
                }
                if (trace) std::fprintf(stderr,"boolean: pair %zu %zu conic in closed form, %zu edge points\n",i,j-nA,ts.size());
            }
            }
            if (!conics.empty()) { t_mar+=since(ta); continue; }
        }
        const Pair pr{vl[i],vl[j],scale};
        const double step=.004*std::min(norm(vl[i].hi-vl[i].lo),norm(vl[j].hi-vl[j].lo));
        std::vector<bool> occupied(distinct.size());
        // If the marching refuses, also say whether an edge of one face lies nearly (but not exactly) in the
        // plane of the other: that is no error of the intersection logic but input that rounding puts right
        // next to a coincidence (only for the reason; the decision stays exact).
        auto almost=[&]()->std::string {
            for (int z=0;z<2;++z) {
                const std::size_t gi=z?j:i,fi=z?i:j;
                if (!vl[gi].o.face) continue;
                const Three& d=three(gi);
                if (!d.ok) continue;
                const P A{d.a[0],d.a[1],d.a[2]},B{d.b[0],d.b[1],d.b[2]},C{d.c[0],d.c[1],d.c[2]};
                P n=cross(B-A,C-A);
                n=n/norm(n);
                const Solid& gf=*source[vl[fi].s];
                for (auto& l:vl[fi].loops) for (int id:l) {
                    const auto& k=gf.edges[std::size_t(std::abs(id)-1)].curve;
                    double m=0;
                    bool exact_in=true;
                    for (P q:k.p) { m=std::max(m,std::abs(dot(q-A,n))); exact_in=exact_in && side_of(d,q)==0; }
                    if (!exact_in && m<=1e-9*scale) {
                        char b[200];
                        std::snprintf(b,sizeof b," (an edge lies %.1e mm off the face of the other solid: nearly coincident "
                                      "by rounding, not exactly)",m);
                        return b;
                    }
                }
            }
            return "";
        };
        // Two planar faces: the section is a straight line, cut at all edge points, and a piece between two that follow each other
        // lies as a whole inside or outside both faces. Its middle decides, when that is beyond doubt: middle and points beside the
        // ends all clearly in or all clearly out, and nothing goes on past the last edge point. Otherwise (the line runs along an
        // edge within rounding, or an edge point is missing) the marching below decides. With an edge in the plane of the other face
        // the middle always decides: marching could run along that edge and leave the rest of the line out.
        if (vl[i].o.face && vl[j].o.face) {
            const P along=cross(cross(vl[i].o.x,vl[i].o.y),cross(vl[j].o.x,vl[j].o.y));
            const bool plain=in_plane.empty();
            auto point_at=[&](P p,P t) {
                Point4 x{p,0,0,0,0,t};
                project(vl[i].o,p,x.u,x.v);
                project(vl[j].o,p,x.s,x.r);
                return x;
            };
            // 1 inside both faces, -1 outside one of them, 0 too close to an edge to say.
            auto side=[&](const Point4& x) {
                auto one=[](const Vl& f,double u,double v) { return f.on_edge_q(f.q(u,v),1e-9*f.size)?0:f.inner(u,v,0)?1:-1; };
                const int a=one(vl[i],x.u,x.v);
                return a<0?a:std::min(a,one(vl[j],x.s,x.r));
            };
            std::vector<std::size_t> row(distinct.size()),place(distinct.size());
            for (std::size_t k=0;k<row.size();++k) row[k]=k;
            std::stable_sort(row.begin(),row.end(),[&](auto x,auto y) { return dot(distinct[x].p,along)<dot(distinct[y].p,along); });
            for (std::size_t k=0;k<row.size();++k) place[row[k]]=k;
            std::vector<char> done(row.size());   // the piece after place m
            std::vector<Line> pieces;
            bool clear=true;
            for (std::size_t n=0;clear && n<distinct.size();++n) for (int sense:{1,-1}) {
                const std::size_t k=plain?n:row[n],m=place[k];
                const Point4& a=distinct[k];
                if (sense>0?m+1==row.size():m==0) {
                    if (plain) clear=clear && side(point_at(a.p+along*(sense*.05*step/norm(along)),along))<0;
                    continue;
                }
                if (std::exchange(done[sense>0?m:m-1],1)) continue;
                const Point4& b=distinct[row[sense>0?m+1:m-1]];
                const double length=norm(b.p-a.p);
                const P t=(b.p-a.p)/length;
                const Point4 mid=point_at((a.p+b.p)*.5,t);
                if (plain) {
                    const int in=side(mid);
                    const double beside=std::min(.05*step,length/4);
                    clear=clear && in && side(point_at(a.p+t*beside,t))==in && side(point_at(b.p-t*beside,t))==in;
                    if (!clear || in<0) continue;
                } else if (along_edge_in_plane(mid.p) || !vl[i].inner(mid.u,mid.v,1e-9) || !vl[j].inner(mid.s,mid.r,1e-9)) continue;
                Line ln;
                ln.fa=i; ln.fb=j; ln.k=nurbs::line(a.p,b.p);
                ln.p={{a.p,a.u,a.v,a.s,a.r,t},mid,{b.p,b.u,b.v,b.s,b.r,t}};
                pieces.push_back(std::move(ln));
            }
            if (clear) {
                for (auto& ln:pieces) {
                    ln.va=knots.id(ln.p.front().p);
                    ln.vb=knots.id(ln.p.back().p);
                    lines.push_back(std::move(ln));
                }
                t_mar+=since(ta);
                continue;
            }
        }
        try {
        for (std::size_t k=0;k<distinct.size();++k) if (!occupied[k]) {
            occupied[k]=true;
            auto l=march(pr,distinct[k],distinct,occupied,k,step);
            if (trace) std::fprintf(stderr,"boolean: pair %zu %zu from edge point %zu: %s\n",i,j-nA,k,
                                    l?("intersection line with "+std::to_string(l->p.size())+" points").c_str():"does not enter the faces");
            if (!l) continue;
            l->fa=i; l->fb=j;
            // An extrusion against a plane parallel to its edge: the isoline, otherwise fitted.
            std::optional<double> iso;
            const bool patch_a=!vl[i].o.face;
            if (vl[i].o.face!=vl[j].o.face) iso=patch_a?isoline(vl[i],vl[j],scale):isoline(vl[j],vl[i],scale);
            if (iso) {
                const Point4 &a=l->p.front(),&b=l->p.back();
                l->k=iso_piece((patch_a?vl[i]:vl[j]).o.l,*iso,patch_a?a.u:a.s,patch_a?b.u:b.s,a.p,b.p);
            } else if (vl[i].o.face && vl[j].o.face) {
                l->k=nurbs::line(l->p.front().p,l->p.back().p);
            } else { l->k=fit(pr,l->p); approximation=std::max(approximation,1e-10*scale); }
            l->va=knots.id(l->p.front().p);
            l->vb=knots.id(l->p.back().p);
            lines.push_back(std::move(*l));
        }
        // Closed loops: a start point that does not lie on an intersection line found for this pair lies on a
        // loop without an edge point. March all the way around to the start point (a copy as the only target),
        // then two arcs with the farthest point as second vertex.
        const std::size_t first=lines.size();
        for (auto& x:loopp) {
            // On an intersection line of this pair: against the fitted curve (the march points lie up to a
            // sagitta of 1e-4 off it).
            auto on_line=[&](const Line& ln) {
                if (!((ln.fa==i && ln.fb==j) || (ln.fa==j && ln.fb==i))) return false;
                P lo=ln.k.p.front(),hi=lo;
                for (P q:ln.k.p) { lo={std::min(lo.x,q.x),std::min(lo.y,q.y),std::min(lo.z,q.z)}; hi={std::max(hi.x,q.x),std::max(hi.y,q.y),std::max(hi.z,q.z)}; }
                const double m=1e-6*scale;
                if (x.p.x<lo.x-m || x.p.y<lo.y-m || x.p.z<lo.z-m || x.p.x>hi.x+m || x.p.y>hi.y+m || x.p.z>hi.z+m) return false;
                return bool(on_curve(ln.k,x.p,1e-7*scale));
            };
            bool al=false;
            for (auto& ln:lines) al=al || on_line(ln);
            // An edge point of this pair is already a start point (if the intersection line does not enter the
            // faces there, they only touch there).
            for (auto& y:distinct) al=al || norm(y.p-x.p)<=1e-9*scale;
            if (al) continue;
            std::vector<Point4> target{x};
            std::vector<bool> bz{false};
            auto l=march(pr,x,target,bz,1,step);
            if (!l || l->p.size()<4) throw Unsupported("closed intersection loop: marching around did not succeed");
            std::size_t m=0;
            double far=-1;
            for (std::size_t q=0;q<l->p.size();++q) if (norm(l->p[q].p-x.p)>far) { far=norm(l->p[q].p-x.p); m=q; }
            if (m==0 || m+1>=l->p.size()) throw Unsupported("closed intersection loop: no second vertex");
            for (int h=0;h<2;++h) {
                Line ln;
                ln.fa=i; ln.fb=j;
                ln.p.assign(l->p.begin()+(h?std::ptrdiff_t(m):0),h?l->p.end():l->p.begin()+std::ptrdiff_t(m)+1);
                ln.p.back().p=h?x.p:ln.p.back().p;
                ln.k=fit(pr,ln.p);
                approximation=std::max(approximation,1e-10*scale);
                ln.va=knots.id(ln.p.front().p);
                ln.vb=knots.id(ln.p.back().p);
                lines.push_back(std::move(ln));
            }
            if (trace) std::fprintf(stderr,"boolean: pair %zu %zu closed loop with %zu points\n",i,j-nA,l->p.size());
        }
        (void)first;
        } catch (const Unsupported& e) {
            const std::string reason=almost();
            if (reason.empty()) throw;
            throw Unsupported(e.what()+reason);
        }
        t_mar+=since(ta);
    }
    if (time) std::fprintf(stderr,"boolean: edge points %.3f s, clipping %.3f s, marching %.3f s, %zu intersection lines\n",
                           t_edge,t_clip,t_mar,lines.size());

    clock("intersection lines");
    // Part edges: every edge clipped once, shared by both adjacent faces.
    struct Part { Curve k; Id a,b; };
    std::map<std::pair<int,int>,std::vector<Part>> parts;
    auto part=[&](int s,int r)->const std::vector<Part>& {
        auto it=parts.find({s,r});
        if (it!=parts.end()) return it->second;
        auto& e=source[s]->edges[r];
        std::vector<double> t;
        if (const auto on=clip_on.find({s,r});on!=clip_on.end()) t=on->second;
        std::stable_sort(t.begin(),t.end());
        std::vector<double> u;
        for (double x:t) if (u.empty() || x-u.back()>1e-9) u.push_back(x);
        std::vector<Part> row;
        Curve rest=e.curve;
        double prior=0;
        Id begin=knots.id(source[s]->points[e.a]);
        // A cut right next to an inner knot leaves a span of length zero (the quadrature integrates noise
        // there). For a circular arc rebuild every piece from its end points (rolling_ball::sub_edge), as when
        // reading in: the same point, an exact arc, no knot beside it. The point is not moved onto the knot.
        bool beside_node=false;
        for (double x:u) for (double kn:e.curve.k) beside_node=beside_node || (kn>0 && kn<1 && x!=kn && std::abs(x-kn)<=1e-9);
        if (beside_node && rolling_ball::is_circular_arc(e.curve)) {
            std::vector<double> ts{0};
            ts.insert(ts.end(),u.begin(),u.end());
            ts.push_back(1);
            for (std::size_t i=1;i<ts.size();++i) {
                Curve st=rolling_ball::sub_edge(e.curve,ts[i-1],ts[i]);
                st.p.front()=i==1?source[s]->points[e.a]:row.back().k.p.back();
                if (i+1==ts.size()) st.p.back()=source[s]->points[e.b];
                const Id m=knots.id(st.p.back());
                row.push_back({st,begin,m});
                begin=m;
            }
            return parts[{s,r}]=std::move(row);
        }
        row.reserve(u.size()+1);
        for (double x:u) {
            auto [a,b]=clip(rest,(x-prior)/(1-prior));
            const Id m=knots.id(a.p.back());
            row.push_back({std::move(a),begin,m});
            begin=m; rest=std::move(b); prior=x;
        }
        row.push_back({std::move(rest),begin,knots.id(source[s]->points[e.b])});
        return parts[{s,r}]=std::move(row);
    };

    // Does p lie outside shell t? By a ray along an axis that meets planar faces only, each well inside or well outside its edges:
    // the parity of the crossings (Jordan). Nothing when every axis has a curved face, an edge or a grazing face on its way.
    auto outside_by_ray=[&](int t,P p)->std::optional<bool> {
        const double margin=1e-7*scale;
        for (double P::*axis:{&P::x,&P::y,&P::z}) for (double sense:{1.,-1.}) {
            box_tree::Box ray{p,p};
            (sense>0?ray.hi:ray.lo).*axis=sense*1e300;
            // Where the ray crosses f: 1 or 0 times, or nothing when that is not certain.
            auto crossings=[&](const Vl& f)->std::optional<int> {
                if (!box_tree::touches(f.box(),ray,margin)) return 0;
                if (!f.o.face) return f.tree().touches(ray,margin)?std::nullopt:std::optional(0);
                const P n=cross(f.o.x,f.o.y);
                const double along=sense*n.*axis;
                if (std::abs(along)<.1) return std::nullopt;
                const double way=dot(n,f.o.c-p)/along;
                if (std::abs(way)<=margin) return std::nullopt;
                if (way<0) return 0;
                P q=p;
                q.*axis+=sense*way;
                const bool in=in_face(f,q,true);
                return in==in_face(f,q,false)?std::optional(int(in)):std::nullopt;
            };
            int total=0;
            const bool certain=std::all_of(vl.begin(),vl.end(),[&](const Vl& f) {
                if (f.s!=t) return true;
                const auto n=crossings(f);
                total+=n.value_or(0);
                return n.has_value();
            });
            if (certain) return total%2==0;
        }
        return std::nullopt;
    };
    // The other shell as a mesh, only if a region cannot be classified otherwise.
    Mesh mesh[2];
    bool meshes[2]={false,false};
    auto outer=[&](int s,P p){
        if (options.open_b && s==0)
            throw Unsupported("a part of the solid is not touched by the open faces");
        if (const auto outside=outside_by_ray(1-s,p)) return *outside;
        if (!meshes[1-s]) { mesh[1-s]=triangulate(*source[1-s]); meshes[1-s]=true; clock("mesh"); }
        return std::abs(winding(mesh[1-s],p))<.5;
    };
    // First all regions with their position: next to an intersection line from the normal of the other face
    // there, otherwise from a neighboring region across a shared part edge, last by the winding number.
    struct Region {
        std::size_t fi;
        Loop outer;
        std::vector<Loop> holes;
        bool complete=false;
        int location=-1;                         // 0 outside the other shell, 1 inside
        bool together=false;                       // in the overlap with a coincident face (decided exactly)
        std::vector<std::array<int,3>> keys; // part edges along the boundary
        std::function<std::optional<P>()> sample_point;
    };
    // Is y the edge x, run through the other way? Two pieces of one arc cut from different curves have their middle parameter
    // elsewhere: then the shape decides.
    auto same_reversed=[&](const Curve& x,const Curve& y) {
        const double tol=1e-9*scale;
        return norm(x(0)-y(1))<=tol && norm(x(1)-y(0))<=tol && (norm(x(.5)-y(.5))<=tol || nurbs::same_shape(x,y));
    };
    std::vector<Region> regions_all;
    std::deque<Curve> turned; // the curves of half-edges that run against theirs
    for (std::size_t fi=0;fi<vl.size();++fi) {
        if (away[fi]) continue;
        if (options.imprint && vl[fi].s==1) continue; // nothing of b remains
        const Vl& f=vl[fi];
        // Boundary half-edges in the sense of the loop.
        auto h=std::make_shared<std::vector<Half>>();
        auto back_of=[&](const Curve& k) { return &turned.emplace_back(times(k)); };
        std::vector<std::vector<std::size_t>> loop_parts;
        bool modified=false;
        auto loop=[&](int s,const std::vector<int>& l) {
            auto& row=loop_parts.emplace_back();
            for (int id:l) {
                auto& d=part(s,std::abs(id)-1);
                modified=modified || d.size()>1;
                for (std::size_t j=0;j<d.size();++j) {
                    const std::size_t jj=id>0?j:d.size()-1-j;
                    auto& x=d[jj];
                    Half e{id>0?x.a:x.b,id>0?x.b:x.a,id>0?&x.k:back_of(x.k),{},false,s,std::abs(id)-1,int(jj)};
                    row.push_back(h->size());
                    h->push_back(std::move(e));
                }
            }
        };
        for (auto& l:f.loops) loop(f.s,l);
        for (auto& [s,l]:extra[fi]) loop(s,l);
        auto parameters=[h,&f]{
            for (auto& e:*h) if (e.q.empty()) e.q=follow(f,*e.k,std::max(24,8*cells(*e.k)),false);
        };
        bool chords=false;
        for (std::size_t li=0;li<lines.size();++li) {
            auto& l=lines[li];
            if (l.fa!=fi && l.fb!=fi) continue;
            if (l.single && l.fa!=fi) continue;
            const bool a=l.fa==fi;
            std::vector<Q2> q;
            for (auto& x:l.p) q.push_back(a?f.q(x.u,x.v):f.q(x.s,x.r));
            auto back=q;
            std::reverse(back.begin(),back.end());
            chords=true;
            h->push_back({l.va,l.vb,&l.k,std::move(q),true,-1,-1,-1,int(li)});
            h->push_back({l.vb,l.va,back_of(l.k),std::move(back),true,-1,-1,-1,int(li)});
        }
        // Face of B with coincident faces of A: the pieces of their edge inside this face (in the general case
        // also the reverse: the edge of B in the face of A), every part edge once (two partners side by side
        // share an edge).
        std::set<std::pair<int,const void*>> face_chord_seen;
        if (f.s==1 || general[fi]) for (std::size_t pj:partners[fi]) {
            const Vl& other=vl[pj];
            for (auto& l:other.loops) for (int id:l) for (auto& d:part(other.s,std::abs(id)-1)) {
                if (!face_chord_seen.insert({other.s,&d}).second) continue;
                if (!in_face(f,d.k(.5),true)) continue;
                auto q=follow(f,d.k,std::max(24,8*cells(d.k)),false);
                auto back=q;
                std::reverse(back.begin(),back.end());
                chords=true;
                h->push_back({d.a,d.b,&d.k,std::move(q),true,-1,-1,-1,-2});
                h->push_back({d.b,d.a,back_of(d.k),std::move(back),true,-1,-1,-1,-2});
            }
        }
        // Coincident patches: the pieces of the edge of every partner inside this face, every part edge once
        // (two partners side by side share their seam).
        std::set<std::pair<int,const void*>> chord_seen;
        for (std::size_t pj:lateral[fi]) {
            const Vl& other=vl[pj];
            for (auto& l:other.loops) for (int id:l) for (auto& d:part(other.s,std::abs(id)-1)) {
                if (!chord_seen.insert({other.s,&d}).second) continue;
                if (!on_partner(f,d.k(.5),true)) continue;
                auto q=follow(f,d.k,std::max(24,8*cells(d.k)),false);
                auto back=q;
                std::reverse(back.begin(),back.end());
                chords=true;
                h->push_back({d.a,d.b,&d.k,std::move(q),true,-1,-1,-1,-2});
                h->push_back({d.b,d.a,back_of(d.k),std::move(back),true,-1,-1,-1,-2});
            }
        }
        // Sample left of a half-edge, inside the region (shape: outer edge and holes).
        auto sample_point=[h,&f](std::size_t x,const std::vector<std::vector<Q2>>* region,double d0)->std::optional<P> {
            const auto& q=(*h)[x].q;
            const std::size_t m=q.size()/2;
            const Q2 a=q[m>0?m-1:0],b=q[std::min(m+1,q.size()-1)];
            const double dx=b[0]-a[0],dy=b[1]-a[1],l=dmath::hypot(dx,dy);
            if (!(l>0)) return std::nullopt;
            for (double d=d0;d>d0*5e-4;d/=2) {
                const double dd=d*(f.o.face?f.size:1);
                const Q2 x={q[m][0]-dy/l*dd,q[m][1]+dx/l*dd};
                const Q2 uv=f.uv(x);
                if (!f.inner(uv[0],uv[1],0)) continue;
                if (region && !in_polygon(*region,x,0)) continue;
                return f.o(uv[0],uv[1]).p;
            }
            return std::nullopt;
        };
        // Distances from an edge to look for a sample at: from .02 of the face down to 1e-5 of it, and only if that finds nothing
        // on from there (a sliver).
        static constexpr double sample_from[2]={.02,1e-5};
        // Position next to a chord: close to the intersection line, on the side of the region, against the
        // outward normal of the other face.
        auto beside=[&,h](std::size_t x,const std::vector<std::vector<Q2>>& shape)->int {
            const Line& l=lines[(*h)[x].line];
            const bool a=l.fa==fi;
            const Vl& g2=vl[a?l.fb:l.fa];
            const Point4& m=l.p[l.p.size()/2];
            // The chord point lies on the other face, so the foot of the sample is no farther from it. A foot farther away is
            // not the nearest one (the projection linearizes the surface: from a distance above its radius of curvature it
            // leaves the nearest foot, e.g. 2e-3 mm beside a bore of 4e-6 mm): closer to the chord then.
            double d0=1e-4;
            for (int i=0;i<20;++i,d0/=2) {
                auto p=sample_point(x,&shape,d0);
                if (!p) return -1;
                double u=a?m.s:m.u,v=a?m.r:m.v;
                if (project(g2.o,*p,u,v)>norm(*p-m.p)+1e-12*scale) continue;
                const Jet J=g2.o(u,v);
                const P n=cross(J.du,J.dv)*(g2.around?-1.:1.);
                const double z=dot(*p-J.p,n);
                if (!(std::abs(z)>1e-14*scale*norm(n))) return -1;
                return z<0?1:0;
            }
            return -1;
        };
        if (!chords) {
            Region gb;
            gb.fi=fi;
            const Field& v=source[f.s]->fields[f.i];
            gb.complete=!modified && extra[fi].empty() && v.patch.gu && v.complete;
            std::vector<Loop> loops;
            for (auto& row:loop_parts) {
                auto& l=loops.emplace_back();
                l.reserve(row.size());
                for (auto j:row) {
                    l.push_back(*(*h)[j].k);
                    // A hole from the other shell (coincident face) lies on that shell: no neighbor.
                    if ((*h)[j].s==f.s) gb.keys.push_back({(*h)[j].s,(*h)[j].r,(*h)[j].j});
                }
            }
            gb.outer=std::move(loops.front());
            gb.holes.assign(std::make_move_iterator(loops.begin()+1),std::make_move_iterator(loops.end()));
            gb.sample_point=[h,parameters,sample_point]()->std::optional<P> {
                parameters();
                std::optional<P> p;
                for (double d0:sample_from) for (std::size_t j=0;j<h->size() && !p;++j) p=sample_point(j,nullptr,d0);
                return p;
            };
            regions_all.push_back(std::move(gb));
            continue;
        }
        parameters();
        // Regions: always follow the next half-edge clockwise. A cycle with positive area is a region, a
        // negative one a hole (an original hole or a closed intersection line inside the face) of the smallest
        // region that contains it.
        std::vector<bool> used(h->size());
        // A hole of a coincident face along the outer edge: both run over the same piece in opposite senses, and neither
        // is an edge of what is left.
        if (!extra[fi].empty())
            for (std::size_t x=0;x<h->size();++x) for (std::size_t y=x+1;y<h->size() && !used[x] && !(*h)[x].chord;++y) {
                const Half &a=(*h)[x],&b=(*h)[y];
                if (!used[y] && !b.chord && a.s!=b.s && a.from==b.to && a.to==b.from && same_reversed(*a.k,*b.k)) used[x]=used[y]=true;
            }
        std::multimap<Id,std::size_t> out;
        for (std::size_t j=0;j<h->size();++j) if (!used[j]) out.emplace((*h)[j].from,j);
        auto next=[&](std::size_t j) {
            const Q2 d=probe((*h)[j].q,true);
            const double ain=dmath::atan2(d[1],d[0]);
            std::size_t best=h->size();
            double smallest=1e300;
            auto [a,b]=out.equal_range((*h)[j].to);
            for (auto it=a;it!=b;++it) {
                const Q2 e=probe((*h)[it->second].q,false);
                double cw=ain-dmath::atan2(e[1],e[0]);
                while (cw<=1e-12) cw+=tau;
                while (cw>tau+1e-12) cw-=tau;
                if (cw<smallest) { smallest=cw; best=it->second; }
            }
            require(best<h->size(),"open region when splitting a face");
            return best;
        };
        struct Cycle { std::vector<std::size_t> h; std::vector<Q2> poly; double area; };
        std::vector<Cycle> regions,holes;
        for (std::size_t j=0;j<h->size();++j) if (!used[j]) {
            Cycle c;
            std::size_t k=j;
            do {
                if (trace && (used[k] || c.h.size()>h->size())) {
                    std::fprintf(stderr,"boolean: invalid region boundary in face %zu (shell %d), half-edges:\n",fi,f.s);
                    for (std::size_t x=0;x<h->size();++x) {
                        const auto& e=(*h)[x];
                        std::fprintf(stderr,"   %zu: %u -> %u chord %d line %d (%g,%g)->(%g,%g)\n",x,unsigned(e.from),unsigned(e.to),int(e.chord),e.line,
                                     e.q.front()[0],e.q.front()[1],e.q.back()[0],e.q.back()[1]);
                    }
                }
                if (used[k] || c.h.size()>h->size()) {
                    // A half edge from a vertex back to itself that is not a closed curve: a boundary piece shorter than
                    // the boolean's point resolution collapsed into one vertex (a cut running that close to a vertex of the
                    // face, e.g. a plane 1e-8 mm below the seam of a torus and a cylinder). Name that cause.
                    double short_len=-1;
                    for (auto& e:*h) if (e.from==e.to) {
                        double l=0;
                        for (int i=1;i<=8;++i) l=std::max(l,norm((*e.k)(i/8.)-(*e.k)(0)));
                        if (l<=1e-7*(1+norm((*e.k)(0))) && (short_len<0 || l<short_len)) short_len=l;
                    }
                    if (short_len>=0) {
                        char t[300];
                        std::snprintf(t,sizeof t,"invalid region boundary: a boundary piece of %.3g mm of a face collapsed into one "
                                      "vertex (shorter than the boolean's point resolution): a cut runs that close to a vertex",short_len);
                        throw Unsupported(t);
                    }
                }
                require(!used[k] && c.h.size()<=h->size(),nearly_coplanar.empty()?"invalid region boundary":nearly_coplanar.c_str());
                used[k]=true;
                c.h.push_back(k);
                k=next(k);
            } while (k!=j);
            std::size_t total=0;
            for (auto x:c.h) total+=(*h)[x].q.size()-1;
            c.poly.reserve(total);
            for (auto x:c.h) c.poly.insert(c.poly.end(),(*h)[x].q.begin(),(*h)[x].q.end()-1);
            c.area=total_area(c.poly);
            (c.area>0?regions:holes).push_back(std::move(c));
        }
        std::vector<std::vector<std::size_t>> from(regions.size());
        for (std::size_t j=0;j<holes.size();++j) {
            // Test point left of the hole edge (outside the hole, in the enclosing region): halfway its longest chord, away from
            // every corner, and as close to it as rounding allows, because a cut may run right beside the hole.
            const auto& q=holes[j].poly;
            double l=0;
            Q2 a=q[0],b=a;
            for (std::size_t k=0;k<q.size();++k) {
                const Q2 c=q[k],d=q[(k+1)%q.size()];
                if (const double x=dmath::hypot(d[0]-c[0],d[1]-c[1]);x>l) { l=x; a=c; b=d; }
            }
            const double e=1e-8*l+1e-12*(f.o.face?f.size:1);
            const Q2 middle={(a[0]+b[0])/2,(a[1]+b[1])/2};
            const Q2 test=l>0?Q2{middle[0]-(b[1]-a[1])/l*e,middle[1]+(b[0]-a[0])/l*e}:middle;
            std::size_t best=regions.size();
            for (std::size_t i=0;i<regions.size();++i)
                if (in_polygon({regions[i].poly},test,0) &&
                    (best==regions.size() || regions[i].area<regions[best].area)) best=i;
            require(best<regions.size(),"region without outer edge");
            from[best].push_back(j);
        }
        for (std::size_t i=0;i<regions.size();++i) {
            auto& c=regions[i];
            auto shape=std::make_shared<std::vector<std::vector<Q2>>>();
            shape->push_back(c.poly);
            for (auto j:from[i]) shape->push_back(holes[j].poly);
            Region gb;
            gb.fi=fi;
            std::vector<std::size_t> all=c.h;
            for (auto j:from[i]) all.insert(all.end(),holes[j].h.begin(),holes[j].h.end());
            for (auto x:all) {
                if ((*h)[x].chord) {
                    if (gb.location<0 && (*h)[x].line>=0 && !lines[std::size_t((*h)[x].line)].single) gb.location=beside(x,*shape);
                }
                else if ((*h)[x].s==f.s) gb.keys.push_back({(*h)[x].s,(*h)[x].r,(*h)[x].j});
            }
            gb.outer.reserve(c.h.size());
            for (auto x:c.h) gb.outer.push_back(*(*h)[x].k);
            for (auto j:from[i]) {
                auto& hole=gb.holes.emplace_back();
                hole.reserve(holes[j].h.size());
                for (auto x:holes[j].h) hole.push_back(*(*h)[x].k);
            }
            gb.sample_point=[h,shape,all,sample_point]()->std::optional<P> {
                std::optional<P> p;
                for (double d0:sample_from) {
                    for (auto x:all) if ((*h)[x].chord && !p) p=sample_point(x,shape.get(),d0);
                    for (auto x:all) if (!p) p=sample_point(x,shape.get(),d0);
                }
                return p;
            };
            regions_all.push_back(std::move(gb));
        }
    }
    // Regions of coincident faces: a part edge in the other face lies on the other shell (no neighbor across
    // it). What of B lies in the face of A drops; the face of A stays where it covers the other face; the rest
    // follows the winding number.
    for (auto& gb:regions_all) if (!options.imprint && !partners[gb.fi].empty()) {
        const Vl& f=vl[gb.fi];
        // The coincident face that q lies in (strictly), or in or on.
        auto partner_at=[&](P q,bool strict)->std::optional<std::size_t> {
            for (std::size_t pj:partners[gb.fi]) if (in_face(vl[pj],q,strict)) return pj;
            return std::nullopt;
        };
        auto in_one=[&](P q,bool strict) { return bool(partner_at(q,strict)); };
        std::vector<std::array<int,3>> stays;
        for (auto& k:gb.keys) if (!in_one(parts.at({k[0],k[1]})[std::size_t(k[2])].k(.5),false)) stays.push_back(k);
        gb.keys=std::move(stays);
        auto p=gb.sample_point();
        require(bool(p),"no sample point in region");
        if (general[gb.fi]) {
            // In the overlap: only the piece of A can stay (same sense for union and intersection, facing each
            // other for the difference). Outside the overlap: the winding number (the point does not lie on the
            // other shell).
            if (const auto pj=partner_at(*p,true)) {
                gb.together=true;
                const bool stay=f.s==0 && (same_sense(gb.fi,*pj)?kind!='-':kind=='-');
                // position 0 = outside, see hold below
                bool b=stay;
                if (kind=='*' || (kind=='-' && f.s==1)) b=!stay;
                gb.location=b?0:1;
            } else gb.location=outer(f.s,*p)?0:1;
            continue;
        }
        if (f.s==1 && in_one(*p,true)) gb.location=1;
        else if (gb.location<0) gb.location=(f.s==0 && in_one(*p,false)) || outer(f.s,*p)?0:1;
    }
    // Regions of coincident patches: like the planar ones in the general case. A part edge on a partner lies on
    // the other shell (no neighbor across it); in the overlap with a partner the operation and the sense
    // decide, outside it the winding number.
    for (auto& gb:regions_all) if (!options.imprint && !lateral[gb.fi].empty()) {
        const Vl& f=vl[gb.fi];
        auto on_one=[&](P q,bool strict)->long {
            for (std::size_t pj:lateral[gb.fi]) if (on_partner(vl[pj],q,strict)) return long(pj);
            return -1;
        };
        std::vector<std::array<int,3>> stays;
        for (auto& k:gb.keys) if (on_one(parts.at({k[0],k[1]})[std::size_t(k[2])].k(.5),false)<0) stays.push_back(k);
        gb.keys=std::move(stays);
        auto p=gb.sample_point();
        require(bool(p),"no sample point in region");
        const long pj=on_one(*p,true);
        if (trace) {
            std::fprintf(stderr,"boolean: region of patch %zu, sample (%.17g,%.17g,%.17g), partner %ld\n",gb.fi,p->x,p->y,p->z,pj);
            for (std::size_t q:lateral[gb.fi]) {
                double u=.5,v=.5;
                start_point(vl[q].o,*p,u,v);
                const double d=project(vl[q].o,*p,u,v);
                std::fprintf(stderr,"   partner %zu: distance %g, (u, v) (%g, %g), in %d on %d\n",q,d,u,v,int(in_face_q(vl[q],vl[q].q(u,v),true)),int(in_face_q(vl[q],vl[q].q(u,v),false)));
            }
        }
        if (pj<0) { gb.location=outer(f.s,*p)?0:1; continue; }
        gb.together=true;
        const std::size_t a=f.s==0?gb.fi:std::size_t(pj),b=f.s==0?std::size_t(pj):gb.fi;
        const bool same=lateral_sense.at({a,b})!=0;
        const bool stay=f.s==0 && (same?kind!='-':kind=='-');
        bool bu=stay;
        if (kind=='*' || (kind=='-' && f.s==1)) bu=!stay;
        gb.location=bu?0:1;
    }
    // Undecided regions: a neighbor across a shared part edge (that does not lie on the other shell) lies on
    // the same side.
    if (!options.imprint) {
        std::vector<std::pair<std::array<int,3>,std::size_t>> at; // the regions along a part edge, by edge
        // A part edge that lies in a planar face of the other shell (edge_in_face) lies on that shell.
        std::set<std::array<int,3>> on_other;
        for (auto [s,r,gi]:edge_in) {
            const auto& row=part(s,r);
            for (std::size_t j=0;j<row.size();++j) if (in_face(vl[gi],row[j].k(.5),false)) on_other.insert({s,r,int(j)});
        }
        for (std::size_t i=0;i<regions_all.size();++i)
            for (auto& k:regions_all[i].keys) if (!on_other.count(k)) at.push_back({k,i});
        std::sort(at.begin(),at.end()); // every pair once or alike
        std::vector<std::size_t> row;
        for (std::size_t i=0;i<regions_all.size();++i) if (regions_all[i].location>=0) row.push_back(i);
        for (std::size_t q=0;;++q) {
            if (q==row.size()) {
                // A connected part without an intersection line: one region with the winding number.
                std::size_t i=0;
                while (i<regions_all.size() && regions_all[i].location>=0) ++i;
                if (i==regions_all.size()) break;
                auto& gb=regions_all[i];
                auto p=gb.sample_point();
                require(bool(p),"no sample point in region");
                gb.location=outer(vl[gb.fi].s,*p)?0:1;
                row.push_back(i);
            }
            const auto& gb=regions_all[row[q]];
            for (auto& k:gb.keys)
                for (auto x=std::lower_bound(at.begin(),at.end(),std::pair{k,std::size_t(0)});x!=at.end() && x->first==k;++x)
                    if (const auto j=x->second;regions_all[j].location<0) {
                        regions_all[j].location=gb.location;
                        row.push_back(j);
                    }
        }
    }
    clock("regions classified");
    if (options.on_b) {
        bool on_b=true,something=false;
        for (auto& gb:regions_all) if (vl[gb.fi].s==0) { on_b=on_b && gb.together; something=true; }
        for (std::size_t i=0;i<nA;++i) something=something || away[i];
        *options.on_b=on_b && something;
    }
    if (trace) for (auto& gb:regions_all) {
        const P m=gb.outer.empty()?P{}:gb.outer.front()(.5);
        std::fprintf(stderr,"boolean: region of face %zu (shell %d): %zu edges, %zu holes, position %d, edge at (%g,%g,%g)\n",
                     gb.fi,vl[gb.fi].s,gb.outer.size(),gb.holes.size(),gb.location,m.x,m.y,m.z);
    }

    // Kept regions of coincident faces: per group of coincident faces (connected over the partners) that look the same way
    // together in one face (below), under the smallest of those.
    std::vector<std::size_t> group(vl.size());
    for (std::size_t i=0;i<vl.size();++i) group[i]=i;
    auto root=[&](std::size_t x) { while (group[x]!=x) x=group[x]=group[group[x]]; return x; };
    for (std::size_t i=0;i<vl.size();++i) for (std::size_t j:partners[i]) {
        const std::size_t a=root(i),b=root(j);
        if (a!=b) group[std::max(a,b)]=std::min(a,b);
    }
    auto outward=[&](std::size_t i) { return cross(vl[i].o.x,vl[i].o.y); };
    std::vector<std::size_t> joined(vl.size());
    for (std::size_t i=0;i<vl.size();++i) {
        joined[i]=i;
        if (!partners[i].empty()) for (std::size_t x=0;x<i;++x)
            if (!partners[x].empty() && root(x)==root(i) && dot(outward(x),outward(i))>0) { joined[i]=x; break; }
    }
    // The solid of the regions that stay for operation op: union the outer ones of both, intersection the inner ones, difference the
    // outer ones of A and the inner ones of B (reversed).
    auto result=[&](char op) {
        Solid g;
        auto hold=[&](int s,bool outside) { return options.imprint?s==0:(op=='+' || (op=='-' && s==0))==outside; };
        std::map<std::size_t,std::vector<const Region*>> together_face;
        // The kept regions of a planar face as one or more faces: all their edges without the ones that two of them share,
        // linked into loops again. A loop counter-clockwise (seen from outside) is an outer edge, another one a hole in the outer
        // edge that contains it. invert: the face is turned round (a piece of B in a difference).
        auto assemble=[&](const Vl& f,const std::vector<const Region*>& row,bool invert) {
            const double tol=1e-9*scale;
            std::vector<Curve> edges;
            for (const Region* gb:row) {
                for (auto& k:gb->outer) edges.push_back(k);
                for (auto& l:gb->holes) for (auto& k:l) edges.push_back(k);
            }
            if (invert) for (auto& k:edges) k=times(k);
            std::vector<char> away(edges.size(),0);
            for (std::size_t x=0;x<edges.size();++x) for (std::size_t y=x+1;y<edges.size() && !away[x];++y)
                if (!away[y] && same_reversed(edges[x],edges[y])) away[x]=away[y]=1;
            const P right=invert?f.o.x*-1.:f.o.x;
            auto two=[&](P q) { return Q2{dot(q-f.o.c,right),dot(q-f.o.c,f.o.y)}; };
            std::vector<char> done(edges.size(),0);
            struct Ring { Loop loop; std::vector<Q2> poly; double area; };
            std::vector<Ring> rings;
            for (std::size_t s0=0;s0<edges.size();++s0) if (!away[s0] && !done[s0]) {
                Ring r;
                std::size_t k=s0;
                while (true) {
                    done[k]=1;
                    r.loop.push_back(edges[k]);
                    for (int t=0;t<16;++t) r.poly.push_back(two(edges[k](t/16.)));
                    if (norm(edges[k](1)-edges[s0](0))<=tol) break;
                    std::size_t next=edges.size();
                    for (std::size_t j=0;j<edges.size();++j)
                        if (!away[j] && !done[j] && norm(edges[j](0)-edges[k](1))<=tol) { next=j; break; }
                    require(next<edges.size(),"coincident faces: open edge after merging");
                    k=next;
                }
                r.area=total_area(r.poly);
                rings.push_back(std::move(r));
            }
            for (auto& r:rings) if (r.area>0) {
                std::vector<Loop> holes;
                for (auto& h:rings) if (h.area<0 && in_polygon({r.poly},h.poly.front(),0)) {
                    // The smallest enclosing outer edge gets the hole.
                    bool smallest=true;
                    for (auto& r2:rings) if (&r2!=&r && r2.area>0 && r2.area<r.area && in_polygon({r2.poly},h.poly.front(),0)) smallest=false;
                    if (smallest) holes.push_back(h.loop);
                }
                g.face(r.loop,holes);
                const Field& v=source[f.s]->fields[f.i];
                if (!v.analytic) continue;
                auto a=std::make_shared<Analytic>(*v.analytic);
                if (invert) a->sense=!a->sense;
                g.fields.back().analytic=invert?a:v.analytic;
            }
        };
        // A coincident face of the other solid became a hole here (extra); does one of its edges lie on the outer edge or on that of
        // another hole?
        auto hole_on_edge=[&](const Region& gb) {
            struct Edge { double x; const Curve* k; std::size_t loop; };
            std::vector<Edge> row;
            for (auto& k:gb.outer) row.push_back({k(.5).x,&k,0});
            for (std::size_t i=0;i<gb.holes.size();++i) for (auto& k:gb.holes[i]) row.push_back({k(.5).x,&k,i+1});
            std::stable_sort(row.begin(),row.end(),[](const Edge& a,const Edge& b) { return a.x<b.x; });
            for (std::size_t i=0;i<row.size();++i) for (std::size_t j=i+1;j<row.size() && row[j].x-row[i].x<=1e-6*scale;++j)
                if (row[i].loop!=row[j].loop && same_reversed(*row[i].k,*row[j].k)) return true;
            return false;
        };
        for (auto& gb:regions_all) {
            const Vl& f=vl[gb.fi];
            if (!hold(f.s,gb.location==0)) continue;
            // Merge into one face only for the same normal: in the general case with opposite sense every face keeps its own kept
            // pieces. In a difference a kept piece of B is turned round, so it never joins the face of A in the same plane.
            const auto& others=partners[gb.fi];
            const bool alike=std::any_of(others.begin(),others.end(),[&](std::size_t x) { return same_sense(gb.fi,x); });
            if (!others.empty() && (!general[gb.fi] || (alike && op!='-') || f.s==0)) {
                together_face[joined[gb.fi]].push_back(&gb); continue;
            }
            const Field& v=source[f.s]->fields[f.i];
            const bool invert=op=='-' && f.s==1;
            if (!extra[gb.fi].empty() && f.o.face && hole_on_edge(gb)) { assemble(f,{&gb},invert); continue; }
            if (gb.complete) g.append(v.patch,v.around!=invert);
            else {
                auto add=[&](const Loop& outer,const std::vector<Loop>& holes) {
                    if (f.o.face) g.face(outer,holes);
                    else g.trim(f.o.l,outer,holes,f.around!=invert);
                };
                if (invert) {
                    std::vector<Loop> holes;
                    for (auto& l:gb.holes) holes.push_back(times(l));
                    add(times(gb.outer),holes);
                }
                else add(gb.outer,gb.holes);
            }
            if (v.analytic) {
                if (!invert) g.fields.back().analytic=v.analytic;
                else {
                    auto a=std::make_shared<Analytic>(*v.analytic);
                    a->sense=!a->sense;
                    g.fields.back().analytic=a;
                }
            }
        }
        for (auto& [fa,row]:together_face) assemble(vl[fa],row,false);
        clock("faces built");
        if (environment_set("WKERN_ROUND_TRACE")) {
            // Edges used in only one sense (trace for an open result).
            std::vector<int> forward(g.edges.size()),back(g.edges.size());
            for (auto& v:g.fields) for (auto& l:v.loops) for (int id:l) ++(id>0?forward:back)[std::abs(id)-1];
            bool open=false;
            for (std::size_t i=0;i<g.edges.size();++i) if (forward[i]!=1 || back[i]!=1) {
                open=true;
                const P a=g.edges[i].curve(0),b=g.edges[i].curve(1),m=g.edges[i].curve(.5);
                std::fprintf(stderr,"boolean: edge %zu forward %d back %d (%.6g,%.6g,%.6g) (%.6g,%.6g,%.6g) (%.6g,%.6g,%.6g)\n",
                             i,forward[i],back[i],a.x,a.y,a.z,m.x,m.y,m.z,b.x,b.y,b.z);
            }
            for (std::size_t j=0;open && j<g.fields.size();++j) {
                auto& v=g.fields[j];
                std::fprintf(stderr,"boolean: face %zu %s loops %zu:",j,v.patch.gu?"patch":"plane",v.loops.size());
                for (auto& l:v.loops) { for (int id:l) std::fprintf(stderr," %d",id); std::fprintf(stderr," |"); }
                std::fprintf(stderr,"\n");
            }
        }
        g.parts=options.parts;
        g.deviation=std::max({g.deviation,A.deviation,B.deviation,approximation});
        if (options.parts && g.fields.empty()) return g; // nothing left: empty (the API checks that)
        g.check();
        return g;
    };
    // Without coincident faces nothing above depends on the choice between intersection and difference.
    auto none=[](const auto& lists) { return std::all_of(lists.begin(),lists.end(),[](const auto& l) { return l.empty(); }); };
    if (options.difference && kind=='*' && none(partners) && none(lateral) && none(extra) && std::count(away.begin(),away.end(),0)==std::ptrdiff_t(away.size()))
        try { *options.difference=result('-'); }
        catch (const std::exception&) {} // the difference by itself tells why
    return result(kind);
}

Solid unite(const Solid& A,const Solid& B) { return boolean(A,B,'+'); }

bool separated(const Solid& a,const Solid& b) {
    using D3=std::array<double,3>;
    auto arr=[](P x){ return D3{x.x,x.y,x.z}; };
    // All poles that enclose a solid (the convex hull of every edge and patch, with positive weights).
    auto poles=[&](const Solid& g,std::vector<D3>& out)->bool {
        for (auto& r:g.edges) {
            for (double w:r.curve.w) if (!(w>0)) return false;
            for (P q:r.curve.p) out.push_back(arr(q));
        }
        for (auto& v:g.fields) if (v.patch.gu) {
            for (auto& row:v.patch.w) for (double w:row) if (!(w>0)) return false;
            for (auto& row:v.patch.p) for (P q:row) out.push_back(arr(q));
        }
        std::stable_sort(out.begin(),out.end());
        out.erase(std::unique(out.begin(),out.end()),out.end());
        return !out.empty();
    };
    std::vector<D3> pa,pb;
    if (!poles(a,pa) || !poles(b,pb)) return false;
    // A plane perpendicular to a coordinate axis: the poles of a end at most where those of b start (compared
    // exactly).
    for (int k=0;k<3;++k) {
        double ha=-1e300,la=1e300,hb=-1e300,lb=1e300;
        for (auto& q:pa) { ha=std::max(ha,q[std::size_t(k)]); la=std::min(la,q[std::size_t(k)]); }
        for (auto& q:pb) { hb=std::max(hb,q[std::size_t(k)]); lb=std::min(lb,q[std::size_t(k)]); }
        if (ha<=lb || hb<=la) return true;
    }
    // All poles on one side (or on the plane): 1 or -1, 2 all on the plane, 0 on both sides.
    auto flank=[](const D3& x,const D3& y,const D3& z,const std::vector<D3>& q)->int {
        int upper=0,lower=0;
        for (auto& p:q) {
            const int s=exact::orient3d(x.data(),y.data(),z.data(),p.data());
            upper+=s>0; lower+=s<0;
            if (upper && lower) return 0;
        }
        return upper?1:lower?-1:2;
    };
    auto separates=[&](const D3& x,const D3& y,const D3& z) {
        const int ka=flank(x,y,z,pa);
        if (ka!=1 && ka!=-1) return false;
        return flank(x,y,z,pb)==-ka;
    };
    // Three exact points of a planar face: its surface if its axes lie along the coordinate axes, otherwise the
    // poles of its edges (the farthest point and the point with the largest area).
    auto three=[&](const Solid& g,const Field& v,std::array<D3,3>& d)->bool {
        if (v.analytic && v.analytic->kind==0 && axes_exact(*v.analytic)) {
            const auto& x=*v.analytic;
            d={arr(x.o),arr(x.o+x.x),arr(x.o+cross(x.z,x.x))};
            return norm(cross(x.x,cross(x.z,x.x)))>0;
        }
        std::vector<P> q;
        for (auto& l:v.loops) for (int id:l) for (P x:g.edges[std::size_t(std::abs(id)-1)].curve.p) q.push_back(x);
        if (q.size()<3) return false;
        std::size_t i=0,j=0;
        double li=0,lj=0;
        for (std::size_t k=1;k<q.size();++k) if (norm(q[k]-q[0])>li) { li=norm(q[k]-q[0]); i=k; }
        for (std::size_t k=1;k<q.size();++k) if (norm(cross(q[i]-q[0],q[k]-q[0]))>lj) { lj=norm(cross(q[i]-q[0],q[k]-q[0])); j=k; }
        if (!(lj>0)) return false;
        d={arr(q[0]),arr(q[i]),arr(q[j])};
        // All edge poles in that plane (exact), otherwise it is not a plane we know.
        for (P x:q) if (exact::orient3d(d[0].data(),d[1].data(),d[2].data(),arr(x).data())!=0) return false;
        return true;
    };
    for (const Solid* g:{&a,&b}) for (auto& v:g->fields) if (!v.patch.gu) {
        std::array<D3,3> d;
        if (three(*g,v,d) && separates(d[0],d[1],d[2])) return true;
    }
    // Two straight edges that lie in one plane (e.g. crossing edges that touch): the plane through both.
    for (auto& ra:a.edges) {
        if (ra.curve.p.size()!=2 || ra.curve.g!=1) continue;
        const D3 a0=arr(ra.curve.p[0]),a1=arr(ra.curve.p[1]);
        for (auto& rb:b.edges) {
            if (rb.curve.p.size()!=2 || rb.curve.g!=1) continue;
            const D3 b0=arr(rb.curve.p[0]),b1=arr(rb.curve.p[1]);
            if (exact::orient3d(a0.data(),a1.data(),b0.data(),b1.data())!=0) continue;
            for (const D3& c:{b0,b1}) {
                const double u[3]={a1[0]-a0[0],a1[1]-a0[1],a1[2]-a0[2]};
                // c not on the line a0 a1: the plane (a0, a1, c) is determined.
                const double w[3]={c[0]-a0[0],c[1]-a0[1],c[2]-a0[2]};
                if (!(std::abs(u[1]*w[2]-u[2]*w[1])+std::abs(u[2]*w[0]-u[0]*w[2])+std::abs(u[0]*w[1]-u[1]*w[0])>0)) continue;
                if (separates(a0,a1,c)) return true;
                break;
            }
        }
    }
    return false;
}

Solid together(const std::vector<Solid>& parts) {
    Solid g;
    for (auto& d:parts) {
        const Id p0=Id(g.points.size()),r0=Id(g.edges.size());
        g.points.insert(g.points.end(),d.points.begin(),d.points.end());
        for (auto e:d.edges) { e.a+=p0; e.b+=p0; g.edges.push_back(std::move(e)); }
        for (auto v:d.fields) {
            for (auto& l:v.loops) for (int& id:l) id=id>0?id+int(r0):id-int(r0);
            for (int& id:v.side) if (id) id=id>0?id+int(r0):id-int(r0);
            g.fields.push_back(std::move(v));
        }
        g.deviation=std::max(g.deviation,d.deviation);
    }
    return g;
}

Solid build(const W& ops) {
    require(ops.kind=='[' && !ops.a.empty(),"patch operation without steps");
    auto& first=ops.a[0].a;
    require(first.size()==2 && first[0].s=="patches","first operation must be patches");
    Solid g=sew(first[1]);
    for (std::size_t i=1;i<ops.a.size();++i) {
        auto& op=ops.a[i].a;
        require(op.size()==2 && op[0].s=="add" && op[1].kind=='[' && op[1].a.size()==2 && op[1].a[0].s=="patches",
            "only plus with a patch solid supported");
        g=unite(g,sew(op[1].a[1]));
    }
    return g;
}
}
