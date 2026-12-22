// Section expressions: the solid itself, its offset (growing and shrinking), a difference, and the draft of chosen
// walls.
#include "offset/offset_internal.h"
#include "core/types.h"
#include <algorithm>
#include <cmath>
#include "core/libm.h"

namespace wkern::noffset {
namespace {
constexpr double pi=3.14159265358979323846;
constexpr long long SHEET=100000000LL; // key = sheet * SHEET + generator * 4 + zone

// Parallel element at distance s to the right (outward). A counter-clockwise arc grows, a clockwise one shrinks; past
// its center it reverses (radius |r - s| on the opposite side).
bool translate(const El& e,double s,El& out,double tol) {
    if (!e.arc) {
        Q n=right(e.touch(0));
        out=segment(e.a+n*s,e.b+n*s);
        return true;
    }
    double rr=e.dh>0?e.r+s:e.r-s;
    if (std::abs(rr)<=tol) return false;
    out=e;
    double k=rr/e.r;
    out.a=e.c+(e.a-e.c)*k;
    out.b=e.c+(e.b-e.c)*k;
    out.r=std::abs(rr);
    if (rr<0) out.h0=e.h0+pi;
    out.key=-1; out.around=false; out.reverse_side=rr<0;
    return true;
}
// Turning angle of the loop at the vertex after element i (positive: to the left, a convex corner).
double rotate(const El& in,const El& out) {
    Q t1=in.touch(1),t2=out.touch(0);
    return dmath::atan2(cross(t1,t2),dot(t1,t2));
}

Surface face(P o,P n) { Surface d; d.kind=Surface::plane; d.o=o; d.z=n; d.x=std::abs(n.z)<.9?free11::cross(n,P{0,0,1}):P{1,0,0}; return d; }
P unit(P a) { double l=free11::norm(a); require(l>0,"offset: zero direction"); return a/l; }
Surface wall(const Layers& L,const El& e) {
    if (!e.arc) return face(L.three(e.a,0),L.direction(right(e.touch(0))));
    Surface d; d.kind=Surface::cylinder; d.o=L.three(e.c,0); d.z=L.a; d.x=L.e1; d.r=e.r;
    return d;
}

struct Distance : Expr {
    const Layers& L;
    double d;
    bool shrink;
    long long sheet;
    double tol,tolz;
    std::vector<std::vector<Loop>> raw_loop; // per layer, reversed when shrinking (the complement)
    struct Gen { int low,loop,el; bool angle; };
    std::vector<Gen> gens;
    std::vector<std::vector<std::vector<int>>> index; // [layer][loop][el] -> generator of the element
    std::vector<std::vector<std::vector<char>>> sphere;  // [layer][loop][el]: convex corner after el

    Distance(const Layers& l,double distance,bool k,int b):L(l),d(distance),shrink(k),sheet(b) {
        tol=1e-12*L.size; tolz=1e-12*L.size; test_size=1e-7*L.size;
        for (std::size_t j=0;j<L.layers.size();++j) {
            auto loop=L.layers[j].loops;
            if (shrink) for (auto& x:loop) {
                Loop y;
                for (auto i=x.size();i>0;--i) y.push_back(x[i-1].times());
                x=y;
            }
            raw_loop.push_back(loop);
            auto& ix=index.emplace_back();
            auto& bl=sphere.emplace_back();
            for (std::size_t m=0;m<loop.size();++m) {
                auto& iy=ix.emplace_back();
                auto& by=bl.emplace_back();
                for (std::size_t i=0;i<loop[m].size();++i) {
                    iy.push_back(int(gens.size()));
                    gens.push_back({int(j),int(m),int(i),false});
                    bool b2=rotate(loop[m][i],loop[m][(i+1)%loop[m].size()])>1e-9;
                    by.push_back(b2);
                    if (b2) gens.push_back({int(j),int(m),int(i),true});
                }
            }
        }
    }
    // Distance s of layer j at height z and the zone (0 beside, 1 above, 2 below); false if the layer is further than
    // d. On the cap (s = 0) the side counts.
    bool state(int j,double z,int side,double& s,int& zone) const {
        const double z0=L.layers[j].z0,z1=L.layers[j].z1;
        if (z>z0+tolz && z<z1-tolz) { s=d; zone=0; return true; }
        if (std::abs(z-z1)<=tolz) { s=d; zone=side>0?1:0; return true; }
        if (std::abs(z-z0)<=tolz) { s=d; zone=side<0?2:0; return true; }
        double u;
        if (z>z1) { u=z-z1; zone=1; } else { u=z0-z; zone=2; }
        if (u<d-tolz) { s=std::sqrt(d*d-u*u); return true; }
        if (u<=d+tolz) {
            // Inside a slab (side 0, the middle is more than tolz/2 from every slab bound): the exact comparison, not
            // the cap. Otherwise a slab thinner than 2 tolz next to the cap height missed the layer (a buried post
            // just below the offset of the plate: the plate vanished from the section).
            if (side==0) {
                if (!(u<d)) return false;
                s=std::sqrt(d*d-u*u); return true;
            }
            if (!(zone==1?side<0:side>0)) return false;
            s=0; return true;
        }
        return false;
    }
    double s_zone(int j,int zone,double z) const {
        if (zone==0) return d;
        // The cap of the layer grown by d lies at z1 + d (z0 - d), the height heights() constructs: there the rim
        // (the tube or ball around the layer's edge) meets the cap with s = 0 exactly (Rossignac and Requicha 1986,
        // 2.6: the cap is the normal offset of the layer's face). Recomputing s from u = z - z1 lost that: z is the
        // double nearest to z1 + d, so d^2 - u^2 is a rounding error and its root ~1e-8 mm, an outline grown by that
        // with corner arcs too short to keep (an open loop in the cap). Decided on the construction, not on a margin.
        if (zone==1 && z==L.layers[j].z1+d) return 0;
        if (zone==2 && z==L.layers[j].z0-d) return 0;
        double u=zone==1?z-L.layers[j].z1:L.layers[j].z0-z;
        return std::sqrt(std::max(0.,d*d-u*u));
    }
    bool make(const Gen& g,double s,El& out) const {
        const auto& loop=raw_loop[g.low][g.loop];
        const El& e=loop[g.el];
        if (!g.angle) return translate(e,s,out,tol);
        if (s<=tol) return false;
        El a,b;
        if (!translate(e,s,a,tol) || !translate(loop[(g.el+1)%loop.size()],s,b,tol)) return false;
        out=circular_arc(e.b,s,a.b,b.a,1);
        return true;
    }
    void raw(double z,int side,std::vector<El>& out) const override {
        for (std::size_t j=0;j<raw_loop.size();++j) {
            double s; int zone;
            if (!state(int(j),z,side,s,zone)) continue;
            for (std::size_t m=0;m<raw_loop[j].size();++m) {
                const auto& loop=raw_loop[j][m];
                std::vector<El> off(loop.size());
                std::vector<char> ok(loop.size());
                for (std::size_t i=0;i<loop.size();++i) ok[i]=translate(loop[i],s,off[i],tol);
                for (std::size_t i=0;i<loop.size();++i) {
                    int g=index[j][m][i];
                    if (ok[i]) { off[i].key=sheet*SHEET+g*4+zone; out.push_back(off[i]); }
                    std::size_t n=(i+1)%loop.size();
                    if (sphere[j][m][i] && s>tol && ok[i] && ok[n]) {
                        El h=circular_arc(loop[i].b,s,off[i].b,off[n].a,1);
                        h.key=sheet*SHEET+(g+1)*4+zone;
                        out.push_back(h);
                    }
                }
            }
        }
    }
    bool in(Q x,double z,int side) const override {
        if (shrink) {
            const double zb=L.layers.front().z0,zt=L.layers.back().z1;
            double u=z-zb;
            if (u<d-tolz || (std::abs(u-d)<=tolz && side<0)) return false;
            u=zt-z;
            if (u<d-tolz || (std::abs(u-d)<=tolz && side>0)) return false;
        }
        for (std::size_t j=0;j<L.layers.size();++j) {
            double s; int zone;
            if (!state(int(j),z,side,s,zone)) continue;
            const auto& R=L.layers[j].loops;
            bool bin=inner(R,x);
            if (!shrink && (bin || edge_distance(R,x)<s)) return true;
            if (shrink && (!bin || edge_distance(R,x)<s)) return false;
        }
        return shrink;
    }
    // Global on distance: a point of a candidate lies on the boundary if no layer is closer than its s. The grown
    // region lies on the side of the generator.
    int edge(const El& e,double t0,double t1,double z,int side) const override {
        const double eps=1e-13*L.size;
        if (shrink) {
            const double zb=L.layers.front().z0,zt=L.layers.back().z1;
            if (z-zb<d-tolz || zt-z<d-tolz) return 0;
        }
        Q m=e.point((t0+t1)/2);
        for (std::size_t j=0;j<L.layers.size();++j) {
            double s; int zone;
            if (!state(int(j),z,side,s,zone)) continue;
            const auto& R=L.layers[j].loops;
            bool bin=inner(R,m);
            double a=(shrink?!bin:bin)?0:edge_distance(R,m);
            if (a<s-eps) return 0;
        }
        int side_gen=e.reverse_side?-1:1;
        return shrink?-side_gen:side_gen;
    }
    El element(long long key,double z) const override {
        long long r=key-sheet*SHEET;
        const Gen& g=gens.at(std::size_t(r/4));
        const int zone=int(r%4);
        El e;
        if (!make(g,s_zone(g.low,zone,z),e)) {
            // Degenerate (radius zero): a point in place.
            const auto& loop=raw_loop[g.low][g.loop];
            Q p=g.angle?loop[g.el].b:loop[g.el].c;
            e=segment(p,p);
        }
        e.key=key;
        return e;
    }
    Surface surface(long long key) const override {
        long long r=key-sheet*SHEET;
        const Gen& g=gens.at(std::size_t(r/4));
        const int zone=int(r%4);
        const auto& loop=raw_loop[g.low][g.loop];
        const El& e=loop[g.el];
        Surface D;
        if (zone==0) {
            if (g.angle) { D.kind=Surface::cylinder; D.o=L.three(e.b,0); D.z=L.a; D.x=L.e1; D.r=d; return D; }
            El f;
            require(translate(e,d,f,tol),"offset: degenerate wall");
            return wall(L,f);
        }
        const double zt=zone==1?L.layers[g.low].z1:L.layers[g.low].z0;
        if (g.angle) { D.kind=Surface::sphere; D.o=L.three(e.b,zt); D.z=L.a; D.x=L.e1; D.r=d; return D; }
        if (!e.arc) {
            D.kind=Surface::cylinder; D.o=L.three(e.a,zt); D.z=unit(L.direction(e.b-e.a)); D.x=L.a; D.r=d;
            return D;
        }
        D.kind=Surface::torus; D.o=L.three(e.c,zt); D.z=L.a; D.x=L.e1; D.R=e.r; D.r=d;
        return D;
    }
    void height_list(std::vector<double>& out) const override {
        for (auto& l:L.layers) for (double z:{l.z0,l.z1,l.z0-d,l.z0+d,l.z1-d,l.z1+d}) out.push_back(z);
    }
};

struct Solid : Expr {
    const Layers& L;
    long long sheet;
    double tolz;
    std::vector<std::vector<std::vector<int>>> index;
    struct Gen { int low,loop,el; };
    std::vector<Gen> gens;
    Solid(const Layers& l,int b):L(l),sheet(b) {
        tolz=1e-12*L.size; test_size=1e-7*L.size;
        for (std::size_t j=0;j<L.layers.size();++j) {
            auto& ix=index.emplace_back();
            for (std::size_t m=0;m<L.layers[j].loops.size();++m) {
                auto& iy=ix.emplace_back();
                for (std::size_t i=0;i<L.layers[j].loops[m].size();++i) {
                    iy.push_back(int(gens.size()));
                    gens.push_back({int(j),int(m),int(i)});
                }
            }
        }
    }
    void raw(double z,int side,std::vector<El>& out) const override {
        int j=low_on(L,z,side,tolz);
        if (j<0) return;
        for (std::size_t m=0;m<L.layers[j].loops.size();++m)
            for (std::size_t i=0;i<L.layers[j].loops[m].size();++i) {
                El e=L.layers[j].loops[m][i];
                e.key=sheet*SHEET+index[j][m][i]*4;
                e.around=false;
                out.push_back(e);
            }
    }
    bool in(Q x,double z,int side) const override {
        int j=low_on(L,z,side,tolz);
        return j>=0 && inner(L.layers[j].loops,x);
    }
    El element(long long key,double) const override {
        const Gen& g=gens.at(std::size_t((key-sheet*SHEET)/4));
        El e=L.layers[g.low].loops[g.loop][g.el];
        e.key=key; e.around=false;
        return e;
    }
    Surface surface(long long key) const override {
        const Gen& g=gens.at(std::size_t((key-sheet*SHEET)/4));
        return wall(L,L.layers[g.low].loops[g.loop][g.el]);
    }
    void height_list(std::vector<double>& out) const override {
        for (auto& l:L.layers) { out.push_back(l.z0); out.push_back(l.z1); }
    }
};

struct Difference : Expr {
    std::unique_ptr<Expr> A,B;
    long long bound; // keys of B start at bound
    void raw(double z,int side,std::vector<El>& out) const override { A->raw(z,side,out); B->raw(z,side,out); }
    bool in(Q x,double z,int side) const override { return A->in(x,z,side) && !B->in(x,z,side); }
    const Expr& from(long long s) const { return s>=bound?*B:*A; }
    // A boundary piece of A stays outside B, a boundary piece of B inside A (reversed).
    int edge(const El& e,double t0,double t1,double z,int side) const override {
        Q m=e.point((t0+t1)/2);
        if (e.key<bound) {
            int r=A->edge(e,t0,t1,z,side);
            return r && !B->in(m,z,side)?r:0;
        }
        int r=B->edge(e,t0,t1,z,side);
        return r && A->in(m,z,side)?-r:0;
    }
    El element(long long s,double z) const override { return from(s).element(s,z); }
    Surface surface(long long s) const override { return from(s).surface(s); }
    void height_list(std::vector<double>& out) const override { A->height_list(out); B->height_list(out); }
};

struct Half : Expr {
    std::unique_ptr<Expr> A;
    double z0,tolz;
    bool below;
    bool beyond(double z,int side) const { return below?z>z0 || (z==z0 && side>0):z<z0 || (z==z0 && side<0); }
    void raw(double z,int side,std::vector<El>& out) const override { if (!beyond(z,side)) A->raw(z,side,out); }
    bool in(Q x,double z,int side) const override { return !beyond(z,side) && A->in(x,z,side); }
    int edge(const El& e,double t0,double t1,double z,int side) const override { return beyond(z,side)?0:A->edge(e,t0,t1,z,side); }
    El element(long long s,double z) const override { return A->element(s,z); }
    Surface surface(long long s) const override { return A->surface(s); }
    void height_list(std::vector<double>& out) const override {
        std::vector<double> h;
        A->height_list(h);
        for (double z:h) if (!beyond(z,0) && std::abs(z-z0)>tolz) out.push_back(z);
        out.push_back(z0);
    }
};

// Draft: at height z every chosen element shifts parallel by s = k (z - z0) outward; the vertices lie on the
// intersection of the shifted neighbors (a tangent chain stays tangent).
struct Draft : Expr {
    const Layers& L;
    std::vector<std::vector<std::vector<double>>> fast; // [layer][loop][el]: k or 0
    double z0;
    long long sheet;
    double tol,tolz;
    std::vector<std::vector<std::vector<int>>> index;
    struct Gen { int low,loop,el; };
    std::vector<Gen> gens;
    Draft(const Layers& l,const std::vector<char>& chosen,double k,double neutral,int b):L(l),z0(neutral),sheet(b) {
        tol=1e-12*L.size; tolz=1e-12*L.size; test_size=1e-7*L.size;
        for (std::size_t j=0;j<L.layers.size();++j) {
            auto& sj=fast.emplace_back();
            auto& ix=index.emplace_back();
            for (std::size_t m=0;m<L.layers[j].loops.size();++m) {
                auto& sm=sj.emplace_back();
                auto& iy=ix.emplace_back();
                for (std::size_t i=0;i<L.layers[j].loops[m].size();++i) {
                    int f=L.layers[j].face[m][i];
                    sm.push_back(f>=0 && std::size_t(f)<chosen.size() && chosen[f]?k:0.);
                    iy.push_back(int(gens.size()));
                    gens.push_back({int(j),int(m),int(i)});
                }
            }
        }
    }
    // The loops of layer j at height z.
    std::vector<Loop> pull(int j,double z) const {
        std::vector<Loop> out;
        for (std::size_t m=0;m<L.layers[j].loops.size();++m) {
            const auto& loop=L.layers[j].loops[m];
            const std::size_t n=loop.size();
            std::vector<El> M(n);
            std::vector<double> s(n);
            for (std::size_t i=0;i<n;++i) {
                s[i]=fast[j][m][i]*(z-z0);
                require(translate(loop[i],s[i],M[i],tol),"draft: a wall vanishes");
            }
            std::vector<Q> J(n); // J[i]: vertex after element i
            for (std::size_t i=0;i<n;++i) {
                std::size_t v=(i+1)%n;
                if (std::abs(rotate(loop[i],loop[v]))<1e-9 && std::abs(s[i]-s[v])<=tol) { J[i]=M[i].b; continue; }
                std::vector<Cut> x;
                intersection_points(M[i],M[v],x,tol,true);
                require(!x.empty(),"draft: shifted walls do not intersect");
                Q ref=loop[i].b;
                std::size_t best=0;
                for (std::size_t q=1;q<x.size();++q) if (length(x[q].p-ref)<length(x[best].p-ref)) best=q;
                J[i]=x[best].p;
            }
            Loop l;
            for (std::size_t i=0;i<n;++i) {
                Q a=J[(i+n-1)%n],b=J[i];
                El e;
                if (!M[i].arc) {
                    e=segment(a,b);
                    require(dot(b-a,loop[i].b-loop[i].a)>0,"draft: a wall reverses (the shape changes)");
                } else {
                    e=circular_arc(M[i].c,M[i].r,a,b,M[i].dh>0?1:-1);
                    require(std::abs(e.dh-M[i].dh)<pi,"draft: an arc reverses (the shape changes)");
                }
                e.key=sheet*SHEET+index[j][m][i]*4;
                l.push_back(e);
            }
            out.push_back(std::move(l));
        }
        return out;
    }
    void raw(double z,int side,std::vector<El>& out) const override {
        int j=low_on(L,z,side,tolz);
        if (j<0) return;
        for (auto& l:pull(j,z)) for (auto& e:l) out.push_back(e);
    }
    bool in(Q x,double z,int side) const override {
        int j=low_on(L,z,side,tolz);
        return j>=0 && inner(pull(j,z),x);
    }
    El element(long long key,double z) const override {
        const Gen& g=gens.at(std::size_t((key-sheet*SHEET)/4));
        int j=g.low;
        double zz=std::clamp(z,L.layers[j].z0,L.layers[j].z1);
        El e=pull(j,zz)[g.loop][g.el];
        e.key=key; e.around=false;
        return e;
    }
    Surface surface(long long key) const override {
        const Gen& g=gens.at(std::size_t((key-sheet*SHEET)/4));
        const El& e=L.layers[g.low].loops[g.loop][g.el];
        const double k=fast[g.low][g.loop][g.el];
        if (k==0) return wall(L,e);
        if (!e.arc) {
            P n=L.direction(right(e.touch(0)));
            return face(L.three(e.a,z0),unit(n-L.a*k));
        }
        Surface D;
        // The axis points to the larger radius (a positive half apex angle, as STEP requires).
        const double t=e.dh>0?k:-k;
        D.kind=Surface::cone; D.o=L.three(e.c,z0); D.z=L.a*(t>0?1.:-1.); D.x=L.e1; D.r=e.r;
        D.angle=dmath::atan(std::abs(t));
        return D;
    }
    void height_list(std::vector<double>& out) const override {
        for (auto& l:L.layers) { out.push_back(l.z0); out.push_back(l.z1); }
    }
    std::vector<rolling_ball::Touch> touch(const Hull& r) const {
        std::vector<rolling_ball::Touch> out;
        auto of=[&](int f) { return rolling_ball::analytic(r.faces[std::size_t(f)].d,r.faces[std::size_t(f)].sense); };
        for (std::size_t j=0;j<fast.size();++j) for (std::size_t m=0;m<fast[j].size();++m) {
            const auto& face_of=L.layers[j].face[m];
            for (std::size_t i=0,n=fast[j][m].size();i<n;++i) {
                const std::size_t v=(i+1)%n;
                if (fast[j][m][i]!=fast[j][m][v] || face_of[i]<0 || face_of[v]<0 || face_of[i]==face_of[v]) continue;
                if (rolling_ball::tangent(r,of(face_of[i]),of(face_of[v])))
                    out.push_back({surface(sheet*SHEET+index[j][m][i]*4),surface(sheet*SHEET+index[j][m][v]*4)});
            }
        }
        return out;
    }
};
}

int Expr::edge(const El& e,double t0,double t1,double z,int side) const {
    return test_category([&](Q x) { return in(x,z,side); },e,t0,t1,test_size);
}

std::unique_ptr<Expr> distance_sheet(const Layers& L,double d,bool shrink,int sheet) {
    return std::make_unique<Distance>(L,d,shrink,sheet);
}
std::unique_ptr<Expr> solid_sheet(const Layers& L,int sheet) { return std::make_unique<Solid>(L,sheet); }
std::unique_ptr<Expr> difference(std::unique_ptr<Expr> a,std::unique_ptr<Expr> b,int sheet_b) {
    auto v=std::make_unique<Difference>();
    v->A=std::move(a); v->B=std::move(b);
    v->bound=sheet_b*SHEET;
    v->test_size=v->A->test_size;
    return v;
}
std::unique_ptr<Expr> half_sheet(std::unique_ptr<Expr> a,double z0,bool below,double tolz) {
    auto v=std::make_unique<Half>();
    v->test_size=a->test_size;
    v->A=std::move(a); v->z0=z0; v->below=below; v->tolz=tolz;
    return v;
}
std::unique_ptr<Expr> draft_sheet(const Layers& L,const std::vector<char>& chosen,double k,double z0,int sheet) {
    return std::make_unique<Draft>(L,chosen,k,z0,sheet);
}
std::vector<rolling_ball::Touch> draft_touch(const Hull& r,const Layers& L,const std::vector<char>& chosen,double k,double z0) {
    return Draft(L,chosen,k,z0,0).touch(r);
}

namespace {
// A fixed shape per layer (independent of the height inside the layer): the loops are made once. Every element carries
// its own surface (a shifted wall stays a plane or cylinder).
void require_s(bool ok,const std::string& reason) { if (!ok) require(false,reason.c_str()); }
struct FixedLayers : Expr {
    const Layers& L;
    long long sheet;
    double tolz;
    std::vector<std::vector<Loop>> loops; // per layer
    struct Gen { int low,loop,el; };
    std::vector<Gen> gens;
    FixedLayers(const Layers& l,int b):L(l),sheet(b) { tolz=1e-12*L.size; test_size=1e-7*L.size; }
    void ordinal() {
        for (std::size_t j=0;j<loops.size();++j) for (std::size_t m=0;m<loops[j].size();++m)
            for (std::size_t i=0;i<loops[j][m].size();++i) {
                loops[j][m][i].key=sheet*SHEET+(long long)(gens.size())*4;
                loops[j][m][i].around=false;
                gens.push_back({int(j),int(m),int(i)});
            }
    }
    void raw(double z,int side,std::vector<El>& out) const override {
        const int j=low_on(L,z,side,tolz);
        if (j<0) return;
        for (auto& l:loops[std::size_t(j)]) for (auto& e:l) out.push_back(e);
    }
    bool in(Q x,double z,int side) const override {
        const int j=low_on(L,z,side,tolz);
        return j>=0 && inner(loops[std::size_t(j)],x);
    }
    El element(long long key,double) const override {
        const Gen& g=gens.at(std::size_t((key-sheet*SHEET)/4));
        El e=loops[std::size_t(g.low)][std::size_t(g.loop)][std::size_t(g.el)];
        e.key=key; e.around=false;
        return e;
    }
    Surface surface(long long key) const override {
        const Gen& g=gens.at(std::size_t((key-sheet*SHEET)/4));
        return wall(L,loops[std::size_t(g.low)][std::size_t(g.loop)][std::size_t(g.el)]);
    }
    void height_list(std::vector<double>& out) const override {
        for (auto& l:L.layers) { out.push_back(l.z0); out.push_back(l.z1); }
    }
};
// The element from a to b on the surface of m (line or arc); it may not reverse with respect to old.
El between(const El& m,const El& old,Q a,Q b,double tol,const std::string& what) {
    require_s(length(b-a)>tol,what+": a wall vanishes");
    if (!m.arc) {
        require_s(dot(b-a,old.b-old.a)>0,what+": a wall reverses (the shape changes)");
        return segment(a,b);
    }
    El e=circular_arc(m.c,m.r,a,b,m.dh>0?1:-1);
    require_s(std::abs(e.dh-m.dh)<pi,what+": an arc reverses (the shape changes)");
    return e;
}
// The intersection point of the unbounded surfaces of x and y closest to ref.
bool intersection_point(const El& x,const El& y,Q ref,double tol,Q& out) {
    std::vector<Cut> s;
    intersection_points(x,y,s,tol,true);
    if (s.empty()) return false;
    std::size_t b=0;
    for (std::size_t q=1;q<s.size();++q) if (length(s[q].p-ref)<length(s[b].p-ref)) b=q;
    out=s[b].p;
    return true;
}
// Does y lie on the same surface as x and in the same sense (the same line or circle)?
bool same_surface(const El& x,const El& y,double tol) {
    if (x.arc!=y.arc) return false;
    if (!x.arc) {
        const Q t=x.b-x.a;
        const double l=length(t);
        return std::abs(cross(t,y.a-x.a))<=tol*l && std::abs(cross(t,y.b-x.a))<=tol*l && dot(t,y.b-y.a)>0;
    }
    return length(x.c-y.c)<=tol && std::abs(x.r-y.r)<=tol && (x.dh>0)==(y.dh>0);
}
bool chosen_el(const Layer& low,std::size_t m,std::size_t i,const std::vector<char>& chosen) {
    const int f=low.face[m][i];
    return f>=0 && std::size_t(f)<chosen.size() && chosen[std::size_t(f)];
}

struct Shifted : FixedLayers {
    Shifted(const Layers& l,const std::vector<char>& chosen,double d,int bl):FixedLayers(l,bl) {
        const double tol=1e-12*L.size;
        const std::string what="move faces";
        for (auto& low:L.layers) {
            auto& out=loops.emplace_back();
            for (std::size_t m=0;m<low.loops.size();++m) {
                const auto& loop=low.loops[m];
                const std::size_t n=loop.size();
                std::vector<El> M(n);
                std::vector<double> s(n);
                for (std::size_t i=0;i<n;++i) {
                    s[i]=chosen_el(low,m,i,chosen)?d:0.;
                    require_s(translate(loop[i],s[i],M[i],tol),what+": an arc vanishes");
                    require_s(!(M[i].arc && M[i].reverse_side),what+": an arc past its center");
                }
                std::vector<Q> J(n);
                for (std::size_t i=0;i<n;++i) {
                    const std::size_t v=(i+1)%n;
                    if (s[i]==0 && s[v]==0) { J[i]=loop[i].b; continue; }
                    if (std::abs(rotate(loop[i],loop[v]))<1e-9 && s[i]==s[v]) { J[i]=M[i].b; continue; }
                    require_s(intersection_point(M[i],M[v],loop[i].b,tol,J[i]),what+": shifted walls do not intersect");
                }
                Loop lu;
                for (std::size_t i=0;i<n;++i) {
                    const Q a=J[(i+n-1)%n],b=J[i];
                    if (s[i]==0 && length(a-loop[i].a)==0 && length(b-loop[i].b)==0) lu.push_back(loop[i]);
                    else lu.push_back(between(M[i],loop[i],a,b,tol,what));
                }
                out.push_back(std::move(lu));
            }
        }
        ordinal();
    }
};

struct Without : FixedLayers {
    Without(const Layers& l,const std::vector<char>& chosen,int bl):FixedLayers(l,bl) {
        const double tol=1e-12*L.size;
        const std::string what="delete faces";
        for (auto& low:L.layers) {
            auto& out=loops.emplace_back();
            for (std::size_t m=0;m<low.loops.size();++m) {
                const auto& loop=low.loops[m];
                const std::size_t n=loop.size();
                std::vector<char> away(n);
                std::size_t over=0;
                for (std::size_t i=0;i<n;++i) { away[i]=chosen_el(low,m,i,chosen); over+=!away[i]; }
                if (!over) {
                    // The whole loop goes: a hole closes; without an outer boundary nothing is left.
                    require_s(surface_area(loop)<0,what+": the whole outer boundary of a layer");
                    continue;
                }
                if (over==n) { out.push_back(loop); continue; }
                // Remaining elements in order, starting after a removed piece.
                std::size_t s0=0;
                while (!(!away[s0] && away[(s0+n-1)%n])) ++s0;
                std::vector<std::size_t> stay;
                for (std::size_t k=0;k<n;++k) if (!away[(s0+k)%n]) stay.push_back((s0+k)%n);
                const std::size_t nb=stay.size();
                // Per opening k (between stay[k] and stay[k+1]): the vertex, or merged (same surface).
                std::vector<Q> J(nb);
                std::vector<char> together(nb,0);
                for (std::size_t k=0;k<nb;++k) {
                    const std::size_t i=stay[k],v=stay[(k+1)%nb];
                    if ((i+1)%n==v) { J[k]=loop[i].b; continue; }
                    if (same_surface(loop[i],loop[v],tol)) { together[k]=1; continue; }
                    const Q ref=(loop[(i+1)%n].a+loop[(v+n-1)%n].b)*.5;
                    require_s(intersection_point(loop[i],loop[v],ref,tol,J[k]),what+": the neighbors do not intersect");
                }
                std::size_t k0=0;
                while (k0<nb && together[(k0+nb-1)%nb]) ++k0;
                require_s(k0<nb,what+": the loop collapses to one surface");
                Loop lu;
                for (std::size_t q=0;q<nb;) {
                    const std::size_t k=(k0+q)%nb;
                    std::size_t e=k,step=1;
                    while (together[e]) { e=(e+1)%nb; ++step; }
                    const std::size_t i=stay[k];
                    const Q a=J[(k+nb-1)%nb],bq=J[e];
                    if (e==k && length(a-loop[i].a)==0 && length(bq-loop[i].b)==0) lu.push_back(loop[i]);
                    else {
                        El old=loop[i];
                        old.b=loop[stay[e]].b;
                        lu.push_back(between(loop[i],old,a,bq,tol,what));
                    }
                    q+=step;
                }
                out.push_back(std::move(lu));
            }
        }
        ordinal();
    }
};
}

std::unique_ptr<Expr> shifted_sheet(const Layers& L,const std::vector<char>& chosen,double d,int sheet) {
    return std::make_unique<Shifted>(L,chosen,d,sheet);
}
std::unique_ptr<Expr> without_sheet(const Layers& L,const std::vector<char>& chosen,int sheet) {
    return std::make_unique<Without>(L,chosen,sheet);
}
}
