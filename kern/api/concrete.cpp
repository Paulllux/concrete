// Concrete: solids and operations on the kernel (see concrete.h and docs/API.md).
//
// Every operation goes to an existing route of the kernel, in the same recipe language as brep-bench:
//   - exact kernel (route/recipe.cpp: find_recipe; input_check.cpp: build_for_export; features: build_operation) for primitives,
//     booleans with a primitive, chamfer/fillet of straight edges, shell and offset;
//   - general B-rep with NURBS faces (nurbs::Solid) for the extrusion of a sketch (rolling_ball::extrusion),
//     loft (nurbs ruled surfaces, patches::sew_patches), booleans between arbitrary solids (patches::boolean) and
//     fillet/chamfer with the rolling ball (rolling_ball::fillet_edges, chamfer_edges);
//   - sweep along a path (body_sweep).
// Transitions between the representations go through our own STEP output, like the route "rond".
#include "concrete_internal.h"
#include "concrete_parity.h"
#include "../src/exact/orientation.h"
#include "../src/route/input_check.h"
#include "../src/boolean/patches.h"
#include "../src/solids/mass.h"
#include "../src/features/feature_model.h"
#include "../src/blend/rolling_ball.h"
#include "../src/sweep/sketch_arc.h"
#include "../src/io/step.h"
#include "../src/topology/stl.h"
#include "../src/features/output.h"
#include "../src/features/profile_sweep.h"
#include "../src/core/libm.h"
#include "../src/route/recipe.h"
#include "../src/core/recipe_json.h"
#include <algorithm>
#include <atomic>
#include <charconv>
#include <cmath>
#include <filesystem>
#include <limits>

namespace concrete {
namespace {
using wkern::Unsupported;
namespace nurbs=wkern::nurbs;
using NP=wkern::free11::P;

NP np(P p) { return {p.x,p.y,p.z}; }
P cp(NP p) { return {p.x,p.y,p.z}; }
P operator+(P a,P b) { return {a.x+b.x,a.y+b.y,a.z+b.z}; }
P operator-(P a,P b) { return {a.x-b.x,a.y-b.y,a.z-b.z}; }
P operator*(P a,double k) { return {a.x*k,a.y*k,a.z*k}; }
double dot(P a,P b) { return a.x*b.x+a.y*b.y+a.z*b.z; }
P cross(P a,P b) { return {a.y*b.z-a.z*b.y,a.z*b.x-a.x*b.z,a.x*b.y-a.y*b.x}; }
double length(P a) { return std::sqrt(dot(a,a)); }

void require(bool ok,const std::string& reason) { if (!ok) throw Error(reason); }

// Shortest decimal notation that reads back as the same double (the recipe reader is decimally exact).
std::string number(double x) {
    require(std::isfinite(x),"size is not a finite number");
    if (x==0) return "0";
    char b[40];
    auto r=std::to_chars(b,b+sizeof b,x);
    return std::string(b,r.ptr);
}
std::string point(P p) { return "["+number(p.x)+","+number(p.y)+","+number(p.z)+"]"; }

// Input on a grid (once, deterministic; after that the kernel is exact). A direction from a script carries
// floating-point noise: cos 90° = 6e-17 turns an axis along y into one skewed by 6e-17 rad, and the exact
// kernel must then decide a tangency at 1e-16. The direction is scaled until its largest component is 1 and
// every component is put on the 1e-12 grid (written as an exact decimal); a rotation angle on the grid of 1e-9
// degree. Like the lengths on the µm and nm grid (model.cpp).
P direction_on_grid(P a) {
    const double m=std::max({std::abs(a.x),std::abs(a.y),std::abs(a.z)});
    require(m>0 && std::isfinite(m),"zero direction");
    auto r=[&](double x) { const double y=std::nearbyint(x/m*1e12)/1e12; return y==0?0.:y; };
    return {r(a.x),r(a.y),r(a.z)};
}
double corner_on_grid(double degrees) {
    require(std::isfinite(degrees),"angle is not a finite number");
    const double y=std::nearbyint(degrees*1e9)/1e9;
    return y==0?0.:y;
}



// Every error of a route as Error, prefixed with the operation.
template<class F> auto capture(const std::string& what,F f) -> decltype(f()) {
    try { return f(); }
    catch (const Error&) { throw; }
    catch (const std::exception& e) { throw Error(what+": "+e.what()); }
}

// Our own STEP output (the text from f) back as a hull (like the route "rond"). In memory: the same text as in
// a file and the same reader, without a temporary file (which took most of the time in a project).
template<class F> wkern::rolling_ball::Hull via_step(F text,bool multiple) {
    return wkern::rolling_ball::read_step_text(text(),multiple);
}
nurbs::Solid to_shell(const wkern::rolling_ball::Hull& hull) {
    auto parts=wkern::rolling_ball::parts(hull);
    if (parts.size()==1) return wkern::rolling_ball::solid(parts[0]);
    std::vector<nurbs::Solid> out;
    for (auto& d:parts) out.push_back(wkern::rolling_ball::solid(d));
    return wkern::patches::together(out);
}

std::shared_ptr<State> freeform(nurbs::Solid g) {
    auto t=std::make_shared<State>();
    g.check();
    t->shell=std::make_shared<const nurbs::Solid>(std::move(g));
    return t;
}

// Recipe through the exact kernel, in the runner's order: first the feature model (edge operations, shell,
// offset ...), otherwise the B-rep of build_for_export. A skipped choice is a refusal.
std::shared_ptr<State> exact(std::vector<ExactOp> ops) {
    std::string bank="[{\"naam\":\"lichaam\",\"ops\":[";
    for (std::size_t i=0;i<ops.size();++i) bank+=(i?",":"")+ops[i].json();
    bank+="]}]";
    wkern::FeatRecipe extra;
    auto make=wkern::find_recipe(bank,"lichaam",&extra,nullptr);
    if (!make) throw Unsupported("recipe unreadable");
    auto t=std::make_shared<State>();
    if (extra) if (auto m=wkern::feat::build_operation(extra())) {
        const double v=wkern::feat::filleted(m->volume),a=wkern::feat::filleted(m->area);
        if (!(v>0 && a>0 && std::isfinite(v) && std::isfinite(a))) throw Unsupported("empty bound after the operation");
        t->model=std::make_shared<const wkern::feat::Model>(std::move(*m));
        t->ops=std::move(ops);
        return t;
    }
    auto b=wkern::build_for_export(make());
    if (!b.ignored.empty()) throw Unsupported("choice skipped: "+b.ignored.front().reason);
    t->brep=std::make_shared<const wkern::BRep>(std::move(b));
    t->ops=std::move(ops);
    return t;
}

const State& full(const std::shared_ptr<const State>& t,const char* what) {
    require(t!=nullptr,std::string(what)+": empty solid");
    return *t;
}

// Rigid motion of the shell: x -> R x + d.
struct Motion {
    double r[3][3]={{1,0,0},{0,1,0},{0,0,1}};
    NP d;
    NP rotate(NP p) const { return {r[0][0]*p.x+r[0][1]*p.y+r[0][2]*p.z,r[1][0]*p.x+r[1][1]*p.y+r[1][2]*p.z,
                                   r[2][0]*p.x+r[2][1]*p.y+r[2][2]*p.z}; }
    NP operator()(NP p) const { return rotate(p)+d; }
};
Motion rotation(P point,P axis,double degrees) {
    const double l=length(axis);
    require(l>0,"rotation: zero axis");
    axis=axis*(1/l);
    const double a=degrees*wkern::pi_d/180;
    double c=wkern::dmath::cos(a),s=wkern::dmath::sin(a);
    // Multiples of 90 degrees exactly, so axes stay on axes.
    for (double* x:{&c,&s}) if (std::abs(*x)<1e-15) *x=0; else if (std::abs(std::abs(*x)-1)<1e-15) *x=*x>0?1:-1;
    Motion b;
    const double u[3]={axis.x,axis.y,axis.z};
    for (int i=0;i<3;++i) for (int j=0;j<3;++j) {
        double e=(1-c)*u[i]*u[j]+(i==j?c:0);
        const int k=3-i-j;
        if (i!=j) e+=((j==(i+1)%3)?-1:1)*s*u[k];
        b.r[i][j]=e;
    }
    const NP q=np(point);
    b.d=q-b.rotate(q);
    return b;
}
nurbs::Solid apply_motion(nurbs::Solid g,const Motion& b) {
    for (auto& p:g.points) p=b(p);
    for (auto& e:g.edges) for (auto& p:e.curve.p) p=b(p);
    for (auto& v:g.fields) {
        for (auto& row:v.patch.p) for (auto& p:row) p=b(p);
        v.c=b(v.c);
        v.n=b.rotate(v.n);
        if (v.analytic) {
            auto a=*v.analytic;
            a.o=b(a.o); a.z=b.rotate(a.z); a.x=b.rotate(a.x);
            v.analytic=std::make_shared<const nurbs::Analytic>(a);
        }
    }
    return g;
}

// Curves of a sketch in space (same arcs as rolling_ball::extrusion). centers: per curve the center of an arc
// (nothing for a segment), for the surface of a revolution.
std::vector<nurbs::Curve> curves(const Sketch& s,std::vector<std::optional<NP>>* center_points=nullptr) {
    const auto& kn=s.nodes;
    const std::size_t n=kn.size();
    require(n>=2,"sketch: at least two nodes");
    NP u=np(s.u),v=np(s.v);
    require(wkern::free11::norm(u)>0 && wkern::free11::norm(v)>0,"sketch: empty axis");
    u=u/wkern::free11::norm(u); v=v/wkern::free11::norm(v);
    require(std::abs(wkern::free11::dot(u,v))<1e-12,"sketch: u and v not perpendicular");
    const NP o=np(s.o);
    auto place=[&](double x,double y) { return o+u*x+v*y; };
    std::vector<nurbs::Curve> out;
    for (std::size_t i=0;i<n;++i) {
        const auto& a=kn[i];
        const auto& b=kn[(i+1)%n];
        const double dx=b.x-a.x,dy=b.y-a.y,L=wkern::dmath::hypot(dx,dy);
        require(L>0,"sketch: two equal nodes");
        if (center_points) center_points->emplace_back();
        if (a.r==0) { out.push_back(nurbs::line(place(a.x,a.y),place(b.x,b.y))); continue; }
        const double r=std::abs(a.r);
        // The center exactly from the input (src/sweep/sketch_arc.h): D = 4 r² - L² in integers, exactly zero
        // for a half circle (the center is the midpoint of the chord), and a rational center as the nearest
        // double. In doubles the square root amplified the rounding of L from 1e-16 to 1.5e-8 and a circle of
        // two half arcs became an oval; a quarter circle got a center 9e-16 off. An arc shorter than its chord
        // refuses exactly.
        const double left=(a.r>0)!=a.large?1:-1;
        const auto m=wkern::sketch_arc::center_point(a.x,a.y,b.x,b.y,r,left);
        require(!m.shorter,"sketch: arc shorter than its chord");
        const double mx=m.mx,my=m.my;
        if (center_points) center_points->back()=place(mx,my);
        const NP axis=wkern::free11::cross(u,v)*(a.r>0?1.:-1.);
        auto k=wkern::rolling_ball::sketch_arc(place(mx,my),axis,place(a.x,a.y),place(b.x,b.y));
        k.p.front()=place(a.x,a.y); k.p.back()=place(b.x,b.y);
        out.push_back(k);
    }
    return out;
}

std::string sketch_json(const Sketch& s) {
    std::string j="[";
    for (std::size_t i=0;i<s.nodes.size();++i) {
        const auto& k=s.nodes[i];
        j+=(i?",[":"[")+number(k.x)+","+number(k.y);
        if (k.r!=0) j+=","+number(k.r)+(k.large?",\"groot\"":"");
        j+="]";
    }
    return j+"]";
}

wkern::parameters::W read_json(const std::string& text) {
    wkern::parameters::Reader l{text};
    return l.value();
}

// A shape in a rotation and translation (the exact kernel keeps the motion symbolic).
std::string placed(const std::string& shape,P axis,double degrees,P center,P translation) {
    return "[\"draai\","+shape+","+point(axis)+","+number(degrees)+","+point(center)+","+point(translation)+"]";
}

Solid base(const std::string& what,const std::string& shape) {
    ExactOp o;
    o.kind="basis";
    o.shape=shape;
    return Solid(capture(what,[&]{ return exact({o}); }));
}

// Rotate the z axis onto axis: axis and angle for "draai".
std::pair<P,double> to_axis(P axis) {
    const double l=length(axis);
    require(l>0,"zero axis");
    axis=axis*(1/l);
    P k=cross({0,0,1},axis);
    const double s=length(k);
    if (s<1e-15) return {{1,0,0},axis.z>0?0.:180.};
    return {k*(1/s),wkern::dmath::atan2(s,axis.z)*180/wkern::pi_d};
}

bool same_rotations(const State& x,const State& y) {
    if (!x.local || !y.local || x.rotations.size()!=y.rotations.size()) return false;
    for (std::size_t i=0;i<x.rotations.size();++i) {
        const auto &p=x.rotations[i],&q=y.rotations[i];
        if (p.point.x!=q.point.x || p.point.y!=q.point.y || p.point.z!=q.point.z || p.axis.x!=q.axis.x || p.axis.y!=q.axis.y ||
            p.axis.z!=q.axis.z || p.degrees!=q.degrees) return false;
    }
    return true;
}

Solid boolean(const Solid& a,const Solid& b,const char* kind,char sign,const char* what) {
    // The empty solid: A u empty = A, A - empty = A, empty - B = empty, A n empty = empty.
    if (!a.state() || !b.state()) {
        if (sign=='+') return a.state()?a:b;
        if (sign=='-') return a;
        return Solid();
    }
    // Both with the same rotations: combine in their own frame, then rotate the result.
    if (same_rotations(*a.state(),*b.state())) {
        try {
            Solid r=boolean(Solid(a.state()->local),Solid(b.state()->local),kind,sign,what);
            for (auto& d:a.state()->rotations) if (!r.empty()) r=r.rotated(d.point,d.axis,d.degrees);
            return r;
        } catch (const std::exception&) {}
    }
    const auto& x=full(a.state(),what);
    const auto& y=full(b.state(),what);
    require(!x.open && !y.open,std::string(what)+": open sheet solid (to cut with faces use cut_with_faces)");
    std::string reason;
    // The exact kernel: the solid so far with one primitive added or removed.
    const ExactOp* tool=nullptr;
    const std::vector<ExactOp>* row=nullptr;
    if (!x.ops.empty() && y.ops.size()==1) { row=&x.ops; tool=&y.ops[0]; }
    else if (sign!='-' && x.ops.size()==1 && !y.ops.empty()) { row=&y.ops; tool=&x.ops[0]; }
    if (row) {
        auto ops=*row;
        ExactOp o=*tool;
        o.kind=kind;
        ops.push_back(o);
        try { return Solid(exact(std::move(ops))); }
        catch (const std::exception& e) { reason=e.what(); }
        // The exact kernel built the result and it has no face at all: the empty solid (the intersection of two
        // solids that only touch, the difference of a solid with itself). Not an error.
        if (is_empty_solid(reason)) return Solid();
    }
    try {
        // Separate parts and cavities are allowed (a union of separate solids, a difference that splits).
        wkern::patches::Options o;
        o.parts=true;
        bool on_b=false;
        o.on_b=&on_b;
        auto g=wkern::patches::boolean(shell_of(x),shell_of(y),sign,o);
        // For a difference: every face of A lies (exactly) on the boundary of B and drops out: A is part of B.
        if (g.fields.empty() && sign=='-' && on_b) return Solid();
        // If the general B-rep has nothing left, that is no proof: a missed intersection line gives nothing too
        // (an intersection of two cylinders that do intersect silently gave 0 that way). Only the exact kernel
        // decides empty. Proven too: for an intersection, a plane that separates both solids (exact,
        // patches::separated): they touch at most (a cube on a corner on a block, crossing bars that touch).
        if (g.fields.empty() && sign=='*' && wkern::patches::separated(shell_of(x),shell_of(y))) return Solid();
        if (g.fields.empty()) throw Error(std::string(what)+": empty solid in the general B-rep (not proven empty)");
        Solid r(freeform(parity::pack(g,what)));
        // Safety net against a silently wrong result: its volume must fit those of the operands (intersection
        // at most the smallest, difference at most A, union between the largest and the sum). A classification
        // that inverts a region (the intersection with a large block gave the block back) then refuses with the
        // reason instead of giving a wrong solid. If a measurement fails, no check. Only the volume (the
        // quadrature, without the mesh for centroid and inertia); the result does not keep its quadrature,
        // which is fast enough to redo for a later mass.
        auto volume=[](const State& t)->std::pair<double,double> {
            if (t.mass || t.brep || t.model || t.open) { const Mass m=Solid(std::shared_ptr<const State>(&t,[](const State*){})).mass(); return {m.volume,m.volume_error}; }
            const auto& g=*t.shell;
            const auto b=g.measure_and_triangulate(false);
            return {b.m.v,b.m.dv+g.deviation*b.m.a};
        };
        try {
            const auto [va,fa]=volume(x);
            const auto [vb,fb]=volume(y);
            const auto [vr,fr]=volume(*r.state());
            const double tol=fa+fb+fr+1e-9*std::max(va,vb);
            const bool can=sign=='*'?vr<=std::min(va,vb)+tol:
                           sign=='-'?vr<=va+tol:
                           vr>=std::max(va,vb)-tol && vr<=va+vb+tol;
            if (!can) {
                char t[200];
                std::snprintf(t,sizeof t,"result cannot be right (volume %.9g with operands %.9g and %.9g)",vr,va,vb);
                throw Error(t);
            }
        } catch (const Error& f) {
            if (std::string(f.what()).rfind("result cannot be right",0)==0) throw;
        } catch (const std::exception&) {}
        return r;
    } catch (const std::exception& e) {
        throw Error(std::string(what)+": "+e.what()+(reason.empty()?"":" (exact kernel: "+reason+")"));
    }
}

// Bounding box of an edge; straight edges exactly from the end points.
std::array<P,2> box(const nurbs::Curve& k) {
    NP lo=k.p.front(),hi=lo;
    for (auto q:sample_mesh(k,1e-4)) {
        lo={std::min(lo.x,q.x),std::min(lo.y,q.y),std::min(lo.z,q.z)};
        hi={std::max(hi.x,q.x),std::max(hi.y,q.y),std::max(hi.z,q.z)};
    }
    return {cp(lo),cp(hi)};
}

Solid edge_operation(const Solid& l,const std::vector<int>& edges,double size,bool slanted) {
    const char* what=slanted?"chamfer":"fillet";
    const auto& t=full(l.state(),what);
    require(size>0,std::string(what)+": the size must be positive");
    require(!edges.empty(),std::string(what)+": no edges chosen");
    const auto& g=shell_of(t);
    for (int r:edges) require(r>=0 && std::size_t(r)<g.edges.size(),std::string(what)+": unknown edge "+std::to_string(r));
    std::string reason;
    if (!t.ops.empty()) {
        auto ops=t.ops;
        ExactOp o;
        o.kind=slanted?"afschuin":"afrond";
        o.size=size;
        for (int r:edges) o.edges.push_back(box(g.edges[r].curve));
        ops.push_back(o);
        try { return Solid(exact(std::move(ops))); }
        catch (const std::exception& e) { reason=e.what(); }
    }
    try {
        auto hull=via_step([&]{ return wkern::step_text(g); },false);
        std::vector<wkern::rolling_ball::Choice> k;
        for (int r:edges) {
            const NP m=g.edges[r].curve(.5);
            k.push_back({m,m,true});
        }
        hull=slanted?wkern::rolling_ball::chamfer_edges(hull,k,size):wkern::rolling_ball::fillet_edges(hull,k,size);
        return Solid(freeform(wkern::rolling_ball::solid(hull)));
    } catch (const std::exception& e) {
        throw Error(std::string(what)+": "+e.what()+(reason.empty()?"":" (exact kernel: "+reason+")"));
    }
}

// Inertia from a closed mesh (divergence theorem, tetrahedra from a fixed point).
void mesh_mass(const wkern::Mesh& mesh,double scale,Mass& m) {
    auto p=[&](wkern::Id i) {
        const auto& q=mesh.samples[i];
        return P{q[0]*scale,q[1]*scale,q[2]*scale};
    };
    const P o=mesh.samples.empty()?P{}:p(0);
    double V=0;
    P S;
    double s[3][3]={};
    for (auto& d:mesh.triangles) {
        const P a=p(d[0])-o,b=p(d[1])-o,c=p(d[2])-o;
        const double v=dot(a,cross(b,c))/6;
        V+=v;
        S=S+(a+b+c)*(v/4);
        const double x[3][3]={{a.x,a.y,a.z},{b.x,b.y,b.z},{c.x,c.y,c.z}};
        for (int i=0;i<3;++i) for (int j=0;j<3;++j) {
            double sum=0;
            for (int k=0;k<3;++k) for (int l=0;l<3;++l) sum+=x[k][i]*x[l][j]*(k==l?2:1);
            s[i][j]+=v*sum/20;
        }
    }
    if (!(V>0)) throw Error("mass: mesh without positive volume");
    const P z=S*(1/V);
    m.centroid=z+o;
    const double zz[3]={z.x,z.y,z.z};
    double c[3][3];
    for (int i=0;i<3;++i) for (int j=0;j<3;++j) c[i][j]=s[i][j]-V*zz[i]*zz[j];
    const double trace=c[0][0]+c[1][1]+c[2][2];
    for (int i=0;i<3;++i) for (int j=0;j<3;++j) m.inertia[i][j]=(i==j?trace:0)-c[i][j];
}
} // namespace

std::vector<nurbs::Curve> parity::sketch_curves(const Sketch& s) { return curves(s); }
std::vector<nurbs::Curve> parity::sketch_curves(const Sketch& s,std::vector<std::optional<NP>>& center_points) {
    center_points.clear();
    return curves(s,&center_points);
}
std::shared_ptr<State> parity::exact_recipe(std::vector<ExactOp> ops) { return exact(std::move(ops)); }

std::string ExactOp::json() const {
    if (kind=="afschuin" || kind=="afrond") {
        std::string j="[\""+kind+"\",{\"soort\":\"randen\",\"lijst\":[";
        for (std::size_t i=0;i<edges.size();++i) j+=(i?",[":"[")+point(edges[i][0])+","+point(edges[i][1])+"]";
        return j+"]},"+number(size)+"]";
    }
    if (kind=="schil") {
        std::string j="[\"schil\",{\"soort\":\"vlakken\",\"punten\":[";
        for (std::size_t i=0;i<face_points.size();++i) j+=(i?",":"")+point(face_points[i]);
        return j+"]},"+number(size)+"]";
    }
    if (kind=="offset") return "[\"offset\","+number(size)+"]";
    if (kind=="verschuif" || kind=="verwijder") {
        std::string j="[\""+kind+"\",{\"soort\":\"vlakken\",\"punten\":[";
        for (std::size_t i=0;i<face_points.size();++i) j+=(i?",":"")+point(face_points[i]);
        return j+"]}"+(kind=="verschuif"?","+number(size):std::string())+"]";
    }
    return "[\""+kind+"\","+shape+"]";
}

const nurbs::Solid& shell_of(const State& t) {
    if (!t.shell) {
        auto hull=capture("conversion to the general B-rep",[&]{
            return via_step([&]() -> std::string {
                if (t.brep) return wkern::step_text(*t.brep);
                if (t.model) return wkern::feat::step_text(wkern::feat::Skin(*t.model));
                throw Error("empty solid");
            },true);
        });
        t.shell=std::make_shared<const nurbs::Solid>(capture("conversion to the general B-rep",[&]{ return to_shell(hull); }));
    }
    return *t.shell;
}

Sketch Sketch::rectangle(P o,P u,P v,double b,double h) {
    Sketch s{o,u,v,{}};
    s.line(0,0).line(b,0).line(b,h).line(0,h);
    return s;
}
Sketch Sketch::circle(P m,P u,P v,double r) {
    Sketch s{m,u,v,{}};
    const double c=-.5,w=std::sqrt(3.)/2;
    s.arc(r,0,r).arc(r*c,r*w,r).arc(r*c,-r*w,r);
    return s;
}

const char* name(FaceKind s) {
    switch (s) {
    case FaceKind::plane: return "vlak";
    case FaceKind::cylinder: return "cilinder";
    case FaceKind::cone: return "kegel";
    case FaceKind::sphere: return "bol";
    case FaceKind::torus: return "torus";
    default: return "bspline";
    }
}

std::vector<int> Display::face_per_triangle() const {
    std::vector<int> out(triangles.size()/3,-1);
    for (auto& v:faces) for (std::uint32_t i=0;i<v.count;++i) out[v.first+i]=v.id;
    return out;
}

Solid::Solid()=default;
Solid::Solid(std::shared_ptr<const State> t):t_(std::move(t)) {}

Solid Solid::block(P h,P m) {
    require(m.x>0 && m.y>0 && m.z>0,"block: sizes must be positive");
    return base("block","[\"box\","+point(h)+","+point(m)+"]");
}
Solid Solid::cylinder(P b,P axis,double r,double h) {
    require(r>0 && h>0,"cylinder: radius and height must be positive");
    require(length(axis)>0,"cylinder: zero axis");
    return base("cylinder","[\"cyl\","+point(b)+","+number(r)+","+number(h)+","+point(direction_on_grid(axis))+"]");
}
Solid Solid::cone(P b,P axis,double r0,double r1,double h) {
    require(r0>=0 && r1>=0 && r0+r1>0 && h>0,"cone: radii not negative, height positive");
    require(length(axis)>0,"cone: zero axis");
    if (r0==r1) return cylinder(b,axis,r0,h);
    return base("cone","[\"kegel\","+point(b)+","+number(r0)+","+number(r1)+","+number(h)+","+point(direction_on_grid(axis))+"]");
}
Solid Solid::sphere(P c,double r) {
    require(r>0,"sphere: the radius must be positive");
    return base("sphere","[\"bol\","+point(c)+","+number(r)+"]");
}
Solid Solid::torus(P c,P axis,double R,double r) {
    require(r>0 && R>r,"torus: 0 < tube radius < large radius");
    const std::string shape="[\"torus\",[0,0,0],"+number(R)+","+number(r)+",0,360]";
    auto [a,degrees]=to_axis(axis);
    return base("torus",placed(shape,a,degrees,{0,0,0},c));
}
Solid Solid::revolution(const std::vector<std::array<double,2>>& profile,P b,P axis) {
    require(profile.size()>=3,"revolve: at least three profile points");
    std::string pr="[";
    for (std::size_t i=0;i<profile.size();++i) {
        require(profile[i][0]>=0,"revolve: negative radius");
        pr+=(i?",[":"[")+number(profile[i][0])+","+number(profile[i][1])+"]";
    }
    pr+="]";
    const std::string shape="[\"omw\","+pr+",[0,0,0]]";
    auto [a,degrees]=to_axis(axis);
    return base("revolution",placed(shape,a,degrees,{0,0,0},b));
}
Solid Solid::extrusion(const Sketch& s,double d,double draft) {
    require(d>0,"extrude: the depth must be positive");
    curves(s); // the same checks as the kernel, with the reason from the sketch
    const std::string j="{\"o\":"+point(s.o)+",\"u\":"+point(s.u)+",\"v\":"+point(s.v)+",\"schets\":"+sketch_json(s)+
                        ",\"diepte\":"+number(d)+",\"lossing\":"+number(draft)+"}";
    return Solid(capture("extrusion",[&]{ return freeform(wkern::rolling_ball::extrusion(read_json(j),true)); }));
}
Solid Solid::loft(const std::vector<Sketch>& sections) {
    require(sections.size()>=2,"loft: at least two sections");
    return Solid(capture("loft",[&]{
        std::vector<std::vector<nurbs::Curve>> k;
        for (auto& s:sections) {
            k.push_back(curves(s));
            require(k.back().size()==k.front().size(),"loft: sections with different node counts");
        }
        std::vector<wkern::free11::Patch> laps;
        for (std::size_t i=0;i+1<k.size();++i)
            for (std::size_t j=0;j<k[i].size();++j) {
                auto a=k[i][j],b=k[i+1][j];
                require(a.g==b.g && a.k==b.k,"loft: segment and arc at the same place in two sections");
                laps.push_back(nurbs::ruled(a,b));
            }
        return freeform(wkern::patches::sew_patches(laps));
    }));
}

namespace {
// The kernel's sweep route starts along +x: rotate path and profile there and the solid back.
Solid sweep_intern(std::vector<P> profile,double radius,std::vector<P> path,bool round) {
    require(path.size()>=3,"sweep: path with at least three nodes");
    const P d0=path[1]-path[0];
    require(length(d0)>0,"sweep: two equal path nodes");
    P axis=cross(d0,{1,0,0});
    double degrees=wkern::dmath::atan2(length(axis),d0.x)*180/wkern::pi_d;
    if (length(axis)==0) axis={0,0,1};
    const bool rotate=degrees!=0;
    if (rotate) {
        const auto forward=rotation(path[0],axis,degrees);
        for (auto* row:{&profile,&path}) for (auto& q:*row) q=cp(forward(np(q)));
    }
    std::string pr;
    if (radius>0) pr="[[\"cirkel\","+point(profile[0])+","+number(radius)+"]]";
    else {
        pr="[[\"veelhoek\",[";
        for (std::size_t i=0;i<profile.size();++i) pr+=(i?",":"")+point(profile[i]);
        pr+="]]]";
    }
    std::string p="[";
    for (std::size_t i=0;i<path.size();++i) p+=(i?",":"")+point(path[i]);
    p+="]";
    const std::string bank="[{\"naam\":\"lichaam\",\"ops\":[[\"basis\",[\"veeg\",{\"profiel\":"+pr+
        ",\"pad\":[\"veelhoekpad\","+p+",\""+(round?"rond":"verstek")+"\"]}]]]}]";
    Solid l(capture("sweep",[&]{
        wkern::SweepRecipe o;
        wkern::find_recipe(bank,"lichaam",nullptr,&o);
        if (!o) throw Unsupported("sweep recipe unreadable");
        auto v=wkern::sweep::build(*o,true);
        const double x=wkern::feat::filleted(v.model.volume);
        if (!(x>0 && std::isfinite(x))) throw Unsupported("empty bound after the sweep");
        auto t=std::make_shared<State>();
        t->model=std::make_shared<const wkern::feat::Model>(std::move(v.model));
        return t;
    }));
    if (!rotate) return l;
    const auto back=rotation(path[0],axis,-degrees);
    return Solid(capture("sweep",[&]{ return freeform(apply_motion(shell_of(*l.state()),back)); }));
}
}
Solid Solid::sweep(const std::vector<P>& profile,const std::vector<P>& path,bool round) {
    require(profile.size()>=3,"sweep: profile with at least three points");
    return sweep_intern(profile,0,path,round);
}
Solid Solid::sweep_circle(P m,double r,const std::vector<P>& path,bool round) {
    require(r>0,"sweep: the radius must be positive");
    return sweep_intern({m},r,path,round);
}

Solid Solid::fuse(const Solid& b) const { return boolean(*this,b,"plus",'+',"union"); }
Solid Solid::difference(const Solid& b) const { return boolean(*this,b,"min",'-',"difference"); }
Solid Solid::section(const Solid& b) const { return boolean(*this,b,"snij",'*',"intersection"); }

Solid Solid::shifted(P d) const {
    const auto& t=full(t_,"translate");
    if (!t.ops.empty()) {
        auto ops=t.ops;
        for (auto& o:ops) {
            if (!o.shape.empty()) o.shape=placed(o.shape,{0,0,1},0,{0,0,0},d);
            for (auto& r:o.edges) { r[0]=r[0]+d; r[1]=r[1]+d; }
            for (auto& p:o.face_points) p=p+d;
        }
        try { return Solid(exact(std::move(ops))); } catch (const std::exception&) {}
    }
    Motion b;
    b.d=np(d);
    return Solid(capture("translate",[&]{ return freeform(apply_motion(shell_of(t),b)); }));
}
Solid Solid::rotated(P p,P axis,double degrees) const {
    const auto& t=full(t_,"rotate");
    axis=direction_on_grid(axis);
    degrees=corner_on_grid(degrees);
    // The rotation stays symbolic with the solid (see State::local).
    auto remember=[&](std::shared_ptr<State> r) {
        r->local=t.local?t.local:t_;
        r->rotations=t.local?t.rotations:std::vector<State::Rotation>{};
        r->rotations.push_back({p,axis,degrees});
        return Solid(std::move(r));
    };
    const bool shapes=std::all_of(t.ops.begin(),t.ops.end(),[](const ExactOp& o){ return !o.shape.empty(); });
    if (!t.ops.empty() && shapes) {
        auto ops=t.ops;
        for (auto& o:ops) o.shape=placed(o.shape,axis,degrees,p,{0,0,0});
        try { return remember(exact(std::move(ops))); } catch (const std::exception&) {}
    }
    const auto b=rotation(p,axis,degrees);
    return remember(capture("rotate",[&]{ return freeform(apply_motion(shell_of(t),b)); }));
}

Solid Solid::chamfered(const std::vector<int>& r,double d) const { return edge_operation(*this,r,d,true); }
Solid Solid::filleted(const std::vector<int>& r,double s) const { return edge_operation(*this,r,s,false); }

Solid Solid::shell(const std::vector<int>& open,double thickness) const {
    const auto& t=full(t_,"shell");
    require(thickness>0,"shell: the thickness must be positive");
    require(!t.ops.empty(),"shell: only on solids of primitives (general shell on NURBS not in the kernel yet)");
    ExactOp o;
    o.kind="schil";
    o.size=thickness;
    for (int v:open) o.face_points.push_back(point_in_face(v));
    auto ops=t.ops;
    ops.push_back(o);
    return Solid(capture("shell",[&]{ return exact(std::move(ops)); }));
}
Solid Solid::offset(double d) const {
    const auto& t=full(t_,"offset");
    require(d!=0,"offset: zero distance");
    require(!t.ops.empty(),"offset: only on solids of primitives (general offset on NURBS not in the kernel yet)");
    ExactOp o;
    o.kind="offset";
    o.size=d;
    auto ops=t.ops;
    ops.push_back(o);
    return Solid(capture("offset",[&]{ return exact(std::move(ops)); }));
}

bool Solid::empty() const { return !t_; }
int Solid::num_faces() const { return int(shell_of(full(t_,"faces")).fields.size()); }
int Solid::num_edges() const { return int(shell_of(full(t_,"edges")).edges.size()); }
FaceKind Solid::face_kind(int f) const {
    const auto& g=shell_of(full(t_,"face kind"));
    require(f>=0 && std::size_t(f)<g.fields.size(),"face kind: unknown face");
    const auto& v=g.fields[f];
    if (v.analytic) {
        static const FaceKind s[]={FaceKind::plane,FaceKind::cylinder,FaceKind::cone,FaceKind::sphere,FaceKind::torus};
        const int i=v.analytic->kind;
        return i>=0 && i<5?s[i]:FaceKind::bspline;
    }
    if (v.patch.gu) return FaceKind::bspline;
    return v.radius?FaceKind::cylinder:FaceKind::plane;
}
int Solid::edge_at(P q) const {
    // On the polylines of the display (the ones the user sees; shared with the viewport).
    const auto w=display();
    int best=-1;
    double d=std::numeric_limits<double>::infinity();
    for (auto& r:w.edges) {
        auto p=[&](std::size_t j){ return P{r.points[3*j],r.points[3*j+1],r.points[3*j+2]}; };
        for (std::size_t j=1;j<r.points.size()/3;++j) {
            const P a=p(j-1),ab=p(j)-a;
            const double l=dot(ab,ab);
            const double s=l>0?std::clamp(dot(q-a,ab)/l,0.,1.):0;
            const double e=length(a+ab*s-q);
            if (e<d) { d=e; best=r.id; }
        }
    }
    require(best>=0,"edge_at: solid without edges");
    return best;
}
int Solid::face_at(P q) const {
    const auto w=display();
    int best=-1;
    double d=std::numeric_limits<double>::infinity();
    auto pt=[&](std::uint32_t i){ return P{w.points[3*i],w.points[3*i+1],w.points[3*i+2]}; };
    for (auto& v:w.faces) for (std::uint32_t t=v.first;t<v.first+v.count;++t) {
        // Distance to the triangle: projection on the plane when that lies inside, otherwise to the sides.
        const P a=pt(w.triangles[3*t]),b=pt(w.triangles[3*t+1]),c=pt(w.triangles[3*t+2]);
        const P n=cross(b-a,c-a);
        const double nn=dot(n,n);
        double e=std::numeric_limits<double>::infinity();
        if (nn>0) {
            const P p=q-n*(dot(q-a,n)/nn);
            if (dot(cross(b-a,p-a),n)>=0 && dot(cross(c-b,p-b),n)>=0 && dot(cross(a-c,p-c),n)>=0) e=length(q-p);
        }
        for (auto [x,y]:{std::pair<P,P>{a,b},{b,c},{c,a}}) {
            const P xy=y-x;
            const double l=dot(xy,xy);
            const double s=l>0?std::clamp(dot(q-x,xy)/l,0.,1.):0;
            e=std::min(e,length(x+xy*s-q));
        }
        if (e<d) { d=e; best=v.id; }
    }
    require(best>=0,"face_at: solid without faces");
    return best;
}
P Solid::point_in_face(int f) const {
    const auto w=display();
    for (auto& v:w.faces) if (v.id==f) return v.inner;
    throw Error("point_in_face: unknown face "+std::to_string(f));
}
P Solid::middle_of_edge(int r) const {
    const auto& g=shell_of(full(t_,"middle_of_edge"));
    require(r>=0 && std::size_t(r)<g.edges.size(),"middle_of_edge: unknown edge");
    return cp(g.edges[r].curve(.5));
}

Mass Solid::mass() const {
    // The empty solid (a proven empty result, see boolean): volume and area 0, exact.
    if (!t_) return Mass{};
    const auto& t=full(t_,"mass");
    if (t.mass) return *t.mass;
    Mass m;
    capture("mass",[&]{
        if (t.brep) {
            const auto x=wkern::measure(*t.brep);
            m.volume=x.volume.value(); m.volume_error=x.volume.error;
            m.total_area=x.total_area.value(); m.area_error=x.total_area.error;
            m.centroid={x.centroid[0],x.centroid[1],x.centroid[2]};
            m.inertia=x.inertia;
            return 0;
        }
        if (t.model) {
            m.volume=wkern::feat::filleted(t.model->volume);
            m.total_area=wkern::feat::filleted(t.model->area);
            m.volume_error=std::nextafter(m.volume,INFINITY)-m.volume;
            m.area_error=std::nextafter(m.total_area,INFINITY)-m.total_area;
            m.exact=false;
            mesh_mass(wkern::feat::Skin(*t.model).mesh(true),1e-3,m); // the mesh is in µm, like every mesh of the kernel
            return 0;
        }
        const auto& g=*t.shell;
        if (t.open) { parity::open_size(g,m); return 0; } // open faces: no volume
        const auto b=g.measure_and_triangulate(false);
        m.volume=b.m.v; m.total_area=b.m.a; m.volume_error=b.m.dv; m.area_error=b.m.da;
        // The error bound of the quadrature plus that of approximated edges and faces (deviation in mm): an
        // edge at most a beside the true one moves the volume by at most a x the area, and the area by at most
        // a x the length of the edges (taken with a polygon of 16 pieces, generously).
        if (g.deviation>0) {
            double length=0;
            for (auto& e:g.edges) {
                NP previous=e.curve(0);
                for (int i=1;i<=16;++i) { const NP q=e.curve(i/16.); length+=wkern::free11::norm(q-previous); previous=q; }
            }
            m.volume_error+=g.deviation*m.total_area;
            m.area_error+=g.deviation*2*length;
        }
        m.exact=false;
        mesh_mass(nurbs::triangulate(g),1e-3,m);
        return 0;
    });
    t.mass=std::make_shared<const Mass>(m);
    return m;
}

Display Solid::display(double chord) const {
    const auto& t=full(t_,"display");
    require(chord>0,"display: the chord must be positive");
    if (t.display && t.chord==chord) return *t.display;
    auto w=std::make_shared<const Display>(capture("display",[&]{ return remesh(shell_of(t),chord); }));
    t.display=w;
    t.chord=chord;
    return *w;
}

void Solid::write_step(const std::string& path) const {
    const auto& t=full(t_,"STEP");
    capture("STEP",[&]{
        if (t.brep) wkern::write_step(*t.brep,path);
        else if (t.model) wkern::feat::step(wkern::feat::Skin(*t.model),path);
        else if (t.open) wkern::write_step_open(*t.shell,path);
        else wkern::write_step(*t.shell,path);
        return 0;
    });
}
void Solid::write_stl(const std::string& path) const {
    const auto& t=full(t_,"STL");
    require(!t.open,"STL: an open sheet solid has no closed mesh");
    const double v=mass().volume;
    capture("STL",[&]{
        if (t.brep) wkern::write_stl(wkern::triangulate_stl(*t.brep),path,v);
        else if (t.model) wkern::write_stl(wkern::feat::Skin(*t.model).mesh(true),path,v);
        else wkern::write_stl(nurbs::triangulate(*t.shell),path,v);
        return 0;
    });
}
std::string Solid::recipe() const {
    if (!t_ || t_->ops.empty()) return {};
    std::string j="[";
    for (std::size_t i=0;i<t_->ops.size();++i) j+=(i?",":"")+t_->ops[i].json();
    return j+"]";
}
std::string Solid::route() const {
    if (!t_) return "empty";
    return t_->ops.empty()?(t_->model?"veeg":"nurbs"):"exact";
}

} // namespace concrete
