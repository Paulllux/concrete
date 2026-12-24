// Model: build tree with stable names and direct operations (see model.h and docs/API.md).
//
// Structure:
//   - Data: the operations in the recipe format (wkern::parameters::W), each with a name and
//     references; the public parameters (variables of the expressions).
//   - Computation: per step the operation is filled in (expressions), the references are resolved on the
//     solid of the previous step, and the resolved recipe up to and including that step is the key of a
//     cache. A step with the same key as in an earlier computation is reused; only from the first changed
//     operation on is it rebuilt. A solid is built only where needed: for a reference of the next step,
//     the final result or a query about an intermediate state.
//   - Names: every shape operation records surfaces (plane, cylinder, cone, sphere, torus, with name and
//     sense). A face of the result that lies on such a surface (edges and interior point, same outward
//     sense) gets its name. The other faces come from edge and shell operations: their name follows from
//     their neighbors (the two faces of the filleted edge) or from an offset surface.
#include "model.h"
#include "recipe_shapes.h"
#include "../src/route/input_check.h"
#include "../src/features/feature_model.h"
#include "../src/features/profile_sweep.h"
#include "../src/core/libm.h"
#include "../src/route/recipe.h"
#include <algorithm>
#include <cctype>
#include <chrono>
#include <cmath>
#include <map>
#include <mutex>
#include <set>

namespace concrete {
namespace {
using namespace recipe;
namespace N=wkern::nurbs;
namespace prm=wkern::parameters;
using wkern::free11::dot;
using wkern::free11::cross;
using wkern::free11::norm;

std::string trim(std::string s) {
    while (!s.empty() && s.front()==' ') s.erase(s.begin());
    while (!s.empty() && s.back()==' ') s.pop_back();
    return s;
}

// ---------------------------------------------------------------- motion
struct Motion {
    double r[3][3]={{1,0,0},{0,1,0},{0,0,1}};
    NP t;
    NP rotate(NP p) const { return {r[0][0]*p.x+r[0][1]*p.y+r[0][2]*p.z,r[1][0]*p.x+r[1][1]*p.y+r[1][2]*p.z,
                                   r[2][0]*p.x+r[2][1]*p.y+r[2][2]*p.z}; }
    NP operator()(NP p) const { return rotate(p)+t; }
    // first b, then this one
    Motion after(const Motion& b) const {
        Motion c;
        for (int i=0;i<3;++i) for (int j=0;j<3;++j) {
            double s=0;
            for (int k=0;k<3;++k) s+=r[i][k]*b.r[k][j];
            c.r[i][j]=s;
        }
        c.t=rotate(b.t)+t;
        return c;
    }
    Motion inverse() const {
        Motion c;
        for (int i=0;i<3;++i) for (int j=0;j<3;++j) c.r[i][j]=r[j][i];
        c.t=c.rotate(t)*-1.;
        return c;
    }
};
// Rotation about the axis through point c over degrees (right hand), like "rotate" in the kernel; multiples of
// 90 exact.
Motion rotation(NP c,NP axis,double degrees) {
    const double l=norm(axis);
    require(l>0,"rotation: zero axis");
    axis=axis/l;
    const double a=degrees*wkern::pi_d/180;
    double co=wkern::dmath::cos(a),si=wkern::dmath::sin(a);
    for (double* x:{&co,&si}) if (std::abs(*x)<1e-15) *x=0; else if (std::abs(std::abs(*x)-1)<1e-15) *x=*x>0?1:-1;
    Motion b;
    const double u[3]={axis.x,axis.y,axis.z};
    for (int i=0;i<3;++i) for (int j=0;j<3;++j) {
        double e=(1-co)*u[i]*u[j]+(i==j?co:0);
        const int k=3-i-j;
        if (i!=j) e+=((j==(i+1)%3)?-1:1)*si*u[k];
        b.r[i][j]=e;
    }
    b.t=c-b.rotate(c);
    return b;
}
Motion translation(NP d) { Motion b; b.t=d; return b; }

// ---------------------------------------------------------------- surfaces
// A surface made by an operation, with name and outward sense (the sense of the solid after the operation).
struct Surface {
    int kind=0; // 0 plane, 1 cylinder, 2 cone, 3 sphere, 4 torus
    NP o,z;      // plane: point and normal; otherwise base/center and axis (unit)
    double r=0,k=0; // cylinder/sphere: radius; cone: radius at o, k = dr/dt; torus: r = tube, k = large radius
    double sign=1;  // outward normal = sign * gradient (plane: z; otherwise radially outward)
    std::string name,element;
    int step=-1;
    int source=-1; // index of the surface this one was moved from (direct operation), otherwise -1
    int part=-1;       // a surface of a part: its step in the tree of that part, ...
    std::string inner; // ... and its name there
};
double distance(const Surface& d,NP p) {
    const NP q=p-d.o;
    switch (d.kind) {
    case 0: return dot(d.z,q);
    case 1: { const NP rad=q-d.z*dot(q,d.z); return norm(rad)-d.r; }
    case 2: { const double t=dot(q,d.z); const NP rad=q-d.z*t;
              return (norm(rad)-(d.r+d.k*t))/std::sqrt(1+d.k*d.k); }
    case 3: return norm(q)-d.r;
    default: { const double h=dot(q,d.z); const NP rad=q-d.z*h; const double rho=norm(rad);
               return wkern::dmath::hypot(rho-d.k,h)-d.r; }
    }
}
NP gradient(const Surface& d,NP p) {
    const NP q=p-d.o;
    NP g;
    switch (d.kind) {
    case 0: g=d.z; break;
    case 1: g=unit(q-d.z*dot(q,d.z)); break;
    case 2: { const NP rad=unit(q-d.z*dot(q,d.z)); g=(rad-d.z*d.k)/std::sqrt(1+d.k*d.k); break; }
    case 3: g=unit(q); break;
    default: { const NP rad=unit(q-d.z*dot(q,d.z)); g=unit(q-rad*d.k); break; }
    }
    return g*d.sign;
}
Surface apply_motion(Surface d,const Motion& b) {
    d.o=b(d.o);
    d.z=unit(b.rotate(d.z));
    return d;
}
// Offset along the outward normal by s.
Surface shifted(Surface d,double s) {
    switch (d.kind) {
    case 0: d.o=d.o+d.z*(d.sign*s); break;
    case 2: d.r+=d.sign*s*std::sqrt(1+d.k*d.k); break;
    default: d.r+=d.sign*s;
    }
    return d;
}
Surface plane_surface(NP o,NP n,const std::string& el) { Surface d; d.kind=0; d.o=o; d.z=unit(n); d.element=el; return d; }

// The sides of a prism along axis k, or of a revolution about the z axis, from their profile.
void profile_surfaces(const std::vector<Corner>& pr,std::vector<Surface>& out,int axis,double begin,NP base,bool rev) {
    const std::size_t n=pr.size();
    const double sense=signed_area(pr)>0?1:-1; // counter-clockwise: material on the left, outward normal on the right
    const int u=axis==0?1:0,v=axis==2?1:2;
    auto e=[](int k){ NP p; (k==0?p.x:k==1?p.y:p.z)=1; return p; };
    for (std::size_t i=0;i<n;++i) {
        const auto& a=pr[i]; const auto& b=pr[(i+1)%n];
        const double da=b.x-a.x,db=b.y-a.y;
        if (da==0 && db==0) continue;
        const double after=db*sense,nb=-da*sense; // outward normal in the profile plane
        const std::string el="side"+std::to_string(i+1);
        Surface d;
        d.element=el;
        if (!rev) {
            if (a.r!=0) {
                const auto m=center_of(a,b);
                d.kind=1; d.o=e(u)*m[0]+e(v)*m[1]+e(axis)*begin; d.z=e(axis); d.r=std::abs(a.r); d.sign=a.r>0?sense:-sense;
            } else d=plane_surface(e(u)*a.x+e(v)*a.y+e(axis)*begin,e(u)*after+e(v)*nb,el);
            out.push_back(d);
            continue;
        }
        // Revolution: (r, z) about the z axis through base.
        require(a.r==0,"revolved: an arc in the profile");
        if (a.x==0 && b.x==0) continue; // on the axis
        d.z={0,0,1};
        if (db==0) { d=plane_surface(base+NP{0,0,a.y},{0,0,nb},el); }
        else if (da==0) { d.kind=1; d.o=base; d.r=a.x; d.sign=after>0?1:-1; }
        else { d.kind=2; d.o=base+NP{0,0,a.y}; d.r=a.x; d.k=da/db; d.sign=after>0?1:-1; }
        out.push_back(d);
    }
}
void end_surfaces(std::vector<Surface>& out,int axis,double begin,double length,const char* low,const char* high) {
    NP e;
    (axis==0?e.x:axis==1?e.y:e.z)=1;
    out.push_back(plane_surface(e*begin,e*-1.,low));
    out.push_back(plane_surface(e*(begin+length),e,high));
}
// Of a wall: "left1", "right1" along the pieces of its line, "start" and "finish" at its ends, "bottom" and "top".
void wall_surfaces(const W& w,std::vector<Surface>& out) {
    const auto o=outline(w);
    const int axis=w.a[0].s.back()-'x';
    const double begin=num(w.a[5]);
    std::vector<Surface> d;
    profile_surfaces(o.outer,d,axis,begin,{},false);
    const std::size_t n=o.inner.empty()?o.outer.size()/2:o.outer.size();
    auto number=[](const char* s,std::size_t i) { return s+std::to_string(i); };
    for (std::size_t i=1;i<=d.size();++i) {
        auto& e=d[i-1].element;
        if (!o.inner.empty()) e=number(o.left_outside?"left":"right",i);
        else e=i<n?number("left",i):i==n?"finish":i<2*n?number("right",2*n-i):"start";
    }
    if (!o.inner.empty()) {
        const auto outer=d.size();
        profile_surfaces(o.inner,d,axis,begin,{},false);
        for (std::size_t i=outer;i<d.size();++i) { d[i].sign*=-1; d[i].element=number(o.left_outside?"right":"left",i-outer+1); }
    }
    end_surfaces(d,axis,begin,num(w.a[6]),"bottom","top");
    out.insert(out.end(),d.begin(),d.end());
}

// Surfaces of a filled-in shape, placed with b.
void shape_surfaces(const W& v,const Motion& b,std::vector<Surface>& out) {
    require(v.kind=='[' && !v.a.empty() && v.a[0].kind=='"',"shape expected");
    const std::string& s=v.a[0].s;
    const auto& a=v.a;
    std::vector<Surface> d;
    if (s=="rotate" && a.size()==6) {
        const NP c=point3(a[4]),sch=point3(a[5]);
        const Motion r=translation(sch).after(rotation(c,point3(a[2]),num(a[3])));
        shape_surfaces(a[1],b.after(r),out);
        return;
    }
    if (s=="box" && a.size()==3) {
        const NP h=point3(a[1]),m=point3(a[2]),g=h+m;
        d.push_back(plane_surface(h,{-1,0,0},"left"));
        d.push_back(plane_surface(g,{1,0,0},"right"));
        d.push_back(plane_surface(h,{0,-1,0},"front"));
        d.push_back(plane_surface(g,{0,1,0},"back"));
        d.push_back(plane_surface(h,{0,0,-1},"bottom"));
        d.push_back(plane_surface(g,{0,0,1},"top"));
    } else if ((s=="cyl" && a.size()==5) || (s=="cone" && a.size()==6)) {
        const NP o=point3(a[1]),u=axis_of(a.back());
        const double r0=num(a[2]),r1=s=="cyl"?r0:num(a[3]),L=num(a[a.size()-2]);
        Surface m;
        m.kind=s=="cyl"?1:2; m.o=o; m.z=u; m.r=r0; m.k=(r1-r0)/L; m.element="wall";
        d.push_back(m);
        if (r0>0) d.push_back(plane_surface(o,u*-1.,"bottom"));
        if (r1>0) d.push_back(plane_surface(o+u*L,u,"top"));
    } else if (s=="sphere" && a.size()==3) {
        Surface m; m.kind=3; m.o=point3(a[1]); m.r=num(a[2]); m.element="surface";
        d.push_back(m);
    } else if (s=="torus" && a.size()==6) {
        const NP c=point3(a[1]);
        Surface m; m.kind=4; m.o=c; m.z={0,0,1}; m.k=num(a[2]); m.r=num(a[3]); m.element="wall";
        d.push_back(m);
        const double b0=num(a[4])*wkern::pi_d/180,b1=num(a[5])*wkern::pi_d/180;
        if (std::abs(num(a[5])-num(a[4]))<360) {
            d.push_back(plane_surface(c,{wkern::dmath::sin(b0),-wkern::dmath::cos(b0),0},"begin"));
            d.push_back(plane_surface(c,{-wkern::dmath::sin(b1),wkern::dmath::cos(b1),0},"end"));
        }
    } else if (s=="revolved" && a.size()==3) {
        profile_surfaces(profile_of(a[1]),d,2,0,point3(a[2]),true);
    } else if (is_prism(s) && a.size()==4) {
        profile_surfaces(profile_of(a[1]),d,s.back()-'x',num(a[2]),{},false);
        end_surfaces(d,s.back()-'x',num(a[2]),num(a[3]),"begin","end");
    } else if (is_wall(s)) {
        wall_surfaces(v,d);
    } else return; // unknown shape: no surfaces (faces get a name from their neighbors or "unknown")
    for (auto& x:d) out.push_back(apply_motion(x,b));
}

// All surfaces of a shape operation (base, subtract, add, intersect), with patterns.
std::vector<Surface> operation_surfaces(const W& op,const std::string& name,int step) {
    std::vector<Surface> out;
    const std::string& s=op.a[0].s;
    if (s!="base" && s!="subtract" && s!="add" && s!="intersect") return out;
    const W& v=op.a[1];
    const double sign=s=="subtract"?-1:1;
    auto append=[&](const W& shape,const Motion& b,const std::string& before) {
        std::vector<Surface> d;
        shape_surfaces(shape,b,d);
        for (auto& x:d) { x.sign*=sign; x.name=before+"/"+x.element; x.step=step; out.push_back(x); }
    };
    if (v.kind=='[' && !v.a.empty() && v.a[0].s=="pattern") {
        std::vector<std::pair<NP,long>> row;
        for (std::size_t j=2;j<v.a.size();++j) row.push_back({point3(v.a[j].a.at(0)),std::stol(v.a[j].a.at(1).s)});
        std::vector<long> i(row.size(),0);
        int nr=0;
        for (;;) {
            NP d;
            for (std::size_t j=0;j<row.size();++j) d=d+row[j].first*double(i[j]);
            append(v.a[1],translation(d),name+"."+std::to_string(++nr));
            std::size_t j=row.size();
            while (j-->0) { if (++i[j]<row[j].second) break; i[j]=0; }
            if (j==std::size_t(-1)) break;
        }
        return out;
    }
    append(v,{},name);
    return out;
}

// ---------------------------------------------------------------- names
// Suffixes: "#n" for a split face, "~n" for a repeated edge; "[...]" nests a source.
std::size_t outer_hooks(const std::string& s,char c,bool last) {
    int depth=0;
    std::size_t found=std::string::npos;
    for (std::size_t i=0;i<s.size();++i) {
        if (s[i]=='[') ++depth;
        else if (s[i]==']') --depth;
        else if (depth==0 && s[i]==c) { found=i; if (!last) return i; }
    }
    return found;
}
std::string without(const std::string& s,char c) {
    const auto i=outer_hooks(s,c,true);
    if (i==std::string::npos) return s;
    for (std::size_t j=i+1;j<s.size();++j) if (s[j]<'0' || s[j]>'9') return s;
    return i+1<s.size()?s.substr(0,i):s;
}
bool has(const std::string& s,char c) { return without(s,c)!=s; }
struct EdgeName { std::string a,b,complete; bool valid=false; };
EdgeName parse(const std::string& r) {
    EdgeName n;
    n.complete=r;
    const std::string kernel=without(r,'~');
    const auto i=outer_hooks(kernel,'|',false);
    if (i==std::string::npos) return n;
    n.a=kernel.substr(0,i); n.b=kernel.substr(i+1); n.valid=true;
    return n;
}
// Does the face name of a reference match a face? Exactly, or the reference without "#n" on every part.
bool face_past(const std::string& ref,const std::string& name) {
    if (ref==name) return true;
    if (!has(ref,'#')) return without(name,'#')==ref;
    return false;
}

// ---------------------------------------------------------------- history
struct Source {
    int step=-1;
    std::string name,kind; // chamfer, fillet, shell, thicken, offset
    double size=0;
    struct EdgeRef { std::string name,a,b; std::vector<NP> samples; std::string inner; }; // inner: the face of this edge in a part
    std::vector<EdgeRef> edges;     // edge operation: the chosen edges in the solid before it
    std::vector<double> distances; // shell, thicken, offset: offsets of the surfaces
    int part=-1;                   // of a part: the step in its tree
};
struct History {
    std::vector<Surface> surfaces;
    std::vector<Source> sources;
};

// Everything reflected in the plane through the origin square to n. The names stay with what they named.
void reflect(History& h,NP n) {
    auto m=[&](NP p) { return p-n*(2*dot(n,p)); };
    for (auto& d:h.surfaces) { d.o=m(d.o); d.z=m(d.z); }
    for (auto& s:h.sources) for (auto& e:s.edges) for (auto& p:e.samples) p=m(p);
}

// A part: a whole model as the tool of a shape operation, ["part", model, axis, degrees, translation], turned about the origin
// and then moved. It keeps its own tree; a change of one of its faces goes into that tree.
bool is_part(const W& op) { return op.a.size()>1 && op.a[1].kind=='[' && op.a[1].a.size()==5 && op.a[1].a[0].s=="part"; }
// The history of a part as that of step `step` of the model it is a tool in: every name after the name of that step.
void add_part(History& h,const History& part,const W& op,const std::string& name,int step) {
    const auto& v=op.a[1].a;
    const Motion b=translation(point3(v[4])).after(rotation({},point3(v[2]),num(v[3])));
    const double sign=op.a[0].s=="subtract"?-1:1;
    for (auto d:part.surfaces) {
        d=apply_motion(d,b);
        d.sign*=sign; d.part=d.step; d.step=step; d.source=-1;
        d.inner=d.name; d.name=name+"/"+d.name;
        h.surfaces.push_back(std::move(d));
    }
    for (auto s:part.sources) {
        for (auto& r:s.edges) {
            r.inner=s.name+"["+r.name+"]";
            const auto again=outer_hooks(r.name,'~',true);
            const std::string repeated=again==std::string::npos?"":r.name.substr(again);
            r.a=name+"/"+r.a; r.b=name+"/"+r.b; r.name=r.a+"|"+r.b+repeated;
            for (auto& p:r.samples) p=b(p);
        }
        s.part=s.step; s.step=step; s.name=name+"/"+s.name;
        h.sources.push_back(std::move(s));
    }
}

struct Naming {
    std::vector<std::string> faces,edges;
    std::vector<Provenance> provenance;
    std::vector<int> surface;              // per face: index into the surfaces, or -1
    std::vector<int> source;                // per face: index into the sources (derived), or -1
    std::vector<NP> inner,normal;       // per face: interior point and mean outward normal
    std::vector<std::array<int,2>> neighbors; // per edge
};

double until_polyline(NP p,const std::vector<NP>& q) {
    if (q.size()==1) return norm(p-q[0]);
    double d=1e300;
    for (std::size_t i=1;i<q.size();++i) {
        const NP a=q[i-1],ab=q[i]-a;
        const double l=dot(ab,ab);
        const double s=l>0?std::clamp(dot(p-a,ab)/l,0.,1.):0;
        d=std::min(d,norm(a+ab*s-p));
    }
    return d;
}

// Lexicographic order of points on a grid (deterministic, insensitive to noise below q).
bool before(NP a,NP b,double q) {
    const double x[3]={a.x,a.y,a.z},y[3]={b.x,b.y,b.z};
    for (int i=0;i<3;++i) {
        const double s=std::nearbyint(x[i]/q),t=std::nearbyint(y[i]/q);
        if (s!=t) return s<t;
    }
    return false;
}

Naming label(const N::Solid& g,const Display& w,const History& h) {
    Naming b;
    const std::size_t nv=g.fields.size(),nr=g.edges.size();
    // Scale and tolerance.
    NP lo{1e300,1e300,1e300},hi{-1e300,-1e300,-1e300};
    for (auto& p:g.points) { lo={std::min(lo.x,p.x),std::min(lo.y,p.y),std::min(lo.z,p.z)};
                             hi={std::max(hi.x,p.x),std::max(hi.y,p.y),std::max(hi.z,p.z)}; }
    const double scale=nv?std::max(1.,norm(hi-lo)):1.;
    const double tol=1e-7*scale+1e-6;
    // Edges: neighbors and samples.
    b.neighbors.assign(nr,{-1,-1});
    for (std::size_t f=0;f<nv;++f) for (auto& loop:g.fields[f].loops) for (int e:loop) {
        auto& x=b.neighbors[std::abs(e)-1];
        (e>0?x[0]:x[1])=int(f);
    }
    std::vector<std::vector<NP>> rm(nr);
    for (std::size_t i=0;i<nr;++i) for (double t:{0.,.25,.5,.75,1.}) rm[i].push_back(g.edges[i].curve(t));
    // Faces: samples, interior point, normal; triangles for the sense.
    b.inner.resize(nv); b.normal.resize(nv);
    std::vector<std::vector<NP>> samples(nv);
    std::vector<NP> middle(nv);
    std::vector<std::vector<int>> neighbors(nv);
    for (std::size_t f=0;f<nv;++f) {
        b.inner[f]=np(w.faces[f].inner);
        samples[f].push_back(b.inner[f]);
        NP sum;
        int n=0;
        for (auto& loop:g.fields[f].loops) for (int e:loop) {
            for (auto& p:rm[std::abs(e)-1]) { samples[f].push_back(p); sum=sum+p; ++n; }
            const auto& x=b.neighbors[std::abs(e)-1];
            const int other=x[0]==int(f)?x[1]:x[0];
            if (other>=0 && other!=int(f)) neighbors[f].push_back(other);
        }
        middle[f]=n?sum/double(n):b.inner[f];
        std::stable_sort(neighbors[f].begin(),neighbors[f].end());
        neighbors[f].erase(std::unique(neighbors[f].begin(),neighbors[f].end()),neighbors[f].end());
    }
    auto triangle=[&](std::uint32_t t,int j){ const auto i=w.triangles[3*t+j];
        return NP{w.points[3*i],w.points[3*i+1],w.points[3*i+2]}; };
    std::vector<std::vector<std::pair<NP,NP>>> three(nv); // (middle, normal * area)
    for (std::size_t f=0;f<nv;++f) {
        const auto& v=w.faces[f];
        NP sum;
        for (std::uint32_t t=v.first;t<v.first+v.count;++t) {
            const NP a=triangle(t,0),c=triangle(t,1),d=triangle(t,2);
            const NP n=cross(c-a,d-a)*.5;
            three[f].push_back({(a+c+d)/3.,n});
            sum=sum+n;
        }
        b.normal[f]=unit(sum);
        if (samples[f].size()==1) // no edges (full sphere or torus): mesh points
            for (std::uint32_t t=v.first;t<v.first+v.count && samples[f].size()<12;++t) samples[f].push_back(triangle(t,0));
    }
    const double tol_mesh=std::max(tol,1e-6*scale); // mesh points are float
    // 1. Surfaces.
    b.surface.assign(nv,-1);
    b.source.assign(nv,-1);
    std::vector<std::string> base(nv);
    std::vector<int> kind(nv,0); // 0 not yet, 1 surface, 2 edge, 3 corner, 4 derived
    auto on_surface=[&](std::size_t f,const Surface& d,bool sense) {
        const double t=samples[f].size()>1 && g.fields[f].loops.empty()?tol_mesh:tol;
        for (auto& p:samples[f]) if (!(std::abs(distance(d,p))<=t)) return false;
        double s=0;
        for (auto& [m,n]:three[f]) s+=dot(n,gradient(d,m));
        return sense?s>0:s<0;
    };
    for (std::size_t f=0;f<nv;++f) {
        int best=-1;
        for (std::size_t i=0;i<h.surfaces.size();++i) {
            if (!on_surface(f,h.surfaces[i],true)) continue;
            const auto turn=[&](int j) { return std::pair(h.surfaces[j].step,h.surfaces[j].part); };
            if (best<0 || turn(int(i))<turn(best)) best=int(i);
        }
        if (best>=0) { b.surface[f]=best; base[f]=h.surfaces[best].name; kind[f]=1; }
    }
    // 2. Derived faces, in rounds on the state of the previous round (independent of the order).
    std::vector<std::string> source_name(nv); // edge, corner or surface name inside the brackets
    for (bool further=true;further;) {
        further=false;
        const auto previous_base=base;
        const auto previous_kind=kind;
        const auto previous_source=b.source;
        const auto previous_source_name=source_name;
        for (std::size_t f=0;f<nv;++f) {
            if (previous_kind[f]) continue;
            std::set<std::string> nb;
            for (int x:neighbors[f]) if (previous_kind[x]) nb.insert(without(previous_base[x],'#'));
            // a. Face of an edge operation: both faces of the chosen edge are neighbors.
            int bi=-1; const Source::EdgeRef* br=nullptr; double bd=1e300;
            for (std::size_t j=0;j<h.sources.size();++j) {
                const auto& source=h.sources[j];
                for (auto& r:source.edges) {
                    if (!nb.count(without(r.a,'#')) || !nb.count(without(r.b,'#'))) continue;
                    const double d=until_polyline(b.inner[f],r.samples);
                    if (!br || d<bd) { bi=int(j); br=&r; bd=d; }
                }
            }
            if (br) {
                b.source[f]=bi; kind[f]=2; source_name[f]=br->name;
                base[f]=h.sources[bi].name+"["+br->name+"]";
                further=true;
                continue;
            }
            // b. Corner: two or more neighbors from the same edge or shell operation.
            std::map<int,std::set<std::string>> per;
            std::map<int,int> tally;
            for (int x:neighbors[f]) if ((previous_kind[x]==2 || previous_kind[x]==4) && previous_source[x]>=0) {
                ++tally[previous_source[x]];
                const auto& n=previous_source_name[x];
                const auto r=parse(n);
                if (previous_kind[x]==2 && r.valid) { per[previous_source[x]].insert(without(r.a,'#')); per[previous_source[x]].insert(without(r.b,'#')); }
                else per[previous_source[x]].insert(without(n,'#'));
            }
            int angle=-1;
            for (auto& [j,n]:tally) if (n>=2 && (angle<0 || j>angle)) angle=j;
            if (angle>=0) {
                std::string s;
                for (auto& x:per[angle]) s+=(s.empty()?"":"&")+x;
                b.source[f]=angle; kind[f]=3; source_name[f]=s;
                base[f]=h.sources[angle].name+"["+s+"]";
                further=true;
                continue;
            }
            // c. Offset surface of a shell, thicken or offset operation.
            for (std::size_t j=h.sources.size();j-->0 && !kind[f];) {
                const auto& source=h.sources[j];
                for (double s:source.distances) {
                    for (std::size_t i=0;i<h.surfaces.size() && !kind[f];++i) {
                        if (std::pair(h.surfaces[i].step,h.surfaces[i].part)>=std::pair(source.step,source.part)) continue;
                        const Surface d=shifted(h.surfaces[i],s);
                        if (on_surface(f,d,true) || on_surface(f,d,false)) {
                            b.source[f]=int(j); kind[f]=4; source_name[f]=h.surfaces[i].name;
                            base[f]=source.name+"["+h.surfaces[i].name+"]";
                            further=true;
                        }
                    }
                }
            }
        }
    }
    // 3. Suffixes for split faces.
    for (std::size_t f=0;f<nv;++f) if (!kind[f]) base[f]="unknown";
    std::map<std::string,std::vector<int>> group;
    for (std::size_t f=0;f<nv;++f) group[base[f]].push_back(int(f));
    b.faces.resize(nv);
    const double q=std::max(tol*10,1e-6*scale);
    for (auto& [name,row]:group) {
        std::stable_sort(row.begin(),row.end(),[&](int x,int y){ return before(middle[x],middle[y],q); });
        for (std::size_t i=0;i<row.size();++i)
            b.faces[row[i]]=row.size()==1 && name!="unknown"?name:name+"#"+std::to_string(i+1);
    }
    // 4. Edges to their two faces.
    std::map<std::string,std::vector<int>> r_group;
    for (std::size_t i=0;i<nr;++i) {
        const auto& x=b.neighbors[i];
        std::string a=x[0]>=0?b.faces[x[0]]:"",c=x[1]>=0?b.faces[x[1]]:"";
        if (c<a) std::swap(a,c);
        r_group[a+"|"+c].push_back(int(i));
    }
    b.edges.resize(nr);
    for (auto& [name,row]:r_group) {
        std::stable_sort(row.begin(),row.end(),[&](int x,int y){ return before(rm[x][2],rm[y][2],q); });
        for (std::size_t i=0;i<row.size();++i)
            b.edges[row[i]]=row.size()==1?name:name+"~"+std::to_string(i+1);
    }
    // 5. Provenance.
    b.provenance.resize(nv);
    for (std::size_t f=0;f<nv;++f) {
        auto& x=b.provenance[f];
        x.face=b.faces[f];
        if (kind[f]==1) {
            const auto& d=h.surfaces[b.surface[f]];
            const auto i=d.name.find('/');
            x.operation=d.name.substr(0,std::min(i,d.name.find('.')));
            x.element=d.element;
            x.kind=d.source>=0?"displaced":"shape";
            if (d.source>=0) x.operation=d.name.substr(0,i);
        } else if (kind[f]) {
            const auto& br=h.sources[b.source[f]];
            x.operation=br.name.substr(0,br.name.find('/'));
            x.element="["+source_name[f]+"]";
            x.kind=kind[f]==2?"edge":kind[f]==3?"corner":"derived";
        } else x.kind="unknown";
    }
    return b;
}

// ---------------------------------------------------------------- building
double ms_since(std::chrono::steady_clock::time_point t0) {
    return std::chrono::duration<double,std::milli>(std::chrono::steady_clock::now()-t0).count();
}
std::shared_ptr<State> build_recipe(const std::string& ops) {
    const std::string bank="[{\"name\":\"solid\",\"ops\":["+ops+"]}]";
    wkern::FeatRecipe extra;
    wkern::SweepRecipe sweep_op;
    auto make=wkern::find_recipe(bank,"solid",&extra,&sweep_op);
    require(bool(make),"recipe unreadable");
    auto t=std::make_shared<State>();
    if (sweep_op) {
        auto v=wkern::sweep::build(*sweep_op,true);
        const double x=wkern::feat::filleted(v.model.volume);
        require(x>0 && std::isfinite(x),"empty bound after the sweep");
        t->model=std::make_shared<const wkern::feat::Model>(std::move(v.model));
        return t;
    }
    if (extra) if (auto m=wkern::feat::build_operation(extra())) {
        const double v=wkern::feat::filleted(m->volume),a=wkern::feat::filleted(m->area);
        require(v>0 && a>0 && std::isfinite(v) && std::isfinite(a),"empty bound after the operation");
        t->model=std::make_shared<const wkern::feat::Model>(std::move(*m));
        return t;
    }
    auto b=wkern::build_for_export(make());
    require(b.ignored.empty(),b.ignored.empty()?"":"choice skipped: "+b.ignored.front().reason);
    t->brep=std::make_shared<const wkern::BRep>(std::move(b));
    return t;
}


// ---------------------------------------------------------------- exact choice points
// The kernel tests a face choice exactly (rationally): the point must lie precisely on the face. On a plane
// perpendicular to an axis that coordinate gets its value on the 1e-6 mm grid; on a cylinder along an axis the
// point goes on a direction (a, b) / 5^j with a + bi = (3 + 4i)^j, so that center + radius * direction is a
// finite decimal. Otherwise: the interior point itself.
double grid(double x,double q) { return std::nearbyint(x/q)*q; }
double um(double x) { return std::nearbyint(x*1000)/1000; }
std::string decimal(long long numerator,int power) { // numerator * 10^-power
    const bool min=numerator<0;
    std::string t=std::to_string(min?-numerator:numerator);
    if (power>0) {
        if (int(t.size())<=power) t.insert(0,std::size_t(power+1-int(t.size())),'0');
        t.insert(t.size()-std::size_t(power),".");
        while (t.back()=='0') t.pop_back();
        if (t.back()=='.') t.pop_back();
    }
    return (min && t!="0"?"-":"")+t;
}
// Point on the nm grid, written as an exact decimal (the kernel reads edges exactly; conversion noise drops
// out).
W nm_point(NP p) {
    W w=w_list();
    for (double x:{p.x,p.y,p.z}) { W g; g.kind='#'; g.s=decimal(std::llround(x*1e6),6); w.a.push_back(g); }
    return w;
}
W exact_point(const N::Field& v,NP inner,NP normal) {
    double c[3]={inner.x,inner.y,inner.z};
    auto out=[&](std::array<std::string,3> t){ W w=w_list(); for (auto& x:t) { W g; g.kind='#'; g.s=x; w.a.push_back(g); } return w; };
    const double n[3]={normal.x,normal.y,normal.z};
    for (int k=0;k<3;++k) if (std::abs(std::abs(n[k])-1)<1e-9 && (!v.analytic || v.analytic->kind==0)) {
        std::array<std::string,3> t;
        for (int j=0;j<3;++j) t[j]=number(j==k?grid(c[j],1e-6):um(c[j]));
        return out(t);
    }
    if (v.analytic && v.analytic->kind==1) {
        const auto& a=*v.analytic;
        const double z[3]={a.z.x,a.z.y,a.z.z},o[3]={a.o.x,a.o.y,a.o.z};
        for (int k=0;k<3;++k) {
            if (std::abs(std::abs(z[k])-1)>=1e-12) continue;
            const int u=(k+1)%3,w=(k+2)%3;
            const double cu=o[u]*1000,cw=o[w]*1000,rr=a.r*1000;
            if (std::abs(cu-std::nearbyint(cu))>1e-6 || std::abs(cw-std::nearbyint(cw))>1e-6 ||
                std::abs(rr-std::nearbyint(rr))>1e-6) break;
            const long long Cu=std::llround(cu),Cw=std::llround(cw),R=std::llround(rr);
            const double du=c[u]-o[u],dw=c[w]-o[w],l=std::sqrt(du*du+dw*dw);
            if (!(l>0) || std::abs(Cu)>100000000 || std::abs(Cw)>100000000 || R>100000000) break;
            long long best_a=1,best_b=0,best_m=1;
            int best_j=0;
            double bd=-2;
            long long pa=1,pb=0,m=1;
            for (int j=0;j<=8;++j) {
                for (int s=0;s<8;++s) {
                    long long x=s&4?pb:pa,y=s&4?pa:pb;
                    if (s&1) x=-x;
                    if (s&2) y=-y;
                    const double d=(du*double(x)+dw*double(y))/(l*double(m));
                    if (d>bd+1e-12) { bd=d; best_a=x; best_b=y; best_m=m; best_j=j; }
                }
                const long long after=pa*3-pb*4,nb=pa*4+pb*3;
                pa=after; pb=nb; m*=5;
            }
            // (C * m + R * a) / (1000 * m) = (C * m + R * a) * 2^j / 10^(3 + j)
            const long long f=1LL<<best_j;
            std::array<std::string,3> t;
            t[k]=number(um(c[k]));
            t[u]=decimal((Cu*best_m+R*best_a)*f,3+best_j);
            t[w]=decimal((Cw*best_m+R*best_b)*f,3+best_j);
            return out(t);
        }
    }
    return w_point(inner);
}

// ---------------------------------------------------------------- operations: kinds and parameters
bool shape_op(const std::string& s) { return s=="base" || s=="subtract" || s=="add" || s=="intersect"; }
bool edge_op(const std::string& s) { return s=="chamfer" || s=="fillet"; }
bool face_op(const std::string& s) {
    return s=="draft" || s=="shell" || s=="thicken" || s=="delete_faces" || s=="move_faces" || s=="offset_faces";
}
bool directop(const std::string& s) { return s=="delete_faces" || s=="move_faces" || s=="offset_faces" || s=="draft"; }

// The operation itself (without ["if", condition, ...]).
const W& kernel_op(const W& op) { return op.kind=='[' && op.a.size()==3 && op.a[0].s=="if"?op.a[2]:op; }
W& kernel_op(W& op) { return op.kind=='[' && op.a.size()==3 && op.a[0].s=="if"?op.a[2]:op; }

struct ParamPath { std::string name; std::vector<int> path; bool run_main=true; std::string kind; };
void shape_params(const W& v,std::vector<int> before,std::vector<ParamPath>& out) {
    if (v.kind!='[' || v.a.empty()) return;
    const std::string& s=v.a[0].s;
    auto p=[&](const char* n,std::vector<int> rest,bool run_main=true,const char* kind="number") {
        auto q=before; q.insert(q.end(),rest.begin(),rest.end());
        out.push_back({n,q,run_main,kind});
    };
    if (s=="rotate") {
        p("rotation_axis",{2},true,"point"); p("degrees",{3}); p("rotation_center",{4},true,"point"); p("translation",{5},true,"point");
        auto q=before; q.push_back(1);
        shape_params(v.a[1],q,out);
    } else if (s=="pattern") {
        auto q=before; q.push_back(1);
        shape_params(v.a[1],q,out);
        for (std::size_t j=2;j<v.a.size();++j) {
            const std::string n=std::to_string(j-1);
            out.push_back({"step"+n,[&]{ auto r=before; r.insert(r.end(),{int(j),0}); return r; }(),true,"point"});
            out.push_back({"count"+n,[&]{ auto r=before; r.insert(r.end(),{int(j),1}); return r; }(),true,"number"});
        }
    } else if (s=="box") {
        p("corner",{1},true,"point"); p("sizes",{2},true,"point");
        p("length",{2,0},false); p("width",{2,1},false); p("height",{2,2},false);
    } else if (s=="cyl") {
        p("base",{1},true,"point"); p("radius",{2}); p("height",{3}); p("axis",{4},true,"text");
    } else if (s=="cone") {
        p("base",{1},true,"point"); p("bottom_radius",{2}); p("top_radius",{3}); p("height",{4}); p("axis",{5},true,"text");
    } else if (s=="sphere") {
        p("center",{1},true,"point"); p("radius",{2});
    } else if (s=="torus") {
        p("center",{1},true,"point"); p("major_radius",{2}); p("tube_radius",{3}); p("begin",{4}); p("end",{5});
    } else if (s=="revolved") {
        p("profile",{1},true,"list"); p("base",{2},true,"point");
    } else if (is_prism(s)) {
        p("profile",{1},true,"list"); p("begin",{2}); p("length",{3});
    } else if (is_wall(s)) {
        p("line",{1},true,"list"); p("left",{2}); p("right",{3}); p("closed",{4},true,"text"); p("begin",{5}); p("height",{6});
    } else if (s=="part") {
        p("rotation_axis",{2},true,"point"); p("degrees",{3}); p("translation",{4},true,"point");
    }
}
std::vector<ParamPath> params_of(const W& op0) {
    const W& op=kernel_op(op0);
    std::vector<ParamPath> out;
    if (op.kind!='[' || op.a.empty()) return out;
    const std::string& s=op.a[0].s;
    const int before=&op==&op0?0:2; // path inside ["if", c, op]
    auto path=[&](std::vector<int> r){ if (before) r.insert(r.begin(),before); return r; };
    auto p=[&](const char* n,std::vector<int> r,const char* kind="number") { out.push_back({n,path(r),true,kind}); };
    if (shape_op(s) && op.a.size()>1) shape_params(op.a[1],path({1}),out);
    else if (s=="chamfer") { p("edges",{1},"choice"); if (op.a.size()>2 && op.a[2].kind!='{') p("distance",{2}); }
    else if (s=="fillet") { p("edges",{1},"choice"); if (op.a.size()>2 && op.a[2].kind!='{') p("radius",{2}); }
    else if (s=="draft") { p("faces",{1},"choice"); p("direction",{2},"point"); p("neutral",{3},"point"); p("angle",{4}); }
    else if (s=="shell" || s=="thicken") { p("faces",{1},"choice"); p("thickness",{2}); }
    else if (s=="offset") p("distance",{1});
    else if (s=="delete_faces") p("faces",{1},"choice");
    else if (s=="move_faces") { p("faces",{1},"choice"); p("translation",{2},"point"); }
    else if (s=="offset_faces") { p("faces",{1},"choice"); p("distance",{2}); }
    else if (s=="mirror") p("axis",{1},"text");
    if (before) out.insert(out.begin(),{"condition",{1},true,"number"});
    return out;
}
W* node(W& w,const std::vector<int>& path) {
    W* x=&w;
    for (int i:path) { if (x->kind!='[' || i<0 || std::size_t(i)>=x->a.size()) return nullptr; x=&x->a[i]; }
    return x;
}
const W* node(const W& w,const std::vector<int>& path) { return node(const_cast<W&>(w),path); }
// Path of a parameter by name, with part: "base.z", "sizes.2", "profile.3", "profile.3.1".
std::vector<int> find_path(const W& op,const std::string& name) {
    for (auto& p:params_of(op)) if (p.name==name) return p.path;
    const auto i=name.find('.');
    if (i!=std::string::npos) {
        auto path=find_path(op,name.substr(0,i));
        std::string rest=name.substr(i+1);
        while (!rest.empty()) {
            const auto j=rest.find('.');
            const std::string part=rest.substr(0,j);
            int k=-1;
            if (part=="x") k=0; else if (part=="y") k=1; else if (part=="z") k=2;
            else { k=0; for (char c:part) { require(c>='0' && c<='9',"unknown parameter "+name); k=k*10+(c-'0'); } }
            path.push_back(k);
            rest=j==std::string::npos?"":rest.substr(j+1);
        }
        require(node(op,path)!=nullptr,"unknown parameter "+name);
        return path;
    }
    throw Error("unknown parameter "+name);
}

std::string base_name(const W& op0) {
    const W& op=kernel_op(op0);
    require(op.kind=='[' && !op.a.empty() && op.a[0].kind=='"',"operation expected: [kind, ...]");
    const std::string& s=op.a[0].s;
    if (shape_op(s) && op.a.size()>1) {
        const W* v=&op.a[1];
        while (v->kind=='[' && v->a.size()>1 && (v->a[0].s=="rotate" || v->a[0].s=="pattern")) v=&v->a[1];
        const std::string f=v->kind=='[' && !v->a.empty()?v->a[0].s:"";
        if (f=="box") return s=="subtract"?"cutout":"block";
        if (f=="cyl") return s=="subtract"?"hole":"cylinder";
        if (f=="cone") return "cone";
        if (f=="sphere") return "sphere";
        if (f=="torus") return "torus";
        if (f=="revolved") return "revolution";
        if (is_prism(f)) return "prism";
        if (is_wall(f)) return "wall";
        if (f=="part") return s=="subtract"?"cutout":"part";
        return "shape";
    }
    if (s=="chamfer") return "chamfer";
    if (s=="fillet") return "fillet";
    if (s=="thicken") return "thickening";
    if (directop(s)) return "direct";
    return s;
}
std::string shape_name(const W& op0) {
    const W& op=kernel_op(op0);
    if (op.a.size()<2 || !shape_op(op.a[0].s)) return {};
    const W* v=&op.a[1];
    while (v->kind=='[' && v->a.size()>1 && (v->a[0].s=="rotate" || v->a[0].s=="pattern")) v=&v->a[1];
    return v->kind=='[' && !v->a.empty()?v->a[0].s:"";
}

// Does a reference contain a face of this operation?
bool calls(const std::string& ref,const std::string& op) {
    for (std::size_t i=0;i+op.size()<=ref.size();++i) {
        if (ref.compare(i,op.size(),op)!=0) continue;
        const bool begin=i==0 || ref[i-1]=='[' || ref[i-1]=='|' || ref[i-1]=='&';
        const char after=i+op.size()<ref.size()?ref[i+op.size()]:'\0';
        if (begin && (after=='/' || after=='.' || after=='[')) return true;
    }
    return false;
}

} // namespace


// ---------------------------------------------------------------- state of the model
namespace {
struct StepData { std::string name; W op; std::vector<std::string> references; };
struct FlatPattern {
    std::string name,kind;
    std::string key;  // names and resolved operations up to and including this step
    std::vector<W> ops;   // resolved operations up to and including this step, as the exact kernel takes them (see kernel_ops)
    W op;                 // resolved operation
    std::shared_ptr<FlatPattern> before; // the previous step
    std::vector<int> chosen;             // edges of that step's shell an edge operation works on
    bool general=false;                  // built by apply_step: the exact kernel refused this step or an earlier one
    std::shared_ptr<const Model> part;   // the tool, when it is a model of its own
    bool parts=false;                    // this step or an earlier one has such a tool, or no other form there: no recipe for it
    std::shared_ptr<const History> hist; // up to and including this step
    std::shared_ptr<const State> state;
    std::shared_ptr<const Naming> names;
    std::uint64_t used=0;
};
std::string text_of(const std::vector<W>& ops) {
    std::string t;
    for (auto& op:ops) t+=(t.empty()?"":",")+text(op);
    return t;
}
// Takes one resolved operation into those for the exact kernel: a wall as prisms, a mirror as everything before it reflected.
// False when it has no such form.
bool take_in(std::vector<W>& ops,const W& op) {
    const std::string& kind=op.a[0].s;
    if (kind=="mirror") {
        require(op.a.size()==2 && op.a[1].kind=='"',"mirror: an axis expected");
        const int k=axis_of(op.a[1]).x!=0?0:axis_of(op.a[1]).y!=0?1:2;
        for (auto& before:ops) {
            auto m=mirrored_operation(before,k);
            if (!m) return false;
            before=std::move(*m);
        }
        return true;
    }
    if (!shape_op(kind) || is_part(op)) { ops.push_back(op); return !shape_op(kind); }
    const auto shapes=without_walls(op.a.at(1));
    if (shapes.size()>1 && kind!="base") return false;
    for (std::size_t i=0;i<shapes.size();++i) {
        W x=w_list();
        x.a={w_text(i?"subtract":kind),shapes[i]};
        ops.push_back(std::move(x));
    }
    return true;
}
// The solid of one shape. A turned shape the exact kernel does not know (a prism at any angle) is made upright and then turned, a
// prism with arcs is an extruded sketch, and a closed wall is one prism out of another.
Solid solid_of(const W& shape) {
    const auto prisms=without_walls(shape);
    if (prisms.size()==2) return solid_of(prisms[0]).difference(solid_of(prisms[1]));
    const W& only=prisms.front();
    const auto& v=only.a;
    if (is_prism(v.at(0).s)) if (const auto p=profile_of(v.at(1));has_arcs(p)) {
        const int k=v[0].s.back()-'x';
        const double begin=num(v.at(2)),length=num(v.at(3));
        // An extrusion goes against u x v: from the far end, except along y, where x and z have that sense already.
        Sketch s;
        (k==0?s.o.x:k==1?s.o.y:s.o.z)=k==1?begin:begin+length;
        s.u=k==0?P{0,1,0}:P{1,0,0};
        s.v=k==2?P{0,1,0}:P{0,0,1};
        for (auto& c:signed_area(p)<0?backwards(p):p) s.nodes.push_back({c.x,c.y,c.r,c.large});
        return Solid::extrusion(s,length);
    }
    try { return Solid(build_recipe("["+text(w_text("base"))+","+text(only)+"]")); }
    catch (const std::exception&) { if (v[0].s!="rotate" || v.size()!=6) throw; }
    return solid_of(v[1]).rotated(cp(point3(v[4])),cp(point3(v[2])),num(v[3])).translated(cp(point3(v[5])));
}
// One step on the solid before it (none for the base), by the operations of Solid. They go on with the general B-rep where the
// exact kernel has no form for the whole recipe (a cone in a chamfered block). Null: an operation Solid does not have in this form.
std::shared_ptr<const State> apply_step(const FlatPattern& u,const std::shared_ptr<const State>& before) {
    const Solid solid(before);
    Solid out;
    if (shape_op(u.kind)) {
        const auto& v=u.op.a.at(1).a;
        const Solid tool=u.part?u.part->solid().rotated({0,0,0},cp(point3(v.at(2))),num(v.at(3))).translated(cp(point3(v.at(4))))
                               :solid_of(u.op.a.at(1));
        out=u.kind=="base"?tool:u.kind=="add"?solid.fuse(tool):u.kind=="subtract"?solid.difference(tool):solid.intersection(tool);
    } else if (u.kind=="mirror") {
        const NP n=axis_of(u.op.a.at(1));
        out=mirrored(solid,{0,0,0},cp(n));
    } else if (edge_op(u.kind) && !u.chosen.empty() && u.op.a.size()==3 && u.op.a[2].kind=='#') {
        const double size=num(u.op.a[2]);
        out=u.kind=="chamfer"?solid.chamfered(u.chosen,size):solid.filleted(u.chosen,size);
    } else return nullptr;
    require(!out.empty(),"nothing left after the operation");
    return out.state();
}
// Shared by copies of a model. A result depends only on its key; the lock makes computing with two copies at
// once (in two threads) safe, and the outcome is the same as one after the other.
struct Cache {
    std::map<std::string,std::shared_ptr<FlatPattern>> m;
    std::uint64_t rounded=0;
    std::recursive_mutex slot;
};

// Wildcard: * stands for any run of characters.
bool wildcard(const char* p,const char* t) {
    if (*p=='\0') return *t=='\0';
    if (*p=='*') {
        for (;;) { if (wildcard(p+1,t)) return true; if (*t=='\0') return false; ++t; }
    }
    return *p==*t && wildcard(p+1,t+1);
}
bool has_wildcard(const std::string& r) { return r.find('*')!=std::string::npos; }
std::vector<int> locate_faces(const Naming& nm,const std::string& ref) {
    std::vector<int> out;
    if (has_wildcard(ref)) {
        for (std::size_t i=0;i<nm.faces.size();++i)
            if (wildcard(ref.c_str(),without(nm.faces[i],'#').c_str()) || wildcard(ref.c_str(),nm.faces[i].c_str())) out.push_back(int(i));
        return out;
    }
    for (std::size_t i=0;i<nm.faces.size();++i) if (nm.faces[i]==ref) out.push_back(int(i));
    if (!out.empty()) return out;
    for (std::size_t i=0;i<nm.faces.size();++i) if (face_past(ref,nm.faces[i])) out.push_back(int(i));
    if (!out.empty() || !has(ref,'#')) return out;
    for (std::size_t i=0;i<nm.faces.size();++i) if (nm.faces[i]==without(ref,'#')) out.push_back(int(i));
    return out;
}
bool face_past2(const std::string& ref,const std::string& name) {
    return face_past(ref,name) || (has(ref,'#') && without(ref,'#')==name);
}
bool edge_past(const std::string& ref,const std::string& name) {
    if (ref==name) return true;
    const auto r=parse(ref),e=parse(name);
    if (!r.valid || !e.valid) return false;
    return (face_past2(r.a,e.a) && face_past2(r.b,e.b)) || (face_past2(r.a,e.b) && face_past2(r.b,e.a));
}
std::vector<int> locate_edges(const Naming& nm,const std::string& ref) {
    std::vector<int> out;
    if (has_wildcard(ref)) {
        const auto r=parse(ref);
        if (!r.valid) return out;
        for (std::size_t i=0;i<nm.edges.size();++i) {
            const auto e=parse(nm.edges[i]);
            if (!e.valid) continue;
            const std::string a=without(e.a,'#'),b=without(e.b,'#');
            if (a==b) continue; // seam inside one face
            if ((wildcard(r.a.c_str(),a.c_str()) && wildcard(r.b.c_str(),b.c_str())) ||
                (wildcard(r.a.c_str(),b.c_str()) && wildcard(r.b.c_str(),a.c_str()))) out.push_back(int(i));
        }
        return out;
    }
    for (std::size_t i=0;i<nm.edges.size();++i) if (nm.edges[i]==ref) out.push_back(int(i));
    if (!out.empty()) return out;
    for (std::size_t i=0;i<nm.edges.size();++i) if (edge_past(ref,nm.edges[i])) out.push_back(int(i));
    if (has(ref,'~') && out.size()>1) {
        std::vector<int> same;
        const std::string n=ref.substr(outer_hooks(ref,'~',true));
        for (int i:out) if (nm.edges[i].size()>=n.size() && nm.edges[i].compare(nm.edges[i].size()-n.size(),n.size(),n)==0)
            same.push_back(i);
        if (!same.empty()) return same;
    }
    return out;
}
std::array<NP,2> box(const N::Curve& k) {
    NP lo=k.p.front(),hi=lo;
    for (auto q:sample_mesh(k,1e-4)) {
        lo={std::min(lo.x,q.x),std::min(lo.y,q.y),std::min(lo.z,q.z)};
        hi={std::max(hi.x,q.x),std::max(hi.y,q.y),std::max(hi.z,q.z)};
    }
    return {lo,hi};
}
} // namespace

struct Model::Inner {
    std::string name="model";
    std::vector<std::pair<std::string,std::string>> parameters;
    std::vector<StepData> steps;
    std::vector<std::pair<std::string,W>> rest;
    std::map<std::string,std::pair<double,double>> range; // public parameters: min, max
    std::shared_ptr<Cache> cache=std::make_shared<Cache>();
    // Computed (shared on copy; empty after a change).
    mutable std::shared_ptr<const std::vector<std::shared_ptr<FlatPattern>>> out;
    mutable Measurement measurement;
    std::string message;

    std::map<std::string,double> values() const {
        std::map<std::string,double> m;
        for (auto& [k,v]:parameters) m[k]=std::stod(v);
        return m;
    }
    static W filled_in(const W& op,const std::map<std::string,double>& w) {
        W x=op,part;
        const bool own=is_part(kernel_op(x)); // the expressions of a part are about its own variables
        if (own) std::swap(part,kernel_op(x).a[1].a[1]);
        prm::Calculator r{{w}};
        prm::fill(x,r);
        if (own) std::swap(part,kernel_op(x).a[1].a[1]);
        return x;
    }
    void certain_built(FlatPattern& u) const {
        std::lock_guard<std::recursive_mutex> slot(cache->slot);
        if (u.state) return;
        const auto t0=std::chrono::steady_clock::now();
        std::string reason;
        if (!u.parts && (!u.before || !u.before->general))
            try { u.state=build_recipe(text_of(u.ops)); }
            catch (const std::exception& e) { reason=e.what(); }
        if (!u.state) {
            if (u.before) certain_built(*u.before); // its own refusal names the step it comes from
            try { u.state=apply_step(u,u.before?u.before->state:nullptr); }
            catch (const std::exception& e) { reason+=(reason.empty()?"":"; ")+std::string(e.what()); }
            u.general=bool(u.state);
        }
        if (!u.state) throw Error(u.name+": "+(reason.empty()?"no such operation on a general B-rep":reason));
        measurement.ms_build+=ms_since(t0);
        ++measurement.built;
    }
    void certain_named(FlatPattern& u) const {
        std::lock_guard<std::recursive_mutex> slot(cache->slot);
        certain_built(u);
        if (u.names) return;
        try {
            auto t0=std::chrono::steady_clock::now();
            const auto& shell=shell_of(*u.state);
            measurement.ms_shell+=ms_since(t0);
            // The mesh for the viewport (chord 0.5 mm); if meshing fails, another chord.
            t0=std::chrono::steady_clock::now();
            Solid l(u.state);
            std::string reason;
            for (double k:{.5,.35,.8,.25,1.5}) {
                try { l.display(k); reason.clear(); break; }
                catch (const std::exception& e) { if (reason.empty()) reason=e.what(); }
            }
            if (!reason.empty()) throw Error(reason);
            measurement.ms_mesh+=ms_since(t0);
            t0=std::chrono::steady_clock::now();
            u.names=std::make_shared<const Naming>(label(shell,*u.state->display,*u.hist));
            measurement.ms_names+=ms_since(t0);
        } catch (const std::exception& e) { throw Error(u.name+": "+e.what()); }
        ++measurement.named;
    }
    const std::vector<std::shared_ptr<FlatPattern>>& compute() const;
    const FlatPattern& last() const {
        const auto& r=compute();
        for (std::size_t i=r.size();i-->0;) if (r[i]) return *r[i];
        throw Error("empty model");
    }
    int step(const std::string& n) const {
        for (std::size_t i=0;i<steps.size();++i) if (steps[i].name==n) return int(i);
        return -1;
    }
    int required(const std::string& n) const {
        const int k=step(n);
        require(k>=0,"unknown operation "+n);
        return k;
    }
    std::string unique_name(const std::string& base) const {
        for (int i=1;;++i) { const std::string n=base+std::to_string(i); if (step(n)<0) return n; }
    }
    // The variable an expression just names ("=H"), otherwise "".
    std::string bare_variable(const W& x) const {
        if (!is_expression(x)) return {};
        const std::string n=trim(x.s.substr(1));
        for (auto& [k,v]:parameters) if (k==n) return k;
        return {};
    }
    void set_var(const std::string& n,double x) {
        if (auto it=range.find(n);it!=range.end())
            require(x>=it->second.first && x<=it->second.second,
                n+" = "+number(x)+" outside the range ["+number(it->second.first)+", "+number(it->second.second)+"]");
        for (auto& [k,v]:parameters) if (k==n) { v=number(x); return; }
        parameters.push_back({n,number(x)});
    }
    double filled_in_value(int k,const std::vector<int>& path) const {
        const W op=filled_in(steps[k].op,values());
        const W* x=node(op,path);
        require(x!=nullptr,"unknown parameter");
        return num(*x);
    }
    std::string param_name(int k,const std::vector<int>& path) const;
    // Change a number in the tree by d: a number directly, a variable ("=H") via the variable, an expression in
    // one variable via that variable (linear), otherwise the expression becomes a number.
    void increase(int k,const std::vector<int>& path,double d);
    // A direction in the axes of the result, seen from step k: back through every mirror after it.
    NP seen_from(int k,NP d) const {
        for (std::size_t i=steps.size();i-->std::size_t(k)+1;)
            if (kernel_op(steps[i].op).a[0].s=="mirror") { const NP n=axis_of(kernel_op(steps[i].op).a.at(1)); d=d-n*(2*dot(n,d)); }
        return d;
    }
    void set_number(int k,const std::vector<int>& path,double x) {
        W* n=node(steps[k].op,path);
        require(n!=nullptr,"unknown parameter");
        const std::string v=bare_variable(*n);
        if (!v.empty()) set_var(v,x);
        else *n=w_number(x);
    }
    std::vector<std::pair<std::vector<int>,double>> shape_delta(int k,const Surface& d,double dt) const;
    std::vector<int> size_path(const Surface& d) const;
    void push_shape(int k,const Surface& d,double dt);
    void remove_step(int k,std::string& message);
    std::string add_direct(const std::string& kind,const std::string& face,const W& extra);
    // A change of the part that is the tool of step k.
    template<class F> void change_part(int k,F f) {
        W& model=kernel_op(steps[k].op).a[1].a[1];
        Model part=Model::read(text(model));
        f(part);
        model=read_w(part.json());
        message=steps[k].name+": "+part.message();
    }
};

const std::vector<std::shared_ptr<FlatPattern>>& Model::Inner::compute() const {
    if (out) return *out;
    std::lock_guard<std::recursive_mutex> slot(cache->slot);
    if (out) return *out;
    const auto t0=std::chrono::steady_clock::now();
    measurement=Measurement{};
    const auto w=values();
    auto& c=*cache;
    ++c.rounded;
    auto row=std::make_shared<std::vector<std::shared_ptr<FlatPattern>>>();
    std::shared_ptr<FlatPattern> previous;
    std::string key;
    for (std::size_t k=0;k<steps.size();++k) {
        const auto& sd=steps[k];
        W op;
        try { op=filled_in(sd.op,w); }
        catch (const std::exception& e) { throw Error(sd.name+": "+e.what()); }
        if (op.kind=='[' && op.a.size()==3 && op.a[0].s=="if") {
            if (op.a[1].kind!='#' || num(op.a[1])==0) { row->push_back(nullptr); continue; }
            W x=op.a[2];
            op=std::move(x);
        }
        require(op.kind=='[' && !op.a.empty() && op.a[0].kind=='"',sd.name+": operation expected");
        const std::string kind=op.a[0].s;
        std::vector<Source::EdgeRef> edges;
        std::vector<int> faces,chosen_edges;
        if (!sd.references.empty() && (edge_op(kind) || face_op(kind))) {
            require(previous!=nullptr,sd.name+": reference without a solid before it");
            require(op.a.size()>=2,sd.name+": missing choice");
            certain_named(*previous);
            const auto& nm=*previous->names;
            const auto& g=shell_of(*previous->state);
            W sel; sel.kind='{';
            W list=w_list();
            if (edge_op(kind)) {
                std::set<int> chosen;
                for (auto& ref:sd.references) {
                    const auto r=locate_edges(nm,ref);
                    require(!r.empty(),sd.name+": edge "+ref+" not found in "+previous->name);
                    chosen.insert(r.begin(),r.end());
                }
                // Connected pieces with the same pair of faces (a circle in four arcs) are one edge of the
                // kernel: one envelope, one edge for the names.
                const std::vector<int> row(chosen.begin(),chosen.end());
                chosen_edges=row;
                auto pairing=[&](int i){ std::string x=without(nm.faces.at(nm.neighbors[i][0]),'#'),y=without(nm.faces.at(nm.neighbors[i][1]),'#');
                                     if (y<x) std::swap(x,y); return x+"|"+y; };
                std::vector<int> parent(row.size());
                for (std::size_t i=0;i<row.size();++i) parent[i]=int(i);
                auto root=[&](int i){ while (parent[i]!=i) i=parent[i]=parent[parent[i]]; return i; };
                for (std::size_t i=0;i<row.size();++i) for (std::size_t j=i+1;j<row.size();++j) {
                    const auto& p=g.edges[row[i]];
                    const auto& q=g.edges[row[j]];
                    if ((p.a==q.a || p.a==q.b || p.b==q.a || p.b==q.b) && pairing(row[i])==pairing(row[j]))
                        parent[root(int(j))]=root(int(i));
                }
                std::map<int,std::vector<int>> groups;
                for (std::size_t i=0;i<row.size();++i) groups[root(int(i))].push_back(row[i]);
                for (auto& [w0,members]:groups) {
                    std::array<NP,2> d=box(g.edges[members[0]].curve);
                    std::vector<NP> samples;
                    for (int i:members) {
                        const auto e=box(g.edges[i].curve);
                        d[0]={std::min(d[0].x,e[0].x),std::min(d[0].y,e[0].y),std::min(d[0].z,e[0].z)};
                        d[1]={std::max(d[1].x,e[1].x),std::max(d[1].y,e[1].y),std::max(d[1].z,e[1].z)};
                        for (auto& q:sample_mesh(g.edges[i].curve,.5)) samples.push_back(q);
                    }
                    W duo=w_list();
                    duo.a={nm_point(d[0]),nm_point(d[1])};
                    list.a.push_back(duo);
                    const int i=members[0];
                    const auto x=nm.neighbors[i];
                    std::string name=members.size()==1?nm.edges[i]:pairing(i);
                    edges.push_back({name,x[0]>=0?nm.faces[x[0]]:"",x[1]>=0?nm.faces[x[1]]:"",samples});
                }
                sel.o={{"kind",w_text("edges")},{"list",list}};
            } else {
                std::set<int> chosen;
                for (auto& ref:sd.references) {
                    const auto r=locate_faces(nm,ref);
                    require(!r.empty(),sd.name+": face "+ref+" not found in "+previous->name);
                    chosen.insert(r.begin(),r.end());
                }
                for (int f:chosen) { list.a.push_back(exact_point(g.fields[f],nm.inner[f],nm.normal[f])); faces.push_back(f); }
                sel.o={{"kind",w_text("faces")},{"points",list}};
            }
            op.a[1]=sel;
        } else if ((edge_op(kind) || face_op(kind)) && previous && op.a.size()>1 && op.a[1].kind=='{') {
            // Choice by coordinates (a recipe without names): the chosen edges and faces for the names.
            const W* l=op.a[1].field(edge_op(kind)?"list":"points");
            if (l && l->kind=='[' && !l->a.empty()) {
                certain_named(*previous);
                const auto& nm=*previous->names;
                const auto& g=shell_of(*previous->state);
                try {
                    if (edge_op(kind)) {
                        std::vector<std::array<NP,2>> boxes;
                        for (auto& r:g.edges) boxes.push_back(box(r.curve));
                        for (auto& pairing:l->a) {
                            const NP p=point3(pairing.a.at(0)),q=point3(pairing.a.at(1));
                            const NP lo{std::min(p.x,q.x),std::min(p.y,q.y),std::min(p.z,q.z)};
                            const NP hi{std::max(p.x,q.x),std::max(p.y,q.y),std::max(p.z,q.z)};
                            int best=-1;
                            double bd=1e300;
                            for (std::size_t i=0;i<boxes.size();++i) {
                                const double d=norm(boxes[i][0]-lo)+norm(boxes[i][1]-hi);
                                if (d<bd) { bd=d; best=int(i); }
                            }
                            if (best<0 || bd>1e-3*std::max(1.,norm(hi-lo))) continue;
                            const auto x=nm.neighbors[best];
                            chosen_edges.push_back(best);
                            edges.push_back({nm.edges[best],x[0]>=0?nm.faces[x[0]]:"",x[1]>=0?nm.faces[x[1]]:"",
                                              sample_mesh(g.edges[best].curve,.5)});
                        }
                    } else {
                        const Solid lv(previous->state);
                        for (auto& p:l->a) faces.push_back(lv.face_at(cp(point3(p))));
                    }
                } catch (const std::exception& e) { throw Error(sd.name+": "+e.what()); }
            }
        }
        if (edge_op(kind) && previous && op.a.size()>2 && op.a[2].kind=='{') {
            // The reference faces of a chamfer by name ("face": "name" or ["name", ...]): a point inside each.
            for (auto& [field,v]:op.a[2].o) {
                std::vector<std::string> names;
                if (v.kind=='"') names.push_back(v.s);
                else if (v.kind=='[' && !v.a.empty() && v.a[0].kind=='"') for (auto& x:v.a) names.push_back(x.s);
                if (field!="face" || names.empty()) continue;
                certain_named(*previous);
                const auto& nm=*previous->names;
                const auto& g=shell_of(*previous->state);
                std::set<int> chosen;
                for (auto& ref:names) {
                    const auto r=locate_faces(nm,ref);
                    require(!r.empty(),sd.name+": face "+ref+" not found in "+previous->name);
                    chosen.insert(r.begin(),r.end());
                }
                v=w_list();
                for (int f:chosen) v.a.push_back(exact_point(g.fields[f],nm.inner[f],nm.normal[f]));
            }
        }
        key+=sd.name+"="+text(op)+";";
        std::shared_ptr<FlatPattern> u;
        if (auto it=c.m.find(key);it!=c.m.end()) { u=it->second; ++measurement.reused; }
        else {
            u=std::make_shared<FlatPattern>();
            u->name=sd.name; u->kind=kind; u->key=key; u->op=op;
            u->before=previous; u->chosen=std::move(chosen_edges);
            if (previous) u->ops=previous->ops;
            try { u->parts=!take_in(u->ops,op) || (previous && previous->parts); }
            catch (const std::exception& e) { throw Error(sd.name+": "+e.what()); }
            auto h=std::make_shared<History>(previous?*previous->hist:History{});
            try {
                if (shape_op(kind) && is_part(op)) {
                    require(previous!=nullptr,"a part works on the solid before it");
                    const Model part=Model::read(text(op.a[1].a[1]));
                    add_part(*h,*part.b_->last().hist,op,sd.name,int(k));
                    u->part=std::make_shared<const Model>(part);
                } else if (kind=="mirror") {
                    require(previous!=nullptr,"mirror: nothing before it");
                    reflect(*h,axis_of(op.a.at(1)));
                } else if (shape_op(kind)) for (auto& d:operation_surfaces(op,sd.name,int(k))) h->surfaces.push_back(d);
                else if (edge_op(kind) || kind=="shell" || kind=="thicken" || kind=="offset") {
                    Source b;
                    b.step=int(k); b.name=sd.name; b.kind=kind; b.edges=std::move(edges);
                    if (edge_op(kind) && op.a.size()>2 && op.a[2].kind=='#') b.size=num(op.a[2]);
                    if (kind=="offset") b.distances={num(op.a.at(1))};
                    else if (!edge_op(kind)) { const double t=num(op.a.at(2)); b.size=t; b.distances={-t,0,t}; }
                    h->sources.push_back(std::move(b));
                } else if ((kind=="move_faces" || kind=="offset_faces" || kind=="draft") && previous && previous->names) {
                    // The moved face keeps its name: a new surface with that name.
                    const auto& nm=*previous->names;
                    for (int f:faces) {
                        const int i=nm.surface[f];
                        if (i<0) continue;
                        Surface d=h->surfaces[i];
                        if (kind=="move_faces") d.o=d.o+point3(op.a.at(2));
                        else if (kind=="offset_faces") d=shifted(d,num(op.a.at(2)));
                        else {
                            if (d.kind!=0) continue;
                            const NP n=d.z*d.sign,R=unit(point3(op.a.at(2))),Nn=point3(op.a.at(3));
                            if (std::abs(dot(n,R))>1e-9) continue;
                            const double a=num(op.a.at(4))*wkern::pi_d/180;
                            d.o=Nn+n*dot(n,d.o-Nn);
                            d.z=(n*wkern::dmath::cos(a)+R*wkern::dmath::sin(a))*d.sign;
                        }
                        d.name=nm.faces[f]; d.step=int(k); d.source=i;
                        h->surfaces.push_back(d);
                    }
                }
            } catch (const std::exception& e) { throw Error(sd.name+": "+e.what()); }
            u->hist=h;
            c.m[key]=u;
        }
        u->used=c.rounded;
        row->push_back(u);
        previous=u;
    }
    require(previous!=nullptr,"empty model");
    certain_named(*previous);
    // Cache: what has not been used for a few rounds drops out.
    if (c.m.size()>64)
        for (auto it=c.m.begin();it!=c.m.end();) it=it->second->used+4<c.rounded?c.m.erase(it):std::next(it);
    out=row;
    measurement.ms=std::chrono::duration<double,std::milli>(std::chrono::steady_clock::now()-t0).count();
    return *out;
}

std::string Model::Inner::param_name(int k,const std::vector<int>& path) const {
    std::string best;
    std::size_t length=0;
    for (auto& p:params_of(steps[k].op)) {
        if (p.path.size()>path.size() || !std::equal(p.path.begin(),p.path.end(),path.begin())) continue;
        if (best.empty() || p.path.size()>length || (p.path.size()==length && p.run_main)) {
            best=p.name;
            length=p.path.size();
            static const char* xyz[]={"x","y","z"};
            for (std::size_t i=p.path.size();i<path.size();++i)
                best+="."+(path[i]<3 && p.kind=="point"?std::string(xyz[path[i]]):std::to_string(path[i]));
        }
    }
    return steps[k].name+"."+best;
}

namespace {
// Expression plus d: a trailing number is adjusted ("=H+50" -> "=H+70"), otherwise it is appended.
W with_difference(const W& x,double d) {
    std::string e=trim(x.s.substr(1));
    std::size_t i=e.size();
    while (i>0 && ((e[i-1]>='0' && e[i-1]<='9') || e[i-1]=='.')) --i;
    double c=0;
    std::string kernel=e;
    if (i<e.size() && i>0 && (e[i-1]=='+' || e[i-1]=='-') && i>=2 && e[i-2]!='e' && e[i-2]!='E') {
        int depth=0;
        bool upper=true;
        for (std::size_t j=0;j+1<i;++j) { if (e[j]=='(') ++depth; else if (e[j]==')') --depth; }
        upper=depth==0;
        if (upper) {
            c=std::stod(e.substr(i))*(e[i-1]=='-'?-1:1);
            kernel=trim(e.substr(0,i-1));
        }
    }
    c+=d;
    bool simple=true;
    for (char ch:kernel) if (!(std::isalnum((unsigned char)ch) || ch=='_' || ch=='.' || ch=='*' || ch=='/' || ch=='(' || ch==')')) simple=false;
    if (kernel!=e || simple) {} else kernel="("+kernel+")";
    if (c==0) return w_text("="+kernel);
    return w_text("="+kernel+(c>0?"+":"-")+number(std::abs(c)));
}
} // namespace

void Model::Inner::increase(int k,const std::vector<int>& path,double d) {
    W* n=node(steps[k].op,path);
    require(n!=nullptr,"unknown parameter");
    d=um(d);
    if (n->kind=='#') { *n=w_number(um(num(*n)+d)); return; }
    require(is_expression(*n),"number expected in "+param_name(k,path));
    if (const auto v=bare_variable(*n);!v.empty()) { set_var(v,um(values()[v]+d)); return; }
    *n=with_difference(*n,d);
}

// Paths and changes of a shape element that shifts by dt along its own outward normal.
std::vector<std::pair<std::vector<int>,double>> Model::Inner::shape_delta(int k,const Surface& d,double dt) const {
    const W op=filled_in(steps[k].op,values());
    std::vector<int> path;
    if (&kernel_op(op)!=&op) path.push_back(2);
    path.push_back(1);
    const W* v=&kernel_op(op).a.at(1);
    while (v->kind=='[' && v->a.size()>1 && (v->a[0].s=="rotate" || v->a[0].s=="pattern")) { v=&v->a[1]; path.push_back(1); }
    const std::string s=v->a.at(0).s;
    const std::string& e=d.element;
    std::vector<std::pair<std::vector<int>,double>> out;
    auto p=[&](std::vector<int> r,double x){ auto q=path; q.insert(q.end(),r.begin(),r.end()); out.push_back({q,x}); };
    if (s=="box") {
        const int i=e=="left"||e=="right"?0:e=="front"||e=="back"?1:2;
        if (e=="right" || e=="back" || e=="top") p({2,i},dt);
        else { p({1,i},-dt); p({2,i},dt); }
    } else if (s=="cyl" || s=="cone") {
        const NP u=axis_of(v->a.back());
        const double r0=num(v->a[2]),r1=s=="cyl"?r0:num(v->a[3]),L=num(v->a[v->a.size()-2]);
        const double kk=(r1-r0)/L;
        const int h=s=="cyl"?3:4;
        if (e=="wall") {
            if (s=="cyl") p({2},dt);
            else { const double f=dt*std::sqrt(1+kk*kk); p({2},f); p({3},f); }
        } else if (e=="top") { p({h},dt); if (s=="cone") p({3},kk*dt); }
        else {
            p({1,0},-u.x*dt); p({1,1},-u.y*dt); p({1,2},-u.z*dt); p({h},dt);
            if (s=="cone") p({2},-kk*dt);
        }
    } else if (s=="sphere") p({2},dt);
    else if (s=="torus" && e=="wall") p({3},dt);
    else if ((s=="revolved" || is_prism(s)) && e.rfind("side",0)==0) {
        const auto before=profile_of(v->a[1]);
        const std::size_t i=std::stoul(e.substr(4))-1;
        const auto after=side_moved(before,i,signed_area(before)>0?-dt:dt);
        for (std::size_t j=0;j<before.size();++j) {
            p({1,int(j),0},after[j].x-before[j].x);
            p({1,int(j),1},after[j].y-before[j].y);
            p({1,int(j),2},after[j].r-before[j].r);
            require(after[j].large==before[j].large,"push: an arc beside this side would pass half a circle");
        }
    } else if (is_wall(s)) {
        // Its sides set the thickness, its ends lengthen the line.
        if (e=="bottom") { p({5},-dt); p({6},dt); }
        else if (e=="top") p({6},dt);
        else if (e.rfind("left",0)==0) p({2},dt);
        else if (e.rfind("right",0)==0) p({3},dt);
        else {
            const auto line=profile_of(v->a[1]);
            const std::size_t j=e=="start"?0:line.size()-1;
            const auto& a=line[j];
            const auto& b=line[e=="start"?1:j-1];
            require(line[e=="start"?0:j-1].r==0,"push: the end of a wall with an arc; change its line instead");
            const double x=a.x-b.x,y=a.y-b.y,l=wkern::dmath::hypot(x,y);
            p({1,int(j),0},x*dt/l); p({1,int(j),1},y*dt/l);
        }
    } else if (is_prism(s) && (e=="begin" || e=="end")) {
        if (e=="begin") { p({2},-dt); p({3},dt); } else p({3},dt);
    }
    // Pattern or rotation: the paths point to the innermost shape (same shape, same size).
    std::vector<std::pair<std::vector<int>,double>> real;
    for (auto& x:out) if (x.second!=0) real.push_back(x);
    return real;
}

// The size a push on this side of a shape changes one to one. A side where the shape begins moves that beginning along.
std::vector<int> Model::Inner::size_path(const Surface& d) const {
    const auto delta=shape_delta(d.step,d,1);
    if (delta.size()==1 && param_name(d.step,delta[0].first).find(".line.")==std::string::npos) return delta[0].first;
    for (auto& [path,x]:delta) {
        const auto name=param_name(d.step,path);
        const auto size=name.substr(name.rfind('.')+1);
        if (x==1 && (size=="length" || size=="width" || size=="height")) return path;
    }
    return {};
}

void Model::Inner::push_shape(int k,const Surface& d,double dt) {
    const auto delta=shape_delta(k,d,dt);
    require(!delta.empty(),"push: element "+d.element+" of "+steps[k].name+" has no size");
    bool numbers=true;
    for (auto& [path,x]:delta) numbers=numbers && node(steps[k].op,path)->kind=='#';
    if (!numbers) {
        // If the position of this element depends on exactly one variable (linearly), that variable changes.
        auto w=values();
        auto position=[&](const std::map<std::string,double>& x) {
            W op=filled_in(steps[k].op,x);
            for (auto& q:operation_surfaces(kernel_op(op),steps[k].name,k))
                if (q.name==d.name) return q.kind==0?dot(q.z,q.o):q.r;
            throw Error("push: element "+d.name+" disappeared");
        };
        const double p0=position(w);
        std::string only;
        double c=0;
        int count=0;
        for (auto& [v,x]:parameters) {
            auto w1=w; w1[v]+=1;
            auto w2=w; w2[v]+=2;
            const double p1=position(w1),p2=position(w2);
            if (p1==p0) continue;
            ++count;
            if (std::abs((p2-p1)-(p1-p0))<=1e-9*std::max(1.,std::abs(p1-p0))) { only=v; c=p1-p0; }
        }
        if (count==1 && !only.empty()) {
            set_var(only,um(w[only]+dt/c));
            message="variable "+only+" = "+number(um(w[only]+dt/c));
            return;
        }
    }
    for (auto& [path,x]:delta) increase(k,path,x);
    message="parameter "+param_name(k,delta.front().first)+(delta.size()>1?" e.a.":"");
}

void Model::Inner::remove_step(int k,std::string& m) {
    const std::string name=steps[k].name;
    steps.erase(steps.begin()+k);
    m+=(m.empty()?"":"; ")+std::string("operation ")+name+" removed";
    // References to faces of that operation drop out; a choice without references too.
    for (std::size_t j=0;j<steps.size();++j) {
        auto& v=steps[j].references;
        if (v.empty()) continue;
        const auto n=v.size();
        v.erase(std::remove_if(v.begin(),v.end(),[&](const std::string& r){ return calls(r,name); }),v.end());
        if (v.empty() && n) { remove_step(int(j),m); return; }
    }
}

std::string Model::Inner::add_direct(const std::string& kind,const std::string& face,const W& extra) {
    W op=w_list();
    W sel; sel.kind='{';
    sel.o={{"kind",w_text("faces")},{"points",w_list()}};
    op.a={w_text(kind),sel};
    if (extra.kind) for (auto& x:extra.a) op.a.push_back(x);
    const std::string n=unique_name("direct");
    steps.push_back({n,op,{face}});
    message="direct operation "+n+" ("+kind+")";
    return n;
}

// ---------------------------------------------------------------- Model
Model::Model():b_(std::make_shared<Inner>()) {}
Model::Inner& Model::own() {
    if (b_.use_count()>1) b_=std::make_shared<Inner>(*b_);
    b_->out.reset();
    b_->message.clear();
    return *b_;
}

Model Model::separate() const {
    Model m;
    m.b_=std::make_shared<Inner>(*b_);
    m.b_->cache=std::make_shared<Cache>();
    m.b_->out.reset();
    return m;
}

Model Model::read(const std::string& json) {
    Model m;
    auto& b=*m.b_;
    W w;
    try { w=read_w(json); } catch (const std::exception& e) { throw Error(std::string("model: ")+e.what()); }
    if (w.kind=='[' && !w.a.empty() && w.a[0].kind=='{') { W x=w.a[0]; w=std::move(x); }
    W ops;
    const W* tree=nullptr;
    if (w.kind=='[') ops=w;
    else {
        require(w.kind=='{',"model: object or list expected");
        for (auto& [k,v]:w.o) {
            if (k=="name") b.name=v.s;
            else if (k=="parameters") for (auto& [n,x]:v.o) { require(x.kind=='#',"model: parameter "+n+" is not a number"); b.parameters.push_back({n,x.s}); }
            else if (k=="ops") ops=v;
            else if (k=="tree") tree=&v;
            else if (k=="range") for (auto& [n,x]:v.o) {
                require(x.kind=='[' && x.a.size()==2,"model: range of "+n+" as [min, max]");
                b.range[n]={num(x.a[0]),num(x.a[1])};
            }
            else b.rest.push_back({k,v});
        }
    }
    require(ops.kind=='[',"model: no operations");
    for (std::size_t i=0;i<ops.a.size();++i) {
        StepData s;
        s.op=ops.a[i];
        if (tree && i<tree->a.size()) {
            const W& x=tree->a[i];
            if (auto n=x.field("name")) s.name=n->s;
            if (auto r=x.field("references")) for (auto& q:r->a) s.references.push_back(q.s);
        }
        if (s.name.empty()) s.name=b.unique_name(base_name(s.op));
        require(b.step(s.name)<0,"model: duplicate name "+s.name);
        b.steps.push_back(std::move(s));
    }
    return m;
}

std::string Model::json() const {
    const auto& b=*b_;
    std::shared_ptr<const std::vector<std::shared_ptr<FlatPattern>>> r;
    try { b.compute(); r=b.out; } catch (const Error&) {}
    std::string u="{\n \"name\": \""+b.name+"\",\n \"parameters\": {";
    for (std::size_t i=0;i<b.parameters.size();++i)
        u+=(i?", ":"")+std::string("\"")+b.parameters[i].first+"\": "+b.parameters[i].second;
    u+="},\n \"ops\": [";
    for (std::size_t i=0;i<b.steps.size();++i) {
        W op=b.steps[i].op;
        // The last resolved choice, so the recipe also builds without the model.
        if (r && i<r->size() && (*r)[i] && !b.steps[i].references.empty()) {
            W& k=kernel_op(op);
            if (k.a.size()>1 && (*r)[i]->op.a.size()>1) k.a[1]=(*r)[i]->op.a[1];
        }
        u+=(i?",\n  ":"\n  ")+text(op);
    }
    u+="\n ],\n \"tree\": [";
    for (std::size_t i=0;i<b.steps.size();++i) {
        u+=(i?",\n  ":"\n  ")+std::string("{\"name\": \"")+b.steps[i].name+"\"";
        if (!b.steps[i].references.empty()) {
            u+=", \"references\": [";
            for (std::size_t j=0;j<b.steps[i].references.size();++j)
                u+=(j?", \"":"\"")+b.steps[i].references[j]+"\"";
            u+="]";
        }
        u+="}";
    }
    u+="\n ]";
    if (!b.range.empty()) {
        u+=",\n \"range\": {";
        bool first=true;
        for (auto& [k,v]:b.parameters) if (auto it=b.range.find(k);it!=b.range.end()) {
            u+=(first?"":", ")+std::string("\"")+k+"\": ["+number(it->second.first)+", "+number(it->second.second)+"]";
            first=false;
        }
        u+="}";
    }
    for (auto& [k,v]:b.rest) u+=",\n \""+k+"\": "+text(v);
    return u+"\n}\n";
}
std::string Model::recipe() const {
    std::string u="{\"name\": \""+b_->name+"\", \"ops\": [";
    bool first=true;
    for (auto& op:b_->last().ops) { u+=(first?"\n  ":",\n  ")+text(op); first=false; }
    return u+"\n]}\n";
}

std::vector<std::pair<std::string,double>> Model::variables() const {
    std::vector<std::pair<std::string,double>> v;
    for (auto& [k,x]:b_->parameters) v.push_back({k,std::stod(x)});
    return v;
}
double Model::variable(const std::string& n) const {
    for (auto& [k,x]:b_->parameters) if (k==n) return std::stod(x);
    throw Error("unknown variable "+n);
}
void Model::set_variable(const std::string& n,double x) {
    auto& b=own();
    b.set_var(n,x);
    b.message="variable "+n+" = "+number(x);
}

std::string Model::add(const std::string& j,const std::string& name,const std::vector<std::string>& references) {
    W op;
    try { op=read_w(j); } catch (const std::exception& e) { throw Error(std::string("add: ")+e.what()); }
    const std::string base=base_name(op);
    auto& b=own();
    const std::string n=name.empty()?b.unique_name(base):name;
    require(b.step(n)<0,"add: name "+n+" already exists");
    require(n.find_first_of("/|[]#~&.=\"")==std::string::npos,"add: name without / | [ ] # ~ & . = \"");
    b.steps.push_back({n,op,references});
    b.message="operation "+n+" added";
    return n;
}
namespace {
bool has_expression(const W& w) { return is_expression(w) || std::any_of(w.a.begin(),w.a.end(),has_expression); }
}
std::vector<std::string> Model::combine(const std::string& kind,const Model& tool,P axis,double degrees,P translation) {
    require(kind=="add" || kind=="subtract" || kind=="intersect","combine: add, subtract or intersect");
    const auto& t=*tool.b_;
    require(!t.steps.empty(),"combine: empty tool");
    const NP d=np(translation);
    const auto step=Step::of(axis,degrees,d);
    // A union as a tool is the row of its shapes; for an intersection it has to be one shape.
    bool plain=t.parameters.empty() && (kind!="intersect" || t.steps.size()==1);
    std::vector<W> shapes;
    for (auto& s:t.steps) {
        const auto& k=s.op.a.at(0).s;
        if (!plain || (k!="base" && k!="add")) { plain=false; break; }
        const W& shape=s.op.a.at(1);
        if (step) if (auto v=placed(shape,*step)) { shapes.push_back(std::move(*v)); continue; }
        if (is_part(s.op) || shape.a.at(0).s=="pattern") { plain=false; break; }
        W v=w_list();
        v.a={w_text("rotate"),shape,w_point(np(axis)),w_number(degrees),w_point({}),w_point(d)};
        shapes.push_back(std::move(v));
    }
    if (!plain) {
        W v=w_list();
        v.a={w_text("part"),read_w(tool.json()),w_point(np(axis)),w_number(std::fmod(degrees,360)),w_point(d)};
        shapes.assign(1,std::move(v));
    }
    std::vector<std::string> names;
    for (auto& v:shapes) {
        W op=w_list();
        op.a={w_text(kind),std::move(v)};
        names.push_back(add(text(op)));
    }
    own().message=kind+" "+t.name;
    return names;
}
// A row of plain shapes is reflected itself: nothing in it refers to a name. Otherwise it is a step, and the names stay.
void Model::mirror(char axis) {
    require(axis>='x' && axis<='z',"mirror: axis x, y or z");
    auto& b=own();
    const std::string name(1,axis);
    require(!b.steps.empty(),"mirror: empty model");
    if (const W& last=b.steps.back().op; last.a.at(0).s=="mirror" && last.a.at(1).s==name) {
        b.steps.pop_back();
        b.message="mirrored back";
        return;
    }
    std::vector<W> ops;
    for (auto& s:b.steps) {
        if (!shape_op(s.op.a.at(0).s) || has_expression(s.op)) break;
        auto m=mirrored_operation(s.op,axis-'x');
        if (!m) break;
        ops.push_back(std::move(*m));
    }
    if (ops.size()==b.steps.size()) for (std::size_t i=0;i<ops.size();++i) b.steps[i].op=std::move(ops[i]);
    else add("[\"mirror\",\""+name+"\"]");
    own().message="mirrored in "+name;
}
void Model::remove_operation(const std::string& n) {
    auto& b=own();
    const int k=b.required(n);
    b.remove_step(k,b.message);
}
int Model::num_operations() const { return int(b_->steps.size()); }
int Model::index(const std::string& n) const { return b_->step(n); }
ModelOperation Model::operation(int i) const {
    const auto& b=*b_;
    require(i>=0 && std::size_t(i)<b.steps.size(),"unknown operation");
    const auto& s=b.steps[i];
    ModelOperation m;
    m.name=s.name;
    const W& op=kernel_op(s.op);
    m.kind=op.a.at(0).s;
    m.shape=shape_name(s.op);
    m.references=s.references;
    W fill;
    bool filled=false;
    try { fill=b.filled_in(s.op,b.values()); filled=true; } catch (const std::exception&) {}
    if (filled && &kernel_op(s.op)!=&s.op) m.active=fill.a.at(1).kind=='#' && num(fill.a[1])!=0;
    if (filled && is_wall(m.shape)) {
        auto derived=[&](const std::string& name,double value) {
            ModelParameter x;
            x.name=name; x.kind="number"; x.number=value; x.text=number(value);
            m.parameters.push_back(std::move(x));
        };
        auto given=[&](const char* name) { return *node(fill,find_path(s.op,name)); };
        const auto line=profile_of(given("line"));
        if (num(given("closed"))==0) for (std::size_t j=0;j+1<line.size();++j) if (line[j].r==0)
            derived(line.size()==2?"length":"length"+std::to_string(j+1),wkern::dmath::hypot(line[j+1].x-line[j].x,line[j+1].y-line[j].y));
        derived("thickness",num(given("left"))+num(given("right")));
    }
    for (auto& p:params_of(s.op)) {
        if (!p.run_main) continue;
        ModelParameter x;
        x.name=p.name;
        x.kind=p.kind;
        const W* r=node(s.op,p.path);
        if (!r) continue;
        x.text=r->kind=='"' && !is_expression(*r)?r->s:(r->kind=='"'?r->s:text(*r));
        const W* f=filled?node(fill,p.path):nullptr;
        try {
            if (f && f->kind=='#') x.number=num(*f);
            else if (f && f->kind=='[' && f->a.size()==3 && f->a[0].kind=='#') x.point=cp(point3(*f));
        } catch (const std::exception&) {}
        m.parameters.push_back(x);
    }
    return m;
}
ModelOperation Model::operation(const std::string& n) const { return operation(b_->required(n)); }

void Model::set_parameter(const std::string& op,const std::string& p,double x) {
    if (op.empty()) { set_variable(p,x); return; }
    auto& b=own();
    const int k=b.required(op);
    if (p=="thickness" && is_wall(shape_name(b.steps[k].op))) { // its line keeps its share on both sides
        require(x>0,"a wall needs a thickness");
        const auto left=find_path(b.steps[k].op,"left"),right=find_path(b.steps[k].op,"right");
        const double l=b.filled_in_value(k,left),r=b.filled_in_value(k,right),to=um(l*x/(l+r));
        b.set_number(k,left,to);
        b.set_number(k,right,um(x-to));
        b.message="parameter "+op+".thickness = "+number(x);
        return;
    }
    if (p.rfind("length",0)==0 && is_wall(shape_name(b.steps[k].op))) { // of one piece: what comes after it moves along
        const auto path=find_path(b.steps[k].op,"line");
        const auto line=profile_of(*node(b.filled_in(b.steps[k].op,b.values()),path));
        const std::size_t i=p=="length"?0:std::size_t(std::atoi(p.c_str()+6))-1;
        require(i+1<line.size() && line[i].r==0 && x>0,op+": no such length");
        const double dx=line[i+1].x-line[i].x,dy=line[i+1].y-line[i].y,by=x/wkern::dmath::hypot(dx,dy)-1;
        for (std::size_t j=i+1;j<line.size();++j) for (const int c:{0,1}) {
            auto q=path;
            q.insert(q.end(),{int(j),c});
            b.increase(k,q,(c?dy:dx)*by);
        }
        b.message="parameter "+op+"."+p+" = "+number(x);
        return;
    }
    const auto path=find_path(b.steps[k].op,p);
    b.set_number(k,path,x);
    b.message="parameter "+op+"."+p+" = "+number(x);
}
void Model::set_parameter(const std::string& op,const std::string& p,P x) {
    auto& b=own();
    const int k=b.required(op);
    auto path=find_path(b.steps[k].op,p);
    W* n=node(b.steps[k].op,path);
    require(n && n->kind=='[' && n->a.size()==3,op+"."+p+": point expected");
    const double c[3]={x.x,x.y,x.z};
    for (int i=0;i<3;++i) { auto q=path; q.push_back(i); b.set_number(k,q,c[i]); }
    b.message="parameter "+op+"."+p+" = "+text(w_point(np(x)));
}
void Model::set_parameter(const std::string& op,const std::string& p,const std::string& t) {
    auto& b=own();
    const int k=b.required(op);
    const auto path=find_path(b.steps[k].op,p);
    W* n=node(b.steps[k].op,path);
    W created;
    const char c=t.empty()?'\0':t[0];
    if (c=='=' || c=='\0') created=w_text(t);
    else if (c=='[' || c=='{' || c=='"' || c=='-' || (c>='0' && c<='9')) {
        try { created=read_w(t); } catch (const std::exception& e) { throw Error(op+"."+p+": "+e.what()); }
    } else created=w_text(t);
    *n=created;
    b.message="parameter "+op+"."+p+" = "+t;
}
void Model::set_references(const std::string& op,const std::vector<std::string>& v) {
    auto& b=own();
    b.steps[b.required(op)].references=v;
    b.message="references of "+op;
}

Solid Model::solid() const { return Solid(b_->last().state); }
Solid Model::solid_after(const std::string& n) const {
    const int k=b_->required(n);
    const auto& r=b_->compute();
    require(r[k]!=nullptr,n+": operation not active");
    b_->certain_built(*r[k]);
    return Solid(r[k]->state);
}
const std::vector<std::string>& Model::face_names() const { return b_->last().names->faces; }
const std::vector<std::string>& Model::edge_names() const { return b_->last().names->edges; }
std::vector<std::string> Model::face_names_after(const std::string& n) const {
    const int k=b_->required(n);
    const auto& r=b_->compute();
    require(r[k]!=nullptr,n+": operation not active");
    b_->certain_named(*r[k]);
    return r[k]->names->faces;
}
std::vector<std::string> Model::edge_names_after(const std::string& n) const {
    const int k=b_->required(n);
    const auto& r=b_->compute();
    require(r[k]!=nullptr,n+": operation not active");
    b_->certain_named(*r[k]);
    return r[k]->names->edges;
}
int Model::face(const std::string& n) const {
    const auto v=locate_faces(*b_->last().names,n);
    return v.empty()?-1:v.front();
}
int Model::edge(const std::string& n) const {
    const auto v=locate_edges(*b_->last().names,n);
    return v.empty()?-1:v.front();
}

namespace {
// The face in the final result, with its name data.
struct Chosen { const FlatPattern* u; int f; const Naming* nm; const History* h; };
Chosen choose(const Model::Inner& b,const std::string& face,const char* what) {
    const auto& u=b.last();
    const auto v=locate_faces(*u.names,face);
    require(!v.empty(),std::string(what)+": no face "+face);
    // Parts of one face (the same surface or the same source) count together.
    const auto& nm=*u.names;
    for (int f:v) require(nm.surface[f]==nm.surface[v[0]] && nm.source[f]==nm.source[v[0]] &&
                      nm.provenance[f].element==nm.provenance[v[0]].element,
                      std::string(what)+": "+face+" has parts from different operations, choose one (#n)");
    return {&u,v.front(),u.names.get(),u.hist.get()};
}
// The edge of an edge operation from which this face arose.
const Source::EdgeRef* edge_of(const Chosen& g) {
    const int j=g.nm->source[g.f];
    if (j<0) return nullptr;
    const auto& br=g.h->sources[j];
    const std::string e=g.nm->provenance[g.f].element;
    for (auto& r:br.edges) if ("["+r.name+"]"==e) return &r;
    return nullptr;
}
// The step of the part this face belongs to and its name in there, or -1.
std::pair<int,std::string> in_part(const Chosen& g) {
    if (g.nm->surface[g.f]>=0) {
        const auto& d=g.h->surfaces[g.nm->surface[g.f]];
        if (!d.inner.empty()) return {d.step,d.inner};
    } else if (const auto* r=edge_of(g); r && !r->inner.empty()) return {g.h->sources[g.nm->source[g.f]].step,r->inner};
    return {-1,{}};
}
NP normal_of(const Chosen& g,const std::string& name) {
    for (std::size_t i=0;i<g.nm->faces.size();++i) if (without(g.nm->faces[i],'#')==without(name,'#')) return g.nm->normal[i];
    throw Error("face "+name+" no longer in the solid");
}
}

Provenance Model::provenance(const std::string& face) const {
    const auto& b=*b_;
    const auto g=choose(b,face,"provenance");
    Provenance x=g.nm->provenance[g.f];
    try {
        if (const auto [k,face_in]=in_part(g);k>=0) {
            const auto y=Model::read(text(kernel_op(b.steps[k].op).a[1].a[1])).provenance(face_in);
            if (!y.grip.empty()) { x.grip=b.steps[k].name+"/"+y.grip; x.value=y.value; }
        } else if (g.nm->surface[g.f]>=0) {
            const auto& d=g.h->surfaces[g.nm->surface[g.f]];
            if (d.source<0) {
                if (const auto path=b.size_path(d);!path.empty()) {
                    const auto v=b.bare_variable(*node(b.steps[d.step].op,path));
                    x.grip=v.empty()?b.param_name(d.step,path):v;
                    x.value=b.filled_in_value(d.step,path);
                }
            } else if (kernel_op(b.steps[d.step].op).a.at(0).s=="offset_faces") {
                x.grip=b.steps[d.step].name+".distance";
                x.value=b.filled_in_value(d.step,find_path(b.steps[d.step].op,"distance"));
            }
        } else if (g.nm->source[g.f]>=0) {
            const auto& br=g.h->sources[g.nm->source[g.f]];
            const int k=b.step(br.name);
            if (k>=0) {
                const char* p=br.kind=="chamfer"?"distance":br.kind=="fillet"?"radius":br.kind=="offset"?"distance":"thickness";
                const auto path=find_path(b.steps[k].op,p);
                const auto v=b.bare_variable(*node(b.steps[k].op,path));
                x.grip=v.empty()?br.name+"."+p:v;
                x.value=b.filled_in_value(k,path);
            }
        }
    } catch (const Error&) {}
    return x;
}

void Model::push(const std::string& face,double s) {
    const auto g=choose(*b_,face,"push");
    const Naming nm=*g.nm;
    const History h=*g.h;
    const int f=g.f;
    const Source::EdgeRef* edge=edge_of(g);
    const Source::EdgeRef rk=edge?*edge:Source::EdgeRef{};
    NP after,nb;
    if (edge) { after=normal_of(g,rk.a); nb=normal_of(g,rk.b); }
    const auto part=in_part(g);
    auto& b=own();
    if (part.first>=0) {
        const double sense=kernel_op(b.steps[part.first].op).a[0].s=="subtract"?-1:1;
        b.change_part(part.first,[&](Model& m) { m.push(part.second,sense*s); });
        return;
    }
    if (nm.surface[f]>=0) {
        const auto& d=h.surfaces[nm.surface[f]];
        const int k=d.step;
        const W& op=kernel_op(b.steps[k].op);
        if (d.source<0) { b.push_shape(k,d,s*(op.a[0].s=="subtract"?-1:1)); return; }
        if (op.a[0].s=="offset_faces" && b.steps[k].references.size()==1) {
            b.increase(k,find_path(b.steps[k].op,"distance"),s);
            b.message="parameter "+b.steps[k].name+".distance";
            return;
        }
    } else if (nm.source[f]>=0) {
        const auto& br=h.sources[nm.source[f]];
        const int k=b.step(br.name);
        if (k>=0 && (br.kind=="shell" || br.kind=="thicken" || br.kind=="offset")) {
            b.increase(k,find_path(b.steps[k].op,br.kind=="offset"?"distance":"thickness"),s);
            b.message="parameter "+br.name+(br.kind=="offset"?".distance":".thickness");
            return;
        }
        if (k>=0 && edge && br.size>0) {
            const NP n=nm.normal[f];
            if (br.kind=="chamfer") {
                const double sin_t=norm(cross(n,after));
                require(sin_t>1e-6,"push: chamfer parallel to its face");
                b.increase(k,find_path(b.steps[k].op,"distance"),-s/sin_t);
                b.message="parameter "+br.name+".distance";
                return;
            }
            const double c=std::sqrt(std::max(0.,(1+dot(after,nb))/2)); // cos(phi/2)
            require(c>1e-6 && c<1-1e-9,"push: fillet without angle");
            const NP mid=rk.samples[rk.samples.size()/2];
            const double sense=dot(n,mid-nm.inner[f])>0?-1:1; // sphere: radius smaller
            b.increase(k,find_path(b.steps[k].op,"radius"),sense*s/(1/c-1));
            b.message="parameter "+br.name+".radius";
            return;
        }
    }
    W e=w_list();
    e.a={w_number(s)};
    b.add_direct("offset_faces",nm.faces[f],e);
}

void Model::displace(const std::string& face,P v) {
    const auto g=choose(*b_,face,"displace");
    const Naming nm=*g.nm;
    const History h=*g.h;
    const int f=g.f;
    auto& b=own();
    const NP d=np(v);
    if (nm.surface[f]>=0) {
        const auto& dr=h.surfaces[nm.surface[f]];
        const int k=dr.step;
        if (dr.source<0) {
            if (dr.kind==0) {
                b.push_shape(k,dr,dot(d,dr.z));
                return;
            }
            // Curved face: the whole shape shifts (perpendicular to its axis for cylinder, cone and
            // revolution).
            W op=b.filled_in(b.steps[k].op,b.values());
            std::vector<int> path;
            if (&kernel_op(op)!=&op) path.push_back(2);
            path.push_back(1);
            const W* x=&kernel_op(op).a.at(1);
            Motion tr;
            while (x->kind=='[' && x->a.size()>1 && (x->a[0].s=="rotate" || x->a[0].s=="pattern")) {
                if (x->a[0].s=="rotate") tr=tr.after(rotation({},point3(x->a[2]),num(x->a[3])));
                x=&x->a[1]; path.push_back(1);
            }
            NP l=tr.inverse().rotate(b.seen_from(k,d));
            const std::string s=x->a.at(0).s;
            if (s=="cyl" || s=="cone") { const NP u=axis_of(x->a.back()); l=l-u*dot(l,u); }
            if (s=="revolved") l.z=0;
            const double c[3]={l.x,l.y,l.z};
            const int place=s=="revolved"?2:1;
            for (int i=0;i<3;++i) if (c[i]!=0) { auto q=path; q.insert(q.end(),{place,i}); b.increase(k,q,c[i]); }
            b.message="parameter "+b.steps[k].name+"."+(s=="sphere"||s=="torus"?"center":"base");
            return;
        }
        const W& op=kernel_op(b.steps[k].op);
        if (op.a[0].s=="move_faces" && b.steps[k].references.size()==1) {
            const auto path=find_path(b.steps[k].op,"translation");
            const NP seen=b.seen_from(k,d);
            const double c[3]={seen.x,seen.y,seen.z};
            for (int i=0;i<3;++i) { auto q=path; q.push_back(i); b.increase(k,q,c[i]); }
            b.message="parameter "+b.steps[k].name+".translation";
            return;
        }
    }
    W e=w_list();
    e.a={w_point(d)};
    b.add_direct("move_faces",nm.faces[f],e);
}

namespace {
// Axis and angle (degrees) of a rotation matrix.
std::pair<NP,double> axis_angle(const Motion& b) {
    const double tr=b.r[0][0]+b.r[1][1]+b.r[2][2];
    const double c=std::clamp((tr-1)/2,-1.,1.);
    const double a=wkern::dmath::acos(c);
    NP axis{b.r[2][1]-b.r[1][2],b.r[0][2]-b.r[2][0],b.r[1][0]-b.r[0][1]};
    if (norm(axis)<1e-12) {
        if (c>0) return {{0,0,1},0};
        // 180 degrees: axis from the diagonal.
        const double x=std::sqrt(std::max(0.,(b.r[0][0]+1)/2)),y=std::sqrt(std::max(0.,(b.r[1][1]+1)/2)),
                     z=std::sqrt(std::max(0.,(b.r[2][2]+1)/2));
        axis={x,y,z};
        if (x>=y && x>=z) { axis.y=std::copysign(y,b.r[0][1]); axis.z=std::copysign(z,b.r[0][2]); }
        else if (y>=z) { axis.x=std::copysign(x,b.r[0][1]); axis.z=std::copysign(z,b.r[1][2]); }
        else { axis.x=std::copysign(x,b.r[0][2]); axis.y=std::copysign(y,b.r[1][2]); }
        return {unit(axis),180};
    }
    return {unit(axis),a*180/wkern::pi_d};
}
}

void Model::rotate(const std::string& face,P point,P axis,double degrees) {
    const auto g=choose(*b_,face,"rotate");
    const Naming nm=*g.nm;
    const History h=*g.h;
    const int f=g.f;
    auto& b=own();
    const NP c=np(point),a=unit(np(axis));
    require(norm(a)>0,"rotate: zero axis");
    if (nm.surface[f]>=0) {
        const auto& dr=h.surfaces[nm.surface[f]];
        const int k=dr.step;
        W& op=kernel_op(b.steps[k].op);
        if (dr.source<0 && dr.kind!=0 && op.a.size()>1 && !(op.a[1].kind=='[' && op.a[1].a.at(0).s=="pattern")) {
            // A curved face of a shape: the shape rotates (the axis of the hole, the position of the notch).
            const NP axis_there=b.seen_from(k,a);
            const bool reflected=dot(cross(b.seen_from(k,{1,0,0}),b.seen_from(k,{0,1,0})),b.seen_from(k,{0,0,1}))<0;
            const Motion created=rotation(b.seen_from(k,c),axis_there,reflected?-degrees:degrees);
            W& v=op.a[1];
            // Rotating about an axis parallel to that of the shape (or a sphere) is translating: the shape
            // stays straight.
            if (v.a.at(0).s!="rotate") {
                const W fill=b.filled_in(v,b.values());
                const std::string vs=fill.a.at(0).s;
                const bool round=vs=="sphere" || vs=="torus" || vs=="revolved";
                NP u{0,0,1};
                if (vs=="cyl" || vs=="cone") u=axis_of(fill.a.back());
                if ((vs=="cyl" || vs=="cone" || round) && (vs=="sphere" || std::abs(std::abs(dot(u,axis_there))-1)<1e-12)) {
                    const int place=vs=="revolved"?2:1;
                    const NP o=point3(fill.a.at(place)),d=created(o)-o;
                    std::vector<int> path;
                    if (&kernel_op(b.steps[k].op)!=&b.steps[k].op) path.push_back(2);
                    path.insert(path.end(),{1,place});
                    const double x[3]={d.x,d.y,d.z};
                    for (int i=0;i<3;++i) if (um(x[i])!=0) { auto q=path; q.push_back(i); b.increase(k,q,x[i]); }
                    b.message="parameter "+b.steps[k].name+(vs=="sphere"||vs=="torus"?".center":".base")+" (rotation about a parallel axis)";
                    return;
                }
            }
            if (v.a.at(0).s=="rotate") {
                const W fill=b.filled_in(v,b.values());
                const NP c0=point3(fill.a[4]),s0=point3(fill.a[5]);
                const Motion old=translation(s0).after(rotation(c0,point3(fill.a[2]),num(fill.a[3])));
                const Motion together=created.after(old);
                const auto [axis2,angle]=axis_angle(together);
                const Motion r=rotation(c0,axis2,angle);
                const NP s=together.t-r.t;
                v.a[2]=w_point(axis2); v.a[3]=w_number(angle); v.a[4]=w_point(c0); v.a[5]=w_point(s);
            } else {
                W x=w_list();
                x.a={w_text("rotate"),v,w_point(axis_there),w_number(reflected?-degrees:degrees),w_point(b.seen_from(k,c)),w_point({})};
                v=std::move(x);
            }
            b.message="parameter "+b.steps[k].name+".degrees";
            return;
        }
    }
    // Planar face: draft about the line through point along axis (in the plane); the outward normal tilts to
    // axis x n.
    const NP n=nm.normal[f];
    require(std::abs(dot(n,a))<1e-6,"rotate: the axis must lie in the plane");
    const NP r=unit(cross(a,n));
    const NP q=c+n*dot(n,nm.inner[f]-c);
    W e=w_list();
    e.a={w_point(r),w_point(q),w_number(degrees)};
    b.add_direct("draft",nm.faces[f],e);
}

void Model::remove(const std::string& face) {
    const auto g=choose(*b_,face,"remove");
    const Naming nm=*g.nm;
    const History h=*g.h;
    const int f=g.f;
    const Source::EdgeRef* edge=edge_of(g);
    const std::string edge_name=edge?edge->name:"";
    const auto part=in_part(g);
    auto& b=own();
    if (part.first>=0) {
        // A face of its first shape stands for the whole part, any other for the operation it comes from.
        const auto in=Model::read(text(kernel_op(b.steps[part.first].op).a[1].a[1]));
        if (in.provenance(part.second).operation==in.operation(0).name) b.remove_step(part.first,b.message);
        else b.change_part(part.first,[&](Model& m) { m.remove(part.second); });
        return;
    }
    if (nm.surface[f]>=0) {
        const auto& dr=h.surfaces[nm.surface[f]];
        const std::string s=kernel_op(b.steps[dr.step].op).a.at(0).s;
        if (dr.source<0 && (s=="subtract" || s=="add")) { b.remove_step(dr.step,b.message); return; }
    } else if (nm.source[f]>=0 && edge) {
        const auto& br=h.sources[nm.source[f]];
        const int k=b.step(br.name);
        if (k>=0 && !b.steps[k].references.empty()) {
            auto& v=b.steps[k].references;
            const auto n=v.size();
            v.erase(std::remove_if(v.begin(),v.end(),[&](const std::string& r){ return edge_past(r,edge_name); }),v.end());
            if (v.size()!=n) {
                if (v.empty()) b.remove_step(k,b.message);
                else b.message="edge "+edge_name+" from "+br.name;
                return;
            }
        }
    }
    b.add_direct("delete_faces",nm.faces[f],W{});
}

void Model::set_radius(const std::string& face,double r) {
    require(r>0,"radius: must be positive");
    const auto g=choose(*b_,face,"radius");
    const Naming nm=*g.nm;
    const History h=*g.h;
    const int f=g.f;
    const auto part=in_part(g);
    auto& b=own();
    if (part.first>=0) { b.change_part(part.first,[&](Model& m) { m.set_radius(part.second,r); }); return; }
    if (nm.source[f]>=0) {
        const auto& br=h.sources[nm.source[f]];
        const int k=b.step(br.name);
        require(k>=0 && br.kind=="fillet","radius: "+nm.faces[f]+" is not a fillet");
        b.set_number(k,find_path(b.steps[k].op,"radius"),r);
        b.message="parameter "+br.name+".radius";
        return;
    }
    require(nm.surface[f]>=0,"radius: "+nm.faces[f]+" does not come from the tree");
    const auto& dr=h.surfaces[nm.surface[f]];
    require(dr.source<0 && (dr.kind==1 || dr.kind==3 || dr.kind==4),"radius: "+nm.faces[f]+" is not a cylinder, sphere or torus");
    const int k=dr.step;
    const std::string v=shape_name(b.steps[k].op);
    require(v=="cyl" || v=="sphere" || v=="torus","radius: shape "+v+" has no single radius");
    b.set_number(k,find_path(b.steps[k].op,v=="torus"?"tube_radius":"radius"),r);
    b.message="parameter "+b.steps[k].name+".radius";
}

void Model::set_size(const std::string& face,double x) {
    const auto h=provenance(face);
    if (h.grip.empty()) { push(face,x); return; }
    if (const auto part=in_part(choose(*b_,face,"size"));part.first>=0) {
        own().change_part(part.first,[&](Model& m) { m.set_size(part.second,x); });
        return;
    }
    if (const auto g=choose(*b_,face,"size");g.nm->surface[g.f]>=0) {
        const Surface d=g.h->surfaces[g.nm->surface[g.f]];
        if (d.source<0 && b_->shape_delta(d.step,d,1).size()>1) { own().push_shape(d.step,d,x-h.value); return; }
    }
    const auto i=h.grip.find('.');
    if (i==std::string::npos) { set_variable(h.grip,x); return; }
    set_parameter(h.grip.substr(0,i),h.grip.substr(i+1),x);
}

std::string Model::message() const { return b_->message; }
Model::Measurement Model::measurement() const { return b_->measurement; }

// ---------------------------------------------------------------- scripting
Model Model::created(const std::string& name) {
    Model m;
    m.b_->name=name;
    return m;
}
void Model::parameter(const std::string& name,double value,double min,double max) {
    require(!name.empty() && name.find_first_of(" =+-*/()[]{}\"'|#.~&")==std::string::npos,"parameter: invalid name "+name);
    require(min<=max,"parameter "+name+": min larger than max");
    auto& b=own();
    if (min>-1e300 || max<1e300) b.range[name]={min,max};
    else b.range.erase(name);
    b.set_var(name,value);
    b.message="parameter "+name+" = "+number(value);
}
std::pair<double,double> Model::range(const std::string& name) const {
    auto it=b_->range.find(name);
    return it==b_->range.end()?std::pair<double,double>{-1e300,1e300}:it->second;
}
std::vector<Model::FaceInfo> Model::faces_info() const {
    const auto& u=b_->last();
    const auto& w=*u.state->display; // the mesh that carries the names
    const auto& nm=*u.names;
    std::vector<FaceInfo> out;
    for (std::size_t f=0;f<w.faces.size();++f) {
        const auto& v=w.faces[f];
        FaceInfo x;
        x.name=nm.faces[f];
        x.kind=v.kind;
        x.normal=cp(nm.normal[f]);
        x.point=cp(nm.inner[f]);
        NP sum;
        double area=0;
        for (std::uint32_t t=v.first;t<v.first+v.count;++t) {
            NP q[3];
            for (int j=0;j<3;++j) { const auto i=w.triangles[3*t+j]; q[j]={w.points[3*i],w.points[3*i+1],w.points[3*i+2]}; }
            const double a=norm(cross(q[1]-q[0],q[2]-q[0]))/2;
            sum=sum+(q[0]+q[1]+q[2])*(a/3);
            area+=a;
        }
        NP c=area>0?sum/area:nm.inner[f];
        // On a planar face the centroid lies exactly in the plane (the mesh is float).
        if (v.kind==FaceKind::plane) c=c-nm.normal[f]*dot(nm.normal[f],c-nm.inner[f]);
        x.middle=cp(c);
        x.area=area;
        out.push_back(x);
    }
    return out;
}
std::vector<Model::EdgeInfo> Model::edges_info() const {
    const auto& u=b_->last();
    const auto& g=shell_of(*u.state);
    const auto& nm=*u.names;
    std::vector<EdgeInfo> out;
    for (std::size_t i=0;i<g.edges.size();++i) {
        const auto& k=g.edges[i].curve;
        EdgeInfo x;
        x.name=nm.edges[i];
        const NP a=k.p.front(),e=k.p.back();
        x.begin=cp(a); x.end=cp(e);
        const auto q=sample_mesh(k,1e-3);
        double L=0;
        NP sum;
        for (std::size_t j=1;j<q.size();++j) { const double l=norm(q[j]-q[j-1]); L+=l; sum=sum+(q[j]+q[j-1])*(l/2); }
        x.length=L;
        if (q.size()==2) { x.kind="line"; x.middle=cp((a+e)/2.); out.push_back(x); continue; }
        x.middle=cp(L>0?sum/L:a);
        // Circle (arc): all samples at equal distance from the center through three points, in one plane.
        x.kind="curve";
        const NP p1=k(0),p2=k(1./3),p3=k(2./3);
        const NP u1=p2-p1,u2=p3-p1,n=cross(u1,u2);
        const double nn=dot(n,n);
        if (nn>0) {
            const NP m=p1+(cross(n,u1)*dot(u2,u2)+cross(u2,n)*dot(u1,u1))/(2*nn);
            const double r=norm(p1-m);
            bool circle=r>0;
            for (auto& p:q) circle=circle && std::abs(norm(p-m)-r)<=1e-7*std::max(1.,r) && std::abs(dot(p-m,n))<=1e-7*std::max(1.,r)*std::sqrt(nn);
            if (circle) { x.kind="circle"; x.radius=r; x.center=cp(m); }
        }
        out.push_back(x);
    }
    return out;
}

// ---------------------------------------------------------------- recipes for other parts of the API
RecipeOutcome build_ops(const std::string& ops) {
    const std::string bank="[{\"name\":\"solid\",\"ops\":["+ops+"]}]";
    wkern::FeatRecipe extra;
    wkern::SweepRecipe sweep_op;
    auto make=wkern::find_recipe(bank,"solid",&extra,&sweep_op);
    require(bool(make),"recipe unreadable");
    require(!sweep_op,"sweep in a composite recipe");
    RecipeOutcome u;
    auto t=std::make_shared<State>();
    if (extra) if (auto m=wkern::feat::build_operation(extra())) {
        const double v=wkern::feat::filleted(m->volume),a=wkern::feat::filleted(m->area);
        if (v==0 && a==0 && m->pieces.empty()) { u.empty=true; return u; }
        require(v>0 && a>0 && std::isfinite(v) && std::isfinite(a),"empty bound after the operation");
        t->model=std::make_shared<const wkern::feat::Model>(std::move(*m));
        u.state=t;
        return u;
    }
    try {
        auto b=wkern::build_for_export(make());
        require(b.ignored.empty(),b.ignored.empty()?"":"choice skipped: "+b.ignored.front().reason);
        t->brep=std::make_shared<const wkern::BRep>(std::move(b));
    } catch (const wkern::Unsupported& e) {
        // build_for_export: the exact bound has no face at all.
        if (is_empty_solid(e.what())) { u.empty=true; return u; }
        throw;
    }
    u.state=t;
    return u;
}

} // namespace concrete
