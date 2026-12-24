// Project: many elements in their place (see project.h).
//
// Structure of compute():
//   1. keys (in the order of the elements): kind + version + all filled-in variables. Elements with the same key
//      share one shape (instances). A shape that already existed stays; a new shape inherits where possible the
//      cache of the previous shape of the same element (recompute only what changed).
//   2. build the new shapes, divided over the threads (every task writes only its own shape).
//   3. per new solid: mesh, mass, recipe and bounding box, divided over the threads.
//   4. per element the box in world axes (integer µm) and the tree of boxes (the spatial index).
// clashes(): candidates from the tree; per pair first the exact boxes, then the exact kernel (A with the box of
// B, B with the box of A, A with B itself when B consists of primitives). Equal pairs (same shapes, same
// relative position, e.g. a row of equal culverts) are decided once.
#include "project.h"
#include "../src/features/output.h"
#include "../src/io/step.h"
#include "concrete_internal.h"
#include "../src/core/threads.h"
#include "../src/core/libm.h"
#include "../src/core/recipe_json.h"

#include <algorithm>
#include <array>
#include <charconv>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <exception>
#include <limits>
#include <map>
#include <set>
#include <string>
#include <utility>
#include <vector>

namespace concrete {
namespace {
namespace prm=wkern::parameters;
using W=prm::W;
using Clock=std::chrono::steady_clock;
using I64=long long;

double ms_since(Clock::time_point t0) { return std::chrono::duration<double,std::milli>(Clock::now()-t0).count(); }
void require(bool ok,const std::string& reason) { if (!ok) throw Error(reason); }

std::string number(double x) {
    require(std::isfinite(x),"size is not a finite number");
    if (x==0) return "0";
    char b[40];
    auto r=std::to_chars(b,b+sizeof b,x);
    return std::string(b,r.ptr);
}

// ---------------------------------------------------------------- the µm grid
// Input once onto the grid; integer µm after that.
I64 um_of(double mm) {
    require(std::isfinite(mm) && std::abs(mm)<1e12,"size is not a finite number");
    return I64(std::nearbyint(mm*1000));
}
// Does x (mm) lie exactly on the grid (as the kernel reads the number)? Then the integer µm. The shortest
// decimal number of x then has at most three decimals.
bool on_grid(double x,I64& um) {
    if (!std::isfinite(x) || std::abs(x)>1e9) return false;
    const double y=std::nearbyint(x*1000);
    if (y/1000!=x) return false;
    um=I64(y);
    return true;
}
// Integer µm as a decimal number in mm (exact).
std::string mm_text(I64 um) {
    const bool min=um<0;
    const unsigned long long a=min?0ull-(unsigned long long)um:(unsigned long long)um;
    std::string u=std::to_string(a/1000);
    const unsigned r=unsigned(a%1000);
    if (r) {
        char b[8];
        std::snprintf(b,sizeof b,".%03u",r);
        std::string f=b;
        while (f.back()=='0') f.pop_back();
        u+=f;
    }
    return min?"-"+u:u;
}
std::string point_text(const I64 p[3]) { return "["+mm_text(p[0])+","+mm_text(p[1])+","+mm_text(p[2])+"]"; }

// Box in integer µm (closed).
struct Box64 {
    I64 lo[3]={0,0,0},hi[3]={0,0,0};
    bool empty=true;
    void take(const I64 p[3]) {
        for (int k=0;k<3;++k) {
            if (empty || p[k]<lo[k]) lo[k]=p[k];
            if (empty || p[k]>hi[k]) hi[k]=p[k];
        }
        empty=false;
    }
    void take(const Box64& d) { if (!d.empty) { take(d.lo); take(d.hi); } }
};
// Touching or overlapping (closed boxes).
bool touching(const Box64& a,const Box64& b) {
    for (int k=0;k<3;++k) if (a.hi[k]<b.lo[k] || b.hi[k]<a.lo[k]) return false;
    return true;
}
// Do the interiors overlap (positive volume of the intersection)?
bool inner_overlap(const Box64& a,const Box64& b) {
    for (int k=0;k<3;++k) if (std::min(a.hi[k],b.hi[k])<=std::max(a.lo[k],b.lo[k])) return false;
    return true;
}

// ---------------------------------------------------------------- rotations
// Integer matrix (quarter turns and permutations): x -> Q x.
struct Mat {
    int q[3][3]={{1,0,0},{0,1,0},{0,0,1}};
    bool one() const {
        for (int i=0;i<3;++i) for (int j=0;j<3;++j) if (q[i][j]!=(i==j?1:0)) return false;
        return true;
    }
    Mat t() const { Mat m; for (int i=0;i<3;++i) for (int j=0;j<3;++j) m.q[i][j]=q[j][i]; return m; }
    void mul(const I64 p[3],I64 u[3]) const {
        for (int i=0;i<3;++i) u[i]=I64(q[i][0])*p[0]+I64(q[i][1])*p[1]+I64(q[i][2])*p[2];
    }
};
Mat mul(const Mat& a,const Mat& b) {
    Mat m;
    for (int i=0;i<3;++i) for (int j=0;j<3;++j) m.q[i][j]=a.q[i][0]*b.q[0][j]+a.q[i][1]*b.q[1][j]+a.q[i][2]*b.q[2][j];
    return m;
}
Box64 apply_motion(const Box64& d,const Mat& m,const I64 t[3]) {
    Box64 u;
    if (d.empty) return u;
    for (int c=0;c<8;++c) {
        const I64 p[3]={(c&1)?d.hi[0]:d.lo[0],(c&2)?d.hi[1]:d.lo[1],(c&4)?d.hi[2]:d.lo[2]};
        I64 q[3];
        m.mul(p,q);
        for (int k=0;k<3;++k) q[k]+=t[k];
        u.take(q);
    }
    return u;
}

// A normalized rotation about the origin (axis and angle on their grid, like Solid::rotated).
struct Rotation {
    bool quarter=true;  // no rotation or a quarter turn about x, y or z: integer matrix q
    Mat q;
    double r[3][3]={{1,0,0},{0,1,0},{0,0,1}};
    std::string frame; // "" for straight (quarter), otherwise the key of the shared frame
};
Rotation rotation_of(const Placement& p) {
    Rotation d;
    require(std::isfinite(p.degrees),"rotation: angle is not a finite number");
    double g=std::fmod(p.degrees,360.);
    if (g<0) g+=360;
    g=std::nearbyint(g*1e9)/1e9;
    if (g>=360) g-=360;
    if (g==0) return d;
    const double m=std::max({std::abs(p.axis.x),std::abs(p.axis.y),std::abs(p.axis.z)});
    require(m>0 && std::isfinite(m),"rotation: zero axis");
    auto rr=[&](double x) { const double y=std::nearbyint(x/m*1e12)/1e12; return y==0?0.:y; };
    P a{rr(p.axis.x),rr(p.axis.y),rr(p.axis.z)};
    // One form per rotation: the first component of the axis positive.
    const double first=a.x!=0?a.x:a.y!=0?a.y:a.z;
    if (first<0) { a={-a.x==0?0.:-a.x,-a.y==0?0.:-a.y,-a.z==0?0.:-a.z}; g=360-g; }
    if (const auto turn=cube_turn(a,g)) {
        for (std::size_t x=0;x<3;++x) for (std::size_t y=0;y<3;++y) d.r[x][y]=d.q.q[x][y]=(*turn)[x][y];
        return d;
    }
    d.quarter=false;
    const double l=std::sqrt(a.x*a.x+a.y*a.y+a.z*a.z);
    const double u[3]={a.x/l,a.y/l,a.z/l};
    const double h=g*wkern::pi_d/180,c=wkern::dmath::cos(h),s=wkern::dmath::sin(h);
    for (int x=0;x<3;++x) for (int y=0;y<3;++y) {
        const double cross=x==y?0.:((x==0&&y==1)?-u[2]:(x==1&&y==0)?u[2]:(x==0&&y==2)?u[1]:(x==2&&y==0)?-u[1]:
                                     (x==1&&y==2)?-u[0]:u[0]);
        d.r[x][y]=(x==y?c:0.)+s*cross+(1-c)*u[x]*u[y];
    }
    d.frame="as "+number(a.x)+" "+number(a.y)+" "+number(a.z)+" angle "+number(g);
    return d;
}

// ---------------------------------------------------------------- reading recipes
W read_w(const std::string& t) { prm::Reader l{t}; return l.value(); }
std::string text(const W& w) { std::string u; prm::write(w,u); return u; }
bool number_um(const W& w,I64& um) { return w.kind=='#' && on_grid(std::strtod(w.s.c_str(),nullptr),um); }
bool point_um(const W& w,I64 p[3]) {
    return w.kind=='[' && w.a.size()==3 && number_um(w.a[0],p[0]) && number_um(w.a[1],p[1]) && number_um(w.a[2],p[2]);
}
// Axis of a cylinder or cone along an axis direction: index and sense.
bool axis_along(const W& w,int& k,int& sense) {
    if (w.kind=='"') {
        if (w.s.size()!=1 || w.s[0]<'x' || w.s[0]>'z') return false;
        k=w.s[0]-'x'; sense=1;
        return true;
    }
    if (w.kind!='[' || w.a.size()!=3) return false;
    int n=0;
    for (int i=0;i<3;++i) {
        if (w.a[i].kind!='#') return false;
        const double x=std::strtod(w.a[i].s.c_str(),nullptr);
        if (x!=0) { k=i; sense=x>0?1:-1; ++n; }
    }
    return n==1;
}
// Exact bounding box of a shape in integer µm, or false.
bool shape_box(const W& v,Box64& d) {
    if (v.kind!='[' || v.a.empty() || v.a[0].kind!='"') return false;
    const std::string& s=v.a[0].s;
    I64 p[3],m[3],r=0,r2=0,h=0;
    if (s=="box" && v.a.size()==3 && point_um(v.a[1],p) && point_um(v.a[2],m)) {
        const I64 q[3]={p[0]+m[0],p[1]+m[1],p[2]+m[2]};
        d.take(p); d.take(q);
        return true;
    }
    int k=0,sense=1;
    if (s=="cyl" && v.a.size()==5 && point_um(v.a[1],p) && number_um(v.a[2],r) && number_um(v.a[3],h) && axis_along(v.a[4],k,sense)) {
        r2=r;
    } else if (s=="cone" && v.a.size()==6 && point_um(v.a[1],p) && number_um(v.a[2],r) && number_um(v.a[3],r2) &&
               number_um(v.a[4],h) && axis_along(v.a[5],k,sense)) {
    } else if (s=="sphere" && v.a.size()==3 && point_um(v.a[1],p) && number_um(v.a[2],r)) {
        const I64 lo[3]={p[0]-r,p[1]-r,p[2]-r},hi[3]={p[0]+r,p[1]+r,p[2]+r};
        d.take(lo); d.take(hi);
        return true;
    } else if (s=="rotate" && v.a.size()==6) {
        // A translation only (angle 0): the shape shifted.
        I64 t[3];
        if (v.a[3].kind!='#' || std::strtod(v.a[3].s.c_str(),nullptr)!=0 || !point_um(v.a[5],t)) return false;
        Box64 b;
        if (!shape_box(v.a[1],b)) return false;
        const Mat one;
        d.take(apply_motion(b,one,t));
        return true;
    } else return false;
    const I64 R=std::max(r,r2);
    I64 lo[3],hi[3];
    for (int i=0;i<3;++i) { lo[i]=p[i]-R; hi[i]=p[i]+R; }
    lo[k]=std::min(p[k],p[k]+sense*h); hi[k]=std::max(p[k],p[k]+sense*h);
    d.take(lo); d.take(hi);
    return true;
}
bool is_shape(const W& v) {
    return v.kind=='[' && !v.a.empty() && v.a[0].kind=='"' && v.a[0].s!="edges" && v.a[0].s!="faces" && v.a[0].s!="part";
}

// ---------------------------------------------------------------- shapes and elements
struct Shape {
    std::uint64_t id=0;
    std::string key;
    int kind=-1;
    std::uint64_t kind_version=0;
    Model model;
    std::string error;
    Solid solid;
    std::shared_ptr<const Display> mesh;
    Mass mass;
    Model::Measurement measurement;
    // The resolved recipe: per operation the JSON, and whether the solid consists of a primitive subtract/intersect
    // shapes.
    std::vector<W> ops;
    std::string ops_text;
    bool chainable=false;
    // Raw shape and zones: if the recipe is a primitive with subtract and intersect shapes (raw) followed by chamfers and
    // fillets, an edge operation changes the solid only within a zone around its edges (the box of the edge,
    // generously enlarged by twice the size). Outside the zones the solid is the raw shape. So:
    //   core = raw - zones lies inside the solid, envelope = raw + zones contains it.
    bool raw_ok=false;
    std::vector<W> raw;
    std::vector<Box64> zones;
    Box64 box;        // bounding in its own frame (certainly contains the solid)
    bool box_exact=false;
};

struct KindData {
    std::string name;
    Model model;
    std::uint64_t version=0;
};

struct ElementData {
    std::string name;
    int kind=-1;
    std::vector<std::pair<std::string,double>> own; // own values, in the order they were set
    Placement place;
    std::shared_ptr<Shape> shape;
    // Derived in compute().
    Rotation rotate;
    I64 t[3]={0,0,0};   // x_frame = rotation.q x + t (straight) or x + t (shared oblique frame), integer µm
    Box64 world;      // bounding in world axes, integer µm
    bool world_exact=false;
};

// Bounding box from the general B-rep (a filter, not exact): the poles of the edges (a planar face lies inside
// its boundary) and of the curved patches (a rational B-spline with positive weights lies in the hull of its
// poles), rounded outward on the µm grid with one µm extra for the conversion.
bool box_from_shell(const State& t,Box64& d) {
    const auto& g=shell_of(t);
    double lo[3],hi[3];
    for (int k=0;k<3;++k) { lo[k]=std::numeric_limits<double>::infinity(); hi[k]=-lo[k]; }
    auto take=[&](const wkern::nurbs::P& p) {
        const double c[3]={p.x,p.y,p.z};
        for (int k=0;k<3;++k) { lo[k]=std::min(lo[k],c[k]); hi[k]=std::max(hi[k],c[k]); }
    };
    for (auto& r:g.edges) {
        for (double w:r.curve.w) if (!(w>0)) return false;
        for (auto& p:r.curve.p) take(p);
    }
    for (auto& v:g.fields) if (v.patch.gu) {
        for (auto& row:v.patch.w) for (double w:row) if (!(w>0)) return false;
        for (auto& row:v.patch.p) for (auto& p:row) take(p);
    }
    for (int k=0;k<3;++k) {
        if (!(std::isfinite(lo[k]) && std::isfinite(hi[k]))) return false;
        d.lo[k]=I64(std::floor(lo[k]*1000))-1;
        d.hi[k]=I64(std::ceil(hi[k]*1000))+1;
    }
    d.empty=false;
    return true;
}

// Read the resolved recipe: operations, chainable, and the exact box when it follows from the recipe.
void read_recipe(Shape& v) {
    const W r=read_w(v.model.recipe());
    const W* ops=r.field("ops");
    require(ops && ops->kind=='[',"recipe without operations");
    v.ops=ops->a;
    v.ops_text.clear();
    for (std::size_t i=0;i<v.ops.size();++i) v.ops_text+=(i?",":"")+text(v.ops[i]);
    v.chainable=!v.ops.empty();
    Box64 d;
    bool exact=!v.ops.empty();
    for (std::size_t i=0;i<v.ops.size();++i) {
        const W& op=v.ops[i];
        const std::string s=op.kind=='[' && !op.a.empty()?op.a[0].s:"";
        const bool shape=op.a.size()==2 && is_shape(op.a[1]);
        if (!(shape && ((i==0 && s=="base") || (i>0 && (s=="subtract" || s=="intersect"))))) v.chainable=false;
        // The box: base and add extend it; subtract, intersect, chamfer, fillet and shell stay inside (a chamfer or
        // fillet of a concave edge fills between the two neighboring faces, within their hull). Everything else
        // (draft, displace, offset, thicken ...) can grow: then no exact box.
        if (s=="base" || s=="add") {
            Box64 b;
            if (!shape || !shape_box(op.a[1],b)) { exact=false; continue; }
            d.take(b);
        } else if (s=="subtract" || s=="intersect" || s=="chamfer" || s=="fillet" || s=="shell") {
        } else exact=false;
    }
    v.box_exact=exact && !d.empty;
    if (v.box_exact) v.box=d;
    // Raw shape and zones.
    v.raw.clear();
    v.zones.clear();
    v.raw_ok=!v.ops.empty();
    bool edge=false;
    for (std::size_t i=0;i<v.ops.size() && v.raw_ok;++i) {
        const W& op=v.ops[i];
        const std::string s=op.kind=='[' && !op.a.empty()?op.a[0].s:"";
        const bool shape=op.a.size()==2 && is_shape(op.a[1]);
        if (!edge && shape && ((i==0 && s=="base") || (i>0 && (s=="subtract" || s=="intersect")))) { v.raw.push_back(op); continue; }
        if ((s!="chamfer" && s!="fillet") || op.a.size()!=3 || op.a[1].kind!='{') { v.raw_ok=false; break; }
        edge=true;
        // The size: a number, or the larger of two distances.
        double size=-1;
        if (op.a[2].kind=='#') size=std::strtod(op.a[2].s.c_str(),nullptr);
        else if (const W* off=op.a[2].field("distances"); off && op.a[2].field("angle")==nullptr && off->kind=='[' && off->a.size()==2 &&
                 off->a[0].kind=='#' && off->a[1].kind=='#')
            size=std::max(std::strtod(off->a[0].s.c_str(),nullptr),std::strtod(off->a[1].s.c_str(),nullptr));
        const W* list=op.a[1].field("list");
        if (!(size>0 && std::isfinite(size)) || !list || list->kind!='[' || list->a.empty()) { v.raw_ok=false; break; }
        const double margin=std::ceil(2*size*1000);
        for (const W& pairing:list->a) {
            if (pairing.kind!='[' || pairing.a.size()!=2) { v.raw_ok=false; break; }
            double lo[3],hi[3];
            bool good=true;
            for (int k=0;k<3;++k) {
                double x[2];
                for (int j=0;j<2;++j) {
                    const W& q=pairing.a[std::size_t(j)];
                    if (q.kind!='[' || q.a.size()!=3 || q.a[std::size_t(k)].kind!='#') { good=false; x[j]=0; continue; }
                    x[j]=std::strtod(q.a[std::size_t(k)].s.c_str(),nullptr);
                }
                lo[k]=std::min(x[0],x[1]); hi[k]=std::max(x[0],x[1]);
            }
            if (!good) { v.raw_ok=false; break; }
            Box64 z;
            I64 zl[3],zh[3];
            for (int k=0;k<3;++k) { zl[k]=I64(std::floor(lo[k]*1000-margin))-1; zh[k]=I64(std::ceil(hi[k]*1000+margin))+1; }
            z.take(zl); z.take(zh);
            v.zones.push_back(z);
        }
    }
    if (!v.raw_ok) { v.raw.clear(); v.zones.clear(); }
}

// ---------------------------------------------------------------- the tree of boxes
struct Tree {
    struct Node { Box64 box; int left=-1,right=-1,first=0,count=0; };
    std::vector<Node> knots;
    std::vector<int> order; // element numbers in the leaves
    const std::vector<Box64>* boxes=nullptr;

    int build(int a,int b) {
        Node k;
        for (int i=a;i<b;++i) k.box.take((*boxes)[order[i]]);
        const int id=int(knots.size());
        knots.push_back(k);
        if (b-a<=4) { knots[id].first=a; knots[id].count=b-a; return id; }
        // Split at the middle along the longest axis (stably sorted: the same tree on every platform).
        int axis=0;
        I64 long_len=-1;
        for (int j=0;j<3;++j) if (k.box.hi[j]-k.box.lo[j]>long_len) { long_len=k.box.hi[j]-k.box.lo[j]; axis=j; }
        std::stable_sort(order.begin()+a,order.begin()+b,[&](int x,int y) {
            const auto& p=(*boxes)[x];
            const auto& q=(*boxes)[y];
            return p.lo[axis]+p.hi[axis]<q.lo[axis]+q.hi[axis];
        });
        const int m=(a+b)/2;
        const int l=build(a,m),r=build(m,b);
        knots[id].left=l;
        knots[id].right=r;
        return id;
    }
    void make(const std::vector<Box64>& d,const std::vector<char>& along) {
        boxes=&d;
        knots.clear();
        order.clear();
        for (int i=0;i<int(d.size());++i) if (along[i]) order.push_back(i);
        if (!order.empty()) build(0,int(order.size()));
    }
    template<class F> void find(const Box64& q,F f,long long& checks) const {
        if (knots.empty()) return;
        std::vector<int> stack{0};
        while (!stack.empty()) {
            const Node& k=knots[stack.back()];
            stack.pop_back();
            ++checks;
            if (!touching(k.box,q)) continue;
            if (k.left<0) {
                for (int i=0;i<k.count;++i) {
                    const int e=order[k.first+i];
                    ++checks;
                    if (touching((*boxes)[e],q)) f(e);
                }
            } else { stack.push_back(k.right); stack.push_back(k.left); }
        }
    }
};

} // namespace

struct Project::Inner {
    Setting inst;
    std::vector<KindData> kinds;
    std::map<std::string,int> kind_index;
    std::vector<ElementData> elements;
    std::map<std::string,int> element_index;
    mutable bool dirty=true;
    mutable std::map<std::string,std::shared_ptr<Shape>> shapes;
    mutable std::uint64_t next_id=1;
    mutable Measurement measurement;
    mutable std::vector<Box64> world; // per element (copy for the tree)
    mutable std::vector<char> in_tree;
    mutable Tree tree;
    // Verdicts of earlier clashes(), per pair of shapes and relative position (shape numbers are never reused).
    mutable std::map<std::string,std::pair<Verdict,std::string>> verdicts;

    int kind_nr(const std::string& n) const {
        auto it=kind_index.find(n);
        require(it!=kind_index.end(),"unknown kind "+n);
        return it->second;
    }
    int element_nr(const std::string& n) const {
        auto it=element_index.find(n);
        require(it!=element_index.end(),"unknown element "+n);
        return it->second;
    }
    const ElementData& el(int i) const {
        require(i>=0 && i<int(elements.size()),"unknown element "+std::to_string(i));
        return elements[std::size_t(i)];
    }
    // The filled-in variables of an element (kind with its own values).
    std::vector<std::pair<std::string,double>> values(const ElementData& e) const {
        auto v=kinds[std::size_t(e.kind)].model.variables();
        for (auto& [n,x]:e.own) for (auto& [m,y]:v) if (m==n) y=x;
        return v;
    }
    std::string key(const ElementData& e) const {
        const auto& s=kinds[std::size_t(e.kind)];
        std::string k=inst.instances?"":"#"+e.name+"|";
        k+=std::to_string(e.kind)+"/"+std::to_string(s.version)+":";
        for (auto& [n,x]:values(e)) k+=n+"="+number(x)+";";
        return k;
    }
    void verify(int kind,const std::string& var,double x) const {
        const Model& m=kinds[std::size_t(kind)].model;
        (void)m.variable(var); // unknown: Error
        const auto [lo,hi]=m.range(var);
        require(x>=lo && x<=hi,var+" = "+number(x)+" outside the range ["+number(lo)+", "+number(hi)+"]");
    }
    void compute() const;
    std::pair<Verdict,std::string> compare(const Shape& A,const Shape& B,const Mat& M,const I64 d[3],int& exact) const;
};

void Project::Inner::compute() const {
    if (!dirty) return;
    const auto t0=Clock::now();
    Measurement m;
    m.threads=wkern::threads::count();
    m.elements=int(elements.size());
    // 1. Keys and shapes.
    auto& els=const_cast<std::vector<ElementData>&>(elements);
    std::map<std::string,std::shared_ptr<Shape>> created;
    std::vector<std::shared_ptr<Shape>> do_build;
    std::set<const Shape*> claimed;
    for (auto& e:els) {
        const std::string k=key(e);
        if (auto it=created.find(k);it!=created.end()) { e.shape=it->second; continue; }
        if (auto it=shapes.find(k);it!=shapes.end()) { created[k]=it->second; e.shape=it->second; continue; }
        auto v=std::make_shared<Shape>();
        v->id=next_id++;
        v->key=k;
        v->kind=e.kind;
        const auto& s=kinds[std::size_t(e.kind)];
        v->kind_version=s.version;
        const auto w=values(e);
        try {
            // The cache of the previous shape of this element (once per round: two models with the same cache
            // would compute one after the other), otherwise its own empty cache.
            if (e.shape && e.shape->kind==e.kind && e.shape->kind_version==s.version && !claimed.count(e.shape.get())) {
                claimed.insert(e.shape.get());
                v->model=e.shape->model;
            } else v->model=s.model.separate();
            for (auto& [n,x]:w) if (v->model.variable(n)!=x) v->model.set_variable(n,x);
        } catch (const std::exception& f) { v->error=f.what(); }
        created[k]=v;
        e.shape=v;
        if (v->error.empty()) do_build.push_back(v);
    }
    shapes.swap(created);
    m.shapes=int(shapes.size());
    m.built=int(do_build.size());
    m.ms_keys=ms_since(t0);

    // 2. Build (divided over the threads; every task only its own shape).
    auto t1=Clock::now();
    wkern::threads::before(do_build.size(),[&](std::size_t i) {
        Shape& v=*do_build[i];
        try { v.solid=v.model.solid(); v.measurement=v.model.measurement(); }
        catch (const std::exception& f) { v.error=f.what(); v.measurement=v.model.measurement(); }
    });
    m.ms_build=ms_since(t1);
    for (auto& v:do_build) {
        const auto& x=v->measurement;
        m.model.ms+=x.ms; m.model.built+=x.built; m.model.reused+=x.reused; m.model.named+=x.named;
        m.model.ms_build+=x.ms_build; m.model.ms_shell+=x.ms_shell; m.model.ms_mesh+=x.ms_mesh; m.model.ms_names+=x.ms_names;
    }

    // 3. Mesh, mass, recipe and box per solid. Two shapes with the same solid (same cache, same resolved
    //   recipe)
    // become one task: a solid never computes in two threads at once.
    t1=Clock::now();
    std::vector<Shape*> first;
    std::vector<std::pair<Shape*,Shape*>> copy;
    std::map<const State*,Shape*> seen;
    for (auto& v:do_build) {
        if (!v->error.empty()) continue;
        const State* t=v->solid.state().get();
        if (auto it=seen.find(t);it!=seen.end()) { copy.push_back({v.get(),it->second}); continue; }
        seen[t]=v.get();
        first.push_back(v.get());
    }
    const double chord=inst.chord;
    wkern::threads::before(first.size(),[&](std::size_t i) {
        Shape& v=*first[i];
        try {
            v.solid.display(chord);
            v.mesh=v.solid.state()->display;
            v.mass=v.solid.mass();
            read_recipe(v);
            if (!v.box_exact) {
                Box64 d;
                if (!box_from_shell(*v.solid.state(),d)) throw Error("no bounding box (weight not positive)");
                v.box=d;
            }
        } catch (const std::exception& f) { v.error=f.what(); }
    });
    for (auto& [v,source]:copy) {
        v->error=source->error; v->mesh=source->mesh; v->mass=source->mass; v->ops=source->ops; v->ops_text=source->ops_text;
        v->chainable=source->chainable; v->box=source->box; v->box_exact=source->box_exact;
        v->raw_ok=source->raw_ok; v->raw=source->raw; v->zones=source->zones;
    }
    m.ms_mesh=ms_since(t1);

    // 4. Placement, boxes in world axes, the tree.
    t1=Clock::now();
    world.assign(els.size(),Box64{});
    in_tree.assign(els.size(),0);
    for (std::size_t i=0;i<els.size();++i) {
        auto& e=els[i];
        e.rotate=rotation_of(e.place);
        const I64 v[3]={um_of(e.place.translation.x),um_of(e.place.translation.y),um_of(e.place.translation.z)};
        e.world=Box64{};
        e.world_exact=false;
        if (e.rotate.quarter) e.rotate.q.mul(v,e.t);
        else for (int k=0;k<3;++k) e.t[k]=v[k];
        if (!e.shape || !e.shape->error.empty() || e.shape->box.empty) continue;
        const Box64& d=e.shape->box;
        if (e.rotate.quarter) {
            e.world=apply_motion(d,e.rotate.q,e.t);
            e.world_exact=e.shape->box_exact;
        } else {
            // Oblique: the corners rotated (floating point), rounded outward with one µm extra.
            double lo[3],hi[3];
            for (int k=0;k<3;++k) { lo[k]=std::numeric_limits<double>::infinity(); hi[k]=-lo[k]; }
            for (int c=0;c<8;++c) {
                const double p[3]={double((c&1)?d.hi[0]:d.lo[0])+double(e.t[0]),double((c&2)?d.hi[1]:d.lo[1])+double(e.t[1]),
                                   double((c&4)?d.hi[2]:d.lo[2])+double(e.t[2])};
                for (int k=0;k<3;++k) {
                    const double x=e.rotate.r[k][0]*p[0]+e.rotate.r[k][1]*p[1]+e.rotate.r[k][2]*p[2];
                    lo[k]=std::min(lo[k],x); hi[k]=std::max(hi[k],x);
                }
            }
            for (int k=0;k<3;++k) { e.world.lo[k]=I64(std::floor(lo[k]))-1; e.world.hi[k]=I64(std::ceil(hi[k]))+1; }
            e.world.empty=false;
        }
        world[i]=e.world;
        in_tree[i]=1;
    }
    m.ms_boxes=ms_since(t1);
    t1=Clock::now();
    tree.make(world,in_tree);
    m.ms_index=ms_since(t1);
    m.ms=ms_since(t0);
    measurement=m;
    dirty=false;
}

// Verdict on A (own frame) and B, placed in A by x -> M x + d (integer µm).
std::pair<Project::Verdict,std::string> Project::Inner::compare(const Shape& A,const Shape& B,const Mat& M,
                                                                     const I64 d[3],int& exact) const {
    std::string reason;
    auto note=[&](const char* what,const std::exception& e) { if (reason.empty()) reason=std::string(what)+": "+e.what(); };
    auto box_on=[](const Box64& b) {
        I64 size[3];
        for (int k=0;k<3;++k) size[k]=b.hi[k]-b.lo[k];
        return "[\"intersect\",[\"box\","+point_text(b.lo)+","+point_text(size)+"]]";
    };
    // A with the box of B, and B with the box of A: empty = no overlap (the box contains the solid). After a
    // chamfer or fillet the exact kernel builds no cut any more (a combination of free surfaces): then the raw
    // shapes with their zones below (core and envelope) at once, without an attempt that is refused anyway.
    const bool zones=A.raw_ok && B.raw_ok && (!A.zones.empty() || !B.zones.empty());
    const Box64 bb=apply_motion(B.box,M,d);
    if (!zones || A.zones.empty()) {
        try { ++exact; if (build_ops(A.ops_text+","+box_on(bb)).empty) return {Verdict::loose,""}; }
        catch (const std::exception& e) { note("A with the box of B",e); }
    }
    const Mat Mt=M.t();
    I64 dt[3];
    Mt.mul(d,dt);
    for (int k=0;k<3;++k) dt[k]=-dt[k];
    const Box64 ab=apply_motion(A.box,Mt,dt);
    if (!zones || B.zones.empty()) {
        try { ++exact; if (build_ops(B.ops_text+","+box_on(ab)).empty) return {Verdict::loose,""}; }
        catch (const std::exception& e) { note("B with the box of A",e); }
    }
    if (!M.one()) {
        if (reason.empty()) reason="rotated differently (quarter turns): only boxes compared";
        return {Verdict::undecided,reason};
    }
    // Helpers: an operation with a shape of Y, shifted by v; a box as an operation.
    auto shifted=[](const std::string& kind,const W& shape,const I64 v[3]) {
        return "[\""+kind+"\",[\"rotate\","+text(shape)+",[0,0,1],0,[0,0,0],"+point_text(v)+"]]";
    };
    auto box_feat=[](const std::string& kind,const Box64& z,const I64 v[3]) {
        I64 lo[3],size[3];
        for (int k=0;k<3;++k) { lo[k]=z.lo[k]+v[k]; size[k]=z.hi[k]-z.lo[k]; }
        return "[\""+kind+"\",[\"box\","+point_text(lo)+","+point_text(size)+"]]";
    };
    // The raw shape of Y as an intersection: intersect with the primitive, then the subtract and intersect shapes (A n (Y0 -
    // Y1 ...) = ((A n Y0) - Y1) ...); with core = true also minus the zones. S: the intersection of the two
    // boxes (frame of A). Every overlap lies inside it; zones outside do not matter.
    Box64 s;
    for (int k=0;k<3;++k) { s.lo[k]=std::max(A.box.lo[k],bb.lo[k]); s.hi[k]=std::min(A.box.hi[k],bb.hi[k]); }
    s.empty=false;
    auto as_slice=[&](const Shape& Y,const I64 v[3],bool kernel) {
        std::string u;
        for (std::size_t i=0;i<Y.raw.size();++i) u+=","+shifted(i==0?"intersect":Y.raw[i].a[0].s,Y.raw[i].a[1],v);
        if (kernel) for (auto& z:Y.zones) if (inner_overlap(apply_motion(z,Mat{},v),s)) u+=","+box_feat("subtract",z,v);
        return u;
    };
    // The raw shape of X in its own frame (v: from A to X), at once restricted to S (the exact boxes contain
    // the raw shapes too, so every intersection of the two lies in S).
    auto raw_text=[&](const Shape& X,bool kernel,const I64 v[3]) {
        std::string u;
        for (std::size_t i=0;i<X.raw.size();++i) u+=(i?",":"")+text(X.raw[i]);
        const Box64 sx=apply_motion(s,Mat{},v);
        const I64 zero[3]={0,0,0};
        if (A.box_exact && B.box_exact) u+=","+box_feat("intersect",sx,zero);
        if (kernel) for (auto& z:X.zones) if (inner_overlap(z,sx)) u+=","+box_feat("subtract",z,zero);
        return u;
    };
    const I64 zero[3]={0,0,0};
    I64 md[3];
    for (int k=0;k<3;++k) md[k]=-d[k];
    // A with B itself, when one of the two consists only of a primitive with subtract and intersect shapes: one recipe.
    for (int flank=0;flank<2;++flank) {
        const Shape& X=flank?B:A;
        const Shape& Y=flank?A:B;
        if (!Y.chainable || (zones && !X.zones.empty())) continue;
        try {
            ++exact;
            return {build_ops(X.ops_text+as_slice(Y,flank?md:d,false)).empty?Verdict::loose:Verdict::overlap,""};
        } catch (const std::exception& e) { note("A with B",e); }
    }
    if (A.raw_ok && B.raw_ok) {
        // Overlap: the cores (raw minus zones) lie inside the solids; if they overlap, so do the solids.
        try {
            ++exact;
            if (!build_ops(raw_text(A,true,zero)+as_slice(B,d,true)).empty) return {Verdict::overlap,""};
        } catch (const std::exception& e) { note("cores",e); }
        // Free: the envelopes (raw plus zones) contain the solids; every pair of parts empty, then no overlap.
        bool loose=true;
        try {
            ++exact;
            loose=build_ops(raw_text(A,false,zero)+as_slice(B,d,false)).empty;
            for (std::size_t j=0;loose && j<B.zones.size();++j) {
                Box64 z=apply_motion(B.zones[j],Mat{},d);
                if (A.box_exact && !inner_overlap(z,A.box)) continue; // the exact box also contains the raw shape
                ++exact;
                loose=build_ops(raw_text(A,false,zero)+","+box_feat("intersect",z,zero)).empty;
            }
            for (std::size_t i=0;loose && i<A.zones.size();++i) {
                Box64 z=apply_motion(A.zones[i],Mat{},md);
                if (B.box_exact && !inner_overlap(z,B.box)) continue;
                ++exact;
                loose=build_ops(raw_text(B,false,md)+","+box_feat("intersect",z,zero)).empty;
            }
            for (std::size_t i=0;loose && i<A.zones.size();++i)
                for (std::size_t j=0;loose && j<B.zones.size();++j)
                    if (inner_overlap(A.zones[i],apply_motion(B.zones[j],Mat{},d))) loose=false;
            if (loose) return {Verdict::loose,""};
            if (reason.empty()) reason="the solids come close only within the zones of their edge operations";
        } catch (const std::exception& e) { note("envelopes",e); }
    }
    if (reason.empty()) reason="neither consists of primitives with subtract and intersect";
    return {Verdict::undecided,reason};
}

// ---------------------------------------------------------------- Project
Rigid rigid(const Placement& p) {
    const Rotation d=rotation_of(p);
    Rigid x;
    std::copy(&d.r[0][0],&d.r[0][0]+9,&x.r[0][0]);
    x.shift={um_of(p.translation.x)/1000.,um_of(p.translation.y)/1000.,um_of(p.translation.z)/1000.};
    return x;
}
P Rigid::turn(P v) const {
    return {r[0][0]*v.x+r[0][1]*v.y+r[0][2]*v.z,r[1][0]*v.x+r[1][1]*v.y+r[1][2]*v.z,r[2][0]*v.x+r[2][1]*v.y+r[2][2]*v.z};
}
P Rigid::back(P v) const {
    return {r[0][0]*v.x+r[1][0]*v.y+r[2][0]*v.z,r[0][1]*v.x+r[1][1]*v.y+r[2][1]*v.z,r[0][2]*v.x+r[1][2]*v.y+r[2][2]*v.z};
}

void write_step(const std::vector<Part>& parts,const std::string& path,const std::string& assembly) {
    require(!parts.empty(),"STEP: nothing to write");
    wkern::StepAssembly file(assembly);
    std::map<const State*,std::size_t> known;
    for (const auto& p:parts) {
        require(!p.solid.empty(),"STEP: "+p.name+" is empty");
        const State& t=*p.solid.state();
        require(!t.open,"STEP: "+p.name+" is an open sheet");
        auto i=known.find(&t);
        if (i==known.end()) {
            const auto number=t.brep?file.part(p.name,*t.brep):t.model?file.part(p.name,wkern::feat::Skin(*t.model)):file.part(p.name,*t.shell);
            i=known.emplace(&t,number).first;
        }
        const auto m=rigid(p.at);
        const P o=m.world({}),z=m.turn({0,0,1}),x=m.turn({1,0,0});
        file.use(i->second,p.name,{o.x,o.y,o.z},{z.x,z.y,z.z},{x.x,x.y,x.z});
    }
    file.write(path);
}

Project::Project():b_(std::make_shared<Inner>()) {}

void Project::setting(const Setting& i) {
    require(i.chord>0 && std::isfinite(i.chord),"the chord must be positive");
    b_->inst=i;
    b_->dirty=true;
}
Project::Setting Project::setting() const { return b_->inst; }

void Project::kind(const std::string& name,const Model& model) {
    auto& b=*b_;
    auto it=b.kind_index.find(name);
    if (it==b.kind_index.end()) {
        b.kind_index[name]=int(b.kinds.size());
        b.kinds.push_back({name,model.separate(),1});
    } else {
        auto& s=b.kinds[std::size_t(it->second)];
        s.model=model.separate();
        ++s.version;
    }
    b.dirty=true;
}
const Model& Project::kind(const std::string& name) const { return b_->kinds[std::size_t(b_->kind_nr(name))].model; }
std::vector<std::string> Project::kinds() const {
    std::vector<std::string> u;
    for (auto& s:b_->kinds) u.push_back(s.name);
    return u;
}
void Project::set_kind_parameter(const std::string& kind,const std::string& var,double x) {
    auto& b=*b_;
    const int s=b.kind_nr(kind);
    b.verify(s,var,x);
    b.kinds[std::size_t(s)].model.set_variable(var,x);
    b.dirty=true;
}

void Project::place(const std::string& element,const std::string& kind,const Placement& p) {
    auto& b=*b_;
    require(!element.empty(),"element without a name");
    require(!b.element_index.count(element),"duplicate element "+element);
    ElementData e;
    e.name=element;
    e.kind=b.kind_nr(kind);
    e.place=p;
    (void)rotation_of(p);
    (void)um_of(p.translation.x); (void)um_of(p.translation.y); (void)um_of(p.translation.z);
    b.element_index[element]=int(b.elements.size());
    b.elements.push_back(std::move(e));
    b.dirty=true;
}
void Project::displace(const std::string& element,const Placement& p) {
    auto& b=*b_;
    (void)rotation_of(p);
    (void)um_of(p.translation.x); (void)um_of(p.translation.y); (void)um_of(p.translation.z);
    b.elements[std::size_t(b.element_nr(element))].place=p;
    b.dirty=true;
}
void Project::set_parameter(const std::string& element,const std::string& var,double x) {
    auto& b=*b_;
    auto& e=b.elements[std::size_t(b.element_nr(element))];
    b.verify(e.kind,var,x);
    bool is_set=false;
    for (auto& [n,y]:e.own) if (n==var) { y=x; is_set=true; }
    if (!is_set) e.own.push_back({var,x});
    b.dirty=true;
}
void Project::remove(const std::string& element) {
    auto& b=*b_;
    const int i=b.element_nr(element);
    b.elements.erase(b.elements.begin()+i);
    b.element_index.clear();
    for (std::size_t j=0;j<b.elements.size();++j) b.element_index[b.elements[j].name]=int(j);
    b.dirty=true;
}
int Project::count() const { return int(b_->elements.size()); }
int Project::index(const std::string& element) const {
    auto it=b_->element_index.find(element);
    return it==b_->element_index.end()?-1:it->second;
}
std::string Project::name(int i) const { return b_->el(i).name; }
std::string Project::kind_of(int i) const { return b_->kinds[std::size_t(b_->el(i).kind)].name; }
Placement Project::placement(int i) const { return b_->el(i).place; }

void Project::compute() const { b_->compute(); }

namespace {
const Shape& shape_of(const Project::Inner& b,int i) {
    const auto& e=b.el(i);
    require(e.shape!=nullptr,"element "+e.name+" not computed");
    return *e.shape;
}
const Shape& built(const Project::Inner& b,int i) {
    const Shape& v=shape_of(b,i);
    require(v.error.empty(),b.el(i).name+": "+v.error);
    return v;
}
} // namespace

std::string Project::error(int i) const { compute(); return shape_of(*b_,i).error; }
const Model& Project::model(int i) const { compute(); return shape_of(*b_,i).model; }
Solid Project::solid(int i) const { compute(); return built(*b_,i).solid; }
const Display& Project::display(int i) const {
    compute();
    const Shape& v=built(*b_,i);
    require(v.mesh!=nullptr,b_->el(i).name+": no mesh");
    return *v.mesh;
}
std::uint64_t Project::shape(int i) const { compute(); return shape_of(*b_,i).id; }
int Project::num_shapes() const { compute(); return int(b_->shapes.size()); }

Mass Project::mass(int i) const {
    compute();
    const Shape& v=built(*b_,i);
    const auto& e=b_->el(i);
    Mass m=v.mass;
    const double c[3]={m.centroid.x+um_of(e.place.translation.x)/1000.,m.centroid.y+um_of(e.place.translation.y)/1000.,
                       m.centroid.z+um_of(e.place.translation.z)/1000.};
    const auto& r=e.rotate.r;
    double z[3];
    for (int k=0;k<3;++k) z[k]=r[k][0]*c[0]+r[k][1]*c[1]+r[k][2]*c[2];
    m.centroid={z[0],z[1],z[2]};
    // Inertia (central): R I R^T.
    std::array<std::array<double,3>,3> t{};
    for (int a=0;a<3;++a) for (int b=0;b<3;++b) {
        double s=0;
        for (int p=0;p<3;++p) for (int q=0;q<3;++q) s+=r[a][p]*m.inertia[p][q]*r[b][q];
        t[a][b]=s;
    }
    m.inertia=t;
    return m;
}
Box Project::box(int i) const {
    compute();
    const auto& e=b_->el(i);
    require(!e.world.empty,e.name+": no box");
    return {{e.world.lo[0]/1000.,e.world.lo[1]/1000.,e.world.lo[2]/1000.},
            {e.world.hi[0]/1000.,e.world.hi[1]/1000.,e.world.hi[2]/1000.}};
}
bool Project::box_exact(int i) const { compute(); return b_->el(i).world_exact; }

std::vector<Project::Pair> Project::collisions() const {
    compute();
    auto& b=*b_;
    const auto t0=Clock::now();
    auto& m=b.measurement;
    const int n=int(b.elements.size());
    m.pairs=(long long)n*(n-1)/2;
    m.box_checks=0;
    // Candidates: pairs whose boxes touch or overlap.
    std::vector<std::pair<int,int>> cand;
    if (b.inst.index) {
        for (int i=0;i<n;++i) if (b.in_tree[i])
            b.tree.find(b.world[i],[&](int j) { if (j>i) cand.push_back({i,j}); },m.box_checks);
        std::stable_sort(cand.begin(),cand.end());
    } else {
        for (int i=0;i<n;++i) if (b.in_tree[i]) for (int j=i+1;j<n;++j) if (b.in_tree[j]) {
            ++m.box_checks;
            if (touching(b.world[i],b.world[j])) cand.push_back({i,j});
        }
    }
    m.candidates=int(cand.size());
    std::vector<Pair> out(cand.size());
    // Per pair: the same frame, B in the frame of A, first the exact boxes.
    struct Task { const Shape* A; const Shape* B; Mat M; I64 d[3]; Verdict o=Verdict::undecided; std::string reason; int exact=0;
                  bool known=false; std::string key; };
    std::vector<Task> tasks;
    std::map<std::string,int> distinct;
    std::vector<int> task_of(cand.size(),-1);
    for (std::size_t p=0;p<cand.size();++p) {
        const auto [i,j]=cand[p];
        out[p].a=i; out[p].b=j;
        const auto& ea=b.elements[std::size_t(i)];
        const auto& eb=b.elements[std::size_t(j)];
        if (ea.rotate.frame!=eb.rotate.frame) {
            out[p].reason="different oblique rotations: no shared frame";
            continue;
        }
        const Shape& A=*ea.shape;
        const Shape& B=*eb.shape;
        // x_A = Qa^T (Qb x_B + tb - ta): M = Qa^T Qb, d = Qa^T (tb - ta).
        const Mat Mt=ea.rotate.q.t();
        const Mat M=mul(Mt,eb.rotate.q);
        const I64 dt[3]={eb.t[0]-ea.t[0],eb.t[1]-ea.t[1],eb.t[2]-ea.t[2]};
        I64 d[3];
        Mt.mul(dt,d);
        if (A.box_exact && B.box_exact && !inner_overlap(A.box,apply_motion(B.box,M,d))) {
            out[p].verdict=Verdict::loose;
            continue;
        }
        std::string k=std::to_string(A.id)+"/"+std::to_string(B.id);
        for (int x=0;x<3;++x) for (int y=0;y<3;++y) k+=" "+std::to_string(M.q[x][y]);
        for (int x=0;x<3;++x) k+=" "+std::to_string(d[x]);
        auto it=distinct.find(k);
        if (it==distinct.end()) {
            Task t{&A,&B,M,{d[0],d[1],d[2]}};
            t.key=k;
            if (auto o=b.verdicts.find(k);o!=b.verdicts.end()) { t.known=true; t.o=o->second.first; t.reason=o->second.second; }
            it=distinct.emplace(k,int(tasks.size())).first;
            tasks.push_back(t);
        }
        task_of[p]=it->second;
    }
    m.distinct=int(tasks.size());
    std::vector<Task*> open;
    for (auto& t:tasks) if (!t.known) open.push_back(&t);
    wkern::threads::before(open.size(),[&](std::size_t i) {
        auto& t=*open[i];
        auto r=b.compare(*t.A,*t.B,t.M,t.d,t.exact);
        t.o=r.first;
        t.reason=r.second;
    });
    m.exact=0;
    b.verdicts.clear();
    for (auto& t:tasks) { m.exact+=t.exact; b.verdicts[t.key]={t.o,t.reason}; }
    m.loose=m.overlap=m.undecided=0;
    for (std::size_t p=0;p<cand.size();++p) {
        if (task_of[p]>=0) { out[p].verdict=tasks[std::size_t(task_of[p])].o; out[p].reason=tasks[std::size_t(task_of[p])].reason; }
        (out[p].verdict==Verdict::loose?m.loose:out[p].verdict==Verdict::overlap?m.overlap:m.undecided)+=1;
    }
    m.ms_collision=ms_since(t0);
    return out;
}

Project::Hit Project::touch(P o,P r) const {
    compute();
    auto& b=*b_;
    Hit best;
    const double l=std::sqrt(r.x*r.x+r.y*r.y+r.z*r.z);
    require(l>0 && std::isfinite(l),"ray: zero direction");
    const double ow[3]={o.x,o.y,o.z},rw[3]={r.x/l,r.y/l,r.z/l};
    double best_val=std::numeric_limits<double>::infinity();
    // The tree: only nodes whose box lies on the ray (slab test in µm).
    auto on_radius=[&](const Box64& d,double tmax) {
        double t0=0,t1=tmax;
        for (int k=0;k<3;++k) {
            const double lo=d.lo[k]/1000.,hi=d.hi[k]/1000.;
            if (rw[k]==0) { if (ow[k]<lo || ow[k]>hi) return false; continue; }
            double a=(lo-ow[k])/rw[k],c=(hi-ow[k])/rw[k];
            if (a>c) std::swap(a,c);
            t0=std::max(t0,a); t1=std::min(t1,c);
            if (t0>t1) return false;
        }
        return true;
    };
    std::vector<int> candidates;
    if (!b.tree.knots.empty()) {
        std::vector<int> stack{0};
        while (!stack.empty()) {
            const auto& k=b.tree.knots[std::size_t(stack.back())];
            stack.pop_back();
            if (!on_radius(k.box,std::numeric_limits<double>::infinity())) continue;
            if (k.left<0) for (int i=0;i<k.count;++i) candidates.push_back(b.tree.order[std::size_t(k.first+i)]);
            else { stack.push_back(k.right); stack.push_back(k.left); }
        }
    }
    std::stable_sort(candidates.begin(),candidates.end());
    for (int e:candidates) {
        const auto& el=b.elements[std::size_t(e)];
        if (!on_radius(el.world,best_val)) continue;
        const Shape& v=*el.shape;
        if (!v.mesh) continue;
        // The ray in its own frame: x = R^T w - translation.
        const auto& R=el.rotate.r;
        double ol[3],rl[3];
        const double vs[3]={um_of(el.place.translation.x)/1000.,um_of(el.place.translation.y)/1000.,
                            um_of(el.place.translation.z)/1000.};
        for (int k=0;k<3;++k) {
            ol[k]=R[0][k]*ow[0]+R[1][k]*ow[1]+R[2][k]*ow[2]-vs[k];
            rl[k]=R[0][k]*rw[0]+R[1][k]*rw[1]+R[2][k]*rw[2];
        }
        const auto& w=*v.mesh;
        const auto per=w.triangle_faces();
        for (std::size_t t=0;t+2<w.triangles.size();t+=3) {
            double p[3][3];
            for (int c=0;c<3;++c) for (int k=0;k<3;++k) p[c][k]=w.points[3*std::size_t(w.triangles[t+std::size_t(c)])+std::size_t(k)];
            const double e1[3]={p[1][0]-p[0][0],p[1][1]-p[0][1],p[1][2]-p[0][2]};
            const double e2[3]={p[2][0]-p[0][0],p[2][1]-p[0][1],p[2][2]-p[0][2]};
            const double h[3]={rl[1]*e2[2]-rl[2]*e2[1],rl[2]*e2[0]-rl[0]*e2[2],rl[0]*e2[1]-rl[1]*e2[0]};
            const double a=e1[0]*h[0]+e1[1]*h[1]+e1[2]*h[2];
            if (a==0) continue;
            const double s[3]={ol[0]-p[0][0],ol[1]-p[0][1],ol[2]-p[0][2]};
            const double u=(s[0]*h[0]+s[1]*h[1]+s[2]*h[2])/a;
            if (u<0 || u>1) continue;
            const double q[3]={s[1]*e1[2]-s[2]*e1[1],s[2]*e1[0]-s[0]*e1[2],s[0]*e1[1]-s[1]*e1[0]};
            const double vv=(rl[0]*q[0]+rl[1]*q[1]+rl[2]*q[2])/a;
            if (vv<0 || u+vv>1) continue;
            const double tt=(e2[0]*q[0]+e2[1]*q[1]+e2[2]*q[2])/a;
            if (tt>0 && tt<best_val) {
                best_val=tt;
                best.element=e;
                best.face=per[t/3];
                best.distance=tt;
                best.point={ow[0]+tt*rw[0],ow[1]+tt*rw[1],ow[2]+tt*rw[2]};
            }
        }
    }
    return best;
}

Project::Measurement Project::measurement() const { return b_->measurement; }

} // namespace concrete
