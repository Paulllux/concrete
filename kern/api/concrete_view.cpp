// Views and sections: the lines a drawing shows of solids seen along a direction, each visible or hidden.
//
// What is drawn: the edges between two faces that meet at an angle, and the outlines of curved faces (where the face turns
// away from the viewer). Along such a line the number of faces in front of it changes only where another drawn line crosses it
// in the projection (Appel 1967, "The notion of quantitative invisibility"; Markosian et al. 1997). So every line is cut at
// those crossings, computed on the exact curves, and one point halfway each piece decides for the whole piece:
//   - the two faces at the edge decide, by their normals, whether the solid itself covers the point at once;
//   - otherwise a ray to the viewer against the display mesh of every solid. A decision halfway a piece is far from every
//     change, so the chord of the mesh does not matter to it, except for a face that curves over the point itself: a hit
//     nearer than sqrt(2 r chord) on such a face is the difference between mesh and surface (see own_reach).
// Lines that coincide in the projection are drawn once, and visible wins.
//
// The visible lines enclose the areas in which one face is seen, so a shaded view needs no more than the face in front at one
// point of each (concrete_areas.h). Edges between faces that run on into each other take part in that without being drawn.
//
// A section is the view of what lies behind the plane of the drawing, with the faces in that plane given apart for hatching.
#include "concrete_areas.h"
#include "concrete_parity.h"
#include "core/libm.h"
#include "core/threads.h"
#include <algorithm>
#include <array>
#include <cmath>
#include <functional>
#include <map>
#include <numeric>

namespace concrete {
using namespace parity;
namespace {
namespace dmath=wkern::dmath;
using D2=std::array<double,2>;
constexpr double chord=0.02;   // mm: mesh and samples of curves
constexpr double same=1e-6;    // mm: points of the drawing this close are one point
constexpr double level=1e-9;   // a normal this square to the view direction counts as square

struct Frame {
    P o,r,u,v; // v towards the viewer
    P at(P p) const { const P d=min(p,o); return {inp(d,r),inp(d,u),inp(d,v)}; }
    P turned(P d) const { return {inp(d,r),inp(d,u),inp(d,v)}; }
};
double cross(D2 a,D2 b) { return a[0]*b[1]-a[1]*b[0]; }
double dot(D2 a,D2 b) { return a[0]*b[0]+a[1]*b[1]; }
D2 minus(D2 a,D2 b) { return {a[0]-b[0],a[1]-b[1]}; }
double size(D2 a) { return dmath::hypot(a[0],a[1]); }
D2 flat(P p) { return {p.x,p.y}; }

// A line of the drawing before its visibility is known. Points in the axes of the drawing, z towards the viewer.
struct Candidate {
    int solid=0,id=-1;
    ViewLine::Source source=ViewLine::edge;
    std::vector<P> p;               // samples
    std::vector<double> t;          // their parameters on the curve
    std::function<P(double)> curve; // empty: straight between the samples
    bool soft=false;                // only a border of areas, not drawn
    bool straight=false;            // in the projection; then it runs one way (a circle seen edge on gives several)
    double radius=0;                // of a circle seen along its axis
    D2 center{};
    std::array<int,2> face{-1,-1};  // the faces at the edge; of an outline its own face, twice
    std::vector<double> cuts;       // parameters on the samples: index + fraction
    D2 low{},high{};
    P at(double s) const {
        s=std::clamp(s,0.,double(p.size()-1)); // a crossing at an end may lie a rounding beyond it
        const std::size_t i=std::min(std::size_t(s),p.size()-2);
        const double f=s-double(i);
        if (curve) return curve(t[i]+(t[i+1]-t[i])*f);
        return plus(p[i],mul(min(p[i+1],p[i]),f));
    }
    // The place on segment i closest to a point of the drawing.
    double nearest(std::size_t i,D2 q) const {
        const D2 s=flat(p[i]),d=minus(flat(p[i+1]),s);
        const double l=dot(d,d),f=l>0?std::clamp(dot(minus(q,s),d)/l,0.,1.):0;
        if (!curve || !(l>0)) return double(i)+f;
        double a=double(i),b=a+1;
        if (straight) { // the projection rises along d
            for (int k=0;k<60 && b-a>1e-15*(1+b);++k) { const double m=(a+b)/2; (dot(minus(flat(at(m)),q),d)<0?a:b)=m; }
            return (a+b)/2;
        }
        const double g=.6180339887498949;
        auto far=[&](double x) { return size(minus(flat(at(x)),q)); };
        double x=b-g*(b-a),y=a+g*(b-a),fx=far(x),fy=far(y);
        for (int k=0;k<60 && b-a>1e-12;++k) {
            if (fx<fy) { b=y; y=x; fy=fx; x=b-g*(b-a); fx=far(x); }
            else { a=x; x=y; fx=fy; y=a+g*(b-a); fy=far(y); }
        }
        const double m=(a+b)/2;
        for (double e:{double(i),double(i)+1}) if (far(e)<=far(m)) return e;
        return m;
    }
    void bound() {
        low=high=flat(p[0]);
        for (auto& q:p) { low={std::min(low[0],q.x),std::min(low[1],q.y)}; high={std::max(high[0],q.x),std::max(high[1],q.y)}; }
    }
};

// The surface of a face: its outward normal at, and its closest point to, a point near it. In closed form, which has no poles, for a
// plane, cylinder, cone, sphere and torus; on the patch for a free form.
struct Shape {
    int kind=-1; // 0 plane, 1 cylinder, 2 cone (radius r + k h at the height h), 3 sphere, 4 torus (k: major radius), -1 free form
    P o,z;
    double r=0,k=0,sign=1;
    int face=0;
    Shape()=default;
    Shape(const nurbs::Field& f,int id,P inner,const nurbs::Solid& g):face(id) {
        const P n=face_normal(g,id,inner);
        if (f.analytic && f.analytic->kind>=1 && f.analytic->kind<=4) {
            kind=f.analytic->kind; o=cp(f.analytic->o); z=cp(f.analytic->z); r=f.analytic->r; k=f.analytic->k;
        } else if (!f.patch.gu && f.radius) { kind=1; o=cp(f.c); z=cp(f.n); r=f.radius; }
        else if (!f.patch.gu) { kind=0; o=inner; z=n; return; }
        else return;
        sign=inp(natural(inner),n)<0?-1:1;
    }
    P normal(const nurbs::Solid& g,P p) const { return kind==0?z:kind<0?face_normal(g,face,p):mul(natural(p),sign); }
    P foot(const nurbs::Solid& g,P p) const {
        if (kind<0) return face_foot(g,face,p);
        const P d=min(p,o);
        const double h=inp(d,z);
        if (kind==0) return min(p,mul(z,h));
        if (kind==3) return plus(o,mul(away(d),r));
        const P q=away(min(d,mul(z,h)));
        const double rho=inp(d,q);
        if (kind==1) return plus(o,plus(mul(z,h),mul(q,r)));
        if (kind==2) { const double x=(h+k*(rho-r))/(1+k*k); return plus(o,plus(mul(z,x),mul(q,r+k*x))); }
        const P c=mul(q,k);
        return plus(o,plus(c,mul(away(min(d,c)),r)));
    }
private:
    static P away(P d) { const double l=length(d); return l>0?mul(d,1/l):P{}; }
    P natural(P p) const {
        const P d=min(p,o);
        if (kind==3) return away(d);
        const P q=away(min(d,mul(z,inp(d,z))));
        return kind==1?q:kind==2?away(min(q,mul(z,k))):away(min(d,mul(q,k)));
    }
};

// The faces of one solid, as the visibility needs them.
struct Body {
    const nurbs::Solid* g=nullptr;
    Display mesh;
    std::vector<P> points;  // of the mesh, in the axes of the drawing
    std::vector<Shape> shape;
    std::vector<double> reach; // see own_reach
};

P normal_at(const Body& b,int face,P near) { return b.shape[std::size_t(face)].normal(*b.g,near); }
bool planar(const Body& b,int face) { return b.shape[std::size_t(face)].kind==0; }

// The triangles of all faces over a grid in the drawing, to find those over a point fast: one row of triangle numbers per cell, in the
// order of the solids, faces and triangles, whatever the number of threads.
class Cover {
public:
    // Faces that are seen edge on cover nothing.
    Cover(const std::vector<Body>& body,P view):body_(body) {
        std::uint32_t total=0;
        for (std::size_t i=0;i<body.size();++i) if (body[i].g) for (auto& f:body[i].mesh.faces) {
            if (f.count==0 || (planar(body[i],f.id) && std::abs(inp(body[i].shape[std::size_t(f.id)].z,view))<=level)) continue;
            spans_.push_back({total,f.first,int(i),f.id});
            total+=f.count;
        }
        if (total==0) return;
        const std::size_t parts=std::min<std::size_t>(std::size_t(std::max(1,wkern::threads::count())),total/4096+1);
        auto each=[&](std::size_t part,auto&& f) { // the triangles of one part, those that are a line in the drawing left out
            const auto from=std::uint32_t(total*std::uint64_t(part)/parts),to=std::uint32_t(total*std::uint64_t(part+1)/parts);
            for (std::size_t s=span(from);s<spans_.size() && spans_[s].begin<to;++s)
                for (std::uint32_t t=std::max(from,spans_[s].begin),end=std::min(to,s+1<spans_.size()?spans_[s+1].begin:total);t<end;++t) {
                    const Flat x=flat_of(spans_[s],t);
                    if (std::abs(cross(minus(x.b,x.a),minus(x.c,x.a)))>=1e-12) f(t,x);
                }
        };
        std::vector<std::size_t> many(parts,0);
        std::vector<std::array<D2,2>> box(parts,{D2{1e300,1e300},D2{-1e300,-1e300}});
        wkern::threads::for_all(parts,[&](std::size_t part) {
            each(part,[&](std::uint32_t,const Flat& x) {
                ++many[part];
                for (std::size_t k=0;k<2;++k) { box[part][0][k]=std::min(box[part][0][k],x.low[k]); box[part][1][k]=std::max(box[part][1][k],x.high[k]); }
            });
        });
        std::size_t used=0;
        D2 high{-1e300,-1e300};
        low_={1e300,1e300};
        for (std::size_t part=0;part<parts;++part) {
            used+=many[part];
            for (std::size_t k=0;k<2;++k) { low_[k]=std::min(low_[k],box[part][0][k]); high[k]=std::max(high[k],box[part][1][k]); }
        }
        if (used==0) return;
        n_=std::clamp(int(std::sqrt(double(used)/2)),1,256);
        for (std::size_t k=0;k<2;++k) step_[k]=std::max((high[k]-low_[k])/n_,1e-9);
        const std::size_t cells=std::size_t(n_)*std::size_t(n_);
        // The cells a triangle passes through; per row of cells only as far as the triangle reaches there, because the long thin triangles
        // of a flat face have large boxes. The margin is well above that of over().
        const double margin=1e-5+1e-6*(step_[0]+step_[1]);
        auto in_cells=[&](const Flat& x,auto&& f) {
            const int x0=cell(x.low[0],0),x1=cell(x.high[0],0),y0=cell(x.low[1],1),y1=cell(x.high[1],1);
            for (int j=y0;j<=y1;++j) {
                int from=x0,to=x1;
                if (x1>x0+1 && y1>y0) {
                    const double lo=low_[1]+j*step_[1]-margin,hi=low_[1]+(j+1)*step_[1]+margin;
                    double left=1e300,right=-1e300;
                    for (auto [p,q]:{std::pair{x.a,x.b},std::pair{x.b,x.c},std::pair{x.c,x.a}}) {
                        if (p[1]>q[1]) std::swap(p,q);
                        if (q[1]<lo || p[1]>hi) continue;
                        const double h=q[1]-p[1];
                        for (double s:{h>0?std::clamp((lo-p[1])/h,0.,1.):0.,h>0?std::clamp((hi-p[1])/h,0.,1.):1.}) {
                            const double z=p[0]+s*(q[0]-p[0]);
                            left=std::min(left,z); right=std::max(right,z);
                        }
                    }
                    if (left<=right) { from=std::max(x0,cell(left-margin,0)); to=std::min(x1,cell(right+margin,0)); }
                }
                for (int i=from;i<=to;++i) f(std::size_t(j)*std::size_t(n_)+std::size_t(i));
            }
        };
        // First how many every part puts in every cell, then each at its own place.
        std::vector<std::vector<std::uint32_t>> place(parts);
        wkern::threads::for_all(parts,[&](std::size_t part) {
            place[part].assign(cells,0);
            each(part,[&](std::uint32_t,const Flat& x) { in_cells(x,[&](std::size_t c) { ++place[part][c]; }); });
        });
        first_.resize(cells+1);
        std::uint32_t at=0;
        for (std::size_t c=0;c<cells;++c) {
            first_[c]=at;
            for (auto& row:place) { const std::uint32_t n=row[c]; row[c]=at; at+=n; }
        }
        first_[cells]=at;
        row_.resize(at);
        wkern::threads::for_all(parts,[&](std::size_t part) {
            each(part,[&](std::uint32_t t,const Flat& x) { in_cells(x,[&](std::size_t c) { row_[place[part][c]++]=t; }); });
        });
    }
    // Calls f(solid, face, height) for every triangle over the point, until it returns true.
    template<class F> bool over(D2 q,F f) const {
        if (row_.empty()) return false;
        const std::size_t c=std::size_t(cell(q[1],1))*std::size_t(n_)+std::size_t(cell(q[0],0));
        for (std::uint32_t i=first_[c];i<first_[c+1];++i) {
            const Span& s=spans_[span(row_[i])];
            const Flat t=flat_of(s,row_[i]);
            if (q[0]<t.low[0]-same || q[0]>t.high[0]+same || q[1]<t.low[1]-same || q[1]>t.high[1]+same) continue;
            const D2 e=minus(t.b,t.a),g=minus(t.c,t.a),d=minus(q,t.a);
            const double det=cross(e,g);
            const double u=cross(d,g)/det,v=cross(e,d)/det;
            if (u<-1e-9 || v<-1e-9 || u+v>1+1e-9) continue;
            if (f(s.solid,s.face,t.z[0]+u*(t.z[1]-t.z[0])+v*(t.z[2]-t.z[0]))) return true;
        }
        return false;
    }
private:
    struct Span { std::uint32_t begin,first; int solid,face; }; // the triangles of a face: from this number on, in the mesh from first on
    struct Flat { D2 a,b,c,low,high; std::array<double,3> z; };
    const std::vector<Body>& body_;
    std::vector<Span> spans_;
    D2 low_{},step_{1,1};
    int n_=1;
    std::vector<std::uint32_t> first_,row_;
    int cell(double x,std::size_t k) const { return std::clamp(int(std::floor((x-low_[k])/step_[k])),0,n_-1); }
    std::size_t span(std::uint32_t t) const {
        return std::size_t(std::upper_bound(spans_.begin(),spans_.end(),t,[](std::uint32_t x,const Span& s) { return x<s.begin; })-spans_.begin())-1;
    }
    Flat flat_of(const Span& s,std::uint32_t t) const {
        const auto& b=body_[std::size_t(s.solid)];
        const std::uint32_t* k=&b.mesh.triangles[3*std::size_t(s.first+t-s.begin)];
        const P &p=b.points[k[0]],&q=b.points[k[1]],&r=b.points[k[2]];
        return {flat(p),flat(q),flat(r),{std::min({p.x,q.x,r.x}),std::min({p.y,q.y,r.y})},{std::max({p.x,q.x,r.x}),std::max({p.y,q.y,r.y})},{p.z,q.z,r.z}};
    }
};

// How far above a point of a curved face another part of that same face must be to count as in front of it: the ray from a point of the
// surface meets the mesh at once, chord / sin(a) further, and the face itself at 2 r sin(a); sqrt(2 r chord) lies between the two
// for every angle a.
double own_reach(const Body& b,const Display::Face& f) {
    double r=b.g->fields[std::size_t(f.id)].radius;
    if (!(r>0)) {
        P lo{1e300,1e300,1e300},hi{-1e300,-1e300,-1e300};
        for (std::uint32_t i=3*f.first;i<3*(f.first+f.count);++i) {
            const P q=b.points[b.mesh.triangles[i]];
            lo={std::min(lo.x,q.x),std::min(lo.y,q.y),std::min(lo.z,q.z)};
            hi={std::max(hi.x,q.x),std::max(hi.y,q.y),std::max(hi.z,q.z)};
        }
        r=length(min(hi,lo))/2;
    }
    return std::sqrt(2*r*chord);
}

// Does the solid itself lie in front of a point of its edge at once? Tangent along the edge, the outward normals of the face with
// the edge forward and of the other face.
bool covered_by_own_edge(P tangent,P n1,P n2,P view) {
    const P into=uitp(n2,mul(tangent,-1));       // from the edge into the second face
    const bool convex=inp(n1,into)<0;
    const bool in1=inp(n1,view)<-level,in2=inp(n2,view)<-level;
    return convex?in1 && in2:in1 || in2;
}

// How far the points of a curve of this size may lie beside the line or circle that it is drawn as.
double loose(double size) { return 1e-7*std::max(1.,size); }

// A circle seen along its axis stays a circle: three points give it, the others confirm it.
void find_circle(Candidate& c) {
    const std::size_t n=c.p.size();
    if (n<(c.curve?3u:4u)) return;
    const double third=double(n-1)/3;
    const D2 p0=flat(c.p[0]),x=minus(flat(c.at(c.curve?third:std::floor(third))),p0),y=minus(flat(c.at(c.curve?2*third:std::floor(2*third))),p0);
    const double det=2*cross(x,y);
    if (!(std::abs(det)>1e-12)) return;
    const D2 m{(dot(x,x)*y[1]-dot(y,y)*x[1])/det,(dot(y,y)*x[0]-dot(x,x)*y[0])/det};
    const double r=size(m),off=loose(std::max(size(x),size(y)));
    for (std::size_t i=0;i<n;++i) for (double s:{double(i),double(i)+.5}) if (c.curve || s==double(i)) {
        const D2 q=minus(flat(c.at(s)),p0);
        // The distance to the center less r, without their difference: for a huge circle that rounds to nothing.
        if (std::abs(dot(q,q)-2*dot(q,m))>off*(size(minus(q,m))+r)) return;
    }
    c.radius=r;
    c.center={p0[0]+m[0],p0[1]+m[1]};
}

// A curve that projects onto a straight line, as pieces that each run one way. False: it does not project so.
bool edge_on(const Candidate& c,std::vector<Candidate>& out) {
    const double top=double(c.p.size()-1);
    D2 d{};
    for (auto& q:c.p) if (const D2 e=minus(flat(q),flat(c.p[0]));size(e)>size(d)) d=e;
    const double l=size(d);
    if (l<=same) return true; // seen end on
    d={d[0]/l,d[1]/l};
    for (double x=0;x<=top;x+=.5) if (std::abs(cross(d,minus(flat(c.at(x)),flat(c.p[0]))))>loose(l)) return false;
    auto along=[&](double x) { return dot(d,flat(c.at(x))); };
    std::vector<double> turn{0};
    for (std::size_t i=1;i+1<c.p.size();++i) {
        const double x=double(i),a=along(x-1),b=along(x),e=along(x+1);
        if ((b-a)*(e-b)>0) continue;
        const double sign=b>=a && b>=e?1:-1,g=.6180339887498949;
        double lo=x-1,hi=x+1;
        for (int k=0;k<80;++k) { const double u=hi-g*(hi-lo),v=lo+g*(hi-lo); if (sign*along(u)>=sign*along(v)) hi=v; else lo=u; }
        // A sample on the turn itself is the turn: the search is good to the square root of the rounding only.
        const double m=(lo+hi)/2;
        turn.push_back(sign*along(x)>=sign*along(m)-1e-12*l?x:m);
    }
    turn.push_back(top);
    for (std::size_t k=1;k<turn.size();++k) {
        Candidate x=c;
        x.p.clear(); x.t.clear(); x.straight=true;
        auto add=[&](double s) {
            x.p.push_back(c.at(s));
            if (!c.curve) return;
            const std::size_t i=std::min(std::size_t(s),c.t.size()-2);
            x.t.push_back(c.t[i]+(c.t[i+1]-c.t[i])*(s-double(i)));
        };
        add(turn[k-1]);
        for (double s=std::floor(turn[k-1])+1;s<turn[k];++s) add(s);
        add(turn[k]);
        out.push_back(std::move(x));
    }
    return true;
}

// Is the normal of the face square to the view direction all along the edge? Then an outline of the face runs along it.
bool runs_level(const Frame& w,const Body& b,int face,const nurbs::Curve& k) {
    for (double t:{.03,.27,.5,.71,.94}) if (std::abs(inp(normal_at(b,face,cp(k(t))),w.v))>1e-7) return false;
    return true;
}

// An edge of a face that an outline runs along.
struct LevelEdge {
    int id;
    const nurbs::Curve* curve;
    std::vector<nurbs::P> row;
    std::vector<double> at;
    bool passes(P q,double tolerance) const {
        auto far=[&](double t) { return length(min(cp((*curve)(t)),q)); };
        std::size_t best=0;
        double least=1e300;
        for (std::size_t i=0;i<row.size();++i) if (const double l=length(min(cp(row[i]),q));l<least) { least=l; best=i; }
        double a=at[best>0?best-1:0],b=at[std::min(best+1,at.size()-1)];
        const double g=.6180339887498949;
        for (int k=0;k<60 && least>tolerance && b-a>1e-12;++k) {
            const double x=b-g*(b-a),y=a+g*(b-a),fx=far(x),fy=far(y);
            least=std::min({least,fx,fy});
            (fx<fy?b:a)=fx<fy?y:x;
        }
        return least<=tolerance;
    }
};

// The outlines of a curved face: where its normal is square to the view direction. On the mesh between the corners where the sign
// changes, then on the surface itself. An outline along an edge of the face is left to that edge (see edges).
void outlines(const Frame& w,const Body& b,const Display::Face& f,int solid,std::vector<Candidate>& out) {
    const auto& m=b.mesh;
    using Corner=std::array<float,3>;
    std::map<Corner,std::vector<int>> along; // the corners on edges an outline runs along
    std::vector<LevelEdge> level_edges;      // those edges, for a whole patch: its mesh has corners of its own there
    const bool whole=b.g->fields[std::size_t(f.id)].complete;
    // The pieces of the other edges, with their parameters on the curve: an outline ends on the edge itself, not on its chord.
    struct Piece { const nurbs::Curve* k; double a,b; };
    std::map<std::pair<Corner,Corner>,Piece> border;
    for (auto& e:m.edges) if (e.face_a==f.id || e.face_b==f.id) {
        const auto& k=b.g->edges[std::size_t(e.id)].curve;
        auto corner=[&](std::size_t i) { return Corner{e.points[3*i],e.points[3*i+1],e.points[3*i+2]}; };
        const std::size_t n=e.points.size()/3;
        if (runs_level(w,b,f.id,k)) {
            if (whole) { LevelEdge l{e.id,&k,{},{}}; l.row=sample_mesh(k,chord,&l.at); level_edges.push_back(std::move(l)); }
            else for (std::size_t i=0;i<n;++i) along[corner(i)].push_back(e.id);
            continue;
        }
        std::vector<double> at;
        sample_mesh(k,chord,&at);
        if (at.size()==n) for (std::size_t i=0;i+1<n;++i) {
            border[{corner(i),corner(i+1)}]={&k,at[i],at[i+1]};
            border[{corner(i+1),corner(i)}]={&k,at[i+1],at[i]};
        }
    }
    auto corner=[&](std::uint32_t i) { return Corner{m.points[3*i],m.points[3*i+1],m.points[3*i+2]}; };
    auto point=[&](std::uint32_t i) { return P{m.points[3*i],m.points[3*i+1],m.points[3*i+2]}; };
    if (f.count==0) return;
    // Per corner how far the face looks towards the viewer there; the corners of a face stand together in the mesh.
    const auto own=std::minmax_element(m.triangles.begin()+std::ptrdiff_t(3*f.first),m.triangles.begin()+std::ptrdiff_t(3*(f.first+f.count)));
    const std::uint32_t lowest=*own.first;
    std::vector<double> values(*own.second-lowest+1);
    for (std::size_t i=0;i<values.size();++i) values[i]=inp(normal_at(b,f.id,point(lowest+std::uint32_t(i))),w.v);
    auto value=[&](std::uint32_t i) { return values[i-lowest]; };
    auto front=[&](std::uint32_t i) { return value(i)>=-1e-6; };
    using Key=std::pair<std::uint32_t,std::uint32_t>;
    std::map<Key,std::vector<Key>> next;
    std::map<Key,P> place;
    std::map<Key,std::vector<int>> on_edge;
    auto on=[&](std::uint32_t i,std::uint32_t j) {
        const Key k=std::minmax(i,j);
        if (!place.count(k)) {
            // Regula falsi on the normal of the surface, between the corners of the mesh.
            const P p=point(k.first),q=point(k.second);
            const auto rim=border.find({corner(k.first),corner(k.second)});
            auto spot=[&](double s) {
                if (rim==border.end()) return plus(p,mul(min(q,p),s));
                const auto& x=rim->second;
                return cp((*x.k)(x.a+(x.b-x.a)*s));
            };
            auto g=[&](double s) { return inp(normal_at(b,f.id,spot(s)),w.v); };
            double lo=0,hi=1,gl=value(k.first),gh=value(k.second),s=0;
            if (std::min(std::abs(gl),std::abs(gh))<=2e-6) {
                const std::uint32_t c=std::abs(gl)<std::abs(gh)?k.first:k.second;
                s=c==k.first?0:1;
                if (auto it=along.find(corner(c));it!=along.end()) on_edge[k]=it->second;
                for (auto& l:level_edges) if (l.passes(point(c),1e-5+1e-6*length(point(c)))) on_edge[k].push_back(l.id); // floats
            }
            else for (int it=0;it<60;++it) {
                s=lo+(hi-lo)*std::clamp(gl/(gl-gh),.02,.98);
                const double x=g(s);
                if (std::abs(x)<1e-14 || hi-lo<1e-14) break;
                if ((x<0)==(gl<0)) { lo=s; gl=x; } else { hi=s; gh=x; }
            }
            place[k]=rim!=border.end()?spot(s):b.shape[std::size_t(f.id)].foot(*b.g,spot(s));
        }
        return k;
    };
    auto meet=[&](int e,int g) {
        const auto &x=b.g->edges[std::size_t(e)],&y=b.g->edges[std::size_t(g)];
        return x.a==y.a || x.a==y.b || x.b==y.a || x.b==y.b;
    };
    for (std::uint32_t t=f.first;t<f.first+f.count;++t) {
        const std::uint32_t c[3]={m.triangles[3*t],m.triangles[3*t+1],m.triangles[3*t+2]};
        std::vector<Key> at;
        for (int i=0;i<3;++i) if (front(c[i])!=front(c[(i+1)%3])) at.push_back(on(c[i],c[(i+1)%3]));
        if (at.size()!=2) continue;
        bool edge=false; // along one edge, or round the corner from one to the next
        for (int e:on_edge[at[0]]) for (int g:on_edge[at[1]]) edge=edge || e==g || meet(e,g);
        if (!edge) { next[at[0]].push_back(at[1]); next[at[1]].push_back(at[0]); }
    }
    while (!next.empty()) {
        auto begin=next.begin();
        for (auto it=next.begin();it!=next.end();++it) if (it->second.size()==1) { begin=it; break; }
        std::vector<P> row{place[begin->first]};
        Key now=begin->first;
        for (;;) {
            auto it=next.find(now);
            if (it==next.end() || it->second.empty()) break;
            const Key to=it->second.back();
            it->second.pop_back();
            if (it->second.empty()) next.erase(it);
            auto back=next.find(to);
            if (back!=next.end()) {
                auto& l=back->second;
                l.erase(std::find(l.begin(),l.end(),now));
                if (l.empty()) next.erase(back);
            }
            now=to;
            if (length(min(place[now],row.back()))>same) row.push_back(place[now]);
        }
        if (row.size()<2) continue;
        // On a cylinder and a cone the outline is a straight line.
        bool straight=true;
        const P a=row.front(),d=min(row.back(),a);
        const double l=length(d);
        for (auto& q:row) straight=straight && l>0 && length(uitp(min(q,a),d))<=1e-5*l;
        if (straight) row={row.front(),row.back()};
        Candidate c;
        c.solid=solid; c.id=f.id; c.source=ViewLine::outline; c.straight=straight; c.face={f.id,f.id};
        for (auto& q:row) c.p.push_back(w.at(q));
        if (!straight) {
            if (edge_on(c,out)) continue;
            find_circle(c);
        }
        out.push_back(std::move(c));
    }
}

void edges(const Frame& w,const Body& b,int solid,const View& view,const std::vector<char>& cut,std::vector<Candidate>& out) {
    const double limit=dmath::cos(view.crease*wkern::pi_d/180);
    for (auto& e:b.mesh.edges) {
        const int fa=e.face_a,fb=e.face_b;
        if (fa<0 || fb<0) continue;
        const auto& k=b.g->edges[std::size_t(e.id)].curve;
        const P middle=cp(k(.5));
        // Faces that run on into each other (or one face at its seam) have a line there only as an outline.
        const bool runs_on=fa==fb || inp(normal_at(b,fa,middle),normal_at(b,fb,middle))>limit;
        const bool soft=runs_on && !runs_level(w,b,fa,k) && !runs_level(w,b,fb,k);
        if (soft && (!view.areas || fa==fb)) continue;
        Candidate c;
        c.soft=soft;
        c.solid=solid; c.id=e.id; c.face={fa,fb};
        c.source=cut[std::size_t(fa)] || cut[std::size_t(fb)]?ViewLine::section:runs_on && !soft?ViewLine::outline:ViewLine::edge;
        std::vector<double> at;
        const auto row=sample_mesh(k,chord,&at);
        for (auto& q:row) c.p.push_back(w.at(cp(q)));
        c.straight=row.size()==2;
        if (!c.straight) {
            c.curve=[k,w](double t) { return w.at(cp(k(t))); };
            c.t=std::move(at);
            if (edge_on(c,out)) continue;
            find_circle(c);
        }
        out.push_back(std::move(c));
    }
}

// Where two lines cross in the projection, and the ends of the one on the other: cut(on b, place on that line).
template<class F> void crossings(const Candidate& a,const Candidate& b,F cut) {
    if (a.low[0]>b.high[0]+same || b.low[0]>a.high[0]+same || a.low[1]>b.high[1]+same || b.low[1]>a.high[1]+same) return;
    auto end_on=[&](bool on_b,D2 q) {
        const Candidate& c=on_b?b:a;
        if (q[0]<c.low[0]-same || q[0]>c.high[0]+same || q[1]<c.low[1]-same || q[1]>c.high[1]+same) return;
        for (std::size_t i=0;i+1<c.p.size();++i) {
            const D2 s=flat(c.p[i]),d=minus(flat(c.p[i+1]),s);
            const double l=dot(d,d),f=l>0?std::clamp(dot(minus(q,s),d)/l,0.,1.):0;
            if (size(minus(q,{s[0]+f*d[0],s[1]+f*d[1]}))>(c.straight?same:2*chord)) continue;
            const double x=c.nearest(i,q);
            if (size(minus(flat(c.at(x)),q))<=same) cut(on_b,x);
        }
    };
    end_on(false,flat(b.p.front())); end_on(false,flat(b.p.back()));
    end_on(true,flat(a.p.front())); end_on(true,flat(a.p.back()));
    // Two arcs of one circle, such as both ends of a hole seen along its axis, share a stretch; only their samples cross.
    if (a.radius>0 && b.radius>0 && std::abs(a.radius-b.radius)<=same && size(minus(a.center,b.center))<=same) return;
    for (std::size_t i=0;i+1<a.p.size();++i) {
        const D2 p=flat(a.p[i]),d=minus(flat(a.p[i+1]),p);
        const D2 lo{std::min(p[0],p[0]+d[0])-same,std::min(p[1],p[1]+d[1])-same},hi{std::max(p[0],p[0]+d[0])+same,std::max(p[1],p[1]+d[1])+same};
        if (lo[0]>b.high[0] || lo[1]>b.high[1] || hi[0]<b.low[0] || hi[1]<b.low[1]) continue;
        for (std::size_t j=0;j+1<b.p.size();++j) {
            const D2 q=flat(b.p[j]),e=minus(flat(b.p[j+1]),q);
            const double det=cross(d,e);
            if (std::abs(det)<=1e-12*size(d)*size(e)) continue;
            const D2 r=minus(q,p);
            double s=cross(r,e)/det,t=cross(r,d)/det;
            if (s<-1e-9 || s>1+1e-9 || t<-1e-9 || t>1+1e-9) continue;
            // Newton on the curves themselves, from the crossing of their chords.
            double x=double(i)+s,y=double(j)+t;
            if (a.straight && b.straight) { // on both lines in the projection: only the places on the curves are still to find
                const D2 z{p[0]+s*d[0],p[1]+s*d[1]};
                x=a.nearest(i,z); y=b.nearest(j,z);
            } else if (a.curve || b.curve) for (int it=0;it<6;++it) {
                const double h=1e-5;
                auto slope=[&](const Candidate& c,double z) {
                    const double top=double(c.p.size()-1),z0=std::max(z-h,0.),z1=std::min(z+h,top);
                    const D2 v=minus(flat(c.at(z1)),flat(c.at(z0)));
                    return D2{v[0]/(z1-z0),v[1]/(z1-z0)};
                };
                const D2 g=minus(flat(b.at(y)),flat(a.at(x))),da=slope(a,x),db=slope(b,y);
                const double n=cross(da,db);
                if (!(std::abs(n)>1e-12*size(da)*size(db))) break; // also when one of them stands still
                const double dx=cross(g,db)/n,dy=cross(g,da)/n;
                if (std::abs(dx)>1 || std::abs(dy)>1) break;
                x=std::clamp(x+dx,0.,double(a.p.size()-1)); y=std::clamp(y+dy,0.,double(b.p.size()-1));
                if (std::abs(dx)+std::abs(dy)<1e-12) break;
            }
            cut(false,x);
            cut(true,y);
        }
    }
}

// The pieces of a line on its carrier that are already taken, as intervals.
struct Taken {
    std::vector<D2> v;
    // What of [a, b] is still free; it is taken from now on.
    std::vector<D2> take(double a,double b,double tol) {
        std::vector<D2> free{{a,b}};
        for (auto& x:v) {
            std::vector<D2> rest;
            for (auto& f:free) {
                if (x[1]<=f[0]+tol || x[0]>=f[1]-tol) { rest.push_back(f); continue; }
                if (x[0]>f[0]+tol) rest.push_back({f[0],x[0]});
                if (x[1]<f[1]-tol) rest.push_back({x[1],f[1]});
            }
            free=std::move(rest);
        }
        v.insert(v.end(),free.begin(),free.end());
        return free;
    }
};
} // namespace

Drawing drawing(const std::vector<Solid>& solids,const View& view) {
    const P r=unit(view.right,"view"),v=unit(uitp(r,view.up),"view");
    const Frame w{view.origin,r,uitp(v,r),v};
    return capture("view",[&]{
        std::vector<Solid> seen(solids);
        if (view.section) for (auto& s:seen) if (!s.empty()) {
            const Box b=bounds(s,w.r,w.u,w.v);
            const double z=inp(w.o,w.v);
            if (b.high.z>z+same) s=b.low.z>=z-same?Solid():cut_with_plane(s,w.o,w.v).second;
        }
        std::vector<Body> body(seen.size());
        std::vector<std::vector<char>> cut(seen.size());
        // One after the other: two of the solids may share their state, which keeps the last mesh.
        for (std::size_t i=0;i<seen.size();++i) if (!seen[i].empty()) { body[i].g=&shape(seen[i],"view"); body[i].mesh=seen[i].display(chord); }
        wkern::threads::for_all(body.size(),[&](std::size_t i) {
            auto& b=body[i];
            if (!b.g) return;
            const std::size_t n=b.g->fields.size();
            b.shape.resize(n); b.reach.resize(n); cut[i].resize(n);
            for (std::size_t k=0;k<b.mesh.points.size();k+=3) b.points.push_back(w.at({b.mesh.points[k],b.mesh.points[k+1],b.mesh.points[k+2]}));
            for (auto& f:b.mesh.faces) {
                const auto k=std::size_t(f.id);
                b.shape[k]=Shape(b.g->fields[k],f.id,f.inner,*b.g);
                if (!planar(b,f.id)) b.reach[k]=own_reach(b,f);
                cut[i][k]=view.section && planar(b,f.id) && inp(b.shape[k].z,w.v)>1-1e-12 && std::abs(w.at(f.inner).z)<=1e-7;
            }
        });

        std::vector<Candidate> lines;
        struct Source { std::size_t solid; const Display::Face* face; }; // the edges of a solid, or the outlines of one of its faces
        std::vector<Source> sources;
        for (std::size_t i=0;i<body.size();++i) if (body[i].g) {
            sources.push_back({i,nullptr});
            for (auto& f:body[i].mesh.faces) if (!planar(body[i],f.id)) sources.push_back({i,&f});
        }
        std::vector<std::vector<Candidate>> per(sources.size());
        wkern::threads::for_all(sources.size(),[&](std::size_t k) {
            const auto [i,face]=sources[k];
            if (face) outlines(w,body[i],*face,int(i),per[k]);
            else edges(w,body[i],int(i),view,cut[i],per[k]);
        });
        for (auto& x:per) for (auto& c:x) {
            c.bound();
            if (std::max(c.high[0]-c.low[0],c.high[1]-c.low[1])>same) lines.push_back(std::move(c)); // the rest is seen end on
        }
        // Only lines whose spans in x overlap can cross.
        std::vector<std::size_t> row(lines.size());
        std::iota(row.begin(),row.end(),std::size_t(0));
        std::stable_sort(row.begin(),row.end(),[&](std::size_t a,std::size_t b) { return lines[a].low[0]<lines[b].low[0]; });
        constexpr std::size_t block=16;
        std::vector<std::vector<std::pair<std::size_t,double>>> cuts((row.size()+block-1)/block);
        wkern::threads::for_all(cuts.size(),[&](std::size_t k) {
            for (std::size_t i=k*block;i<std::min(row.size(),(k+1)*block);++i)
                for (std::size_t j=i+1;j<row.size() && lines[row[j]].low[0]<=lines[row[i]].high[0]+same;++j) {
                    const std::size_t a=std::min(row[i],row[j]),b=std::max(row[i],row[j]);
                    crossings(lines[a],lines[b],[&](bool on_b,double x) { cuts[k].push_back({on_b?b:a,x}); });
                }
        });
        for (auto& l:cuts) for (auto& [i,x]:l) lines[i].cuts.push_back(x);

        const Cover cover(body,w.v);

        // The pieces between the cuts, each visible or hidden.
        struct Piece { double a,b; bool visible; };
        std::vector<std::vector<Piece>> pieces(lines.size());
        std::vector<std::vector<D2>> borders(lines.size()); // the visible ones, each from cut to cut
        wkern::threads::for_all(lines.size(),[&](std::size_t i) {
            auto& c=lines[i];
            const auto& b=body[std::size_t(c.solid)];
            const double end=double(c.p.size()-1);
            std::sort(c.cuts.begin(),c.cuts.end());
            std::vector<double> at{0};
            for (double s:c.cuts) if (s>at.back() && size(minus(flat(c.at(s)),flat(c.at(at.back()))))>same) at.push_back(s);
            if (at.size()>1 && size(minus(flat(c.at(end)),flat(c.at(at.back()))))<=same) at.back()=end;
            else at.push_back(end);
            for (std::size_t k=1;k<at.size();++k) {
                const double from=at[k-1],s=at[k],m=(from+s)/2;
                const P q=c.at(m);
                bool hidden=false,only_itself=true;
                if (c.source!=ViewLine::outline) {
                    const P t=min(c.at(m+1e-4),c.at(m-1e-4)); // a fixed step: the piece itself may be too short for a direction
                    const P world=plus(w.o,plus(plus(mul(w.r,q.x),mul(w.u,q.y)),mul(w.v,q.z)));
                    hidden=covered_by_own_edge(t,w.turned(normal_at(b,c.face[0],world)),w.turned(normal_at(b,c.face[1],world)),{0,0,1});
                }
                if (!hidden) cover.over(flat(q),[&](int solid,int face,double z) {
                    double clearance=chord;
                    if (solid==c.solid && (face==c.face[0] || face==c.face[1])) {
                        if (planar(b,face)) return false;
                        clearance=b.reach[std::size_t(face)];
                    }
                    if (z<=q.z+clearance) return false;
                    hidden=true; only_itself=only_itself && solid==c.solid;
                    return c.source!=ViewLine::outline || !only_itself;
                });
                if (hidden && c.source==ViewLine::outline && only_itself && !view.inner_outlines) continue;
                if (view.areas && !hidden) borders[i].push_back({from,s});
                auto& l=pieces[i];
                if (!l.empty() && l.back().visible==!hidden && l.back().b==from) l.back().b=s;
                else l.push_back({from,s,!hidden});
            }
        });

        // Every place of the drawing once, the visible lines first.
        Drawing out;
        std::map<std::array<long long,3>,Taken> straight,round;
        auto taken=[](std::map<std::array<long long,3>,Taken>& m,std::array<double,3> k) -> Taken& {
            std::array<long long,3> key{};
            for (std::size_t i=0;i<3;++i) key[i]=std::llround(k[i]*1e5);
            // A carrier close to the border between two cells of the grid: look at the neighbors first.
            for (long long x=-1;x<=1;++x) for (long long y=-1;y<=1;++y) for (long long z=-1;z<=1;++z)
                if (auto it=m.find({key[0]+x,key[1]+y,key[2]+z});it!=m.end()) return it->second;
            return m[key];
        };
        for (bool visible:{true,false}) for (std::size_t i=0;i<lines.size();++i) for (auto& s:pieces[i]) {
            if (s.visible!=visible || lines[i].soft) continue;
            const auto& c=lines[i];
            ViewLine l;
            l.visible=visible; l.solid=c.solid; l.id=c.id; l.source=c.source;
            const D2 a=flat(c.at(s.a)),b=flat(c.at(s.b));
            if (c.straight) {
                D2 d=minus(b,a);
                const double len=size(d);
                if (len<=same) continue;
                d={d[0]/len,d[1]/len};
                const bool flip=d[0]<-1e-9 || (std::abs(d[0])<=1e-9 && d[1]<0);
                if (flip) d={-d[0],-d[1]};
                auto& t=taken(straight,{d[0]*1000,d[1]*1000,cross(d,a)});
                for (auto& f:t.take(std::min(dot(d,a),dot(d,b)),std::max(dot(d,a),dot(d,b)),same)) {
                    const double off=cross(d,a),x0=flip?f[1]:f[0],x1=flip?f[0]:f[1];
                    auto on=[&](double x) { // the end of the piece itself where it was not shortened
                        for (auto& e:{a,b}) if (std::abs(dot(d,e)-x)<=same) return e;
                        return D2{d[0]*x-d[1]*off,d[1]*x+d[0]*off};
                    };
                    l.kind=ViewLine::line; l.points={on(x0),on(x1)};
                    out.lines.push_back(l);
                }
            } else if (c.radius>0) {
                const double turn=2*wkern::pi_d;
                auto angle=[&](double x) { const D2 q=minus(flat(c.at(x)),c.center); return dmath::atan2(q[1],q[0]); };
                double sweep=0,last=angle(s.a);
                const int n=std::max(4,int(std::ceil(s.b-s.a)));
                for (int k=1;k<=n;++k) { const double x=angle(s.a+(s.b-s.a)*k/n); sweep+=std::remainder(x-last,turn); last=x; }
                double a0=angle(s.a),a1=a0+sweep;
                if (a1<a0) std::swap(a0,a1);
                const double shift=std::floor(a0/turn)*turn;
                a0-=shift; a1-=shift;
                auto& t=taken(round,{c.center[0],c.center[1],c.radius});
                const double tol=same/c.radius;
                std::vector<D2> part{{a0,std::min(a1,turn)}};
                if (a1>turn+tol) part.push_back({0,a1-turn});
                for (auto& x:part) for (auto& f:t.take(x[0],x[1],tol)) {
                    l.kind=ViewLine::arc; l.center=c.center; l.radius=c.radius;
                    l.begin=f[0]; l.end=f[1];
                    l.points={{c.center[0]+c.radius*dmath::cos(f[0]),c.center[1]+c.radius*dmath::sin(f[0])},
                              {c.center[0]+c.radius*dmath::cos(f[1]),c.center[1]+c.radius*dmath::sin(f[1])}};
                    out.lines.push_back(l);
                }
            } else {
                l.kind=ViewLine::polyline;
                l.points.push_back(a);
                for (double x=std::floor(s.a)+1;x<s.b;++x) l.points.push_back(flat(c.at(x)));
                l.points.push_back(b);
                out.lines.push_back(l);
            }
        }
        if (view.areas) {
            std::vector<std::vector<D2>> border;
            for (std::size_t i=0;i<lines.size();++i) for (auto& s:borders[i]) {
                const auto& c=lines[i];
                std::vector<D2> l{flat(c.at(s[0]))};
                if (!c.straight) for (double x=std::floor(s[0])+1;x<s[1];++x) l.push_back(flat(c.at(x)));
                l.push_back(flat(c.at(s[1])));
                border.push_back(std::move(l));
            }
            for (auto& a:areas::enclosed(std::move(border),10*same)) {
                int solid=-1,face=-1;
                double z=0;
                cover.over(a.inside,[&](int s,int f,double h) { if (solid<0 || h>z) { solid=s; face=f; z=h; } return false; });
                if (solid<0) continue; // a gap between the solids
                const P world=plus(w.o,plus(plus(mul(w.r,a.inside[0]),mul(w.u,a.inside[1])),mul(w.v,z)));
                out.areas.push_back({solid,face,normal_at(body[std::size_t(solid)],face,world),std::move(a.loops)});
            }
        }
        for (std::size_t i=0;i<body.size();++i) if (body[i].g) for (std::size_t f=0;f<cut[i].size();++f) if (cut[i][f]) {
            CutFace x{int(i),int(f),{}};
            for (auto& loop:body[i].g->fields[f].loops) {
                std::vector<D2> ring;
                for (int id:loop) {
                    auto q=sample_mesh(body[i].g->edges[std::size_t(std::abs(id)-1)].curve,chord);
                    if (id<0) std::reverse(q.begin(),q.end());
                    for (std::size_t k=0;k+1<q.size();++k) ring.push_back(flat(w.at(cp(q[k]))));
                }
                x.loops.push_back(std::move(ring));
            }
            out.cuts.push_back(std::move(x));
        }
        return out;
    });
}

} // namespace concrete
