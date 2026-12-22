// Straight translation of a solid. For a through cut all sections along the sliding direction are the same inside the
// workpiece. Otherwise the visible parts of the start and end position join the track of the characteristic curves.
#include "sweep/sweep_body.h"
#include "sweep/swept_axis_shape.h"
#include "sweep/swept_exact_region.h"
#include "exact/orientation.h"
#include "core/libm.h"
#include "core/instr.h"

namespace wkern::body_sweep {
namespace {
using Points=std::vector<V3>;
using Holes=std::array<std::vector<Loop>,6>;

// A half space n.x <= d with, on a convex polyhedron, the cycle of its corners counterclockwise from outside.
struct SupportFace {
    V3 n;
    double d;
    int side=-1;
    std::vector<int> loop;
};

// The faces of the box have numbers 2k (lo) and 2k+1 (hi).
std::vector<SupportFace> box_sides(const Box& b) {
    std::vector<SupportFace> v;
    for (int k=0;k<3;++k) {
        const double o=dot(b.o,b.e[k]);
        const int a=1<<k,i=1<<((k+1)%3),j=1<<((k+2)%3);
        v.push_back({-1*b.e[k],-o-b.lo[k],2*k,{0,j,j|i,i}});
        v.push_back({b.e[k],o+b.hi[k],2*k+1,{a,a|i,a|i|j,a|j}});
    }
    return v;
}

Points corners(const Points& p,const SupportFace& f) {
    Points q;
    for (int i:f.loop) q.push_back(p[i]);
    return q;
}

void block(Shell& s,const Box& b,const Holes& holes) {
    const auto h=b.angles();
    for (auto& f:box_sides(b)) s.face(poly(corners(h,f)),holes[f.side]);
}

Curve arc(V3 c,V3 x,V3 y,double a,double b) {
    return [=](double t){
        const auto h=dmath::sincos(a+t*(b-a));
        return c+h.c*x+h.s*y;
    };
}

void strip(Shell& s,Curve from,Curve until,Surface d,bool times=false) {
    s.piece([=](double u,double v){return (1-v)*from(u)+v*until(u);},d,times);
}

// Intersection of the sweep with a prism with generatrices along d. The planar boolean also keeps the intersection
// points of all arcs algebraically exact.
void through(Shell& s,const Recipe& r,const Tool& g,V3 x,V3 y,double lo,double hi) {
    const V3 n=unit(r.motion.d);
    auto face_point=[&](V3 p){return V2{dot(x,p),dot(y,p)};};
    double range=1;
    for (V3 e:{x,y,-1*x,-1*y}) range=std::max(range,g.support(e));
    const Json& w=*r.workpiece;
    std::vector<V2> p;
    if (is_kind(w,"cuboid")) {
        for (auto v:read_box(w).angles()) {
            p.push_back(face_point(v));
            range=std::max(range,norm(v));
        }
    } else range=std::max(range,norm(w[1].v3())+w[3].num());
    FaceBuild b{dmath::exp2(std::ceil(dmath::log2(2*range)))};
    std::vector<vx::Region> shapes{p.empty()?b.disk(face_point(w[1].v3()),w[3].num()):b.polygon(hull2(p))};
    for (auto& dl:g.parts) shapes.push_back(shadow(b,dl,n,x,y));
    std::vector<int> ops(shapes.size(),2);
    ops[0]=0;
    auto q=vx::normal(vx::csg(shapes,ops));
    auto point=[=](const vx::Pt& v){return (vx::dbl(v.r)-b.U0)*x+vx::dbl(v.t)*y;};
    Loop begin,end;
    std::vector<Loop> holes0,holes1;
    for (auto& cy:q) {
        Loop l,h;
        auto wall=[&](Curve f,Surface d){
            auto a=[=](double u){return f(u)+lo*n;};
            auto z=[=](double u){return f(u)+hi*n;};
            strip(s,a,z,d);
            l.push_back(a); h.push_back(z);
        };
        for (auto& part:cy) {
            V3 a=point(part.p),z=point(part.q);
            if (!part.arc) {wall(line(a,z),flat()); continue;}
            V3 c=point(part.c), u=a-c, v=cross(n,u);
            double angle=dmath::atan2(dot(z-c,v),dot(z-c,u));
            if (part.ccw && angle<=0) angle+=2*PI;
            if (!part.ccw && angle>=0) angle-=2*PI;
            int m=int(std::ceil(instr::abs(angle)/PI));
            for (int i=0;i<m;++i)
                wall(arc(c,u,v,angle*i/m,angle*(i+1)/m),cylinder(c,n,norm(u)));
        }
        // One outer loop, possibly several holes. Use the winding of the boundary including the curvature on every
        // piece.
        double rotate=0;
        for (size_t i=0;i<l.size();++i) {
            const auto& f=l[i]; const auto& t=l[(i+1)%l.size()];
            V3 prev=f(.01)-f(0);
            for (int j=1;j<=100;++j) {
                V3 next=j==100?t(.01)-t(0):f(.01*(j+1))-f(.01*j);
                rotate+=dmath::atan2(dot(cross(prev,next),n),dot(prev,next));
                prev=next;
            }
        }
        if (rotate<0) {holes0.push_back(around(l)); holes1.push_back(h);}
        else {
            if (!begin.empty()) refuse("through cut with several separate prism parts");
            begin=around(l); end=h;
        }
    }
    if (begin.empty()) refuse("through cut without remaining material");
    s.face(begin,holes0);
    s.face(end,holes1);
}

// Rotate the normal around the edge along the short great-circle arc.
V3 slerp(V3 a,V3 b,double t) {
    const double angle=dmath::atan2(norm(cross(a,b)),dot(a,b));
    if (angle<1e-12) return a;
    if (PI-angle<1e-10) refuse("fillet around a sharp fold");
    return (1/dmath::sin(angle))*(dmath::sin((1-t)*angle)*a+dmath::sin(t*angle)*b);
}

// The corners of the polyhedron of half spaces w, and per half space its cycle of corners (none without a face).
Points corners(std::vector<SupportFace>& w,double tol) {
    std::vector<std::array<double,4>> v;
    for (auto& f:w) v.push_back({f.n[0],f.n[1],f.n[2],f.d});
    const Points h=dv::Polyhedron(v).hp;
    if (tol==0) for (auto& p:h) tol=std::max(tol,1e-9*norm(p));
    for (auto& f:w) {
        V3 m{},x,y;
        f.loop.clear();
        for (size_t i=0;i<h.size();++i) if (instr::abs(dot(h[i],f.n)-f.d)<tol) {
            m=m+h[i]; f.loop.push_back(int(i));
        }
        if (f.loop.size()<3) {f.loop.clear(); continue;}
        m=(1./f.loop.size())*m;
        base_perpendicular(f.n,x,y);
        auto angle=[&](int i){return dmath::atan2(dot(h[i]-m,y),dot(h[i]-m,x));};
        std::stable_sort(f.loop.begin(),f.loop.end(),[&](int i,int k){return angle(i)<angle(k);});
    }
    return h;
}

// Ball growth commutes with sliding. The spherical sector at a vertex is the intersection of the unit sphere with the
// normal cone, split into triangles.
void rounding(Shell& s,const Points& h,double r,const std::vector<Points>& normal,
             const std::map<std::pair<size_t,size_t>,V3>& edge) {
    for (auto& entry:edge) {
        auto [i,j]=entry.first;
        V3 a=entry.second;
        if (i>=j) continue;
        V3 b=edge.at({j,i}),p=h[i],q=h[j];
        s.piece([=](double u,double v){return (1-u)*p+u*q+r*slerp(a,b,v);},cylinder(p,q-p,r),true);
    }
    for (size_t i=0;i<h.size();++i) {
        auto n=normal[i];
        if (n.empty()) continue;  // a corner inside the sweep
        if (n.size()<3) refuse("fillet with an incomplete normal cone");
        V3 p=h[i],m{},x,y;
        for (auto a:n) m=m+a;
        base_perpendicular(m,x,y);
        std::stable_sort(n.begin(),n.end(),[&](V3 a,V3 b){
            return dmath::atan2(dot(a,y),dot(a,x))<dmath::atan2(dot(b,y),dot(b,x));
        });
        for (size_t j=1;j+1<n.size();++j) {
            V3 a=n[0],b=n[j],c=n[j+1];
            s.piece([=](double u,double v){return p+r*slerp(slerp(a,b,u),c,v);},sphere(p,r));
        }
    }
}

// K + [0,d], the Minkowski sum of a convex polyhedron (corners p, faces v) with a segment. turn is the exact sign of
// n.d per face and names the end of the segment that contributes to it (Barki, Denis and Dupont 2009, definition 1):
// the face moves to that end, both ends contribute to a face along d, and each edge between a face turned along d and
// one turned against it sweeps a parallelogram. A corner of the sum is a corner of K at the start (i) or at the end
// (i + |p|) of the slide, by construction and never by distance: the thinnest sliver keeps its own four corners.
std::vector<SupportFace> slide(const std::vector<SupportFace>& v,const std::vector<int>& turn,Points& p,V3 d) {
    const int n=int(p.size());
    for (int i=0;i<n;++i) p.push_back(p[i]+d);
    std::map<std::pair<int,int>,int> left;  // the face on the left of a directed edge
    for (size_t i=0;i<v.size();++i) for (size_t k=0;k<v[i].loop.size();++k)
        left[{v[i].loop[k],v[i].loop[(k+1)%v[i].loop.size()]}]=int(i);
    std::vector<SupportFace> w;
    for (size_t i=0;i<v.size();++i) {
        const auto& f=v[i];
        const size_t m=f.loop.size();
        std::vector<int> end(m);            // the end of the segment for each edge of the face, 0 for an edge along d
        std::map<int,size_t> silhouette;    // the edges to a face turned the other way
        for (size_t k=0;k<m;++k) {
            const auto it=left.find({f.loop[(k+1)%m],f.loop[k]});
            if (it==left.end()) refuse("polyhedron with an open edge");
            end[k]=turn[i]?turn[i]:turn[it->second];
            if (turn[i]>0 && turn[it->second]<0) silhouette[it->second]=k;
        }
        if (!m) continue;
        const double a=dot(f.n,d);
        w.push_back({f.n,f.d+std::max(0.,a)});
        for (size_t k=0;k<m;++k) {
            int in=end[(k+m-1)%m],out=end[k];
            if (!in) in=out;
            if (!out) out=in;
            if (!in) refuse("polyhedron with two edges along the motion at one corner of a face");
            w.back().loop.push_back(f.loop[k]+(in>0?n:0));
            if (in!=out) w.back().loop.push_back(f.loop[k]+(out>0?n:0));
        }
        for (auto [g,k]:silhouette) {
            const double c=dot(v[g].n,d);
            const V3 q=a*v[g].n-c*f.n;      // a > 0 > c: a positive combination of both normals, square to d
            if (!(norm(q)>0)) refuse("an edge along the motion within rounding");
            const int b=f.loop[k],e=f.loop[(k+1)%m];
            w.push_back({unit(q),(a*v[g].d-c*f.d)/norm(q),-1,{e+n,b+n,b,e}});
        }
    }
    return w;
}

// The faces of a convex polyhedron by its corners: an edge is its pair of corners.
void convex(Shell& s,const Points& p,const std::vector<SupportFace>& w) {
    std::vector<int> node(p.size(),-1);
    std::map<std::pair<int,int>,int> edge;
    for (auto& f:w) {
        std::vector<int> row;
        for (int i:f.loop) if (node[i]<0) {node[i]=int(s.points.size()); s.points.push_back(p[i]);}
        for (size_t k=0;k<f.loop.size();++k) {
            const int a=node[f.loop[k]],b=node[f.loop[(k+1)%f.loop.size()]];
            if (auto it=edge.find({b,a});it!=edge.end()) {row.push_back(-it->second); continue;}
            s.edges.push_back({a,b,line(s.points[a],s.points[b])});
            row.push_back(edge[{a,b}]=int(s.edges.size()));
        }
        s.faces.push_back({s.part,{"plane",p[f.loop[0]],f.n},true,{row},{}});
    }
}

// The sweep of a polyhedron, possibly rounded, or the workpiece b minus the sweep: then all half spaces are cut at once,
// those of the sides of the workpiece included.
void polyhedron(Shell& s,const Json& j,V3 d,double r,const Box* b) {
    std::vector<SupportFace> v;
    std::vector<int> turn;
    Points p;
    if (is_kind(j,"cuboid")) {
        const Box k=read_box(j);
        v=box_sides(k);
        p=k.angles();
        for (auto& f:v) turn.push_back(exact::dot_sign(f.n.data(),d.data()));
    } else {
        for (auto& q:j[1].a) {
            V3 n{q[0].num(),q[1].num(),q[2].num()};
            if (!(norm(n)>0)) refuse("polyhedron with an undetermined normal");
            v.push_back({unit(n),q[3].num()/norm(n)});
            turn.push_back(exact::dot_sign(n.data(),d.data()));
        }
        p=corners(v,0);
    }
    double tol=1e-9*norm(d);
    for (auto a:p) tol=std::max(tol,1e-9*norm(a));
    auto w=slide(v,turn,p,d);
    if (b) {
        if (r>0) refuse("intersecting a filleted polyhedron with a box");
        for (auto f:box_sides(*b)) {
            for (auto& g:w)
                if (norm(g.n-f.n)<1e-10 && instr::abs(g.d-f.d)<tol)
                    refuse("coinciding supporting plane of sweep and workpiece");
            w.push_back(f);
        }
        p=corners(w,4*tol);
    } else if (r==0) {
        convex(s,p,w);
        return;
    }
    std::vector<Points> normal(p.size());
    std::map<std::pair<size_t,size_t>,V3> edge;
    Holes holes;
    bool open=false;
    for (auto& f:w) {
        if (f.loop.empty()) continue;
        Points loop;
        for (size_t k=0;k<f.loop.size();++k) {
            const size_t i=f.loop[k];
            loop.push_back(p[i]+r*f.n);
            normal[i].push_back(f.n);
            edge[{i,f.loop[(k+1)%f.loop.size()]}]=f.n;
        }
        if (f.side>=0) {
            for (auto a:loop) for (auto g:box_sides(*b))
                if (g.side!=f.side && dot(a,g.n)>g.d-tol)
                    refuse("hole of the sweep touches a box edge");
            holes[f.side].push_back(around(poly(loop)));
            open=true;
        } else s.face(b?around(poly(loop)):poly(loop));
    }
    if (r>0) rounding(s,p,r,normal,edge);
    if (b) {
        if (!open) refuse("convex sweep entirely inside the workpiece");
        block(s,*b,holes);
    }
}

// A solid of revolution ("revolved_profile": foot point, axis, profile of arcs and lines in (along the axis, radius)) whose axis
// is exactly perpendicular to the motion d, entirely through the box along axis k. The silhouette towards d then lies
// in the plane through the axis perpendicular to d: the meridian section (the profile and its mirror image, with the
// flat end from the axis to the first and from the last point). Its shadow along d on the base face is the affine
// image: lines and elliptic arcs. The wall of the hole is the prism along d over it: planar strips and, over an arc, a
// piece of the circular cylinder with axis d through the center of that arc (the arc lies in a plane perpendicular to
// d). False (and nothing built) if the tool does not pass entirely through this pair of faces or the shadow touches
// the sides.
bool upright_pierce(Shell& s,const Box& b,int k,V3 d,const Json& j) {
    const V3 foot=j[1].v3(),a=unit(j[2].v3());
    if (dot(a,d)!=0) return false;
    auto& pr=j[3];
    struct El { bool arc; V2 p,q,c; double r; };
    std::vector<El> prof;
    for (std::size_t i=0;i<pr.size();++i) {
        auto& e=pr[i];
        auto v2=[&](const Json& q){return V2{q[0].num(),q[1].num()};};
        if (is_kind(e,"line") && e.size()==3) prof.push_back({false,v2(e[1]),v2(e[2]),{},0});
        else if (is_kind(e,"arc") && e.size()==5) prof.push_back({true,v2(e[1]),v2(e[2]),v2(e[3]),e[4].num()});
        else refuse("upright: profile of arcs and lines expected");
        if (i && dmath::hypot(prof[i].p[0]-prof[i-1].q[0],prof[i].p[1]-prof[i-1].q[1])>1e-12*(1+instr::abs(prof[i].p[0])+instr::abs(prof[i].p[1])))
            refuse("upright: profile not contiguous");
    }
    if (prof.empty()) refuse("upright: empty profile");
    for (auto& e:prof) if (e.p[1]<0 || e.q[1]<0) refuse("upright: profile below the axis");
    // The outline in the meridian plane: (x, s) with x along a and s along w = a x d; forward along +s, back along -s.
    const V3 w=unit(cross(a,d));
    std::vector<El> entry;
    const V2 begin=prof.front().p,end=prof.back().q;
    if (begin[1]>0) entry.push_back({false,{begin[0],0},begin,{},0});
    for (auto& e:prof) entry.push_back(e);
    if (end[1]>0) entry.push_back({false,end,{end[0],0},{},0});
    {   // the mirror image, backwards
        const std::size_t n=entry.size();
        for (std::size_t i=n;i-->0;) {
            El e=entry[i];
            std::swap(e.p,e.q);
            e.p[1]=-e.p[1]; e.q[1]=-e.q[1]; e.c[1]=-e.c[1];
            entry.push_back(e);
        }
    }
    // The tool passes entirely through the pair of faces of axis k (with an enclosing cylinder as upper bound).
    const V3 n=b.e[k];
    double rmax=0,x0=1e300,x1=-1e300;
    for (auto& e:prof) {
        rmax=std::max({rmax,e.p[1],e.q[1]});
        if (e.arc) rmax=std::max(rmax,e.c[1]+e.r);
        x0=std::min({x0,e.p[0],e.q[0]}); x1=std::max({x1,e.p[0],e.q[0]});
    }
    {
        const V3 e=dot(d,n)<0?-1*n:n;
        const double lo=dot(b.o,e)+(dot(e,n)<0?-b.hi[k]:b.lo[k]),hi=lo+b.size(k);
        auto support=[&](V3 r){return std::max(dot(foot+x0*a,r),dot(foot+x1*a,r))+rmax*instr::sqrt(std::max(0.,1-dot(a,r)*dot(a,r)));};
        if (!(support(e)<lo && dot(d,e)-support(-1*e)>hi)) return false;
    }
    const int i=(k+1)%3,jj=(k+2)%3;
    const double dk=dot(d,n);
    const V3 delta=(b.size(k)/dk)*d;
    auto project=[&](V3 p){return p+((b.lo[k]-dot(p-b.o,n))/dk)*d;};
    auto along=[&](V3 e){return e-(dot(e,n)/dk)*d;};
    auto space=[&](V2 q){return foot+q[0]*a+q[1]*w;};
    // Inside the sides, bottom and top: every end point, and of an arc also the extreme points inside its angle range
    // (c + cos t U + sin t V along e is extreme where tan t = (V.e)/(U.e)).
    auto arc_range=[&](const El& e,double& t0,double& dt){
        t0=dmath::atan2(e.p[1]-e.c[1],e.p[0]-e.c[0]);
        dt=dmath::atan2(e.q[1]-e.c[1],e.q[0]-e.c[0])-t0;
        while (dt>PI) dt-=2*PI;
        while (dt<-PI) dt+=2*PI;
    };
    for (auto& e:entry) for (int axis_:{i,jj}) {
        std::vector<V3> pt{project(space(e.p)),project(space(e.q))};
        if (e.arc) {
            double t0,dt;
            arc_range(e,t0,dt);
            const V3 c=project(space(e.c)),U=e.r*along(a),V=e.r*along(w);
            const double ts=dmath::atan2(dot(V,b.e[axis_]),dot(U,b.e[axis_]));
            for (double t:{ts,ts+PI,ts-PI,ts+2*PI,ts-2*PI}) {
                const double f=(t-t0)/dt;
                if (dt!=0 && f>0 && f<1) pt.push_back(c+dmath::cos(t)*U+dmath::sin(t)*V);
            }
        }
        for (V3 p:pt) for (V3 q:{p,p+delta}) {
            const double v=dot(q-b.o,b.e[axis_]);
            if (!(v>b.lo[axis_] && v<b.hi[axis_])) return false;
        }
    }
    Loop l,h;
    std::vector<Surface> surfaces;
    for (auto& e:entry) {
        if (!e.arc) {
            const V3 p=project(space(e.p)),q=project(space(e.q));
            if (!(norm(q-p)>0)) continue;
            l.push_back(line(p,q)); h.push_back(line(p+delta,q+delta));
            surfaces.push_back(flat());
            continue;
        }
        // The arc about c with radius r from p to q, shorter than a half circle, in (x, s); in space the affine
        // ellipse c' + cos t r a' + sin t r w'.
        double t0,dt;
        arc_range(e,t0,dt);
        const V3 c=project(space(e.c)),U=e.r*along(a),V=e.r*along(w);
        l.push_back(arc(c,U,V,t0,t0+dt));
        h.push_back(arc(c+delta,U,V,t0,t0+dt));
        surfaces.push_back(cylinder(space(e.c),d,e.r));
    }
    double area=0;
    const V3 o=project(foot);
    for (auto& k_:l) for (int t=0;t<16;++t) area+=dot(cross(k_(t/16.)-o,k_((t+1)/16.)-o),n);
    if (area<0) {
        l=around(l); h=around(h);
        std::reverse(surfaces.begin(),surfaces.end());
    }
    for (std::size_t q=0;q<l.size();++q) strip(s,l[q],h[q],surfaces[q],true);
    Holes holes;
    holes[2*k].push_back(l);
    holes[2*k+1].push_back(around(h));
    block(s,b,holes);
    return true;
}

// A cylinder (constant radius over the profile) oblique to the motion, entirely through the box along axis k. The
// shadow along d on the base face is the convex hull of the shadows of the two end circles: two half ellipses (affine
// images of half circles) and two lines parallel to the shadow W of the axis, tangent to both ellipses. The wall of
// the hole is the prism along d over it: two planar strips and two elliptic cylinder strips (the rim circles swept
// along d). If the axis is exactly perpendicular to d, the ellipses are line segments and all strips planar. False
// (and nothing built) if the shadow does not fall inside the sides of the base and top face: then the hole does not
// pass through these two faces only.
bool slanted_cylinder(Shell& s,const Box& b,int k,V3 d,const Part& dl) {
    int i=(k+1)%3,j=(k+2)%3;
    V3 n=b.e[k];
    double dk=dot(d,n);
    V3 delta=(b.size(k)/dk)*d;
    auto project=[&](V3 p){return p+((b.lo[k]-dot(p-b.o,n))/dk)*d;};
    double a0=dl.profile[0][0],a1=a0,r=0;
    for (auto& q:dl.profile) { a0=std::min(a0,q[0]); a1=std::max(a1,q[0]); r=std::max(r,q[1]); }
    for (auto& q:dl.profile)
        if ((q[1]!=0 && q[1]!=r) || (q[0]!=a0 && q[0]!=a1))
            refuse("oblique through cut: only a cylinder oblique to the motion");
    if (!(r>0 && a1>a0)) refuse("oblique through cut: cylinder of size zero");
    V3 e1=unit(cross(dl.a,instr::abs(dl.a[0])<.9?V3{1,0,0}:V3{0,1,0})),e2=cross(dl.a,e1);
    // A vector laid into the base face along d (the projection of points along d is affine).
    auto along=[&](V3 e){return e-(dot(e,n)/dk)*d;};
    const V3 c0=project(dl.p+a0*dl.a),c1=project(dl.p+a1*dl.a),U=r*along(e1),V=r*along(e2),W=c1-c0;
    auto kz=[&](V3 p,V3 q){return dot(cross(p,q),n);};
    if (!(norm(W)>0)) refuse("oblique through cut: axis along the motion");
    // Inside the sides of base and top face (the hull reaches as far as the two ellipses).
    for (V3 c:{c0,c1}) for (V3 e:{c,c+delta}) for (int axis_:{i,j}) {
        double w=dot(e-b.o,b.e[axis_]),ra=dmath::hypot(dot(U,b.e[axis_]),dot(V,b.e[axis_]));
        if (!(w-ra>b.lo[axis_] && w+ra<b.hi[axis_])) return false;
    }
    // Tangent points: the derivative -sin f U + cos f V parallel to W.
    double f1=dmath::atan2(kz(V,W),kz(U,W));
    // The half of ellipse 0 behind W (away from ellipse 1).
    {
        const double fm=f1+PI/2;
        if (dot(dmath::cos(fm)*U+dmath::sin(fm)*V,W)>0) f1+=PI;
    }
    // The ellipses are line segments if their minor half axis lies below the resolution of the hull (1e-9 of the size,
    // the distance at which the sewing sees two points as one): a thinner ellipse cannot be represented there (its
    // tips turn within b^2/a, a fold inside a face). Exactly zero if the axis is perpendicular to d.
    const double size=dmath::hypot(b.size(0),b.size(1),b.size(2));
    const bool flat_=instr::abs(kz(U,V))<=1e-9*size*std::max(norm(U),norm(V));
    Loop l,h;
    std::vector<Surface> surfaces;
    auto point=[&](V3 c,double f){return c+dmath::cos(f)*U+dmath::sin(f)*V;};
    auto half=[&](V3 c,double f) {
        if (flat_) {
            l.push_back(line(point(c,f),point(c,f+PI)));
            h.push_back(line(point(c,f)+delta,point(c,f+PI)+delta));
            surfaces.push_back(flat());
            return;
        }
        // Four pieces per half ellipse (the brep-bench meter sometimes measures a thin ellipse in two quarters
        // wrongly; OCCT does not).
        const int pieces=4;
        for (int q=0;q<pieces;++q) {
            const double t0=f+q*PI/pieces,t1=t0+PI/pieces;
            l.push_back(arc(c,U,V,t0,t1));
            h.push_back(arc(c+delta,U,V,t0,t1));
            surfaces.push_back({});
        }
    };
    // The outline: half ellipse 0, line, half ellipse 1, line.
    half(c0,f1);
    l.push_back(line(point(c0,f1+PI),point(c1,f1+PI)));
    h.push_back(line(point(c0,f1+PI)+delta,point(c1,f1+PI)+delta));
    surfaces.push_back(flat());
    half(c1,f1+PI);
    l.push_back(line(point(c1,f1),point(c0,f1)));
    h.push_back(line(point(c1,f1)+delta,point(c0,f1)+delta));
    surfaces.push_back(flat());
    // Counter-clockwise around n (the hole in the base face, as in ellipse()).
    double area=0;
    for (auto& k_:l) for (int t=0;t<16;++t) area+=kz(k_(t/16.)-c0,k_((t+1)/16.)-c0);
    if (area<0) {
        l=around(l); h=around(h);
        std::reverse(surfaces.begin(),surfaces.end());
    }
    for (std::size_t q=0;q<l.size();++q) strip(s,l[q],h[q],surfaces[q],true);
    Holes holes;
    holes[2*k].push_back(l);
    holes[2*k+1].push_back(around(h));
    block(s,b,holes);
    return true;
}

// An oblique shadow is the projection of the unit sphere by a 2 by 3 matrix F. The circle parameters follow from the
// Cholesky factor of F Fᵀ.
void ellipse(Shell& s,const Box& b,int k,V3 d,const Part& dl) {
    int i=(k+1)%3,j=(k+2)%3;
    V3 x=b.e[i],y=b.e[j],n=b.e[k];
    double dk=dot(d,n);
    V3 delta=(b.size(k)/dk)*d;
    auto project=[&](V3 p){return p+((b.lo[k]-dot(p-b.o,n))/dk)*d;};
    auto row=[&](V3 e){return e-(dot(d,e)/dk)*n;};
    Holes holes;
    auto append=[&](V3 p,V3 u,V3 v,bool kernel,Surface surface){
        for (auto e:{p,p+delta}) for (int a:{i,j}) {
            double w=dot(e-b.o,b.e[a]),r=dmath::hypot(dot(u,b.e[a]),dot(v,b.e[a]));
            if (!(w-r>b.lo[a] && w+r<b.hi[a])) refuse("elliptic shadow touches a side face");
        }
        if (kernel) s.part++;
        Loop l,h;
        for (int a=0;a<4;++a) {
            double a0=a*PI/2,a1=a0+PI/2;
            l.push_back(arc(p,u,v,a0,a1));
            h.push_back(arc(p+delta,u,v,a0,a1));
            strip(s,l.back(),h.back(),surface,!kernel);
        }
        if (kernel) {
            s.face(around(l)); s.face(h); s.part--;
        } else {
            holes[2*k].push_back(l);
            holes[2*k+1].push_back(around(h));
        }
    };
    if (dl.kind==Part::ellipsoid) {
        V3 a=row(x),c=row(y);
        for (int z=0;z<3;++z) {a[z]*=dl.half_axis[z]; c[z]*=dl.half_axis[z];}
        double l=norm(a),m=dot(a,c)/l;
        append(project(dl.c),l*x+m*y,instr::sqrt(dot(c,c)-m*m)*y,false,{});
    } else {
        if (dl.kind!=Part::rev || norm(cross(dl.a,unit(d)))>1e-12)
            refuse("oblique through cut requires an ellipsoid or an axis of revolution along the motion");
        double r0=dl.profile[0][1],r1=r0;
        for (auto& q:dl.profile) { r0=std::min(q[1],r0); r1=std::max(q[1],r1); }
        auto joint_radius=[&](double r,bool kernel) {
            V3 u=r*unit(cross(d,n)),v=r*unit(cross(n,u));
            append(project(dl.p),u,(norm(d)/instr::abs(dk))*v,kernel,cylinder(dl.p,d,r));
        };
        joint_radius(r1,false);
        if (r0>0) joint_radius(r0,true);
    }
    block(s,b,holes);
}

// Horizontal section of a transversely shifted solid of revolution. A disk gives two half circles and two tangents.
// For a ring the intersection of the holes in the two end positions stays free.
struct Stadium {
    V3 p,d,x,y,n;
    Loop loop(double h,double r) const {
        V3 c=p+h*n;
        return {line(c-r*y,c+d-r*y),arc(c+d,r*x,r*y,-PI/2,PI/2),
                line(c+d+r*y,c+r*y),arc(c,r*x,r*y,PI/2,3*PI/2)};
    }
    void wall(Shell& s,std::function<V2(double)> meridian,Surface head,Surface flank,bool times) const {
        for (int z=0;z<2;++z) {
            double a=z?PI/2:-PI/2;
            V3 q=z?p:p+d, ex=x,ey=y,en=n,w=z?d:-1*d;
            head.c=q+dot(head.c-q,n)*n;
            if (flank.type=="cylinder") flank.c=q+(z?-1.:1.)*head.r*ey;
            s.piece([=](double u,double v){
                auto m=meridian(v);
                return q+m[0]*en+m[1]*(dmath::cos(a+PI*u)*ex+dmath::sin(a+PI*u)*ey);
            },head,times);
            s.piece([=](double u,double v){
                auto m=meridian(v);
                return q+u*w+m[0]*en+(z?-1.:1.)*m[1]*ey;
            },flank,times);
        }
    }
};

void ring_face(Shell& s,Torus t,V3 d) {
    double l=norm(d),R=t.R,r=t.r;
    V3 n=t.axis,x=unit(d),y=cross(n,x),p=t.c;
    if (instr::abs(dot(x,n))>1e-12) refuse("free slide of a torus out of its plane");
    // At the height with half width q of the tube the holes of the two end positions are discs of radius R-q, a distance l
    // apart: a lens stays open while l < 2(R-q). For l = 2R they only touch, at q = 0, in a point of the end planes: filled.
    if (l>=2*(R-r) && l<2*R) refuse("inner lens closes at an intermediate height");
    Stadium st{p,d,x,y,n};
    auto meridian=[=](double v){const auto h=dmath::sincos(PI*v);return V2{-r*h.c,R+r*h.s};};
    st.wall(s,meridian,torus(p,n,R,r),cylinder(p,d,r),false);
    std::vector<Loop> holes0,holes1;
    if (l<2*(R-r)) {
        Loop l0,l1;
        for (int i=0;i<2;++i) {
            V3 c=p+double(i)*d;
            auto f=[=](double u,double v){
                const auto a=dmath::sincos(PI*v);
                double q=R-r*a.s;
                double b=i*PI+(2*u-1)*dmath::acos(l/(2*q));
                return c+q*on_circle(b,x,y)-r*a.c*n;
            };
            s.piece(f,torus(c,n,R,r),true);
            l0.push_back([=](double u){return f(u,0);});
            l1.push_back([=](double u){return f(u,1);});
        }
        holes0.push_back(l0); holes1.push_back(around(l1));
    }
    s.face(around(st.loop(-r,R)),holes0);
    s.face(st.loop(r,R),holes1);
}

// Frustum or cylinder with its axis perpendicular to the entry face, moved transversely across the plate.
void transverse(Shell& s,const Box& b,const Json& j,V3 d) {
    V3 p=j[1].v3(),q=j[2].v3(),n=unit(q-p),x=unit(d),y=cross(n,x);
    double r0=j[3].num(),r1=is_kind(j,"cylinder")?r0:j[4].num();
    int side=-1; double h=0;
    for (auto& f:box_sides(b)) if (norm(f.n-n)<1e-12) {
        side=f.side; h=f.d-dot(p,n);
    }
    if (side<0 || instr::abs(dot(x,n))>1e-12 || !(h>0 && h<norm(q-p) && h<b.size(side/2)))
        refuse("transverse motion with an incompletely enclosed base or oblique axis");
    double slope=(r1-r0)/norm(q-p),r=r0+h*slope;
    if (!(r0>=0 && r>0 && r1>=0)) refuse("empty transverse profile");
    for (auto& f:box_sides(b))
        if (f.side/2!=side/2 && std::max(dot(p,f.n),dot(p+d,f.n))+std::max(r,r0)>=f.d)
            refuse("transverse groove touches the edge of the workpiece");
    Stadium st{p,d,x,y,n};
    auto head=slope==0?cylinder(p,n,r0):cone(p+h*n,n,r,dmath::atan(slope));
    st.wall(s,[=](double t){return V2{t*h,r0+t*(r-r0)};},head,flat(),true);
    if (r0>0) s.face(st.loop(0,r0));
    Holes holes;
    holes[side].push_back(around(st.loop(h,r)));
    block(s,b,holes);
}

// A cylinder obliquely into a plate, with the axis in the plane of the plate and without a lateral component. Trim the
// end position at the exit face too. The two half end edges give oblique cylinder faces.
void plunge_cylinder(Shell& s,const Box& b,const Json& j,V3 d) {
    V3 p=j[1].v3()+d,q=j[2].v3()+d;
    if (dot(d,q-p)<0) std::swap(p,q);
    V3 a=unit(q-p),x=unit(d-dot(d,a)*a),y=cross(a,x);
    double r=j[3].num(),dx=dot(x,d),h=0;
    int side=-1;
    if (!(r>0 && dx>0 && dot(a,d)>0)) refuse("undetermined cylinder position for an oblique plunge");
    for (auto f:box_sides(b)) {
        if (norm(f.n-x)<1e-12) {
            h=f.d-dot(p,x); side=f.side;
        } else if (norm(f.n+x)>1e-12) {
            double top=std::max(dot(f.n,p),dot(f.n,q))+std::max(0.,-dot(f.n,d))+r*norm(cross(a,f.n));
            if (top>=f.d) refuse("oblique cylinder touches a side face");
        }
    }
    if (side<0 || h<=0) refuse("cylinder axis more oblique than the entry face or beyond the exit face");
    double z=h-b.size(side/2);
    if (!(r-dx<z && z<-r && instr::abs(h-r)>1e-9*r))
        refuse("cylinder must go entirely through the entry face until clear of the contact position");
    const double angle=h>r?0:dmath::acos(h/r);
    auto projection=[=](Curve f,double height){
        return [=](double u){V3 v=f(u); return v+((height-dot(x,v-p))/dx)*d;};
    };
    Loop in,out,cap;
    auto wall=[&](Curve f,Surface surface){
        in.push_back(projection(f,z));
        strip(s,in.back(),f,surface,true);
    };
    auto entry=[=](V3 c,double t0,double t1){return arc(c,r*x,r*y,t0,t1);};
    auto lateral=[&](double t0,double t1){
        auto begin=entry(p,t0,t1),end=entry(q,t0,t1);
        wall(begin,{});
        strip(s,begin,end,cylinder(p,a,r),true);
        cap.push_back(end);
    };
    lateral(-PI/2,-angle);
    if (angle>0) {
        auto bo=projection(entry(p,-angle,angle),h);
        wall(bo,{});
        V3 e0=p+h*x-r*dmath::sin(angle)*y,e1=p+h*x+r*dmath::sin(angle)*y;
        V3 f0=e0+(q-p),f1=e1+(q-p);
        cap.push_back(line(f0,f1));
        out={bo,line(e1,f1),line(f1,f0),line(f0,e0)};
    }
    lateral(angle,PI/2);
    wall(line(p+r*y,q+r*y),flat());
    cap.push_back(entry(q,PI/2,3*PI/2));
    wall(cap.back(),{});
    wall(line(q-r*y,p-r*y),flat());
    s.face(around(cap));
    Holes holes;
    holes[side^1].push_back(in);
    if (!out.empty()) holes[side].push_back(around(out));
    block(s,b,holes);
}

// Coordinates in the plane of the tool axis a and the direction of motion. x is the projection of d onto the meridian
// plane perpendicular to a. For a toroidal fillet the contact points n.d = 0 are given by the two tube angles alpha
// and alpha - pi at azimuth t.
struct Insert {
    V3 x,y,a,w;
    double sinb,cosb,height;
    int side;
    Insert(const Box& b,V3 d,V3 axis):a(axis),w(-1*unit(d)),side(-1) {
        cosb=dot(a,w); sinb=norm(cross(a,w));
        if (!(cosb>1e-10 && sinb>1e-10)) refuse("axis not oblique or reversed for a plunge");
        x=unit(cosb*a-w);
        y=cross(a,x);
        for (auto& f:box_sides(b)) if (norm(w-f.n)<1e-12) {
            side=f.side;
            height=f.d;
        }
        if (side<0) refuse("motion not perpendicular to the entry face");
    }
    V3 radius(double t) const {return on_circle(t,x,y);}
    double alpha(double t) const {return dmath::atan2(sinb*dmath::cos(t),cosb);}
    Curve projection(Curve f) const {
        V3 n=w; double h=height;
        return [=](double u){V3 p=f(u); return p+(h-dot(p,n))*n;};
    }
    void wall(Shell& s,Loop& loop,Curve f,bool outer,Surface surface={}) const {
        loop.push_back(projection(f));
        strip(s,f,loop.back(),surface,outer);
    }
    void check(const Box& b,V3 d,const std::function<double(V3)>& support) const {
        for (auto f:box_sides(b)) if (!(support(f.n)<f.d))
            refuse("end position of the tool not entirely in the box");
        if (!(norm(d)-support(-1*w)>height)) refuse("start position cuts the entry face");
    }
};

// Cylinder with a circular fillet at the plunging end, possibly up to the axis.
void filleted(Shell& s,const Box& b,const Json& j,V3 d) {
    auto& pr=j[3];
    if (j.size()!=4 || pr.size()!=2 || !is_kind(pr[0],"arc") || !is_kind(pr[1],"line"))
        refuse("oblique profile plunge requires a cylinder with a circular fillet at the foot");
    auto& bo=pr[0]; auto& li=pr[1];
    double r=bo[4].num(),R=bo[3][1].num(),h=bo[3][0].num(),H=li[2][0].num()-h;
    double tol=1e-10*(R+r);
    auto holds=[&](const Json& q,double z,double rho){return dmath::hypot(q[0].num()-z,q[1].num()-rho)<tol;};
    if (!(r>0 && R>=0 && H>0 && holds(bo[1],h-r,R) && holds(bo[2],h,R+r)
            && holds(li[1],h,R+r) && holds(li[2],h+H,R+r)))
        refuse("fillet not tangent to foot and cylinder");
    Insert m(b,d,unit(j[2].v3()));
    V3 c=j[1].v3()+h*m.a+d;
    m.check(b,d,[=](V3 v){
        double k=dot(v,m.a),t=norm(cross(m.a,v));
        return dot(c,v)+R*t+(k<0?r:H*k+r*t);
    });
    Surface surface=R>0?torus(c,m.a,R,r):sphere(c,r);
    auto point=[=](double t,double u){const auto h=dmath::sincos(u);return c+(R+r*h.c)*m.radius(t)+(r*h.s)*m.a;};
    Loop floor,opening;
    for (int i=0;i<2;++i) {
        auto angle=[=](double u){return (i-.5+u)*PI;};
        auto f=[=](double u,double v){
            double t=angle(u);
            return point(t,(v-1)*PI/2+v*std::min(0.,m.alpha(t)));
        };
        s.piece(f,surface,true);
        if (R>0) floor.push_back([=](double u){return f(u,0);});
        auto entry=[=](double u){return f(u,1);};
        if (!i) {
            auto head=[=](double u){return entry(u)+H*m.a;};
            strip(s,entry,head,cylinder(c,m.a,R+r),true);
            m.wall(s,opening,head,true);
            m.wall(s,opening,line(head(1),entry(1)),true,flat());
        } else {
            m.wall(s,opening,entry,true);
            m.wall(s,opening,line(entry(1),entry(1)+H*m.a),true,flat());
        }
    }
    if (R>0) s.face(floor);
    Holes holes;
    holes[m.side].push_back(around(opening));
    block(s,b,holes);
}

// A torus in an oblique position. After division by the double zero at contact on the inner edge the torus equation
// along d has two roots left. At a crease the distance to the next root is 2R (sin(beta) cos(t) - g), with g² = r
// cos(beta)/(R f) - cos²(beta) and f² = cos²(beta) + sin²(beta) cos²(t). That piece stays a wall. Use g as parameter,
// so that both branches stay smooth.
void plunge_ring(Shell& s,const Box& b,Torus t,V3 d) {
    Insert m(b,d,dot(t.axis,d)>0?-1*t.axis:t.axis);
    double R=t.R,r=t.r,c=m.cosb,a=m.sinb;
    V3 p=t.c+d;
    m.check(b,d,[=](V3 v){return dot(p,v)+R*norm(cross(v,m.a))+r;});
    if (r>=R*c || instr::abs(r-R*c*c)<1e-10*R) refuse("inner edge closing or just creasing");
    const bool pleat=r>R*c*c;
    const double fc=dmath::cbrt(r*c/R),gc=pleat?instr::sqrt(fc*fc-c*c):0;
    auto azimut=[=](double g){
        double f=r*c/(R*(c*c+g*g));
        return dmath::acos(instr::sqrt(f*f-c*c)/a);
    };
    double t0=pleat?azimut(0.):PI/2;
    auto point=[=](double u,double v){
        const auto h=dmath::sincos(v);
        return p+(R+r*h.c)*m.radius(u)+r*h.s*m.a;
    };
    Loop outer,kernel;
    for (double z:{1.,-1.}) {
        Loop l,h;
        auto part=[&](std::function<V2(double)> range,bool inner) {
            auto f=[=](double u,double v){
                auto q=range(u);
                return point(z*q[0],(1-v)*q[1]+v*m.alpha(q[0]));
            };
            s.piece(f,torus(p,m.a,R,r),z>0);
            m.wall(s,h,[=](double u){return f(u,1);},z>0);
            Curve low_curve=[=](double u){return f(u,0);};
            if (inner) m.wall(s,l,low_curve,z<0);
            return low_curve;
        };
        auto half=[=](double u){return V2{u,m.alpha(u)-PI};};
        Curve begin=part([=](double u){return half(t0*u);},!pleat);
        if (pleat) {
            Curve low=part([=](double u){return half(azimut(gc*u));},false);
            Curve high=part([=](double u){
                double g=gc*(1-u),t1=azimut(g);
                V3 q=point(t1,m.alpha(t1)-PI)-p+2*R*(a*dmath::cos(t1)-g)*m.w;
                double x=dot(q,m.x),y=dot(q,m.y),t2=dmath::atan2(y,x);
                double v=dmath::atan2(dot(q,m.a),dmath::hypot(x,y)-R);
                if (v>m.alpha(t2)) v-=2*PI;
                return V2{t2,v};
            },false);
            strip(s,low,around(high),{},z<0);
            // The vertical edge at double contact has an intermediate knot. Let a seam across the inner wall end at
            // that knot.
            Curve top=m.projection(begin);
            double b1=norm(high(1)-begin(1))/norm(top(1)-begin(1));
            if (!(b1>0 && b1<1)) refuse("crease outside the opening");
            Curve seam=[=](double u){return (1-b1)*begin(u)+b1*top(u);};
            strip(s,begin,seam,{},z<0);
            strip(s,seam,top,{},z<0);
            l.push_back(top);
        }
        part([=](double u){return half(PI-t0+t0*u);},true);
        if (z<0) {l=around(l);h=around(h);}
        outer.insert(outer.end(),h.begin(),h.end());
        kernel.insert(kernel.end(),l.begin(),l.end());
    }
    Holes holes;
    holes[m.side].push_back(around(outer));
    s.face(kernel);
    block(s,b,holes);
}

// A swept ball through a plate. Projection and Minkowski sum with the ball commute, so the outline is the parallel
// curve at distance r from the projected track, truncated at all mutual intersection points.
struct ArcPart {
    Curve f;
    Surface surface;
};

std::vector<std::vector<ArcPart>> tube_shadow(Curve p,Curve v,V3 n,double r,int count) {
    auto right=[=](double t){return r*unit(cross(v(t),n));};
    auto cap=[=](double t,double z) {
        V3 x=z*right(t);
        return ArcPart{arc(p(t),x,cross(n,x),0,PI),cylinder(p(t),n,r)};
    };
    ArcPart contour[4]={
        {[=](double t){return p(t)+right(t);},{}},
        cap(1,1),
        {[=](double t){return p(1-t)-right(1-t);},{}},
        cap(0,-1)
    };
    auto cross2=[=](V3 x,V3 y){return dot(n,cross(x,y));};
    // Chords serve only as starting value for Newton, no chord becomes an edge of the result.
    auto crossings=[&](int steps) {
        struct Chord {int i; double t,dt; V3 a,b;};
        std::vector<Chord> k;
        std::array<std::vector<double>,4> node;
        for (int i=0;i<4;++i) {
            node[i]={0,1};
            int m=i%2?48:steps;
            auto& f=contour[i].f;
            for (int z=0;z<m;++z) {
                double t=double(z)/m,h=1./m;
                k.push_back({i,t,h,f(t),f(t+h)-f(t)});
            }
        }
        auto derived=[](const Curve& f,double t){return 5e5*(f(t+1e-6)-f(t-1e-6));};
        for (size_t i=0;i<k.size();++i) for (size_t j=i+2;j<k.size();++j) {
            if (i==0 && j+1==k.size()) continue;
            auto& u=k[i]; auto& w=k[j];
            double d=cross2(u.b,w.b);
            if (instr::abs(d)<1e-14*norm(u.b)*norm(w.b)) continue;
            double x=cross2(w.a-u.a,w.b)/d,y=cross2(w.a-u.a,u.b)/d;
            if (x<0 || x>=1 || y<0 || y>=1) continue;
            x=u.t+x*u.dt; y=w.t+y*w.dt;
            auto& f=contour[u.i].f; auto& g=contour[w.i].f;
            for (int z=0;z<12;++z) {
                V3 df=derived(f,x),dg=derived(g,y),e=g(y)-f(x);
                d=cross2(df,dg);
                if (instr::abs(d)<1e-7*norm(df)*norm(dg)) refuse("tangent branches of the tube shadow");
                x+=cross2(e,dg)/d; y+=cross2(e,df)/d;
                if (norm(e)<1e-12*r) break;
            }
            if (!(norm(f(x)-g(y))<1e-10*r && x>0 && x<1 && y>0 && y<1))
                refuse("uncertain crossing of the parallel curves");
            node[u.i].push_back(x);
            node[w.i].push_back(y);
        }
        for (auto& row:node) std::stable_sort(row.begin(),row.end());
        return node;
    };
    auto coarse=crossings(count),fine=crossings(2*count);
    // The foot points are the stationary points of the distance. An outline point may not have a second turn closer
    // than r.
    auto visible=[&](V3 q) {
        auto distance=[&](double t){return norm(p(t)-q);};
        auto descent=[&](double t){return dot(v(t),p(t)-q);};
        double best=std::min(distance(0),distance(1));
        for (int i=0;i<count;++i) {
            double a=double(i)/count,b=double(i+1)/count;
            if (descent(a)>0 || descent(b)<0) continue;
            for (int j=0;j<52;++j) {
                double c=(a+b)/2;
                if (descent(c)<0) a=c; else b=c;
            }
            best=std::min(best,distance((a+b)/2));
        }
        if (best>r+1e-9*r) refuse("foot point missing on the projected track");
        return best>=r-1e-9*r;
    };
    std::vector<ArcPart> freeform;
    for (int i=0;i<4;++i) {
        if (coarse[i].size()!=fine[i].size()) refuse("uncertain number of intersection points of the tube shadow");
        Curve f=contour[i].f;
        for (size_t j=1;j<fine[i].size();++j) {
            double a=fine[i][j-1],b=fine[i][j];
            if (instr::abs(b-coarse[i][j])>1e-10 || b-a<1e-9) refuse("coinciding branches of the tube shadow");
            auto piece=[=](double u){return f(a+(b-a)*u);};
            bool keep=visible(piece(.5));
            for (double t:{.125,.875}) if (visible(piece(t))!=keep) refuse("changing coverage of the tube shadow");
            if (keep) freeform.push_back({piece,contour[i].surface});
        }
    }
    std::vector<std::vector<ArcPart>> loops;
    while (!freeform.empty()) {
        auto part=freeform.back(); freeform.pop_back();
        loops.push_back({part});
        auto& loop=loops.back();
        while (norm(loop.front().f(0)-loop.back().f(1))>1e-9*r) {
            auto it=std::find_if(freeform.begin(),freeform.end(),[&](const auto& branch){return norm(branch.f(0)-loop.back().f(1))<1e-9*r;});
            if (it==freeform.end()) refuse("open loop in the tube shadow");
            loop.push_back(*it);
            freeform.erase(it);
        }
    }
    return loops;
}

void tube_through(Shell& s,const Box& b,const Json& j,V3 d) {
    if (!is_kind(j[1],"sphere")) refuse("through cut of a nested sweep requires a swept ball");
    auto bw=read_motion(j[2]);
    if (bw.kind!=Motion::screw || bw.grow || bw.runout) refuse("tube shadow requires a constant screw motion");
    V3 m=j[1][1].v3(),a=bw.axis,n=unit(d);
    double r=j[1][2].num(),z=dot(m-bw.p,a),h=bw.pitch/(2*PI),dt=bw.until-bw.from;
    V3 x=m-bw.p-z*a,y=cross(a,x);
    double R=norm(x),c=instr::abs(dot(n,a)),vmin=R*c-instr::abs(h)*norm(cross(a,n));
    if (!(r>0 && vmin>0 && vmin*vmin>R*r && instr::abs(dt)>0 && instr::abs(dt)<128*PI))
        refuse("parallel curve folded over or tube track too long");
    // The norm of the derivative is at least vmin per radian. The curvature of the projection is at most R/vmin². Both
    // offsets stay regular.
    auto support=[&](V3 e) {
        double f=dot(a,e);
        return dot(bw.p,e)+z*f+R*norm(cross(a,e))+r+std::max(h*bw.from*f,h*bw.until*f);
    };
    int side=-1; double lo=0,hi=0;
    for (auto& f:box_sides(b)) {
        double k=f.d-b.size(f.side/2);
        if (support(f.n)<k && dot(d,f.n)-support(-1*f.n)>f.d) {
            side=f.side;lo=k;hi=f.d;
        }
    }
    if (side<0) refuse("incomplete through cut of a swept tube");
    for (auto& f:box_sides(b)) if (f.side/2!=side/2 && support(f.n)+std::max(0.,dot(d,f.n))>=f.d)
        refuse("tube shadow can touch the edge of the plate");
    V3 e=box_sides(b)[side].n;
    auto project=[=](V3 q){return q-dot(n,q)*n;};
    auto p=[=](double u){
        double t=bw.from+dt*u;
        const auto w=dmath::sincos(t);
        return project(bw.p+(z+h*t)*a+w.c*x+w.s*y);
    };
    auto v=[=](double u){
        double t=bw.from+dt*u;
        const auto w=dmath::sincos(t);
        return project(dt*(h*a-w.s*x+w.c*y));
    };
    auto loops=tube_shadow(p,v,n,r,std::max(64,int(std::ceil(instr::abs(dt)*16))));
    Holes holes;
    int outer=0,part=0;
    for (auto& loop:loops) {
        double sense=0;
        V3 o=loop.front().f(0);
        for (auto& branch:loop) for (int i=0;i<32;++i)
            sense+=dot(cross(branch.f(i/32.)-o,branch.f((i+1)/32.)-o),n);
        if (sense<0) s.part=++part; else ++outer;
        Loop l,u;
        for (auto& branch:loop) {
            Curve f=branch.f;
            auto op=[=](double h0){return [=](double t){V3 q=f(t); return q+((h0-dot(q,e))/dot(n,e))*n;};};
            l.push_back(op(lo)); u.push_back(op(hi));
            strip(s,l.back(),u.back(),branch.surface,true);
        }
        if (sense<0) {s.face(l); s.face(around(u)); s.part=0;}
        else {holes[side^1].push_back(l);holes[side].push_back(around(u));}
    }
    if (outer!=1) refuse("tube shadow without a unique outer boundary");
    block(s,b,holes);
}

} // namespace

void shift(Shell& s,const Recipe& r) {
    const auto& j=*r.tool;
    const V3 d=r.motion.d;
    double l=norm(d);
    if (!(l>0)) refuse("translation of length zero");
    V3 n=unit(d);
    bool block_shape=r.workpiece && is_kind(*r.workpiece,"cuboid");
    Box b=block_shape?read_box(*r.workpiece):Box{};
    bool round=is_kind(j,"round");
    const auto& source=round?j[1]:j;
    if (is_kind(source,"cuboid") || is_kind(source,"polyhedron")) {
        if (r.workpiece && !block_shape) refuse("polyhedron requires a box as workpiece");
        double radius=round?j[2].num():0.;
        if (radius<0) refuse("negative fillet radius");
        polyhedron(s,source,d,radius,block_shape?&b:nullptr);
        return;
    }
    if (!r.workpiece) {
        if (is_kind(j,"torus")) {ring_face(s,read_torus(j),d); return;}
        refuse("free translation requires a convex polyhedron or torus");
    }
    auto& w=*r.workpiece;
    if (!block_shape && !is_kind(w,"cylinder")) refuse("through cut requires a prismatic workpiece or cylinder");
    if (block_shape && is_kind(j,"sweep")) {tube_through(s,b,j,d); return;}
    if (block_shape && is_kind(j,"revolved_profile")) {
        // Axis perpendicular to the motion, entirely through a pair of faces: the prism over the shadow of the
        // meridian.
        for (int k=0;k<3;++k) if (j.size()==4 && upright_pierce(s,b,k,d,j)) return;
        filleted(s,b,j,d);
        return;
    }
    auto g=read_tool(j);
    if (!block_shape) {
        V3 a=w[1].v3(),c=w[2].v3(),x,y;
        if (norm(cross(n,unit(c-a)))>1e-12) refuse("translation oblique to the bar axis");
        double lo=std::min(dot(a,n),dot(c,n)),hi=std::max(dot(a,n),dot(c,n));
        if (!(g.support(n)<lo && l-g.support(-1*n)>hi)) refuse("incomplete through cut of a bar");
        base_perpendicular(n,x,y);
        through(s,r,g,x,y,lo,hi);
        return;
    }
    bool slanted_outer=false;
    for (int k=0;k<3;++k) {
        V3 e=dot(d,b.e[k])<0?-1*b.e[k]:b.e[k];
        double lo=dot(b.o,e)+(dot(e,b.e[k])<0?-b.hi[k]:b.lo[k]),hi=lo+b.size(k);
        if (!(g.support(e)<lo && dot(d,e)-g.support(-1*e)>hi)) continue;
        if (norm(cross(n,e))<1e-12 && !(g.parts.size()==1 && g.parts[0].kind==Part::ellipsoid)) {
            V3 x=b.e[(k+1)%3];
            through(s,r,g,x,cross(n,x),lo,hi);
        } else {
            if (g.parts.size()!=1) refuse("oblique through cut with a compound tool");
            const Part& dl=g.parts[0];
            if (dl.kind==Part::rev && norm(cross(dl.a,n))>1e-12) {
                // A cylinder oblique to the motion: through these two faces if the shadow falls inside them, otherwise
                // a next axis (the tool can pass entirely through the box along more axes).
                if (slanted_cylinder(s,b,k,d,dl)) return;
                slanted_outer=true;
                continue;
            }
            ellipse(s,b,k,d,dl);
        }
        return;
    }
    if (slanted_outer) refuse("oblique through cut: the shadow of the cylinder falls outside the sides of every pair of faces");
    if (is_kind(j,"torus")) {plunge_ring(s,b,read_torus(j),d); return;}
    if (is_kind(j,"cylinder") && instr::abs(dot(n,unit(j[2].v3()-j[1].v3())))>1e-10) {
        plunge_cylinder(s,b,j,d); return;
    }
    if (is_kind(j,"cone") || is_kind(j,"cylinder")) {transverse(s,b,j,d); return;}
    refuse("no complete through cut and no supported end position");
}

} // namespace wkern::body_sweep
