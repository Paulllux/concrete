// Face-by-face builder (Allplan BRep3DBuilder, see concrete.h): vertices, edges, faces with their surface and
// loops, with a validity check. The boundary becomes a hull (rolling_ball::Hull: surfaces, rational edges,
// loops) and that, as when reading STEP, the general B-rep (rolling_ball::solid): planar faces directly, curved
// faces as an exact rational patch with the analytic surface as label.
//
// Exact, not tolerant: every edge begins and ends exactly in its vertices (the curve is made between the
// vertices or trimmed at their foot points) and must lie on the surfaces of its two faces up to the rounding
// bound (1e-10 of the size of the solid). If something lies further off, done() refuses with the reason: repair
// belongs to reading (once, from the surfaces), not in the kernel.
#include "concrete_parity.h"
#include "../src/core/libm.h"
#include <algorithm>
#include <cmath>
#include <map>
#include <set>

namespace concrete {
using namespace parity;
namespace rb=wkern::rolling_ball;
namespace {
using wkern::pi_d;

std::string nr(int i) { return std::to_string(i); }
std::string mm(double x) { char b[40]; std::snprintf(b,sizeof b,"%.3g",x); return b; }

// An arbitrary unit vector perpendicular to n (or the given x, made perpendicular).
P perpendicular(P n,P x) {
    P r=min(x,mul(n,inp(x,n)));
    if (length(r)>1e-12*(1+length(x))) return mul(r,1/length(r));
    const P h=std::abs(n.x)<.9?P{1,0,0}:P{0,1,0};
    return unit(uitp(h,n),"builder");
}

// Knots on [k0, k1] to [0, 1]; clamped (degree + 1 equal end knots).
std::vector<double> normalized(int g,const std::vector<double>& k,std::size_t n,const std::string& what) {
    require(g>=1 && g<=15,what+": degree "+nr(g)+" outside 1..15");
    require(n>std::size_t(g) && k.size()==n+std::size_t(g)+1,what+": "+nr(int(k.size()))+" knots for "+nr(int(n))+" poles of degree "+nr(g));
    for (std::size_t i=1;i<k.size();++i) require(k[i]>=k[i-1],what+": knots not increasing");
    const double a=k.front(),b=k.back();
    require(b>a,what+": empty knot interval");
    for (int i=0;i<=g;++i) require(k[std::size_t(i)]==a && k[k.size()-1-std::size_t(i)]==b,what+": not clamped (periodic or open knot vector)");
    std::vector<double> r;
    for (double x:k) r.push_back(x==a?0.:x==b?1.:(x-a)/(b-a));
    return r;
}

// Elliptic arc counter-clockwise about z from p to q (p == q: full); semi-axes a along x and c.
nurbs::Curve elliptic_arc(NP o,NP z,NP x,double a,double c,NP p,NP q) {
    const NP y=wkern::free11::cross(z,x);
    auto to=[&](NP v) { NP d=v-o; return NP{wkern::free11::dot(d,x)/a,wkern::free11::dot(d,y)/c,0}; };
    auto back=[&](NP u) { return o+x*(a*u.x)+y*(c*u.y); };
    nurbs::Curve k=rb::arc({0,0,0},{0,0,1},to(p),to(q));
    for (auto& v:k.p) v=back(v);
    k.p.front()=p; k.p.back()=q;
    return k;
}

// Closest parameter on a curve: grid, then Newton with the exact second derivative from tangent() at two
// points.
double foot_on(const nurbs::Curve& k,NP q) {
    double t=rb::closest(k,q);
    for (int i=0;i<30;++i) {
        auto [p,d]=k.touch(t);
        const double h=1e-7*(t<.5?1:-1);
        auto [p2,d2]=k.touch(t+h);
        const NP dd=(d2-d)/h;
        const double f=wkern::free11::dot(p-q,d),df=wkern::free11::dot(d,d)+wkern::free11::dot(p-q,dd);
        if (!(std::abs(df)>0)) break;
        const double nt=std::clamp(t-f/df,0.,1.);
        if (std::abs(nt-t)<1e-16) { t=nt; break; }
        t=nt;
    }
    return t;
}

// The kernel's surface (rolling_ball::Surface).
rb::Surface surface(const SurfaceShape& d,const std::string& what) {
    rb::Surface r;
    if (d.kind==FaceKind::bspline) {
        r.kind=rb::Surface::spline;
        auto& l=r.patch;
        require(!d.poles.empty() && !d.poles.front().empty(),what+": B-spline without poles");
        const std::size_t t_now=d.poles.size(),nv=d.poles.front().size();
        l.gu=d.degree_u; l.gv=d.degree_v;
        l.ku=normalized(d.degree_u,d.knots_u,t_now,what+" (u)");
        l.kv=normalized(d.degree_v,d.knots_v,nv,what+" (v)");
        for (std::size_t i=0;i<t_now;++i) {
            require(d.poles[i].size()==nv,what+": irregular pole net");
            auto& row=l.p.emplace_back();
            auto& gew=l.w.emplace_back();
            for (std::size_t j=0;j<nv;++j) {
                row.push_back(np(d.poles[i][j]));
                const double w=d.weights.empty()?1.:d.weights.at(i).at(j);
                require(w>0 && std::isfinite(w),what+": weight not positive");
                gew.push_back(w);
            }
        }
        capture(what,[&]{ l.check(); return 0; });
        return r;
    }
    const P z=unit(d.axis,(what+" (as)").c_str());
    r.o=np(d.o); r.z=np(z); r.x=np(perpendicular(z,d.x));
    switch (d.kind) {
    case FaceKind::plane: r.kind=rb::Surface::plane; break;
    case FaceKind::cylinder:
        require(d.radius>0,what+": cylinder without radius");
        r.kind=rb::Surface::cylinder; r.r=d.radius; break;
    case FaceKind::cone:
        require(d.half_angle>-90 && d.half_angle<90 && d.half_angle!=0,what+": half apex angle outside (-90, 90) or zero");
        require(d.radius>=0,what+": cone with negative radius");
        r.kind=rb::Surface::cone; r.r=d.radius; r.angle=d.half_angle*pi_d/180; break;
    case FaceKind::sphere:
        require(d.radius>0,what+": sphere without radius");
        r.kind=rb::Surface::sphere; r.r=d.radius; break;
    case FaceKind::torus:
        require(d.radius>0 && d.large_radius>0,what+": torus without radii");
        r.kind=rb::Surface::torus; r.r=d.radius; r.R=d.large_radius; break;
    default: require(false,what+": unknown surface");
    }
    return r;
}

double distance(const rb::Surface& d,NP q) {
    NP n;
    const NP v=d.foot(q,n,q);
    return wkern::free11::norm(v-q);
}
}

int Builder::vertex(P p) {
    require(std::isfinite(p.x) && std::isfinite(p.y) && std::isfinite(p.z),"builder: vertex not finite");
    points_.push_back(p);
    return int(points_.size())-1;
}
int Builder::edge(int from,int to,const EdgeShape& v) {
    require(from>=0 && to>=0 && std::size_t(from)<points_.size() && std::size_t(to)<points_.size(),"builder: edge with unknown vertex");
    require(from!=to || v.kind!=EdgeShape::line,"builder: closed straight edge");
    edges_.push_back({from,to,v});
    return int(edges_.size());
}
int Builder::face(const SurfaceShape& d,bool sense) {
    faces_.push_back({d,sense,{}});
    return int(faces_.size())-1;
}
void Builder::loop(int v,const std::vector<int>& r) {
    require(v>=0 && std::size_t(v)<faces_.size(),"builder: loop on unknown face");
    require(!r.empty(),"builder: empty loop");
    for (int i:r) require(i!=0 && std::size_t(std::abs(i))<=edges_.size(),"builder: loop with unknown edge "+nr(i));
    faces_[std::size_t(v)].loops.push_back(r);
}
double Builder::bound() const {
    P lo{1e300,1e300,1e300},hi{-1e300,-1e300,-1e300};
    for (auto& p:points_) {
        lo={std::min(lo.x,p.x),std::min(lo.y,p.y),std::min(lo.z,p.z)};
        hi={std::max(hi.x,p.x),std::max(hi.y,p.y),std::max(hi.z,p.z)};
    }
    const double m=points_.empty()?1.:length(min(hi,lo));
    return 1e-10*std::max(1.,m);
}

namespace {
// The hull and the list of problems.
struct Construction {
    rb::Hull hull;
    std::vector<std::string> error;
    int seams=0;
};

// Seam edges: an edge that runs back and forth in the same loop (a cylinder lateral with a seam, as from a
// conversion or OCCT) drops out; the loop becomes two: A n B -n C -> (C A) and (B). A lateral with a seam is
// then a band with two loops, as Parasolid and the kernel know it.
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

// The axis of a sphere is free: choose one whose poles lie far from the edge (a half sphere from Parasolid
// sometimes has its poles exactly on the boundary circle). Candidates: the given axis, the x axis, the third
// axis and the normals of the face's circle edges; the best has the largest smallest distance from the edge to
// the axis (the first on a tie).
void choose_sphere_axis(rb::Face& w,const rb::Hull& r,const std::vector<std::pair<std::pair<int,int>,EdgeShape>>& edges) {
    // Order: the given axis, then the normals of the circle edges (the edge is then exactly a parallel circle),
    // then the other axes of the surface.
    std::vector<NP> axis{w.d.z};
    std::vector<NP> q;
    for (auto& loop:w.loops) for (int id:loop) {
        const auto& k=r.edges[std::size_t(std::abs(id)-1)].k;
        for (int i=0;i<16;++i) q.push_back(k(i/16.));
        const auto& v=edges[std::size_t(std::abs(id)-1)].second;
        if (v.kind==EdgeShape::circle && length(v.axis)>0) axis.push_back(np(mul(v.axis,1/length(v.axis))));
    }
    axis.push_back(w.d.x);
    axis.push_back(wkern::free11::cross(w.d.z,w.d.x));
    double best=-1;
    NP pick=w.d.z;
    for (auto a:axis) {
        double m=1e300;
        for (auto p:q) {
            const NP d=p-w.d.o;
            m=std::min(m,wkern::free11::norm(d-a*wkern::free11::dot(d,a)));
        }
        if (m>best*(1+1e-9)) { best=m; pick=a; }
    }
    if (!(pick==w.d.z)) {
        w.d.z=pick;
        w.d.x=np(perpendicular(cp(pick),cp(w.d.x)));
    }
}
}

static Construction construction(const std::vector<P>& points,
                     const std::vector<std::pair<std::pair<int,int>,EdgeShape>>& edges,
                     const std::vector<std::pair<std::pair<SurfaceShape,bool>,std::vector<std::vector<int>>>>& faces,
                     double tol) {
    Construction o;
    auto& r=o.hull;
    for (auto& p:points) r.points.push_back(np(p));
    // Edges: the curve exactly from vertex to vertex.
    for (std::size_t i=0;i<edges.size();++i) {
        const auto& [vn,v]=edges[i];
        const int a=vn.first,b=vn.second;
        const NP pa=r.points[std::size_t(a)],pb=r.points[std::size_t(b)];
        const std::string what="edge "+nr(int(i+1));
        nurbs::Curve k;
        try {
            switch (v.kind) {
            case EdgeShape::line:
                require(wkern::free11::norm(pb-pa)>tol,what+": line between coincident vertices");
                k=nurbs::line(pa,pb);
                break;
            case EdgeShape::circle:
            case EdgeShape::ellipse: {
                const P n=unit(v.axis,(what+" (normal)").c_str());
                const bool circle=v.kind==EdgeShape::circle;
                const double a1=v.radius,a2=circle?v.radius:v.small_radius;
                require(a1>0 && a2>0,what+": radius not positive");
                const P x=perpendicular(n,v.x);
                const P y=uitp(n,x);
                for (int h:{a,b}) {
                    const P d=min(points[std::size_t(h)],v.o);
                    const double ex=inp(d,x)/a1,ey=inp(d,y)/a2;
                    const double error=std::max(std::abs(inp(d,n)),std::abs(std::sqrt(ex*ex+ey*ey)-1)*a1);
                    require(error<=tol,what+": vertex "+nr(h)+" "+mm(error)+" mm off the "+(circle?"circle":"ellipse"));
                }
                k=circle?rb::arc(np(v.o),np(n),pa,pb):elliptic_arc(np(v.o),np(n),np(x),a1,a2,pa,pb);
                k.p.front()=pa; k.p.back()=pb;
                break;
            }
            case EdgeShape::spline: {
                require(!v.poles.empty(),what+": spline without poles");
                nurbs::Curve s;
                s.g=v.degree;
                s.k=normalized(v.degree,v.knots,v.poles.size(),what);
                for (auto& p:v.poles) s.p.push_back(np(p));
                if (v.weights.empty()) s.w.assign(s.p.size(),1.);
                else {
                    require(v.weights.size()==v.poles.size(),what+": weights and poles differ in number");
                    for (double w:v.weights) { require(w>0 && std::isfinite(w),what+": weight not positive"); s.w.push_back(w); }
                }
                if (a==b) {
                    const double f=std::max(wkern::free11::norm(s.p.front()-pa),wkern::free11::norm(s.p.back()-pa));
                    require(f<=tol,what+": closed spline begins or ends "+mm(f)+" mm off its vertex");
                    k=s;
                } else {
                    const double ta=foot_on(s,pa),tb=foot_on(s,pb);
                    const double fa=wkern::free11::norm(s(ta)-pa),fb=wkern::free11::norm(s(tb)-pb);
                    require(fa<=tol && fb<=tol,what+": vertex "+mm(std::max(fa,fb))+" mm off the spline");
                    require(std::abs(tb-ta)>1e-12,what+": vertices at the same place on the spline");
                    k=ta<tb?rb::subcurve(s,ta,tb):nurbs::times(rb::subcurve(s,tb,ta));
                }
                k.p.front()=pa; k.p.back()=pb;
                break;
            }
            }
        } catch (const std::exception& e) {
            o.error.push_back(e.what());
            k=nurbs::line(pa,a==b?pa+NP{1,0,0}:pb); // placeholder: the check goes on
        }
        r.edges.push_back({a,b,k});
    }
    // Use: every edge exactly once in each direction; loops connected.
    std::vector<int> forward(edges.size(),0),back(edges.size(),0);
    for (std::size_t f=0;f<faces.size();++f) {
        const auto& loops=faces[f].second;
        if (loops.empty()) o.error.push_back("face "+nr(int(f))+": no loops");
        for (std::size_t l=0;l<loops.size();++l) {
            const auto& loop=loops[l];
            for (std::size_t j=0;j<loop.size();++j) {
                const int id=loop[j],nid=loop[(j+1)%loop.size()];
                auto& e=r.edges[std::size_t(std::abs(id)-1)];
                auto& en=r.edges[std::size_t(std::abs(nid)-1)];
                (id>0?forward:back)[std::size_t(std::abs(id)-1)]++;
                const int end=id>0?e.b:e.a,begin=nid>0?en.a:en.b;
                if (end!=begin) o.error.push_back("face "+nr(int(f))+" loop "+nr(int(l))+": edge "+nr(id)+" does not connect to edge "+nr(nid));
            }
        }
    }
    for (std::size_t i=0;i<edges.size();++i)
        if (forward[i]!=1 || back[i]!=1)
            o.error.push_back("edge "+nr(int(i+1))+": "+nr(forward[i])+" times forward and "+nr(back[i])+" times backward (expected 1 and 1)");
    // Surfaces, and every edge on the surfaces of its faces.
    for (std::size_t f=0;f<faces.size();++f) {
        const std::string what="face "+nr(int(f));
        rb::Face w;
        try { w.d=surface(faces[f].first.first,what); }
        catch (const std::exception& e) { o.error.push_back(e.what()); continue; }
        w.sense=faces[f].first.second;
        w.loops=faces[f].second;
        double worst=0;
        int which=0;
        for (auto& loop:w.loops) for (int id:loop) {
            const auto& k=r.edges[std::size_t(std::abs(id)-1)].k;
            int cells=0;
            for (std::size_t j=1;j<k.k.size();++j) cells+=k.k[j]>k.k[j-1];
            const int n=std::max(16,8*cells);
            for (int j=0;j<=n;++j) {
                double d=0;
                try { d=distance(w.d,k(double(j)/n)); }
                catch (const std::exception&) { d=INFINITY; }
                if (!(d<=worst)) { worst=d; which=id; }
            }
        }
        if (!(worst<=tol)) o.error.push_back(what+": edge "+nr(std::abs(which))+" lies "+mm(worst)+" mm off the surface (bound "+mm(tol)+" mm)");
        w.loops=without_seams(std::move(w.loops),o.seams);
        if (w.d.kind==rb::Surface::sphere) choose_sphere_axis(w,r,edges);
        r.faces.push_back(std::move(w));
    }
    return o;
}

std::vector<std::string> Builder::validation() const {
    std::vector<std::pair<std::pair<int,int>,EdgeShape>> rb_;
    for (auto& e:edges_) rb_.push_back({{e.from,e.to},e.shape});
    std::vector<std::pair<std::pair<SurfaceShape,bool>,std::vector<std::vector<int>>>> vl;
    for (auto& v:faces_) vl.push_back({{v.surface,v.sense},v.loops});
    auto o=construction(points_,rb_,vl,bound());
    if (faces_.empty()) o.error.push_back("no faces");
    return o.error;
}

Solid Builder::done() const {
    std::vector<std::pair<std::pair<int,int>,EdgeShape>> rb_;
    for (auto& e:edges_) rb_.push_back({{e.from,e.to},e.shape});
    std::vector<std::pair<std::pair<SurfaceShape,bool>,std::vector<std::vector<int>>>> vl;
    for (auto& v:faces_) vl.push_back({{v.surface,v.sense},v.loops});
    auto o=construction(points_,rb_,vl,bound());
    require(!faces_.empty(),"builder: no faces");
    if (!o.error.empty()) throw Error("builder: "+o.error.front()+(o.error.size()>1?" (and "+nr(int(o.error.size()-1))+" more)":""));
    auto g=capture("builder",[&]{ return rb::solid(o.hull); });
    auto l=capture("builder",[&]{ return free_solid(std::move(g)); });
    // Orientation from the quadrature (not from a mesh: that can refuse by itself).
    const auto& s=shape(l,"builder");
    double volume=0;
    try { volume=s.measure_and_triangulate(false).m.v; }
    catch (const std::exception& e) {
        if (!mentions(e.what(),{"positive volume"})) throw Error(std::string("builder: ")+e.what());
    }
    require(volume>0,"builder: faces oriented inward (negative volume)");
    return l;
}

Mass mass_quadrature(const Solid& l) {
    require(!l.empty(),"mass: empty solid");
    const auto& t=*l.state();
    if (t.brep || t.model) return l.mass();
    require(!t.open,"mass: open sheet solid");
    const auto& g=*t.shell;
    Mass m;
    capture("mass",[&]{
        const auto b=g.measure_and_triangulate(false);
        m.volume=b.m.v; m.total_area=b.m.a; m.volume_error=b.m.dv+g.deviation*b.m.a; m.area_error=b.m.da; // deviation: approximated faces, fitted curves
        const auto q=g.moment();
        m.centroid={q.x/m.volume,q.y/m.volume,q.z/m.volume};
        m.exact=false; // inertia not computed
        return 0;
    });
    return m;
}

} // namespace concrete
