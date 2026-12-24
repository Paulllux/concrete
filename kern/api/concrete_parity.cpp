// Allplan parity: construction, booleans with lists, cutting and splitting, open faces (see concrete.h and
// docs/ALLPLAN_API.md). Every operation is composed of general kernel operations:
//   - patches::boolean (with options: separate parts, an open sheet solid as tool, imprint);
//   - nurbs::Solid (faces, patches, ruled surfaces), rolling_ball, noffset::shell;
//   - the exact kernel via the existing API (Solid::block, intersection, shell ...).
#include "concrete_parity.h"
#include "../src/offset/offset.h"
#include "../src/io/step.h"
#include "../src/core/libm.h"
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <functional>
#include <map>
#include <optional>

namespace concrete {
namespace parity {

double length(P a) { return std::sqrt(inp(a,a)); }
P unit(P a,const char* what) {
    const double l=length(a);
    if (!(l>0) || !std::isfinite(l)) throw Error(std::string(what)+": zero direction");
    return mul(a,1/l);
}
void require(bool ok,const std::string& reason) { if (!ok) throw Error(reason); }

namespace {
using wkern::free11::Patch;
using Row=std::vector<double>;

// ---------------------------------------------------------------- B-splines in homogeneous coordinates
using H=std::array<double,4>; // x w, y w, z w, w
H hom(NP p,double w) { return {p.x*w,p.y*w,p.z*w,w}; }
NP cart(const H& h) { return {h[0]/h[3],h[1]/h[3],h[2]/h[3]}; }
H mix(const H& a,const H& b,double t) { H r; for (int i=0;i<4;++i) r[i]=(1-t)*a[i]+t*b[i]; return r; }

struct HCurve { int g; Row k; std::vector<H> p; };
HCurve to_h(const nurbs::Curve& c) {
    HCurve h{c.g,c.k,{}};
    for (std::size_t i=0;i<c.p.size();++i) h.p.push_back(hom(c.p[i],c.w[i]));
    return h;
}
nurbs::Curve out_h(const HCurve& h) {
    nurbs::Curve c;
    c.g=h.g; c.k=h.k;
    for (auto& q:h.p) { c.p.push_back(cart(q)); c.w.push_back(q[3]); }
    return c;
}
// Insert one knot t (Boehm).
void insert(HCurve& c,double t) {
    const int p=c.g;
    const int n=int(c.p.size())-1;
    int s=p;
    while (s<n && c.k[std::size_t(s+1)]<=t) ++s;
    std::vector<H> q(c.p.size()+1);
    for (int i=0;i<=n+1;++i) {
        if (i<=s-p) q[std::size_t(i)]=c.p[std::size_t(i)];
        else if (i>s) q[std::size_t(i)]=c.p[std::size_t(i-1)];
        else {
            const double d=c.k[std::size_t(i+p)]-c.k[std::size_t(i)];
            const double a=d>0?(t-c.k[std::size_t(i)])/d:0;
            q[std::size_t(i)]=mix(c.p[std::size_t(i-1)],c.p[std::size_t(i)],a);
        }
    }
    c.p=std::move(q);
    c.k.insert(c.k.begin()+s+1,t);
}
// Bézier pieces between the breakpoints (those of the curve and extra), each raised to degree p.
std::vector<std::vector<H>> bezier_pieces(HCurve c,const Row& fractions,int p) {
    Row all;
    for (double t:c.k) if (t>0 && t<1) all.push_back(t);
    for (double t:fractions) if (t>0 && t<1) all.push_back(t);
    std::stable_sort(all.begin(),all.end());
    Row distinct;
    for (double t:all) if (distinct.empty() || t>distinct.back()) distinct.push_back(t);
    for (double t:distinct) {
        int m=int(std::count(c.k.begin(),c.k.end(),t));
        while (m<c.g) { insert(c,t); ++m; }
    }
    std::vector<std::vector<H>> out;
    for (std::size_t j=0;j*std::size_t(c.g)+std::size_t(c.g)<c.p.size();++j) {
        std::vector<H> b(c.p.begin()+std::ptrdiff_t(j*std::size_t(c.g)),c.p.begin()+std::ptrdiff_t(j*std::size_t(c.g)+std::size_t(c.g)+1));
        // Degree elevation by one, up to p.
        while (int(b.size())-1<p) {
            const int n=int(b.size())-1;
            std::vector<H> e(b.size()+1);
            e.front()=b.front(); e.back()=b.back();
            for (int i=1;i<=n;++i) e[std::size_t(i)]=mix(b[std::size_t(i)],b[std::size_t(i-1)],double(i)/(n+1));
            b=std::move(e);
        }
        out.push_back(std::move(b));
    }
    return out;
}
Row break_points(const nurbs::Curve& c) {
    Row b;
    for (double t:c.k) if (t>0 && t<1 && (b.empty() || t>b.back())) b.push_back(t);
    return b;
}
} // namespace
std::vector<nurbs::Curve> cut(const nurbs::Curve& c,const std::vector<double>& at) {
    HCurve h=to_h(c);
    for (double t:at) for (auto m=std::count(h.k.begin(),h.k.end(),t);m<h.g;++m) insert(h,t);
    std::vector<nurbs::Curve> out;
    const std::size_t p=std::size_t(h.g);
    double from=0;
    std::size_t first=0; // the pole at `from`
    for (std::size_t i=0;i<=at.size();++i) {
        const double to=i<at.size()?at[i]:1;
        const std::size_t last=std::size_t(std::find(h.k.begin()+1,h.k.end(),to)-h.k.begin())-1;
        HCurve q{h.g,Row(p+1,0.),{h.p.begin()+std::ptrdiff_t(first),h.p.begin()+std::ptrdiff_t(last)+1}};
        for (double t:h.k) if (t>from && t<to) q.k.push_back((t-from)/(to-from));
        q.k.insert(q.k.end(),p+1,1.);
        out.push_back(out_h(q));
        from=to; first=last;
    }
    return out;
}
namespace {
// Two curves with the same degree and knots (same shape): piecewise Bézier on the union of the breakpoints.
std::pair<nurbs::Curve,nurbs::Curve> compatible(const nurbs::Curve& a,const nurbs::Curve& b) {
    if (a.g==b.g && a.k==b.k) return {a,b};
    const int p=std::max(a.g,b.g);
    Row br=break_points(a);
    for (double t:break_points(b)) br.push_back(t);
    std::stable_sort(br.begin(),br.end());
    Row u;
    for (double t:br) if (u.empty() || t>u.back()) u.push_back(t);
    auto make=[&](const nurbs::Curve& c) {
        auto st=bezier_pieces(to_h(c),u,p);
        HCurve h;
        h.g=p;
        h.k.assign(std::size_t(p+1),0.);
        for (double t:u) h.k.insert(h.k.end(),std::size_t(p),t);
        h.k.insert(h.k.end(),std::size_t(p+1),1.);
        h.p.push_back(st.front().front());
        for (auto& s:st) h.p.insert(h.p.end(),s.begin()+1,s.end());
        return out_h(h);
    };
    return {make(a),make(b)};
}

// ---------------------------------------------------------------- open faces
void check_open(const nurbs::Solid& g) {
    require(!g.fields.empty(),"empty sheet solid");
    std::vector<int> forward(g.edges.size()),back(g.edges.size());
    for (auto& v:g.fields) for (auto& loop:v.loops) {
        require(!loop.empty(),"empty loop");
        for (std::size_t i=0;i<loop.size();++i) {
            const int id=loop[i],nx=loop[(i+1)%loop.size()];
            const auto& e=g.edges.at(std::size_t(std::abs(id)-1));
            const auto& f=g.edges.at(std::size_t(std::abs(nx)-1));
            require((id>0?e.b:e.a)==(nx>0?f.a:f.b),"edges in a loop do not connect");
            require(++(id>0?forward:back)[std::size_t(std::abs(id)-1)]==1,"edge used twice in the same direction");
        }
    }
}

// Winding number of a closed mesh about q (sum of the solid angles).
double winding(const Display& w,P q) {
    double sum=0;
    auto pt=[&](std::uint32_t i){ return P{w.points[3*i]-q.x,w.points[3*i+1]-q.y,w.points[3*i+2]-q.z}; };
    for (std::size_t t=0;t+2<w.triangles.size();t+=3) {
        const P a=pt(w.triangles[t]),b=pt(w.triangles[t+1]),c=pt(w.triangles[t+2]);
        const double la=length(a),lb=length(b),lc=length(c);
        const double numerator=inp(a,uitp(b,c));
        const double denominator=la*lb*lc+inp(a,b)*lc+inp(b,c)*la+inp(c,a)*lb;
        sum+=2*wkern::dmath::atan2(numerator,denominator);
    }
    return sum/(4*3.14159265358979323846);
}
double size(const nurbs::Solid& g) {
    NP lo=g.points.front(),hi=lo;
    for (auto& e:g.edges) for (auto& q:e.curve.p) {
        lo={std::min(lo.x,q.x),std::min(lo.y,q.y),std::min(lo.z,q.z)};
        hi={std::max(hi.x,q.x),std::max(hi.y,q.y),std::max(hi.z,q.z)};
    }
    return std::max(1e-9,wkern::free11::norm(hi-lo));
}
// The faces of a part renumbered (points and edges in their original order).
nurbs::Solid cutout(const nurbs::Solid& g,const std::vector<std::size_t>& faces) {
    std::vector<int> rib(g.edges.size(),0);
    for (auto f:faces) for (auto& l:g.fields[f].loops) for (int id:l) rib[std::size_t(std::abs(id)-1)]=1;
    std::vector<int> pt(g.points.size(),-1);
    nurbs::Solid d;
    for (std::size_t i=0;i<g.edges.size();++i) if (rib[i]) { pt[g.edges[i].a]=1; pt[g.edges[i].b]=1; }
    for (std::size_t i=0;i<g.points.size();++i) if (pt[i]>=0) { pt[i]=int(d.points.size()); d.points.push_back(g.points[i]); }
    int n=0;
    for (std::size_t i=0;i<g.edges.size();++i) if (rib[i]) {
        rib[i]=++n;
        auto e=g.edges[i];
        e.a=wkern::Id(pt[e.a]); e.b=wkern::Id(pt[e.b]);
        d.edges.push_back(std::move(e));
    }
    for (auto f:faces) {
        auto v=g.fields[f];
        for (auto& l:v.loops) for (int& id:l) id=id>0?rib[std::size_t(id-1)]:-rib[std::size_t(-id-1)];
        for (int& id:v.side) if (id) id=id>0?rib[std::size_t(id-1)]:-rib[std::size_t(-id-1)];
        d.fields.push_back(std::move(v));
    }
    d.deviation=g.deviation;
    return d;
}
} // namespace

namespace {
// Gauss-Legendre with 16 points on [0, 1].
const std::vector<std::array<double,2>>& gauss16() {
    static const std::vector<std::array<double,2>> g=[]{
        const int n=16;
        std::vector<std::array<double,2>> r;
        for (int i=1;i<=n;++i) {
            double x=wkern::dmath::cos(wkern::pi_d*(i-.25)/(n+.5)),d=0;
            for (int it=0;it<100;++it) {
                double p0=1,p1=x;
                for (int k=2;k<=n;++k) { const double p2=((2*k-1)*x*p1-(k-1)*p0)/k; p0=p1; p1=p2; }
                d=n*(x*p1-p0)/(x*x-1);
                const double dx=p1/d;
                x-=dx;
                if (std::abs(dx)<1e-16) break;
            }
            r.push_back({(1-x)/2,1/((1-x*x)*d*d)});
        }
        return r;
    }();
    return g;
}
Row span(const Row& k) {
    Row s;
    for (double t:k) if (s.empty() || t>s.back()) s.push_back(t);
    return s;
}
}

void open_size(const nurbs::Solid& g,Mass& m) {
    double A=0;
    P S{};
    bool exact=true;
    std::vector<int> approximated;
    for (std::size_t f=0;f<g.fields.size();++f) {
        const auto& v=g.fields[f];
        if (!v.patch.gu && !v.radius) {
            // Planar face: A = 1/2 sum over the loops of ((C - c) x C') . n.
            const NP n=v.n/wkern::free11::norm(v.n);
            double a=0;
            for (auto& loop:v.loops) for (int id:loop) {
                const auto& k=g.edges[std::size_t(std::abs(id)-1)].curve;
                const Row sp=span(k.k);
                double r=0;
                for (std::size_t i=0;i+1<sp.size();++i) for (auto& [t,w]:gauss16()) {
                    const double x=sp[i]+(sp[i+1]-sp[i])*t;
                    const auto [p,d]=k.touch(x);
                    r+=w*(sp[i+1]-sp[i])*wkern::free11::dot(wkern::free11::cross(p-v.c,d),n);
                }
                a+=id>0?r:-r;
            }
            A+=a/2;
        } else if (v.patch.gu && v.complete) {
            const Row su=span(v.patch.ku),sv=span(v.patch.kv);
            for (std::size_t i=0;i+1<su.size();++i) for (std::size_t j=0;j+1<sv.size();++j)
                for (auto& [x,wx]:gauss16()) for (auto& [y,wy]:gauss16()) {
                    const double du=su[i+1]-su[i],dv=sv[j+1]-sv[j];
                    const auto J=v.patch(su[i]+du*x,sv[j]+dv*y);
                    const double d=wkern::free11::norm(wkern::free11::cross(J.du,J.dv))*wx*wy*du*dv;
                    A+=d; S=plus(S,mul(cp(J.p),d));
                }
        } else { exact=false; approximated.push_back(int(f)); }
    }
    double error=1e-13*A;
    if (!approximated.empty()) {
        // The area by quadrature along the edges; the mesh gives the centroid, and the area where the quadrature refuses.
        nurbs::Solid part=g;
        part.fields.clear();
        for (int f:approximated) part.fields.push_back(g.fields[std::size_t(f)]);
        std::optional<wkern::nurbs::Build> size_of;
        try { size_of=part.measure_faces(); } catch (const wkern::Unsupported&) {}
        double mesh=0;
        P moment{};
        const auto w=remesh(g,1e-5*size(g));
        for (auto& f:w.faces) if (std::find(approximated.begin(),approximated.end(),f.id)!=approximated.end())
            for (std::uint32_t t=f.first;t<f.first+f.count;++t) {
                auto q=[&](std::uint32_t k){ return P{w.points[3*k],w.points[3*k+1],w.points[3*k+2]}; };
                const P a=q(w.triangles[3*t]),b=q(w.triangles[3*t+1]),c=q(w.triangles[3*t+2]);
                const double d=length(uitp(min(b,a),min(c,a)))/2;
                mesh+=d; moment=plus(moment,mul(plus(a,plus(b,c)),d/3));
            }
        const double area=size_of?size_of->m.a:mesh;
        A+=area; S=plus(S,mul(moment,area/mesh));
        error=size_of?1e-13*A+size_of->m.da:1e-4*A;
    }
    m.volume=0; m.volume_error=0;
    m.area=A;
    m.area_error=error;
    m.exact=exact;
    if (A>0) m.centroid=mul(S,1/A);
}

double directed_volume(const nurbs::Solid& g) {
    const auto w=remesh(g,1e-3*size(g));
    double v=0;
    auto pt=[&](std::uint32_t i){ return P{w.points[3*i],w.points[3*i+1],w.points[3*i+2]}; };
    for (std::size_t t=0;t+2<w.triangles.size();t+=3)
        v+=inp(pt(w.triangles[t]),uitp(pt(w.triangles[t+1]),pt(w.triangles[t+2])))/6;
    return v;
}

std::vector<nurbs::Solid> split(nurbs::Solid g) {
    const std::size_t n=g.fields.size();
    std::vector<std::size_t> group(n);
    for (std::size_t i=0;i<n;++i) group[i]=i;
    auto locate=[&](std::size_t i){ while (group[i]!=i) i=group[i]=group[group[i]]; return i; };
    std::vector<std::size_t> first(g.edges.size(),n);
    for (std::size_t j=0;j<n;++j) for (auto& l:g.fields[j].loops) for (int id:l) {
        auto& e=first[std::size_t(std::abs(id)-1)];
        if (e==n) e=j;
        else { const auto a=locate(j),b=locate(e); if (a!=b) group[std::max(a,b)]=std::min(a,b); }
    }
    std::map<std::size_t,std::vector<std::size_t>> comp;
    for (std::size_t j=0;j<n;++j) comp[locate(j)].push_back(j);
    if (comp.size()==1 && g.cavities.empty()) {
        g.parts=false;
        std::vector<nurbs::Solid> whole;
        whole.push_back(std::move(g));
        return whole;
    }
    std::vector<nurbs::Solid> outer,cavities;
    std::vector<double> vb,vh;
    for (auto& [w,faces]:comp) {
        auto d=cutout(g,faces);
        const double v=directed_volume(d);
        if (v>=0) { outer.push_back(std::move(d)); vb.push_back(v); }
        else { cavities.push_back(std::move(d)); vh.push_back(v); }
    }
    require(!outer.empty(),"only inward-oriented shells");
    std::vector<std::vector<std::size_t>> in(outer.size());
    if (!cavities.empty()) {
        std::vector<Display> mesh;
        for (auto& b:outer) mesh.push_back(remesh(b,1e-3*size(b)));
        for (std::size_t h=0;h<cavities.size();++h) {
            const P q=cp(cavities[h].points.front());
            std::size_t best=outer.size();
            for (std::size_t b=0;b<outer.size();++b)
                if (std::abs(winding(mesh[b],q))>.5 && (best==outer.size() || vb[b]<vb[best])) best=b;
            require(best<outer.size(),"cavity outside every part");
            in[best].push_back(h);
        }
    }
    std::vector<nurbs::Solid> out;
    for (std::size_t b=0;b<outer.size();++b) {
        if (in[b].empty()) { out.push_back(std::move(outer[b])); continue; }
        std::vector<nurbs::Solid> st{outer[b]};
        std::vector<wkern::Id> bound;
        std::size_t f=outer[b].fields.size();
        for (auto h:in[b]) { bound.push_back(wkern::Id(f)); f+=cavities[h].fields.size(); st.push_back(cavities[h]); }
        auto d=wkern::patches::together(st);
        d.cavities=bound;
        d.check();
        out.push_back(std::move(d));
    }
    return out;
}

nurbs::Solid pack(nurbs::Solid g,const char* what) {
    require(!g.fields.empty(),std::string(what)+": empty solid");
    auto d=split(std::move(g));
    if (d.size()==1) return std::move(d.front());
    for (auto& x:d) require(x.cavities.empty(),std::string(what)+": separate parts with cavities in one solid (use parts)");
    auto s=wkern::patches::together(d);
    s.parts=true;
    s.check();
    return s;
}

nurbs::Solid box(P o,P ex,P ey,P ez,double a,double b,double c) {
    auto q=[&](int i,int j,int k){ return np(plus(o,plus(mul(ex,a*i),plus(mul(ey,b*j),mul(ez,c*k))))); };
    auto face=[&](std::array<NP,4> h,nurbs::Solid& g) {
        nurbs::Loop l;
        for (int i=0;i<4;++i) l.push_back(nurbs::line(h[std::size_t(i)],h[std::size_t((i+1)%4)]));
        g.face(l);
    };
    nurbs::Solid g;
    face({q(0,0,0),q(0,1,0),q(1,1,0),q(1,0,0)},g);
    face({q(0,0,1),q(1,0,1),q(1,1,1),q(0,1,1)},g);
    face({q(0,0,0),q(1,0,0),q(1,0,1),q(0,0,1)},g);
    face({q(0,1,0),q(0,1,1),q(1,1,1),q(1,1,0)},g);
    face({q(0,0,0),q(0,0,1),q(0,1,1),q(0,1,0)},g);
    face({q(1,0,0),q(1,1,0),q(1,1,1),q(1,0,1)},g);
    g.check();
    return g;
}

nurbs::Curve kernel(const Curve& k) {
    require(k.degree>=1 && k.degree<=15,"curve: degree 1 to 15");
    const std::size_t n=k.poles.size();
    require(n>std::size_t(k.degree),"curve: too few poles for the degree");
    nurbs::Curve c;
    c.g=k.degree;
    for (auto& p:k.poles) {
        require(std::isfinite(p.x) && std::isfinite(p.y) && std::isfinite(p.z) && length(p)<=1e5,
            "curve: pole not finite or further than 100 m from the origin");
        c.p.push_back(np(p));
    }
    if (k.weights.empty()) c.w.assign(n,1.);
    else {
        require(k.weights.size()==n,"curve: one weight per pole");
        for (double w:k.weights) require(w>0 && std::isfinite(w),"curve: weight must be positive");
        c.w=k.weights;
    }
    if (k.knots.empty()) {
        c.k.assign(std::size_t(k.degree+1),0.);
        const std::size_t inner=n-std::size_t(k.degree)-1;
        for (std::size_t i=1;i<=inner;++i) c.k.push_back(double(i)/double(inner+1));
        c.k.insert(c.k.end(),std::size_t(k.degree+1),1.);
    } else {
        require(k.knots.size()==n+std::size_t(k.degree)+1,"curve: knot vector with poles + degree + 1 values");
        c.k=k.knots;
        require(std::is_sorted(c.k.begin(),c.k.end()),"curve: knots not ascending");
        for (int i=0;i<=k.degree;++i) require(c.k[std::size_t(i)]==0 && c.k[c.k.size()-1-std::size_t(i)]==1,
                                         "curve: knots clamped on [0, 1]");
        for (std::size_t i=1;i<n;++i) require(c.k[i]<c.k[i+std::size_t(k.degree)],"curve: too many equal knots");
    }
    return c;
}
std::vector<nurbs::Curve> kernel(const Path& path) {
    require(!path.empty(),"empty path");
    std::vector<nurbs::Curve> out;
    for (auto& k:path) out.push_back(kernel(k));
    for (std::size_t i=1;i<out.size();++i)
        require(wkern::free11::norm(out[i].p.front()-out[i-1].p.back())<=1e-9*std::max(1.,wkern::free11::norm(out[i].p.front())),
            "path: curves do not connect");
    for (auto& k:out) k.p.front()=k.p.front(); // end points stay as given
    for (std::size_t i=1;i<out.size();++i) out[i].p.front()=out[i-1].p.back();
    return out;
}
Curve api(const nurbs::Curve& c) {
    Curve k;
    k.degree=c.g; k.knots=c.k; k.weights=c.w;
    for (auto& p:c.p) k.poles.push_back(cp(p));
    return k;
}
bool closed(const Path& p) {
    if (p.empty()) return false;
    return length(min(p.back().end(),p.front().start()))<=1e-9*std::max(1.,length(p.front().start()));
}

namespace {
// Where a curve has to be cut before it sweeps a patch: at a crease, and halfway when it is closed.
std::vector<double> cuts(const nurbs::Curve& c) {
    std::vector<double> at;
    const bool closed=wkern::free11::norm(c.p.back()-c.p.front())<=nurbs::Solid::resolution;
    for (std::size_t i=std::size_t(c.g)+1;i<c.p.size();++i) {
        const double t=c.k[i];
        if (c.k[i-1]==t || std::count(c.k.begin(),c.k.end(),t)<c.g) continue;
        const NP u=c.p[i]-c.p[i-1],v=c.p[i-1]-c.p[i-2]; // from and to the pole at t
        const bool smooth=wkern::free11::norm(wkern::free11::cross(u,v))<=1e-9*wkern::free11::norm(u)*wkern::free11::norm(v) && wkern::free11::dot(u,v)>0;
        if (!smooth || (closed && t==.5)) at.push_back(t);
    }
    if (closed && std::find(at.begin(),at.end(),.5)==at.end()) at.insert(std::upper_bound(at.begin(),at.end(),.5),.5);
    return at;
}
}
std::vector<nurbs::Curve> spans(const nurbs::Curve& c) {
    std::vector<double> at;
    for (double t:c.k) if (t>0 && t<1 && (at.empty() || t>at.back())) at.push_back(t);
    return cut(c,at);
}
std::vector<Arc> smooth_pieces(const nurbs::Curve& k,double size) {
    std::vector<Arc> out;
    for (auto& c:cut(k,cuts(k))) {
        Arc a{c,{},0};
        std::vector<NP> q;
        for (int i=0;i<=16;++i) q.push_back(c(i/16.));
        if (const auto s=wkern::rolling_ball::recognize(q,1e-13*std::max(1.,size));s.kind==2) { a.m=s.c; a.r=s.R; }
        else if (s.kind==1) a.c=nurbs::line(c.p.front(),c.p.back());
        out.push_back(std::move(a));
    }
    return out;
}

PlanarLoops planar_loops(const std::vector<Path>& edges,const std::string& what) {
    auto require=[&](bool ok,const char* reason) { parity::require(ok,what+": "+reason); };
    require(!edges.empty(),"no boundary");
    PlanarLoops f;
    for (std::size_t j=0;j<edges.size();++j) {
        require(closed(edges[j]),j?"hole not closed":"boundary not closed");
        auto loop=kernel(edges[j]);
        loop.back().p.back()=loop.front().p.front();
        // Normal (Newell) and planarity over sampled points.
        std::vector<NP> q;
        for (auto& k:loop) for (int i=0;i<16;++i) q.push_back(k(i/16.));
        NP n{},c{};
        for (std::size_t i=0;i<q.size();++i) { n=n+wkern::free11::cross(q[i],q[(i+1)%q.size()]); c=c+q[i]; }
        if (!j) {
            const double ln=wkern::free11::norm(n);
            require(ln>0,"boundary without area");
            f.c=c/double(q.size());
            f.n=n/ln;
            for (auto& x:q) f.size=std::max(f.size,wkern::free11::norm(x-f.c));
        } else if (wkern::free11::dot(n,f.n)>0) loop=nurbs::times(loop);
        for (auto& k:loop) for (auto& x:k.p) require(std::abs(wkern::free11::dot(x-f.c,f.n))<=1e-9*f.size,"boundary not in one plane");
        f.loops.push_back(std::move(loop));
    }
    return f;
}

Solid free_solid(nurbs::Solid g,bool open) {
    auto t=std::make_shared<State>();
    if (open) check_open(g); else g.check();
    t->open=open;
    t->shell=std::make_shared<const nurbs::Solid>(std::move(g));
    return Solid(t);
}
const nurbs::Solid& shape(const Solid& l,const char* what) {
    require(l.state()!=nullptr,std::string(what)+": empty solid");
    return shell_of(*l.state());
}
wkern::rolling_ball::Hull hull(const nurbs::Solid& g) {
    return wkern::rolling_ball::read_step_text(wkern::step_text(g),true);
}
} // namespace parity

using namespace parity;

// ---------------------------------------------------------------- curves
Curve Curve::line(P a,P b) {
    require(length(min(b,a))>0,"line: two equal points");
    Curve k;
    k.degree=1; k.poles={a,b};
    return k;
}
Curve Curve::arc(P m,P axis,P begin,double degrees) {
    const P n=unit(axis,"arc");
    require(degrees>0 && degrees<=360,"arc: angle between 0 and 360 degrees");
    const P r=min(begin,m);
    const double rho=length(r);
    require(rho>0,"arc: begin at the center");
    require(std::abs(inp(r,n))<=1e-9*rho,"arc: begin not in the plane perpendicular to the axis");
    P end=begin;
    if (degrees<360) {
        const double a=degrees*wkern::pi_d/180,c=wkern::dmath::cos(a),s=wkern::dmath::sin(a);
        end=plus(m,plus(mul(r,c),mul(uitp(n,r),s)));
    }
    return api(capture("arc",[&]{ return wkern::rolling_ball::arc(np(m),np(n),np(begin),np(end)); }));
}
Curve Curve::spline(int degree,std::vector<P> poles,std::vector<double> knots,std::vector<double> weights) {
    Curve k;
    k.degree=degree; k.poles=std::move(poles); k.knots=std::move(knots); k.weights=std::move(weights);
    kernel(k);
    return k;
}
P Curve::point(double t) const {
    require(t>=0 && t<=1,"curve: parameter outside [0, 1]");
    return cp(kernel(*this)(t));
}
Path polyline(const std::vector<P>& points,bool is_closed) {
    require(points.size()>=2,"polyline: at least two points");
    Path p;
    for (std::size_t i=0;i+1<points.size();++i) p.push_back(Curve::line(points[i],points[i+1]));
    if (is_closed && length(min(points.back(),points.front()))>0) p.push_back(Curve::line(points.back(),points.front()));
    return p;
}
Path as_path(const Sketch& s) {
    Path p;
    for (auto& k:capture("sketch",[&]{ return sketch_curves(s); })) p.push_back(api(k));
    return p;
}

bool is_open(const Solid& l) { return l.state() && l.state()->open; }

Solid single_face(const Solid& l,int f) {
    const auto& g=shape(l,"single face");
    require(f>=0 && std::size_t(f)<g.fields.size(),"single face: unknown face "+std::to_string(f));
    return free_solid(cutout(g,{std::size_t(f)}),true);
}

Solid mirrored(const Solid& l,P c,P n) {
    n=unit(n,"mirror");
    auto g=shape(l,"mirror");
    const NP N=np(n),C=np(c);
    auto M=[&](NP p){ return p-N*(2*wkern::free11::dot(N,p-C)); };
    auto Rr=[&](NP d){ return d-N*(2*wkern::free11::dot(N,d)); };
    for (auto& p:g.points) p=M(p);
    for (auto& e:g.edges) for (auto& p:e.curve.p) p=M(p);
    for (auto& v:g.fields) {
        for (auto& row:v.patch.p) for (auto& p:row) p=M(p);
        v.c=M(v.c); v.n=Rr(v.n);
        // A reflection reverses orientation: the loops the other way round, the natural normal of a patch too.
        for (auto& loop:v.loops) { std::reverse(loop.begin(),loop.end()); for (int& id:loop) id=-id; }
        if (v.patch.gu) v.around=!v.around;
        if (v.analytic) {
            auto a=*v.analytic;
            a.o=M(a.o); a.z=Rr(a.z); a.x=Rr(a.x);
            v.analytic=std::make_shared<const nurbs::Analytic>(a);
        }
    }
    return capture("mirror",[&]{ return free_solid(std::move(g),is_open(l)); });
}

Solid scaled(const Solid& l,double k,P c) {
    require(k>0 && std::isfinite(k),"scale: the factor must be positive");
    auto g=shape(l,"scale");
    const NP C=np(c);
    return capture("scale",[&]{
        g.scale(k,C);
        return free_solid(std::move(g),is_open(l));
    });
}

// ---------------------------------------------------------------- booleans with lists
Solid fuse(const Solid& a,const std::vector<Solid>& b) {
    Solid r=a;
    for (auto& x:b) r=r.fuse(x);
    return r;
}
Solid difference(const Solid& a,const std::vector<Solid>& b) {
    Solid r=a;
    for (auto& x:b) r=r.difference(x);
    return r;
}
Solid intersection(const Solid& a,const std::vector<Solid>& b) {
    Solid r=a;
    for (auto& x:b) r=r.intersection(x);
    return r;
}

// ---------------------------------------------------------------- cutting and splitting
std::vector<Solid> parts(const Solid& l) {
    require(!l.empty(),"parts: empty solid");
    if (is_open(l)) return {l};
    const auto& g=shape(l,"parts");
    auto d=capture("parts",[&]{ return split(g); });
    if (d.size()==1 && g.cavities.size()==d.front().cavities.size() && !g.parts) return {l};
    std::vector<Solid> out;
    for (auto& x:d) out.push_back(free_solid(std::move(x)));
    return out;
}

namespace {
// q rotated about the axis through c (degrees), with cos and sin exact at multiples of 90 degrees (like
// Solid::rotated).
P around_axis(P q,P c,P axis,double degrees) {
    const double l=length(axis);
    require(l>0,"rotation: zero axis");
    axis=mul(axis,1/l);
    const double a=degrees*wkern::pi_d/180;
    double cs=wkern::dmath::cos(a),sn=wkern::dmath::sin(a);
    for (double* x:{&cs,&sn}) if (std::abs(*x)<1e-15) *x=0; else if (std::abs(std::abs(*x)-1)<1e-15) *x=*x>0?1:-1;
    const P v=plus(q,mul(c,-1));
    const P k=uitp(axis,v);
    const P r=plus(plus(mul(v,cs),mul(k,sn)),mul(axis,inp(axis,v)*(1-cs)));
    return plus(c,r);
}
}

std::pair<Solid,Solid> cut_with_plane(const Solid& l,P p,P n) {
    require(!l.empty(),"cut with a plane: empty solid");
    require(!is_open(l),"cut with a plane: open sheet solid");
    // A rotated solid (symbolic: the solid before the rotations and the rotations themselves): the plane first
    // back to the frame of that solid and there once onto the grid (the normal as a direction at 1e-12 of its
    // largest component, the point on the nm grid), cut there, and the halves rotated back. A cut after a
    // rotation in degrees (the plane as rounded doubles) then coincides exactly with a face of the solid where
    // that was meant, instead of leaving slivers of 1e-15 mm beside it.
    if (const auto& t=*l.state(); t.local && !t.rotations.empty()) {
        P pl=p,nl=n;
        for (auto it=t.rotations.rbegin();it!=t.rotations.rend();++it) {
            pl=around_axis(pl,it->point,it->axis,-it->degrees);
            nl=around_axis(nl,{0,0,0},it->axis,-it->degrees);
        }
        const double m=std::max({std::abs(nl.x),std::abs(nl.y),std::abs(nl.z)});
        require(m>0 && std::isfinite(m),"cut with a plane: zero normal");
        auto direction=[&](double x) { const double y=std::nearbyint(x/m*1e12)/1e12; return y==0?0.:y; };
        auto nm=[](double x) { const double y=std::nearbyint(x*1e6)/1e6; return y==0?0.:y; };
        nl={direction(nl.x),direction(nl.y),direction(nl.z)};
        pl={nm(pl.x),nm(pl.y),nm(pl.z)};
        try {
            auto [a,b]=cut_with_plane(Solid(t.local),pl,nl);
            // Rotated back as geometry (every point, pole and surface once), keeping the rotations
            // symbolically; not the recipe again through the exact kernel with rotated shapes: there the faces
            // that coincided exactly here nearly coincide again.
            auto via_recipe=[&](Solid h) {
                for (auto& d:t.rotations) h=h.rotated(d.point,d.axis,d.degrees);
                return h;
            };
            auto back=[&](const Solid& h)->Solid {
                if (h.empty()) return h;
                // A half of several separate parts has no single shell: then via the recipe (like
                // Solid::rotated).
                nurbs::Solid g;
                try { g=shape(h,"cut with a plane"); }
                catch (const std::exception&) { return via_recipe(h); }
                auto R=[&](NP v,bool point) {
                    P q{v.x,v.y,v.z};
                    for (auto& d:t.rotations) q=around_axis(q,point?d.point:P{0,0,0},d.axis,d.degrees);
                    return np(q);
                };
                for (auto& q:g.points) q=R(q,true);
                for (auto& e:g.edges) for (auto& q:e.curve.p) q=R(q,true);
                for (auto& v:g.fields) {
                    for (auto& row:v.patch.p) for (auto& q:row) q=R(q,true);
                    v.c=R(v.c,true); v.n=R(v.n,false);
                    if (v.analytic) {
                        auto x=*v.analytic;
                        x.o=R(x.o,true); x.z=R(x.z,false); x.x=R(x.x,false);
                        v.analytic=std::make_shared<const nurbs::Analytic>(x);
                    }
                }
                g.check();
                auto u=std::make_shared<State>();
                u->shell=std::make_shared<const nurbs::Solid>(std::move(g));
                u->local=h.state();
                u->rotations=t.rotations;
                return Solid(u);
            };
            return {back(a),back(b)};
        } catch (const std::exception&) {}
    }
    // Is the normal exactly on the kernel's grid (largest component 1, the others at 1e-12: integer or finite
    // decimal ratios)? Then the plane can be given exactly (see the cylinder below).
    const P n0=n;
    const double nm=std::max({std::abs(n.x),std::abs(n.y),std::abs(n.z)});
    require(nm>0 && std::isfinite(nm),"cut with a plane: zero normal");
    bool on_raster=true;
    for (double c:{n.x,n.y,n.z}) on_raster=on_raster && std::nearbyint(c/nm*1e12)/1e12==c/nm;
    n=unit(n,"cut with a plane");
    // Axes of the plane: ex perpendicular to n, ey = n x ex.
    const P helper=std::abs(n.x)<.9?P{1,0,0}:P{0,1,0};
    const P ex=unit(uitp(helper,n),"cut with a plane"),ey=uitp(n,ex);
    const Box d=bounds(l,ex,ey,n);
    const double h=inp(p,n);
    const double scale=std::max(1e-9,length(min(d.high,d.low)));
    // Entirely on one side: only when the box lies there with a margin (1e-9 of its size). Closer by, the
    // operation itself decides (a sliver of 1e-11 mm would silently vanish with 1e-12 of the position).
    const double margin=1e-9*std::max(1e-9,length(min(d.high,d.low)));
    if (d.low.z-h>margin) return {l,Solid()};
    if (h-d.high.z>margin) return {Solid(),l};
    // A side without volume is an empty solid (the operation can report that as a refusal).
    auto or_empty_raw=[](const std::function<Solid()>& f) {
        try { return f(); }
        catch (const Error& e) { if (mentions(e.what(),{"empty solid"})) return Solid(); throw; }
    };
    // Self-check: the two halves together are the solid (volume, within the error bounds the kernel itself
    // gives and 1e-9 of the volume). A plane that only touches the solid (in one point of an edge) made the
    // intersection return the whole cutting block: silently wrong. Refuse with the reason then; no tolerance on
    // the shape.
    auto measured=[](const Solid& x) { return x.empty()?Mass():quadrature_of(*x.state()); };
    // The solid cut by a tool that fills the half space in front of the plane.
    auto halves=[&](const Solid& tool) {
        std::optional<Solid> behind;
        std::pair<Solid,Solid> r;
        r.first=or_empty_raw([&]{ return intersection(l,tool,behind); });
        r.second=behind?*behind:or_empty_raw([&]{ return l.difference(tool); });
        // An empty half while the solid has points beyond the margin on both sides of the plane (bounds: points
        // on the solid itself): impossible, even when the volumes add up (the whole solid on one side).
        if ((r.first.empty() || r.second.empty()) && d.low.z<h-margin && d.high.z>h+margin)
            throw Error("cut with a plane: one half is empty, but the solid lies on both sides of the plane");
        const Mass whole=measured(l),a=measured(r.first),b=measured(r.second);
        const double rest=std::abs(a.volume+b.volume-whole.volume);
        if (!(rest<=whole.volume_error+a.volume_error+b.volume_error+1e-9*std::abs(whole.volume))) {
            char t[240];
            std::snprintf(t,sizeof t,"cut with a plane: the halves (%.9g and %.9g) do not add up to the solid (%.9g); "
                          "does the plane only touch the solid?",a.volume,b.volume,whole.volume);
            throw Error(t);
        }
        return r;
    };
    // A normal along an axis: the half space as an axis-aligned block, without rotation (the cutting face
    // exactly at h; a rotation by an angle from atan2 puts the angle on 1e-9 degree and the plane up to 1e-11
    // mm off).
    {
        int k=-1;
        const double c[3]={n.x,n.y,n.z};
        for (int q=0;q<3;++q) if (c[q]!=0) k=k<0?q:3;
        if (k>=0 && k<3 && !l.state()->ops.empty()) {
            const Box w=bounds(l,{1,0,0},{0,1,0},{0,0,1});
            const double lo[3]={w.low.x,w.low.y,w.low.z},hi[3]={w.high.x,w.high.y,w.high.z};
            double a[3],m[3];
            // Beside the plane the block only has to reach beyond the solid: whole numbers, free of the rounding of the bounds.
            const double edge=.1*scale+1;
            for (int q=0;q<3;++q) { a[q]=std::floor(lo[q]-edge); m[q]=std::ceil(hi[q]+edge)-a[q]; }
            const double face=c[k]>0?h:-h;
            if (c[k]>0) { a[k]=face; m[k]=std::ceil(std::max(hi[k]-face,0.)+edge); }
            else { m[k]=std::ceil(std::max(face-lo[k],0.)+edge); a[k]=face-m[k]; }
            const Solid block=Solid::block({a[0],a[1],a[2]},{m[0],m[1],m[2]});
            return halves(block);
        }
    }
    // The tool stands on the point p as given: a point worked out from the bounds lies beside the plane by their rounding, and a plane
    // meant to go through an edge or a touching circle then leaves a ring of 1e-15 mm. R: from p far enough to contain the solid.
    const double px=inp(p,ex),py=inp(p,ey);
    const double cx=(d.low.x+d.high.x)/2,cy=(d.low.y+d.high.y)/2;
    const double R=std::ceil(2*(scale+std::abs(d.low.x)+std::abs(d.high.x)+std::abs(d.low.y)+std::abs(d.high.y)+
                                std::abs(d.high.z-h)+std::abs(d.low.z-h))+wkern::dmath::hypot(px-cx,py-cy));
    // The half space as a large cylinder with its base exactly in the cutting plane: point p and axis n enter
    // the kernel as given, so the plane is exactly the requested one when the direction lies exactly on the
    // kernel's grid (integer or finite decimal ratios: (16, -12, 15)). A rotated block (below) puts the angle
    // on a grid of 1e-9 degree: the plane tilted by up to 1e-11 rad, and the pieces were up to 3e-13 of the
    // volume too large or small, with an error bound of 1e-12 (silently wrong). A direction that is itself
    // already rounded (a plane after a rotation of 60 degrees) cannot be given exactly; there the block
    // remains.
    if (on_raster) try { return halves(Solid::cylinder(p,n0,R,R)); }
    catch (const Error&) {}
    if (!l.state()->ops.empty()) {
        // The motion of the block (z onto n, the origin onto p) symbolically, so the exact kernel can keep following the solid.
        const P k=uitp(P{0,0,1},n);
        const double s=length(k);
        const P axis=s<1e-15?P{1,0,0}:mul(k,1/s);
        const double degrees=s<1e-15?(n.z>0?0.:180.):wkern::dmath::atan2(s,n.z)*180/wkern::pi_d;
        try { return halves(Solid::block({-R,-R,0},{2*R,2*R,R}).rotated({0,0,0},axis,degrees).translated(p)); }
        catch (const Error&) {}
    }
    // The general B-rep: a block that encloses the solid with a tenth of its size all around. It computes its
    // bounds (marching, coincident points) relative to the size of both solids together; a block much larger
    // than the solid (like R above, which includes the absolute position) made them twenty times coarser than
    // needed. Its sides, measured from p, on a coarse grid: free of the rounding of the bounds.
    const double m=.1*scale,grid=std::scalbn(1.,std::ilogb(scale)-10);
    auto down=[&](double x) { return std::floor(x/grid)*grid; };
    const double x0=down(d.low.x-m-px),y0=down(d.low.y-m-py),x1=-down(px-d.high.x-m),y1=-down(py-d.high.y-m),z1=-down(h-d.high.z-m);
    return halves(free_solid(box(plus(p,plus(mul(ex,x0),mul(ey,y0))),ex,ey,n,x1-x0,y1-y0,z1)));
}

std::vector<Solid> cut_with_sheet(const Solid& l,const Solid& v) {
    require(!l.empty() && !v.empty(),"cut with faces: empty solid");
    require(!is_open(l),"cut with faces: the solid is itself an open sheet solid");
    const auto& a=shape(l,"cut with faces");
    const auto& b=shape(v,"cut with faces");
    wkern::patches::Options o;
    o.parts=true;
    o.open_b=is_open(v);
    std::vector<Solid> out;
    for (char kind:{'*','-'}) {
        auto g=capture("cut with faces",[&]{ return wkern::patches::boolean(a,b,kind,o); });
        if (g.fields.empty()) continue;
        for (auto& d:capture("cut with faces",[&]{ return split(g); })) out.push_back(free_solid(std::move(d)));
    }
    require(!out.empty(),"cut with faces: nothing left");
    return out;
}

// ---------------------------------------------------------------- open faces
Solid planar_face(const Path& edge,const std::vector<Path>& holes) {
    return capture("planar face",[&]{
        std::vector<Path> all{edge};
        all.insert(all.end(),holes.begin(),holes.end());
        const auto f=planar_loops(all,"planar face");
        nurbs::Solid g;
        g.face(f.loops.front(),{f.loops.begin()+1,f.loops.end()});
        return free_solid(std::move(g),true);
    });
}

Solid ruled_face(const Path& a,const Path& b) {
    require(a.size()==b.size() && !a.empty(),"ruled surface: two paths with equal curve counts");
    return capture("ruled surface",[&]{
        auto ka=kernel(a),kb=kernel(b);
        nurbs::Solid g;
        for (std::size_t i=0;i<ka.size();++i) {
            auto [x,y]=compatible(ka[i],kb[i]);
            g.append(nurbs::ruled(x,y));
        }
        return free_solid(std::move(g),true);
    });
}

namespace {
// Coons patch from four boundary curves (polynomial) around the patch: bottom (v = 0, u ascending), right (u =
// 1), top (v = 1, u descending), left (u = 0, v descending), like a closed path counter-clockwise.
Patch coons(std::vector<nurbs::Curve> r) {
    for (auto& k:r) for (double w:k.w) require(w==1,"patch from edges: rational edge (arc) not in a Coons patch yet");
    const auto c0=r[0],d1=r[1],c1=nurbs::times(r[2]),d0=nurbs::times(r[3]);
    auto [a0,a1]=compatible(c0,c1);
    auto [b0,b1]=compatible(d0,d1);
    // Greville points: linear functions in a B-spline basis.
    auto greville=[](const nurbs::Curve& k) {
        Row x;
        for (std::size_t i=0;i<k.p.size();++i) {
            double s=0;
            for (int j=1;j<=k.g;++j) s+=k.k[i+std::size_t(j)];
            x.push_back(s/k.g);
        }
        return x;
    };
    const Row xu=greville(a0),xv=greville(b0);
    const NP P00=a0.p.front(),P10=a0.p.back(),P01=a1.p.front(),P11=a1.p.back();
    Patch l;
    l.gu=a0.g; l.gv=b0.g; l.ku=a0.k; l.kv=b0.k;
    for (std::size_t i=0;i<a0.p.size();++i) {
        std::vector<NP> row;
        for (std::size_t j=0;j<b0.p.size();++j) {
            const double u=xu[i],v=xv[j];
            const NP rc=a0.p[i]*(1-v)+a1.p[i]*v;
            const NP rd=b0.p[j]*(1-u)+b1.p[j]*u;
            const NP bl=(P00*(1-u)+P10*u)*(1-v)+(P01*(1-u)+P11*u)*v;
            row.push_back(rc+rd-bl);
        }
        l.p.push_back(row);
        l.w.push_back(Row(row.size(),1.));
    }
    // The boundary curves exactly as given (the sum reproduces them up to rounding).
    for (std::size_t i=0;i<a0.p.size();++i) { l.p[i].front()=a0.p[i]; l.p[i].back()=a1.p[i]; }
    for (std::size_t j=0;j<b0.p.size();++j) { l.p.front()[j]=b0.p[j]; l.p.back()[j]=b1.p[j]; }
    return l;
}
}

std::vector<Solid> patches(const std::vector<Path>& edges) {
    require(!edges.empty(),"patch from edges: no edges");
    std::vector<Solid> out;
    for (auto& path:edges) {
        require(closed(path),"patch from edges: path not closed");
        // Planar path: a planar face.
        try { out.push_back(planar_face(path)); continue; }
        catch (const Error& f) { if (std::string(f.what()).find("not in one plane")==std::string::npos) throw; }
        out.push_back(capture("patch from edges",[&]{
            auto k=kernel(path);
            require(k.size()==4 || k.size()==3,"patch from edges: a non-planar path needs four (or three) curves");
            if (k.size()==3) {
                // Three-sided: the fourth side collapsed into the begin point.
                const NP q=k.front().p.front();
                k.push_back(nurbs::line(q,q*1.));
                k.back().p.back()=q;
            }
            nurbs::Solid g;
            g.append(coons(k));
            return free_solid(std::move(g),true);
        }));
    }
    return out;
}

// ---------------------------------------------------------------- building
Solid pyramid_frustum(P o,P u,P v,double L,double B,double H,double s) {
    require(L>0 && B>0 && H>0,"pyramid frustum: sizes must be positive");
    require(L-2*s>0 && B-2*s>0,"pyramid frustum: the top face vanishes (inset too large)");
    const P eu=unit(u,"frustum"),ev=unit(v,"frustum");
    require(std::abs(inp(eu,ev))<1e-12,"pyramid frustum: u and v not perpendicular");
    const P w=uitp(eu,ev);
    const Sketch lower=Sketch::rectangle(o,eu,ev,L,B);
    const Sketch upper=Sketch::rectangle(plus(o,plus(mul(w,H),plus(mul(eu,s),mul(ev,s)))),eu,ev,L-2*s,B-2*s);
    return Solid::loft({lower,upper});
}

Solid loft(const std::vector<Sketch>& outer,const std::vector<Sketch>& inner) {
    Solid a=Solid::loft(outer);
    if (inner.empty()) return a;
    return a.difference(Solid::loft(inner));
}
namespace {
// Ruled surfaces between consecutive closed paths with equal piece counts (like Solid::loft).
Solid loft_paths(const std::vector<Path>& sections) {
    return capture("loft",[&]{
        std::vector<std::vector<nurbs::Curve>> k;
        for (auto& d:sections) {
            require(closed(d),"loft: section not closed");
            k.push_back(kernel(d));
        }
        return free_solid(wkern::patches::loft(k));
    });
}
}
Solid loft(const std::vector<Path>& outer,const std::vector<Path>& inner) {
    Solid a=loft_paths(outer);
    if (inner.empty()) return a;
    return a.difference(loft_paths(inner));
}

Solid shell(const Solid& l,const std::vector<int>& open,double thickness) {
    require(!l.empty(),"shell: empty solid");
    require(thickness>0,"shell: the thickness must be positive");
    std::string reason;
    if (!l.state()->ops.empty()) {
        try { return l.shell(open,thickness); }
        catch (const Error& f) { reason=f.what(); }
    }
    // The general B-rep: a 2.5D solid (noffset), open faces indicated by a point inside them.
    std::vector<NP> points;
    for (int f:open) points.push_back(np(l.point_in_face(f)));
    try {
        const auto r=hull(shape(l,"shell"));
        return free_solid(wkern::rolling_ball::solid(wkern::noffset::shell(r,points,thickness)));
    } catch (const std::exception& e) {
        throw Error(std::string("shell: ")+e.what()+(reason.empty()?"":" (exact kernel: "+reason+")"));
    }
}

// ---------------------------------------------------------------- face operations
Imprint imprint(const Solid& l,const std::vector<int>& faces,const Path& profile,P direction) {
    require(!l.empty(),"imprint: empty solid");
    require(!is_open(l),"imprint: open sheet solid");
    require(!faces.empty(),"imprint: no faces chosen");
    const auto& g=shape(l,"imprint");
    for (int f:faces) require(f>=0 && std::size_t(f)<g.fields.size(),"imprint: unknown face "+std::to_string(f));
    auto k=capture("imprint",[&]{ return kernel(profile); });
    // Direction: as given, otherwise perpendicular to the plane of the profile, otherwise the normal of the
    // first face.
    P d=direction;
    if (length(d)==0) {
        std::vector<P> q;
        for (auto& c:k) for (int i=0;i<16;++i) q.push_back(cp(c(i/16.)));
        q.push_back(cp(k.back().p.back()));
        P n{};
        for (std::size_t i=0;i<q.size();++i) n=plus(n,uitp(q[i],q[(i+1)%q.size()]));
        double magnitude=0;
        for (auto& x:q) magnitude=std::max(magnitude,length(min(x,q.front())));
        bool face=length(n)>1e-9*magnitude*magnitude;
        if (face) {
            n=mul(n,1/length(n));
            for (auto& x:q) face=face && std::abs(inp(min(x,q.front()),n))<=1e-9*magnitude;
        }
        d=face?n:normal(l,cp(k.front()(0.5)));
    }
    d=unit(d,"imprint");
    const Box b=bounds(l);
    double R=length(min(b.high,b.low));
    for (auto& c:k) for (auto& x:c.p) R=std::max(R,length(min(cp(x),b.low)));
    R*=2;
    return capture("imprint",[&]{
        // The tool: the profile swept over [-R, R] along the direction (ruled surfaces, open).
        nurbs::Solid s;
        for (auto& c:k) {
            auto a=c,e=c;
            for (auto& x:a.p) x=x-np(d)*R;
            for (auto& x:e.p) x=x+np(d)*R;
            s.append(nurbs::ruled(a,e));
        }
        check_open(s);
        wkern::patches::Options o;
        o.open_b=true; o.imprint=true; o.faces_a=faces;
        Imprint out;
        out.solid=free_solid(wkern::patches::boolean(g,s,'+',o));
        // The new faces: their interior point lies on a chosen face of the solid.
        const double tol=1e-7*std::max(1.,length(min(b.high,b.low)));
        for (int f=0;f<out.solid.face_count();++f) {
            const auto v=closest_point(l,out.solid.point_in_face(f));
            if (v.distance<=tol && std::find(faces.begin(),faces.end(),v.face)!=faces.end()) out.new_faces.push_back(f);
        }
        return out;
    });
}

Solid offset_faces(const Solid& l,const std::vector<int>& faces,double distance) {
    require(!l.empty(),"move faces: empty solid");
    require(!faces.empty(),"move faces: no faces chosen");
    require(distance!=0 && std::isfinite(distance),"move faces: zero distance");
    std::string reason;
    std::vector<P> points;
    for (int f:faces) points.push_back(l.point_in_face(f));
    if (!l.state()->ops.empty()) {
        auto ops=l.state()->ops;
        ExactOp o;
        o.kind="offset_faces";
        o.face_points=points;
        o.size=distance;
        ops.push_back(o);
        try { return Solid(capture("move faces",[&]{ return exact_recipe(std::move(ops)); })); }
        catch (const Error& f) { reason=f.what(); }
    }
    try {
        std::vector<NP> q;
        for (auto& p:points) q.push_back(np(p));
        const auto r=hull(shape(l,"move faces"));
        return free_solid(wkern::rolling_ball::solid(wkern::noffset::translate_faces(r,q,distance)));
    } catch (const std::exception& e) {
        throw Error(std::string("move faces: ")+e.what()+(reason.empty()?"":" (exact kernel: "+reason+")"));
    }
}

Solid delete_faces(const Solid& l,const std::vector<int>& faces) {
    require(!l.empty(),"delete faces: empty solid");
    require(!faces.empty(),"delete faces: no faces chosen");
    std::string reason;
    std::vector<P> points;
    for (int f:faces) points.push_back(l.point_in_face(f));
    if (!l.state()->ops.empty()) {
        auto ops=l.state()->ops;
        ExactOp o;
        o.kind="delete_faces";
        o.face_points=points;
        ops.push_back(o);
        try { return Solid(capture("delete faces",[&]{ return exact_recipe(std::move(ops)); })); }
        catch (const Error& f) { reason=f.what(); }
    }
    try {
        std::vector<NP> q;
        for (auto& p:points) q.push_back(np(p));
        const auto r=hull(shape(l,"delete faces"));
        // A 2.5D body first; otherwise any body whose openings close (offset/delete_face.cpp).
        try { return free_solid(wkern::rolling_ball::solid(wkern::noffset::remove_faces(r,q))); }
        catch (const wkern::Unsupported&) { return free_solid(wkern::rolling_ball::solid(wkern::noffset::remove_general(r,q))); }
    } catch (const std::exception& e) {
        throw Error(std::string("delete faces: ")+e.what()+(reason.empty()?"":" (exact kernel: "+reason+")"));
    }
}

// ---------------------------------------------------------------- sweeping along rails and curves
namespace {
// A path as one motion over t in [0, 1]: piece k on [k/n, (k+1)/n].
struct Track {
    std::vector<nurbs::Curve> k;
    std::pair<NP,NP> op(double t) const { // point and derivative in t
        const double n=double(k.size());
        std::size_t i=std::min(k.size()-1,std::size_t(std::max(0.,t*n)));
        const double s=std::clamp(t*n-double(i),0.,1.);
        auto [p,d]=k[i].touch(s);
        return {p,d*n};
    }
    Row fractions() const { Row b; for (std::size_t i=0;i<=k.size();++i) b.push_back(double(i)/double(k.size())); return b; }
};
// A planar profile and a similarity motion T(t) (affine): every pole follows T(t)(P), fitted as a cubic
// B-spline in t to 1e-10 of the size; the rational form of the profile stays (same weights). Closed profile:
// caps in the begin and end plane (a solid); open profile: a sheet solid.
Solid sweep_affine(const std::vector<nurbs::Curve>& prof,const std::function<void(double,double[3][3],NP&)>& T,
                    const Row& fractions,bool is_closed,double size,const char* what) {
    // All poles of all pieces in a row: one fit, so the same knots in t for every patch.
    std::vector<NP> poles;
    for (auto& c:prof) for (auto& q:c.p) poles.push_back(q);
    auto f=[&](double t) {
        double A[3][3];
        NP b;
        T(t,A,b);
        std::vector<double> v;
        for (auto& q:poles) {
            v.push_back(A[0][0]*q.x+A[0][1]*q.y+A[0][2]*q.z+b.x);
            v.push_back(A[1][0]*q.x+A[1][1]*q.y+A[1][2]*q.z+b.y);
            v.push_back(A[2][0]*q.x+A[2][1]*q.y+A[2][2]*q.z+b.z);
        }
        return v;
    };
    auto distance=[](const std::vector<double>& a,const std::vector<double>& b) {
        double d=0;
        for (std::size_t i=0;i+2<a.size();i+=3) d=std::max(d,std::sqrt((a[i]-b[i])*(a[i]-b[i])+(a[i+1]-b[i+1])*(a[i+1]-b[i+1])+(a[i+2]-b[i+2])*(a[i+2]-b[i+2])));
        return d;
    };
    const double tol=1e-10*size;
    const auto pv=wkern::rolling_ball::fit_pieces(f,distance,tol,3,fractions);
    require(pv.error<=1e-7*size,std::string(what)+": the motion cannot be fitted (error "+std::to_string(pv.error)+" mm)");
    std::vector<wkern::free11::Patch> laps;
    std::size_t o=0;
    for (auto& c:prof) {
        wkern::free11::Patch l;
        l.gu=c.g; l.ku=c.k; l.gv=pv.g; l.kv=pv.knots;
        for (std::size_t i=0;i<c.p.size();++i) {
            auto& row=l.p.emplace_back();
            for (auto& q:pv.poles) row.push_back({q[3*(o+i)],q[3*(o+i)+1],q[3*(o+i)+2]});
            l.w.push_back(Row(pv.poles.size(),c.w[i]));
        }
        o+=c.p.size();
        laps.push_back(std::move(l));
    }
    // Caps: the profile at the begin and the end, from the edges of the patches (same edges).
    auto edge=[&](bool end) {
        nurbs::Loop loop;
        for (std::size_t i=0;i<prof.size();++i) {
            auto c=prof[i];
            for (std::size_t j=0;j<c.p.size();++j) c.p[j]=end?laps[i].p[j].back():laps[i].p[j].front();
            loop.push_back(c);
        }
        return loop;
    };
    auto normal=[](const nurbs::Loop& l) {
        NP n{};
        std::vector<NP> q;
        for (auto& c:l) for (int i=0;i<16;++i) q.push_back(c(i/16.));
        for (std::size_t i=0;i<q.size();++i) n=n+wkern::free11::cross(q[i],q[(i+1)%q.size()]);
        return n;
    };
    for (bool around:{false,true}) {
        try {
            nurbs::Solid g;
            for (auto& l:laps) g.append(l,around);
            if (!is_closed) { check_open(g); return free_solid(std::move(g),true); }
            auto l0=edge(false),l1=edge(true);
            // Begin: the normal against the motion; end: along the motion.
            const auto v0=f(0.),v1=f(1e-3);
            const NP r0{v1[0]-v0[0],v1[1]-v0[1],v1[2]-v0[2]};
            const auto w0=f(1-1e-3),w1=f(1.);
            const NP r1{w1[0]-w0[0],w1[1]-w0[1],w1[2]-w0[2]};
            if (wkern::free11::dot(normal(l0),r0)>0) l0=nurbs::times(l0);
            if (wkern::free11::dot(normal(l1),r1)<0) l1=nurbs::times(l1);
            g.face(l0);
            g.face(l1);
            g.check();
            if (directed_volume(g)>0) return free_solid(std::move(g));
        } catch (const std::exception&) { if (around) throw; }
    }
    throw Error(std::string(what)+": the solid cannot be oriented");
}
// The rotation that takes unit a to unit b (the smallest), as a matrix.
void smallest_rotate(NP a,NP b,double R[3][3]) {
    const NP v=wkern::free11::cross(a,b);
    const double c=wkern::free11::dot(a,b);
    require(c>-1+1e-12,"sweep: the chord reverses");
    const double k=1/(1+c);
    const double V[3][3]={{0,-v.z,v.y},{v.z,0,-v.x},{-v.y,v.x,0}};
    for (int i=0;i<3;++i) for (int j=0;j<3;++j) {
        double vv=0;
        for (int m=0;m<3;++m) vv+=V[i][m]*V[m][j];
        R[i][j]=(i==j?1.:0.)+V[i][j]+vv*k;
    }
}
double magnitude(const std::vector<nurbs::Curve>& a,const std::vector<nurbs::Curve>& b) {
    NP lo{1e300,1e300,1e300},hi{-1e300,-1e300,-1e300};
    for (auto* r:{&a,&b}) for (auto& c:*r) for (auto& q:c.p) {
        lo={std::min(lo.x,q.x),std::min(lo.y,q.y),std::min(lo.z,q.z)};
        hi={std::max(hi.x,q.x),std::max(hi.y,q.y),std::max(hi.z,q.z)};
    }
    return std::max(1e-9,wkern::free11::norm(hi-lo));
}
}

Solid rail_sweep(const Path& profile,const Path& rail1,const Path& rail2,bool scale) {
    const auto prof=capture("rail sweep",[&]{ return kernel(profile); });
    const Track r1{capture("rail sweep",[&]{ return kernel(rail1); })};
    const bool is_closed=closed(profile);
    const double size=magnitude(prof,r1.k);
    const double tol=1e-9*size;
    if (rail2.empty()) {
        // One rail: the profile translated in parallel. Exact: per piece of profile and rail a translation
        // surface with poles P_i + R_j - R_0 and weights w_i v_j.
        const NP A=r1.k.front().p.front();
        double best=1e300;
        for (auto& c:prof) best=std::min(best,wkern::free11::norm(c(wkern::rolling_ball::closest(c,A))-A));
        require(best<=tol,"rail sweep: the rail does not begin on the profile");
        Row br;
        return capture("rail sweep",[&]{
            std::vector<wkern::free11::Patch> laps;
            for (auto& rk:r1.k) for (auto& c:prof) {
                wkern::free11::Patch l;
                l.gu=c.g; l.ku=c.k; l.gv=rk.g; l.kv=rk.k;
                for (std::size_t i=0;i<c.p.size();++i) {
                    auto& row=l.p.emplace_back();
                    auto& w=l.w.emplace_back();
                    for (std::size_t j=0;j<rk.p.size();++j) { row.push_back(c.p[i]+rk.p[j]-A); w.push_back(c.w[i]*rk.w[j]); }
                }
                laps.push_back(std::move(l));
            }
            if (!is_closed) {
                nurbs::Solid g;
                for (auto& l:laps) g.append(l);
                check_open(g);
                return free_solid(std::move(g),true);
            }
            // Closed: the patch sewing closes the two planar boundary loops (begin and end profile) with faces.
            return free_solid(wkern::patches::sew_patches(laps));
        });
    }
    const Track r2{capture("rail sweep",[&]{ return kernel(rail2); })};
    const NP A0=r1.k.front().p.front(),B0=r2.k.front().p.front();
    for (NP x:{A0,B0}) {
        double best=1e300;
        for (auto& c:prof) best=std::min(best,wkern::free11::norm(c(wkern::rolling_ball::closest(c,x))-x));
        require(best<=tol,"rail sweep: a rail does not begin on the profile");
    }
    const NP c0=B0-A0;
    const double l0=wkern::free11::norm(c0);
    require(l0>tol,"rail sweep: both rails begin in the same point");
    const NP e0=c0/l0;
    Row br=r1.fractions();
    for (double t:r2.fractions()) br.push_back(t);
    std::stable_sort(br.begin(),br.end());
    Row b;
    for (double t:br) if (b.empty() || t>b.back()+1e-15) b.push_back(t);
    // T(t): A0 to r1(t), the chord B0 - A0 to r2(t) - r1(t) (smallest rotation), scaled uniformly or stretched
    // only along the chord.
    auto T=[&](double t,double M[3][3],NP& v) {
        const NP a=r1.op(t).first,c=r2.op(t).first-a;
        const double l=wkern::free11::norm(c);
        require(l>tol,"rail sweep: the rails touch");
        double R[3][3];
        smallest_rotate(e0,c/l,R);
        const double s=l/l0;
        double S[3][3];
        for (int i=0;i<3;++i) for (int j=0;j<3;++j) {
            const double ei[3]={e0.x,e0.y,e0.z};
            S[i][j]=scale?(i==j?s:0.):(i==j?1.:0.)+(s-1)*ei[i]*ei[j];
        }
        for (int i=0;i<3;++i) for (int j=0;j<3;++j) { M[i][j]=0; for (int m=0;m<3;++m) M[i][j]+=R[i][m]*S[m][j]; }
        v={a.x-(M[0][0]*A0.x+M[0][1]*A0.y+M[0][2]*A0.z),a.y-(M[1][0]*A0.x+M[1][1]*A0.y+M[1][2]*A0.z),
           a.z-(M[2][0]*A0.x+M[2][1]*A0.y+M[2][2]*A0.z)};
    };
    return capture("rail sweep",[&]{ return sweep_affine(prof,T,b,is_closed,size,"rail sweep"); });
}

Solid sweep_along(const Path& profile,const Path& path,bool follow) {
    if (!follow) {
        // Without rotation: translated in parallel, the path as rail from the begin point of the profile.
        const auto prof=capture("sweep along a path",[&]{ return kernel(profile); });
        const auto k=capture("sweep along a path",[&]{ return kernel(path); });
        Path rail;
        const NP d=prof.front().p.front()-k.front().p.front();
        for (auto c:k) { for (auto& q:c.p) q=q+d; rail.push_back(api(c)); }
        return rail_sweep(profile,rail);
    }
    const auto prof=capture("sweep along a path",[&]{ return kernel(profile); });
    const Track b{capture("sweep along a path",[&]{ return kernel(path); })};
    const double size=magnitude(prof,b.k);
    // The path begins at the profile (the convention above): its begin point lies on an open profile, or in the
    // plane of a closed profile and inside it or on the boundary. Otherwise refuse with the distance (the frame
    // would rotate the profile about a point beside it). Bound 1e-9 of the size, like the other input checks.
    {
        const NP X=b.k.front().p.front();
        double edge=1e300;
        for (auto& k:prof) edge=std::min(edge,wkern::free11::norm(k(wkern::rolling_ball::closest(k,X))-X));
        const double bound=1e-9*size;
        char reason[200];
        if (!closed(profile)) {
            std::snprintf(reason,sizeof reason,"sweep along a path: the path does not begin on the profile (%.3g mm off)",edge);
            require(edge<=bound,reason);
        } else if (edge>bound) {
            std::vector<NP> q;
            for (auto& k:prof) for (int i=0;i<256;++i) q.push_back(k(i/256.));
            NP n{},c{};
            for (std::size_t i=0;i<q.size();++i) { n=n+wkern::free11::cross(q[i],q[(i+1)%q.size()]); c=c+q[i]; }
            c=c/double(q.size());
            n=n/wkern::free11::norm(n);
            const double h=wkern::free11::dot(X-c,n);
            std::snprintf(reason,sizeof reason,"sweep along a path: the path does not begin in the plane of the profile (%.3g mm off)",std::abs(h));
            require(std::abs(h)<=bound,reason);
            // Winding number of the profile about X in its plane, over 256 samples per curve: near a curved
            // edge a begin point within the sagitta of those samples can fall on the wrong side; the kernel
            // then refuses, with the distance to the edge in the reason.
            double w=0;
            for (std::size_t i=0;i<q.size();++i) {
                const NP a=q[i]-X,e=q[(i+1)%q.size()]-X;
                w+=wkern::dmath::atan2(wkern::free11::dot(wkern::free11::cross(a,e),n),wkern::free11::dot(a,e));
            }
            std::snprintf(reason,sizeof reason,"sweep along a path: the path begins outside the profile (%.3g mm from the edge)",edge);
            require(std::abs(w)>wkern::pi_d,reason);
        }
    }
    return carried(profile,path,"sweep along a path");
}
Solid parity::carried(const Path& profile,const Path& path,const std::string& what,std::function<NP(NP)>* at_end) {
    const auto prof=capture(what,[&]{ return kernel(profile); });
    const Track b{capture(what,[&]{ return kernel(path); })};
    const double size=magnitude(prof,b.k);
    // Rotation-minimizing frame along the path (double reflection, Wang et al. 2008) on a fine table; between
    // two table points one step from the previous one.
    const int N=2048*int(b.k.size());
    std::vector<NP> x(std::size_t(N+1)),tt(std::size_t(N+1)),r(std::size_t(N+1));
    auto one=[](NP v){ return v/wkern::free11::norm(v); };
    for (int i=0;i<=N;++i) { auto [p,d]=b.op(double(i)/N); x[std::size_t(i)]=p; tt[std::size_t(i)]=one(d); }
    {
        const NP t0=tt[0];
        NP h=std::abs(t0.x)<.9?NP{1,0,0}:NP{0,1,0};
        r[0]=one(h-t0*wkern::free11::dot(h,t0));
    }
    auto step=[&](NP xa,NP ta,NP ra,NP xb,NP tb) {
        const NP v1=xb-xa;
        const double c1=wkern::free11::dot(v1,v1);
        if (!(c1>0)) return ra;
        const NP rl=ra-v1*(2/c1*wkern::free11::dot(v1,ra)),tl=ta-v1*(2/c1*wkern::free11::dot(v1,ta));
        const NP v2=tb-tl;
        const double c2=wkern::free11::dot(v2,v2);
        return c2>0?rl-v2*(2/c2*wkern::free11::dot(v2,rl)):rl;
    };
    for (int i=0;i<N;++i) r[std::size_t(i+1)]=one(step(x[std::size_t(i)],tt[std::size_t(i)],r[std::size_t(i)],x[std::size_t(i+1)],tt[std::size_t(i+1)]));
    const NP X0=x[0],T0=tt[0],R0=r[0],S0=wkern::free11::cross(T0,R0);
    auto T=[&](double t,double M[3][3],NP& v) {
        const int i=std::clamp(int(t*N),0,N);
        auto [p,d]=b.op(t);
        const NP td=one(d);
        const NP rt=one(step(x[std::size_t(i)],tt[std::size_t(i)],r[std::size_t(i)],p,td));
        const NP st=wkern::free11::cross(td,rt);
        // M = F(t) F(0)^T with F = [t r s].
        const NP F1[3]={td,rt,st},F0[3]={T0,R0,S0};
        for (int a=0;a<3;++a) for (int c=0;c<3;++c) {
            double sum=0;
            for (int m=0;m<3;++m) {
                const double f1[3]={F1[m].x,F1[m].y,F1[m].z},f0[3]={F0[m].x,F0[m].y,F0[m].z};
                sum+=f1[a]*f0[c];
            }
            M[a][c]=sum;
        }
        v={p.x-(M[0][0]*X0.x+M[0][1]*X0.y+M[0][2]*X0.z),p.y-(M[1][0]*X0.x+M[1][1]*X0.y+M[1][2]*X0.z),
           p.z-(M[2][0]*X0.x+M[2][1]*X0.y+M[2][2]*X0.z)};
    };
    if (at_end) {
        // The solid does not fold over itself where every point of the profile leaves its plane to the same side at every
        // moment: none lies on or beyond the axis the profile turns about.
        const NP plane=planar_loops({profile},what).n;
        std::vector<NP> q;
        for (auto& c:prof) for (int i=0;i<16;++i) q.push_back(c(i/16.));
        auto apply=[](const double (&M)[3][3],NP x) {
            return NP{M[0][0]*x.x+M[0][1]*x.y+M[0][2]*x.z,M[1][0]*x.x+M[1][1]*x.y+M[1][2]*x.z,M[2][0]*x.x+M[2][1]*x.y+M[2][2]*x.z};
        };
        int side=0;
        constexpr int steps=256;
        for (int i=0;i<steps;++i) {
            double A[3][3],B[3][3];
            NP va,vb;
            T(double(i)/steps,A,va); T((i+1.)/steps,B,vb);
            const NP n=apply(A,plane)+apply(B,plane);
            for (NP x:q) {
                const double forward=wkern::free11::dot(apply(B,x)+vb-(apply(A,x)+va),n);
                if (!side) side=forward>0?1:-1;
                require(forward*side>1e-12*size,what+": the profile reaches past the center of curvature of the path");
            }
        }
        std::array<double,9> R{};
        double M[3][3];
        NP v;
        T(1.,M,v);
        for (int i=0;i<9;++i) R[std::size_t(i)]=M[i/3][i%3];
        *at_end=[R,v](NP q) {
            return NP{R[0]*q.x+R[1]*q.y+R[2]*q.z+v.x,R[3]*q.x+R[4]*q.y+R[5]*q.z+v.y,R[6]*q.x+R[7]*q.y+R[8]*q.z+v.z};
        };
    }
    return capture(what,[&]{ return sweep_affine(prof,T,b.fractions(),closed(profile),size,what.c_str()); });
}

} // namespace concrete
