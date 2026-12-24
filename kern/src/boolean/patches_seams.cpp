// Seams of analytic surfaces in the general boolean operation.
//
// A patch cannot carry a full circuit about an axis: when building (rolling_ball::solid) the kernel divides a
// cylinder, cone, sphere or torus face along meridians. Those seams are a free choice of the kernel, no shape:
// they come at existing vertices and then at 90 or 180 degrees from them. A cut through the axis or the pole (a
// well cut through its axis, a half sphere through its pole) then falls exactly or up to rounding noise along
// such a seam, and marching along an edge is impossible ("intersection line leaves the faces", "marching does
// not converge").
//
// Repair without a tolerance on the shape: if a seam of one solid lies (nearly, not exactly) in the plane of a
// planar face of the other, the faces of every surface first become one face again (the seams drop) and are
// divided anew with meridians outside the planes of the other solid (for a sphere also another axis: its poles
// outside those planes). The same construction as when reading in, only the free choice moves; every patch
// stays the exact rational form of the same surface.
#include "boolean/patches.h"
#include "blend/rolling_ball.h"
#include "exact/orientation.h"
#include "core/libm.h"
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <map>

namespace wkern::patches {
using nurbs::Analytic;
using nurbs::Solid;
using nurbs::Field;
using free11::P;
namespace {

bool same_surface(const Analytic& a,const Analytic& b) {
    return a.kind==b.kind && a.o==b.o && a.z==b.z && a.x==b.x && a.r==b.r && a.k==b.k && a.sense==b.sense;
}

struct Use { int field=-1,loop=-1,place=-1; };
struct Seams {
    std::vector<Use> forward,back; // per edge
    std::vector<char> seam;          // edge between two faces on the same surface of revolution
    bool something=false;
};
Seams seams(const Solid& g) {
    Seams n;
    n.forward.resize(g.edges.size()); n.back.resize(g.edges.size()); n.seam.assign(g.edges.size(),0);
    for (std::size_t f=0;f<g.fields.size();++f) for (std::size_t l=0;l<g.fields[f].loops.size();++l) {
        const auto& loop=g.fields[f].loops[l];
        for (std::size_t i=0;i<loop.size();++i)
            (loop[i]>0?n.forward:n.back)[std::size_t(std::abs(loop[i])-1)]={int(f),int(l),int(i)};
    }
    for (std::size_t r=0;r<g.edges.size();++r) {
        const int a=n.forward[r].field,b=n.back[r].field;
        if (a<0 || b<0 || a==b) continue;
        const auto& va=g.fields[std::size_t(a)];
        const auto& vb=g.fields[std::size_t(b)];
        if (!va.analytic || !vb.analytic || va.analytic->kind<1 || va.analytic->kind>4) continue;
        if (!same_surface(*va.analytic,*vb.analytic)) continue;
        n.seam[r]=1;
        n.something=true;
    }
    return n;
}

struct Box { P lo{1e300,1e300,1e300},hi{-1e300,-1e300,-1e300};
    void take(P p) { lo={std::min(lo.x,p.x),std::min(lo.y,p.y),std::min(lo.z,p.z)}; hi={std::max(hi.x,p.x),std::max(hi.y,p.y),std::max(hi.z,p.z)}; }
    bool touches(const Box& o,double m) const {
        return lo.x<=o.hi.x+m && o.lo.x<=hi.x+m && lo.y<=o.hi.y+m && o.lo.y<=hi.y+m && lo.z<=o.hi.z+m && o.lo.z<=hi.z+m;
    }
};
Box box_of(const Solid& g) { Box d; for (auto& r:g.edges) for (P p:r.curve.p) d.take(p); return d; }

// A planar face: a point, the unit normal, three vertices for the exact check and the box of the edge.
struct FaceFace { P c,n; std::array<double,3> a{},b{},e{}; bool three=false; Box d; };
std::vector<FaceFace> planar_faces(const Solid& g) {
    std::vector<FaceFace> out;
    for (auto& v:g.fields) {
        if (v.patch.gu || v.radius) continue;
        FaceFace w;
        w.c=v.c; w.n=v.n;
        std::vector<P> q;
        for (auto& l:v.loops) for (int id:l) {
            const auto& k=g.edges[std::size_t(std::abs(id)-1)].curve;
            for (P p:k.p) w.d.take(p);
            // Both end points: with only the start of every edge (in its own sense) a rectangle can give the
            // same point twice and not yield three points.
            q.push_back(k.p.front());
            q.push_back(k.p.back());
        }
        if (q.size()>=3) {
            std::size_t b=0,c=0;
            double lb=0,lc=0;
            for (std::size_t k=1;k<q.size();++k) if (norm(q[k]-q[0])>lb) { lb=norm(q[k]-q[0]); b=k; }
            for (std::size_t k=1;k<q.size();++k) if (norm(cross(q[b]-q[0],q[k]-q[0]))>lc) { lc=norm(cross(q[b]-q[0],q[k]-q[0])); c=k; }
            if (lc>0) { w.a={q[0].x,q[0].y,q[0].z}; w.b={q[b].x,q[b].y,q[b].z}; w.e={q[c].x,q[c].y,q[c].z}; w.three=true; }
        }
        out.push_back(w);
    }
    return out;
}

// Does a seam of g lie nearly (within 1e-9 of the size: where marching along the edge is no longer possible),
// but not exactly, in the plane of a planar face of the other solid? Exactly in the plane is handled by the
// boolean itself (an edge in a face), except where a plane cuts a torus along its seam: there the circle runs on
// along the seams of the next patches (where the torus lies on the plane, the seam is their contact). Farther
// away it is an ordinary cut next to a seam (a wider bound would also move seams at 1e-4 mm, and the measurement
// of such a piece gets stuck).
bool seam_at_face(const Solid& g,const Seams& nd,const std::vector<FaceFace>& faces,double scale) {
    const double bound=1e-9*scale;
    for (std::size_t r=0;r<g.edges.size();++r) if (nd.seam[r]) {
        const auto& k=g.edges[r].curve;
        const auto& a=*g.fields[std::size_t(nd.forward[r].field)].analytic;
        auto cuts_torus=[&](P n) { // the normal of the torus on the seam lies along the plane there, or across it
            if (a.kind!=4) return false;
            const P p=k(.5),e=p-a.o,z=a.z/norm(a.z),out=e-z*dot(e,z),m=p-(a.o+out*(a.k/norm(out)));
            return std::abs(dot(m,n))<.5*norm(m)*norm(n);
        };
        Box d;
        for (P p:k.p) d.take(p);
        for (auto& w:faces) {
            if (!w.d.touches(d,bound)) continue;
            bool at=true;
            for (int i=0;i<=8 && at;++i) at=std::abs(dot(k(i/8.)-w.c,w.n))<=bound;
            if (!at) continue;
            bool exact_in=w.three;
            for (P p:k.p) {
                const double x[3]={p.x,p.y,p.z};
                exact_in=exact_in && exact::orient3d(w.a.data(),w.b.data(),w.e.data(),x)==0;
            }
            if (!exact_in || cuts_torus(w.n)) return true;
        }
    }
    return false;
}

// The axis of a sphere is free: its poles outside the planes to avoid and far from the edge of the face. From a
// fixed row of candidates the axis with the largest minimum distance (edge to axis, pole to a plane); the first
// one on a tie.
void choose_sphere_axis(rolling_ball::Surface& d,const std::vector<nurbs::Loop>& loops,const std::vector<std::pair<P,P>>& avoid) {
    const P z=d.z;
    const std::vector<P> axis=rolling_ball::free_axes(d);
    std::vector<P> edge;
    for (auto& l:loops) for (auto& k:l) for (int i=0;i<16;++i) edge.push_back(k(i/16.));
    double best=-1;
    P pick=z;
    for (P a:axis) {
        double m=1e300;
        for (P p:edge) m=std::min(m,norm(cross(p-d.o,a)));
        for (auto& [c,n]:avoid) for (double s:{1.,-1.}) m=std::min(m,std::abs(dot(d.o+a*(s*d.r)-c,n)));
        if (m>best*(1+1e-9)) { best=m; pick=a; }
    }
    d.z=pick;
    const P h=std::abs(pick.x)<.9?P{1,0,0}:P{0,1,0};
    d.x=h-pick*dot(h,pick);
    d.x=d.x/norm(d.x);
}

// The first place in a quarter turn from where the circles at all four quarters stay clear of the planes to avoid. at(a,t): the point
// at t (radians) on the circle at a.
template<class At> double free_quarters(const std::vector<std::pair<P,P>>& avoid,double size,const At& at) {
    constexpr double quarter=pi_d/2;
    constexpr int places=16;
    auto near=[&](double a) {
        return std::any_of(avoid.begin(),avoid.end(),[&](const std::pair<P,P>& x) {
            auto off=[&](double t) { return std::abs(dot(at(a,t)-x.first,x.second)); };
            return std::max({off(0),off(2),off(4)})<=.02*size;
        });
    };
    for (int i=1;i<places;i+=2) {
        const double a=quarter*i/places;
        if (!near(a) && !near(a+quarter) && !near(a+2*quarter) && !near(a+3*quarter)) return a;
    }
    throw Unsupported("a whole sphere or torus: the other solid has planes along every place for its seams");
}

// A whole torus has seams only, a parallel and a meridian through one point: put in the hull anew, through a point of which no quarter
// turn, about the axis or round the tube, runs near a plane to avoid (rolling_ball::solid divides it by quarters from there).
void whole_torus(rolling_ball::Hull& hull,rolling_ball::Face& w,const std::vector<std::pair<P,P>>& avoid) {
    const auto& d=w.d;
    const P y=cross(d.z,d.x);
    auto out=[&](double u) { return d.x*dmath::cos(u)+y*dmath::sin(u); };
    auto at=[&](double u,double v) { return d.o+out(u)*(d.R+d.r*dmath::cos(v))+d.z*(d.r*dmath::sin(v)); };
    const double u=free_quarters(avoid,d.R+d.r,at),v=free_quarters(avoid,d.R+d.r,[&](double a,double t) { return at(t,a); });
    const P q=at(u,v);
    const int point=int(hull.points.size()),parallel=int(hull.edges.size())+1,meridian=parallel+1;
    hull.points.push_back(q);
    hull.edges.push_back({point,point,rolling_ball::arc(d.o+d.z*(d.r*dmath::sin(v)),d.z,q,q)});
    hull.edges.push_back({point,point,rolling_ball::arc(d.o+out(u)*d.R,cross(out(u),d.z),q,q)});
    if (w.sense) w.loops={{parallel,meridian,-parallel,-meridian}};
    else w.loops={{meridian,parallel,-meridian,-parallel}};
}

// A whole sphere has seams only too: from pole to pole along a meridian, with the poles and every quarter turn from that meridian clear
// of the planes to avoid.
void whole_sphere(rolling_ball::Hull& hull,rolling_ball::Face w,const std::vector<std::pair<P,P>>& avoid) {
    choose_sphere_axis(w.d,{},avoid);
    const auto& d=w.d;
    const P y=cross(d.z,d.x);
    auto out=[&](double u) { return d.x*dmath::cos(u)+y*dmath::sin(u); };
    const double u=free_quarters(avoid,d.r,[&](double a,double t) { return d.o+out(a)*(d.r*dmath::cos(t))+d.z*(d.r*dmath::sin(t)); });
    const P low=d.o-d.z*d.r,high=d.o+d.z*d.r;
    const int pole=int(hull.points.size()),seam=int(hull.edges.size())+1;
    hull.points.push_back(low);
    hull.points.push_back(high);
    hull.edges.push_back({pole,pole+1,rolling_ball::arc(d.o,cross(out(u),d.z),low,high)});
    w.loops={{seam,-seam}};
    rolling_ball::add_face(hull,std::move(w));
}

// The faces of g as a body, with the faces on the same surface of revolution merged across their seams, and
// rebuilt with seams outside the planes to avoid.
Solid redistribute(const Solid& g,const Seams& nd,const std::vector<std::pair<P,P>>& avoid) {
    const std::size_t nv=g.fields.size();
    std::vector<std::size_t> group(nv);
    for (std::size_t i=0;i<nv;++i) group[i]=i;
    auto locate=[&](std::size_t i) { while (group[i]!=i) i=group[i]=group[group[i]]; return i; };
    for (std::size_t r=0;r<g.edges.size();++r) if (nd.seam[r]) {
        const std::size_t a=locate(std::size_t(nd.forward[r].field)),b=locate(std::size_t(nd.back[r].field));
        if (a!=b) group[std::max(a,b)]=std::min(a,b);
    }
    rolling_ball::Hull hull;
    hull.points=g.points;
    std::vector<int> created(g.edges.size(),0);
    for (std::size_t r=0;r<g.edges.size();++r) if (!nd.seam[r]) {
        hull.edges.push_back({int(g.edges[r].a),int(g.edges[r].b),g.edges[r].curve});
        created[r]=int(hull.edges.size());
    }
    // Loops of a group: follow half-edges; a seam leads to the neighboring face, on after the opposite
    // half-edge.
    std::vector<std::vector<std::vector<char>>> used(nv);
    for (std::size_t f=0;f<nv;++f) for (auto& l:g.fields[f].loops) used[f].emplace_back(l.size(),0);
    auto id_at=[&](const Use& x) { return g.fields[std::size_t(x.field)].loops[std::size_t(x.loop)][std::size_t(x.place)]; };
    auto next=[&](Use x) {
        const auto& loop=g.fields[std::size_t(x.field)].loops[std::size_t(x.loop)];
        x.place=int((std::size_t(x.place)+1)%loop.size());
        return x;
    };
    for (std::size_t f0=0;f0<nv;++f0) {
        if (locate(f0)!=f0) continue;
        rolling_ball::Face w;
        w.d=surface_of(g.fields[f0],w.sense);
        std::vector<nurbs::Loop> curves;
        for (std::size_t f=0;f<nv;++f) if (locate(f)==f0)
            for (std::size_t l=0;l<g.fields[f].loops.size();++l)
                for (std::size_t i=0;i<g.fields[f].loops[l].size();++i) {
                    Use s{int(f),int(l),int(i)};
                    const int id0=id_at(s);
                    if (used[f][l][i] || nd.seam[std::size_t(std::abs(id0)-1)]) continue;
                    std::vector<int> loop;
                    nurbs::Loop kl;
                    Use x=s;
                    for (std::size_t step=0;;++step) {
                        require(step<=4*g.edges.size()+8,"moving seams: loop does not close");
                        used[std::size_t(x.field)][std::size_t(x.loop)][std::size_t(x.place)]=1;
                        const int id=id_at(x);
                        loop.push_back(id>0?created[std::size_t(id-1)]:-created[std::size_t(-id-1)]);
                        const auto& k=g.edges[std::size_t(std::abs(id)-1)].curve;
                        kl.push_back(id>0?k:nurbs::times(k));
                        x=next(x);
                        for (std::size_t n=0;nd.seam[std::size_t(std::abs(id_at(x))-1)];++n) {
                            require(n<=g.edges.size(),"moving seams: seams without end");
                            const int z=id_at(x);
                            x=next(z>0?nd.back[std::size_t(z-1)]:nd.forward[std::size_t(-z-1)]);
                        }
                        if (x.field==s.field && x.loop==s.loop && x.place==s.place) break;
                        require(!used[std::size_t(x.field)][std::size_t(x.loop)][std::size_t(x.place)],"moving seams: loop crosses itself");
                    }
                    w.loops.push_back(loop);
                    curves.push_back(kl);
                }
        if (w.loops.empty() && w.d.kind==rolling_ball::Surface::sphere) { whole_sphere(hull,std::move(w),avoid); continue; }
        if (w.loops.empty() && w.d.kind==rolling_ball::Surface::torus) whole_torus(hull,w,avoid);
        require(!w.loops.empty(),"moving seams: face without loop");
        if (w.d.kind==rolling_ball::Surface::sphere) choose_sphere_axis(w.d,curves,avoid);
        hull.faces.push_back(std::move(w));
    }
    Solid out=rolling_ball::solid(hull,avoid);
    out.parts=g.parts;
    out.deviation=g.deviation;
    return out;
}
}

rolling_ball::Surface surface_of(const Field& v,bool& sense) {
    rolling_ball::Surface d;
    auto perpendicular=[](P z) {
        const P h=std::abs(z.x)<.9?P{1,0,0}:P{0,1,0};
        const P x=h-z*dot(h,z);
        return x/norm(x);
    };
    if (v.analytic) {
        const auto& a=*v.analytic;
        const rolling_ball::Surface::Kind s[]={rolling_ball::Surface::plane,rolling_ball::Surface::cylinder,rolling_ball::Surface::cone,
                                         rolling_ball::Surface::sphere,rolling_ball::Surface::torus};
        d.kind=s[a.kind];
        d.o=a.o; d.z=a.z/norm(a.z); d.x=a.x; d.r=a.r;
        if (a.kind==2) d.angle=dmath::atan(a.k);
        if (a.kind==4) d.R=a.k;
        sense=a.sense;
        if (a.kind==0) { d.o=v.c; d.z=v.n; sense=true; }
        return d;
    }
    if (v.radius>0) {
        d.kind=rolling_ball::Surface::cylinder; d.o=v.c; d.z=v.n/norm(v.n); d.x=perpendicular(d.z); d.r=v.radius;
        sense=!v.around;
        return d;
    }
    if (!v.patch.gu) { d.kind=rolling_ball::Surface::plane; d.o=v.c; d.z=v.n; sense=true; return d; }
    d.kind=rolling_ball::Surface::spline; d.patch=v.patch;
    sense=!v.around;
    return d;
}

std::optional<Solid> as_patches(const Solid& g) {
    bool cylinder=false;
    for (auto& v:g.fields) cylinder=cylinder || v.radius>0;
    if (!cylinder || !g.cavities.empty()) return std::nullopt;
    Solid out=redistribute(g,seams(g),{});
    if (environment_set("WKERN_ROUND_TRACE"))
        std::fprintf(stderr,"boolean: cylinder faces as patch: %zu faces became %zu\n",g.fields.size(),out.fields.size());
    return out;
}

std::optional<Solid> move_seams(const Solid& g,const Solid& other,double scale) {
    if (!g.cavities.empty()) return std::nullopt;
    const Seams nd=seams(g);
    if (!nd.something) return std::nullopt;
    const auto faces=planar_faces(other);
    if (!seam_at_face(g,nd,faces,scale)) return std::nullopt;
    // All planar faces of the other solid that touch this solid: no seam goes there.
    const Box d=box_of(g);
    std::vector<std::pair<P,P>> avoid;
    for (auto& w:faces) if (w.d.touches(d,1e-6*scale)) avoid.push_back({w.c,w.n/norm(w.n)});
    Solid out=redistribute(g,nd,avoid);
    if (environment_set("WKERN_ROUND_TRACE"))
        std::fprintf(stderr,"boolean: seams moved (a seam lay nearly in a face of the other solid): %zu faces became %zu\n",
                     g.fields.size(),out.fields.size());
    return out;
}
}
