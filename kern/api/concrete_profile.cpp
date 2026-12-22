// Solids from planar profiles of any curves: extrusion in any direction and revolution (see concrete.h).
#include "concrete_parity.h"
#include "../src/core/libm.h"
#include <algorithm>
#include <array>
#include <cmath>
#include <functional>
#include <memory>
#include <optional>

namespace concrete {
using namespace parity;

namespace {
using wkern::free11::cross;
using wkern::free11::dot;
using wkern::free11::norm;

// A piece of a boundary, with the center and radius when it is a circular arc.
struct Arc { nurbs::Curve c; std::optional<NP> m; double r=0; };
struct Profile { std::vector<std::vector<Arc>> loops; NP n; }; // the outer boundary counterclockwise about n, the holes clockwise

// Where a curve has to be cut before it sweeps a patch: at a crease, and halfway when it is closed.
std::vector<double> cuts(const nurbs::Curve& c) {
    std::vector<double> at;
    const bool closed=norm(c.p.back()-c.p.front())<=nurbs::Solid::resolution;
    for (std::size_t i=std::size_t(c.g)+1;i<c.p.size();++i) {
        const double t=c.k[i];
        if (c.k[i-1]==t || std::count(c.k.begin(),c.k.end(),t)<c.g) continue;
        const NP u=c.p[i]-c.p[i-1],v=c.p[i-1]-c.p[i-2]; // from and to the pole at t
        const bool smooth=norm(cross(u,v))<=1e-9*norm(u)*norm(v) && dot(u,v)>0;
        if (!smooth || (closed && t==.5)) at.push_back(t);
    }
    if (closed && std::find(at.begin(),at.end(),.5)==at.end()) at.insert(std::upper_bound(at.begin(),at.end(),.5),.5);
    return at;
}
Profile profile(const std::vector<Path>& edges,const std::string& what) {
    auto f=planar_loops(edges,what);
    Profile out;
    out.n=f.n;
    for (auto& loop:f.loops) {
        nurbs::Loop pieces;
        auto& arcs=out.loops.emplace_back();
        for (auto& k:loop) for (auto& c:cut(k,cuts(k))) {
            Arc a{c,{},0};
            std::vector<NP> q;
            for (int i=0;i<=16;++i) q.push_back(c(i/16.));
            if (const auto s=wkern::rolling_ball::recognize(q,1e-13*std::max(1.,f.size));s.kind==2) { a.m=s.c; a.r=s.R; }
            else if (s.kind==1) a.c=nurbs::line(c.p.front(),c.p.back());
            pieces.push_back(a.c);
            arcs.push_back(std::move(a));
        }
        loop=std::move(pieces);
    }
    nurbs::Solid face;
    face.face(f.loops.front(),{f.loops.begin()+1,f.loops.end()});
    nurbs::check_loops(face); // a boundary that crosses itself sweeps no solid
    return out;
}
bool straight(const nurbs::Curve& c) { return c.g==1 && c.p.size()==2; }

// The label of a patch: its normal against the outward normal of the surface.
std::shared_ptr<nurbs::Analytic> labelled(nurbs::Analytic a,const nurbs::Patch& l) {
    const auto J=l(.5,.5);
    const NP n=cross(J.du,J.dv),z=a.z/norm(a.z);
    NP w=J.p-a.o;
    w=w-z*dot(w,z);
    if (!(norm(w)>0) || !(norm(n)>0)) return nullptr;
    NP outer=w;
    if (a.kind==3) outer=J.p-a.o;
    else if (a.kind==4) outer=J.p-(a.o+w*(a.k/norm(w)));
    else if (a.kind==2) outer=w-z*(norm(w)*a.k);
    a.sense=dot(n,outer)>0;
    return std::make_shared<nurbs::Analytic>(a);
}

// Loops in a plane through the axis, the first is the outer boundary.
Solid turned(const std::vector<std::vector<Arc>>& loops,P o,P axis,double degrees) {
    require(degrees>0 && degrees<=360,"revolve: angle between 0 and 360 degrees");
    const P z=unit(axis,"revolution");
    // The profile lies in a half plane through the axis: x points from the axis to the profile, y = z x x.
    P x{};
    double magnitude=0;
    for (auto& loop:loops) for (auto& k:loop) for (int i=0;i<8;++i) {
        const P r=min(cp(k.c(i/8.)),o);
        const P d=min(r,mul(z,inp(r,z)));
        if (length(d)>length(x)) x=d;
        magnitude=std::max(magnitude,length(r));
    }
    x=unit(x,"revolve (profile on the axis)");
    const P y=uitp(z,x);
    const double tol=1e-9*std::max(1.,magnitude);
    // On the axis: only up to the rounding of the inner product itself (1e-14 of the size), not 1e-9: a profile
    // point 6e-9 mm from the axis is not on the axis (the narrow piece would silently drop out). Further than
    // the rounding on the other side of the axis: refuse.
    const double on_the_axis=1e-14*std::max(1.,magnitude);
    // Every piece of the profile about the axis (nurbs::rotate in the axes x, y, z). The outer boundary runs
    // counter-clockwise in (rho, a), a hole clockwise: the normal of every patch then points outward. For a partial
    // revolution two planar caps close it (the profile in the begin and end half plane, with the pieces on the axis).
    return capture("revolution",[&]{
        std::vector<std::vector<Arc>> local; // in (rho, 0, z)
        for (auto& loop:loops) {
            auto& lok=local.emplace_back();
            double area=0;
            for (auto& k:loop) {
                Arc st{k.c,{},0};
                for (auto& q:st.c.p) {
                    const P r=min(cp(q),o);
                    require(std::abs(inp(r,y))<=tol,"revolve: the profile does not lie in a plane through the axis");
                    require(inp(r,x)>=-on_the_axis,"revolve: profile on both sides of the axis");
                    q={inp(r,x)<=on_the_axis?0.:inp(r,x),0.,inp(r,z)};
                }
                for (int j=0;j<16;++j) { const NP a=st.c(j/16.),b=st.c((j+1)/16.); area+=a.x*b.z-b.x*a.z; }
                if (k.m) {
                    const P r=min(cp(*k.m),o);
                    if (std::abs(inp(r,y))<=on_the_axis) {
                        st.m=NP{std::abs(inp(r,x))<=on_the_axis?0.:inp(r,x),0.,inp(r,z)};
                        st.r=k.r;
                    }
                }
                lok.push_back(std::move(st));
            }
            require(std::abs(area)>1e-12*magnitude*magnitude,"revolve: profile without area");
            if ((area<0)==(local.size()==1)) { std::reverse(lok.begin(),lok.end()); for (auto& st:lok) st.c=nurbs::times(st.c); }
        }
        auto back=[&](NP q){ return np(plus(o,plus(mul(x,q.x),plus(mul(y,q.y),mul(z,q.z))))); };
        const double angle=degrees*wkern::pi_d/180;
        // A multiple of 90 degrees exactly (nurbs::rotate_quarters): the seam after a full revolution and the
        // caps after a half one then lie exactly where the input means them (cos 180° = -1, not
        // -0.99999999999999982).
        const int quarters=std::fmod(degrees,90.)==0?int(degrees/90):0;
        nurbs::Solid g;
        std::vector<nurbs::Loop> begins,ends;
        // The exact surface of a piece (as label, like the extrusion): a segment parallel to the axis gives a
        // cylinder, an oblique segment a cone, an arc with its center on the axis a sphere, otherwise a torus.
        auto label=[&](const Arc& st,const nurbs::Patch& l)->std::shared_ptr<nurbs::Analytic> {
            const auto& c=st.c;
            nurbs::Analytic a;
            a.z=np(z); a.x=np(x);
            const NP p0=c.p.front(),p1=c.p.back();
            if (straight(c)) {
                a.o=back({0,0,p0.z}); a.r=p0.x;
                if (std::abs(p0.x-p1.x)<=on_the_axis) a.kind=1;
                else {
                    const double t=(p1.x-p0.x)/(p1.z-p0.z);
                    a.kind=2; a.k=std::abs(t);
                    if (t<0) a.z=np(mul(z,-1));
                    if (!(a.k>0) || !std::isfinite(a.k)) return nullptr;
                }
            } else if (st.m && st.r>0) {
                const NP m=*st.m;
                a.o=back({0,0,m.z}); a.r=st.r;
                if (m.x==0) a.kind=3;
                else if (m.x>st.r) { a.kind=4; a.k=m.x; }
                else return nullptr; // spindle torus: no surface in STEP
            } else return nullptr;
            return labelled(a,l);
        };
        for (auto& lok:local) {
            auto& begin=begins.emplace_back();
            auto& end=ends.emplace_back();
            for (auto& st:lok) {
                const auto& c=st.c;
                bool on_axis=true;
                for (auto& q:c.p) on_axis=on_axis && q.x==0;
                auto b0=c;
                for (auto& q:b0.p) q=back(q);
                if (on_axis) { begin.push_back(b0); end.push_back(b0); continue; } // a piece on the axis sweeps nothing
                // A full revolution in two half patches (0 - 180 and 180 - 360 degrees): no patch runs around its
                // axis, so no seam occurs twice in one loop (the boundary of a face stays a polygon in its chart).
                std::vector<nurbs::Patch> laps;
                if (quarters==4) { laps.push_back(nurbs::rotate_quarters(c,0,2)); laps.push_back(nurbs::rotate_quarters(c,2,2)); }
                else laps.push_back(quarters?nurbs::rotate_quarters(c,0,quarters):nurbs::rotate(c,0,angle));
                for (auto& l:laps) for (auto& row:l.p) for (auto& q:row) q=back(q);
                const auto& l=laps.front();
                auto b1=c;
                b1.p=laps.back().p.back();
                b1.w.clear();
                for (std::size_t j2=0;j2<c.p.size();++j2) b1.w.push_back(laps.back().w.back()[j2]);
                b0.p=l.p.front();
                begin.push_back(b0); end.push_back(b1);
                // A segment perpendicular to the axis sweeps a planar face (disk, ring or sector): a plane with its
                // edges, no patch. A boolean then recognizes coincidence with a face of another solid exactly.
                if (straight(c) && std::abs(c.p.front().z-c.p.back().z)<=on_the_axis) {
                    const NP r0=c.p.front(),r1=c.p.back();
                    if (quarters==4) {
                        // Full revolution: the outer circle (two halves) as outer loop, the inner one as hole.
                        const nurbs::Loop k0{nurbs::edge(laps[0],0),nurbs::edge(laps[1],0)};
                        const nurbs::Loop k2{nurbs::edge(laps[1],2),nurbs::edge(laps[0],2)};
                        const bool zero0=r0.x==0,zero1=r1.x==0;
                        std::vector<nurbs::Loop> holes;
                        if (!(r0.x>r1.x?zero1:zero0)) holes.push_back(r0.x>r1.x?k2:k0);
                        g.face(r0.x>r1.x?k0:k2,holes);
                    } else g.face({nurbs::edge(l,0),nurbs::edge(l,1),nurbs::edge(l,2),nurbs::edge(l,3)});
                    auto a=std::make_shared<nurbs::Analytic>();
                    // The normal is the axis (exactly from the input), with the sense of the loop.
                    a->kind=0; a->o=back({0,0,r0.z}); a->x=np(x); a->sense=true;
                    a->z=np(wkern::free11::dot(g.fields.back().n,np(z))>0?z:mul(z,-1));
                    g.fields.back().analytic=a;
                    continue;
                }
                for (auto& patch:laps) {
                    g.append(patch);
                    if (auto a=label(st,patch)) g.fields.back().analytic=a;
                }
            }
        }
        require(!g.fields.empty(),"revolve: the profile lies on the axis");
        if (degrees<360) {
            for (auto& l:ends) l=nurbs::times(l);
            for (auto* cap:{&begins,&ends}) g.face(cap->front(),{cap->begin()+1,cap->end()});
            // At a multiple of 90 degrees the caps lie exactly in the half planes at 0 and at the angle: their
            // surface (normal -y at the begin, (-sin, cos) times -1 at the end) is exact.
            if (quarters) {
                static const int cs[4][2]={{1,0},{0,1},{-1,0},{0,-1}};
                const P nb=mul(y,-1),ne=plus(mul(x,-cs[quarters%4][1]),mul(y,cs[quarters%4][0]));
                for (int z2=0;z2<2;++z2) {
                    auto& v=g.fields[g.fields.size()-2+std::size_t(z2)];
                    auto a=std::make_shared<nurbs::Analytic>();
                    const P n=z2?ne:nb;
                    a->kind=0; a->o=np(o); a->x=np(z); a->sense=true;
                    a->z=np(wkern::free11::dot(v.n,np(n))>0?n:mul(n,-1));
                    v.analytic=a;
                }
            }
        }
        require(directed_volume(g)>0,"revolve: solid oriented inward");
        return free_solid(degrees==360 && loops.size()>1?pack(g,"revolution"):std::move(g)); // full turn: a hole is a cavity
    });
}
}

Solid revolution(const Sketch& s,P o,P axis,double degrees) {
    std::vector<std::optional<NP>> center_points;
    const auto k=capture("revolution",[&]{ return sketch_curves(s,center_points); });
    std::vector<Arc> loop;
    for (std::size_t i=0;i<k.size();++i) {
        Arc a{k[i],{},0};
        if (i<center_points.size() && center_points[i] && i<s.nodes.size()) { a.m=center_points[i]; a.r=std::abs(s.nodes[i].r); }
        loop.push_back(std::move(a));
    }
    return turned({loop},o,axis,degrees);
}
Solid revolution(const std::vector<Path>& edges,P o,P axis,double degrees) {
    return turned(capture("revolution",[&]{ return profile(edges,"revolve"); }).loops,o,axis,degrees);
}

Solid extrusion(const std::vector<Path>& edges,P by) {
    return parity::prism(edges,by,[](NP q){ return q; },[&](NP q){ return q+np(by); });
}
Solid parity::prism(const std::vector<Path>& edges,P by,const std::function<NP(NP)>& from,const std::function<NP(NP)>& to) {
    return capture("extrusion",[&]{
        const NP d=np(by);
        require(norm(d)>0 && std::isfinite(norm(d)),"extrude: no direction");
        auto f=profile(edges,"extrude");
        const NP z=d/norm(d);
        require(std::abs(dot(z,f.n))>1e-9,"extrude: the direction lies in the plane of the profile");
        const bool under=dot(z,f.n)<0; // seen from the side it goes to, the outer boundary runs counterclockwise
        const bool upright=norm(cross(z,f.n))<=1e-14; // only then an arc sweeps a cylinder
        nurbs::Solid g;
        std::vector<nurbs::Loop> begin,end;
        for (auto& loop:f.loops) {
            if (under) { std::reverse(loop.begin(),loop.end()); for (auto& a:loop) a.c=nurbs::times(a.c); }
            auto& b=begin.emplace_back();
            auto& e=end.emplace_back();
            for (auto& a:loop) {
                auto near=a.c,far=a.c;
                for (auto& q:near.p) q=from(q);
                for (auto& q:far.p) q=to(q);
                for (std::size_t i=0;i<near.p.size();++i) require(dot(far.p[i]-near.p[i],d)>0,"sweep: a straight piece of the path is too short for the profile between the corners at its ends");
                b.push_back(near); e.push_back(far);
                if (straight(a.c)) {
                    const NP p=near.p.front(),q=near.p.back();
                    g.face({near,nurbs::line(q,far.p.back()),nurbs::times(far),nurbs::line(far.p.front(),p)});
                    continue;
                }
                const auto l=nurbs::ruled(near,far);
                g.append(l);
                if (!a.m || !upright) continue;
                nurbs::Analytic s;
                s.kind=1; s.o=*a.m; s.z=z; s.r=a.r;
                s.x=a.c.p.front()-*a.m;
                s.x=s.x/norm(s.x);
                g.fields.back().analytic=labelled(s,l);
            }
            b=nurbs::times(b);
        }
        for (auto* cap:{&begin,&end}) g.face(cap->front(),{cap->begin()+1,cap->end()});
        require(directed_volume(g)>0,"extrude: solid oriented inward");
        return free_solid(std::move(g));
    });
}
}
