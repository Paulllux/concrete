// Face removal on a general hull (DeleteFace), see offset/offset.h.
//
// The chosen faces form a feature (a hole, a bore, a protrusion) if every edge between a chosen and a free face
// lies in a loop of that free face that consists only of such edges. Such a loop is the mouth of the feature in
// the neighboring face. Removing the feature is then: the chosen faces go, and the mouth drops out of the
// neighbor, which continues over its own surface (exactly the same surface; no new geometry). Conditions, each
// with its own reason when it fails:
//   - the mouth is a hole in the neighbor (not an outer loop, and on a cylinder or cone not around the axis: a loop
//     around the axis does not close in the face itself; there two neighbors must be extended and merged);
//   - the neighbor keeps a boundary;
//   - the solid is connected and nothing but the neighbor itself lies in the mouth (no vertex in the mouth, no edge
//     that crosses the face of the mouth inside the mouth);
//   - after the removal the hull closes: every edge exactly twice, in opposite senses.
// If that fails, the 2.5D operation (noffset::remove_faces: extend the neighbors and cut again), and then closing the
// opening on the one surface that lies around it, over the seams between its faces (offset/openings.h).
#include "offset/offset.h"
#include "offset/openings.h"
#include "core/types.h"
#include <algorithm>
#include <cmath>
#include <string>
#include "core/libm.h"

namespace wkern::noffset {
namespace {
using rolling_ball::Surface;
using rolling_ball::Hull;
using free11::P;
using free11::dot;
using free11::cross;
using free11::norm;
constexpr double pi=3.14159265358979323846;

P unit_v(P a) { const double l=norm(a); require(l>0,"delete faces: zero direction"); return a/l; }

// The points of a loop (every edge in its sense, n steps per edge, without the last point of an edge).
std::vector<P> loop_points(const Hull& r,const std::vector<int>& loop,int n) {
    std::vector<P> out;
    for (int id:loop) {
        const auto& k=r.edges[std::size_t(std::abs(id)-1)].k;
        for (int i=0;i<n;++i) out.push_back(k(id>0?double(i)/n:1-double(i)/n));
    }
    return out;
}

// Why the loop is not a hole in face v (empty if it is a hole). A hole runs clockwise seen from outside (the
// face lies to the left of the edges, the outer loop counterclockwise).
std::string no_hole(const Hull& r,const rolling_ball::Face& v,const std::vector<int>& loop) {
    const auto q=loop_points(r,loop,32);
    const double sense=v.sense?1:-1;
    const auto& d=v.d;
    if (d.kind==Surface::plane) {
        P a{};
        for (std::size_t i=0;i<q.size();++i) a=a+cross(q[i]-q[0],q[(i+1)%q.size()]-q[0]);
        if (dot(a,d.z)*sense<0) return {};
        return "delete faces: the mouth is the outer boundary of a neighboring face (the face would vanish)";
    }
    if (d.kind==Surface::cylinder || d.kind==Surface::cone) {
        // (u, v) on the surface: u the angle about the axis from x, v along the axis. The sense of (u, v)
        // against the natural normal of the surface from foot().
        const P z=unit_v(d.z),x=unit_v(d.x-z*dot(d.x,z)),y=cross(z,x);
        auto angle=[&](P p){ const P e=p-d.o; return dmath::atan2(dot(e,y),dot(e,x)); };
        double u0=angle(q[0]),u=u0,area=0,v=dot(q[0]-d.o,z);
        for (std::size_t i=1;i<=q.size();++i) {
            const P p=q[i%q.size()];
            double du=angle(p)-std::fmod(u,2*pi);
            while (du>pi) du-=2*pi;
            while (du<-pi) du+=2*pi;
            const double un=u+du,vn=dot(p-d.o,z);
            area+=(u*vn-un*v)/2;
            u=un; v=vn;
        }
        if (std::abs(u-u0)>pi)
            return "delete faces: the mouth runs around the axis of a neighboring face (extend and merge the neighbors)";
        // dp/du x dp/dv points away from the axis (cylinder) or slanted away from it (cone with radius > 0).
        P n;
        const P p0=q[0];
        d.foot(p0,n,p0);
        const P e=p0-d.o,radial=e-z*dot(e,z);
        const double s=dot(n,radial)>0?1:-1;
        if (area*s*sense<0) return {};
        return "delete faces: the mouth is the outer boundary of a neighboring face (the face would vanish)";
    }
    return "delete faces: closing a mouth in a sphere, torus or B-spline face is not supported yet";
}

// Does q (in the plane of the loop) lie inside the polygon of the loop? Winding in the plane perpendicular to
// n.
bool inner_loop(const std::vector<P>& loop,P n,P q) {
    const P x=unit_v(std::abs(n.x)<.9?cross(n,P{1,0,0}):cross(n,P{0,1,0})),y=cross(unit_v(n),x);
    double w=0;
    for (std::size_t i=0;i<loop.size();++i) {
        const P a=loop[i]-q,b=loop[(i+1)%loop.size()]-q;
        w+=dmath::atan2(dot(a,x)*dot(b,y)-dot(a,y)*dot(b,x),dot(a,x)*dot(b,x)+dot(a,y)*dot(b,y));
    }
    return std::abs(w)>pi;
}
}

Hull close_openings(const Hull& r,const std::vector<char>& chosen,const std::vector<rolling_ball::Face>& closing) {
    std::vector<rolling_ball::Face> faces;
    for (std::size_t f=0;f<r.faces.size();++f) if (!chosen[f]) faces.push_back(r.faces[f]);
    std::vector<char> added(faces.size(),0);
    faces.insert(faces.end(),closing.begin(),closing.end());
    added.resize(faces.size(),1);
    const Hull closed=hull_of(r,std::move(faces),"the hull does not close");
    require(rolling_ball::parts(closed).size()==1,"the solid falls apart without the chosen faces");
    // Nothing left but one torus: the kernel writes that as one face with two seams.
    const auto& d=closing.front().d;
    const double tol=1e-9*std::max(1.,r.size());
    if (d.kind==Surface::torus && std::all_of(closed.faces.begin(),closed.faces.end(),[&](auto& v) { return same_carrier(v.d,d,tol); })) {
        Hull u;
        u.deviation=r.deviation;
        const P p=d.o+d.x*(d.R+d.r);
        u.points={p};
        u.edges={{0,0,rolling_ball::arc(d.o,d.z,p,p)},{0,0,rolling_ball::arc(d.o+d.x*d.R,cross(d.x,d.z),p,p)}};
        const bool out=closing.front().sense;
        u.faces={{d,out,{out?std::vector<int>{1,2,-1,-2}:std::vector<int>{2,1,-2,-1}}}};
        return u;
    }
    std::vector<int> number;
    const Hull one=joined(closed,Join::all,number,added);
    Hull u=hull_of(one,one.faces,"join faces: the hull does not close");
    try { rolling_ball::solid(u).check(); return u; }
    catch (const Unsupported&) { return closed; }
}

Hull remove_general(const Hull& r,const std::vector<P>& points) {
    const auto chosen=choose_faces(r,points,"delete faces");
    const std::size_t n=r.faces.size();
    std::size_t count=0;
    for (char c:chosen) count+=c?1:0;
    require(count>0,"delete faces: no face chosen");
    require(count<n,"delete faces: all faces chosen");
    std::vector<std::vector<std::size_t>> at(r.edges.size());
    for (std::size_t f=0;f<n;++f) for (auto& l:r.faces[f].loops) for (int id:l) at[std::size_t(std::abs(id)-1)].push_back(f);
    auto to_chosen=[&](int id,std::size_t f) {
        for (std::size_t g:at[std::size_t(std::abs(id)-1)]) if (g!=f && chosen[g]) return true;
        return false;
    };
    std::string reason;
    struct Mouth { std::size_t face; std::vector<int> loop; };
    std::vector<Mouth> mouths;
    std::vector<rolling_ball::Face> over;
    for (std::size_t f=0;f<n && reason.empty();++f) {
        if (chosen[f]) continue;
        const auto& v=r.faces[f];
        rolling_ball::Face w=v;
        w.loops.clear();
        for (auto& l:v.loops) {
            std::size_t to=0;
            for (int id:l) to+=to_chosen(id,f)?1:0;
            if (to==0) { w.loops.push_back(l); continue; }
            if (to<l.size()) {
                reason="delete faces: a neighboring face must be extended over its surface and cut again "
                      "(a loop with chosen and free edges)";
                break;
            }
            reason=no_hole(r,v,l);
            if (!reason.empty()) break;
            mouths.push_back({f,l});
        }
        if (!reason.empty()) break;
        if (w.loops.empty() && v.d.kind!=Surface::sphere && v.d.kind!=Surface::torus)
            reason="delete faces: a neighboring face keeps no boundary";
        over.push_back(std::move(w));
    }
    if (reason.empty() && mouths.empty()) reason="delete faces: the chosen faces touch no free face";
    if (reason.empty() && rolling_ball::parts(r).size()!=1) reason="delete faces: the solid consists of separate parts";
    // Nothing else in a mouth. A planar mouth: no vertex of a free face inside it, and no free edge that crosses its plane
    // inside it. A mouth in a cylinder or cone: the part of the surface that closes it stays clear of every free face.
    if (reason.empty()) {
        std::vector<rolling_ball::Face> curved;
        for (auto& m:mouths) if (r.faces[m.face].d.kind!=Surface::plane) {
            std::vector<int> back(m.loop.rbegin(),m.loop.rend());
            for (int& id:back) id=-id;
            curved.push_back({r.faces[m.face].d,r.faces[m.face].sense,{back}});
        }
        try { require_clear(r,chosen,curved); }
        catch (const Unsupported& e) { reason=e.what(); }
    }
    if (reason.empty()) {
        const double size=std::max(1.,r.size()),tol=1e-9*size;
        std::vector<char> in_mouth(r.edges.size(),0),freeform(r.edges.size(),0);
        for (auto& m:mouths) for (int id:m.loop) in_mouth[std::size_t(std::abs(id)-1)]=1;
        for (std::size_t e=0;e<r.edges.size();++e) {
            bool only_chosen=true;
            for (std::size_t g:at[e]) only_chosen=only_chosen && chosen[g];
            freeform[e]=!only_chosen && !in_mouth[e];
        }
        for (auto& m:mouths) {
            const auto& d=r.faces[m.face].d;
            if (d.kind!=Surface::plane) continue;
            const auto loop=loop_points(r,m.loop,64);
            const P nz=unit_v(d.z);
            for (std::size_t e=0;e<r.edges.size() && reason.empty();++e) {
                if (!freeform[e]) continue;
                // edges of the neighboring face itself lie in the plane outside the mouth (other loops of the
                // same face)
                bool own=false;
                for (auto& l:r.faces[m.face].loops) for (int id:l) own=own || std::size_t(std::abs(id)-1)==e;
                if (own) continue;
                const auto& k=r.edges[e].k;
                const int steps=64;
                double previous=dot(k(0)-d.o,nz);
                for (int i=0;i<=steps && reason.empty();++i) {
                    const double t=double(i)/steps;
                    const P p=k(t);
                    const double h=dot(p-d.o,nz);
                    auto check=[&](P q){
                        if (inner_loop(loop,nz,q-nz*dot(q-d.o,nz)))
                            reason="delete faces: another part of the solid lies in the mouth of the feature";
                    };
                    if (std::abs(h)<=tol) check(p);
                    else if (i>0 && ((previous<-tol && h>tol) || (previous>tol && h<-tol))) {
                        // the intersection point between t - 1/steps and t, bisected
                        double a=t-1./steps,b=t,ha=previous;
                        for (int j=0;j<60;++j) {
                            const double c=(a+b)/2,hc=dot(k(c)-d.o,nz);
                            if ((hc<0)==(ha<0)) { a=c; ha=hc; } else b=c;
                        }
                        check(k((a+b)/2));
                    }
                    previous=h;
                }
            }
        }
    }
    if (reason.empty()) return hull_of(r,std::move(over),"delete faces: the hull does not close after leaving out the mouths");
    // Otherwise extend the neighbors and cut again (the 2.5D operation), or close the opening on the surface around it.
    try { return remove_faces(r,points); }
    catch (const Unsupported& e) { reason+=std::string("; 2,5D: ")+e.what(); }
    try {
        require(rolling_ball::parts(r).size()==1,"the solid consists of separate parts");
        const auto closing=closing_faces(r,chosen);
        require_clear(r,chosen,closing);
        return close_openings(r,chosen,closing);
    }
    catch (const Unsupported& e) { throw Unsupported(reason+"; "+e.what()); }
}
}
