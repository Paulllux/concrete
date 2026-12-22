// Moving faces of a hull over a vector (see offset/offset.h): the change is the volume the faces sweep.
//
// A face beside the chosen ones stays on its surface, so that surface has to slide in itself along the shift: a plane along it or
// a cylinder with its axis along it. Then the volume between the old and the new place of a chosen face is bounded by the
// surfaces beside it, and moving is a boolean with that volume, also where the shape changes its topology on the way (Zou and Feng
// 2019, equations 2 and 3; see literatuur/face_editing.md). Two forms:
//   - the chosen faces and the parts of the surfaces beside them that close their openings bound a body T (a hole, a boss): the
//     hull without T, minus or plus T at its new place;
//   - otherwise every chosen face is a plane, and it sweeps a prism. A is the union of the prisms outside the hull, B of those
//     inside: (S - (B - A)) + (A - B), so that where the two overlap nothing changes.
#include "offset/offset.h"
#include "offset/openings.h"
#include "boolean/patches.h"
#include "core/types.h"
#include "exact/orientation.h"
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <map>
#include <optional>
#include <string>
#include <utility>
#include <vector>
#include "core/libm.h"

namespace wkern::noffset {
namespace {
using rolling_ball::Face;
using rolling_ball::Hull;
using rolling_ball::Surface;
using free11::P;
using free11::dot;
using free11::cross;
using free11::norm;

[[noreturn]] void refuse(const std::string& why) { throw Unsupported("move faces: "+why); }
std::size_t index(int id) { return std::size_t(std::abs(id)-1); }
P unit_of(P a) { const double l=norm(a); require(l>0,"move faces: zero direction"); return a/l; }

// Does the surface slide in itself along t? In doubles a turned plane contains the shift to rounding only.
bool slides(const Surface& d,P t) {
    const double z[3]={d.z.x,d.z.y,d.z.z},v[3]={t.x,t.y,t.z},o[3]={0,0,0};
    if (d.kind==Surface::plane) return exact::perpendicular(z,o,v) || std::abs(dot(unit_of(d.z),unit_of(t)))<=1e-15;
    if (d.kind==Surface::cylinder) return exact::parallel(z,v) || norm(cross(unit_of(d.z),unit_of(t)))<=1e-15;
    return false;
}
nurbs::Curve shifted(nurbs::Curve k,P t) { for (P& p:k.p) p=p+t; return k; }
std::vector<int> back(const std::vector<int>& loop) {
    std::vector<int> out(loop.rbegin(),loop.rend());
    for (int& id:out) id=-id;
    return out;
}

// The bodies between the chosen faces and the faces that close their openings, each at its new place; first: is it a hole?
std::vector<std::pair<bool,nurbs::Solid>> features(const Hull& r,const std::vector<char>& chosen,const std::vector<Face>& closing,P t) {
    // As a hole the chosen faces look the other way: out of the hole.
    std::vector<Face> faces=closing;
    for (std::size_t f=0;f<r.faces.size();++f) if (chosen[f]) {
        Face v=r.faces[f];
        v.sense=!v.sense;
        for (auto& l:v.loops) l=back(l);
        faces.push_back(std::move(v));
    }
    for (Face& v:faces) if (!slides(v.d,t)) v.d.o=v.d.o+t;
    Hull moved=hull_of(r,std::move(faces),"move faces: the chosen faces and those that close them do not bound a body");
    for (P& p:moved.points) p=p+t;
    for (auto& e:moved.edges) e.k=shifted(std::move(e.k),t);
    std::vector<std::pair<bool,nurbs::Solid>> out;
    for (Hull& part:rolling_ball::parts(moved)) {
        const double v=rolling_ball::solid(part).measure_and_triangulate(false,true).m.v;
        const bool hole=v>0;
        if (!hole) for (Face& f:part.faces) { f.sense=!f.sense; for (auto& l:f.loops) l=back(l); }
        out.push_back({hole,rolling_ball::solid(part)});
    }
    return out;
}

// The prism a planar face sweeps over t; along its edges lie the surfaces of the faces beside it.
nurbs::Solid prism(const Hull& r,std::size_t f,const std::vector<std::array<int,2>>& at,const std::vector<char>& chosen,P t) {
    const Face& v=r.faces[f];
    const P n=unit_of(v.d.z)*(v.sense?1.:-1.);
    const bool up=dot(n,t)>0; // the prism lies on the outside of the face
    Hull u;
    std::map<int,int> point_new,edge_new; // the number at the start; at the end one more (points), and likewise for edges
    auto point=[&](int i) {
        const auto [it,created]=point_new.try_emplace(i,int(u.points.size()));
        if (created) { u.points.push_back(r.points[std::size_t(i)]); u.points.push_back(r.points[std::size_t(i)]+t); }
        return it->second;
    };
    auto edge=[&](int id) { // at the start, in the sense of id; at the end one further
        const int e=std::abs(id);
        auto it=edge_new.find(e);
        if (it==edge_new.end()) {
            const auto& k=r.edges[index(id)];
            const int a=point(k.a),b=point(k.b);
            u.edges.push_back({a,b,k.k});
            u.edges.push_back({a+1,b+1,shifted(k.k,t)});
            it=edge_new.emplace(e,int(u.edges.size())-1).first;
        }
        return id>0?it->second:-it->second;
    };
    std::map<int,int> rise; // per point the edge along t
    auto riser=[&](int p) {
        const auto [it,created]=rise.try_emplace(p,int(u.edges.size())+1);
        if (created) u.edges.push_back({p,p+1,nurbs::line(u.points[std::size_t(p)],u.points[std::size_t(p+1)])});
        return it->second;
    };
    Face begin{v.d,up?!v.sense:v.sense,{}},end{v.d,up?v.sense:!v.sense,{}};
    end.d.o=v.d.o+t;
    for (auto& l:v.loops) {
        std::vector<int> low,high;
        for (int id:l) {
            const int e=edge(id),far=e>0?e+1:e-1;
            low.push_back(e); high.push_back(far);
            const auto& k=r.edges[index(id)];
            auto [q,dir]=k.k.touch(.5);
            dir=dir*(id>0?1.:-1.);
            const int g=at[index(id)][id>0?1:0];
            const bool straight=k.k.g==1;
            Face side;
            if (g>=0 && slides(r.faces[std::size_t(g)].d,t)) side.d=r.faces[std::size_t(g)].d;
            else if (g>=0 && !chosen[std::size_t(g)]) refuse("a face beside the chosen ones does not slide in itself along the shift");
            else if (straight) { side.d.kind=Surface::plane; side.d.o=q; side.d.z=unit_of(cross(dir,t)); side.d.x=unit_of(dir); }
            else refuse("a curved edge between two chosen faces");
            P m;
            side.d.foot(q,m,q);
            side.sense=dot(m,cross(dir,n))>0;
            if (k.a==k.b) side.loops=up?std::vector<std::vector<int>>{{e},{-far}}:std::vector<std::vector<int>>{{-e},{far}};
            else {
                const int a=point(id>0?k.a:k.b),b=point(id>0?k.b:k.a),ra=riser(a),rb=riser(b);
                side.loops={up?std::vector<int>{e,rb,-far,-ra}:std::vector<int>{-e,ra,far,-rb}};
            }
            u.faces.push_back(std::move(side));
        }
        begin.loops.push_back(up?back(low):low);
        end.loops.push_back(up?high:back(high));
    }
    u.faces.push_back(std::move(begin));
    u.faces.push_back(std::move(end));
    return rolling_ball::solid(u);
}
}

nurbs::Solid move_faces(const Hull& r,const std::vector<P>& points,P t) {
    if (!(norm(t)>0)) refuse("zero shift");
    if (rolling_ball::parts(r).size()!=1) refuse("the solid consists of separate parts");
    auto chosen=choose_faces(r,points,"move faces");
    if (std::find(chosen.begin(),chosen.end(),char(0))==chosen.end()) refuse("all faces chosen");
    std::vector<std::array<int,2>> at(r.edges.size(),{-1,-1});
    for (std::size_t f=0;f<r.faces.size();++f) for (auto& l:r.faces[f].loops) for (int id:l) at[index(id)][id>0?0:1]=int(f);
    // A face that slides in itself and borders only on chosen faces goes with them: the floor of a blind hole.
    for (bool more=true;more;) {
        more=false;
        for (std::size_t f=0;f<r.faces.size();++f) if (!chosen[f] && slides(r.faces[f].d,t)) {
            bool inside=true;
            for (auto& l:r.faces[f].loops) for (int id:l) {
                const int g=at[index(id)][id>0?1:0];
                inside=inside && (g==int(f) || (g>=0 && chosen[std::size_t(g)]));
            }
            if (inside) { chosen[f]=1; more=true; }
        }
    }
    std::optional<std::vector<Face>> closing;
    std::string reason;
    try { closing=closing_faces(r,chosen); require_clear(r,chosen,*closing); }
    catch (const Unsupported& e) { reason=e.what(); closing.reset(); }
    if (closing) {
        for (auto& v:*closing) if (!slides(v.d,t)) refuse("a face beside the chosen ones does not slide in itself along the shift");
        auto s=rolling_ball::solid(close_openings(r,chosen,*closing));
        for (auto& [hole,body]:features(r,chosen,*closing,t)) s=patches::boolean(s,body,hole?'-':'+');
        return s;
    }
    std::optional<nurbs::Solid> outside,inside;
    for (std::size_t f=0;f<r.faces.size();++f) if (chosen[f] && !slides(r.faces[f].d,t)) {
        if (r.faces[f].d.kind!=Surface::plane) refuse("a curved face that is not part of a hole or boss; "+reason);
        const bool up=dot(r.faces[f].d.z,t)*(r.faces[f].sense?1:-1)>0;
        auto& tool=up?outside:inside;
        auto p=prism(r,f,at,chosen,t);
        tool=tool?patches::boolean(*tool,p,'+'):std::move(p);
    }
    if (!outside && !inside) refuse("the chosen faces slide in themselves, so nothing moves");
    if (outside && inside && !patches::separated(*outside,*inside)) {
        auto a=patches::boolean(*outside,*inside,'-');
        inside=patches::boolean(*inside,*outside,'-');
        outside=std::move(a);
    }
    auto s=rolling_ball::solid(r);
    if (inside) s=patches::boolean(s,*inside,'-');
    if (outside) s=patches::boolean(s,*outside,'+');
    return s;
}
}
