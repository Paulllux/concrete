#pragma once
// Arguments of the Python modules (api/python_body.cpp, native/occtsuite/occtkern.cpp): a method gets its numbers, points,
// sketches and curves as JSON.
#include "concrete.h"
#include "../src/core/recipe_json.h"
#include <array>
#include <charconv>
#include <cmath>
#include <cstddef>
#include <initializer_list>
#include <optional>
#include <string>
#include <vector>

namespace concrete::arguments {
using W=wkern::parameters::W;

inline std::string number(double x) {
    if (!std::isfinite(x)) return "null";
    char b[40];
    auto r=std::to_chars(b,b+sizeof b,x);
    return std::string(b,r.ptr);
}
inline std::string point(P p) { return "["+number(p.x)+","+number(p.y)+","+number(p.z)+"]"; }

inline double num(const W& w) {
    if (w.kind!='#') throw Error("argument: number expected");
    return std::stod(w.s);
}
inline bool truthy(const W& w) { return w.kind=='l' && w.s=="true"; }
inline P pnt(const W& w) {
    if (w.kind!='[' || w.a.size()!=3) throw Error("argument: point [x, y, z] expected");
    return {num(w.a[0]),num(w.a[1]),num(w.a[2])};
}
inline const W& arg(const W& a,std::size_t i,const std::string& m) {
    if (a.kind!='[' || i>=a.a.size()) throw Error(m+": too few arguments");
    return a.a[i];
}
inline const W& field(const W& w,const char* k) {
    const W* v=w.field(k);
    if (!v) throw Error(std::string("argument: field ")+k+" is missing");
    return *v;
}
inline std::vector<double> numbers(const W& w) {
    std::vector<double> v;
    for (auto& x:w.a) v.push_back(num(x));
    return v;
}
inline Sketch sketch(const W& w) {
    Sketch s;
    s.o=pnt(field(w,"o"));
    s.u=pnt(field(w,"u"));
    s.v=pnt(field(w,"v"));
    for (auto& k:field(w,"nodes").a) {
        if (k.a.size()<2) throw Error("sketch: node [x, y, r, large] expected");
        Sketch::Node q;
        q.x=num(k.a[0]);
        q.y=num(k.a[1]);
        if (k.a.size()>2) q.r=num(k.a[2]);
        if (k.a.size()>3) q.large=truthy(k.a[3]);
        s.nodes.push_back(q);
    }
    return s;
}
// Curves as {"g": degree, "k": full knot vector on [0, 1], "p": poles, "w": weights (left out: all 1)}.
inline Path path(const W& w) {
    Path p;
    for (auto& c:w.a) {
        Curve& k=p.emplace_back();
        k.degree=int(num(field(c,"g")));
        k.knots=numbers(field(c,"k"));
        for (auto& q:field(c,"p").a) k.poles.push_back(pnt(q));
        if (const W* g=c.field("w")) k.weights=numbers(*g);
    }
    return p;
}
// A surface {"kind", "o", "axis", "radius", "major_radius", "half_angle"}.
inline SurfaceShape surface(const W& w) {
    SurfaceShape s;
    const std::string k=field(w,"kind").s;
    bool known=false;
    for (auto x:{FaceKind::plane,FaceKind::cylinder,FaceKind::cone,FaceKind::sphere,FaceKind::torus}) if (k==name(x)) { s.kind=x; known=true; }
    if (!known) throw Error("a plane, cylinder, cone, sphere or torus expected, not a "+k+" face");
    s.o=pnt(field(w,"o"));
    s.axis=pnt(field(w,"axis"));
    if (const W* v=w.field("radius")) s.radius=num(*v);
    if (const W* v=w.field("major_radius")) s.major_radius=num(*v);
    if (const W* v=w.field("half_angle")) s.half_angle=num(*v);
    if (const W* v=w.field("x")) s.x=pnt(*v);
    return s;
}
// Any surface, also a B-spline {"kind": "bspline", "degree_u", "degree_v", "knots_u", "knots_v", "poles", "weights"}.
inline SurfaceShape any_surface(const W& w) {
    if (field(w,"kind").s!="bspline") return surface(w);
    SurfaceShape s;
    s.kind=FaceKind::bspline;
    s.degree_u=int(num(field(w,"degree_u"))); s.degree_v=int(num(field(w,"degree_v")));
    s.knots_u=numbers(field(w,"knots_u")); s.knots_v=numbers(field(w,"knots_v"));
    for (auto& row:field(w,"poles").a) {
        auto& r=s.poles.emplace_back();
        for (auto& p:row.a) r.push_back(pnt(p));
    }
    if (const W* q=w.field("weights")) for (auto& row:q->a) s.weights.push_back(numbers(row));
    return s;
}
// A limit of a sweep: an amount, "past", or a surface; with "through": true to where the sweep leaves the body it bounds.
inline Limit limit(const W& w) {
    if (w.kind=='#') return Limit::at(num(w));
    if (w.kind=='{') return w.field("through")?Limit::through(surface(w)):Limit::up_to(surface(w));
    if (w.s!="past") throw Error("limit: an amount, \"past\" or a surface expected");
    return Limit::beyond();
}
// The pieces of a set of solids: per piece the solid and in which of the solids given it lies.
inline std::vector<Cell> pieces(const W& flags,const std::vector<const Solid*>& solids) {
    std::vector<Cell> c;
    for (std::size_t i=0;i<flags.a.size();++i) {
        c.push_back({*solids.at(i),{}});
        for (auto& f:flags.a[i].a) c.back().inside.push_back(num(f)!=0);
    }
    return c;
}
inline std::vector<SurfaceShape> surfaces(const W& w) {
    std::vector<SurfaceShape> s;
    for (auto& x:w.a) s.push_back(surface(x));
    return s;
}
inline std::vector<Path> paths(const W& w) {
    std::vector<Path> v;
    for (auto& x:w.a) v.push_back(path(x));
    return v;
}
inline std::string text(const Path& path) {
    auto row=[](const std::vector<double>& v) {
        std::string s="[";
        for (double x:v) s+=(s.size()>1?",":"")+number(x);
        return s+"]";
    };
    std::string s="[";
    for (auto& c:path) {
        s+=(s.size()>1?",{\"g\":":"{\"g\":")+std::to_string(c.degree)+",\"k\":"+row(c.knots)+",\"p\":[";
        for (std::size_t i=0;i<c.poles.size();++i) s+=(i?",":"")+point(c.poles[i]);
        s+="]"+(c.weights.empty()?std::string():",\"w\":"+row(c.weights))+"}";
    }
    return s+"]";
}
// sew_faces [[{surface, "sense", "loops": [path, ...]}, ...] or nothing, tolerance], solids: the faces given, or those of the solids.
inline Sewn sewn(const W& a,const std::vector<const Solid*>& solids) {
    const double tolerance=num(arg(a,1,"sew_faces"));
    if (arg(a,0,"sew_faces").kind!='[') {
        std::vector<Solid> s;
        for (auto* x:solids) s.push_back(*x);
        return sew_faces(s,tolerance);
    }
    std::vector<LooseFace> faces;
    for (auto& f:a.a[0].a) {
        const W* sense=f.field("sense");
        faces.push_back({any_surface(f),!sense || truthy(*sense),paths(field(f,"loops"))});
    }
    return sew_faces(faces,tolerance);
}
// What there is to say about the shells besides their solids: {"shells": [{"closed", "face", "free_edges"}, ...], "moved", "left_out",
// "apart": [{"a", "b", "distance", "reason"}, ...]}.
inline std::string text(const Sewn& s) {
    auto list=[](const std::vector<int>& v) {
        std::string t="[";
        for (int i:v) t+=(t.size()>1?",":"")+std::to_string(i);
        return t+"]";
    };
    std::string t="{\"shells\":[";
    for (std::size_t i=0;i<s.shells.size();++i)
        t+=std::string(i?",":"")+"{\"closed\":"+(s.shells[i].closed()?"true":"false")+",\"face\":"+list(s.shells[i].face)+
           ",\"free_edges\":"+text(s.shells[i].free_edges)+"}";
    t+="],\"moved\":"+number(s.moved)+",\"left_out\":"+list(s.left_out)+",\"apart\":[";
    for (std::size_t i=0;i<s.apart.size();++i)
        t+=std::string(i?",":"")+"{\"a\":"+std::to_string(s.apart[i].a)+",\"b\":"+std::to_string(s.apart[i].b)+",\"distance\":"+
           number(s.apart[i].distance)+",\"reason\":\""+s.apart[i].reason+"\"}";
    return t+"]}";
}
// The methods on paths, with a JSON answer; nothing for any other method.
//   offset_2d [path or [boundary, hole, ...], distance, ("arc" | "intersection"), ("both" | "left" | "right"), (normal), (tolerance)]
//             -> {"paths": [path, ...], "deviation"}; length [path]; arc [center, axis, begin, degrees] -> path
inline std::optional<std::string> on_paths(const std::string& m,const W& a) {
    if (m=="length") return number(length(path(arg(a,0,m))));
    if (m=="arc") return text(Path{Curve::arc(pnt(arg(a,0,m)),pnt(arg(a,1,m)),pnt(arg(a,2,m)),num(arg(a,3,m)))});
    if (m!="offset_2d") return std::nullopt;
    auto choice=[&](std::size_t i,std::initializer_list<const char*> names) {
        if (a.a.size()<=i) return 0;
        int k=0;
        for (auto n:names) { if (a.a[i].s==n) return k; ++k; }
        throw Error(m+": unknown choice "+a.a[i].s);
    };
    const W& w=arg(a,0,m);
    const double d=num(arg(a,1,m));
    const Kind kind=choice(2,{"arc","intersection"})?Kind::intersection:Kind::arc;
    const Side side=std::array{Side::both,Side::left,Side::right}[std::size_t(choice(3,{"both","left","right"}))];
    const bool region=!w.a.empty() && w.a.front().kind=='[';
    if (region && side!=Side::both) throw Error(m+": a side of a region");
    const double tolerance=a.a.size()>5?num(a.a[5]):1e-3;
    const auto r=region?offset_2d(paths(w),d,kind,tolerance):offset_2d(path(w),d,kind,side,a.a.size()>4?pnt(a.a[4]):P{0,0,1},tolerance);
    std::string s="{\"paths\":[";
    for (std::size_t i=0;i<r.paths.size();++i) s+=(i?",":"")+text(r.paths[i]);
    return s+"],\"deviation\":"+number(r.deviation)+"}";
}
}
