#pragma once
// Arguments of the Python modules (api/python_body.cpp, native/occtsuite/occtkern.cpp): a method gets its numbers, points,
// sketches and curves as JSON.
#include "concrete.h"
#include "../src/core/recipe_json.h"
#include <charconv>
#include <cmath>
#include <cstddef>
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
}
