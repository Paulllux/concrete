// Python: concrete::Solid directly, thin above concrete.h (including the Allplan parity section). For the
// PythonParts layer (native/pythonparts): a BRep3D of Allplan becomes a solid of the kernel.
//
//   _concrete.solid(method, arguments_json, *solids) -> solid | tuple of solids | json text
//
// Make:    block [corner, sizes]; cylinder [base, axis, r, h]; cone [base, axis, r0, r1, h]; sphere [c, r];
//          torus [center, axis, R, r];
//          revolution [[[r, z], ...], base, axis]; revolution_angle [sketch, o, axis, degrees];
//          extrude [[boundary, hole, ...], vector], revolve [[boundary, hole, ...], o, axis, degrees]: planar profiles of any
//          curves, a boundary = [{"g": degree, "k": knots, "p": poles, "w": weights}, ...];
//          extrude_between [boundaries, direction, from, until, (taper)] with the target solid, revolve_between [boundaries, o, axis,
//          from, until]: a limit is an amount, "past" (the target), or the surface of a face {"kind" (its name), "o", "axis",
//          "radius", "major_radius", "half_angle"}, with "through": true to where the sweep leaves the body behind it (concrete::Limit);
//          extrusion [sketch, depth, draft]; loft [[sketch, ...], [sketch, ...]]; polyhedron [points, faces]
//          (sketch = {"o", "u", "v", "nodes": [[x, y, r, large], ...]})
// Combine: union, difference, intersection (first solid with the rest); an empty result is None (and None
//          may go back in as the empty solid)
// Place:   shifted [d]; rotated [point, axis, degrees]; mirrored [point, normal];
//          scaled [factor, center]
// Paths:   offset_2d, length and arc (json_arguments.h, on_paths)
// Edges:   filleted, chamfered [[point, ...], size] (per point the closest edge);
//          chamfer [[{"edge": point, "distance", "second" | "degrees", "face": point}, ...]] (concrete::Chamfer)
// Build:   builder {points, edges, faces} (face by face, concrete::Builder), builder_check (list of problems)
// Cut:     cut_with_plane [point, normal] -> (front, behind), an empty side is None
// Queries: mass, mass_quadrature (centroid from the quadrature), bounds, parts (tuple), net (polyhedron),
//          display [chord], counts, write_step [path], route
#define PY_SSIZE_T_CLEAN
#include <Python.h>

#include "concrete.h"
#include "json_arguments.h"

#include <charconv>
#include <cmath>
#include <cstdio>
#include <string>
#include <vector>

namespace concrete_python {
using concrete::Solid;
using concrete::P;
using concrete::Sketch;
using namespace concrete::arguments;

namespace {
PyObject* error_kind=nullptr;
const char* CAPSULE="concrete.Solid";

std::vector<Sketch> sketches(const W& w) {
    std::vector<Sketch> v;
    for (auto& x:w.a) v.push_back(sketch(x));
    return v;
}

// Face-by-face builder: {"points": [p, ...], "edges": [{"from", "to", "kind", ...}, ...], "faces":
// [{"kind", ..., "sense", "loops": [[edge, ...], ...]}, ...]} (fields as in concrete::SurfaceShape and
// concrete::EdgeShape; edges from 1, negative = against the edge).
std::vector<double> numbers_or_none(const W* w) { return w?numbers(*w):std::vector<double>{}; }
double number_or(const W& w,const char* k,double d) { const W* v=w.field(k); return v?num(*v):d; }
P point_or(const W& w,const char* k,P d) { const W* v=w.field(k); return v?pnt(*v):d; }
concrete::Builder builder(const W& a) {
    concrete::Builder b;
    const W* pt=a.field("points");
    const W* rb=a.field("edges");
    const W* vl=a.field("faces");
    if (!pt || !rb || !vl) throw concrete::Error("builder: points, edges and faces expected");
    for (auto& p:pt->a) b.vertex(pnt(p));
    for (auto& r:rb->a) {
        concrete::EdgeShape v;
        const std::string s=field(r,"kind").s;
        if (s=="line") v.kind=concrete::EdgeShape::line;
        else if (s=="circle") v.kind=concrete::EdgeShape::circle;
        else if (s=="ellipse") v.kind=concrete::EdgeShape::ellipse;
        else if (s=="spline") v.kind=concrete::EdgeShape::spline;
        else throw concrete::Error("builder: unknown edge "+s);
        v.o=point_or(r,"o",v.o); v.axis=point_or(r,"axis",v.axis); v.x=point_or(r,"x",v.x);
        v.radius=number_or(r,"radius",0); v.minor_radius=number_or(r,"minor_radius",0);
        v.degree=int(number_or(r,"degree",0));
        v.knots=numbers_or_none(r.field("knots"));
        if (const W* q=r.field("poles")) for (auto& p:q->a) v.poles.push_back(pnt(p));
        v.weights=numbers_or_none(r.field("weights"));
        b.edge(int(num(field(r,"from"))),int(num(field(r,"to"))),v);
    }
    for (auto& f:vl->a) {
        concrete::SurfaceShape d;
        const std::string s=field(f,"kind").s;
        if (s=="plane") d.kind=concrete::FaceKind::plane;
        else if (s=="cylinder") d.kind=concrete::FaceKind::cylinder;
        else if (s=="cone") d.kind=concrete::FaceKind::cone;
        else if (s=="sphere") d.kind=concrete::FaceKind::sphere;
        else if (s=="torus") d.kind=concrete::FaceKind::torus;
        else if (s=="bspline") d=any_surface(f);
        else throw concrete::Error("builder: unknown surface "+s);
        d.o=point_or(f,"o",d.o); d.axis=point_or(f,"axis",d.axis); d.x=point_or(f,"x",d.x);
        d.radius=number_or(f,"radius",0); d.major_radius=number_or(f,"major_radius",0);
        d.half_angle=number_or(f,"half_angle",0);
        const W* z=f.field("sense");
        const int i=b.face(d,!z || (z->kind=='l' && z->s=="true"));
        for (auto& l:field(f,"loops").a) {
            std::vector<int> loop;
            for (auto& x:l.a) loop.push_back(int(num(x)));
            b.loop(i,loop);
        }
    }
    return b;
}

void away(PyObject* c) { delete static_cast<Solid*>(PyCapsule_GetPointer(c,CAPSULE)); }
} // namespace

// The empty solid (an intersection of touching solids, a difference with itself) is None.
PyObject* capsule(Solid l) {
    if (l.empty()) Py_RETURN_NONE;
    return PyCapsule_New(new Solid(std::move(l)),CAPSULE,away);
}

// A drawing as JSON: [origin, right, up, section, inner outlines, areas] (concrete::View; the last two may be left out).
std::string view(const W& a,const std::vector<Solid>& solids) {
    auto yes=[&](std::size_t i) { return a.a.size()>i && num(a.a[i])!=0; };
    concrete::View v;
    v.origin=pnt(arg(a,0,"drawing")); v.right=pnt(arg(a,1,"drawing")); v.up=pnt(arg(a,2,"drawing"));
    v.section=yes(3); v.inner_outlines=yes(4); v.areas=yes(5);
    const auto d=concrete::drawing(solids,v);
    using Row=std::vector<std::array<double,2>>;
    auto points=[](const Row& q) {
        std::string u="[";
        for (std::size_t i=0;i<q.size();++i) u+=std::string(i?",":"")+"["+number(q[i][0])+","+number(q[i][1])+"]";
        return u+"]";
    };
    auto loops=[&](const std::vector<Row>& l) {
        std::string u="\"loops\":[";
        for (std::size_t k=0;k<l.size();++k) u+=(k?",":"")+points(l[k]);
        return u+"]";
    };
    static const char* kinds[]={"line","arc","polyline"};
    static const char* sources[]={"edge","outline","section"};
    std::string u="{\"lines\":[";
    for (std::size_t i=0;i<d.lines.size();++i) {
        const auto& l=d.lines[i];
        u+=std::string(i?",":"")+"{\"kind\":\""+kinds[l.kind]+"\",\"source\":\""+sources[l.source]+"\",\"visible\":"+
           (l.visible?"true":"false")+",\"solid\":"+std::to_string(l.solid)+",\"id\":"+std::to_string(l.id)+",\"points\":"+points(l.points);
        if (l.kind==concrete::ViewLine::arc) u+=",\"center\":"+points({l.center})+",\"radius\":"+number(l.radius)+
                                               ",\"begin\":"+number(l.begin)+",\"end\":"+number(l.end);
        u+="}";
    }
    u+="],\"cuts\":[";
    for (std::size_t i=0;i<d.cuts.size();++i)
        u+=std::string(i?",":"")+"{\"solid\":"+std::to_string(d.cuts[i].solid)+",\"face\":"+std::to_string(d.cuts[i].face)+","+loops(d.cuts[i].loops)+"}";
    u+="],\"areas\":[";
    for (std::size_t i=0;i<d.areas.size();++i)
        u+=std::string(i?",":"")+"{\"solid\":"+std::to_string(d.areas[i].solid)+",\"face\":"+std::to_string(d.areas[i].face)+",\"normal\":"+
           point(d.areas[i].normal)+","+loops(d.areas[i].loops)+"}";
    return u+"]}";
}

namespace {
PyObject* capsules(const std::vector<Solid>& s) {
    PyObject* t=PyTuple_New(Py_ssize_t(s.size()));
    for (std::size_t i=0;i<s.size();++i) PyTuple_SetItem(t,Py_ssize_t(i),capsule(s[i]));
    return t;
}
PyObject* json(const std::string& u) { return PyUnicode_FromStringAndSize(u.data(),Py_ssize_t(u.size())); }

PyObject* execute(const std::string& m,const W& a,const std::vector<const Solid*>& l) {
    auto one=[&]()->const Solid& {
        if (l.empty()) throw concrete::Error(m+": solid expected");
        return *l[0];
    };
    if (const auto answer=on_paths(m,a)) return json(*answer);
    // ---- make
    if (m=="block") return capsule(Solid::block(pnt(arg(a,0,m)),pnt(arg(a,1,m))));
    if (m=="cylinder") return capsule(Solid::cylinder(pnt(arg(a,0,m)),pnt(arg(a,1,m)),num(arg(a,2,m)),num(arg(a,3,m))));
    if (m=="cone")
        return capsule(Solid::cone(pnt(arg(a,0,m)),pnt(arg(a,1,m)),num(arg(a,2,m)),num(arg(a,3,m)),num(arg(a,4,m))));
    if (m=="sphere") return capsule(Solid::sphere(pnt(arg(a,0,m)),num(arg(a,1,m))));
    if (m=="torus")
        return capsule(Solid::torus(pnt(arg(a,0,m)),pnt(arg(a,1,m)),num(arg(a,2,m)),num(arg(a,3,m))));
    if (m=="revolution") {
        std::vector<std::array<double,2>> pr;
        for (auto& q:arg(a,0,m).a) pr.push_back({num(q.a.at(0)),num(q.a.at(1))});
        return capsule(Solid::revolution(pr,pnt(arg(a,1,m)),pnt(arg(a,2,m))));
    }
    if (m=="revolution_angle")
        return capsule(concrete::revolution(sketch(arg(a,0,m)),pnt(arg(a,1,m)),pnt(arg(a,2,m)),num(arg(a,3,m))));
    if (m=="extrude") return capsule(concrete::extrusion(paths(arg(a,0,m)),pnt(arg(a,1,m))));
    if (m=="revolve")
        return capsule(concrete::revolution(paths(arg(a,0,m)),pnt(arg(a,1,m)),pnt(arg(a,2,m)),num(arg(a,3,m))));
    if (m=="sweep") return capsule(concrete::sweep(paths(arg(a,0,m)),paths(arg(a,1,m)).at(0)));
    if (m=="extrude_between")
        return capsule(concrete::extrusion(paths(arg(a,0,m)),pnt(arg(a,1,m)),limit(arg(a,2,m)),limit(arg(a,3,m)),one(),
                                         a.a.size()>4?num(a.a[4]):0));
    if (m=="revolve_between")
        return capsule(concrete::revolution(paths(arg(a,0,m)),pnt(arg(a,1,m)),pnt(arg(a,2,m)),limit(arg(a,3,m)),limit(arg(a,4,m))));
    if (m=="extrusion") return capsule(Solid::extrusion(sketch(arg(a,0,m)),num(arg(a,1,m)),num(arg(a,2,m))));
    if (m=="loft") return capsule(concrete::loft(sketches(arg(a,0,m)),sketches(arg(a,1,m))));
    if (m=="loft_paths") {
        // [[[x, y, z], ...] per section (closed polygon)], same for the inner ones
        auto polygons=[&](const W& w) {
            std::vector<concrete::Path> v;
            for (auto& d:w.a) {
                std::vector<P> q;
                for (auto& x:d.a) q.push_back(pnt(x));
                v.push_back(concrete::polyline(q,true));
            }
            return v;
        };
        return capsule(concrete::loft(polygons(arg(a,0,m)),polygons(arg(a,1,m))));
    }
    if (m=="polyhedron") {
        concrete::Polyhedron v;
        for (auto& q:arg(a,0,m).a) v.points.push_back(pnt(q));
        for (auto& f:arg(a,1,m).a) {
            std::vector<int> loop;
            for (auto& i:f.a) loop.push_back(int(num(i)));
            v.faces.push_back(loop);
        }
        return capsule(concrete::from_polyhedron(v));
    }
    if (m=="builder") return capsule(builder(a).build());
    if (m=="builder_check") {
        const auto f=builder(a).problems();
        std::string u="[";
        for (std::size_t i=0;i<f.size();++i) {
            std::string t;
            for (char c:f[i]) { if (c=='"' || c=='\\') t+='\\'; t+=c; }
            u+=(i?",\"":"\"")+t+"\"";
        }
        return json(u+"]");
    }
    // ---- combine
    if (m=="union" || m=="difference" || m=="intersection") {
        if (l.size()<2) throw concrete::Error(m+": two or more solids expected");
        std::vector<Solid> b;
        for (std::size_t i=1;i<l.size();++i) b.push_back(*l[i]);
        if (m=="union") return capsule(concrete::fuse(*l[0],b));
        if (m=="difference") return capsule(concrete::difference(*l[0],b));
        return capsule(concrete::intersection(*l[0],b));
    }
    // ---- place
    if (m=="translated") return capsule(one().translated(pnt(arg(a,0,m))));
    if (m=="rotated") return capsule(one().rotated(pnt(arg(a,0,m)),pnt(arg(a,1,m)),num(arg(a,2,m))));
    if (m=="mirrored") return capsule(concrete::mirrored(one(),pnt(arg(a,0,m)),pnt(arg(a,1,m))));
    if (m=="scaled") return capsule(concrete::scaled(one(),num(arg(a,0,m)),pnt(arg(a,1,m))));
    // ---- edge operations: [[point at an edge, ...], size] (the closest edge per point)
    if (m=="filleted" || m=="chamfered") {
        std::vector<int> r;
        for (auto& q:arg(a,0,m).a) r.push_back(one().edge_at(pnt(q)));
        const double d=num(arg(a,1,m));
        return capsule(m=="filleted"?one().filleted(r,d):one().chamfered(r,d));
    }
    if (m=="chamfer") {
        std::vector<concrete::Chamfer> c;
        for (auto& w:arg(a,0,m).a) {
            concrete::Chamfer x;
            x.edge=one().edge_at(pnt(field(w,"edge")));
            x.distance=num(field(w,"distance"));
            x.second=number_or(w,"second",0);
            x.degrees=number_or(w,"degrees",0);
            if (const W* f=w.field("face")) x.face=one().face_at(pnt(*f));
            c.push_back(x);
        }
        return capsule(one().chamfered(c));
    }
    if (m=="draft") { // [{face point, degrees, point, normal}, ...], pull
        std::vector<concrete::Draft> d;
        for (auto& w:arg(a,0,m).a)
            d.push_back({one().face_at(pnt(field(w,"face"))),num(field(w,"degrees")),pnt(field(w,"point")),pnt(field(w,"normal"))});
        return capsule(one().drafted(d,pnt(arg(a,1,m))));
    }
    // ---- cut with a plane: [point, normal] -> (front, behind), an empty side is None
    if (m=="cut_with_plane") {
        const auto d=concrete::cut_with_plane(one(),pnt(arg(a,0,m)),pnt(arg(a,1,m)));
        PyObject* t=PyTuple_New(2);
        Py_ssize_t i=0;
        for (const Solid* x:{&d.first,&d.second}) {
            if (x->empty()) { Py_INCREF(Py_None); PyTuple_SetItem(t,i++,Py_None); }
            else PyTuple_SetItem(t,i++,capsule(*x));
        }
        return t;
    }
    // ---- queries
    if (m=="mass") {
        const auto x=one().mass();
        return json("{\"volume\":"+number(x.volume)+",\"area\":"+number(x.area)+",\"centroid\":"+
                    point(x.centroid)+",\"volume_error\":"+number(x.volume_error)+",\"area_error\":"+
                    number(x.area_error)+",\"exact\":"+(x.exact?"true":"false")+"}");
    }
    if (m=="mass_quadrature") {
        const auto x=concrete::mass_quadrature(one());
        return json("{\"volume\":"+number(x.volume)+",\"area\":"+number(x.area)+",\"centroid\":"+
                    point(x.centroid)+",\"volume_error\":"+number(x.volume_error)+",\"area_error\":"+
                    number(x.area_error)+"}");
    }
    if (m=="bounds") {
        const auto d=concrete::bounds(one());
        return json("["+point(d.low)+","+point(d.high)+"]");
    }
    if (m=="drawing") {
        std::vector<Solid> all;
        for (auto* s:l) all.push_back(*s);
        return json(view(a,all));
    }
    if (m=="empty") return json(one().empty()?"true":"false");
    if (m=="route") return json("\""+one().route()+"\"");
    if (m=="counts")
        return json("{\"faces\":"+std::to_string(one().face_count())+",\"edges\":"+
                    std::to_string(one().edge_count())+"}");
    if (m=="parts") {
        return capsules(concrete::parts(one()));
    }
    if (m=="sew_faces") { // the solids of the shells, and the rest as JSON
        const auto r=concrete::arguments::sewn(a,l);
        std::vector<Solid> s;
        for (auto& x:r.shells) s.push_back(x.solid);
        return Py_BuildValue("(NN)",capsules(s),json(text(r)));
    }
    if (m=="enclosed") return capsules(concrete::enclosed(surfaces(arg(a,0,m))));
    if (m=="joined") { // [per piece in which solids it lies, the pieces wanted], the pieces, then the solids
        const auto c=pieces(arg(a,0,m),l);
        std::vector<Solid> s;
        for (std::size_t i=c.size();i<l.size();++i) s.push_back(*l[i]);
        std::vector<int> chosen;
        for (auto& i:arg(a,1,m).a) chosen.push_back(int(num(i)));
        return capsule(concrete::joined(s,c,chosen));
    }
    if (m=="cells") { // per piece the solid and in which of the solids given it lies
        std::vector<Solid> s;
        for (auto* x:l) s.push_back(*x);
        const auto c=concrete::cells(s);
        PyObject* t=PyTuple_New(Py_ssize_t(c.size()));
        for (std::size_t i=0;i<c.size();++i) {
            PyObject* in=PyTuple_New(Py_ssize_t(s.size()));
            for (std::size_t j=0;j<s.size();++j) PyTuple_SetItem(in,Py_ssize_t(j),PyBool_FromLong(c[i].inside[j]));
            PyTuple_SetItem(t,Py_ssize_t(i),Py_BuildValue("(NN)",capsule(c[i].solid),in));
        }
        return t;
    }
    if (m=="mesh") {
        const auto v=concrete::polyhedron(one());
        std::string u="{\"points\":[";
        for (std::size_t i=0;i<v.points.size();++i) u+=(i?",":"")+point(v.points[i]);
        u+="],\"faces\":[";
        for (std::size_t i=0;i<v.faces.size();++i) {
            u+=i?",[":"[";
            for (std::size_t j=0;j<v.faces[i].size();++j) u+=(j?",":"")+std::to_string(v.faces[i][j]);
            u+="]";
        }
        return json(u+"]}");
    }
    if (m=="display") {
        const auto w=one().display(a.a.empty()?0.5:num(a.a[0]));
        std::string u="{\"points\":[";
        for (std::size_t i=0;i<w.points.size();++i) u+=(i?",":"")+number(w.points[i]);
        u+="],\"triangles\":[";
        for (std::size_t i=0;i<w.triangles.size();++i) u+=(i?",":"")+std::to_string(w.triangles[i]);
        u+="],\"faces\":[";
        for (std::size_t i=0;i<w.faces.size();++i) {
            const auto& f=w.faces[i];
            u+=std::string(i?",":"")+"{\"id\":"+std::to_string(f.id)+",\"kind\":\""+concrete::name(f.kind)+
               "\",\"first\":"+std::to_string(f.first)+",\"count\":"+std::to_string(f.count)+",\"inside\":"+
               point(f.inner)+"}";
        }
        u+="],\"edges\":[";
        for (std::size_t i=0;i<w.edges.size();++i) {
            const auto& r=w.edges[i];
            u+=std::string(i?",":"")+"{\"id\":"+std::to_string(r.id)+",\"a\":"+std::to_string(r.face_a)+",\"b\":"+
               std::to_string(r.face_b)+",\"points\":[";
            for (std::size_t j=0;j<r.points.size();++j) u+=(j?",":"")+number(r.points[j]);
            u+="]}";
        }
        return json(u+"]}");
    }
    if (m=="write_step") {
        const W& p=arg(a,0,m);
        if (p.kind!='"') throw concrete::Error("write_step: path as text expected");
        one().write_step(p.s);
        return json("null");
    }
    if (m=="write_stl") {
        const W& p=arg(a,0,m);
        if (p.kind!='"') throw concrete::Error("write_stl: path as text expected");
        one().write_stl(p.s);
        return json("null");
    }
    throw concrete::Error("solid: unknown method "+m);
}
} // namespace

void set_error(PyObject* kind) { error_kind=kind; }

PyObject* py_solid(PyObject*,PyObject* args) {
    const Py_ssize_t n=PyTuple_Size(args);
    if (n<2) { PyErr_SetString(PyExc_TypeError,"solid(method, arguments_json, *solids)"); return nullptr; }
    const char* m=PyUnicode_AsUTF8AndSize(PyTuple_GetItem(args,0),nullptr);
    Py_ssize_t length=0;
    const char* t=PyUnicode_AsUTF8AndSize(PyTuple_GetItem(args,1),&length);
    if (!m || !t) return nullptr;
    std::vector<const Solid*> l;
    static const Solid empty;
    for (Py_ssize_t i=2;i<n;++i) {
        if (PyTuple_GetItem(args,i)==Py_None) { l.push_back(&empty); continue; }
        auto* p=static_cast<Solid*>(PyCapsule_GetPointer(PyTuple_GetItem(args,i),CAPSULE));
        if (!p) return nullptr;
        l.push_back(p);
    }
    try {
        const std::string text(t,std::size_t(length));
        wkern::parameters::Reader reader{text};
        const W a=reader.value();
        return execute(m,a,l);
    } catch (const std::exception& e) {
        PyErr_SetString(error_kind?error_kind:PyExc_RuntimeError,e.what());
        return nullptr;
    }
}
} // namespace concrete_python
