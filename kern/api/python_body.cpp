// Python: concrete::Solid directly, thin above concrete.h (including the Allplan parity section). For the
// PythonParts layer (native/pythonparts): a BRep3D of Allplan becomes a solid of the kernel.
//
//   _concrete.solid(method, arguments_json, *solids) -> solid | tuple of solids | json text
//
// Make:    blok [corner, sizes]; cilinder [base, axis, r, h]; kegel [base, axis, r0, r1, h]; bol [c, r];
//          torus [center, axis, R, r];
//          omwenteling [[[r, z], ...], base, axis]; omwenteling_hoek [sketch, o, axis, degrees];
//          extrusie [sketch, depth, draft]; loft [[sketch, ...], [sketch, ...]]; veelvlak [points, faces]
//          (sketch = {"o", "u", "v", "knopen": [[x, y, r, large], ...]})
// Combine: vereniging, verschil, doorsnede (first solid with the rest); an empty result is None (and None
//          may go back in as the empty solid)
// Place:   verschoven [d]; gedraaid [point, axis, degrees]; gespiegeld [point, normal];
//          geschaald [factor, center]
// Edges:   afgerond, afgeschuind [[point, ...], size] (per point the closest edge)
// Build:   bouwer {punten, ribben, vlakken} (face by face, concrete::Builder), bouwer_controle (list of problems)
// Cut:     snijd_met_vlak [point, normal] -> (front, behind), an empty side is None
// Queries: massa, massa_kwadratuur (centroid from the quadrature), grenzen, delen (tuple), net (polyhedron),
//          weergave [chord], aantallen, schrijf_step [path], route
#define PY_SSIZE_T_CLEAN
#include <Python.h>

#include "concrete.h"
#include "../src/core/recipe_json.h"

#include <charconv>
#include <cmath>
#include <cstdio>
#include <string>
#include <vector>

namespace concrete_python {
using concrete::Solid;
using concrete::P;
using concrete::Sketch;
using W=wkern::parameters::W;

namespace {
PyObject* error_kind=nullptr;
const char* CAPSULE="concrete.Solid";

std::string number(double x) {
    if (!std::isfinite(x)) return "null";
    char b[40];
    auto r=std::to_chars(b,b+sizeof b,x);
    return std::string(b,r.ptr);
}
std::string point(P p) { return "["+number(p.x)+","+number(p.y)+","+number(p.z)+"]"; }

double num(const W& w) {
    if (w.kind!='#') throw concrete::Error("solid: number expected");
    return std::stod(w.s);
}
P pnt(const W& w) {
    if (w.kind!='[' || w.a.size()!=3) throw concrete::Error("solid: point [x, y, z] expected");
    return {num(w.a[0]),num(w.a[1]),num(w.a[2])};
}
const W& arg(const W& a,std::size_t i,const std::string& m) {
    if (a.kind!='[' || i>=a.a.size()) throw concrete::Error(m+": too few arguments");
    return a.a[i];
}
const W& field(const W& w,const char* k) {
    const W* v=w.field(k);
    if (!v) throw concrete::Error(std::string("sketch: field ")+k+" ontbreekt");
    return *v;
}
Sketch sketch(const W& w) {
    Sketch s;
    s.o=pnt(field(w,"o"));
    s.u=pnt(field(w,"u"));
    s.v=pnt(field(w,"v"));
    for (auto& k:field(w,"knopen").a) {
        if (k.a.size()<2) throw concrete::Error("sketch: node [x, y, r, large] expected");
        Sketch::Node q;
        q.x=num(k.a[0]);
        q.y=num(k.a[1]);
        if (k.a.size()>2) q.r=num(k.a[2]);
        if (k.a.size()>3) q.large=k.a[3].kind=='l' && k.a[3].s=="true";
        s.nodes.push_back(q);
    }
    return s;
}
std::vector<Sketch> sketches(const W& w) {
    std::vector<Sketch> v;
    for (auto& x:w.a) v.push_back(sketch(x));
    return v;
}

// Face-by-face builder: {"punten": [p, ...], "ribben": [{"van", "naar", "soort", ...}, ...], "vlakken":
// [{"soort", ..., "zin", "lussen": [[edge, ...], ...]}, ...]} (fields as in concrete::SurfaceShape and
// concrete::EdgeShape; edges from 1, negative = against the edge).
std::vector<double> numbers(const W* w) {
    std::vector<double> r;
    if (w) for (auto& x:w->a) r.push_back(num(x));
    return r;
}
double number_or(const W& w,const char* k,double d) { const W* v=w.field(k); return v?num(*v):d; }
P point_or(const W& w,const char* k,P d) { const W* v=w.field(k); return v?pnt(*v):d; }
concrete::Builder builder(const W& a) {
    concrete::Builder b;
    const W* pt=a.field("punten");
    const W* rb=a.field("ribben");
    const W* vl=a.field("vlakken");
    if (!pt || !rb || !vl) throw concrete::Error("builder: punten, ribben and vlakken expected");
    for (auto& p:pt->a) b.vertex(pnt(p));
    for (auto& r:rb->a) {
        concrete::EdgeShape v;
        const std::string s=field(r,"soort").s;
        if (s=="lijn") v.kind=concrete::EdgeShape::line;
        else if (s=="cirkel") v.kind=concrete::EdgeShape::circle;
        else if (s=="ellips") v.kind=concrete::EdgeShape::ellipse;
        else if (s=="spline") v.kind=concrete::EdgeShape::spline;
        else throw concrete::Error("builder: unknown edge "+s);
        v.o=point_or(r,"o",v.o); v.axis=point_or(r,"as",v.axis); v.x=point_or(r,"x",v.x);
        v.radius=number_or(r,"straal",0); v.small_radius=number_or(r,"kleine_straal",0);
        v.degree=int(number_or(r,"graad",0));
        v.knots=numbers(r.field("knopen"));
        if (const W* q=r.field("polen")) for (auto& p:q->a) v.poles.push_back(pnt(p));
        v.weights=numbers(r.field("gewichten"));
        b.edge(int(num(field(r,"van"))),int(num(field(r,"naar"))),v);
    }
    for (auto& f:vl->a) {
        concrete::SurfaceShape d;
        const std::string s=field(f,"soort").s;
        if (s=="vlak") d.kind=concrete::FaceKind::plane;
        else if (s=="cilinder") d.kind=concrete::FaceKind::cylinder;
        else if (s=="kegel") d.kind=concrete::FaceKind::cone;
        else if (s=="bol") d.kind=concrete::FaceKind::sphere;
        else if (s=="torus") d.kind=concrete::FaceKind::torus;
        else if (s=="bspline") d.kind=concrete::FaceKind::bspline;
        else throw concrete::Error("builder: unknown surface "+s);
        d.o=point_or(f,"o",d.o); d.axis=point_or(f,"as",d.axis); d.x=point_or(f,"x",d.x);
        d.radius=number_or(f,"straal",0); d.large_radius=number_or(f,"grote_straal",0);
        d.half_angle=number_or(f,"halve_hoek",0);
        d.degree_u=int(number_or(f,"graad_u",0)); d.degree_v=int(number_or(f,"graad_v",0));
        d.knots_u=numbers(f.field("knopen_u")); d.knots_v=numbers(f.field("knopen_v"));
        if (const W* q=f.field("polen")) for (auto& row:q->a) {
            auto& r=d.poles.emplace_back();
            for (auto& p:row.a) r.push_back(pnt(p));
        }
        if (const W* q=f.field("gewichten")) for (auto& row:q->a) d.weights.push_back(numbers(&row));
        const W* z=f.field("zin");
        const int i=b.face(d,!z || (z->kind=='l' && z->s=="true"));
        for (auto& l:field(f,"lussen").a) {
            std::vector<int> loop;
            for (auto& x:l.a) loop.push_back(int(num(x)));
            b.loop(i,loop);
        }
    }
    return b;
}

void away(PyObject* c) { delete static_cast<Solid*>(PyCapsule_GetPointer(c,CAPSULE)); }
// The empty solid (an intersection of touching solids, a difference with itself) is None.
PyObject* capsule(Solid l) {
    if (l.empty()) Py_RETURN_NONE;
    return PyCapsule_New(new Solid(std::move(l)),CAPSULE,away);
}
PyObject* json(const std::string& u) { return PyUnicode_FromStringAndSize(u.data(),Py_ssize_t(u.size())); }

PyObject* execute(const std::string& m,const W& a,const std::vector<const Solid*>& l) {
    auto one=[&]()->const Solid& {
        if (l.empty()) throw concrete::Error(m+": solid expected");
        return *l[0];
    };
    // ---- make
    if (m=="blok") return capsule(Solid::block(pnt(arg(a,0,m)),pnt(arg(a,1,m))));
    if (m=="cilinder") return capsule(Solid::cylinder(pnt(arg(a,0,m)),pnt(arg(a,1,m)),num(arg(a,2,m)),num(arg(a,3,m))));
    if (m=="kegel")
        return capsule(Solid::cone(pnt(arg(a,0,m)),pnt(arg(a,1,m)),num(arg(a,2,m)),num(arg(a,3,m)),num(arg(a,4,m))));
    if (m=="bol") return capsule(Solid::sphere(pnt(arg(a,0,m)),num(arg(a,1,m))));
    if (m=="torus")
        return capsule(Solid::torus(pnt(arg(a,0,m)),pnt(arg(a,1,m)),num(arg(a,2,m)),num(arg(a,3,m))));
    if (m=="omwenteling") {
        std::vector<std::array<double,2>> pr;
        for (auto& q:arg(a,0,m).a) pr.push_back({num(q.a.at(0)),num(q.a.at(1))});
        return capsule(Solid::revolution(pr,pnt(arg(a,1,m)),pnt(arg(a,2,m))));
    }
    if (m=="omwenteling_hoek")
        return capsule(concrete::revolution(sketch(arg(a,0,m)),pnt(arg(a,1,m)),pnt(arg(a,2,m)),num(arg(a,3,m))));
    if (m=="extrusie") return capsule(Solid::extrusion(sketch(arg(a,0,m)),num(arg(a,1,m)),num(arg(a,2,m))));
    if (m=="loft") return capsule(concrete::loft(sketches(arg(a,0,m)),sketches(arg(a,1,m))));
    if (m=="loft_paden") {
        // [[[x, y, z], ...] per section (closed polygon)], same for the inner ones
        auto paths=[&](const W& w) {
            std::vector<concrete::Path> v;
            for (auto& d:w.a) {
                std::vector<P> q;
                for (auto& x:d.a) q.push_back(pnt(x));
                v.push_back(concrete::polyline(q,true));
            }
            return v;
        };
        return capsule(concrete::loft(paths(arg(a,0,m)),paths(arg(a,1,m))));
    }
    if (m=="veelvlak") {
        concrete::Polyhedron v;
        for (auto& q:arg(a,0,m).a) v.points.push_back(pnt(q));
        for (auto& f:arg(a,1,m).a) {
            std::vector<int> loop;
            for (auto& i:f.a) loop.push_back(int(num(i)));
            v.faces.push_back(loop);
        }
        return capsule(concrete::from_polyhedron(v));
    }
    if (m=="bouwer") return capsule(builder(a).done());
    if (m=="bouwer_controle") {
        const auto f=builder(a).validation();
        std::string u="[";
        for (std::size_t i=0;i<f.size();++i) {
            std::string t;
            for (char c:f[i]) { if (c=='"' || c=='\\') t+='\\'; t+=c; }
            u+=(i?",\"":"\"")+t+"\"";
        }
        return json(u+"]");
    }
    // ---- combine
    if (m=="vereniging" || m=="verschil" || m=="doorsnede") {
        if (l.size()<2) throw concrete::Error(m+": two or more solids expected");
        std::vector<Solid> b;
        for (std::size_t i=1;i<l.size();++i) b.push_back(*l[i]);
        if (m=="vereniging") return capsule(concrete::fuse(*l[0],b));
        if (m=="verschil") return capsule(concrete::difference(*l[0],b));
        return capsule(concrete::section(*l[0],b));
    }
    // ---- place
    if (m=="verschoven") return capsule(one().shifted(pnt(arg(a,0,m))));
    if (m=="gedraaid") return capsule(one().rotated(pnt(arg(a,0,m)),pnt(arg(a,1,m)),num(arg(a,2,m))));
    if (m=="gespiegeld") return capsule(concrete::mirrored(one(),pnt(arg(a,0,m)),pnt(arg(a,1,m))));
    if (m=="geschaald") return capsule(concrete::scaled(one(),num(arg(a,0,m)),pnt(arg(a,1,m))));
    // ---- edge operations: [[point at an edge, ...], size] (the closest edge per point)
    if (m=="afgerond" || m=="afgeschuind") {
        std::vector<int> r;
        for (auto& q:arg(a,0,m).a) r.push_back(one().edge_at(pnt(q)));
        const double d=num(arg(a,1,m));
        return capsule(m=="afgerond"?one().filleted(r,d):one().chamfered(r,d));
    }
    // ---- cut with a plane: [point, normal] -> (front, behind), an empty side is None
    if (m=="snijd_met_vlak") {
        const auto d=concrete::cut_with_face(one(),pnt(arg(a,0,m)),pnt(arg(a,1,m)));
        PyObject* t=PyTuple_New(2);
        Py_ssize_t i=0;
        for (const Solid* x:{&d.first,&d.second}) {
            if (x->empty()) { Py_INCREF(Py_None); PyTuple_SetItem(t,i++,Py_None); }
            else PyTuple_SetItem(t,i++,capsule(*x));
        }
        return t;
    }
    // ---- queries
    if (m=="massa") {
        const auto x=one().mass();
        return json("{\"volume\":"+number(x.volume)+",\"oppervlakte\":"+number(x.total_area)+",\"zwaartepunt\":"+
                    point(x.centroid)+",\"volume_fout\":"+number(x.volume_error)+",\"oppervlakte_fout\":"+
                    number(x.area_error)+",\"exact\":"+(x.exact?"true":"false")+"}");
    }
    if (m=="massa_kwadratuur") {
        const auto x=concrete::mass_quadrature(one());
        return json("{\"volume\":"+number(x.volume)+",\"oppervlakte\":"+number(x.total_area)+",\"zwaartepunt\":"+
                    point(x.centroid)+",\"volume_fout\":"+number(x.volume_error)+",\"oppervlakte_fout\":"+
                    number(x.area_error)+"}");
    }
    if (m=="grenzen") {
        const auto d=concrete::bounds(one());
        return json("["+point(d.low)+","+point(d.high)+"]");
    }
    if (m=="leeg") return json(one().empty()?"true":"false");
    if (m=="route") return json("\""+one().route()+"\"");
    if (m=="aantallen")
        return json("{\"vlakken\":"+std::to_string(one().num_faces())+",\"ribben\":"+
                    std::to_string(one().num_edges())+"}");
    if (m=="delen") {
        const auto d=concrete::parts(one());
        PyObject* t=PyTuple_New(Py_ssize_t(d.size()));
        for (std::size_t i=0;i<d.size();++i) PyTuple_SetItem(t,Py_ssize_t(i),capsule(d[i]));
        return t;
    }
    if (m=="net") {
        const auto v=concrete::polyhedron(one());
        std::string u="{\"punten\":[";
        for (std::size_t i=0;i<v.points.size();++i) u+=(i?",":"")+point(v.points[i]);
        u+="],\"vlakken\":[";
        for (std::size_t i=0;i<v.faces.size();++i) {
            u+=i?",[":"[";
            for (std::size_t j=0;j<v.faces[i].size();++j) u+=(j?",":"")+std::to_string(v.faces[i][j]);
            u+="]";
        }
        return json(u+"]}");
    }
    if (m=="weergave") {
        const auto w=one().display(a.a.empty()?0.5:num(a.a[0]));
        std::string u="{\"punten\":[";
        for (std::size_t i=0;i<w.points.size();++i) u+=(i?",":"")+number(w.points[i]);
        u+="],\"driehoeken\":[";
        for (std::size_t i=0;i<w.triangles.size();++i) u+=(i?",":"")+std::to_string(w.triangles[i]);
        u+="],\"vlakken\":[";
        for (std::size_t i=0;i<w.faces.size();++i) {
            const auto& f=w.faces[i];
            u+=std::string(i?",":"")+"{\"id\":"+std::to_string(f.id)+",\"soort\":\""+concrete::name(f.kind)+
               "\",\"eerste\":"+std::to_string(f.first)+",\"aantal\":"+std::to_string(f.count)+",\"binnen\":"+
               point(f.inner)+"}";
        }
        u+="],\"ribben\":[";
        for (std::size_t i=0;i<w.edges.size();++i) {
            const auto& r=w.edges[i];
            u+=std::string(i?",":"")+"{\"id\":"+std::to_string(r.id)+",\"a\":"+std::to_string(r.face_a)+",\"b\":"+
               std::to_string(r.face_b)+",\"punten\":[";
            for (std::size_t j=0;j<r.points.size();++j) u+=(j?",":"")+number(r.points[j]);
            u+="]}";
        }
        return json(u+"]}");
    }
    if (m=="schrijf_step") {
        const W& p=arg(a,0,m);
        if (p.kind!='"') throw concrete::Error("schrijf_step: path as text expected");
        one().write_step(p.s);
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
