// Python module concrete: the thin layer under concrete/__init__.py. Stable Python C API (abi3, Python >=
// 3.12): no dependency, one .pyd for every version.
//   _concrete.read(json) -> model        (a capsule around concrete::Model)
//   _concrete.copy(model) -> model       (shares the cache)
//   _concrete.call(model, method, arguments_json) -> result_json
//   _concrete.Error                      (a refusal of the kernel, with the reason)
#define PY_SSIZE_T_CLEAN
#include <Python.h>

#include "model.h"
#include "../src/core/recipe_json.h"

#include <charconv>
#include <cmath>
#include <cstdio>
#include <string>
#include <vector>

namespace concrete_python {   // api/python_body.cpp: concrete::Solid directly
PyObject* py_solid(PyObject*,PyObject* args);
PyObject* capsule(concrete::Solid);
std::string view(const wkern::parameters::W& a,const std::vector<concrete::Solid>&);
void set_error(PyObject* kind);
}

namespace {
using concrete::Model;
using W=wkern::parameters::W;
PyObject* error_kind=nullptr;
const char* CAPSULE="concrete.Model";

// ---- JSON out
std::string text(const std::string& s) {
    std::string u="\"";
    for (unsigned char c:s) {
        if (c=='"' || c=='\\') { u+='\\'; u+=char(c); }
        else if (c<0x20) { char b[8]; std::snprintf(b,sizeof b,"\\u%04x",c); u+=b; }
        else u+=char(c);
    }
    return u+"\"";
}
std::string number(double x) {
    if (!std::isfinite(x)) return "null";
    char b[40];
    auto r=std::to_chars(b,b+sizeof b,x);
    return std::string(b,r.ptr);
}
std::string point(concrete::P p) { return "["+number(p.x)+","+number(p.y)+","+number(p.z)+"]"; }
std::string row(const std::vector<std::string>& v) {
    std::string u="[";
    for (std::size_t i=0;i<v.size();++i) u+=(i?",":"")+text(v[i]);
    return u+"]";
}

// ---- JSON in
double num(const W& w) {
    if (w.kind!='#') throw concrete::Error("number expected");
    return std::stod(w.s);
}
std::string str(const W& w) {
    if (w.kind!='"') throw concrete::Error("text expected");
    // The reader leaves escapes in place: \" and \\ back to the character.
    std::string u;
    for (std::size_t i=0;i<w.s.size();++i) {
        if (w.s[i]=='\\' && i+1<w.s.size()) { ++i; u+=w.s[i]=='n'?'\n':w.s[i]=='t'?'\t':w.s[i]; }
        else u+=w.s[i];
    }
    return u;
}
concrete::P pnt(const W& w) {
    if (w.kind!='[' || w.a.size()!=3) throw concrete::Error("point [x, y, z] expected");
    return {num(w.a[0]),num(w.a[1]),num(w.a[2])};
}
std::vector<std::string> strs(const W& w) {
    std::vector<std::string> v;
    for (auto& x:w.a) v.push_back(str(x));
    return v;
}

std::string call(Model& m,const std::string& method,const W& a) {
    auto arg=[&](std::size_t i)->const W& {
        if (i>=a.a.size()) throw concrete::Error(method+": too few arguments");
        return a.a[i];
    };
    const std::string& f=method;
    if (f=="json") return text(m.json());
    if (f=="recipe") return text(m.recipe());
    if (f=="solid") { m.solid(); m.face_names(); return "null"; }
    if (f=="add") return text(m.add(str(arg(0)),str(arg(1)),strs(arg(2))));
    if (f=="remove_operation") { m.remove_operation(str(arg(0))); return "null"; }
    if (f=="parameter") {
        const double lo=arg(2).kind=='#'?num(arg(2)):-1e300,hi=arg(3).kind=='#'?num(arg(3)):1e300;
        m.parameter(str(arg(0)),num(arg(1)),lo,hi);
        return "null";
    }
    if (f=="set_variable") { m.set_variable(str(arg(0)),num(arg(1))); return "null"; }
    if (f=="variables") {
        std::string u="[";
        bool first=true;
        for (auto& [k,v]:m.variables()) {
            const auto b=m.range(k);
            u+=(first?"[":",[")+text(k)+","+number(v)+","+(b.first>-1e300?number(b.first):"null")+","+
               (b.second<1e300?number(b.second):"null")+"]";
            first=false;
        }
        return u+"]";
    }
    if (f=="set_parameter") {
        const W& w=arg(2);
        if (w.kind=='#') m.set_parameter(str(arg(0)),str(arg(1)),num(w));
        else if (w.kind=='[') m.set_parameter(str(arg(0)),str(arg(1)),pnt(w));
        else m.set_parameter(str(arg(0)),str(arg(1)),str(w));
        return "null";
    }
    if (f=="face_names") return row(m.face_names());
    if (f=="edge_names") return row(m.edge_names());
    if (f=="faces") {
        std::string u="[";
        bool first=true;
        for (auto& v:m.faces_info()) {
            u+=std::string(first?"":",")+"{\"name\":"+text(v.name)+",\"kind\":"+text(concrete::name(v.kind))+
               ",\"middle\":"+point(v.middle)+",\"normal\":"+point(v.normal)+",\"point\":"+point(v.point)+
               ",\"area\":"+number(v.area)+"}";
            first=false;
        }
        return u+"]";
    }
    if (f=="edges") {
        std::string u="[";
        bool first=true;
        for (auto& r:m.edges_info()) {
            u+=std::string(first?"":",")+"{\"name\":"+text(r.name)+",\"kind\":"+text(r.kind)+",\"begin\":"+point(r.begin)+
               ",\"end\":"+point(r.end)+",\"middle\":"+point(r.middle)+",\"length\":"+number(r.length)+
               ",\"radius\":"+number(r.radius)+"}";
            first=false;
        }
        return u+"]";
    }
    if (f=="mass") {
        const auto x=m.solid().mass();
        return "{\"volume\":"+number(x.volume)+",\"area\":"+number(x.area)+",\"centroid\":"+
               point(x.centroid)+",\"exact\":"+(x.exact?"true":"false")+"}";
    }
    if (f=="drawing") return concrete_python::view(a,{m.solid()});
    if (f=="write_step") { m.solid().write_step(str(arg(0))); return "null"; }
    if (f=="write_stl") { m.solid().write_stl(str(arg(0))); return "null"; }
    if (f=="push") { m.push(str(arg(0)),num(arg(1))); return "null"; }
    if (f=="displace") { m.displace(str(arg(0)),pnt(arg(1))); return "null"; }
    if (f=="rotate") { m.rotate(str(arg(0)),pnt(arg(1)),pnt(arg(2)),num(arg(3))); return "null"; }
    if (f=="remove") { m.remove(str(arg(0))); return "null"; }
    if (f=="set_radius") { m.set_radius(str(arg(0)),num(arg(1))); return "null"; }
    if (f=="set_size") { m.set_size(str(arg(0)),num(arg(1))); return "null"; }
    if (f=="provenance") {
        const auto h=m.provenance(str(arg(0)));
        return "{\"face\":"+text(h.face)+",\"operation\":"+text(h.operation)+",\"element\":"+text(h.element)+
               ",\"kind\":"+text(h.kind)+",\"grip\":"+text(h.grip)+",\"value\":"+number(h.value)+"}";
    }
    if (f=="message") return text(m.message());
    if (f=="measurement") {
        const auto x=m.measurement();
        return "{\"ms\":"+number(x.ms)+",\"built\":"+std::to_string(x.built)+",\"reused\":"+
               std::to_string(x.reused)+",\"named\":"+std::to_string(x.named)+"}";
    }
    if (f=="operations") {
        std::string u="[";
        for (int i=0;i<m.num_operations();++i) {
            const auto b=m.operation(i);
            u+=std::string(i?",":"")+"{\"name\":"+text(b.name)+",\"kind\":"+text(b.kind)+",\"shape\":"+text(b.shape)+
               ",\"references\":"+row(b.references)+"}";
        }
        return u+"]";
    }
    throw concrete::Error("unknown method "+method);
}

void away(PyObject* c) { delete static_cast<Model*>(PyCapsule_GetPointer(c,CAPSULE)); }
PyObject* capsule(Model m) { return PyCapsule_New(new Model(std::move(m)),CAPSULE,away); }
PyObject* error(const std::exception& e) { PyErr_SetString(error_kind,e.what()); return nullptr; }

PyObject* py_read(PyObject*,PyObject* args) {
    const char* t=nullptr;
    Py_ssize_t n=0;
    if (!PyArg_ParseTuple(args,"s#",&t,&n)) return nullptr;
    try { return capsule(Model::read(std::string(t,std::size_t(n)))); }
    catch (const std::exception& e) { return error(e); }
}
PyObject* py_copy(PyObject*,PyObject* args) {
    PyObject* c=nullptr;
    if (!PyArg_ParseTuple(args,"O",&c)) return nullptr;
    auto* m=static_cast<Model*>(PyCapsule_GetPointer(c,CAPSULE));
    if (!m) return nullptr;
    return capsule(*m);
}
PyObject* py_call(PyObject*,PyObject* args) {
    PyObject* c=nullptr;
    const char* f=nullptr;
    const char* t=nullptr;
    Py_ssize_t n=0;
    if (!PyArg_ParseTuple(args,"Oss#",&c,&f,&t,&n)) return nullptr;
    auto* m=static_cast<Model*>(PyCapsule_GetPointer(c,CAPSULE));
    if (!m) return nullptr;
    try {
        const std::string text_args(t,std::size_t(n));
        wkern::parameters::Reader l{text_args};
        const W a=l.value();
        const std::string u=call(*m,f,a);
        return PyUnicode_FromStringAndSize(u.data(),Py_ssize_t(u.size()));
    } catch (const std::exception& e) { return error(e); }
}

PyObject* py_body(PyObject*,PyObject* args) {
    PyObject* c=nullptr;
    if (!PyArg_ParseTuple(args,"O",&c)) return nullptr;
    auto* m=static_cast<Model*>(PyCapsule_GetPointer(c,CAPSULE));
    if (!m) return nullptr;
    try { return concrete_python::capsule(m->solid()); }
    catch (const std::exception& e) { return error(e); }
}

PyMethodDef methods[]={
    {"read",py_read,METH_VARARGS,"read(json) -> model"},
    {"copy",py_copy,METH_VARARGS,"copy(model) -> model (shares the cache)"},
    {"body",py_body,METH_VARARGS,"body(model) -> solid, for solid()"},
    {"call",py_call,METH_VARARGS,"call(model, method, arguments_json) -> json"},
    {"solid",concrete_python::py_solid,METH_VARARGS,
     "solid(method, arguments_json, *solids) -> solid, tuple or json (api/python_body.cpp)"},
    {nullptr,nullptr,0,nullptr}};
PyModuleDef module={PyModuleDef_HEAD_INIT,"_concrete","Concrete: B-rep kernel for drawing programs (concrete::Model).",-1,methods,
                    nullptr,nullptr,nullptr,nullptr};
} // namespace

PyMODINIT_FUNC PyInit__concrete() {
    PyObject* m=PyModule_Create(&module);
    if (!m) return nullptr;
    error_kind=PyErr_NewException("_concrete.Error",nullptr,nullptr);
    if (!error_kind || PyModule_AddObject(m,"Error",error_kind)<0) { Py_DECREF(m); return nullptr; }
    Py_INCREF(error_kind);
    concrete_python::set_error(error_kind);
    return m;
}
