// Python-module concrete: de dunne laag onder concrete/__init__.py (zie docs/BEWERKBAAR.md, "Scripten").
// Stabiele C-API van Python (abi3, Python >= 3.12): geen afhankelijkheid, één .pyd voor elke versie.
//   _concrete.lees(json) -> model        (een capsule rond concrete::Model)
//   _concrete.kopie(model) -> model       (deelt de cache)
//   _concrete.roep(model, methode, argumenten_json) -> resultaat_json
//   _concrete.Fout                        (een weigering van de kern, met de reden)
#define PY_SSIZE_T_CLEAN
#include <Python.h>

#include "model.h"
#include "../tools/parameters.h"

#include <charconv>
#include <cmath>
#include <string>
#include <vector>

namespace concrete_python {   // api/python_lichaam.cpp: concrete::Lichaam rechtstreeks
PyObject* py_lichaam(PyObject*,PyObject* args);
void zet_fout(PyObject* soort);
}

namespace {
using concrete::Model;
using W=wkern::parameters::W;
PyObject* fout_soort=nullptr;
const char* CAPSULE="concrete.Model";

// ---- JSON uit
std::string tekst(const std::string& s) {
    std::string u="\"";
    for (unsigned char c:s) {
        if (c=='"' || c=='\\') { u+='\\'; u+=char(c); }
        else if (c<0x20) { char b[8]; std::snprintf(b,sizeof b,"\\u%04x",c); u+=b; }
        else u+=char(c);
    }
    return u+"\"";
}
std::string getal(double x) {
    if (!std::isfinite(x)) return "null";
    char b[40];
    auto r=std::to_chars(b,b+sizeof b,x);
    return std::string(b,r.ptr);
}
std::string punt(concrete::P p) { return "["+getal(p.x)+","+getal(p.y)+","+getal(p.z)+"]"; }
std::string rij(const std::vector<std::string>& v) {
    std::string u="[";
    for (std::size_t i=0;i<v.size();++i) u+=(i?",":"")+tekst(v[i]);
    return u+"]";
}

// ---- JSON in
double num(const W& w) {
    if (w.soort!='#') throw concrete::Fout("getal verwacht");
    return std::stod(w.s);
}
std::string str(const W& w) {
    if (w.soort!='"') throw concrete::Fout("tekst verwacht");
    // De lezer laat escapes staan: \" en \\ terug naar het teken.
    std::string u;
    for (std::size_t i=0;i<w.s.size();++i) {
        if (w.s[i]=='\\' && i+1<w.s.size()) { ++i; u+=w.s[i]=='n'?'\n':w.s[i]=='t'?'\t':w.s[i]; }
        else u+=w.s[i];
    }
    return u;
}
concrete::P pnt(const W& w) {
    if (w.soort!='[' || w.a.size()!=3) throw concrete::Fout("punt [x, y, z] verwacht");
    return {num(w.a[0]),num(w.a[1]),num(w.a[2])};
}
std::vector<std::string> strs(const W& w) {
    std::vector<std::string> v;
    for (auto& x:w.a) v.push_back(str(x));
    return v;
}

std::string roep(Model& m,const std::string& methode,const W& a) {
    auto arg=[&](std::size_t i)->const W& {
        if (i>=a.a.size()) throw concrete::Fout(methode+": te weinig argumenten");
        return a.a[i];
    };
    const std::string& f=methode;
    if (f=="json") return tekst(m.json());
    if (f=="recept") return tekst(m.recept());
    if (f=="lichaam") { m.lichaam(); m.vlaknamen(); return "null"; }
    if (f=="voeg_toe") return tekst(m.voeg_toe(str(arg(0)),str(arg(1)),strs(arg(2))));
    if (f=="verwijder_bewerking") { m.verwijder_bewerking(str(arg(0))); return "null"; }
    if (f=="parameter") {
        const double lo=arg(2).soort=='#'?num(arg(2)):-1e300,hi=arg(3).soort=='#'?num(arg(3)):1e300;
        m.parameter(str(arg(0)),num(arg(1)),lo,hi);
        return "null";
    }
    if (f=="zet_variabele") { m.zet_variabele(str(arg(0)),num(arg(1))); return "null"; }
    if (f=="variabelen") {
        std::string u="[";
        bool eerste=true;
        for (auto& [k,v]:m.variabelen()) {
            const auto b=m.bereik(k);
            u+=(eerste?"[":",[")+tekst(k)+","+getal(v)+","+(b.first>-1e300?getal(b.first):"null")+","+
               (b.second<1e300?getal(b.second):"null")+"]";
            eerste=false;
        }
        return u+"]";
    }
    if (f=="zet_parameter") {
        const W& w=arg(2);
        if (w.soort=='#') m.zet_parameter(str(arg(0)),str(arg(1)),num(w));
        else if (w.soort=='[') m.zet_parameter(str(arg(0)),str(arg(1)),pnt(w));
        else m.zet_parameter(str(arg(0)),str(arg(1)),str(w));
        return "null";
    }
    if (f=="vlaknamen") return rij(m.vlaknamen());
    if (f=="ribbenamen") return rij(m.ribbenamen());
    if (f=="vlakken") {
        std::string u="[";
        bool eerste=true;
        for (auto& v:m.vlakken_info()) {
            u+=std::string(eerste?"":",")+"{\"naam\":"+tekst(v.naam)+",\"soort\":"+tekst(concrete::naam(v.soort))+
               ",\"midden\":"+punt(v.midden)+",\"normaal\":"+punt(v.normaal)+",\"punt\":"+punt(v.punt)+
               ",\"oppervlakte\":"+getal(v.oppervlakte)+"}";
            eerste=false;
        }
        return u+"]";
    }
    if (f=="ribben") {
        std::string u="[";
        bool eerste=true;
        for (auto& r:m.ribben_info()) {
            u+=std::string(eerste?"":",")+"{\"naam\":"+tekst(r.naam)+",\"soort\":"+tekst(r.soort)+",\"begin\":"+punt(r.begin)+
               ",\"eind\":"+punt(r.eind)+",\"midden\":"+punt(r.midden)+",\"lengte\":"+getal(r.lengte)+
               ",\"straal\":"+getal(r.straal)+"}";
            eerste=false;
        }
        return u+"]";
    }
    if (f=="massa") {
        const auto x=m.lichaam().massa();
        return "{\"volume\":"+getal(x.volume)+",\"oppervlakte\":"+getal(x.oppervlakte)+",\"zwaartepunt\":"+
               punt(x.zwaartepunt)+",\"exact\":"+(x.exact?"true":"false")+"}";
    }
    if (f=="schrijf_step") { m.lichaam().schrijf_step(str(arg(0))); return "null"; }
    if (f=="schrijf_stl") { m.lichaam().schrijf_stl(str(arg(0))); return "null"; }
    if (f=="duw") { m.duw(str(arg(0)),num(arg(1))); return "null"; }
    if (f=="verplaats") { m.verplaats(str(arg(0)),pnt(arg(1))); return "null"; }
    if (f=="draai") { m.draai(str(arg(0)),pnt(arg(1)),pnt(arg(2)),num(arg(3))); return "null"; }
    if (f=="verwijder") { m.verwijder(str(arg(0))); return "null"; }
    if (f=="zet_straal") { m.zet_straal(str(arg(0)),num(arg(1))); return "null"; }
    if (f=="zet_maat") { m.zet_maat(str(arg(0)),num(arg(1))); return "null"; }
    if (f=="herkomst") {
        const auto h=m.herkomst(str(arg(0)));
        return "{\"vlak\":"+tekst(h.vlak)+",\"bewerking\":"+tekst(h.bewerking)+",\"element\":"+tekst(h.element)+
               ",\"soort\":"+tekst(h.soort)+",\"greep\":"+tekst(h.greep)+",\"waarde\":"+getal(h.waarde)+"}";
    }
    if (f=="melding") return tekst(m.melding());
    if (f=="meting") {
        const auto x=m.meting();
        return "{\"ms\":"+getal(x.ms)+",\"gebouwd\":"+std::to_string(x.gebouwd)+",\"hergebruikt\":"+
               std::to_string(x.hergebruikt)+",\"benoemd\":"+std::to_string(x.benoemd)+"}";
    }
    if (f=="bewerkingen") {
        std::string u="[";
        for (int i=0;i<m.aantal_bewerkingen();++i) {
            const auto b=m.bewerking(i);
            u+=std::string(i?",":"")+"{\"naam\":"+tekst(b.naam)+",\"soort\":"+tekst(b.soort)+",\"vorm\":"+tekst(b.vorm)+
               ",\"verwijzingen\":"+rij(b.verwijzingen)+"}";
        }
        return u+"]";
    }
    throw concrete::Fout("onbekende methode "+methode);
}

void weg(PyObject* c) { delete static_cast<Model*>(PyCapsule_GetPointer(c,CAPSULE)); }
PyObject* capsule(Model m) { return PyCapsule_New(new Model(std::move(m)),CAPSULE,weg); }
PyObject* fout(const std::exception& e) { PyErr_SetString(fout_soort,e.what()); return nullptr; }

PyObject* py_lees(PyObject*,PyObject* args) {
    const char* t=nullptr;
    Py_ssize_t n=0;
    if (!PyArg_ParseTuple(args,"s#",&t,&n)) return nullptr;
    try { return capsule(Model::lees(std::string(t,std::size_t(n)))); }
    catch (const std::exception& e) { return fout(e); }
}
PyObject* py_kopie(PyObject*,PyObject* args) {
    PyObject* c=nullptr;
    if (!PyArg_ParseTuple(args,"O",&c)) return nullptr;
    auto* m=static_cast<Model*>(PyCapsule_GetPointer(c,CAPSULE));
    if (!m) return nullptr;
    return capsule(*m);
}
PyObject* py_roep(PyObject*,PyObject* args) {
    PyObject* c=nullptr;
    const char* f=nullptr;
    const char* t=nullptr;
    Py_ssize_t n=0;
    if (!PyArg_ParseTuple(args,"Oss#",&c,&f,&t,&n)) return nullptr;
    auto* m=static_cast<Model*>(PyCapsule_GetPointer(c,CAPSULE));
    if (!m) return nullptr;
    try {
        const std::string tekst_args(t,std::size_t(n));
        wkern::parameters::Lezer l{tekst_args};
        const W a=l.waarde();
        const std::string u=roep(*m,f,a);
        return PyUnicode_FromStringAndSize(u.data(),Py_ssize_t(u.size()));
    } catch (const std::exception& e) { return fout(e); }
}

PyMethodDef methoden[]={
    {"lees",py_lees,METH_VARARGS,"lees(json) -> model"},
    {"kopie",py_kopie,METH_VARARGS,"kopie(model) -> model (deelt de cache)"},
    {"roep",py_roep,METH_VARARGS,"roep(model, methode, argumenten_json) -> json"},
    {"lichaam",concrete_python::py_lichaam,METH_VARARGS,
     "lichaam(methode, argumenten_json, *lichamen) -> lichaam, tuple of json (api/python_lichaam.cpp)"},
    {nullptr,nullptr,0,nullptr}};
PyModuleDef module={PyModuleDef_HEAD_INIT,"_concrete","Concrete: B-rep-kern voor tekenprogramma's (concrete::Model).",-1,methoden,
                    nullptr,nullptr,nullptr,nullptr};
} // namespace

PyMODINIT_FUNC PyInit__concrete() {
    PyObject* m=PyModule_Create(&module);
    if (!m) return nullptr;
    fout_soort=PyErr_NewException("_concrete.Fout",nullptr,nullptr);
    if (!fout_soort || PyModule_AddObject(m,"Fout",fout_soort)<0) { Py_DECREF(m); return nullptr; }
    Py_INCREF(fout_soort);
    concrete_python::zet_fout(fout_soort);
    return m;
}
