// Python: concrete::Lichaam rechtstreeks, dun boven concrete.h (ook de sectie Allplan-pariteit).
// Voor de PythonParts-laag (native/pythonparts): een BRep3D van Allplan wordt een lichaam van de kern.
//
//   _concrete.lichaam(methode, argumenten_json, *lichamen) -> lichaam | tuple van lichamen | json-tekst
//
// Maken:   blok [hoek, maten]; cilinder [basis, as, r, h]; kegel [basis, as, r0, r1, h]; bol [c, r];
//          torus [centrum, as, R, r];
//          omwenteling [[[r, z], ...], basis, as]; omwenteling_hoek [schets, o, as, graden];
//          extrusie [schets, diepte, lossing]; loft [[schets, ...], [schets, ...]]; veelvlak [punten, vlakken]
//          (schets = {"o", "u", "v", "knopen": [[x, y, r, groot], ...]})
// Samen:   vereniging, verschil, doorsnede (eerste lichaam met de rest); een lege uitkomst is None (en None
//          mag als leeg lichaam terug in)
// Plaatsen: verschoven [d]; gedraaid [punt, as, graden]; gespiegeld [punt, normaal]; geschaald [factor, centrum]
// Randen:  afgerond, afgeschuind [[punt, ...], maat] (per punt de dichtste ribbe)
// Bouwen:  bouwer {punten, ribben, vlakken} (vlak voor vlak, concrete::Bouwer), bouwer_controle (lijst problemen)
// Snijden: snijd_met_vlak [punt, normaal] -> (voor, achter), een lege kant is None
// Vragen:  massa, massa_kwadratuur (zwaartepunt uit de kwadratuur), grenzen, delen (tuple), net (veelvlak), weergave [koorde], aantallen, schrijf_step [pad], route
#define PY_SSIZE_T_CLEAN
#include <Python.h>

#include "concrete.h"
#include "../tools/parameters.h"

#include <charconv>
#include <cmath>
#include <cstdio>
#include <string>
#include <vector>

namespace concrete_python {
using concrete::Lichaam;
using concrete::P;
using concrete::Schets;
using W=wkern::parameters::W;

namespace {
PyObject* fout_soort=nullptr;
const char* CAPSULE="concrete.Lichaam";

std::string getal(double x) {
    if (!std::isfinite(x)) return "null";
    char b[40];
    auto r=std::to_chars(b,b+sizeof b,x);
    return std::string(b,r.ptr);
}
std::string punt(P p) { return "["+getal(p.x)+","+getal(p.y)+","+getal(p.z)+"]"; }

double num(const W& w) {
    if (w.soort!='#') throw concrete::Fout("lichaam: getal verwacht");
    return std::stod(w.s);
}
P pnt(const W& w) {
    if (w.soort!='[' || w.a.size()!=3) throw concrete::Fout("lichaam: punt [x, y, z] verwacht");
    return {num(w.a[0]),num(w.a[1]),num(w.a[2])};
}
const W& arg(const W& a,std::size_t i,const std::string& m) {
    if (a.soort!='[' || i>=a.a.size()) throw concrete::Fout(m+": te weinig argumenten");
    return a.a[i];
}
const W& veld(const W& w,const char* k) {
    const W* v=w.veld(k);
    if (!v) throw concrete::Fout(std::string("schets: veld ")+k+" ontbreekt");
    return *v;
}
Schets schets(const W& w) {
    Schets s;
    s.o=pnt(veld(w,"o"));
    s.u=pnt(veld(w,"u"));
    s.v=pnt(veld(w,"v"));
    for (auto& k:veld(w,"knopen").a) {
        if (k.a.size()<2) throw concrete::Fout("schets: knoop [x, y, r, groot] verwacht");
        Schets::Knoop q;
        q.x=num(k.a[0]);
        q.y=num(k.a[1]);
        if (k.a.size()>2) q.r=num(k.a[2]);
        if (k.a.size()>3) q.groot=k.a[3].soort=='l' && k.a[3].s=="true";
        s.knopen.push_back(q);
    }
    return s;
}
std::vector<Schets> schetsen(const W& w) {
    std::vector<Schets> v;
    for (auto& x:w.a) v.push_back(schets(x));
    return v;
}

// Bouwer vlak voor vlak: {"punten": [p, ...], "ribben": [{"van", "naar", "soort", ...}, ...],
// "vlakken": [{"soort", ..., "zin", "lussen": [[ribbe, ...], ...]}, ...]} (velden zoals concrete::DragerVorm en
// concrete::RibbeVorm; ribben vanaf 1, negatief = tegen de ribbe in).
std::vector<double> getallen(const W* w) {
    std::vector<double> r;
    if (w) for (auto& x:w->a) r.push_back(num(x));
    return r;
}
double getal_of(const W& w,const char* k,double d) { const W* v=w.veld(k); return v?num(*v):d; }
P punt_of(const W& w,const char* k,P d) { const W* v=w.veld(k); return v?pnt(*v):d; }
concrete::Bouwer bouwer(const W& a) {
    concrete::Bouwer b;
    const W* pt=a.veld("punten");
    const W* rb=a.veld("ribben");
    const W* vl=a.veld("vlakken");
    if (!pt || !rb || !vl) throw concrete::Fout("bouwer: punten, ribben en vlakken verwacht");
    for (auto& p:pt->a) b.hoekpunt(pnt(p));
    for (auto& r:rb->a) {
        concrete::RibbeVorm v;
        const std::string s=veld(r,"soort").s;
        if (s=="lijn") v.soort=concrete::RibbeVorm::lijn;
        else if (s=="cirkel") v.soort=concrete::RibbeVorm::cirkel;
        else if (s=="ellips") v.soort=concrete::RibbeVorm::ellips;
        else if (s=="spline") v.soort=concrete::RibbeVorm::spline;
        else throw concrete::Fout("bouwer: onbekende ribbe "+s);
        v.o=punt_of(r,"o",v.o); v.as=punt_of(r,"as",v.as); v.x=punt_of(r,"x",v.x);
        v.straal=getal_of(r,"straal",0); v.kleine_straal=getal_of(r,"kleine_straal",0);
        v.graad=int(getal_of(r,"graad",0));
        v.knopen=getallen(r.veld("knopen"));
        if (const W* q=r.veld("polen")) for (auto& p:q->a) v.polen.push_back(pnt(p));
        v.gewichten=getallen(r.veld("gewichten"));
        b.ribbe(int(num(veld(r,"van"))),int(num(veld(r,"naar"))),v);
    }
    for (auto& f:vl->a) {
        concrete::DragerVorm d;
        const std::string s=veld(f,"soort").s;
        if (s=="vlak") d.soort=concrete::VlakSoort::vlak;
        else if (s=="cilinder") d.soort=concrete::VlakSoort::cilinder;
        else if (s=="kegel") d.soort=concrete::VlakSoort::kegel;
        else if (s=="bol") d.soort=concrete::VlakSoort::bol;
        else if (s=="torus") d.soort=concrete::VlakSoort::torus;
        else if (s=="bspline") d.soort=concrete::VlakSoort::bspline;
        else throw concrete::Fout("bouwer: onbekende drager "+s);
        d.o=punt_of(f,"o",d.o); d.as=punt_of(f,"as",d.as); d.x=punt_of(f,"x",d.x);
        d.straal=getal_of(f,"straal",0); d.grote_straal=getal_of(f,"grote_straal",0);
        d.halve_hoek=getal_of(f,"halve_hoek",0);
        d.graad_u=int(getal_of(f,"graad_u",0)); d.graad_v=int(getal_of(f,"graad_v",0));
        d.knopen_u=getallen(f.veld("knopen_u")); d.knopen_v=getallen(f.veld("knopen_v"));
        if (const W* q=f.veld("polen")) for (auto& rij:q->a) {
            auto& r=d.polen.emplace_back();
            for (auto& p:rij.a) r.push_back(pnt(p));
        }
        if (const W* q=f.veld("gewichten")) for (auto& rij:q->a) d.gewichten.push_back(getallen(&rij));
        const W* z=f.veld("zin");
        const int i=b.vlak(d,!z || (z->soort=='l' && z->s=="true"));
        for (auto& l:veld(f,"lussen").a) {
            std::vector<int> lus;
            for (auto& x:l.a) lus.push_back(int(num(x)));
            b.lus(i,lus);
        }
    }
    return b;
}

void weg(PyObject* c) { delete static_cast<Lichaam*>(PyCapsule_GetPointer(c,CAPSULE)); }
// Het lege lichaam (een doorsnede van rakende lichamen, een verschil met zichzelf) is None.
PyObject* capsule(Lichaam l) {
    if (l.leeg()) Py_RETURN_NONE;
    return PyCapsule_New(new Lichaam(std::move(l)),CAPSULE,weg);
}
PyObject* json(const std::string& u) { return PyUnicode_FromStringAndSize(u.data(),Py_ssize_t(u.size())); }

PyObject* uitvoeren(const std::string& m,const W& a,const std::vector<const Lichaam*>& l) {
    auto een=[&]()->const Lichaam& {
        if (l.empty()) throw concrete::Fout(m+": lichaam verwacht");
        return *l[0];
    };
    // ---- maken
    if (m=="blok") return capsule(Lichaam::blok(pnt(arg(a,0,m)),pnt(arg(a,1,m))));
    if (m=="cilinder") return capsule(Lichaam::cilinder(pnt(arg(a,0,m)),pnt(arg(a,1,m)),num(arg(a,2,m)),num(arg(a,3,m))));
    if (m=="kegel")
        return capsule(Lichaam::kegel(pnt(arg(a,0,m)),pnt(arg(a,1,m)),num(arg(a,2,m)),num(arg(a,3,m)),num(arg(a,4,m))));
    if (m=="bol") return capsule(Lichaam::bol(pnt(arg(a,0,m)),num(arg(a,1,m))));
    if (m=="torus")
        return capsule(Lichaam::torus(pnt(arg(a,0,m)),pnt(arg(a,1,m)),num(arg(a,2,m)),num(arg(a,3,m))));
    if (m=="omwenteling") {
        std::vector<std::array<double,2>> pr;
        for (auto& q:arg(a,0,m).a) pr.push_back({num(q.a.at(0)),num(q.a.at(1))});
        return capsule(Lichaam::omwenteling(pr,pnt(arg(a,1,m)),pnt(arg(a,2,m))));
    }
    if (m=="omwenteling_hoek")
        return capsule(concrete::omwenteling(schets(arg(a,0,m)),pnt(arg(a,1,m)),pnt(arg(a,2,m)),num(arg(a,3,m))));
    if (m=="extrusie") return capsule(Lichaam::extrusie(schets(arg(a,0,m)),num(arg(a,1,m)),num(arg(a,2,m))));
    if (m=="loft") return capsule(concrete::loft(schetsen(arg(a,0,m)),schetsen(arg(a,1,m))));
    if (m=="loft_paden") {
        // [[[x, y, z], ...] per doorsnede (gesloten veelhoek)], idem binnen
        auto paden=[&](const W& w) {
            std::vector<concrete::Pad> v;
            for (auto& d:w.a) {
                std::vector<P> q;
                for (auto& x:d.a) q.push_back(pnt(x));
                v.push_back(concrete::polylijn(q,true));
            }
            return v;
        };
        return capsule(concrete::loft(paden(arg(a,0,m)),paden(arg(a,1,m))));
    }
    if (m=="veelvlak") {
        concrete::Veelvlak v;
        for (auto& q:arg(a,0,m).a) v.punten.push_back(pnt(q));
        for (auto& f:arg(a,1,m).a) {
            std::vector<int> lus;
            for (auto& i:f.a) lus.push_back(int(num(i)));
            v.vlakken.push_back(lus);
        }
        return capsule(concrete::uit_veelvlak(v));
    }
    if (m=="bouwer") return capsule(bouwer(a).klaar());
    if (m=="bouwer_controle") {
        const auto f=bouwer(a).controle();
        std::string u="[";
        for (std::size_t i=0;i<f.size();++i) {
            std::string t;
            for (char c:f[i]) { if (c=='"' || c=='\\') t+='\\'; t+=c; }
            u+=(i?",\"":"\"")+t+"\"";
        }
        return json(u+"]");
    }
    // ---- samen
    if (m=="vereniging" || m=="verschil" || m=="doorsnede") {
        if (l.size()<2) throw concrete::Fout(m+": twee of meer lichamen verwacht");
        std::vector<Lichaam> b;
        for (std::size_t i=1;i<l.size();++i) b.push_back(*l[i]);
        if (m=="vereniging") return capsule(concrete::vereniging(*l[0],b));
        if (m=="verschil") return capsule(concrete::verschil(*l[0],b));
        return capsule(concrete::doorsnede(*l[0],b));
    }
    // ---- plaatsen
    if (m=="verschoven") return capsule(een().verschoven(pnt(arg(a,0,m))));
    if (m=="gedraaid") return capsule(een().gedraaid(pnt(arg(a,0,m)),pnt(arg(a,1,m)),num(arg(a,2,m))));
    if (m=="gespiegeld") return capsule(concrete::gespiegeld(een(),pnt(arg(a,0,m)),pnt(arg(a,1,m))));
    if (m=="geschaald") return capsule(concrete::geschaald(een(),num(arg(a,0,m)),pnt(arg(a,1,m))));
    // ---- randbewerkingen: [[punt bij een ribbe, ...], maat] (de dichtste ribbe per punt)
    if (m=="afgerond" || m=="afgeschuind") {
        std::vector<int> r;
        for (auto& q:arg(a,0,m).a) r.push_back(een().ribbe_bij(pnt(q)));
        const double d=num(arg(a,1,m));
        return capsule(m=="afgerond"?een().afgerond(r,d):een().afgeschuind(r,d));
    }
    // ---- snijden met een vlak: [punt, normaal] -> (voor, achter), een lege kant is None
    if (m=="snijd_met_vlak") {
        const auto d=concrete::snijd_met_vlak(een(),pnt(arg(a,0,m)),pnt(arg(a,1,m)));
        PyObject* t=PyTuple_New(2);
        Py_ssize_t i=0;
        for (const Lichaam* x:{&d.first,&d.second}) {
            if (x->leeg()) { Py_INCREF(Py_None); PyTuple_SetItem(t,i++,Py_None); }
            else PyTuple_SetItem(t,i++,capsule(*x));
        }
        return t;
    }
    // ---- vragen
    if (m=="massa") {
        const auto x=een().massa();
        return json("{\"volume\":"+getal(x.volume)+",\"oppervlakte\":"+getal(x.oppervlakte)+",\"zwaartepunt\":"+
                    punt(x.zwaartepunt)+",\"volume_fout\":"+getal(x.volume_fout)+",\"oppervlakte_fout\":"+
                    getal(x.oppervlakte_fout)+",\"exact\":"+(x.exact?"true":"false")+"}");
    }
    if (m=="massa_kwadratuur") {
        const auto x=concrete::massa_kwadratuur(een());
        return json("{\"volume\":"+getal(x.volume)+",\"oppervlakte\":"+getal(x.oppervlakte)+",\"zwaartepunt\":"+
                    punt(x.zwaartepunt)+",\"volume_fout\":"+getal(x.volume_fout)+",\"oppervlakte_fout\":"+
                    getal(x.oppervlakte_fout)+"}");
    }
    if (m=="grenzen") {
        const auto d=concrete::grenzen(een());
        return json("["+punt(d.laag)+","+punt(d.hoog)+"]");
    }
    if (m=="leeg") return json(een().leeg()?"true":"false");
    if (m=="route") return json("\""+een().route()+"\"");
    if (m=="aantallen")
        return json("{\"vlakken\":"+std::to_string(een().aantal_vlakken())+",\"ribben\":"+
                    std::to_string(een().aantal_ribben())+"}");
    if (m=="delen") {
        const auto d=concrete::delen(een());
        PyObject* t=PyTuple_New(Py_ssize_t(d.size()));
        for (std::size_t i=0;i<d.size();++i) PyTuple_SetItem(t,Py_ssize_t(i),capsule(d[i]));
        return t;
    }
    if (m=="net") {
        const auto v=concrete::veelvlak(een());
        std::string u="{\"punten\":[";
        for (std::size_t i=0;i<v.punten.size();++i) u+=(i?",":"")+punt(v.punten[i]);
        u+="],\"vlakken\":[";
        for (std::size_t i=0;i<v.vlakken.size();++i) {
            u+=i?",[":"[";
            for (std::size_t j=0;j<v.vlakken[i].size();++j) u+=(j?",":"")+std::to_string(v.vlakken[i][j]);
            u+="]";
        }
        return json(u+"]}");
    }
    if (m=="weergave") {
        const auto w=een().weergave(a.a.empty()?0.5:num(a.a[0]));
        std::string u="{\"punten\":[";
        for (std::size_t i=0;i<w.punten.size();++i) u+=(i?",":"")+getal(w.punten[i]);
        u+="],\"driehoeken\":[";
        for (std::size_t i=0;i<w.driehoeken.size();++i) u+=(i?",":"")+std::to_string(w.driehoeken[i]);
        u+="],\"vlakken\":[";
        for (std::size_t i=0;i<w.vlakken.size();++i) {
            const auto& f=w.vlakken[i];
            u+=std::string(i?",":"")+"{\"id\":"+std::to_string(f.id)+",\"soort\":\""+concrete::naam(f.soort)+
               "\",\"eerste\":"+std::to_string(f.eerste)+",\"aantal\":"+std::to_string(f.aantal)+",\"binnen\":"+
               punt(f.binnen)+"}";
        }
        u+="],\"ribben\":[";
        for (std::size_t i=0;i<w.ribben.size();++i) {
            const auto& r=w.ribben[i];
            u+=std::string(i?",":"")+"{\"id\":"+std::to_string(r.id)+",\"a\":"+std::to_string(r.vlak_a)+",\"b\":"+
               std::to_string(r.vlak_b)+",\"punten\":[";
            for (std::size_t j=0;j<r.punten.size();++j) u+=(j?",":"")+getal(r.punten[j]);
            u+="]}";
        }
        return json(u+"]}");
    }
    if (m=="schrijf_step") {
        const W& p=arg(a,0,m);
        if (p.soort!='"') throw concrete::Fout("schrijf_step: pad als tekst verwacht");
        een().schrijf_step(p.s);
        return json("null");
    }
    throw concrete::Fout("lichaam: onbekende methode "+m);
}
} // namespace

void zet_fout(PyObject* soort) { fout_soort=soort; }

PyObject* py_lichaam(PyObject*,PyObject* args) {
    const Py_ssize_t n=PyTuple_Size(args);
    if (n<2) { PyErr_SetString(PyExc_TypeError,"lichaam(methode, argumenten_json, *lichamen)"); return nullptr; }
    const char* m=PyUnicode_AsUTF8AndSize(PyTuple_GetItem(args,0),nullptr);
    Py_ssize_t lengte=0;
    const char* t=PyUnicode_AsUTF8AndSize(PyTuple_GetItem(args,1),&lengte);
    if (!m || !t) return nullptr;
    std::vector<const Lichaam*> l;
    static const Lichaam leeg;
    for (Py_ssize_t i=2;i<n;++i) {
        if (PyTuple_GetItem(args,i)==Py_None) { l.push_back(&leeg); continue; }
        auto* p=static_cast<Lichaam*>(PyCapsule_GetPointer(PyTuple_GetItem(args,i),CAPSULE));
        if (!p) return nullptr;
        l.push_back(p);
    }
    try {
        const std::string tekst(t,std::size_t(lengte));
        wkern::parameters::Lezer lezer{tekst};
        const W a=lezer.waarde();
        return uitvoeren(m,a,l);
    } catch (const std::exception& e) {
        PyErr_SetString(fout_soort?fout_soort:PyExc_RuntimeError,e.what());
        return nullptr;
    }
}
} // namespace concrete_python
