#include "rolbal.h"
#include <charconv>
#include <cmath>
#include <fstream>
#include <map>
#include <sstream>

// Leest de AP214-uitvoer van de kern terug als romp. Alleen de entiteiten die de
// schrijver gebruikt: punten, assen, lijn, cirkel, ellips, B-splinekromme (ook rationeel),
// vlak, cilinder, kegel, bol, torus, B-splinevlak, lussen, vlakken en één gesloten schil.
namespace wkern::rolbal {
namespace {
struct Arg {
    char t=0; // n getal, r verwijzing, s tekst, e opsomming, l lijst, $ leeg, * afgeleid
    double n=0;
    int r=0;
    std::string s;
    std::vector<Arg> l;
};
struct Ent {
    std::string type;
    std::vector<Arg> a;
    std::map<std::string,std::vector<Arg>> delen; // samengestelde entiteit
};
struct Lezer {
    const std::string& t;
    std::size_t i=0;
    void spatie() { while (i<t.size() && std::isspace((unsigned char)t[i])) ++i; }
    std::string naam() {
        spatie();
        std::size_t b=i;
        while (i<t.size() && (std::isalnum((unsigned char)t[i]) || t[i]=='_')) ++i;
        return t.substr(b,i-b);
    }
    Arg arg() {
        spatie();
        Arg a;
        eis(i<t.size(),"STEP: onverwacht einde");
        char c=t[i];
        if (c=='(') { a.t='l'; a.l=lijst(); return a; }
        if (c=='#') {
            ++i; a.t='r';
            a.r=geheel();
            return a;
        }
        if (c=='\'') {
            a.t='s'; ++i;
            while (i<t.size()) {
                if (t[i]=='\'') { if (i+1<t.size() && t[i+1]=='\'') { a.s+='\''; i+=2; continue; } ++i; break; }
                a.s+=t[i++];
            }
            return a;
        }
        if (c=='.') {
            a.t='e'; ++i;
            std::size_t b=i;
            while (i<t.size() && t[i]!='.') ++i;
            a.s=t.substr(b,i-b); ++i;
            return a;
        }
        if (c=='$') { a.t='$'; ++i; return a; }
        if (c=='*') { a.t='*'; ++i; return a; }
        if (std::isalpha((unsigned char)c)) { // getypeerde waarde, zoals LENGTH_MEASURE(1.)
            a.t='l'; a.s=naam(); a.l=lijst(); return a;
        }
        a.t='n';
        std::size_t b=i;
        while (i<t.size() && (std::isdigit((unsigned char)t[i]) || t[i]=='.' || t[i]=='-' || t[i]=='+' || t[i]=='E' || t[i]=='e')) ++i;
        // Rechtstreeks uit de tekst (zonder kopie): from_chars leest "1." en "1.E-9" zoals strtod, met
        // dezelfde waarde als zonder de punt.
        auto res=std::from_chars(t.data()+b,t.data()+i,a.n);
        eis(res.ec==std::errc() && i>b,"STEP: ongeldig getal");
        return a;
    }
    // Een niet-negatief geheel getal (een entiteitnummer).
    int geheel() {
        std::size_t b=i;
        long long n=0;
        while (i<t.size() && std::isdigit((unsigned char)t[i])) { n=n*10+(t[i]-'0'); eis(n<=2147483647,"STEP: nummer te groot"); ++i; }
        eis(i>b,"STEP: nummer verwacht");
        return int(n);
    }
    std::vector<Arg> lijst() {
        spatie();
        eis(t[i]=='(',"STEP: lijst verwacht");
        ++i;
        std::vector<Arg> r;
        spatie();
        if (t[i]==')') { ++i; return r; }
        for (;;) {
            r.push_back(arg());
            spatie();
            if (t[i]==',') { ++i; continue; }
            eis(t[i]==')',"STEP: lijst niet gesloten");
            ++i;
            return r;
        }
    }
};

P xyz(const std::vector<Arg>& a) {
    eis(a.size()>=3,"STEP: punt met drie getallen verwacht");
    return {a[0].n,a[1].n,a[2].n};
}
P een(P a) { double l=norm(a); eis(l>0,"STEP: nulrichting"); return a/l; }
P dwars(P z) { return een(kruis(z,std::abs(z.z)<0.7?P{0,0,1}:P{1,0,0})); }

struct Bestand {
    std::vector<Ent> e;       // op nummer
    std::vector<char> heeft;
    const Ent& at(int id) const {
        eis(id>=0 && std::size_t(id)<e.size() && heeft[std::size_t(id)],"STEP: ontbrekende entiteit");
        return e[std::size_t(id)];
    }
    const Ent& at(const Arg& a) const { eis(a.t=='r',"STEP: verwijzing verwacht"); return at(a.r); }
    P punt(const Arg& a) const {
        auto& x=at(a);
        eis(x.type=="CARTESIAN_POINT","STEP: punt verwacht");
        return xyz(x.a.at(1).l);
    }
    P richting(const Arg& a) const {
        auto& x=at(a);
        eis(x.type=="DIRECTION","STEP: richting verwacht");
        return een(xyz(x.a.at(1).l));
    }
    void as(const Arg& a,P& o,P& z,P& x) const {
        auto& s=at(a);
        eis(s.type=="AXIS2_PLACEMENT_3D","STEP: as verwacht");
        o=punt(s.a.at(1));
        z=s.a.at(2).t=='r'?richting(s.a[2]):P{0,0,1};
        x=s.a.at(3).t=='r'?richting(s.a[3]):dwars(z);
        x=een(x-z*dot(x,z));
    }
};

Bestand lees_tekst(const std::string& t) {
    Bestand b;
    auto d=t.find("DATA;");
    eis(d!=std::string::npos,"STEP: geen DATA");
    Lezer l{t,d+5};
    for (;;) {
        l.spatie();
        if (l.i>=t.size() || t.compare(l.i,6,"ENDSEC")==0) break;
        eis(t[l.i]=='#',"STEP: entiteit verwacht");
        ++l.i;
        const int id=l.geheel();
        l.spatie(); eis(t[l.i]=='=',"STEP: = verwacht"); ++l.i; l.spatie();
        Ent e;
        if (t[l.i]=='(') {
            ++l.i;
            for (;;) {
                l.spatie();
                if (t[l.i]==')') { ++l.i; break; }
                auto n=l.naam();
                e.delen[n]=l.lijst();
            }
            e.type="(";
        } else {
            e.type=l.naam();
            e.a=l.lijst();
        }
        l.spatie(); eis(t[l.i]==';',"STEP: ; verwacht"); ++l.i;
        if (std::size_t(id)>=b.e.size()) { b.e.resize(std::size_t(id)+1); b.heeft.resize(std::size_t(id)+1,0); }
        if (!b.heeft[std::size_t(id)]) { b.e[std::size_t(id)]=std::move(e); b.heeft[std::size_t(id)]=1; }
    }
    return b;
}

// Genormaliseerde knopenrij uit veelvouden en waarden.
Rij knopen(const std::vector<Arg>& m,const std::vector<Arg>& k) {
    eis(m.size()==k.size() && !k.empty(),"STEP: knopen en veelvouden");
    Rij r;
    double a=k.front().n,b=k.back().n;
    eis(b>a,"STEP: leeg knoopinterval");
    for (std::size_t i=0;i<k.size();++i)
        for (int j=0;j<int(m[i].n);++j) r.push_back(i+1==k.size()?1.:(k[i].n-a)/(b-a));
    r.front()=0;
    return r;
}

Kromme bspline(const Bestand& b,const Ent& x) {
    const std::vector<Arg>* kop=nullptr,*kn=nullptr,*gew=nullptr;
    if (x.type=="B_SPLINE_CURVE_WITH_KNOTS") { kop=&x.a; kn=&x.a; }
    else {
        eis(x.type=="(" && x.delen.count("B_SPLINE_CURVE") && x.delen.count("B_SPLINE_CURVE_WITH_KNOTS"),
            "STEP: onbekende kromme");
        kop=&x.delen.at("B_SPLINE_CURVE");
        kn=&x.delen.at("B_SPLINE_CURVE_WITH_KNOTS");
        if (x.delen.count("RATIONAL_B_SPLINE_CURVE")) gew=&x.delen.at("RATIONAL_B_SPLINE_CURVE");
    }
    int o=x.type=="(" ? 0 : 1; // naamveld
    Kromme k;
    k.g=int((*kop)[o].n);
    for (auto& p:(*kop)[o+1].l) k.p.push_back(b.punt(p));
    int m=x.type=="(" ? 0 : o+5;
    k.k=knopen((*kn)[m].l,(*kn)[m+1].l);
    if (gew) for (auto& w:(*gew)[0].l) k.w.push_back(w.n);
    else k.w.assign(k.p.size(),1.);
    eis(k.w.size()==k.p.size() && k.k.size()==k.p.size()+k.g+1,"STEP: onvolledige B-spline");
    return k;
}

Lap bvlak(const Bestand& b,const Ent& x) {
    const std::vector<Arg>* kop=nullptr,*kn=nullptr,*gew=nullptr;
    if (x.type=="B_SPLINE_SURFACE_WITH_KNOTS") { kop=&x.a; kn=&x.a; }
    else {
        eis(x.type=="(" && x.delen.count("B_SPLINE_SURFACE") && x.delen.count("B_SPLINE_SURFACE_WITH_KNOTS"),
            "STEP: onbekend vlak");
        kop=&x.delen.at("B_SPLINE_SURFACE");
        kn=&x.delen.at("B_SPLINE_SURFACE_WITH_KNOTS");
        if (x.delen.count("RATIONAL_B_SPLINE_SURFACE")) gew=&x.delen.at("RATIONAL_B_SPLINE_SURFACE");
    }
    int o=x.type=="(" ? 0 : 1;
    Lap l;
    l.gu=int((*kop)[o].n); l.gv=int((*kop)[o+1].n);
    for (auto& rij:(*kop)[o+2].l) {
        auto& r=l.p.emplace_back();
        for (auto& p:rij.l) r.push_back(b.punt(p));
    }
    int m=x.type=="(" ? 0 : o+7;
    l.ku=knopen((*kn)[m].l,(*kn)[m+2].l);
    l.kv=knopen((*kn)[m+1].l,(*kn)[m+3].l);
    for (std::size_t i=0;i<l.p.size();++i) {
        auto& w=l.w.emplace_back();
        if (gew) for (auto& g:(*gew)[0].l.at(i).l) w.push_back(g.n);
        else w.assign(l.p[i].size(),1.);
    }
    return l;
}

// Ellipsboog met halve assen a (langs x) en c, tegen de klok in om z van p naar q.
Kromme ellipsboog(P o,P z,P x,double a,double c,P p,P q) {
    P y=kruis(z,x);
    auto naar=[&](P v) { P d=v-o; return P{dot(d,x)/a,dot(d,y)/c,0}; };
    auto terug=[&](P u) { return o+x*(a*u.x)+y*(c*u.y)+z*0.; };
    Kromme k=boog({},{0,0,1},naar(p),naar(q));
    for (auto& v:k.p) v=terug(v);
    // De hoogte langs z blijft die van de ellips; de eindpunten exact.
    k.p.front()=p; k.p.back()=q;
    return k;
}

Kromme kromme(const Bestand& b,const Arg& ref,P p,P q,bool zin) {
    const Ent* x=&b.at(ref);
    while (x->type=="SURFACE_CURVE" || x->type=="SEAM_CURVE") x=&b.at(x->a.at(1));
    if (x->type=="LINE") return nurbs::lijn(p,q);
    if (x->type=="CIRCLE" || x->type=="ELLIPSE") {
        P o,z,ax;
        b.as(x->a.at(1),o,z,ax);
        if (!zin) std::swap(p,q);
        Kromme k=x->type=="CIRCLE" ? boog(o,z,p,q) : ellipsboog(o,z,ax,x->a.at(2).n,x->a.at(3).n,p,q);
        return zin?k:nurbs::keer(k);
    }
    Kromme k=bspline(b,*x);
    if (!zin) k=nurbs::keer(k);
    double s=std::max(1.,norm(p)+norm(q));
    eis(norm(k.p.front()-p)<1e-9*s && norm(k.p.back()-q)<1e-9*s,"STEP: B-splinerand niet tussen zijn hoekpunten");
    k.p.front()=p; k.p.back()=q;
    return k;
}

Drager drager(const Bestand& b,const Arg& ref) {
    auto& x=b.at(ref);
    Drager d;
    if (x.type=="PLANE") { d.soort=Drager::vlak; b.as(x.a.at(1),d.o,d.z,d.x); return d; }
    if (x.type=="CYLINDRICAL_SURFACE") { d.soort=Drager::cilinder; b.as(x.a.at(1),d.o,d.z,d.x); d.r=x.a.at(2).n; return d; }
    if (x.type=="CONICAL_SURFACE") {
        d.soort=Drager::kegel; b.as(x.a.at(1),d.o,d.z,d.x); d.r=x.a.at(2).n; d.hoek=x.a.at(3).n; return d;
    }
    if (x.type=="SPHERICAL_SURFACE") { d.soort=Drager::bol; b.as(x.a.at(1),d.o,d.z,d.x); d.r=x.a.at(2).n; return d; }
    if (x.type=="TOROIDAL_SURFACE") {
        d.soort=Drager::torus; b.as(x.a.at(1),d.o,d.z,d.x); d.R=x.a.at(2).n; d.r=x.a.at(3).n; return d;
    }
    d.soort=Drager::spline;
    d.lap=bvlak(b,x);
    d.lap.toets();
    return d;
}
}

Romp lees_step(const std::string& pad,bool meerdere) {
    std::ifstream in(pad,std::ios::binary);
    eis(bool(in),"STEP: bestand niet leesbaar");
    std::stringstream ss; ss<<in.rdbuf();
    return lees_step_tekst(ss.str(),meerdere);
}
Romp lees_step_tekst(const std::string& tekst,bool meerdere) {
    auto b=lees_tekst(tekst);
    Romp r;
    std::map<int,int> knoop,ribbe;
    auto punt=[&](int id) {
        auto [it,nieuw]=knoop.emplace(id,int(r.punten.size()));
        if (nieuw) {
            auto& v=b.at(id);
            eis(v.type=="VERTEX_POINT","STEP: hoekpunt verwacht");
            r.punten.push_back(b.punt(v.a.at(1)));
        }
        return it->second;
    };
    auto rand=[&](int id) {
        auto [it,nieuw]=ribbe.emplace(id,int(r.randen.size())+1);
        if (nieuw) {
            auto& e=b.at(id);
            eis(e.type=="EDGE_CURVE","STEP: ribbe verwacht");
            int a=punt(e.a.at(1).r),c=punt(e.a.at(2).r);
            bool zin=e.a.at(4).s=="T";
            r.randen.push_back({a,c,kromme(b,e.a.at(3),r.punten[a],r.punten[c],zin)});
        }
        return it->second;
    };
    int schillen=0;
    for (std::size_t id=0;id<b.e.size();++id) {
        if (!b.heeft[id]) continue;
        auto& e=b.e[id];
        if (e.type=="BREP_WITH_VOIDS") throw NietOndersteund("afronden: lichaam met holten");
        if (e.type!="MANIFOLD_SOLID_BREP") continue;
        ++schillen;
        auto& schil=b.at(e.a.at(1));
        eis(schil.type=="CLOSED_SHELL","STEP: gesloten schil verwacht");
        for (auto& f:schil.a.at(1).l) {
            auto& v=b.at(f);
            eis(v.type=="ADVANCED_FACE","STEP: vlak verwacht");
            Vlak w;
            w.d=drager(b,v.a.at(2));
            w.zin=v.a.at(3).s=="T";
            for (auto& g:v.a.at(1).l) {
                auto& grens=b.at(g);
                eis(grens.type=="FACE_BOUND" || grens.type=="FACE_OUTER_BOUND","STEP: grens verwacht");
                bool zin=grens.a.at(2).s=="T";
                auto& lus=b.at(grens.a.at(1));
                eis(lus.type=="EDGE_LOOP","STEP: randlus verwacht");
                std::vector<int> l;
                for (auto& o:lus.a.at(1).l) {
                    auto& oe=b.at(o);
                    eis(oe.type=="ORIENTED_EDGE","STEP: gerichte ribbe verwacht");
                    int i=rand(oe.a.at(3).r);
                    l.push_back(oe.a.at(4).s=="T"?i:-i);
                }
                if (!zin) {
                    std::reverse(l.begin(),l.end());
                    for (int& i:l) i=-i;
                }
                if (grens.type=="FACE_OUTER_BOUND") w.lussen.insert(w.lussen.begin(),l);
                else w.lussen.push_back(l);
            }
            r.vlakken.push_back(std::move(w));
        }
    }
    eis(meerdere?schillen>=1:schillen==1,"afronden: precies één gesloten schil verwacht");
    return r;
}

// De samenhangende delen van een romp (vlakken die ribben delen), elk als eigen romp.
std::vector<Romp> delen(const Romp& r) {
    const std::size_t n=r.vlakken.size();
    std::vector<std::size_t> ouder(n);
    for (std::size_t i=0;i<n;++i) ouder[i]=i;
    auto vind=[&](std::size_t i){ while (ouder[i]!=i) i=ouder[i]=ouder[ouder[i]]; return i; };
    std::vector<std::size_t> eerste(r.randen.size(),n);
    for (std::size_t i=0;i<n;++i) for (auto& l:r.vlakken[i].lussen) for (int id:l) {
        auto& e=eerste[std::abs(id)-1];
        if (e==n) e=i; else ouder[vind(i)]=vind(e);
    }
    std::vector<Romp> uit;
    std::vector<std::size_t> deel(n,n);
    std::vector<int> nieuw_rand(r.randen.size(),0),nieuw_punt(r.punten.size(),-1);
    for (std::size_t i=0;i<n;++i) {
        const std::size_t w=vind(i);
        if (deel[w]==n) { deel[w]=uit.size(); uit.emplace_back(); uit.back().afwijking=r.afwijking; }
        Romp& d=uit[deel[w]];
        Vlak v=r.vlakken[i];
        for (auto& l:v.lussen) for (int& id:l) {
            const std::size_t j=std::size_t(std::abs(id)-1);
            if (!nieuw_rand[j]) {
                const Rand& e=r.randen[j];
                auto punt=[&](int q) {
                    if (nieuw_punt[q]<0) { nieuw_punt[q]=int(d.punten.size()); d.punten.push_back(r.punten[q]); }
                    return nieuw_punt[q];
                };
                d.randen.push_back({punt(e.a),punt(e.b),e.k});
                nieuw_rand[j]=int(d.randen.size());
            }
            id=id>0?nieuw_rand[j]:-nieuw_rand[j];
        }
        d.vlakken.push_back(std::move(v));
    }
    return uit;
}

double Romp::maat() const {
    P a{1e300,1e300,1e300},z{-1e300,-1e300,-1e300};
    for (auto p:punten) {
        a={std::min(a.x,p.x),std::min(a.y,p.y),std::min(a.z,p.z)};
        z={std::max(z.x,p.x),std::max(z.y,p.y),std::max(z.z,p.z)};
    }
    return punten.empty()?1.:std::max(1e-3,norm(z-a));
}
}
