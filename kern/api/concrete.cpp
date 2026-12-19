// Concrete: lichamen en bewerkingen op de kern (zie concrete.h en docs/API.md).
//
// Elke bewerking gaat naar een bestaande route van de kern, met dezelfde receptaal als brep-bench:
//   - exacte kern (invoer.cpp: zoek_recept, bouw_voor_export; model9: bouw_bewerking) voor basisvormen,
//     booleans met een basisvorm, afschuinen/afronden van rechte ribben, schil en offset;
//   - algemene B-rep met NURBS-vlakken (nurbs::Lichaam) voor extrusie van een schets (rolbal::extrusie),
//     loft (nurbs::regel + lappen::naai_lappen), booleans tussen willekeurige lichamen
//     (lappen::booleaans) en afronden/afschuinen met de rollende bol (rolbal::afronden/afschuinen);
//   - veeg langs een pad (veeg10: veeg::bouw).
// Overgangen tussen de voorstellingen lopen via de eigen STEP-uitvoer, zoals de route "rond" doet.
#include "concrete_intern.h"
#include "../src/invoertoets.h"
#include "../src/lappen.h"
#include "../src/meting.h"
#include "../src/model9.h"
#include "../src/rolbal.h"
#include "../src/step.h"
#include "../src/stl.h"
#include "../src/uitvoer9.h"
#include "../src/veeg10.h"
#include "../src/wis.h"
#include "../tools/invoer.h"
#include "../tools/parameters.h"
#include <algorithm>
#include <atomic>
#include <charconv>
#include <cmath>
#include <filesystem>
#include <limits>

namespace concrete {
namespace {
using wkern::NietOndersteund;
namespace nurbs=wkern::nurbs;
using NP=wkern::vrij11::P;

NP np(P p) { return {p.x,p.y,p.z}; }
P cp(NP p) { return {p.x,p.y,p.z}; }
P operator+(P a,P b) { return {a.x+b.x,a.y+b.y,a.z+b.z}; }
P operator-(P a,P b) { return {a.x-b.x,a.y-b.y,a.z-b.z}; }
P operator*(P a,double k) { return {a.x*k,a.y*k,a.z*k}; }
double dot(P a,P b) { return a.x*b.x+a.y*b.y+a.z*b.z; }
P kruis(P a,P b) { return {a.y*b.z-a.z*b.y,a.z*b.x-a.x*b.z,a.x*b.y-a.y*b.x}; }
double lengte(P a) { return std::sqrt(dot(a,a)); }

void eis(bool ok,const std::string& reden) { if (!ok) throw Fout(reden); }

// Kortste decimale schrijfwijze die terug dezelfde double geeft (de receptlezer rekent decimaal exact).
std::string getal(double x) {
    eis(std::isfinite(x),"maat is geen eindig getal");
    if (x==0) return "0";
    char b[40];
    auto r=std::to_chars(b,b+sizeof b,x);
    return std::string(b,r.ptr);
}
std::string punt(P p) { return "["+getal(p.x)+","+getal(p.y)+","+getal(p.z)+"]"; }



// Elke fout van een route als Fout met de bewerking ervoor.
template<class F> auto vang(const std::string& wat,F f) -> decltype(f()) {
    try { return f(); }
    catch (const Fout&) { throw; }
    catch (const std::exception& e) { throw Fout(wat+": "+e.what()); }
}

std::filesystem::path tijdelijk(const char* soort) {
    static std::atomic<unsigned> teller{0};
    return std::filesystem::temp_directory_path()/
        ("concrete_"+std::to_string(reinterpret_cast<std::uintptr_t>(&teller))+"_"+std::to_string(++teller)+soort);
}
// Schrijf met f naar een tijdelijk STEP-bestand en lees het als romp terug (zoals route "rond").
template<class F> wkern::rolbal::Romp via_step(F schrijf,bool meerdere) {
    const auto pad=tijdelijk(".step");
    wkern::rolbal::Romp romp;
    try {
        schrijf(pad.u8string());
        romp=wkern::rolbal::lees_step(pad.u8string(),meerdere);
    } catch (...) { std::error_code e; std::filesystem::remove(pad,e); throw; }
    std::error_code e;
    std::filesystem::remove(pad,e);
    return romp;
}
nurbs::Lichaam naar_schil(const wkern::rolbal::Romp& romp) {
    auto delen=wkern::rolbal::delen(romp);
    if (delen.size()==1) return wkern::rolbal::lichaam(delen[0]);
    std::vector<nurbs::Lichaam> uit;
    for (auto& d:delen) uit.push_back(wkern::rolbal::lichaam(d));
    return wkern::lappen::samen(uit);
}

std::shared_ptr<Toestand> vrij(nurbs::Lichaam g) {
    auto t=std::make_shared<Toestand>();
    g.toets();
    t->schil=std::make_shared<const nurbs::Lichaam>(std::move(g));
    return t;
}

// Recept door de exacte kern, in de volgorde van de runner: eerst model9 (randbewerkingen, schil,
// offset ...), anders de B-rep van bouw_voor_export. Een overgeslagen keuze is een weigering.
std::shared_ptr<Toestand> exact(std::vector<ExactOp> ops) {
    std::string bank="[{\"naam\":\"lichaam\",\"ops\":[";
    for (std::size_t i=0;i<ops.size();++i) bank+=(i?",":"")+ops[i].json();
    bank+="]}]";
    wkern::BewRecept extra;
    auto maak=wkern::zoek_recept(bank,"lichaam",&extra,nullptr);
    if (!maak) throw NietOndersteund("recept onleesbaar");
    auto t=std::make_shared<Toestand>();
    if (extra) if (auto m=wkern::bew::bouw_bewerking(extra())) {
        const double v=wkern::bew::afgerond(m->inhoud),a=wkern::bew::afgerond(m->opp);
        if (!(v>0 && a>0 && std::isfinite(v) && std::isfinite(a))) throw NietOndersteund("lege grens na bewerking");
        t->model=std::make_shared<const wkern::bew::Model>(std::move(*m));
        t->ops=std::move(ops);
        return t;
    }
    auto b=wkern::bouw_voor_export(maak());
    if (!b.genegeerd.empty()) throw NietOndersteund("keuze overgeslagen: "+b.genegeerd.front().reden);
    t->brep=std::make_shared<const wkern::BRep>(std::move(b));
    t->ops=std::move(ops);
    return t;
}

const Toestand& vol(const std::shared_ptr<const Toestand>& t,const char* wat) {
    eis(t!=nullptr,std::string(wat)+": leeg lichaam");
    return *t;
}

// Starre beweging van de schil: x -> R x + d.
struct Beweging {
    double r[3][3]={{1,0,0},{0,1,0},{0,0,1}};
    NP d;
    NP draai(NP p) const { return {r[0][0]*p.x+r[0][1]*p.y+r[0][2]*p.z,r[1][0]*p.x+r[1][1]*p.y+r[1][2]*p.z,
                                   r[2][0]*p.x+r[2][1]*p.y+r[2][2]*p.z}; }
    NP operator()(NP p) const { return draai(p)+d; }
};
Beweging rotatie(P punt,P as,double graden) {
    const double l=lengte(as);
    eis(l>0,"draaiing: as nul");
    as=as*(1/l);
    const double a=graden*wkern::pi_d/180;
    double c=wkern::wis::cos(a),s=wkern::wis::sin(a);
    // Veelvouden van 90 graden exact, zodat assen op assen blijven.
    for (double* x:{&c,&s}) if (std::abs(*x)<1e-15) *x=0; else if (std::abs(std::abs(*x)-1)<1e-15) *x=*x>0?1:-1;
    Beweging b;
    const double u[3]={as.x,as.y,as.z};
    for (int i=0;i<3;++i) for (int j=0;j<3;++j) {
        double e=(1-c)*u[i]*u[j]+(i==j?c:0);
        const int k=3-i-j;
        if (i!=j) e+=((j==(i+1)%3)?-1:1)*s*u[k];
        b.r[i][j]=e;
    }
    const NP q=np(punt);
    b.d=q-b.draai(q);
    return b;
}
nurbs::Lichaam beweeg(nurbs::Lichaam g,const Beweging& b) {
    for (auto& p:g.punten) p=b(p);
    for (auto& e:g.ribben) for (auto& p:e.kromme.p) p=b(p);
    for (auto& v:g.velden) {
        for (auto& rij:v.lap.p) for (auto& p:rij) p=b(p);
        v.c=b(v.c);
        v.n=b.draai(v.n);
        if (v.analytisch) {
            auto a=*v.analytisch;
            a.o=b(a.o); a.z=b.draai(a.z); a.x=b.draai(a.x);
            v.analytisch=std::make_shared<const nurbs::Analytisch>(a);
        }
    }
    return g;
}

// Krommen van een schets in de ruimte (zelfde bogen als rolbal::extrusie).
std::vector<nurbs::Kromme> krommen(const Schets& s) {
    const auto& kn=s.knopen;
    const std::size_t n=kn.size();
    eis(n>=2,"schets: minstens twee knopen");
    NP u=np(s.u),v=np(s.v);
    eis(wkern::vrij11::norm(u)>0 && wkern::vrij11::norm(v)>0,"schets: lege as");
    u=u/wkern::vrij11::norm(u); v=v/wkern::vrij11::norm(v);
    eis(std::abs(wkern::vrij11::dot(u,v))<1e-12,"schets: u en v niet loodrecht");
    const NP o=np(s.o);
    auto plaats=[&](double x,double y) { return o+u*x+v*y; };
    std::vector<nurbs::Kromme> uit;
    for (std::size_t i=0;i<n;++i) {
        const auto& a=kn[i];
        const auto& b=kn[(i+1)%n];
        const double dx=b.x-a.x,dy=b.y-a.y,L=wkern::wis::hypot(dx,dy);
        eis(L>0,"schets: twee gelijke knopen");
        if (a.r==0) { uit.push_back(nurbs::lijn(plaats(a.x,a.y),plaats(b.x,b.y))); continue; }
        const double r=std::abs(a.r);
        eis(L<=2*r*(1+1e-12),"schets: boog korter dan zijn koorde");
        const double h=std::sqrt(std::max(0.,r*r-L*L/4));
        const double links=(a.r>0)!=a.groot?1:-1;
        const double mx=(a.x+b.x)/2-dy/L*h*links,my=(a.y+b.y)/2+dx/L*h*links;
        const NP as=wkern::vrij11::kruis(u,v)*(a.r>0?1.:-1.);
        auto k=wkern::rolbal::boog(plaats(mx,my),as,plaats(a.x,a.y),plaats(b.x,b.y));
        k.p.front()=plaats(a.x,a.y); k.p.back()=plaats(b.x,b.y);
        uit.push_back(k);
    }
    return uit;
}

std::string schets_json(const Schets& s) {
    std::string j="[";
    for (std::size_t i=0;i<s.knopen.size();++i) {
        const auto& k=s.knopen[i];
        j+=(i?",[":"[")+getal(k.x)+","+getal(k.y);
        if (k.r!=0) j+=","+getal(k.r)+(k.groot?",\"groot\"":"");
        j+="]";
    }
    return j+"]";
}

wkern::parameters::W lees_json(const std::string& tekst) {
    wkern::parameters::Lezer l{tekst};
    return l.waarde();
}

// Een vorm in een draaiing en verschuiving (de exacte kern houdt de beweging symbolisch).
std::string geplaatst(const std::string& vorm,P as,double graden,P centrum,P verschuiving) {
    return "[\"draai\","+vorm+","+punt(as)+","+getal(graden)+","+punt(centrum)+","+punt(verschuiving)+"]";
}

Lichaam basis(const std::string& wat,const std::string& vorm) {
    ExactOp o;
    o.soort="basis";
    o.vorm=vorm;
    return Lichaam(vang(wat,[&]{ return exact({o}); }));
}

// Draai de z-as naar as: as en hoek voor "draai".
std::pair<P,double> naar_as(P as) {
    const double l=lengte(as);
    eis(l>0,"as nul");
    as=as*(1/l);
    P k=kruis({0,0,1},as);
    const double s=lengte(k);
    if (s<1e-15) return {{1,0,0},as.z>0?0.:180.};
    return {k*(1/s),wkern::wis::atan2(s,as.z)*180/wkern::pi_d};
}

Lichaam booleaans(const Lichaam& a,const Lichaam& b,const char* soort,char teken,const char* wat) {
    const auto& x=vol(a.toestand(),wat);
    const auto& y=vol(b.toestand(),wat);
    std::string reden;
    // De exacte kern: het lichaam tot dusver met een basisvorm erbij of eraf.
    const ExactOp* gereedschap=nullptr;
    const std::vector<ExactOp>* rij=nullptr;
    if (!x.ops.empty() && y.ops.size()==1) { rij=&x.ops; gereedschap=&y.ops[0]; }
    else if (teken!='-' && x.ops.size()==1 && !y.ops.empty()) { rij=&y.ops; gereedschap=&x.ops[0]; }
    if (rij) {
        auto ops=*rij;
        ExactOp o=*gereedschap;
        o.soort=soort;
        ops.push_back(o);
        try { return Lichaam(exact(std::move(ops))); }
        catch (const std::exception& e) { reden=e.what(); }
    }
    try {
        return Lichaam(vrij(wkern::lappen::booleaans(schil_van(x),schil_van(y),teken)));
    } catch (const std::exception& e) {
        throw Fout(std::string(wat)+": "+e.what()+(reden.empty()?"":" (exacte kern: "+reden+")"));
    }
}

// Omhullende doos van een ribbe; rechte ribben exact uit de eindpunten.
std::array<P,2> doos(const nurbs::Kromme& k) {
    NP lo=k.p.front(),hi=lo;
    for (auto q:bemonster(k,1e-4)) {
        lo={std::min(lo.x,q.x),std::min(lo.y,q.y),std::min(lo.z,q.z)};
        hi={std::max(hi.x,q.x),std::max(hi.y,q.y),std::max(hi.z,q.z)};
    }
    return {cp(lo),cp(hi)};
}

Lichaam randbewerking(const Lichaam& l,const std::vector<int>& ribben,double maat,bool schuin) {
    const char* wat=schuin?"afschuinen":"afronden";
    const auto& t=vol(l.toestand(),wat);
    eis(maat>0,std::string(wat)+": maat moet positief zijn");
    eis(!ribben.empty(),std::string(wat)+": geen ribben gekozen");
    const auto& g=schil_van(t);
    for (int r:ribben) eis(r>=0 && std::size_t(r)<g.ribben.size(),std::string(wat)+": onbekende ribbe "+std::to_string(r));
    std::string reden;
    if (!t.ops.empty()) {
        auto ops=t.ops;
        ExactOp o;
        o.soort=schuin?"afschuin":"afrond";
        o.maat=maat;
        for (int r:ribben) o.randen.push_back(doos(g.ribben[r].kromme));
        ops.push_back(o);
        try { return Lichaam(exact(std::move(ops))); }
        catch (const std::exception& e) { reden=e.what(); }
    }
    try {
        auto romp=via_step([&](const std::string& p){ wkern::schrijf_step(g,p); },false);
        std::vector<wkern::rolbal::Keuze> k;
        for (int r:ribben) {
            const NP m=g.ribben[r].kromme(.5);
            k.push_back({m,m,true});
        }
        romp=schuin?wkern::rolbal::afschuinen(romp,k,maat):wkern::rolbal::afronden(romp,k,maat);
        return Lichaam(vrij(wkern::rolbal::lichaam(romp)));
    } catch (const std::exception& e) {
        throw Fout(std::string(wat)+": "+e.what()+(reden.empty()?"":" (exacte kern: "+reden+")"));
    }
}

// Traagheid uit een gesloten net (divergentiestelling, tetraëders vanaf een vast punt).
void net_massa(const wkern::Net& net,double schaal,Massa& m) {
    auto p=[&](wkern::Id i) {
        const auto& q=net.monsters[i];
        return P{q[0]*schaal,q[1]*schaal,q[2]*schaal};
    };
    const P o=net.monsters.empty()?P{}:p(0);
    double V=0;
    P S;
    double s[3][3]={};
    for (auto& d:net.driehoeken) {
        const P a=p(d[0])-o,b=p(d[1])-o,c=p(d[2])-o;
        const double v=dot(a,kruis(b,c))/6;
        V+=v;
        S=S+(a+b+c)*(v/4);
        const double x[3][3]={{a.x,a.y,a.z},{b.x,b.y,b.z},{c.x,c.y,c.z}};
        for (int i=0;i<3;++i) for (int j=0;j<3;++j) {
            double som=0;
            for (int k=0;k<3;++k) for (int l=0;l<3;++l) som+=x[k][i]*x[l][j]*(k==l?2:1);
            s[i][j]+=v*som/20;
        }
    }
    if (!(V>0)) throw Fout("massa: net zonder positieve inhoud");
    const P z=S*(1/V);
    m.zwaartepunt=z+o;
    const double zz[3]={z.x,z.y,z.z};
    double c[3][3];
    for (int i=0;i<3;++i) for (int j=0;j<3;++j) c[i][j]=s[i][j]-V*zz[i]*zz[j];
    const double spoor=c[0][0]+c[1][1]+c[2][2];
    for (int i=0;i<3;++i) for (int j=0;j<3;++j) m.traagheid[i][j]=(i==j?spoor:0)-c[i][j];
}
} // namespace

std::string ExactOp::json() const {
    if (soort=="afschuin" || soort=="afrond") {
        std::string j="[\""+soort+"\",{\"soort\":\"randen\",\"lijst\":[";
        for (std::size_t i=0;i<randen.size();++i) j+=(i?",[":"[")+punt(randen[i][0])+","+punt(randen[i][1])+"]";
        return j+"]},"+getal(maat)+"]";
    }
    if (soort=="schil") {
        std::string j="[\"schil\",{\"soort\":\"vlakken\",\"punten\":[";
        for (std::size_t i=0;i<vlakpunten.size();++i) j+=(i?",":"")+punt(vlakpunten[i]);
        return j+"]},"+getal(maat)+"]";
    }
    if (soort=="offset") return "[\"offset\","+getal(maat)+"]";
    return "[\""+soort+"\","+vorm+"]";
}

const nurbs::Lichaam& schil_van(const Toestand& t) {
    if (!t.schil) {
        auto romp=vang("omzetting naar de algemene B-rep",[&]{
            return via_step([&](const std::string& p) {
                if (t.brep) wkern::schrijf_step(*t.brep,p);
                else if (t.model) wkern::bew::step(wkern::bew::Huid(*t.model),p);
                else throw Fout("leeg lichaam");
            },true);
        });
        t.schil=std::make_shared<const nurbs::Lichaam>(vang("omzetting naar de algemene B-rep",[&]{ return naar_schil(romp); }));
    }
    return *t.schil;
}

Schets Schets::rechthoek(P o,P u,P v,double b,double h) {
    Schets s{o,u,v,{}};
    s.lijn(0,0).lijn(b,0).lijn(b,h).lijn(0,h);
    return s;
}
Schets Schets::cirkel(P m,P u,P v,double r) {
    Schets s{m,u,v,{}};
    const double c=-.5,w=std::sqrt(3.)/2;
    s.boog(r,0,r).boog(r*c,r*w,r).boog(r*c,-r*w,r);
    return s;
}

const char* naam(VlakSoort s) {
    switch (s) {
    case VlakSoort::vlak: return "vlak";
    case VlakSoort::cilinder: return "cilinder";
    case VlakSoort::kegel: return "kegel";
    case VlakSoort::bol: return "bol";
    case VlakSoort::torus: return "torus";
    default: return "bspline";
    }
}

std::vector<int> Weergave::vlak_per_driehoek() const {
    std::vector<int> uit(driehoeken.size()/3,-1);
    for (auto& v:vlakken) for (std::uint32_t i=0;i<v.aantal;++i) uit[v.eerste+i]=v.id;
    return uit;
}

Lichaam::Lichaam()=default;
Lichaam::Lichaam(std::shared_ptr<const Toestand> t):t_(std::move(t)) {}

Lichaam Lichaam::blok(P h,P m) {
    eis(m.x>0 && m.y>0 && m.z>0,"blok: maten moeten positief zijn");
    return basis("blok","[\"box\","+punt(h)+","+punt(m)+"]");
}
Lichaam Lichaam::cilinder(P b,P as,double r,double h) {
    eis(r>0 && h>0,"cilinder: straal en hoogte moeten positief zijn");
    eis(lengte(as)>0,"cilinder: as nul");
    return basis("cilinder","[\"cyl\","+punt(b)+","+getal(r)+","+getal(h)+","+punt(as)+"]");
}
Lichaam Lichaam::kegel(P b,P as,double r0,double r1,double h) {
    eis(r0>=0 && r1>=0 && r0+r1>0 && h>0,"kegel: stralen niet negatief, hoogte positief");
    eis(lengte(as)>0,"kegel: as nul");
    if (r0==r1) return cilinder(b,as,r0,h);
    return basis("kegel","[\"kegel\","+punt(b)+","+getal(r0)+","+getal(r1)+","+getal(h)+","+punt(as)+"]");
}
Lichaam Lichaam::bol(P c,double r) {
    eis(r>0,"bol: straal moet positief zijn");
    return basis("bol","[\"bol\","+punt(c)+","+getal(r)+"]");
}
Lichaam Lichaam::torus(P c,P as,double R,double r) {
    eis(r>0 && R>r,"torus: 0 < buisstraal < grote straal");
    const std::string vorm="[\"torus\",[0,0,0],"+getal(R)+","+getal(r)+",0,360]";
    auto [a,graden]=naar_as(as);
    return basis("torus",geplaatst(vorm,a,graden,{0,0,0},c));
}
Lichaam Lichaam::omwenteling(const std::vector<std::array<double,2>>& profiel,P b,P as) {
    eis(profiel.size()>=3,"omwenteling: minstens drie profielpunten");
    std::string pr="[";
    for (std::size_t i=0;i<profiel.size();++i) {
        eis(profiel[i][0]>=0,"omwenteling: straal negatief");
        pr+=(i?",[":"[")+getal(profiel[i][0])+","+getal(profiel[i][1])+"]";
    }
    pr+="]";
    const std::string vorm="[\"omw\","+pr+",[0,0,0]]";
    auto [a,graden]=naar_as(as);
    return basis("omwenteling",geplaatst(vorm,a,graden,{0,0,0},b));
}
Lichaam Lichaam::extrusie(const Schets& s,double d,double lossing) {
    eis(d>0,"extrusie: diepte moet positief zijn");
    krommen(s); // dezelfde toetsen als de kern, met de reden van de schets
    const std::string j="{\"o\":"+punt(s.o)+",\"u\":"+punt(s.u)+",\"v\":"+punt(s.v)+",\"schets\":"+schets_json(s)+
                        ",\"diepte\":"+getal(d)+",\"lossing\":"+getal(lossing)+"}";
    return Lichaam(vang("extrusie",[&]{ return vrij(wkern::rolbal::extrusie(lees_json(j))); }));
}
Lichaam Lichaam::loft(const std::vector<Schets>& doorsneden) {
    eis(doorsneden.size()>=2,"loft: minstens twee doorsneden");
    return Lichaam(vang("loft",[&]{
        std::vector<std::vector<nurbs::Kromme>> k;
        for (auto& s:doorsneden) {
            k.push_back(krommen(s));
            eis(k.back().size()==k.front().size(),"loft: doorsneden met een verschillend aantal knopen");
        }
        std::vector<wkern::vrij11::Lap> laps;
        for (std::size_t i=0;i+1<k.size();++i)
            for (std::size_t j=0;j<k[i].size();++j) {
                auto a=k[i][j],b=k[i+1][j];
                eis(a.g==b.g && a.k==b.k,"loft: lijnstuk en boog op dezelfde plaats in twee doorsneden");
                laps.push_back(nurbs::regel(a,b));
            }
        return vrij(wkern::lappen::naai_lappen(laps));
    }));
}

namespace {
// De veegroute van de kern begint langs +x: draai pad en profiel daarheen en het lichaam terug.
Lichaam veeg_intern(std::vector<P> profiel,double straal,std::vector<P> pad,bool rond) {
    eis(pad.size()>=3,"veeg: pad met minstens drie knopen");
    const P d0=pad[1]-pad[0];
    eis(lengte(d0)>0,"veeg: twee gelijke padknopen");
    P as=kruis(d0,{1,0,0});
    double graden=wkern::wis::atan2(lengte(as),d0.x)*180/wkern::pi_d;
    if (lengte(as)==0) as={0,0,1};
    const bool draai=graden!=0;
    if (draai) {
        const auto heen=rotatie(pad[0],as,graden);
        for (auto* rij:{&profiel,&pad}) for (auto& q:*rij) q=cp(heen(np(q)));
    }
    std::string pr;
    if (straal>0) pr="[[\"cirkel\","+punt(profiel[0])+","+getal(straal)+"]]";
    else {
        pr="[[\"veelhoek\",[";
        for (std::size_t i=0;i<profiel.size();++i) pr+=(i?",":"")+punt(profiel[i]);
        pr+="]]]";
    }
    std::string p="[";
    for (std::size_t i=0;i<pad.size();++i) p+=(i?",":"")+punt(pad[i]);
    p+="]";
    const std::string bank="[{\"naam\":\"lichaam\",\"ops\":[[\"basis\",[\"veeg\",{\"profiel\":"+pr+
        ",\"pad\":[\"veelhoekpad\","+p+",\""+(rond?"rond":"verstek")+"\"]}]]]}]";
    Lichaam l(vang("veeg",[&]{
        wkern::VeegRecept o;
        wkern::zoek_recept(bank,"lichaam",nullptr,&o);
        if (!o) throw NietOndersteund("veegrecept onleesbaar");
        auto v=wkern::veeg::bouw(*o,true);
        const double x=wkern::bew::afgerond(v.model.inhoud);
        if (!(x>0 && std::isfinite(x))) throw NietOndersteund("lege grens na veeg");
        auto t=std::make_shared<Toestand>();
        t->model=std::make_shared<const wkern::bew::Model>(std::move(v.model));
        return t;
    }));
    if (!draai) return l;
    const auto terug=rotatie(pad[0],as,-graden);
    return Lichaam(vang("veeg",[&]{ return vrij(beweeg(schil_van(*l.toestand()),terug)); }));
}
}
Lichaam Lichaam::veeg(const std::vector<P>& profiel,const std::vector<P>& pad,bool rond) {
    eis(profiel.size()>=3,"veeg: profiel met minstens drie punten");
    return veeg_intern(profiel,0,pad,rond);
}
Lichaam Lichaam::veeg_cirkel(P m,double r,const std::vector<P>& pad,bool rond) {
    eis(r>0,"veeg: straal moet positief zijn");
    return veeg_intern({m},r,pad,rond);
}

Lichaam Lichaam::vereniging(const Lichaam& b) const { return booleaans(*this,b,"plus",'+',"vereniging"); }
Lichaam Lichaam::verschil(const Lichaam& b) const { return booleaans(*this,b,"min",'-',"verschil"); }
Lichaam Lichaam::doorsnede(const Lichaam& b) const { return booleaans(*this,b,"snij",'*',"doorsnede"); }

Lichaam Lichaam::verschoven(P d) const {
    const auto& t=vol(t_,"verschuiven");
    if (!t.ops.empty()) {
        auto ops=t.ops;
        for (auto& o:ops) {
            if (!o.vorm.empty()) o.vorm=geplaatst(o.vorm,{0,0,1},0,{0,0,0},d);
            for (auto& r:o.randen) { r[0]=r[0]+d; r[1]=r[1]+d; }
            for (auto& p:o.vlakpunten) p=p+d;
        }
        try { return Lichaam(exact(std::move(ops))); } catch (const std::exception&) {}
    }
    Beweging b;
    b.d=np(d);
    return Lichaam(vang("verschuiven",[&]{ return vrij(beweeg(schil_van(t),b)); }));
}
Lichaam Lichaam::gedraaid(P p,P as,double graden) const {
    const auto& t=vol(t_,"draaien");
    const bool vormen=std::all_of(t.ops.begin(),t.ops.end(),[](const ExactOp& o){ return !o.vorm.empty(); });
    if (!t.ops.empty() && vormen) {
        auto ops=t.ops;
        for (auto& o:ops) o.vorm=geplaatst(o.vorm,as,graden,p,{0,0,0});
        try { return Lichaam(exact(std::move(ops))); } catch (const std::exception&) {}
    }
    const auto b=rotatie(p,as,graden);
    return Lichaam(vang("draaien",[&]{ return vrij(beweeg(schil_van(t),b)); }));
}

Lichaam Lichaam::afgeschuind(const std::vector<int>& r,double d) const { return randbewerking(*this,r,d,true); }
Lichaam Lichaam::afgerond(const std::vector<int>& r,double s) const { return randbewerking(*this,r,s,false); }

Lichaam Lichaam::schil(const std::vector<int>& open,double dikte) const {
    const auto& t=vol(t_,"schil");
    eis(dikte>0,"schil: dikte moet positief zijn");
    eis(!t.ops.empty(),"schil: alleen op lichamen uit basisvormen (algemene schil op NURBS nog niet in de kern)");
    ExactOp o;
    o.soort="schil";
    o.maat=dikte;
    for (int v:open) o.vlakpunten.push_back(punt_in_vlak(v));
    auto ops=t.ops;
    ops.push_back(o);
    return Lichaam(vang("schil",[&]{ return exact(std::move(ops)); }));
}
Lichaam Lichaam::offset(double d) const {
    const auto& t=vol(t_,"offset");
    eis(d!=0,"offset: afstand nul");
    eis(!t.ops.empty(),"offset: alleen op lichamen uit basisvormen (algemene offset op NURBS nog niet in de kern)");
    ExactOp o;
    o.soort="offset";
    o.maat=d;
    auto ops=t.ops;
    ops.push_back(o);
    return Lichaam(vang("offset",[&]{ return exact(std::move(ops)); }));
}

bool Lichaam::leeg() const { return !t_; }
int Lichaam::aantal_vlakken() const { return int(schil_van(vol(t_,"vlakken")).velden.size()); }
int Lichaam::aantal_ribben() const { return int(schil_van(vol(t_,"ribben")).ribben.size()); }
VlakSoort Lichaam::vlaksoort(int f) const {
    const auto& g=schil_van(vol(t_,"vlaksoort"));
    eis(f>=0 && std::size_t(f)<g.velden.size(),"vlaksoort: onbekend vlak");
    const auto& v=g.velden[f];
    if (v.analytisch) {
        static const VlakSoort s[]={VlakSoort::vlak,VlakSoort::cilinder,VlakSoort::kegel,VlakSoort::bol,VlakSoort::torus};
        const int i=v.analytisch->soort;
        return i>=0 && i<5?s[i]:VlakSoort::bspline;
    }
    if (v.lap.gu) return VlakSoort::bspline;
    return v.straal?VlakSoort::cilinder:VlakSoort::vlak;
}
int Lichaam::ribbe_bij(P q) const {
    // Op de polylijnen van de weergave (dezelfde die de gebruiker ziet; gedeeld met de viewport).
    const auto w=weergave();
    int beste=-1;
    double d=std::numeric_limits<double>::infinity();
    for (auto& r:w.ribben) {
        auto p=[&](std::size_t j){ return P{r.punten[3*j],r.punten[3*j+1],r.punten[3*j+2]}; };
        for (std::size_t j=1;j<r.punten.size()/3;++j) {
            const P a=p(j-1),ab=p(j)-a;
            const double l=dot(ab,ab);
            const double s=l>0?std::clamp(dot(q-a,ab)/l,0.,1.):0;
            const double e=lengte(a+ab*s-q);
            if (e<d) { d=e; beste=r.id; }
        }
    }
    eis(beste>=0,"ribbe_bij: lichaam zonder ribben");
    return beste;
}
int Lichaam::vlak_bij(P q) const {
    const auto w=weergave();
    int beste=-1;
    double d=std::numeric_limits<double>::infinity();
    auto pt=[&](std::uint32_t i){ return P{w.punten[3*i],w.punten[3*i+1],w.punten[3*i+2]}; };
    for (auto& v:w.vlakken) for (std::uint32_t t=v.eerste;t<v.eerste+v.aantal;++t) {
        // Afstand tot de driehoek: projectie op het vlak als die binnen ligt, anders tot de zijden.
        const P a=pt(w.driehoeken[3*t]),b=pt(w.driehoeken[3*t+1]),c=pt(w.driehoeken[3*t+2]);
        const P n=kruis(b-a,c-a);
        const double nn=dot(n,n);
        double e=std::numeric_limits<double>::infinity();
        if (nn>0) {
            const P p=q-n*(dot(q-a,n)/nn);
            if (dot(kruis(b-a,p-a),n)>=0 && dot(kruis(c-b,p-b),n)>=0 && dot(kruis(a-c,p-c),n)>=0) e=lengte(q-p);
        }
        for (auto [x,y]:{std::pair<P,P>{a,b},{b,c},{c,a}}) {
            const P xy=y-x;
            const double l=dot(xy,xy);
            const double s=l>0?std::clamp(dot(q-x,xy)/l,0.,1.):0;
            e=std::min(e,lengte(x+xy*s-q));
        }
        if (e<d) { d=e; beste=v.id; }
    }
    eis(beste>=0,"vlak_bij: lichaam zonder vlakken");
    return beste;
}
P Lichaam::punt_in_vlak(int f) const {
    const auto w=weergave();
    for (auto& v:w.vlakken) if (v.id==f) return v.binnen;
    throw Fout("punt_in_vlak: onbekend vlak "+std::to_string(f));
}
P Lichaam::midden_van_ribbe(int r) const {
    const auto& g=schil_van(vol(t_,"midden_van_ribbe"));
    eis(r>=0 && std::size_t(r)<g.ribben.size(),"midden_van_ribbe: onbekende ribbe");
    return cp(g.ribben[r].kromme(.5));
}

Massa Lichaam::massa() const {
    const auto& t=vol(t_,"massa");
    if (t.massa) return *t.massa;
    Massa m;
    vang("massa",[&]{
        if (t.brep) {
            const auto x=wkern::meet(*t.brep);
            m.volume=x.inhoud.waarde(); m.volume_fout=x.inhoud.fout;
            m.oppervlakte=x.oppervlakte.waarde(); m.oppervlakte_fout=x.oppervlakte.fout;
            m.zwaartepunt={x.zwaartepunt[0],x.zwaartepunt[1],x.zwaartepunt[2]};
            m.traagheid=x.traagheid;
            return 0;
        }
        if (t.model) {
            m.volume=wkern::bew::afgerond(t.model->inhoud);
            m.oppervlakte=wkern::bew::afgerond(t.model->opp);
            m.volume_fout=std::nextafter(m.volume,INFINITY)-m.volume;
            m.oppervlakte_fout=std::nextafter(m.oppervlakte,INFINITY)-m.oppervlakte;
            m.exact=false;
            net_massa(wkern::bew::Huid(*t.model).net(true),1,m);
            return 0;
        }
        const auto& g=*t.schil;
        const auto b=g.meet_en_trianguleer(false);
        m.volume=b.m.v; m.oppervlakte=b.m.a; m.volume_fout=b.m.dv; m.oppervlakte_fout=b.m.da;
        m.exact=false;
        net_massa(nurbs::trianguleer(g),1e-3,m);
        return 0;
    });
    t.massa=std::make_shared<const Massa>(m);
    return m;
}

Weergave Lichaam::weergave(double koorde) const {
    const auto& t=vol(t_,"weergave");
    eis(koorde>0,"weergave: koorde moet positief zijn");
    if (t.weergave && t.koorde==koorde) return *t.weergave;
    auto w=std::make_shared<const Weergave>(vang("weergave",[&]{ return vernet(schil_van(t),koorde); }));
    t.weergave=w;
    t.koorde=koorde;
    return *w;
}

void Lichaam::schrijf_step(const std::string& pad) const {
    const auto& t=vol(t_,"STEP");
    vang("STEP",[&]{
        if (t.brep) wkern::schrijf_step(*t.brep,pad);
        else if (t.model) wkern::bew::step(wkern::bew::Huid(*t.model),pad);
        else wkern::schrijf_step(*t.schil,pad);
        return 0;
    });
}
void Lichaam::schrijf_stl(const std::string& pad) const {
    const auto& t=vol(t_,"STL");
    const double v=massa().volume;
    vang("STL",[&]{
        if (t.brep) wkern::schrijf_stl(wkern::trianguleer_stl(*t.brep),pad,v);
        else if (t.model) wkern::schrijf_stl(wkern::bew::Huid(*t.model).net(true),pad,v);
        else wkern::schrijf_stl(nurbs::trianguleer(*t.schil),pad,v);
        return 0;
    });
}
std::string Lichaam::recept() const {
    if (!t_ || t_->ops.empty()) return {};
    std::string j="[";
    for (std::size_t i=0;i<t_->ops.size();++i) j+=(i?",":"")+t_->ops[i].json();
    return j+"]";
}
std::string Lichaam::route() const {
    if (!t_) return "leeg";
    return t_->ops.empty()?(t_->model?"veeg":"nurbs"):"exact";
}

} // namespace concrete
