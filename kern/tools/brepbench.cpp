// Runner voor brep-bench: recept lezen, route kiezen, lichaam bouwen, STL/STEP schrijven en één JSON-regel.
#include "invoer.h"
#include "../src/naam.h"
#include "meetjson.h"
#include "../src/invoertoets.h"
#include "../src/snijkaart.h"
#include "../src/stl.h"
#include "../src/step.h"
#include "../src/draairand.h"
#include "../src/uitvoer9.h"
#include "../src/veeg10.h"
#include "parameters.h"
#include "../src/vrij11.h"
#include "../src/nurbs.h"
#include "../src/spline11.h"
#include "../src/nboogprisma.h"
#include "../src/pad12.h"
#include "../src/veeglichaam.h"
#include "../src/boot15.h"
#include "../src/plaatwerk.h"
#include "../src/lappen.h"
#include "../src/rolbal.h"
#include <chrono>
#include <functional>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <cstdlib>
#include <cstring>
#include <iostream>
#include <optional>
#include <string>
#include <vector>
#define WIN32_LEAN_AND_MEAN
#define NOMINMAX
#ifdef _WIN32
#include <windows.h>
#endif

namespace {
using namespace wkern;
using Klok=std::chrono::steady_clock;
using Pad=std::filesystem::path;

// Een omgevingsvariabele, als pad (Windows: via de brede API, zodat niet-ASCII-tekens kloppen).
std::optional<Pad> omgeving(const char* naam) {
#ifdef _WIN32
    const std::wstring w(naam,naam+std::strlen(naam));
    const auto n=GetEnvironmentVariableW(w.c_str(),nullptr,0);
    if (!n) return std::nullopt;
    std::wstring waarde(n,L'\0');
    waarde.resize(GetEnvironmentVariableW(w.c_str(),waarde.data(),n));
    return Pad(waarde);
#else
    if (const char* waarde=std::getenv(naam)) return std::filesystem::u8path(waarde);
    return std::nullopt;
#endif
}

Pad runner_pad() {
#ifdef _WIN32
    wchar_t pad[32768];
    const auto n=GetModuleFileNameW(nullptr,pad,32768);
    if (!n || n>=32768) throw NietOndersteund("pad van runner niet gevonden");
    return Pad(pad);
#else
    std::error_code fout;
    auto pad=std::filesystem::read_symlink("/proc/self/exe",fout);
    if (fout) throw NietOndersteund("pad van runner niet gevonden");
    return pad;
#endif
}

std::string lees(const Pad& bestand) {
    std::ifstream in(bestand,std::ios::binary);
    if (!in) throw NietOndersteund("receptbestand niet gevonden: "+bestand.u8string());
    return std::string(std::istreambuf_iterator<char>(in),{});
}

// Alleen de recepten met deze naam, als JSON-lijst: elke route leest dan een paar honderd tekens in
// plaats van de hele bank.
// Zonder treffer de bank ongewijzigd (de routes melden dan zelf dat er geen recept is).
std::string alleen_geval(const std::string& bank,const std::string& naam) {
    std::string uit="[";
    int diepte=0;
    std::size_t begin=0;
    bool treffer=false,sleutel_naam=false,verwacht_waarde=false;
    for (std::size_t i=0;i<bank.size();++i) {
        const char c=bank[i];
        if (c=='"') {
            std::size_t j=i+1;
            std::string t;
            for (;j<bank.size() && bank[j]!='"';++j) {
                if (bank[j]=='\\') { t+=bank[j]; ++j; if (j>=bank.size()) break; }
                t+=bank[j];
            }
            if (j>=bank.size()) return bank;
            if (diepte==2) {
                if (verwacht_waarde) { if (t==naam) treffer=true; verwacht_waarde=false; }
                else {
                    std::size_t k=j+1;
                    while (k<bank.size() && (bank[k]==' ' || bank[k]=='\n' || bank[k]=='\r' || bank[k]=='\t')) ++k;
                    sleutel_naam=t=="naam" && k<bank.size() && bank[k]==':';
                }
            }
            i=j;
            continue;
        }
        if (c==':' && diepte==2 && sleutel_naam) { verwacht_waarde=true; sleutel_naam=false; continue; }
        if (c=='{' || c=='[') {
            if (++diepte==2 && c=='{') { begin=i; treffer=false; }
        } else if (c=='}' || c==']') {
            if (diepte==2 && c=='}' && treffer) {
                if (uit.size()>1) uit+=',';
                uit.append(bank,begin,i+1-begin);
            }
            if (--diepte<0) return bank;
        } else if (diepte==2 && c!=' ' && c!=',' && c!='\n' && c!='\r' && c!='\t') verwacht_waarde=false;
    }
    if (diepte!=0 || uit.size()==1) return bank;
    return uit+"]";
}

// Waar de recepten staan: een map met één bestand per geval (<map>/<categorie>/<geval>.json, zie
// tools/gevallen.py) of één receptbank. WKERN_RECEPTEN wijst een van beide aan; zonder die variabele
// de map cases naast de map van de runner (zo staat hij in brep-bench), anders de bank in de werkkopie.
class Receptbron {
public:
    Receptbron() {
        const Pad naast=runner_pad().parent_path().parent_path()/"cases";  // kernels/<naam>/cases in brep-bench
        if (auto p=omgeving("WKERN_RECEPTEN"); p && !p->empty()) pad_=*p;
        else if (std::filesystem::is_directory(naast)) pad_=naast;
        else pad_=runner_pad().parent_path().parent_path().parent_path().parent_path()/"proeven/kern/varianten/brepbench.json";
        map_=std::filesystem::is_directory(pad_);
    }
    // De recepten met deze naam ("BB:<categorie>/<geval>") als JSON-lijst.
    std::string geval(const std::string& naam) {
        if (!map_) {
            if (bank_.empty()) bank_=lees(pad_);
            return alleen_geval(bank_,naam);
        }
        const auto bestand=pad_/std::filesystem::u8path(naam.substr(naam.rfind(':')+1)+".json");
        return std::filesystem::exists(bestand) ? lees(bestand) : "[]";
    }
private:
    Pad pad_;
    bool map_=false;
    std::string bank_;
};

// Eén antwoordregel voor de harness (SPEC 1.21): {"status":"ok",...,"valid":true,"seconds":t}.
class Antwoord {
public:
    Antwoord() { std::cout<<R"({"status":"ok")"; }
    template<class T> Antwoord& veld(const char* sleutel,const T& x) {
        std::cout<<",\""<<sleutel<<"\":";
        schrijf_getal(std::cout,x);
        return *this;
    }
    // Maten uit het net zelf (onbesliste gevallen), met de verfijningsverschillen.
    Antwoord& netmeting(double dv,double da) {
        std::cout<<R"(,"mesh_measurement":true,"mesh_delta":[)"<<dv<<","<<da<<"]";
        return *this;
    }
    template<class Vlakken> Antwoord& vlakken(const Vlakken& v) {
        std::cout<<R"(,"faces":{)";
        bool eerste=true;
        for (const auto& [soort,aantal]:v) {
            if (!eerste) std::cout<<",";
            eerste=false;
            std::cout<<citeer(soort)<<":"<<aantal;
        }
        std::cout<<"}";
        return *this;
    }
    Antwoord& step_fout(const std::string& reden) {
        if (!reden.empty()) std::cout<<R"(,"step_error":)"<<citeer(reden);
        return *this;
    }
    void einde(double duur) { std::cout<<R"(,"valid":true,"seconds":)"<<duur<<"}\n"; }
};

// Alleen STEP gevraagd en geschreven: het antwoord is dan enkel de tijd.
void step_klaar(double duur) { std::cout<<R"({"status":"ok","seconds":)"<<duur<<"}\n"; }

// De route schrijft geen STEP: een half geschreven bestand weg, en de reden als step_error.
std::string geen_step(const std::string& step,const std::string& reden) {
    if (step.empty()) return {};
    std::remove(step.c_str());
    return reden;
}

void druk_meting(const draairand::Meting& m, double duur, const std::string& step_fout = {}) {
    Antwoord a;
    a.veld("volume",m.inhoud).veld("area",m.oppervlakte).veld("area_error",m.oppervlakte_fout);
    if (!m.zonder_vorm)
        a.veld("centroid",m.zwaartepunt).veld("inertia",m.traagheid)
         .veld("centroid_error",m.fout_zwaartepunt).veld("inertia_error",m.fout_traagheid);
    std::vector<std::pair<const char*,std::size_t>> vlakken;
    for (auto [naam,n]:{std::pair<const char*,std::size_t>{"cone",m.vlakken_kegel},{"cylinder",m.vlakken_cilinder},
                        {"plane",m.vlakken_vlak},{"sphere",m.vlakken_bol},{"torus",m.vlakken_torus}})
        if (n) vlakken.emplace_back(naam,n);
    a.vlakken(vlakken).step_fout(step_fout).einde(duur);
}

// Omwentelingslichaam met cirkelranden: eigen exacte route in het meridiaanvlak.
bool draairand_route(const draairand::Opdracht& o, const VeegRecept& veegop,
                     const std::string& stl, const std::string& step,
                     bool met_step, const std::function<double()>& tijd) {
    std::shared_ptr<const draairand::Lichaam> l;
    try { l = draairand::bouw(o); }
    catch (const NietOndersteund&) { return false; }
    if (!l) return false;
    // Weigert de STEP-schrijver, dan is de eigen meting met het STL het antwoord (SPEC: step_error).
    // Een deelomwenteling krijgt STEP en een fijn net uit het veegmodel.
    const bool deel=veegop && veegop->soort=="boog" && veegop->eindprofiel.empty();
    std::string step_fout;
    if (met_step) {
        try {
            try { draairand::schrijf_step(*l,step); }
            catch (const NietOndersteund&) {
                if (!deel) throw;
                auto m=veeg::boogmodel(*veegop);
                bew::step(bew::Huid(m),step);
            }
            step_klaar(tijd());
            return true;
        } catch (const NietOndersteund& e) { step_fout=e.what(); std::remove(step.c_str()); }
    }
    const auto m=draairand::meet(*l);
    Net fijn;
    if (deel) {
        try { fijn=bew::Huid(veeg::boogmodel(*veegop)).net(true); }
        catch (const NietOndersteund&) {} // andere lussen blijven bij draairand
    }
    if (fijn.driehoeken.empty()) draairand::schrijf_stl(*l,stl,m.inhoud);
    else schrijf_stl(fijn,stl,m.inhoud);
    druk_meting(m,tijd(),step_fout);
    return true;
}

// Routes in gesloten vorm uit draairand (kromprisma, ellipsoïde, doos met holte, kwadriek ...):
// eigen meting en net, zonder STEP (step_reden zegt waarom).
template <class Maak>
bool vorm_route(Maak maak, const draairand::Opdracht& o, const std::string& stl, const char* step_reden,
                const std::function<double()>& tijd) {
    auto k = maak(o);
    if (!k) return false;
    const auto m=draairand::meet(*k);
    draairand::schrijf_stl(*k,stl,m.inhoud);
    druk_meting(m,tijd(),step_reden);
    return true;
}

void schrijf_model(const bew::Model& m,const Net& net,const std::string& stl,const std::string& step,
                   bool met_step,const std::function<double()>& tijd,const veeg::Recept* o=nullptr) {
    const double v=bew::afgerond(m.inhoud),a=bew::afgerond(m.opp);
    if(!(v>0 && a>0 && std::isfinite(v) && std::isfinite(a))) throw NietOndersteund("lege grens na bewerking");
    if(met_step){
        bew::step(bew::Huid(m),step);
        step_klaar(tijd());
        return;
    }
    if(net.driehoeken.empty()) schrijf_stl(bew::Huid(m).net(),stl,v);
    else schrijf_stl(net,stl,v);
    std::map<std::string,std::size_t> vlakken;
    if(o && o->soort=="schroeflijn"){
        // De schroeflijn bemonstert de mantel en de kappen rechtstreeks.
        vlakken["other"]=1;
        vlakken[o->einde=="bol"?"sphere":"plane"]=2;
    }
    for(auto& f:m.stukken){
        auto& t=f.type;
        ++vlakken[t=="dakbol"?"sphere":t=="dakcilinder"?"cylinder":
                  t=="plane"||t=="sphere"||t=="cylinder"||t=="cone"||t=="torus"?t:"other"];
    }
    Antwoord().veld("volume",v).veld("area",a).veld("area_error",std::nextafter(a,INFINITY)-a)
              .vlakken(vlakken).einde(tijd());
}

// Vrije vlakken (vrij11 en de families die zijn Bouw gebruiken): exacte maten met foutgrens.
bool vrij_route(const std::optional<vrij11::Bouw>& b,const std::string& stl,
                const std::string& step,const std::function<double()>& tijd,
                const char* reden="STEP: vrije vlakken nog niet ondersteund") {
    if (!b) return false;
    const auto melding=geen_step(step,reden);
    schrijf_stl(b->net,stl,b->m.v);
    Antwoord().veld("volume",b->m.v).veld("area",b->m.a).veld("area_error",b->m.da)
              .vlakken(b->vlakken).step_fout(melding).einde(tijd());
    return true;
}

// De route van een geval, vooraf en buiten de klok: elke bijzondere route neemt een geval alleen als zijn
// eerste bewerking haar naam draagt. Een onbekende naam (of een onleesbaar recept) laat alle routes proberen.
class Route {
    std::string eerste;
    bool bekend=false;
public:
    Route(const std::string& bank,const std::string& naam) {
        try {
            auto lijst=parameters::Lezer{bank}.waarde();
            for (const auto& g:lijst.a) {
                const auto* id=g.veld("naam");
                const auto* ops=g.veld("ops");
                if (!id || id->s!=naam || !ops || ops->a.empty() || ops->a.front().a.empty()) continue;
                eerste=ops->a.front().a.front().s;
                break;
            }
        } catch (const std::exception&) { eerste.clear(); }
        for (const char* r:{"basis","nurbs","vrij11","spline11","geveegd","boot15","pad12","plaatwerk","ontbreekt","lappen","rond"})
            bekend=bekend || eerste==r;
    }
    bool heeft(const char* r) const {return eerste==r;}
    bool neemt(const char* route) const { return !bekend || eerste==route; }
};

const char* type(const BRep& b,const Vlak& f) {
    if (!b.vrij) {
        auto k=f.drager.as;
        return k==3 || k>=5?"cylinder":"plane";
    }
    const auto& g=*b.vrij;
    if (g.polytoop) return "plane";
    Id i=f.drager.definitie;
    if (g.snijgrens) {
        switch (g.snijgrens->model.d.at(i).vorm) {
        case Vorm::box: return "plane";
        case Vorm::bol: return "sphere";
        case Vorm::cyl: return "cylinder";
        case Vorm::kegel: return "cone";
        default: return "other";
        }
    }
    switch (g.dragers.at(i).soort) {
    case algebra::Soort::vlak: return "plane";
    case algebra::Soort::cilinder: return "cylinder";
    case algebra::Soort::kegel: return "cone";
    case algebra::Soort::bol: return "sphere";
    case algebra::Soort::torus: return "torus";
    default: return "other";
    }
}
}

int hoofd(int argc,const std::vector<std::string>& argv) {
    using namespace wkern;
    if (argc==2 && argv[1]=="--version") {
        std::cout<<KERN_NAAM " 10 (brep-bench 1.22)\n";
        return 0;
    }
    std::cout<<std::setprecision(17);
    auto begin=Klok::now();
    auto tijd=[&]{return std::chrono::duration<double>(Klok::now()-begin).count();};
    try {
        if (argc!=3 && argc!=4)
            throw NietOndersteund("gebruik wkern_brepbench.exe CASE OUT.stl [OUT.step]");
        const auto naam="BB:"+argv[1];
        Receptbron recepten;
        auto bank=recepten.geval(naam);
        // Geparametriseerd geval: de getallen uit BREP_BENCH_PARAMS invullen in het recept (alleen als het
        // recept een blok "parameters" heeft; snelle tekstproef eerst).
        std::string params;
        bool met_params=false;
        if (auto p=omgeving("BREP_BENCH_PARAMS"); p && !p->empty()) {
            params=p->u8string();
            met_params=true;
        }
        {
            const auto k=bank.find("\"naam\": \""+naam+"\"");
            bool heeft=false;
            if (k!=std::string::npos) {
                const auto volgende=bank.find("\"naam\":",k+8);
                heeft=bank.substr(k,volgende==std::string::npos?std::string::npos:volgende-k).find("\"parameters\"")!=std::string::npos;
            }
            if (heeft) {
                bank=parameters::invullen(bank,naam,params,[](const std::string& r){ throw NietOndersteund(r); });
                met_params=false;
            }
        }
        BewRecept extra;
        VeegRecept veegop;
        auto maak=zoek_recept(bank,naam,&extra,&veegop);
        auto omwenteling=draairand::zoek(bank,naam);
        const Route route(bank,naam);
        auto stl=argv[2],step=argc==4?argv[3]:std::string{};
        begin=Klok::now();
        if (!maak) throw NietOndersteund("geen recept voor dit geval");
        if (met_params)
            throw NietOndersteund("alleen vaste recepten, geen parametervervanging");
        const bool met_step=argc==4;
        auto schrijf_vrij=[&](const nurbs::Lichaam& g) {
            if (omgeving("WKERN_TOETS_VLAK"))
                std::cerr<<"afwijking_mm "<<std::setprecision(17)<<g.afwijking<<'\n';
            if (met_step) {
                schrijf_step(g,step);
                step_klaar(tijd());
            } else {
                auto b=g.meet_en_trianguleer();
                schrijf_stl(b.net,stl,b.m.v);
                Antwoord().veld("volume",b.m.v).veld("area",b.m.a)
                          .vlakken(b.vlakken).einde(tijd());
            }
        };
        if (route.neemt("nurbs") && bank.find("\"nurbs\"")!=std::string::npos) {
            auto lijst=parameters::Lezer{bank}.waarde();
            if (auto* ops=parameters::route_ops(lijst,naam,"nurbs")) {
                schrijf_vrij(nurbs::maak(*ops));
                return 0;
            }
        }
        if (route.heeft("rond")) {
            auto lijst=parameters::Lezer{bank}.waarde();
            auto* ops=parameters::route_ops(lijst,naam,"rond");
            if (!ops) throw NietOndersteund("ongeldig rondrecept");
            schrijf_vrij(rolbal::bouw_route(*ops));
            return 0;
        }
        if (omwenteling) {
            auto vorm=[&](auto maak,const char* reden){
                return vorm_route(maak,*omwenteling,stl,met_step?reden:"",tijd);
            };
            const char* gesloten="STEP: vorm in gesloten vorm, nog geen schrijver";
            if (auto bp=draairand::boogprisma(*omwenteling))
                if (auto g=nurbs::boogprisma(draairand::vorm(*bp))) { schrijf_vrij(*g); return 0; }
            if (vorm(draairand::kromprisma,"STEP: kromprisma nog niet") || vorm(draairand::ellipsoide,gesloten) ||
                vorm(draairand::doos_holte,gesloten) || vorm(draairand::zadeltrommel,gesloten) ||
                vorm(draairand::villarceau,gesloten) || vorm(draairand::boogprisma,gesloten) ||
                vorm(draairand::kwadriek,"STEP: kwadriek van omwenteling nog niet") ||
                draairand_route(*omwenteling,veegop,stl,step,met_step,tijd))
                return 0;
        }
        if (veegop) {
            auto l=veeg::bouw(*veegop,met_step);
            schrijf_model(l.model,l.net,stl,step,met_step,tijd,veegop.get());
            return 0;
        }
        if (extra) if (auto model=bew::bouw_bewerking(extra())) {
            schrijf_model(*model,{},stl,step,met_step,tijd);
            return 0;
        }
        if (route.neemt("vrij11") && vrij_route(vrij11::bouw(bank,naam),stl,step,tijd)) return 0;
        if (route.neemt("spline11")) if (auto o=spline11::zoek(bank,naam)) {
            if (o->soort=="loft" || o->soort=="normaal" || o->soort=="draai_z" ||
                (o->soort=="prisma" && !o->maten.count("afronding") && !o->maten.count("afschuining"))) {
                schrijf_vrij(nurbs::maak(*o));
                return 0;
            }
            auto m=spline11::bouw(*o);
            schrijf_stl(m.net,stl,m.inhoud);
            Antwoord().veld("volume",m.inhoud).veld("area",m.oppervlakte).veld("area_error",m.fout)
                      .vlakken(std::map<std::string,std::size_t>{{"other",m.overig},{"plane",m.vlak}})
                      .step_fout(met_step?"STEP voor deze vrije vorm niet ondersteund":"").einde(tijd());
            return 0;
        }
        if (route.heeft("geveegd")) {
            auto g=lichaam::lees_json(bank);
            auto ops=g[0].veld("ops");
            if(!ops || ops->size()!=1 || (*ops)[0].size()!=2) throw NietOndersteund("ongeldig veegrecept");
            auto s=lichaam::veeg((*ops)[0][1]);
            if(met_step) {
                double fout=schrijf_step(s,step);
                if(omgeving("WKERN_VEEGTOETS")) std::cerr<<std::setprecision(12)<<fout<<" "<<s.vlakken.size()<<"\n";
                step_klaar(tijd());
            } else {
                auto m=lichaam::meet(s);
                schrijf_stl(lichaam::net(s),stl,m.volume);
                std::map<std::string,std::size_t> vlakken;
                for(auto& v:s.vlakken) ++vlakken[v.d.type=="spline"?"other":v.d.type];
                Antwoord().veld("volume",m.volume).veld("area",m.opp).vlakken(vlakken).einde(tijd());
            }
            return 0;
        }
        if (route.neemt("boot15") && bank.find("\"boot15\"")!=std::string::npos) {
            if (bank.find("\"tuimel\"")!=std::string::npos)
                throw NietOndersteund("tuimelende benchy: wacht op benchy uit algemene bewerkingen");
            auto boot=boot15::maak(bank);
            auto& b=boot.bouw;
            const auto melding=geen_step(step,"STEP voor bijgesneden vrije dragers niet ondersteund");
            schrijf_stl(b.net,stl,b.m.v);
            Antwoord().veld("volume",b.m.v).veld("area",b.m.a).veld("volume_error",b.m.dv).veld("area_error",b.m.da)
                      .veld("centroid",boot.centrum).veld("centroid_error",boot.dc)
                      .veld("inertia",boot.tensor).veld("inertia_error",boot.di)
                      .vlakken(b.vlakken).step_fout(melding).einde(tijd());
            return 0;
        }
        // Een recept dat de ontbrekende bewerking noemt: de kern weigert met die reden.
        if (route.heeft("ontbreekt")) {
            auto lijst=parameters::Lezer{bank}.waarde();
            auto* ops=parameters::route_ops(lijst,naam,"ontbreekt");
            if (!ops || ops->a[0].a.size()!=2 || ops->a[0].a[1].soort!='"') throw NietOndersteund("ongeldige weigering");
            throw NietOndersteund("ontbrekende bewerking: "+ops->a[0].a[1].s);
        }
        if (route.heeft("lappen")) {
            auto lijst=parameters::Lezer{bank}.waarde();
            auto* ops=parameters::route_ops(lijst,naam,"lappen");
            if (!ops) throw NietOndersteund("ongeldig lappenrecept");
            schrijf_vrij(lappen::bouw(*ops));
            return 0;
        }
        if (route.heeft("plaatwerk")) {
            auto lijst=parameters::Lezer{bank}.waarde();
            auto* ops=parameters::route_ops(lijst,naam,"plaatwerk");
            if (!ops || ops->a.size()!=1 || ops->a[0].a.size()!=2) throw NietOndersteund("ongeldig plaatwerkrecept");
            schrijf_model(plaatwerk::bouw(ops->a[0].a[1]),{},stl,step,met_step,tijd);
            return 0;
        }
        if (route.neemt("pad12")) if (auto b=pad12::maak_pad(bank,naam)) {
            const bool alleen_net=b->m.v==0 && b->m.a==0;
            auto m=alleen_net?pad12::netmaat(b->net):b->m;
            vrij11::eis(m.v>0 && m.a>0 && std::isfinite(m.v) && std::isfinite(m.a) &&
                        m.dv<=1e-7*m.v && m.da<=1e-7*m.a,"onvoldoende nauwkeurige padmeting");
            const auto melding=geen_step(step,"STEP voor samengestelde beweging niet ondersteund");
            schrijf_stl(b->net,stl,m.v);
            Antwoord a;
            a.veld("volume",m.v).veld("area",m.a);
            if (alleen_net) a.netmeting(b->m.dv,b->m.da);
            else a.veld("area_error",m.da);
            a.vlakken(b->vlakken).step_fout(melding).einde(tijd());
            return 0;
        }
        auto ops=maak();
        auto b=bouw_voor_export(ops);
        // Een overgeslagen rand- of vlakkeuze geeft een ander lichaam dan
        // gevraagd. Weiger dan in plaats van stil verder te gaan.
        if (!b.genegeerd.empty())
            throw NietOndersteund("keuze overgeslagen: "+b.genegeerd.front().reden);
        // SPEC 1.21. Op Windows geen SIGSTOP. De stap met STEP eindigt
        // bij de schrijver. De afzonderlijke meetroute is ook de terugval.
        std::string melding;
        if (met_step) {
            try {
                schrijf_step(b,step);
                step_klaar(tijd());
                return 0;
            } catch (const NietOndersteund& e) { melding=e.what(); }
        }
        auto resultaat=meet(b);
        std::map<std::string,std::size_t> vlakken;
        for (auto& f:b.vlakken) ++vlakken[type(b,f)];
        schrijf_stl(trianguleer_stl(b),stl,resultaat.inhoud.waarde());
        const auto duur=tijd();
        Antwoord a;
        std::cout<<",";
        meetjson(std::cout,resultaat.inhoud,resultaat);
        a.vlakken(vlakken).step_fout(melding).einde(duur);
    } catch (const std::exception& e) {
        const auto duur=tijd();
        std::cout<<R"({"status":"refused","reason":)"<<citeer(e.what())
                 <<R"(,"seconds":)"<<duur<<"}\n";
    }
    return 0;
}

#ifdef _WIN32
int wmain(int argc,wchar_t** argv) {
    std::vector<std::string> a;
    for (int i=0;i<argc;++i) a.push_back(Pad(argv[i]).u8string());
    return hoofd(argc,a);
}
#else
int main(int argc,char** argv) { return hoofd(argc,std::vector<std::string>(argv,argv+argc)); }
#endif
