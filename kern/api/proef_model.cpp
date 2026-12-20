// Proef van het bewerkbare model (model.h, docs/BEWERKBAAR.md):
//   1. de put als bouwboom (proeven/godot/put_model.json); tien parameters één voor één gewijzigd. Na elke
//      wijziging: elk vlak ligt waar zijn naam zegt (gesloten formules), elke verwijzing kiest de bedoelde
//      ribben, de inhoud klopt, en het resultaat is bit voor bit gelijk aan een verse bouw van het gewijzigde
//      model (nieuw model, lege cache). De hele reeks twee keer: dezelfde vingerafdrukken.
//   2. rechtstreekse bewerkingen (duw, verplaats, draai, verwijder, straal, maat) op de put en op een blok;
//   3. tijden: de hoogte van de put wijzigen (alleen opnieuw rekenen wat veranderde).
//   wkern_model_proef [put_model.json]     eindigt met code 1 bij een afwijking
#include "model.h"
#include "../tools/parameters.h"
#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <fstream>
#include <functional>
#include <map>
#include <sstream>
#include <string>
#include <vector>

using namespace concrete;

namespace {
const double pi=3.14159265358979323846;
int fouten=0;
void meld(bool ok,const std::string& wat) {
    if (!ok) { ++fouten; std::printf("  AFWIJKING: %s\n",wat.c_str()); }
}

// ---- vingerafdruk (FNV-1a) van alles wat een model oplevert
struct Afdruk {
    std::uint64_t h=1469598103934665603ull;
    void bytes(const void* p,std::size_t n) {
        auto c=static_cast<const unsigned char*>(p);
        for (std::size_t i=0;i<n;++i) { h^=c[i]; h*=1099511628211ull; }
    }
    void tekst(const std::string& s) { bytes(s.data(),s.size()); bytes("\0",1); }
    template<class T> void rij(const std::vector<T>& v) { bytes(v.data(),v.size()*sizeof(T)); }
    void getal(double x) { bytes(&x,sizeof x); }
};
std::uint64_t afdruk(const Model& m) {
    Afdruk a;
    a.tekst(m.recept());
    for (auto& n:m.vlaknamen()) a.tekst(n);
    for (auto& n:m.ribbenamen()) a.tekst(n);
    const Lichaam l=m.lichaam();
    const auto w=l.weergave(0.5);
    a.rij(w.punten); a.rij(w.normalen); a.rij(w.driehoeken);
    for (auto& r:w.ribben) a.rij(r.punten);
    const auto ma=l.massa();
    a.getal(ma.volume); a.getal(ma.oppervlakte);
    a.getal(ma.zwaartepunt.x); a.getal(ma.zwaartepunt.y); a.getal(ma.zwaartepunt.z);
    return a.h;
}

// ---- verwachte ligging van de vlakken van de put (gesloten formules)
struct Maten { double L,B,H,w,bodem,r1,z1,r2,z2,c,v; };
Maten maten(const Model& m) {
    auto x=[&](const char* n){ return m.variabele(n); };
    return {x("L"),x("B"),x("H"),x("wand"),x("bodem"),x("r1"),x("z1"),x("r2"),x("z2"),x("schuin"),x("vout")};
}
double inhoud(const Maten& m) {
    const double Li=m.L-2*m.w,Bi=m.B-2*m.w;
    return m.L*m.B*m.H-Li*Bi*(m.H-m.bodem)-pi*m.w*(m.r1*m.r1+m.r2*m.r2)
           -(m.c*m.c/2*2*(m.L+m.B)-4*m.c*m.c*m.c/3)+(m.v*m.v/2*2*(Li+Bi)-4*m.v*m.v*m.v/3);
}
struct Vlakverwacht { bool cil=false; P o,n; double r=0; };
P eenh(P p) { const double l=std::sqrt(p.x*p.x+p.y*p.y+p.z*p.z); return {p.x/l,p.y/l,p.z/l}; }
bool verwacht(const std::string& naam0,const Maten& m,Vlakverwacht& v) {
    const std::string naam=naam0.substr(0,naam0.find('#'));
    const double s=1/std::sqrt(2.);
    const std::map<std::string,Vlakverwacht> tabel={
        {"put/links",{false,{0,0,0},{-1,0,0}}},{"put/rechts",{false,{m.L,0,0},{1,0,0}}},
        {"put/voor",{false,{0,0,0},{0,-1,0}}},{"put/achter",{false,{0,m.B,0},{0,1,0}}},
        {"put/onder",{false,{0,0,0},{0,0,-1}}},{"put/boven",{false,{0,0,m.H},{0,0,1}}},
        {"binnen/links",{false,{m.w,0,0},{1,0,0}}},{"binnen/rechts",{false,{m.L-m.w,0,0},{-1,0,0}}},
        {"binnen/voor",{false,{0,m.w,0},{0,1,0}}},{"binnen/achter",{false,{0,m.B-m.w,0},{0,-1,0}}},
        {"binnen/onder",{false,{0,0,m.bodem},{0,0,1}}},
        {"gat1/wand",{true,{0,m.B/2,m.z1},{1,0,0},m.r1}},{"gat2/wand",{true,{m.L/2,0,m.z2},{0,1,0},m.r2}},
        {"schuin[put/boven|put/voor]",{false,{0,0,m.H-m.c},{0,-s,s}}},
        {"schuin[put/achter|put/boven]",{false,{0,m.B,m.H-m.c},{0,s,s}}},
        {"schuin[put/boven|put/links]",{false,{0,0,m.H-m.c},{-s,0,s}}},
        {"schuin[put/boven|put/rechts]",{false,{m.L,0,m.H-m.c},{s,0,s}}},
        {"vout[binnen/onder|binnen/voor]",{false,{0,m.w,m.bodem+m.v},{0,s,s}}},
        {"vout[binnen/achter|binnen/onder]",{false,{0,m.B-m.w,m.bodem+m.v},{0,-s,s}}},
        {"vout[binnen/links|binnen/onder]",{false,{m.w,0,m.bodem+m.v},{s,0,s}}},
        {"vout[binnen/onder|binnen/rechts]",{false,{m.L-m.w,0,m.bodem+m.v},{-s,0,s}}},
    };
    auto it=tabel.find(naam);
    if (it==tabel.end()) return false;
    v=it->second;
    return true;
}
// Elk vlak van het resultaat ligt op het oppervlak dat zijn naam belooft, met de goede buitenzin.
void toets_vlakken(const Model& m,const Maten& mt,bool zonder_gat2=false) {
    const auto& namen=m.vlaknamen();
    const auto w=m.lichaam().weergave(0.5);
    std::size_t getoetst=0,overgeslagen=0;
    for (std::size_t f=0;f<namen.size();++f) {
        Vlakverwacht v;
        if (zonder_gat2 && namen[f].rfind("gat2/",0)==0) { ++overgeslagen; continue; }
        if (!verwacht(namen[f],mt,v)) { meld(false,"vlak "+namen[f]+" heeft geen verwachte plaats"); continue; }
        const auto& q=w.vlakken[f].binnen;
        double afw;
        if (!v.cil) afw=(q.x-v.o.x)*v.n.x+(q.y-v.o.y)*v.n.y+(q.z-v.o.z)*v.n.z;
        else {
            const P d{q.x-v.o.x,q.y-v.o.y,q.z-v.o.z};
            const double t=d.x*v.n.x+d.y*v.n.y+d.z*v.n.z;
            const P r{d.x-t*v.n.x,d.y-t*v.n.y,d.z-t*v.n.z};
            afw=std::sqrt(r.x*r.x+r.y*r.y+r.z*r.z)-v.r;
        }
        // buitenzin: gemiddelde netnormaal (vlak) of radiaal (cilinder, gat: naar de as)
        double zin=0;
        for (std::uint32_t t=w.vlakken[f].eerste;t<w.vlakken[f].eerste+w.vlakken[f].aantal;++t) {
            const auto i=w.driehoeken[3*t];
            const P n{w.normalen[3*i],w.normalen[3*i+1],w.normalen[3*i+2]};
            if (!v.cil) zin+=n.x*v.n.x+n.y*v.n.y+n.z*v.n.z;
            else {
                const P p{w.punten[3*i]-v.o.x,w.punten[3*i+1]-v.o.y,w.punten[3*i+2]-v.o.z};
                const double t2=p.x*v.n.x+p.y*v.n.y+p.z*v.n.z;
                zin-=n.x*(p.x-t2*v.n.x)+n.y*(p.y-t2*v.n.y)+n.z*(p.z-t2*v.n.z);
            }
        }
        meld(std::abs(afw)<1e-6 && zin>0,"vlak "+namen[f]+" ligt niet waar zijn naam zegt (afwijking "+std::to_string(afw)+")");
        ++getoetst;
    }
    meld(getoetst+overgeslagen==namen.size() && getoetst>=15,"niet elk vlak getoetst");
}
// De opgeloste keuzes van schuin en vout: de vier bovenranden buiten en de vier bodemranden binnen.
using Doos=std::array<double,6>;
std::vector<Doos> dozen(const std::string& recept,const std::string& op_naam,const Model& m) {
    using namespace wkern::parameters;
    Lezer l{recept};
    const W r=l.waarde();
    const W* ops=r.veld("ops");
    int k=-1;
    for (int i=0,j=0;i<m.aantal_bewerkingen();++i) if (m.bewerking(i).actief) { if (m.bewerking(i).naam==op_naam) k=j; ++j; }
    std::vector<Doos> uit;
    if (!ops || k<0) return uit;
    const W* lijst=ops->a.at(k).a.at(1).veld("lijst");
    for (auto& paar:lijst->a) {
        Doos d;
        for (int i=0;i<2;++i) for (int j=0;j<3;++j) d[3*i+j]=std::stod(paar.a[i].a[j].s);
        for (int j=0;j<3;++j) if (d[j]>d[3+j]) std::swap(d[j],d[3+j]);
        uit.push_back(d);
    }
    std::sort(uit.begin(),uit.end());
    return uit;
}
void toets_keuzes(const Model& m,const Maten& t) {
    const std::string r=m.recept();
    auto vergelijk=[&](const char* op,std::vector<Doos> verwacht) {
        std::sort(verwacht.begin(),verwacht.end());
        const auto echt=dozen(r,op,m);
        bool ok=echt.size()==verwacht.size();
        for (std::size_t i=0;ok && i<echt.size();++i) for (int j=0;j<6;++j) ok=ok && std::abs(echt[i][j]-verwacht[i][j])<1e-6;
        meld(ok,std::string("keuze van ")+op+" wijst niet naar de bedoelde ribben");
    };
    if (m.index("schuin")>=0 && m.bewerking("schuin").verwijzingen.size()==4)
        vergelijk("schuin",{{0,0,t.H,t.L,0,t.H},{0,t.B,t.H,t.L,t.B,t.H},{0,0,t.H,0,t.B,t.H},{t.L,0,t.H,t.L,t.B,t.H}});
    const double a=t.w,b=t.L-t.w,c=t.B-t.w,z=t.bodem;
    vergelijk("vout",{{a,a,z,b,a,z},{a,c,z,b,c,z},{a,a,z,a,c,z},{b,a,z,b,c,z}});
}
// Het model en een verse bouw van zijn tekst geven bit voor bit hetzelfde.
std::uint64_t toets_vers(const Model& m,const char* wat) {
    const auto a=afdruk(m);
    const Model vers=Model::lees(m.json());
    const auto b=afdruk(vers);
    meld(a==b,std::string(wat)+": verschilt van een verse bouw");
    return a;
}

std::string lees_bestand(const std::string& pad) {
    std::ifstream f(pad,std::ios::binary);
    std::stringstream s;
    s<<f.rdbuf();
    return s.str();
}
double mediaan(std::vector<double> t) { std::sort(t.begin(),t.end()); return t[t.size()/2]; }

// De tien wijzigingen; geeft de vingerafdrukken.
std::vector<std::uint64_t> reeks(const std::string& tekst,bool uitvoer) {
    Model m=Model::lees(tekst);
    std::vector<std::uint64_t> afdrukken;
    struct Wijziging { const char* wat; std::function<void(Model&)> doe; };
    const std::vector<Wijziging> lijst={
        {"H = 2100 (variabele)",[](Model& x){ x.zet_variabele("H",2100); }},
        {"L = 2400 (variabele)",[](Model& x){ x.zet_variabele("L",2400); }},
        {"put.breedte = 1700 (wordt B)",[](Model& x){ x.zet_parameter("put","breedte",1700.); }},
        {"wand = 180",[](Model& x){ x.zet_variabele("wand",180); }},
        {"bodem = 200",[](Model& x){ x.zet_variabele("bodem",200); }},
        {"gat1.straal = 300 (wordt r1)",[](Model& x){ x.zet_parameter("gat1","straal",300.); }},
        {"gat1.basis.z = 1000 (wordt z1)",[](Model& x){ x.zet_parameter("gat1","basis.z",1000.); }},
        {"r2 = 150",[](Model& x){ x.zet_variabele("r2",150); }},
        {"schuin.afstand = 40",[](Model& x){ x.zet_parameter("schuin","afstand",40.); }},
        {"vout = 120",[](Model& x){ x.zet_variabele("vout",120); }},
    };
    auto toets=[&](const char* wat) {
        const Maten t=maten(m);
        toets_vlakken(m,t);
        toets_keuzes(m,t);
        const double V=m.lichaam().massa().volume,Vf=inhoud(t);
        meld(std::abs(V-Vf)<=1e-12*Vf,std::string(wat)+": inhoud "+std::to_string(V)+" formule "+std::to_string(Vf));
        afdrukken.push_back(toets_vers(m,wat));
        if (uitvoer) std::printf("  %-32s %2zu vlakken %3zu ribben  inhoud %.6f (rel %.1e)  %.1f ms (gebouwd %d, hergebruikt %d)  %016llx\n",
                                 wat,m.vlaknamen().size(),m.ribbenamen().size(),V,std::abs(V-Vf)/Vf,m.meting().ms,
                                 m.meting().gebouwd,m.meting().hergebruikt,(unsigned long long)afdrukken.back());
    };
    m.lichaam();
    toets("begin");
    for (auto& w:lijst) { w.doe(m); m.lichaam(); toets(w.wat); }
    return afdrukken;
}
} // namespace

// --toon model.json: namen, inhoud en tijd van een model (om modellen te verkennen).
int toon(const std::string& pad) {
    try {
        Model m=Model::lees(lees_bestand(pad));
        m.lichaam();
        std::printf("%zu vlakken, %zu ribben, inhoud %.9f, %.1f ms (gebouwd %d, benoemd %d)\n",m.vlaknamen().size(),
                    m.ribbenamen().size(),m.lichaam().massa().volume,m.meting().ms,m.meting().gebouwd,m.meting().benoemd);
        for (auto& n:m.vlaknamen()) std::printf("  vlak %s\n",n.c_str());
        std::printf("%s",m.recept().c_str());
    } catch (const std::exception& e) {
        std::printf("FOUT: %s\n",e.what());
        return 1;
    }
    return 0;
}

int main(int argc,char** argv) {
    if (argc>2 && std::string(argv[1])=="--toon") return toon(argv[2]);
    try {
        const std::string pad=argc>1?argv[1]:"proeven/godot/put_model.json";
        const std::string tekst=lees_bestand(pad);
        if (tekst.empty()) { std::printf("geen model in %s\n",pad.c_str()); return 1; }

        // ---- 1. bouwboom en stabiele namen
        {
            Model m=Model::lees(tekst);
            m.lichaam();
            std::printf("put: %d bewerkingen, %zu vlakken, %zu ribben, eerste berekening %.1f ms (gebouwd %d, benoemd %d)\n",
                        m.aantal_bewerkingen(),m.vlaknamen().size(),m.ribbenamen().size(),m.meting().ms,
                        m.meting().gebouwd,m.meting().benoemd);
            for (auto& n:m.vlaknamen()) std::printf("  %s\n",n.c_str());
        }
        std::printf("tien wijzigingen (vlakken, keuzes, inhoud, verse bouw):\n");
        const auto a=reeks(tekst,true);
        const auto b=reeks(tekst,false);
        meld(a==b,"twee runs geven verschillende vingerafdrukken");
        std::printf("tweede run: %s\n",a==b?"bit voor bit gelijk":"VERSCHILLEND");

        // ---- 2. rechtstreekse bewerkingen op de put
        std::printf("rechtstreekse bewerkingen:\n");
        Model m=Model::lees(tekst);
        auto stap=[&](const char* wat,std::function<void()> f,std::function<bool()> controle,bool zonder_gat2=false,
                      bool zonder_vlakken=false) {
            try {
                f();
                m.lichaam();
                const bool ok=controle();
                meld(ok,std::string(wat)+": controle");
                if (!zonder_vlakken) toets_vlakken(m,maten(m),zonder_gat2);
                toets_vers(m,wat);
                std::printf("  %-44s %-58s %s\n",wat,m.melding().c_str(),ok?"ok":"AFWIJKING");
            } catch (const std::exception& e) { meld(false,std::string(wat)+": "+e.what()); }
        };
        const double V0=inhoud(maten(m));
        auto inhoud_klopt=[&]{ return std::abs(m.lichaam().massa().volume-inhoud(maten(m)))<=1e-12*V0; };
        stap("duw put/boven 100",[&]{ m.duw("put/boven",100); },[&]{ return m.variabele("H")==1900 && inhoud_klopt(); });
        stap("duw binnen/onder -30",[&]{ m.duw("binnen/onder",-30); },[&]{ return m.variabele("bodem")==120 && inhoud_klopt(); });
        stap("straal gat1/wand 260",[&]{ m.zet_straal("gat1/wand",260); },[&]{ return m.variabele("r1")==260 && inhoud_klopt(); });
        stap("verplaats gat2/wand (0,0,-100)",[&]{ m.verplaats("gat2/wand",{0,0,-100}); },[&]{ return m.variabele("z2")==800 && inhoud_klopt(); });
        stap("duw schuin[put/boven|put/voor] 2",[&]{ m.duw("schuin[put/boven|put/voor]",2); },
             [&]{ return m.variabele("schuin")==std::nearbyint((30-2*std::sqrt(2.))*1000)/1000 && inhoud_klopt(); });
        stap("greep en maat put/boven = 2500",[&]{ meld(m.herkomst("put/boven").greep=="H","greep van put/boven is niet H");
                                                   m.zet_maat("put/boven",2500); },
             [&]{ return m.variabele("H")==2500 && inhoud_klopt(); });
        // binnen/rechts hangt van L en wand af: de uitdrukking krijgt -20 (de koppeling met L en wand blijft).
        stap("duw binnen/rechts 20 (uitdrukking)",[&]{ m.duw("binnen/rechts",20); },[&]{
            const auto b2=m.bewerking("binnen");
            const auto w=m.lichaam().weergave(0.5);
            const double x=w.vlakken[m.vlak("binnen/rechts")].binnen.x;
            return b2.parameters[1].tekst.find("-20")!=std::string::npos &&
                   std::abs(x-(m.variabele("L")-m.variabele("wand")-20))<1e-6; },false,true);
        stap("duw binnen/rechts -20 (terug)",[&]{ m.duw("binnen/rechts",-20); },[&]{ return inhoud_klopt(); });
        stap("verwijder schuin[put/boven|put/links]",[&]{ m.verwijder("schuin[put/boven|put/links]"); },
             [&]{ return m.bewerking("schuin").verwijzingen.size()==3 && m.vlak("schuin[put/boven|put/links]")<0; });
        // Om een as evenwijdig aan het gat, 300 mm ernaast: het gat schuift naar (L/2 - 300, z2 - 300).
        const double L0=m.variabele("L"),z20=m.variabele("z2");
        stap("draai gat2/wand 90 graden om y (evenwijdig)",[&]{ m.draai("gat2/wand",{L0/2-300,0,z20},{0,1,0},90); },
             [&]{ const auto w=m.lichaam().weergave(0.5);
                  const auto q=w.vlakken[m.vlak("gat2/wand")].binnen;
                  const double dx=q.x-(L0/2-300),dz=q.z-(z20-300);
                  return std::abs(std::sqrt(dx*dx+dz*dz)-m.variabele("r2"))<1e-6; },true);
        stap("verwijder gat1/wand (bewerking gat1 weg)",[&]{ m.verwijder("gat1/wand"); },
             [&]{ return m.index("gat1")<0 && m.vlak("gat1/wand")<0; },true);

        // ---- 2b. directe bewerkingen (geen parameter in de boom)
        {
            Model blok=Model::lees(R"({"naam":"blok","ops":[["basis",["box",[0,0,0],[100,60,40]]]]})");
            try {
                blok.draai("blok1/rechts",{100,0,0},{0,1,0},5);
                const double V=blok.lichaam().massa().volume,Vf=100*60*40+0.5*40*40*std::tan(5*pi/180)*60;
                const bool ok=std::abs(V-Vf)<1e-9*Vf && blok.vlak("blok1/rechts")>=0;
                meld(ok,"blok: draai rechts (lossing)");
                toets_vers(blok,"blok draai");
                std::printf("  %-44s %-58s %s\n","blok: draai blok1/rechts 5 graden",blok.melding().c_str(),ok?"ok":"AFWIJKING");
            } catch (const std::exception& e) { meld(false,std::string("blok draai: ")+e.what()); }
            Model rond=Model::lees(R"({"naam":"rond","ops":[["basis",["box",[0,0,0],[20,10,6]]],
                ["afrond",{"soort":"randen","lijst":[[[0,0,6],[20,0,6]]]},1]]})");
            try {
                const auto n=rond.vlaknamen();
                const bool naam=std::find(n.begin(),n.end(),"afronding1[blok1/boven|blok1/voor]")!=n.end();
                meld(naam,"afronding op coördinaten krijgt geen naam uit haar ribbe");
                rond.verwijder("afronding1[blok1/boven|blok1/voor]");
                const double V=rond.lichaam().massa().volume;
                const bool ok=naam && std::abs(V-1200)<1e-9 && rond.melding().find("direct")!=std::string::npos;
                meld(ok,"rond: verwijder afronding (direct)");
                toets_vers(rond,"rond verwijder");
                std::printf("  %-44s %-58s %s\n","recept zonder namen: verwijder afronding",rond.melding().c_str(),ok?"ok":"AFWIJKING");
            } catch (const std::exception& e) { meld(false,std::string("rond verwijder: ")+e.what()); }
            Model kaal=Model::lees(R"({"naam":"kaal","ops":[["basis",["box",[0,0,0],[100,60,40]]]]})");
            try {
                kaal.verwijder("blok1/boven");
                kaal.lichaam();
                meld(false,"verwijder blok1/boven van een kaal blok had geweigerd moeten worden");
            } catch (const Fout& e) {
                std::printf("  %-44s geweigerd: %s\n","kaal blok: verwijder blok1/boven",e.what());
            }
        }

        // ---- 3. tijden: hoogte wijzigen (alleen opnieuw rekenen wat veranderde)
        {
            Model t=Model::lees(tekst);
            t.lichaam();
            std::vector<double> reken,met_net,schuin,vout;
            for (int i=1;i<=21;++i) {
                const auto a0=std::chrono::steady_clock::now();
                t.zet_variabele("H",1800+i);
                t.lichaam();
                t.vlaknamen();
                const auto a1=std::chrono::steady_clock::now();
                t.lichaam().weergave(0.5);
                const auto a2=std::chrono::steady_clock::now();
                reken.push_back(std::chrono::duration<double,std::milli>(a1-a0).count());
                met_net.push_back(std::chrono::duration<double,std::milli>(a2-a0).count());
            }
            const auto mt=t.meting();
            for (int i=1;i<=21;++i) {
                const auto a0=std::chrono::steady_clock::now();
                t.zet_variabele("schuin",30+i*0.5);
                t.lichaam().weergave(0.5);
                schuin.push_back(std::chrono::duration<double,std::milli>(std::chrono::steady_clock::now()-a0).count());
            }
            const auto ms=t.meting();
            for (int i=1;i<=21;++i) {
                const auto a0=std::chrono::steady_clock::now();
                t.zet_variabele("vout",100+i);
                t.lichaam().weergave(0.5);
                vout.push_back(std::chrono::duration<double,std::milli>(std::chrono::steady_clock::now()-a0).count());
            }
            const auto mv=t.meting();
            std::printf("tijden (mediaan van 21, ms):\n");
            std::printf("  hoogte H:   rekenen en benoemen %.1f, met net %.1f   (gebouwd %d, hergebruikt %d, benoemd %d)\n",
                        mediaan(reken),mediaan(met_net),mt.gebouwd,mt.hergebruikt,mt.benoemd);
            std::printf("  schuin:     met net %.1f   (gebouwd %d, hergebruikt %d)\n",mediaan(schuin),ms.gebouwd,ms.hergebruikt);
            std::printf("  vout:       met net %.1f   (gebouwd %d, hergebruikt %d)\n",mediaan(vout),mv.gebouwd,mv.hergebruikt);
            meld(mediaan(met_net)<30,"hoogte wijzigen duurt 30 ms of meer");
        }
    } catch (const std::exception& e) {
        std::printf("FOUT: %s\n",e.what());
        return 1;
    }
    std::printf("%s\n",fouten?"AFWIJKINGEN":"alles in orde");
    return fouten?1:0;
}
