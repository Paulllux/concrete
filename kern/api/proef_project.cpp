// Proef van het project (project.h, docs/SNELHEID.md):
//   1. draden: het stressproject (zwaar.h) met 1, 2 en 4 draden: alle uitkomsten (netten, massa's, dozen, namen,
//      botsingen, ook na wijzigingen) bit voor bit gelijk;
//   2. instanties: met en zonder instanties bit voor bit gelijk (een instantie = elk element apart gebouwd);
//   3. een instantie tegenover een kopie die op haar plaats gebouwd is (de verschuiving in het recept): zelfde
//      inhoud, oppervlakte, doos en dezelfde oordelen over raken en overlappen (met en zonder afschuiningen);
//   4. een schuine rij (30 graden, gedeeld assenstelsel): kop tegen kop is los (raken), een halve mm erin overlapt;
//   5. draden::voor: elke taak precies één keer, een fout komt terug met de kleinste index.
//   wkern_project_proef        eindigt met code 1 bij een afwijking
#include "project.h"
#include "zwaar.h"
#include "../src/draden.h"

#include <atomic>
#include <cstdint>
#include <cstdio>
#include <exception>
#include <stdexcept>
#include <string>
#include <vector>

using namespace concrete;

namespace {
int fouten=0;
void meld(bool ok,const std::string& wat) {
    std::printf("  %s %s\n",ok?"ok  ":"FOUT",wat.c_str());
    if (!ok) ++fouten;
}

struct Afdruk {
    std::uint64_t h=1469598103934665603ull;
    void bytes(const void* p,std::size_t n) {
        auto c=static_cast<const unsigned char*>(p);
        for (std::size_t i=0;i<n;++i) { h^=c[i]; h*=1099511628211ull; }
    }
    void tekst(const std::string& s) { bytes(s.data(),s.size()); bytes("\0",1); }
    template<class T> void rij(const std::vector<T>& v) { const std::uint64_t n=v.size(); bytes(&n,sizeof n); if (n) bytes(v.data(),n*sizeof(T)); }
    void getal(double x) { bytes(&x,sizeof x); }
    void punt(P p) { getal(p.x); getal(p.y); getal(p.z); }
};

void afdruk(Afdruk& a,const Project& p,const std::vector<Project::Paar>& paren) {
    for (int i=0;i<p.aantal();++i) {
        a.tekst(p.naam(i));
        const std::string f=p.fout(i);
        a.tekst(f);
        if (!f.empty()) continue;
        const Weergave& w=p.weergave(i);
        a.rij(w.punten); a.rij(w.normalen); a.rij(w.driehoeken);
        for (auto& r:w.ribben) a.rij(r.punten);
        const Massa m=p.massa(i);
        a.getal(m.volume); a.getal(m.oppervlakte); a.punt(m.zwaartepunt);
        for (auto& rij:m.traagheid) for (double x:rij) a.getal(x);
        const Doos d=p.doos(i);
        a.punt(d.laag); a.punt(d.hoog);
        for (auto& n:p.model(i).vlaknamen()) a.tekst(n);
        for (auto& n:p.model(i).ribbenamen()) a.tekst(n);
    }
    for (auto& x:paren) { a.bytes(&x.a,sizeof x.a); a.bytes(&x.b,sizeof x.b); const int o=int(x.oordeel); a.bytes(&o,sizeof o); a.tekst(x.reden); }
}

// Het stressproject, drie wijzigingen, en na elke stap de vingerafdruk.
std::uint64_t reeks(int draden,bool instanties,int n,double uniek) {
    wkern::draden::zet(draden);
    Project p;
    Project::Instelling inst;
    inst.instanties=instanties;
    p.instelling(inst);
    zwaar::Opties o;
    o.n=n;
    o.uniek=uniek;
    zwaar::maak(p,o);
    Afdruk a;
    afdruk(a,p,p.botsingen());
    p.zet_soort_parameter("koker2","vout",180);
    afdruk(a,p,p.botsingen());
    p.zet_parameter("k1","L",1500.5);
    p.zet_parameter("w2","L",2999.999);
    afdruk(a,p,p.botsingen());
    Plaatsing pl=p.plaatsing(p.index("k0"));
    pl.verschuiving.y-=0.5; // k0 schuift een halve mm weg van k1: los, nog steeds geen overlap
    p.verplaats("k0",pl);
    afdruk(a,p,p.botsingen());
    return a.h;
}

// Een koker met een verschuiving (ox, oy, oz) in het recept: de kopie die op haar plaats gebouwd wordt. Met of zonder
// vouten en afschuining (zonder: basisvorm min opening, dan beslist de exacte kern ook een overlap).
std::string koker_op_plaats(double ox,double oy,double oz,bool schuin) {
    auto g=[](double x) { char b[40]; std::snprintf(b,sizeof b,"%.3f",x); return std::string(b); };
    return "{\"naam\":\"koker\",\"parameters\":{\"B\":2000,\"H\":1500,\"wand\":200,\"L\":1000,\"vout\":150,"
           "\"ox\":"+g(ox)+",\"oy\":"+g(oy)+",\"oz\":"+g(oz)+"},\"ops\":["
           "[\"basis\",[\"box\",[\"=ox\",\"=oy\",\"=oz\"],[\"=B+2*wand\",\"=L\",\"=H+2*wand\"]]],"
           "[\"min\",[\"box\",[\"=ox+wand\",\"=oy-10\",\"=oz+wand\"],[\"=B\",\"=L+20\",\"=H\"]]]"+
           std::string(schuin?",[\"afschuin\",{\"soort\":\"randen\",\"lijst\":[]},\"=vout\"],"
                              "[\"afschuin\",{\"soort\":\"randen\",\"lijst\":[]},20]":"")+"],"
           "\"boom\":[{\"naam\":\"koker\"},{\"naam\":\"opening\"}"+
           std::string(schuin?",{\"naam\":\"vouten\",\"verwijzingen\":[\"opening/*|opening/*\"]},"
                              "{\"naam\":\"kant\",\"verwijzingen\":[\"koker/boven|koker/links\",\"koker/boven|koker/rechts\"]}":"")+"]}";
}

const char* oordeel(Project::Oordeel o) {
    return o==Project::Oordeel::los?"los":o==Project::Oordeel::overlap?"overlap":"onbeslist";
}
} // namespace

int main() {
    try {
        std::printf("1. draden (stressproject, 150 elementen, vier stappen)\n");
        const std::uint64_t een=reeks(1,true,150,0.3);
        const std::uint64_t twee=reeks(2,true,150,0.3);
        const std::uint64_t vier=reeks(4,true,150,0.3);
        meld(een==twee && een==vier,"1, 2 en 4 draden bit voor bit gelijk ("+std::to_string(een)+")");

        std::printf("2. instanties\n");
        const std::uint64_t zonder=reeks(4,false,150,0.3);
        meld(zonder==een,"met en zonder instanties bit voor bit gelijk");

        std::printf("3. instantie tegenover een kopie op haar plaats\n");
        wkern::draden::zet(4);
        // y: 0 (a), 1000 (b, kop tegen kop met a), 1999.5 (c, een halve mm in b).
        const double ys[3]={0,1000,1999.5};
        for (int schuin=1;schuin>=0;--schuin) {
            Project inst,kopie;
            inst.soort("koker",Model::lees(koker_op_plaats(0,0,0,schuin)));
            for (int i=0;i<3;++i) {
                const std::string n=std::string(1,char('a'+i));
                inst.plaats(n,"koker",{{0,ys[i],0}});
                kopie.soort(n,Model::lees(koker_op_plaats(0,ys[i],0,schuin)));
                kopie.plaats(n,n,{});
            }
            meld(inst.aantal_vormen()==1 && kopie.aantal_vormen()==3,"één vorm voor drie instanties, drie voor de kopieën");
            bool gelijk=true;
            for (int i=0;i<3;++i) {
                const Massa a=inst.massa(i),b=kopie.massa(i);
                const Doos x=inst.doos(i),y=kopie.doos(i);
                gelijk=gelijk && a.volume==b.volume && a.oppervlakte==b.oppervlakte && x.laag.x==y.laag.x && x.laag.y==y.laag.y &&
                       x.laag.z==y.laag.z && x.hoog.x==y.hoog.x && x.hoog.y==y.hoog.y && x.hoog.z==y.hoog.z &&
                       inst.doos_exact(i) && kopie.doos_exact(i);
            }
            meld(gelijk,"inhoud, oppervlakte en exacte doos bit voor bit gelijk");
            const auto pi=inst.botsingen(),pk=kopie.botsingen();
            std::string ti,tk;
            for (auto& p:pi) ti+=inst.naam(p.a)+inst.naam(p.b)+"="+oordeel(p.oordeel)+" ";
            for (auto& p:pk) tk+=kopie.naam(p.a)+kopie.naam(p.b)+"="+oordeel(p.oordeel)+" ";
            // Met afschuiningen: de kernen (ruwe vorm min de zones van de randbewerkingen) overlappen.
            meld(ti==tk && ti=="ab=los bc=overlap ",
                 std::string(schuin?"met":"zonder")+" afschuiningen, oordelen gelijk: "+ti+"/ "+tk);
        }

        std::printf("4. schuine rij (30 graden om z, gedeeld assenstelsel)\n");
        Project schuin;
        schuin.soort("koker",Model::lees(koker_op_plaats(0,0,0,false)));
        for (int i=0;i<3;++i) {
            Plaatsing p;
            p.verschuiving={5000,ys[i],0};
            p.as={0,0,1};
            p.graden=30;
            schuin.plaats(std::string(1,char('a'+i)),"koker",p);
        }
        Plaatsing los;
        los.verschuiving={0,0,0};
        schuin.plaats("recht","koker",los);
        std::string ts;
        for (auto& p:schuin.botsingen()) ts+=schuin.naam(p.a)+schuin.naam(p.b)+"="+oordeel(p.oordeel)+" ";
        // De schuine dozen in wereldassen overlappen alle drie; in het gedeelde assenstelsel liggen a en c los.
        meld(ts=="ab=los ac=los bc=overlap ","kop tegen kop los, een halve mm erin overlap: "+ts);
        meld(!schuin.doos_exact(0) && schuin.doos_exact(3),"schuine doos ruim (filter), rechte doos exact");

        std::printf("5. draden::voor\n");
        wkern::draden::zet(4);
        std::vector<std::atomic<int>> keer(1000);
        for (auto& k:keer) k=0;
        wkern::draden::voor(keer.size(),[&](std::size_t i) { ++keer[i]; });
        bool eens=true;
        for (auto& k:keer) eens=eens && k==1;
        meld(eens,"1000 taken, elk precies één keer");
        std::string gevangen;
        try {
            wkern::draden::voor(100,[&](std::size_t i) {
                if (i==37 || i==91) throw std::runtime_error("taak "+std::to_string(i));
            });
        } catch (const std::exception& e) { gevangen=e.what(); }
        meld(gevangen=="taak 37","fout met de kleinste index: "+gevangen);
    } catch (const std::exception& e) {
        std::printf("FOUT: %s\n",e.what());
        return 1;
    }
    std::printf(fouten?"%d afwijking(en)\n":"proef geslaagd\n",fouten);
    return fouten?1:0;
}
