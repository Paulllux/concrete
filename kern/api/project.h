#pragma once
// Project: veel elementen (bewerkbare modellen) op hun plaats, en snel (zie docs/SNELHEID.md).
//
//   using namespace concrete;
//   Project p;
//   p.soort("koker", Model::lees(tekst));                  // een soort: een model met parameters
//   p.plaats("k1", "koker", {{0, 0, 0}});                  // een element: soort + plaatsing
//   p.plaats("k2", "koker", {{0, 1000, 0}});
//   p.zet_parameter("k2", "L", 1200);                      // eigen waarde voor één element
//   p.zet_soort_parameter("koker", "B", 2200);             // alle elementen van de soort volgen
//   p.bereken();                                           // alleen wat veranderde, verdeeld over de draden
//   const Weergave& w = p.weergave(p.index("k1"));         // net in het eigen assenstelsel van het element
//   auto paren = p.botsingen();                            // overlappen (exact), via de ruimtelijke index
//
// Drie technieken, alle drie zonder enige tolerantie:
//   - Instanties: elementen met dezelfde soort en dezelfde parameters worden één keer gebouwd, benoemd en genet;
//     elk element is dat lichaam met een starre plaatsing. Een wijziging van de soort gaat naar alle elementen.
//   - Draden (src/draden.h): de lichamen, de netten en de paren van botsingen() worden over de draden verdeeld
//     met een vaste toewijzing; elke uitkomst is bit voor bit dezelfde bij elk aantal draden.
//   - Ruimtelijke index: een boom van omhullende dozen over alle elementen. Elementen waarvan de dozen elkaar niet
//     raken, worden nooit vergeleken; raak() test alleen de elementen waarvan de doos op de straal ligt.
//
// Plaatsing: wereld = draaiing(x + verschuiving). De verschuiving ligt op het µm-rooster, de draaiing (om de
// oorsprong) blijft symbolisch zoals bij Lichaam::gedraaid. Elementen met dezelfde draaiing (een rij kokers langs
// een schuine as) staan in hun gedeelde assenstelsel op een verschuiving op het rooster van elkaar: daar wordt
// hun onderlinge ligging exact beslist, net als voor elementen die elk apart op hun plaats gebouwd zouden zijn.
// Kwartslagen om een as (0, 90, 180, 270 graden om x, y of z) zijn exact en vergelijkbaar met alles wat recht staat.
#include "model.h"

#include <cstdint>
#include <memory>
#include <string>
#include <vector>

namespace concrete {

struct Plaatsing {
    P verschuiving;  // mm, in het assenstelsel van de draaiing (vóór de draaiing)
    P as{0,0,1};     // draaias door de oorsprong
    double graden=0; // 0: geen draaiing
};

class Project {
public:
    struct Instelling {
        bool instanties=true; // false: elk element zijn eigen bouw (ter vergelijking)
        bool index=true;      // false: botsingen() toetst alle paren dozen (ter vergelijking)
        double koorde=0.5;    // net van de weergave, mm
    };
    enum class Oordeel { los, overlap, onbeslist };
    // Een paar elementen waarvan de dozen elkaar raken of overlappen. los: de binnenkanten overlappen niet
    // (elkaar raken mag); overlap: wel; onbeslist: niet exact te beslissen, reden zegt waarom.
    struct Paar { int a=-1,b=-1; Oordeel oordeel=Oordeel::onbeslist; std::string reden; };
    struct Treffer { int element=-1,vlak=-1; P punt; double afstand=0; };
    struct Meting {
        int elementen=0,vormen=0,gebouwd=0,draden=1;
        double ms=0,ms_sleutels=0,ms_bouw=0,ms_net=0,ms_dozen=0,ms_index=0;
        Model::Meting model; // som over de gebouwde vormen (tijden per stap, opgeteld over de draden)
        // botsingen()
        long long paren=0;   // n(n-1)/2
        long long dozentoetsen=0;
        int kandidaten=0,uniek=0,exact=0,los=0,overlap=0,onbeslist=0;
        double ms_botsing=0;
    };

    Project();
    Project(const Project&)=delete;
    Project& operator=(const Project&)=delete;
    Project(Project&&)=default;
    Project& operator=(Project&&)=default;

    void instelling(const Instelling&);
    Instelling instelling() const;

    // Soorten. Een nieuwe versie van een soort geldt meteen voor al haar elementen.
    void soort(const std::string& naam,const Model& model);
    const Model& soort(const std::string& naam) const;
    std::vector<std::string> soorten() const;
    void zet_soort_parameter(const std::string& soort,const std::string& variabele,double waarde);

    // Elementen.
    void plaats(const std::string& element,const std::string& soort,const Plaatsing& p={});
    void verplaats(const std::string& element,const Plaatsing& p);
    void zet_parameter(const std::string& element,const std::string& variabele,double waarde);
    void verwijder(const std::string& element);
    int aantal() const;
    int index(const std::string& element) const; // -1 als onbekend
    std::string naam(int element) const;
    std::string soort_van(int element) const;
    Plaatsing plaatsing(int element) const;

    // Rekent wat veranderde. Een weigering van de kern blijft bij het element (fout()), de rest rekent door.
    void bereken() const;
    std::string fout(int element) const;   // "" als het element gebouwd is
    const Model& model(int element) const; // het ingevulde model (gedeeld door de instanties)
    Lichaam lichaam(int element) const;    // in het eigen assenstelsel
    const Weergave& weergave(int element) const; // in het eigen assenstelsel, koorde uit de instelling
    // Het gedeelde lichaam van het element: hetzelfde nummer = hetzelfde lichaam en net. Een nieuw nummer na elke
    // nieuwe bouw (nooit hergebruikt), zodat een cache van netten weet wat er veranderde.
    std::uint64_t vorm(int element) const;
    int aantal_vormen() const;
    Massa massa(int element) const; // in wereldassen
    Doos doos(int element) const;   // omhullende doos in wereldassen (bevat het lichaam zeker)
    bool doos_exact(int element) const; // exact uit het recept (op het µm-rooster) of ruim afgerond

    // Vragen over het hele project.
    std::vector<Paar> botsingen() const;
    Treffer raak(P oorsprong,P richting) const; // dichtste vlak langs de straal (t > 0), via het net
    Meting meting() const;

    struct Binnen;
private:
    std::shared_ptr<Binnen> b_;
};

} // namespace concrete
