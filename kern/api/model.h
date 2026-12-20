#pragma once
// Model: een bewerkbaar 3D-model als bouwboom (zie native/kern/docs/BEWERKBAAR.md).
//
//   using namespace concrete;
//   Model m = Model::lees(tekst);                 // een recept (receptformaat van de kern) met namen
//   Lichaam l = m.lichaam();                       // rekent wat nodig is
//   m.zet_variabele("H", 2000);                   // of m.zet_parameter("put", "hoogte", 2000)
//   m.duw("put/boven", 200);                      // vlak langs zijn normaal: wordt H += 200
//   m.verwijder("gat1/wand");                     // de opening weg (bewerking gat1 uit de boom)
//   int id = m.vlak("put/boven");                 // vlak-ID in m.lichaam()
//
// Het model IS het recept: een geordende lijst bewerkingen in het receptformaat van de kern
// (proeven/kern/varianten/BEWERKINGEN.md), met openbare parameters en uitdrukkingen ("=H-150",
// tools/parameters.h). Daarnaast heeft elke bewerking een naam, en bewerkingen die randen of vlakken
// kiezen, verwijzen met stabiele namen ("put/boven|put/voor") in plaats van met coördinaten. Bij elke
// berekening worden die namen opgelost op het lichaam van de vorige stap; het opgeloste recept is een
// gewoon recept dat de runner ook bouwt (recept()).
//
// Stabiele namen: een vlak heet naar de bewerking en het element dat het maakte ("put/boven",
// "gat1/wand", "prisma1/zijde3"); een vlak van een rand- of schilbewerking naar de rand of het vlak
// waaruit het ontstond ("schuin[put/boven|put/voor]"); een ribbe naar haar twee vlakken ("A|B").
// Een gesplitst vlak krijgt "#1", "#2" ..., een herhaalde ribbe "~1", "~2" .... Verwijzingen zonder
// achtervoegsel nemen alle delen.
#include "concrete.h"

#include <memory>
#include <string>
#include <utility>
#include <vector>

namespace concrete {

struct ModelParameter {
    std::string naam;   // "hoogte", "straal", "basis", "afstand", ...
    std::string soort;  // "getal", "punt", "tekst", "lijst", "keuze"
    double getal=0;     // ingevulde waarde (getal)
    P punt;             // ingevulde waarde (punt)
    std::string tekst;  // zoals opgeslagen: getal, uitdrukking ("=H/2"), as ("x"), JSON
};

struct ModelBewerking {
    std::string naam;   // "gat1"
    std::string soort;  // basis, min, plus, snij, afschuin, afrond, lossing, schil, verdik, offset,
                        // verwijder, verplaats, verschuif
    std::string vorm;   // box, cyl, kegel, bol, torus, omw, prism_x/y/z ("" bij een andere bewerking)
    bool actief=true;   // false: ["als", voorwaarde, ...] met voorwaarde 0
    std::vector<ModelParameter> parameters;
    std::vector<std::string> verwijzingen;
};

// Waar een vlak vandaan komt, en wat een duw/trek eraan zou veranderen.
struct Herkomst {
    std::string vlak;        // stabiele naam
    std::string bewerking;   // naam van de bewerking die het maakte ("" onbekend)
    std::string element;     // "boven", "wand", "zijde3", "[put/boven|put/voor]", ...
    std::string soort;       // "vorm", "rand", "hoek", "afgeleid", "verplaatst", "onbekend"
    std::string greep;       // parameter die duw verandert: "H", "gat1.straal", ... ("" = directe bewerking)
    double waarde=0;         // huidige waarde van die parameter
};

class Model {
public:
    Model();
    // Een geval {"naam", "parameters", "ops", "boom"}, een bank (eerste geval) of een kale lijst bewerkingen.
    static Model lees(const std::string& json);
    // Hetzelfde model met een eigen, lege cache (een gewone kopie deelt de cache): voor modellen die in
    // verschillende draden tegelijk rekenen (project.h).
    Model apart() const;
    std::string json() const;    // het model zelf: uitdrukkingen, namen, verwijzingen
    std::string recept() const;  // opgelost: vaste getallen en keuzes op coördinaten (runner-klaar)

    // Openbare parameters (variabelen in de uitdrukkingen).
    std::vector<std::pair<std::string,double>> variabelen() const;
    double variabele(const std::string& naam) const;
    void zet_variabele(const std::string& naam,double waarde);

    // De boom.
    // Voeg een bewerking toe (JSON in het receptformaat). Bij een rand- of vlakkeuze mag de keuze leeg zijn
    // ({"soort": "randen", "lijst": []}): de verwijzingen bepalen haar. Geeft de (unieke) naam terug.
    std::string voeg_toe(const std::string& bewerking,const std::string& naam={},
                         const std::vector<std::string>& verwijzingen={});
    void verwijder_bewerking(const std::string& naam);
    int aantal_bewerkingen() const;
    int index(const std::string& naam) const; // -1 als onbekend
    ModelBewerking bewerking(int i) const;
    ModelBewerking bewerking(const std::string& naam) const;
    // Parameter op naam ("hoogte", "basis", "basis.z", "maten.2", "profiel.3", ...). Een parameter die
    // alleen naar een variabele verwijst ("=H"), verandert de variabele. Bewerking "" = variabele.
    void zet_parameter(const std::string& bewerking,const std::string& parameter,double waarde);
    void zet_parameter(const std::string& bewerking,const std::string& parameter,P waarde);
    void zet_parameter(const std::string& bewerking,const std::string& parameter,const std::string& tekst);
    void zet_verwijzingen(const std::string& bewerking,const std::vector<std::string>& namen);

    // Het resultaat (rekent alleen wat veranderde; gooit Fout met de bewerking bij een weigering).
    Lichaam lichaam() const;
    Lichaam lichaam_na(const std::string& bewerking) const;
    const std::vector<std::string>& vlaknamen() const; // index = vlak-ID in lichaam()
    const std::vector<std::string>& ribbenamen() const;
    int vlak(const std::string& naam) const;  // -1 als onbekend; zonder achtervoegsel: het eerste deel
    int ribbe(const std::string& naam) const;
    Herkomst herkomst(const std::string& vlak) const;
    // Namen in het lichaam na een bewerking (voor verwijzingen naar tussenstanden).
    std::vector<std::string> vlaknamen_na(const std::string& bewerking) const;
    std::vector<std::string> ribbenamen_na(const std::string& bewerking) const;

    // Rechtstreekse bewerkingen op het resultaat (vlaknamen van lichaam()). Komt het vlak uit een bewerking
    // van de boom, dan wordt het een wijziging van haar parameter; anders komt er een bewerking achteraan.
    void duw(const std::string& vlak,double afstand);  // langs de buitennormaal; cilinder en bol: straal
    void verplaats(const std::string& vlak,P verschuiving);
    void draai(const std::string& vlak,P punt,P as,double graden);
    void verwijder(const std::string& vlak);            // met heling
    void zet_straal(const std::string& vlak,double straal);
    // Een maat intikken: de parameter van herkomst(vlak).greep krijgt deze waarde; zonder greep een duw.
    void zet_maat(const std::string& vlak,double waarde);
    std::string melding() const; // wat de laatste bewerking deed

    // ms_bouw: de exacte kern; ms_schil: omzetting naar de algemene B-rep; ms_net: net; ms_namen: benoemen.
    struct Meting { double ms=0; int gebouwd=0,hergebruikt=0,benoemd=0; double ms_bouw=0,ms_schil=0,ms_net=0,ms_namen=0; };
    Meting meting() const; // van de laatste berekening

    // ---- Scripten: de Python-module concrete (namen van build123d) en KernModel in GDScript bouwen hierop.
    static Model nieuw(const std::string& naam);
    // Een openbare parameter met standaardwaarde en bereik: de bewerkbare maten en grepen in Godot.
    void parameter(const std::string& naam,double waarde,double min=-1e300,double max=1e300);
    std::pair<double,double> bereik(const std::string& naam) const;
    // Vlakken en ribben van lichaam() met hun meetkunde (index = ID), voor kiezers als sort_by en group_by.
    struct VlakInfo {
        std::string naam;
        VlakSoort soort=VlakSoort::vlak;
        P midden,normaal,punt; // zwaartepunt (op een vlak vlak exact in de normaalrichting), normaal in punt
        double oppervlakte=0;
    };
    struct RibbeInfo {
        std::string naam,soort; // "lijn", "cirkel" of "kromme"
        P begin,eind,midden;    // midden: zwaartepunt van de ribbe
        double lengte=0,straal=0;
    };
    std::vector<VlakInfo> vlakken_info() const;
    std::vector<RibbeInfo> ribben_info() const;

    struct Binnen;
private:
    std::shared_ptr<Binnen> b_;
    Binnen& eigen();
};

} // namespace concrete
