#pragma once
#include "nurbs.h"
#include <functional>
#include <memory>
#include <optional>
#include <string>
#include <vector>

// Afronden met een rollende bol op een B-rep met analytische dragers en B-splines.
//
//   ["rond", {"lichaam": [bewerkingen ...]}],
//   ["afrond", {"soort": "randen", "lijst": [[laag, hoog], ...]}, straal], ...
//   ["afrond", {"soort": "punten", "lijst": [[x, y, z], ...]}, straal]   ribbe door elk punt
//   ["afschuin", keuze, afstand]                                         afschuining op gelijke afstand
// Met "stralen": [r, ...] naast "lijst" krijgt elke ribbe haar eigen straal. Waar drie afrondingen
// met verschillende straal samenkomen, gaat elk over een lengte 4 |R - r| vloeiend (C7) naar de
// grootste straal R van de hoek, die met een bol R sluit (setback-hoekstuk).
//
// Het lichaam komt uit de exacte kern. Zijn eigen STEP-uitvoer wordt als romp ingelezen:
// vlakken met een drager (vlak, cilinder, kegel, bol, torus of B-spline) en randen als
// rationale krommen (lijn, cirkel, ellips exact). Elke afronding kiest ribben op hun
// omhullende doos en volgt raaklijnketens. Per ribbe rolt een bol met de gegeven straal
// langs beide vlakken: zijn middelpunt ligt op de snijlijn van de twee offsetdragers
// (de ruggengraat), de raakpunten op de dragers zijn de contactkrommen.
//
// Het rolbalvlak is de omhullende van de bollen langs de ruggengraat. Is die een lijn, dan
// is het vlak een cilinder; een cirkel geeft een torus, een punt een bol. Anders volgt een
// rationale B-spline: kwadratisch dwars (exacte cirkelbogen tussen de contactpunten) en
// kubisch langs de ruggengraat, verfijnd tot de gemeten fout binnen de grens valt.
//
// Hoekpunten: een raaklijnketen loopt door; drie afrondingen in één hoek krijgen een
// bolhoek; een afronding die op een niet gekozen vlak uitloopt, eindigt op zijn snede
// met dat vlak. Andere hoekpunten weigert de kern met de reden.
namespace wkern::parameters { struct W; }
namespace wkern::rolbal {
using vrij11::P;
using vrij11::Lap;
using vrij11::Rij;
using nurbs::Kromme;

struct Drager {
    enum Soort { vlak, cilinder, kegel, bol, torus, spline };
    Soort soort=vlak;
    P o,z{0,0,1},x{1,0,0};
    double r=0;    // straal; kegel: straal in het vlak door o; torus: buisstraal
    double R=0;    // torus: straal van de middencirkel
    double hoek=0; // kegel: halve tophoek
    double v0=0;   // torus: de buishoek v loopt binnen (v0 - pi, v0 + pi] (de naad weg van het vlak)
    Lap lap;       // B-spline
    // Rooster van lappunten waar de voetpuntzoektocht begint: eenmaal per lap berekend, gedeeld door
    // kopieën en opnieuw gemaakt als de lap verandert.
    // p: 17 x 17 lappunten; boom en as: een k-d-boom erover voor het dichtste punt.
    // Daarbij het laatste voetpunt (q, voetpunt, normaal): de afronding vraagt het voor hetzelfde
    // middelpunt meermaals (rol, rij, raak). Het hoort bij het rooster, dus bij precies deze lap.
    struct Rooster {
        Lap lap; std::vector<P> p; std::vector<int> boom; std::vector<unsigned char> as;
        bool dicht_u=false,dicht_v=false; // gesloten lap: de randrijen u = 0 en 1 (v = 0 en 1) vallen samen
        mutable bool heeft=false;
        mutable P vq,vs,vn;
    };
    mutable std::shared_ptr<const Rooster> rooster;
    // Het rooster dat al tegen deze lap is vergeleken (een kopie erft het mee: zelfde lap). Wie de lap
    // vervangt, zet rooster en getoetst terug (alleen bij het maken van een drager).
    mutable const Rooster* getoetst=nullptr;
    // Voetpunt op de onbegrensde drager en de natuurlijke eenheidsnormaal daar.
    // De hint kiest de richting waar de projectie onbepaald is (op de as).
    P voet(P q,P& n,P hint) const;
};
struct Rand { int a,b; Kromme k; };
struct Vlak {
    Drager d;
    bool zin=true; // uitwendige normaal = natuurlijke normaal van de drager
    std::vector<std::vector<int>> lussen; // ribben vanaf 1, negatief = tegen de kromme in
};
// Raken door constructie: twee dragers die elkaar raken omdat de bewerking die ze maakte dat zo bouwde (een
// rolbalvlak en de twee vlakken waarop de bol rolt, een bolhoek en de afrondingen die erin uitlopen). In doubles is
// zo'n raking meestal niet exact (de as op c - r, met c en r exacte decimale invoer, is geen double), dus een exacte
// toets op de dragers kan haar niet bewijzen; de constructie bewijst haar wel. Het feit gaat over de twee oppervlakken
// (niet over een ribbe): het blijft waar door booleaanse bewerkingen, STEP en nieuwe indelingen heen, zolang de
// dragers dezelfde zijn (zelfde_drager, exact).
struct Raak { Drager a,b; };
struct Romp {
    std::vector<P> punten;
    std::vector<Rand> randen;
    std::vector<Vlak> vlakken;
    double afwijking=0; // grootste gemeten fout van benaderde rolbalvlakken en snijlijnen in mm
    bool delen=false;   // losse delen toegestaan (een offset die het lichaam splitst)
    std::vector<Raak> raak; // raken door constructie (zie Raak)
    double maat() const;
};
// Is a dezelfde oppervlakte als drager d (exact, geen tolerantie): een vlak met evenwijdige normaal door het punt van d,
// een cilinder met dezelfde straal en as, een bol of torus met hetzelfde middelpunt, dezelfde as en stralen. Een kegel,
// een lap of een citroen telt niet (geen feit, dus de gewone exacte toets).
bool zelfde_drager(const nurbs::Analytisch& a,const Drager& d);
// Raken de dragers a en b door constructie (een feit in r.raak, in een van beide volgorden)?
bool raken_door_constructie(const Romp& r,const nurbs::Analytisch& a,const nurbs::Analytisch& b);
// De feiten van r die in u nog ontbreken erbij (na een bewerking die u uit r maakte).
void erf_raak(Romp& u,const Romp& r);
// Een vlak als lussen van krommen; de afronding bouwt hiermee de nieuwe romp.
struct Stuk {
    Drager d;
    bool zin=true;
    std::vector<nurbs::Lus> lussen;
};
Romp lees_step(const std::string& pad,bool meerdere=false); // meerdere: ook meer dan één schil
Romp lees_step_tekst(const std::string& tekst,bool meerdere=false); // idem, de inhoud van het bestand
std::vector<Romp> delen(const Romp&);                     // samenhangende delen
Romp naai(const std::vector<Stuk>&);
std::vector<Stuk> stukken(const Romp&);
std::vector<Stuk> stukken(const Romp&,bool kleef); // kleef: eindpolen op de gedeelde hoekpunten
// Een gedeelde rand die in één vlak geknipt is (een hoekpunt van een ander vlak ligt erop), ook in de buren knippen.
void knip_gedeeld(std::vector<Stuk>&);
// Een ribbe gekozen op haar omhullende doos (laag, hoog) of, met punt, als de ribbe door laag.
// straal > 0: eigen straal voor deze ribbe (en haar raaklijnketen), anders die van de bewerking.
struct Keuze { P laag,hoog; bool punt=false; double straal=0; };
Romp afronden(const Romp&,const std::vector<Keuze>&,double straal);
// Alle ribben van een convex veelvlak met één straal: de opening (krimpen en groeien met r, rolbal_opening.cpp).
// Geen waarde als de vorm geen convex veelvlak is of als de rollende bol dezelfde vlakken maakt (dezelfde vlakken,
// ribben en hoekpunten in het gekrompen veelvlak, elk hoekpunt met drie ribben); dan met een reden als het
// gekrompen veelvlak leeg of plat is of een raking niet beslist.
std::optional<Romp> opening(const Romp&,double straal,std::string& reden);
// De snijding van de halfruimten van vlakke vlakken (drager en zin; dubbele één keer), elk a >= 0 naar binnen verschoven,
// gegroeid met b >= 0 (b = 0: het veelvlak zelf): met dezelfde exacte beslissingen als de opening (rolbal_opening.cpp).
// Geen waarde, met een reden, als de snijding leeg of plat is of een ribbe korter dan het naairaster (1e-6 x maat) heeft.
std::optional<Romp> halfruimten(const std::vector<Vlak>& vlakken,double a,double b,double maat,std::string& reden);
// Afronden met een verloop: [punt, straal] per hoekpunt van de gekozen ribben (en per knik binnen een ribbe,
// die daar gesplitst wordt); langs een rechte ribbe lineair, met doorsneden loodrecht op de ribbe.
Romp afronden(const Romp&,const std::vector<Keuze>&,const std::vector<std::pair<P,double>>& verloop);
// Afschuinen op gelijke afstand van de ribbe: de koorde van de rollende bol (vlak, kegel of geregeld
// B-splinevlak). Alle gekozen ribben met dezelfde hoek tussen hun vlakken; hoekpunten: raaklijnketen
// of loodrecht eindvlak.
Romp afschuinen(const Romp&,const std::vector<Keuze>&,double afstand);
// Kamer frezen in een vlak vlak:
//   ["kamer", {"o": punt, "u": richting, "v": richting, "schets": [knoop, ...], "diepte": d}]
// knoop: [x, y] (lijn naar de volgende), [x, y, r] (boog naar de volgende, r > 0 linksom om u x v,
// kleiner dan een halve cirkel), [x, y, r, "groot"] (idem, groter dan een halve cirkel).
// u x v is de uitwendige normaal van het gastvlak; de kamer gaat er over d tegenin.
struct Kamer {
    struct Knoop { double x=0,y=0,r=0; bool groot=false; };
    P o,u,v;
    std::vector<Knoop> schets;
    double diepte=0;
};
Romp kamer(const Romp&,const Kamer&);
// Extrusie van een vlakke schets (lijnen, bogen of een ellips) met lossing als gesloten schil,
// gereedschap voor ["plus" | "min" | "snij", ["extrusie", {...}]] na het lichaam (zie rolbal_extrusie.cpp).
// Na het lichaam ook ["plus" | "min" | "snij", {"lichaam": [bewerkingen ...]}] en ["lappen", {...}]:
// de algemene booleaanse bewerking op de nurbs-schil (lappen::booleaans), daarna weer een romp.
// etiketten: wanden van lijnen als vlak en van bogen zonder lossing als cilinder in STEP (het lichaam
// van de route; als gereedschap nog zonder, zodat bestaande uitkomsten gelijk blijven).
nurbs::Lichaam extrusie(const parameters::W&,bool etiketten=false);
nurbs::Lichaam lichaam(const Romp&);
// Idem, met vlakken (punt, eenheidsnormaal) waarin geen naad mag komen te liggen: de meridianen waarlangs een band
// of een breed vlak gedeeld wordt, komen er buiten (een vrije keuze van de kern, de vorm blijft dezelfde).
nurbs::Lichaam lichaam(const Romp&,const std::vector<std::pair<P,P>>& vermijd);
// Een gebied van een vlak verdikken langs zijn normaal (rolbal_verdik.cpp): het gereedschap (bovenvlak = offset
// van het gebied, zijwand = regelvlak langs de normaal) en in soort de bewerking ('+' verdikken, '-' verdiepen).
//   ["verdik", {"gebieden": [{"vlak": punt, "o": punt, "as": richting, "straal": r}, ...], "afstand": d}]
nurbs::Lichaam verdikking(const Romp&,const parameters::W&,char& soort);
nurbs::Lichaam bouw_route(const parameters::W& ops);
// Convex omhulsel van twee cirkels: ["rond", {"omhulsel": [cirkel, cirkel]}] (omhulsel.cpp).
Romp omhulsel(const parameters::W& cirkels);
// Omwenteling van een vlakke schets om een as over een hoek: ["omwenteling", {...}] (draaistuk.cpp).
// Een torus met negatieve grote straal is het binnenste van een spiltorus (een citroen).
Romp omwenteling(const parameters::W& w);
// Vereniging van twee lichamen die elkaar alleen in samenvallende vlakke vlakken raken (plak.cpp).
Romp plak(const Romp& lichaam,const Romp& gereedschap);

// Hulp voor alle delen: cirkelboog om de eenheidsnormaal n van a naar b (tegen de klok in),
// in gelijke rationale kwartstukken zoals nurbs::draai. Bij a == b een volle cirkel.
Kromme boog(P c,P n,P a,P b);
// Zoals boog, voor een boog uit een schets: de middelpool van een stuk als snijpunt van de raaklijnen in de
// eindpunten (bij gehele invoer exact: een kwart cirkel van (r, 0) naar (0, r) om de oorsprong krijgt (r, r), niet
// r (1 + 4e-16)), en een halve cirkel (b - c = -(a - c) exact) in twee kwarten met het midden c + n x (a - c).
Kromme schetsboog(P c,P n,P a,P b);
Kromme deelkromme(const Kromme&,double t0,double t1);
// Een deel van een ribbe: een cirkelboog opnieuw uit zijn eindpunten (boog), anders deelkromme.
Kromme deelrand(const Kromme&,double t0,double t1);
bool is_cirkelboog(const Kromme&); // rationaal kwadratisch en op één cirkel
Kromme verleng_begin(const Kromme&,P q); // langs haar eerste vak verlengd tot het punt het dichtst bij q
double dichtst(const Kromme&,P q); // parameter van het dichtstbijzijnde punt

// Kubische C2-interpolatie op gelijke knopen over [0,1] van een vectorfunctie, met het aantal
// vakken verdubbeld tot de gemeten fout tussen de knopen binnen tol valt (of nmax bereikt is).
struct Pasvorm { Rij knopen; std::vector<std::vector<double>> polen; double fout=0; int g=3; };
Pasvorm pas_kubisch(const std::function<std::vector<double>(double)>& f,
                    const std::function<double(const std::vector<double>&,const std::vector<double>&)>& afstand,
                    double tol,int n=8,int nmax=4096);
// Idem van graad p in de Grevillepunten (p oneven); weinig vakken, glad tot de (p-1)-de afgeleide.
Pasvorm pas_graad(const std::function<std::vector<double>(double)>& f,
                  const std::function<double(const std::vector<double>&,const std::vector<double>&)>& afstand,
                  double tol,int p,int n=2,int nmax=512);
// Idem per stuk tussen breukpunten in [0,1] (0 en 1 inbegrepen), aan elkaar gezet met C0-naden:
// voor een functie die alleen stuksgewijs glad is (een gids die buiten zijn ribbe verlengd is).
// Een stuk smaller dan smal begint met één vak (zijn knopen blijven dan een knoopafstand uit elkaar).
Pasvorm pas_stukken(const std::function<std::vector<double>(double)>& f,
                    const std::function<double(const std::vector<double>&,const std::vector<double>&)>& afstand,
                    double tol,int p,const std::vector<double>& breuken,double smal=0);
}
