#pragma once
// Concrete: de C++-API op de kern. Lichamen als waardeobjecten, bewerkingen als functies.
//
//   using namespace concrete;
//   Lichaam put = Lichaam::blok({0,0,0},{2000,1500,1800})
//               - Lichaam::blok({150,150,150},{1700,1200,1700})
//               - Lichaam::cilinder({-10,750,900},{1,0,0},250,200);
//   put = put.afgeschuind({put.ribbe_bij({1000,0,1800})}, 30);
//   Massa m = put.massa();
//   Weergave w = put.weergave(0.5);   // net per vlak voor de viewport
//   put.schrijf_step("put.step");
//
// Maten in mm, hoeken in graden. Een lichaam is onveranderlijk: elke bewerking geeft een nieuw
// lichaam terug; kopiëren is goedkoop (gedeelde toestand). Een bewerking die de kern niet eerlijk
// kan, gooit concrete::Fout met de reden; er komt nooit stil een ander lichaam uit.
//
// Achter de schermen: zolang een lichaam uit basisvormen, booleans en rand­bewerkingen bestaat, houdt
// het zijn recept voor de exacte kern bij (gehele µm, exacte maten); vrije vormen (extrusie van een
// schets, loft, veeg) en wat de exacte kern weigert, gaan naar de algemene B-rep met NURBS-vlakken
// (booleans, afronden met de rollende bol). Zie native/kern/docs/API.md.
#include <array>
#include <cstdint>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>

namespace concrete {

struct P {
    double x=0,y=0,z=0;
};

struct Fout : std::runtime_error {
    using std::runtime_error::runtime_error;
};

// Een gesloten vlakke schets in het vlak door o met assen u en v (loodrecht). De knopen lopen tegen de
// klok in om u x v. Elke knoop begint het stuk naar de volgende knoop (de laatste sluit op de eerste):
// een lijn, of een cirkelboog met straal |r| (r > 0 linksom, kleiner dan een halve cirkel tenzij groot).
struct Schets {
    struct Knoop { double x=0,y=0,r=0; bool groot=false; };
    P o{0,0,0},u{1,0,0},v{0,1,0};
    std::vector<Knoop> knopen;
    Schets& lijn(double x,double y) { knopen.push_back({x,y}); return *this; }
    Schets& boog(double x,double y,double r,bool groot=false) { knopen.push_back({x,y,r,groot}); return *this; }
    static Schets rechthoek(P o,P u,P v,double breedte,double hoogte);
    static Schets cirkel(P middelpunt,P u,P v,double straal);
};

enum class VlakSoort { vlak, cilinder, kegel, bol, torus, bspline };
const char* naam(VlakSoort);

struct Massa {
    double volume=0,oppervlakte=0;           // mm³, mm²
    double volume_fout=0,oppervlakte_fout=0; // absolute foutgrens
    P zwaartepunt;                           // mm
    std::array<std::array<double,3>,3> traagheid{}; // centraal, dichtheid 1, mm^5
    bool exact=true; // false: zwaartepunt en traagheid uit het fijne net (vrije vormen)
};

// Net voor de viewport. Per vlak eigen hoekpunten (normalen per vlak), driehoeken per vlak aaneen.
struct Weergave {
    std::vector<float> punten;          // x,y,z per hoekpunt, mm
    std::vector<float> normalen;        // x,y,z per hoekpunt, eenheid, naar buiten
    std::vector<std::uint32_t> driehoeken; // drie hoekpunten per driehoek, tegen de klok in van buiten
    // Driehoeken [eerste, eerste+aantal); binnen: een punt op het vlak, weg van de randen.
    struct Vlak { int id; VlakSoort soort; std::uint32_t eerste,aantal; P binnen; };
    std::vector<Vlak> vlakken;
    struct Ribbe { int id; int vlak_a,vlak_b; std::vector<float> punten; }; // polylijn x,y,z
    std::vector<Ribbe> ribben;
    std::vector<int> vlak_per_driehoek() const;
};

struct Toestand;

class Lichaam {
public:
    Lichaam(); // leeg
    // Basisvormen. as: richting (hoeft geen eenheid te zijn).
    static Lichaam blok(P hoek,P maten);
    static Lichaam cilinder(P basis,P as,double straal,double hoogte);
    static Lichaam kegel(P basis,P as,double straal_onder,double straal_boven,double hoogte);
    static Lichaam bol(P centrum,double straal);
    static Lichaam torus(P centrum,P as,double grote_straal,double buisstraal);
    // Schets over diepte langs -(u x v), met lossing in graden (positief: wanden naar buiten).
    static Lichaam extrusie(const Schets&,double diepte,double lossing=0);
    // Veelhoek (straal, hoogte) om de as door basis, volle omwenteling.
    static Lichaam omwenteling(const std::vector<std::array<double,2>>& profiel,P basis,P as);
    // Profiel (gesloten veelhoek in 3D, of cirkel: middelpunt + straal) langs een veelhoekpad
    // (minstens drie knopen), met verstekhoeken of ronde hoeken.
    static Lichaam veeg(const std::vector<P>& profiel,const std::vector<P>& pad,bool ronde_hoeken=false);
    static Lichaam veeg_cirkel(P middelpunt,double straal,const std::vector<P>& pad,bool ronde_hoeken=false);
    // Regelvlakken tussen opeenvolgende doorsneden met evenveel knopen (lijnstukken en bogen paarsgewijs).
    static Lichaam loft(const std::vector<Schets>& doorsneden);

    Lichaam vereniging(const Lichaam&) const;
    Lichaam verschil(const Lichaam&) const;
    Lichaam doorsnede(const Lichaam&) const;
    Lichaam operator+(const Lichaam& b) const { return vereniging(b); }
    Lichaam operator-(const Lichaam& b) const { return verschil(b); }
    Lichaam operator*(const Lichaam& b) const { return doorsnede(b); }
    Lichaam verschoven(P d) const;
    Lichaam gedraaid(P punt,P as,double graden) const;

    // Randbewerkingen op ribben (ID's uit weergave() of ribbe_bij()).
    Lichaam afgeschuind(const std::vector<int>& ribben,double afstand) const;
    Lichaam afgerond(const std::vector<int>& ribben,double straal) const;
    // Hol maken met wanddikte; de gekozen vlakken worden openingen. Offset: d > 0 groeit.
    Lichaam schil(const std::vector<int>& open_vlakken,double dikte) const;
    Lichaam offset(double afstand) const;

    bool leeg() const;
    int aantal_vlakken() const;
    int aantal_ribben() const;
    VlakSoort vlaksoort(int vlak) const;
    int ribbe_bij(P punt) const; // dichtste ribbe
    int vlak_bij(P punt) const;  // dichtste vlak
    P punt_in_vlak(int vlak) const;
    P midden_van_ribbe(int ribbe) const;

    Massa massa() const; // het lege lichaam: alles 0
    // koorde: grootste afstand tussen net en vlak in mm.
    Weergave weergave(double koorde=0.5) const;
    void schrijf_step(const std::string& pad) const;
    void schrijf_stl(const std::string& pad) const;
    std::string recept() const; // recept van de exacte kern (JSON), leeg voor een vrije vorm
    std::string route() const;  // "exact" of "nurbs"

    explicit Lichaam(std::shared_ptr<const Toestand>);
    const std::shared_ptr<const Toestand>& toestand() const { return t_; }
private:
    std::shared_ptr<const Toestand> t_;
};

// =====================================================================================================
// Allplan-pariteit: de 3D-bewerkingen van Allplan (NemAll_Python_Geometry: BRep3D, Polyhedron3D en de
// vrije functies) op deze kern. Overzicht met de Allplan-naam en de stand per bewerking:
// docs/ALLPLAN_API.md. Bron: api/concrete_pariteit.cpp, api/concrete_vragen.cpp, api/concrete_veelvlak.cpp.
// =====================================================================================================

// Kromme in de ruimte: ingeklemde rationale B-spline op [0, 1]. Lijn, polylijn en cirkelboog exact.
struct Kromme {
    int graad=1;
    std::vector<double> knopen;    // volledige rij (graad+1 maal 0 ... graad+1 maal 1); leeg: gelijke vakken
    std::vector<P> polen;
    std::vector<double> gewichten; // leeg: alle 1
    static Kromme lijn(P a,P b);
    // Cirkelboog om middelpunt m in het vlak loodrecht op as, vanaf begin over graden (tegen de klok in om as).
    static Kromme boog(P m,P as,P begin,double graden);
    static Kromme spline(int graad,std::vector<P> polen,std::vector<double> knopen={},std::vector<double> gewichten={});
    P punt(double t) const;
    P begin() const { return polen.front(); }
    P einde() const { return polen.back(); }
};
// Aaneengesloten krommen (Allplan Path3D, Polyline3D, Polygon3D); gesloten als het einde het begin is.
using Pad=std::vector<Kromme>;
Pad polylijn(const std::vector<P>& punten,bool gesloten=false);
Pad als_pad(const Schets&);

// ---------------------------------------------------------------- bouwen
// CreateFrustumOfPyramid: rechthoek lengte x breedte in het vlak (o, u, v), bovenvlak op hoogte langs
// u x v, aan elke zijde inspringing naar binnen.
Lichaam piramidestomp(P o,P u,P v,double lengte,double breedte,double hoogte,double inspringing);
// CreateRevolvedBRep3D: schets om de as door o over graden (0 < graden <= 360).
Lichaam omwenteling(const Schets& profiel,P o,P as,double graden);
// CreateLoftedBRep3D met binnenprofielen: de loft van de buitenprofielen min die van de binnenprofielen.
Lichaam loft(const std::vector<Schets>& buiten,const std::vector<Schets>& binnen);
// Idem met de doorsneden als gesloten paden in de ruimte (Allplan geeft Polyline3D): de punten gaan exact
// de kern in, zonder de omweg over een schetsvlak (o + u x + v y rondt af: een doorsnede in x = -120 kwam
// op -119,99999999999999 te liggen en viel dan niet meer samen met een vlak in x = -120).
Lichaam loft(const std::vector<Pad>& buiten,const std::vector<Pad>& binnen);
// CreatePlanarBRep3D: een vlak vlak binnen een gesloten pad, met gaten: een open vlakkenlichaam.
Lichaam vlakstuk(const Pad& rand,const std::vector<Pad>& gaten={});
// CreatePatchBRep3D: per gesloten pad een lap. Vlak pad: vlak vlak; anders een Coons-lap uit vier (of
// drie) randen van veeltermkrommen. Open vlakkenlichamen.
std::vector<Lichaam> lappen_uit_randen(const std::vector<Pad>& randen);
// Een regelvlak tussen twee paden met evenveel stukken (open vlakkenlichaam), bv. als snijvlak.
Lichaam regelvlak(const Pad& a,const Pad& b);
// CreateRailSweptBRep3D: het profiel (gesloten: met kappen een lichaam) langs één rail (evenwijdig
// verschoven) of twee rails (begin en einde van het profiel volgen rail 1 en rail 2: draaien en, met
// schalen, gelijkmatig schalen). Rails beginnen in het begin- en eindpunt van het profiel.
Lichaam railveeg(const Pad& profiel,const Pad& rail1,const Pad& rail2={},bool schalen=true);
// CreateSweptBRep3D langs een kromme: het profiel langs het pad, meedraaiend met een draaiingsminimaliserend
// raam (of evenwijdig verschoven). Het pad begint bij het profiel.
Lichaam veeg_langs(const Pad& profiel,const Pad& pad,bool meedraaien=true);
// Open vlakkenlichaam (vlak, lap, regelvlak) of gesloten lichaam.
bool is_open(const Lichaam&);
// CreateBRep3D(brep, faceindex): één vlak van een lichaam als open vlakkenlichaam.
Lichaam vlak_los(const Lichaam&,int vlak);
// Mirror en schalen (Transform): spiegelen in het vlak door punt met normaal; schalen om centrum.
Lichaam gespiegeld(const Lichaam&,P punt,P normaal);
Lichaam geschaald(const Lichaam&,double factor,P centrum={0,0,0});

// ---------------------------------------------------------------- booleans met lijsten
Lichaam vereniging(const Lichaam& a,const std::vector<Lichaam>& b);
Lichaam verschil(const Lichaam& a,const std::vector<Lichaam>& b);
Lichaam doorsnede(const Lichaam& a,const std::vector<Lichaam>& b);

// ---------------------------------------------------------------- snijden en delen
// GetParts: de samenhangende delen, elk met zijn holten.
std::vector<Lichaam> delen(const Lichaam&);
// CutBrepWithPlane: (deel aan de kant van de normaal, deel erachter); een lege kant is Lichaam().
std::pair<Lichaam,Lichaam> snijd_met_vlak(const Lichaam&,P punt,P normaal);
// MakeSectionWithSurfaces: het lichaam gesneden met een open vlakkenlichaam dat er helemaal door gaat;
// eerst de delen achter de vlakken (tegen hun normaal in), dan die ervoor.
std::vector<Lichaam> snijd_met_vlakken(const Lichaam&,const Lichaam& vlakken);

// ---------------------------------------------------------------- vlakbewerkingen
// ImprintProfileOnFaces: het profiel loodrecht op zijn vlak (of langs richting) op de gekozen vlakken
// geprent; de vlakken worden gesplitst, de vorm blijft. nieuwe_vlakken: de vlakken uit de gekozen.
struct Inprent { Lichaam lichaam; std::vector<int> nieuwe_vlakken; };
Inprent inprenten(const Lichaam&,const std::vector<int>& vlakken,const Pad& profiel,P richting={0,0,0});
// FaceShell: hol maken met wanddikte naar binnen; de gekozen vlakken worden openingen (ook gekromde
// wanden: exacte kern, of een 2,5D-lichaam op de algemene B-rep).
Lichaam schil(const Lichaam&,const std::vector<int>& open_vlakken,double dikte);
// FaceOffset: de gekozen vlakken over afstand langs hun buitennormaal; de buren volgen.
Lichaam vlakken_verschoven(const Lichaam&,const std::vector<int>& vlakken,double afstand);
// DeleteFace(s) met heling: de buren worden verlengd tot ze het gat sluiten.
Lichaam vlakken_weg(const Lichaam&,const std::vector<int>& vlakken);

// ---------------------------------------------------------------- vragen
// Colliding: de binnenkanten overlappen (raken is geen botsing). Intersecting: overlappen of raken.
bool botsen(const Lichaam&,const Lichaam&);
bool snijden(const Lichaam&,const Lichaam&);
// FindMinDistancePoint: het dichtste punt van de rand.
struct Voetpunt { P punt; double afstand=0; int vlak=-1; };
Voetpunt dichtste_punt(const Lichaam&,P);
// IntersectRayBRep / PickFace: eerste snijpunt langs de straal (t >= 0); negatief_eerst: eerst t <= 0.
struct Treffer { bool raak=false; P punt,normaal; int vlak=-1; double t=0; };
Treffer straal(const Lichaam&,P oorsprong,P richting,bool negatief_eerst=false);
// PickEdge(s): ribben binnen zoekstraal van de straal, dichtste eerst (afstand tot de straal).
struct RibbeKeuze { int ribbe=-1; double afstand=0; P punt; };
std::vector<RibbeKeuze> kies_ribben(const Lichaam&,P oorsprong,P richting,double zoekstraal);
// CalcMinMax en CalcProjectedMinMax (in orthonormale assen ex, ey, ez): exacte omhullende doos.
struct Doos { P laag,hoog; };
Doos grenzen(const Lichaam&);
Doos grenzen(const Lichaam&,P ex,P ey,P ez);
// CalculateNormal: buitennormaal van de rand in het dichtste punt.
P normaal(const Lichaam&,P punt);
// PickVertex: hoekpunten binnen zoekstraal van de straal, dichtste eerst.
struct HoekKeuze { int punt=-1; double afstand=0; P plaats; };
std::vector<HoekKeuze> kies_hoekpunten(const Lichaam&,P oorsprong,P richting,double zoekstraal);
// DeterminePosition: -1 binnen, 0 op de rand (binnen tol), 1 buiten.
int ligging(const Lichaam&,P punt,double tol=1e-9);

// ---------------------------------------------------------------- overgang net en B-rep
// Polyhedron3D: punten en vlakken (veelhoeken, tegen de klok in van buiten), gedeelde hoekpunten.
struct Veelvlak { std::vector<P> punten; std::vector<std::vector<int>> vlakken; };
Veelvlak veelvlak(const Lichaam&); // BRep -> Polyhedron: het gesloten net van de kern, vlakke vlakken heel
Lichaam uit_veelvlak(const Veelvlak&);                // Polyhedron -> exacte B-rep, vlakke buren samen

// ---------------------------------------------------------------- bouwer vlak voor vlak (BRep3DBuilder)
// Een lichaam uit zijn rand: hoekpunten, ribben (lijn, cirkel, ellips, B-spline tussen twee hoekpunten),
// vlakken met een drager (vlak, cilinder, kegel, bol, torus, B-spline) en lussen. Voor het inlezen van
// B-reps uit andere programma's (Parasolid, STEP): de invoer moet exact zijn; klaar() toetst dat (elke
// ribbe en elk hoekpunt op de dragers van zijn vlakken tot op afrondruis, gesloten en gericht) en
// weigert anders met de reden. Er wordt niets "tolerant" aan elkaar geplakt.
//
// Natuurlijke normaal van een drager: vlak: as; cilinder, kegel, torus: van de as weg; bol: van het
// middelpunt weg; B-spline: du x dv. zin = true: de buitennormaal van het vlak is de natuurlijke normaal.
struct DragerVorm {
    VlakSoort soort=VlakSoort::vlak;
    P o{0,0,0};            // vlak: een punt; anders het centrum (op de as)
    P as{0,0,1};           // vlak: normaal; anders de as
    P x{0,0,0};            // x-as (loodrecht op as; nul: willekeurig)
    double straal=0;       // cilinder, bol; kegel: straal in het vlak door o; torus: buisstraal
    double grote_straal=0; // torus: straal van de middencirkel
    double halve_hoek=0;   // kegel, graden (-90, 90): de straal groeit langs as met tan(halve_hoek)
    int graad_u=0,graad_v=0;                    // B-spline (ingeklemd, knopen op elk interval)
    std::vector<double> knopen_u,knopen_v;      // volledige rijen
    std::vector<std::vector<P>> polen;          // [u][v]
    std::vector<std::vector<double>> gewichten; // leeg: alle 1
};
// Vorm van een ribbe tussen twee hoekpunten (van == naar: gesloten ribbe, bv. een volle cirkel).
struct RibbeVorm {
    enum Soort { lijn, cirkel, ellips, spline } soort=lijn;
    P o{0,0,0},as{0,0,1},x{0,0,0}; // cirkel, ellips: middelpunt, normaal, grote as; de ribbe loopt tegen de klok in om as
    double straal=0,kleine_straal=0; // cirkel: straal; ellips: halve grote (langs x) en kleine as
    // spline: ingeklemde (rationale) B-spline op een willekeurig knoopinterval; de ribbe is het stuk
    // tussen de voetpunten van de twee hoekpunten (in de zin van van naar naar).
    int graad=0;
    std::vector<double> knopen;
    std::vector<P> polen;
    std::vector<double> gewichten;
};
class Bouwer {
public:
    int hoekpunt(P);                                   // AddVertex: nummer vanaf 0
    int ribbe(int van,int naar,const RibbeVorm&);      // AddEdge: nummer vanaf 1
    int vlak(const DragerVorm&,bool zin=true);             // AddFace: nummer vanaf 0
    // AddLoop: ribbenummers, negatief = tegen de ribbe in. Elke lus loopt zo dat het vlak links ligt,
    // gezien van buiten (buitenlus tegen de klok in, gaten met de klok mee).
    void lus(int vlak,const std::vector<int>& ribben);
    // Geldigheid zonder te bouwen: leeg = geldig, anders per probleem een regel.
    std::vector<std::string> controle() const;
    Lichaam klaar() const; // Complete: controle, dan het lichaam (of Fout met de eerste reden)
    double grens() const;  // afrondgrens van de controle in mm (1e-10 van de maat van het lichaam)
private:
    struct Ribbe_ { int van,naar; RibbeVorm vorm; };
    struct Vlak_ { DragerVorm drager; bool zin; std::vector<std::vector<int>> lussen; };
    std::vector<P> punten_;
    std::vector<Ribbe_> ribben_;
    std::vector<Vlak_> vlakken_;
};
// Inhoud, oppervlakte en zwaartepunt uit de kwadratuur van de kern, ook voor vrije vormen (het zwaartepunt
// van massa() komt daar uit het net). Traagheid niet (nul).
Massa massa_kwadratuur(const Lichaam&);

} // namespace concrete

#include "model.h" // bewerkbaar model: bouwboom met stabiele namen (docs/BEWERKBAAR.md)
