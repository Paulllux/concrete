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

    Massa massa() const;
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

} // namespace concrete
