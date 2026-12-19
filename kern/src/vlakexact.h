// Exacte meetkunde in het halfvlak (r, t) van een omwentelingslichaam.
//
// Getallen (Ex) zijn lui exact: een gerichte graaf van + - * / en wortels boven rationale bladeren.
// Een tekenvraag gebruikt bewezen intervallen en een scheidingsgrens voor nul. Bij een te dure
// grens blijft algebra::Reeel de exacte terugval. Rationale tussenwaarden worden meteen exact
// uitgerekend. Gelijke deelgrafen worden gedeeld, zodat x - x en v x v zonder tekenvraag nul zijn.
//
// Een gebied is een stel cycli van stukken (lijnstukken en cirkelbogen) met het gebied links; stukken
// op r = 0 zijn de as. Nieuwe gebieden ontstaan als booleaanse combinatie van predicaten: een gegeven
// gebied, "binnen afstand d van een stel randstukken" en r >= 0. Alle kandidaat-randen worden onderling
// gesneden; elk deelstuk krijgt een monster op het stuk zelf en wordt links en rechts geklasseerd
// (zie VLAKEXACT.md).
#pragma once
#include "breuk.h"
#include "inhoud.h"
#include <memory>
#include <utility>
#include <vector>

namespace wkern::vlakexact {

using Q = algebra::Breuk;
struct Knoop;

struct Ex {
    std::shared_ptr<const Knoop> k;
    Ex();
    Ex(const Q& q);
    Ex(long long n);
    Ex(int n) : Ex((long long)n) {}
    explicit Ex(std::shared_ptr<const Knoop> p) : k(std::move(p)) {}
    const Q* rationaal() const;
};
Ex operator+(const Ex& a, const Ex& b);
Ex operator-(const Ex& a, const Ex& b);
Ex operator-(const Ex& a);
Ex operator*(const Ex& a, const Ex& b);
Ex operator/(const Ex& a, const Ex& b);
Ex wortel(const Ex& a);              // a is wiskundig >= 0
int teken(const Ex& a);              // exact
int vgl(const Ex& a, const Ex& b);   // exact
double dbl(const Ex& a);             // benadering
struct Onbepaald {};                 // interval te ruim bij deze precisie
// Ingesloten waarde met 'bits' bits achter de komma; gooit Onbepaald.
algebra::inhoud::Reeks benader(const Ex& a, std::size_t bits);
std::size_t exacte_beslissingen();  // aantal tekenvragen dat de exacte terugval nodig had

struct Pt { Ex r, t; };

struct Stuk {
    bool boog = false;
    Pt p, q;          // van p naar q, het gebied links
    Pt v;             // lijn: een positief veelvoud van q - p
    Pt c; Ex R;       // boog: middelpunt en straal
    bool ccw = true;  // boog tegen de klok in (r naar rechts, t naar boven)
};
using Cyclus = std::vector<Stuk>;
using Gebied = std::vector<Cyclus>;
using Keuze = std::vector<std::vector<bool>>;   // per cyclus per stuk

bool op_as(const Stuk& s);

// Opeenvolgende stukken delen hun eindpunt, stukken op dezelfde drager worden samengevoegd.
Gebied normaal(const Gebied& g);
// Voor de meting: bogen met een middelpunt buiten de as in stukken van ten hoogste een kwartcirkel.
Gebied voor_meting(const Gebied& g);

// Basisvormen in het halfvlak (het gebied links, de as naar beneden).
Gebied cilinder(const Ex& t0, const Ex& t1, const Ex& r);
Gebied kegelstomp(const Ex& t0, const Ex& t1, const Ex& r0, const Ex& r1);
Gebied bolschijf(const Ex& c, const Ex& R);
Gebied cirkelgebied(const Pt& c, const Ex& R);          // torus: schijf buiten de as (wordt op r >= 0 afgesneden)
Gebied veelhoek(std::vector<Pt> punten);               // omwentelingsprofiel, beide oriëntaties
Gebied plak(const Ex& t0, const Ex& t1, const Ex& breedte);
// Booleaanse combinatie: bew 0 = basis, 1 = plus, 2 = min, 3 = snij; afgesneden op r >= 0.
Gebied csg(const std::vector<Gebied>& vormen, const std::vector<int>& bew);
// Afronden met straal rho van de hoeken in (r, t) (cirkelranden van het lichaam): de boog raakt beide
// aansluitende stukken, middelpunt op de snijding van hun op rho verschoven dragers.
Gebied afronden(const Gebied& M, const std::vector<std::pair<double,double>>& hoeken, const Ex& rho, double tol);

// tan van k·3 graden, exact met wortels (3° = 18° − 15°); k = 1 .. 29.
Ex tan_drie_graden(long long k);
// Lossing van cilindervlakken (lijnen r = vast): trek = +1/-1 (langs +z/-z), neutraal vlak t = n, helling
// tan_hoek; het vlak kantelt om zijn snijcirkel met het neutrale vlak en loopt in de trekrichting naar binnen
// (naar het materiaal). Met scheiding alleen het deel aan de trekzijde. De aansluitende vlakken moeten
// loodrecht op de as staan.
Gebied lossing(const Gebied& M, const Keuze& gekozen, int trek, const Ex& n, const Ex& tan_hoek, bool scheiding);

// Vlakken verwijderen (directe bewerking): het gat wordt gesloten door de buren, elk over zijn eigen drager
// doorgetrokken tot ze elkaar ontmoeten; buren op dezelfde drager worden weer een stuk; grenst het gat aan
// de as, dan loopt de buur door tot de as.
Gebied verwijder(const Gebied& M, const Keuze& gekozen);
// Vlakken verplaatsen over dt langs de as; de buren lopen over hun drager door (of worden ingekort) tot de
// verplaatste drager, in het snijpunt dat het dichtst bij de oude hoek ligt.
Gebied verplaats(const Gebied& M, const Keuze& gekozen, const Ex& dt);

// Elk punt binnen afstand d van het lichaam (d > 0), afgesneden op r >= 0.
Gebied groei(const Gebied& M, const Ex& d);
// Elk punt van het lichaam op minstens afstand d van de rand (de as is geen rand).
Gebied krimp(const Gebied& M, const Ex& d);
// Schil met wanddikte t; 'open' = de vlakken die verdwijnen. Binnen: de wand ligt in M en is elk punt
// van M binnen t van de overblijvende vlakken. Buiten: de wand ligt buiten M, binnen t van de
// overblijvende vlakken en binnen de (verlengde) oppervlakken van de openingen.
Gebied schil(const Gebied& M, const Keuze& open, const Ex& t, bool buiten);
// Verdikken van de gekozen vlakken: elk punt p + s n, 0 <= s <= t, n de normaal naar buiten (zijde -1),
// naar binnen (+1) of beide (0); bolle plooien tussen gekozen vlakken krijgen een cirkelsector.
Gebied verdik(const Gebied& M, const Keuze& gekozen, const Ex& t, int zijde);
// Het vlak door elk punt (r, t): het stuk waarop het ligt en de aansluitende stukken op dezelfde drager.
Keuze kies(const Gebied& M, const std::vector<std::pair<double,double>>& punten, double tol);

} // namespace wkern::vlakexact
