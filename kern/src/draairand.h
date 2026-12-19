#pragma once
// Omwentelingslichamen met afgeschuinde of afgeronde cirkelranden.
//
// Het lichaam is een gebied in het meridiaanhalfvlak (r >= 0, t = z).
// De booleans van cilinder, kegel, bol en plak gebeuren exact met
// getallen a + b·√c. Een afschuining vervangt een hoek door een
// lijnstuk, een afronding door een raakboog. Die punten en alle
// integralen volgen met bewezen intervallen (algebra::inhoud::Reeks).
// Inhoud en oppervlakte volgen uit Pappus-Guldin en Green, met één
// afronding naar binary64. Zie DRAAIRAND.md.
#include <array>
#include <memory>
#include <string>
#include <string_view>
#include <vector>

namespace wkern::draairand {

struct Opdracht;
struct Lichaam;

// De bewerkingen van geval 'naam' uit een receptbank (JSON-lijst van
// objecten met "naam" en "ops"). Leeg als het geval er niet in staat.
std::shared_ptr<const Opdracht> zoek(std::string_view bank, std::string_view naam);
// Leeg als het recept geen omwentelingslichaam om de z-as met minstens
// één cirkelrandbewerking is. Gooit NietOndersteund bij een weigering.
std::shared_ptr<const Lichaam> bouw(const Opdracht& opdracht);

struct Meting {
    double inhoud, oppervlakte;
    double inhoud_fout, oppervlakte_fout;      // halve intervalbreedte vóór afronding
    std::array<double,3> zwaartepunt;          // mm
    std::array<std::array<double,3>,3> traagheid; // mm⁵ rond het zwaartepunt
    std::array<double,3> fout_zwaartepunt;
    std::array<std::array<double,3>,3> fout_traagheid;
    std::size_t bits;                          // gebruikte precisie
    std::size_t vlakken_vlak, vlakken_cilinder, vlakken_kegel, vlakken_bol, vlakken_torus;
    bool zonder_vorm = false;                  // zwaartepunt en traagheid niet berekend (de harness neemt die van het net)
};
Meting meet(const Lichaam& l);
// inhoud = meet(l).inhoud, voor de toets van het net.
void schrijf_stl(const Lichaam& l, const std::string& pad, double inhoud);
void schrijf_step(const Lichaam& l, const std::string& pad);
// Omwentelingslichaam waarvan r² per hoogte stuksgewijs kwadratisch in z is (paraboloïde, ellipsoïde en
// hyperboloïden van omwenteling, met bol, kegel en cilinder verenigd of gesneden). Leeg als het recept geen
// "kwadriek" of "regelvlak" bevat; gooit NietOndersteund bij een weigering.
struct Kwadriek;
std::shared_ptr<const Kwadriek> kwadriek(const Opdracht& opdracht);
// Actieve meridiaan na de booleans. Op [u,v] geldt r² = a z² + b z + c.
struct Kegelsnede { double u, v, a, b, c; };
std::vector<Kegelsnede> profiel_kwadriek(std::string_view bewerkingen);
Meting meet(const Kwadriek& k);
void schrijf_stl(const Kwadriek& k, const std::string& pad, double inhoud);
// Vlak gebied (ellipsen, rechthoek, bol pad) per laag opgetrokken, elke lus op hoogte z over w(z)
// verschoven: afrondingen, afschuiningen en offsets van elliptische randen. Leeg zonder "kromprisma".
struct Kromprisma;
std::shared_ptr<const Kromprisma> kromprisma(const Opdracht& opdracht);
Meting meet(const Kromprisma& k);
void schrijf_stl(const Kromprisma& k, const std::string& pad, double inhoud);
// Drieassige ellipsoïde (heel of bovenhelft) en doos met een holte (ellipsoïde van omwenteling), gegroeid
// of gekrompen. Leeg als het recept niet past.
struct Ellipsoide;
struct DoosHolte;
std::shared_ptr<const Ellipsoide> ellipsoide(const Opdracht& opdracht);
std::shared_ptr<const DoosHolte> doos_holte(const Opdracht& opdracht);
Meting meet(const Ellipsoide& e);
Meting meet(const DoosHolte& d);
void schrijf_stl(const Ellipsoide& e, const std::string& pad, double inhoud);
void schrijf_stl(const DoosHolte& d, const std::string& pad, double inhoud);
struct Zadeltrommel;
// Trommel onder een bilineair zadeldak (graad-1-B-spline), eventueel geboord of vlak door het zadelpunt gesneden.
std::shared_ptr<const Zadeltrommel> zadeltrommel(const Opdracht& opdracht);
Meting meet(const Zadeltrommel& t);
void schrijf_stl(const Zadeltrommel& t, const std::string& pad, double inhoud);
struct Villarceau;
// Ringtorus door zijn middelpunt gesneden door een bitangent vlak (Villarceaucirkels).
std::shared_ptr<const Villarceau> villarceau(const Opdracht& opdracht);
Meting meet(const Villarceau& v);
void schrijf_stl(const Villarceau& v, const std::string& pad, double inhoud);
struct BoogPrisma;
// Prisma op een G1-omtrek van bogen en lijnen, eventueel met een cilinder op een van zijn bogen.
std::shared_ptr<const BoogPrisma> boogprisma(const Opdracht& opdracht);
Meting meet(const BoogPrisma& b);
void schrijf_stl(const BoogPrisma& b, const std::string& pad, double inhoud);
// De omtrek van een boogprisma onder en boven, stuk voor stuk, voor een B-rep-schil.
struct OmtrekStuk { bool boog; double cx, cy, r, a0, da, sx, sy, ex, ey; };
struct BoogPrismaVorm { std::vector<OmtrekStuk> onder, boven; double z0, z1; char as; bool kroon; };
BoogPrismaVorm vorm(const BoogPrisma& b);
// Het meridiaanprofiel als tekst, voor proeven.
std::string beschrijf(const Lichaam& l);

} // namespace wkern::draairand
