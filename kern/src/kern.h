#pragma once
// Kerntypen: bewerkingen uit het recept, de B-rep, het net en gedeelde hulpmiddelen.

#include <cstdlib>
#include "geheel.h"
#include <array>
#include <cstdint>
#include <memory>
#include <optional>
#include <stdexcept>
#include <string>
#include <vector>

namespace wkern {

using Maat = std::int64_t; // µm
using Punt = std::array<Maat, 3>;
using Id = std::uint32_t;
constexpr Id geen = UINT32_MAX;

// 'doorsnede' voegt een voorwaarde toe aan de meest recente operand.
// Zo heeft A min (B ∩ C) de reeks basis A, min B, doorsnede C.
enum class Soort { basis, min, plus, afschuin, afrond, snij, afrond_alles, doorsnede };
enum class Vorm { box, cyl, bol, kegel, torus, omw, prisma };
struct Plaatsing {
    std::array<std::string, 10> getallen; // as, graden, centrum, verschuiving
    std::shared_ptr<const Plaatsing> binnen; // geneste draaiing, werkt eerst (of leeg)
    bool operator==(const Plaatsing& o) const {
        return getallen==o.getallen && bool(binnen)==bool(o.binnen) && (!binnen || *binnen==*o.binnen);
    }
};
struct Asplaats {
    // Lokale oorsprong en beginparameter langs de ongenormaliseerde as.
    std::array<Geheel,3> oorsprong;
    Geheel parameter, noemer;
};
// Bij overschrijding van het int64-rooster blijven de decimale tellers
// bewaard. Alle lengten delen één noemer per vorm, in µm.
struct FijneMaten {
    std::array<Geheel,3> hoek, maten, richting;
    Geheel straal, eindstraal, lengte, noemer;
};
namespace vrij { struct Geometrie; }
enum class Keuze { standaard, randen, namen };
struct Bewerking {
    Soort soort;
    Punt hoek, maten;
    Maat straal = 0;
    int as = 1; // Cilinder vanaf hoek met hoogte maten[as].
    std::vector<std::array<Maat,2>> profiel; // xz-veelhoek of hoekpunten lang_y.
    bool boven = false; // Bovenrand op hoek[2], anders lengtegrens in maten[1].
    Keuze keuze = Keuze::standaard;
    std::vector<std::array<Punt,2>> randen;
    std::vector<std::string> namen;
    Maat schaal = 1; // Eenheden per µm van randen. Alleen aanklikpunten mogen ook in nm.
    Vorm vorm = Vorm::box;
    Punt richting{};
    Maat lengte = 0, eindstraal = 0;
    std::array<Maat,2> hoeken{};
    std::shared_ptr<const Plaatsing> draai;
    Maat eenheid = 1; // aantal invoereenheden per µm
    bool algemeen = false;
    std::shared_ptr<const Asplaats> plaats;
    std::shared_ptr<const FijneMaten> fijn;
};
struct NietOndersteund : std::runtime_error { using std::runtime_error::runtime_error; };
// Voorwaarde van een route: anders weigert de kern het geval met deze reden.
inline void eis(bool ok,const char* reden) { if (!ok) throw NietOndersteund(reden); }
// Staat deze omgevingsvariabele (ook leeg) gezet? Schakelaars voor proeven, zoals WKERN_GEEN_CACHE.
inline bool omgeving_gezet(const char* naam) {
#ifdef _MSC_VER
    std::size_t n=0;
    return getenv_s(&n,nullptr,0,naam)!=0 || n>0;
#else
    return std::getenv(naam)!=nullptr;
#endif
}
inline constexpr double pi_d=3.14159265358979323846; // pi in dubbele precisie (pi() elders is exact)
bool fase4(const std::vector<Bewerking>& ops);

struct Wortel {
    Geheel a, b, c, d; // (a + b sqrt(c)) / d, d > 0
    double laag, hoog;
    Wortel(Maat n = 0);
    Wortel(Geheel a, Geheel b, Geheel c, Geheel d);
    double waarde() const;
};
int vergelijk(const Wortel& a, const Wortel& b);
struct Knooppunt { Wortel x; Maat y; Wortel z; };
struct Cirkel {
    Maat x, z, r;
    bool operator==(const Cirkel& b) const { return x == b.x && z == b.z && r == b.r; }
};

// Lokale assen u,v zijn cyclisch na de normaalas.
// as 3 is een y-cilinder of -boog. Positieve boogzin is linksom in xz.
// Bij as 4 geldt normaal·p = peil. Bij 5+k ligt de cirkel in cyclisch uv om as k.
struct Drager { int as; Maat peil; Cirkel cirkel{}; Punt normaal{}; Id definitie = geen; };
struct Kromme { int as; Cirkel cirkel{}; int zin = 0; Drager vlak{}; Id definitie = geen; };
Kromme malboog(const Kromme& k, const Drager& mantel);
using Asvlak = Drager;
using Lijnstuk = Kromme;

struct Ribbe { Id a, b, heen, terug; Kromme kromme; };
struct Halfribbe { Id begin, volgende, tegen, lus, ribbe; };
struct Lus { Id begin, vlak; };
struct Vlak {
    Drager drager;
    int zin;
    Id schil;
    std::vector<Id> lussen; // Buitenlus eerst op een vlakke drager.
};
struct Schil { std::vector<Id> vlakken; bool holte = false; };
struct Namen {
    std::vector<std::string> vlakken, ribben; // Dezelfde indices als in BRep.
};
struct Genegeerd { Id bewerking, index; std::string reden; };

struct BRep {
    std::vector<Punt> punten;
    std::vector<Ribbe> ribben;
    std::vector<Halfribbe> halfribben;
    std::vector<Lus> lussen;
    std::vector<Vlak> vlakken;
    std::vector<Schil> schillen;
    std::optional<Punt> contact;
    // Bij ronde recepten vervangen deze de gehele punten en contactplaats.
    std::vector<Knooppunt> rond;
    std::optional<Knooppunt> rondcontact;
    std::vector<std::array<Wortel,3>> exact;
    std::optional<std::array<Wortel,3>> plaats;
    std::vector<Genegeerd> genegeerd;
    std::shared_ptr<vrij::Geometrie> vrij;
};

struct Breuk {
    Geheel teller, noemer;
    // Bij noemer nul geldt de bewezen afronding. Fout is de halve intervalbreedte.
    double afgerond = 0, fout = 0;
    double waarde() const { return noemer.teken() ? rond_af(teller, noemer) : afgerond; }
};

struct Net {
    std::vector<Punt> punten;
    std::vector<std::array<Id, 3>> driehoeken;
    std::vector<std::array<double, 3>> monsters; // µm bij ronde recepten
    bool leeg_lichaam = false;
};

BRep bouw(const std::vector<Bewerking>& ops, Namen* namen = nullptr);
std::size_t aantal_knopen(const BRep& b);
Breuk inhoud(const BRep& grens); // mm³
std::string toets(const BRep& grens); // Leeg bij slagen.
Net trianguleer(const BRep& grens);
bool gesloten(const Net& net);
namespace vrij {
BRep bouw(const std::vector<Bewerking>& ops);
std::string toets(const BRep& b);
Breuk inhoud(const BRep& b);
Net trianguleer(const BRep& b);
}

} // namespace wkern
