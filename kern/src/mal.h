#pragma once
// Mal: model van een bewerkingsreeks (delen, steunen, voorwaarden), grens, namen en keuzes.
#include "rond.h"
#include <unordered_map>

namespace wkern::mal {
using Punt3 = std::array<Wortel,3>;

struct KruisendeMantels : NietOndersteund {
    KruisendeMantels() : NietOndersteund("kruisende cilindermantels") {}
};

struct Doos {
    Punt a, b;
    bool snij(const Doos& t);
    bool bevat(const Punt3& p) const;
};
struct Steun { Drager d; Doos doos; };
struct Voorwaarde { Id i; int teken; };
struct Deel {
    bool vult;
    std::vector<Voorwaarde> eisen;
};
struct Model {
    std::vector<Steun> dragers;
    std::vector<Deel> delen;
    // Zoektabel van de dragers voor voeg(): drager -> eerste index (aangevuld tot dragers.size()).
    std::unordered_map<std::uint64_t,std::vector<Id>> gezien;
    std::size_t geteld = 0;
    Voorwaarde vlak(Punt n, Punt p, int teken, Doos bereik);
    Voorwaarde rond(int as, Punt p, Maat r, int teken, Doos bereik);
    void doos(Doos b, bool vult);
    void prisma(int as, const std::vector<std::array<Maat,2>>& profiel, Maat a, Maat b, bool vult);
    void voeg_toe(const Bewerking& op);
};
Model model_van(const std::vector<Bewerking>& ops,std::vector<Id>& bron,
                std::vector<Genegeerd>& genegeerd,bool met_namen);

struct Zijde { Id steun; int zin; };
struct Kant {
    Id a, b;
    Zijde heen, terug;
    Kromme kromme;
};
struct Grens {
    std::vector<Punt3> punten;
    std::vector<Kant> kanten;
    Id contact = geen;
};

using Makers = std::vector<std::array<Id,2>>; // Per kant de twee grensvormende delen.
Grens sneden(const Model& m, Makers* makers = nullptr);
void benoem(const Model& m, const std::vector<Bewerking>& ops, const std::vector<Id>& bron,
            const BRep& b, Namen& namen, const Makers* herkomst = nullptr);
void benoem_ribben(const BRep& b, const std::vector<Punt3>& p, Namen& namen);
void kies(Model& m, const Bewerking& op, Id index, const BRep& b, const Namen& namen,
          std::vector<Genegeerd>& genegeerd);
Punt3 punt(const BRep& b, Id i);
Drager drager(Drager d);
Id vlak(const BRep& b, Id h);
void splits_lussen(BRep& b);
BRep verbind(const Model& m, Grens g);
int draai(const Punt3& p, int k, const Drager& a, const Drager& b);
bool ligt_op(const Punt3& p, const Drager& d);

} // namespace wkern::mal
