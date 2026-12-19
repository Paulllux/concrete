#pragma once
// Torus en Kegel als exacte dragers, hun klassering tegenover een partner en de snijkrommen in bogen.
#include "algebra.h"
#include <functional>
#include <variant>

namespace omwenteling {
using algebra::Breuk;
using algebra::Geheel;
using algebra::Maat;
using algebra::Vector;
using algebra::Punt;
using algebra::Reeel;
using algebra::Drager;

struct Torus {
    Vector p, as;
    Breuk R, r;
};
struct Kegel {
    Vector p, as; // middelpunt van de onderrand, richting van onder naar boven
    Maat onder, boven, hoogte;
};
using Partner = std::variant<Drager, Torus, Kegel>;

enum class Type {
    onbekend, niet_ondersteund, leeg, samen, raakpunt, raakcirkel, cirkel,
    twee_cirkels, villarceau, knoop, een_lus, twee_lussen, algemeen,
    raakpunten, raakgeval, twee_knopen
};
struct Klasse {
    Type type = Type::onbekend;
    bool filter = false;
};
Klasse klasse(const Torus&, const Partner&);
Klasse klasse(const Kegel&, const Partner&);
const char* naam(Type);

using Vak = std::array<std::array<Breuk,2>,3>;
struct TorusParameter {
    Torus drager;
    algebra::inhoud::Drie u,v;
    int sector;
    bool achter;
    Reeel t,s;
};
struct Eindpunt {
    std::function<Punt()> maak;
    std::function<Vak(int)> bereik;
    std::shared_ptr<const TorusParameter> torus;
    Eindpunt(Punt p) : maak([p]{return p;}), bereik([p](int n){return p.omsluit(n);}) {}
    Eindpunt(std::function<Punt()> m,std::function<Vak(int)> b)
        : maak(std::move(m)),bereik(std::move(b)) {}
    operator Punt() const { return maak(); }
    Vak omsluit(int bits) const { return bereik(bits); }
};
struct Knoop {
    Eindpunt punt;
    bool singulier = false;
    bool keerpunt = false;
    bool rand = false;
};
struct TorusRand;
struct Boog {
    std::size_t van, tot; // index in knopen, volgens stijgende parameter
    Reeel laag, hoog;
    std::function<Punt(const Breuk&)> monster; // open interval
    int kaart = 0, tak = 0;
    int orientatie = 1; // +1 in stijgende richting, -1 in dalende
    std::function<algebra::inhoud::Reeks(const algebra::inhoud::Reeks&)> hoogte;
    algebra::inhoud::Drie basis{};
    std::shared_ptr<const TorusRand> torusrand;
    bool rakend = false;
};
struct Stap {
    std::size_t boog;
    int richting;
};
struct Stuk {
    std::vector<Stap> stappen;
    bool gesloten;
};
struct Plaats {
    std::size_t boog;
    Reeel parameter;
};
struct Snede {
    Type type = Type::algemeen;
    std::vector<Knoop> knopen;
    std::vector<Boog> bogen;
    std::vector<Stuk> stukken;
};
// Verbind bogen door de gewone knopen en stop bij vertakkingen.
void verbind(Snede&);
// De eerste stap bepaalt de naad. Een knoop op twee buurbogen telt één keer.
int vergelijk(const Snede&,const Stuk&,const Plaats&,const Plaats&);
Breuk tussen(const Reeel&, const Reeel&);
Snede snij(const Torus&, const Partner&);
Snede snij(const Kegel&, const Partner&);
}
