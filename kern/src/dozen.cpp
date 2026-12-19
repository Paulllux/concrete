// Booleans van asrechte dozen, herleid tot het gehele blokkenprofiel.
#include "dozen.h"
#include "vrij.h"
#include <algorithm>
#include <limits>

namespace wkern::vrij {
namespace {
struct Bak {
    Punt laag, hoog;

    explicit Bak(const Bewerking& b) : laag(b.hoek) {
        for (int k = 0; k < 3; ++k) {
            if (b.maten[k] <= 0) throw std::invalid_argument("niet-positieve blokmaat");
            if (laag[k] > (std::numeric_limits<Maat>::max)()-b.maten[k])
                throw NietOndersteund("blokgrens buiten 64 bits");
            hoog[k] = laag[k]+b.maten[k];
        }
    }

    bool snij(const Bak& b) {
        for (int k = 0; k < 3; ++k) {
            laag[k] = std::max(laag[k],b.laag[k]);
            hoog[k] = std::min(hoog[k],b.hoog[k]);
            if (hoog[k] <= laag[k]) return false;
        }
        return true;
    }
};

// (A op B) doorsneden met C is (A doorsneden met C) op (B doorsneden
// met C), voor zowel unie als verschil. Loop achteruit om per term in
// één stap alle latere doorsneden toe te passen, ook na een lege som.
std::vector<Bewerking> knip(const std::vector<Bewerking>& ops) {
    std::optional<Bak> grens;
    std::vector<Bewerking> gesneden;
    for (auto it = ops.rbegin(); it != ops.rend(); ++it) {
        Bak bak(*it);
        const bool blijft = !grens || bak.snij(*grens);
        if (it->soort == Soort::snij) {
            if (!blijft) break;
            grens = bak;
        } else if (blijft) {
            // Zuivere invoer voor het bestaande gehele blokkenprofiel.
            auto& term = gesneden.emplace_back();
            term.soort = it->soort;
            term.hoek = bak.laag;
            for (int k = 0; k < 3; ++k) term.maten[k] = bak.hoog[k]-bak.laag[k];
        }
    }
    while (!gesneden.empty() && gesneden.back().soort == Soort::min) gesneden.pop_back();
    if (!gesneden.empty()) gesneden.back().soort = Soort::basis;
    std::reverse(gesneden.begin(),gesneden.end());
    return gesneden;
}
}

std::optional<BRep> dozen(const std::vector<Bewerking>& ops) {
    if (ops.empty() || ops[0].soort != Soort::basis) return std::nullopt;
    for (const auto& b : ops)
        if (b.vorm != Vorm::box || b.straal || !b.profiel.empty() ||
            (b.soort != Soort::basis && b.soort != Soort::plus &&
             b.soort != Soort::min && b.soort != Soort::snij)) return std::nullopt;
    const auto termen = knip(ops);
    BRep b = termen.empty() ? BRep{} : wkern::bouw(termen);
    // De flux van het gehele profiel is de teller in lokale eenheden³.
    // Rond alleen na toepassing van de decimale invoerschaal in vrij::inhoud.
    auto volume = wkern::inhoud(b).teller;
    auto g = std::make_shared<Geometrie>();
    g->bereken = [volume](std::size_t) { return algebra::inhoud::Grenzen{volume,volume}; };
    if (!b.vlakken.empty()) {
        // De verbinder van wkern::bouw heeft raakpunten al per materiaalwaaier gesplitst.
        // Bewaar zijn exacte profiel voor de bemonstering, inclusief de
        // contactmarkering voor het onderscheiden van samenvallende ribben.
        g->net = [profiel = b](const BRep&) {
            Net uitvoer = wkern::trianguleer(profiel);
            uitvoer.monsters.reserve(uitvoer.punten.size());
            for (auto p : uitvoer.punten)
                uitvoer.monsters.push_back({double(p[0]),double(p[1]),double(p[2])});
            uitvoer.punten.clear();
            return uitvoer;
        };
        b.contact.reset();
        for (auto p : b.punten) g->knopen.emplace_back(p);
        b.punten.clear();
        for (auto& f : b.vlakken) {
            auto& d = f.drager;
            Punt normaal{};
            normaal[d.as] = 1;
            d.definitie = Id(g->dragers.size());
            g->dragers.push_back(algebra::vlak(normaal,d.peil));
            d.as = -1;
        }
        auto drager = [&](Id h) -> const algebra::Drager& {
            const auto v = b.lussen[b.halfribben[h].lus].vlak;
            return g->dragers[b.vlakken[v].drager.definitie];
        };
        for (auto& r : b.ribben) {
            r.kromme.as = -1;
            r.kromme.definitie = Id(g->krommen.size());
            g->krommen.emplace_back(drager(r.heen),drager(r.terug));
        }
    }
    b.vrij = std::move(g);
    return b;
}
}
