// Bouw van het blokkenprofiel: dozen en cilinders als exact profiel in xz, tot een B-rep.
#include "dieptes.h"
#include "mal.h"
#include "rond.h"
#include "ringrand.h"
#include "snijrand.h"
#include "draaiblok.h"
#include <algorithm>
#include <limits>
#include <stdexcept>

namespace wkern {
namespace {

struct Bak { Punt laag, hoog; bool vult; };
struct Knoop {
    Maat x, z;
    std::vector<Maat> sneden;
    Id eerste = 0;

    Id op(Maat y) const {
        return eerste + Id(std::lower_bound(sneden.begin(), sneden.end(), y) - sneden.begin());
    }
};

struct Cel {
    std::vector<Id> omtrek; // Tegen de klok in, gezien in xz.
    std::vector<Maat> wissels; // Afwisselend begin en einde van materiaal.
};
struct Rand {
    Id a, b, links, rechts;
    detail::Stuk wand; // Normaal naar rechts.
};

struct Profiel {
    std::vector<Knoop> knopen;
    std::vector<Cel> cellen;
    std::vector<Rand> randen;
};

void orden(std::vector<Maat>& rij) {
    std::stable_sort(rij.begin(), rij.end());
    rij.erase(std::unique(rij.begin(), rij.end()), rij.end());
}

std::vector<Bak> bakken(const std::vector<Bewerking>& ops) {
    if (ops.empty() || ops.front().soort != Soort::basis)
        throw std::invalid_argument("recept zonder basis");
    std::vector<Bak> lijst;
    for (const auto& op : ops) {
        if (op.soort == Soort::basis) lijst.clear();
        Punt hoog;
        for (int a = 0; a != 3; ++a) {
            if (op.maten[a] <= 0) throw std::invalid_argument("niet-positieve bakmaat");
            if (op.hoek[a] > (std::numeric_limits<Maat>::max)() - op.maten[a])
                throw std::overflow_error("bakgrens buiten int64");
            hoog[a] = op.hoek[a] + op.maten[a];
        }
        lijst.push_back({op.hoek, hoog, op.soort != Soort::min});
    }
    return lijst;
}

Profiel verdeel(const std::vector<Bak>& lijst) {
    std::vector<Maat> xs, zs;
    for (const auto& b : lijst) {
        xs.insert(xs.end(), {b.laag[0], b.hoog[0]});
        zs.insert(zs.end(), {b.laag[2], b.hoog[2]});
    }
    orden(xs);
    orden(zs);
    if (xs.size() > geen / zs.size()) throw std::length_error("te veel profielpunten");
    const Id nx = Id(xs.size()), nz = Id(zs.size());
    Profiel p;
    p.knopen.reserve(nx * nz);
    p.cellen.reserve((nx - 1) * (nz - 1));
    detail::Dieptes<Maat> dieptes(lijst.size());
    for (Id j = 0; j < nz; ++j) {
        for (Id i = 0; i < nx; ++i) {
            const Id a = j * nx + i, c = j * (nx - 1) + i;
            p.knopen.push_back({xs[i], zs[j], {}});
            if (i + 1 < nx && j + 1 < nz) {
                for (Id n = 0; n < lijst.size(); ++n) {
                    const auto& b = lijst[n];
                    if (xs[i] >= b.laag[0] && xs[i] < b.hoog[0] &&
                        zs[j] >= b.laag[2] && zs[j] < b.hoog[2])
                        dieptes.voeg_toe(n, b.laag[1], b.hoog[1], b.vult);
                }
                p.cellen.push_back({{a, a + 1, a + nx + 1, a + nx}, dieptes.wissels()});
            }
            if (i + 1 < nx)
                p.randen.push_back({a, a + 1, j + 1 < nz ? c : geen,
                                    j ? c - (nx - 1) : geen, {{2, zs[j]}, -1}});
            if (j + 1 < nz)
                p.randen.push_back({a, a + nx, i ? c - 1 : geen,
                                    i + 1 < nx ? c : geen, {{0, xs[i]}, 1}});
        }
    }
    return p;
}

void knooppunten(Profiel& p, detail::Huid& huid) {
    for (const auto& cel : p.cellen) {
        for (Id n : cel.omtrek) {
            auto& rij = p.knopen[n].sneden;
            rij.insert(rij.end(), cel.wissels.begin(), cel.wissels.end());
        }
    }
    for (auto& k : p.knopen) {
        orden(k.sneden);
        k.eerste = Id(huid.punten.size());
        for (Maat y : k.sneden) huid.punten.push_back({k.x, y, k.z});
    }
}

// Symmetrisch verschil langs één profielrand.
void zijden(const Profiel& p, const Rand& rand, detail::Huid& huid, std::vector<Id>& lus) {
    const auto& a = p.knopen[rand.a];
    const auto& b = p.knopen[rand.b];
    const std::vector<Maat> lucht;
    const auto& links = rand.links == geen ? lucht : p.cellen[rand.links].wissels;
    const auto& rechts = rand.rechts == geen ? lucht : p.cellen[rand.rechts].wissels;
    auto l = links.begin(), r = rechts.begin();
    bool vol_l = false, vol_r = false;
    Maat begin = 0;
    while (l != links.end() || r != rechts.end()) {
        const Maat y = r == rechts.end() || (l != links.end() && *l < *r) ? *l : *r;
        if (vol_l != vol_r) {
            lus.clear();
            const auto& van = vol_l ? a : b;
            const auto& tot = vol_l ? b : a;
            const Id hoog = van.op(y), laag = tot.op(begin);
            for (Id i = van.op(begin); i <= hoog; ++i) lus.push_back(i);
            for (Id i = tot.op(y); i > laag; --i) lus.push_back(i);
            lus.push_back(laag);
            huid.voeg_toe(rand.wand.drager, vol_l ? rand.wand.zin : -rand.wand.zin, lus);
        }
        if (l != links.end() && *l == y) { vol_l = !vol_l; ++l; }
        if (r != rechts.end() && *r == y) { vol_r = !vol_r; ++r; }
        begin = y;
    }
}

detail::Huid begrens(Profiel& p) {
    detail::Huid huid;
    knooppunten(p, huid);
    std::vector<Id> lus;
    for (const auto& cel : p.cellen) {
        int zin = -1;
        for (Maat y : cel.wissels) {
            lus.clear();
            for (Id k : cel.omtrek) lus.push_back(p.knopen[k].op(y));
            if (zin > 0) std::reverse(lus.begin(), lus.end());
            huid.voeg_toe({1, y}, zin, lus);
            zin = -zin;
        }
    }
    for (const auto& rand : p.randen) zijden(p, rand, huid, lus);
    return huid;
}

} // namespace

BRep bouw(const std::vector<Bewerking>& ops, Namen* namen) {
    if (!ops.empty() && ops.back().soort==Soort::afrond && ops.back().keuze==Keuze::randen)
        if (auto b=vrij::ringrand(ops,namen)) return std::move(*b);
    if (!ops.empty() && ops.front().algemeen) {
        auto b=vrij::bouw(ops);
        if (namen && b.vrij->snijgrens) vrij::randnamen(b,*namen);
        if (namen && b.vrij->polytoop) vrij::polytoopnamen(b,*namen);
        return b;
    }
    if (fase4(ops)) {
        try { return bouw_mal(ops,namen); }
        catch (const mal::KruisendeMantels&) {
            // De mal heeft al exact beslist dat de mantels elkaar
            // ontmoeten buiten het geval met twee vlakke deellijnen.
            // Bij een doorboord blok beschrijven de lokale en de vrije
            // invoer dezelfde cilinders als as en lengte overeenkomen.
            const auto& blok=ops.front();
            if (blok.vorm!=Vorm::box || blok.straal || !blok.profiel.empty()) throw;
            for (auto i=ops.begin()+1;i!=ops.end();++i) {
                if (i->soort!=Soort::min || i->vorm!=Vorm::cyl || i->as<0 || i->as>2 ||
                    i->eenheid!=blok.eenheid || i->maten[i->as]!=i->lengte) throw;
                Punt as{};
                as[i->as]=1;
                if (i->richting!=as) throw;
            }
            auto b=vrij::snijrand(ops,true);
            if (!b) throw;
            if (namen) vrij::randnamen(*b,*namen);
            return std::move(*b);
        }
    }
    if (namen) {
        auto b = bouw(ops);
        benoem(ops,b,*namen);

    }
    for (const auto& op : ops) if (op.straal) return bouw_rond(ops);
    auto p = verdeel(bakken(ops));
    return detail::verbind(begrens(p));
}

} // namespace wkern
