// Triangulatie van een B-rep tot een gesloten net, en de toets daarop.
#include "rond.h"
#include <algorithm>
#include <set>
#include <stdexcept>
#include <utility>

namespace wkern {
namespace {

using Positie = std::array<Id, 3>;
using Sneden = std::array<std::vector<Maat>, 3>;

Sneden verdeel(const BRep& grens) {
    Sneden assen;
    for (const auto& p : grens.punten)
        for (int k = 0; k < 3; ++k) assen[k].push_back(p[k]);

    if (grens.contact) {
        // Onderscheid parallelle topologische ribben met dezelfde eindpunten.
        std::set<std::pair<Id, Id>> gezien;
        for (const auto& r : grens.ribben) {
            if (gezien.insert(std::minmax(r.a, r.b)).second) continue;
            const auto& a = grens.punten[r.a];
            const auto& b = grens.punten[r.b];
            const int k = r.kromme.as;
            const auto [laag, hoog] = std::minmax(a[k], b[k]);
            const auto lengte = std::uint64_t(hoog) - std::uint64_t(laag);
            if (lengte > 1) assen[k].push_back(laag + Maat(lengte / 2));
        }
    }
    for (auto& rij : assen) {
        std::stable_sort(rij.begin(), rij.end());
        rij.erase(std::unique(rij.begin(), rij.end()), rij.end());
    }
    return assen;
}

class Netbouwer {
    const BRep& grens;
    Sneden assen;
    Net net;
    std::vector<Positie> plaatsen;
    std::vector<std::vector<Id>> monsters;

    // Beide buurvlakken nemen dezelfde knopen van elke ribbe over.
    void bemonster() {
        net.punten = grens.punten;
        for (const auto& p : grens.punten) {
            Positie plaats;
            for (int k = 0; k < 3; ++k) {
                const auto& rij = assen[k];
                plaats[k] = Id(std::lower_bound(rij.begin(), rij.end(), p[k]) - rij.begin());
            }
            plaatsen.push_back(plaats);
        }
        for (const auto& r : grens.ribben) {
            auto& rij = monsters.emplace_back();
            Punt p = grens.punten[r.a];
            const int k = r.kromme.as;
            const Id a = plaatsen[r.a][k], b = plaatsen[r.b][k];
            rij.push_back(a < b ? r.a : r.b);
            for (Id i = std::min(a, b) + 1; i < std::max(a, b); ++i) {
                p[k] = assen[k][i];
                rij.push_back(Id(net.punten.size()));
                net.punten.push_back(p);
            }
            rij.push_back(a < b ? r.b : r.a);
        }
    }

    template<class F>
    void langs(const Vlak& vlak, F bezoek) const {
        for (Id l : vlak.lussen) {
            const Id start = grens.lussen[l].begin;
            Id i = start;
            do {
                const auto& h = grens.halfribben[i];
                bezoek(h);
                i = h.volgende;
            } while (i != start);
        }
    }

    void bedek(const Vlak& vlak) {
        const int as = vlak.drager.as, u = (as + 1) % 3, v = (as + 2) % 3;
        Id links = geen, rechts = 0, onder = geen, boven = 0;
        langs(vlak, [&](const Halfribbe& h) {
            const auto& p = plaatsen[h.begin];
            links = std::min(links, p[u]);
            rechts = std::max(rechts, p[u]);
            onder = std::min(onder, p[v]);
            boven = std::max(boven, p[v]);
        });
        const std::size_t breedte = rechts - links + 1;
        std::vector<Id> knopen(breedte * (boven - onder + 1), geen);
        struct Snede { Id u, laag, hoog; };
        std::vector<std::vector<Snede>> stroken(boven - onder);
        auto index = [&](Id i, Id j) { return (j - onder) * breedte + (i - links); };
        langs(vlak, [&](const Halfribbe& h) {
            const auto& rij = monsters[h.ribbe];
            auto p = plaatsen[rij.front()];
            const bool verticaal = p[u] == plaatsen[rij.back()][u];
            for (std::size_t k = 0; k < rij.size(); ++k) {
                knopen[index(p[u], p[v])] = rij[k];
                if (verticaal && k + 1 < rij.size())
                    stroken[p[v] - onder].push_back({p[u], rij[k], rij[k + 1]});
                ++p[verticaal ? v : u];
            }
        });
        auto punt = [&](Id i, Id j) {
            Id& id = knopen[index(i, j)];
            if (id == geen) {
                Punt p;
                p[as] = vlak.drager.peil;
                p[u] = assen[u][i];
                p[v] = assen[v][j];
                id = Id(net.punten.size());
                net.punten.push_back(p);
            }
            return id;
        };
        // Even-oneven per open strook, inclusief alle gaten.
        for (Id j = onder; j < boven; ++j) {
            auto& sneden = stroken[j - onder];
            std::stable_sort(sneden.begin(), sneden.end(),
                      [](const Snede& a, const Snede& b) { return a.u < b.u; });
            if (sneden.size() % 2) throw std::logic_error("oneven aantal snijpunten");
            for (std::size_t k = 0; k < sneden.size(); k += 2) {
                // Behoud bij contact de eigen knoop van elke rand.
                const auto& l = sneden[k];
                const auto& r = sneden[k + 1];
                for (Id i = l.u; i < r.u; ++i) {
                    const Id a = i == l.u ? l.laag : punt(i, j);
                    const Id c = i + 1 == r.u ? r.hoog : punt(i + 1, j + 1);
                    Id b = i + 1 == r.u ? r.laag : punt(i + 1, j);
                    Id d = i == l.u ? l.hoog : punt(i, j + 1);
                    if (vlak.zin < 0) std::swap(b, d);
                    net.driehoeken.push_back({a, b, c});
                    net.driehoeken.push_back({a, c, d});
                }
            }
        }
    }

public:
    explicit Netbouwer(const BRep& b) : grens(b), assen(verdeel(b)) {}
    Net maak() {
        bemonster();
        for (const auto& v : grens.vlakken) bedek(v);
        return std::move(net);
    }
};

bool ontaard(const Punt& a, const Punt& b, const Punt& c) {
    for (int i = 0; i < 3; ++i) {
        const int j = (i + 1) % 3;
        if (a[i] == b[i] && a[i] == c[i]) continue;
        const auto links = (Geheel(b[i]) - a[i]) * (Geheel(c[j]) - a[j]);
        const auto rechts = (Geheel(b[j]) - a[j]) * (Geheel(c[i]) - a[i]);
        if ((links - rechts).teken()) return false;
    }
    return true;
}

struct Kant {
    std::uint64_t sleutel;
    bool heen;
};

} // namespace

Net trianguleer(const BRep& grens) {
    if (grens.vrij) return vrij::trianguleer(grens);
    if (!grens.exact.empty()) return malnet(grens);
    if (!grens.rond.empty()) return rondnet(grens);
    return Netbouwer(grens).maak();
}

bool gesloten(const Net& net) {
    if (net.leeg_lichaam) return net.punten.empty() && net.monsters.empty() && net.driehoeken.empty();
    if (!net.monsters.empty()) return ronddicht(net);
    if (net.driehoeken.empty()) return false;
    std::vector<Kant> kanten;
    kanten.reserve(net.driehoeken.size() * 3);
    const auto& p = net.punten;
    for (const auto& t : net.driehoeken) {
        for (Id i : t) if (i >= p.size()) return false;
        if (ontaard(p[t[0]], p[t[1]], p[t[2]])) return false;
        for (int i = 0; i < 3; ++i) {
            Id a = t[i], b = t[(i + 1) % 3];
            const auto [laag, hoog] = std::minmax(a, b);
            kanten.push_back({(std::uint64_t(laag) << 32) | hoog, a < b});
        }
    }
    std::stable_sort(kanten.begin(), kanten.end(), [](const Kant& a, const Kant& b) {
        return a.sleutel < b.sleutel;
    });
    if (kanten.size() % 2) return false;
    for (std::size_t i = 0; i < kanten.size(); i += 2) {
        if (kanten[i].sleutel != kanten[i + 1].sleutel || kanten[i].heen == kanten[i + 1].heen ||
            (i && kanten[i].sleutel == kanten[i - 1].sleutel)) return false;
    }
    return true;
}

} // namespace wkern
