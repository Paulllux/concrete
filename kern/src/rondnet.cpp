// Net van een B-rep met ronde randen: stroken, kolommen en gesloten waaiers.
#include "rond.h"
#include "netinstelling.h"
#include <algorithm>
#include <cmath>
#include <map>
#include <stdexcept>
#include <utility>
#include "wis.h"

namespace wkern {
namespace {

using Monster = std::array<double, 3>;
using Tak = std::array<Maat, 4>;

void orden(std::vector<double>& rij) {
    std::stable_sort(rij.begin(), rij.end());
    rij.erase(std::unique(rij.begin(), rij.end()), rij.end());
}

// Elke open strook heeft twee randen en twee, soms puntvormige, kolommen.
struct Rand { Id a, b; int tak; bool heen; };
struct Knoop { double v; Id punt; int zin; };
using Kolom = std::vector<Knoop>;

class Stroken {
    Net& net;
    const std::vector<Monster>& p;
    const int u, v;
    std::vector<Rand> randen;
    std::map<std::pair<double, double>, Kolom> kolommen;
    std::vector<Id> links, rechts;

    Kolom& kolom(Id a) {
        // De twee halve mantels delen de kolommen op de extremen.
        return kolommen[{p[a][u], v == 1 ? p[a][2] : 0.}];
    }

    void langs(Id a, Id b, int zin, std::vector<Id>& rij) {
        rij.clear();
        rij.push_back(a);
        if (a == b) return;
        if (!(p[a][v] < p[b][v])) throw std::logic_error("gekruiste netranden");
        auto& k = kolom(a);
        auto i = std::upper_bound(k.begin(), k.end(), p[a][v],
            [](double s, const Knoop& t) { return s < t.v; });
        while (i != k.end() && i->v < p[b][v]) {
            const auto hoogte = i->v;
            Id punt = i->punt;
            do {
                if (i->zin == zin) punt = i->punt;
                ++i;
            } while (i != k.end() && i->v == hoogte);
            rij.push_back(punt);
        }
        rij.push_back(b);
    }

    void vul(const Rand& laag, const Rand& hoog) {
        if (p[laag.a][u] != p[hoog.a][u] || p[laag.b][u] != p[hoog.b][u] ||
            laag.tak != hoog.tak || laag.heen == hoog.heen)
            throw std::logic_error("onvolledige netstrook");
        const int zin = laag.heen ? 1 : -1;
        langs(laag.a, hoog.a, -zin, links);
        langs(laag.b, hoog.b, zin, rechts);
        // Rits de kolommen dicht langs de kortste diagonaal.
        std::size_t i = 0, j = 0;
        while (i + 1 < links.size() || j + 1 < rechts.size()) {
            Id a = links[i], b = rechts[j];
            const bool naar_links = j + 1 == rechts.size() ||
                (i + 1 < links.size() &&
                 std::abs(p[links[i + 1]][v] - p[b][v]) < std::abs(p[rechts[j + 1]][v] - p[a][v]));
            const Id c = naar_links ? links[++i] : rechts[++j];
            if (zin < 0) std::swap(a, b);
            net.driehoeken.push_back({a, b, c});
        }
    }

public:
    Stroken(Net& n, int as) : net(n), p(n.monsters), u(as == 0 ? 2 : 0), v(as == 1 ? 2 : 1) {}

    void voeg_toe(Id a, Id b, int tak) {
        if (p[a][u] == p[b][u]) {
            const int zin = p[a][v] < p[b][v] ? 1 : -1;
            kolom(a).push_back({p[a][v], a, zin});
            kolom(b).push_back({p[b][v], b, zin});
        } else {
            kolom(a).push_back({p[a][v], a, 0});
            kolom(b).push_back({p[b][v], b, 0});
            const bool heen = p[a][u] < p[b][u];
            if (!heen) std::swap(a, b);
            randen.push_back({a, b, tak, heen});
        }
    }

    void bedek() {
        for (auto& item : kolommen) {
            auto& rij = item.second;
            std::stable_sort(rij.begin(), rij.end(), [](const Knoop& a, const Knoop& b) { return a.v < b.v; });
        }
        std::stable_sort(randen.begin(), randen.end(), [&](const Rand& a, const Rand& b) {
            if (a.tak != b.tak) return a.tak < b.tak;
            if (p[a.a][u] != p[b.a][u]) return p[a.a][u] < p[b.a][u];
            if (p[a.a][v] != p[b.a][v]) return p[a.a][v] < p[b.a][v];
            return p[a.b][v] < p[b.b][v];
        });
        if (randen.size() % 2) throw std::logic_error("oneven aantal netranden");
        for (std::size_t i = 0; i < randen.size(); i += 2) vul(randen[i], randen[i + 1]);
    }
};

class Netbouwer {
    const BRep& grens;
    const double eenheid; // roosterstappen per µm
    Net net;
    std::vector<double> x, y, z;
    std::map<Tak, std::map<double, double>> boog;
    std::vector<std::vector<Id>> ribben;

    Tak sleutel(const Ribbe& r) const {
        const auto& c = r.kromme.cirkel;
        const int zin = net.monsters[r.a][0] > net.monsters[r.b][0] ? 1 : -1;
        return {c.x, c.z, c.r, zin * r.kromme.zin};
    }

    void verdeel() {
        for (const auto& k : grens.rond)
            net.monsters.push_back({k.x.waarde(), double(k.y), k.z.waarde()});
        for (const auto& r : grens.ribben) {
            const auto& a = net.monsters[r.a];
            const auto& b = net.monsters[r.b];
            const int as = r.kromme.as;
            if (as == 1) {
                // Een raaklijn kan midden in een zijvlak eindigen.
                if (grens.rondcontact) {
                    x.push_back(a[0]);
                    z.push_back(a[2]);
                    y.insert(y.end(), {a[1], b[1], (a[1] + b[1]) / 2});
                    for (Id h : {r.heen, r.terug}) {
                        const auto l = grens.halfribben[h].lus;
                        const auto& d = grens.vlakken[grens.lussen[l].vlak].drager;
                        if (d.as != 3) continue;
                        const auto& c = d.cirkel;
                        const int tak = a[2] < double(c.z) ? -1 : 1;
                        boog[{c.x,c.z,c.r,tak}][a[0]] = a[2];
                    }
                }
                continue;
            }
            const int i = as == 2 ? 2 : 0;
            auto& rij = i == 2 ? z : x;
            rij.push_back(a[i]);
            rij.push_back(b[i]);
            // Onderscheid parallelle contactribben en bogen van een lens.
            if (grens.rondcontact || as == 3) rij.push_back((a[i] + b[i]) / 2);
            if (as != 3) continue;
            const auto s = sleutel(r);
            auto& punten = boog[s];
            punten[a[0]] = a[2];
            punten[b[0]] = b[2];
        }
        constexpr double kwart = 1.57079632679489662;
        for (const auto& item : boog) {
            const auto& s = item.first;
            const double r = double(s[2]);
            // r * stap² / 8 <= 800 µm. Ruimte voor afronding van de x-snede.
            const int n = std::max(int(detail::netminimum(1.,16.)),int(std::ceil(kwart * std::sqrt(r / eenheid) / 80)));
            for (int i = 1; i < n; ++i) {
                const double h = r * wis::cos(kwart * i / n);
                const double dx = detail::fijn_net && r < 1000 ? h : std::round(h);
                x.push_back(double(s[0]) - dx);
                x.push_back(double(s[0]) + dx);
            }
        }
        orden(x);
        orden(y);
        orden(z);
    }

    // Dezelfde projectie en knopen aan weerszijden van iedere ribbe.
    void bemonster(const Ribbe& r) {
        auto& rij = ribben.emplace_back();
        const int as = r.kromme.as;
        const int i = as == 3 ? 0 : as;
        const bool keer = net.monsters[r.a][i] > net.monsters[r.b][i];
        const Id a = keer ? r.b : r.a, b = keer ? r.a : r.b;
        Monster punt = net.monsters[a];
        const double eind = net.monsters[b][i];
        if (!(punt[i] < eind)) throw std::logic_error("ribbe verdwijnt in het net");
        rij.push_back(a);
        const auto& sneden = i == 0 ? x : i == 1 ? y : z;
        const auto s = sleutel(r);
        const auto* punten = as == 3 ? &boog.at(s) : nullptr;
        auto it = std::upper_bound(sneden.begin(), sneden.end(), punt[i]);
        for (; it != sneden.end() && *it < eind; ++it) {
            punt[i] = *it;
            if (punten) {
                // Neem eerder afgeronde snijpunten op alle diepten over.
                const auto k = punten->find(*it);
                if (k != punten->end()) punt[2] = k->second;
                else {
                    const double l = double(s[0]) - double(s[2]), h = double(s[0]) + double(s[2]);
                    punt[2] = double(s[1]) + double(s[3]) * std::sqrt((*it - l) * (h - *it));
                }
            }
            rij.push_back(Id(net.monsters.size()));
            net.monsters.push_back(punt);
        }
        rij.push_back(b);
        if (keer) std::reverse(rij.begin(), rij.end());
        if (as == 3) {
            const double straal = double(r.kromme.cirkel.r);
            for (std::size_t j = 1; j < rij.size(); ++j) {
                const auto& p = net.monsters[rij[j - 1]];
                const auto& q = net.monsters[rij[j]];
                const double dx = p[0] - q[0], dz = p[2] - q[2];
                const double e = 1000 * eenheid;
                if (straal > e && dx * dx + dz * dz > 4 * e * (2 * straal - e))
                    throw std::logic_error("koordefout groter dan 1 mm");
            }
        }
    }

    void bedek(const Vlak& vlak) {
        Stroken stroken(net, vlak.drager.as);
        for (Id l : vlak.lussen) {
            const auto start = grens.lussen[l].begin;
            Id i = start;
            do {
                const auto& h = grens.halfribben[i];
                const auto& r = grens.ribben[h.ribbe];
                const auto& rij = ribben[h.ribbe];
                const int tak = vlak.drager.as == 3 ? int(sleutel(r)[3]) : 0;
                for (std::size_t j = 1; j < rij.size(); ++j) {
                    Id a = rij[j - 1], b = rij[j];
                    if (h.begin != r.a) std::swap(a, b);
                    stroken.voeg_toe(a, b, tak);
                }
                i = h.volgende;
            } while (i != start);
        }
        stroken.bedek();
    }

public:
    explicit Netbouwer(const BRep& b, Maat schaal = 1) : grens(b), eenheid(double(schaal)) {}
    Net maak() {
        verdeel();
        for (const auto& r : grens.ribben) bemonster(r);
        for (const auto& v : grens.vlakken) bedek(v);
        return std::move(net);
    }
};

bool ontaard(const Monster& a, const Monster& b, const Monster& c) {
    // Elke strookdriehoek heeft een askant. Vergelijk zonder aftrekking.
    for (int i = 0; i < 3; ++i) {
        const int j = (i + 1) % 3, k = (i + 2) % 3;
        if (a[i] == b[i] && a[j] == b[j])
            return a[k] == b[k] || (a[i] == c[i] && a[j] == c[j]);
        if (a[i] == c[i] && a[j] == c[j])
            return a[k] == c[k] || (a[i] == b[i] && a[j] == b[j]);
        if (b[i] == c[i] && b[j] == c[j])
            return b[k] == c[k] || (a[i] == b[i] && a[j] == b[j]);
    }
    for (int i = 0; i < 3; ++i) {
        const int j = (i + 1) % 3;
        if ((b[i] - a[i]) * (c[j] - a[j]) != (c[i] - a[i]) * (b[j] - a[j])) return false;
    }
    return true;
}

} // namespace

Net rondnet(const BRep& grens) {
    return Netbouwer(grens).maak();
}

Net rondnet(const BRep& grens, Maat eenheid) {
    if (eenheid <= 0) throw std::invalid_argument("ongeldige neteenheid");
    return Netbouwer(grens,eenheid).maak();
}

bool ronddicht(const Net& net) {
    const auto& p = net.monsters;
    const auto n = net.driehoeken.size();
    if (!n || n % 2 || n > geen / 3 || p.size() > geen) return false;
    for (const auto& a : p)
        for (double c : a) if (!std::isfinite(c)) return false;

    // Verzamel per knoop alle driehoekshoeken met die knoop als top.
    // Het nummer van een hoek is 3 maal het driehoeknummer plus zijn index.
    std::vector<Id> eerste(p.size(), geen), vorige(3 * n);
    Id nr = 0;
    for (const auto& t : net.driehoeken) {
        for (Id i : t) if (i >= p.size()) return false;
        if (ontaard(p[t[0]], p[t[1]], p[t[2]])) return false;
        for (Id i : t) {
            vorige[nr] = eerste[i];
            eerste[i] = nr++;
        }
    }

    // Rond u levert elke georiënteerde driehoek (u,v,w) een stap v -> w.
    // Eén cyclus door alle stappen betekent zowel één gesloten waaier als
    // precies één kant u -> v en één kant v -> u voor iedere buur v.
    std::vector<Id> volg(p.size(), geen);
    for (Id hoek : eerste) {
        if (hoek == geen) return false;
        Id begin = geen, aantal = 0;
        for (Id i = hoek; i != geen; i = vorige[i]) {
            const auto& t = net.driehoeken[i / 3];
            const Id v = t[(i + 1) % 3], w = t[(i + 2) % 3];
            if (volg[v] != geen) return false;
            volg[v] = w;
            begin = v;
            ++aantal;
        }
        Id v = begin;
        for (Id i = 0; i < aantal; ++i) {
            Id w = volg[v];
            if (w == geen) return false;
            volg[v] = geen;
            v = w;
        }
        if (v != begin) return false;
    }
    return true;
}

} // namespace wkern
