// Verbinden van huidstukken (recht en rond) tot een B-rep met gedeelde ribben.
#include "rond.h"
#include <algorithm>
#include <numeric>
#include <stdexcept>
#include <utility>
#include <type_traits>

namespace wkern::detail {
namespace {

class Groepen {
    std::vector<Id> ouder;
public:
    explicit Groepen(std::size_t n) : ouder(n) {
        std::iota(ouder.begin(), ouder.end(), Id(0));
    }
    Id groep(Id a) {
        while (a != ouder[a]) {
            ouder[a] = ouder[ouder[a]];
            a = ouder[a];
        }
        return a;
    }
    void voeg_samen(Id a, Id b) { ouder[groep(a)] = groep(b); }
};

struct Segment { std::uint64_t sleutel; Id stap; };

template<class H> class Verbinder {
    static constexpr bool rond = std::is_same_v<H, RondeHuid>;
    const H& huid;
    const std::vector<Stap>& stap;
    BRep b;
    Groepen delen;
    std::vector<Id> tegen, vlak, helft;

    const Stuk& stuk(Id h) const { return huid.stukken[stap[h].stuk]; }
    Id eind(Id h) const { return stap[stap[h].volgende].begin; }
    Id vlak_van(Id h) const { return vlak[stap[h].stuk]; }
    bool naad(Id h) const { return vlak_van(h) == vlak_van(tegen[h]); }

    auto& contact() {
        if constexpr (rond) return b.rondcontact;
        else return b.contact;
    }
    auto& punten() {
        if constexpr (rond) return b.rond;
        else return b.punten;
    }
    Id spoor(Id h) const {
        if constexpr (rond) return huid.sporen[h].rand;
        else return 0;
    }

    void verbind_randen() {
        std::vector<Segment> lijst;
        lijst.reserve(stap.size());
        for (Id h = 0; h < stap.size(); ++h) {
            auto [a, d] = std::minmax({stap[h].begin, eind(h)});
            lijst.push_back({(std::uint64_t(a) << 32) | d, h});
        }
        std::stable_sort(lijst.begin(), lijst.end(), [&](const Segment& a, const Segment& d) {
            if constexpr (rond) {
                if (a.sleutel == d.sleutel) {
                    if (spoor(a.stap) != spoor(d.stap)) return spoor(a.stap) < spoor(d.stap);
                    return huid.sporen[a.stap].rang < huid.sporen[d.stap].rang;
                }
            }
            return a.sleutel < d.sleutel;
        });
        for (std::size_t i = 0, j; i < lijst.size(); i = j) {
            j = i + 1;
            while (j < lijst.size() && lijst[j].sleutel == lijst[i].sleutel
                   && spoor(lijst[j].stap) == spoor(lijst[i].stap)) ++j;
            const bool raak = j - i > 2 && !((j - i) % 2);
            if (raak) {
                const Id h = lijst[i].stap;
                const auto& p = std::min(huid.punten[stap[h].begin], huid.punten[eind(h)]);
                if (!contact() || p < *contact()) contact() = p;
            } else if (j - i != 2) throw std::logic_error("onvolledige profielrand");

            for (auto k = i; k < j; ++k) {
                const Id h = lijst[k].stap;
                if (tegen[h] != geen) continue;
                for (auto m = k + 1; m < j; ++m) {
                    const Id t = lijst[m].stap;
                    if (tegen[t] != geen || stap[t].begin != eind(h)) continue;
                    if (raak) {
                        if constexpr (rond) {
                            if (spoor(h) == geen) {
                                // Rond de y-as volgt de volle sector op de stijgende zijde.
                                bool stijgt = huid.punten[eind(h)].y > huid.punten[stap[h].begin].y;
                                if (stijgt ? m != k+1 : k != i || m != j-1) continue;
                            } else if (!huid.zelfde_sector(h,t)) continue;
                        } else if (!huid.zelfde_sector(h,t)) continue;
                    }
                    tegen[h] = t;
                    tegen[t] = h;
                    if (stuk(h).sluit_aan(stuk(t)))
                        delen.voeg_samen(stap[h].stuk, stap[t].stuk);
                    break;
                }
                if (tegen[h] == geen) throw std::logic_error("ongepaarde profielrand");
            }
        }
        for (Id i = 0; i < huid.stukken.size(); ++i) {
            const Id wortel = delen.groep(i);
            if (vlak[wortel] == geen) {
                const auto& deel = huid.stukken[wortel];
                vlak[wortel] = Id(b.vlakken.size());
                b.vlakken.push_back({deel.drager, deel.zin, geen, {}});
            }
            vlak[i] = vlak[wortel];
        }
    }

    void waaiers() {
        std::vector<unsigned char> bezocht(stap.size()), bekend(huid.punten.size());
        std::vector<Id> totaal;
        if constexpr (rond) {
            totaal.resize(huid.punten.size());
            for (const auto& s : stap) ++totaal[s.begin];
        }
        for (Id start = 0; start < stap.size(); ++start) {
            if (bezocht[start]) continue;
            const Id punt = stap[start].begin;
            if (bekend[punt] && !contact()) contact() = huid.punten[punt];
            bekend[punt] = 1;
            Id h = start;
            int graad = 0;
            Id aantal = 0;
            bool behouden = false;
            do {
                ++aantal;
                bezocht[h] = 1;
                if (!naad(h)) {
                    ++graad;
                    if constexpr (rond) behouden |= huid.behoud(h);
                }
                h = stap[tegen[h]].volgende;
            } while (h != start);
            // Bewaar een geïsoleerd raakpunt op beide contouren.
            if constexpr (rond) behouden |= aantal != totaal[punt];
            if (graad == 0 || (graad == 2 && !behouden)) continue;
            const Id v = Id(punten().size());
            punten().push_back(huid.punten[punt]);
            do {
                if (!naad(h)) {
                    helft[h] = Id(b.halfribben.size());
                    b.halfribben.push_back({v, geen, geen, geen, geen});
                }
                h = stap[tegen[h]].volgende;
            } while (h != start);
        }
    }

    void ribben() {
        auto& rij = b.halfribben;
        for (Id begin = 0; begin < stap.size(); ++begin) {
            if (helft[begin] == geen) continue;
            Id h = begin, laatste;
            do {
                laatste = h;
                h = stap[h].volgende;
                while (naad(h)) h = stap[tegen[h]].volgende;
            } while (helft[h] == geen);
            auto& helft_heen = rij[helft[begin]];
            helft_heen.volgende = helft[h];
            helft_heen.tegen = helft[tegen[laatste]];
            if (helft_heen.tegen == geen) throw std::logic_error("afgebroken ribbe");
            if (helft_heen.ribbe == geen) {
                auto& terug = rij[helft_heen.tegen];
                helft_heen.ribbe = terug.ribbe = Id(b.ribben.size());
                b.ribben.push_back({helft_heen.begin, terug.begin, helft[begin], helft_heen.tegen,
                                    huid.kromme(begin)});
            }
        }
    }

    void lussen() {
        for (Id i = 0; i < stap.size(); ++i) {
            const Id start = helft[i];
            if (start == geen || b.halfribben[start].lus != geen) continue;
            const Id f = vlak_van(i), l = Id(b.lussen.size());
            b.lussen.push_back({start, f});
            Id h = start;
            do {
                b.halfribben[h].lus = l;
                h = b.halfribben[h].volgende;
            } while (h != start);
            auto& v = b.vlakken[f];
            v.lussen.push_back(l);
            if (v.lussen.size() > 1 && buitenlus(b, l))
                std::swap(v.lussen.front(), v.lussen.back());
        }
    }

    void schillen() {
        Groepen groepen(b.vlakken.size());
        for (const auto& ribbe : b.ribben) {
            const auto links = b.halfribben[ribbe.heen].lus;
            const auto rechts = b.halfribben[ribbe.terug].lus;
            groepen.voeg_samen(b.lussen[links].vlak, b.lussen[rechts].vlak);
        }
        for (Id i = 0; i < b.vlakken.size(); ++i) {
            auto& s = b.vlakken[groepen.groep(i)].schil;
            if (s == geen) {
                s = Id(b.schillen.size());
                b.schillen.emplace_back();
            }
            b.vlakken[i].schil = s;
            b.schillen[s].vlakken.push_back(i);
        }
        for (auto& schil : b.schillen) schil.holte = holte(b, schil);
    }

public:
    explicit Verbinder(const H& h) : huid(h), stap(h.stappen), delen(h.stukken.size()),
        tegen(stap.size(), geen), vlak(h.stukken.size(), geen), helft(stap.size(), geen) {}

    BRep maak() {
        verbind_randen();
        punten().reserve(std::min(huid.punten.size(),3*b.vlakken.size()));
        b.halfribben.reserve(6*b.vlakken.size());
        waaiers();
        b.ribben.reserve(b.halfribben.size()/2);
        ribben();
        lussen();
        schillen();
        return std::move(b);
    }
};

} // namespace

BRep verbind(const Huid& huid) {
    return Verbinder<Huid>(huid).maak();
}

BRep verbind(const RondeHuid& huid) {
    return Verbinder<RondeHuid>(huid).maak();
}

bool RondeHuid::behoud(Id h) const {
    const auto& k = sporen[h].kromme;
    if (k.as != 3) return false;
    const auto& p = punten[stappen[h].begin];
    return !vergelijk(p.x,k.cirkel.x) || !vergelijk(p.z,k.cirkel.z);
}

bool RondeHuid::zelfde_sector(Id i, Id j) const {
    if (stukken[stappen[i].stuk].drager.as != 1) std::swap(i,j);
    auto& kap = stukken[stappen[i].stuk];
    if (kap.drager.as != 1 || stukken[stappen[j].stuk].drager.as == 1) return false;
    const Id na = stappen[stappen[j].volgende].volgende;
    return (punten[stappen[na].begin].y > kap.drager.peil) == (kap.zin < 0);
}

} // namespace wkern::detail
