// Toets op de topologie van een B-rep: halfribben, lussen en één waaier per knoop.
#include "rond.h"

#include <algorithm>

namespace wkern {

std::string toets(const BRep& b) {
    if (b.vrij) return vrij::toets(b);
    if (!b.exact.empty()) return maltoets(b);
    if (b.contact || b.rondcontact) return "niet-variëteit";
    const bool rond = !b.rond.empty();
    const auto& p = b.punten;
    const auto aantal = rond ? b.rond.size() : p.size();
    const auto& h = b.halfribben;
    const auto& v = b.vlakken;
    if (b.schillen.empty()) return "lege grens";
    if (std::max({aantal, b.ribben.size(), h.size(), b.lussen.size(), v.size(),
                  b.schillen.size()}) > geen) return "te veel elementen";

    // Elke ribbe wijst twee unieke, tegengestelde halfribben aan.
    if (h.size() != 2 * b.ribben.size()) return "aantal halfribben";
    for (Id i = 0; i < b.ribben.size(); ++i) {
        const auto& e = b.ribben[i];
        if (e.a >= aantal || e.b >= aantal || e.heen >= h.size() || e.terug >= h.size())
            return "ongeldige ribbeverwijzing";
        const auto& a = h[e.heen];
        const auto& d = h[e.terug];
        if (a.ribbe != i || d.ribbe != i || a.tegen != e.terug || d.tegen != e.heen ||
            a.begin != e.a || d.begin != e.b) return "verkeerde halfribben";
        if (rond) {
            if (!detail::juiste_ribbe(b,e)) return "ongeldige lijn of boog";
            continue;
        }
        if (e.kromme.as < 0 || e.kromme.as > 2) return "ongeldige ribbeas";
        for (int k = 0; k < 3; ++k)
            if ((p[e.a][k] != p[e.b][k]) != (e.kromme.as == k)) return "ongeldige lijnribbe";
    }

    std::vector<Id> eerste(aantal, geen);
    std::vector<bool> bezocht(h.size());
    std::size_t nv = 0, nl = 0, nh = 0;
    for (Id s = 0; s < b.schillen.size(); ++s) {
        const auto& schil = b.schillen[s];
        std::int64_t euler = 0;
        Id rechts = geen;
        for (Id f : schil.vlakken) {
            if (f >= v.size() || v[f].schil != s) return "verkeerde schilverwijzing";
            ++nv;
            const auto& vlak = v[f];
            const int as = vlak.drager.as;
            if (as < 0 || as > (rond ? 3 : 2) || (vlak.zin != 1 && vlak.zin != -1)) return "ongeldige drager";
            if (vlak.lussen.empty()) return "vlak zonder buitenlus";
            if (as == (rond ? 1 : 0) && (rechts == geen || vlak.drager.peil > v[rechts].drager.peil))
                rechts = f;
            int u = (as + 1) % 3, w = (as + 2) % 3;
            euler += 2 - std::int64_t(vlak.lussen.size());
            Geheel oppervlak;
            for (Id l : vlak.lussen) {
                if (l >= b.lussen.size() || b.lussen[l].vlak != f) return "verkeerde lusverwijzing";
                ++nl;
                Id start = b.lussen[l].begin, i = start;
                Geheel deel;
                do {
                    if (i >= h.size() || bezocht[i] || h[i].lus != l) return "gebroken lus";
                    bezocht[i] = true;
                    ++nh;
                    Id a = h[i].begin, d = h[h[i].tegen].begin, j = h[i].volgende;
                    if (j >= h.size() || h[j].begin != d) return "open lus";
                    if (rond ? !detail::juiste_drager(b,vlak,i) : p[a][as] != vlak.drager.peil)
                        return "punt buiten drager";
                    if (eerste[a] == geen) {
                        eerste[a] = i;
                        ++euler;
                    }
                    if (a < d) --euler;
                    if (!rond && p[a][w] != p[d][w]) deel += Geheel(p[a][u]) * (Geheel(p[d][w]) - p[a][w]);
                    i = j;
                } while (i != start);
                if (as == 3) continue;
                if ((rond ? detail::luszin(b,l) : deel.teken()) != (l == vlak.lussen.front() ? vlak.zin : -vlak.zin))
                    return "verkeerde lusoriëntatie";
                oppervlak += deel;
            }
            if (!rond && oppervlak.teken() != vlak.zin) return "ongeldig vlakoppervlak";
        }
        if (rechts == geen || v[rechts].zin != (schil.holte ? -1 : 1)) return "verkeerde schiloriëntatie";
        if (euler > 2 || euler % 2) return "Eulergetal van schil";
    }
    if (nv != v.size() || nl != b.lussen.size() || nh != h.size()) return "los grensstuk";

    // Tegen en volgende zijn nu permutaties. Eén cyclus per punt.
    for (Id start : eerste) {
        if (start == geen) return "los punt";
        Id i = start;
        do {
            --nh;
            i = h[h[i].tegen].volgende;
        } while (i != start);
    }
    if (nh) return "meerdere waaiers bij punt";
    auto dubbel = [](auto uniek) {
        std::stable_sort(uniek.begin(), uniek.end());
        return std::adjacent_find(uniek.begin(), uniek.end()) != uniek.end();
    };
    if (rond ? dubbel(b.rond) : dubbel(p)) return "dubbel punt";

    std::vector<bool> bereikt(v.size());
    std::vector<Id> stapel;
    for (const auto& schil : b.schillen) {
        stapel.push_back(schil.vlakken.front());
        bereikt[stapel.back()] = true;
        std::size_t bezocht_in_schil = 0;
        while (!stapel.empty()) {
            Id f = stapel.back();
            stapel.pop_back();
            ++bezocht_in_schil;
            Id onder = geen, boven = geen;
            auto peil = [&](Id i) { return b.rond[h[i].begin].y; };
            for (Id l : v[f].lussen) {
                Id i = b.lussen[l].begin;
                do {
                    Id buur = b.lussen[h[h[i].tegen].lus].vlak;
                    if (v[buur].schil != v[f].schil) return "ribbe tussen schillen";
                    const auto& d = v[f].drager;
                    if (v[buur].drager.as == d.as && (d.as != 3 || d.cirkel == v[buur].drager.cirkel))
                        return "interne naad";
                    if (d.as == 3) {
                        const auto& r = b.ribben[h[i].ribbe];
                        if (r.kromme.as == 3) {
                            if (v[buur].drager.as != 1) return "boog zonder kap";
                            if (onder == geen || peil(i) < peil(onder)) onder = i;
                            if (boven == geen || peil(i) > peil(boven)) boven = i;
                        }
                    }
                    if (!bereikt[buur]) {
                        bereikt[buur] = true;
                        stapel.push_back(buur);
                    }
                    i = h[i].volgende;
                } while (i != b.lussen[l].begin);
            }
            if (v[f].drager.as == 3) {
                auto zin = [&](Id i) {
                    const auto& r = b.ribben[h[i].ribbe];
                    return (r.heen == i ? 1 : -1)*r.kromme.zin;
                };
                if (onder == geen || zin(onder) != -v[f].zin || zin(boven) != v[f].zin)
                    return "verkeerde manteloriëntatie";
            }
        }
        if (bezocht_in_schil != schil.vlakken.size()) return "onsamenhangende schil";
    }
    return {};
}

}
