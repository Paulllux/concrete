// Exacte inhoud van een B-rep met rechte en ronde profielen, met bewezen grenzen.
#include "rond.h"

#include <cmath>
#include <stdexcept>
#include <utility>

namespace wkern {
namespace {

// Gesloten grenzen met een gemeenschappelijke, impliciete noemer.
struct Bereik { Geheel laag, hoog; };

Bereik operator+(const Bereik& a, const Bereik& b) {
    return {a.laag + b.laag, a.hoog + b.hoog};
}

Bereik operator-(const Bereik& a, const Bereik& b) {
    return {a.laag - b.hoog, a.hoog - b.laag};
}

Bereik operator*(const Bereik& a, const Geheel& b) {
    if (b.teken() < 0) return {a.hoog * b, a.laag * b};
    return {a.laag * b, a.hoog * b};
}

Bereik maal(const Bereik& a, const Bereik& b) {
    if (!(a.hoog - a.laag).teken()) return b * a.laag;
    if (!(b.hoog - b.laag).teken()) return a * b.laag;
    auto v = b * a.laag;
    auto w = b * a.hoog;
    if ((w.laag - v.laag).teken() < 0) v.laag = std::move(w.laag);
    if ((w.hoog - v.hoog).teken() > 0) v.hoog = std::move(w.hoog);
    return v;
}

// Teller van (a+b√c)/d met noemer d·2^p.
Bereik teller(const Wortel& t, std::size_t p) {
    auto a = t.a.schuif(p);
    if (!t.b.teken() || !t.c.teken()) return {a, a};
    const auto c = t.c.schuif(2 * p);
    auto w = c.wortel_vloer();
    a += t.b * w;
    if (!(w * w - c).teken()) return {a, a};
    if (t.b.teken() < 0) return {a + t.b, a};
    return {a, a + t.b};
}

Bereik maat(const Wortel& t, std::size_t p) {
    auto b = teller(t, p);
    if (!(t.d - 1).teken()) return b;
    return {b.laag.deel_vloer(t.d), -(-b.hoog).deel_vloer(t.d)};
}

// 0 ≤ a/b ≤ 1/2. Na elke stap omsluit macht de volgende oneven macht.
Bereik atan_klein(const Geheel& a, const Geheel& b, std::size_t p) {
    if (!a.teken()) return {};
    const auto x = a.schuif(p).deel_vloer(b);
    const auto kwadraat = x * x;
    Bereik macht{x, x};
    Bereik som{0, 1}; // atan' ≤ 1, dus hoogstens één eenheid voor de deling.
    bool plus = true;
    for (Geheel k = 1; ; k += 2) {
        if ((macht.hoog - 1).teken() <= 0) {
            // De alternerende rest past binnen de eerstvolgende term.
            if (plus) som.hoog += macht.hoog;
            else som.laag -= macht.hoog;
            return som;
        }
        Bereik term{macht.laag.deel_vloer(k), -(-macht.hoog).deel_vloer(k)};
        som = plus ? som + term : som - term;
        plus = !plus;
        macht.laag = (macht.laag * kwadraat).rechts_vloer(2 * p);
        macht.hoog = -(-macht.hoog * kwadraat).rechts_vloer(2 * p);
    }
}

Bereik pi_vierde(std::size_t p) {
    return atan_klein(1, 5, p) * 4 - atan_klein(1, 239, p);
}

// atan2(s,c) in het eerste kwadrant.
Bereik hoek(const Geheel& s, const Geheel& c, const Bereik& k, std::size_t p) {
    if (!s.teken() && !c.teken()) return {0, k.hoog * 2};
    if ((s * 2 - c).teken() <= 0) return atan_klein(s, c, p);
    if ((c * 2 - s).teken() <= 0) return k * 2 - atan_klein(c, s, p);
    if ((s - c).teken() >= 0) return k + atan_klein(s - c, s + c, p);
    return k - atan_klein(c - s, s + c, p);
}

struct Positie { Bereik x, z; };

struct Hoeken {
    std::size_t p;
    Bereik k;
    Geheel kwarten;

    Bereik boog(const Positie& a, const Positie& b, const Cirkel& c, int zin, const Geheel& gewicht) {
        const auto x = Geheel(c.x).schuif(p), z = Geheel(c.z).schuif(p);
        auto u = a.x - Bereik{x, x}, v = a.z - Bereik{z, z};
        auto w = b.x - Bereik{x, x}, t = b.z - Bereik{z, z};
        auto cosinus = maal(u, w) + maal(v, t);
        if (!cosinus.laag.teken() && !cosinus.hoog.teken()) {
            kwarten += gewicht;
            return {};
        }
        auto sinus = maal(u, t) - maal(v, w);
        if (zin < 0) sinus = sinus * -1;
        if (cosinus.hoog.teken() < 0 || sinus.hoog.teken() < 0)
            throw std::logic_error("boog buiten het kwadrant");
        if (cosinus.laag.teken() < 0) cosinus.laag = 0;
        if (sinus.laag.teken() < 0) sinus.laag = 0;
        auto onder = hoek(sinus.laag, cosinus.hoog, k, p);
        if ((sinus.hoog - sinus.laag).teken() || (cosinus.hoog - cosinus.laag).teken())
            onder.hoog = hoek(sinus.hoog, cosinus.laag, k, p).hoog;
        return onder * gewicht;
    }
};

// Tweemaal de flux van (0,y,0), met schaal 2^(2p).
Bereik flux(const BRep& grens, std::size_t p) {
    std::vector<Positie> punten;
    punten.reserve(grens.rond.size());
    for (const auto& v : grens.rond)
        punten.push_back({maat(v.x, p), maat(v.z, p)});
    static const Bereik eerste = pi_vierde(96);
    Hoeken hoeken{p, p == 96 ? eerste : pi_vierde(p), {}};
    Bereik som;
    for (const auto& vlak : grens.vlakken) {
        if (vlak.drager.as != 1 || !vlak.drager.peil) continue;
        const Geheel y = vlak.drager.peil;
        for (auto lus : vlak.lussen) {
            Id h = grens.lussen[lus].begin;
            do {
                const auto& helft = grens.halfribben[h];
                const auto& ribbe = grens.ribben[helft.ribbe];
                const auto& kromme = ribbe.kromme;
                const auto& a = punten[helft.begin];
                const auto& b = punten[grens.halfribben[helft.volgende].begin];
                if (kromme.as != 3) {
                    som = som + (maal(a.z, b.x) - maal(a.x, b.z)) * y;
                } else {
                    // ∫ z dx - x dz = cz Δx - cx Δz - r² Δφ.
                    const auto& c = kromme.cirkel;
                    auto recht = (b.x - a.x) * c.z - (b.z - a.z) * c.x;
                    const int zin = h == ribbe.heen ? kromme.zin : -kromme.zin;
                    const auto gewicht = y.schuif(p) * c.r * c.r * zin;
                    som = som + recht * y.schuif(p) - hoeken.boog(a, b, c, zin, gewicht);
                }
                h = helft.volgende;
            } while (h != grens.lussen[lus].begin);
        }
    }
    return som - hoeken.k * (hoeken.kwarten * 2);
}

using Ruimte = std::array<Bereik, 3>;

Bereik deel(Bereik b, Geheel d) {
    if (d.teken() < 0) {
        d = -d;
        b = {-b.hoog, -b.laag};
    }
    if (!(d - 1).teken()) return b;
    return {b.laag.deel_vloer(d), -(-b.hoog).deel_vloer(d)};
}

// Vlakboog min koorde, plus de flux over de aangrenzende mantel.
Bereik boogbijdrage(const Ruimte& a, const Ruimte& b, const Drager& vlak,
                    const Kromme& kromme, int zin, std::size_t p, const Bereik& kwart) {
    const int t = kromme.as - 5, u = (t + 1) % 3, v = (t + 2) % 3;
    const auto& c = kromme.cirkel;
    const auto& n = vlak.normaal;
    const Geheel d = vlak.peil, r2 = Geheel(c.r) * c.r;
    const auto h = d - Geheel(n[u]) * c.x - Geheel(n[v]) * c.z;
    const auto x = Geheel(c.x).schuif(p), y = Geheel(c.z).schuif(p);
    const auto U = a[u] - Bereik{x,x}, V = a[v] - Bereik{y,y};
    const auto W = b[u] - Bereik{x,x}, Z = b[v] - Bereik{y,y};

    // t = (h - nᵤU - nᵥV)/nₜ. Langs de vlakboog komt 2∫t(r² + c·(U,V)) dθ erbij.
    auto som = (maal(V,W) - maal(U,Z)) * d;
    if (h.teken()) {
        Hoeken hoeken{p, kwart, {}};
        const auto gewicht = (h * r2 * (3 * zin)).schuif(p);
        som = som + hoeken.boog({a[u],a[v]}, {b[u],b[v]}, c, zin, gewicht);
        if (hoeken.kwarten.teken()) som = som + kwart * (hoeken.kwarten * 2);
    }
    if (n[u] || n[v])
        som = som + ((W - U) * n[v] - (Z - V) * n[u]) * (r2 * 2).schuif(p);
    if (c.x || c.z) {
        const auto la = V * c.x - U * c.z, lb = Z * c.x - W * c.z;
        som = som + (lb - la) * h.schuif(p) + (maal(b[t],lb) - maal(a[t],la)) * n[t];
    }
    return deel(std::move(som), n[t]);
}

// Zesmaal de inhoud via de flux van 2(x,y,z), geschaald met 2^(2p).
Bereik malflux(const BRep& grens, std::size_t p, Id schil = geen) {
    std::vector<Ruimte> punten;
    punten.reserve(grens.exact.size());
    for (const auto& a : grens.exact)
        punten.push_back({maat(a[0],p), maat(a[1],p), maat(a[2],p)});
    static const Bereik eerste = pi_vierde(96);
    const auto kwart = p == 96 ? eerste : pi_vierde(p);
    Bereik som;
    for (const auto& vlak : grens.vlakken) {
        const auto& d = vlak.drager;
        if (schil != geen && vlak.schil != schil) continue;
        if (d.as != 4) continue;
        int t = 0;
        while (t < 3 && !d.normaal[t]) ++t;
        if (t == 3) throw std::logic_error("nulnormaal op vlak");
        const int u = (t + 1) % 3, v = (t + 2) % 3;
        Bereik koorden;
        for (auto lus : vlak.lussen) {
            Id h = grens.lussen[lus].begin;
            do {
                const auto& helft = grens.halfribben[h];
                const auto& r = grens.ribben[helft.ribbe];
                const auto& a = punten[helft.begin];
                const auto& b = punten[grens.halfribben[helft.volgende].begin];
                if (d.peil) koorden = koorden + (maal(a[u],b[v]) - maal(a[v],b[u]));
                if (r.kromme.as >= 5) {
                    const int zin = h == r.heen ? r.kromme.zin : -r.kromme.zin;
                    som = som + boogbijdrage(a, b, d, r.kromme, zin, p, kwart);
                }
                h = helft.volgende;
            } while (h != grens.lussen[lus].begin);
        }
        if (d.peil) som = som + deel(koorden * d.peil, d.normaal[t]);
    }
    // Op de hoeknaad heffen de twee tegengestelde vlaksegmenten elkaar op.
    auto drager = [&](Id h) -> const Drager& {
        return grens.vlakken[grens.lussen[grens.halfribben[h].lus].vlak].drager;
    };
    for (const auto& r : grens.ribben) {
        if (r.kromme.as < 5) continue;
        if (schil != geen && grens.vlakken[grens.lussen[grens.halfribben[r.heen].lus].vlak].schil != schil)
            continue;
        const auto& heen = drager(r.heen);
        const auto& terug = drager(r.terug);
        if (heen.as < 5 || terug.as < 5 || heen.as == terug.as) continue;
        const auto k = malboog(r.kromme, heen), l = malboog(r.kromme, terug);
        som = som + boogbijdrage(punten[r.b], punten[r.a], r.kromme.vlak, k, -k.zin, p, kwart)
                  + boogbijdrage(punten[r.a], punten[r.b], r.kromme.vlak, l, l.zin, p, kwart);
    }
    return som;
}

// Exacte gelijkstand bij rationele veelvlakken met niet-dyadische hoekpunten.
std::optional<Breuk> tetraeders(const BRep& grens) {
    for (const auto& r : grens.ribben)
        if (r.kromme.as >= 5) return {};
    Geheel schaal = 1;
    for (const auto& p : grens.exact)
        for (const auto& x : p)
            if ((schaal - schaal.deel_vloer(x.d) * x.d).teken()) schaal = schaal * x.d;
    std::vector<std::array<Geheel,3>> punten(grens.exact.size());
    for (Id i = 0; i < punten.size(); ++i) {
        for (int j = 0; j < 3; ++j) {
            const auto& x = grens.exact[i][j];
            auto a = x.a;
            if (x.b.teken()) {
                const auto w = x.c.wortel_vloer();
                if ((w*w - x.c).teken()) return {};
                a += x.b * w;
            }
            punten[i][j] = a * schaal.deel_vloer(x.d);
        }
    }
    Geheel som;
    for (const auto& lus : grens.lussen) {
        Id h = lus.begin;
        const auto& a = punten[grens.halfribben[h].begin];
        do {
            const auto& b = punten[grens.halfribben[h].begin];
            h = grens.halfribben[h].volgende;
            const auto& c = punten[grens.halfribben[h].begin];
            for (int t = 0; t < 3; ++t) {
                const int u = (t + 1) % 3, v = (t + 2) % 3;
                som += a[t] * (b[u] * c[v] - b[v] * c[u]);
            }
        } while (h != lus.begin);
    }
    return Breuk{std::move(som), schaal * schaal * schaal * 6000000000LL};
}

// Positieve halve breedte naar boven afronden.
double bovengrens(const Geheel& a, const Geheel& d) {
    if (!a.teken()) return 0;
    const auto x = rond_af(a, d);
    int e;
    const auto m = Maat(std::ldexp(std::frexp(x, &e), 53));
    const auto verschil = e < 53 ? a.schuif(53 - e) - d * m : a - (d * m).schuif(e - 53);
    return verschil.teken() > 0 ? std::nextafter(x, INFINITY) : x;
}

} // namespace

double Wortel::waarde() const {
    if (laag == hoog) return laag;
    if (!b.teken() || !c.teken()) return rond_af(a, d);
    for (std::size_t p = 96; ; p *= 2) {
        const auto t = teller(*this, p);
        const auto noemer = d.schuif(p);
        const auto l = rond_af(t.laag, noemer), h = rond_af(t.hoog, noemer);
        if (l == h && std::signbit(l) == std::signbit(h)) return l;
    }
}

namespace detail {
bool malholte(const BRep& grens, Id schil) {
    for (std::size_t p = 96; p <= 3072; p *= 2) {
        const auto teken = malflux(grens,p,schil);
        if (teken.hoog.teken() < 0) return true;
        if (teken.laag.teken() > 0) return false;
    }
    throw std::logic_error("schil zonder beslisbare oriëntatie");
}
std::pair<Breuk,Breuk> malgrenzen(const BRep& grens, std::size_t p) {
    auto b = malflux(grens, p);
    auto d = Geheel(6000000000LL).schuif(2 * p);
    return {Breuk{std::move(b.laag), d}, Breuk{std::move(b.hoog), std::move(d)}};
}

std::pair<Breuk,Breuk> inhoudsgrenzen(const BRep& grens, std::size_t p) {
    auto b = flux(grens, p);
    auto d = Geheel(2000000000).schuif(2 * p);
    return {Breuk{std::move(b.laag), d}, Breuk{std::move(b.hoog), std::move(d)}};
}
}

Breuk integraal(const BRep& grens) {
    for (std::size_t p = 96; p <= 3072; p *= 2) {
        auto [onder,boven] = detail::inhoudsgrenzen(grens, p);
        const auto breedte = boven.teller - onder.teller;
        if (!breedte.teken()) return onder;
        const auto l = onder.waarde(), h = boven.waarde();
        if (l == h) return {{}, {}, h, bovengrens(breedte, onder.noemer * 2)};
    }
    throw std::runtime_error("afronding inhoud onbeslist na 3072 fractiebits");
}

Breuk malinhoud(const BRep& grens) {
    for (std::size_t p = 96; p <= 3072; p *= 2) {
        auto [onder,boven] = detail::malgrenzen(grens, p);
        const auto breedte = boven.teller - onder.teller;
        if (!breedte.teken()) return onder;
        const auto l = onder.waarde(), h = boven.waarde();
        if (l == h) return {{}, {}, h, bovengrens(breedte, onder.noemer * 2)};
        if (p == 192) {
            if (auto exact = tetraeders(grens)) return *exact;
        }
    }
    throw std::runtime_error("afronding malinhoud onbeslist na 3072 fractiebits");
}

} // namespace wkern
