// STL: net in binary32 afronden, ontaarde driehoeken herstellen, toetsen en binair schrijven.
#include "naam.h"
#include "stl.h"
#include "netinstelling.h"
#include <algorithm>
#include <cmath>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <limits>
#include <iterator>
#include <numeric>
#include <set>
#include "wis.h"

namespace wkern {
namespace {

using Vec = std::array<double,3>;

Vec verschil(Vec a, Vec b) {
    return {a[0]-b[0], a[1]-b[1], a[2]-b[2]};
}

Vec normaal(Vec a, Vec b, Vec c) {
    b = verschil(b,a);
    c = verschil(c,a);
    return {b[1]*c[2]-b[2]*c[1], b[2]*c[0]-b[0]*c[2], b[0]*c[1]-b[1]*c[0]};
}

double dot(Vec a, Vec b) {
    return a[0]*b[0] + a[1]*b[1] + a[2]*b[2];
}

std::uint32_t bits(float f) {
    static_assert(sizeof(float) == 4 && std::numeric_limits<float>::is_iec559);
    std::uint32_t u;
    std::memcpy(&u, &f, sizeof u);
    return u;
}

void woord(char* s, std::uint32_t x) {
    for (int i = 0; i < 4; ++i) s[i] = char((x >> (8*i)) & 255);
}

void vector3(char* s, Vec p) {
    for (int i = 0; i < 3; ++i) woord(s+4*i,bits(float(p[i])));
}

// Verwijder bij een overigens gesloten bron alleen driehoeken waarvan
// een volledige kant door afronding lengte nul heeft. Een knoop mag
// uitsluitend met een rechtstreeks verbonden, exact gelijke buur samen.
std::vector<Id> nulzijden(Net& stl) {
    auto& p = stl.monsters;
    std::vector<Id> groep(p.size());
    std::iota(groep.begin(),groep.end(),Id(0));
    auto zoek = [&](Id a) {
        while (groep[a] != a) a = groep[a];
        return a;
    };
    for (auto t : stl.driehoeken) for (int j = 0; j < 3; ++j) {
        Id a = t[j], b = t[(j+1)%3];
        if (p[a] == p[b]) {
            a = zoek(a); b = zoek(b);
            groep[std::max(a,b)] = std::min(a,b);
        }
    }
    Id aantal = 0;
    for (Id j = 0; j < p.size(); ++j) {
        if (groep[j] != j) groep[j] = groep[groep[j]];
        else {
            p[aantal] = p[j];
            groep[j] = aantal++;
        }
    }
    p.resize(aantal);
    auto& d = stl.driehoeken;
    std::vector<Id> bron;
    for (Id j = 0; j < d.size(); ++j) {
        auto t = d[j];
        for (auto& i : t) i = groep[i];
        if (t[0] == t[1] || t[1] == t[2] || t[2] == t[0]) continue;
        d[bron.size()] = t;
        bron.push_back(j);
    }
    d.resize(bron.size());
    return bron;
}

// Een naald (een punt bijna op de overstaande zijde, zoals tussen twee raakpunten) die bij STL-precisie
// op een rechte valt of omklapt: zijn lange zijde omklappen met de buurdriehoek aan de overkant. Alleen
// als nulzijden niet volstaat; de nieuwe driehoeken nemen de bron van de buur (een echte normaal).
template<class F> void klap_naalden(Net& stl, std::vector<Id>& bron, const F& bronnormaal) {
    const auto& p = stl.monsters;
    auto& d = stl.driehoeken;
    if (bron.empty()) {
        bron.resize(d.size());
        std::iota(bron.begin(), bron.end(), Id(0));
    }
    for (Id j = 0; j < d.size(); ++j) {
        const auto t = d[j];
        if (dot(normaal(p[t[0]],p[t[1]],p[t[2]]),bronnormaal(bron[j])) > 0) continue;
        int m = 0;
        double lang = -1;
        for (int k = 0; k < 3; ++k) {
            const auto e = verschil(p[t[(k+1)%3]],p[t[k]]);
            const double l = dot(e,e);
            if (l > lang) { lang = l; m = k; }
        }
        const Id z = t[m], x = t[(m+1)%3], y = t[(m+2)%3];
        for (Id i = 0; i < d.size(); ++i) {
            const auto u = d[i];
            int k = 0;
            while (k < 3 && !(u[k] == x && u[(k+1)%3] == z)) ++k;
            if (i == j || k == 3) continue;
            const Id w = u[(k+2)%3];
            d[j] = {x, y, w};
            d[i] = {y, z, w};
            bron[j] = bron[i];
            break;
        }
    }
}

// Een puntcontact kan twee onafhankelijke waaiers hebben. De waaiers
// zijn apart getoetst met gesloten(). Na samenvoegen van identieke
// STL-punten mag geen enkele gerichte kant tweemaal voorkomen.
void toets_contacten(const Net& stl) {
    const auto& p = stl.monsters;
    // De hash kiest alleen het eerste vak. Vergelijk bij een botsing
    // de drie afgeronde coördinaten, met dezelfde sleutel voor ±0.
    std::size_t n=1;
    while (n<2*p.size()) n*=2;
    std::vector<Id> tabel(n,geen);
    std::vector<Id> naam;
    for (Id b=0; b<p.size(); ++b) {
        std::uint64_t h=0;
        for (double x:p[b]) h=(h^(x==0 ? 0u:bits(float(x))))*0x9e3779b97f4a7c15ULL;
        std::size_t j=(h^(h>>32))&(n-1);
        while (tabel[j]!=geen && p[tabel[j]]!=p[b]) j=(j+1)&(n-1);
        if (tabel[j]==geen) {
            tabel[j]=b;
            continue;
        }
        if (naam.empty()) {
            naam.resize(p.size());
            std::iota(naam.begin(), naam.end(), Id(0));
        }
        naam[b] = tabel[j];
    }
    if (naam.empty()) return;
    std::vector<std::uint64_t> kanten;
    kanten.reserve(stl.driehoeken.size()*3);
    for (const auto& t : stl.driehoeken)
        for (int j = 0; j < 3; ++j)
            kanten.push_back((std::uint64_t(naam[t[j]]) << 32) | naam[t[(j+1)%3]]);
    std::stable_sort(kanten.begin(),kanten.end());
    if (std::adjacent_find(kanten.begin(),kanten.end()) != kanten.end())
        throw NietOndersteund("samenvallende kanten bij STL-precisie");
}


// Een driehoek die pas na afronding naar binary32 omklapt, ligt in een strook die smaller is dan
// de afronding (de punt van een spits, twee randmonsters vlak bij elkaar). Trek dan in het bronnet
// een kant samen (de twee knopen naar hun midden), als het net daarbij een gesloten variëteit blijft
// (de twee knopen hebben precies de twee overstaande knopen als gemeenschappelijke buren).
struct Omgeklapt : NietOndersteund { using NietOndersteund::NietOndersteund; };
struct Samentrekking {
    Net& net;
    std::vector<std::vector<Id>> bij;  // de levende driehoeken per knoop
    std::vector<char> weg;
    bool ooit = false;
    explicit Samentrekking(Net& n) : net(n), bij(n.monsters.size()), weg(n.driehoeken.size(), 0) {
        for (Id j = 0; j < n.driehoeken.size(); ++j) for (Id i : n.driehoeken[j]) bij[i].push_back(j);
    }
    std::vector<Id> buren(Id a) const {
        std::vector<Id> b;
        for (Id j : bij[a]) for (Id i : net.driehoeken[j]) if (i != a) b.push_back(i);
        std::stable_sort(b.begin(), b.end());
        b.erase(std::unique(b.begin(), b.end()), b.end());
        return b;
    }
    bool mag(Id a, Id b) const {
        const auto ba = buren(a), bb = buren(b);
        std::vector<Id> samen;
        std::set_intersection(ba.begin(), ba.end(), bb.begin(), bb.end(), std::back_inserter(samen));
        int gedeeld = 0;
        for (Id j : bij[a]) {
            const auto& t = net.driehoeken[j];
            if (t[0] == b || t[1] == b || t[2] == b) ++gedeeld;
        }
        return samen.size() == 2 && gedeeld == 2;
    }
    // b gaat op in a, beide naar hun midden; de twee driehoeken met kant ab vervallen.
    void trek(Id a, Id b) {
        auto& p = net.monsters;
        for (int i = 0; i < 3; ++i) p[a][i] = (p[a][i] + p[b][i]) / 2;
        auto haal = [&](Id v, Id j) { auto& l = bij[v]; l.erase(std::find(l.begin(), l.end(), j)); };
        for (Id j : std::vector<Id>(bij[b])) {
            auto& t = net.driehoeken[j];
            if (t[0] == a || t[1] == a || t[2] == a) {
                weg[j] = 1;
                for (Id i : t) haal(i, j);
            } else {
                for (auto& i : t) if (i == b) i = a;
                haal(b, j);
                bij[a].push_back(j);
            }
        }
        ooit = true;
    }
    // Vervallen driehoeken en ongebruikte knopen weg (de volgorde blijft).
    void sluit() {
        auto& p = net.monsters;
        auto& d = net.driehoeken;
        std::vector<std::array<Id,3>> blijft;
        for (Id j = 0; j < d.size(); ++j) if (!weg[j]) blijft.push_back(d[j]);
        d.swap(blijft);
        std::vector<Id> nieuw(p.size(), geen);
        Id aantal = 0;
        for (const auto& t : d) for (Id i : t) if (nieuw[i] == geen) nieuw[i] = 0;
        for (Id i = 0; i < p.size(); ++i) if (nieuw[i] != geen) { nieuw[i] = aantal; p[aantal++] = p[i]; }
        p.resize(aantal);
        for (auto& t : d) for (auto& i : t) i = nieuw[i];
    }
};
struct Kant {
    double l; Id a, b;
    bool operator<(const Kant& y) const { return l < y.l || (l == y.l && (a < y.a || (a == y.a && b < y.b))); }
};
double lengte(Vec a, Vec b) { const auto e = verschil(a, b); return std::sqrt(dot(e, e)); }

// Elke kant korter dan acht floatstappen, de kortste eerst (dan op knopen). De lijst van korte kanten
// wordt bij elke samentrekking alleen rond de twee knopen bijgewerkt (vroeger per ronde voor het hele
// net opnieuw: kwadratisch in het aantal samentrekkingen, een minuut op een boot); dezelfde keuzes.
bool samen_kort(const Net& bron, Net& uit) {
    if (bron.monsters.empty()) return false;
    uit = bron;
    auto& p = uit.monsters;
    auto& d = uit.driehoeken;
    double grootste = 0;
    for (const auto& q : p) for (double x : q) grootste = std::max(grootste, std::abs(x));
    const double eps = 8 * std::ldexp(1.0, -24) * grootste;
    Samentrekking s(uit);
    std::set<Kant> kort;
    auto voeg_kanten = [&](Id j) {
        const auto& t = d[j];
        for (int k = 0; k < 3; ++k) {
            const Id a = t[k], b = t[(k+1)%3];
            if (a >= b) continue;
            const double l = lengte(p[a], p[b]);
            if (l < eps) kort.insert({l, a, b});
        }
    };
    for (Id j = 0; j < d.size(); ++j) voeg_kanten(j);
    for (bool verder = true; verder;) {
        verder = false;
        for (const auto& k : kort) {
            if (!s.mag(k.a, k.b)) continue;
            const Id a = k.a, b = k.b;
            for (auto it = kort.begin(); it != kort.end();)
                it = it->a == a || it->b == a || it->a == b || it->b == b ? kort.erase(it) : std::next(it);
            s.trek(a, b);
            for (Id j : s.bij[a]) voeg_kanten(j);
            verder = true;
            break;
        }
    }
    if (!s.ooit) return false;
    s.sluit();
    return true;
}

// Wat daarna nog omklapt: een naald waarvan de hoogte onder de afronding ligt maar geen kant onder
// acht floatstappen (een waaier van tientallen smalle driehoeken rond één knoop). Trek dan de kortste
// kant van zo'n driehoek samen, de kortste eerst, tot niets meer omklapt of niets meer mag.
bool samen_omgeklapt(const Net& bron, Net& uit) {
    if (bron.monsters.empty()) return false;
    uit = bron;
    auto& p = uit.monsters;
    auto& d = uit.driehoeken;
    Samentrekking s(uit);
    auto rond = [&](Id i) { Vec q = p[i]; for (auto& x : q) x = double(float(x / 1000)); return q; };
    for (;;) {
        std::set<Kant> klapt;
        for (Id j = 0; j < d.size(); ++j) {
            if (s.weg[j]) continue;
            const auto& t = d[j];
            if (dot(normaal(rond(t[0]),rond(t[1]),rond(t[2])),normaal(p[t[0]],p[t[1]],p[t[2]])) > 0) continue;
            Kant beste{0, geen, geen};
            for (int k = 0; k < 3; ++k) {
                const Id a = std::min(t[k], t[(k+1)%3]), b = std::max(t[k], t[(k+1)%3]);
                const Kant x{lengte(p[a], p[b]), a, b};
                if (beste.a == geen || x < beste) beste = x;
            }
            klapt.insert(beste);
        }
        bool gedaan = false;
        for (const auto& k : klapt) if (s.mag(k.a, k.b)) { s.trek(k.a, k.b); gedaan = true; break; }
        if (!gedaan) break;
    }
    if (!s.ooit) return false;
    s.sluit();
    return true;
}
} // namespace

Net trianguleer_stl(const BRep& grens) {
    struct Herstel {
        bool vorig = detail::fijn_net;
        ~Herstel() { detail::fijn_net = vorig; }
    } herstel;
    detail::fijn_net = true;
    return trianguleer(grens);
}

static void schrijf_stl_net(const Net& net, const std::string& pad, std::optional<double> volume) {
    const auto driehoeken = net.driehoeken.size();
    // gesloten gebruikt één Id per gerichte kant.
    if (!driehoeken || driehoeken > geen/3 || net.leeg_lichaam)
        throw NietOndersteund("leeg of te groot STL-net");
    const auto n = net.monsters.empty() ? net.punten.size() : net.monsters.size();
    if (n >= geen) throw NietOndersteund("te veel STL-knopen");
    auto punt = [&](std::size_t i) -> Vec {
        if (!net.monsters.empty()) return net.monsters[i];
        auto p = net.punten[i];
        return {double(p[0]), double(p[1]), double(p[2])};
    };

    // STL bewaart geen indices. Toets daarom de werkelijke binary32-punten
    // op samenvallen, sluiting en één waaier per knoop vóór de eerste byte.
    Net stl;
    stl.driehoeken = net.driehoeken;
    auto& p = stl.monsters;
    p.reserve(n);
    for (std::size_t i = 0; i < n; ++i) {
        auto q = punt(i);
        for (auto& x : q) {
            x /= 1000;
            if (!(std::abs(x) <= std::numeric_limits<float>::max()))
                throw NietOndersteund("STL-coördinaat buiten bereik");
            x = float(x);
        }
        p.push_back(q);
    }
    std::vector<Id> bron;
    if (!gesloten(stl)) {
        if (!gesloten(net)) throw NietOndersteund("ongeldig bronnet voor STL");
        bron = nulzijden(stl);
        if (!gesloten(stl)) klap_naalden(stl, bron, [&](Id j) {
            const auto [a,b,c] = net.driehoeken[j];
            return normaal(punt(a),punt(b),punt(c));
        });
        if (!gesloten(stl)) throw NietOndersteund("open, ontaard of inconsistent gericht STL-net");
    }
    toets_contacten(stl);

    const auto aantal = stl.driehoeken.size();
    std::string bytes = KERN_NAAM " (mm)";
    bytes.resize(84 + 50*aantal);
    woord(bytes.data()+80, std::uint32_t(aantal));
    double som = 0, rest = 0;
    for (Id nr = 0; nr < aantal; ++nr) {
        auto [i,j,k] = stl.driehoeken[nr];
        auto [a,b,c] = net.driehoeken[bron.empty() ? nr : bron[nr]];
        const auto v = normaal(p[i],p[j],p[k]);
        if (!(dot(v,normaal(punt(a),punt(b),punt(c))) > 0))
            throw Omgeklapt("omgekeerde STL-driehoek na afronding");
        const double l = wis::hypot(v[0],v[1],v[2]);
        char* rij=bytes.data()+84+50*std::size_t(nr);
        vector3(rij,{v[0]/l,v[1]/l,v[2]/l});
        vector3(rij+12,p[i]);
        vector3(rij+24,p[j]);
        vector3(rij+36,p[k]);

        const double term = dot(verschil(p[i],p.front()),v) - rest;
        const double nieuw = som + term;
        rest = (nieuw - som) - term;
        som = nieuw;
    }
    if (!(som > 0)) throw NietOndersteund("STL-net binnenstebuiten of zonder inhoud");
    if (volume && !(*volume > 0 && std::abs(som/6 / *volume - 1) <= 0.02))
        throw NietOndersteund("STL-inhoud wijkt meer dan 2% af van de B-rep");

    std::ofstream uit(std::filesystem::u8path(pad), std::ios::binary);
    uit.write(bytes.data(), std::streamsize(bytes.size()));
    uit.close();
    if (!uit) throw std::runtime_error("kan STL niet schrijven");
}

void schrijf_stl(const Net& net, const std::string& pad, std::optional<double> volume) {
    try {
        schrijf_stl_net(net, pad, volume);
    } catch (const Omgeklapt&) {
        Net kort;
        const bool k = samen_kort(net, kort);
        if (k) {
            try { schrijf_stl_net(kort, pad, volume); return; }
            catch (const Omgeklapt&) {}
        }
        Net plat;
        if (!samen_omgeklapt(k ? kort : net, plat)) throw;
        schrijf_stl_net(plat, pad, volume);
    }
}

} // namespace wkern
