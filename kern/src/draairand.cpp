// Omwentelingslichamen met afgeschuinde of afgeronde cirkelranden, en verwante vormen in gesloten vorm.
#include "naam.h"
#include "draairand.h"
#include "kern.h"
#include "stl.h"
#include "inhoud.h"
#include "vlakexact.h"
#include <algorithm>
#include <array>
#include <cstdio>
#include <tuple>
#include <cctype>
#include <cmath>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <functional>
#include <map>
#include <optional>
#include <unordered_map>
#include <vector>
#include "wis.h"

namespace wkern::draairand {
namespace {

namespace ah = algebra::inhoud;
using Z = algebra::Geheel;
using Q = algebra::Breuk;

[[noreturn]] void weiger(const std::string& reden) { throw NietOndersteund("omwenteling: "+reden); }
struct NietVanToepassing {};
struct Onbeslist {};

// ---------------------------------------------------------------- JSON
struct Json {
    enum Soort { niets, getal, tekst, lijst, object } soort = niets;
    std::string s;
    std::vector<Json> a;
    std::vector<std::pair<std::string,Json>> o;
    const Json* veld(std::string_view k) const {
        for (auto& [n,w] : o) if (n == k) return &w;
        return nullptr;
    }
};
struct Lezer {
    std::string_view t;
    std::size_t i = 0;
    void spatie() { while (i < t.size() && std::strchr(" \t\r\n",t[i])) ++i; }
    char kijk() { spatie(); if (i >= t.size()) throw NietVanToepassing{}; return t[i]; }
    std::string tekst() {
        std::string s;
        ++i;
        while (i < t.size() && t[i] != '"') {
            if (t[i] == '\\' && i+1 < t.size()) ++i;
            s += t[i++];
        }
        ++i;
        return s;
    }
    Json waarde() {
        Json j;
        char c = kijk();
        if (c == '"') { j.soort = Json::tekst; j.s = tekst(); return j; }
        if (c == '[') {
            j.soort = Json::lijst; ++i;
            if (kijk() == ']') { ++i; return j; }
            while (true) {
                j.a.push_back(waarde());
                char d = kijk(); ++i;
                if (d == ']') return j;
                if (d != ',') throw NietVanToepassing{};
            }
        }
        if (c == '{') {
            j.soort = Json::object; ++i;
            if (kijk() == '}') { ++i; return j; }
            while (true) {
                if (kijk() != '"') throw NietVanToepassing{};
                auto k = tekst();
                if (kijk() != ':') throw NietVanToepassing{};
                ++i;
                j.o.emplace_back(k,waarde());
                char d = kijk(); ++i;
                if (d == '}') return j;
                if (d != ',') throw NietVanToepassing{};
            }
        }
        std::size_t b = i;
        while (i < t.size() && std::strchr("+-.0123456789eE",t[i])) ++i;
        if (b == i) {
            // true, false, null
            while (i < t.size() && std::isalpha((unsigned char)t[i])) ++i;
            j.s = std::string(t.substr(b,i-b));
            return j;
        }
        j.soort = Json::getal;
        j.s = std::string(t.substr(b,i-b));
        return j;
    }
};

// Exacte breuk uit de decimale tekst, ook met exponent.
Q decimaal(const std::string& s) {
    std::size_t i = 0;
    bool min = false;
    if (i < s.size() && (s[i] == '-' || s[i] == '+')) min = s[i++] == '-';
    Z t(0);
    long long schaal = 0;
    bool punt = false;
    for (; i < s.size() && s[i] != 'e' && s[i] != 'E'; ++i) {
        if (s[i] == '.') { punt = true; continue; }
        t = t*Z(10) + Z(s[i]-'0');
        if (punt) --schaal;
    }
    if (i < s.size()) schaal += std::stoll(s.substr(i+1));
    Z macht(1);
    for (long long k = 0; k < std::llabs(schaal); ++k) macht = macht*Z(10);
    Q q = schaal >= 0 ? Q(t*macht) : Q(t,macht);
    return min ? -q : q;
}
Q getal(const Json& j) {
    if (j.soort != Json::getal) throw NietVanToepassing{};
    return decimaal(j.s);
}
double dbl(const Json& j) { return getal(j).waarde(); }

// --------------------------------------------------- bewezen intervallen
thread_local std::size_t P = 96;
struct G { ah::Reeks x; };
using Band = ah::Reeks::Band;
G maak(const Q& q) {
    ah::Reeks b{P,{Band{Z(0),Z(0)}}};
    return {b.constante(ah::Grenzen{q.t,q.t,q.n})};
}
G maak(long long n) { return maak(Q(n)); }
G operator+(const G& a, const G& b) { return {a.x+b.x}; }
G operator-(const G& a, const G& b) { return {a.x-b.x}; }
G operator-(const G& a) { return {-a.x}; }
G operator*(const G& a, const G& b) { return {a.x*b.x}; }
int teken(const G& a) {
    const auto& b = a.x.c[0];
    if (b.l.teken() > 0) return 1;
    if (b.h.teken() < 0) return -1;
    if (!b.l.teken() && !b.h.teken()) return 0;
    throw Onbeslist{};
}
bool exact_nul(const G& a) { return !a.x.c[0].l.teken() && !a.x.c[0].h.teken(); }
G operator/(const G& a, const G& b) {
    if (!teken(b)) weiger("deling door nul");
    return {a.x/b.x};
}
// Voor een grootheid die wiskundig niet negatief is (afstand²).
G wortel(G a) {
    auto& b = a.x.c[0];
    if (b.h.teken() < 0) weiger("wortel uit negatief getal");
    if (b.l.teken() < 0) b.l = Z(0);
    return {ah::wortel(a.x)};
}
double waarde(const G& a) {
    const auto& b = a.x.c[0];
    return algebra::rond_af(b.l+b.h,Z(1).schuif(a.x.bits+1));
}
double breedte(const G& a) {
    const auto& b = a.x.c[0];
    return algebra::rond_af(b.h-b.l,Z(1).schuif(a.x.bits+1));
}
G pi() {
    thread_local std::map<std::size_t,G> cache;
    auto i = cache.find(P);
    if (i == cache.end()) i = cache.emplace(P,G{ah::atan(maak(1).x)*Z(4)}).first;
    return i->second;
}
G atan(const G& a) { return {ah::atan(a.x)}; }
// Ingesloten omvang [-e, e] als extra term.
G ruim(const Q& e) {
    auto g = ah::Grenzen{-e.t,e.t,e.n};
    ah::Reeks b{P,{Band{Z(0),Z(0)}}};
    return {b.constante(g)};
}
// sin en cos voor |x| <= 4 met Taylor en de restterm |x|^n/n! <= 4^n/n!.
std::pair<G,G> sincos(const G& x) {
    if (teken(x*x - maak(16)) > 0) weiger("hoek te groot voor de reeks");
    const int N = int(P/2)+24;
    G s = maak(0), c = maak(0), term = maak(1);
    Z fac(1);
    for (int k = 0; k < 2*N; ++k) {
        if (k) term = {(term*x).x / Z(k)};
        if (k % 2 == 0) c = (k/2) % 2 ? c - term : c + term;
        else s = ((k-1)/2) % 2 ? s - term : s + term;
    }
    Z noemer(1);
    for (int k = 2; k <= 2*N; ++k) noemer = noemer*Z(k);
    Q rest(Z(1).schuif(std::size_t(4*N)),noemer);
    return {s+ruim(rest),c+ruim(rest)};
}

// --------------------------------------------------- exacte a + b√c
struct Kw { Q p, q; Z c; };
Kw kw(const Q& p) { return {p,Q(0),Z(0)}; }
Wortel als_wortel(const Kw& a) {
    if (!a.q.teken()) return Wortel(a.p.t,Z(0),Z(0),a.p.n);
    return Wortel(a.p.t*a.q.n,a.q.t*a.p.n,a.c,a.p.n*a.q.n);
}
int vgl(const Kw& a, const Kw& b) { return vergelijk(als_wortel(a),als_wortel(b)); }
int vgl(const Kw& a, const Q& b) { return vgl(a,kw(b)); }
Kw operator*(Kw a, const Q& k) { a.p = a.p*k; a.q = a.q*k; return a; }
Kw operator+(Kw a, const Q& k) { a.p = a.p+k; return a; }
G getal(const Kw& a) {
    G x = maak(a.p);
    if (a.q.teken()) {
        // q·√c met een grote c en een kleine q (invoer met veel decimalen): schaal met 2^m zoals in naar_exact,
        // anders rondt de vaste komma q naar nul af en wordt het interval onbruikbaar breed
        const std::size_t m = a.c.bits() > 160 ? a.c.bits()/2 - 64 : 0;
        x = x + maak(a.q*Q(Z(1).schuif(m)))*wortel(maak(Q(a.c,Z(1).schuif(2*m))));
    }
    return x;
}
double dbl(const Kw& a) {
    return a.p.waarde() + (a.q.teken() ? a.q.waarde()*std::sqrt(Q(a.c).waarde()) : 0.);
}
std::optional<Q> rationaal(const Kw& a) {
    if (!a.q.teken()) return a.p;
    Z s = a.c.wortel_vloer();
    if (!vergelijk(s*s,a.c)) return a.p+a.q*Q(s);
    return std::nullopt;
}
Q uit_double(double x) {
    int e;
    double m = std::frexp(x,&e);
    long long n = (long long)std::ldexp(m,53);
    e -= 53;
    return e >= 0 ? Q(Z(n)*Z(1).schuif(std::size_t(e))) : Q(Z(n),Z(1).schuif(std::size_t(-e)));
}

// ------------------------------------------------ exact meridiaangebied
struct QP { Q r, t; };
struct WP { Kw r, t; };
bool gelijk(const WP& a, const WP& b) { return !vgl(a.r,b.r) && !vgl(a.t,b.t); }
WP wp(const QP& p) { return {kw(p.r),kw(p.t)}; }
Q kruis(const QP& a, const QP& b) { return a.r*b.t - a.t*b.r; }
Q in(const QP& a, const QP& b) { return a.r*b.r + a.t*b.t; }
QP min(const QP& a, const QP& b) { return {a.r-b.r,a.t-b.t}; }

struct Prim {
    enum Soort { cyl, kegel, bol, plak, torus, omw, veeg } soort;   // torus: c = hoogte, R = hoofdstraal, r1 = buisstraal
    std::vector<std::pair<Q,Q>> profiel;                       // omw: veelhoek (r, z)
    struct Lus { bool cirkel = false; std::vector<std::pair<Q,Q>> pt; Q R; };
    std::vector<Lus> lussen;                                   // veeg: buitenlus, dan gaten (r, z)
    Q t0, t1, r1, r2, c, R;
    bool binnen(const Q& rr, const Q& t) const {
        switch (soort) {
        case cyl: return vergelijk(t0,t) <= 0 && vergelijk(t,t1) <= 0 && vergelijk(rr,r1*r1) <= 0;
        case kegel: {
            if (vergelijk(t0,t) > 0 || vergelijk(t,t1) > 0) return false;
            Q f = r1 + (r2-r1)*(t-t0)/(t1-t0);
            return f.teken() >= 0 && vergelijk(rr,f*f) <= 0;
        }
        case bol: return vergelijk(rr+(t-c)*(t-c),R*R) <= 0;
        case plak: return vergelijk(t0,t) <= 0 && vergelijk(t,t1) <= 0;
        case torus: case omw: case veeg: throw NietVanToepassing{};   // enkel via de exacte vlakroute
        }
        return false;
    }
};
// Drager in het halfvlak; het gebied van de primitief ligt links.
struct Drager2 {
    bool boog;
    QP a, b;     // lijnstuk a -> b
    Q c, R;      // boog: middelpunt (0,c), van (0,c-R) tegen de klok in naar (0,c+R)
    int prim;
};
// Plaats op de drager voor het ordenen.
Kw sleutel(const Drager2& d, const WP& p) {
    if (d.boog) return p.t;
    QP v = min(d.b,d.a);
    bool r = vergelijk(v.r.teken() < 0 ? -v.r : v.r, v.t.teken() < 0 ? -v.t : v.t) >= 0;
    const Kw& x = r ? p.r : p.t;
    int s = (r ? v.r : v.t).teken();
    return s > 0 ? x : x*Q(-1);
}

std::vector<WP> snijpunten(const Drager2& d, const Drager2& e) {
    std::vector<WP> uit;
    if (!d.boog && !e.boog) {
        QP u = min(d.b,d.a), v = min(e.b,e.a), w = min(e.a,d.a);
        Q den = kruis(u,v);
        if (den.teken()) {
            Q s = kruis(w,v)/den, t = kruis(w,u)/den;
            if (s.teken() >= 0 && vergelijk(s,Q(1)) <= 0 && t.teken() >= 0 && vergelijk(t,Q(1)) <= 0)
                uit.push_back(wp({d.a.r+u.r*s,d.a.t+u.t*s}));
        } else if (!kruis(w,u).teken()) {
            Q uu = in(u,u);
            for (const QP& x : {e.a,e.b}) {
                Q s = in(min(x,d.a),u)/uu;
                if (s.teken() >= 0 && vergelijk(s,Q(1)) <= 0) uit.push_back(wp(x));
            }
        }
        return uit;
    }
    if (d.boog && e.boog) {
        if (!vergelijk(d.c,e.c)) return uit;
        Q t = (d.R*d.R - e.R*e.R + e.c*e.c - d.c*d.c)/(Q(2)*(e.c-d.c));
        Q rr = d.R*d.R - (t-d.c)*(t-d.c);
        if (rr.teken() < 0) return uit;
        if (!rr.teken()) { uit.push_back({kw(Q(0)),kw(t)}); return uit; }
        uit.push_back({Kw{Q(0),Q(Z(1),rr.n),rr.t*rr.n},kw(t)});
        return uit;
    }
    const Drager2& l = d.boog ? e : d;
    const Drager2& b = d.boog ? d : e;
    QP u = min(l.b,l.a), f = {l.a.r,l.a.t-b.c};
    Q A = in(u,u), B = in(u,f), C = in(f,f) - b.R*b.R;
    Q D = B*B - A*C;
    if (D.teken() < 0) return uit;
    std::vector<Kw> s;
    if (!D.teken()) s.push_back(kw(-B/A));
    else for (int z : {-1,1}) s.push_back(Kw{-B/A,Q(Z(z))/(A*Q(D.n)),D.t*D.n});
    for (auto& x : s) {
        if (vgl(x,Q(0)) < 0 || vgl(x,Q(1)) > 0) continue;
        WP p{x*u.r+l.a.r,x*u.t+l.a.t};
        if (vgl(p.r,Q(0)) < 0) continue;
        uit.push_back(p);
    }
    return uit;
}

struct Stuk0 { int drager; WP p, q; };   // in de richting van het gebied links

struct Gebied {
    std::vector<Drager2> dragers;
    std::vector<std::vector<Stuk0>> cycli;   // drager -1 = langs de as
    Q schaal;                                 // grootste maat, voor toleranties
};

Gebied gebied(const std::vector<Prim>& prims, const std::vector<int>& bew) {
    Gebied g;
    for (int i = 0; i < int(prims.size()); ++i) {
        const auto& p = prims[i];
        auto lijn = [&](QP a, QP b) { g.dragers.push_back({false,a,b,{},{},i}); };
        switch (p.soort) {
        case Prim::cyl:
            lijn({0,p.t0},{p.r1,p.t0}); lijn({p.r1,p.t0},{p.r1,p.t1}); lijn({p.r1,p.t1},{0,p.t1});
            break;
        case Prim::kegel:
            if (p.r1.teken()) lijn({0,p.t0},{p.r1,p.t0});
            lijn({p.r1,p.t0},{p.r2,p.t1});
            if (p.r2.teken()) lijn({p.r2,p.t1},{0,p.t1});
            break;
        case Prim::bol:
            g.dragers.push_back({true,{},{},p.c,p.R,i});
            break;
        case Prim::plak:
            lijn({0,p.t0},{p.r1,p.t0}); lijn({p.r1,p.t1},{0,p.t1});
            break;
        case Prim::torus: case Prim::omw: case Prim::veeg:
            throw NietVanToepassing{};
        }
    }
    auto csg = [&](const std::vector<bool>& m) {
        bool b = false;
        for (std::size_t i = 0; i < prims.size(); ++i) {
            switch (bew[i]) {
            case 0: b = m[i]; break;
            case 1: b = b || m[i]; break;
            case 2: b = b && !m[i]; break;
            case 3: b = b && m[i]; break;
            }
        }
        return b;
    };
    std::vector<Stuk0> stukken;
    for (int i = 0; i < int(g.dragers.size()); ++i) {
        const auto& d = g.dragers[i];
        std::vector<WP> pt;
        if (d.boog) { pt.push_back(wp({0,d.c-d.R})); pt.push_back(wp({0,d.c+d.R})); }
        else { pt.push_back(wp(d.a)); pt.push_back(wp(d.b)); }
        for (int j = 0; j < int(g.dragers.size()); ++j)
            if (j != i) for (auto& p : snijpunten(d,g.dragers[j])) pt.push_back(p);
        std::stable_sort(pt.begin(),pt.end(),[&](const WP& a, const WP& b) {
            return vgl(sleutel(d,a),sleutel(d,b)) < 0;
        });
        std::vector<WP> uniek;
        for (auto& p : pt) if (uniek.empty() || !gelijk(uniek.back(),p)) uniek.push_back(p);
        for (std::size_t k = 0; k+1 < uniek.size(); ++k) {
            const WP &e0 = uniek[k], &e1 = uniek[k+1];
            // rationaal monster strikt binnen het stuk
            Q mr, mt, rr;
            if (d.boog) {
                mt = uit_double((dbl(e0.t)+dbl(e1.t))/2);
                if (vgl(e0.t,mt) >= 0 || vgl(e1.t,mt) <= 0) weiger("stuk te kort voor een monster");
                rr = d.R*d.R - (mt-d.c)*(mt-d.c);
            } else {
                QP u = min(d.b,d.a);
                double a0 = ((dbl(e0.r)-d.a.r.waarde())*u.r.waarde()+(dbl(e0.t)-d.a.t.waarde())*u.t.waarde())/in(u,u).waarde();
                double a1 = ((dbl(e1.r)-d.a.r.waarde())*u.r.waarde()+(dbl(e1.t)-d.a.t.waarde())*u.t.waarde())/in(u,u).waarde();
                Q s = uit_double((a0+a1)/2);
                mr = d.a.r+u.r*s; mt = d.a.t+u.t*s;
                WP m = wp({mr,mt});
                if (vgl(sleutel(d,e0),sleutel(d,m)) >= 0 || vgl(sleutel(d,m),sleutel(d,e1)) >= 0)
                    weiger("stuk te kort voor een monster");
                rr = mr*mr;
            }
            if (rr.teken() <= 0) continue;
            std::vector<bool> links(prims.size()), rechts(prims.size());
            for (std::size_t j = 0; j < prims.size(); ++j) {
                int zelfde = 0;   // +1 zelfde richting op de rand, -1 tegengesteld
                for (const auto& e : g.dragers) {
                    if (e.prim != int(j)) continue;
                    if (d.boog != e.boog) continue;
                    if (d.boog) {
                        if (!vergelijk(d.c,e.c) && !vergelijk(d.R,e.R)) zelfde = 1;
                        continue;
                    }
                    QP u = min(d.b,d.a), v = min(e.b,e.a);
                    if (kruis(u,v).teken() || kruis(min(e.a,d.a),u).teken()) continue;
                    Q s = in(min(QP{mr,mt},e.a),v)/in(v,v);
                    if (s.teken() < 0 || vergelijk(s,Q(1)) > 0) continue;
                    zelfde = in(u,v).teken() > 0 ? 1 : -1;
                }
                if (zelfde) { links[j] = zelfde > 0; rechts[j] = zelfde < 0; }
                else links[j] = rechts[j] = prims[j].binnen(rr,mt);
            }
            bool l = csg(links), r = csg(rechts);
            if (l == r) continue;
            Stuk0 s{i,l ? e0 : e1, l ? e1 : e0};
            bool dubbel = false;
            for (auto& o : stukken)
                if (gelijk(o.p,s.p) && gelijk(o.q,s.q) && g.dragers[o.drager].boog == d.boog) dubbel = true;
            if (!dubbel) stukken.push_back(s);
        }
    }
    // Ketenen. Op de as gaat de rand naar beneden naar het volgende stuk.
    std::vector<bool> gebruikt(stukken.size());
    for (std::size_t s0 = 0; s0 < stukken.size(); ++s0) {
        if (gebruikt[s0]) continue;
        std::vector<Stuk0> c;
        std::size_t k = s0;
        while (true) {
            gebruikt[k] = true;
            c.push_back(stukken[k]);
            const WP e = stukken[k].q;
            int volgende = -1;
            for (std::size_t j = 0; j < stukken.size(); ++j)
                if (gelijk(stukken[j].p,e) && (j == s0 || !gebruikt[j])) {
                    if (volgende >= 0) weiger("rand raakt zichzelf (niet-variëteit)");
                    volgende = int(j);
                }
            if (volgende < 0) {
                if (vgl(e.r,Q(0))) weiger("open meridiaanrand");
                for (std::size_t j = 0; j < stukken.size(); ++j) {
                    if (vgl(stukken[j].p.r,Q(0)) || vgl(stukken[j].p.t,e.t) >= 0) continue;
                    if (j != s0 && gebruikt[j]) continue;
                    if (volgende < 0 || vgl(stukken[j].p.t,stukken[volgende].p.t) > 0) volgende = int(j);
                }
                if (volgende < 0) weiger("open meridiaanrand op de as");
                c.push_back({-1,e,stukken[volgende].p});
            }
            if (volgende == int(s0)) break;
            k = std::size_t(volgende);
        }
        g.cycli.push_back(std::move(c));
    }
    return g;
}

// ----------------------------------------------- intervalvorm en bewerkingen
struct IP { G r, t; std::optional<QP> exact; };
struct IS {
    enum Soort { lijn, boog, as } soort;
    IP p, q;
    G cr, ct, rho;       // boog
    bool ccw = true;
    bool asmidden = false; // middelpunt exact op de as
    int vorm = -1;         // lijn: 0 vlak, 1 cilinder, 2 kegel; -1 = uit de intervallen
};
IP ipq(const QP& p) { return {maak(p.r),maak(p.t),p}; }
Q abs(const Q& q) { return q.teken() < 0 ? -q : q; }
IP ip(const WP& w) {
    IP x{getal(w.r),getal(w.t),{}};
    auto r = rationaal(w.r), t = rationaal(w.t);
    if (r && t) x.exact = QP{*r,*t};
    return x;
}
G kw2(const G& a, const G& b) { return a*a + b*b; }
G afstand2(const IP& a, const IP& b) { return kw2(a.r-b.r,a.t-b.t); }
double dafst(double r0, double t0, double r1, double t1) { return wis::hypot(r0-r1,t0-t1); }

// Kleinste afstand van een punt tot een stuk (voor het aanduiden, in doubles).
double afstand_tot(const IS& s, double r, double t) {
    const double pr0 = waarde(s.p.r), pt0 = waarde(s.p.t), pr1 = waarde(s.q.r), pt1 = waarde(s.q.t);
    if (s.soort != IS::boog) {
        // loodrechte projectie op het lijnstuk
        const double ur = pr1-pr0, ut = pt1-pt0, uu = ur*ur+ut*ut;
        const double u = uu > 0 ? std::clamp(((r-pr0)*ur+(t-pt0)*ut)/uu,0.,1.) : 0.;
        return dafst(pr0+ur*u,pt0+ut*u,r,t);
    }
    const double cr = waarde(s.cr), ct = waarde(s.ct), rho = waarde(s.rho);
    double a0 = wis::atan2(pt0-ct,pr0-cr), a1 = wis::atan2(pt1-ct,pr1-cr);
    if (s.ccw && a1 < a0) a1 += 2*pi_d;
    if (!s.ccw && a1 > a0) a1 -= 2*pi_d;
    double best = std::min(dafst(pr0,pt0,r,t),dafst(pr1,pt1,r,t));
    // het punt van de cirkel in de richting van (r, t), als het op de boog ligt
    double a = wis::atan2(t-ct,r-cr);
    for (double k : {-2*pi_d,0.,2*pi_d}) {
        const double b = a+k;
        if ((b-a0)*(b-a1) <= 0) best = std::min(best,dafst(cr+rho*wis::cos(b),ct+rho*wis::sin(b),r,t));
    }
    return best;
}

// Vergelijk d² met |a-b|²: -1, 0 of +1. Exact als alles rationaal is.
int vergelijk_lengte(const IP& a, const IP& b, const Q& d) {
    if (a.exact && b.exact) {
        QP v = min(a.exact.value(),b.exact.value());
        return vergelijk(d*d,in(v,v));
    }
    return teken(maak(d*d) - afstand2(a,b));
}

// Punt op koordeafstand d van V langs stuk s; V is het begin (vooruit) of het einde.
// Geeft het punt en of het andere einde precies bereikt is.
std::pair<IP,bool> op_afstand(const IS& s, bool vooruit, const Q& d) {
    const IP& V = vooruit ? s.p : s.q;
    const IP& E = vooruit ? s.q : s.p;
    int c = vergelijk_lengte(V,E,d);
    if (c > 0) weiger("afstand voorbij het einde van het aangrenzende vlak");
    if (c == 0) return {E,true};
    if (s.soort == IS::lijn && V.exact && E.exact) {
        // Asrecht vlak: het punt is rationaal.
        QP v = min(*E.exact,*V.exact);
        if (!v.r.teken() || !v.t.teken()) {
            Q f = d/(abs(v.r)+abs(v.t));
            return {ipq({V.exact->r+v.r*f,V.exact->t+v.t*f}),false};
        }
    }
    if (s.soort == IS::lijn) {
        G L = wortel(afstand2(V,E));
        G f = maak(d)/L;
        return {IP{V.r+(E.r-V.r)*f,V.t+(E.t-V.t)*f,{}},false};
    }
    if (!s.asmidden) weiger("afschuining naast een eerdere afronding");
    // Cirkel (C, rho) snijden met cirkel (V, d). Op de rechterhelft stijgt t.
    G rho2 = s.rho*s.rho, dd = maak(d*d);
    G a = (rho2*maak(2) - dd)/(s.rho*maak(2));
    G h = wortel(rho2 - a*a);
    G ur = (V.r-s.cr)/s.rho, ut = (V.t-s.ct)/s.rho;
    G mr = s.cr+ur*a, mt = s.ct+ut*a;
    int richting = teken(E.t-V.t);
    for (int z : {1,-1}) {
        G xr = mr - ut*h*maak(z), xt = mt + ur*h*maak(z);
        if (teken(xt-V.t) == richting) return {IP{xr,xt,{}},false};
    }
    weiger("geen punt op de boog");
}

// Snijpunt van de straal A + s·w (s > 0) met de drager van stuk k, binnen het stuk.
IP straal_snijdt(const IP& A, const G& wr, const G& wt, const IS& k) {
    std::vector<G> ss;
    if (k.soort == IS::lijn) {
        G ur = k.q.r-k.p.r, ut = k.q.t-k.p.t;
        G den = wr*ut - wt*ur;
        if (!teken(den)) weiger("afschuining evenwijdig aan het vlak");
        G fr = k.p.r-A.r, ft = k.p.t-A.t;
        ss.push_back((fr*ut - ft*ur)/den);
    } else {
        if (!k.asmidden) weiger("afschuining naast een eerdere afronding");
        G fr = A.r-k.cr, ft = A.t-k.ct;
        G b = wr*fr + wt*ft, c = kw2(fr,ft) - k.rho*k.rho;
        G D = b*b - c;   // w is een eenheidsvector
        if (teken(D) < 0) weiger("afschuining mist het andere vlak");
        G w = wortel(D);
        ss.push_back(-b - w);
        ss.push_back(-b + w);
    }
    std::optional<IP> best;
    std::optional<G> bs;
    for (auto& s : ss) {
        if (teken(s) <= 0) continue;
        IP X{A.r+wr*s,A.t+wt*s,{}};
        // binnen het stuk?
        bool binnen;
        if (k.soort == IS::lijn) {
            G ur = k.q.r-k.p.r, ut = k.q.t-k.p.t;
            G u = ((X.r-k.p.r)*ur + (X.t-k.p.t)*ut)/kw2(ur,ut);
            binnen = teken(u) >= 0 && teken(u-maak(1)) <= 0;
        } else {
            int a = teken(X.t-k.p.t), b = teken(X.t-k.q.t);
            binnen = teken(X.r) >= 0 && a*b <= 0;
        }
        if (!binnen) continue;
        if (!bs || teken(s-*bs) < 0) { best = X; bs = s; }
    }
    if (!best) weiger("afschuining raakt het andere vlak niet binnen dat vlak");
    return *best;
}

// Raakrichting in punt X van stuk s, in de looprichting.
std::pair<G,G> raak(const IS& s, const IP& X) {
    if (s.soort == IS::lijn) return {s.q.r-s.p.r,s.q.t-s.p.t};
    G dr = X.r-s.cr, dt = X.t-s.ct;
    return s.ccw ? std::pair<G,G>{-dt,dr} : std::pair<G,G>{dt,-dr};
}

IS deel(const IS& s, const IP& a, const IP& b) { IS x = s; x.p = a; x.q = b; return x; }

// Afronding tussen twee asrechte, loodrechte vlakken: raakpunten en middelpunt
// zijn rationaal, ook als de boog een vlak helemaal opslokt.
bool rechte_afronding(const IS& k1, const IS& k2, const Q& R, std::vector<IS>& nieuw) {
    if (k1.soort != IS::lijn || k2.soort != IS::lijn) return false;
    if (!k1.p.exact || !k1.q.exact || !k2.p.exact || !k2.q.exact) return false;
    QP u1 = min(*k1.q.exact,*k1.p.exact), u2 = min(*k2.q.exact,*k2.p.exact);
    if ((u1.r.teken() && u1.t.teken()) || (u2.r.teken() && u2.t.teken()) || in(u1,u2).teken()) return false;
    Q L1 = abs(u1.r)+abs(u1.t), L2 = abs(u2.r)+abs(u2.t);
    int c1 = vergelijk(R,L1), c2 = vergelijk(R,L2);
    if (c1 > 0 || c2 > 0) weiger("afrondstraal groter dan het aangrenzende vlak");
    QP e1{u1.r/L1,u1.t/L1}, e2{u2.r/L2,u2.t/L2};
    const QP& V = *k1.q.exact;
    QP T1{V.r-e1.r*R,V.t-e1.t*R}, T2{V.r+e2.r*R,V.t+e2.t*R};
    QP C{T1.r+e2.r*R,T1.t+e2.t*R};
    if (C.r.teken() < 0) weiger("afronding over de as");
    int bol = kruis(e1,e2).teken();
    if (c1) nieuw.push_back(deel(k1,k1.p,ipq(T1)));
    IS a;
    a.soort = IS::boog;
    a.p = c1 ? ipq(T1) : k1.p;
    a.q = c2 ? ipq(T2) : k2.q;
    a.cr = maak(C.r); a.ct = maak(C.t); a.rho = maak(R);
    a.ccw = bol > 0;
    a.asmidden = !C.r.teken();
    nieuw.push_back(a);
    if (c2) nieuw.push_back(deel(k2,ipq(T2),k2.q));
    return true;
}

struct Bewerking2 {
    bool afrond;
    std::vector<std::pair<double,double>> hoeken;   // (r, t) van de gekozen cirkels
    Q d1, d2;                                        // afstanden of straal
    std::optional<Q> hoek;                           // graden bij afstand + hoek
    std::optional<std::pair<double,double>> vlak;    // (r, t) van het referentiepunt
};

void bewerk(std::vector<std::vector<IS>>& cycli, const Bewerking2& b, double tol) {
    for (auto [r0,t0] : b.hoeken) {
        int ci = -1, ii = -1;
        for (int c = 0; c < int(cycli.size()); ++c)
            for (int i = 0; i < int(cycli[c].size()); ++i) {
                const auto& q = cycli[c][i].q;
                if (dafst(waarde(q.r),waarde(q.t),r0,t0) <= tol) {
                    if (ci >= 0) weiger("gekozen rand niet eenduidig");
                    ci = c; ii = i;
                }
            }
        if (ci < 0) weiger("gekozen cirkel is geen rand van het lichaam");
        auto& c = cycli[ci];
        const int n = int(c.size());
        IS k1 = c[ii], k2 = c[(ii+1)%n];
        if (k1.soort == IS::as || k2.soort == IS::as) weiger("rand op de as");
        const IP V = k1.q;
        std::vector<IS> nieuw;
        if (!b.afrond) {
            IP A, B;
            bool opA = false, opB = false;
            if (b.hoek) {
                // d op het referentievlak, dan onder de hoek naar het andere vlak
                bool ref1 = afstand_tot(k1,b.vlak->first,b.vlak->second) <=
                            afstand_tot(k2,b.vlak->first,b.vlak->second);
                const IS& ref = ref1 ? k1 : k2;
                const IS& ander = ref1 ? k2 : k1;
                if (ref.soort != IS::lijn) weiger("hoek gemeten tegen een gebogen vlak");
                auto [X,op] = op_afstand(ref,!ref1,b.d1);
                G L = maak(b.d1);
                G wr = (V.r-X.r)/L, wt = (V.t-X.t)/L;
                // Beide draaizinnen; het snijpunt het dichtst bij V is de afschuining.
                G h = maak(*b.hoek)*pi()/maak(180);
                auto [sn,cs] = sincos(h);
                std::optional<IP> Yb;
                double beste = 0;
                for (int zin : {1,-1}) {
                    G dr = wr*cs - wt*sn*maak(zin), dt = wr*sn*maak(zin) + wt*cs;
                    try {
                        IP Y = straal_snijdt(X,dr,dt,ander);
                        double a = dafst(waarde(Y.r),waarde(Y.t),waarde(V.r),waarde(V.t));
                        if (!Yb || a < beste) { Yb = Y; beste = a; }
                    } catch (const NietOndersteund&) {}
                }
                if (!Yb) weiger("afschuining onder deze hoek raakt het andere vlak niet");
                IP Y = *Yb;
                if (ref1) { A = X; opA = op; B = Y; } else { B = X; opB = op; A = Y; }
            } else {
                Q da = b.d1, db = b.d2;
                if (b.vlak && afstand_tot(k1,b.vlak->first,b.vlak->second) >
                              afstand_tot(k2,b.vlak->first,b.vlak->second)) std::swap(da,db);
                std::tie(A,opA) = op_afstand(k1,false,da);
                std::tie(B,opB) = op_afstand(k2,true,db);
            }
            if (!opA) nieuw.push_back(deel(k1,k1.p,A));
            IS l; l.soort = IS::lijn; l.p = A; l.q = B;
            nieuw.push_back(l);
            if (!opB) nieuw.push_back(deel(k2,B,k2.q));
        } else if (!rechte_afronding(k1,k2,b.d1,nieuw)) {
            const G r = maak(b.d1);
            auto [ar,at] = raak(k1,V);
            auto [br,bt] = raak(k2,V);
            int bol = teken(ar*bt - at*br);   // linksaf = bolle hoek
            if (!bol) weiger("raakvlakken in één lijn");
            // Verschuif beide dragers naar links (bol) of rechts (hol).
            struct Off { bool lijn; G pr, pt, ur, ut, cr, ct, R; };
            auto verschuif = [&](const IS& s) {
                Off o;
                if (s.soort == IS::lijn) {
                    G ur = s.q.r-s.p.r, ut = s.q.t-s.p.t, L = wortel(kw2(ur,ut));
                    G nr = -ut/L*maak(bol), nt = ur/L*maak(bol);
                    o.lijn = true; o.pr = s.p.r+nr*r; o.pt = s.p.t+nt*r; o.ur = ur; o.ut = ut;
                } else {
                    // links van een boog tegen de klok in ligt het middelpunt
                    int naar_midden = (s.ccw ? 1 : -1)*bol;
                    o.lijn = false; o.cr = s.cr; o.ct = s.ct; o.R = s.rho - r*maak(naar_midden);
                    if (teken(o.R) <= 0) weiger("afrondstraal te groot voor de boog");
                }
                return o;
            };
            Off o1 = verschuif(k1), o2 = verschuif(k2);
            std::vector<std::pair<G,G>> kand;
            if (o1.lijn && o2.lijn) {
                G den = o1.ur*o2.ut - o1.ut*o2.ur;
                if (!teken(den)) weiger("evenwijdige vlakken");
                G fr = o2.pr-o1.pr, ft = o2.pt-o1.pt;
                G s = (fr*o2.ut - ft*o2.ur)/den;
                kand.push_back({o1.pr+o1.ur*s,o1.pt+o1.ut*s});
            } else if (o1.lijn != o2.lijn) {
                const Off& l = o1.lijn ? o1 : o2;
                const Off& k = o1.lijn ? o2 : o1;
                G fr = l.pr-k.cr, ft = l.pt-k.ct;
                G A = kw2(l.ur,l.ut), B = l.ur*fr + l.ut*ft, C = kw2(fr,ft) - k.R*k.R;
                G D = B*B - A*C;
                if (teken(D) < 0) weiger("geen raakcirkel");
                G w = wortel(D);
                for (int z : {-1,1}) {
                    G s = (-B + w*maak(z))/A;
                    kand.push_back({l.pr+l.ur*s,l.pt+l.ut*s});
                }
            } else {
                G dr = o2.cr-o1.cr, dt = o2.ct-o1.ct, d2 = kw2(dr,dt);
                if (!teken(d2)) weiger("concentrische bogen");
                G d = wortel(d2);
                G a = (o1.R*o1.R - o2.R*o2.R + d2)/(d*maak(2));
                G h = wortel(o1.R*o1.R - a*a);
                for (int z : {-1,1})
                    kand.push_back({o1.cr+(dr*a - dt*h*maak(z))/d,o1.ct+(dt*a + dr*h*maak(z))/d});
            }
            // voetpunten op beide stukken; kies het middelpunt het dichtst bij V
            auto voet = [&](const IS& s, const G& cr, const G& ct, IP& T, bool& einde, bool vooruit) {
                if (s.soort == IS::lijn) {
                    G ur = s.q.r-s.p.r, ut = s.q.t-s.p.t;
                    G u = ((cr-s.p.r)*ur + (ct-s.p.t)*ut)/kw2(ur,ut);
                    if (teken(u) < 0 || teken(u-maak(1)) > 0) return false;
                    T = IP{s.p.r+ur*u,s.p.t+ut*u,{}};
                    einde = vooruit ? exact_nul(u-maak(1)) : exact_nul(u);
                    if (vooruit && exact_nul(u-maak(1))) T = s.q;
                    if (!vooruit && exact_nul(u)) T = s.p;
                    return true;
                }
                G dr = cr-s.cr, dt = ct-s.ct, L = wortel(kw2(dr,dt));
                for (int z : {1,-1}) {
                    G tr = s.cr+dr/L*s.rho*maak(z), tt = s.ct+dt/L*s.rho*maak(z);
                    int a = teken(tt-s.p.t), b = teken(tt-s.q.t);
                    if (teken(tr) >= 0 && a*b <= 0) {
                        T = IP{tr,tt,{}}; einde = false;
                        return true;
                    }
                }
                return false;
            };
            std::optional<std::tuple<double,G,G,IP,IP,bool,bool>> best;
            for (auto& [cr,ct] : kand) {
                IP T1, T2;
                bool e1 = false, e2 = false;
                if (!voet(k1,cr,ct,T1,e1,false) || !voet(k2,cr,ct,T2,e2,true)) continue;
                double dv = dafst(waarde(cr),waarde(ct),waarde(V.r),waarde(V.t));
                if (!best || dv < std::get<0>(*best)) best.emplace(dv,cr,ct,T1,T2,e1,e2);
            }
            if (!best) weiger("afronding past niet tussen de aangrenzende vlakken");
            auto& [dv,cr,ct,T1,T2,e1,e2] = *best;
            (void)dv;
            if (!e1) nieuw.push_back(deel(k1,k1.p,T1));
            IS a;
            a.soort = IS::boog; a.p = T1; a.q = T2; a.cr = cr; a.ct = ct; a.rho = r;
            a.ccw = bol > 0;
            a.asmidden = exact_nul(cr);
            nieuw.push_back(a);
            if (!e2) nieuw.push_back(deel(k2,T2,k2.q));
        }
        std::vector<IS> rest;
        for (int j = ii+2; j < ii+n; ++j) rest.push_back(c[j%n]);
        std::vector<IS> uit = nieuw;
        uit.insert(uit.end(),rest.begin(),rest.end());
        // Langs de as: verbind het nieuwe begin en einde met de bestaande asstukken.
        for (std::size_t j = 0; j < uit.size(); ++j) {
            auto& a = uit[j];
            auto& v = uit[(j+1)%uit.size()];
            if (v.soort == IS::as) v.p = a.q;
            if (a.soort == IS::as) a.q = v.p;
        }
        // Een nieuw eindpunt op de as zonder asstuk ertussen: voeg het toe.
        std::vector<IS> af;
        for (std::size_t j = 0; j < uit.size(); ++j) {
            af.push_back(uit[j]);
            const auto& a = uit[j];
            const auto& v = uit[(j+1)%uit.size()];
            if (a.soort != IS::as && v.soort != IS::as && exact_nul(a.q.r) && exact_nul(v.p.r) &&
                !(exact_nul(a.q.t-v.p.t))) {
                IS s; s.soort = IS::as; s.p = a.q; s.q = v.p; af.push_back(s);
            }
        }
        // Lege asstukken weg.
        c.clear();
        for (auto& s : af)
            if (!(s.soort == IS::as && exact_nul(s.p.t-s.q.t) && exact_nul(s.p.r-s.q.r))) c.push_back(s);
    }
}

// ------------------------------------------------------------- integralen
struct Som { G V, Mz, R3, RT2, A; };
Som integralen(const std::vector<std::vector<IS>>& cycli) {
    Som s{maak(0),maak(0),maak(0),maak(0),maak(0)};
    const G twee = maak(2), drie = maak(3), vier = maak(4), zes = maak(6), acht = maak(8);
    for (const auto& c : cycli) for (const auto& k : c) {
        if (k.soort == IS::as) continue;
        if (k.soort == IS::lijn) {
            const G &r0 = k.p.r, &t0 = k.p.t, &r1 = k.q.r, &t1 = k.q.t;
            G dt = t1-t0;
            s.V = s.V + dt*(r0*r0 + r0*r1 + r1*r1)/zes;
            s.Mz = s.Mz + dt*(drie*r0*r0*t0 + r0*r0*t1 + twee*r0*r1*t0 + twee*r0*r1*t1 + r1*r1*t0 + drie*r1*r1*t1)/maak(24);
            s.R3 = s.R3 + dt*(r0*r0*r0*r0 + r0*r0*r0*r1 + r0*r0*r1*r1 + r0*r1*r1*r1 + r1*r1*r1*r1)/maak(20);
            s.RT2 = s.RT2 + dt*(zes*r0*r0*t0*t0 + drie*r0*r0*t0*t1 + r0*r0*t1*t1 + drie*r0*r1*t0*t0
                    + vier*r0*r1*t0*t1 + drie*r0*r1*t1*t1 + r1*r1*t0*t0 + drie*r1*r1*t0*t1 + zes*r1*r1*t1*t1)/maak(60);
            s.A = s.A + (r0+r1)*wortel(kw2(r1-r0,t1-t0))/twee;
            continue;
        }
        const G &cr = k.cr, &ct = k.ct, &rho = k.rho;
        auto SC = [&](const IP& p) { return std::pair<G,G>{(p.t-ct)/rho,(p.r-cr)/rho}; };
        auto [S0,C0] = SC(k.p);
        auto [S1,C1] = SC(k.q);
        // Hoekverschil, alleen nodig als het middelpunt niet op de as ligt.
        G da = maak(0);
        if (!exact_nul(cr)) {
            G x = C0*C1 + S0*S1, y = C0*S1 - S0*C1;   // cos en sin van het verschil
            int sx = 0;
            try { sx = teken(x); } catch (Onbeslist&) { sx = 0; }
            if (sx > 0) da = atan(y/x);
            else {
                int sy = teken(y);
                da = pi()*maak(sy)/twee - atan(x/y);
            }
        }
        auto GV = [&](const G& S, const G& C) {
            return C*S*cr*rho*rho/twee - S*S*S*rho*rho*rho/zes + S*cr*cr*rho/twee + S*rho*rho*rho/twee;
        };
        auto GMz = [&](const G& S, const G& C) {
            G C2 = C*C, S2 = S*S;
            return -C2*C2*rho*rho*rho*rho/acht - C2*C*cr*rho*rho*rho/drie + C*S*cr*ct*rho*rho/twee
                   - S2*S*ct*rho*rho*rho/zes + S2*cr*cr*rho*rho/vier + S*cr*cr*ct*rho/twee + S*ct*rho*rho*rho/twee;
        };
        auto GR3 = [&](const G& S, const G& C) {
            G r2 = rho*rho, r3 = r2*rho, r4 = r2*r2, r5 = r4*rho, S2 = S*S, S3 = S2*S;
            return C*C*C*S*cr*r4/vier + C*S*cr*cr*cr*r2/twee + drie*C*S*cr*r4/acht + S3*S2*r5/maak(20)
                   - S3*cr*cr*r3/twee - S3*r5/zes + S*cr*cr*cr*cr*rho/vier + drie*S*cr*cr*r3/twee + S*r5/vier;
        };
        auto GRT2 = [&](const G& S, const G& C) {
            G r2 = rho*rho, r3 = r2*rho, r4 = r2*r2, r5 = r4*rho, S2 = S*S, S3 = S2*S, C2 = C*C;
            return -C2*C2*ct*r4/vier - C2*C*S*cr*r4/vier - twee*C2*C*cr*ct*r3/drie + C*S*cr*ct*ct*r2/twee
                   + C*S*cr*r4/acht - S3*S2*r5/maak(10) + S3*cr*cr*r3/zes - S3*ct*ct*r3/zes + S3*r5/zes
                   + S2*cr*cr*ct*r2/twee + S*cr*cr*ct*ct*rho/twee + S*ct*ct*r3/twee;
        };
        G kV = cr*rho*rho/twee;
        G kMz = cr*ct*rho*rho/twee;
        G kR3 = cr*rho*rho*(vier*cr*cr + drie*rho*rho)/acht;
        G kRT2 = cr*rho*rho*(vier*ct*ct + rho*rho)/acht;
        s.V = s.V + kV*da + GV(S1,C1) - GV(S0,C0);
        s.Mz = s.Mz + kMz*da + GMz(S1,C1) - GMz(S0,C0);
        s.R3 = s.R3 + kR3*da + GR3(S1,C1) - GR3(S0,C0);
        s.RT2 = s.RT2 + kRT2*da + GRT2(S1,C1) - GRT2(S0,C0);
        G A = cr*rho*da + S1*rho*rho - S0*rho*rho;
        s.A = s.A + (k.ccw ? A : -A);
    }
    G tp = pi()*twee;
    return {s.V*tp,s.Mz*tp,s.R3*tp,s.RT2*tp,s.A*tp};
}


// ------------------------------------------------- exacte vlakbewerkingen
namespace vx = vlakexact;
vx::Gebied naar_exact(const Gebied& g) {
    std::vector<std::pair<Z,vx::Ex>> wortels;
    auto ex = [&](const Kw& a) {
        if (!a.q.teken()) return vx::Ex(a.p);
        // q·√c met een grote c en een kleine q: schaal met 2^m (m = de helft van de bits van c), zodat beide
        // factoren van gewone grootte zijn; de vaste-kommabenadering verliest anders de kleine factor.
        // alleen grote wortelgetallen schalen: kleine blijven gelijk aan de wortels die vlakexact zelf maakt
        const std::size_t m = a.c.bits() > 160 ? a.c.bits()/2 - 64 : 0;
        vx::Ex w;
        bool gevonden = false;
        for (auto& [c,x] : wortels) if (!vergelijk(c,a.c)) { w = x; gevonden = true; break; }
        if (!gevonden) { w = vx::wortel(vx::Ex(Q(a.c,Z(1).schuif(2*m)))); wortels.push_back({a.c,w}); }
        return vx::Ex(a.p) + vx::Ex(a.q*Q(Z(1).schuif(m)))*w;
    };
    auto pt = [&](const WP& w) { return vx::Pt{ex(w.r),ex(w.t)}; };
    vx::Gebied uit;
    for (const auto& c : g.cycli) {
        vx::Cyclus cy;
        for (const auto& s : c) {
            vx::Stuk x;
            x.p = pt(s.p); x.q = pt(s.q);
            if (s.drager < 0) x.v = {vx::Ex(),vx::Ex(vgl(s.q.t,s.p.t) > 0 ? 1 : -1)};
            else {
                const auto& d = g.dragers[s.drager];
                if (d.boog) {
                    x.boog = true; x.c = {vx::Ex(),vx::Ex(d.c)}; x.R = vx::Ex(d.R);
                    x.ccw = vgl(s.q.t,s.p.t) > 0;
                } else {
                    QP u = min(d.b,d.a);
                    const bool mee = vgl(sleutel(d,s.q),sleutel(d,s.p)) > 0;
                    x.v = mee ? vx::Pt{vx::Ex(u.r),vx::Ex(u.t)} : vx::Pt{vx::Ex(-u.r),vx::Ex(-u.t)};
                }
            }
            cy.push_back(x);
        }
        uit.push_back(std::move(cy));
    }
    return uit;
}
G gx(const vx::Ex& e) {
    try { return {vx::benader(e,P)}; }
    catch (vx::Onbepaald&) { throw Onbeslist{}; }
}
IP ipx(const vx::Pt& p) {
    IP x{gx(p.r),gx(p.t),{}};
    const Q *r = p.r.rationaal(), *t = p.t.rationaal();
    if (r && t) x.exact = QP{*r,*t};
    return x;
}
} // namespace

// ---------------------------------------------------------------- lichaam
struct Lichaam {
    Gebied gebied;
    std::vector<Bewerking2> bewerkingen;
    std::shared_ptr<const vx::Gebied> exact;   // na een vlakbewerking: de exacte doorsnede
    Q deel;                                    // gedeeltelijke omwenteling in graden (0 = volledig)
    double hoek0 = 0;                          // hoek van het beginvlak (radialen)
    int zin = 1;                               // +1 tegen de klok in, van boven gezien
    double tol;
    double rmax;
    mutable std::map<std::size_t,std::vector<std::vector<IS>>> cache;
    // Intervalvorm bij precisie p; gooit Onbeslist.
    const std::vector<std::vector<IS>>& vorm(std::size_t p) const {
        P = p;
        if (auto i = cache.find(p); i != cache.end()) return i->second;
        return cache.emplace(p,maak_vorm()).first->second;
    }
    std::vector<std::vector<IS>> maak_vorm() const {
        std::vector<std::vector<IS>> cycli;
        if (exact) {
            for (const auto& c : *exact) {
                std::vector<IS> v;
                for (const auto& s : c) {
                    IS x;
                    x.p = ipx(s.p); x.q = ipx(s.q);
                    if (vx::op_as(s)) x.soort = IS::as;
                    else if (s.boog) {
                        x.soort = IS::boog;
                        x.cr = gx(s.c.r); x.ct = gx(s.c.t); x.rho = gx(s.R); x.ccw = s.ccw;
                        const Q* cr = s.c.r.rationaal();
                        x.asmidden = cr && !cr->teken();
                    } else {
                        x.soort = IS::lijn;
                        x.vorm = !vx::vgl(s.p.t,s.q.t) ? 0 : !vx::vgl(s.p.r,s.q.r) ? 1 : 2;
                    }
                    v.push_back(x);
                }
                cycli.push_back(std::move(v));
            }
            return cycli;
        }
        for (const auto& c : gebied.cycli) {
            std::vector<IS> v;
            for (const auto& s : c) {
                IS x;
                x.p = ip(s.p); x.q = ip(s.q);
                if (s.drager < 0) x.soort = IS::as;
                else {
                    const auto& d = gebied.dragers[s.drager];
                    if (d.boog) {
                        x.soort = IS::boog; x.cr = maak(0); x.ct = maak(d.c); x.rho = maak(d.R);
                        x.asmidden = true;
                        // De boog loopt tegen de klok in als t stijgt.
                        x.ccw = vgl(s.q.t,s.p.t) > 0;
                    } else x.soort = IS::lijn;
                }
                v.push_back(x);
            }
            cycli.push_back(std::move(v));
        }
        for (const auto& b : bewerkingen) bewerk(cycli,b,tol);
        return cycli;
    }
};

struct Opdracht { Json ops; };

std::shared_ptr<const Opdracht> zoek(std::string_view bank, std::string_view naam) {
    try {
        Lezer lz{bank};
        Json b = lz.waarde();
        for (const auto& g : b.a) {
            const auto* n = g.veld("naam");
            if (!n || n->s != naam) continue;
            if (const auto* o = g.veld("ops")) return std::make_shared<Opdracht>(Opdracht{*o});
        }
    } catch (NietVanToepassing&) {}
    return nullptr;
}

namespace {
// De vormen rechtstreeks als exact gebied (nodig voor de torus: een schijf buiten de as).
vx::Gebied exacte_vorm(const std::vector<Prim>& prims, const std::vector<int>& bew) {
    std::vector<vx::Gebied> v;
    std::vector<int> b;
    for (std::size_t i = 0; i < prims.size(); ++i) {
        const auto& p = prims[i];
        using vx::Ex;
        switch (p.soort) {
        case Prim::cyl: v.push_back(vx::cilinder(Ex(p.t0),Ex(p.t1),Ex(p.r1))); break;
        case Prim::kegel: v.push_back(vx::kegelstomp(Ex(p.t0),Ex(p.t1),Ex(p.r1),Ex(p.r2))); break;
        case Prim::bol: v.push_back(vx::bolschijf(Ex(p.c),Ex(p.R))); break;
        case Prim::plak: v.push_back(vx::plak(Ex(p.t0),Ex(p.t1),Ex(p.r1))); break;
        case Prim::torus: {
            // De omwenteling van de hele schijf: ligt ze over de as, dan telt ook haar spiegelbeeld.
            v.push_back(vx::cirkelgebied({Ex(p.R),Ex(p.c)},Ex(p.r1)));
            if (vergelijk(p.R,p.r1) < 0) {
                b.push_back(bew[i]);
                v.push_back(vx::cirkelgebied({Ex(-p.R),Ex(p.c)},Ex(p.r1)));
                b.push_back(bew[i] == 0 ? 1 : bew[i]);
                continue;
            }
            break;
        }
        case Prim::omw: {
            std::vector<vx::Pt> pt;
            for (const auto& [r,z] : p.profiel) pt.push_back({Ex(r),Ex(z)});
            v.push_back(vx::veelhoek(pt));
            break;
        }
        case Prim::veeg: {
            std::vector<vx::Gebied> d;
            std::vector<int> db;
            for (const auto& l : p.lussen) {
                if (l.cirkel) d.push_back(vx::cirkelgebied({Ex(l.pt[0].first),Ex(l.pt[0].second)},Ex(l.R)));
                else {
                    std::vector<vx::Pt> pt;
                    for (const auto& [r,z] : l.pt) pt.push_back({Ex(r),Ex(z)});
                    d.push_back(vx::veelhoek(pt));
                }
                db.push_back(db.empty() ? 0 : 2);
            }
            v.push_back(vx::csg(d,db));
            break;
        }
        }
        b.push_back(bew[i]);
    }
    return vx::csg(v,b);
}

void vlakbewerking(Lichaam& L, const std::vector<const Json*>& ops, const vx::Gebied* basis) {
    auto tekst = [&](const Json* o, const char* veld, const char* standaard) {
        const Json* v = o ? o->veld(veld) : nullptr;
        return v ? v->s : std::string(standaard);
    };
    auto grootste = [](const vx::Gebied& g) {
        double r = 0;
        for (const auto& c : g) for (const auto& s : c) for (const vx::Pt* p : {&s.p,&s.q}) r = std::max(r,vx::dbl(p->r));
        return r;
    };
    try {
        vx::Gebied M = vx::normaal(basis ? *basis : naar_exact(L.gebied));
        // Afrondingen vooraf, exact: de boog raakt beide aansluitende stukken.
        for (const auto& b : L.bewerkingen) {
            if (!b.afrond || b.hoek || b.vlak || vergelijk(b.d1,b.d2)) throw NietVanToepassing{};
            M = vx::afronden(M,b.hoeken,vx::Ex(b.d1),1e-7*std::max(1.,L.rmax));
        }
        L.bewerkingen.clear();
        vx::Gebied uit = M;   // zonder verdere bewerking: alleen de afrondingen
        for (const Json* opp : ops) {
        const Json& op = *opp;
        const auto& naam = op.a[0].s;
        auto opties = [&](std::size_t i) -> const Json* { return op.a.size() > i && op.a[i].soort == Json::object ? &op.a[i] : nullptr; };
        const double tol = 1e-7*std::max(1.,grootste(M));
        if (naam == "offset") {
            if (tekst(opties(2),"verbinding","boog") != "boog") throw NietVanToepassing{};
            const Q d = getal(op.a.at(1));
            if (!d.teken()) weiger("offset nul");
            uit = d.teken() > 0 ? vx::groei(M,vx::Ex(d)) : vx::krimp(M,vx::Ex(-d));
        } else if (naam == "verwijder" || naam == "verplaats") {
            // ["verwijder", keuze] en ["verplaats", keuze, [0, 0, dz]]
            const auto& sel = op.a.at(1);
            const auto* soort = sel.veld("soort");
            const auto* punten = sel.veld("punten");
            if (!soort || soort->s != "vlakken" || !punten || punten->a.empty()) throw NietVanToepassing{};
            std::vector<std::pair<double,double>> pt;
            for (const auto& x : punten->a) pt.push_back({wis::hypot(dbl(x.a.at(0)),dbl(x.a.at(1))),dbl(x.a.at(2))});
            const auto k = vx::kies(M,pt,tol);
            if (naam == "verwijder") uit = vx::verwijder(M,k);
            else {
                const auto& d = op.a.at(2);
                if (d.a.size() != 3 || getal(d.a[0]).teken() || getal(d.a[1]).teken()) throw NietVanToepassing{};
                uit = vx::verplaats(M,k,vx::Ex(getal(d.a[2])));
            }
        } else if (naam == "lossing") {
            // ["lossing", keuze, trekrichting, punt van het neutrale vlak, hoek in graden, {scheiding}]
            const auto& sel = op.a.at(1);
            const auto* soort = sel.veld("soort");
            const auto* punten = sel.veld("punten");
            if (!soort || soort->s != "vlakken" || !punten || op.a.size() < 5) throw NietVanToepassing{};
            const auto& tr = op.a.at(2);
            const auto& nv = op.a.at(3);
            if (tr.a.size() != 3 || nv.a.size() != 3) throw NietVanToepassing{};
            if (getal(tr.a[0]).teken() || getal(tr.a[1]).teken() || getal(nv.a[0]).teken() || getal(nv.a[1]).teken())
                throw NietVanToepassing{};
            const Q tz = getal(tr.a[2]);
            if (vergelijk(tz,Q(1)) && vergelijk(tz,Q(-1))) throw NietVanToepassing{};
            const Q hoek = getal(op.a.at(4));
            const Q k3 = hoek/Q(3);
            if (vergelijk(k3.n,Z(1))) throw NietVanToepassing{};   // alleen veelvouden van 3°
            const Json* o = opties(5);
            const bool scheiding = o && o->veld("scheiding") && o->veld("scheiding")->s == "true";
            std::vector<std::pair<double,double>> pt;
            for (const auto& x : punten->a) pt.push_back({wis::hypot(dbl(x.a.at(0)),dbl(x.a.at(1))),dbl(x.a.at(2))});
            const auto k = vx::kies(M,pt,tol);
            uit = vx::lossing(M,k,tz.teken(),vx::Ex(getal(nv.a[2])),vx::tan_drie_graden(std::stoll(k3.t.tekst())),scheiding);
        } else {
            const auto& sel = op.a.at(1);
            const auto* soort = sel.veld("soort");
            const auto* punten = sel.veld("punten");
            if (!soort || soort->s != "vlakken" || !punten) throw NietVanToepassing{};
            std::vector<std::pair<double,double>> pt;
            for (const auto& x : punten->a) pt.push_back({wis::hypot(dbl(x.a.at(0)),dbl(x.a.at(1))),dbl(x.a.at(2))});
            const Q t = getal(op.a.at(2));
            if (t.teken() <= 0) weiger("dikte niet positief");
            const auto k = vx::kies(M,pt,tol);
            const Json* o = opties(3);
            if (tekst(o,"verbinding","boog") != "boog") throw NietVanToepassing{};
            if (naam == "schil") {
                const auto z = tekst(o,"zijde","binnen");
                if (z != "binnen" && z != "buiten") throw NietVanToepassing{};
                uit = vx::schil(M,k,vx::Ex(t),z == "buiten");
            } else {
                const auto z = tekst(o,"zijde","buiten");
                const int zijde = z == "buiten" ? -1 : z == "binnen" ? 1 : z == "beide" ? 0 : 2;
                if (zijde == 2) throw NietVanToepassing{};
                uit = vx::verdik(M,k,vx::Ex(t),zijde);
            }
        }
        if (uit.empty()) weiger("leeg lichaam na de bewerking");
        if (opp != ops.back()) M = vx::normaal(uit);   // alleen als er nog een bewerking volgt
        }
        double rmax = 0, tmax = 0;
        for (const auto& c : uit) for (const auto& s : c) {
            for (const vx::Pt* p : {&s.p,&s.q}) { rmax = std::max(rmax,vx::dbl(p->r)); tmax = std::max(tmax,std::abs(vx::dbl(p->t))); }
            if (s.boog) rmax = std::max(rmax,vx::dbl(s.c.r) + vx::dbl(s.R));
        }
        L.exact = std::make_shared<const vx::Gebied>(vx::voor_meting(uit));
        L.rmax = rmax;
        L.tol = 1e-9*std::max({1.,rmax,tmax});
    } catch (NietOndersteund&) { throw; }
    catch (NietVanToepassing&) { throw; }
    catch (std::exception& e) { weiger(std::string("vlakbewerking: ")+e.what()); }
}
} // namespace

std::shared_ptr<const Lichaam> bouw(const Opdracht& opdracht) {
    try {
        const Json& ops = opdracht.ops;
        if (ops.soort != Json::lijst || ops.a.empty()) return nullptr;
        std::vector<Prim> prims;
        std::vector<int> bew;
        auto L = std::make_shared<Lichaam>();
        Q rmax(0);
        bool randen = false, torus = false, spil = false;   // spil: spiltorus (R < r)
        bool eigen = false;                                // een vorm die alleen deze route kent (veeg)
        std::vector<const Json*> vlakops;
        std::vector<std::pair<int,const Json*>> dozen;
        for (const auto& op : ops.a) {
            if (op.soort != Json::lijst || op.a.empty() || op.a[0].soort != Json::tekst) return nullptr;
            const auto& naam = op.a[0].s;
            int b = naam == "basis" ? 0 : naam == "plus" ? 1 : naam == "min" ? 2 : naam == "snij" ? 3 : -1;
            if (b >= 0) {
                if (randen || !vlakops.empty()) return nullptr;   // vorm na een bewerking: andere route
                const auto& p = op.a.at(1);
                if (p.soort != Json::lijst || p.a.empty()) return nullptr;
                const auto& soort = p.a[0].s;
                auto opas = [&](const Json& c) {
                    if (c.soort != Json::lijst || c.a.size() != 3) throw NietVanToepassing{};
                    if (getal(c.a[0]).teken() || getal(c.a[1]).teken()) throw NietVanToepassing{};
                    return getal(c.a[2]);
                };
                Prim x{};
                if (soort == "cyl") {
                    if (p.a.size() != 5 || p.a[4].s != "z") return nullptr;
                    x.soort = Prim::cyl; x.t0 = opas(p.a[1]); x.r1 = getal(p.a[2]); x.t1 = x.t0+getal(p.a[3]);
                    rmax = vergelijk(x.r1,rmax) > 0 ? x.r1 : rmax;
                } else if (soort == "kegel") {
                    if (p.a.size() != 6 || p.a[5].s != "z") return nullptr;
                    x.soort = Prim::kegel; x.t0 = opas(p.a[1]); x.r1 = getal(p.a[2]); x.r2 = getal(p.a[3]);
                    x.t1 = x.t0+getal(p.a[4]);
                    for (auto& r : {x.r1,x.r2}) if (vergelijk(r,rmax) > 0) rmax = r;
                } else if (soort == "bol") {
                    if (p.a.size() != 3) return nullptr;
                    x.soort = Prim::bol; x.c = opas(p.a[1]); x.R = getal(p.a[2]);
                    rmax = vergelijk(x.R,rmax) > 0 ? x.R : rmax;
                } else if (soort == "torus") {
                    if (p.a.size() != 6) return nullptr;
                    if (getal(p.a[4]).teken() || vergelijk(getal(p.a[5]),Q(360))) return nullptr;
                    x.soort = Prim::torus; x.c = opas(p.a[1]); x.R = getal(p.a[2]); x.r1 = getal(p.a[3]);
                    if (x.R.teken() < 0 || x.r1.teken() <= 0) return nullptr;
                    x.t0 = x.c-x.r1; x.t1 = x.c+x.r1;
                    if (vergelijk(x.R+x.r1,rmax) > 0) rmax = x.R+x.r1;
                    torus = true;
                    if (vergelijk(x.R,x.r1) < 0) spil = true;   // spiltorus (R < r)
                } else if (soort == "veeg") {
                    // ["veeg", {"profiel": [lus, ...], "pad": ["boog", [0,0,c], [0,0,±1], graden]}]
                    // lus: ["cirkel", [x,y,z], straal] of ["veelhoek", [[x,y,z], ...]]; de eerste is de buitenlus.
                    // Het profiel ligt in een halfvlak door de z-as; het pad is een boog om die as: een
                    // gedeeltelijke omwenteling van het profiel.
                    if (b != 0 || p.a.size() != 2 || p.a[1].soort != Json::object) return nullptr;
                    const Json* pr = p.a[1].veld("profiel");
                    const Json* pd = p.a[1].veld("pad");
                    if (!pr || !pd || pr->soort != Json::lijst || pr->a.empty()) return nullptr;
                    if (pd->a.size() != 4 || pd->a[0].s != "boog") return nullptr;
                    for (int i = 0; i < 2; ++i) if (getal(pd->a[1].a.at(i)).teken() || getal(pd->a[2].a.at(i)).teken()) return nullptr;
                    const Q zc = getal(pd->a[1].a.at(2)), az = getal(pd->a[2].a.at(2));
                    if (zc.teken() || (vergelijk(az,Q(1)) && vergelijk(az,Q(-1)))) return nullptr;
                    const Q gr = getal(pd->a[3]);
                    if (gr.teken() <= 0 || vergelijk(gr,Q(360)) > 0) return nullptr;
                    // halfvlak: as 0 = +x, 1 = +y, 2 = -x, 3 = -y
                    int hv = -1;
                    const bool vol = !vergelijk(gr,Q(360));
                    auto rz = [&](const Json& q) -> std::pair<Q,Q> {
                        if (q.a.size() != 3) throw NietVanToepassing{};
                        const Q x = getal(q.a[0]), y = getal(q.a[1]);
                        if (vol && !y.teken()) {
                            // volle omwenteling van een profiel in het xz-vlak: r = x met teken, de csg snijdt
                            // het deel met r < 0 af (het halfvlak x >= 0 wentelt om)
                            hv = 0;
                            if (vergelijk(x,rmax) > 0) rmax = x;
                            return {x,getal(q.a[2])};
                        }
                        int h = -1; Q r;
                        if (!y.teken() && x.teken() > 0) { h = 0; r = x; }
                        else if (!x.teken() && y.teken() > 0) { h = 1; r = y; }
                        else if (!y.teken() && x.teken() < 0) { h = 2; r = Q(0) - x; }
                        else if (!x.teken() && y.teken() < 0) { h = 3; r = Q(0) - y; }
                        else if (!x.teken() && !y.teken()) throw NietVanToepassing{};   // op de as: niet deze route
                        else throw NietVanToepassing{};
                        if (hv >= 0 && h != hv) throw NietVanToepassing{};
                        hv = h;
                        if (vergelijk(r,rmax) > 0) rmax = r;
                        return {r,getal(q.a[2])};
                    };
                    x.soort = Prim::veeg;
                    for (const auto& l : pr->a) {
                        if (l.soort != Json::lijst || l.a.size() < 2) return nullptr;
                        Prim::Lus lus;
                        if (l.a[0].s == "cirkel") {
                            if (l.a.size() != 3) return nullptr;
                            lus.cirkel = true;
                            lus.pt.push_back(rz(l.a[1]));
                            lus.R = getal(l.a[2]);
                            if (lus.R.teken() <= 0 || (!vol && vergelijk(lus.R,lus.pt[0].first) >= 0)) return nullptr;
                            if (vergelijk(lus.pt[0].first + lus.R,rmax) > 0) rmax = lus.pt[0].first + lus.R;
                        } else if (l.a[0].s == "veelhoek") {
                            for (const auto& q : l.a[1].a) lus.pt.push_back(rz(q));
                            if (lus.pt.size() < 3) return nullptr;
                        } else return nullptr;
                        x.lussen.push_back(lus);
                    }
                    if (vergelijk(gr,Q(360))) L->deel = gr;
                    L->hoek0 = hv*pi_d/2;
                    L->zin = az.teken();
                    torus = true;   // exacte vormroute
                    eigen = true;
                } else if (soort == "omw") {
                    // omwentelingsprofiel (r, z) om de z-as door de oorsprong
                    if (p.a.size() != 3 || p.a[1].soort != Json::lijst) return nullptr;
                    const auto& h = p.a[2];
                    if (h.soort != Json::lijst || h.a.size() != 3) return nullptr;
                    for (const auto& c : h.a) if (getal(c).teken()) return nullptr;
                    x.soort = Prim::omw;
                    for (const auto& q : p.a[1].a) {
                        if (q.soort != Json::lijst || q.a.size() != 2) return nullptr;
                        Q r = getal(q.a[0]), z = getal(q.a[1]);
                        if (r.teken() < 0) return nullptr;
                        if (vergelijk(r,rmax) > 0) rmax = r;
                        x.profiel.push_back({r,z});
                    }
                    if (x.profiel.size() < 3) return nullptr;
                    torus = true;   // exacte vormroute
                } else if (soort == "box") {
                    if (b == 0 || b == 1) return nullptr;
                    x.soort = Prim::plak;
                    dozen.push_back({int(prims.size()),&p});
                } else return nullptr;
                if (x.soort != Prim::plak && x.soort != Prim::omw && x.soort != Prim::veeg && (vergelijk(x.t1,x.t0) < 0)) return nullptr;
                prims.push_back(x);
                bew.push_back(b);
                continue;
            }
            if (naam == "offset" || naam == "schil" || naam == "verdik" || naam == "lossing" || naam == "verwijder" || naam == "verplaats") {
                vlakops.push_back(&op);
                continue;
            }
            if (!vlakops.empty()) return nullptr;
            if (naam != "afschuin" && naam != "afrond") return nullptr;
            randen = true;
            const auto& sel = op.a.at(1);
            const auto* soort = sel.veld("soort");
            const auto* lijst = sel.veld("lijst");
            if (!soort || soort->s != "randen" || !lijst) return nullptr;
            Bewerking2 w;
            w.afrond = naam == "afrond";
            for (const auto& r : lijst->a) {
                if (r.a.size() != 2) return nullptr;
                double x0 = dbl(r.a[0].a.at(0)), y0 = dbl(r.a[0].a.at(1)), z0 = dbl(r.a[0].a.at(2));
                double x1 = dbl(r.a[1].a.at(0)), y1 = dbl(r.a[1].a.at(1)), z1 = dbl(r.a[1].a.at(2));
                double s = std::max({1.,std::abs(x0),std::abs(x1),std::abs(z0)});
                if (std::abs(x0+x1) > 1e-9*s || std::abs(y0+y1) > 1e-9*s || std::abs(z0-z1) > 1e-9*s ||
                    std::abs(std::abs(x1-x0)-std::abs(y1-y0)) > 1e-9*s || std::abs(x1-x0) < 1e-9*s)
                    return nullptr;
                w.hoeken.push_back({std::abs(x1-x0)/2,z0});
            }
            const auto& par = op.a.at(2);
            if (par.soort == Json::getal) { w.d1 = w.d2 = getal(par); }
            else if (par.soort == Json::object && !w.afrond) {
                auto vlak = par.veld("vlak");
                if (vlak) {
                    double px = dbl(vlak->a.at(0)), py = dbl(vlak->a.at(1)), pz = dbl(vlak->a.at(2));
                    w.vlak = std::pair<double,double>{wis::hypot(px,py),pz};
                }
                if (auto a = par.veld("afstanden")) { w.d1 = getal(a->a.at(0)); w.d2 = getal(a->a.at(1)); }
                else if (auto e = par.veld("afstand")) {
                    w.d1 = w.d2 = getal(*e);
                    auto h = par.veld("hoek");
                    if (!h || !vlak) return nullptr;
                    w.hoek = getal(*h);
                    if (vergelijk(*w.hoek,Q(0)) <= 0 || vergelijk(*w.hoek,Q(180)) >= 0) weiger("hoek buiten (0, 180)");
                } else return nullptr;
            } else return nullptr;
            if (w.d1.teken() <= 0 || w.d2.teken() <= 0) weiger("afstand of straal niet positief");
            L->bewerkingen.push_back(w);
        }
        // Zonder bewerking nemen andere routes het over, behalve de spiltorus (STEP).
        const bool vlakop = !vlakops.empty();
        if ((!randen && !vlakop && !spil && !eigen) || prims.empty() || bew.front() != 0) return nullptr;
        // Dozen moeten het hele lichaam dwars omvatten: dan zijn het plakken.
        for (auto [i,p] : dozen) {
            auto h = p->a.at(1), m = p->a.at(2);
            Q x0 = getal(h.a.at(0)), y0 = getal(h.a.at(1)), z0 = getal(h.a.at(2));
            Q dx = getal(m.a.at(0)), dy = getal(m.a.at(1)), dz = getal(m.a.at(2));
            if (vergelijk(x0,-rmax) > 0 || vergelijk(y0,-rmax) > 0 ||
                vergelijk(x0+dx,rmax) < 0 || vergelijk(y0+dy,rmax) < 0) return nullptr;
            prims[i].t0 = z0; prims[i].t1 = z0+dz; prims[i].r1 = rmax*Q(2)+Q(1);
        }
        L->tol = 1e-9*std::max(1.,rmax.waarde());
        L->rmax = rmax.waarde();
        if (torus) {
            vx::Gebied basis;
            try { basis = exacte_vorm(prims,bew); }
            catch (NietVanToepassing&) { throw; }
            catch (std::exception& e) { weiger(std::string("vlakbewerking: ")+e.what()); }
            if (basis.empty()) weiger("leeg lichaam");
            if (vlakop || randen) vlakbewerking(*L,vlakops,&basis);
            else L->exact = std::make_shared<const vx::Gebied>(vx::voor_meting(basis));
        } else {
            L->gebied = gebied(prims,bew);
            if (L->gebied.cycli.empty()) weiger("leeg lichaam");
            if (vlakop) vlakbewerking(*L,vlakops,nullptr);
        }
        // Toets dat de bewerkingen bij een redelijke precisie lukken.
        for (std::size_t p = 96;; p *= 2) {
            try { (void)L->vorm(p); break; }
            catch (Onbeslist&) { if (p >= 3072) weiger("beslissing onbeslist na 3072 bits"); }
        }
        return L;
    } catch (NietVanToepassing&) {
        return nullptr;
    }
}

namespace {
struct Uitslag { G V, A, Mz, R3, RT2; std::size_t p; };
Uitslag reken(const Lichaam& l) {
    for (std::size_t p = 96;; p *= 2) {
        try {
            const auto& c = l.vorm(p);
            auto s = integralen(c);
            auto beslist = [&](const G& x) {
                const auto& b = x.x.c[0];
                Z n = Z(1).schuif(p);
                double lo = Q(b.l,n).waarde(), hi = Q(b.h,n).waarde();
                return lo == hi && std::signbit(lo) == std::signbit(hi);
            };
            if ((beslist(s.V) && beslist(s.A)) || p >= 3072) {
                if (!beslist(s.V) || !beslist(s.A)) weiger("afronding niet beslist na 3072 bits");
                return {s.V,s.A,s.Mz,s.R3,s.RT2,p};
            }
        } catch (Onbeslist&) {
            if (p >= 3072) weiger("beslissing onbeslist na 3072 bits");
        }
    }
}
// De intervalvorm bij de kleinste precisie die alles beslist én waarvan elk getal tot op 1e-15 van de maat van het
// profiel bepaald is: het midden van een breder interval is geen goed afgerond getal. Bij een lichaam van 1e-4 mm met
// maten van zestien cijfers (9,999999999999999e-05) beslist 96 bits alles, maar lag het eindpunt van een boog als
// midden van zijn interval 1e-6 relatief naast de cirkel, en mat de STEP 1,6e-6 te weinig.
const std::vector<std::vector<IS>>& doubles(const Lichaam& l) {
    for (std::size_t p = 96;; p *= 2) {
        try {
            const auto& v = l.vorm(p);
            double maat = 0;
            for (auto& cy : v) for (auto& s : cy) for (const G* g : {&s.p.r,&s.p.t,&s.q.r,&s.q.t})
                maat = std::max(maat,std::abs(waarde(*g)));
            bool smal = true;
            for (auto& cy : v) for (auto& s : cy) {
                for (const G* g : {&s.p.r,&s.p.t,&s.q.r,&s.q.t}) smal = smal && breedte(*g) <= 1e-15*maat;
                if (s.soort == IS::boog) for (const G* g : {&s.cr,&s.ct,&s.rho}) smal = smal && breedte(*g) <= 1e-15*maat;
            }
            if (smal) return v;
            if (p >= 3072) weiger("profiel niet nauwkeurig genoeg te benaderen");
        }
        catch (Onbeslist&) { if (p >= 3072) weiger("beslissing onbeslist"); }
    }
}
}

namespace { double doorsnede_opp(const Lichaam& l); }

Meting meet(const Lichaam& l) {
    auto u = reken(l);
    P = u.p;
    Meting m{};
    m.bits = u.p;
    m.inhoud = waarde(u.V);
    m.oppervlakte = waarde(u.A);
    m.inhoud_fout = breedte(u.V);
    m.oppervlakte_fout = breedte(u.A);
    G z = u.Mz/u.V;
    m.zwaartepunt = {0.,0.,waarde(z)};
    m.fout_zwaartepunt = {0.,0.,breedte(z)};
    G Izz = u.R3;
    G Ixx = u.R3/maak(2) + u.RT2 - u.V*z*z;
    m.traagheid = {{{waarde(Ixx),0.,0.},{0.,waarde(Ixx),0.},{0.,0.,waarde(Izz)}}};
    m.fout_traagheid = {{{breedte(Ixx),0.,0.},{0.,breedte(Ixx),0.},{0.,0.,breedte(Izz)}}};
    const auto& c = doubles(l);
    for (auto& cy : c) for (auto& s : cy) {
        if (s.soort == IS::as) continue;
        if (s.soort == IS::boog) (s.asmidden ? m.vlakken_bol : m.vlakken_torus) += 2;
        else if (exact_nul(s.q.t-s.p.t)) m.vlakken_vlak += 2;
        else if (exact_nul(s.q.r-s.p.r)) m.vlakken_cilinder += 2;
        else m.vlakken_kegel += 2;
    }
    if (l.deel.teken()) {
        // gedeeltelijke omwenteling over deel graden: de mantel naar evenredigheid, plus twee eindvlakken
        const double f = l.deel.waarde()/360, A = doorsnede_opp(l);
        m.inhoud *= f; m.inhoud_fout *= f;
        m.oppervlakte = m.oppervlakte*f + 2*A;
        m.oppervlakte_fout = m.oppervlakte_fout*f + 1e-13*A;
        m.zonder_vorm = true;
        m.vlakken_vlak += 2;
    }
    return m;
}

namespace {
// Profiel in doubles.
struct DS {
    int soort;            // 0 lijn, 1 boog, 2 as
    double r0, t0, r1, t1;
    double cr, ct, rho;
    bool ccw, asmidden;
    int vorm;             // 0 vlak, 1 cilinder, 2 kegel, 3 bol, 4 torus
};
std::vector<std::vector<DS>> profiel(const Lichaam& l) {
    const auto& c = doubles(l);
    std::vector<std::vector<DS>> uit;
    for (auto& cy : c) {
        std::vector<DS> v;
        for (auto& s : cy) {
            DS d{};
            d.soort = s.soort == IS::lijn ? 0 : s.soort == IS::boog ? 1 : 2;
            d.r0 = waarde(s.p.r); d.t0 = waarde(s.p.t); d.r1 = waarde(s.q.r); d.t1 = waarde(s.q.t);
            if (exact_nul(s.p.r)) d.r0 = 0;
            if (exact_nul(s.q.r)) d.r1 = 0;
            if (d.soort == 1) {
                d.cr = waarde(s.cr); d.ct = waarde(s.ct); d.rho = waarde(s.rho); d.ccw = s.ccw;
                d.asmidden = s.asmidden;
                d.vorm = s.asmidden ? 3 : 4;
            } else if (d.soort == 0) {
                if (s.vorm >= 0) d.vorm = s.vorm;
                else if (s.p.exact && s.q.exact)
                    d.vorm = !vergelijk(s.p.exact->t,s.q.exact->t) ? 0 : !vergelijk(s.p.exact->r,s.q.exact->r) ? 1 : 2;
                else d.vorm = exact_nul(s.q.t-s.p.t) ? 0 : exact_nul(s.q.r-s.p.r) ? 1 : 2;
            }
            v.push_back(d);
        }
        // Stukken korter dan de modeltolerantie smelten samen, zoals in elke
        // CAD-kern. De meting rekent wel met het exacte profiel.
        for (bool weg = true; weg && v.size() > 2;) {
            weg = false;
            for (std::size_t j = 0; j < v.size(); ++j) {
                const auto s = v[j];
                if (wis::hypot(s.r1-s.r0,s.t1-s.t0) > l.tol) continue;
                auto& n = v[(j+1)%v.size()];
                n.r0 = s.r0; n.t0 = s.t0;
                v.erase(v.begin()+std::ptrdiff_t(j));
                weg = true;
                break;
            }
        }
        uit.push_back(std::move(v));
    }
    return uit;
}
double hoek_van(const DS& s, double r, double t) { return wis::atan2(t-s.ct,r-s.cr); }
// Oppervlakte van de doorsnede, Green: de som van r dt langs de rand (het gebied links).
double doorsnede_opp(const Lichaam& l) {
    double A = 0;
    for (auto& cy : profiel(l)) for (auto& s : cy) {
        if (s.soort == 2) continue;
        if (s.soort == 0) { A += (s.r0 + s.r1)/2*(s.t1 - s.t0); continue; }
        double a0 = hoek_van(s,s.r0,s.t0), a1 = hoek_van(s,s.r1,s.t1);
        if (s.ccw && a1 < a0) a1 += 2*pi_d;
        if (!s.ccw && a1 > a0) a1 -= 2*pi_d;
        A += s.cr*s.rho*(wis::sin(a1) - wis::sin(a0)) + s.rho*s.rho/2*((a1 - a0) + (wis::sin(2*a1) - wis::sin(2*a0))/2);
    }
    return std::abs(A);
}

// Driehoeken van een vlak gebied met gaten (lussen in (r, t), buitenlussen tegen de klok in, gaten met de
// klok mee); de hoekpunten genummerd over alle lussen na elkaar. Gaten worden met een brug aan hun
// buitenlus gehangen, daarna oren afknippen.
std::vector<std::array<int,3>> trianguleer(const std::vector<std::vector<std::pair<double,double>>>& lussen) {
    std::vector<std::pair<double,double>> Pk;
    std::vector<std::vector<int>> id;
    for (auto& l : lussen) {
        std::vector<int> v;
        for (auto& x : l) { v.push_back(int(Pk.size())); Pk.push_back(x); }
        id.push_back(v);
    }
    auto opp = [&](const std::vector<int>& v) {
        double a = 0;
        for (std::size_t i = 0; i < v.size(); ++i) {
            auto& p = Pk[v[i]]; auto& q = Pk[v[(i+1)%v.size()]];
            a += p.first*q.second - q.first*p.second;
        }
        return a/2;
    };
    auto kruis = [&](int a, int b, int c) {
        return (Pk[b].first-Pk[a].first)*(Pk[c].second-Pk[a].second) - (Pk[b].second-Pk[a].second)*(Pk[c].first-Pk[a].first);
    };
    auto binnen_lus = [&](const std::vector<int>& v, std::pair<double,double> x) {
        bool in = false;
        for (std::size_t i = 0, j = v.size()-1; i < v.size(); j = i++) {
            auto& a = Pk[v[i]]; auto& b = Pk[v[j]];
            if ((a.second > x.second) != (b.second > x.second) &&
                x.first < (b.first-a.first)*(x.second-a.second)/(b.second-a.second) + a.first) in = !in;
        }
        return in;
    };
    auto snijden = [&](int a, int b, int c, int d) {   // open lijnstukken ab en cd snijden elkaar echt
        if (a == c || a == d || b == c || b == d) return false;
        auto k1 = kruis(a,b,c), k2 = kruis(a,b,d), k3 = kruis(c,d,a), k4 = kruis(c,d,b);
        return ((k1 > 0) != (k2 > 0)) && ((k3 > 0) != (k4 > 0)) && k1 && k2 && k3 && k4;
    };
    std::vector<std::array<int,3>> uit;
    std::vector<int> buiten, gaten;
    for (std::size_t i = 0; i < id.size(); ++i) (opp(id[i]) > 0 ? buiten : gaten).push_back(int(i));
    for (int b : buiten) {
        std::vector<int> v = id[std::size_t(b)];
        std::vector<int> mijn;
        for (int g : gaten) if (binnen_lus(id[std::size_t(b)],Pk[id[std::size_t(g)][0]])) mijn.push_back(g);
        std::stable_sort(mijn.begin(),mijn.end(),[&](int x, int y) {
            double mx = -1e300, my = -1e300;
            for (int i : id[std::size_t(x)]) mx = std::max(mx,Pk[i].first);
            for (int i : id[std::size_t(y)]) my = std::max(my,Pk[i].first);
            return mx > my;
        });
        for (std::size_t gi = 0; gi < mijn.size(); ++gi) {
            const auto& h = id[std::size_t(mijn[gi])];
            std::size_t hi = 0;
            for (std::size_t i = 1; i < h.size(); ++i) if (Pk[h[i]].first > Pk[h[hi]].first) hi = i;
            const int H = h[hi];
            std::vector<std::size_t> volg(v.size());
            for (std::size_t i = 0; i < v.size(); ++i) volg[i] = i;
            auto d2 = [&](int a) { double dr = Pk[a].first-Pk[H].first, dt = Pk[a].second-Pk[H].second; return dr*dr+dt*dt; };
            std::stable_sort(volg.begin(),volg.end(),[&](std::size_t x, std::size_t y) { return d2(v[x]) < d2(v[y]); });
            std::size_t keuze = v.size();
            for (std::size_t c : volg) {
                const int V = v[c];
                bool vrij = true;
                for (std::size_t i = 0; i < v.size() && vrij; ++i) if (snijden(H,V,v[i],v[(i+1)%v.size()])) vrij = false;
                for (std::size_t k = gi; k < mijn.size() && vrij; ++k) {
                    const auto& g = id[std::size_t(mijn[k])];
                    for (std::size_t i = 0; i < g.size() && vrij; ++i) if (snijden(H,V,g[i],g[(i+1)%g.size()])) vrij = false;
                }
                if (vrij) { keuze = c; break; }
            }
            if (keuze == v.size()) throw NietOndersteund("STL: geen brug naar een gat");
            std::vector<int> n(v.begin(),v.begin()+std::ptrdiff_t(keuze)+1);
            for (std::size_t i = 0; i <= h.size(); ++i) n.push_back(h[(hi+i)%h.size()]);
            n.insert(n.end(),v.begin()+std::ptrdiff_t(keuze),v.end());
            v = n;
        }
        // oren
        std::size_t bewaker = 0;
        while (v.size() > 3) {
            if (++bewaker > 100000) throw NietOndersteund("STL: driehoeken van een eindvlak");
            bool gevonden = false;
            for (std::size_t i = 0; i < v.size() && !gevonden; ++i) {
                const int a = v[(i+v.size()-1)%v.size()], c = v[i], d = v[(i+1)%v.size()];
                const double k = kruis(a,c,d);
                if (k <= 0) continue;
                bool leeg = true;
                for (int x : v) {
                    if (x == a || x == c || x == d) continue;
                    if (Pk[x] == Pk[a] || Pk[x] == Pk[c] || Pk[x] == Pk[d]) continue;
                    if (kruis(a,c,x) >= 0 && kruis(c,d,x) >= 0 && kruis(d,a,x) >= 0) { leeg = false; break; }
                }
                if (!leeg) continue;
                uit.push_back({a,c,d});
                v.erase(v.begin()+std::ptrdiff_t(i));
                gevonden = true;
            }
            if (!gevonden) throw NietOndersteund("STL: geen oor in een eindvlak");
        }
        if (kruis(v[0],v[1],v[2]) > 0) uit.push_back({v[0],v[1],v[2]});
    }
    return uit;
}

// Punten langs een boog (zonder begin en einde).
std::vector<std::pair<double,double>> tussen(const DS& s, int n) {
    std::vector<std::pair<double,double>> v;
    double a0 = hoek_van(s,s.r0,s.t0), a1 = hoek_van(s,s.r1,s.t1);
    if (s.ccw && a1 < a0) a1 += 2*pi_d;
    if (!s.ccw && a1 > a0) a1 -= 2*pi_d;
    for (int k = 1; k < n; ++k) {
        double a = a0+(a1-a0)*k/n;
        double r = s.cr+s.rho*wis::cos(a);
        v.push_back({r < 0 ? 0. : r,s.ct+s.rho*wis::sin(a)});
    }
    return v;
}
}

std::string beschrijf(const Lichaam& l) {
    std::string u;
    char b[200];
    for (auto& cy : profiel(l)) {
        u += "lus\n";
        for (auto& s : cy) {
            std::snprintf(b,sizeof b,"  %s (%.17g, %.17g) -> (%.17g, %.17g)",
                          s.soort == 0 ? "lijn" : s.soort == 1 ? "boog" : "as  ",s.r0,s.t0,s.r1,s.t1);
            u += b;
            if (s.soort == 1) { std::snprintf(b,sizeof b,"  c=(%.17g, %.17g) rho=%.17g %s",s.cr,s.ct,s.rho,s.ccw ? "ccw" : "cw"); u += b; }
            u += "\n";
        }
    }
    return u;
}

void schrijf_stl(const Lichaam& l, const std::string& pad, double inhoud) {
    auto pr = profiel(l);
    // Zelfde dichtheid als de omwentelingen van de hoofdkern (fijn net).
    const int N = 8*int(std::clamp(std::ceil(pi_d*std::sqrt(l.rmax/1.6)/8),6.,32.));
    Net net;
    const bool deel = l.deel.teken() != 0;
    const double phi = deel ? l.deel.waarde()*pi_d/180 : 2*pi_d;
    const int NS = deel ? std::max(8,int(std::ceil(N*phi/(2*pi_d)))) : N;   // vakken rond de as
    const int K = deel ? NS + 1 : N;                                         // punten per ring
    auto ring = [&](double r, double t) {
        int begin = int(net.monsters.size());
        if (r <= 0) {
            if (deel) throw NietOndersteund("STL: gedeeltelijke omwenteling tegen de as");
            net.monsters.push_back({0.,0.,t*1000}); return std::pair<int,bool>{begin,true};
        }
        for (int k = 0; k < K; ++k) {
            double a = deel ? l.hoek0 + l.zin*phi*k/NS : 2*pi_d*k/N;
            net.monsters.push_back({r*wis::cos(a)*1000,r*wis::sin(a)*1000,t*1000});
        }
        return std::pair<int,bool>{begin,false};
    };
    auto driehoek = [&](Id a, Id b, Id c) {
        if (l.zin < 0) net.driehoeken.push_back({a,c,b});
        else net.driehoeken.push_back({a,b,c});
    };
    std::vector<std::vector<std::pair<double,double>>> kaplussen;
    std::vector<std::vector<int>> kapringen;
    for (auto& cy : pr) {
        // profielpunten in volgorde; elk punt één ring
        std::vector<std::pair<double,double>> pt;
        std::vector<bool> naad;   // stuk ervoor is een asstuk
        for (auto& s : cy) {
            if (s.soort == 2) { pt.push_back({s.r0,s.t0}); naad.push_back(true); continue; }
            pt.push_back({s.r0,s.t0}); naad.push_back(false);
            if (s.soort == 1) {
                double a0 = hoek_van(s,s.r0,s.t0), a1 = hoek_van(s,s.r1,s.t1);
                double da = std::abs(a1-a0);
                if (da > pi_d) da = 2*pi_d-da;
                int n = std::max(8,int(std::ceil(da/(2*pi_d/N))));
                for (auto& p : tussen(s,n)) { pt.push_back(p); naad.push_back(false); }
            }
        }
        std::vector<std::pair<int,bool>> ringen;
        for (auto& [r,t] : pt) ringen.push_back(ring(r,t));
        const int M = int(pt.size());
        for (int i = 0; i < M; ++i) {
            if (naad[i]) continue;   // langs de as
            auto [a,pa] = ringen[i];
            auto [b,pb] = ringen[(i+1)%M];
            if (pa && pb) continue;
            for (int k = 0; k < NS; ++k) {
                int k1 = deel ? k+1 : (k+1)%N;
                Id A0 = Id(pa ? a : a+k), A1 = Id(pa ? a : a+k1);
                Id B0 = Id(pb ? b : b+k), B1 = Id(pb ? b : b+k1);
                if (!pa) driehoek(A0,A1,B1);
                if (!pb) driehoek(A0,B1,B0);
            }
        }
        if (deel) {
            kaplussen.push_back(pt);
            std::vector<int> rg;
            for (auto& [a,pa] : ringen) rg.push_back(a);
            kapringen.push_back(rg);
        }
    }
    if (deel) {
        // eindvlakken: dezelfde driehoeken in het begin- en het eindvlak, tegengesteld gericht
        std::vector<int> nr;
        for (auto& rg : kapringen) nr.insert(nr.end(),rg.begin(),rg.end());
        for (auto& [a,b,c] : trianguleer(kaplussen)) {
            driehoek(Id(nr[std::size_t(a)]),Id(nr[std::size_t(b)]),Id(nr[std::size_t(c)]));
            driehoek(Id(nr[std::size_t(a)]+NS),Id(nr[std::size_t(c)]+NS),Id(nr[std::size_t(b)]+NS));
        }
    }
    ::wkern::schrijf_stl(net,pad,inhoud);
}

void schrijf_step(const Lichaam& l, const std::string& pad) {
    if (l.deel.teken()) throw NietOndersteund("STEP: gedeeltelijke omwenteling nog niet");
    auto pr = profiel(l);
    std::string data;
    int nummer = 0;
    auto zet = [&](const std::string& s) {
        std::string id = "#"+std::to_string(++nummer);
        data += id+"="+s+";\n";
        return id;
    };
    auto getal = [](double x) {
        if (x == 0) return std::string("0.");
        char b[48];
        std::snprintf(b,sizeof b,"%.17G",x);
        std::string s(b);
        if (s.find('.') == std::string::npos) {
            auto e = s.find('E');
            s.insert(e == std::string::npos ? s.size() : e,".");
        }
        return s;
    };
    auto punt = [&](double x, double y, double z) {
        return zet("CARTESIAN_POINT('',("+getal(x)+","+getal(y)+","+getal(z)+"))");
    };
    auto richting = [&](double x, double y, double z) {
        double n = std::sqrt(x*x+y*y+z*z);
        return zet("DIRECTION('',("+getal(x/n)+","+getal(y/n)+","+getal(z/n)+"))");
    };
    auto basis = [&](double x, double y, double z, double ax, double ay, double az, double rx, double ry, double rz) {
        return zet("AXIS2_PLACEMENT_3D(''," + punt(x,y,z) + "," + richting(ax,ay,az) + "," + richting(rx,ry,rz) + ")");
    };
    zet("APPLICATION_CONTEXT('automotive design')");
    zet("APPLICATION_PROTOCOL_DEFINITION('international standard','automotive_design',2000,#1)");
    zet("PRODUCT_CONTEXT('',#1,'mechanical')");
    zet("PRODUCT_DEFINITION_CONTEXT('part definition',#1,'design')");
    zet("(LENGTH_UNIT() NAMED_UNIT(*) SI_UNIT(.MILLI.,.METRE.))");
    zet("(NAMED_UNIT(*) PLANE_ANGLE_UNIT() SI_UNIT($,.RADIAN.))");
    zet("(NAMED_UNIT(*) SI_UNIT($,.STERADIAN.) SOLID_ANGLE_UNIT())");
    zet("UNCERTAINTY_MEASURE_WITH_UNIT(LENGTH_MEASURE(1.E-9),#5,'distance_accuracy_value','')");
    zet("(GEOMETRIC_REPRESENTATION_CONTEXT(3) GLOBAL_UNCERTAINTY_ASSIGNED_CONTEXT((#8)) "
        "GLOBAL_UNIT_ASSIGNED_CONTEXT((#5,#6,#7)) REPRESENTATION_CONTEXT('','3D'))");
    zet("PRODUCT('" KERN_NAAM "','" KERN_NAAM "','',(#3))");
    zet("PRODUCT_DEFINITION_FORMATION('','',#10)");
    zet("PRODUCT_DEFINITION('design','',#11,#4)");
    zet("PRODUCT_DEFINITION_SHAPE('','',#12)");
    zet("PRODUCT_RELATED_PRODUCT_CATEGORY('part',$,(#10))");

    // Elke lus valt op de as uiteen in schillen: een reeks stukken tussen twee asstukken wentelt om tot
    // een gesloten oppervlak met twee polen; een lus zonder asstuk tot een torusvormig oppervlak.
    // vlakken: (lus, drager, zin) met de normaal uit het materiaal; een holte krijgt ze pas bij het wegschrijven omgekeerd
    struct Schil { std::vector<std::tuple<std::string,std::string,bool>> vlakken; std::vector<std::pair<double,double>> veelhoek; double mr = 0, mt = 0; };
    std::vector<Schil> schillen;
    auto oe = [&](const std::string& e, bool zin) { return zet("ORIENTED_EDGE('',*,*," + e + "," + (zin ? ".T." : ".F.") + ")"); };
    for (const auto& cy : pr) {
    const int n = int(cy.size());
    int eerste = 0;
    for (int j = 0; j < n; ++j) if (cy[j].soort == 2) { eerste = (j+1) % n; break; }
    const int basis_schil = int(schillen.size());
    std::vector<int> schil_van(n,-1);
    {
        int nr = -1;
        for (int k = 0; k < n; ++k) {
            const int j = (eerste + k) % n;
            if (cy[j].soort == 2) continue;
            if (nr < 0 || cy[(j+n-1) % n].soort == 2) { ++nr; schillen.emplace_back(); }
            schil_van[j] = basis_schil + nr;
            auto& sch = schillen.back();
            if (sch.veelhoek.empty()) sch.veelhoek.push_back({cy[j].r0,cy[j].t0});
            if (cy[j].soort == 1) for (auto& x : tussen(cy[j],8)) sch.veelhoek.push_back(x);
            sch.veelhoek.push_back({cy[j].r1,cy[j].t1});
            if (sch.veelhoek.size() == 2 || (sch.mr == 0 && sch.mt == 0)) {
                if (cy[j].soort == 1) { auto m = tussen(cy[j],2); sch.mr = m[0].first; sch.mt = m[0].second; }
                else { sch.mr = (cy[j].r0+cy[j].r1)/2; sch.mt = (cy[j].t0+cy[j].t1)/2; }
            }
        }
    }
    // knopen: per profielpunt i (begin van stuk i) twee hoekpunten of één pool
    std::vector<std::array<std::string,2>> knoop(n);
    std::vector<double> kr(n), kt(n);
    for (int i = 0; i < n; ++i) {
        kr[i] = cy[i].r0; kt[i] = cy[i].t0;
        if (kr[i] <= 0) {
            auto v = zet("VERTEX_POINT(''," + punt(0,0,kt[i]) + ")");
            knoop[i] = {v,v};
        } else {
            knoop[i][0] = zet("VERTEX_POINT(''," + punt(kr[i],0,kt[i]) + ")");
            knoop[i][1] = zet("VERTEX_POINT(''," + punt(-kr[i],0,kt[i]) + ")");
        }
    }
    // halve cirkels per knoop
    std::vector<std::array<std::string,2>> cirkel(n);
    for (int i = 0; i < n; ++i) {
        if (kr[i] <= 0) continue;
        auto c = zet("CIRCLE(''," + basis(0,0,kt[i],0,0,1,1,0,0) + "," + getal(kr[i]) + ")");
        cirkel[i][0] = zet("EDGE_CURVE(''," + knoop[i][0] + "," + knoop[i][1] + "," + c + ",.T.)");
        cirkel[i][1] = zet("EDGE_CURVE(''," + knoop[i][1] + "," + knoop[i][0] + "," + c + ",.T.)");
    }
    for (int j = 0; j < n; ++j) {
        const auto& s = cy[j];
        if (s.soort == 2) continue;
        auto& vlakken = schillen[schil_van[j]].vlakken;
        const int i0 = j, i1 = (j+1)%n;
        // Een hele bol (een boog van de as tot de as, het middelpunt op de as): één vlak begrensd door een
        // hoekpuntlus in een pool, zoals OCCT een bol schrijft. In twee halve vlakken met de meridianen als rand mat de
        // meter van brep-bench een holte van 5e-6 mm in een lichaam van 5 mm als een vlak zonder gebied.
        if (s.soort == 1 && s.vorm == 3 && kr[i0] <= 0 && kr[i1] <= 0) {
            auto m = tussen(s,2);
            const double mr = m[0].first, mt = m[0].second;
            const double tr = s.ccw ? -(mt-s.ct) : (mt-s.ct), tt = s.ccw ? (mr-s.cr) : -(mr-s.cr);
            const double nr = tt, nt = -tr;
            auto drager = zet("SPHERICAL_SURFACE(''," + basis(0,0,s.ct,0,0,1,1,0,0) + "," + getal(s.rho) + ")");
            vlakken.emplace_back(zet("VERTEX_LOOP(''," + knoop[i0][0] + ")"),drager,(mr-s.cr)*nr + (mt-s.ct)*nt > 0);
            continue;
        }
        // meridiaanribben bij theta = 0 (h=0) en theta = pi (h=1)
        std::array<std::string,2> mer;
        for (int h = 0; h < 2; ++h) {
            double sx = h ? -1 : 1;
            std::string kromme;
            bool zin = true;
            if (s.soort == 0) {
                auto v = zet("VECTOR(''," + richting(sx*(s.r1-s.r0),0,s.t1-s.t0) + ",1.)");
                kromme = zet("LINE(''," + punt(sx*s.r0,0,s.t0) + "," + v + ")");
            } else {
                auto b = h ? basis(-s.cr,0,s.ct,0,1,0,-1,0,0) : basis(s.cr,0,s.ct,0,-1,0,1,0,0);
                kromme = zet("CIRCLE(''," + b + "," + getal(s.rho) + ")");
                zin = s.ccw;
            }
            mer[h] = zet("EDGE_CURVE(''," + knoop[i0][h] + "," + knoop[i1][h] + "," + kromme + "," + (zin ? ".T." : ".F.") + ")");
        }
        // drager en materiaalzin
        std::string drager;
        bool zelfde = true;
        double nr = s.t1-s.t0, nt = -(s.r1-s.r0);    // buitennormaal bij een lijn
        if (s.soort == 1) {
            // buitennormaal in het midden van de boog
            auto m = tussen(s,2);
            double mr = m[0].first, mt = m[0].second;
            double tr = s.ccw ? -(mt-s.ct) : (mt-s.ct), tt = s.ccw ? (mr-s.cr) : -(mr-s.cr);
            nr = tt; nt = -tr;
            if (s.vorm == 3) {
                drager = zet("SPHERICAL_SURFACE(''," + basis(0,0,s.ct,0,0,1,1,0,0) + "," + getal(s.rho) + ")");
                zelfde = (mr-s.cr)*nr + (mt-s.ct)*nt > 0;
            } else {
                // Hoorn- of spiltorus: het profiel houdt alleen r >= 0, dus het deel buiten de as (de appel).
                if (s.cr <= s.rho)
                    drager = zet("DEGENERATE_TOROIDAL_SURFACE(''," + basis(0,0,s.ct,0,0,1,1,0,0) + "," + getal(s.cr) + "," + getal(s.rho) + ",.T.)");
                else
                    drager = zet("TOROIDAL_SURFACE(''," + basis(0,0,s.ct,0,0,1,1,0,0) + "," + getal(s.cr) + "," + getal(s.rho) + ")");
                zelfde = (mr-s.cr)*nr + (mt-s.ct)*nt > 0;
            }
        } else if (s.vorm == 0) {
            drager = zet("PLANE(''," + basis(0,0,s.t0,0,0,1,1,0,0) + ")");
            zelfde = nt > 0;
        } else if (s.vorm == 1) {
            drager = zet("CYLINDRICAL_SURFACE(''," + basis(0,0,s.t0,0,0,1,1,0,0) + "," + getal(s.r0) + ")");
            zelfde = nr > 0;
        } else {
            double helling = (s.r1-s.r0)/(s.t1-s.t0);
            // Een bijna vlakke kegel (halve tophoek binnen ~0,006° van 90°) is in STEP juist, maar lezers die over
            // de mantel integreren verliezen er precisie op: dan geen STEP, de eigen exacte meting is het antwoord.
            if (std::abs(helling) > 1e4) throw NietOndersteund("STEP: bijna vlakke kegel");
            double az = helling > 0 ? 1 : -1;
            drager = zet("CONICAL_SURFACE(''," + basis(0,0,s.t0,0,0,az,1,0,0) + "," + getal(s.r0) + "," +
                         getal(wis::atan(std::abs(helling))) + ")");
            zelfde = nr > 0;
        }
        for (int h = 0; h < 2; ++h) {
            std::vector<std::string> lus;
            if (kr[i0] > 0) lus.push_back(oe(cirkel[i0][h],true));
            lus.push_back(oe(mer[1-h],true));
            if (kr[i1] > 0) lus.push_back(oe(cirkel[i1][h],false));
            lus.push_back(oe(mer[h],false));
            std::string rij = "(";
            for (auto& e : lus) { if (rij.size() > 1) rij += ","; rij += e; }
            rij += ")";
            auto el = zet("EDGE_LOOP(''," + rij + ")");
            vlakken.emplace_back(el,drager,zelfde);
        }
    }
    }
    // nesting in het meridiaanvlak: even diepte = buitenschil, oneven = holte in de omsluitende schil
    auto binnen = [](const std::vector<std::pair<double,double>>& v, double r, double t) {
        bool in = false;
        for (std::size_t i = 0, j = v.size()-1; i < v.size(); j = i++) {
            const auto [ri,ti] = v[i];
            const auto [rj,tj] = v[j];
            if ((ti > t) != (tj > t) && r < ri + (t-ti)*(rj-ri)/(tj-ti)) in = !in;
        }
        return in;
    };
    const int m = int(schillen.size());
    std::vector<int> diepte(m,0), ouder(m,-1);
    for (int a = 0; a < m; ++a)
        for (int b = 0; b < m; ++b)
            if (a != b && binnen(schillen[b].veelhoek,schillen[a].mr,schillen[a].mt)) {
                ++diepte[a];
                if (ouder[a] < 0 || binnen(schillen[ouder[a]].veelhoek,schillen[b].mr,schillen[b].mt)) ouder[a] = b;
            }
    // ISO 10303-42: de schil onder ORIENTED_CLOSED_SHELL(.F.) is de holte als gewoon lichaam (normalen uit de
    // holte); .F. keert ze om. Een holte schrijft haar vlakken dus omgekeerd: lus en zin allebei.
    std::vector<std::string> ids(m);
    for (int a = 0; a < m; ++a) {
        const bool holte = diepte[a] % 2;
        std::string lijst = "(";
        for (auto& [el,drager,zelfde] : schillen[a].vlakken) {
            auto fb = zet("FACE_OUTER_BOUND(''," + el + (holte ? ",.F.)" : ",.T.)"));
            auto v = zet("ADVANCED_FACE('',(" + fb + ")," + drager + "," + (zelfde != holte ? ".T." : ".F.") + ")");
            if (lijst.size() > 1) lijst += ",";
            lijst += v;
        }
        lijst += ")";
        ids[a] = zet("CLOSED_SHELL(''," + lijst + ")");
    }
    std::string items;
    for (int a = 0; a < m; ++a) {
        if (diepte[a] % 2) continue;
        std::string holtes;
        for (int b = 0; b < m; ++b)
            if (diepte[b] % 2 && ouder[b] == a) {
                if (!holtes.empty()) holtes += ",";
                holtes += zet("ORIENTED_CLOSED_SHELL('',*," + ids[b] + ",.F.)");
            }
        const std::string vast = holtes.empty() ? zet("MANIFOLD_SOLID_BREP(''," + ids[a] + ")")
                                                : zet("BREP_WITH_VOIDS(''," + ids[a] + ",(" + holtes + "))");
        items += "," + vast;
    }
    auto b0 = basis(0,0,0,0,0,1,1,0,0);
    auto rep = zet("ADVANCED_BREP_SHAPE_REPRESENTATION('',(" + b0 + items + "),#9)");
    zet("SHAPE_DEFINITION_REPRESENTATION(#13," + rep + ")");
    std::ofstream uit(std::filesystem::u8path(pad),std::ios::binary);
    uit << "ISO-10303-21;\nHEADER;\nFILE_DESCRIPTION(('B-rep'),'2;1');\n"
           "FILE_NAME('" KERN_NAAM "','',(''),(''),'" KERN_NAAM "','" KERN_NAAM "','');\n"
           "FILE_SCHEMA(('AUTOMOTIVE_DESIGN'));\nENDSEC;\nDATA;\n" << data << "ENDSEC;\nEND-ISO-10303-21;\n";
    uit.close();
    if (!uit) throw std::runtime_error("STEP-bestand niet geschreven");
}


// =========================================================================== kwadrieken
// Omwentelingslichamen om de z-as waarvan r² per hoogte stuksgewijs een kwadratische functie van z is:
// cilinder, kegel, bol, ellipsoïde van omwenteling, paraboloïde en hyperboloïden, verenigd of gesneden.
// Op hoogte z is de doorsnede de schijf r² <= F(z), F = max (plus) of min (snij) van de delen. Inhoud,
// zwaartepunt en traagheid zijn veeltermintegralen; de mantel is 2π∫√(F + F'²/4) dz in gesloten vorm.
// Een gesloten ellipsoïde van omwenteling mag daarna groeien of hol worden (formule van Steiner).
struct Kwadriek {
    struct Deel { Q a, b, c, z0, z1; };                     // r² <= a z² + b z + c op [z0, z1]
    std::vector<Deel> delen;
    std::vector<int> bew;                                   // 0 basis, 1 plus, 3 snij
    std::vector<Kegelsnede> stukken;
    int steiner = 0;                                        // +1 groeien, -1 hol (gesloten wand)
    double t = 0;
    double A2 = 0, C = 0, zc = 0;                           // ellipsoïde: A² equatoriaal, C pool-halfas
};

namespace {
double kw_waarde(double a, double b, double c, double z) { return (a*z + b)*z + c; }
// ∫ z^k van u tot v
double macht(int k, double u, double v) { return (wis::pow(v,k+1) - wis::pow(u,k+1))/(k+1); }
// ∫ √(p z² + q z + s) dz van u tot v
double wortel_integraal(double p, double q, double s, double u, double v) {
    auto Pz = [&](double z) { return std::max(0.,(p*z + q)*z + s); };
    const double schaal = std::abs(p)*std::max(u*u,v*v) + std::abs(q)*std::max(std::abs(u),std::abs(v)) + std::abs(s);
    if (std::abs(p) <= 1e-15*std::max(1.,schaal)) {
        if (std::abs(q) <= 1e-15*std::max(1.,schaal)) return std::sqrt(std::max(0.,s))*(v - u);
        return 2/(3*q)*(wis::pow(Pz(v),1.5) - wis::pow(Pz(u),1.5));
    }
    const double D = 4*p*s - q*q;
    auto F = [&](double z) {
        const double w = 2*p*z + q, r = std::sqrt(Pz(z));
        double inv;
        if (p > 0) inv = wis::log(std::abs(w + 2*std::sqrt(p)*r))/std::sqrt(p);
        else {
            const double k = std::sqrt(q*q - 4*p*s);
            inv = -wis::asin(std::clamp(w/k,-1.,1.))/std::sqrt(-p);
        }
        return w*r/(4*p) + D/(8*p)*inv;
    };
    if (p > 0 && std::abs(D) <= 1e-14*std::max(1.,q*q)) {
        // volkomen kwadraat (kegel): √p |z + q/2p|
        const double z0 = -q/(2*p);
        auto G = [&](double z) { return (z - z0)*std::abs(z - z0)/2; };
        return std::sqrt(p)*(G(v) - G(u));
    }
    return F(v) - F(u);
}
} // namespace

std::shared_ptr<const Kwadriek> kwadriek(const Opdracht& opdracht) {
    const Json& ops = opdracht.ops;
    if (ops.soort != Json::lijst || ops.a.empty()) return nullptr;
    auto k = std::make_shared<Kwadriek>();
    bool eigen = false;
    const Json* na = nullptr;
    for (const auto& op : ops.a) {
        if (op.soort != Json::lijst || op.a.empty()) return nullptr;
        const auto& naam = op.a[0].s;
        if (naam == "offset" || naam == "schil") { if (na) return nullptr; na = &op; continue; }
        if (na) return nullptr;
        const int b = naam == "basis" ? 0 : naam == "plus" ? 1 : naam == "snij" ? 3 : -1;
        if (b < 0) return nullptr;
        if ((b == 0) != k->delen.empty()) return nullptr;
        const auto& p = op.a.at(1);
        if (p.soort != Json::lijst || p.a.empty()) return nullptr;
        const auto& soort = p.a[0].s;
        auto opas = [&](const Json& c) {
            if (c.soort != Json::lijst || c.a.size() != 3 || getal(c.a[0]).teken() || getal(c.a[1]).teken()) throw NietVanToepassing{};
            return getal(c.a[2]);
        };
        Kwadriek::Deel d;
        try {
            if (soort == "kwadriek") {
                // ["kwadriek", [k, a, b, c], z0, z1]: k (x² + y²) + a z² + b z + c <= 0 (k > 0), z0 <= z <= z1
                const auto& k4 = p.a.at(1);
                if (k4.a.size() != 4) return nullptr;
                const Q kr = getal(k4.a[0]);
                if (kr.teken() <= 0) return nullptr;
                d = {Q(0) - getal(k4.a[1])/kr,Q(0) - getal(k4.a[2])/kr,Q(0) - getal(k4.a[3])/kr,getal(p.a.at(2)),getal(p.a.at(3))};
                eigen = true;
            } else if (soort == "regelvlak") {
                // ["regelvlak", straal, z0, z1, graden]: de rechten van (r, θ, z0) naar (r, θ + graden, z1)
                const Q r = getal(p.a.at(1)), z0 = getal(p.a.at(2)), z1 = getal(p.a.at(3)), g = getal(p.a.at(4));
                Q cs;
                if (!g.teken()) cs = Q(1);
                else if (!vergelijk(g,Q(60)) || !vergelijk(g,Q(-60))) cs = Q(1)/Q(2);
                else if (!vergelijk(g,Q(90)) || !vergelijk(g,Q(-90))) cs = Q(0);
                else if (!vergelijk(g,Q(120)) || !vergelijk(g,Q(-120))) cs = Q(-1)/Q(2);
                else return nullptr;
                // r²(t) = r²(1 + 2(cs - 1)t + 2(1 - cs)t²), t = (z - z0)/h
                const Q h = z1 - z0, r2 = r*r, e = Q(2)*(Q(1) - cs);
                const Q A = r2*e/(h*h), B1 = Q(0) - r2*e/h;   // in t: r2(1 - e t + e t²)
                // t = (z - z0)/h: e t² - e t = e(z² - 2 z z0 + z0²)/h² - e(z - z0)/h
                d.a = A;
                d.b = Q(0) - Q(2)*A*z0 + B1;
                d.c = r2 + A*z0*z0 - B1*z0;
                d.z0 = z0; d.z1 = z1;
                eigen = true;
            } else if (soort == "cyl") {
                if (p.a.size() != 5 || p.a[4].s != "z") return nullptr;
                const Q z0 = opas(p.a[1]), r = getal(p.a[2]), h = getal(p.a[3]);
                d = {Q(0),Q(0),r*r,z0,z0 + h};
            } else if (soort == "kegel") {
                if (p.a.size() != 6 || p.a[5].s != "z") return nullptr;
                const Q z0 = opas(p.a[1]), r0 = getal(p.a[2]), r1 = getal(p.a[3]), h = getal(p.a[4]);
                const Q al = (r1 - r0)/h, be = r0 - al*z0;
                d = {al*al,Q(2)*al*be,be*be,z0,z0 + h};
            } else if (soort == "bol") {
                if (p.a.size() != 3) return nullptr;
                const Q zc = opas(p.a[1]), R = getal(p.a[2]);
                d = {Q(-1),Q(2)*zc,R*R - zc*zc,zc - R,zc + R};
            } else return nullptr;
        } catch (NietVanToepassing&) { return nullptr; }
        if (vergelijk(d.z1,d.z0) <= 0) return nullptr;
        k->delen.push_back(d);
        k->bew.push_back(b);
    }
    if (!eigen) return nullptr;
    // breekpunten
    std::vector<double> z;
    auto wortels = [&](double a, double b, double c, double lo, double hi) {
        if (std::abs(a) < 1e-300) { if (std::abs(b) > 1e-300) z.push_back(-c/b); }
        else {
            const double D = b*b - 4*a*c;
            if (D >= 0) {
                const double s = std::sqrt(D), q = -(b + (b >= 0 ? s : -s))/2;
                if (q != 0) z.push_back(c/q);
                z.push_back(q/a);
            }
        }
        (void)lo; (void)hi;
    };
    double zmin = 1e300, zmax = -1e300;
    for (const auto& d : k->delen) {
        z.push_back(d.z0.waarde()); z.push_back(d.z1.waarde());
        zmin = std::min(zmin,d.z0.waarde()); zmax = std::max(zmax,d.z1.waarde());
        wortels(d.a.waarde(),d.b.waarde(),d.c.waarde(),0,0);
    }
    for (std::size_t i = 0; i < k->delen.size(); ++i) for (std::size_t j = i+1; j < k->delen.size(); ++j) {
        const auto& x = k->delen[i]; const auto& y = k->delen[j];
        wortels((x.a - y.a).waarde(),(x.b - y.b).waarde(),(x.c - y.c).waarde(),0,0);
    }
    std::stable_sort(z.begin(),z.end());
    std::vector<double> zz;
    for (double x : z) if (x >= zmin && x <= zmax && (zz.empty() || x - zz.back() > 1e-12*std::max(1.,std::abs(x)))) zz.push_back(x);
    for (std::size_t i = 0; i + 1 < zz.size(); ++i) {
        const double u = zz[i], v = zz[i+1], m = (u + v)/2;
        double F = 0; int actief = -1;
        for (std::size_t j = 0; j < k->delen.size(); ++j) {
            const auto& d = k->delen[j];
            double w = -1;
            if (m >= d.z0.waarde() && m <= d.z1.waarde()) w = kw_waarde(d.a.waarde(),d.b.waarde(),d.c.waarde(),m);
            if (j == 0) { F = w; actief = 0; continue; }
            if (k->bew[j] == 1 ? w > F : w < F) { F = w; actief = int(j); }
        }
        if (F <= 0 || actief < 0) continue;
        const auto& d = k->delen[std::size_t(actief)];
        const double a = d.a.waarde(), b = d.b.waarde(), c = d.c.waarde();
        if (!k->stukken.empty() && k->stukken.back().v == u && k->stukken.back().a == a && k->stukken.back().b == b && k->stukken.back().c == c)
            k->stukken.back().v = v;
        else k->stukken.push_back({u,v,a,b,c});
    }
    if (k->stukken.empty()) weiger("leeg lichaam");
    if (na) {
        // alleen een gesloten ellipsoïde van omwenteling (convex en glad)
        if (k->delen.size() != 1) weiger("groeien of hol maken: alleen een enkele ellipsoïde");
        const auto& d = k->delen[0];
        if (d.a.teken() >= 0) weiger("groeien of hol maken: alleen een ellipsoïde");
        const Q zc = Q(0) - d.b/(Q(2)*d.a);
        const Q A2 = (d.a*zc + d.b)*zc + d.c, C2 = Q(0) - A2/d.a;
        if (A2.teken() <= 0) weiger("lege ellipsoïde");
        // de polen moeten de uiteinden zijn: Q(z0) = Q(z1) = 0
        auto Qz = [&](const Q& x) { return (d.a*x + d.b)*x + d.c; };
        if (Qz(d.z0).teken() || Qz(d.z1).teken()) weiger("groeien of hol maken: ellipsoïde niet gesloten");
        k->A2 = A2.waarde(); k->C = std::sqrt(C2.waarde()); k->zc = zc.waarde();
        const auto& o = *na;
        if (o.a[0].s == "offset") {
            const Q t = getal(o.a.at(1));
            if (t.teken() <= 0) weiger("krimpen van een ellipsoïde nog niet");
            if (o.a.size() > 2 && o.a[2].soort == Json::object && o.a[2].veld("verbinding") && o.a[2].veld("verbinding")->s != "boog")
                weiger("offset zonder boogverbinding");
            k->steiner = 1; k->t = t.waarde();
        } else {
            const auto* pt = o.a.at(1).veld("punten");
            if (!pt || !pt->a.empty()) weiger("hol maken met een opening nog niet");
            const Q t = getal(o.a.at(2));
            if (t.teken() <= 0) weiger("wanddikte niet positief");
            if (o.a.size() > 3 && o.a[3].soort == Json::object && o.a[3].veld("zijde") && o.a[3].veld("zijde")->s != "binnen")
                weiger("hol maken naar buiten nog niet");
            // de binnenwand is glad zolang t kleiner is dan de kleinste kromtestraal min(C²/A, A²/C)
            const double A = std::sqrt(k->A2), Cc = k->C, rho = std::min(Cc*Cc/A,A*A/Cc);
            if (!(t.waarde() < rho*(1 - 1e-9))) weiger("wand dikker dan de kleinste kromtestraal");
            k->steiner = -1; k->t = t.waarde();
        }
    }
    return k;
}

std::vector<Kegelsnede> profiel_kwadriek(std::string_view bewerkingen) {
    try {
        const auto k = kwadriek(Opdracht{Lezer{bewerkingen}.waarde()});
        if (k && !k->steiner) return k->stukken;
    } catch (NietVanToepassing&) {}
    weiger("geen meridiaan van stukken kwadriek voor deze reeks bewerkingen");
}

Meting meet(const Kwadriek& k) {
    Meting m{};
    double V = 0, Mz = 0, I2 = 0, Iz2 = 0, S = 0;
    double vorige_F = 0, vorige_v = -1e300;
    for (const auto& s : k.stukken) {
        const double a = s.a, b = s.b, c = s.c, u = s.u, v = s.v;
        V += a*macht(2,u,v) + b*macht(1,u,v) + c*macht(0,u,v);
        Mz += a*macht(3,u,v) + b*macht(2,u,v) + c*macht(1,u,v);
        I2 += a*a*macht(4,u,v) + 2*a*b*macht(3,u,v) + (b*b + 2*a*c)*macht(2,u,v) + 2*b*c*macht(1,u,v) + c*c*macht(0,u,v);
        Iz2 += a*macht(4,u,v) + b*macht(3,u,v) + c*macht(2,u,v);
        S += 2*pi_d*wortel_integraal(a*(1 + a),b*(1 + a),c + b*b/4,u,v);
        const double Fu = std::max(0.,kw_waarde(a,b,c,u));
        S += pi_d*std::abs((u == vorige_v ? vorige_F : 0.) - Fu);
        if (u != vorige_v) S += pi_d*vorige_F;
        vorige_F = std::max(0.,kw_waarde(a,b,c,v)); vorige_v = v;
    }
    S += pi_d*vorige_F;
    V *= pi_d; Mz *= pi_d;
    if (k.steiner) {
        // Steiner: V(t) = V + S t + M t² + 4π t³/3 en S(t) = S + 2 M t + 4π t², M = ∫ H dA
        const double A2 = k.A2, A = std::sqrt(A2), C = k.C;
        double J;
        if (std::abs(A - C) <= 1e-15*A) J = 2/(C*C);
        else if (A > C) { const double q = std::sqrt(A2 - C*C); J = 2/(C*q)*wis::atan(q/C); }
        else { const double q = std::sqrt(C*C - A2); J = wis::log((C + q)/(C - q))/(C*q); }
        const double M = pi_d*(2*C + A2*C*J), t = k.t;
        if (k.steiner > 0) {
            m.inhoud = V + S*t + M*t*t + 4*pi_d*t*t*t/3;
            m.oppervlakte = S + 2*M*t + 4*pi_d*t*t;
        } else {
            const double Vb = V - S*t + M*t*t - 4*pi_d*t*t*t/3, Sb = S - 2*M*t + 4*pi_d*t*t;
            m.inhoud = V - Vb;
            m.oppervlakte = S + Sb;
        }
        m.inhoud_fout = 1e-12*m.inhoud; m.oppervlakte_fout = 1e-12*m.oppervlakte;
        m.zonder_vorm = true;
        m.vlakken_bol = 1;
        return m;
    }
    m.inhoud = V; m.oppervlakte = S;
    m.inhoud_fout = 1e-13*V; m.oppervlakte_fout = 1e-12*S;
    const double z = Mz/V;
    const double Izz = pi_d/2*I2, Ixx = pi_d/4*I2 + pi_d*Iz2 - V*z*z;
    m.zwaartepunt = {0.,0.,z};
    m.traagheid = {{{Ixx,0.,0.},{0.,Ixx,0.},{0.,0.,Izz}}};
    m.fout_zwaartepunt = {0.,0.,1e-12*std::max(1.,std::abs(z))};
    m.fout_traagheid = {{{1e-12*Ixx,0.,0.},{0.,1e-12*Ixx,0.},{0.,0.,1e-12*Izz}}};
    m.vlakken_vlak = 2;
    return m;
}

void schrijf_stl(const Kwadriek& k, const std::string& pad, double inhoud) {
    // meridiaanketens van as tot as; elk punt een ring van N punten
    std::vector<std::vector<std::pair<double,double>>> ketens;
    if (k.steiner) {
        const double A = std::sqrt(k.A2), C = k.C;
        const int n = 400;
        auto keten = [&](double t, bool omgekeerd) {
            std::vector<std::pair<double,double>> v;
            for (int i = 0; i <= n; ++i) {
                const double th = -pi_d/2 + pi_d*i/n;
                const double r = A*wis::cos(th), zz = C*wis::sin(th);
                // normaal naar buiten: (r/A², z/C²) genormeerd
                double nr = wis::cos(th)/A, nz = wis::sin(th)/C;
                const double l = wis::hypot(nr,nz); nr /= l; nz /= l;
                v.push_back({std::max(0.,r + t*nr),k.zc + zz + t*nz});
            }
            v.front().first = 0; v.back().first = 0;
            if (omgekeerd) std::reverse(v.begin(),v.end());
            return v;
        };
        ketens.push_back(keten(k.steiner > 0 ? k.t : 0.,false));
        if (k.steiner < 0) ketens.push_back(keten(-k.t,true));
    } else {
        std::vector<std::pair<double,double>> v;
        double vorige_v = -1e300;
        auto sluit = [&]() {
            if (v.empty()) return;
            if (v.back().first > 0) v.push_back({0.,v.back().second});
            ketens.push_back(v); v.clear();
        };
        for (const auto& s : k.stukken) {
            if (s.u != vorige_v) { sluit(); v.push_back({0.,s.u}); }
            const int n = 256;
            for (int i = 0; i <= n; ++i) {
                // dichter bij de uiteinden (wortelgedrag bij r = 0)
                const double x = 0.5 - 0.5*wis::cos(pi_d*i/n), zz = s.u + (s.v - s.u)*x;
                const double r = std::sqrt(std::max(0.,kw_waarde(s.a,s.b,s.c,zz)));
                if (r <= 0 && !v.empty() && v.back().first <= 0) { if (i == 0) continue; }
                if (r <= 0 && i > 0) { v.push_back({0.,zz}); ketens.push_back(v); v.clear(); v.push_back({0.,zz}); continue; }
                v.push_back({r,zz});
            }
            vorige_v = s.v;
        }
        sluit();
        // ketens van een enkel aspunt weg
        std::vector<std::vector<std::pair<double,double>>> goed;
        for (auto& kt : ketens) if (kt.size() >= 3) goed.push_back(kt);
        ketens = goed;
    }
    double rmax = 0;
    for (auto& kt : ketens) for (auto& p : kt) rmax = std::max(rmax,p.first);
    const int N = 8*int(std::clamp(std::ceil(pi_d*std::sqrt(rmax/1.6)/8),6.,32.));
    Net net;
    for (auto& kt : ketens) {
        // kt loopt van as naar as met het materiaal links in (r, z): omhoog langs de buitenkant
        std::vector<std::pair<int,bool>> ringen;
        for (auto& [r,z] : kt) {
            const int begin = int(net.monsters.size());
            if (r <= 0) { net.monsters.push_back({0.,0.,z*1000}); ringen.push_back({begin,true}); continue; }
            for (int i = 0; i < N; ++i) {
                const double a = 2*pi_d*i/N;
                net.monsters.push_back({r*wis::cos(a)*1000,r*wis::sin(a)*1000,z*1000});
            }
            ringen.push_back({begin,false});
        }
        for (std::size_t i = 0; i + 1 < ringen.size(); ++i) {
            auto [a,pa] = ringen[i];
            auto [b,pb] = ringen[i+1];
            if (pa && pb) continue;
            for (int j = 0; j < N; ++j) {
                const int j1 = (j+1)%N;
                const Id A0 = Id(pa ? a : a+j), A1 = Id(pa ? a : a+j1), B0 = Id(pb ? b : b+j), B1 = Id(pb ? b : b+j1);
                // zelfde zin als de omwentelingen hierboven (materiaal links van de keten)
                if (!pa) net.driehoeken.push_back({A0,A1,B1});
                if (!pb) net.driehoeken.push_back({A0,B1,B0});
            }
        }
    }
    ::wkern::schrijf_stl(net,pad,inhoud);
}


// =========================================================================== kromprisma
// Een vlak gebied (ellipsen, rechthoeken, paden met parabolen) per laag langs een as opgetrokken, elke
// lus op hoogte z verschoven over w(z) loodrecht op zichzelf: afrondingen, afschuiningen en offsets van
// elliptische randen. Per lus geldt Steiner: het gebied verliest L w - T w²/2 en de lus is L - T w lang
// (T = ∫κ ds = ±2π), zolang de lus niet naar haar krommingsmiddelpunten voorbij haar kleinste
// krommingsstraal schuift. Inhoud en oppervlakte zijn dan eendimensionale integralen over het profiel
// (w(t), z(t)), met Gauss-Legendre tot op de afronding. Een ellips die verder krimpt (zwaluwstaart)
// wordt afgeknipt waar de evenwijdige kromme zichzelf op de lange as snijdt.
struct Kromprisma {
    struct Stuk { int soort; double p[8]; };                // 0 lijn, 1 ellipsboog, 2 kwadratische Bézier
    struct Lus {
        int soort = 0;                                      // 0 ellips, 1 rechthoek, 2 pad
        double cx = 0, cy = 0, a = 0, b = 0;                // ellips
        double x0 = 0, y0 = 0, x1 = 0, y1 = 0;              // rechthoek
        std::vector<std::array<double,2>> pad;              // pad als veelhoek (fijn bemonsterd), tegen de klok
        double padL = 0, padA = 0;
        bool gat = false;
        std::vector<Stuk> w;
        bool knip = false; double knip_phi = 0;             // afgeknipte ellips (constante w)
    };
    struct Laag { double z0, z1; std::vector<Lus> lussen; };
    std::vector<Laag> lagen;
    int as = 2;
};

namespace {
const std::vector<std::pair<double,double>>& gl20() {
    static const auto knopen = [] {
        std::vector<std::pair<double,double>> k;
        const int n = 20;
        for (int i = 1; i <= n; ++i) {
            double x = wis::cos(pi_d*(i - 0.25)/(n + 0.5)), dp = 0;
            for (int it = 0; it < 100; ++it) {
                double p0 = 1, p1 = x;
                for (int j = 2; j <= n; ++j) { const double p2 = ((2*j - 1)*x*p1 - (j - 1)*p0)/j; p0 = p1; p1 = p2; }
                dp = n*(x*p1 - p0)/(x*x - 1);
                const double dx = p1/dp;
                x -= dx;
                if (std::abs(dx) < 1e-17) break;
            }
            k.push_back({x,2/((1 - x*x)*dp*dp)});
        }
        return k;
    }();
    return knopen;
}
// ∫_0^1 f(t) dt, samengesteld Gauss-Legendre
template <class F> double integreer(F f, int delen = 16) {
    double s = 0;
    for (int d = 0; d < delen; ++d) {
        const double a = double(d)/delen, h = 1.0/delen;
        for (auto [x,w] : gl20()) s += w*h/2*f(a + h*(x + 1)/2);
    }
    return s;
}
double ellips_omtrek(double a, double b) {
    if (a < b) std::swap(a,b);
    double x = 1, y = b/a;
    const double m = 1 - y*y;
    double s = m/2, f = 0.5;
    for (int i = 0; i < 60; ++i) {
        const double c = (x - y)/2, xn = (x + y)/2;
        y = std::sqrt(x*y); x = xn; f *= 2; s += f*c*c;
        if (c < 1e-18) break;
    }
    return 4*a*(pi_d/(2*x))*(1 - s);
}
// profielpunt (w, z) en afgeleide op t in [0, 1]
void profiel(const Kromprisma::Stuk& s, double t, double& w, double& z, double& dw, double& dz) {
    const double* p = s.p;
    if (s.soort == 0) { w = p[0] + t*(p[2] - p[0]); z = p[1] + t*(p[3] - p[1]); dw = p[2] - p[0]; dz = p[3] - p[1]; }
    else if (s.soort == 1) {
        const double th = p[4] + t*(p[5] - p[4]), d = p[5] - p[4];
        w = p[0] + p[2]*wis::cos(th); z = p[1] + p[3]*wis::sin(th);
        dw = -p[2]*wis::sin(th)*d; dz = p[3]*wis::cos(th)*d;
    } else {
        const double u = 1 - t;
        w = u*u*p[0] + 2*u*t*p[2] + t*t*p[4]; z = u*u*p[1] + 2*u*t*p[3] + t*t*p[5];
        dw = 2*(u*(p[2] - p[0]) + t*(p[4] - p[2])); dz = 2*(u*(p[3] - p[1]) + t*(p[5] - p[3]));
    }
}
struct LusMaat { double L, T, A; };                         // lengte, totale kromming (naar buiten), gebied (+ of − voor gat)
// afgeknipte binnenste evenwijdige kromme van een ellips: punt en snelheid op φ
std::array<double,4> ellips_evenwijdig(double a, double b, double d, double phi) {
    const double c = wis::cos(phi), s = wis::sin(phi), N = std::sqrt(b*b*c*c + a*a*s*s);
    const double x = c*(a - d*b/N), y = s*(b - d*a/N);
    // afgeleiden
    const double dN = (a*a - b*b)*s*c/N;
    const double dx = -s*(a - d*b/N) + c*(d*b*dN/(N*N));
    const double dy = c*(b - d*a/N) + s*(d*a*dN/(N*N));
    return {x,y,dx,dy};
}
} // namespace

std::shared_ptr<const Kromprisma> kromprisma(const Opdracht& opdracht) {
    const Json& ops = opdracht.ops;
    if (ops.soort != Json::lijst || ops.a.size() != 1) return nullptr;
    const auto& op = ops.a[0];
    if (op.soort != Json::lijst || op.a.size() != 2 || op.a[0].s != "kromprisma") return nullptr;
    const Json& o = op.a[1];
    auto k = std::make_shared<Kromprisma>();
    auto d = [&](const Json& j) { return getal(j).waarde(); };
    if (const auto* as = o.veld("as")) k->as = as->s == "x" ? 0 : as->s == "y" ? 1 : 2;
    const auto* lagen = o.veld("lagen");
    if (!lagen || lagen->a.empty()) weiger("kromprisma zonder lagen");
    for (const auto& lj : lagen->a) {
        Kromprisma::Laag laag;
        const auto* zj = lj.veld("z");
        laag.z0 = d(zj->a.at(0)); laag.z1 = d(zj->a.at(1));
        if (!(laag.z1 > laag.z0)) weiger("laag zonder hoogte");
        if (!k->lagen.empty() && laag.z0 != k->lagen.back().z1) weiger("lagen sluiten niet aan");
        for (const auto& uj : lj.veld("lussen")->a) {
            Kromprisma::Lus lus;
            if (const auto* e = uj.veld("ellips")) {
                lus.soort = 0; lus.cx = d(e->a.at(0)); lus.cy = d(e->a.at(1)); lus.a = d(e->a.at(2)); lus.b = d(e->a.at(3));
                if (!(lus.a > 0 && lus.b > 0)) weiger("ellips zonder halve assen");
            } else if (const auto* r = uj.veld("rechthoek")) {
                lus.soort = 1; lus.x0 = d(r->a.at(0)); lus.y0 = d(r->a.at(1)); lus.x1 = d(r->a.at(2)); lus.y1 = d(r->a.at(3));
                if (!(lus.x1 > lus.x0 && lus.y1 > lus.y0)) weiger("lege rechthoek");
            } else if (const auto* pj = uj.veld("pad")) {
                lus.soort = 2;
                std::array<double,2> vorig{};
                bool eerste = true;
                for (const auto& q : pj->a) {
                    if (q.soort == Json::lijst && !q.a.empty() && q.a[0].soort == Json::tekst && q.a[0].s == "bezier") {
                        if (eerste) weiger("pad begint met een Bézier");
                        const std::array<double,2> c{d(q.a.at(1).a.at(0)),d(q.a.at(1).a.at(1))}, eb{d(q.a.at(2).a.at(0)),d(q.a.at(2).a.at(1))};
                        const int n = 256;
                        for (int i = 1; i <= n; ++i) {
                            const double t = double(i)/n, u = 1 - t;
                            lus.pad.push_back({u*u*vorig[0] + 2*u*t*c[0] + t*t*eb[0],u*u*vorig[1] + 2*u*t*c[1] + t*t*eb[1]});
                        }
                        // exacte bijdragen: oppervlak (Green) en lengte van de Bézier
                        lus.padA += integreer([&](double t) {
                            const double u = 1 - t;
                            const double x = u*u*vorig[0] + 2*u*t*c[0] + t*t*eb[0], y = u*u*vorig[1] + 2*u*t*c[1] + t*t*eb[1];
                            const double dx = 2*(u*(c[0] - vorig[0]) + t*(eb[0] - c[0])), dy = 2*(u*(c[1] - vorig[1]) + t*(eb[1] - c[1]));
                            return (x*dy - y*dx)/2; },1);
                        lus.padL += integreer([&](double t) {
                            const double u = 1 - t;
                            const double dx = 2*(u*(c[0] - vorig[0]) + t*(eb[0] - c[0])), dy = 2*(u*(c[1] - vorig[1]) + t*(eb[1] - c[1]));
                            return wis::hypot(dx,dy); });
                        vorig = eb;
                    } else {
                        const std::array<double,2> p{d(q.a.at(0)),d(q.a.at(1))};
                        if (!eerste) { lus.padA += (vorig[0]*p[1] - vorig[1]*p[0])/2; lus.padL += wis::hypot(p[0] - vorig[0],p[1] - vorig[1]); }
                        lus.pad.push_back(p); vorig = p; eerste = false;
                    }
                }
                // sluiten
                const auto& p = lus.pad.front();
                if (wis::hypot(p[0] - vorig[0],p[1] - vorig[1]) > 1e-12) {
                    lus.padA += (vorig[0]*p[1] - vorig[1]*p[0])/2; lus.padL += wis::hypot(p[0] - vorig[0],p[1] - vorig[1]);
                } else lus.pad.pop_back();
                if (lus.padA < 0) { std::reverse(lus.pad.begin(),lus.pad.end()); lus.padA = -lus.padA; }
                // alleen bolle paden (de waaier van de kap)
                for (std::size_t i = 0; i < lus.pad.size(); ++i) {
                    const auto& A = lus.pad[i]; const auto& B = lus.pad[(i+1)%lus.pad.size()]; const auto& C = lus.pad[(i+2)%lus.pad.size()];
                    if ((B[0] - A[0])*(C[1] - A[1]) - (B[1] - A[1])*(C[0] - A[0]) < -1e-12) weiger("pad niet bol");
                }
            } else weiger("onbekende lus");
            if (const auto* g = uj.veld("gat")) lus.gat = g->s == "ja";
            if (const auto* wj = uj.veld("w")) {
                for (const auto& s : wj->a) {
                    Kromprisma::Stuk st{};
                    const auto& nm = s.a.at(0).s;
                    if (nm == "lijn") {
                        st.soort = 0;
                        st.p[0] = d(s.a.at(1).a.at(0)); st.p[1] = d(s.a.at(1).a.at(1)); st.p[2] = d(s.a.at(2).a.at(0)); st.p[3] = d(s.a.at(2).a.at(1));
                    } else if (nm == "ellips") {
                        st.soort = 1;
                        st.p[0] = d(s.a.at(1).a.at(0)); st.p[1] = d(s.a.at(1).a.at(1)); st.p[2] = d(s.a.at(2)); st.p[3] = d(s.a.at(3));
                        st.p[4] = d(s.a.at(4))*pi_d/180; st.p[5] = d(s.a.at(5))*pi_d/180;
                    } else if (nm == "bezier") {
                        st.soort = 2;
                        for (int i = 0; i < 3; ++i) { st.p[2*i] = d(s.a.at(1+i).a.at(0)); st.p[2*i+1] = d(s.a.at(1+i).a.at(1)); }
                    } else weiger("onbekend profielstuk");
                    lus.w.push_back(st);
                }
            } else lus.w.push_back({0,{0,laag.z0,0,laag.z1}});
            // profiel: dekt [z0, z1] aaneengesloten met stijgende z
            double w_, z_, dw_, dz_, vw = 0, vz = laag.z0;
            for (std::size_t i = 0; i < lus.w.size(); ++i) {
                profiel(lus.w[i],0,w_,z_,dw_,dz_);
                if (std::abs(z_ - vz) > 1e-9 || (i && std::abs(w_ - vw) > 1e-9)) weiger("profiel sluit niet aan");
                for (int j = 0; j <= 64; ++j) {
                    profiel(lus.w[i],j/64.0,w_,z_,dw_,dz_);
                    if (dz_ < -1e-12) weiger("profiel daalt");
                }
                vw = w_; vz = z_;
            }
            if (std::abs(vz - laag.z1) > 1e-9) weiger("profiel haalt de laag niet");
            if (lus.soort != 0) {
                for (const auto& st : lus.w) for (int j = 0; j <= 64; ++j) {
                    profiel(st,j/64.0,w_,z_,dw_,dz_);
                    if (std::abs(w_) > 1e-15) weiger("alleen ellipsen mogen verschuiven");
                }
            } else {
                // verschuiving langs de eigen buitennormaal van de ellips: e = -w (buiten) of w (gat)
                double emin = 1e300, emax = -1e300;
                for (const auto& st : lus.w) for (int j = 0; j <= 256; ++j) {
                    profiel(st,j/256.0,w_,z_,dw_,dz_);
                    const double e = lus.gat ? w_ : -w_;
                    emin = std::min(emin,e); emax = std::max(emax,e);
                }
                const double rho = std::min(lus.a,lus.b)*std::min(lus.a,lus.b)/std::max(lus.a,lus.b);
                if (-emin >= rho*(1 - 1e-9)) {
                    // zwaluwstaart: alleen een buitenste ellips met constante w, kleiner dan de korte halve as
                    const double dd = -emin;
                    if (lus.gat || emax - emin > 1e-12 || !(dd < std::min(lus.a,lus.b)*(1 - 1e-9)))
                        weiger("evenwijdige kromme voorbij de kromming");
                    const double A = std::max(lus.a,lus.b), B = std::min(lus.a,lus.b);
                    const double s2 = (dd*dd*A*A/(B*B) - B*B)/(A*A - B*B);
                    if (!(s2 > 0 && s2 < 1)) weiger("zwaluwstaart buiten bereik");
                    lus.knip = true; lus.knip_phi = wis::asin(std::sqrt(s2));
                }
                // de lus mag niet tegen een andere lus komen: begrenzingsdoos met de grootste verschuiving
                lus.x0 = lus.cx - lus.a - std::max(0.,emax); lus.x1 = lus.cx + lus.a + std::max(0.,emax);
                lus.y0 = lus.cy - lus.b - std::max(0.,emax); lus.y1 = lus.cy + lus.b + std::max(0.,emax);
            }
            if (lus.soort == 2) {
                lus.x0 = lus.y0 = 1e300; lus.x1 = lus.y1 = -1e300;
                for (auto& p : lus.pad) { lus.x0 = std::min(lus.x0,p[0]); lus.x1 = std::max(lus.x1,p[0]); lus.y0 = std::min(lus.y0,p[1]); lus.y1 = std::max(lus.y1,p[1]); }
            }
            laag.lussen.push_back(std::move(lus));
        }
        // precies één buitenlus; gaten zijn ellipsen, ruim binnen de buitenlus en los van elkaar
        int buiten = 0;
        for (auto& l : laag.lussen) buiten += !l.gat;
        if (buiten != 1) weiger("kromprisma: precies één buitenlus per laag");
        const Kromprisma::Lus* B = nullptr;
        for (auto& l : laag.lussen) if (!l.gat) B = &l;
        for (auto& l : laag.lussen) {
            if (!l.gat) continue;
            if (l.soort != 0 || B->soort != 1) weiger("kromprisma: gaten alleen als ellips in een rechthoek");
            if (!(l.x0 > B->x0 + 1e-9 && l.x1 < B->x1 - 1e-9 && l.y0 > B->y0 + 1e-9 && l.y1 < B->y1 - 1e-9)) weiger("gat raakt de rand");
            for (auto& m : laag.lussen) if (&m != &l && m.gat && !(l.x1 < m.x0 || m.x1 < l.x0 || l.y1 < m.y0 || m.y1 < l.y0)) weiger("gaten raken elkaar");
            if (laag.lussen.size() > 2) weiger("kromprisma: één gat per laag");
        }
        k->lagen.push_back(std::move(laag));
    }
    // tussen twee lagen moet het ene gebied binnen het andere liggen (de vlakke ring ertussen)
    for (std::size_t i = 0; i + 1 < k->lagen.size(); ++i) {
        const auto& O = k->lagen[i]; const auto& Pl = k->lagen[i+1];
        // begrenzingsdoos van de buitenlus op het grensvlak (bovenkant van O, onderkant van Pl)
        auto doos = [](const Kromprisma::Laag& l, bool boven) {
            const Kromprisma::Lus* u = nullptr;
            for (auto& x : l.lussen) if (!x.gat) u = &x;
            std::array<double,4> r{u->x0,u->y0,u->x1,u->y1};
            if (u->soort == 0) {
                double w, z, dw, dz;
                if (boven) profiel(u->w.back(),1,w,z,dw,dz); else profiel(u->w.front(),0,w,z,dw,dz);
                r = {u->cx - u->a + w,u->cy - u->b + w,u->cx + u->a - w,u->cy + u->b - w};
            }
            return std::pair{r,u->soort};
        };
        const auto [a,sa] = doos(O,true);
        const auto [b,sb] = doos(Pl,false);
        auto binnen = [](const std::array<double,4>& x, const std::array<double,4>& y) {
            return x[0] > y[0] + 1e-9 && x[1] > y[1] + 1e-9 && x[2] < y[2] - 1e-9 && x[3] < y[3] - 1e-9; };
        // het grotere gebied is een rechthoek (dan volstaat de doos), het kleinere heeft geen gat
        const bool p_in_o = sa == 1 && binnen(b,a) && Pl.lussen.size() == 1;
        const bool o_in_p = sb == 1 && binnen(a,b) && O.lussen.size() == 1;
        if (!p_in_o && !o_in_p) weiger("kromprisma: lagen niet genest");
        const auto& G = p_in_o ? O : Pl; const auto& s = p_in_o ? b : a;
        for (auto& u : G.lussen) if (u.gat && !(s[2] < u.x0 || u.x1 < s[0] || s[3] < u.y0 || u.y1 < s[1])) weiger("kromprisma: laag boven een gat");
    }
    return k;
}

namespace {
LusMaat lus_maat(const Kromprisma::Lus& l, double w) {
    // maat van de lus na verschuiving w (alleen ellipsen verschuiven)
    if (l.soort == 1) { const double A = (l.x1 - l.x0)*(l.y1 - l.y0), L = 2*((l.x1 - l.x0) + (l.y1 - l.y0)); return {L,2*pi_d,l.gat ? -A : A}; }
    if (l.soort == 2) return {l.padL,2*pi_d,l.gat ? -l.padA : l.padA};
    const double L = ellips_omtrek(l.a,l.b), T = l.gat ? -2*pi_d : 2*pi_d;
    if (l.knip) {
        // afgeknipte zwaluwstaart: oppervlak en lengte van de twee bogen tussen φ* en π - φ*
        const double A = std::max(l.a,l.b), B = std::min(l.a,l.b), f0 = l.knip_phi, f1 = pi_d - l.knip_phi;
        const double opp = 2*integreer([&](double t) { auto q = ellips_evenwijdig(A,B,w,f0 + (f1 - f0)*t); return (q[0]*q[3] - q[1]*q[2])/2*(f1 - f0); },64);
        const double len = 2*integreer([&](double t) { auto q = ellips_evenwijdig(A,B,w,f0 + (f1 - f0)*t); return wis::hypot(q[2],q[3])*(f1 - f0); },64);
        return {len,0,opp};
    }
    const double A = pi_d*l.a*l.b;
    return {L - T*w,T,(l.gat ? -A : A) - L*w + T*w*w/2};
}
} // namespace

Meting meet(const Kromprisma& k) {
    Meting m{};
    double V = 0, S = 0;
    std::vector<double> onder, boven;                         // gebied onder en boven elke laag
    for (const auto& laag : k.lagen) {
        double A0 = 0, A1 = 0;
        for (const auto& l : laag.lussen) {
            double w, z, dw, dz;
            profiel(l.w.front(),0,w,z,dw,dz); A0 += lus_maat(l,w).A;
            profiel(l.w.back(),1,w,z,dw,dz); A1 += lus_maat(l,w).A;
            if (l.knip) {
                const auto M = lus_maat(l,w);
                V += M.A*(laag.z1 - laag.z0);
                S += M.L*(laag.z1 - laag.z0);
                continue;
            }
            const auto M0 = lus_maat(l,0);
            const double L = M0.L, T = M0.T;
            // gebied: A(z) = Σ A_lus(w(z)); inhoud = ∫ A dz; mantel = ∫ (L - T w) ds
            V += (M0.A)*(laag.z1 - laag.z0);
            for (const auto& st : l.w) {
                V += integreer([&](double t) { double w_, z_, dw_, dz_; profiel(st,t,w_,z_,dw_,dz_); return (-L*w_ + T*w_*w_/2)*dz_; });
                S += integreer([&](double t) { double w_, z_, dw_, dz_; profiel(st,t,w_,z_,dw_,dz_); return (L - T*w_)*wis::hypot(dw_,dz_); });
            }
        }
        onder.push_back(A0); boven.push_back(A1);
    }
    // vlakke vlakken: de bodem, de top en de ring tussen geneste lagen
    S += onder.front() + boven.back();
    for (std::size_t i = 0; i + 1 < k.lagen.size(); ++i) S += std::abs(boven[i] - onder[i+1]);
    m.inhoud = V; m.oppervlakte = S;
    m.inhoud_fout = 1e-12*V; m.oppervlakte_fout = 1e-12*S;
    m.zonder_vorm = true;
    m.vlakken_vlak = 2;
    return m;
}

void schrijf_stl(const Kromprisma& k, const std::string& pad, double inhoud) {
    Net net;
    auto punt = [&](double u, double v, double h) -> Id {
        std::array<double,3> p;
        if (k.as == 2) p = {u,v,h}; else if (k.as == 0) p = {h,u,v}; else p = {v,h,u};
        net.monsters.push_back({p[0]*1000,p[1]*1000,p[2]*1000});
        return Id(net.monsters.size() - 1);
    };
    const int N = 512;
    // ring van een lus op verschuiving w: tegen de klok voor de buitenlus, met de klok voor een gat
    auto ring = [&](const Kromprisma::Lus& l, double w, double h, std::vector<std::array<double,2>>* xy) {
        std::vector<std::array<double,2>> q;
        if (l.soort == 1) {
            // zijden fijn verdeeld: de kap naait een gat op hoek aan de rechthoek
            const std::array<std::array<double,2>,4> hk{{{l.x0,l.y0},{l.x1,l.y0},{l.x1,l.y1},{l.x0,l.y1}}};
            for (int z = 0; z < 4; ++z) for (int i = 0; i < 128; ++i) {
                const double t = i/128.0;
                q.push_back({hk[z][0] + t*(hk[(z+1)%4][0] - hk[z][0]),hk[z][1] + t*(hk[(z+1)%4][1] - hk[z][1])});
            }
        }
        else if (l.soort == 2) q = l.pad;
        else if (l.knip) {
            const double A = std::max(l.a,l.b), B = std::min(l.a,l.b), f0 = l.knip_phi, f1 = pi_d - l.knip_phi;
            const int n = N/2;
            for (int i = 0; i < n; ++i) { auto e = ellips_evenwijdig(A,B,w,f0 + (f1 - f0)*i/n); q.push_back({e[0],e[1]}); }
            for (int i = 0; i < n; ++i) { auto e = ellips_evenwijdig(A,B,w,pi_d + f0 + (f1 - f0)*i/n); q.push_back({e[0],e[1]}); }
            if (l.a < l.b) for (auto& p : q) p = {-p[1],p[0]};
            for (auto& p : q) { p[0] += l.cx; p[1] += l.cy; }
        } else {
            // verschuiving langs de buitennormaal van het lichaam: buiten = normaal van de ellips, gat = omgekeerd
            const double e = l.gat ? w : -w;
            for (int i = 0; i < N; ++i) {
                const double f = 2*pi_d*i/N, c = wis::cos(f), s = wis::sin(f);
                double nx = l.b*c, ny = l.a*s;
                const double n = wis::hypot(nx,ny); nx /= n; ny /= n;
                q.push_back({l.cx + l.a*c + e*nx,l.cy + l.b*s + e*ny});
            }
        }
        if (l.gat) std::reverse(q.begin(),q.end());
        if (xy) *xy = q;
        std::vector<Id> ids;
        for (auto& p : q) ids.push_back(punt(p[0],p[1],h));
        return ids;
    };
    auto driehoek = [&](Id a, Id b, Id c) { net.driehoeken.push_back({a,b,c}); };
    // kap: waaier voor een bolle lus, hoeknaad voor een ring met een gat; boven = normaal +h
    auto kap = [&](const std::vector<std::vector<Id>>& ringen, const std::vector<std::vector<std::array<double,2>>>& xy,
                   const std::vector<bool>& gat, double h, bool boven) {
        auto zet = [&](Id a, Id b, Id c) { if (boven) driehoek(a,b,c); else driehoek(a,c,b); };
        if (ringen.size() == 1) {
            double cx = 0, cy = 0;
            for (auto& p : xy[0]) { cx += p[0]; cy += p[1]; }
            cx /= double(xy[0].size()); cy /= double(xy[0].size());
            const Id c = punt(cx,cy,h);
            const auto& r = ringen[0];
            for (std::size_t i = 0; i < r.size(); ++i) zet(c,r[i],r[(i+1)%r.size()]);
            return;
        }
        // buitenring (tegen de klok) en gat (met de klok): op hoek rond het middelpunt van het gat naaien
        const std::size_t bi = gat[0] ? 1 : 0, gi = 1 - bi;
        const auto& B = xy[bi]; const auto& G = xy[gi];
        double cx = 0, cy = 0;
        for (auto& p : G) { cx += p[0]; cy += p[1]; }
        cx /= double(G.size()); cy /= double(G.size());
        auto hoeken = [&](const std::vector<std::array<double,2>>& Pt, const std::vector<Id>& I, bool omdraaien) {
            std::vector<std::pair<double,Id>> v;
            for (std::size_t i = 0; i < Pt.size(); ++i) v.push_back({wis::atan2(Pt[i][1] - cy,Pt[i][0] - cx),I[i]});
            if (omdraaien) std::reverse(v.begin(),v.end());
            std::size_t s = 0;
            for (std::size_t i = 1; i < v.size(); ++i) if (v[i].first < v[s].first) s = i;
            std::rotate(v.begin(),v.begin() + std::ptrdiff_t(s),v.end());
            for (std::size_t i = 1; i < v.size(); ++i) while (v[i].first < v[i-1].first) v[i].first += 2*pi_d;
            v.push_back({v[0].first + 2*pi_d,v[0].second});
            return v;
        };
        const auto O = hoeken(B,ringen[bi],false), I = hoeken(G,ringen[gi],true);
        std::size_t i = 0, j = 0;
        while (i + 1 < O.size() || j + 1 < I.size()) {
            const bool buiten = j + 1 >= I.size() || (i + 1 < O.size() && O[i+1].first <= I[j+1].first);
            if (buiten) { zet(O[i].second,O[i+1].second,I[j].second); ++i; }
            else { zet(O[i].second,I[j+1].second,I[j].second); ++j; }
        }
    };
    for (std::size_t li = 0; li < k.lagen.size(); ++li) {
        const auto& laag = k.lagen[li];
        std::vector<std::vector<Id>> onder, boven;
        std::vector<std::vector<std::array<double,2>>> xy_o, xy_b;
        std::vector<bool> gat;
        for (const auto& l : laag.lussen) {
            // niveaus van het profiel
            std::vector<std::pair<double,double>> wz;
            for (const auto& st : l.w) {
                const int n = st.soort == 0 ? 1 : 32;
                for (int j = wz.empty() ? 0 : 1; j <= n; ++j) { double w, z, dw, dz; profiel(st,double(j)/n,w,z,dw,dz); wz.push_back({w,z}); }
            }
            std::vector<std::vector<Id>> ringen;
            std::vector<std::array<double,2>> xy0, xy1;
            for (std::size_t j = 0; j < wz.size(); ++j)
                ringen.push_back(ring(l,wz[j].first,wz[j].second,j == 0 ? &xy0 : j + 1 == wz.size() ? &xy1 : nullptr));
            for (std::size_t j = 0; j + 1 < ringen.size(); ++j) {
                const auto& a = ringen[j]; const auto& b = ringen[j+1];
                for (std::size_t i = 0; i < a.size(); ++i) {
                    const std::size_t i1 = (i+1)%a.size();
                    driehoek(a[i],a[i1],b[i1]); driehoek(a[i],b[i1],b[i]);
                }
            }
            onder.push_back(ringen.front()); boven.push_back(ringen.back());
            xy_o.push_back(xy0); xy_b.push_back(xy1); gat.push_back(l.gat);
        }
        kap(onder,xy_o,gat,laag.z0,false);
        kap(boven,xy_b,gat,laag.z1,true);
    }
    ::wkern::schrijf_stl(net,pad,inhoud);
}


// =========================================================================== ellipsoïde en doos met holte
// Drieassige ellipsoïde (heel of de bovenhelft) en een doos met een holte in de vorm van een
// ellipsoïde van omwenteling, gegroeid of gekrompen. Inhoud, oppervlakte en momenten in gesloten vorm:
// het oppervlak van de ellipsoïde via de integralen van Carlson (RF, RD), de offsets via Steiner.
struct Ellipsoide {
    double a = 0, b = 0, c = 0;                             // halve assen langs x, y, z, middelpunt (cx, cy, cz)
    double cx = 0, cy = 0, cz = 0;
    bool half = false;                                      // alleen z >= cz
};
struct DoosHolte {
    double x0, y0, z0, dx, dy, dz;                          // doos
    double A2, C, zc, hx, hy;                               // holte: ellipsoïde van omwenteling om (hx, hy, ·)
    double t;                                               // > 0 groeien, < 0 krimpen
};

namespace {
double carlson_rf(double x, double y, double z) {
    for (int i = 0; i < 100; ++i) {
        const double l = std::sqrt(x*y) + std::sqrt(y*z) + std::sqrt(z*x);
        x = (x + l)/4; y = (y + l)/4; z = (z + l)/4;
        const double m = (x + y + z)/3;
        if (std::max({std::abs(x - m),std::abs(y - m),std::abs(z - m)}) < 1e-9*m) break;
    }
    const double m = (x + y + z)/3, X = 1 - x/m, Y = 1 - y/m, Z = -(X + Y);
    const double E2 = X*Y - Z*Z, E3 = X*Y*Z;
    return (1 - E2/10 + E3/14 + E2*E2/24 - 3*E2*E3/44)/std::sqrt(m);
}
double carlson_rd(double x, double y, double z) {
    double s = 0, f = 1;
    for (int i = 0; i < 100; ++i) {
        const double l = std::sqrt(x*y) + std::sqrt(y*z) + std::sqrt(z*x);
        s += f/(std::sqrt(z)*(z + l));
        f /= 4;
        x = (x + l)/4; y = (y + l)/4; z = (z + l)/4;
        const double m = (x + y + 3*z)/5;
        if (std::max({std::abs(x - m),std::abs(y - m),std::abs(z - m)}) < 1e-9*m) break;
    }
    const double m = (x + y + 3*z)/5, X = 1 - x/m, Y = 1 - y/m, Z = -(X + Y)/3;
    const double E2 = X*Y - 6*Z*Z, E3 = (3*X*Y - 8*Z*Z)*Z, E4 = 3*(X*Y - Z*Z)*Z*Z, E5 = X*Y*Z*Z*Z;
    return 3*s + f*(1 - 3*E2/14 + E3/6 + 9*E2*E2/88 - 3*E4/22 - 9*E2*E3/52 + 3*E5/26)/(m*std::sqrt(m));
}
double ellipsoide_opp(double a, double b, double c) {
    double s[3] = {a,b,c};
    std::stable_sort(s,s+3,std::greater<double>());
    a = s[0]; b = s[1]; c = s[2];
    if (a - c <= 1e-15*a) return 4*pi_d*a*a;
    const double cf = c/a, sf = std::sqrt(1 - cf*cf);
    const double k2 = a*a*(b*b - c*c)/(b*b*(a*a - c*c));
    const double y = 1 - k2*sf*sf;
    const double F = sf*carlson_rf(cf*cf,y,1);
    const double E = F - k2*sf*sf*sf*carlson_rd(cf*cf,y,1)/3;
    return 2*pi_d*c*c + 2*pi_d*a*b/sf*(E*sf*sf + F*cf*cf);
}
// ellipsoïde van omwenteling (equator A, pool C): oppervlak en ∫H dA
double sferoide_opp(double A, double C) {
    if (std::abs(A - C) <= 1e-15*A) return 4*pi_d*A*A;
    if (A > C) { const double e = std::sqrt(1 - C*C/(A*A)); return 2*pi_d*A*A*(1 + (1 - e*e)/e*wis::atanh(e)); }
    const double e = std::sqrt(1 - A*A/(C*C));
    return 2*pi_d*A*A*(1 + C/(A*e)*wis::asin(e));
}
double sferoide_M(double A, double C) {
    const double A2 = A*A;
    double J;
    if (std::abs(A - C) <= 1e-15*A) J = 2/(C*C);
    else if (A > C) { const double q = std::sqrt(A2 - C*C); J = 2/(C*q)*wis::atan(q/C); }
    else { const double q = std::sqrt(C*C - A2); J = wis::log((C + q)/(C - q))/(C*q); }
    return pi_d*(2*C + A2*C*J);
}
} // namespace

std::shared_ptr<const Ellipsoide> ellipsoide(const Opdracht& opdracht) {
    const Json& ops = opdracht.ops;
    if (ops.soort != Json::lijst || ops.a.empty() || ops.a.size() > 2) return nullptr;
    const auto& b = ops.a[0];
    if (b.soort != Json::lijst || b.a.size() != 2 || b.a[0].s != "basis") return nullptr;
    const auto& p = b.a[1];
    if (p.soort != Json::lijst || p.a.empty() || p.a[0].s != "ellipsoide") return nullptr;
    auto e = std::make_shared<Ellipsoide>();
    const auto& m = p.a.at(1); const auto& h = p.a.at(2);
    e->cx = getal(m.a.at(0)).waarde(); e->cy = getal(m.a.at(1)).waarde(); e->cz = getal(m.a.at(2)).waarde();
    e->a = getal(h.a.at(0)).waarde(); e->b = getal(h.a.at(1)).waarde(); e->c = getal(h.a.at(2)).waarde();
    if (!(e->a > 0 && e->b > 0 && e->c > 0)) weiger("ellipsoïde zonder halve assen");
    if (ops.a.size() == 2) {
        // ["snij", ["boven", z]]: alleen z >= z, door het middelpunt
        const auto& s = ops.a[1];
        if (s.a.size() != 2 || s.a[0].s != "snij" || s.a[1].a.empty() || s.a[1].a[0].s != "boven") return nullptr;
        if (getal(s.a[1].a.at(1)).waarde() != e->cz) weiger("ellipsoïde alleen door het middelpunt halveren");
        e->half = true;
    }
    return e;
}

Meting meet(const Ellipsoide& e) {
    Meting m{};
    const double a = e.a, b = e.b, c = e.c, V = 4*pi_d*a*b*c/3, S = ellipsoide_opp(a,b,c);
    if (!e.half) {
        m.inhoud = V; m.oppervlakte = S;
        m.zwaartepunt = {e.cx,e.cy,e.cz};
        m.traagheid = {{{V*(b*b + c*c)/5,0.,0.},{0.,V*(a*a + c*c)/5,0.},{0.,0.,V*(a*a + b*b)/5}}};
        m.vlakken_bol = 1;
    } else {
        const double Vh = V/2, z = 3*c/8;
        m.inhoud = Vh; m.oppervlakte = S/2 + pi_d*a*b;
        m.zwaartepunt = {e.cx,e.cy,e.cz + z};
        m.traagheid = {{{Vh*(b*b + c*c)/5 - Vh*z*z,0.,0.},{0.,Vh*(a*a + c*c)/5 - Vh*z*z,0.},{0.,0.,Vh*(a*a + b*b)/5}}};
        m.vlakken_bol = 1; m.vlakken_vlak = 1;
    }
    m.inhoud_fout = 1e-14*m.inhoud; m.oppervlakte_fout = 1e-13*m.oppervlakte;
    const double s = std::max({a,b,c});
    m.fout_zwaartepunt = {1e-13*s,1e-13*s,1e-13*s};
    for (int i = 0; i < 3; ++i) m.fout_traagheid[i][i] = 1e-13*m.traagheid[i][i];
    return m;
}

void schrijf_stl(const Ellipsoide& e, const std::string& pad, double inhoud) {
    Net net;
    const int N = 256, M = e.half ? 64 : 128;
    auto punt = [&](double x, double y, double z) { net.monsters.push_back({x*1000,y*1000,z*1000}); return Id(net.monsters.size() - 1); };
    // ringen van onder naar boven; θ van -π/2 (of 0) tot π/2
    const double t0 = e.half ? 0 : -pi_d/2;
    std::vector<std::vector<Id>> ringen;
    Id zuid = 0;
    if (!e.half) zuid = punt(e.cx,e.cy,e.cz - e.c);
    for (int i = e.half ? 0 : 1; i < M; ++i) {
        const double th = t0 + (pi_d/2 - t0)*i/M;
        std::vector<Id> r;
        for (int j = 0; j < N; ++j) {
            const double f = 2*pi_d*j/N;
            r.push_back(punt(e.cx + e.a*wis::cos(th)*wis::cos(f),e.cy + e.b*wis::cos(th)*wis::sin(f),e.cz + e.c*wis::sin(th)));
        }
        ringen.push_back(r);
    }
    const Id noord = punt(e.cx,e.cy,e.cz + e.c);
    auto D = [&](Id x, Id y, Id z) { net.driehoeken.push_back({x,y,z}); };
    for (std::size_t i = 0; i + 1 < ringen.size(); ++i)
        for (int j = 0; j < N; ++j) {
            const int j1 = (j + 1)%N;
            D(ringen[i][j],ringen[i][j1],ringen[i+1][j1]); D(ringen[i][j],ringen[i+1][j1],ringen[i+1][j]);
        }
    for (int j = 0; j < N; ++j) D(ringen.back()[j],ringen.back()[(j+1)%N],noord);
    if (!e.half) for (int j = 0; j < N; ++j) D(zuid,ringen.front()[(j+1)%N],ringen.front()[j]);
    else {
        const Id m = punt(e.cx,e.cy,e.cz);
        for (int j = 0; j < N; ++j) D(m,ringen.front()[(j+1)%N],ringen.front()[j]);
    }
    ::wkern::schrijf_stl(net,pad,inhoud);
}

std::shared_ptr<const DoosHolte> doos_holte(const Opdracht& opdracht) {
    const Json& ops = opdracht.ops;
    if (ops.soort != Json::lijst || ops.a.size() != 3) return nullptr;
    const auto& b = ops.a[0]; const auto& h = ops.a[1]; const auto& o = ops.a[2];
    if (b.a.size() != 2 || b.a[0].s != "basis" || b.a[1].a.empty() || b.a[1].a[0].s != "box") return nullptr;
    if (h.a.size() != 2 || h.a[0].s != "min" || h.a[1].a.empty() || h.a[1].a[0].s != "kwadriek") return nullptr;
    if (o.a.size() < 2 || o.a[0].s != "offset") return nullptr;
    auto d = std::make_shared<DoosHolte>();
    auto g = [](const Json& j) { return getal(j); };
    const auto& bp = b.a[1];
    d->x0 = g(bp.a.at(1).a.at(0)).waarde(); d->y0 = g(bp.a.at(1).a.at(1)).waarde(); d->z0 = g(bp.a.at(1).a.at(2)).waarde();
    d->dx = g(bp.a.at(2).a.at(0)).waarde(); d->dy = g(bp.a.at(2).a.at(1)).waarde(); d->dz = g(bp.a.at(2).a.at(2)).waarde();
    // holte: k (x² + y²) + a z² + b z + c <= 0 tussen de polen, om de z-as
    const auto& kp = h.a[1];
    const auto& k4 = kp.a.at(1);
    const Q kr = g(k4.a.at(0)), qa = Q(0) - g(k4.a.at(1))/kr, qb = Q(0) - g(k4.a.at(2))/kr, qc = Q(0) - g(k4.a.at(3))/kr;
    if (kr.teken() <= 0 || qa.teken() >= 0) weiger("holte: alleen een ellipsoïde van omwenteling");
    const Q zc = Q(0) - qb/(Q(2)*qa), A2 = (qa*zc + qb)*zc + qc, C2 = Q(0) - A2/qa;
    auto Qz = [&](const Q& x) { return (qa*x + qb)*x + qc; };
    if (A2.teken() <= 0 || Qz(g(kp.a.at(2))).teken() || Qz(g(kp.a.at(3))).teken()) weiger("holte: ellipsoïde niet gesloten");
    d->A2 = A2.waarde(); d->C = std::sqrt(C2.waarde()); d->zc = zc.waarde(); d->hx = 0; d->hy = 0;
    d->t = g(o.a[1]).waarde();
    if (o.a.size() > 2 && o.a[2].soort == Json::object && o.a[2].veld("verbinding") && o.a[2].veld("verbinding")->s != "boog")
        weiger("offset zonder boogverbinding");
    if (!(d->dx > 0 && d->dy > 0 && d->dz > 0) || d->t == 0) weiger("lege doos of offset nul");
    const double A = std::sqrt(d->A2), C = d->C, t = std::abs(d->t);
    // de holte moet ruim binnen de (gekrompen) doos liggen, voor en na de offset
    const double rand = d->t > 0 ? 0 : t, groei = d->t > 0 ? 0 : t;
    if (!(-A - groei > d->x0 + rand && A + groei < d->x0 + d->dx - rand && -A - groei > d->y0 + rand && A + groei < d->y0 + d->dy - rand &&
          d->zc - C - groei > d->z0 + rand && d->zc + C + groei < d->z0 + d->dz - rand)) weiger("holte raakt de doos");
    if (d->t < 0 && !(2*t < std::min({d->dx,d->dy,d->dz}))) weiger("doos krimpt tot niets");
    // de holte krimpt bij groeien: alleen binnen de kleinste kromtestraal
    if (d->t > 0 && !(t < std::min(C*C/A,A*A/C)*(1 - 1e-9))) weiger("holte krimpt voorbij haar kromming");
    return d;
}

Meting meet(const DoosHolte& d) {
    Meting m{};
    const double A = std::sqrt(d.A2), C = d.C, t = std::abs(d.t);
    const double Vs = 4*pi_d*d.A2*C/3, Ss = sferoide_opp(A,C), Ms = sferoide_M(A,C);
    const double Vb = d.dx*d.dy*d.dz, Sb = 2*(d.dx*d.dy + d.dy*d.dz + d.dz*d.dx), Mb = pi_d*(d.dx + d.dy + d.dz);
    double Vo, So, Vh, Sh;
    if (d.t > 0) {
        Vo = Vb + Sb*t + Mb*t*t + 4*pi_d*t*t*t/3; So = Sb + 2*Mb*t + 4*pi_d*t*t;
        Vh = Vs - Ss*t + Ms*t*t - 4*pi_d*t*t*t/3; Sh = Ss - 2*Ms*t + 4*pi_d*t*t;
    } else {
        Vo = (d.dx - 2*t)*(d.dy - 2*t)*(d.dz - 2*t);
        So = 2*((d.dx - 2*t)*(d.dy - 2*t) + (d.dy - 2*t)*(d.dz - 2*t) + (d.dz - 2*t)*(d.dx - 2*t));
        Vh = Vs + Ss*t + Ms*t*t + 4*pi_d*t*t*t/3; Sh = Ss + 2*Ms*t + 4*pi_d*t*t;
    }
    m.inhoud = Vo - Vh; m.oppervlakte = So + Sh;
    m.inhoud_fout = 1e-13*m.inhoud; m.oppervlakte_fout = 1e-13*m.oppervlakte;
    m.zonder_vorm = true;
    m.vlakken_vlak = 6;
    return m;
}

void schrijf_stl(const DoosHolte& d, const std::string& pad, double inhoud) {
    Net net;
    auto punt = [&](double x, double y, double z) { net.monsters.push_back({x*1000,y*1000,z*1000}); return Id(net.monsters.size() - 1); };
    auto D = [&](Id x, Id y, Id z) { net.driehoeken.push_back({x,y,z}); };
    const double t = std::abs(d.t), g = d.t > 0 ? t : 0, k = d.t > 0 ? 0 : t;
    // buitenkant: rooster op de doos [lo - g, hi + g], afgebeeld op de afgeronde doos (dichtstbijzijnde punt + g · richting)
    const double lo[3] = {d.x0 + k,d.y0 + k,d.z0 + k}, hi[3] = {d.x0 + d.dx - k,d.y0 + d.dy - k,d.z0 + d.dz - k};
    std::array<std::vector<double>,3> rooster;
    const int nb = 24;
    for (int as = 0; as < 3; ++as) {
        auto& r = rooster[std::size_t(as)];
        if (g > 0) for (int i = 0; i < nb; ++i) r.push_back(lo[as] - g*wis::tan(pi_d/4*(nb - i)/nb));
        for (int i = 0; i <= 8; ++i) r.push_back(lo[as] + (hi[as] - lo[as])*i/8);
        if (g > 0) for (int i = 1; i <= nb; ++i) r.push_back(hi[as] + g*wis::tan(pi_d/4*i/nb));
    }
    std::map<std::array<long long,3>,Id> kaart;
    auto knoop = [&](int ix, int iy, int iz) {
        const std::array<long long,3> sleutel{ix,iy,iz};
        auto it = kaart.find(sleutel);
        if (it != kaart.end()) return it->second;
        const double q[3] = {rooster[0][std::size_t(ix)],rooster[1][std::size_t(iy)],rooster[2][std::size_t(iz)]};
        double p[3], v[3], n = 0;
        for (int a = 0; a < 3; ++a) { const double c = std::clamp(q[a],lo[a],hi[a]); v[a] = q[a] - c; n += v[a]*v[a]; p[a] = c; }
        n = std::sqrt(n);
        if (g > 0) for (int a = 0; a < 3; ++a) p[a] += g*v[a]/n;
        const Id id = punt(p[0],p[1],p[2]);
        kaart[sleutel] = id;
        return id;
    };
    for (int as = 0; as < 3; ++as) for (int zij = 0; zij < 2; ++zij) {
        const int u = (as + 1)%3, v = (as + 2)%3;
        const int vast = zij ? int(rooster[std::size_t(as)].size()) - 1 : 0;
        const int nu = int(rooster[std::size_t(u)].size()), nv = int(rooster[std::size_t(v)].size());
        for (int i = 0; i + 1 < nu; ++i) for (int j = 0; j + 1 < nv; ++j) {
            auto K = [&](int a, int b) { int ix[3]; ix[as] = vast; ix[u] = a; ix[v] = b; return knoop(ix[0],ix[1],ix[2]); };
            const Id p00 = K(i,j), p10 = K(i+1,j), p11 = K(i+1,j+1), p01 = K(i,j+1);
            // (u, v, as) is rechtshandig: normaal +as bij zij 1
            if (zij) { D(p00,p10,p11); D(p00,p11,p01); } else { D(p00,p11,p10); D(p00,p01,p11); }
        }
    }
    // holte: meridiaan van de evenwijdige ellips (naar binnen bij groeien), omgekeerd gericht
    const double A = std::sqrt(d.A2), C = d.C, e = d.t > 0 ? -t : t;
    const int n = 256, N = 256;
    std::vector<std::vector<Id>> ringen;
    Id zuid = 0, noord = 0;
    for (int i = 0; i <= n; ++i) {
        const double th = -pi_d/2 + pi_d*i/n;
        double nr = wis::cos(th)/A, nz = wis::sin(th)/C;
        const double l = wis::hypot(nr,nz); nr /= l; nz /= l;
        const double r = A*wis::cos(th) + e*nr, z = d.zc + C*wis::sin(th) + e*nz;
        if (i == 0) { zuid = punt(d.hx,d.hy,z); continue; }
        if (i == n) { noord = punt(d.hx,d.hy,z); continue; }
        std::vector<Id> ring;
        for (int j = 0; j < N; ++j) { const double f = 2*pi_d*j/N; ring.push_back(punt(d.hx + r*wis::cos(f),d.hy + r*wis::sin(f),z)); }
        ringen.push_back(ring);
    }
    for (std::size_t i = 0; i + 1 < ringen.size(); ++i) for (int j = 0; j < N; ++j) {
        const int j1 = (j + 1)%N;
        D(ringen[i][j],ringen[i+1][j1],ringen[i][j1]); D(ringen[i][j],ringen[i+1][j],ringen[i+1][j1]);
    }
    for (int j = 0; j < N; ++j) { D(zuid,ringen.front()[j],ringen.front()[(j+1)%N]); D(ringen.back()[j],noord,ringen.back()[(j+1)%N]); }
    ::wkern::schrijf_stl(net,pad,inhoud);
}

// Trommel met een zadeldak: { r ≤ ρ ≤ R, z0 ≤ z ≤ f(x, y) } rond (cx, cy), f de bilineaire lap (graad 1 in
// beide richtingen, vier hoekpunten van een rechthoek in xy) = c0 + c1·X + c2·Y + c3·X·Y in X = x − cx,
// Y = y − cy. Optioneel vlak afgesneden op z = zc door het zadelpunt. Alles in gesloten vorm.
struct Zadeltrommel {
    double cx = 0, cy = 0, R = 0, r = 0, z0 = 0;
    double c0 = 0, c3 = 0;
    bool snede = false;                                    // z ≤ c0 (vlak door het zadelpunt)
};

std::shared_ptr<const Zadeltrommel> zadeltrommel(const Opdracht& opdracht) {
    const Json& ops = opdracht.ops;
    if (ops.soort != Json::lijst || ops.a.empty() || ops.a.size() > 2) return nullptr;
    const auto& b = ops.a[0];
    if (b.soort != Json::lijst || b.a.size() != 2 || b.a[0].s != "basis") return nullptr;
    const auto& p = b.a[1];
    if (p.soort != Json::lijst || p.a.size() != 6 || p.a[0].s != "zadeltrommel") return nullptr;
    auto g = [](const Json& j) { return getal(j).waarde(); };
    auto t = std::make_shared<Zadeltrommel>();
    t->cx = g(p.a[1].a.at(0)); t->cy = g(p.a[1].a.at(1));
    t->R = g(p.a[2]); t->r = g(p.a[3]); t->z0 = g(p.a[4]);
    if (!(t->R > 0 && t->r >= 0 && t->r < t->R)) weiger("trommel: stralen");
    const auto& hk = p.a[5];
    if (hk.a.size() != 4) weiger("zadel: vier stuurpunten verwacht");
    double hp[4][3];
    for (int i = 0; i < 4; ++i) for (int k = 0; k < 3; ++k) hp[i][k] = g(hk.a[i].a.at(k));
    const double x0 = std::min({hp[0][0],hp[1][0],hp[2][0],hp[3][0]}), x1 = std::max({hp[0][0],hp[1][0],hp[2][0],hp[3][0]});
    const double y0 = std::min({hp[0][1],hp[1][1],hp[2][1],hp[3][1]}), y1 = std::max({hp[0][1],hp[1][1],hp[2][1],hp[3][1]});
    if (!(x1 > x0 && y1 > y0)) weiger("zadel: lap zonder oppervlak");
    double z[2][2]; bool gezien[2][2] = {};
    for (int i = 0; i < 4; ++i) {
        const int ix = hp[i][0] == x0 ? 0 : hp[i][0] == x1 ? 1 : -1, iy = hp[i][1] == y0 ? 0 : hp[i][1] == y1 ? 1 : -1;
        if (ix < 0 || iy < 0 || gezien[ix][iy]) weiger("zadel: stuurpunten niet op de hoeken van een rechthoek");
        gezien[ix][iy] = true; z[ix][iy] = hp[i][2];
    }
    // de bilineaire lap over de rechthoek is de graad-1-B-spline met deze stuurpunten
    if (t->cx - t->R < x0 || t->cx + t->R > x1 || t->cy - t->R < y0 || t->cy + t->R > y1)
        weiger("zadel: trommel steekt buiten de lap");
    const double w = x1 - x0, h = y1 - y0, u = (t->cx - x0)/w, v = (t->cy - y0)/h;
    t->c0 = z[0][0]*(1-u)*(1-v) + z[1][0]*u*(1-v) + z[0][1]*(1-u)*v + z[1][1]*u*v;
    const double d = z[0][0] - z[1][0] - z[0][1] + z[1][1];
    const double c1 = ((z[1][0] - z[0][0])*(1-v) + (z[1][1] - z[0][1])*v)/w;
    const double c2 = ((z[0][1] - z[0][0])*(1-u) + (z[1][1] - z[1][0])*u)/h;
    t->c3 = d/(w*h);
    const double schaal = std::max({std::abs(z[0][0]),std::abs(z[1][0]),std::abs(z[0][1]),std::abs(z[1][1]),1.0});
    if (std::abs(c1)*t->R > 1e-15*schaal || std::abs(c2)*t->R > 1e-15*schaal)
        weiger("zadel: zadelpunt niet op de as van de trommel");
    // het dak moet overal boven de vloer liggen (anders geen trommel)
    if (!(t->c0 - std::abs(t->c3)*t->R*t->R/2 > t->z0)) weiger("zadel raakt of snijdt de vloer");
    if (ops.a.size() == 2) {
        const auto& s = ops.a[1];
        if (s.a.size() != 2 || s.a[0].s != "snij" || s.a[1].a.size() != 2 || s.a[1].a[0].s != "onder") return nullptr;
        const double zc = g(s.a[1].a[1]);
        if (zc >= t->c0 + std::abs(t->c3)*t->R*t->R/2) {}            // raakt het dak niet
        else if (zc == t->c0 && t->c3 != 0) t->snede = true;
        else weiger("zadel: vlakke snede alleen door het zadelpunt");
    }
    return t;
}

Meting meet(const Zadeltrommel& t) {
    Meting m{};
    const double R = t.R, r = t.r, H = t.c0 - t.z0, A = pi_d*(R*R - r*r), k = t.c3*t.c3;
    // ∫∫ X, Y, X·Y over een ring rond de oorsprong = 0: inhoud (c0 − z0)·A, zijwanden 2πρ(c0 − z0)
    const double a = std::sqrt(1 + k*R*R), b = std::sqrt(1 + k*r*r);
    const double dak = 2*pi_d/3*(R*R - r*r)*(a*a + a*b + b*b)/(a + b);   // ∫∫√(1 + c3²ρ²) dA zonder aftrekking
    if (!t.snede) {
        m.inhoud = H*A;
        m.oppervlakte = A + 2*pi_d*R*H + 2*pi_d*r*H + dak;
    } else {
        // boven het vlak: |c3|·X·Y over de twee kwadranten waar het dak stijgt, ∫ = |c3|(R⁴ − r⁴)/4;
        // de wanden verliezen |c3|ρ³, het dak is half vlak, half zadel
        const double c = std::abs(t.c3);
        m.inhoud = H*A - c*(R*R*R*R - r*r*r*r)/4;
        m.oppervlakte = A + 2*pi_d*R*H - c*R*R*R + (r > 0 ? 2*pi_d*r*H - c*r*r*r : 0) + A/2 + dak/2;
    }
    m.inhoud_fout = 1e-14*m.inhoud; m.oppervlakte_fout = 1e-14*m.oppervlakte;
    m.zonder_vorm = true;
    m.vlakken_vlak = t.snede ? 3 : 1; m.vlakken_cilinder = r > 0 ? 2 : 1;
    return m;
}

void schrijf_stl(const Zadeltrommel& t, const std::string& pad, double inhoud) {
    Net net;
    const int N = 512, M = 96;
    auto punt = [&](double x, double y, double z) { net.monsters.push_back({x*1000,y*1000,z*1000}); return Id(net.monsters.size() - 1); };
    auto dak = [&](double X, double Y) { const double f = t.c0 + t.c3*X*Y; return t.snede ? std::min(f,t.c0) : f; };
    auto D = [&](Id x, Id y, Id z) { net.driehoeken.push_back({x,y,z}); };
    std::vector<double> co(N), si(N);
    for (int j = 0; j < N; ++j) { const double f = 2*pi_d*j/N; co[j] = wis::cos(f); si[j] = wis::sin(f); }
    // dakringen van binnen naar buiten (bij r = 0 een middelpunt)
    std::vector<std::vector<Id>> boven;
    const int i0 = t.r > 0 ? 0 : 1;
    for (int i = i0; i <= M; ++i) {
        const double q = t.r + (t.R - t.r)*i/M;
        std::vector<Id> ring;
        for (int j = 0; j < N; ++j) ring.push_back(punt(t.cx + q*co[j],t.cy + q*si[j],dak(q*co[j],q*si[j])));
        boven.push_back(ring);
    }
    std::vector<Id> onder_buiten, onder_binnen;
    for (int j = 0; j < N; ++j) onder_buiten.push_back(punt(t.cx + t.R*co[j],t.cy + t.R*si[j],t.z0));
    for (std::size_t i = 0; i + 1 < boven.size(); ++i)
        for (int j = 0; j < N; ++j) {
            const int j1 = (j + 1)%N;
            D(boven[i][j],boven[i+1][j],boven[i+1][j1]); D(boven[i][j],boven[i+1][j1],boven[i][j1]);
        }
    for (int j = 0; j < N; ++j) {
        const int j1 = (j + 1)%N;
        D(onder_buiten[j],onder_buiten[j1],boven.back()[j1]); D(onder_buiten[j],boven.back()[j1],boven.back()[j]);
    }
    if (t.r > 0) {
        for (int j = 0; j < N; ++j) onder_binnen.push_back(punt(t.cx + t.r*co[j],t.cy + t.r*si[j],t.z0));
        for (int j = 0; j < N; ++j) {
            const int j1 = (j + 1)%N;
            D(onder_binnen[j],boven.front()[j1],onder_binnen[j1]); D(onder_binnen[j],boven.front()[j],boven.front()[j1]);
            D(onder_binnen[j],onder_buiten[j1],onder_buiten[j]); D(onder_binnen[j],onder_binnen[j1],onder_buiten[j1]);
        }
    } else {
        const Id mb = punt(t.cx,t.cy,dak(0,0)), mo = punt(t.cx,t.cy,t.z0);
        for (int j = 0; j < N; ++j) {
            const int j1 = (j + 1)%N;
            D(mb,boven.front()[j],boven.front()[j1]); D(mo,onder_buiten[j1],onder_buiten[j]);
        }
    }
    ::wkern::schrijf_stl(net,pad,inhoud);
}

// Volle torus rond de z-as, door zijn middelpunt gesneden door een bitangent vlak (sin α = r/R): Villarceau.
// Puntspiegeling door het middelpunt houdt de torus en het vlak en wisselt de kanten: inhoud π²Rr² en het
// halve torusvlak 2π²Rr; de snede = twee schijven van straal R, middelpunten 2r uit elkaar, min twee lenzen.
struct Villarceau {
    double cx = 0, cy = 0, cz = 0, R = 0, r = 0;
    double a = 0, b = 0, c = 0;                             // buitennormaal: bewaard n·(p − m) ≤ 0
};

std::shared_ptr<const Villarceau> villarceau(const Opdracht& opdracht) {
    const Json& ops = opdracht.ops;
    if (ops.soort != Json::lijst || ops.a.size() != 2) return nullptr;
    const auto& b = ops.a[0]; const auto& s = ops.a[1];
    if (b.soort != Json::lijst || b.a.size() != 2 || b.a[0].s != "basis") return nullptr;
    const auto& t = b.a[1];
    if (t.soort != Json::lijst || t.a.size() < 4 || t.a[0].s != "torus") return nullptr;
    if (s.soort != Json::lijst || s.a.size() != 2 || s.a[0].s != "snij") return nullptr;
    const auto& h = s.a[1];
    if (h.soort != Json::lijst || h.a.size() != 3 || h.a[0].s != "halfruimte") return nullptr;
    auto g = [](const Json& j) { return getal(j).waarde(); };
    auto v = std::make_shared<Villarceau>();
    v->cx = g(t.a[1].a.at(0)); v->cy = g(t.a[1].a.at(1)); v->cz = g(t.a[1].a.at(2));
    v->R = g(t.a[2]); v->r = g(t.a[3]);
    if (!(v->R > v->r && v->r > 0)) weiger("Villarceau: alleen een ringtorus");
    v->a = g(h.a[1].a.at(0)); v->b = g(h.a[1].a.at(1)); v->c = g(h.a[1].a.at(2));
    const double d = g(h.a[2]);
    if (v->a*v->cx + v->b*v->cy + v->c*v->cz != d) weiger("halfruimte niet door het middelpunt van de torus");
    const double hh = v->a*v->a + v->b*v->b, nn = hh + v->c*v->c;
    if (!(nn > 0) || hh*v->R*v->R != v->r*v->r*nn) weiger("vlak door het middelpunt maar niet bitangent");
    return v;
}

Meting meet(const Villarceau& v) {
    Meting m{};
    const double R = v.R, r = v.r, pi2 = pi_d*pi_d;
    const double L = 2*R*R*wis::acos(r/R) - 2*r*std::sqrt((R - r)*(R + r));
    m.inhoud = pi2*R*r*r;
    m.oppervlakte = 2*pi2*R*r + 2*(pi_d*R*R - L);
    m.inhoud_fout = 1e-14*m.inhoud; m.oppervlakte_fout = 1e-14*m.oppervlakte;
    m.zonder_vorm = true;
    m.vlakken_torus = 1; m.vlakken_vlak = 2;
    return m;
}

void schrijf_stl(const Villarceau& v, const std::string& pad, double inhoud) {
    // Per meridiaanhalfvlak (hoek θ vanaf de richting van (a, b)) is het bewaarde deel de buisschijf onder de
    // lijn h·ρ·cos θ + c·z ≤ 0: een boog van de buiscirkel plus een koorde. Lussen van 2K punten per θ, met
    // samenvallende punten tot één hoekpunt (raakpunt, knijppunt) en zonder ontaarde driehoeken.
    Net net;
    const int N = 360, K = 64;
    const double hh = std::sqrt(v.a*v.a + v.b*v.b), t0 = wis::atan2(v.b,v.a);
    std::map<std::array<double,3>,Id> ids;
    auto punt = [&](double x, double y, double z) {
        const std::array<double,3> k{x,y,z};
        auto it = ids.find(k);
        if (it != ids.end()) return it->second;
        net.monsters.push_back({(v.cx + x)*1000,(v.cy + y)*1000,(v.cz + z)*1000});
        return ids[k] = Id(net.monsters.size() - 1);
    };
    std::vector<std::vector<Id>> lussen;
    std::vector<bool> knijp;
    for (int j = 0; j < N; ++j) {
        const double th = 2*pi_d*j/N, ct = j == 0 ? 1.0 : 2*j == N ? -1.0 : wis::cos(th);
        const double hc = hh*ct, Q = std::sqrt(hc*hc + v.c*v.c), ga = wis::atan2(hc,v.c);
        const double sv = std::clamp(-hc*v.R/(v.r*Q),-1.0,1.0), as = wis::asin(sv);
        const double f0 = pi_d - as - ga, lengte = pi_d + 2*as;
        const double cr = wis::cos(t0 + th), sr = wis::sin(t0 + th);
        std::vector<std::array<double,2>> mer;              // (ρ, z) langs de lus
        for (int i = 0; i <= K; ++i) {
            const double f = f0 + lengte*i/K;
            mer.push_back({v.R + v.r*wis::cos(f),v.r*wis::sin(f)});
        }
        if (sv == 1.0) mer.back() = mer.front();            // volle cirkel: raakpunt sluit de boog
        if (sv == -1.0) for (auto& q : mer) q = mer.front(); // lege boog: knijppunt
        const auto A = mer.front(), E = mer.back();
        for (int i = 1; i < K; ++i) mer.push_back({E[0] + (A[0] - E[0])*i/K,E[1] + (A[1] - E[1])*i/K});
        std::vector<Id> lus;
        for (const auto& q : mer) lus.push_back(punt(q[0]*cr,q[0]*sr,q[1]));
        lussen.push_back(lus);
        knijp.push_back(sv == -1.0);
    }
    // In een knijppunt komen twee waaiers samen: de inkomende kant krijgt een eigen kopie van het hoekpunt,
    // zodat elk hoekpunt van het net één gesloten waaier heeft (het STL-bestand houdt het ene punt).
    std::vector<std::vector<Id>> inkomend = lussen;
    for (int j = 0; j < N; ++j) if (knijp[j]) {
        net.monsters.push_back(net.monsters[lussen[j][0]]);
        for (auto& x : inkomend[j]) x = Id(net.monsters.size() - 1);
    }
    for (int j = 0; j < N; ++j) {
        const auto& p = lussen[j]; const auto& q = inkomend[(j + 1)%N];
        const std::size_t n = p.size();
        for (std::size_t i = 0; i < n; ++i) {
            const std::size_t i1 = (i + 1)%n;
            const Id d1[3] = {p[i],p[i1],q[i1]}, d2[3] = {p[i],q[i1],q[i]};
            for (const auto* d : {d1,d2})
                if (d[0] != d[1] && d[1] != d[2] && d[0] != d[2]) net.driehoeken.push_back({d[0],d[1],d[2]});
        }
    }
    double vol = 0;
    for (const auto& d : net.driehoeken) {
        const auto& x = net.monsters[d[0]]; const auto& y = net.monsters[d[1]]; const auto& z = net.monsters[d[2]];
        vol += x[0]*(y[1]*z[2] - y[2]*z[1]) - x[1]*(y[0]*z[2] - y[2]*z[0]) + x[2]*(y[0]*z[1] - y[1]*z[0]);
    }
    if (vol < 0) for (auto& d : net.driehoeken) std::swap(d[1],d[2]);
    ::wkern::schrijf_stl(net,pad,inhoud);
}

// ---- Boogomtrek: gesloten G1-lus van cirkelbogen en rechte stukken, de raakpunten zelf berekend ----
// Recept per stuk: ["cirkel", [cx, cy], r, ±1] (+1 tegen de klok in, −1 met de klok mee) of
// ["lijn", [px, py], [dx, dy]] (de lijn door p, doorlopen in richting d). Opeenvolgende stukken raken elkaar.
struct BoogStuk {
    bool boog = true;
    double cx = 0, cy = 0, r = 0; int zin = 1;              // boog
    double px = 0, py = 0, dx = 0, dy = 0;                  // lijn (d genormeerd)
    double sx = 0, sy = 0, ex = 0, ey = 0;                  // begin- en eindpunt
    double a0 = 0, da = 0;                                  // boog: beginhoek en draaiing (teken = zin)
};
struct BoogLus {
    std::vector<BoogStuk> stukken;
    std::vector<bool> raak;                                 // lijn = gemeenschappelijke raaklijn van de buren
    double schaal = 1;
    double opp = 0, lengte = 0;
    // monsters per stuk: begin t/m eind (het eind = het begin van het volgende stuk)
    std::vector<std::vector<std::array<double,2>>> monsters;
};

namespace {
void raakpunt(const BoogStuk& a, const BoogStuk& b, double schaal, double& x, double& y) {
    const double eps = 1e-12*schaal;
    if (a.boog && b.boog) {
        const double ux = b.cx - a.cx, uy = b.cy - a.cy, d = wis::hypot(ux,uy);
        if (!(d > 0)) weiger("boogomtrek: twee bogen met hetzelfde middelpunt");
        if (std::abs(d - (a.r + b.r)) <= eps) { x = a.cx + a.r*ux/d; y = a.cy + a.r*uy/d; }
        else if (std::abs(d - std::abs(a.r - b.r)) <= eps) {
            const double t = a.r > b.r ? a.r : -a.r;
            x = a.cx + t*ux/d; y = a.cy + t*uy/d;
        } else weiger("boogomtrek: opeenvolgende bogen raken elkaar niet");
    } else if (a.boog != b.boog) {
        const BoogStuk& c = a.boog ? a : b; const BoogStuk& l = a.boog ? b : a;
        const double t = (c.cx - l.px)*l.dx + (c.cy - l.py)*l.dy;
        x = l.px + t*l.dx; y = l.py + t*l.dy;
        if (std::abs(wis::hypot(c.cx - x,c.cy - y) - c.r) > eps) weiger("boogomtrek: lijn raakt de boog niet");
    } else weiger("boogomtrek: twee rechte stukken na elkaar (hoek) niet ondersteund");
}
} // namespace

BoogLus sluit_lus(BoogLus l);
BoogLus booglus(const Json& lijst) {
    BoogLus l;
    double schaal = 1;
    for (const auto& j : lijst.a) {
        if (j.soort != Json::lijst || j.a.empty()) weiger("boogomtrek: stuk verwacht");
        BoogStuk s;
        if (j.a[0].s == "raaklijn" && j.a.size() == 1) { s.boog = false; l.stukken.push_back(s); l.raak.push_back(true); continue; }
        auto g = [](const Json& x) { return getal(x).waarde(); };
        if (j.a[0].s == "cirkel" && j.a.size() == 4) {
            s.cx = g(j.a[1].a.at(0)); s.cy = g(j.a[1].a.at(1)); s.r = g(j.a[2]);
            const double z = g(j.a[3]);
            if (!(s.r > 0) || (z != 1 && z != -1)) weiger("boogomtrek: cirkel met straal > 0 en zin ±1");
            s.zin = int(z);
            schaal = std::max({schaal,std::abs(s.cx) + s.r,std::abs(s.cy) + s.r});
        } else if (j.a[0].s == "lijn" && j.a.size() == 3) {
            s.boog = false;
            s.px = g(j.a[1].a.at(0)); s.py = g(j.a[1].a.at(1));
            const double dx = g(j.a[2].a.at(0)), dy = g(j.a[2].a.at(1)), n = wis::hypot(dx,dy);
            if (!(n > 0)) weiger("boogomtrek: lijn zonder richting");
            s.dx = dx/n; s.dy = dy/n;
            schaal = std::max({schaal,std::abs(s.px),std::abs(s.py)});
        } else weiger("boogomtrek: onbekend stuk");
        l.stukken.push_back(s);
        l.raak.push_back(false);
    }
    l.schaal = schaal;
    return sluit_lus(std::move(l));
}

// Raaklijnen invullen, raakpunten, Green, monsters en de toets op eenvoud.
BoogLus sluit_lus(BoogLus l) {
    const double schaal = l.schaal;
    const std::size_t n = l.stukken.size();
    if (n < 2) weiger("boogomtrek: te weinig stukken");
    l.opp = 0; l.lengte = 0; l.monsters.clear();
    for (std::size_t i = 0; i < n; ++i) if (l.raak[i]) {
        // gemeenschappelijke raaklijn van de vorige en de volgende cirkel, in de looprichting: middelpunt k op
        // afstand s·r links van de lijn (s = zin), dus D·n = s2·r2 − s1·r1 met D = c2 − c1
        const auto& c1 = l.stukken[(i + n - 1)%n]; const auto& c2 = l.stukken[(i + 1)%n];
        if (!c1.boog || !c2.boog) weiger("boogomtrek: raaklijn tussen twee cirkels verwacht");
        const double Dx = c2.cx - c1.cx, Dy = c2.cy - c1.cy, D = wis::hypot(Dx,Dy);
        const double k = c2.zin*c2.r - c1.zin*c1.r;
        if (!(std::abs(k) < D)) weiger("boogomtrek: geen raaklijn tussen deze cirkels");
        const double g = wis::atan2(Dy,Dx) - wis::asin(k/D);
        auto& s = l.stukken[i];
        s.dx = wis::cos(g); s.dy = wis::sin(g);
        s.px = c1.cx + c1.zin*c1.r*s.dy; s.py = c1.cy - c1.zin*c1.r*s.dx;   // raakpunt op cirkel 1: k − s·r·n
    }
    for (std::size_t i = 0; i < n; ++i) {
        auto& a = l.stukken[i]; auto& b = l.stukken[(i + 1)%n];
        double x, y; raakpunt(a,b,schaal,x,y);
        a.ex = x; a.ey = y; b.sx = x; b.sy = y;
    }
    for (auto& s : l.stukken) {
        if (s.boog) {
            s.a0 = wis::atan2(s.sy - s.cy,s.sx - s.cx);
            double a1 = wis::atan2(s.ey - s.cy,s.ex - s.cx), d = a1 - s.a0;
            if (s.zin > 0) { while (d <= 0) d += 2*pi_d; while (d > 2*pi_d) d -= 2*pi_d; }
            else { while (d >= 0) d -= 2*pi_d; while (d < -2*pi_d) d += 2*pi_d; }
            s.da = d;
            // Green: ½∮(x dy − y dx) over de boog
            const double a1e = s.a0 + d;
            l.opp += 0.5*(s.r*s.r*d + s.r*(s.cx*(wis::sin(a1e) - wis::sin(s.a0)) - s.cy*(wis::cos(a1e) - wis::cos(s.a0))));
            l.lengte += s.r*std::abs(d);
        } else {
            const double t = (s.ex - s.sx)*s.dx + (s.ey - s.sy)*s.dy;
            if (!(t > 0)) weiger("boogomtrek: lijnstuk tegen zijn richting in");
            l.opp += 0.5*(s.sx*s.ey - s.ex*s.sy);
            l.lengte += t;
        }
    }
    if (!(l.opp > 0)) weiger("boogomtrek niet tegen de klok in");
    // monsters: bogen per hoogstens 0,5°, lijnen in één stuk
    for (const auto& s : l.stukken) {
        std::vector<std::array<double,2>> m;
        if (s.boog) {
            const int k = std::max(4,int(std::ceil(std::abs(s.da)/(pi_d/360))));
            for (int i = 0; i < k; ++i) {
                const double a = s.a0 + s.da*i/k;
                m.push_back(i == 0 ? std::array<double,2>{s.sx,s.sy} : std::array<double,2>{s.cx + s.r*wis::cos(a),s.cy + s.r*wis::sin(a)});
            }
        } else m.push_back({s.sx,s.sy});
        l.monsters.push_back(m);
    }
    // eenvoudige lus: geen twee niet-aangrenzende zijden van de monsterveelhoek snijden elkaar
    std::vector<std::array<double,2>> v;
    for (const auto& m : l.monsters) v.insert(v.end(),m.begin(),m.end());
    const std::size_t N = v.size();
    auto kruis = [](const std::array<double,2>& o, const std::array<double,2>& a, const std::array<double,2>& b) {
        return (a[0] - o[0])*(b[1] - o[1]) - (a[1] - o[1])*(b[0] - o[0]);
    };
    for (std::size_t i = 0; i < N; ++i)
        for (std::size_t j = i + 2; j < N; ++j) {
            if (i == 0 && j == N - 1) continue;
            const auto &a = v[i], &b = v[(i+1)%N], &c = v[j], &d = v[(j+1)%N];
            const double d1 = kruis(a,b,c), d2 = kruis(a,b,d), d3 = kruis(c,d,a), d4 = kruis(c,d,b);
            if (((d1 > 0) != (d2 > 0)) && ((d3 > 0) != (d4 > 0))) weiger("boogomtrek snijdt zichzelf");
        }
    return l;
}

// De omtrek w naar binnen verschoven: bolle bogen r − w, holle r + w, lijnen evenwijdig; raaklijnen opnieuw.
BoogLus verschuif(const BoogLus& o, double w) {
    BoogLus l;
    l.stukken = o.stukken; l.raak = o.raak; l.schaal = o.schaal;
    for (std::size_t i = 0; i < l.stukken.size(); ++i) {
        auto& s = l.stukken[i];
        if (s.boog) { s.r -= s.zin*w; if (!(s.r > 0)) weiger("omtrek: boog verdwijnt bij de verschuiving"); }
        else if (!l.raak[i]) { s.px += -s.dy*w; s.py += s.dx*w; }
    }
    return sluit_lus(std::move(l));
}

namespace {
// oorknippen van een eenvoudige veelhoek tegen de klok in; driehoeken als indices
std::vector<std::array<std::size_t,3>> oorknip(const std::vector<std::array<double,2>>& v) {
    std::vector<std::array<std::size_t,3>> uit;
    std::vector<std::size_t> rest(v.size());
    for (std::size_t i = 0; i < v.size(); ++i) rest[i] = i;
    auto kruis = [&](std::size_t o, std::size_t a, std::size_t b) {
        return (v[a][0] - v[o][0])*(v[b][1] - v[o][1]) - (v[a][1] - v[o][1])*(v[b][0] - v[o][0]);
    };
    std::size_t i = 0, zonder = 0;
    while (rest.size() > 3) {
        const std::size_t n = rest.size(), a = rest[(i + n - 1)%n], b = rest[i%n], c = rest[(i + 1)%n];
        bool oor = kruis(a,b,c) > 0;
        if (oor)
            for (std::size_t k : rest) {
                if (k == a || k == b || k == c) continue;
                if (kruis(a,b,k) >= 0 && kruis(b,c,k) >= 0 && kruis(c,a,k) >= 0) { oor = false; break; }
            }
        if (oor) { uit.push_back({a,b,c}); rest.erase(rest.begin() + std::ptrdiff_t(i%n)); zonder = 0; if (i >= rest.size()) i = 0; }
        else { i = (i + 1)%n; if (++zonder > n) weiger("oorknippen: geen oor gevonden"); }
    }
    uit.push_back({rest[0],rest[1],rest[2]});
    return uit;
}
} // namespace

// Prisma op een boogomtrek, eventueel met een cilinder erop die op een boog van de omtrek staat (zelfde cirkel) of
// er binnen ligt: [["basis", ["boogprisma", [stukken], z0, z1]], ["plus", ["cyl", [cx, cy, zb], r, h, "z"]]].
struct BoogPrisma {
    BoogLus lus;
    double z0 = 0, z1 = 0;
    bool kroon = false; double kx = 0, ky = 0, kr = 0, kz1 = 0;
    int op_stuk = -1;                                        // stuk van de omtrek dat op de kroon ligt
    double helling = 0;                                      // tan van de lossing: de omtrek op hoogte h is h·tan naar binnen
    char as = 'z';                                           // 'y': omtrek in het xz-vlak (eerste getal x, tweede z), uitgetrokken langs y
    BoogLus boven;                                           // omtrek bovenaan (bij lossing)
};

std::shared_ptr<const BoogPrisma> boogprisma(const Opdracht& opdracht) {
    const Json& ops = opdracht.ops;
    if (ops.soort != Json::lijst || ops.a.empty() || ops.a.size() > 2) return nullptr;
    const auto& b = ops.a[0];
    if (b.soort != Json::lijst || b.a.size() != 2 || b.a[0].s != "basis") return nullptr;
    const auto& p = b.a[1];
    if (p.soort != Json::lijst || (p.a.size() != 4 && p.a.size() != 5) || p.a[0].s != "boogprisma") return nullptr;
    auto g = [](const Json& x) { return getal(x).waarde(); };
    auto bp = std::make_shared<BoogPrisma>();
    bp->lus = booglus(p.a[1]);
    bp->z0 = g(p.a[2]); bp->z1 = g(p.a[3]);
    if (!(bp->z1 > bp->z0)) weiger("boogprisma zonder hoogte");
    if (p.a.size() == 5) {
        const auto& o = p.a[4];
        if (o.soort != Json::object) weiger("boogprisma: opties verwacht");
        if (const Json* h = o.veld("lossing")) {
            const double gr = g(*h);
            if (!(gr >= 0 && gr < 45)) weiger("boogprisma: lossing tussen 0 en 45 graden");
            bp->helling = gr == 0 ? 0 : wis::tan(gr*pi_d/180);
        }
        if (const Json* a = o.veld("as")) {
            if (a->s != "y" && a->s != "z") weiger("boogprisma: as y of z");
            bp->as = a->s[0];
        }
    }
    bp->boven = bp->helling > 0 ? verschuif(bp->lus,(bp->z1 - bp->z0)*bp->helling) : bp->lus;
    if (ops.a.size() == 2) {
        const auto& k = ops.a[1];
        if (k.a.size() != 2 || k.a[0].s != "plus" || k.a[1].a.size() != 5 || k.a[1].a[0].s != "cyl" || k.a[1].a[4].s != "z")
            return nullptr;
        const auto& c = k.a[1];
        bp->kx = g(c.a[1].a.at(0)); bp->ky = g(c.a[1].a.at(1));
        const double zb = g(c.a[1].a.at(2));
        bp->kr = g(c.a[2]); bp->kz1 = zb + g(c.a[3]);
        if (!(zb >= bp->z0 && zb <= bp->z1 && bp->kz1 > bp->z1 && bp->kr > 0))
            weiger("kroon: cilinder moet op of in het prisma beginnen en erboven uitsteken");
        bp->kroon = true;
        if (bp->helling > 0 || bp->as != 'z') weiger("kroon alleen op een recht prisma langs z");
        for (std::size_t i = 0; i < bp->lus.stukken.size(); ++i) {
            const auto& s = bp->lus.stukken[i];
            if (s.boog && s.zin > 0 && s.cx == bp->kx && s.cy == bp->ky && s.r == bp->kr) bp->op_stuk = int(i);
        }
        if (bp->op_stuk < 0) weiger("kroon: alleen een cilinder op een bolle boog van de omtrek");
        // de rest van de cirkel moet binnen de omtrek liggen: geen ander stuk komt dichter dan de rand
        const auto& s = bp->lus.stukken[std::size_t(bp->op_stuk)];
        const int k2 = 720;
        std::vector<std::array<double,2>> v;
        for (const auto& m : bp->lus.monsters) v.insert(v.end(),m.begin(),m.end());
        for (int i = 1; i < k2; ++i) {
            const double a = s.a0 + s.da + (2*pi_d - std::abs(s.da))*i/k2;
            const double x = bp->kx + bp->kr*wis::cos(a), y = bp->ky + bp->kr*wis::sin(a);
            bool in = false;
            for (std::size_t q = 0, r = v.size() - 1; q < v.size(); r = q++)
                if (((v[q][1] > y) != (v[r][1] > y)) && (x < (v[r][0] - v[q][0])*(y - v[q][1])/(v[r][1] - v[q][1]) + v[q][0])) in = !in;
            if (!in) weiger("kroon: cilinder steekt buiten de omtrek");
        }
    }
    return bp;
}

BoogPrismaVorm vorm(const BoogPrisma& b) {
    auto stukken = [](const BoogLus& l) {
        std::vector<OmtrekStuk> uit;
        for (const auto& s : l.stukken) uit.push_back({s.boog,s.cx,s.cy,s.r,s.a0,s.da,s.sx,s.sy,s.ex,s.ey});
        return uit;
    };
    return {stukken(b.lus),stukken(b.boven),b.z0,b.z1,b.as,b.kroon};
}

Meting meet(const BoogPrisma& b) {
    Meting m{};
    const double A = b.lus.opp, L = b.lus.lengte, h = b.z1 - b.z0;
    m.inhoud = A*h; m.oppervlakte = 2*A + L*h;
    if (b.helling > 0) {
        // A(w) = A − L·w + π·w² is kwadratisch in w = h·tan: Simpson is exact; L(w) lineair; wanden schuin (sec)
        const BoogLus mid = verschuif(b.lus,h*b.helling/2);
        m.inhoud = h/6*(A + 4*mid.opp + b.boven.opp);
        m.oppervlakte = A + b.boven.opp + std::sqrt(1 + b.helling*b.helling)*h*(L + b.boven.lengte)/2;
    }
    if (b.kroon) {
        const double hk = b.kz1 - b.z1;
        m.inhoud += pi_d*b.kr*b.kr*hk;
        m.oppervlakte += 2*pi_d*b.kr*hk;
    }
    m.inhoud_fout = 1e-14*m.inhoud; m.oppervlakte_fout = 1e-14*m.oppervlakte;
    m.zonder_vorm = true;
    m.vlakken_vlak = b.kroon ? 3 : 2;
    return m;
}

void schrijf_stl(const BoogPrisma& b, const std::string& pad, double inhoud) {
    Net net;
    auto punt = [&](double x, double y, double z) { net.monsters.push_back({x*1000,y*1000,z*1000}); return Id(net.monsters.size() - 1); };
    auto D = [&](Id x, Id y, Id z) { net.driehoeken.push_back({x,y,z}); };
    std::vector<std::array<double,2>> v;                     // omtrek
    std::vector<int> stuk_van;
    for (std::size_t i = 0; i < b.lus.monsters.size(); ++i)
        for (const auto& q : b.lus.monsters[i]) { v.push_back(q); stuk_van.push_back(int(i)); }
    const std::size_t N = v.size();
    std::vector<std::array<double,2>> vb;                    // omtrek bovenaan (zelfde monsters, verschoven)
    for (const auto& m : b.boven.monsters) vb.insert(vb.end(),m.begin(),m.end());
    if (vb.size() != N) weiger("boogprisma: monsters boven en onder verschillen");
    std::vector<Id> onder(N), boven(N);
    for (std::size_t i = 0; i < N; ++i) { onder[i] = punt(v[i][0],v[i][1],b.z0); boven[i] = punt(vb[i][0],vb[i][1],b.z1); }
    for (const auto& t : oorknip(v)) D(onder[t[0]],onder[t[2]],onder[t[1]]);
    for (std::size_t i = 0; i < N; ++i) {
        const std::size_t j = (i + 1)%N;
        D(onder[i],onder[j],boven[j]); D(onder[i],boven[j],boven[i]);
    }
    if (!b.kroon) {
        for (const auto& t : oorknip(vb)) D(boven[t[0]],boven[t[1]],boven[t[2]]);
        if (b.as == 'y') {
            // lokaal (u, v, t) → (x, y, z) = (u, t, v): spiegeling, dus de driehoeken omkeren
            for (auto& q : net.monsters) std::swap(q[1],q[2]);
            for (auto& d : net.driehoeken) std::swap(d[1],d[2]);
        }
    } else {
        // bovenvlak = omtrek met de boog onder de kroon vervangen door de rest van de cirkel (met de klok mee);
        // de kroonwand loopt over de boog en de rest van de cirkel
        const auto& s = b.lus.stukken[std::size_t(b.op_stuk)];
        std::size_t i0 = 0; while (stuk_van[i0] != b.op_stuk) ++i0;
        const std::size_t k = b.lus.monsters[std::size_t(b.op_stuk)].size();   // monsters op de boog: i0 .. i0+k−1, eind = i0+k
        const std::size_t ie = (i0 + k)%N;
        const double rest = 2*pi_d - std::abs(s.da);
        const int kr = std::max(8,int(std::ceil(rest/(pi_d/360))));
        std::vector<Id> binnen; std::vector<std::array<double,2>> bin_xy;      // eind → begin tegen de klok in, zonder de eindpunten
        for (int i = 1; i < kr; ++i) {
            const double a = s.a0 + s.da + rest*i/kr;
            bin_xy.push_back({b.kx + b.kr*wis::cos(a),b.ky + b.kr*wis::sin(a)});
            binnen.push_back(punt(bin_xy.back()[0],bin_xy.back()[1],b.z1));
        }
        // bovenvlak: van ie rond de omtrek tot i0, dan binnenboog terug (met de klok mee) naar ie
        std::vector<std::array<double,2>> w; std::vector<Id> wid;
        for (std::size_t q = ie;; q = (q + 1)%N) { w.push_back(v[q]); wid.push_back(boven[q]); if (q == i0) break; }
        for (std::size_t q = binnen.size(); q-- > 0;) { w.push_back(bin_xy[q]); wid.push_back(binnen[q]); }
        for (const auto& t : oorknip(w)) D(wid[t[0]],wid[t[1]],wid[t[2]]);
        // kroon: cirkel tegen de klok in = boog (i0 .. ie) + binnenboog
        std::vector<Id> ring_o; std::vector<std::array<double,2>> ring_xy;
        for (std::size_t q = i0;; q = (q + 1)%N) { ring_o.push_back(boven[q]); ring_xy.push_back(v[q]); if (q == ie) break; }
        for (std::size_t q = 0; q < binnen.size(); ++q) { ring_o.push_back(binnen[q]); ring_xy.push_back(bin_xy[q]); }
        const std::size_t M = ring_o.size();
        std::vector<Id> ring_b(M);
        for (std::size_t q = 0; q < M; ++q) ring_b[q] = punt(ring_xy[q][0],ring_xy[q][1],b.kz1);
        for (std::size_t q = 0; q < M; ++q) {
            const std::size_t r = (q + 1)%M;
            D(ring_o[q],ring_o[r],ring_b[r]); D(ring_o[q],ring_b[r],ring_b[q]);
        }
        const Id mid = punt(b.kx,b.ky,b.kz1);
        for (std::size_t q = 0; q < M; ++q) D(mid,ring_b[q],ring_b[(q + 1)%M]);
    }
    ::wkern::schrijf_stl(net,pad,inhoud);
}

} // namespace wkern::draairand
