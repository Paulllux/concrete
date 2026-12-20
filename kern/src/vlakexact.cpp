// Exacte meetkunde in het halfvlak (r, t): luie exacte getallen, stukken, booleans, offsets en lossing.
#include "vlakexact.h"
#include "veelterm.h"
#include <algorithm>
#include <cmath>
#include <functional>
#include <limits>
#include <map>
#include <optional>
#include <stdexcept>
#include <unordered_map>
#include "wis.h"

namespace wkern::vlakexact {
namespace ah = algebra::inhoud;
using Z = algebra::Geheel;

struct Knoop {
    enum Op : unsigned char { kon, plus, min, maal, deel, wortel } op = kon;
    Q q;
    std::shared_ptr<const Knoop> a, b;
    mutable std::size_t bits = 0;
    mutable ah::Reeks g;
    mutable bool venster = false;
    mutable double lo = 0, hi = 0;
    mutable std::shared_ptr<const algebra::Reeel> exact;
    mutable signed char tk = 2;      // het teken, zodra het buiten het double-venster bewezen is (2 = onbekend)
};

namespace {
// Draadlokaal: parallelle taken (draden.h) delen geen knopen, tabellen of tellers.
thread_local std::size_t n_exact = 0;

std::shared_ptr<const Knoop> kon(const Q& q) {
    auto k = std::make_shared<Knoop>();
    k->q = q;
    return k;
}
const std::shared_ptr<const Knoop>& nul() {
    static thread_local const auto z = kon(Q(0));
    return z;
}

// Gedeelde knopen: dezelfde bewerking op dezelfde kinderen geeft dezelfde knoop. Een levende knoop houdt
// zijn kinderen in leven, dus een sleutel met de adressen van levende kinderen is eenduidig.
struct Sleutel {
    int op; const Knoop* a; const Knoop* b;
    bool operator==(const Sleutel& o) const { return op == o.op && a == o.a && b == o.b; }
};
struct Hasj {
    std::size_t operator()(const Sleutel& s) const {
        return std::hash<const void*>()(s.a)*1000003u ^ std::hash<const void*>()(s.b)*31u ^ std::size_t(s.op);
    }
};
std::unordered_map<Sleutel,std::weak_ptr<const Knoop>,Hasj>& tabel() {
    static thread_local std::unordered_map<Sleutel,std::weak_ptr<const Knoop>,Hasj> t;
    return t;
}
Ex knoop(Knoop::Op op, Ex a, Ex b = Ex()) {
    if ((op == Knoop::plus || op == Knoop::maal) && b.k.get() < a.k.get()) std::swap(a,b);
    auto& t = tabel();
    const Sleutel s{int(op),a.k.get(),b.k.get()};
    auto i = t.find(s);
    if (i != t.end())
        if (auto p = i->second.lock()) return Ex(std::move(p));
    if (t.size() > (1u << 20)) {
        for (auto j = t.begin(); j != t.end();) j = j->second.expired() ? t.erase(j) : std::next(j);
    }
    auto k = std::make_shared<Knoop>();
    k->op = op; k->a = a.k; k->b = op == Knoop::wortel ? nullptr : b.k;
    t[s] = k;
    return Ex(std::shared_ptr<const Knoop>(k));
}

// Eén Newtonstap na een aanzet met de helft van de bits. De uitkomst is de
// vloer of het plafond van de wortel. Alleen de buitenste stap moet afronden.
Z newton(const Z& n) {
    if (n.bits() <= 64) return n.wortel_vloer();
    const std::size_t k = (n.bits()-1)/4;
    const Z r = newton(n.rechts_vloer(2*k));
    return r.schuif(k-1) + n.rechts_vloer(k+1)/r;
}

ah::Reeks::Band wortelband(const ah::Reeks::Band& c, std::size_t bits) {
    if (c.h.teken() < 0) throw std::logic_error("wortel uit negatief getal");
    // Newton geeft vloer of plafond; de lussen hieronder maken de grenzen ook zonder die bewering juist:
    // a = vloer(wortel(l)) en b = plafond(wortel(h)).
    const Z h = c.h.schuif(bits);
    Z b = newton(h);
    while (b.teken() > 0 && vergelijk((b-1)*(b-1),h) >= 0) b = b-1;
    while (vergelijk(b*b,h) < 0) b = b+1;
    Z a(0);
    if (c.l.teken() > 0) {
        const Z l = c.l.schuif(bits);
        a = vergelijk(c.l,c.h) ? newton(l) : b;
        while (a.teken() > 0 && vergelijk(a*a,l) > 0) a = a-1;
        while (vergelijk((a+1)*(a+1),l) <= 0) a = a+1;
    }
    return {std::move(a),std::move(b)};
}

ah::Reeks reeks(const Q& q, std::size_t bits) {
    ah::Reeks b{bits,{ah::Reeks::Band{Z(0),Z(0)}}};
    return b.constante(ah::Grenzen{q.t,q.t,q.n});
}
const ah::Reeks& waarde(const Knoop& k, std::size_t bits) {
    if (k.bits == bits) return k.g;
    ah::Reeks x;
    switch (k.op) {
    case Knoop::kon: x = reeks(k.q,bits); break;
    case Knoop::plus: x = waarde(*k.a,bits) + waarde(*k.b,bits); break;
    case Knoop::min: x = waarde(*k.a,bits) - waarde(*k.b,bits); break;
    case Knoop::maal: x = waarde(*k.a,bits) * waarde(*k.b,bits); break;
    case Knoop::deel: {
        const auto& n = waarde(*k.b,bits);
        if (n.c[0].l.teken() <= 0 && n.c[0].h.teken() >= 0) throw Onbepaald{};
        x = waarde(*k.a,bits) / n;
        break;
    }
    case Knoop::wortel:
        x = {bits,{wortelband(waarde(*k.a,bits).c[0],bits)}};
        break;
    }
    k.g = std::move(x);
    k.bits = bits;
    return k.g;
}

// x = A/B met A en B algebraïsch geheel. Alle geconjugeerden zijn in absolute
// waarde ten hoogste 2^u resp. 2^v. Alleen opvragen voor een onbesliste deelgraaf.
constexpr std::size_t limiet = 8192;
struct Hoogte { std::size_t u, v; };
Hoogte blad(const Q& q) {
    return {q.t.bits(),q.n.bits() == 1 ? 0 : q.n.bits()};
}
struct Factoren { const Knoop* x; const Q* q; };
Factoren factoren(const Knoop& k) {
    if (k.op == Knoop::maal) {
        if (k.a->op == Knoop::kon) return {k.b.get(),&k.a->q};
        if (k.b->op == Knoop::kon) return {k.a.get(),&k.b->q};
    }
    return {&k,nullptr};
}
struct Scheiding {
    std::unordered_map<const Knoop*,Hoogte> gedaan;
    std::vector<const Q*> radicanden;
    unsigned wortels = 0;

    void tel_wortel(const Knoop& radicand) {
        if (radicand.op == Knoop::kon) {
            for (const Q* q : radicanden) if (!vergelijk(*q,radicand.q)) return;
            radicanden.push_back(&radicand.q);
        }
        if (++wortels > 15) throw Onbepaald{};
    }

    Hoogte bepaal(const Knoop& k) {
        if (k.op == Knoop::kon) return blad(k.q);
        // Vereenvoudig alleen voor de grens. (±q√c)² en x·q - x·q
        // zijn rationaal en brengen geen wortel in het getallenlichaam.
        if (k.op == Knoop::maal && k.a == k.b) {
            const Knoop* y = k.a.get();
            if (y->op == Knoop::min && y->a->op == Knoop::kon && !y->a->q.teken()) y = y->b.get();
            const auto [w,q] = factoren(*y);
            if (w->op == Knoop::wortel && w->a->op == Knoop::kon)
                return blad(q ? (*q)*(*q)*w->a->q : w->a->q);
        }
        if (k.op == Knoop::min) {
            const auto a = factoren(*k.a), b = factoren(*k.b);
            if (a.x == b.x && a.q && b.q && !vergelijk(*a.q,*b.q)) return {0,0};
        }
        const auto a = hoogte(*k.a);
        if (k.op == Knoop::wortel) {
            tel_wortel(*k.a);
            // C = B√x is geheel (C² = AB). Kies C/B of, als x niet nul is, A/C.
            const auto m = (a.u+a.v+1)/2;
            return {std::min(a.u,m),std::min(a.v,m)};
        }
        const auto b = hoogte(*k.b);
        if (k.op == Knoop::maal) return {a.u+b.u,a.v+b.v};
        if (k.op == Knoop::deel) return {a.u+b.v,a.v+b.u};
        return {1+std::max(a.u+b.v,b.u+a.v),a.v+b.v};
    }
    Hoogte hoogte(const Knoop& k) {
        if (auto i = gedaan.find(&k); i != gedaan.end()) return i->second;
        const auto h = bepaal(k);
        if (h.u > limiet || h.v > limiet) throw Onbepaald{};
        gedaan.emplace(&k,h);
        return h;
    }
    std::size_t grens(const Knoop& k) {
        const auto h = hoogte(k);
        // De norm van A is een geheel getal. Als A != 0, dan |x| >= 2^(-grens).
        return ((std::size_t(1)<<wortels)-1)*h.u + h.v;
    }
};

const algebra::Reeel& exact(const Knoop& k) {
    if (!k.exact) {
        algebra::Reeel r;
        switch (k.op) {
        case Knoop::kon: r = algebra::Reeel(k.q); break;
        case Knoop::plus: r = exact(*k.a) + exact(*k.b); break;
        case Knoop::min: r = exact(*k.a) - exact(*k.b); break;
        case Knoop::maal: r = exact(*k.a) * exact(*k.b); break;
        case Knoop::deel: r = exact(*k.a) / exact(*k.b); break;
        case Knoop::wortel: r = algebra::vierkantswortel(exact(*k.a)); break;
        }
        k.exact = std::make_shared<const algebra::Reeel>(std::move(r));
    }
    return *k.exact;
}
constexpr double ONEINDIG = std::numeric_limits<double>::infinity();
void venster(const Knoop& k) {
    if (k.venster) return;
    if (k.op == Knoop::kon) {
        const double v = k.q.waarde();
        k.lo = std::nextafter(std::nextafter(v,-ONEINDIG),-ONEINDIG);
        k.hi = std::nextafter(std::nextafter(v,ONEINDIG),ONEINDIG);
    } else {
        try {
            const auto& c = waarde(k,96).c[0];
            const Z n = Z(1).schuif(96);
            k.lo = std::nextafter(std::nextafter(algebra::rond_af(c.l,n),-ONEINDIG),-ONEINDIG);
            k.hi = std::nextafter(std::nextafter(algebra::rond_af(c.h,n),ONEINDIG),ONEINDIG);
        } catch (Onbepaald&) { k.lo = -ONEINDIG; k.hi = ONEINDIG; }
    }
    k.venster = true;
}
} // namespace

Ex::Ex() : k(nul()) {}
Ex::Ex(const Q& q) : k(kon(q)) {}
Ex::Ex(long long n) : k(kon(Q(n))) {}
const Q* Ex::rationaal() const { return k->op == Knoop::kon ? &k->q : nullptr; }

Ex operator+(const Ex& a, const Ex& b) {
    const Q *x = a.rationaal(), *y = b.rationaal();
    if (x && y) return Ex(*x + *y);
    if (x && !x->teken()) return b;
    if (y && !y->teken()) return a;
    return knoop(Knoop::plus,a,b);
}
Ex operator-(const Ex& a, const Ex& b) {
    if (a.k == b.k) return Ex();
    const Q *x = a.rationaal(), *y = b.rationaal();
    if (x && y) return Ex(*x - *y);
    if (y && !y->teken()) return a;
    return knoop(Knoop::min,a,b);
}
Ex operator-(const Ex& a) { return Ex() - a; }
Ex operator*(const Ex& a, const Ex& b) {
    const Q *x = a.rationaal(), *y = b.rationaal();
    if (x && y) return Ex(*x * *y);
    if ((x && !x->teken()) || (y && !y->teken())) return Ex();
    if (x && !vergelijk(*x,Q(1))) return b;
    if (y && !vergelijk(*y,Q(1))) return a;
    return knoop(Knoop::maal,a,b);
}
Ex operator/(const Ex& a, const Ex& b) {
    const Q *x = a.rationaal(), *y = b.rationaal();
    if (y && !y->teken()) throw std::domain_error("deling door nul");
    if (x && y) return Ex(*x / *y);
    if (x && !x->teken()) return Ex();
    if (y && !vergelijk(*y,Q(1))) return a;
    if (a.k == b.k) return Ex(1);
    return knoop(Knoop::deel,a,b);
}
Ex wortel(const Ex& a) {
    if (const Q* x = a.rationaal()) {
        if (x->teken() < 0) throw std::domain_error("wortel uit negatief getal");
        if (!x->teken()) return Ex();
        const Z t = x->t.wortel_vloer(), n = x->n.wortel_vloer();
        if (!vergelijk(t*t,x->t) && !vergelijk(n*n,x->n)) return Ex(Q(t,n));
    }
    return knoop(Knoop::wortel,a);
}
namespace {
// Speculatief beslissen: binnen een Zonder-blok gooit een tekenvraag die de exacte terugval nodig heeft
// Speculatief, in plaats van exact te rekenen. Wie dat opvangt, beslist op een andere bewezen manier.
struct Speculatief {};
thread_local int speculatie = 0;
struct Zonder {
    Zonder() { ++speculatie; }
    ~Zonder() { --speculatie; }
    Zonder(const Zonder&) = delete;
    Zonder& operator=(const Zonder&) = delete;
};
template<class F> auto snel(F f) -> std::optional<decltype(f())> {
    Zonder z;
    try { return f(); } catch (Speculatief&) { return std::nullopt; }
}
// Het teken van "c() ? ja() : nee()". Is de gevalskeuze c alleen exact te beslissen en geven ja en nee (elk
// exact) hetzelfde teken, dan is dat het antwoord, wat c ook is; anders beslist c alsnog exact. Dat loont waar
// beide formules op de grens van c dezelfde waarde geven: een gelijkheid in c hoeft dan niet bewezen te worden.
template<class C, class J, class N> int geval(C c, J ja, N nee) {
    if (auto b = snel(c)) return *b ? ja() : nee();
    const int a = ja(), n = nee();
    if (a == n) return a;
    return c() ? a : n;
}
}
int teken(const Ex& x) {
    const Knoop& k = *x.k;
    if (k.op == Knoop::kon) return k.q.teken();
    venster(k);
    if (k.lo > 0) return 1;
    if (k.hi < 0) return -1;
    if (k.tk != 2) return k.tk;
    std::optional<std::size_t> grens;
    for (std::size_t b = 192;;) {
        try {
            const auto& c = waarde(k,b).c[0];
            if (c.l.teken() > 0) return k.tk = 1;
            if (c.h.teken() < 0) return k.tk = -1;
            const auto verlies = std::max(c.l.bits(),c.h.bits());
            if (!verlies) return k.tk = 0;
            if (!grens) grens = Scheiding{}.grens(k);
            // Beide uiteinden strikt binnen (-2^-grens, 2^-grens).
            if (b >= *grens && verlies <= b-*grens) return k.tk = 0;
            if (*grens <= limiet && b < limiet) {
                // Het verlies kan veranderen. De schatting kiest alleen de volgende precisie.
                b = std::min(limiet,std::max(2*b,*grens+verlies+16));
                continue;
            }
        } catch (Onbepaald&) {}
        if (b >= 768) break;
        b = 768;
    }
    if (speculatie) throw Speculatief{};
    ++n_exact;
    return k.tk = (signed char)algebra::vergelijk(exact(k),algebra::Reeel(0));
}
namespace {
// Een teken dat door de constructie vaststaat (een stelling over de opbouw, niet over de getallen), bv. dat een
// afrondboog het aansluitende stuk raakt. Het wordt bij de knoop bewaard: dezelfde uitdrukking (gedeelde knopen)
// is later zonder exact bewijs beslist. De tabel van gedeelde knopen houdt alleen zwakke verwijzingen; daarom
// blijven de laatste knopen hier vast. Valt er een weg, dan volgt alleen weer het gewone (exacte) bewijs.
// Een bewering die het bewezen double-venster tegenspreekt, is een fout in de opbouw.
void bekend_teken(const Ex& e, int s) {
    const Knoop& k = *e.k;
    if (k.op == Knoop::kon) {
        if (k.q.teken() != s) throw std::logic_error("bekend teken klopt niet");
        return;
    }
    venster(k);
    if ((k.lo > 0 && s <= 0) || (k.hi < 0 && s >= 0) || (k.tk != 2 && k.tk != s))
        throw std::logic_error("bekend teken klopt niet");
    k.tk = (signed char)s;
    static thread_local std::vector<std::shared_ptr<const Knoop>> vast;
    if (vast.size() >= 4096) vast.erase(vast.begin(),vast.begin() + 2048);
    vast.push_back(e.k);
}
}
int vgl(const Ex& a, const Ex& b) {
    if (a.k == b.k) return 0;
    const Q *x = a.rationaal(), *y = b.rationaal();
    if (x && y) return vergelijk(*x,*y);
    venster(*a.k); venster(*b.k);
    if (a.k->hi < b.k->lo) return -1;
    if (b.k->hi < a.k->lo) return 1;
    return teken(a - b);
}
// Een double met kleine relatieve fout. De waarde wordt in vaste komma benaderd: een zeer klein tussenresultaat
// (een kleine breuk maal een grote wortel) verliest dan alles bij weinig bits. Daarom verfijnen tot het
// interval relatief smal is (of absoluut verwaarloosbaar, voor een waarde die nul is).
double dbl(const Ex& a) {
    if (const Q* x = a.rationaal()) return x->waarde();
    venster(*a.k);
    const auto smal = [](double l, double h) {
        return std::isfinite(l) && std::isfinite(h) && (h - l <= 1e-13*std::max(std::abs(l),std::abs(h)) || h - l <= 1e-25);
    };
    if (smal(a.k->lo,a.k->hi)) return (a.k->lo + a.k->hi)/2;
    double laatst = std::numeric_limits<double>::quiet_NaN();
    for (std::size_t b = 192; b <= 6144; b *= 2) {
        try {
            const auto& c = waarde(*a.k,b).c[0];
            const Z noemer = Z(1).schuif(b);
            const double l = algebra::rond_af(c.l,noemer), h = algebra::rond_af(c.h,noemer);
            laatst = algebra::rond_af(c.l+c.h,Z(1).schuif(b+1));
            if (smal(l,h)) return laatst;
        } catch (Onbepaald&) {}
    }
    if (std::isfinite(laatst)) return laatst;
    throw std::logic_error("getal niet te benaderen");
}
ah::Reeks benader(const Ex& a, std::size_t bits) { return waarde(*a.k,bits); }
std::size_t exacte_beslissingen() { return n_exact; }

// =========================================================================== stukken
namespace {
Pt operator+(const Pt& a, const Pt& b) { return {a.r+b.r,a.t+b.t}; }
Pt operator-(const Pt& a, const Pt& b) { return {a.r-b.r,a.t-b.t}; }
Pt operator*(const Pt& a, const Ex& k) { return {a.r*k,a.t*k}; }
Pt operator/(const Pt& a, const Ex& k) { return {a.r/k,a.t/k}; }
Pt neg(const Pt& a) { return {-a.r,-a.t}; }
Ex kruis(const Pt& a, const Pt& b) { return a.r*b.t - a.t*b.r; }
Ex inw(const Pt& a, const Pt& b) { return a.r*b.r + a.t*b.t; }
Pt links(const Pt& v) { return {-v.t,v.r}; }
bool zelfde(const Pt& a, const Pt& b) { return a.r.k == b.r.k && a.t.k == b.t.k; }
bool gelijk(const Pt& a, const Pt& b) { return zelfde(a,b) || (!vgl(a.r,b.r) && !vgl(a.t,b.t)); }
int zin(const Stuk& s) { return s.ccw ? 1 : -1; }

Stuk lijn(const Pt& p, const Pt& q, const Pt& v) { Stuk s; s.p = p; s.q = q; s.v = v; return s; }
Stuk lijn(const Pt& p, const Pt& q) { return lijn(p,q,q-p); }
Stuk boog(const Pt& c, const Ex& R, const Pt& p, const Pt& q, bool ccw) {
    Stuk s; s.boog = true; s.c = c; s.R = R; s.p = p; s.q = q; s.ccw = ccw; return s;
}
Stuk omgekeerd(const Stuk& s) {
    Stuk x = s;
    std::swap(x.p,x.q);
    if (s.boog) x.ccw = !s.ccw; else x.v = neg(s.v);
    return x;
}

// Helft van de richting u, gemeten vanaf a in draaizin z: 0 = [0, pi), 1 = [pi, 2 pi).
int helft(const Pt& a, const Pt& u, int z) {
    const int k = z*teken(kruis(a,u));
    if (k > 0) return 0;
    if (k < 0) return 1;
    return teken(inw(a,u)) > 0 ? 0 : 1;
}
// Hoek van u1 tegenover u2, beide gemeten vanaf a in draaizin z.
int vgl_hoek(const Pt& a, const Pt& u1, const Pt& u2, int z) {
    const int h1 = helft(a,u1,z), h2 = helft(a,u2,z);
    if (h1 != h2) return h1 < h2 ? -1 : 1;
    return -z*teken(kruis(u1,u2));
}
// Raaklijn in het begin- en eindpunt (niet genormeerd).
Pt raak_p(const Stuk& s) {
    if (!s.boog) return s.v;
    const Pt u = links(s.p - s.c);
    return s.ccw ? u : neg(u);
}
Pt raak_q(const Stuk& s) {
    if (!s.boog) return s.v;
    const Pt u = links(s.q - s.c);
    return s.ccw ? u : neg(u);
}
// x op de drager van s: ligt x op het gesloten stuk?
bool op_stuk(const Stuk& s, const Pt& x) {
    if (zelfde(x,s.p) || zelfde(x,s.q)) return true;
    if (!s.boog) {
        const Ex k = inw(x - s.p,s.v);
        return teken(k) >= 0 && vgl(k,inw(s.q - s.p,s.v)) <= 0;
    }
    return vgl_hoek(s.p - s.c,x - s.c,s.q - s.c,zin(s)) <= 0;
}
int volgorde(const Stuk& s, const Pt& x, const Pt& y) {
    if (!s.boog) return vgl(inw(x - s.p,s.v),inw(y - s.p,s.v));
    return vgl_hoek(s.p - s.c,x - s.c,y - s.c,zin(s));
}
Pt monster(const Stuk& s, const Pt& a, const Pt& b) {
    if (!s.boog) return {(a.r+b.r)/Ex(2),(a.t+b.t)/Ex(2)};
    const Pt u = a - s.c, w = b - s.c;
    const int z = zin(s), k = z*teken(kruis(u,w));
    Pt m;
    if (k > 0) m = u + w;
    else if (k < 0) m = neg(u + w);
    else m = z > 0 ? links(u) : neg(links(u));
    return s.c + m*(s.R/wortel(inw(m,m)));
}
bool zelfde_drager(const Stuk& a, const Stuk& b) {
    if (a.boog != b.boog) return false;
    if (a.boog) return gelijk(a.c,b.c) && !vgl(a.R,b.R);
    return !teken(kruis(a.v,b.v)) && !teken(kruis(b.p - a.p,a.v));
}

void snij(const Stuk& a, const Stuk& b, std::vector<Pt>& uit) {
    if (!a.boog && !b.boog) {
        const Ex den = kruis(a.v,b.v);
        if (!teken(den)) return;      // evenwijdig; samenvallend gaat elders
        const Ex s = kruis(b.p - a.p,b.v)/den;
        const Pt x = a.p + a.v*s;
        if (op_stuk(a,x) && op_stuk(b,x)) uit.push_back(x);
        return;
    }
    if (a.boog && b.boog) {
        const Pt w = b.c - a.c;
        const Ex dd = inw(w,w);
        if (!teken(dd)) return;
        const Ex al = (a.R*a.R - b.R*b.R + dd)/(Ex(2)*dd);
        const Ex h2 = a.R*a.R/dd - al*al;
        const int sh = teken(h2);
        if (sh < 0) return;
        const Pt m = a.c + w*al;
        std::vector<Pt> k;
        if (!sh) k.push_back(m);
        else {
            const Pt l = links(w)*wortel(h2);
            k.push_back(m + l); k.push_back(m - l);
        }
        for (const auto& x : k) if (op_stuk(a,x) && op_stuk(b,x)) uit.push_back(x);
        return;
    }
    const Stuk& l = a.boog ? b : a;
    const Stuk& c = a.boog ? a : b;
    const Pt f = l.p - c.c;
    const Ex A = inw(l.v,l.v), B = inw(l.v,f), C = inw(f,f) - c.R*c.R;
    const Ex D = B*B - A*C;
    const int sd = teken(D);
    if (sd < 0) return;
    std::vector<Ex> ss;
    if (!sd) ss.push_back(-B/A);
    else {
        const Ex w = wortel(D);
        ss.push_back((-B-w)/A); ss.push_back((-B+w)/A);
    }
    for (const auto& s : ss) {
        const Pt x = l.p + l.v*s;
        if (op_stuk(l,x) && op_stuk(c,x)) uit.push_back(x);
    }
}

// teken(afstand(x, s) - d) voor het gesloten stuk s. 'bekend' is een eindpunt van s waarvan de afstand
// tot x precies d is (niet opnieuw nagaan).
int afstand_teken(const Pt& x, const Stuk& s, const Ex& d, const Pt* bekend) {
    const Ex d2 = d*d;
    auto eind = [&](const Pt& e) { return bekend && zelfde(*bekend,e) ? 0 : vgl(inw(x - e,x - e),d2); };
    // Op de grens tussen twee gevallen geven beide formules dezelfde afstand: valt de voet van x precies in een
    // eindpunt van het lijnstuk, of ligt x op de straal door een eindpunt van de boog, dan is de afstand tot de
    // drager de afstand tot dat eindpunt. geval() mag de gevalskeuze dus overslaan als beide hetzelfde teken geven.
    if (!s.boog) {
        const Pt w = x - s.p;
        const Ex k = inw(w,s.v);
        const auto loodrecht = [&] { const Ex kr = kruis(s.v,w); return vgl(kr*kr,d2*inw(s.v,s.v)); };
        return geval([&] { return teken(k) <= 0; }, [&] { return eind(s.p); }, [&] {
            return geval([&] { return vgl(k,inw(s.q - s.p,s.v)) >= 0; }, [&] { return eind(s.q); }, loodrecht);
        });
    }
    const Pt u = x - s.c;
    const Ex uu = inw(u,u);
    if (!teken(uu)) return vgl(s.R,d);
    const auto radiaal = [&] {
        const Ex b = s.R + d;
        const int s1 = vgl(uu,b*b);
        if (s1 >= 0) return s1;
        const Ex o = s.R - d;
        if (teken(o) <= 0) return -1;
        return vgl(o*o,uu);
    };
    return geval([&] { return vgl_hoek(s.p - s.c,u,s.q - s.c,zin(s)) <= 0; }, radiaal,
                 [&] { return std::min(eind(s.p),eind(s.q)); });
}

// Straal van x in de richting +r: kruist hij het stuk (halfopen regel in t)?
int kruisingen(const Stuk& s, const Pt& x) {
    auto lijnstuk = [&](const Pt& p, const Pt& q) {
        const bool a = teken(p.t - x.t) > 0, b = teken(q.t - x.t) > 0;
        if (a == b) return 0;
        const int n = teken(kruis(q - p,x - p));
        if (!n) throw std::logic_error("monster op een rand");
        return n*(b ? 1 : -1) > 0 ? 1 : 0;
    };
    if (!s.boog) return lijnstuk(s.p,s.q);
    // in stukken die monotoon zijn in t
    std::vector<Pt> knip{s.p};
    std::vector<Pt> uiterst;
    for (int k : {1,-1}) {
        const Pt e{s.c.r,s.c.t + s.R*Ex(k)};
        if (!gelijk(e,s.p) && !gelijk(e,s.q) && op_stuk(s,e)) uiterst.push_back(e);
    }
    if (uiterst.size() == 2 && volgorde(s,uiterst[1],uiterst[0]) < 0) std::swap(uiterst[0],uiterst[1]);
    for (auto& e : uiterst) knip.push_back(e);
    knip.push_back(s.q);
    int n = 0;
    for (std::size_t i = 0; i+1 < knip.size(); ++i) {
        const Pt &a = knip[i], &b = knip[i+1];
        const bool ba = teken(a.t - x.t) > 0, bb = teken(b.t - x.t) > 0;
        if (ba == bb) continue;
        int kant = teken(a.r - s.c.r);
        if (!kant) kant = teken(b.r - s.c.r);
        if (!kant) kant = (teken(a.t - b.t) > 0) == s.ccw ? -1 : 1;
        const Ex D = s.R*s.R - (x.t - s.c.t)*(x.t - s.c.t);
        const Ex w = x.r - s.c.r;
        bool rechts;
        if (kant > 0) rechts = teken(w) < 0 || vgl(D,w*w) > 0;
        else rechts = teken(w) < 0 && vgl(D,w*w) < 0;
        if (rechts) ++n;
    }
    return n;
}
bool binnen(const Gebied& g, const Pt& x) {
    int n = 0;
    for (const auto& c : g) for (const auto& s : c) n += kruisingen(s,x);
    return n % 2;
}

// =========================================================================== samenstellen
struct Pred {
    enum Soort { gebied, afstand, rechts } soort = gebied;
    Gebied g;
    std::vector<Stuk> opw;
    Ex d;
};
struct Kand {
    Stuk s;
    int pred = 0;
    std::vector<int> eigen;        // opwekkers waarvan dit stuk de niveaulijn is
    std::vector<int> overslaan;    // kandidaten met een bekend raakpunt in een gedeeld eindpunt
    bool sector = false;           // cirkel rond een hoekpunt: eigenaars nagaan
    Pt mid;
};
struct Kader { double r0, r1, t0, t1; };
Kader kader(const Stuk& s) {
    auto v = [](const Ex& e) { return dbl(e); };
    if (s.boog) {
        const double r = v(s.R), cr = v(s.c.r), ct = v(s.c.t);
        return {cr-r,cr+r,ct-r,ct+r};
    }
    const double a = v(s.p.r), b = v(s.q.r), c = v(s.p.t), e = v(s.q.t);
    return {std::min(a,b),std::max(a,b),std::min(c,e),std::max(c,e)};
}

using Vorm = std::function<bool(const std::vector<bool>&)>;

Gebied samenstellen(const std::vector<Pred>& preds, std::vector<Kand> kand, const Vorm& f) {
    // de as als kandidaat van elk rechts-predicaat
    double tmin = 0, tmax = 0, schaal = 1;
    bool eerste = true;
    for (const auto& k : kand) {
        const Kader b = kader(k.s);
        if (eerste) { tmin = b.t0; tmax = b.t1; eerste = false; }
        tmin = std::min(tmin,b.t0); tmax = std::max(tmax,b.t1);
        schaal = std::max({schaal,std::abs(b.r0),std::abs(b.r1),std::abs(b.t0),std::abs(b.t1)});
    }
    for (int i = 0; i < int(preds.size()); ++i)
        if (preds[i].soort == Pred::rechts) {
            Kand k;
            k.s = lijn({Ex(),Ex((long long)std::ceil(tmax)+1)},{Ex(),Ex((long long)std::floor(tmin)-1)},{Ex(),Ex(-1)});
            k.pred = i;
            kand.push_back(k);
        }
    const double tol = 1e-9*schaal;
    const int n = int(kand.size());

    // dragers
    std::vector<int> drager(n);
    std::vector<int> drager_rep;
    for (int i = 0; i < n; ++i) {
        drager[i] = -1;
        for (int j : drager_rep) {
            const Stuk &a = kand[i].s, &b = kand[j].s;
            if (a.boog != b.boog) continue;
            if (a.boog) {
                if (std::abs(dbl(a.R)-dbl(b.R)) > tol || std::abs(dbl(a.c.r)-dbl(b.c.r)) > tol ||
                    std::abs(dbl(a.c.t)-dbl(b.c.t)) > tol) continue;
            }
            if (zelfde_drager(a,b)) { drager[i] = drager[j]; break; }
        }
        if (drager[i] < 0) { drager[i] = int(drager_rep.size()); drager_rep.push_back(i); }
    }
    // hoekpunten
    struct HP { Pt x; double r, t; };
    std::vector<HP> hp;
    auto hoekpunt = [&](const Pt& x) {
        for (int i = 0; i < int(hp.size()); ++i) if (zelfde(hp[i].x,x)) return i;
        const double r = dbl(x.r), t = dbl(x.t);
        for (int i = 0; i < int(hp.size()); ++i) {
            if (std::abs(hp[i].r - r) > tol || std::abs(hp[i].t - t) > tol) continue;
            if (gelijk(hp[i].x,x)) return i;
        }
        hp.push_back({x,r,t});
        return int(hp.size())-1;
    };
    std::vector<std::vector<int>> op(n);
    std::vector<Kader> kd(n);
    for (int i = 0; i < n; ++i) {
        kd[i] = kader(kand[i].s);
        op[i].push_back(hoekpunt(kand[i].s.p));
        op[i].push_back(hoekpunt(kand[i].s.q));
    }
    for (int i = 0; i < n; ++i)
        for (int j = i+1; j < n; ++j) {
            const Kand &a = kand[i], &b = kand[j];
            if (kd[i].r1 < kd[j].r0 - tol || kd[j].r1 < kd[i].r0 - tol ||
                kd[i].t1 < kd[j].t0 - tol || kd[j].t1 < kd[i].t0 - tol) continue;
            if (a.pred == b.pred && preds[a.pred].soort != Pred::afstand) continue;
            if (std::find(a.overslaan.begin(),a.overslaan.end(),j) != a.overslaan.end() ||
                std::find(b.overslaan.begin(),b.overslaan.end(),i) != b.overslaan.end()) continue;
            if (drager[i] == drager[j]) {
                for (const Pt* x : {&b.s.p,&b.s.q}) if (op_stuk(a.s,*x)) op[i].push_back(hoekpunt(*x));
                for (const Pt* x : {&a.s.p,&a.s.q}) if (op_stuk(b.s,*x)) op[j].push_back(hoekpunt(*x));
                continue;
            }
            std::vector<Pt> x;
            snij(a.s,b.s,x);
            for (const auto& p : x) {
                const int h = hoekpunt(p);
                op[i].push_back(h); op[j].push_back(h);
            }
        }
    // deelstukken
    struct Deel { int kand, a, b; Pt mon; };
    std::vector<Deel> delen;
    for (int i = 0; i < n; ++i) {
        auto& v = op[i];
        const Stuk& s = kand[i].s;
        // De eigen eindpunten zijn de uitersten van het stuk, en voor de rest rekenen we met hun eigen
        // uitdrukkingen s.p en s.q: de vertegenwoordiger van het hoekpunt kan een andere uitdrukking van
        // hetzelfde punt zijn, en dan vraagt elke vergelijking een exact bewijs van een gelijkheid.
        const int ip = v[0], iq = v[1];
        const auto pt = [&](int h) -> const Pt& { return h == ip ? s.p : h == iq ? s.q : hp[h].x; };
        std::stable_sort(v.begin(),v.end());
        v.erase(std::unique(v.begin(),v.end()),v.end());
        std::stable_sort(v.begin(),v.end(),[&](int a, int b) {
            if (a == b) return false;
            if (ip != iq) {
                if (a == ip || b == iq) return true;
                if (b == ip || a == iq) return false;
            }
            return volgorde(s,pt(a),pt(b)) < 0;
        });
        for (std::size_t k = 0; k+1 < v.size(); ++k)
            delen.push_back({i,v[k],v[k+1],monster(s,pt(v[k]),pt(v[k+1]))});
    }
    // groepen van samenvallende deelstukken
    std::map<std::tuple<int,int,int>,std::vector<std::vector<int>>> groepen;
    for (int i = 0; i < int(delen.size()); ++i) {
        const auto& d = delen[i];
        auto& lijst = groepen[{drager[d.kand],std::min(d.a,d.b),std::max(d.a,d.b)}];
        bool geplaatst = false;
        for (auto& g : lijst) {
            const Deel& r = delen[g[0]];
            const Stuk& rs = kand[r.kand].s;
            if (rs.boog) {
                Stuk x = boog(rs.c,rs.R,hp[r.a].x,hp[r.b].x,rs.ccw);
                if (!op_stuk(x,d.mon)) continue;
            }
            g.push_back(i); geplaatst = true; break;
        }
        if (!geplaatst) lijst.push_back({i});
    }
    // klasseren
    struct Rand { Stuk s; int a, b, drager; };
    std::vector<Rand> randen;
    std::vector<bool> L(preds.size()), R(preds.size());
    for (const auto& [sleutel,lijst] : groepen)
        for (const auto& g : lijst) {
            const Deel& r = delen[g[0]];
            for (int p = 0; p < int(preds.size()); ++p) {
                std::vector<int> leden;
                for (int i : g) if (kand[delen[i].kand].pred == p) leden.push_back(i);
                if (leden.empty()) {
                    bool m = false;
                    const Pred& P = preds[p];
                    if (P.soort == Pred::gebied) m = binnen(P.g,r.mon);
                    else if (P.soort == Pred::rechts) m = teken(r.mon.r) >= 0;
                    else for (const auto& o : P.opw) if (afstand_teken(r.mon,o,P.d,nullptr) <= 0) { m = true; break; }
                    L[p] = R[p] = m;
                    continue;
                }
                bool binnenin = false;
                if (preds[p].soort == Pred::afstand) {
                    const Pred& P = preds[p];
                    std::vector<int> eigen;
                    for (int i : leden) {
                        const Kand& k = kand[delen[i].kand];
                        for (int e : k.eigen) {
                            eigen.push_back(e);
                            if (k.sector && !binnenin && afstand_teken(r.mon,P.opw[e],P.d,&k.mid) < 0) binnenin = true;
                        }
                    }
                    for (int e = 0; e < int(P.opw.size()) && !binnenin; ++e)
                        if (std::find(eigen.begin(),eigen.end(),e) == eigen.end() &&
                            afstand_teken(r.mon,P.opw[e],P.d,nullptr) < 0) binnenin = true;
                }
                if (binnenin) { L[p] = R[p] = true; continue; }
                bool plus = false, min = false;
                for (int i : leden) (delen[i].a == r.a ? plus : min) = true;
                if (plus && min) { L[p] = R[p] = true; continue; }
                L[p] = plus; R[p] = min;
            }
            const bool l = f(L), rr = f(R);
            if (l == rr) continue;
            const Stuk& ks = kand[r.kand].s;
            Stuk s;
            if (ks.boog) s = boog(ks.c,ks.R,hp[r.a].x,hp[r.b].x,ks.ccw);
            else s = lijn(hp[r.a].x,hp[r.b].x,ks.v);
            if (l) randen.push_back({s,r.a,r.b,drager[r.kand]});
            else randen.push_back({omgekeerd(s),r.b,r.a,drager[r.kand]});
        }
    // ketenen
    Gebied uit;
    std::vector<bool> gebruikt(randen.size());
    for (std::size_t s0 = 0; s0 < randen.size(); ++s0) {
        if (gebruikt[s0]) continue;
        std::vector<int> c;
        int k = int(s0);
        for (;;) {
            gebruikt[k] = true;
            c.push_back(k);
            const int e = randen[k].b;
            std::vector<int> verder;
            for (int j = 0; j < int(randen.size()); ++j)
                if (randen[j].a == e && (j == int(s0) || !gebruikt[j])) verder.push_back(j);
            if (verder.empty()) throw std::runtime_error("open rand");
            int volgende = verder[0];
            if (verder.size() > 1) {
                const Pt terug = neg(raak_q(randen[k].s));
                for (std::size_t j = 1; j < verder.size(); ++j) {
                    const int h = vgl_hoek(terug,raak_p(randen[verder[j]].s),raak_p(randen[volgende].s),-1);
                    if (!h) throw std::runtime_error("raakpunt in de rand");
                    if (h < 0) volgende = verder[j];
                }
            }
            if (volgende == int(s0)) break;
            k = volgende;
        }
        // samenvoegen op dezelfde drager
        std::vector<Rand> z;
        for (int i : c) {
            const Rand& x = randen[i];
            if (!z.empty() && z.back().drager == x.drager && z.back().a != x.b &&
                (!x.s.boog || z.back().s.ccw == x.s.ccw)) {
                z.back().s.q = x.s.q; z.back().b = x.b;
            } else z.push_back(x);
        }
        while (z.size() > 1 && z.back().drager == z.front().drager && z.back().a != z.front().b &&
               (!z.front().s.boog || z.back().s.ccw == z.front().s.ccw) && !(z.size() == 2 && z.front().s.boog)) {
            z.back().s.q = z.front().s.q; z.back().b = z.front().b;
            z.erase(z.begin());
        }
        Cyclus cy;
        for (auto& x : z) cy.push_back(x.s);
        uit.push_back(std::move(cy));
    }
    return uit;
}

// =========================================================================== bouwstenen
// Eenheidsnormaal links van s in zijn begin- en eindpunt.
std::pair<Pt,Pt> normalen(const Stuk& s) {
    if (!s.boog) {
        const Pt n = links(s.v)/wortel(inw(s.v,s.v));
        return {n,n};
    }
    const Pt a = (s.p - s.c)/s.R, b = (s.q - s.c)/s.R;
    return s.ccw ? std::pair<Pt,Pt>{neg(a),neg(b)} : std::pair<Pt,Pt>{a,b};
}
struct Keten { std::vector<int> stukken; bool dicht = false, open_begin = false, open_eind = false; };

// Niveaulijnen van de afstand d tot de opwekkers aan zijde z (+1 links, -1 rechts), elk georiënteerd met
// de opwekker links.
void niveaulijnen(const Pred& P, const std::vector<Keten>& ketens, int z, int pred, std::vector<Kand>& kand) {
    const auto& opw = P.opw;
    const Ex& d = P.d;
    const Ex zd = Ex(z)*d;
    const int m = int(opw.size());
    std::vector<Pt> offp(m), offq(m), np(m), nq(m);
    std::vector<int> off(m,-1);
    for (int g = 0; g < m; ++g) {
        std::tie(np[g],nq[g]) = normalen(opw[g]);
        offp[g] = opw[g].p + np[g]*zd;
        offq[g] = opw[g].q + nq[g]*zd;
    }
    // Een boog die met de verschuiving tot zijn middelpunt krimpt (R = d naar het midden toe): de verschoven
    // buren komen exact in dat middelpunt samen. Geef ze dat punt zelf, zodat de gelijkheid niet bewezen
    // hoeft te worden (de uitdrukkingen verschillen, met geneste wortels).
    std::vector<char> ontaard(m,0);
    for (int g = 0; g < m; ++g) {
        const Stuk& e = opw[g];
        if (e.boog && ((z == 1) == e.ccw) && !teken(e.R - d)) ontaard[g] = 1;
    }
    // hoeken: bolle hoek aan zijde z = sector; gladde overgang = hetzelfde verschoven punt
    struct Hoek { int e1, e2; bool sector; };
    std::vector<Hoek> hoeken;
    for (const auto& kt : ketens) {
        const auto& s = kt.stukken;
        const int ns = int(s.size());
        for (int i = 0; i + (kt.dicht ? 0 : 1) < ns; ++i) {
            const int e1 = s[i], e2 = s[(i+1) % ns];
            const Pt t1 = raak_q(opw[e1]), t2 = raak_p(opw[e2]);
            const int kk = teken(kruis(t1,t2)), ip = teken(inw(t1,t2));
            if (z*kk < 0 || (!kk && ip < 0)) hoeken.push_back({e1,e2,true});
            else if (!kk && ip > 0) {
                if (ontaard[e2]) offq[e1] = offp[e2] = opw[e2].c;
                else if (ontaard[e1]) offp[e2] = opw[e1].c;
                else offp[e2] = offq[e1];
                hoeken.push_back({e1,e2,false});
            }
        }
    }
    for (int g = 0; g < m; ++g) {
        const Stuk& e = opw[g];
        Kand k;
        k.pred = pred; k.eigen = {g};
        if (!e.boog) {
            k.s = lijn(offp[g],offq[g],e.v);
            if (z > 0) k.s = omgekeerd(k.s);
        } else {
            const bool naar_midden = (z == 1) == e.ccw;
            const Ex R = naar_midden ? e.R - d : e.R + d;
            if (naar_midden && teken(R) <= 0) continue;
            k.s = boog(e.c,R,offp[g],offq[g],e.ccw);
            if (e.ccw == naar_midden) k.s = omgekeerd(k.s);
        }
        off[g] = int(kand.size());
        kand.push_back(k);
    }
    auto sector = [&](const Pt& v, const Pt& n1, const Pt& n2, std::vector<int> eigen) {
        Kand k;
        k.pred = pred; k.eigen = eigen; k.sector = true; k.mid = v;
        k.s = z < 0 ? boog(v,d,n1,n2,true) : boog(v,d,n2,n1,true);
        const int i = int(kand.size());
        for (int g : eigen) if (off[g] >= 0) { k.overslaan.push_back(off[g]); kand[off[g]].overslaan.push_back(i); }
        kand.push_back(k);
    };
    for (const auto& h : hoeken) {
        if (h.sector) sector(opw[h.e1].q,offq[h.e1],offp[h.e2],{h.e1,h.e2});
        else if (off[h.e1] >= 0 && off[h.e2] >= 0) {
            kand[off[h.e1]].overslaan.push_back(off[h.e2]);
            kand[off[h.e2]].overslaan.push_back(off[h.e1]);
        }
    }
    for (const auto& kt : ketens) {
        const auto& s = kt.stukken;
        const int ns = int(s.size());
        for (int i = 0; i < ns; ++i) {
            if (!ontaard[s[i]] || (!kt.dicht && (i == 0 || i == ns - 1))) continue;
            const int a = s[(i + ns - 1) % ns], b = s[(i + 1) % ns];
            if (opw[a].boog || opw[b].boog || off[a] < 0 || off[b] < 0) continue;
            kand[off[a]].overslaan.push_back(off[b]);
            kand[off[b]].overslaan.push_back(off[a]);
        }
    }
    for (const auto& kt : ketens) {
        const auto& s = kt.stukken;
        if (!kt.dicht) {
            const int a = s.front(), b = s.back();
            sector(opw[a].p,opw[a].p - np[a]*zd,offp[a],{a});
            sector(opw[b].q,offq[b],opw[b].q - nq[b]*zd,{b});
        }
    }
}

// Een vlak dat aan een opening grenst, loopt door tot voorbij de opening: een lijn over de lengte L
// (in eenheden van de grootste component van v), een boog met middelpunt op de as tot aan de as.
Stuk verleng(const Stuk& s, bool begin, double L) {
    if (!s.boog) {
        const double m = std::max(std::abs(dbl(s.v.r)),std::abs(dbl(s.v.t)));
        const Ex f((long long)std::ceil(L/m) + 1);
        Stuk x = s;
        if (begin) x.p = s.p - s.v*f; else x.q = s.q + s.v*f;
        return x;
    }
    const Q* cr = s.c.r.rationaal();
    if (!cr || cr->teken()) throw std::runtime_error("opening naast een boog buiten de as");
    const bool boven = begin != s.ccw;
    const Pt a{Ex(),s.c.t + (boven ? s.R : -s.R)};
    Stuk x = s;
    if (begin) { if (!gelijk(s.p,a)) x.p = a; }
    else if (!gelijk(s.q,a)) x.q = a;
    return x;
}

// Ketens van de stukken die meedoen (niet op de as en niet uitgesloten), in de volgorde van de cycli.
std::vector<Keten> ketens(const Gebied& M, const Keuze& mee, std::vector<Stuk>& opw) {
    std::vector<Keten> uit;
    for (std::size_t c = 0; c < M.size(); ++c) {
        const auto& cy = M[c];
        const int n = int(cy.size());
        int start = -1;
        for (int i = 0; i < n; ++i) if (!mee[c][i]) { start = i; break; }
        if (start < 0) {
            Keten k; k.dicht = true;
            for (int i = 0; i < n; ++i) { k.stukken.push_back(int(opw.size())); opw.push_back(cy[i]); }
            uit.push_back(k);
            continue;
        }
        Keten k;
        int vorige = start;
        for (int j = 1; j <= n; ++j) {
            const int i = (start + j) % n;
            if (mee[c][i]) {
                if (k.stukken.empty()) k.open_begin = !op_as(cy[vorige]);
                k.stukken.push_back(int(opw.size())); opw.push_back(cy[i]);
            } else {
                if (!k.stukken.empty()) { k.open_eind = !op_as(cy[i]); uit.push_back(k); k = Keten(); }
                vorige = i;
            }
        }
        if (!k.stukken.empty()) uit.push_back(k);
    }
    return uit;
}
Keuze niet_as(const Gebied& M) {
    Keuze k(M.size());
    for (std::size_t c = 0; c < M.size(); ++c)
        for (const auto& s : M[c]) k[c].push_back(!op_as(s));
    return k;
}
void voeg_gebied_toe(const Gebied& g, int pred, std::vector<Kand>& kand) {
    for (const auto& c : g) for (const auto& s : c) { Kand k; k.s = s; k.pred = pred; kand.push_back(k); }
}
// Bij groeien en krimpen ligt elk randpunt van M strikt binnen de afstandszone (afstand 0 < d): de rand
// van M wordt nooit rand van het resultaat en zijn snijpunten met de niveaulijnen veranderen niets aan
// de klassering. Alleen de asstukken blijven, als eigenaar van M langs de as.
void voeg_as_toe(const Gebied& g, int pred, std::vector<Kand>& kand) {
    for (const auto& c : g) for (const auto& s : c) if (op_as(s)) { Kand k; k.s = s; k.pred = pred; kand.push_back(k); }
}
Gebied cirkelschijf(const Pt& c, const Ex& R) {
    const Pt o{c.r,c.t - R}, b{c.r,c.t + R};
    return {{boog(c,R,o,b,true),boog(c,R,b,o,true)}};
}
// Ringsector tussen de stralen R0 < R1, van richting a tegen de klok in naar richting b (eenheden).
Cyclus ringsector(const Pt& c, const Ex& R0, const Ex& R1, const Pt& a, const Pt& b) {
    const Pt a1 = c + a*R1, b1 = c + b*R1;
    if (!teken(R0)) return {boog(c,R1,a1,b1,true),lijn(b1,c),lijn(c,a1)};
    const Pt a0 = c + a*R0, b0 = c + b*R0;
    return {boog(c,R1,a1,b1,true),lijn(b1,b0),boog(c,R0,b0,a0,false),lijn(a0,a1)};
}
} // namespace

// =========================================================================== bewerkingen
bool op_as(const Stuk& s) {
    if (s.boog) return false;
    const Q *a = s.p.r.rationaal(), *b = s.q.r.rationaal();
    return a && b && !a->teken() && !b->teken();
}

Gebied normaal(const Gebied& g) {
    Gebied uit;
    for (const auto& c0 : g) {
        Cyclus c;
        for (const auto& s : c0) {
            if (!c.empty() && c.back().boog == s.boog && zelfde_drager(c.back(),s) &&
                (!s.boog || (c.back().ccw == s.ccw && !gelijk(c.back().p,s.q)))) {
                c.back().q = s.q;
                continue;
            }
            c.push_back(s);
        }
        while (c.size() > 2 && c.back().boog == c.front().boog && zelfde_drager(c.back(),c.front()) &&
               (!c.front().boog || (c.back().ccw == c.front().ccw && !gelijk(c.back().p,c.front().q)))) {
            c.front().p = c.back().p;
            c.pop_back();
        }
        for (std::size_t i = 0; i < c.size(); ++i) c[(i+1) % c.size()].p = c[i].q;
        for (auto& s : c) if (!s.boog && op_as(s)) s.v = {Ex(),Ex(teken(s.q.t - s.p.t))};
        uit.push_back(std::move(c));
    }
    return uit;
}

Gebied voor_meting(const Gebied& g) {
    Gebied uit;
    for (const auto& c : g) {
        Cyclus n;
        for (const auto& s : c) {
            const Q* cr = s.c.r.rationaal();
            if (!s.boog || (cr && !cr->teken())) { n.push_back(s); continue; }
            std::vector<Pt> k;
            for (auto [dr,dt] : {std::pair<int,int>{1,0},{0,1},{-1,0},{0,-1}}) {
                const Pt e{s.c.r + s.R*Ex(dr),s.c.t + s.R*Ex(dt)};
                if (!gelijk(e,s.p) && !gelijk(e,s.q) && op_stuk(s,e)) k.push_back(e);
            }
            std::stable_sort(k.begin(),k.end(),[&](const Pt& a, const Pt& b) { return volgorde(s,a,b) < 0; });
            Pt p = s.p;
            for (const auto& e : k) { n.push_back(boog(s.c,s.R,p,e,s.ccw)); p = e; }
            n.push_back(boog(s.c,s.R,p,s.q,s.ccw));
        }
        uit.push_back(std::move(n));
    }
    return uit;
}

Gebied groei(const Gebied& M0, const Ex& d) {
    const Gebied M = normaal(M0);
    std::vector<Pred> P(3);
    P[0].g = M;
    P[1].soort = Pred::afstand; P[1].d = d;
    P[2].soort = Pred::rechts;
    const auto kt = ketens(M,niet_as(M),P[1].opw);
    std::vector<Kand> kand;
    voeg_as_toe(M,0,kand);
    niveaulijnen(P[1],kt,-1,1,kand);
    return samenstellen(P,kand,[](const std::vector<bool>& b) { return (b[0] || b[1]) && b[2]; });
}

Gebied krimp(const Gebied& M0, const Ex& d) {
    const Gebied M = normaal(M0);
    std::vector<Pred> P(3);
    P[0].g = M;
    P[1].soort = Pred::afstand; P[1].d = d;
    P[2].soort = Pred::rechts;
    const auto kt = ketens(M,niet_as(M),P[1].opw);
    std::vector<Kand> kand;
    voeg_as_toe(M,0,kand);
    niveaulijnen(P[1],kt,1,1,kand);
    return samenstellen(P,kand,[](const std::vector<bool>& b) { return b[0] && !b[1] && b[2]; });
}

Gebied schil(const Gebied& M0, const Keuze& open, const Ex& t, bool buiten) {
    const Gebied M = normaal(M0);
    if (M.size() != M0.size()) throw std::logic_error("schil: cycli veranderd");
    Keuze mee = niet_as(M);
    for (std::size_t c = 0; c < M.size(); ++c) {
        if (M[c].size() != M0[c].size()) throw std::runtime_error("schil: vlak in stukken");
        for (std::size_t i = 0; i < M[c].size(); ++i) if (open[c][i]) mee[c][i] = false;
    }
    std::vector<Pred> P(3);
    P[0].g = M;
    P[1].soort = Pred::afstand; P[1].d = t;
    P[2].soort = Pred::rechts;
    const auto kt = ketens(M,mee,P[1].opw);
    // de verschoven vlakken lopen door tot aan het oppervlak van een opening
    double L = 1;
    for (const auto& cy : M) for (const auto& y : cy) for (const Ex* e : {&y.p.r,&y.p.t,&y.q.r,&y.q.t})
        L = std::max(L,std::abs(dbl(*e)));
    L = 4*(L + dbl(t)) + 4;
    for (const auto& k : kt) {
        if (k.open_begin) P[1].opw[k.stukken.front()] = verleng(P[1].opw[k.stukken.front()],true,L);
        if (k.open_eind) P[1].opw[k.stukken.back()] = verleng(P[1].opw[k.stukken.back()],false,L);
    }
    std::vector<Kand> kand;
    voeg_gebied_toe(M,0,kand);
    niveaulijnen(P[1],kt,buiten ? -1 : 1,1,kand);
    if (!buiten)
        return samenstellen(P,kand,[](const std::vector<bool>& b) { return b[0] && b[1] && b[2]; });
    // buiten: begrensd door de verlengde oppervlakken van de openingen
    for (std::size_t c = 0; c < M.size(); ++c)
        for (std::size_t i = 0; i < M[c].size(); ++i) {
            if (!open[c][i]) continue;
            const Stuk& s = M[c][i];
            Pred x;
            if (s.boog) {
                if (!s.ccw) throw std::runtime_error("schil naar buiten met een holle opening");
                x.g = cirkelschijf(s.c,s.R);
            } else {
                // halfvlak links van de lijn, begrensd door een ruime rechthoek
                double m = 1;
                for (const auto& cy : M) for (const auto& y : cy) for (const Ex* e : {&y.p.r,&y.p.t,&y.q.r,&y.q.t})
                    m = std::max(m,std::abs(dbl(*e)));
                const Ex lengte((long long)(4*(m + dbl(t))) + 4);
                const Pt u = s.v/wortel(inw(s.v,s.v));
                const Pt a = s.p - u*lengte, b = s.p + u*lengte, n = links(u)*lengte;
                x.g = {{lijn(a,b,s.v),lijn(b,b+n),lijn(b+n,a+n,neg(s.v)),lijn(a+n,a)}};
            }
            const int pi = int(P.size());
            voeg_gebied_toe(x.g,pi,kand);
            P.push_back(std::move(x));
        }
    const int np = int(P.size());
    return samenstellen(P,kand,[np](const std::vector<bool>& b) {
        if (b[0] || !b[1] || !b[2]) return false;
        for (int i = 3; i < np; ++i) if (!b[i]) return false;
        return true;
    });
}

Gebied verdik(const Gebied& M0, const Keuze& gekozen, const Ex& t, int zijde) {
    const Gebied M = normaal(M0);
    Keuze mee = niet_as(M);
    for (std::size_t c = 0; c < M.size(); ++c) {
        if (M[c].size() != M0[c].size()) throw std::runtime_error("verdik: vlak in stukken");
        for (std::size_t i = 0; i < M[c].size(); ++i) mee[c][i] = mee[c][i] && gekozen[c][i];
    }
    std::vector<Stuk> opw;
    const auto kt = ketens(M,mee,opw);
    std::vector<Pred> P(1);
    P[0].soort = Pred::rechts;
    std::vector<Kand> kand;
    auto prim = [&](Cyclus c) {
        Pred x; x.g = {std::move(c)};
        voeg_gebied_toe(x.g,int(P.size()),kand);
        P.push_back(std::move(x));
    };
    std::vector<int> zijden;
    if (zijde) zijden.push_back(zijde); else zijden = {-1,1};
    for (int z : zijden) {
        const Ex zt = Ex(z)*t;
        std::vector<Pt> np(opw.size()), nq(opw.size());
        for (std::size_t g = 0; g < opw.size(); ++g) {
            const Stuk& e = opw[g];
            std::tie(np[g],nq[g]) = normalen(e);
            if (!e.boog) {
                const Pt o = np[g]*zt;
                if (z > 0) prim({lijn(e.p,e.q,e.v),lijn(e.q,e.q+o),lijn(e.q+o,e.p+o,neg(e.v)),lijn(e.p+o,e.p)});
                else prim({lijn(e.p,e.p+o),lijn(e.p+o,e.q+o,e.v),lijn(e.q+o,e.q),lijn(e.q,e.p,neg(e.v))});
                continue;
            }
            const Pt a0 = (e.p - e.c)/e.R, b0 = (e.q - e.c)/e.R;
            const Pt a = e.ccw ? a0 : b0, b = e.ccw ? b0 : a0;
            const bool naar_midden = (z == 1) == e.ccw;
            if (!naar_midden) { prim(ringsector(e.c,e.R,e.R + t,a,b)); continue; }
            const Ex R0 = e.R - t;
            const int s = teken(R0);
            if (s > 0) prim(ringsector(e.c,R0,e.R,a,b));
            else {
                prim(ringsector(e.c,Ex(),e.R,a,b));
                if (s < 0) prim(ringsector(e.c,Ex(),t - e.R,neg(a),neg(b)));
            }
        }
        for (const auto& k : kt) {
            const int ns = int(k.stukken.size());
            for (int i = 0; i + (k.dicht ? 0 : 1) < ns; ++i) {
                const int e1 = k.stukken[i], e2 = k.stukken[(i+1) % ns];
                const Pt t1 = raak_q(opw[e1]), t2 = raak_p(opw[e2]);
                const int kk = teken(kruis(t1,t2));
                if (z*kk < 0 || (!kk && teken(inw(t1,t2)) < 0)) {
                    const Pt n1 = nq[e1]*Ex(z), n2 = np[e2]*Ex(z);
                    prim(z < 0 ? ringsector(opw[e1].q,Ex(),t,n1,n2) : ringsector(opw[e1].q,Ex(),t,n2,n1));
                }
            }
        }
    }
    const int np = int(P.size());
    return samenstellen(P,kand,[np](const std::vector<bool>& b) {
        if (!b[0]) return false;
        for (int i = 1; i < np; ++i) if (b[i]) return true;
        return false;
    });
}

// =========================================================================== basisvormen
Gebied cilinder(const Ex& t0, const Ex& t1, const Ex& r) { return kegelstomp(t0,t1,r,r); }
Gebied kegelstomp(const Ex& t0, const Ex& t1, const Ex& r0, const Ex& r1) {
    const Pt a{Ex(),t0}, b{r0,t0}, c{r1,t1}, d{Ex(),t1};
    Cyclus cy{lijn(d,a,{Ex(),Ex(-1)})};
    if (teken(r0)) cy.push_back(lijn(a,b,{Ex(1),Ex()}));
    cy.push_back(lijn(teken(r0) ? b : a,teken(r1) ? c : d));
    if (teken(r1)) cy.push_back(lijn(c,d,{Ex(-1),Ex()}));
    return {cy};
}
Gebied bolschijf(const Ex& c, const Ex& R) {
    const Pt o{Ex(),c - R}, b{Ex(),c + R};
    return {{lijn(b,o,{Ex(),Ex(-1)}),boog({Ex(),c},R,o,b,true)}};
}
Gebied cirkelgebied(const Pt& c, const Ex& R) { return cirkelschijf(c,R); }
Gebied veelhoek(std::vector<Pt> v) {
    Ex opp;
    for (std::size_t i = 0; i < v.size(); ++i) opp = opp + kruis(v[i],v[(i+1) % v.size()]);
    if (!teken(opp)) throw std::runtime_error("ontaard profiel");
    if (teken(opp) < 0) std::reverse(v.begin(),v.end());
    Cyclus cy;
    for (std::size_t i = 0; i < v.size(); ++i) {
        Stuk s = lijn(v[i],v[(i+1) % v.size()]);
        if (op_as(s)) s.v = {Ex(),Ex(teken(s.q.t - s.p.t))};
        cy.push_back(s);
    }
    return {cy};
}
Gebied plak(const Ex& t0, const Ex& t1, const Ex& b) {
    const Pt a{Ex(),t0}, c{b,t0}, d{b,t1}, e{Ex(),t1};
    return {{lijn(e,a,{Ex(),Ex(-1)}),lijn(a,c,{Ex(1),Ex()}),lijn(c,d,{Ex(),Ex(1)}),lijn(d,e,{Ex(-1),Ex()})}};
}
Gebied csg(const std::vector<Gebied>& vormen, const std::vector<int>& bew) {
    std::vector<Pred> P(vormen.size()+1);
    std::vector<Kand> kand;
    for (std::size_t i = 0; i < vormen.size(); ++i) {
        P[i].g = vormen[i];
        voeg_gebied_toe(vormen[i],int(i),kand);
    }
    P.back().soort = Pred::rechts;
    const std::size_t n = vormen.size();
    return normaal(samenstellen(P,kand,[n,&bew](const std::vector<bool>& b) {
        bool x = false;
        for (std::size_t i = 0; i < n; ++i)
            switch (bew[i]) {
            case 0: x = b[i]; break;
            case 1: x = x || b[i]; break;
            case 2: x = x && !b[i]; break;
            case 3: x = x && b[i]; break;
            }
        return x && b[n];
    }));
}

// =========================================================================== afronden
namespace {
// De drager van e, op afstand rho naar zijde z verschoven, als lang stuk of volle cirkel.
std::vector<Stuk> verschoven_drager(const Stuk& e, int z, const Ex& rho, double L) {
    if (!e.boog) {
        const Pt n = links(e.v)/wortel(inw(e.v,e.v));
        const Pt p = e.p + n*(Ex(z)*rho);
        const double m = std::max(std::abs(dbl(e.v.r)),std::abs(dbl(e.v.t)));
        const Ex f((long long)std::ceil(L/m) + 1);
        return {lijn(p - e.v*f,p + e.v*f,e.v)};
    }
    const Ex R = e.R - Ex(z*(e.ccw ? 1 : -1))*rho;
    if (teken(R) <= 0) return {};
    const Pt o{e.c.r,e.c.t - R}, b{e.c.r,e.c.t + R};
    return {boog(e.c,R,o,b,true),boog(e.c,R,b,o,true)};
}
Pt voetpunt(const Stuk& e, const Pt& C, int z, const Ex& rho) {
    if (!e.boog) {
        const Pt n = links(e.v)/wortel(inw(e.v,e.v));
        return C - n*(Ex(z)*rho);
    }
    const Ex R = e.R - Ex(z*(e.ccw ? 1 : -1))*rho;
    return e.c + (C - e.c)*(e.R/R);
}
} // namespace

Gebied afronden(const Gebied& M0, const std::vector<std::pair<double,double>>& hoeken, const Ex& rho, double tol) {
    Gebied M = normaal(M0);
    double L = 1;
    for (const auto& cy : M) for (const auto& y : cy) for (const Ex* e : {&y.p.r,&y.p.t,&y.q.r,&y.q.t})
        L = std::max(L,std::abs(dbl(*e)));
    L = 4*(L + dbl(rho)) + 4;
    for (auto [r,t] : hoeken) {
        int ci = -1, ii = -1;
        for (std::size_t c = 0; c < M.size(); ++c)
            for (std::size_t i = 0; i < M[c].size(); ++i)
                if (wis::hypot(dbl(M[c][i].q.r) - r,dbl(M[c][i].q.t) - t) <= tol) {
                    if (ci >= 0) throw std::runtime_error("gekozen rand niet eenduidig");
                    ci = int(c); ii = int(i);
                }
        if (ci < 0) throw std::runtime_error("gekozen cirkel is geen rand van het lichaam");
        auto& cy = M[ci];
        const int n = int(cy.size()), jj = (ii+1) % n;
        const Stuk e1 = cy[ii], e2 = cy[jj];
        if (op_as(e1) || op_as(e2)) throw std::runtime_error("afronding aan de as");
        const int kk = teken(kruis(raak_q(e1),raak_p(e2)));
        if (!kk) throw std::runtime_error("geen hoek om af te ronden");
        const int z = kk > 0 ? 1 : -1;     // bolle hoek: middelpunt in het lichaam
        std::vector<Pt> C;
        for (const auto& a : verschoven_drager(e1,z,rho,L))
            for (const auto& b : verschoven_drager(e2,z,rho,L)) {
                std::vector<Pt> x;
                snij(a,b,x);
                for (auto& p : x) {
                    bool dubbel = false;
                    for (auto& q : C) if (gelijk(p,q)) dubbel = true;
                    if (!dubbel) C.push_back(p);
                }
            }
        int beste = -1;
        double bd = 0;
        Pt T1, T2;
        for (int k = 0; k < int(C.size()); ++k) {
            const Pt a = voetpunt(e1,C[k],z,rho), b = voetpunt(e2,C[k],z,rho);
            if (!op_stuk(e1,a) || !op_stuk(e2,b)) continue;
            const double d = wis::hypot(dbl(C[k].r) - r,dbl(C[k].t) - t);
            if (beste < 0 || d < bd) { beste = k; bd = d; T1 = a; T2 = b; }
        }
        if (beste < 0) throw std::runtime_error("afronding past niet op de aansluitende vlakken");
        if (gelijk(T1,e1.p) || gelijk(T2,e2.q)) throw std::runtime_error("afronding verbruikt een vlak");
        Stuk a = e1, b = e2;
        a.q = T1; b.p = T2;
        const Stuk f = boog(C[beste],rho,T1,T2,z > 0);
        // De boog raakt beide stukken door de constructie: T1 en T2 zijn de voetpunten van het middelpunt, dus de
        // raaklijnen in T1 en T2 zijn evenwijdig (en gelijk gericht, het gebied blijft links). Leg dat vast:
        // de hoekklassering van deze gladde overgangen (niveaulijnen, verdikken) bewijst dan geen gelijkheid.
        bekend_teken(kruis(raak_q(a),raak_p(f)),0);
        bekend_teken(kruis(raak_q(f),raak_p(b)),0);
        cy[ii] = a;
        cy[jj] = b;
        cy.insert(cy.begin() + ii + 1,f);
    }
    return normaal(M);
}

// =========================================================================== directe bewerkingen
namespace {
// Snijpunten van de volledige dragers (lijn of cirkel) van a en b.
std::vector<Pt> snij_dragers(const Stuk& a, const Stuk& b) {
    std::vector<Pt> uit;
    if (!a.boog && !b.boog) {
        const Ex den = kruis(a.v,b.v);
        if (!teken(den)) return uit;
        uit.push_back(a.p + a.v*(kruis(b.p - a.p,b.v)/den));
        return uit;
    }
    if (a.boog && b.boog) {
        const Pt w = b.c - a.c;
        const Ex dd = inw(w,w);
        if (!teken(dd)) return uit;
        const Ex al = (a.R*a.R - b.R*b.R + dd)/(Ex(2)*dd);
        const Ex h2 = a.R*a.R/dd - al*al;
        const int sh = teken(h2);
        if (sh < 0) return uit;
        const Pt m = a.c + w*al;
        if (!sh) { uit.push_back(m); return uit; }
        const Pt l = links(w)*wortel(h2);
        uit.push_back(m + l); uit.push_back(m - l);
        return uit;
    }
    const Stuk& l = a.boog ? b : a;
    const Stuk& c = a.boog ? a : b;
    const Pt f = l.p - c.c;
    const Ex A = inw(l.v,l.v), B = inw(l.v,f), C = inw(f,f) - c.R*c.R;
    const Ex D = B*B - A*C;
    const int sd = teken(D);
    if (sd < 0) return uit;
    if (!sd) { uit.push_back(l.p + l.v*(-B/A)); return uit; }
    const Ex w = wortel(D);
    uit.push_back(l.p + l.v*((-B - w)/A)); uit.push_back(l.p + l.v*((-B + w)/A));
    return uit;
}
// x ligt voorbij het eind q van a (een lijn mag niet achteruit; een cirkel loopt altijd verder).
bool voorbij(const Stuk& a, const Pt& x) { return a.boog || teken(inw(x - a.q,a.v)) >= 0; }
// Volgorde van x en y vanaf het eind q van a, vooruit.
int na(const Stuk& a, const Pt& x, const Pt& y) {
    if (!a.boog) return vgl(inw(x - a.q,a.v),inw(y - a.q,a.v));
    return vgl_hoek(a.q - a.c,x - a.c,y - a.c,zin(a));
}
void controleer(const Stuk& s) {
    if (!s.boog && teken(inw(s.q - s.p,s.v)) <= 0) throw std::runtime_error("de bewerking verbruikt een vlak");
}
} // namespace

Gebied verwijder(const Gebied& M, const Keuze& gek) {
    Gebied uit;
    for (std::size_t c = 0; c < M.size(); ++c) {
        const auto& cy = M[c];
        const int n = int(cy.size());
        int start = -1;
        for (int i = 0; i < n; ++i) if (!gek[c][std::size_t(i)]) { start = i; break; }
        if (start < 0) throw std::runtime_error("alle vlakken van een lus verwijderd");
        std::vector<Stuk> rest;
        std::vector<char> gat;
        for (int j = 0; j < n; ++j) {
            const int i = (start + j) % n;
            if (gek[c][std::size_t(i)]) { gat.back() = 1; continue; }
            rest.push_back(cy[std::size_t(i)]);
            gat.push_back(0);
        }
        const int m = int(rest.size());
        for (int k = 0; k < m; ++k) {
            if (!gat[std::size_t(k)]) continue;
            Stuk& a = rest[std::size_t(k)];
            Stuk& b = rest[std::size_t((k + 1) % m)];
            if (&a == &b) throw std::runtime_error("verwijderen laat een lus met een vlak");
            if (zelfde_drager(a,b)) { a.q = b.p; continue; }   // normaal voegt ze samen
            if (op_as(a) && op_as(b)) throw std::runtime_error("verwijderen tussen twee asstukken");
            // de buur die doorloopt: a vooruit, of b achteruit als a op de as ligt
            const bool achteruit = op_as(a);
            const Stuk loper = achteruit ? omgekeerd(b) : a;
            const Stuk& ander = achteruit ? a : b;
            const Stuk ander_r = achteruit ? ander : omgekeerd(ander);   // ook vooruit vanaf de hoek gezien
            std::optional<Pt> best;
            for (const Pt& x : snij_dragers(loper,ander)) {
                if (!voorbij(loper,x)) continue;
                if (!op_as(ander) && !voorbij(ander_r,x)) continue;
                if (teken(x.r) < 0) continue;
                if (!best || na(loper,x,*best) < 0) best = x;
            }
            if (!best) throw std::runtime_error("de buren van een verwijderd vlak ontmoeten elkaar niet");
            a.q = *best;
            b.p = *best;
            if (!op_as(a)) controleer(a);
            if (!op_as(b)) controleer(b);
        }
        uit.push_back(rest);
    }
    return normaal(uit);
}

Gebied verplaats(const Gebied& M, const Keuze& gek, const Ex& dt) {
    const Pt d{Ex(),dt};
    Gebied uit = M;
    for (std::size_t c = 0; c < M.size(); ++c) {
        auto& cy = uit[c];
        const int n = int(cy.size());
        for (int i = 0; i < n; ++i) if (gek[c][std::size_t(i)]) {
            auto& s = cy[std::size_t(i)];
            if (op_as(s)) throw std::runtime_error("de as verplaatsen");
            s.p = s.p + d; s.q = s.q + d;
            if (s.boog) s.c = s.c + d;
        }
        for (int i = 0; i < n; ++i) {
            const int j = (i + 1) % n;
            const bool gi = gek[c][std::size_t(i)], gj = gek[c][std::size_t(j)];
            if (gi == gj) continue;
            const Stuk& mv = gi ? cy[std::size_t(i)] : cy[std::size_t(j)];
            const Pt oud = M[c][std::size_t(i)].q;
            std::optional<Pt> best;
            Ex bd;
            for (const Pt& x : snij_dragers(mv,gi ? cy[std::size_t(j)] : cy[std::size_t(i)])) {
                if (teken(x.r) < 0) continue;
                const Ex dx = inw(x - oud,x - oud);
                if (!best || vgl(dx,bd) < 0) { best = x; bd = dx; }
            }
            if (!best) throw std::runtime_error("de buur haalt het verplaatste vlak niet");
            cy[std::size_t(i)].q = *best;
            cy[std::size_t(j)].p = *best;
        }
        for (const auto& s : cy) if (!op_as(s)) controleer(s);
    }
    return normaal(uit);
}

// =========================================================================== lossing
Ex tan_drie_graden(long long k) {
    if (k < 1 || k > 29) throw std::runtime_error("lossingshoek buiten bereik");
    const Ex w2 = wortel(Ex(2)), w5 = wortel(Ex(5)), w6 = wortel(Ex(6));
    const Ex s18 = (w5 - Ex(1))/Ex(4), c18 = wortel(Ex(10) + Ex(2)*w5)/Ex(4);
    const Ex s15 = (w6 - w2)/Ex(4), c15 = (w6 + w2)/Ex(4);
    const Ex c3 = c18*c15 + s18*s15, s3 = s18*c15 - c18*s15;
    Ex c = c3, s = s3;
    for (long long i = 1; i < k; ++i) {
        const Ex c2 = c*c3 - s*s3;
        s = s*c3 + c*s3;
        c = c2;
    }
    return s/c;
}

Gebied lossing(const Gebied& M0, const Keuze& gekozen, int trek, const Ex& n, const Ex& tg, bool scheiding) {
    Gebied M = M0;
    for (std::size_t c = 0; c < M.size(); ++c) {
        auto& cy = M[c];
        for (int i = int(cy.size()) - 1; i >= 0; --i) {
            if (!gekozen[c][std::size_t(i)]) continue;
            const Stuk s = cy[std::size_t(i)];
            if (s.boog || op_as(s) || teken(s.v.r) != 0) throw std::runtime_error("lossing alleen van een cilindervlak");
            // normaal uit het materiaal: het gebied ligt links, dus omhoog lopen = materiaal bij kleinere r
            const int nr = teken(s.v.t) > 0 ? 1 : -1;
            const Ex R = s.p.r;
            auto kant = [&](const Ex& t) { return teken((t - n)*Ex(trek)); };
            auto verschoven = [&](const Ex& t) { return Pt{R - Ex(nr*trek)*(t - n)*tg, t}; };
            std::vector<Stuk> nieuw;
            const int kp = kant(s.p.t), kq = kant(s.q.t);
            if (!scheiding || (kp >= 0 && kq >= 0)) {
                if (scheiding && kp == 0 && kq == 0) continue;
                nieuw.push_back(lijn(verschoven(s.p.t),verschoven(s.q.t)));
            } else if (kp <= 0 && kq <= 0) {
                continue;
            } else {
                const Pt m{R,n};
                if (kp > 0) { nieuw.push_back(lijn(verschoven(s.p.t),m)); nieuw.push_back(lijn(m,s.q,s.v)); }
                else { nieuw.push_back(lijn(s.p,m,s.v)); nieuw.push_back(lijn(m,verschoven(s.q.t))); }
            }
            const int nn = int(cy.size());
            Stuk& vorig = cy[std::size_t((i + nn - 1) % nn)];
            Stuk& volg = cy[std::size_t((i + 1) % nn)];
            auto pas_aan = [&](Stuk& buur, bool eind, const Pt& x) {
                const Pt& oud = eind ? buur.q : buur.p;
                if (gelijk(oud,x)) return;
                if (buur.boog || teken(buur.v.t) != 0) throw std::runtime_error("lossing naast een vlak dat niet loodrecht op de as staat");
                if (teken(x.r) < 0) throw std::runtime_error("lossing voorbij de as");
                Stuk b = buur;
                (eind ? b.q : b.p) = x;
                if (teken(inw(b.q - b.p,buur.v)) <= 0) throw std::runtime_error("lossing verbruikt een vlak");
                buur = b;
            };
            pas_aan(vorig,true,nieuw.front().p);
            pas_aan(volg,false,nieuw.back().q);
            cy.erase(cy.begin() + i);
            cy.insert(cy.begin() + i,nieuw.begin(),nieuw.end());
        }
    }
    return normaal(M);
}

Keuze kies(const Gebied& M, const std::vector<std::pair<double,double>>& punten, double tol) {
    Keuze k(M.size());
    for (std::size_t c = 0; c < M.size(); ++c) k[c].assign(M[c].size(),false);
    auto afstand = [](const Stuk& s, double r, double t) {
        if (!s.boog) {
            const double pr = dbl(s.p.r), pt = dbl(s.p.t), qr = dbl(s.q.r), qt = dbl(s.q.t);
            const double vr = qr-pr, vt = qt-pt, l2 = vr*vr + vt*vt;
            double u = l2 > 0 ? ((r-pr)*vr + (t-pt)*vt)/l2 : 0;
            u = std::clamp(u,0.,1.);
            return wis::hypot(r-pr-u*vr,t-pt-u*vt);
        }
        const double cr = dbl(s.c.r), ct = dbl(s.c.t), R = dbl(s.R);
        const double a0 = wis::atan2(dbl(s.p.t)-ct,dbl(s.p.r)-cr), a1 = wis::atan2(dbl(s.q.t)-ct,dbl(s.q.r)-cr);
        const double a = wis::atan2(t-ct,r-cr);
        const double pi2 = 2*wis::acos(-1.);
        auto sweep = [&](double x) { double y = s.ccw ? x - a0 : a0 - x; y = std::fmod(y,pi2); return y < 0 ? y + pi2 : y; };
        if (sweep(a) <= sweep(a1)) return std::abs(wis::hypot(r-cr,t-ct) - R);
        return std::min(wis::hypot(r-dbl(s.p.r),t-dbl(s.p.t)),wis::hypot(r-dbl(s.q.r),t-dbl(s.q.t)));
    };
    for (auto [r,t] : punten) {
        int bc = -1, bi = -1;
        double beste = tol;
        for (std::size_t c = 0; c < M.size(); ++c)
            for (std::size_t i = 0; i < M[c].size(); ++i) {
                if (op_as(M[c][i])) continue;
                const double a = afstand(M[c][i],r,t);
                if (a <= beste) { beste = a; bc = int(c); bi = int(i); }
            }
        if (bc < 0) throw std::runtime_error("gekozen vlak niet gevonden");
        k[bc][bi] = true;
    }
    // aansluitende stukken op dezelfde drager horen bij hetzelfde vlak
    for (std::size_t c = 0; c < M.size(); ++c) {
        const int n = int(M[c].size());
        for (bool veranderd = true; veranderd;) {
            veranderd = false;
            for (int i = 0; i < n; ++i) {
                if (!k[c][i]) continue;
                for (int j : {(i+1) % n,(i+n-1) % n})
                    if (!k[c][j] && !op_as(M[c][j]) && zelfde_drager(M[c][i],M[c][j])) { k[c][j] = true; veranderd = true; }
            }
        }
    }
    return k;
}

} // namespace wkern::vlakexact
