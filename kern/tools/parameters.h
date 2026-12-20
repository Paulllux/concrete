// Geparametriseerde recepten (brep-bench SPEC, "A parameterized case"): het recept van een geval mag een blok
// "parameters" (de openbare waarden) en "eisen" hebben, en getallen als uitdrukking ("=length/2"). De runner
// vult ze in met BREP_BENCH_PARAMS (een plat JSON-object van getallen) en geeft de kern een gewoon recept:
// de kern bouwt en meet daarna zoals altijd. ["als", "=voorwaarde", stap] laat de stap weg als de voorwaarde 0 is.
//
// Invoer één keer op zijn rooster (invullen), per soort zoals het recept die opgeeft in "soorten" (standaard een
// lengte): een aantal moet geheel zijn; een lengte, een hoek (graden) en een verhouding zijn exact de decimale tekst
// die gegeven is (de kortste tekst van een double, geen verdere afronding). Een grover rooster verandert de vorm
// meetbaar: een lengte op 1e-6 mm of een hoek op 1e-9 graad gaf stil verkeerde maten op 1e-6 (docs/RONDE2.md).
// Daarna rekent de invulling exact (rationaal) zolang een uitdrukking alleen rationale bewerkingen op exacte
// getallen vraagt (+ - * /, gehele machten, min, max, abs, vergelijkingen, sind/cosd/tand op een hoek met een
// rationale waarde, een wortel uit een kwadraat): twee uitdrukkingen die wiskundig gelijk zijn geven dezelfde exacte
// decimale tekst (-L/2 + L is precies L/2). Een uitkomst waarvoor een transcendente functie nodig is (of die geen
// eindige decimale breuk is) wordt de double zoals vroeger (één afronding).
#pragma once
#include <algorithm>
#include <cctype>
#include <charconv>
#include <cmath>
#include <cstdint>
#include <map>
#include <optional>
#include <stdexcept>
#include <string>
#include <string_view>
#include <utility>
#include <vector>
#include "breuk.h"
#include "wis.h"

namespace wkern::parameters {

struct W {
    char soort = 0;                                   // '{' '[' '"' '#' (getal als tekst) 'l' (letterlijk)
    std::string s;
    std::vector<W> a;
    std::vector<std::pair<std::string,W>> o;
    const W* veld(const std::string& k) const { for (auto& [n,w] : o) if (n == k) return &w; return nullptr; }
};

// De bewerkingen ("ops") van het geval met deze naam, als de eerste bewerking bij deze route hoort.
inline const W* route_ops(const W& lijst, const std::string& naam, std::string_view route) {
    for (const auto& g : lijst.a) {
        const auto* id = g.veld("naam");
        const auto* ops = g.veld("ops");
        if (!id || id->s != naam || !ops || ops->a.empty()) continue;
        const auto& op = ops->a.front().a;
        if (!op.empty() && op[0].s == route) return ops;
    }
    return nullptr;
}

struct Lezer {
    const std::string& t; std::size_t i = 0;
    void spatie() { while (i < t.size() && (t[i] == ' ' || t[i] == '\n' || t[i] == '\r' || t[i] == '\t')) ++i; }
    std::string tekst() {
        std::string s; ++i;
        while (i < t.size() && t[i] != '"') {
            if (t[i] == '\\' && i + 1 < t.size()) { s += t[i]; ++i; }
            s += t[i++];
        }
        ++i;
        return s;
    }
    W waarde() {
        spatie();
        if (i >= t.size()) throw std::runtime_error("parameters: einde van de tekst");
        W w;
        if (t[i] == '{') {
            w.soort = '{'; ++i; spatie();
            if (t[i] == '}') { ++i; return w; }
            for (;;) {
                spatie(); auto k = tekst(); spatie(); ++i;   // ':'
                w.o.push_back({k,waarde()}); spatie();
                if (t[i] == ',') { ++i; continue; }
                ++i; break;
            }
        } else if (t[i] == '[') {
            w.soort = '['; ++i; spatie();
            if (t[i] == ']') { ++i; return w; }
            for (;;) {
                w.a.push_back(waarde()); spatie();
                if (t[i] == ',') { ++i; continue; }
                ++i; break;
            }
        } else if (t[i] == '"') { w.soort = '"'; w.s = tekst(); }
        else if (t[i] == '-' || (t[i] >= '0' && t[i] <= '9')) {
            w.soort = '#';
            const auto b = i;
            while (i < t.size() && std::string_view("+-0123456789.eE").find(t[i]) != std::string_view::npos) ++i;
            w.s = t.substr(b,i - b);
        } else {
            w.soort = 'l';
            const auto b = i;
            while (i < t.size() && std::isalpha((unsigned char)t[i])) ++i;
            w.s = t.substr(b,i - b);
        }
        return w;
    }
};

inline void schrijf(const W& w, std::string& u) {
    switch (w.soort) {
    case '{': {
        u += '{';
        bool eerste = true;
        for (auto& [k,v] : w.o) { if (!eerste) u += ','; eerste = false; u += '"' + k + "\":"; schrijf(v,u); }
        u += '}'; break;
    }
    case '[': {
        u += '[';
        for (std::size_t i = 0; i < w.a.size(); ++i) { if (i) u += ','; schrijf(w.a[i],u); }
        u += ']'; break;
    }
    case '"': u += '"' + w.s + '"'; break;
    default: u += w.s;
    }
}

// kortste vaste notatie die exact terugleest
inline std::string getaltekst(double x) {
    if (!std::isfinite(x)) throw std::runtime_error("parameters: uitdrukking niet eindig");
    char b[512];
    auto r = std::to_chars(b,b + sizeof b,x,std::chars_format::fixed);
    if (r.ec != std::errc()) throw std::runtime_error("parameters: getal niet te schrijven");
    return std::string(b,r.ptr);
}

// uitdrukkingen: + - * / ** ( ) , vergelijkingen, and/or/not, functies, namen
struct Rekenaar {
    const std::map<std::string,double>& namen;
    std::string t; std::size_t i = 0;
    void spatie() { while (i < t.size() && t[i] == ' ') ++i; }
    bool neem(const char* s) {
        spatie();
        const std::size_t n = std::char_traits<char>::length(s);
        if (t.compare(i,n,s) == 0) {
            // woordoperatoren niet midden in een naam
            if (std::isalpha((unsigned char)s[0]) && i + n < t.size() && (std::isalnum((unsigned char)t[i+n]) || t[i+n] == '_')) return false;
            i += n; return true;
        }
        return false;
    }
    double of_() { double x = en(); while (neem("or")) { const double y = en(); x = (x != 0 || y != 0); } return x; }
    double en() { double x = niet(); while (neem("and")) { const double y = niet(); x = (x != 0 && y != 0); } return x; }
    double niet() { if (neem("not")) return niet() == 0; return vergelijk(); }
    double vergelijk() {
        double x = som();
        for (;;) {
            if (neem("<=")) x = x <= som(); else if (neem(">=")) x = x >= som();
            else if (neem("==")) x = x == som(); else if (neem("!=")) x = x != som();
            else if (neem("<")) x = x < som(); else if (neem(">")) x = x > som();
            else return x;
        }
    }
    double som() {
        double x = prod();
        for (;;) { if (neem("+")) x += prod(); else if (neem("-")) x -= prod(); else return x; }
    }
    double prod() {
        double x = een();
        for (;;) {
            spatie();
            if (t.compare(i,2,"**") == 0) return x;           // macht bindt sterker, zie een()
            if (neem("*")) x *= een(); else if (neem("/")) x /= een(); else return x;
        }
    }
    double een() {
        if (neem("-")) return -een();
        if (neem("+")) return een();
        double x = atoom();
        if (neem("**")) x = wis::pow(x,een());
        return x;
    }
    double atoom() {
        spatie();
        if (i >= t.size()) throw std::runtime_error("parameters: uitdrukking eindigt te vroeg");
        if (t[i] == '(') { ++i; const double x = of_(); if (!neem(")")) throw std::runtime_error("parameters: ) ontbreekt"); return x; }
        if (std::isdigit((unsigned char)t[i]) || t[i] == '.') {
            const auto b = i;
            while (i < t.size() && (std::isdigit((unsigned char)t[i]) || t[i] == '.' || t[i] == 'e' || t[i] == 'E' ||
                                   ((t[i] == '-' || t[i] == '+') && (t[i-1] == 'e' || t[i-1] == 'E')))) ++i;
            return std::stod(t.substr(b,i - b));
        }
        const auto b = i;
        while (i < t.size() && (std::isalnum((unsigned char)t[i]) || t[i] == '_')) ++i;
        const auto naam = t.substr(b,i - b);
        if (naam.empty()) throw std::runtime_error("parameters: onverwacht teken in uitdrukking");
        if (neem("(")) {
            std::vector<double> arg;
            if (!neem(")")) { do arg.push_back(of_()); while (neem(",")); if (!neem(")")) throw std::runtime_error("parameters: ) ontbreekt"); }
            auto een_arg = [&]() { if (arg.size() != 1) throw std::runtime_error("parameters: " + naam + " wil één argument"); return arg[0]; };
            const double gr = 3.14159265358979323846/180;
            if (naam == "sqrt") return std::sqrt(een_arg());
            if (naam == "sin") return wis::sin(een_arg());
            if (naam == "cos") return wis::cos(een_arg());
            if (naam == "tan") return wis::tan(een_arg());
            if (naam == "asin") return wis::asin(een_arg());
            if (naam == "acos") return wis::acos(een_arg());
            if (naam == "atan") return wis::atan(een_arg());
            if (naam == "sind") return wis::sin(een_arg()*gr);
            if (naam == "cosd") return wis::cos(een_arg()*gr);
            if (naam == "tand") return wis::tan(een_arg()*gr);
            if (naam == "degrees") return een_arg()/gr;
            if (naam == "radians") return een_arg()*gr;
            if (naam == "abs") return std::abs(een_arg());
            if (naam == "atan2" && arg.size() == 2) return wis::atan2(arg[0],arg[1]);
            if ((naam == "min" || naam == "max") && !arg.empty()) {
                double x = arg[0];
                for (double y : arg) x = naam == "min" ? std::min(x,y) : std::max(x,y);
                return x;
            }
            throw std::runtime_error("parameters: onbekende functie " + naam);
        }
        if (naam == "pi") return 3.14159265358979323846;
        auto it = namen.find(naam);
        if (it == namen.end()) throw std::runtime_error("parameters: onbekende naam " + naam);
        return it->second;
    }
    double reken(const std::string& s) {
        t = s; i = 0;
        const double x = of_();
        spatie();
        if (i != t.size()) throw std::runtime_error("parameters: rest na uitdrukking: " + t.substr(i));
        return x;
    }
};

inline void vul(W& w, Rekenaar& r) {
    if (w.soort == '"' && !w.s.empty() && w.s[0] == '=') { w.soort = '#'; w.s = getaltekst(r.reken(w.s.substr(1))); return; }
    if (w.soort == '{') { for (auto& [k,v] : w.o) vul(v,r); return; }
    if (w.soort != '[') return;
    std::vector<W> nieuw;
    for (auto& x : w.a) {
        if (x.soort == '[' && x.a.size() == 3 && x.a[0].soort == '"' && x.a[0].s == "als") {
            vul(x.a[1],r);
            if (x.a[1].soort != '#' || std::stod(x.a[1].s) == 0) continue;
            W stap = x.a[2];
            vul(stap,r);
            nieuw.push_back(std::move(stap));
            continue;
        }
        vul(x,r);
        nieuw.push_back(std::move(x));
    }
    w.a = std::move(nieuw);
}

// ---------------------------------------------------------------- exacte invulling (invullen)
// Een getal van een uitdrukking: exact (een breuk) of alleen als double.
struct Getal {
    bool exact = false;
    algebra::Breuk q;
    double d = 0;
};
inline Getal exact_getal(algebra::Breuk q) { Getal g; g.d = q.waarde(); g.q = std::move(q); g.exact = true; return g; }
inline Getal ruw_getal(double d) { Getal g; g.d = d; return g; }
inline algebra::Geheel macht10(int n) { algebra::Geheel t(1); for (int i = 0; i < n; ++i) t = t * 10; return t; }

// De decimale tekst (vaste of wetenschappelijke notatie, zoals JSON) exact als breuk.
inline algebra::Breuk breuk_uit_tekst(std::string_view t) {
    const auto e = t.find_first_of("eE");
    std::string cijfers(t.substr(0,e));
    long long exp = 0;
    if (e != std::string_view::npos) {
        auto r = t.substr(e + 1);
        if (!r.empty() && r.front() == '+') r.remove_prefix(1);
        if (std::from_chars(r.data(),r.data() + r.size(),exp).ec != std::errc() || exp < -400 || exp > 400)
            throw std::runtime_error("parameters: ongeldige exponent in " + std::string(t));
    }
    const auto punt = cijfers.find('.');
    if (punt != std::string::npos) { exp -= static_cast<long long>(cijfers.size() - punt - 1); cijfers.erase(punt,1); }
    if (cijfers.empty() || cijfers == "-" || cijfers == "+") throw std::runtime_error("parameters: geen getal: " + std::string(t));
    algebra::Geheel teller = algebra::Geheel::lees(cijfers);
    if (exp >= 0) return algebra::Breuk(teller * macht10(int(exp)));
    return algebra::Breuk(teller,macht10(int(-exp)));
}

// Op het rooster 10^-n: het dichtste veelvoud, bij een gelijke afstand weg van nul (exact).
inline algebra::Breuk op_rooster(const algebra::Breuk& x, int n) {
    const algebra::Geheel m = macht10(n);
    const algebra::Geheel t = x.t * m * 2, nn = x.n * 2;
    // round(t / nn) met t/nn = x * m: (2 x m n + n) div (2 n) voor positief, gespiegeld voor negatief
    const bool min = t.teken() < 0;
    const algebra::Geheel a = min ? -t : t;
    algebra::Geheel k = (a + x.n) / nn;
    if (min) k = -k;
    return algebra::Breuk(k,m);
}

// Exacte decimale tekst als de noemer 2^a 5^b is en er hoogstens maxdec decimalen nodig zijn; anders leeg.
inline std::optional<std::string> decimale_tekst(const algebra::Breuk& q, int maxdec = 18) {
    algebra::Geheel n = q.n;
    int a = 0, b = 0;
    const algebra::Geheel twee(2), vijf(5);
    while ((n % twee).teken() == 0) { n = n / twee; ++a; }
    while ((n % vijf).teken() == 0) { n = n / vijf; ++b; }
    if (algebra::vergelijk(n,algebra::Geheel(1)) != 0) return std::nullopt;
    const int m = std::max(a,b);
    if (m > maxdec) return std::nullopt;
    const algebra::Geheel t = q.t * macht10(m) / q.n;
    const bool min = t.teken() < 0;
    std::string s = (min ? -t : t).tekst();
    if (m > 0) {
        if (int(s.size()) <= m) s.insert(0,std::size_t(m + 1 - int(s.size())),'0');
        s.insert(s.size() - std::size_t(m),".");
        while (s.back() == '0') s.pop_back();
        if (s.back() == '.') s.pop_back();
    }
    return (min ? "-" : "") + s;
}
// Een exacte uitkomst als exacte decimale tekst (tot 40 decimalen), anders de double.
inline std::string getaltekst(const Getal& g) {
    if (g.exact) if (auto t = decimale_tekst(g.q,40)) return *t;
    return getaltekst(g.d);
}

// Dezelfde uitdrukkingen als Rekenaar, exact waar dat kan.
struct ExacteRekenaar {
    const std::map<std::string,Getal>& namen;
    std::string t; std::size_t i = 0;
    using B = algebra::Breuk;
    void spatie() { while (i < t.size() && t[i] == ' ') ++i; }
    bool neem(const char* s) {
        spatie();
        const std::size_t n = std::char_traits<char>::length(s);
        if (t.compare(i,n,s) == 0) {
            if (std::isalpha((unsigned char)s[0]) && i + n < t.size() && (std::isalnum((unsigned char)t[i+n]) || t[i+n] == '_')) return false;
            i += n; return true;
        }
        return false;
    }
    static bool waar(const Getal& g) { return g.exact ? g.q.teken() != 0 : g.d != 0; }
    static Getal bool_getal(bool b) { return exact_getal(B(b ? 1 : 0)); }
    static int vergelijk_g(const Getal& a, const Getal& b) {
        if (a.exact && b.exact) return algebra::vergelijk(a.q,b.q);
        return a.d < b.d ? -1 : a.d > b.d ? 1 : 0;
    }
    Getal of_() { Getal x = en(); while (neem("or")) { const Getal y = en(); x = bool_getal(waar(x) || waar(y)); } return x; }
    Getal en() { Getal x = niet(); while (neem("and")) { const Getal y = niet(); x = bool_getal(waar(x) && waar(y)); } return x; }
    Getal niet() { if (neem("not")) return bool_getal(!waar(niet())); return vergelijk(); }
    Getal vergelijk() {
        Getal x = som();
        for (;;) {
            if (neem("<=")) x = bool_getal(vergelijk_g(x,som()) <= 0); else if (neem(">=")) x = bool_getal(vergelijk_g(x,som()) >= 0);
            else if (neem("==")) x = bool_getal(vergelijk_g(x,som()) == 0); else if (neem("!=")) x = bool_getal(vergelijk_g(x,som()) != 0);
            else if (neem("<")) x = bool_getal(vergelijk_g(x,som()) < 0); else if (neem(">")) x = bool_getal(vergelijk_g(x,som()) > 0);
            else return x;
        }
    }
    static Getal plus(const Getal& a, const Getal& b) { return a.exact && b.exact ? exact_getal(a.q + b.q) : ruw_getal(a.d + b.d); }
    static Getal min_(const Getal& a, const Getal& b) { return a.exact && b.exact ? exact_getal(a.q - b.q) : ruw_getal(a.d - b.d); }
    static Getal maal(const Getal& a, const Getal& b) { return a.exact && b.exact ? exact_getal(a.q * b.q) : ruw_getal(a.d * b.d); }
    static Getal deel(const Getal& a, const Getal& b) {
        if (a.exact && b.exact) {
            if (b.q.teken() == 0) throw std::runtime_error("parameters: deling door nul");
            return exact_getal(a.q / b.q);
        }
        return ruw_getal(a.d / b.d);
    }
    Getal som() {
        Getal x = prod();
        for (;;) { if (neem("+")) x = plus(x,prod()); else if (neem("-")) x = min_(x,prod()); else return x; }
    }
    Getal prod() {
        Getal x = een();
        for (;;) {
            spatie();
            if (t.compare(i,2,"**") == 0) return x;
            if (neem("*")) x = maal(x,een()); else if (neem("/")) x = deel(x,een()); else return x;
        }
    }
    static Getal macht(const Getal& x, const Getal& y) {
        if (x.exact && y.exact && algebra::vergelijk(y.q.n,algebra::Geheel(1)) == 0 && y.q.t.bits() <= 7) {
            const long long e = static_cast<long long>(y.q.t.benadering());
            if (e < 0 && x.q.teken() == 0) throw std::runtime_error("parameters: deling door nul");
            B r(1);
            for (long long k = 0; k < (e < 0 ? -e : e); ++k) r = r * x.q;
            return exact_getal(e < 0 ? B(1) / r : r);
        }
        return ruw_getal(wis::pow(x.d,y.d));
    }
    Getal een() {
        if (neem("-")) { const Getal x = een(); return x.exact ? exact_getal(-x.q) : ruw_getal(-x.d); }
        if (neem("+")) return een();
        Getal x = atoom();
        if (neem("**")) x = macht(x,een());
        return x;
    }
    // sind en cosd (graden) met een rationale waarde: veelvouden van 30 graden (sin) en 60 graden (cos) en 90.
    static std::optional<B> sind_exact(const Getal& x) {
        if (!x.exact) return std::nullopt;
        const B k = x.q / B(30);
        if (algebra::vergelijk(k.n,algebra::Geheel(1)) != 0) return std::nullopt;
        const algebra::Geheel r = k.t % algebra::Geheel(12);
        long long j = static_cast<long long>(r.benadering());
        if (j < 0) j += 12;
        static constexpr int tabel[12][2] = {{0,1},{1,2},{0,0},{1,1},{0,0},{1,2},{0,1},{-1,2},{0,0},{-1,1},{0,0},{-1,2}};
        if (tabel[j][1] == 0) return std::nullopt;  // sin 60 en verwanten: irrationaal
        return B(tabel[j][0],tabel[j][1]);
    }
    static std::optional<B> cosd_exact(const Getal& x) {
        if (!x.exact) return std::nullopt;
        return sind_exact(exact_getal(B(90) - x.q));
    }
    Getal atoom() {
        spatie();
        if (i >= t.size()) throw std::runtime_error("parameters: uitdrukking eindigt te vroeg");
        if (t[i] == '(') { ++i; const Getal x = of_(); if (!neem(")")) throw std::runtime_error("parameters: ) ontbreekt"); return x; }
        if (std::isdigit((unsigned char)t[i]) || t[i] == '.') {
            const auto b = i;
            while (i < t.size() && (std::isdigit((unsigned char)t[i]) || t[i] == '.' || t[i] == 'e' || t[i] == 'E' ||
                                   ((t[i] == '-' || t[i] == '+') && (t[i-1] == 'e' || t[i-1] == 'E')))) ++i;
            return exact_getal(breuk_uit_tekst(t.substr(b,i - b)));
        }
        const auto b = i;
        while (i < t.size() && (std::isalnum((unsigned char)t[i]) || t[i] == '_')) ++i;
        const auto naam = t.substr(b,i - b);
        if (naam.empty()) throw std::runtime_error("parameters: onverwacht teken in uitdrukking");
        if (neem("(")) {
            std::vector<Getal> arg;
            if (!neem(")")) { do arg.push_back(of_()); while (neem(",")); if (!neem(")")) throw std::runtime_error("parameters: ) ontbreekt"); }
            auto een_arg = [&]() -> const Getal& { if (arg.size() != 1) throw std::runtime_error("parameters: " + naam + " wil één argument"); return arg[0]; };
            const double gr = 3.14159265358979323846/180;
            if (naam == "sind") { if (auto q = sind_exact(een_arg())) return exact_getal(*q); return ruw_getal(wis::sin(een_arg().d*gr)); }
            if (naam == "cosd") { if (auto q = cosd_exact(een_arg())) return exact_getal(*q); return ruw_getal(wis::cos(een_arg().d*gr)); }
            if (naam == "tand") {
                const Getal& x = een_arg();
                if (x.exact) {
                    // veelvouden van 45 graden: 0, 1, (90: geen waarde), -1
                    const B k = x.q / B(45);
                    if (algebra::vergelijk(k.n,algebra::Geheel(1)) == 0) {
                        long long j = static_cast<long long>((k.t % algebra::Geheel(4)).benadering());
                        if (j < 0) j += 4;
                        if (j != 2) return exact_getal(B(j == 0 ? 0 : j == 1 ? 1 : -1));
                    }
                }
                return ruw_getal(wis::tan(x.d*gr));
            }
            if (naam == "sqrt") {
                const Getal& x = een_arg();
                if (x.exact && x.q.teken() >= 0) {
                    const algebra::Geheel a = x.q.t.wortel_vloer(), c = x.q.n.wortel_vloer();
                    if (algebra::vergelijk(a*a,x.q.t) == 0 && algebra::vergelijk(c*c,x.q.n) == 0) return exact_getal(B(a,c));
                }
                return ruw_getal(std::sqrt(x.d));
            }
            if (naam == "abs") { const Getal& x = een_arg(); return x.exact ? exact_getal(x.q.teken() < 0 ? -x.q : x.q) : ruw_getal(std::abs(x.d)); }
            if ((naam == "min" || naam == "max") && !arg.empty()) {
                Getal x = arg[0];
                for (const Getal& y : arg) {
                    const int v = vergelijk_g(y,x);
                    if (naam == "min" ? v < 0 : v > 0) x = y;
                }
                bool alle = true;
                for (const Getal& y : arg) alle = alle && y.exact;
                return alle ? x : ruw_getal(x.d);
            }
            if (naam == "sin") return ruw_getal(wis::sin(een_arg().d));
            if (naam == "cos") return ruw_getal(wis::cos(een_arg().d));
            if (naam == "tan") return ruw_getal(wis::tan(een_arg().d));
            if (naam == "asin") return ruw_getal(wis::asin(een_arg().d));
            if (naam == "acos") return ruw_getal(wis::acos(een_arg().d));
            if (naam == "atan") return ruw_getal(wis::atan(een_arg().d));
            if (naam == "degrees") return ruw_getal(een_arg().d/gr);
            if (naam == "radians") return ruw_getal(een_arg().d*gr);
            if (naam == "atan2" && arg.size() == 2) return ruw_getal(wis::atan2(arg[0].d,arg[1].d));
            throw std::runtime_error("parameters: onbekende functie " + naam);
        }
        if (naam == "pi") return ruw_getal(3.14159265358979323846);
        auto it = namen.find(naam);
        if (it == namen.end()) throw std::runtime_error("parameters: onbekende naam " + naam);
        return it->second;
    }
    Getal reken(const std::string& s) {
        t = s; i = 0;
        const Getal x = of_();
        spatie();
        if (i != t.size()) throw std::runtime_error("parameters: rest na uitdrukking: " + t.substr(i));
        return x;
    }
};

inline void vul(W& w, ExacteRekenaar& r) {
    if (w.soort == '"' && !w.s.empty() && w.s[0] == '=') { w.soort = '#'; w.s = getaltekst(r.reken(w.s.substr(1))); return; }
    if (w.soort == '{') { for (auto& [k,v] : w.o) vul(v,r); return; }
    if (w.soort != '[') return;
    std::vector<W> nieuw;
    for (auto& x : w.a) {
        if (x.soort == '[' && x.a.size() == 3 && x.a[0].soort == '"' && x.a[0].s == "als") {
            const W& c = x.a[1];
            const bool neem = c.soort == '"' && !c.s.empty() && c.s[0] == '=' ? ExacteRekenaar::waar(r.reken(c.s.substr(1)))
                            : c.soort == '#' ? std::stod(c.s) != 0 : true;
            if (!neem) continue;
            W stap = x.a[2];
            vul(stap,r);
            nieuw.push_back(std::move(stap));
            continue;
        }
        vul(x,r);
        nieuw.push_back(std::move(x));
    }
    w.a = std::move(nieuw);
}

// Een parameter op het rooster van zijn soort (zie boven).
// Een parameter volgens zijn soort (zie boven).
inline Getal op_rooster_van(const std::string& naam, const std::string& soort, const std::string& tekst) {
    const algebra::Breuk x = breuk_uit_tekst(tekst);
    if (soort == "aantal") {
        if (algebra::vergelijk(x.n,algebra::Geheel(1)) != 0) throw std::runtime_error("parameters: " + naam + " is geen geheel aantal");
        return exact_getal(x);
    }
    if (soort == "lengte" || soort == "hoek" || soort == "verhouding") return exact_getal(x);
    throw std::runtime_error("parameters: onbekende soort " + soort + " voor " + naam);
}

// Leeg als het geval geen geparametriseerd recept heeft; anders een bank met alleen het ingevulde recept.
// fout(reden) wordt geroepen (en moet gooien) als een eis niet geldt.
template <class Fout>
std::string invullen(const std::string& bank, const std::string& naam, const std::string& params, Fout fout) {
    Lezer lz{bank};
    W b = lz.waarde();
    for (auto& g : b.a) {
        const W* n = g.veld("naam");
        if (!n || n->s != naam) continue;
        const W* p = g.veld("parameters");
        if (!p) return {};
        std::map<std::string,std::string> soorten;
        if (const W* s = g.veld("soorten")) for (auto& [k,v] : s->o) soorten[k] = v.s;
        std::map<std::string,std::string> teksten;
        for (auto& [k,v] : p->o) teksten[k] = v.s;
        for (auto& [k,v] : soorten) if (!teksten.count(k)) throw std::runtime_error("parameters: soort van een onbekende parameter " + k);
        if (!params.empty()) {
            Lezer lp{params};
            W e = lp.waarde();
            if (e.soort != '{') throw std::runtime_error("BREP_BENCH_PARAMS is geen object");
            for (auto& [k,v] : e.o) {
                if (v.soort != '#') throw std::runtime_error("BREP_BENCH_PARAMS: " + k + " is geen getal");
                if (!teksten.count(k)) fout("onbekende parameter " + k);
                teksten[k] = v.s;
            }
        }
        std::map<std::string,Getal> namen;
        for (auto& [k,t] : teksten) {
            const auto s = soorten.find(k);
            namen[k] = op_rooster_van(k,s == soorten.end() ? "lengte" : s->second,t);
        }
        ExacteRekenaar r{namen};
        if (const W* eisen = g.veld("eisen"))
            for (auto& e : eisen->a) if (!ExacteRekenaar::waar(r.reken(e.a.at(0).s.substr(1)))) fout(e.a.at(1).s);
        W kopie = g;
        for (auto& [k,v] : kopie.o) if (k == "ops") vul(v,r);
        std::string u = "[";
        schrijf(kopie,u);
        return u + "]";
    }
    return {};
}

} // namespace wkern::parameters
