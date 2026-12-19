// Geparametriseerde recepten (brep-bench SPEC, "A parameterized case"): het recept van een geval mag een blok
// "parameters" (de openbare waarden) en "eisen" hebben, en getallen als uitdrukking ("=length/2"). De runner
// vult ze in met BREP_BENCH_PARAMS (een plat JSON-object van getallen) en geeft de kern een gewoon recept:
// de kern bouwt en meet daarna zoals altijd. ["als", "=voorwaarde", stap] laat de stap weg als de voorwaarde 0 is.
#pragma once
#include <cctype>
#include <charconv>
#include <cmath>
#include <map>
#include <stdexcept>
#include <string>
#include <string_view>
#include <vector>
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
        std::map<std::string,double> namen;
        for (auto& [k,v] : p->o) namen[k] = std::stod(v.s);
        if (!params.empty()) {
            Lezer lp{params};
            W e = lp.waarde();
            if (e.soort != '{') throw std::runtime_error("BREP_BENCH_PARAMS is geen object");
            for (auto& [k,v] : e.o) {
                if (v.soort != '#') throw std::runtime_error("BREP_BENCH_PARAMS: " + k + " is geen getal");
                if (!namen.count(k)) fout("onbekende parameter " + k);
                namen[k] = std::stod(v.s);
            }
        }
        Rekenaar r{namen};
        if (const W* eisen = g.veld("eisen"))
            for (auto& e : eisen->a) if (r.reken(e.a.at(0).s.substr(1)) == 0) fout(e.a.at(1).s);
        W kopie = g;
        for (auto& [k,v] : kopie.o) if (k == "ops") vul(v,r);
        std::string u = "[";
        schrijf(kopie,u);
        return u + "]";
    }
    return {};
}

} // namespace wkern::parameters
