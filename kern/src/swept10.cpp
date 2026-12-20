// Recepten van lichaamsvegen en de afzonderlijke schaalproef voor spline-staven.
#include "swept10.h"
#include "swept10in.h"
#include "swept10fam.h"
#include <algorithm>
#include <cstdlib>
#include <string>
#include <string_view>

namespace wkern::swept10 {

// ---------------------------------------------------------------- JSON
const Json* Json::veld(std::string_view k) const {
    for (auto& [n, w] : o) if (n == k) return &w;
    return nullptr;
}
const Json& Json::operator[](std::size_t i) const {
    if (soort != lijst || i >= a.size()) weiger("recept: lijst te kort");
    return a[i];
}
double Json::num() const {
    if (soort != getal) weiger("recept: getal verwacht");
    return g;
}
V3 Json::v3() const {
    if (soort != lijst || a.size() != 3) weiger("recept: punt verwacht");
    return {a[0].num(), a[1].num(), a[2].num()};
}

namespace {
struct Lezer {
    std::string_view t;
    std::size_t i = 0;
    void wit() { while (i < t.size() && (t[i] == ' ' || t[i] == '\n' || t[i] == '\r' || t[i] == '\t')) ++i; }
    [[noreturn]] void fout() { weiger("recept: ongeldige JSON"); }
    std::string tekst() {
        std::string s;
        ++i;
        while (i < t.size() && t[i] != '"') {
            if (t[i] == '\\') {
                ++i;
                if (i >= t.size()) fout();
                if (t[i] == 'u') { s += '?'; i += 4; }
                else s += t[i] == 'n' ? '\n' : t[i];
            } else s += t[i];
            ++i;
        }
        if (i >= t.size()) fout();
        ++i;
        return s;
    }
    Json waarde() {
        wit();
        if (i >= t.size()) fout();
        Json j;
        const char c = t[i];
        if (c == '{') {
            j.soort = Json::object; ++i; wit();
            if (t[i] == '}') { ++i; return j; }
            for (;;) {
                wit();
                if (t[i] != '"') fout();
                auto k = tekst();
                wit();
                if (t[i] != ':') fout();
                ++i;
                j.o.emplace_back(std::move(k), waarde());
                wit();
                if (t[i] == ',') { ++i; continue; }
                if (t[i] == '}') { ++i; return j; }
                fout();
            }
        }
        if (c == '[') {
            j.soort = Json::lijst; ++i; wit();
            if (t[i] == ']') { ++i; return j; }
            for (;;) {
                j.a.push_back(waarde());
                wit();
                if (t[i] == ',') { ++i; continue; }
                if (t[i] == ']') { ++i; return j; }
                fout();
            }
        }
        if (c == '"') { j.soort = Json::tekst; j.s = tekst(); return j; }
        if (t.compare(i, 4, "true") == 0) { i += 4; j.soort = Json::getal; j.g = 1; return j; }
        if (t.compare(i, 5, "false") == 0) { i += 5; j.soort = Json::getal; j.g = 0; return j; }
        if (t.compare(i, 4, "null") == 0) { i += 4; return j; }
        // Het hele getal (een exacte decimale tekst kan lang zijn).
        std::size_t n = 0;
        while (i + n < t.size() && std::string_view("+-0123456789.eE").find(t[i + n]) != std::string_view::npos) ++n;
        const std::string getal(t.substr(i, n));
        char* eind = nullptr;
        j.g = std::strtod(getal.c_str(), &eind);
        if (eind == getal.c_str()) fout();
        i += std::size_t(eind - getal.c_str());
        j.soort = Json::getal;
        return j;
    }
};

}

Json lees_json(std::string_view tekst) {
    Lezer l{tekst};
    return l.waarde();
}

// ---------------------------------------------------------------- recept
Beweging lees_beweging(const Json& j) {
    Beweging b;
    if (j.soort != Json::lijst || j.size() < 2 || j[0].soort != Json::tekst) weiger("recept: beweging");
    const auto& s = j[0].s;
    if (s == "schuif") {
        b.soort = Beweging::schuif; b.d = j[1].v3();
        // Invoer één keer op het rooster van de richtingen (zoals de API): een component onder 1e-12 van de grootste
        // is de ruis van een hoekfunctie bij een rechte hoek (cos 90° = 6e-17) en wordt exact nul.
        const double m = std::max({std::abs(b.d[0]), std::abs(b.d[1]), std::abs(b.d[2])});
        for (int i = 0; i < 3; ++i) if (std::abs(b.d[i]) <= 1e-12*m) b.d[i] = 0;
        return b;
    }
    if (s == "draai" || s == "schroef") {
        const Json& o = j[1];
        const Json* as = o.veld("as");
        if (!as || as->size() != 2) weiger("recept: as");
        if (!o.veld("van") || !o.veld("tot") || !(norm((*as)[1].v3())>0)) weiger("onvolledige draaibeweging");
        b.p = (*as)[0].v3(); b.as = eenheid((*as)[1].v3());
        b.van = o.veld("van")->num() * PI / 180;
        b.tot = o.veld("tot")->num() * PI / 180;
        b.soort = s == "draai" ? Beweging::draai : Beweging::schroef;
        if (b.soort == Beweging::schroef) {
            if (!o.veld("spoed")) weiger("spoed ontbreekt");
            b.spoed = o.veld("spoed")->num();
            if (auto q=o.veld("groei")) b.groei=q->num();
            if (auto q=o.veld("uitloop")) b.uitloop=q->num();
        }
        return b;
    }
    weiger("recept: onbekende beweging " + s);
}

} // namespace wkern::swept10
