// Recipes of body sweeps and the separate scale test for spline bars.
#include "sweep/swept.h"
#include "sweep/swept_internal.h"
#include "sweep/swept_family.h"
#include <algorithm>
#include <cstdlib>
#include <string>
#include <string_view>
#include "core/instr.h"

namespace wkern::swept10 {

// ---------------------------------------------------------------- JSON
const Json* Json::field(std::string_view k) const {
    for (auto& [n, w] : o) if (n == k) return &w;
    return nullptr;
}
const Json& Json::operator[](std::size_t i) const {
    if (kind != list || i >= a.size()) refuse("recipe: list too short");
    return a[i];
}
double Json::num() const {
    if (kind != number) refuse("recipe: number expected");
    return g;
}
V3 Json::v3() const {
    if (kind != list || a.size() != 3) refuse("recipe: point expected");
    return {a[0].num(), a[1].num(), a[2].num()};
}

namespace {
struct Reader {
    std::string_view t;
    std::size_t i = 0;
    void white() { while (i < t.size() && (t[i] == ' ' || t[i] == '\n' || t[i] == '\r' || t[i] == '\t')) ++i; }
    [[noreturn]] void error() { refuse("recipe: invalid JSON"); }
    std::string text() {
        std::string s;
        ++i;
        while (i < t.size() && t[i] != '"') {
            if (t[i] == '\\') {
                ++i;
                if (i >= t.size()) error();
                if (t[i] == 'u') { s += '?'; i += 4; }
                else s += t[i] == 'n' ? '\n' : t[i];
            } else s += t[i];
            ++i;
        }
        if (i >= t.size()) error();
        ++i;
        return s;
    }
    Json value() {
        white();
        if (i >= t.size()) error();
        Json j;
        const char c = t[i];
        if (c == '{') {
            j.kind = Json::object; ++i; white();
            if (t[i] == '}') { ++i; return j; }
            for (;;) {
                white();
                if (t[i] != '"') error();
                auto k = text();
                white();
                if (t[i] != ':') error();
                ++i;
                j.o.emplace_back(std::move(k), value());
                white();
                if (t[i] == ',') { ++i; continue; }
                if (t[i] == '}') { ++i; return j; }
                error();
            }
        }
        if (c == '[') {
            j.kind = Json::list; ++i; white();
            if (t[i] == ']') { ++i; return j; }
            for (;;) {
                j.a.push_back(value());
                white();
                if (t[i] == ',') { ++i; continue; }
                if (t[i] == ']') { ++i; return j; }
                error();
            }
        }
        if (c == '"') { j.kind = Json::text; j.s = text(); return j; }
        if (t.compare(i, 4, "true") == 0) { i += 4; j.kind = Json::number; j.g = 1; j.s = "true"; return j; }
        if (t.compare(i, 5, "false") == 0) { i += 5; j.kind = Json::number; j.g = 0; j.s = "false"; return j; }
        if (t.compare(i, 4, "null") == 0) { i += 4; return j; }
        // The whole number (an exact decimal text can be long).
        std::size_t n = 0;
        while (i + n < t.size() && std::string_view("+-0123456789.eE").find(t[i + n]) != std::string_view::npos) ++n;
        const std::string number(t.substr(i, n));
        char* end = nullptr;
        j.g = std::strtod(number.c_str(), &end);
        if (end == number.c_str()) error();
        i += std::size_t(end - number.c_str());
        j.kind = Json::number;
        return j;
    }
};

}

Json read_json(std::string_view text) {
    Reader l{text};
    return l.value();
}

// ---------------------------------------------------------------- recipe
Motion read_motion(const Json& j) {
    Motion b;
    if (j.kind != Json::list || j.size() < 2 || j[0].kind != Json::text) refuse("recipe: motion");
    const auto& s = j[0].s;
    if (s == "translate") {
        b.kind = Motion::shift; b.d = j[1].v3();
        // Input once onto the grid of directions (like the API): a component below 1e-12 of the largest is the noise
        // of a trigonometric function at a right angle (cos 90° = 6e-17) and becomes exactly zero.
        const double m = std::max({instr::abs(b.d[0]), instr::abs(b.d[1]), instr::abs(b.d[2])});
        for (int i = 0; i < 3; ++i) if (instr::abs(b.d[i]) <= 1e-12*m) b.d[i] = 0;
        return b;
    }
    if (s == "rotate" || s == "screw") {
        const Json& o = j[1];
        const Json* axis = o.field("axis");
        if (!axis || axis->size() != 2) refuse("recipe: axis");
        if (!o.field("from") || !o.field("to") || !(norm((*axis)[1].v3())>0)) refuse("incomplete rotation");
        b.p = (*axis)[0].v3(); b.axis = unit((*axis)[1].v3());
        b.given[0] = o.field("from")->num(); b.given[1] = o.field("to")->num();
        b.from = b.given[0] * PI / 180;
        b.until = b.given[1] * PI / 180;
        b.kind = s == "rotate" ? Motion::rotate : Motion::screw;
        if (b.kind == Motion::screw) {
            if (!o.field("pitch")) refuse("pitch missing");
            b.pitch = o.field("pitch")->num();
            if (auto q=o.field("growth")) b.grow=q->num();
            if (auto q=o.field("runout")) b.runout=q->num();
        }
        return b;
    }
    refuse("recipe: unknown motion " + s);
}

} // namespace wkern::swept10
