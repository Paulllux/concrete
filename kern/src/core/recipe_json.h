// Parameterized recipes (brep-bench SPEC, "A parameterized case"): the recipe of a case may have a block "parameters"
// (the public values) and "eisen" (requirements), and numbers as expressions ("=length/2"). The runner substitutes them
// from BREP_BENCH_PARAMS (a flat JSON object of numbers) and hands the kernel a plain recipe, which it builds and
// measures as always. ["als", "=condition", step] drops the step when the condition is 0.
//
// Input goes onto its grid once (substitute), per kind as the recipe declares it in "soorten" (default: a length): a
// count must be an integer; a length, an angle (degrees) and a ratio are exactly the decimal text given (the shortest
// text of a double, no further rounding). A coarser grid changes the shape measurably: a length on 1e-6 mm or an angle
// on 1e-9 degree silently gave sizes wrong at 1e-6. After that the substitution computes exactly (rationally) as long
// as an expression asks only for rational operations on exact numbers (+ - * /, integer powers, min, max, abs,
// comparisons, sind/cosd/tand of an angle with a rational value, the root of a square): two mathematically equal
// expressions give the same exact decimal text (-L/2 + L is exactly L/2). A result that needs a transcendental function
// (or is not a finite decimal fraction) becomes the double (one rounding).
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
#include "core/libm.h"

namespace wkern::parameters {

struct W {
    char kind = 0;                                   // '{' '[' '"' '#' (number as text) 'l' (literal)
    std::string s;
    std::vector<W> a;
    std::vector<std::pair<std::string,W>> o;
    const W* field(const std::string& k) const { for (auto& [n,w] : o) if (n == k) return &w; return nullptr; }
};

// The operations ("ops") of the case with this name, if its first operation belongs to this route.
inline const W* route_ops(const W& list, const std::string& name, std::string_view route) {
    for (const auto& g : list.a) {
        const auto* id = g.field("naam");
        const auto* ops = g.field("ops");
        if (!id || id->s != name || !ops || ops->a.empty()) continue;
        const auto& op = ops->a.front().a;
        if (!op.empty() && op[0].s == route) return ops;
    }
    return nullptr;
}

struct Reader {
    const std::string& t; std::size_t i = 0;
    void blank() { while (i < t.size() && (t[i] == ' ' || t[i] == '\n' || t[i] == '\r' || t[i] == '\t')) ++i; }
    std::string text() {
        std::string s; ++i;
        while (i < t.size() && t[i] != '"') {
            if (t[i] == '\\' && i + 1 < t.size()) { s += t[i]; ++i; }
            s += t[i++];
        }
        ++i;
        return s;
    }
    W value() {
        blank();
        if (i >= t.size()) throw std::runtime_error("parameters: end of text");
        W w;
        if (t[i] == '{') {
            w.kind = '{'; ++i; blank();
            if (t[i] == '}') { ++i; return w; }
            for (;;) {
                blank(); auto k = text(); blank(); ++i;   // ':'
                w.o.push_back({k,value()}); blank();
                if (t[i] == ',') { ++i; continue; }
                ++i; break;
            }
        } else if (t[i] == '[') {
            w.kind = '['; ++i; blank();
            if (t[i] == ']') { ++i; return w; }
            for (;;) {
                w.a.push_back(value()); blank();
                if (t[i] == ',') { ++i; continue; }
                ++i; break;
            }
        } else if (t[i] == '"') { w.kind = '"'; w.s = text(); }
        else if (t[i] == '-' || (t[i] >= '0' && t[i] <= '9')) {
            w.kind = '#';
            const auto b = i;
            while (i < t.size() && std::string_view("+-0123456789.eE").find(t[i]) != std::string_view::npos) ++i;
            w.s = t.substr(b,i - b);
        } else {
            w.kind = 'l';
            const auto b = i;
            while (i < t.size() && std::isalpha((unsigned char)t[i])) ++i;
            w.s = t.substr(b,i - b);
        }
        return w;
    }
};

inline void write(const W& w, std::string& u) {
    switch (w.kind) {
    case '{': {
        u += '{';
        bool first = true;
        for (auto& [k,v] : w.o) { if (!first) u += ','; first = false; u += '"' + k + "\":"; write(v,u); }
        u += '}'; break;
    }
    case '[': {
        u += '[';
        for (std::size_t i = 0; i < w.a.size(); ++i) { if (i) u += ','; write(w.a[i],u); }
        u += ']'; break;
    }
    case '"': u += '"' + w.s + '"'; break;
    default: u += w.s;
    }
}

// shortest fixed notation that reads back exactly
inline std::string number_text(double x) {
    if (!std::isfinite(x)) throw std::runtime_error("parameters: expression not finite");
    char b[512];
    auto r = std::to_chars(b,b + sizeof b,x,std::chars_format::fixed);
    if (r.ec != std::errc()) throw std::runtime_error("parameters: number cannot be written");
    return std::string(b,r.ptr);
}

// expressions: + - * / ** ( ) , comparisons, and/or/not, functions, names
struct Calculator {
    const std::map<std::string,double>& names;
    std::string t; std::size_t i = 0;
    void blank() { while (i < t.size() && t[i] == ' ') ++i; }
    bool take(const char* s) {
        blank();
        const std::size_t n = std::char_traits<char>::length(s);
        if (t.compare(i,n,s) == 0) {
            // word operators not inside a name
            if (std::isalpha((unsigned char)s[0]) && i + n < t.size() && (std::isalnum((unsigned char)t[i+n]) || t[i+n] == '_')) return false;
            i += n; return true;
        }
        return false;
    }
    double or_() { double x = en(); while (take("or")) { const double y = en(); x = (x != 0 || y != 0); } return x; }
    double en() { double x = negated(); while (take("and")) { const double y = negated(); x = (x != 0 && y != 0); } return x; }
    double negated() { if (take("not")) return negated() == 0; return compare(); }
    double compare() {
        double x = sum();
        for (;;) {
            if (take("<=")) x = x <= sum(); else if (take(">=")) x = x >= sum();
            else if (take("==")) x = x == sum(); else if (take("!=")) x = x != sum();
            else if (take("<")) x = x < sum(); else if (take(">")) x = x > sum();
            else return x;
        }
    }
    double sum() {
        double x = prod();
        for (;;) { if (take("+")) x += prod(); else if (take("-")) x -= prod(); else return x; }
    }
    double prod() {
        double x = one();
        for (;;) {
            blank();
            if (t.compare(i,2,"**") == 0) return x;           // power binds tighter, see one()
            if (take("*")) x *= one(); else if (take("/")) x /= one(); else return x;
        }
    }
    double one() {
        if (take("-")) return -one();
        if (take("+")) return one();
        double x = atom();
        if (take("**")) x = dmath::pow(x,one());
        return x;
    }
    double atom() {
        blank();
        if (i >= t.size()) throw std::runtime_error("parameters: expression ends too early");
        if (t[i] == '(') { ++i; const double x = or_(); if (!take(")")) throw std::runtime_error("parameters: missing )"); return x; }
        if (std::isdigit((unsigned char)t[i]) || t[i] == '.') {
            const auto b = i;
            while (i < t.size() && (std::isdigit((unsigned char)t[i]) || t[i] == '.' || t[i] == 'e' || t[i] == 'E' ||
                                   ((t[i] == '-' || t[i] == '+') && (t[i-1] == 'e' || t[i-1] == 'E')))) ++i;
            return std::stod(t.substr(b,i - b));
        }
        const auto b = i;
        while (i < t.size() && (std::isalnum((unsigned char)t[i]) || t[i] == '_')) ++i;
        const auto name = t.substr(b,i - b);
        if (name.empty()) throw std::runtime_error("parameters: unexpected character in expression");
        if (take("(")) {
            std::vector<double> arg;
            if (!take(")")) { do arg.push_back(or_()); while (take(",")); if (!take(")")) throw std::runtime_error("parameters: missing )"); }
            auto one_arg = [&]() { if (arg.size() != 1) throw std::runtime_error("parameters: " + name + " takes one argument"); return arg[0]; };
            const double gr = 3.14159265358979323846/180;
            if (name == "sqrt") return std::sqrt(one_arg());
            if (name == "sin") return dmath::sin(one_arg());
            if (name == "cos") return dmath::cos(one_arg());
            if (name == "tan") return dmath::tan(one_arg());
            if (name == "asin") return dmath::asin(one_arg());
            if (name == "acos") return dmath::acos(one_arg());
            if (name == "atan") return dmath::atan(one_arg());
            if (name == "sind") return dmath::sin(one_arg()*gr);
            if (name == "cosd") return dmath::cos(one_arg()*gr);
            if (name == "tand") return dmath::tan(one_arg()*gr);
            if (name == "degrees") return one_arg()/gr;
            if (name == "radians") return one_arg()*gr;
            if (name == "abs") return std::abs(one_arg());
            if (name == "atan2" && arg.size() == 2) return dmath::atan2(arg[0],arg[1]);
            if ((name == "min" || name == "max") && !arg.empty()) {
                double x = arg[0];
                for (double y : arg) x = name == "min" ? std::min(x,y) : std::max(x,y);
                return x;
            }
            throw std::runtime_error("parameters: unknown function " + name);
        }
        if (name == "pi") return 3.14159265358979323846;
        auto it = names.find(name);
        if (it == names.end()) throw std::runtime_error("parameters: unknown name " + name);
        return it->second;
    }
    double calc(const std::string& s) {
        t = s; i = 0;
        const double x = or_();
        blank();
        if (i != t.size()) throw std::runtime_error("parameters: rest after expression: " + t.substr(i));
        return x;
    }
};

inline void fill(W& w, Calculator& r) {
    if (w.kind == '"' && !w.s.empty() && w.s[0] == '=') { w.kind = '#'; w.s = number_text(r.calc(w.s.substr(1))); return; }
    if (w.kind == '{') { for (auto& [k,v] : w.o) fill(v,r); return; }
    if (w.kind != '[') return;
    std::vector<W> created;
    for (auto& x : w.a) {
        if (x.kind == '[' && x.a.size() == 3 && x.a[0].kind == '"' && x.a[0].s == "als") {
            fill(x.a[1],r);
            if (x.a[1].kind != '#' || std::stod(x.a[1].s) == 0) continue;
            W step = x.a[2];
            fill(step,r);
            created.push_back(std::move(step));
            continue;
        }
        fill(x,r);
        created.push_back(std::move(x));
    }
    w.a = std::move(created);
}

// ---------------------------------------------------------------- exact substitution (substitute)
// A number from an expression: exact (a fraction) or only a double.
struct Number {
    bool exact = false;
    algebra::Fraction q;
    double d = 0;
};
inline Number exact_number(algebra::Fraction q) { Number g; g.d = q.value(); g.q = std::move(q); g.exact = true; return g; }
inline Number raw_number(double d) { Number g; g.d = d; return g; }
inline algebra::BigInt power10(int n) { algebra::BigInt t(1); for (int i = 0; i < n; ++i) t = t * 10; return t; }

// Significant digits of a number text (leading and trailing zeros do not count).
inline std::size_t significant_digits(std::string_view t) {
    std::string digits;
    for (char c : t.substr(0,t.find_first_of("eE"))) if (c >= '0' && c <= '9') digits += c;
    const auto first = digits.find_first_not_of('0');
    return first == digits.npos ? 0 : digits.find_last_not_of('0') - first + 1;
}

// A number text (fixed or scientific notation, like JSON) as an exact fraction. Up to 15 significant digits the text
// itself is the value. A text with more digits is a double written out (IEEE 754: every decimal of 15 digits survives
// the trip through a double, 17 digits identify every double), so its value is that double, exactly (a dyadic
// fraction). Relations that hold between the doubles, such as 2 r = w, then hold exactly; between their shortest
// texts they are off by an ulp. No grid and no tolerance.
inline algebra::Fraction fraction_from_text(std::string_view t) {
    if (significant_digits(t) > 15) {
        double x = 0;
        const auto begin = t.data() + (t.front() == '+');
        const auto r = std::from_chars(begin,t.data() + t.size(),x);
        if (r.ec != std::errc() || r.ptr != t.data() + t.size())
            throw std::runtime_error("parameters: not a number: " + std::string(t));
        int e = 0;
        const auto m = static_cast<std::int64_t>(std::ldexp(std::frexp(x,&e),53)); // exact: 53 bits
        algebra::BigInt power(1);
        for (int i = std::abs(e - 53); i > 0; --i) power = power * 2;
        return e >= 53 ? algebra::Fraction(algebra::BigInt(m) * power) : algebra::Fraction(algebra::BigInt(m),power);
    }
    const auto e = t.find_first_of("eE");
    std::string digits(t.substr(0,e));
    long long exp = 0;
    if (e != std::string_view::npos) {
        auto r = t.substr(e + 1);
        if (!r.empty() && r.front() == '+') r.remove_prefix(1);
        if (std::from_chars(r.data(),r.data() + r.size(),exp).ec != std::errc() || exp < -400 || exp > 400)
            throw std::runtime_error("parameters: invalid exponent in " + std::string(t));
    }
    const auto point = digits.find('.');
    if (point != std::string::npos) { exp -= static_cast<long long>(digits.size() - point - 1); digits.erase(point,1); }
    if (digits.empty() || digits == "-" || digits == "+") throw std::runtime_error("parameters: not a number: " + std::string(t));
    algebra::BigInt numerator = algebra::BigInt::read(digits);
    if (exp >= 0) return algebra::Fraction(numerator * power10(int(exp)));
    return algebra::Fraction(numerator,power10(int(-exp)));
}

// On the grid 10^-n: the nearest multiple, ties away from zero (exact).
inline algebra::Fraction on_grid(const algebra::Fraction& x, int n) {
    const algebra::BigInt m = power10(n);
    const algebra::BigInt t = x.t * m * 2, nn = x.n * 2;
    // round(t / nn) with t/nn = x * m: (2 x m n + n) div (2 n) for positive, mirrored for negative
    const bool min = t.sign() < 0;
    const algebra::BigInt a = min ? -t : t;
    algebra::BigInt k = (a + x.n) / nn;
    if (min) k = -k;
    return algebra::Fraction(k,m);
}

// Exact decimal text if the denominator is 2^a 5^b and at most maxdec decimals are needed; otherwise empty.
inline std::optional<std::string> decimal_text(const algebra::Fraction& q, int maxdec = 18) {
    algebra::BigInt n = q.n;
    int a = 0, b = 0;
    const algebra::BigInt two(2), five(5);
    while ((n % two).sign() == 0) { n = n / two; ++a; }
    while ((n % five).sign() == 0) { n = n / five; ++b; }
    if (algebra::compare(n,algebra::BigInt(1)) != 0) return std::nullopt;
    const int m = std::max(a,b);
    if (m > maxdec) return std::nullopt;
    const algebra::BigInt t = q.t * power10(m) / q.n;
    const bool min = t.sign() < 0;
    std::string s = (min ? -t : t).text();
    if (m > 0) {
        if (int(s.size()) <= m) s.insert(0,std::size_t(m + 1 - int(s.size())),'0');
        s.insert(s.size() - std::size_t(m),".");
        while (s.back() == '0') s.pop_back();
        if (s.back() == '.') s.pop_back();
    }
    return (min ? "-" : "") + s;
}
// An exact result as exact decimal text (1100 decimals hold any double), otherwise the double.
inline std::string number_text(const Number& g) {
    if (g.exact) if (auto t = decimal_text(g.q,1100)) return *t;
    return number_text(g.d);
}

// The same expressions as Calculator, exact where possible.
struct ExactCalculator {
    const std::map<std::string,Number>& names;
    std::string t; std::size_t i = 0;
    using B = algebra::Fraction;
    void blank() { while (i < t.size() && t[i] == ' ') ++i; }
    bool take(const char* s) {
        blank();
        const std::size_t n = std::char_traits<char>::length(s);
        if (t.compare(i,n,s) == 0) {
            if (std::isalpha((unsigned char)s[0]) && i + n < t.size() && (std::isalnum((unsigned char)t[i+n]) || t[i+n] == '_')) return false;
            i += n; return true;
        }
        return false;
    }
    static bool truthy(const Number& g) { return g.exact ? g.q.sign() != 0 : g.d != 0; }
    static Number bool_number(bool b) { return exact_number(B(b ? 1 : 0)); }
    static int compare_g(const Number& a, const Number& b) {
        if (a.exact && b.exact) return algebra::compare(a.q,b.q);
        return a.d < b.d ? -1 : a.d > b.d ? 1 : 0;
    }
    Number or_() { Number x = en(); while (take("or")) { const Number y = en(); x = bool_number(truthy(x) || truthy(y)); } return x; }
    Number en() { Number x = negated(); while (take("and")) { const Number y = negated(); x = bool_number(truthy(x) && truthy(y)); } return x; }
    Number negated() { if (take("not")) return bool_number(!truthy(negated())); return compare(); }
    Number compare() {
        Number x = sum();
        for (;;) {
            if (take("<=")) x = bool_number(compare_g(x,sum()) <= 0); else if (take(">=")) x = bool_number(compare_g(x,sum()) >= 0);
            else if (take("==")) x = bool_number(compare_g(x,sum()) == 0); else if (take("!=")) x = bool_number(compare_g(x,sum()) != 0);
            else if (take("<")) x = bool_number(compare_g(x,sum()) < 0); else if (take(">")) x = bool_number(compare_g(x,sum()) > 0);
            else return x;
        }
    }
    static Number plus(const Number& a, const Number& b) { return a.exact && b.exact ? exact_number(a.q + b.q) : raw_number(a.d + b.d); }
    static Number min_(const Number& a, const Number& b) { return a.exact && b.exact ? exact_number(a.q - b.q) : raw_number(a.d - b.d); }
    static Number mul(const Number& a, const Number& b) { return a.exact && b.exact ? exact_number(a.q * b.q) : raw_number(a.d * b.d); }
    static Number part(const Number& a, const Number& b) {
        if (a.exact && b.exact) {
            if (b.q.sign() == 0) throw std::runtime_error("parameters: division by zero");
            return exact_number(a.q / b.q);
        }
        return raw_number(a.d / b.d);
    }
    Number sum() {
        Number x = prod();
        for (;;) { if (take("+")) x = plus(x,prod()); else if (take("-")) x = min_(x,prod()); else return x; }
    }
    Number prod() {
        Number x = one();
        for (;;) {
            blank();
            if (t.compare(i,2,"**") == 0) return x;
            if (take("*")) x = mul(x,one()); else if (take("/")) x = part(x,one()); else return x;
        }
    }
    static Number power(const Number& x, const Number& y) {
        if (x.exact && y.exact && algebra::compare(y.q.n,algebra::BigInt(1)) == 0 && y.q.t.bits() <= 7) {
            const long long e = static_cast<long long>(y.q.t.approximation());
            if (e < 0 && x.q.sign() == 0) throw std::runtime_error("parameters: division by zero");
            B r(1);
            for (long long k = 0; k < (e < 0 ? -e : e); ++k) r = r * x.q;
            return exact_number(e < 0 ? B(1) / r : r);
        }
        return raw_number(dmath::pow(x.d,y.d));
    }
    Number one() {
        if (take("-")) { const Number x = one(); return x.exact ? exact_number(-x.q) : raw_number(-x.d); }
        if (take("+")) return one();
        Number x = atom();
        if (take("**")) x = power(x,one());
        return x;
    }
    // sind and cosd (degrees) with a rational value: multiples of 30 degrees (sin), 60 degrees (cos) and 90.
    static std::optional<B> sind_exact(const Number& x) {
        if (!x.exact) return std::nullopt;
        const B k = x.q / B(30);
        if (algebra::compare(k.n,algebra::BigInt(1)) != 0) return std::nullopt;
        const algebra::BigInt r = k.t % algebra::BigInt(12);
        long long j = static_cast<long long>(r.approximation());
        if (j < 0) j += 12;
        static constexpr int table[12][2] = {{0,1},{1,2},{0,0},{1,1},{0,0},{1,2},{0,1},{-1,2},{0,0},{-1,1},{0,0},{-1,2}};
        if (table[j][1] == 0) return std::nullopt;  // sin 60 and relatives: irrational
        return B(table[j][0],table[j][1]);
    }
    static std::optional<B> cosd_exact(const Number& x) {
        if (!x.exact) return std::nullopt;
        return sind_exact(exact_number(B(90) - x.q));
    }
    Number atom() {
        blank();
        if (i >= t.size()) throw std::runtime_error("parameters: expression ends too early");
        if (t[i] == '(') { ++i; const Number x = or_(); if (!take(")")) throw std::runtime_error("parameters: missing )"); return x; }
        if (std::isdigit((unsigned char)t[i]) || t[i] == '.') {
            const auto b = i;
            while (i < t.size() && (std::isdigit((unsigned char)t[i]) || t[i] == '.' || t[i] == 'e' || t[i] == 'E' ||
                                   ((t[i] == '-' || t[i] == '+') && (t[i-1] == 'e' || t[i-1] == 'E')))) ++i;
            return exact_number(fraction_from_text(t.substr(b,i - b)));
        }
        const auto b = i;
        while (i < t.size() && (std::isalnum((unsigned char)t[i]) || t[i] == '_')) ++i;
        const auto name = t.substr(b,i - b);
        if (name.empty()) throw std::runtime_error("parameters: unexpected character in expression");
        if (take("(")) {
            std::vector<Number> arg;
            if (!take(")")) { do arg.push_back(or_()); while (take(",")); if (!take(")")) throw std::runtime_error("parameters: missing )"); }
            auto one_arg = [&]() -> const Number& { if (arg.size() != 1) throw std::runtime_error("parameters: " + name + " takes one argument"); return arg[0]; };
            const double gr = 3.14159265358979323846/180;
            if (name == "sind") { if (auto q = sind_exact(one_arg())) return exact_number(*q); return raw_number(dmath::sin(one_arg().d*gr)); }
            if (name == "cosd") { if (auto q = cosd_exact(one_arg())) return exact_number(*q); return raw_number(dmath::cos(one_arg().d*gr)); }
            if (name == "tand") {
                const Number& x = one_arg();
                if (x.exact) {
                    // multiples of 45 degrees: 0, 1, (90: no value), -1
                    const B k = x.q / B(45);
                    if (algebra::compare(k.n,algebra::BigInt(1)) == 0) {
                        long long j = static_cast<long long>((k.t % algebra::BigInt(4)).approximation());
                        if (j < 0) j += 4;
                        if (j != 2) return exact_number(B(j == 0 ? 0 : j == 1 ? 1 : -1));
                    }
                }
                return raw_number(dmath::tan(x.d*gr));
            }
            if (name == "sqrt") {
                const Number& x = one_arg();
                if (x.exact && x.q.sign() >= 0) {
                    const algebra::BigInt a = x.q.t.root_floor(), c = x.q.n.root_floor();
                    if (algebra::compare(a*a,x.q.t) == 0 && algebra::compare(c*c,x.q.n) == 0) return exact_number(B(a,c));
                }
                return raw_number(std::sqrt(x.d));
            }
            if (name == "abs") { const Number& x = one_arg(); return x.exact ? exact_number(x.q.sign() < 0 ? -x.q : x.q) : raw_number(std::abs(x.d)); }
            if ((name == "min" || name == "max") && !arg.empty()) {
                Number x = arg[0];
                for (const Number& y : arg) {
                    const int v = compare_g(y,x);
                    if (name == "min" ? v < 0 : v > 0) x = y;
                }
                bool all = true;
                for (const Number& y : arg) all = all && y.exact;
                return all ? x : raw_number(x.d);
            }
            if (name == "sin") return raw_number(dmath::sin(one_arg().d));
            if (name == "cos") return raw_number(dmath::cos(one_arg().d));
            if (name == "tan") return raw_number(dmath::tan(one_arg().d));
            if (name == "asin") return raw_number(dmath::asin(one_arg().d));
            if (name == "acos") return raw_number(dmath::acos(one_arg().d));
            if (name == "atan") return raw_number(dmath::atan(one_arg().d));
            if (name == "degrees") return raw_number(one_arg().d/gr);
            if (name == "radians") return raw_number(one_arg().d*gr);
            if (name == "atan2" && arg.size() == 2) return raw_number(dmath::atan2(arg[0].d,arg[1].d));
            throw std::runtime_error("parameters: unknown function " + name);
        }
        if (name == "pi") return raw_number(3.14159265358979323846);
        auto it = names.find(name);
        if (it == names.end()) throw std::runtime_error("parameters: unknown name " + name);
        return it->second;
    }
    Number calc(const std::string& s) {
        t = s; i = 0;
        const Number x = or_();
        blank();
        if (i != t.size()) throw std::runtime_error("parameters: rest after expression: " + t.substr(i));
        return x;
    }
};

inline void fill(W& w, ExactCalculator& r) {
    if (w.kind == '"' && !w.s.empty() && w.s[0] == '=') { w.kind = '#'; w.s = number_text(r.calc(w.s.substr(1))); return; }
    if (w.kind == '{') { for (auto& [k,v] : w.o) fill(v,r); return; }
    if (w.kind != '[') return;
    std::vector<W> created;
    for (auto& x : w.a) {
        if (x.kind == '[' && x.a.size() == 3 && x.a[0].kind == '"' && x.a[0].s == "als") {
            const W& c = x.a[1];
            const bool take = c.kind == '"' && !c.s.empty() && c.s[0] == '=' ? ExactCalculator::truthy(r.calc(c.s.substr(1)))
                            : c.kind == '#' ? std::stod(c.s) != 0 : true;
            if (!take) continue;
            W step = x.a[2];
            fill(step,r);
            created.push_back(std::move(step));
            continue;
        }
        fill(x,r);
        created.push_back(std::move(x));
    }
    w.a = std::move(created);
}

// A parameter on the grid of its kind (see above).
inline Number on_grid_of(const std::string& name, const std::string& kind, const std::string& text) {
    const algebra::Fraction x = fraction_from_text(text);
    if (kind == "aantal") {
        if (algebra::compare(x.n,algebra::BigInt(1)) != 0) throw std::runtime_error("parameters: " + name + " is not an integer count");
        return exact_number(x);
    }
    if (kind == "lengte" || kind == "hoek" || kind == "verhouding") return exact_number(x);
    throw std::runtime_error("parameters: unknown kind " + kind + " for " + name);
}

// Empty if the case has no parameterized recipe; otherwise a bank with only the substituted recipe. error(reason) is
// called (and must throw) when a requirement does not hold.
template <class Error>
std::string substitute(const std::string& bank, const std::string& name, const std::string& params, Error error) {
    Reader lz{bank};
    W b = lz.value();
    for (auto& g : b.a) {
        const W* n = g.field("naam");
        if (!n || n->s != name) continue;
        const W* p = g.field("parameters");
        if (!p) return {};
        std::map<std::string,std::string> kinds;
        if (const W* s = g.field("soorten")) for (auto& [k,v] : s->o) kinds[k] = v.s;
        std::map<std::string,std::string> texts;
        for (auto& [k,v] : p->o) texts[k] = v.s;
        for (auto& [k,v] : kinds) if (!texts.count(k)) throw std::runtime_error("parameters: kind of an unknown parameter " + k);
        if (!params.empty()) {
            Reader lp{params};
            W e = lp.value();
            if (e.kind != '{') throw std::runtime_error("BREP_BENCH_PARAMS is not an object");
            for (auto& [k,v] : e.o) {
                if (v.kind != '#') throw std::runtime_error("BREP_BENCH_PARAMS: " + k + " is not a number");
                if (!texts.count(k)) error("unknown parameter " + k);
                texts[k] = v.s;
            }
        }
        std::map<std::string,Number> names;
        for (auto& [k,t] : texts) {
            const auto s = kinds.find(k);
            names[k] = on_grid_of(k,s == kinds.end() ? "lengte" : s->second,t);
        }
        ExactCalculator r{names};
        if (const W* requirements = g.field("eisen"))
            for (auto& e : requirements->a) if (!ExactCalculator::truthy(r.calc(e.a.at(0).s.substr(1)))) error(e.a.at(1).s);
        W copy = g;
        for (auto& [k,v] : copy.o) if (k == "ops") fill(v,r);
        std::string u = "[";
        write(copy,u);
        return u + "]";
    }
    return {};
}

} // namespace wkern::parameters
