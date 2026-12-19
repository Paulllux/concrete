// Hulpprogramma voor proeven/kern/wisproef.py: rekent een functie van wkern::wis (of ter
// vergelijking die van het platform) uit over een rij argumenten.
//
//   wkern_wisrij <functie> <in.bin> <uit.bin> [std]    in: n (of 2n, 3n) doubles, uit: n doubles
//   wkern_wisrij tijd <functie> <in.bin> [std]         nanoseconden per aanroep
//
// Functies: sin cos tan asin acos atan atan2 hypot hypot3 exp exp2 log log2 log1p pow cbrt
// asinh atanh. Twee- en drieargumentfuncties lezen de argumenten na elkaar per geval.
#include "wis.h"

#include <chrono>
#include <cmath>
#include <cstdio>
#include <fstream>
#include <string>
#include <vector>

namespace {

struct Functie {
    const char* naam;
    int ariteit;
    double (*w1)(double);
    double (*s1)(double);
    double (*w2)(double, double);
    double (*s2)(double, double);
    double (*w3)(double, double, double);
    double (*s3)(double, double, double);
};

#define EEN(f) {#f, 1, [](double x) { return wis::f(x); }, [](double x) { return std::f(x); }, nullptr, nullptr, nullptr, nullptr}
#define TWEE(f) {#f, 2, nullptr, nullptr, [](double x, double y) { return wis::f(x, y); }, [](double x, double y) { return std::f(x, y); }, nullptr, nullptr}

const Functie FUNCTIES[] = {
    EEN(sin),   EEN(cos),  EEN(tan),  EEN(asin), EEN(acos),  EEN(atan),  TWEE(atan2), TWEE(hypot),
    {"hypot3", 3, nullptr, nullptr, nullptr, nullptr,
     [](double x, double y, double z) { return wis::hypot(x, y, z); },
     [](double x, double y, double z) { return std::hypot(x, y, z); }},
    EEN(exp),   EEN(exp2), EEN(log),  EEN(log2), EEN(log1p), TWEE(pow),  EEN(cbrt),   EEN(asinh),
    EEN(atanh)};

const Functie* zoek(const std::string& naam) {
    for (const auto& f : FUNCTIES)
        if (naam == f.naam) return &f;
    return nullptr;
}

std::vector<double> lees(const char* pad) {
    std::ifstream f(pad, std::ios::binary | std::ios::ate);
    std::vector<double> v(f ? size_t(f.tellg()) / sizeof(double) : 0);
    f.seekg(0);
    f.read(reinterpret_cast<char*>(v.data()), std::streamsize(v.size() * sizeof(double)));
    return v;
}

void reken(const Functie& f, bool platform, const std::vector<double>& in, std::vector<double>& uit) {
    const size_t n = in.size() / f.ariteit;
    uit.resize(n);
    for (size_t i = 0; i < n; ++i) {
        const double* a = &in[i * f.ariteit];
        if (f.ariteit == 1) uit[i] = platform ? f.s1(a[0]) : f.w1(a[0]);
        else if (f.ariteit == 2) uit[i] = platform ? f.s2(a[0], a[1]) : f.w2(a[0], a[1]);
        else uit[i] = platform ? f.s3(a[0], a[1], a[2]) : f.w3(a[0], a[1], a[2]);
    }
}

} // namespace

int main(int argc, char** argv) {
    if (argc >= 4 && std::string(argv[1]) == "tijd") {
        const Functie* f = zoek(argv[2]);
        if (!f) return 2;
        const bool platform = argc > 4 && std::string(argv[4]) == "std";
        const auto in = lees(argv[3]);
        std::vector<double> uit;
        reken(*f, platform, in, uit);  // opwarmen
        double beste = 1e300, controle = 0;
        for (int r = 0; r < 7; ++r) {
            const auto t0 = std::chrono::steady_clock::now();
            reken(*f, platform, in, uit);
            const auto t1 = std::chrono::steady_clock::now();
            const double ns = std::chrono::duration<double, std::nano>(t1 - t0).count() / uit.size();
            if (ns < beste) beste = ns;
            controle += uit[r % uit.size()];
        }
        std::printf("%.2f %g\n", beste, controle);
        return 0;
    }
    if (argc < 4) {
        std::fprintf(stderr, "gebruik: wkern_wisrij <functie> <in.bin> <uit.bin> [std]\n");
        return 2;
    }
    const Functie* f = zoek(argv[1]);
    if (!f) {
        std::fprintf(stderr, "onbekende functie %s\n", argv[1]);
        return 2;
    }
    const bool platform = argc > 4 && std::string(argv[4]) == "std";
    const auto in = lees(argv[2]);
    std::vector<double> uit;
    reken(*f, platform, in, uit);
    std::ofstream o(argv[3], std::ios::binary);
    o.write(reinterpret_cast<const char*>(uit.data()), std::streamsize(uit.size() * sizeof(double)));
    return o ? 0 : 1;
}
