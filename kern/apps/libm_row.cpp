// Helper for proeven/kern/wisproef.py: evaluates a function of wkern::dmath (or, for comparison, the
// platform's) over a row of arguments.
//
//   wkern_wisrij <function> <in.bin> <out.bin> [std]   in: n (or 2n, 3n) doubles, out: n doubles
//   wkern_wisrij time <function> <in.bin> [std]        nanoseconds per call
// For sin and cos the first form also checks that dmath::sincos gives the same bits (exit code 3 if not).
//
// Functions: sin cos tan asin acos atan atan2 hypot hypot3 exp exp2 log log2 log1p pow cbrt asinh atanh.
// Functions of two and three arguments read the arguments one after another per case.
#include "core/libm.h"

#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <fstream>
#include <string>
#include <vector>

namespace {

struct Function {
    const char* name;
    int arity;
    double (*w1)(double);
    double (*s1)(double);
    double (*w2)(double, double);
    double (*s2)(double, double);
    double (*w3)(double, double, double);
    double (*s3)(double, double, double);
};

#define ONE(f) {#f, 1, [](double x) { return dmath::f(x); }, [](double x) { return std::f(x); }, nullptr, nullptr, nullptr, nullptr}
#define TWO(f) {#f, 2, nullptr, nullptr, [](double x, double y) { return dmath::f(x, y); }, [](double x, double y) { return std::f(x, y); }, nullptr, nullptr}

const Function FUNCTIONS[] = {
    ONE(sin),   ONE(cos),  ONE(tan),  ONE(asin), ONE(acos),  ONE(atan),  TWO(atan2), TWO(hypot),
    {"hypot3", 3, nullptr, nullptr, nullptr, nullptr,
     [](double x, double y, double z) { return dmath::hypot(x, y, z); },
     [](double x, double y, double z) { return std::hypot(x, y, z); }},
    ONE(exp),   ONE(exp2), ONE(log),  ONE(log2), ONE(log1p), TWO(pow),  ONE(cbrt),   ONE(asinh),
    ONE(atanh)};

const Function* find(const std::string& name) {
    for (const auto& f : FUNCTIONS)
        if (name == f.name) return &f;
    return nullptr;
}

std::vector<double> read(const char* path) {
    std::ifstream f(path, std::ios::binary | std::ios::ate);
    std::vector<double> v(f ? size_t(f.tellg()) / sizeof(double) : 0);
    f.seekg(0);
    f.read(reinterpret_cast<char*>(v.data()), std::streamsize(v.size() * sizeof(double)));
    return v;
}

void calc(const Function& f, bool platform, const std::vector<double>& in, std::vector<double>& out) {
    const size_t n = in.size() / f.arity;
    out.resize(n);
    for (size_t i = 0; i < n; ++i) {
        const double* a = &in[i * f.arity];
        if (f.arity == 1) out[i] = platform ? f.s1(a[0]) : f.w1(a[0]);
        else if (f.arity == 2) out[i] = platform ? f.s2(a[0], a[1]) : f.w2(a[0], a[1]);
        else out[i] = platform ? f.s3(a[0], a[1], a[2]) : f.w3(a[0], a[1], a[2]);
    }
}

} // namespace

int main(int argc, char** argv) {
    if (argc >= 4 && std::string(argv[1]) == "time") {
        const Function* f = find(argv[2]);
        if (!f) return 2;
        const bool platform = argc > 4 && std::string(argv[4]) == "std";
        const auto in = read(argv[3]);
        std::vector<double> out;
        calc(*f, platform, in, out);  // warm-up
        double best = 1e300, validation = 0;
        for (int r = 0; r < 7; ++r) {
            const auto t0 = std::chrono::steady_clock::now();
            calc(*f, platform, in, out);
            const auto t1 = std::chrono::steady_clock::now();
            const double ns = std::chrono::duration<double, std::nano>(t1 - t0).count() / out.size();
            if (ns < best) best = ns;
            validation += out[r % out.size()];
        }
        std::printf("%.2f %g\n", best, validation);
        return 0;
    }
    if (argc < 4) {
        std::fprintf(stderr, "usage: wkern_wisrij <function> <in.bin> <out.bin> [std]\n");
        return 2;
    }
    const Function* f = find(argv[1]);
    if (!f) {
        std::fprintf(stderr, "unknown function %s\n", argv[1]);
        return 2;
    }
    const bool platform = argc > 4 && std::string(argv[4]) == "std";
    const auto in = read(argv[2]);
    std::vector<double> out;
    calc(*f, platform, in, out);
    if (!platform && (f == find("sin") || f == find("cos")))
        for (size_t i = 0; i < in.size(); ++i) {
            const auto both = dmath::sincos(in[i]);
            if (std::memcmp(f == find("sin") ? &both.s : &both.c, &out[i], sizeof(double)) != 0) {
                std::fprintf(stderr, "sincos(%.17g) differs from %s\n", in[i], f->name);
                return 3;
            }
        }
    std::ofstream o(argv[3], std::ios::binary);
    o.write(reinterpret_cast<const char*>(out.data()), std::streamsize(out.size() * sizeof(double)));
    return o ? 0 : 1;
}
