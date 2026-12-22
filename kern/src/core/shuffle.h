#pragma once
// Shuffle test: with WKERN_SHUFFLE=<seed> (an integer), lists whose order must not change the result are traversed in
// another fixed order (Fisher-Yates with splitmix64). This exposes results that still depend on the order (a warm
// start, a sum in list order). Without the variable nothing changes.
#include <cstdint>
#include <cstdlib>
#include <numeric>
#include <string>
#include <vector>

namespace wkern::shake {
struct State {
    bool on=false;
    std::uint64_t s=0;
    State() {
        if (const char* z=std::getenv("WKERN_SHUFFLE"); z && *z) { on=true; s=std::strtoull(z,nullptr,10)*0x9e3779b97f4a7c15ULL+1; }
    }
    std::uint64_t next() {
        std::uint64_t z=(s+=0x9e3779b97f4a7c15ULL);
        z=(z^(z>>30))*0xbf58476d1ce4e5b9ULL;
        z=(z^(z>>27))*0x94d049bb133111ebULL;
        return z^(z>>31);
    }
};
inline State& state() { static thread_local State s; return s; }
inline bool on() { return state().on; }
// An order 0..n-1: ascending, or shuffled when the test is on.
inline std::vector<std::size_t> order(std::size_t n) {
    std::vector<std::size_t> v(n);
    std::iota(v.begin(),v.end(),std::size_t(0));
    if (on()) for (std::size_t i=n;i>1;--i) std::swap(v[i-1],v[std::size_t(state().next()%i)]);
    return v;
}
inline bool coin() { return on() && (state().next()&1); }
}
