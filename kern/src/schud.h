#pragma once
// Schudtoets: met WKERN_SCHUD=<zaad> (een geheel getal) worden lijsten waarvan de volgorde de uitkomst
// niet mag veranderen in een andere, vaste volgorde doorlopen (Fisher-Yates met splitmix64). Zo valt op
// waar een uitkomst toch van de volgorde afhangt (een warme start, een som in de volgorde van een lijst).
// Zonder de variabele verandert er niets.
#include <cstdint>
#include <cstdlib>
#include <numeric>
#include <string>
#include <vector>

namespace wkern::schud {
struct Staat {
    bool aan=false;
    std::uint64_t s=0;
    Staat() {
        if (const char* z=std::getenv("WKERN_SCHUD"); z && *z) { aan=true; s=std::strtoull(z,nullptr,10)*0x9e3779b97f4a7c15ULL+1; }
    }
    std::uint64_t volgende() {
        std::uint64_t z=(s+=0x9e3779b97f4a7c15ULL);
        z=(z^(z>>30))*0xbf58476d1ce4e5b9ULL;
        z=(z^(z>>27))*0x94d049bb133111ebULL;
        return z^(z>>31);
    }
};
inline Staat& staat() { static thread_local Staat s; return s; }
inline bool aan() { return staat().aan; }
// Een volgorde 0..n-1: oplopend, of geschud als de toets aan staat.
inline std::vector<std::size_t> volgorde(std::size_t n) {
    std::vector<std::size_t> v(n);
    std::iota(v.begin(),v.end(),std::size_t(0));
    if (aan()) for (std::size_t i=n;i>1;--i) std::swap(v[i-1],v[std::size_t(staat().volgende()%i)]);
    return v;
}
inline bool munt() { return aan() && (staat().volgende()&1); }
}
