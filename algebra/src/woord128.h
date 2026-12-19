#pragma once
// 128-bitbewerkingen op 64-bitwoorden. Met MSVC de intrinsics zelf; met gcc/clang dezelfde
// bewerkingen via unsigned __int128 (de compiler maakt er dezelfde mul/div/adc-instructies van).
#include <cstdint>
#if defined(_MSC_VER) && !defined(__clang__)
#include <intrin.h>
namespace algebra::woord {
inline unsigned char optel(unsigned char c,std::uint64_t a,std::uint64_t b,std::uint64_t* uit) { return _addcarry_u64(c,a,b,uit); }
inline unsigned char aftrek(unsigned char l,std::uint64_t a,std::uint64_t b,std::uint64_t* uit) { return _subborrow_u64(l,a,b,uit); }
inline std::uint64_t vermenigvuldig(std::uint64_t a,std::uint64_t b,std::uint64_t* hoog) { return _umul128(a,b,hoog); }
inline std::uint64_t deel(std::uint64_t hoog,std::uint64_t laag,std::uint64_t d,std::uint64_t* rest) { return _udiv128(hoog,laag,d,rest); }
inline unsigned hoogste_bit(std::uint64_t x) { unsigned long i; _BitScanReverse64(&i,x); return unsigned(i); }
inline unsigned laagste_bit(std::uint64_t x) { unsigned long i; _BitScanForward64(&i,x); return unsigned(i); }
}
#else
namespace algebra::woord {
using u128 = unsigned __int128;
inline unsigned char optel(unsigned char c,std::uint64_t a,std::uint64_t b,std::uint64_t* uit) {
    const u128 s = u128(a)+b+c;
    *uit = std::uint64_t(s);
    return (unsigned char)(s>>64);
}
// a - b - l met lenen (l is 0 of 1); geeft het nieuwe leenbit.
inline unsigned char aftrek(unsigned char l,std::uint64_t a,std::uint64_t b,std::uint64_t* uit) {
    const std::uint64_t d=a-b;
    *uit=d-l;
    return (unsigned char)((a<b) | (d<l));
}
inline std::uint64_t vermenigvuldig(std::uint64_t a,std::uint64_t b,std::uint64_t* hoog) {
    const u128 p = u128(a)*b;
    *hoog = std::uint64_t(p>>64);
    return std::uint64_t(p);
}
// Zoals _udiv128: het quotiënt moet in 64 bits passen (hoog < d).
inline std::uint64_t deel(std::uint64_t hoog,std::uint64_t laag,std::uint64_t d,std::uint64_t* rest) {
    const u128 n = (u128(hoog)<<64)|laag;
    *rest = std::uint64_t(n%d);
    return std::uint64_t(n/d);
}
inline unsigned hoogste_bit(std::uint64_t x) { return 63u-unsigned(__builtin_clzll(x)); }
inline unsigned laagste_bit(std::uint64_t x) { return unsigned(__builtin_ctzll(x)); }
}
#endif
