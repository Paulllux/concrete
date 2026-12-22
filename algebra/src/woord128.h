#pragma once
// 128-bit operations on 64-bit words. MSVC uses the intrinsics; gcc/clang do the same operations
// via unsigned __int128 (the compiler emits the same mul/div/adc instructions).
#include <cstdint>
#if defined(_MSC_VER) && !defined(__clang__)
#include <intrin.h>
namespace algebra::word {
inline unsigned char add(unsigned char c,std::uint64_t a,std::uint64_t b,std::uint64_t* out) { return _addcarry_u64(c,a,b,out); }
inline unsigned char subtraction(unsigned char l,std::uint64_t a,std::uint64_t b,std::uint64_t* out) { return _subborrow_u64(l,a,b,out); }
inline std::uint64_t multiply(std::uint64_t a,std::uint64_t b,std::uint64_t* high) { return _umul128(a,b,high); }
inline std::uint64_t part(std::uint64_t high,std::uint64_t low,std::uint64_t d,std::uint64_t* rest) { return _udiv128(high,low,d,rest); }
inline unsigned highest_bit(std::uint64_t x) { unsigned long i; _BitScanReverse64(&i,x); return unsigned(i); }
inline unsigned lowest_bit(std::uint64_t x) { unsigned long i; _BitScanForward64(&i,x); return unsigned(i); }
}
#else
namespace algebra::word {
using u128 = unsigned __int128;
inline unsigned char add(unsigned char c,std::uint64_t a,std::uint64_t b,std::uint64_t* out) {
    const u128 s = u128(a)+b+c;
    *out = std::uint64_t(s);
    return (unsigned char)(s>>64);
}
// a - b - l with borrow (l is 0 or 1); returns the new borrow bit.
inline unsigned char subtraction(unsigned char l,std::uint64_t a,std::uint64_t b,std::uint64_t* out) {
    const std::uint64_t d=a-b;
    *out=d-l;
    return (unsigned char)((a<b) | (d<l));
}
inline std::uint64_t multiply(std::uint64_t a,std::uint64_t b,std::uint64_t* high) {
    const u128 p = u128(a)*b;
    *high = std::uint64_t(p>>64);
    return std::uint64_t(p);
}
// Like _udiv128: the quotient must fit in 64 bits (high < d).
inline std::uint64_t part(std::uint64_t high,std::uint64_t low,std::uint64_t d,std::uint64_t* rest) {
    const u128 n = (u128(high)<<64)|low;
    *rest = std::uint64_t(n%d);
    return std::uint64_t(n/d);
}
inline unsigned highest_bit(std::uint64_t x) { return 63u-unsigned(__builtin_clzll(x)); }
inline unsigned lowest_bit(std::uint64_t x) { return unsigned(__builtin_ctzll(x)); }
}
#endif
