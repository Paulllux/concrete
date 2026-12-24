#pragma once
// sqrt and abs as processor instructions. Under /fp:strict MSVC calls a library function for std::sqrt and std::abs
// (errno, exceptions). sqrtsd is correctly rounded per IEEE 754 and follows the rounding mode in MXCSR, like that
// function; abs only clears the sign bit. For double the result is therefore bit for bit the same, also under directed
// rounding; other types go to std. On other processors than x86 the compilers make one instruction of std::sqrt and std::abs themselves.
#include <cmath>
#include <type_traits>
#if defined(__SSE2__) || defined(_M_X64)
#include <emmintrin.h>
#define KERNEL_SSE2
#endif

namespace instr {
#ifdef KERNEL_SSE2
template<class T> inline auto sqrt(T x) {
    if constexpr (std::is_same_v<T,double>) return _mm_cvtsd_f64(_mm_sqrt_sd(_mm_setzero_pd(),_mm_set_sd(x)));
    else return std::sqrt(x);
}
template<class T> inline auto abs(T x) {
    if constexpr (std::is_same_v<T,double>) return _mm_cvtsd_f64(_mm_andnot_pd(_mm_set_sd(-0.0),_mm_set_sd(x)));
    else return std::abs(x);
}
#else
template<class T> inline auto sqrt(T x) { return std::sqrt(x); }
template<class T> inline auto abs(T x) { return std::abs(x); }
#endif
}
