#pragma once
// sqrt en abs als processorinstructie. Onder /fp:strict roept MSVC voor std::sqrt en std::abs een
// bibliotheekfunctie aan (errno, uitzonderingen). sqrtsd is volgens IEEE 754 correct afgerond en
// volgt de afrondingsmodus in MXCSR, net als die functie; abs wist alleen het tekenbit. Voor double
// dus bit voor bit dezelfde uitkomst, ook bij gerichte afronding; andere typen gaan naar std.
#include <cmath>
#include <type_traits>
#include <emmintrin.h>

namespace instr {
template<class T> inline auto sqrt(T x) {
    if constexpr (std::is_same_v<T,double>) return _mm_cvtsd_f64(_mm_sqrt_sd(_mm_setzero_pd(),_mm_set_sd(x)));
    else return std::sqrt(x);
}
template<class T> inline auto abs(T x) {
    if constexpr (std::is_same_v<T,double>) return _mm_cvtsd_f64(_mm_andnot_pd(_mm_set_sd(-0.0),_mm_set_sd(x)));
    else return std::abs(x);
}
}
