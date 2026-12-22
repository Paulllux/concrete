#pragma once
// Deterministic math library of the kernel (wkern::dmath).
//
// std::sin, std::atan2, std::hypot ... come from the platform's math library (MSVC CRT, glibc, macOS libm) and
// sometimes differ in the last bit; the kernel then takes another path on another platform. These functions use only
// the basic IEEE operations (+ - * / sqrt, each correctly rounded) in a fixed order and without FMA, plus exact bit
// operations on the representation. With the strict floating-point rules of CMakeLists.txt the result is bit for bit
// the same on every platform. Accuracy: at most about 1 ulp (checked by proeven/kern/wisproef.py).
//
// Use dmath::sin(x) etc. instead of std::sin(x); tools/libm_replace.py makes that replacement. std::sqrt, std::fma,
// std::floor, std::ldexp, std::nextafter ... are exact or correctly rounded and stay.
#include <type_traits>

namespace wkern::dmath {

double sin(double x);
double cos(double x);
// Both at once, with one argument reduction: the same bits as sin(x) and cos(x).
struct SinCos { double s, c; };
SinCos sincos(double x);
double tan(double x);
double asin(double x);
double acos(double x);
double atan(double x);
double atan2(double y, double x);
double hypot(double x, double y);
double hypot(double x, double y, double z);
double exp(double x);
double exp2(double x);
double log(double x);
double log2(double x);
double log1p(double x);
double pow(double x, double y);
double cbrt(double x);
double asinh(double x);
double atanh(double x);

// Integer and mixed arguments as in <cmath>: converted to double first.
template <class T, class = std::enable_if_t<std::is_integral_v<T>>> inline double sin(T x) { return sin(double(x)); }
template <class T, class = std::enable_if_t<std::is_integral_v<T>>> inline double cos(T x) { return cos(double(x)); }
template <class T, class = std::enable_if_t<std::is_integral_v<T>>> inline double tan(T x) { return tan(double(x)); }
template <class T, class = std::enable_if_t<std::is_integral_v<T>>> inline double asin(T x) { return asin(double(x)); }
template <class T, class = std::enable_if_t<std::is_integral_v<T>>> inline double acos(T x) { return acos(double(x)); }
template <class T, class = std::enable_if_t<std::is_integral_v<T>>> inline double atan(T x) { return atan(double(x)); }
template <class T, class = std::enable_if_t<std::is_integral_v<T>>> inline double exp(T x) { return exp(double(x)); }
template <class T, class = std::enable_if_t<std::is_integral_v<T>>> inline double exp2(T x) { return exp2(double(x)); }
template <class T, class = std::enable_if_t<std::is_integral_v<T>>> inline double log(T x) { return log(double(x)); }
template <class T, class = std::enable_if_t<std::is_integral_v<T>>> inline double log2(T x) { return log2(double(x)); }
template <class T, class = std::enable_if_t<std::is_integral_v<T>>> inline double log1p(T x) { return log1p(double(x)); }
template <class T, class = std::enable_if_t<std::is_integral_v<T>>> inline double cbrt(T x) { return cbrt(double(x)); }
template <class T, class = std::enable_if_t<std::is_integral_v<T>>> inline double asinh(T x) { return asinh(double(x)); }
template <class T, class = std::enable_if_t<std::is_integral_v<T>>> inline double atanh(T x) { return atanh(double(x)); }

template <class A, class B>
using Mixed = std::enable_if_t<std::is_arithmetic_v<A> && std::is_arithmetic_v<B> &&
                                 !(std::is_same_v<A, double> && std::is_same_v<B, double>), double>;
template <class A, class B> inline Mixed<A, B> atan2(A y, B x) { return atan2(double(y), double(x)); }
template <class A, class B> inline Mixed<A, B> hypot(A x, B y) { return hypot(double(x), double(y)); }
template <class A, class B> inline Mixed<A, B> pow(A x, B y) { return pow(double(x), double(y)); }

} // namespace wkern::dmath

// Also reachable outside namespace wkern as dmath::sin(...).
namespace dmath = wkern::dmath;
