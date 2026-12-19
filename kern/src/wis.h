#pragma once
// Deterministische wiskundebibliotheek van de kern (wkern::wis).
//
// std::sin, std::atan2, std::hypot ... komen uit de wiskundebibliotheek van het platform (MSVC-CRT,
// glibc, libm van macOS) en verschillen daar soms in de laatste bit. Dan neemt de kern op een ander
// platform een ander pad. Deze functies rekenen alleen met de IEEE-basisbewerkingen (+ - * / sqrt,
// elk correct afgerond), in een vaste volgorde en zonder FMA, plus exacte bitbewerkingen op de
// voorstelling. Met de strikte rekenregels van CMakeLists.txt is de uitkomst dus op elk platform
// bit voor bit dezelfde. Nauwkeurigheid: hoogstens ongeveer 1 ulp (gemeten in docs/WIS.md).
//
// Gebruik wis::sin(x) enz. in plaats van std::sin(x); tools/wis_vervang.py doet die vervanging.
// std::sqrt, std::fma, std::floor, std::ldexp, std::nextafter ... zijn exact of correct afgerond
// en blijven staan.
#include <type_traits>

namespace wkern::wis {

double sin(double x);
double cos(double x);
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

// Gehele en gemengde argumenten zoals bij <cmath>: eerst naar double.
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
using Gemengd = std::enable_if_t<std::is_arithmetic_v<A> && std::is_arithmetic_v<B> &&
                                 !(std::is_same_v<A, double> && std::is_same_v<B, double>), double>;
template <class A, class B> inline Gemengd<A, B> atan2(A y, B x) { return atan2(double(y), double(x)); }
template <class A, class B> inline Gemengd<A, B> hypot(A x, B y) { return hypot(double(x), double(y)); }
template <class A, class B> inline Gemengd<A, B> pow(A x, B y) { return pow(double(x), double(y)); }

} // namespace wkern::wis

// Ook buiten namespace wkern bereikbaar als wis::sin(...).
namespace wis = wkern::wis;
