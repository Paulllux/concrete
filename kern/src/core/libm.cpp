/* ====================================================
 * Copyright (C) 1993 by Sun Microsystems, Inc. All rights reserved.
 *
 * Developed at SunPro, a Sun Microsystems, Inc. business.
 * Permission to use, copy, modify, and distribute this
 * software is freely granted, provided that this notice
 * is preserved.
 * ====================================================
 *
 * Copyright (C) 2004 by Sun Microsystems, Inc. All rights reserved.
 *
 * Permission to use, copy, modify, and distribute this
 * software is freely granted, provided that this notice
 * is preserved.
 * ====================================================
 */
// Deterministic math library of the kernel: see core/libm.h and docs/EXACTNESS.md.
//
// Origin. The polynomials and algorithms of sin, cos, tan (kernels), asin, acos, atan, atan2, exp, log, log1p, pow,
// asinh and atanh follow Sun's fdlibm 5.3 (the basis of Java StrictMath), with the coefficients of fdlibm; kernel_cos
// and the log2 decomposition follow the revised versions in FreeBSD msun (same notice). The code is rewritten in C++
// without macros, with the special values of C99/C++ (pow(1, NaN) = 1, pow(-1, ±inf) = 1). Own work: the argument
// reduction for sin/cos/tan (three-part Cody-Waite, Payne-Hanek with integers), hypot (double-double and one Newton
// step), cbrt, exp2 and the bit and double-double helpers.
//
// Rules for changes here: only + - * / and std::sqrt on double (each correctly rounded), parentheses fix the order, no
// std::fma or other <cmath> functions that are not exact. Bit operations on the representation and conversions between
// double and integers are exact and therefore allowed.
#include "core/libm.h"

#include <cmath>
#include <cstdint>
#include <cstring>
#if defined(_MSC_VER) && defined(_M_X64)
#include <emmintrin.h>
#endif

namespace wkern::dmath {
namespace {

// Small hot helpers always inline (MSVC does not otherwise); changes no number.
#if defined(_MSC_VER)
#define DMATH_INLINE __forceinline
#else
#define DMATH_INLINE inline __attribute__((always_inline))
#endif

using u32 = std::uint32_t;
using i32 = std::int32_t;
using u64 = std::uint64_t;

// ---------------------------------------------------------------- bits
#if defined(_MSC_VER) && defined(_M_X64)
// MSVC splits a memcpy bit copy into two halves and joins them again through memory (store forwarding fails, tens of
// cycles per function); the SSE2 register copy does not.
inline u64 bits(double x) { return u64(_mm_cvtsi128_si64(_mm_castpd_si128(_mm_set_sd(x)))); }
inline double from(u64 u) { return _mm_cvtsd_f64(_mm_castsi128_pd(_mm_cvtsi64_si128(std::int64_t(u)))); }
#else
inline u64 bits(double x) { u64 u; std::memcpy(&u, &x, 8); return u; }
inline double from(u64 u) { double x; std::memcpy(&x, &u, 8); return x; }
#endif
inline double words(u32 high, u32 low) { return from((u64(high) << 32) | low); }
inline i32 high(double x) { return i32(u32(bits(x) >> 32)); }
inline u32 low(double x) { return u32(bits(x)); }
inline double with_high(double x, u32 h) { return words(h, low(x)); }
inline double low_zero(double x) { return from(bits(x) & 0xFFFFFFFF00000000ull); }
inline double absw(double x) { return from(bits(x) & 0x7FFFFFFFFFFFFFFFull); }
// 2^k for -1022 <= k <= 1023.
inline double power2(int k) { return from(u64(k + 1023) << 52); }
// x * 2^k with one rounding (also when the result becomes subnormal or infinite).
double scale(double x, int k) {
    if (k > 1023) {
        x *= power2(1023), k -= 1023;
        if (k > 1023) { x *= power2(1023), k -= 1023; if (k > 1023) k = 1023; }
    } else if (k < -1022) {
        // First exactly downward, so only the last multiplication rounds.
        x *= power2(-969), k += 969;
        if (k < -1022) { x *= power2(-969), k += 969; if (k < -1022) k = -1022; }
    }
    return x * power2(k);
}
// Add k*2^52 to the representation: multiplies a normal number exactly by 2^k.
inline double plus_exponent(double x, int k) { return from(bits(x) + (u64(std::int64_t(k)) << 52)); }

const double INF = from(0x7FF0000000000000ull);
const double NAN_W = from(0x7FF8000000000000ull);

// ---------------------------------------------------------------- double-double
// Knuth TwoSum, Dekker Fast2Sum (|a| >= |b|) and TwoProduct with Veltkamp's split (without FMA). Exact as long as there
// is no overflow or underflow.
struct DD { double h, l; };
DMATH_INLINE DD two_sum(double a, double b) {
    const double s = a + b, bb = s - a;
    return {s, (a - (s - bb)) + (b - bb)};
}
DMATH_INLINE DD fast_sum(double a, double b) {
    const double s = a + b;
    return {s, b - (s - a)};
}
DMATH_INLINE void split(double a, double& h, double& l) {
    const double c = 134217729.0 * a; // 2^27 + 1
    h = c - (c - a);
    l = a - h;
}
DMATH_INLINE DD two_prod(double a, double b) {
    double ah, al, bh, bl;
    split(a, ah, al);
    split(b, bh, bl);
    const double p = a * b;
    return {p, ((ah * bh - p) + ah * bl + al * bh) + al * bl};
}
// a - (b - c) as hi + lo, with b - c and a - (b - c) each as TwoSum: the last step of the log and atan kernels (fdlibm
// rounds b - c and loses up to 0.5 ulp of the result there).
DMATH_INLINE DD min_difference(double a, double b, double c) {
    const DD v = two_sum(b, -c);
    const DD r = two_sum(a, -v.h);
    return fast_sum(r.h, r.l - v.l);
}

// ---------------------------------------------------------------- argument reduction
// pi/2 in pieces of 33 bits (P1..P3), each with the tail PiT = pi/2 - P1 - .. - Pi rounded: n*Pi is exact for n < 2^20.
const double P1 = from(0x3FF921FB54400000ull);   // 1.57079632673412561417e+00
const double P1T = from(0x3DD0B4611A626331ull);  // 6.07710050650619224932e-11
const double P2 = from(0x3DD0B4611A600000ull);   // 6.07710050630396597660e-11
const double P2T = from(0x3BA3198A2E037073ull);  // 2.02226624879595063154e-21
const double P3 = from(0x3BA3198A2E000000ull);   // 2.02226624871116645580e-21
const double P3T = from(0x397B839A252049C1ull);  // 8.47842766036889956997e-32
const double PIO2_HI = from(0x3FF921FB54442D18ull);
const double PIO2_LO = from(0x3C91A62633145C07ull);
const double INVPIO2 = from(0x3FE45F306DC9C883ull);
// Cody-Waite bound (as in fdlibm): |x| <= 2^19 pi/2, so n = round(x*2/pi) <= 2^19.
const double CW_BOUND = 823549.6;

// Bits of 2/pi: 2/pi = sum W[j] 2^(-32(j+1)). 40 words suffice for every finite double.
const u32 TWO_OVER_PI[40] = {
    0xA2F9836E, 0x4E441529, 0xFC2757D1, 0xF534DDC0, 0xDB629599, 0x3C439041, 0xFE5163AB, 0xDEBBC561,
    0xB7246E3A, 0x424DD2E0, 0x06492EEA, 0x09D1921C, 0xFE1DEB1C, 0xB129A73E, 0xE88235F5, 0x2EBB4484,
    0xE99C7026, 0xB45F7E41, 0x3991D639, 0x835339F4, 0x9C845F8B, 0xBDF9283B, 0x1FF897FF, 0xDE05980F,
    0xEF2F118B, 0x5A0A6D1F, 0x6D367ECF, 0x27CB09B7, 0x4F463F66, 0x9E5FEA2D, 0x7527BAC7, 0xEBE5F17B,
    0x3D0739F7, 0x8A5292EA, 0x6BFB5FB1, 0x1F8D5D08, 0x56033046, 0xFC7B6BAB, 0xF0CFBC20, 0x9AF4361D};

// 64 bits of the number p[0..9) (32-bit limbs, least significant first) from bit k on.
u64 bits64(const u32* p, int n, int k) {
    u64 v = 0;
    for (int b = 63; b >= 0; --b) {
        const int i = k + b;
        const u64 bit = (i >= 0 && i < 32 * n) ? (p[i >> 5] >> (i & 31)) & 1u : 0u;
        v = (v << 1) | bit;
    }
    return v;
}

// Payne-Hanek for |x| >= CW_BOUND (finite): x*2/pi = q + f with q an integer and |f| <= 1/2, in integers. x = m 2^e
// with m < 2^53. Bits of 2/pi with weight 2^-k, k <= e-2, give multiples of 4 and drop out. The window of 7 words
// leaves at least 191 bits after the point; the truncation error is below 2^-138. No double comes closer than 2^-62 to
// a multiple of pi/2, so f always has more than 120 correct bits.
int payne_hanek(double a, double& y0, double& y1) {
    const u64 b = bits(a);
    const u64 m = (b & ((u64(1) << 52) - 1)) | (u64(1) << 52);
    const int e = int(b >> 52) - 1075;
    const int j0 = e - 2 >= 0 ? (e - 2) / 32 : 0;
    const int sh = e - 32 * j0;  // -32 .. 33
    u32 v[7];
    for (int i = 0; i < 7; ++i) v[i] = TWO_OVER_PI[j0 + 6 - i];
    u32 p[9] = {};
    const u64 m0 = m & 0xFFFFFFFFu, m1 = m >> 32;
    u64 over = 0;
    for (int i = 0; i < 7; ++i) {
        const u64 t = m0 * v[i] + p[i] + over;
        p[i] = u32(t), over = t >> 32;
    }
    p[7] = u32(over), over = 0;
    for (int i = 0; i < 7; ++i) {
        const u64 t = m1 * v[i] + p[i + 1] + over;
        p[i + 1] = u32(t), over = t >> 32;
    }
    p[8] = u32(over);
    // x*2/pi = P 2^(sh-224): the point sits before bit b0.
    const int b0 = 224 - sh;
    int q = int(bits64(p, 9, b0) & 3);
    u64 hi = bits64(p, 9, b0 - 64), lo = bits64(p, 9, b0 - 128);
    bool negative = false;
    if (hi >> 63) {  // f >= 1/2: take f-1
        ++q, negative = true;
        lo = ~lo + 1;
        hi = ~hi + (lo == 0 ? 1 : 0);
    }
    if (hi == 0 && lo == 0) { y0 = y1 = 0; return q; }
    int zero = 0;
    if (hi == 0) hi = lo, lo = 0, zero = 64;
    for (int s = 32; s > 0; s >>= 1)
        if ((hi >> (64 - s)) == 0) hi = (hi << s) | (lo >> (64 - s)), lo <<= s, zero += s;
    // |f| = (hi 2^-64 + lo 2^-128) 2^-zero; only conversions of at most 53 bits (exact).
    const double fh = double(hi >> 11) * power2(-53);
    const double fl = double(hi & 0x7FF) * power2(-64) + double(lo >> 11) * power2(-117);
    const double s = power2(-zero);
    const double gh = fh * s, gl = fl * s;
    // r = f pi/2 in double-double
    const DD r = two_prod(gh, PIO2_HI);
    const double t = r.l + (gh * PIO2_LO + gl * PIO2_HI);
    y0 = r.h + t;
    y1 = t - (y0 - r.h);
    if (negative) y0 = -y0, y1 = -y1;
    return q;
}

// x = n pi/2 + y0 + y1 with |y0 + y1| at most slightly above pi/4. Only n mod 4 matters.
DMATH_INLINE int rest_pio2(double x, double& y0, double& y1) {
    const double a = absw(x);
    int n;
    if (a < CW_BOUND) {
        // Cody-Waite in three rounds as in fdlibm: n*Pi is exact and so is a - n*P1 (Sterbenz). A next round only when
        // cancellation makes y0 more than 16 (49) binary orders smaller than a; together 85, 118 or 151 bits of pi/2.
        // n = round(a*2/pi) by adding and subtracting 1.5*2^52 (round to even, exact for a*2/pi < 2^51): fn becomes
        // available without a detour through an integer.
        const double fn = (a * INVPIO2 + 6755399441055744.0) - 6755399441055744.0;
        n = int(fn);
        double r = a - fn * P1, w = fn * P1T;
        y0 = r - w;
        const int j = high(a) >> 20;
        if (j - ((high(y0) >> 20) & 0x7ff) > 16) {
            double t = r;
            w = fn * P2;
            r = t - w;
            w = fn * P2T - ((t - r) - w);
            y0 = r - w;
            if (j - ((high(y0) >> 20) & 0x7ff) > 49) {
                t = r;
                w = fn * P3;
                r = t - w;
                w = fn * P3T - ((t - r) - w);
                y0 = r - w;
            }
        }
        y1 = (r - y0) - w;
    } else {
        n = payne_hanek(a, y0, y1);
    }
    if (x < 0) y0 = -y0, y1 = -y1, n = -n;
    return n;
}

// ---------------------------------------------------------------- kernels on [-pi/4, pi/4]
const double S1 = -1.66666666666666324348e-01, S2 = 8.33333333332248946124e-03,
             S3 = -1.98412698298579493134e-04, S4 = 2.75573137070700676789e-06,
             S5 = -2.50507602534068634195e-08, S6 = 1.58969099521155010221e-10;
// sin(x + y), y the tail of x; without tail when iy == 0.
DMATH_INLINE double k_sin(double x, double y, int iy) {
    const double z = x * x, w = z * z;
    const double r = S2 + z * (S3 + z * S4) + z * w * (S5 + z * S6);
    const double v = z * x;
    if (iy == 0) return x + v * (S1 + z * r);
    return x - ((z * (0.5 * y - v * r) - y) - v * S1);
}

const double C1 = 4.16666666666666019037e-02, C2 = -1.38888888888741095749e-03,
             C3 = 2.48015872894767294178e-05, C4 = -2.75573143513906633035e-07,
             C5 = 2.08757232129817482790e-09, C6 = -1.13596475577881948265e-11;
DMATH_INLINE double k_cos(double x, double y) {
    const double z = x * x, w = z * z;
    const double r = z * (C1 + z * (C2 + z * C3)) + w * w * (C4 + z * (C5 + z * C6));
    const double hz = 0.5 * z, v = 1.0 - hz;
    return v + (((1.0 - v) - hz) + (z * r - x * y));
}

const double T[13] = {
    3.33333333333334091986e-01, 1.33333333333201242699e-01, 5.39682539762260521377e-02,
    2.18694882948595424599e-02, 8.86323982359930005737e-03, 3.59207910759131235356e-03,
    1.45620945432529025516e-03, 5.88041240820264096874e-04, 2.46463134818469906812e-04,
    7.81794442939557092300e-05, 7.14072491382608190305e-05, -1.85586374855275456654e-05,
    2.59073051863633712884e-05};
const double PIO4 = 7.85398163397448278999e-01, PIO4LO = 3.06161699786838301793e-17;
// tan(x + y) when iy == 1, -1/tan(x + y) when iy == -1.
double k_tan(double x, double y, int iy) {
    const i32 hx = high(x), ix = hx & 0x7fffffff;
    if (ix < 0x3e300000) {  // |x| < 2^-28
        if ((u32(ix) | low(x)) == 0 && iy == -1) return 1.0 / absw(x);
        if (iy == 1) return x;
        // -1/(x+y) carefully
        const double w = x + y, z = low_zero(w);
        const double v = y - (z - x);
        const double a = -1.0 / w, t = low_zero(a);
        const double s = 1.0 + t * z;
        return t + a * (s + t * v);
    }
    const bool large = ix >= 0x3FE59428;  // |x| >= 0.6744
    if (large) {
        if (hx < 0) x = -x, y = -y;
        const double z = PIO4 - x, w = PIO4LO - y;
        x = z + w, y = 0.0;
    }
    double z = x * x, w = z * z;
    double r = T[1] + w * (T[3] + w * (T[5] + w * (T[7] + w * (T[9] + w * T[11]))));
    double v = z * (T[2] + w * (T[4] + w * (T[6] + w * (T[8] + w * (T[10] + w * T[12])))));
    double s = z * x;
    r = y + z * (s * (r + v) + y);
    r += T[0] * s;
    w = x + r;
    if (large) {
        v = double(iy);
        return (hx < 0 ? -1.0 : 1.0) * (v - 2.0 * (x - (w * w / (w + v) - r)));
    }
    if (iy == 1) return w;
    // -1/(x+r) carefully
    z = low_zero(w);
    v = r - (z - x);
    const double a = -1.0 / w, t = low_zero(a);
    s = 1.0 + t * z;
    return t + a * (s + t * v);
}

// ---------------------------------------------------------------- exp kernel
const double LN2_HI = 6.93147180369123816490e-01, LN2_LO = 1.90821492927058770002e-10;
const double INVLN2 = 1.44269504088896338700e+00;
const double EP1 = 1.66666666666666019037e-01, EP2 = -2.77777777770155933842e-03,
             EP3 = 6.61375632143793436117e-05, EP4 = -1.65339022054652515390e-06,
             EP5 = 4.13813679705723846039e-08;
// 2^k exp(hi - lo) with |hi - lo| <= ln2/2 (about), lo the tail.
DMATH_INLINE double exp_kernel(double hi, double lo, int k) {
    const double x = hi - lo;
    const double t = x * x;
    const double c = x - t * (EP1 + t * (EP2 + t * (EP3 + t * (EP4 + t * EP5))));
    const double y = 1.0 - ((lo - (x * c) / (2.0 - c)) - hi);
    if (k == 0) return y;
    if (k >= -1021) return plus_exponent(y, k);
    return scale(y, k);
}

// ---------------------------------------------------------------- log kernel
const double LG1 = 6.666666666666735130e-01, LG2 = 3.999999999940941908e-01,
             LG3 = 2.857142874366239149e-01, LG4 = 2.222219843214978396e-01,
             LG5 = 1.818357216161805012e-01, LG6 = 1.531383769920937332e-01,
             LG7 = 1.479819860511658591e-01;
const double TWO54 = 1.80143985094819840000e+16;

} // namespace

// ================================================================ sin, cos, tan
double sin(double x) {
    const i32 ix = high(x) & 0x7fffffff;
    if (ix <= 0x3fe921fb) {
        if (ix < 0x3e400000) return x;  // |x| < 2^-27
        return k_sin(x, 0.0, 0);
    }
    if (ix >= 0x7ff00000) return x - x;  // inf, NaN
    double y0, y1;
    switch (rest_pio2(x, y0, y1) & 3) {
    case 0: return k_sin(y0, y1, 1);
    case 1: return k_cos(y0, y1);
    case 2: return -k_sin(y0, y1, 1);
    default: return -k_cos(y0, y1);
    }
}

double cos(double x) {
    const i32 ix = high(x) & 0x7fffffff;
    if (ix <= 0x3fe921fb) {
        if (ix < 0x3e400000) return 1.0;
        return k_cos(x, 0.0);
    }
    if (ix >= 0x7ff00000) return x - x;
    double y0, y1;
    switch (rest_pio2(x, y0, y1) & 3) {
    case 0: return k_cos(y0, y1);
    case 1: return -k_sin(y0, y1, 1);
    case 2: return -k_cos(y0, y1);
    default: return k_sin(y0, y1, 1);
    }
}

SinCos sincos(double x) {
    const i32 ix = high(x) & 0x7fffffff;
    if (ix <= 0x3fe921fb) {
        if (ix < 0x3e400000) return {x, 1.0};
        return {k_sin(x, 0.0, 0), k_cos(x, 0.0)};
    }
    if (ix >= 0x7ff00000) return {x - x, x - x};
    double y0, y1;
    const int n = rest_pio2(x, y0, y1);
    const double s = k_sin(y0, y1, 1), c = k_cos(y0, y1);
    switch (n & 3) {
    case 0: return {s, c};
    case 1: return {c, -s};
    case 2: return {-s, -c};
    default: return {-c, s};
    }
}

double tan(double x) {
    const i32 ix = high(x) & 0x7fffffff;
    if (ix <= 0x3fe921fb) return k_tan(x, 0.0, 1);
    if (ix >= 0x7ff00000) return x - x;
    double y0, y1;
    const int n = rest_pio2(x, y0, y1);
    return k_tan(y0, y1, 1 - ((n & 1) << 1));
}

// ================================================================ asin, acos
namespace {
const double PI_W = 3.14159265358979311600e+00;
const double PIO2_H = 1.57079632679489655800e+00, PIO2_L = 6.12323399573676603587e-17;
const double PS0 = 1.66666666666666657415e-01, PS1 = -3.25565818622400915405e-01,
             PS2 = 2.01212532134862925881e-01, PS3 = -4.00555345006794114027e-02,
             PS4 = 7.91534994289814532176e-04, PS5 = 3.47933107596021167570e-05,
             QS1 = -2.40339491173441421878e+00, QS2 = 2.02094576023350569471e+00,
             QS3 = -6.88283971605453293030e-01, QS4 = 7.70381505559019352791e-02;
// R(t) = p(t)/q(t) with asin(x) = x + x^3 R(x^2) on |x| <= 1/2.
DMATH_INLINE double asin_r(double t) {
    const double p = t * (PS0 + t * (PS1 + t * (PS2 + t * (PS3 + t * (PS4 + t * PS5)))));
    const double q = 1.0 + t * (QS1 + t * (QS2 + t * (QS3 + t * QS4)));
    return p / q;
}
} // namespace

double asin(double x) {
    const i32 hx = high(x), ix = hx & 0x7fffffff;
    if (ix >= 0x3ff00000) {  // |x| >= 1
        if (((ix - 0x3ff00000) | i32(low(x))) == 0) return x * PIO2_H + x * PIO2_L;
        if (x != x) return x + x;
        return NAN_W;
    }
    if (ix < 0x3fe00000) {  // |x| < 1/2
        if (ix < 0x3e400000) return x;
        return x + x * asin_r(x * x);
    }
    const double w = 1.0 - absw(x), t = w * 0.5;
    const double s = std::sqrt(t);
    double u;
    if (ix >= 0x3FEF3333) {  // |x| > 0.975
        u = PIO2_H - (2.0 * (s + s * asin_r(t)) - PIO2_L);
    } else {
        const double v = low_zero(s);
        const double c = (t - v * v) / (s + v);
        const double p = 2.0 * s * asin_r(t) - (PIO2_L - 2.0 * c);
        const double q = PIO4 - 2.0 * v;
        u = PIO4 - (p - q);
    }
    return hx > 0 ? u : -u;
}

double acos(double x) {
    const i32 hx = high(x), ix = hx & 0x7fffffff;
    if (ix >= 0x3ff00000) {
        if (((ix - 0x3ff00000) | i32(low(x))) == 0) return hx > 0 ? 0.0 : PI_W + 2.0 * PIO2_L;
        if (x != x) return x + x;
        return NAN_W;
    }
    if (ix < 0x3fe00000) {  // |x| < 1/2
        if (ix <= 0x3c600000) return PIO2_H + PIO2_L;  // |x| < 2^-57
        return PIO2_H - (x - (PIO2_L - x * asin_r(x * x)));
    }
    if (hx < 0) {  // x < -1/2
        const double z = (1.0 + x) * 0.5, s = std::sqrt(z);
        const double w = asin_r(z) * s - PIO2_L;
        return PI_W - 2.0 * (s + w);
    }
    const double z = (1.0 - x) * 0.5, s = std::sqrt(z);  // x > 1/2
    const double df = low_zero(s);
    const double c = (z - df * df) / (s + df);
    const double w = asin_r(z) * s + c;
    return 2.0 * (df + w);
}

// ================================================================ atan, atan2
namespace {
const double ATANHI[4] = {4.63647609000806093515e-01, 7.85398163397448278999e-01,
                          9.82793723247329054082e-01, 1.57079632679489655800e+00};
const double ATANLO[4] = {2.26987774529616870924e-17, 3.06161699786838301793e-17,
                          1.39033110312309984516e-17, 6.12323399573676603587e-17};
const double AT[11] = {3.33333333333329318027e-01,  -1.99999999998764832476e-01,
                       1.42857142725034663711e-01,  -1.11111104054623557880e-01,
                       9.09088713343650656196e-02,  -7.69187620504482999495e-02,
                       6.66107313738753120669e-02,  -5.83357013379057348645e-02,
                       4.97687799461593236017e-02,  -3.65315727442169155270e-02,
                       1.62858201153657823623e-02};
const double PI_LO = 1.2246467991473531772E-16;
} // namespace

namespace {
// fdlibm's reduction and polynomial for x >= 0 (no NaN, 2^-27 <= x < 2^66): atan(x) = ATANHI[id] + ATANLO[id] + t - p
// (id < 0: t - p).
struct AtanPart { int id; double t, p; };
DMATH_INLINE AtanPart atan_part(double x) {
    const i32 ix = high(x);
    int id;
    if (ix < 0x3fdc0000) id = -1;  // x < 0.4375
    else if (ix < 0x3ff30000) {    // x < 1.1875
        if (ix < 0x3fe60000) id = 0, x = (2.0 * x - 1.0) / (2.0 + x);
        else id = 1, x = (x - 1.0) / (x + 1.0);
    } else {
        if (ix < 0x40038000) id = 2, x = (x - 1.5) / (1.0 + 1.5 * x);
        else id = 3, x = -1.0 / x;
    }
    const double z = x * x, w = z * z;
    const double s1 = z * (AT[0] + w * (AT[2] + w * (AT[4] + w * (AT[6] + w * (AT[8] + w * AT[10])))));
    const double s2 = w * (AT[1] + w * (AT[3] + w * (AT[5] + w * (AT[7] + w * AT[9]))));
    return {id, x, x * (s1 + s2)};
}
// atan(x) for x >= 0 (no NaN) as hi + lo, with the last operations exact, so atan2 can carry a tail and round once.
DD atan_dd(double x) {
    const i32 ix = high(x);
    if (ix >= 0x44100000) return {ATANHI[3], ATANLO[3]};  // x >= 2^66, inf
    if (ix < 0x3e400000) return {x, 0.0};                 // x < 2^-27
    const AtanPart d = atan_part(x);
    if (d.id < 0) return fast_sum(d.t, -d.p);
    // The rounding of w is at most 1/8 ulp of the result (|t| <= 0.41 against ATANHI >= 0.46); only the last
    // subtraction must be exact.
    return fast_sum(ATANHI[d.id], -((d.p - ATANLO[d.id]) - d.t));
}
} // namespace

double atan(double x) {
    const i32 hx = high(x), ix = hx & 0x7fffffff;
    if (ix >= 0x44100000) {  // |x| >= 2^66, inf, NaN
        if (x != x) return x + x;
        return hx > 0 ? ATANHI[3] + ATANLO[3] : -ATANHI[3] - ATANLO[3];
    }
    if (ix < 0x3e400000) return x;  // |x| < 2^-27
    const AtanPart d = atan_part(absw(x));
    const double u = d.id < 0 ? d.t - d.p : ATANHI[d.id] - ((d.p - ATANLO[d.id]) - d.t);
    return hx < 0 ? -u : u;
}

double atan2(double y, double x) {
    if (x != x || y != y) return x + y;
    const i32 hx = high(x), ix = hx & 0x7fffffff;
    const i32 hy = high(y), iy = hy & 0x7fffffff;
    const u32 lx = low(x), ly = low(y);
    if (hx == 0x3ff00000 && lx == 0) return atan(y);           // x = 1
    const int m = ((hy >> 31) & 1) | ((hx >> 30) & 2);        // 2*sign(x) + sign(y)
    if ((u32(iy) | ly) == 0) {  // y = ±0
        switch (m) {
        case 0:
        case 1: return y;
        case 2: return PI_W;
        default: return -PI_W;
        }
    }
    if ((u32(ix) | lx) == 0) return hy < 0 ? -PIO2_H : PIO2_H;  // x = ±0
    if (ix == 0x7ff00000) {  // x = ±inf
        if (iy == 0x7ff00000) {
            switch (m) {
            case 0: return PIO4;
            case 1: return -PIO4;
            case 2: return 3.0 * PIO4;
            default: return -3.0 * PIO4;
            }
        }
        switch (m) {
        case 0: return 0.0;
        case 1: return -0.0;
        case 2: return PI_W;
        default: return -PI_W;
        }
    }
    if (iy == 0x7ff00000) return hy < 0 ? -PIO2_H : PIO2_H;  // y = ±inf
    // z = atan(|y/x|) as hi + lo. Own addition to fdlibm: the remainder of the division is carried along (atan(q + dq)
    // = atan(q) + dq/(1+q^2)) and pi - z is formed in double-double, so there is only one rounding.
    const int k = (iy - ix) >> 20;
    DD z;
    if (k > 60) z = {PIO2_H, 0.5 * PI_LO};             // |y/x| > 2^60
    else if (hx < 0 && k < -60) z = {0.0, 0.0};        // |y|/x < -2^60
    else if (k < -60) z = {absw(y / x), 0.0};          // |y/x| < 2^-59: atan(q) = q
    else {
        double ay = absw(y), ax = absw(x);
        if (ix < 0x1ff00000 || ix > 0x5fe00000 || iy < 0x1ff00000 || iy > 0x5fe00000) {
            // Outside 2^-512..2^512: both scaled by the same power of 2 so that |x| is in [1,2) (exact), so the
            // products below neither overflow nor underflow.
            if (ix < 0x00100000) ay *= TWO54, ax *= TWO54;
            const int ex = int(bits(ax) >> 52) - 1023;
            ax = scale(ax, -ex), ay = scale(ay, -ex);
        }
        const double q = ay / ax;
        const DD p = two_prod(q, ax);
        z = atan_dd(q);
        z.l += ((ay - p.h) - p.l) / (ax * (1.0 + q * q));  // (rest/ax) / (1+q^2)
    }
    if (m < 2) {
        const double u = z.h + z.l;
        return m == 0 ? u : -u;
    }
    const DD s = two_sum(PI_W, -z.h);
    const double u = s.h + ((s.l + PI_LO) - z.l);
    return m == 2 ? u : -u;
}

// ================================================================ hypot
// fdlibm's algorithm (e_hypot.c): a^2 + b^2 with a split on the high word, so the products of the high parts are exact;
// one square root, no division. Error below 1 ulp.
double hypot(double x, double y) {
    i32 ha = high(x) & 0x7fffffff, hb = high(y) & 0x7fffffff;
    double a = absw(x), b = absw(y);
    if (hb > ha) { const double t = a; a = b; b = t; const i32 j = ha; ha = hb; hb = j; }
    if (ha - hb > 0x3c00000) return a + b;  // a/b > 2^60
    int k = 0;
    if (ha > 0x5f300000) {  // a > 2^500
        if (ha >= 0x7ff00000) {  // inf or NaN: hypot(±inf, NaN) = +inf
            double w = a + b;
            if (((ha & 0xfffff) | i32(low(a))) == 0) w = a;
            if (((hb ^ 0x7ff00000) | i32(low(b))) == 0) w = b;
            return w;
        }
        ha -= 0x25800000, hb -= 0x25800000, k += 600;  // a, b times 2^-600
        a = with_high(a, u32(ha)), b = with_high(b, u32(hb));
    }
    if (hb < 0x20b00000) {  // b < 2^-500
        if (hb <= 0x000fffff) {  // b subnormal or 0
            if ((u32(hb) | low(b)) == 0) return a;
            b *= power2(1022), a *= power2(1022), k -= 1022;
        } else {
            ha += 0x25800000, hb += 0x25800000, k -= 600;  // a, b times 2^600
            a = with_high(a, u32(ha)), b = with_high(b, u32(hb));
        }
    }
    double w = a - b;
    if (w > b) {
        const double t1 = words(u32(ha), 0), t2 = a - t1;
        w = std::sqrt(t1 * t1 - (b * (-b) - t2 * (a + t1)));
    } else {
        a = a + a;
        const double y1 = words(u32(hb), 0), y2 = b - y1;
        const double t1 = words(u32(ha + 0x00100000), 0), t2 = a - t1;
        w = std::sqrt(t1 * y1 - (w * (-w) - (t1 * y2 + t2 * b)));
    }
    return k == 0 ? w : scale(w, k);
}

double hypot(double x, double y, double z) {
    double a = absw(x), b = absw(y), c = absw(z);
    if (!(a < INF) || !(b < INF) || !(c < INF)) {
        if (a == INF || b == INF || c == INF) return INF;
        return x + y + z;  // NaN
    }
    if (a < b) { const double t = a; a = b; b = t; }
    if (a < c) { const double t = a; a = c; c = t; }
    if (b < c) { const double t = b; b = c; c = t; }
    if (a == 0) return 0.0;
    const int ea = int(bits(a) >> 52);
    double back = 1.0;
    if (ea > 1023 + 500) a *= power2(-600), b *= power2(-600), c *= power2(-600), back = power2(600);
    else if (ea < 1023 - 500) a *= power2(600), b *= power2(600), c *= power2(600), back = power2(-600);
    const DD A = two_prod(a, a), B = two_prod(b, b), C = two_prod(c, c);
    const DD s = two_sum(A.h, B.h);
    const DD u = two_sum(s.h, C.h);
    const DD t = fast_sum(u.h, (s.l + u.l) + ((A.l + B.l) + C.l));
    const double r = std::sqrt(t.h);
    const DD r2 = two_prod(r, r);
    const double k = (((t.h - r2.h) - r2.l) + t.l) / (2.0 * r);
    return (r + k) * back;
}

// ================================================================ exp, exp2
double exp(double x) {
    const u32 hw = u32(high(x));
    const int xsb = int(hw >> 31);
    const u32 hx = hw & 0x7fffffff;
    if (hx >= 0x40862E42) {  // |x| >= 709.78
        if (hx >= 0x7ff00000) {
            if (((hx & 0xfffff) | low(x)) != 0) return x + x;  // NaN
            return xsb == 0 ? x : 0.0;                          // exp(±inf)
        }
        if (x > 7.09782712893383973096e+02) return INF;
        if (x < -7.45133219101941108420e+02) return 0.0;
    }
    if (hx > 0x3fd62e42) {  // |x| > ln2/2
        double hi, lo;
        int k;
        if (hx < 0x3FF0A2B2) {  // |x| < 1.5 ln2
            hi = xsb ? x + LN2_HI : x - LN2_HI;
            lo = xsb ? -LN2_LO : LN2_LO;
            k = 1 - xsb - xsb;
        } else {
            k = int(INVLN2 * x + (xsb ? -0.5 : 0.5));
            const double t = double(k);
            hi = x - t * LN2_HI;  // t*LN2_HI is exact
            lo = t * LN2_LO;
        }
        return exp_kernel(hi, lo, k);
    }
    if (hx < 0x3e300000) return 1.0 + x;  // |x| < 2^-28
    const double t = x * x;
    const double c = x - t * (EP1 + t * (EP2 + t * (EP3 + t * (EP4 + t * EP5))));
    return 1.0 - ((x * c) / (c - 2.0) - x);
}

double exp2(double x) {
    if (x != x) return x + x;
    if (x >= 1024.0) return INF;
    if (x < -1080.0) return 0.0;
    // x = k + f with k an integer and |f| <= 1/2 (exact), then f ln2 in double-double.
    const int k = int(x < 0 ? x - 0.5 : x + 0.5);
    const double f = x - double(k);
    if (f == 0) return scale(1.0, k);
    const DD p = two_prod(f, from(0x3FE62E42FEFA39EFull));     // ln2 high
    const double l = p.l + f * from(0x3C7ABC9E3B39803Full);     // ln2 low
    const DD h = fast_sum(p.h, l);
    return exp_kernel(h.h, -h.l, k);
}

// ================================================================ log, log2, log1p
namespace {
// log(x) for finite x > 0 as hi + lo, with the last two operations exact (min_difference); otherwise fdlibm's formulas.
DMATH_INLINE DD log_dd(double x) {
    i32 hx = high(x);
    int k = 0;
    if (hx < 0x00100000) k -= 54, x *= TWO54, hx = high(x);  // subnormal
    k += (hx >> 20) - 1023;
    hx &= 0x000fffff;
    const i32 i = (hx + 0x95f64) & 0x100000;
    x = with_high(x, u32(hx | (i ^ 0x3ff00000)));  // x of x/2 in [sqrt(2)/2, sqrt(2))
    k += (i >> 20);
    const double f = x - 1.0;
    const double dk = double(k);
    if ((0x000fffff & (2 + hx)) < 3) {  // |f| < 2^-20
        if (f == 0) return k == 0 ? DD{0.0, 0.0} : fast_sum(dk * LN2_HI, dk * LN2_LO);
        const double R = f * f * (0.5 - 0.33333333333333333 * f);
        if (k == 0) return fast_sum(f, -R);
        return min_difference(dk * LN2_HI, R - dk * LN2_LO, f);
    }
    const double s = f / (2.0 + f);
    const double z = s * s, w = z * z;
    const i32 j = (hx - 0x6147a) | (0x6b851 - hx);
    const double t1 = w * (LG2 + w * (LG4 + w * LG6));
    const double t2 = z * (LG1 + w * (LG3 + w * (LG5 + w * LG7)));
    const double R = t2 + t1;
    if (j > 0) {
        const double hfsq = 0.5 * f * f;
        if (k == 0) return fast_sum(f, -(hfsq - s * (hfsq + R)));
        return min_difference(dk * LN2_HI, hfsq - (s * (hfsq + R) + dk * LN2_LO), f);
    }
    if (k == 0) return fast_sum(f, -(s * (f - R)));
    return min_difference(dk * LN2_HI, s * (f - R) - dk * LN2_LO, f);
}
} // namespace

double log(double x) {
    const i32 hx = high(x);
    if (hx < 0x00100000) {
        if (((hx & 0x7fffffff) | i32(low(x))) == 0) return -INF;  // log(±0)
        if (hx < 0) return x != x ? x + x : NAN_W;                // log(<0)
    }
    if (hx >= 0x7ff00000) return x + x;
    return log_dd(x).h;
}

double log2(double x) {
    i32 hx = high(x);
    const u32 lx = low(x);
    int k = 0;
    if (hx < 0x00100000) {
        if (((hx & 0x7fffffff) | i32(lx)) == 0) return -INF;
        if (hx < 0) return x != x ? x + x : NAN_W;
        k -= 54, x *= TWO54, hx = high(x);
    }
    if (hx >= 0x7ff00000) return x + x;
    if (hx == 0x3ff00000 && lx == 0) return 0.0;
    k += (hx >> 20) - 1023;
    hx &= 0x000fffff;
    const i32 i = (hx + 0x95f64) & 0x100000;
    x = with_high(x, u32(hx | (i ^ 0x3ff00000)));
    k += (i >> 20);
    const double f = x - 1.0;
    // log(1+f) = f - f^2/2 + s (f^2/2 + R) with s = f/(2+f); high part with 21 bits, so the product with the high part
    // of 1/ln2 (32 bits) is exact.
    const double s = f / (2.0 + f);
    const double z = s * s, w = z * z;
    const double t1 = w * (LG2 + w * (LG4 + w * LG6));
    const double t2 = z * (LG1 + w * (LG3 + w * (LG5 + w * LG7)));
    const double hfsq = 0.5 * f * f;
    const double r = s * (hfsq + (t2 + t1));
    const double hi = low_zero(f - hfsq);
    const double lo = ((f - hi) - hfsq) + r;
    const double IVLN2HI = 1.44269504072144627571e+00, IVLN2LO = 1.67517131648865118353e-10;
    double val_hi = hi * IVLN2HI;
    double val_lo = (lo + hi) * IVLN2LO + lo * IVLN2HI;
    const double y = double(k);
    const double sum = y + val_hi;
    val_lo += (y - sum) + val_hi;
    val_hi = sum;
    return val_lo + val_hi;
}

namespace {
// log1p(x) for finite x > -1 as hi + lo (like log_dd).
DD log1p_dd(double x) {
    const i32 hx = high(x), ax = hx & 0x7fffffff;
    int k = 1;
    double f = 0.0, c = 0.0;
    i32 hu = 0;
    if (hx < 0x3FDA827A) {  // x < 0.41422
        if (ax < 0x3e200000) {  // |x| < 2^-29
            if (ax < 0x3c900000) return {x, 0.0};  // |x| < 2^-54
            return fast_sum(x, -(x * x * 0.5));
        }
        if (hx > 0 || hx <= i32(0xbfd2bec3)) k = 0, f = x, hu = 1;  // -0.2929 < x < 0.41422
    }
    if (k != 0) {
        double u;
        if (hx < 0x43400000) {
            u = 1.0 + x;
            hu = high(u);
            k = (hu >> 20) - 1023;
            c = (k > 0) ? 1.0 - (u - x) : x - (u - 1.0);  // correction term
            c /= u;
        } else {
            u = x;
            hu = high(u);
            k = (hu >> 20) - 1023;
            c = 0;
        }
        hu &= 0x000fffff;
        if (hu < 0x6a09e) {
            u = with_high(u, u32(hu | 0x3ff00000));
        } else {
            k += 1;
            u = with_high(u, u32(hu | 0x3fe00000));
            hu = (0x00100000 - hu) >> 2;
        }
        f = u - 1.0;
    }
    const double hfsq = 0.5 * f * f;
    const double dk = double(k);
    if (hu == 0) {  // |f| < 2^-20
        if (f == 0) {
            if (k == 0) return {0.0, 0.0};
            c += dk * LN2_LO;
            return fast_sum(dk * LN2_HI, c);
        }
        const double R = hfsq * (1.0 - 0.66666666666666666 * f);
        if (k == 0) return fast_sum(f, -R);
        return min_difference(dk * LN2_HI, R - (dk * LN2_LO + c), f);
    }
    const double s = f / (2.0 + f), z = s * s;
    const double R = z * (LG1 + z * (LG2 + z * (LG3 + z * (LG4 + z * (LG5 + z * (LG6 + z * LG7))))));
    if (k == 0) return fast_sum(f, -(hfsq - s * (hfsq + R)));
    return min_difference(dk * LN2_HI, hfsq - (s * (hfsq + R) + (dk * LN2_LO + c)), f);
}
} // namespace

double log1p(double x) {
    const i32 hx = high(x), ax = hx & 0x7fffffff;
    if (hx < 0x3FDA827A && ax >= 0x3ff00000) {  // x <= -1
        if (x == -1.0) return -INF;
        return x != x ? x + x : NAN_W;
    }
    if (hx >= 0x7ff00000) return x + x;
    return log1p_dd(x).h;
}

// ================================================================ pow
namespace {
const double BP[2] = {1.0, 1.5};
const double DP_H[2] = {0.0, 5.84962487220764160156e-01};
const double DP_L[2] = {0.0, 1.35003920212974897128e-08};
const double TWO53 = 9007199254740992.0;
const double L1 = 5.99999999999994648725e-01, L2 = 4.28571428578550184252e-01,
             L3 = 3.33333329818377432918e-01, L4 = 2.72728123808534006489e-01,
             L5 = 2.30660745775561754067e-01, L6 = 2.06975017800338417784e-01;
const double LG2W = 6.93147180559945286227e-01, LG2_H = 6.93147182464599609375e-01,
             LG2_L = -1.90465429995776804525e-09;
const double OVT = 8.0085662595372944372e-17;
const double CP = 9.61796693925975554329e-01, CP_H = 9.61796700954437255859e-01,
             CP_L = -7.02846165095275826516e-09;
const double IVLN2 = 1.44269504088896338700e+00, IVLN2_H = 1.44269502162933349609e+00,
             IVLN2_L = 1.92596299112661746887e-08;
} // namespace

namespace {
DMATH_INLINE DD mul_dd(DD a, DD b) {
    const DD p = two_prod(a.h, b.h);
    return fast_sum(p.h, p.l + (a.h * b.l + a.l * b.h));
}
// a^n for a > 0 and 2 <= |n| <= 64, with all intermediate powers within 2^-900..2^900: binary exponentiation in
// double-double (relative error of order 2^-100), one rounding at the end. Exact when a^n is representable.
double power_integer(double a, int n) {
    int m = n < 0 ? -n : n;
    DD r{1.0, 0.0}, b{a, 0.0};
    bool first = true;
    for (;;) {
        if (m & 1) r = first ? b : mul_dd(r, b), first = false;
        m >>= 1;
        if (m == 0) break;
        b = mul_dd(b, b);
    }
    if (n > 0) return r.h + r.l;
    const double q = 1.0 / r.h;  // 1/(r.h + r.l) = q (1 + e)
    const DD p = two_prod(q, r.h);
    const double e = ((1.0 - p.h) - p.l) - q * r.l;
    return q + q * e;
}
} // namespace

double pow(double x, double y) {
    // Fast path for the exponents the kernel uses most (Bernstein bases).
    if (y == 2.0) return x * x;  // also the C99 value for ±0, ±inf, NaN
    if (y == 1.0) return x;
    if (y == 3.0) {
        const double a = absw(x);
        if (a > 1e-250 && a < 1e100) {  // x^3 = x^2 x with two exact products
            double xh, xl, ph, pl;
            split(x, xh, xl);
            const double p = x * x;
            const double pr = ((xh * xh - p) + 2.0 * xh * xl) + xl * xl;  // x^2 = p + pr
            split(p, ph, pl);
            const double q = p * x;
            const double qr = ((ph * xh - q) + ph * xl + pl * xh) + pl * xl;  // p x = q + qr
            return q + (qr + pr * x);
        }
    }
    const i32 hx = high(x), hy = high(y);
    const u32 lx = low(x), ly = low(y);
    i32 ix = hx & 0x7fffffff;
    const i32 iy = hy & 0x7fffffff;
    if ((u32(iy) | ly) == 0) return 1.0;  // x^±0 = 1, also for NaN
    if (x == 1.0) return 1.0;             // 1^y = 1, also for NaN (C99)
    if (x != x || y != y) return x + y;
    // yisint: 0 not an integer, 1 odd, 2 even (only needed for x < 0)
    int yisint = 0;
    if (hx < 0) {
        if (iy >= 0x43400000) yisint = 2;
        else if (iy >= 0x3ff00000) {
            const int k = (iy >> 20) - 0x3ff;
            if (k > 20) {
                const u32 j = ly >> (52 - k);
                if ((j << (52 - k)) == ly) yisint = 2 - int(j & 1);
            } else if (ly == 0) {
                const i32 j = iy >> (20 - k);
                if ((j << (20 - k)) == iy) yisint = 2 - int(j & 1);
            }
        }
    }
    if (ly == 0) {
        if (iy == 0x7ff00000) {  // y = ±inf
            if (((ix - 0x3ff00000) | i32(lx)) == 0) return 1.0;  // (-1)^±inf = 1 (C99)
            if (ix >= 0x3ff00000) return hy >= 0 ? y : 0.0;
            return hy < 0 ? -y : 0.0;
        }
        if (iy == 0x3ff00000) return hy < 0 ? 1.0 / x : x;  // y = ±1
        if (hy == 0x40000000) return x * x;                  // y = 2
        if (hy == 0x3fe00000 && hx >= 0) return std::sqrt(x); // y = 1/2
    }
    double ax = absw(x);
    if (lx == 0 && (ix == 0x7ff00000 || ix == 0 || ix == 0x3ff00000)) {  // ±0, ±inf, -1
        double z = ax;
        if (hy < 0) z = 1.0 / z;
        if (hx < 0) {
            if (((ix - 0x3ff00000) | yisint) == 0) z = NAN_W;  // (-1)^non-integer
            else if (yisint == 1) z = -z;
        }
        return z;
    }
    int n = (hx >> 31) + 1;
    if ((n | yisint) == 0) return NAN_W;  // (x<0)^(non-integer)
    double s = 1.0;
    if ((n | (yisint - 1)) == 0) s = -1.0;  // (x<0)^(odd)
    if (absw(y) <= 64.0 && y == double(int(y))) {
        // Own addition: integer exponent (the kernel computes Bernstein bases this way).
        const int m = int(absw(y)), e = (ix >> 20) - 1023;
        if ((e + 1) * m <= 900 && e * m >= -900) return s * power_integer(ax, int(y));
    }

    double t1, t2;
    if (iy > 0x41e00000) {  // |y| > 2^31
        if (iy > 0x43f00000) {  // |y| > 2^64: always overflow or underflow
            if (ix <= 0x3fefffff) return hy < 0 ? INF : 0.0;
            if (ix >= 0x3ff00000) return hy > 0 ? INF : 0.0;
        }
        if (ix < 0x3fefffff) return hy < 0 ? s * INF : s * 0.0;
        if (ix > 0x3ff00000) return hy > 0 ? s * INF : s * 0.0;
        // |1-x| <= 2^-20: log(x) with x - x^2/2 + x^3/3 - x^4/4
        // Deviation from fdlibm: t has up to 33 bits, so IVLN2_H*t (24 bits) is not exact. Split t into a high part of
        // 21 bits (exact product) and a remainder.
        const double t = ax - 1.0;
        const double th = low_zero(t), tl = t - th;
        const double w = (t * t) * (0.5 - t * (0.3333333333333333333333 - t * 0.25));
        const double u = IVLN2_H * th;
        const double v = (tl * IVLN2_H + t * IVLN2_L) - w * IVLN2;
        t1 = low_zero(u + v);
        t2 = v - (t1 - u);
    } else {
        n = 0;
        if (ix < 0x00100000) ax *= TWO53, n -= 53, ix = high(ax);  // subnormal
        n += (ix >> 20) - 0x3ff;
        const i32 j = ix & 0x000fffff;
        ix = j | 0x3ff00000;
        int k;
        if (j <= 0x3988E) k = 0;       // |x| < sqrt(3/2)
        else if (j < 0xBB67A) k = 1;   // |x| < sqrt(3)
        else k = 0, n += 1, ix -= 0x00100000;
        ax = with_high(ax, u32(ix));
        // ss = s_h + s_l = (x-1)/(x+1) or (x-1.5)/(x+1.5)
        double u = ax - BP[k], v = 1.0 / (ax + BP[k]);
        const double ss = u * v;
        const double s_h = low_zero(ss);
        double t_h = words(u32(((ix >> 1) | 0x20000000) + 0x00080000 + (k << 18)), 0);
        double t_l = ax - (t_h - BP[k]);
        const double s_l = v * ((u - s_h * t_h) - s_h * t_l);
        // log(ax)
        double s2 = ss * ss;
        double r = s2 * s2 * (L1 + s2 * (L2 + s2 * (L3 + s2 * (L4 + s2 * (L5 + s2 * L6)))));
        r += s_l * (s_h + ss);
        s2 = s_h * s_h;
        t_h = low_zero(3.0 + s2 + r);
        t_l = r - ((t_h - 3.0) - s2);
        u = s_h * t_h;
        v = s_l * t_h + t_l * ss;
        const double p_h = low_zero(u + v);
        const double p_l = v - (p_h - u);
        const double z_h = CP_H * p_h;
        const double z_l = CP_L * p_h + p_l * CP + DP_L[k];
        // log2(ax) = n + DP_H + z_h + z_l
        const double t = double(n);
        t1 = low_zero(((z_h + z_l) + DP_H[k]) + t);
        t2 = z_l - (((t1 - t) - DP_H[k]) - z_h);
    }
    // (y1 + y2) (t1 + t2)
    const double y1 = low_zero(y);
    const double p_l = (y - y1) * t1 + y * t2;
    double p_h = y1 * t1;
    double z = p_l + p_h;
    i32 j = high(z);
    const u32 iz = low(z);
    if (j >= 0x40900000) {  // z >= 1024
        if (((u32(j) - 0x40900000u) | iz) != 0) return s * INF;
        if (p_l + OVT > z - p_h) return s * INF;
    } else if ((j & 0x7fffffff) >= 0x4090cc00) {  // z <= -1075
        if (((u32(j) - 0xc090cc00u) | iz) != 0) return s * 0.0;
        if (p_l <= z - p_h) return s * 0.0;
    }
    // 2^(p_h + p_l)
    const i32 i = j & 0x7fffffff;
    int k = (i >> 20) - 0x3ff;
    n = 0;
    if (i > 0x3fe00000) {  // |z| > 1/2: n = [z + 1/2]
        n = j + (0x00100000 >> (k + 1));
        k = ((n & 0x7fffffff) >> 20) - 0x3ff;
        const double t = words(u32(n & ~(0x000fffff >> k)), 0);
        n = ((n & 0x000fffff) | 0x00100000) >> (20 - k);
        if (j < 0) n = -n;
        p_h -= t;
    }
    double t = low_zero(p_l + p_h);
    const double u = t * LG2_H;
    const double v = (p_l - (t - p_h)) * LG2W + t * LG2_L;
    z = u + v;
    const double w = v - (z - u);
    t = z * z;
    t1 = z - t * (EP1 + t * (EP2 + t * (EP3 + t * (EP4 + t * EP5))));
    const double r = (z * t1) / (t1 - 2.0) - (w + z * w);
    z = 1.0 - (r - z);
    j = high(z) + n * 0x100000;
    if ((j >> 20) <= 0) z = scale(z, n);  // subnormal result
    else z = plus_exponent(z, n);
    return s * z;
}

// ================================================================ cbrt
// Own work: x = b 2^(3q) with b in [1,8), start value from a quadratic interpolation, three Newton steps and a final
// correction with the exact remainder b - t^3 in double-double.
double cbrt(double x) {
    if (x == 0 || !(absw(x) < INF)) return x + x;  // ±0, ±inf, NaN
    double a = absw(x);
    int k = 0;
    if (a < power2(-1022)) a *= power2(54), k = -18;  // subnormal: cbrt(2^54) = 2^18
    const int e = int(bits(a) >> 52) - 1023;
    const double m = from((bits(a) & ((u64(1) << 52) - 1)) | (u64(1023) << 52));  // [1,2)
    const int q = e >= 0 ? e / 3 : -((-e + 2) / 3);
    const int rest = e - 3 * q;  // 0, 1, 2
    const double b = m * power2(rest);
    static const double ROOT[3] = {1.0, 1.2599210498948732, 1.5874010519681994};
    double t = (1.0 + (m - 1.0) * (0.2599210498948732 - 0.0590 * (m - 2.0))) * ROOT[rest];
    for (int i = 0; i < 3; ++i) t = t - (t * t * t - b) / (3.0 * t * t);
    const DD t2 = two_prod(t, t);
    const DD t3 = two_prod(t2.h, t);
    const double t3l = t3.l + t2.l * t;
    const double rest_b = (b - t3.h) - t3l;  // b - t3.h is exact (Sterbenz)
    t = t + rest_b / (3.0 * t * t);
    t = t * power2(q + k);
    return x < 0 ? -t : t;
}

// ================================================================ asinh, atanh
// fdlibm's algorithm, with as own addition the arguments of log and log1p in double-double (fdlibm itself reaches up to
// 1.6 ulp here).
namespace {
const double LN2_WHOLE = from(0x3FE62E42FEFA39EFull), LN2_TAIL = from(0x3C7ABC9E3B39803Full);
} // namespace

double asinh(double x) {
    const i32 hx = high(x), ix = hx & 0x7fffffff;
    if (ix >= 0x7ff00000) return x + x;  // inf, NaN
    if (ix < 0x3e300000) return x;       // |x| < 2^-28
    const double a = absw(x);
    double w;
    if (ix > 0x41b00000) {  // |x| > 2^28: log(2a) = log(a) + ln2
        const DD L = log_dd(a);
        const DD s = two_sum(L.h, LN2_WHOLE);
        w = s.h + (s.l + (L.l + LN2_TAIL));
    } else if (ix > 0x40000000) {  // 2 < |x| <= 2^28: log(2a + 1/(sqrt(a^2+1) + a))
        const DD v = fast_sum(a + a, 1.0 / (std::sqrt(a * a + 1.0) + a));
        const DD L = log_dd(v.h);
        w = L.h + (L.l + v.l / v.h);
    } else {  // log1p(a + a^2/(1 + sqrt(1 + a^2)))
        const DD a2 = two_prod(a, a);
        DD o = two_sum(1.0, a2.h);
        o = fast_sum(o.h, o.l + a2.l);  // 1 + a^2
        const double r = std::sqrt(o.h);
        const DD r2 = two_prod(r, r);
        const double rl = (((o.h - r2.h) - r2.l) + o.l) / (2.0 * r);  // sqrt(1 + a^2) = r + rl
        DD n = fast_sum(r, 1.0);
        n = fast_sum(n.h, n.l + rl);  // denominator 1 + sqrt(1 + a^2)
        const double gh = a2.h / n.h;
        const DD p = two_prod(gh, n.h);
        const double gl = ((((a2.h - p.h) - p.l) + a2.l) - gh * n.l) / n.h;
        DD v = two_sum(a, gh);
        v = fast_sum(v.h, v.l + gl);
        const DD L = log1p_dd(v.h);
        w = L.h + (L.l + v.l / (1.0 + v.h));
    }
    return hx > 0 ? w : -w;
}

double atanh(double x) {
    const i32 hx = high(x), ix = hx & 0x7fffffff;
    if (x != x) return x + x;
    if (ix > 0x3ff00000 || (ix == 0x3ff00000 && low(x) != 0)) return NAN_W;  // |x| > 1
    if (ix == 0x3ff00000) return hx > 0 ? INF : -INF;
    if (ix < 0x3e300000) return x;  // |x| < 2^-28
    // atanh(a) = log1p(q)/2 with q = 2a/(1-a), q in double-double
    const double a = absw(x);
    const DD d = fast_sum(1.0, -a);  // 1 - a = d.h + d.l
    const double q = (a + a) / d.h;
    const DD p = two_prod(q, d.h);
    const double dq = ((((a + a) - p.h) - p.l) - q * d.l) / d.h;
    const DD L = log1p_dd(q);
    const double t = 0.5 * (L.h + (L.l + dq / (1.0 + q)));
    return hx >= 0 ? t : -t;
}

} // namespace wkern::dmath
