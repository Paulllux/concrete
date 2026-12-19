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
// Deterministische wiskundebibliotheek van de kern: zie wis.h en docs/WIS.md.
//
// Herkomst. De veeltermen en de algoritmen van sin, cos, tan (kernen), asin, acos, atan, atan2,
// exp, log, log1p, pow, asinh en atanh volgen fdlibm 5.3 van Sun (de basis van Java StrictMath),
// met de coëfficiënten van fdlibm; kernel_cos en de log2-ontbinding volgen de herziene versies
// in FreeBSD msun (zelfde notice). De code is herschreven in C++ zonder macro's, met de
// speciale waarden van C99/C++ (pow(1, NaN) = 1, pow(-1, ±inf) = 1). Eigen werk: de
// argumentreductie voor sin/cos/tan (Cody-Waite in drie delen, Payne-Hanek met gehele
// getallen), hypot (dubbel-dubbel en één Newtonstap), cbrt, exp2 en de bit- en
// dubbel-dubbelhulpen.
//
// Regels voor wie hier iets wijzigt: alleen + - * / en std::sqrt op double (elk correct
// afgerond), haakjes bepalen de volgorde, geen std::fma of andere functies uit <cmath> die
// niet exact zijn. Bitbewerkingen op de voorstelling en omzettingen tussen double en gehele
// getallen zijn exact en dus toegestaan.
#include "wis.h"

#include <cmath>
#include <cstdint>
#include <cstring>
#if defined(_MSC_VER) && defined(_M_X64)
#include <emmintrin.h>
#endif

namespace wkern::wis {
namespace {

// Kleine, hete hulpfuncties altijd inline (MSVC doet het anders niet); verandert geen getal.
#if defined(_MSC_VER)
#define WIS_INLINE __forceinline
#else
#define WIS_INLINE inline __attribute__((always_inline))
#endif

using u32 = std::uint32_t;
using i32 = std::int32_t;
using u64 = std::uint64_t;

// ---------------------------------------------------------------- bits
#if defined(_MSC_VER) && defined(_M_X64)
// MSVC splitst een memcpy-bitkopie in twee helften en voegt ze via het geheugen weer samen
// (store forwarding faalt, tientallen cycli per functie); de registerkopie van SSE2 niet.
inline u64 bits(double x) { return u64(_mm_cvtsi128_si64(_mm_castpd_si128(_mm_set_sd(x)))); }
inline double van(u64 u) { return _mm_cvtsd_f64(_mm_castsi128_pd(_mm_cvtsi64_si128(std::int64_t(u)))); }
#else
inline u64 bits(double x) { u64 u; std::memcpy(&u, &x, 8); return u; }
inline double van(u64 u) { double x; std::memcpy(&x, &u, 8); return x; }
#endif
inline double woorden(u32 hoog, u32 laag) { return van((u64(hoog) << 32) | laag); }
inline i32 hoog(double x) { return i32(u32(bits(x) >> 32)); }
inline u32 laag(double x) { return u32(bits(x)); }
inline double met_hoog(double x, u32 h) { return woorden(h, laag(x)); }
inline double laag_nul(double x) { return van(bits(x) & 0xFFFFFFFF00000000ull); }
inline double absw(double x) { return van(bits(x) & 0x7FFFFFFFFFFFFFFFull); }
// 2^k voor -1022 <= k <= 1023.
inline double macht2(int k) { return van(u64(k + 1023) << 52); }
// x * 2^k met één afronding (ook als de uitkomst subnormaal of oneindig wordt).
double schaal(double x, int k) {
    if (k > 1023) {
        x *= macht2(1023), k -= 1023;
        if (k > 1023) { x *= macht2(1023), k -= 1023; if (k > 1023) k = 1023; }
    } else if (k < -1022) {
        // Eerst exact naar beneden, zodat alleen de laatste vermenigvuldiging afrondt.
        x *= macht2(-969), k += 969;
        if (k < -1022) { x *= macht2(-969), k += 969; if (k < -1022) k = -1022; }
    }
    return x * macht2(k);
}
// Tel k*2^52 bij de voorstelling op: vermenigvuldigt een normaal getal exact met 2^k.
inline double plus_exponent(double x, int k) { return van(bits(x) + (u64(std::int64_t(k)) << 52)); }

const double INF = van(0x7FF0000000000000ull);
const double NAN_W = van(0x7FF8000000000000ull);

// ---------------------------------------------------------------- dubbel-dubbel
// Knuth TwoSum, Dekker Fast2Sum (|a| >= |b|) en TwoProduct met de splitsing van Veltkamp
// (zonder FMA). Exact zolang er geen overloop of onderloop is.
struct DD { double h, l; };
WIS_INLINE DD twee_som(double a, double b) {
    const double s = a + b, bb = s - a;
    return {s, (a - (s - bb)) + (b - bb)};
}
WIS_INLINE DD snel_som(double a, double b) {
    const double s = a + b;
    return {s, b - (s - a)};
}
WIS_INLINE void splits(double a, double& h, double& l) {
    const double c = 134217729.0 * a; // 2^27 + 1
    h = c - (c - a);
    l = a - h;
}
WIS_INLINE DD twee_prod(double a, double b) {
    double ah, al, bh, bl;
    splits(a, ah, al);
    splits(b, bh, bl);
    const double p = a * b;
    return {p, ((ah * bh - p) + ah * bl + al * bh) + al * bl};
}
// a - (b - c) als hi + lo, met b - c en a - (b - c) elk als TwoSum: de laatste stap van de
// log- en atan-kernen (fdlibm rondt b - c af en verliest daar tot 0,5 ulp van de uitkomst).
WIS_INLINE DD min_verschil(double a, double b, double c) {
    const DD v = twee_som(b, -c);
    const DD r = twee_som(a, -v.h);
    return snel_som(r.h, r.l - v.l);
}

// ---------------------------------------------------------------- argumentreductie
// pi/2 in stukken van 33 bits (P1..P3), elk met de staart PiT = pi/2 - P1 - .. - Pi afgerond:
// n*Pi is exact voor n < 2^20.
const double P1 = van(0x3FF921FB54400000ull);   // 1.57079632673412561417e+00
const double P1T = van(0x3DD0B4611A626331ull);  // 6.07710050650619224932e-11
const double P2 = van(0x3DD0B4611A600000ull);   // 6.07710050630396597660e-11
const double P2T = van(0x3BA3198A2E037073ull);  // 2.02226624879595063154e-21
const double P3 = van(0x3BA3198A2E000000ull);   // 2.02226624871116645580e-21
const double P3T = van(0x397B839A252049C1ull);  // 8.47842766036889956997e-32
const double PIO2_HI = van(0x3FF921FB54442D18ull);
const double PIO2_LO = van(0x3C91A62633145C07ull);
const double INVPIO2 = van(0x3FE45F306DC9C883ull);
// Grens van Cody-Waite (zoals fdlibm): |x| <= 2^19 pi/2, dus n = round(x*2/pi) <= 2^19.
const double CW_GRENS = 823549.6;

// Bits van 2/pi: 2/pi = som W[j] 2^(-32(j+1)). 40 woorden volstaan voor elke eindige double.
const u32 TWEE_DOOR_PI[40] = {
    0xA2F9836E, 0x4E441529, 0xFC2757D1, 0xF534DDC0, 0xDB629599, 0x3C439041, 0xFE5163AB, 0xDEBBC561,
    0xB7246E3A, 0x424DD2E0, 0x06492EEA, 0x09D1921C, 0xFE1DEB1C, 0xB129A73E, 0xE88235F5, 0x2EBB4484,
    0xE99C7026, 0xB45F7E41, 0x3991D639, 0x835339F4, 0x9C845F8B, 0xBDF9283B, 0x1FF897FF, 0xDE05980F,
    0xEF2F118B, 0x5A0A6D1F, 0x6D367ECF, 0x27CB09B7, 0x4F463F66, 0x9E5FEA2D, 0x7527BAC7, 0xEBE5F17B,
    0x3D0739F7, 0x8A5292EA, 0x6BFB5FB1, 0x1F8D5D08, 0x56033046, 0xFC7B6BAB, 0xF0CFBC20, 0x9AF4361D};

// 64 bits van het getal p[0..9) (32-bitledematen, minst significant eerst) vanaf bit k.
u64 bits64(const u32* p, int n, int k) {
    u64 v = 0;
    for (int b = 63; b >= 0; --b) {
        const int i = k + b;
        const u64 bit = (i >= 0 && i < 32 * n) ? (p[i >> 5] >> (i & 31)) & 1u : 0u;
        v = (v << 1) | bit;
    }
    return v;
}

// Payne-Hanek voor |x| >= CW_GRENS (eindig): x*2/pi = q + f met q geheel en |f| <= 1/2, in
// gehele getallen. x = m 2^e met m < 2^53. Bits van 2/pi met gewicht 2^-k, k <= e-2, geven
// veelvouden van 4 en vallen weg. Het venster van 7 woorden laat minstens 191 bits achter de
// komma over; de afkapfout is kleiner dan 2^-138. Dichter dan 2^-62 komt een double niet bij
// een veelvoud van pi/2, dus f heeft altijd meer dan 120 juiste bits.
int payne_hanek(double a, double& y0, double& y1) {
    const u64 b = bits(a);
    const u64 m = (b & ((u64(1) << 52) - 1)) | (u64(1) << 52);
    const int e = int(b >> 52) - 1075;
    const int j0 = e - 2 >= 0 ? (e - 2) / 32 : 0;
    const int sh = e - 32 * j0;  // -32 .. 33
    u32 v[7];
    for (int i = 0; i < 7; ++i) v[i] = TWEE_DOOR_PI[j0 + 6 - i];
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
    // x*2/pi = P 2^(sh-224): de komma staat voor bit b0.
    const int b0 = 224 - sh;
    int q = int(bits64(p, 9, b0) & 3);
    u64 hi = bits64(p, 9, b0 - 64), lo = bits64(p, 9, b0 - 128);
    bool negatief = false;
    if (hi >> 63) {  // f >= 1/2: neem f-1
        ++q, negatief = true;
        lo = ~lo + 1;
        hi = ~hi + (lo == 0 ? 1 : 0);
    }
    if (hi == 0 && lo == 0) { y0 = y1 = 0; return q; }
    int nul = 0;
    if (hi == 0) hi = lo, lo = 0, nul = 64;
    for (int s = 32; s > 0; s >>= 1)
        if ((hi >> (64 - s)) == 0) hi = (hi << s) | (lo >> (64 - s)), lo <<= s, nul += s;
    // |f| = (hi 2^-64 + lo 2^-128) 2^-nul; alleen omzettingen van hoogstens 53 bits (exact).
    const double fh = double(hi >> 11) * macht2(-53);
    const double fl = double(hi & 0x7FF) * macht2(-64) + double(lo >> 11) * macht2(-117);
    const double s = macht2(-nul);
    const double gh = fh * s, gl = fl * s;
    // r = f pi/2 in dubbel-dubbel
    const DD r = twee_prod(gh, PIO2_HI);
    const double t = r.l + (gh * PIO2_LO + gl * PIO2_HI);
    y0 = r.h + t;
    y1 = t - (y0 - r.h);
    if (negatief) y0 = -y0, y1 = -y1;
    return q;
}

// x = n pi/2 + y0 + y1 met |y0 + y1| hoogstens iets meer dan pi/4. Alleen n mod 4 telt.
WIS_INLINE int rest_pio2(double x, double& y0, double& y1) {
    const double a = absw(x);
    int n;
    if (a < CW_GRENS) {
        // Cody-Waite in drie rondes zoals fdlibm: n*Pi is exact en a - n*P1 ook (Sterbenz). Een
        // volgende ronde alleen als y0 door wegvallende cijfers meer dan 16 (49) binaire
        // ordes kleiner is dan a; samen 85, 118 of 151 bits van pi/2.
        // n = round(a*2/pi) door 1,5*2^52 op te tellen en weer af te trekken (afronden naar even,
        // exact voor a*2/pi < 2^51): fn komt zo zonder omweg via een geheel getal beschikbaar.
        const double fn = (a * INVPIO2 + 6755399441055744.0) - 6755399441055744.0;
        n = int(fn);
        double r = a - fn * P1, w = fn * P1T;
        y0 = r - w;
        const int j = hoog(a) >> 20;
        if (j - ((hoog(y0) >> 20) & 0x7ff) > 16) {
            double t = r;
            w = fn * P2;
            r = t - w;
            w = fn * P2T - ((t - r) - w);
            y0 = r - w;
            if (j - ((hoog(y0) >> 20) & 0x7ff) > 49) {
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

// ---------------------------------------------------------------- kernen op [-pi/4, pi/4]
const double S1 = -1.66666666666666324348e-01, S2 = 8.33333333332248946124e-03,
             S3 = -1.98412698298579493134e-04, S4 = 2.75573137070700676789e-06,
             S5 = -2.50507602534068634195e-08, S6 = 1.58969099521155010221e-10;
// sin(x + y), y de staart van x; zonder staart als iy == 0.
WIS_INLINE double k_sin(double x, double y, int iy) {
    const double z = x * x, w = z * z;
    const double r = S2 + z * (S3 + z * S4) + z * w * (S5 + z * S6);
    const double v = z * x;
    if (iy == 0) return x + v * (S1 + z * r);
    return x - ((z * (0.5 * y - v * r) - y) - v * S1);
}

const double C1 = 4.16666666666666019037e-02, C2 = -1.38888888888741095749e-03,
             C3 = 2.48015872894767294178e-05, C4 = -2.75573143513906633035e-07,
             C5 = 2.08757232129817482790e-09, C6 = -1.13596475577881948265e-11;
WIS_INLINE double k_cos(double x, double y) {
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
// tan(x + y) als iy == 1, -1/tan(x + y) als iy == -1.
double k_tan(double x, double y, int iy) {
    const i32 hx = hoog(x), ix = hx & 0x7fffffff;
    if (ix < 0x3e300000) {  // |x| < 2^-28
        if ((u32(ix) | laag(x)) == 0 && iy == -1) return 1.0 / absw(x);
        if (iy == 1) return x;
        // -1/(x+y) zorgvuldig
        const double w = x + y, z = laag_nul(w);
        const double v = y - (z - x);
        const double a = -1.0 / w, t = laag_nul(a);
        const double s = 1.0 + t * z;
        return t + a * (s + t * v);
    }
    const bool groot = ix >= 0x3FE59428;  // |x| >= 0.6744
    if (groot) {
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
    if (groot) {
        v = double(iy);
        return (hx < 0 ? -1.0 : 1.0) * (v - 2.0 * (x - (w * w / (w + v) - r)));
    }
    if (iy == 1) return w;
    // -1/(x+r) zorgvuldig
    z = laag_nul(w);
    v = r - (z - x);
    const double a = -1.0 / w, t = laag_nul(a);
    s = 1.0 + t * z;
    return t + a * (s + t * v);
}

// ---------------------------------------------------------------- exp-kern
const double LN2_HI = 6.93147180369123816490e-01, LN2_LO = 1.90821492927058770002e-10;
const double INVLN2 = 1.44269504088896338700e+00;
const double EP1 = 1.66666666666666019037e-01, EP2 = -2.77777777770155933842e-03,
             EP3 = 6.61375632143793436117e-05, EP4 = -1.65339022054652515390e-06,
             EP5 = 4.13813679705723846039e-08;
// 2^k exp(hi - lo) met |hi - lo| <= ln2/2 (ongeveer), lo de staart.
WIS_INLINE double exp_kern(double hi, double lo, int k) {
    const double x = hi - lo;
    const double t = x * x;
    const double c = x - t * (EP1 + t * (EP2 + t * (EP3 + t * (EP4 + t * EP5))));
    const double y = 1.0 - ((lo - (x * c) / (2.0 - c)) - hi);
    if (k == 0) return y;
    if (k >= -1021) return plus_exponent(y, k);
    return schaal(y, k);
}

// ---------------------------------------------------------------- log-kern
const double LG1 = 6.666666666666735130e-01, LG2 = 3.999999999940941908e-01,
             LG3 = 2.857142874366239149e-01, LG4 = 2.222219843214978396e-01,
             LG5 = 1.818357216161805012e-01, LG6 = 1.531383769920937332e-01,
             LG7 = 1.479819860511658591e-01;
const double TWO54 = 1.80143985094819840000e+16;

} // namespace

// ================================================================ sin, cos, tan
double sin(double x) {
    const i32 ix = hoog(x) & 0x7fffffff;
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
    const i32 ix = hoog(x) & 0x7fffffff;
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

double tan(double x) {
    const i32 ix = hoog(x) & 0x7fffffff;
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
// R(t) = p(t)/q(t) met asin(x) = x + x^3 R(x^2) op |x| <= 1/2.
WIS_INLINE double asin_r(double t) {
    const double p = t * (PS0 + t * (PS1 + t * (PS2 + t * (PS3 + t * (PS4 + t * PS5)))));
    const double q = 1.0 + t * (QS1 + t * (QS2 + t * (QS3 + t * QS4)));
    return p / q;
}
} // namespace

double asin(double x) {
    const i32 hx = hoog(x), ix = hx & 0x7fffffff;
    if (ix >= 0x3ff00000) {  // |x| >= 1
        if (((ix - 0x3ff00000) | i32(laag(x))) == 0) return x * PIO2_H + x * PIO2_L;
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
        const double v = laag_nul(s);
        const double c = (t - v * v) / (s + v);
        const double p = 2.0 * s * asin_r(t) - (PIO2_L - 2.0 * c);
        const double q = PIO4 - 2.0 * v;
        u = PIO4 - (p - q);
    }
    return hx > 0 ? u : -u;
}

double acos(double x) {
    const i32 hx = hoog(x), ix = hx & 0x7fffffff;
    if (ix >= 0x3ff00000) {
        if (((ix - 0x3ff00000) | i32(laag(x))) == 0) return hx > 0 ? 0.0 : PI_W + 2.0 * PIO2_L;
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
    const double df = laag_nul(s);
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
// Reductie en veelterm van fdlibm voor x >= 0 (geen NaN, 2^-27 <= x < 2^66):
// atan(x) = ATANHI[id] + ATANLO[id] + t - p (id < 0: t - p).
struct AtanDeel { int id; double t, p; };
WIS_INLINE AtanDeel atan_deel(double x) {
    const i32 ix = hoog(x);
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
// atan(x) voor x >= 0 (geen NaN) als hi + lo, met de laatste bewerkingen exact. Zo kan atan2
// een staart meenemen en één keer afronden.
DD atan_dd(double x) {
    const i32 ix = hoog(x);
    if (ix >= 0x44100000) return {ATANHI[3], ATANLO[3]};  // x >= 2^66, inf
    if (ix < 0x3e400000) return {x, 0.0};                 // x < 2^-27
    const AtanDeel d = atan_deel(x);
    if (d.id < 0) return snel_som(d.t, -d.p);
    // De afronding van w is hoogstens 1/8 ulp van de uitkomst (|t| <= 0.41 tegen ATANHI >= 0.46);
    // alleen de laatste aftrekking hoeft exact.
    return snel_som(ATANHI[d.id], -((d.p - ATANLO[d.id]) - d.t));
}
} // namespace

double atan(double x) {
    const i32 hx = hoog(x), ix = hx & 0x7fffffff;
    if (ix >= 0x44100000) {  // |x| >= 2^66, inf, NaN
        if (x != x) return x + x;
        return hx > 0 ? ATANHI[3] + ATANLO[3] : -ATANHI[3] - ATANLO[3];
    }
    if (ix < 0x3e400000) return x;  // |x| < 2^-27
    const AtanDeel d = atan_deel(absw(x));
    const double u = d.id < 0 ? d.t - d.p : ATANHI[d.id] - ((d.p - ATANLO[d.id]) - d.t);
    return hx < 0 ? -u : u;
}

double atan2(double y, double x) {
    if (x != x || y != y) return x + y;
    const i32 hx = hoog(x), ix = hx & 0x7fffffff;
    const i32 hy = hoog(y), iy = hy & 0x7fffffff;
    const u32 lx = laag(x), ly = laag(y);
    if (((hx - 0x3ff00000) | i32(lx)) == 0) return atan(y);  // x = 1
    const int m = ((hy >> 31) & 1) | ((hx >> 30) & 2);        // 2*teken(x) + teken(y)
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
    // z = atan(|y/x|) als hi + lo. Eigen aanvulling op fdlibm: de rest van de deling gaat mee
    // (atan(q + dq) = atan(q) + dq/(1+q^2)) en pi - z wordt in dubbel-dubbel gevormd, zodat
    // er maar één keer wordt afgerond.
    const int k = (iy - ix) >> 20;
    DD z;
    if (k > 60) z = {PIO2_H, 0.5 * PI_LO};             // |y/x| > 2^60
    else if (hx < 0 && k < -60) z = {0.0, 0.0};        // |y|/x < -2^60
    else if (k < -60) z = {absw(y / x), 0.0};          // |y/x| < 2^-59: atan(q) = q
    else {
        double ay = absw(y), ax = absw(x);
        if (ix < 0x1ff00000 || ix > 0x5fe00000 || iy < 0x1ff00000 || iy > 0x5fe00000) {
            // Buiten 2^-512..2^512: beide met dezelfde macht van 2 naar |x| in [1,2) (exact),
            // zodat de producten hieronder niet over- of onderlopen.
            if (ix < 0x00100000) ay *= TWO54, ax *= TWO54;
            const int ex = int(bits(ax) >> 52) - 1023;
            ax = schaal(ax, -ex), ay = schaal(ay, -ex);
        }
        const double q = ay / ax;
        const DD p = twee_prod(q, ax);
        z = atan_dd(q);
        z.l += ((ay - p.h) - p.l) / (ax * (1.0 + q * q));  // (rest/ax) / (1+q^2)
    }
    if (m < 2) {
        const double u = z.h + z.l;
        return m == 0 ? u : -u;
    }
    const DD s = twee_som(PI_W, -z.h);
    const double u = s.h + ((s.l + PI_LO) - z.l);
    return m == 2 ? u : -u;
}

// ================================================================ hypot
// Algoritme van fdlibm (e_hypot.c): a^2 + b^2 met een splitsing op het hoge woord, zodat de
// producten van de hoge delen exact zijn; één wortel, geen deling. Fout kleiner dan 1 ulp.
double hypot(double x, double y) {
    i32 ha = hoog(x) & 0x7fffffff, hb = hoog(y) & 0x7fffffff;
    double a = absw(x), b = absw(y);
    if (hb > ha) { const double t = a; a = b; b = t; const i32 j = ha; ha = hb; hb = j; }
    if (ha - hb > 0x3c00000) return a + b;  // a/b > 2^60
    int k = 0;
    if (ha > 0x5f300000) {  // a > 2^500
        if (ha >= 0x7ff00000) {  // inf of NaN: hypot(±inf, NaN) = +inf
            double w = a + b;
            if (((ha & 0xfffff) | i32(laag(a))) == 0) w = a;
            if (((hb ^ 0x7ff00000) | i32(laag(b))) == 0) w = b;
            return w;
        }
        ha -= 0x25800000, hb -= 0x25800000, k += 600;  // a, b maal 2^-600
        a = met_hoog(a, u32(ha)), b = met_hoog(b, u32(hb));
    }
    if (hb < 0x20b00000) {  // b < 2^-500
        if (hb <= 0x000fffff) {  // b subnormaal of 0
            if ((u32(hb) | laag(b)) == 0) return a;
            b *= macht2(1022), a *= macht2(1022), k -= 1022;
        } else {
            ha += 0x25800000, hb += 0x25800000, k -= 600;  // a, b maal 2^600
            a = met_hoog(a, u32(ha)), b = met_hoog(b, u32(hb));
        }
    }
    double w = a - b;
    if (w > b) {
        const double t1 = woorden(u32(ha), 0), t2 = a - t1;
        w = std::sqrt(t1 * t1 - (b * (-b) - t2 * (a + t1)));
    } else {
        a = a + a;
        const double y1 = woorden(u32(hb), 0), y2 = b - y1;
        const double t1 = woorden(u32(ha + 0x00100000), 0), t2 = a - t1;
        w = std::sqrt(t1 * y1 - (w * (-w) - (t1 * y2 + t2 * b)));
    }
    return k == 0 ? w : schaal(w, k);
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
    double terug = 1.0;
    if (ea > 1023 + 500) a *= macht2(-600), b *= macht2(-600), c *= macht2(-600), terug = macht2(600);
    else if (ea < 1023 - 500) a *= macht2(600), b *= macht2(600), c *= macht2(600), terug = macht2(-600);
    const DD A = twee_prod(a, a), B = twee_prod(b, b), C = twee_prod(c, c);
    const DD s = twee_som(A.h, B.h);
    const DD u = twee_som(s.h, C.h);
    const DD t = snel_som(u.h, (s.l + u.l) + ((A.l + B.l) + C.l));
    const double r = std::sqrt(t.h);
    const DD r2 = twee_prod(r, r);
    const double k = (((t.h - r2.h) - r2.l) + t.l) / (2.0 * r);
    return (r + k) * terug;
}

// ================================================================ exp, exp2
double exp(double x) {
    const u32 hw = u32(hoog(x));
    const int xsb = int(hw >> 31);
    const u32 hx = hw & 0x7fffffff;
    if (hx >= 0x40862E42) {  // |x| >= 709.78
        if (hx >= 0x7ff00000) {
            if (((hx & 0xfffff) | laag(x)) != 0) return x + x;  // NaN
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
        return exp_kern(hi, lo, k);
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
    // x = k + f met k geheel en |f| <= 1/2 (exact), dan f ln2 in dubbel-dubbel.
    const int k = int(x < 0 ? x - 0.5 : x + 0.5);
    const double f = x - double(k);
    if (f == 0) return schaal(1.0, k);
    const DD p = twee_prod(f, van(0x3FE62E42FEFA39EFull));     // ln2 hoog
    const double l = p.l + f * van(0x3C7ABC9E3B39803Full);     // ln2 laag
    const DD h = snel_som(p.h, l);
    return exp_kern(h.h, -h.l, k);
}

// ================================================================ log, log2, log1p
namespace {
// log(x) voor eindige x > 0 als hi + lo, met de laatste twee bewerkingen exact (min_verschil);
// verder de formules van fdlibm.
WIS_INLINE DD log_dd(double x) {
    i32 hx = hoog(x);
    int k = 0;
    if (hx < 0x00100000) k -= 54, x *= TWO54, hx = hoog(x);  // subnormaal
    k += (hx >> 20) - 1023;
    hx &= 0x000fffff;
    const i32 i = (hx + 0x95f64) & 0x100000;
    x = met_hoog(x, u32(hx | (i ^ 0x3ff00000)));  // x of x/2 in [sqrt(2)/2, sqrt(2))
    k += (i >> 20);
    const double f = x - 1.0;
    const double dk = double(k);
    if ((0x000fffff & (2 + hx)) < 3) {  // |f| < 2^-20
        if (f == 0) return k == 0 ? DD{0.0, 0.0} : snel_som(dk * LN2_HI, dk * LN2_LO);
        const double R = f * f * (0.5 - 0.33333333333333333 * f);
        if (k == 0) return snel_som(f, -R);
        return min_verschil(dk * LN2_HI, R - dk * LN2_LO, f);
    }
    const double s = f / (2.0 + f);
    const double z = s * s, w = z * z;
    const i32 j = (hx - 0x6147a) | (0x6b851 - hx);
    const double t1 = w * (LG2 + w * (LG4 + w * LG6));
    const double t2 = z * (LG1 + w * (LG3 + w * (LG5 + w * LG7)));
    const double R = t2 + t1;
    if (j > 0) {
        const double hfsq = 0.5 * f * f;
        if (k == 0) return snel_som(f, -(hfsq - s * (hfsq + R)));
        return min_verschil(dk * LN2_HI, hfsq - (s * (hfsq + R) + dk * LN2_LO), f);
    }
    if (k == 0) return snel_som(f, -(s * (f - R)));
    return min_verschil(dk * LN2_HI, s * (f - R) - dk * LN2_LO, f);
}
} // namespace

double log(double x) {
    const i32 hx = hoog(x);
    if (hx < 0x00100000) {
        if (((hx & 0x7fffffff) | i32(laag(x))) == 0) return -INF;  // log(±0)
        if (hx < 0) return x != x ? x + x : NAN_W;                // log(<0)
    }
    if (hx >= 0x7ff00000) return x + x;
    return log_dd(x).h;
}

double log2(double x) {
    i32 hx = hoog(x);
    const u32 lx = laag(x);
    int k = 0;
    if (hx < 0x00100000) {
        if (((hx & 0x7fffffff) | i32(lx)) == 0) return -INF;
        if (hx < 0) return x != x ? x + x : NAN_W;
        k -= 54, x *= TWO54, hx = hoog(x);
    }
    if (hx >= 0x7ff00000) return x + x;
    if (hx == 0x3ff00000 && lx == 0) return 0.0;
    k += (hx >> 20) - 1023;
    hx &= 0x000fffff;
    const i32 i = (hx + 0x95f64) & 0x100000;
    x = met_hoog(x, u32(hx | (i ^ 0x3ff00000)));
    k += (i >> 20);
    const double f = x - 1.0;
    // log(1+f) = f - f^2/2 + s (f^2/2 + R) met s = f/(2+f); hoog deel met 21 bits, zodat het
    // product met het hoge deel van 1/ln2 (32 bits) exact is.
    const double s = f / (2.0 + f);
    const double z = s * s, w = z * z;
    const double t1 = w * (LG2 + w * (LG4 + w * LG6));
    const double t2 = z * (LG1 + w * (LG3 + w * (LG5 + w * LG7)));
    const double hfsq = 0.5 * f * f;
    const double r = s * (hfsq + (t2 + t1));
    const double hi = laag_nul(f - hfsq);
    const double lo = ((f - hi) - hfsq) + r;
    const double IVLN2HI = 1.44269504072144627571e+00, IVLN2LO = 1.67517131648865118353e-10;
    double val_hi = hi * IVLN2HI;
    double val_lo = (lo + hi) * IVLN2LO + lo * IVLN2HI;
    const double y = double(k);
    const double som = y + val_hi;
    val_lo += (y - som) + val_hi;
    val_hi = som;
    return val_lo + val_hi;
}

namespace {
// log1p(x) voor eindige x > -1 als hi + lo (zoals log_dd).
DD log1p_dd(double x) {
    const i32 hx = hoog(x), ax = hx & 0x7fffffff;
    int k = 1;
    double f = 0.0, c = 0.0;
    i32 hu = 0;
    if (hx < 0x3FDA827A) {  // x < 0.41422
        if (ax < 0x3e200000) {  // |x| < 2^-29
            if (ax < 0x3c900000) return {x, 0.0};  // |x| < 2^-54
            return snel_som(x, -(x * x * 0.5));
        }
        if (hx > 0 || hx <= i32(0xbfd2bec3)) k = 0, f = x, hu = 1;  // -0.2929 < x < 0.41422
    }
    if (k != 0) {
        double u;
        if (hx < 0x43400000) {
            u = 1.0 + x;
            hu = hoog(u);
            k = (hu >> 20) - 1023;
            c = (k > 0) ? 1.0 - (u - x) : x - (u - 1.0);  // correctieterm
            c /= u;
        } else {
            u = x;
            hu = hoog(u);
            k = (hu >> 20) - 1023;
            c = 0;
        }
        hu &= 0x000fffff;
        if (hu < 0x6a09e) {
            u = met_hoog(u, u32(hu | 0x3ff00000));
        } else {
            k += 1;
            u = met_hoog(u, u32(hu | 0x3fe00000));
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
            return snel_som(dk * LN2_HI, c);
        }
        const double R = hfsq * (1.0 - 0.66666666666666666 * f);
        if (k == 0) return snel_som(f, -R);
        return min_verschil(dk * LN2_HI, R - (dk * LN2_LO + c), f);
    }
    const double s = f / (2.0 + f), z = s * s;
    const double R = z * (LG1 + z * (LG2 + z * (LG3 + z * (LG4 + z * (LG5 + z * (LG6 + z * LG7))))));
    if (k == 0) return snel_som(f, -(hfsq - s * (hfsq + R)));
    return min_verschil(dk * LN2_HI, hfsq - (s * (hfsq + R) + (dk * LN2_LO + c)), f);
}
} // namespace

double log1p(double x) {
    const i32 hx = hoog(x), ax = hx & 0x7fffffff;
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
WIS_INLINE DD maal_dd(DD a, DD b) {
    const DD p = twee_prod(a.h, b.h);
    return snel_som(p.h, p.l + (a.h * b.l + a.l * b.h));
}
// a^n voor a > 0 en 2 <= |n| <= 64, met alle tussenmachten binnen 2^-900..2^900: binair
// machtsverheffen in dubbel-dubbel (relatieve fout van de orde 2^-100), één afronding aan het
// eind. Exact als a^n representeerbaar is.
double macht_geheel(double a, int n) {
    int m = n < 0 ? -n : n;
    DD r{1.0, 0.0}, b{a, 0.0};
    bool eerste = true;
    for (;;) {
        if (m & 1) r = eerste ? b : maal_dd(r, b), eerste = false;
        m >>= 1;
        if (m == 0) break;
        b = maal_dd(b, b);
    }
    if (n > 0) return r.h + r.l;
    const double q = 1.0 / r.h;  // 1/(r.h + r.l) = q (1 + e)
    const DD p = twee_prod(q, r.h);
    const double e = ((1.0 - p.h) - p.l) - q * r.l;
    return q + q * e;
}
} // namespace

double pow(double x, double y) {
    // Snelle weg voor de exponenten die de kern het vaakst gebruikt (Bernsteinbasissen).
    if (y == 2.0) return x * x;  // ook voor ±0, ±inf, NaN de waarde van C99
    if (y == 1.0) return x;
    if (y == 3.0) {
        const double a = absw(x);
        if (a > 1e-250 && a < 1e100) {  // x^3 = x^2 x met twee exacte producten
            double xh, xl, ph, pl;
            splits(x, xh, xl);
            const double p = x * x;
            const double pr = ((xh * xh - p) + 2.0 * xh * xl) + xl * xl;  // x^2 = p + pr
            splits(p, ph, pl);
            const double q = p * x;
            const double qr = ((ph * xh - q) + ph * xl + pl * xh) + pl * xl;  // p x = q + qr
            return q + (qr + pr * x);
        }
    }
    const i32 hx = hoog(x), hy = hoog(y);
    const u32 lx = laag(x), ly = laag(y);
    i32 ix = hx & 0x7fffffff;
    const i32 iy = hy & 0x7fffffff;
    if ((u32(iy) | ly) == 0) return 1.0;  // x^±0 = 1, ook voor NaN
    if (x == 1.0) return 1.0;             // 1^y = 1, ook voor NaN (C99)
    if (x != x || y != y) return x + y;
    // yisint: 0 geen geheel getal, 1 oneven, 2 even (alleen nodig voor x < 0)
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
            if (((ix - 0x3ff00000) | yisint) == 0) z = NAN_W;  // (-1)^geen geheel getal
            else if (yisint == 1) z = -z;
        }
        return z;
    }
    int n = (hx >> 31) + 1;
    if ((n | yisint) == 0) return NAN_W;  // (x<0)^(geen geheel getal)
    double s = 1.0;
    if ((n | (yisint - 1)) == 0) s = -1.0;  // (x<0)^(oneven)
    if (absw(y) <= 64.0 && y == double(int(y))) {
        // Eigen aanvulling: gehele exponent (de kern rekent zo Bernsteinbasissen uit).
        const int m = int(absw(y)), e = (ix >> 20) - 1023;
        if ((e + 1) * m <= 900 && e * m >= -900) return s * macht_geheel(ax, int(y));
    }

    double t1, t2;
    if (iy > 0x41e00000) {  // |y| > 2^31
        if (iy > 0x43f00000) {  // |y| > 2^64: altijd over- of onderloop
            if (ix <= 0x3fefffff) return hy < 0 ? INF : 0.0;
            if (ix >= 0x3ff00000) return hy > 0 ? INF : 0.0;
        }
        if (ix < 0x3fefffff) return hy < 0 ? s * INF : s * 0.0;
        if (ix > 0x3ff00000) return hy > 0 ? s * INF : s * 0.0;
        // |1-x| <= 2^-20: log(x) met x - x^2/2 + x^3/3 - x^4/4
        // Afwijking van fdlibm: t heeft tot 33 bits, dus IVLN2_H*t (24 bits) is niet exact.
        // Splits t in een hoog deel van 21 bits (product exact) en een rest.
        const double t = ax - 1.0;
        const double th = laag_nul(t), tl = t - th;
        const double w = (t * t) * (0.5 - t * (0.3333333333333333333333 - t * 0.25));
        const double u = IVLN2_H * th;
        const double v = (tl * IVLN2_H + t * IVLN2_L) - w * IVLN2;
        t1 = laag_nul(u + v);
        t2 = v - (t1 - u);
    } else {
        n = 0;
        if (ix < 0x00100000) ax *= TWO53, n -= 53, ix = hoog(ax);  // subnormaal
        n += (ix >> 20) - 0x3ff;
        const i32 j = ix & 0x000fffff;
        ix = j | 0x3ff00000;
        int k;
        if (j <= 0x3988E) k = 0;       // |x| < sqrt(3/2)
        else if (j < 0xBB67A) k = 1;   // |x| < sqrt(3)
        else k = 0, n += 1, ix -= 0x00100000;
        ax = met_hoog(ax, u32(ix));
        // ss = s_h + s_l = (x-1)/(x+1) of (x-1.5)/(x+1.5)
        double u = ax - BP[k], v = 1.0 / (ax + BP[k]);
        const double ss = u * v;
        const double s_h = laag_nul(ss);
        double t_h = woorden(u32(((ix >> 1) | 0x20000000) + 0x00080000 + (k << 18)), 0);
        double t_l = ax - (t_h - BP[k]);
        const double s_l = v * ((u - s_h * t_h) - s_h * t_l);
        // log(ax)
        double s2 = ss * ss;
        double r = s2 * s2 * (L1 + s2 * (L2 + s2 * (L3 + s2 * (L4 + s2 * (L5 + s2 * L6)))));
        r += s_l * (s_h + ss);
        s2 = s_h * s_h;
        t_h = laag_nul(3.0 + s2 + r);
        t_l = r - ((t_h - 3.0) - s2);
        u = s_h * t_h;
        v = s_l * t_h + t_l * ss;
        const double p_h = laag_nul(u + v);
        const double p_l = v - (p_h - u);
        const double z_h = CP_H * p_h;
        const double z_l = CP_L * p_h + p_l * CP + DP_L[k];
        // log2(ax) = n + DP_H + z_h + z_l
        const double t = double(n);
        t1 = laag_nul(((z_h + z_l) + DP_H[k]) + t);
        t2 = z_l - (((t1 - t) - DP_H[k]) - z_h);
    }
    // (y1 + y2) (t1 + t2)
    const double y1 = laag_nul(y);
    const double p_l = (y - y1) * t1 + y * t2;
    double p_h = y1 * t1;
    double z = p_l + p_h;
    i32 j = hoog(z);
    const u32 iz = laag(z);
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
        const double t = woorden(u32(n & ~(0x000fffff >> k)), 0);
        n = ((n & 0x000fffff) | 0x00100000) >> (20 - k);
        if (j < 0) n = -n;
        p_h -= t;
    }
    double t = laag_nul(p_l + p_h);
    const double u = t * LG2_H;
    const double v = (p_l - (t - p_h)) * LG2W + t * LG2_L;
    z = u + v;
    const double w = v - (z - u);
    t = z * z;
    t1 = z - t * (EP1 + t * (EP2 + t * (EP3 + t * (EP4 + t * EP5))));
    const double r = (z * t1) / (t1 - 2.0) - (w + z * w);
    z = 1.0 - (r - z);
    j = hoog(z) + n * 0x100000;
    if ((j >> 20) <= 0) z = schaal(z, n);  // subnormale uitkomst
    else z = plus_exponent(z, n);
    return s * z;
}

// ================================================================ cbrt
// Eigen werk: x = b 2^(3q) met b in [1,8), beginwaarde uit een kwadratische interpolatie,
// drie Newtonstappen en een laatste correctie met de exacte rest b - t^3 in dubbel-dubbel.
double cbrt(double x) {
    if (x == 0 || !(absw(x) < INF)) return x + x;  // ±0, ±inf, NaN
    double a = absw(x);
    int k = 0;
    if (a < macht2(-1022)) a *= macht2(54), k = -18;  // subnormaal: cbrt(2^54) = 2^18
    const int e = int(bits(a) >> 52) - 1023;
    const double m = van((bits(a) & ((u64(1) << 52) - 1)) | (u64(1023) << 52));  // [1,2)
    const int q = e >= 0 ? e / 3 : -((-e + 2) / 3);
    const int rest = e - 3 * q;  // 0, 1, 2
    const double b = m * macht2(rest);
    static const double WORTEL[3] = {1.0, 1.2599210498948732, 1.5874010519681994};
    double t = (1.0 + (m - 1.0) * (0.2599210498948732 - 0.0590 * (m - 2.0))) * WORTEL[rest];
    for (int i = 0; i < 3; ++i) t = t - (t * t * t - b) / (3.0 * t * t);
    const DD t2 = twee_prod(t, t);
    const DD t3 = twee_prod(t2.h, t);
    const double t3l = t3.l + t2.l * t;
    const double rest_b = (b - t3.h) - t3l;  // b - t3.h is exact (Sterbenz)
    t = t + rest_b / (3.0 * t * t);
    t = t * macht2(q + k);
    return x < 0 ? -t : t;
}

// ================================================================ asinh, atanh
// Algoritme van fdlibm, met als eigen aanvulling de argumenten van log en log1p in
// dubbel-dubbel (fdlibm zelf haalt hier tot 1,6 ulp).
namespace {
const double LN2_HEEL = van(0x3FE62E42FEFA39EFull), LN2_STAART = van(0x3C7ABC9E3B39803Full);
} // namespace

double asinh(double x) {
    const i32 hx = hoog(x), ix = hx & 0x7fffffff;
    if (ix >= 0x7ff00000) return x + x;  // inf, NaN
    if (ix < 0x3e300000) return x;       // |x| < 2^-28
    const double a = absw(x);
    double w;
    if (ix > 0x41b00000) {  // |x| > 2^28: log(2a) = log(a) + ln2
        const DD L = log_dd(a);
        const DD s = twee_som(L.h, LN2_HEEL);
        w = s.h + (s.l + (L.l + LN2_STAART));
    } else if (ix > 0x40000000) {  // 2 < |x| <= 2^28: log(2a + 1/(sqrt(a^2+1) + a))
        const DD v = snel_som(a + a, 1.0 / (std::sqrt(a * a + 1.0) + a));
        const DD L = log_dd(v.h);
        w = L.h + (L.l + v.l / v.h);
    } else {  // log1p(a + a^2/(1 + sqrt(1 + a^2)))
        const DD a2 = twee_prod(a, a);
        DD o = twee_som(1.0, a2.h);
        o = snel_som(o.h, o.l + a2.l);  // 1 + a^2
        const double r = std::sqrt(o.h);
        const DD r2 = twee_prod(r, r);
        const double rl = (((o.h - r2.h) - r2.l) + o.l) / (2.0 * r);  // sqrt(1 + a^2) = r + rl
        DD n = snel_som(r, 1.0);
        n = snel_som(n.h, n.l + rl);  // noemer 1 + sqrt(1 + a^2)
        const double gh = a2.h / n.h;
        const DD p = twee_prod(gh, n.h);
        const double gl = ((((a2.h - p.h) - p.l) + a2.l) - gh * n.l) / n.h;
        DD v = twee_som(a, gh);
        v = snel_som(v.h, v.l + gl);
        const DD L = log1p_dd(v.h);
        w = L.h + (L.l + v.l / (1.0 + v.h));
    }
    return hx > 0 ? w : -w;
}

double atanh(double x) {
    const i32 hx = hoog(x), ix = hx & 0x7fffffff;
    if (x != x) return x + x;
    if (ix > 0x3ff00000 || (ix == 0x3ff00000 && laag(x) != 0)) return NAN_W;  // |x| > 1
    if (ix == 0x3ff00000) return hx > 0 ? INF : -INF;
    if (ix < 0x3e300000) return x;  // |x| < 2^-28
    // atanh(a) = log1p(q)/2 met q = 2a/(1-a), q in dubbel-dubbel
    const double a = absw(x);
    const DD d = snel_som(1.0, -a);  // 1 - a = d.h + d.l
    const double q = (a + a) / d.h;
    const DD p = twee_prod(q, d.h);
    const double dq = ((((a + a) - p.h) - p.l) - q * d.l) / d.h;
    const DD L = log1p_dd(q);
    const double t = 0.5 * (L.h + (L.l + dq / (1.0 + q)));
    return hx >= 0 ? t : -t;
}

} // namespace wkern::wis
