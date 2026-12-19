// Gegenereerd door tools/filtergen.py; niet met de hand wijzigen.
// Semi-statische filters met bewezen foutconstante (Melquiond & Pion 2007).
// Vereist binary64, afronden naar dichtstbij, /fp:strict (geen contractie tot FMA).
#pragma once
#include <algorithm>
#include <cmath>

namespace frans {
namespace exactverschil {
// Invoer: doubles met gehele waarden |x| < 2^52, zodat elk verschil exact is.
// teken van det[a-d; b-d; c-d] (vlakzijde)
// delta = 3.108624e-15 (bewezen bovengrens, exact als breuk berekend), 14 afgeronde knopen; grenzen 2^-323 <= m <= 2^338
// Geeft +1/-1 als het teken zeker is, 0 als de waarde exact nul is, 2 als de filter twijfelt.
inline int orient3d(const double* p, const double* q, const double* r, const double* s) {
    const double ax = p[0] - s[0], ay = p[1] - s[1], az = p[2] - s[2];
    const double bx = q[0] - s[0], by = q[1] - s[1], bz = q[2] - s[2];
    const double cx = r[0] - s[0], cy = r[1] - s[1], cz = r[2] - s[2];
    const double m_x = (std::max)((std::max)(std::fabs(ax), std::fabs(bx)), std::fabs(cx));
    const double m_y = (std::max)((std::max)(std::fabs(ay), std::fabs(by)), std::fabs(cy));
    const double m_z = (std::max)((std::max)(std::fabs(az), std::fabs(bz)), std::fabs(cz));
    if (m_x == 0) return 0;
    if (m_y == 0) return 0;
    if (m_z == 0) return 0;
    if (!(m_x >= 0x1p-323 && m_x <= 0x1p338) || !(m_y >= 0x1p-323 && m_y <= 0x1p338) || !(m_z >= 0x1p-323 && m_z <= 0x1p338)) return 2;
    const double t0 = by * cz;
    const double t1 = bz * cy;
    const double t2 = t0 - t1;
    const double t3 = ax * t2;
    const double t4 = cy * az;
    const double t5 = cz * ay;
    const double t6 = t4 - t5;
    const double t7 = bx * t6;
    const double t8 = t3 + t7;
    const double t9 = ay * bz;
    const double t10 = az * by;
    const double t11 = t9 - t10;
    const double t12 = cx * t11;
    const double t13 = t8 + t12;
    const double eps = 3.1086244689504407e-15 * m_x * m_y * m_z;
    return t13 > eps ? 1 : t13 < -eps ? -1 : 2;
}

// teken van |p-c|^2 - r^2 (buiten +)
// delta = 1.443290e-15 (bewezen bovengrens, exact als breuk berekend), 7 afgeronde knopen; grenzen 2^-485 <= m <= 2^508
// Geeft +1/-1 als het teken zeker is, 0 als de waarde exact nul is, 2 als de filter twijfelt.
inline int bolzijde(const double* p, const double* c, double r) {
    const double dx = p[0] - c[0], dy = p[1] - c[1], dz = p[2] - c[2], rr = r;
    const double m_d = (std::max)((std::max)((std::max)(std::fabs(dx), std::fabs(dy)), std::fabs(dz)), std::fabs(rr));
    if (m_d == 0) return 0;
    if (!(m_d >= 0x1p-485 && m_d <= 0x1p508)) return 2;
    const double t0 = dx * dx;
    const double t1 = dy * dy;
    const double t2 = t0 + t1;
    const double t3 = dz * dz;
    const double t4 = t2 + t3;
    const double t5 = rr * rr;
    const double t6 = t4 - t5;
    const double eps = 1.4432899320127043e-15 * m_d * m_d;
    return t6 > eps ? 1 : t6 < -eps ? -1 : 2;
}

// teken van |(p-a) x u|^2 - r^2 |u|^2 (buiten +)
// delta = 1.210143e-14 (bewezen bovengrens, exact als breuk berekend), 31 afgeronde knopen; grenzen 2^-242 <= m <= 2^253
// Geeft +1/-1 als het teken zeker is, 0 als de waarde exact nul is, 2 als de filter twijfelt.
inline int cilinderzijde(const double* p, const double* a, const double* u, double r) {
    const double dx = p[0] - a[0], dy = p[1] - a[1], dz = p[2] - a[2], rr = r;
    const double ux = u[0], uy = u[1], uz = u[2];
    const double m_d = (std::max)((std::max)((std::max)(std::fabs(dx), std::fabs(dy)), std::fabs(dz)), std::fabs(rr));
    const double m_u = (std::max)((std::max)(std::fabs(ux), std::fabs(uy)), std::fabs(uz));
    if (m_d == 0) return 0;
    if (m_u == 0) return 0;
    if (!(m_d >= 0x1p-242 && m_d <= 0x1p253) || !(m_u >= 0x1p-242 && m_u <= 0x1p253)) return 2;
    const double t0 = dy * uz;
    const double t1 = dz * uy;
    const double t2 = t0 - t1;
    const double t3 = dy * uz;
    const double t4 = dz * uy;
    const double t5 = t3 - t4;
    const double t6 = t2 * t5;
    const double t7 = dz * ux;
    const double t8 = dx * uz;
    const double t9 = t7 - t8;
    const double t10 = dz * ux;
    const double t11 = dx * uz;
    const double t12 = t10 - t11;
    const double t13 = t9 * t12;
    const double t14 = t6 + t13;
    const double t15 = dx * uy;
    const double t16 = dy * ux;
    const double t17 = t15 - t16;
    const double t18 = dx * uy;
    const double t19 = dy * ux;
    const double t20 = t18 - t19;
    const double t21 = t17 * t20;
    const double t22 = t14 + t21;
    const double t23 = rr * rr;
    const double t24 = ux * ux;
    const double t25 = uy * uy;
    const double t26 = t24 + t25;
    const double t27 = uz * uz;
    const double t28 = t26 + t27;
    const double t29 = t23 * t28;
    const double t30 = t22 - t29;
    const double eps = 1.2101430968414219e-14 * m_d * m_d * m_u * m_u;
    return t30 > eps ? 1 : t30 < -eps ? -1 : 2;
}

// teken van q |(x-a) x u|^2 - p ((x-a).u)^2 (buiten de dubbele kegel +)
// delta = 1.987299e-14 (bewezen bovengrens, exact als breuk berekend), 37 afgeronde knopen; grenzen 2^-194 <= m <= 2^202
// Geeft +1/-1 als het teken zeker is, 0 als de waarde exact nul is, 2 als de filter twijfelt.
inline int kegelzijde(const double* x, const double* a, const double* u, double tp, double tq) {
    const double dx = x[0] - a[0], dy = x[1] - a[1], dz = x[2] - a[2];
    const double ux = u[0], uy = u[1], uz = u[2];
    const double m_d = (std::max)((std::max)(std::fabs(dx), std::fabs(dy)), std::fabs(dz));
    const double m_u = (std::max)((std::max)(std::fabs(ux), std::fabs(uy)), std::fabs(uz));
    const double m_t = (std::max)(std::fabs(tp), std::fabs(tq));
    if (m_d == 0) return 0;
    if (m_u == 0) return 0;
    if (m_t == 0) return 0;
    if (!(m_d >= 0x1p-194 && m_d <= 0x1p202) || !(m_u >= 0x1p-194 && m_u <= 0x1p202) || !(m_t >= 0x1p-194 && m_t <= 0x1p202)) return 2;
    const double t0 = dy * uz;
    const double t1 = dz * uy;
    const double t2 = t0 - t1;
    const double t3 = dy * uz;
    const double t4 = dz * uy;
    const double t5 = t3 - t4;
    const double t6 = t2 * t5;
    const double t7 = dz * ux;
    const double t8 = dx * uz;
    const double t9 = t7 - t8;
    const double t10 = dz * ux;
    const double t11 = dx * uz;
    const double t12 = t10 - t11;
    const double t13 = t9 * t12;
    const double t14 = t6 + t13;
    const double t15 = dx * uy;
    const double t16 = dy * ux;
    const double t17 = t15 - t16;
    const double t18 = dx * uy;
    const double t19 = dy * ux;
    const double t20 = t18 - t19;
    const double t21 = t17 * t20;
    const double t22 = t14 + t21;
    const double t23 = tq * t22;
    const double t24 = dx * ux;
    const double t25 = dy * uy;
    const double t26 = t24 + t25;
    const double t27 = dz * uz;
    const double t28 = t26 + t27;
    const double t29 = dx * ux;
    const double t30 = dy * uy;
    const double t31 = t29 + t30;
    const double t32 = dz * uz;
    const double t33 = t31 + t32;
    const double t34 = t28 * t33;
    const double t35 = tp * t34;
    const double t36 = t23 - t35;
    const double eps = 1.9872992140790327e-14 * m_d * m_d * m_u * m_u * m_t;
    return t36 > eps ? 1 : t36 < -eps ? -1 : 2;
}

} // namespace exactverschil

namespace algemeen {
// Invoer: willekeurige doubles; de verschillen worden afgerond (o_i).
// teken van det[a-d; b-d; c-d] (vlakzijde)
// delta = 5.107026e-15 (bewezen bovengrens, exact als breuk berekend), 14 afgeronde knopen; grenzen 2^-323 <= m <= 2^338
// Geeft +1/-1 als het teken zeker is, 0 als de waarde exact nul is, 2 als de filter twijfelt.
inline int orient3d(const double* p, const double* q, const double* r, const double* s) {
    const double ax = p[0] - s[0], ay = p[1] - s[1], az = p[2] - s[2];
    const double bx = q[0] - s[0], by = q[1] - s[1], bz = q[2] - s[2];
    const double cx = r[0] - s[0], cy = r[1] - s[1], cz = r[2] - s[2];
    const double m_x = (std::max)((std::max)(std::fabs(ax), std::fabs(bx)), std::fabs(cx));
    const double m_y = (std::max)((std::max)(std::fabs(ay), std::fabs(by)), std::fabs(cy));
    const double m_z = (std::max)((std::max)(std::fabs(az), std::fabs(bz)), std::fabs(cz));
    if (m_x == 0) return 0;
    if (m_y == 0) return 0;
    if (m_z == 0) return 0;
    if (!(m_x >= 0x1p-323 && m_x <= 0x1p338) || !(m_y >= 0x1p-323 && m_y <= 0x1p338) || !(m_z >= 0x1p-323 && m_z <= 0x1p338)) return 2;
    const double t0 = by * cz;
    const double t1 = bz * cy;
    const double t2 = t0 - t1;
    const double t3 = ax * t2;
    const double t4 = cy * az;
    const double t5 = cz * ay;
    const double t6 = t4 - t5;
    const double t7 = bx * t6;
    const double t8 = t3 + t7;
    const double t9 = ay * bz;
    const double t10 = az * by;
    const double t11 = t9 - t10;
    const double t12 = cx * t11;
    const double t13 = t8 + t12;
    const double eps = 5.107025913275724e-15 * m_x * m_y * m_z;
    return t13 > eps ? 1 : t13 < -eps ? -1 : 2;
}

// teken van |p-c|^2 - r^2 (buiten +)
// delta = 2.331468e-15 (bewezen bovengrens, exact als breuk berekend), 7 afgeronde knopen; grenzen 2^-485 <= m <= 2^508
// Geeft +1/-1 als het teken zeker is, 0 als de waarde exact nul is, 2 als de filter twijfelt.
inline int bolzijde(const double* p, const double* c, double r) {
    const double dx = p[0] - c[0], dy = p[1] - c[1], dz = p[2] - c[2], rr = r;
    const double m_d = (std::max)((std::max)((std::max)(std::fabs(dx), std::fabs(dy)), std::fabs(dz)), std::fabs(rr));
    if (m_d == 0) return 0;
    if (!(m_d >= 0x1p-485 && m_d <= 0x1p508)) return 2;
    const double t0 = dx * dx;
    const double t1 = dy * dy;
    const double t2 = t0 + t1;
    const double t3 = dz * dz;
    const double t4 = t2 + t3;
    const double t5 = rr * rr;
    const double t6 = t4 - t5;
    const double eps = 2.33146835171283e-15 * m_d * m_d;
    return t6 > eps ? 1 : t6 < -eps ? -1 : 2;
}

// teken van |(p-a) x u|^2 - r^2 |u|^2 (buiten +)
// delta = 1.543210e-14 (bewezen bovengrens, exact als breuk berekend), 31 afgeronde knopen; grenzen 2^-243 <= m <= 2^253
// Geeft +1/-1 als het teken zeker is, 0 als de waarde exact nul is, 2 als de filter twijfelt.
inline int cilinderzijde(const double* p, const double* a, const double* u, double r) {
    const double dx = p[0] - a[0], dy = p[1] - a[1], dz = p[2] - a[2], rr = r;
    const double ux = u[0], uy = u[1], uz = u[2];
    const double m_d = (std::max)((std::max)((std::max)(std::fabs(dx), std::fabs(dy)), std::fabs(dz)), std::fabs(rr));
    const double m_u = (std::max)((std::max)(std::fabs(ux), std::fabs(uy)), std::fabs(uz));
    if (m_d == 0) return 0;
    if (m_u == 0) return 0;
    if (!(m_d >= 0x1p-243 && m_d <= 0x1p253) || !(m_u >= 0x1p-243 && m_u <= 0x1p253)) return 2;
    const double t0 = dy * uz;
    const double t1 = dz * uy;
    const double t2 = t0 - t1;
    const double t3 = dy * uz;
    const double t4 = dz * uy;
    const double t5 = t3 - t4;
    const double t6 = t2 * t5;
    const double t7 = dz * ux;
    const double t8 = dx * uz;
    const double t9 = t7 - t8;
    const double t10 = dz * ux;
    const double t11 = dx * uz;
    const double t12 = t10 - t11;
    const double t13 = t9 * t12;
    const double t14 = t6 + t13;
    const double t15 = dx * uy;
    const double t16 = dy * ux;
    const double t17 = t15 - t16;
    const double t18 = dx * uy;
    const double t19 = dy * ux;
    const double t20 = t18 - t19;
    const double t21 = t17 * t20;
    const double t22 = t14 + t21;
    const double t23 = rr * rr;
    const double t24 = ux * ux;
    const double t25 = uy * uy;
    const double t26 = t24 + t25;
    const double t27 = uz * uz;
    const double t28 = t26 + t27;
    const double t29 = t23 * t28;
    const double t30 = t22 - t29;
    const double eps = 1.5432100042289695e-14 * m_d * m_d * m_u * m_u;
    return t30 > eps ? 1 : t30 < -eps ? -1 : 2;
}

// teken van q |(x-a) x u|^2 - p ((x-a).u)^2 (buiten de dubbele kegel +)
// delta = 2.453593e-14 (bewezen bovengrens, exact als breuk berekend), 37 afgeronde knopen; grenzen 2^-194 <= m <= 2^202
// Geeft +1/-1 als het teken zeker is, 0 als de waarde exact nul is, 2 als de filter twijfelt.
inline int kegelzijde(const double* x, const double* a, const double* u, double tp, double tq) {
    const double dx = x[0] - a[0], dy = x[1] - a[1], dz = x[2] - a[2];
    const double ux = u[0], uy = u[1], uz = u[2];
    const double m_d = (std::max)((std::max)(std::fabs(dx), std::fabs(dy)), std::fabs(dz));
    const double m_u = (std::max)((std::max)(std::fabs(ux), std::fabs(uy)), std::fabs(uz));
    const double m_t = (std::max)(std::fabs(tp), std::fabs(tq));
    if (m_d == 0) return 0;
    if (m_u == 0) return 0;
    if (m_t == 0) return 0;
    if (!(m_d >= 0x1p-194 && m_d <= 0x1p202) || !(m_u >= 0x1p-194 && m_u <= 0x1p202) || !(m_t >= 0x1p-194 && m_t <= 0x1p202)) return 2;
    const double t0 = dy * uz;
    const double t1 = dz * uy;
    const double t2 = t0 - t1;
    const double t3 = dy * uz;
    const double t4 = dz * uy;
    const double t5 = t3 - t4;
    const double t6 = t2 * t5;
    const double t7 = dz * ux;
    const double t8 = dx * uz;
    const double t9 = t7 - t8;
    const double t10 = dz * ux;
    const double t11 = dx * uz;
    const double t12 = t10 - t11;
    const double t13 = t9 * t12;
    const double t14 = t6 + t13;
    const double t15 = dx * uy;
    const double t16 = dy * ux;
    const double t17 = t15 - t16;
    const double t18 = dx * uy;
    const double t19 = dy * ux;
    const double t20 = t18 - t19;
    const double t21 = t17 * t20;
    const double t22 = t14 + t21;
    const double t23 = tq * t22;
    const double t24 = dx * ux;
    const double t25 = dy * uy;
    const double t26 = t24 + t25;
    const double t27 = dz * uz;
    const double t28 = t26 + t27;
    const double t29 = dx * ux;
    const double t30 = dy * uy;
    const double t31 = t29 + t30;
    const double t32 = dz * uz;
    const double t33 = t31 + t32;
    const double t34 = t28 * t33;
    const double t35 = tp * t34;
    const double t36 = t23 - t35;
    const double eps = 2.453592884421599e-14 * m_d * m_d * m_u * m_u * m_t;
    return t36 > eps ? 1 : t36 < -eps ? -1 : 2;
}

} // namespace algemeen

namespace kern {
// Alle invoerfouten <= 2^-50 maal het maximum van hun rij.
// rooster geeft aan dat de oorspronkelijke invoer geheel is.
// teken 2 vraagt een volgende trap, geheel markeert exacte binary64.
struct Besluit { int teken; bool geheel; };

// Radiale volgorde van cirkels in het snijpunt.
// delta <= 1.7763568394002517e-14, 7 afgeronde knopen, homogene graden x=1, z=1.
inline Besluit draai(double ax, double az, double bx, double bz, double px, double pz, double fout_x, double fout_z, bool rooster) {
    const double m_x = (std::max)((std::max)(1., 0x1p50 * fout_x), (std::max)((std::max)(std::fabs(bx), std::fabs(ax)), std::fabs(px)));
    const double m_z = (std::max)((std::max)(1., 0x1p50 * fout_z), (std::max)((std::max)(std::fabs(pz), std::fabs(az)), std::fabs(bz)));
    if (!(m_x <= 0x1p508 && m_z <= 0x1p508 && fout_x >= 0 && fout_z >= 0)) return {2,false};
    const double t0 = bx - ax;
    const double t1 = pz - az;
    const double t2 = t0 * t1;
    const double t3 = bz - az;
    const double t4 = px - ax;
    const double t5 = t3 * t4;
    const double t6 = t2 - t5;
    const double schaal = m_x * m_z;
    if (rooster && fout_x == 0 && fout_z == 0 && schaal <= 0x1.ffffffffffff9p+49) return {(t6>0)-(t6<0),true};
    const double eps = 1.7763568394002524e-14 * schaal;
    return {t6 > eps ? 1 : t6 < -eps ? -1 : 2,false};
}

// Cirkelpaar. De tweede straal is getekend.
// delta <= 2.7533531010703901e-14, 11 afgeronde knopen, homogene graden d=2.
inline Besluit afstand(double ax, double az, double ar, double bx, double bz, double br, bool rooster) {
    const double m_d = (std::max)(1., (std::max)((std::max)((std::max)((std::max)((std::max)(std::fabs(ax), std::fabs(bx)), std::fabs(az)), std::fabs(bz)), std::fabs(ar)), std::fabs(br)));
    if (!(m_d <= 0x1p507)) return {2,false};
    const double t0 = ax - bx;
    const double t1 = t0 * t0;
    const double t2 = az - bz;
    const double t3 = t2 * t2;
    const double t4 = t1 + t3;
    const double t5 = ar + br;
    const double t6 = t5 * t5;
    const double t7 = t4 - t6;
    const double schaal = m_d * m_d;
    if (rooster && schaal <= 0x1.5555555555550p+49) return {(t7>0)-(t7<0),true};
    const double eps = 2.7533531010703907e-14 * schaal;
    return {t7 > eps ? 1 : t7 < -eps ? -1 : 2,false};
}

// Volgorde langs dezelfde snijtak.
// delta <= 1.9984014443252818e-15, 1 afgeronde knopen, homogene graden d=1.
inline Besluit verschil(double x, double y, double fout_d) {
    const double m_d = (std::max)((std::max)(1., 0x1p50 * fout_d), (std::max)(std::fabs(x), std::fabs(y)));
    if (!(m_d <= 0x1p1019 && fout_d >= 0)) return {2,false};
    const double t0 = x - y;
    const double schaal = m_d;
    const double eps = 1.9984014443252826e-15 * schaal;
    return {t0 > eps ? 1 : t0 < -eps ? -1 : 2,false};
}

// Vergelijk homogene coördinaten a/x en b/y met positieve noemers.
// delta <= 3.9968028886505659e-15, 3 afgeronde knopen, homogene graden a=1, b=1.
inline Besluit langs(double a, double x, double b, double y) {
    const double m_a = (std::max)(1., (std::max)(std::fabs(a), std::fabs(x)));
    const double m_b = (std::max)(1., (std::max)(std::fabs(y), std::fabs(b)));
    if (!(m_a <= 0x1p509 && m_b <= 0x1p509)) return {2,false};
    const double t0 = a * y;
    const double t1 = b * x;
    const double t2 = t0 - t1;
    const double schaal = m_a * m_b;
    const double eps = 3.996802888650567e-15 * schaal;
    return {t2 > eps ? 1 : t2 < -eps ? -1 : 2,false};
}

// n.X - d W met bijkomende absolute fout op de gehele uitkomst.
// delta <= 8.5487172896137101e-15, 7 afgeronde knopen, homogene graden n=1, d=1.
inline Besluit vlak(const double* x, double w, const double* n, double d, double fout_d, bool rooster, double marge) {
    const double m_n = (std::max)(1., (std::max)((std::max)((std::max)(std::fabs(n[0]), std::fabs(n[1])), std::fabs(n[2])), std::fabs(d)));
    const double m_d = (std::max)((std::max)(1., 0x1p50 * fout_d), (std::max)((std::max)((std::max)(std::fabs(x[0]), std::fabs(x[1])), std::fabs(x[2])), std::fabs(w)));
    if (!(m_n <= 0x1p508 && m_d <= 0x1p508 && fout_d >= 0 && marge >= 0)) return {2,false};
    const double t0 = n[0] * x[0];
    const double t1 = n[1] * x[1];
    const double t2 = t0 + t1;
    const double t3 = n[2] * x[2];
    const double t4 = t2 + t3;
    const double t5 = d * w;
    const double t6 = t4 - t5;
    const double schaal = m_n * m_d;
    if (rooster && fout_d == 0 && marge == 0 && schaal <= 0x1.ffffffffffff9p+50) return {(t6>0)-(t6<0),true};
    const double eps = (std::max)(2. * marge, 2. * (8.548717289613712e-15 * schaal));
    return {t6 > eps ? 1 : t6 < -eps ? -1 : 2,false};
}

// Punt tegen bol.
// delta <= 3.0864200084579371e-14, 13 afgeronde knopen, homogene graden d=2.
inline Besluit bol(const double* x, const double* p, double r, double fout_d, bool rooster) {
    const double m_d = (std::max)((std::max)(1., 0x1p50 * fout_d), (std::max)((std::max)((std::max)((std::max)((std::max)((std::max)(std::fabs(x[0]), std::fabs(p[0])), std::fabs(x[1])), std::fabs(p[1])), std::fabs(x[2])), std::fabs(p[2])), std::fabs(r)));
    if (!(m_d <= 0x1p507 && fout_d >= 0)) return {2,false};
    const double t0 = x[0] - p[0];
    const double t1 = t0 * t0;
    const double t2 = x[1] - p[1];
    const double t3 = t2 * t2;
    const double t4 = t1 + t3;
    const double t5 = x[2] - p[2];
    const double t6 = t5 * t5;
    const double t7 = t4 + t6;
    const double t8 = r * r;
    const double t9 = t7 - t8;
    const double schaal = m_d * m_d;
    if (rooster && fout_d == 0 && schaal <= 0x1.3b13b13b13b0ep+49) return {(t9>0)-(t9<0),true};
    const double eps = 3.0864200084579383e-14 * schaal;
    return {t9 > eps ? 1 : t9 < -eps ? -1 : 2,false};
}

// Punt tegen cilinder.
// delta <= 3.5094149808401269e-13, 43 afgeronde knopen, homogene graden n=2, d=2.
inline Besluit cilinder(const double* x, const double* p, const double* n, double r, double fout_d, bool rooster) {
    const double m_n = (std::max)(1., (std::max)((std::max)(std::fabs(n[0]), std::fabs(n[1])), std::fabs(n[2])));
    const double m_d = (std::max)((std::max)(1., 0x1p50 * fout_d), (std::max)((std::max)((std::max)((std::max)((std::max)((std::max)(std::fabs(x[0]), std::fabs(p[0])), std::fabs(x[1])), std::fabs(p[1])), std::fabs(x[2])), std::fabs(p[2])), std::fabs(r)));
    if (!(m_n <= 0x1p252 && m_d <= 0x1p252 && fout_d >= 0)) return {2,false};
    const double t0 = n[0] * n[0];
    const double t1 = n[1] * n[1];
    const double t2 = t0 + t1;
    const double t3 = n[2] * n[2];
    const double t4 = t2 + t3;
    const double t5 = x[0] - p[0];
    const double t6 = t5 * t5;
    const double t7 = x[1] - p[1];
    const double t8 = t7 * t7;
    const double t9 = t6 + t8;
    const double t10 = x[2] - p[2];
    const double t11 = t10 * t10;
    const double t12 = t9 + t11;
    const double t13 = t4 * t12;
    const double t14 = n[0] * t5;
    const double t15 = n[1] * t7;
    const double t16 = t14 + t15;
    const double t17 = n[2] * t10;
    const double t18 = t16 + t17;
    const double t19 = t18 * t18;
    const double t20 = t13 - t19;
    const double t21 = r * r;
    const double t22 = t4 * t21;
    const double t23 = t20 - t22;
    const double schaal = m_n * m_n * m_d * m_d;
    if (rooster && fout_d == 0 && schaal <= 0x1.b4e81b4e81b41p+46) return {(t23>0)-(t23<0),true};
    const double eps = 3.509414980840129e-13 * schaal;
    return {t23 > eps ? 1 : t23 < -eps ? -1 : 2,false};
}

// Punt tegen kegel met tan² = t/l.
// delta <= 6.1151084196353774e-13, 55 afgeronde knopen, homogene graden t=1, n=2, d=2.
inline Besluit kegel(const double* x, const double* p, const double* n, double t, double l, double fout_d, bool rooster) {
    const double m_t = (std::max)(1., (std::max)(std::fabs(l), std::fabs(t)));
    const double m_n = (std::max)(1., (std::max)((std::max)(std::fabs(n[0]), std::fabs(n[1])), std::fabs(n[2])));
    const double m_d = (std::max)((std::max)(1., 0x1p50 * fout_d), (std::max)((std::max)((std::max)((std::max)((std::max)(std::fabs(x[0]), std::fabs(p[0])), std::fabs(x[1])), std::fabs(p[1])), std::fabs(x[2])), std::fabs(p[2])));
    if (!(m_t <= 0x1p201 && m_n <= 0x1p201 && m_d <= 0x1p201 && fout_d >= 0)) return {2,false};
    const double t0 = n[0] * n[0];
    const double t1 = n[1] * n[1];
    const double t2 = t0 + t1;
    const double t3 = n[2] * n[2];
    const double t4 = t2 + t3;
    const double t5 = x[0] - p[0];
    const double t6 = t5 * t5;
    const double t7 = x[1] - p[1];
    const double t8 = t7 * t7;
    const double t9 = t6 + t8;
    const double t10 = x[2] - p[2];
    const double t11 = t10 * t10;
    const double t12 = t9 + t11;
    const double t13 = t4 * t12;
    const double t14 = n[0] * t5;
    const double t15 = n[1] * t7;
    const double t16 = t14 + t15;
    const double t17 = n[2] * t10;
    const double t18 = t16 + t17;
    const double t19 = t18 * t18;
    const double t20 = t13 - t19;
    const double t21 = l * t20;
    const double t22 = t18 * t18;
    const double t23 = t * t22;
    const double t24 = t21 - t23;
    const double schaal = m_t * m_n * m_n * m_d * m_d;
    if (rooster && fout_d == 0 && schaal <= 0x1.2f684bda12f5ep+46) return {(t24>0)-(t24<0),true};
    const double eps = 6.115108419635381e-13 * schaal;
    return {t24 > eps ? 1 : t24 < -eps ? -1 : 2,false};
}

// Bolpaar met getekende tweede straal.
// delta <= 3.7747582837255348e-14, 15 afgeronde knopen, homogene graden d=2.
inline Besluit bolpaar(const double* x, const double* p, double r, double s, bool rooster) {
    const double m_d = (std::max)(1., (std::max)((std::max)((std::max)((std::max)((std::max)((std::max)((std::max)(std::fabs(x[0]), std::fabs(p[0])), std::fabs(x[1])), std::fabs(p[1])), std::fabs(x[2])), std::fabs(p[2])), std::fabs(r)), std::fabs(s)));
    if (!(m_d <= 0x1p507)) return {2,false};
    const double t0 = x[0] - p[0];
    const double t1 = t0 * t0;
    const double t2 = x[1] - p[1];
    const double t3 = t2 * t2;
    const double t4 = t1 + t3;
    const double t5 = x[2] - p[2];
    const double t6 = t5 * t5;
    const double t7 = t4 + t6;
    const double t8 = r + s;
    const double t9 = r + s;
    const double t10 = t8 * t9;
    const double t11 = t7 - t10;
    const double schaal = m_d * m_d;
    if (rooster && schaal <= 0x1.ffffffffffff7p+48) return {(t11>0)-(t11<0),true};
    const double eps = 3.774758283725536e-14 * schaal;
    return {t11 > eps ? 1 : t11 < -eps ? -1 : 2,false};
}

// Bol en cilindermantel met getekende tweede straal.
// delta <= 3.9124259387790592e-13, 45 afgeronde knopen, homogene graden n=2, d=2.
inline Besluit mantelpaar(const double* x, const double* p, const double* n, double r, double s, bool rooster) {
    const double m_n = (std::max)(1., (std::max)((std::max)(std::fabs(n[0]), std::fabs(n[1])), std::fabs(n[2])));
    const double m_d = (std::max)(1., (std::max)((std::max)((std::max)((std::max)((std::max)((std::max)((std::max)(std::fabs(x[0]), std::fabs(p[0])), std::fabs(x[1])), std::fabs(p[1])), std::fabs(x[2])), std::fabs(p[2])), std::fabs(r)), std::fabs(s)));
    if (!(m_n <= 0x1p252 && m_d <= 0x1p252)) return {2,false};
    const double t0 = n[0] * n[0];
    const double t1 = n[1] * n[1];
    const double t2 = t0 + t1;
    const double t3 = n[2] * n[2];
    const double t4 = t2 + t3;
    const double t5 = x[0] - p[0];
    const double t6 = t5 * t5;
    const double t7 = x[1] - p[1];
    const double t8 = t7 * t7;
    const double t9 = t6 + t8;
    const double t10 = x[2] - p[2];
    const double t11 = t10 * t10;
    const double t12 = t9 + t11;
    const double t13 = t4 * t12;
    const double t14 = n[0] * t5;
    const double t15 = n[1] * t7;
    const double t16 = t14 + t15;
    const double t17 = n[2] * t10;
    const double t18 = t16 + t17;
    const double t19 = t18 * t18;
    const double t20 = t13 - t19;
    const double t21 = r + s;
    const double t22 = r + s;
    const double t23 = t21 * t22;
    const double t24 = t4 * t23;
    const double t25 = t20 - t24;
    const double schaal = m_n * m_n * m_d * m_d;
    if (rooster && schaal <= 0x1.861861861860cp+46) return {(t25>0)-(t25<0),true};
    const double eps = 3.912425938779061e-13 * schaal;
    return {t25 > eps ? 1 : t25 < -eps ? -1 : 2,false};
}

// Twee niet-evenwijdige cilindermantels met getekende tweede straal.
// delta <= 1.2985168496015873e-12, 63 afgeronde knopen, homogene graden n=2, m=2, d=2.
inline Besluit kruispaar(const double* x, const double* p, const double* n, const double* m, double r, double s, bool rooster) {
    const double m_n = (std::max)(1., (std::max)((std::max)(std::fabs(n[1]), std::fabs(n[2])), std::fabs(n[0])));
    const double m_m = (std::max)(1., (std::max)((std::max)(std::fabs(m[2]), std::fabs(m[1])), std::fabs(m[0])));
    const double m_d = (std::max)(1., (std::max)((std::max)((std::max)((std::max)((std::max)((std::max)((std::max)(std::fabs(x[0]), std::fabs(p[0])), std::fabs(x[1])), std::fabs(p[1])), std::fabs(x[2])), std::fabs(p[2])), std::fabs(r)), std::fabs(s)));
    if (!(m_n <= 0x1p167 && m_m <= 0x1p167 && m_d <= 0x1p167)) return {2,false};
    const double t0 = n[1] * m[2];
    const double t1 = n[2] * m[1];
    const double t2 = t0 - t1;
    const double t3 = x[0] - p[0];
    const double t4 = t2 * t3;
    const double t5 = n[2] * m[0];
    const double t6 = n[0] * m[2];
    const double t7 = t5 - t6;
    const double t8 = x[1] - p[1];
    const double t9 = t7 * t8;
    const double t10 = t4 + t9;
    const double t11 = n[0] * m[1];
    const double t12 = n[1] * m[0];
    const double t13 = t11 - t12;
    const double t14 = x[2] - p[2];
    const double t15 = t13 * t14;
    const double t16 = t10 + t15;
    const double t17 = t16 * t16;
    const double t18 = t2 * t2;
    const double t19 = t7 * t7;
    const double t20 = t18 + t19;
    const double t21 = t13 * t13;
    const double t22 = t20 + t21;
    const double t23 = r + s;
    const double t24 = t23 * t23;
    const double t25 = t22 * t24;
    const double t26 = t17 - t25;
    const double schaal = m_n * m_n * m_m * m_m * m_d * m_d;
    if (rooster && schaal <= 0x1.5555555555548p+45) return {(t26>0)-(t26<0),true};
    const double eps = 1.2985168496015883e-12 * schaal;
    return {t26 > eps ? 1 : t26 < -eps ? -1 : 2,false};
}

// Hoogte² min (r+s)², maal de kwadraatnorm van de as.
// delta <= 2.1804780203638117e-13, 27 afgeronde knopen, homogene graden n=2, d=2.
inline Besluit kap(const double* x, const double* p, const double* n, double r, double s, bool rooster) {
    const double m_n = (std::max)(1., (std::max)((std::max)(std::fabs(n[0]), std::fabs(n[1])), std::fabs(n[2])));
    const double m_d = (std::max)(1., (std::max)((std::max)((std::max)((std::max)((std::max)((std::max)((std::max)(std::fabs(x[0]), std::fabs(p[0])), std::fabs(x[1])), std::fabs(p[1])), std::fabs(x[2])), std::fabs(p[2])), std::fabs(r)), std::fabs(s)));
    if (!(m_n <= 0x1p252 && m_d <= 0x1p252)) return {2,false};
    const double t0 = x[0] - p[0];
    const double t1 = n[0] * t0;
    const double t2 = x[1] - p[1];
    const double t3 = n[1] * t2;
    const double t4 = t1 + t3;
    const double t5 = x[2] - p[2];
    const double t6 = n[2] * t5;
    const double t7 = t4 + t6;
    const double t8 = t7 * t7;
    const double t9 = n[0] * n[0];
    const double t10 = n[1] * n[1];
    const double t11 = t9 + t10;
    const double t12 = n[2] * n[2];
    const double t13 = t11 + t12;
    const double t14 = r + s;
    const double t15 = r + s;
    const double t16 = t14 * t15;
    const double t17 = t13 * t16;
    const double t18 = t8 - t17;
    const double schaal = m_n * m_n * m_d * m_d;
    if (rooster && schaal <= 0x1.555555555554cp+47) return {(t18>0)-(t18<0),true};
    const double eps = 2.180478020363813e-13 * schaal;
    return {t18 > eps ? 1 : t18 < -eps ? -1 : 2,false};
}

// Teken van de hoogte langs de as.
// delta <= 1.3100631690576853e-14, 8 afgeronde knopen, homogene graden n=1, d=1.
inline Besluit hoogte(const double* x, const double* p, const double* n, bool rooster) {
    const double m_n = (std::max)(1., (std::max)((std::max)(std::fabs(n[0]), std::fabs(n[1])), std::fabs(n[2])));
    const double m_d = (std::max)(1., (std::max)((std::max)((std::max)((std::max)((std::max)(std::fabs(x[0]), std::fabs(p[0])), std::fabs(x[1])), std::fabs(p[1])), std::fabs(x[2])), std::fabs(p[2])));
    if (!(m_n <= 0x1p508 && m_d <= 0x1p508)) return {2,false};
    const double t0 = x[0] - p[0];
    const double t1 = n[0] * t0;
    const double t2 = x[1] - p[1];
    const double t3 = n[1] * t2;
    const double t4 = t1 + t3;
    const double t5 = x[2] - p[2];
    const double t6 = n[2] * t5;
    const double t7 = t4 + t6;
    const double schaal = m_n * m_d;
    if (rooster && schaal <= 0x1.5555555555550p+50) return {(t7>0)-(t7<0),true};
    const double eps = 1.3100631690576858e-14 * schaal;
    return {t7 > eps ? 1 : t7 < -eps ? -1 : 2,false};
}

// Eenzijdigheid van een bol of evenwijdige mantel t.o.v. een vlak.
// delta <= 1.6919798895287418e-13, 21 afgeronde knopen, homogene graden n=2, d=2.
inline Besluit scheiding(const double* x, const double* p, const double* n, double r, double fout_d, double fout_n) {
    const double m_n = (std::max)((std::max)(1., 0x1p50 * fout_n), (std::max)((std::max)(std::fabs(n[0]), std::fabs(n[1])), std::fabs(n[2])));
    const double m_d = (std::max)((std::max)(1., 0x1p50 * fout_d), (std::max)((std::max)((std::max)((std::max)((std::max)((std::max)(std::fabs(x[0]), std::fabs(p[0])), std::fabs(x[1])), std::fabs(p[1])), std::fabs(x[2])), std::fabs(p[2])), std::fabs(r)));
    if (!(m_n <= 0x1p252 && m_d <= 0x1p252 && fout_d >= 0 && fout_n >= 0)) return {2,false};
    const double t0 = x[0] - p[0];
    const double t1 = n[0] * t0;
    const double t2 = x[1] - p[1];
    const double t3 = n[1] * t2;
    const double t4 = t1 + t3;
    const double t5 = x[2] - p[2];
    const double t6 = n[2] * t5;
    const double t7 = t4 + t6;
    const double t8 = t7 * t7;
    const double t9 = r * 1.;
    const double t10 = r * 1.;
    const double t11 = t9 * t10;
    const double t12 = t8 - t11;
    const double schaal = m_n * m_n * m_d * m_d;
    const double eps = 1.6919798895287429e-13 * schaal;
    return {t12 > eps ? 1 : t12 < -eps ? -1 : 2,false};
}

// Stand van de twee eenheidsrichtingen.
// delta <= 6.2172489379008798e-15, 5 afgeronde knopen, homogene graden n=1, d=1.
inline Besluit loodrecht(const double* n, const double* x, double fout_n, double fout_d) {
    const double m_n = (std::max)((std::max)(1., 0x1p50 * fout_n), (std::max)((std::max)(std::fabs(n[0]), std::fabs(n[1])), std::fabs(n[2])));
    const double m_d = (std::max)((std::max)(1., 0x1p50 * fout_d), (std::max)((std::max)(std::fabs(x[0]), std::fabs(x[1])), std::fabs(x[2])));
    if (!(m_n <= 0x1p508 && m_d <= 0x1p508 && fout_n >= 0 && fout_d >= 0)) return {2,false};
    const double t0 = n[0] * x[0];
    const double t1 = n[1] * x[1];
    const double t2 = t0 + t1;
    const double t3 = n[2] * x[2];
    const double t4 = t2 + t3;
    const double schaal = m_n * m_d;
    const double eps = 6.217248937900881e-15 * schaal;
    return {t4 > eps ? 1 : t4 < -eps ? -1 : 2,false};
}

// Vlak op de genormaliseerde kaart.
// delta <= 1.3100631690576853e-14, 8 afgeronde knopen, homogene graden n=1, d=1.
inline constexpr double vlakzijde_delta = 1.3100631690576858e-14;
inline constexpr double vlakzijde_grens = 0x1p508;
inline Besluit vlakzijde(const double* x, const double* p, const double* n, double fout_d, double fout_n) {
    const double m_n = (std::max)((std::max)(1., 0x1p50 * fout_n), (std::max)((std::max)(std::fabs(n[0]), std::fabs(n[1])), std::fabs(n[2])));
    const double m_d = (std::max)((std::max)(1., 0x1p50 * fout_d), (std::max)((std::max)((std::max)((std::max)((std::max)(std::fabs(x[0]), std::fabs(p[0])), std::fabs(x[1])), std::fabs(p[1])), std::fabs(x[2])), std::fabs(p[2])));
    if (!(m_n <= 0x1p508 && m_d <= 0x1p508 && fout_d >= 0 && fout_n >= 0)) return {2,false};
    const double t0 = x[0] - p[0];
    const double t1 = n[0] * t0;
    const double t2 = x[1] - p[1];
    const double t3 = n[1] * t2;
    const double t4 = t1 + t3;
    const double t5 = x[2] - p[2];
    const double t6 = n[2] * t5;
    const double t7 = t4 + t6;
    const double schaal = m_n * m_d;
    const double eps = 1.3100631690576858e-14 * schaal;
    return {t7 > eps ? 1 : t7 < -eps ? -1 : 2,false};
}

// Bol (n=0 en k=0), cilinder (k=0) of kegel op de snijkaart.
// delta <= 6.488143355909435e-13, 59 afgeronde knopen, homogene graden d=2, n=2, k=2.
inline constexpr double kaart_delta = 6.48814335590944e-13;
inline constexpr double kaart_grens = 0x1p168;
inline Besluit kaart(const double* x, const double* p, const double* n, double r, double k, double fout_d, double fout_n, double fout_k) {
    const double m_d = (std::max)((std::max)(1., 0x1p50 * fout_d), (std::max)((std::max)((std::max)((std::max)((std::max)((std::max)(std::fabs(x[0]), std::fabs(p[0])), std::fabs(x[1])), std::fabs(p[1])), std::fabs(x[2])), std::fabs(p[2])), std::fabs(r)));
    const double m_n = (std::max)((std::max)(1., 0x1p50 * fout_n), (std::max)((std::max)(std::fabs(n[0]), std::fabs(n[1])), std::fabs(n[2])));
    const double m_k = (std::max)((std::max)(1., 0x1p50 * fout_k), std::fabs(k));
    if (!(m_d <= 0x1p168 && m_n <= 0x1p168 && m_k <= 0x1p168 && fout_d >= 0 && fout_n >= 0 && fout_k >= 0)) return {2,false};
    const double t0 = x[0] - p[0];
    const double t1 = t0 * t0;
    const double t2 = x[1] - p[1];
    const double t3 = t2 * t2;
    const double t4 = t1 + t3;
    const double t5 = x[2] - p[2];
    const double t6 = t5 * t5;
    const double t7 = t4 + t6;
    const double t8 = t7 * 1.;
    const double t9 = t8 * 1.;
    const double t10 = n[0] * t0;
    const double t11 = n[1] * t2;
    const double t12 = t10 + t11;
    const double t13 = n[2] * t5;
    const double t14 = t12 + t13;
    const double t15 = t14 * t14;
    const double t16 = t9 - t15;
    const double t17 = t16 * 1.;
    const double t18 = t17 * 1.;
    const double t19 = r * 1.;
    const double t20 = t19 * 1.;
    const double t21 = k * t14;
    const double t22 = t20 + t21;
    const double t23 = t22 * t22;
    const double t24 = t18 - t23;
    const double schaal = m_d * m_d * m_n * m_n * m_k * m_k;
    const double eps = 6.48814335590944e-13 * schaal;
    return {t24 > eps ? 1 : t24 < -eps ? -1 : 2,false};
}

} // namespace kern
} // namespace frans
