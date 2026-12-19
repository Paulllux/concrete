#pragma once
// Drager: vlak, cilinder, kegel, bol of torus als homogene impliciete vergelijking.
#include "breuk.h"
#include <array>

namespace algebra {

using Maat = std::int64_t;
using Vector = std::array<Maat,3>;
enum class Soort { vlak, cilinder, kegel, bol, torus };
struct Drager {
    Soort soort;
    Vector p{}, as{};
    Maat r = 0, R = 0;
    Geheel d;
    Breuk tan2;
};

inline Drager vlak(Vector as, Geheel d) {
    if (as == Vector{}) throw std::invalid_argument("normaal nul");
    Drager a{Soort::vlak}; a.as = as; a.d = std::move(d); return a;
}
inline Drager bol(Vector p, Maat r) {
    if (r <= 0) throw std::invalid_argument("bolstraal");
    return {Soort::bol,p,{},r};
}
inline Drager cilinder(Vector p, Vector as, Maat r) {
    if (as == Vector{} || r <= 0) throw std::invalid_argument("cilinder");
    return {Soort::cilinder,p,as,r};
}
inline Drager kegel(Vector p, Vector as, Breuk tan2) {
    if (as == Vector{} || tan2.teken() <= 0) throw std::invalid_argument("kegel");
    return {Soort::kegel,p,as,0,0,{},std::move(tan2)};
}
inline Drager torus(Vector p, Vector as, Maat R, Maat r) {
    if (as == Vector{} || r <= 0 || R <= 0) throw std::invalid_argument("torus");
    return {Soort::torus,p,as,r,R};
}

// Homogene F(X,Y,Z,W). Geen normalisatie van de as. Binnen is negatief.
// Bij een vlak moet het teken nog met het teken van W vermenigvuldigd worden.
template<class T> T impliciet(const Drager& a, const std::array<T,3>& x, const T& w) {
    if (a.soort == Soort::vlak)
        return T(a.as[0])*x[0] + T(a.as[1])*x[1] + T(a.as[2])*x[2] - T(a.d)*w;
    T u = x[0]-T(a.p[0])*w, v = x[1]-T(a.p[1])*w, hoogte = x[2]-T(a.p[2])*w;
    T leng = u*u + v*v + hoogte*hoogte;
    T r = T(a.r)*w;
    if (a.soort == Soort::bol) return leng - r*r;
    T i(a.as[0]), j(a.as[1]), k(a.as[2]);
    T as2 = i*i + j*j + k*k, h = i*u + j*v + k*hoogte;
    T dwars = as2*leng - h*h;
    if (a.soort == Soort::cilinder) return dwars - as2*(r*r);
    if (a.soort == Soort::kegel) return T(a.tan2.n)*dwars - T(a.tan2.t)*(h*h);
    T R = T(a.R)*w;
    T q = leng + R*R - r*r;
    return as2*(q*q) - T(4)*(R*R)*dwars;
}

inline Geheel waarde(const Drager& d, Vector v) {
    return impliciet<Geheel>(d,{v[0],v[1],v[2]},1);
}
} // namespace algebra
