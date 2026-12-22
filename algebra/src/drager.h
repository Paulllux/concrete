#pragma once
// Surface: plane, cylinder, cone, sphere or torus as a homogeneous implicit equation.
#include "breuk.h"
#include <array>

namespace algebra {

using Coord = std::int64_t;
using Vector = std::array<Coord,3>;
enum class Kind { plane, cylinder, cone, sphere, torus };
struct Surface {
    Kind kind;
    Vector p{}, axis{};
    Coord r = 0, R = 0;
    BigInt d;
    Fraction tan2;
};

inline Surface face(Vector axis, BigInt d) {
    if (axis == Vector{}) throw std::invalid_argument("zero normal");
    Surface a{Kind::plane}; a.axis = axis; a.d = std::move(d); return a;
}
inline Surface sphere(Vector p, Coord r) {
    if (r <= 0) throw std::invalid_argument("sphere radius");
    return {Kind::sphere,p,{},r};
}
inline Surface cylinder(Vector p, Vector axis, Coord r) {
    if (axis == Vector{} || r <= 0) throw std::invalid_argument("cylinder");
    return {Kind::cylinder,p,axis,r};
}
inline Surface cone(Vector p, Vector axis, Fraction tan2) {
    if (axis == Vector{} || tan2.sign() <= 0) throw std::invalid_argument("cone");
    return {Kind::cone,p,axis,0,0,{},std::move(tan2)};
}
inline Surface torus(Vector p, Vector axis, Coord R, Coord r) {
    if (axis == Vector{} || r <= 0 || R <= 0) throw std::invalid_argument("torus");
    return {Kind::torus,p,axis,r,R};
}

// Homogeneous F(X,Y,Z,W). The axis is not normalized. Inside is negative.
// For a plane the sign must still be multiplied by the sign of W.
template<class T> T implicit(const Surface& a, const std::array<T,3>& x, const T& w) {
    if (a.kind == Kind::plane)
        return T(a.axis[0])*x[0] + T(a.axis[1])*x[1] + T(a.axis[2])*x[2] - T(a.d)*w;
    T u = x[0]-T(a.p[0])*w, v = x[1]-T(a.p[1])*w, height = x[2]-T(a.p[2])*w;
    T len = u*u + v*v + height*height;
    T r = T(a.r)*w;
    if (a.kind == Kind::sphere) return len - r*r;
    T i(a.axis[0]), j(a.axis[1]), k(a.axis[2]);
    T axis2 = i*i + j*j + k*k, h = i*u + j*v + k*height;
    T transverse = axis2*len - h*h;
    if (a.kind == Kind::cylinder) return transverse - axis2*(r*r);
    if (a.kind == Kind::cone) return T(a.tan2.n)*transverse - T(a.tan2.t)*(h*h);
    T R = T(a.R)*w;
    T q = len + R*R - r*r;
    return axis2*(q*q) - T(4)*(R*R)*transverse;
}

inline BigInt value(const Surface& d, Vector v) {
    return implicit<BigInt>(d,{v[0],v[1],v[2]},1);
}
} // namespace algebra
