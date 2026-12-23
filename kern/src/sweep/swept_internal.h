#pragma once
// Internal helpers of the swept route: vectors, JSON, mesh, triangulation, quadrature.
#include "core/instr.h"
#include "core/libm.h"
#include "core/types.h"
#include <array>
#include <cmath>
#include <functional>
#include <map>
#include <string>
#include <string_view>
#include <vector>

namespace wkern::swept10 {

constexpr double PI = 3.14159265358979323846;

using V3 = std::array<double, 3>;
using V2 = std::array<double, 2>;

inline V3 operator+(const V3& a, const V3& b) { return {a[0]+b[0], a[1]+b[1], a[2]+b[2]}; }
inline V3 operator-(const V3& a, const V3& b) { return {a[0]-b[0], a[1]-b[1], a[2]-b[2]}; }
inline V3 operator*(double s, const V3& a) { return {s*a[0], s*a[1], s*a[2]}; }
inline double dot(const V3& a, const V3& b) { return a[0]*b[0] + a[1]*b[1] + a[2]*b[2]; }
inline V3 cross(const V3& a, const V3& b) {
    return {a[1]*b[2]-a[2]*b[1], a[2]*b[0]-a[0]*b[2], a[0]*b[1]-a[1]*b[0]};
}
inline double norm(const V3& a) { return instr::sqrt(dot(a,a)); }
inline V3 unit(const V3& a) { return (1/norm(a))*a; }
// Rotation over the angle h about the unit vector axis. The sine and cosine are computed once: keep the object where
// several vectors turn over the same angle.
struct Turn {
    V3 axis{};
    double s = 0, c = 1;
    Turn() = default;
    Turn(const V3& axis_, double h) : axis(axis_) { const auto t = dmath::sincos(h); s = t.s; c = t.c; }
    V3 operator()(const V3& x) const { return c*x + s*cross(axis,x) + ((1-c)*dot(x,axis))*axis; }
};
inline V3 roll(const V3& x, const V3& axis, double h) { return Turn(axis,h)(x); }
// cos(h) x + sin(h) y
inline V3 on_circle(double h, const V3& x, const V3& y) { const auto t = dmath::sincos(h); return t.c*x + t.s*y; }
// Two unit vectors perpendicular to n and to each other, right-handed (u x v = n/|n|).
void base_perpendicular(const V3& n, V3& u, V3& v);

[[noreturn]] void refuse(const std::string& reason);

// ---------------------------------------------------------------- JSON
struct Json {
    enum OpKind { nothing, number, text, list, object } kind = nothing;
    double g = 0;
    std::string s;                       // also "true" or "false" where a number was written so
    std::vector<Json> a;
    std::vector<std::pair<std::string, Json>> o;
    const Json* field(std::string_view k) const;
    const Json& operator[](std::size_t i) const;
    std::size_t size() const { return a.size(); }
    double num() const;
    V3 v3() const;
};
Json read_json(std::string_view text);

// ---------------------------------------------------------------- net
struct Gauze {
    std::vector<V3> p;
    std::vector<std::array<Id, 3>> t;
    Id point(const V3& q) { p.push_back(q); return Id(p.size() - 1); }
    void three(Id a, Id b, Id c) { t.push_back({a, b, c}); }
    void four(Id a, Id b, Id c, Id d) { three(a, b, c); three(a, c, d); }
    Mesh mesh() const;   // samples in µm, unused points left out
};

// Polygon with holes in the plane: every loop a row of (point, node). The loop with the largest area is the outer
// boundary; the others are holes. Gives counter-clockwise triangles (2D).
std::vector<std::array<Id, 3>> triangulate(std::vector<std::vector<std::pair<V2, Id>>> loops);
// Convex hull of a point cloud, facing outward, added to g.
void hull(Gauze& g, const std::vector<V3>& points);
// Convex hull in 2D (counter-clockwise, without collinear points).
std::vector<V2> hull2(std::vector<V2> p);

// ---------------------------------------------------------------- quadrature
// Gauss-Legendre with n nodes on [a, b] (n <= 200).
double gl(const std::function<double(double)>& f, double a, double b, int n = 64);

} // namespace wkern::swept10
