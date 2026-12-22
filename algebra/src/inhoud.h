#pragma once
// Proven interval bounds (Bounds) and volumes, series and boundary flux of quadrics, in µm and µm³.

#include "drager.h"
#include "veelterm.h"
#include <array>
#include <functional>
#include <utility>

namespace algebra::volume {

// Closed interval in µm³ (dimensionless for K and E). Add contributions before rounding.
struct Bounds {
    BigInt low, high, denominator = 1;
};
Bounds operator+(const Bounds& a, const Bounds& b);
Bounds operator-(const Bounds& a, const Bounds& b);
Bounds operator*(const Bounds& a, const BigInt& k);
Bounds operator/(const Bounds& a, const BigInt& k);
inline Bounds bounds(const Fraction& q) { return {q.t,q.t,q.n}; }
Bounds bounds(const Real& x, std::size_t p);

struct Proof {
    Bounds range;             // in µm³
    std::size_t bits;
    double value;              // in the chosen unit
    BigInt units;            // rounded directly, without an intermediate double
};
using Computation = std::function<Bounds(std::size_t)>;
Proof round(const Computation& compute, const BigInt& unit = 1000000000,
            std::size_t maximum = 3072);

Bounds cone(BigInt lower, BigInt upper, BigInt height, std::size_t p);
Bounds cylinder(BigInt radius, BigInt height, std::size_t p);
Bounds sphere_zone(BigInt radius, BigInt z0, BigInt z1, std::size_t p);
Bounds sphere(BigInt radius, std::size_t p);
Bounds torus(BigInt R, BigInt r, std::size_t p);

struct Elliptic { Bounds K, E; };
Elliptic elliptic(BigInt a, BigInt R, std::size_t p); // modulus a/R in [0,1)
Bounds crossing(BigInt R, BigInt a, std::size_t p);     // perpendicular and central
Bounds wall_hole(BigInt outer, BigInt inner, BigInt a, std::size_t p);
using Three = std::array<BigInt,3>;
// Infinite cylinders, non-parallel axes. Difference of two axis points.
Bounds crossing(BigInt R, BigInt a, const Three& axis1, const Three& axis2,
                 const Three& difference, std::size_t p);
Bounds crossing(const Surface& cyl1, const Surface& cyl2, std::size_t p);
// Two parallel cylinders, over the given length along the axis.
Bounds parallel(const Surface& cyl1, const Surface& cyl2, BigInt length, std::size_t p);
// Intersection of coaxial spheres, (double) cones and cylinders.
// The axis runs from origin + t0*axis to origin + t1*axis.
Bounds coaxial(const std::vector<Surface>& surfaces, Vector origin, Vector axis,
                 const Real& t0, const Real& t1, std::size_t p);

// Taylor coefficients of a trim edge. Use t.constant(...) for a constant
// at the same precision. All operations round the interval outward.
struct Series {
    struct Band { BigInt l, h; };
    std::size_t bits;
    std::vector<Band> c;
    Series constant(const BigInt& n) const;
    Series constant(const Bounds& g) const;
};
Series operator+(const Series& a, const Series& b);
Series operator-(const Series& a, const Series& b);
Series operator*(const Series& a, const Series& b);
Series operator/(const Series& a, const Series& b);
Series operator+(Series a, const BigInt& b);
Series operator-(Series a, const BigInt& b);
Series operator*(Series a, const BigInt& b);
Series operator/(Series a, const BigInt& b);
Series operator-(Series a);
inline Series operator+(const BigInt& a, Series b) { return std::move(b) + a; }
inline Series operator-(const BigInt& a, Series b) { return -std::move(b) + a; }
inline Series operator*(const BigInt& a, Series b) { return std::move(b) * a; }
Series operator/(const BigInt& a, const Series& b);
Series root(const Series& x);
Series atan(const Series& x);

// In the local right-handed frame the z direction is 'axis' and x follows
// the projection of 'base' onto the plane perpendicular to 'axis'.
struct Lateral {
    enum Kind { plane, straight, round, cone } kind;
    BigInt R = 0, r = 0, h = 1; // straight: radius R at z=0, r at z=h
                                // cone: apex at center, tan²=|r|/h, sign of r picks the half
    Three center{}, axis{0,0,1}, base{1,0,0};
    bool behind = false; // round: add π to the meridian angle
    BigInt level = 0;     // plane: axis·(X-center) = level
};
Lateral lateral(const Surface& surface, Vector base = {}, int half = 1);

// Plane: u=x, v=y. Straight: u=tan(θ/2), v=z. Round: u=tan(θ/2), v=tan(φ/2),
// radius R+r cos φ, z=r sin φ. Oriented loops, t from 0 to 1 per edge.
using BoundaryFn = std::function<std::pair<Series,Series>(const Series&)>;
Bounds flux(const Lateral& m, const std::vector<BoundaryFn>& edges, std::size_t p);
// Rectangle in the same chart. For the full turn in θ use circuit().
Bounds cell(const Lateral& m, const Bounds& u0, const Bounds& u1,
            const Bounds& v0, const Bounds& v1, std::size_t p);
Bounds circuit(const Lateral& m, const Bounds& v0, const Bounds& v1, std::size_t p);

} // namespace algebra::volume
