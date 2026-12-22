#pragma once
// Space: finite algebra with multiplication matrices; convert() gives a primitive element (Shape).
#include "veelterm.h"
#include <array>

namespace algebra::detail {
using Row = std::vector<BigInt>;
using Matrix = std::vector<Row>; // per column
struct Space {
    std::array<Matrix,3> m; // multiplication by x,y,z in a finite algebra
    BigInt d; // common denominator
};
struct Shape {
    Poly f;
    std::array<Poly,3> p;
    BigInt d;
    BigInt k; // parameter x+k*y+k²*z
};
Row apply_map(const Matrix& m, const Row& v);
BigInt lcm(const BigInt& a, const BigInt& b);
// Conversion succeeds only for a separating projection.
// Optionally project first onto the quotient space modulo the nilradical.
bool convert(const Space& r, BigInt k, Shape& out, const Matrix& trace = {});
} // namespace algebra::detail
