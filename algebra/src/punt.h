#pragma once
// Point: exact algebraic point via a parameter and a quadratic extension; sign of a surface at it.
#include "drager.h"
#include "veelterm.h"
#include <memory>

namespace algebra {

struct Extension {
    Real y;
    Poly t,w,d; // old parameter and positive root are t(y)/d(y) and w(y)/d(y)
};
Extension extend(const Real& t, const Poly& rad);

struct Definition {
    std::vector<Surface> surfaces;
    Vector direction{}; // for a turning point: the linear projection functional
};
struct PointData;
// Copies share the bounds and coordinates, computed once.
class Point {
    std::shared_ptr<PointData> g_;
public:
    Point(Real t, std::array<Poly,3> xyz, Poly denominator = 1,
         std::shared_ptr<const Definition> source = {});
    explicit Point(Vector p);
    const Real& parameter() const;
    const Definition* definition() const;
    std::array<double,2> bounds(int i) const;
    std::array<std::array<Fraction,2>,3> enclose(int bits) const;
    friend int sign(const Surface&,const Point&);
    friend bool on_surface(const Surface&,const Point&);
    friend int sign_exact(const Surface&,const Point&);
    friend bool equal(const Point&,const Point&);
    friend Real coordinate(const Point&,int);
    friend int along(const Point&,const Point&,int);
};
Real coordinate(const Point& p, int i);
int sign(const Surface& d, const Point& p);
bool on_surface(const Surface& d, const Point& p);
int sign_exact(const Surface& d, const Point& p);
bool equal(const Point& a, const Point& b);
int order(const Real& a, const Real& b);
int along(const Point& a, const Point& b, int i); // on a branch increasing in i
inline bool inner(const Surface& d, const Point& p) { return sign(d,p) <= 0; }

enum class Step { is_double, double_double, exact };
Step last_step() noexcept;

} // namespace algebra
