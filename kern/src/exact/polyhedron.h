#pragma once
// Convex polyhedra with rational vertices, exact.
#include "exact/plane_region.h"
#include <array>
#include <vector>

namespace wkern::exact {

using Point3=std::array<Q,3>;
Point3 operator+(const Point3& a,const Point3& b);
Point3 operator-(const Point3& a,const Point3& b);
Point3 operator*(const Point3& a,const Q& f);
Q dot(const Point3& a,const Point3& b);
Point3 cross(const Point3& a,const Point3& b);

struct Polyhedron {
    std::vector<Point3> points;
    std::vector<std::vector<int>> faces; // counterclockwise from outside; one face for all that lies in one plane
    std::vector<Point3> normals;         // outward, whole numbers without a common factor
};
// The convex hull; refused where the points lie in one plane.
Polyhedron convex_hull(const std::vector<Point3>& points);
// All sums of a point of a and a point of b.
Polyhedron minkowski_sum(const Polyhedron& a,const Polyhedron& b);

}
