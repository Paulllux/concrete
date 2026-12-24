#pragma once
// Kernel types: recipe operations, the B-rep, the mesh and shared helpers.

#include <cstdlib>
#include "core/integer.h"
#include <array>
#include <cstdint>
#include <memory>
#include <optional>
#include <stdexcept>
#include <string>
#include <vector>

namespace wkern {

using Coord = std::int64_t; // µm
using Point = std::array<Coord, 3>;
using Id = std::uint32_t;
constexpr Id none = UINT32_MAX;

// 'intersection' adds a condition to the most recent operand. So A minus (B ∩ C) is the sequence base A, subtract B, intersection
// C.
enum class OpKind { base, min, plus, chamfer, fillet, cut, fillet_all, section };
enum class Shape { box, cyl, sphere, cone, torus, rev, prism };
struct Placement {
    std::array<std::string, 10> numbers; // axis, degrees, center, offset
    std::shared_ptr<const Placement> inner; // nested rotation, applied first (or empty)
    bool operator==(const Placement& o) const {
        return numbers==o.numbers && bool(inner)==bool(o.inner) && (!inner || *inner==*o.inner);
    }
};
struct AxisPlacement {
    // Local origin and start parameter along the unnormalized axis.
    std::array<BigInt,3> origin;
    BigInt parameter, denominator;
};
// When the int64 grid overflows, the decimal numerators are kept. All lengths of a shape share one denominator, in µm.
struct FineSizes {
    std::array<BigInt,3> corner, sizes, direction;
    BigInt radius, end_radius, length, denominator;
};
namespace freeform { struct Geometry; }
enum class Choice { standard, edges, names };
struct Operation {
    OpKind kind;
    Point corner, sizes;
    Coord radius = 0;
    int axis = 1; // Cylinder or prism from corner with height sizes[axis].
    std::vector<std::array<Coord,2>> profile; // Polygon in the other two axes in xyz order, or vertices along y.
    bool upper = false; // Top edge at corner[2], otherwise length bound in sizes[1].
    Choice choice = Choice::standard;
    std::vector<std::array<Point,2>> edges;
    std::vector<std::string> names;
    Coord scale = 1; // Units per µm of edges. Only snap points may also be in nm.
    Shape shape = Shape::box;
    Point direction{};
    Coord length = 0, end_radius = 0;
    std::array<Coord,2> angles{};
    std::shared_ptr<const Placement> rotation;
    Coord unit = 1; // number of input units per µm
    bool general = false;
    std::shared_ptr<const AxisPlacement> axis_placement;
    std::shared_ptr<const FineSizes> fine;
};
struct Unsupported : std::runtime_error { using std::runtime_error::runtime_error; };
// Precondition of a route: otherwise the kernel refuses the case with this reason.
inline void require(bool ok,const char* reason) { if (!ok) throw Unsupported(reason); }
// Is this environment variable set (even empty)? Switches for tests, such as WKERN_NO_CACHE.
inline bool environment_set(const char* name) {
#ifdef _MSC_VER
    std::size_t n=0;
    return getenv_s(&n,nullptr,0,name)!=0 || n>0;
#else
    return std::getenv(name)!=nullptr;
#endif
}
inline constexpr double pi_d=3.14159265358979323846; // pi in double precision (pi() elsewhere is exact)
bool phase4(const std::vector<Operation>& ops);

struct Surd {
    BigInt a, b, c, d; // (a + b sqrt(c)) / d, d > 0
    double low, high;
    Surd(Coord n = 0);
    Surd(BigInt a, BigInt b, BigInt c, BigInt d);
    double value() const;
};
int compare(const Surd& a, const Surd& b);
struct SurdPoint { Surd x; Coord y; Surd z; };
struct Circle {
    Coord x, z, r;
    bool operator==(const Circle& b) const { return x == b.x && z == b.z && r == b.r; }
};

// Local axes u,v are cyclic after the normal axis. Axis 3 is a y-cylinder or y-arc; the positive arc sense is
// counterclockwise in xz. With axis 4, normal·p = level. With 5+k the circle lies in cyclic uv around axis k.
struct Surface { int axis; Coord level; Circle circle{}; Point normal{}; Id definition = none; };
struct Curve { int axis; Circle circle{}; int sense = 0; Surface face{}; Id definition = none; };
Curve mold_arc(const Curve& k, const Surface& lateral);
using AxisPlane = Surface;
using Segment = Curve;

struct Edge { Id a, b, forward, back; Curve curve; };
struct HalfEdge { Id begin, next, opposite, loop, edge; };
struct Loop { Id begin, face; };
struct Face {
    Surface surface;
    int sense;
    Id shell;
    std::vector<Id> loops; // Outer loop first on a planar surface.
};
struct Shell { std::vector<Id> faces; bool cavity = false; };
struct Names {
    std::vector<std::string> faces, edges; // Same indices as in BRep.
};
struct Ignored { Id operation, index; std::string reason; };

struct BRep {
    std::vector<Point> points;
    std::vector<Edge> edges;
    std::vector<HalfEdge> half_edges;
    std::vector<Loop> loops;
    std::vector<Face> faces;
    std::vector<Shell> shells;
    std::optional<Point> contact;
    // For round recipes these replace the integer points and contact location.
    std::vector<SurdPoint> round;
    std::optional<SurdPoint> round_contact;
    std::vector<std::array<Surd,3>> exact;
    std::optional<std::array<Surd,3>> place;
    std::vector<Ignored> ignored;
    std::shared_ptr<freeform::Geometry> freeform;
};

struct Fraction {
    BigInt numerator, denominator;
    // With a zero denominator the proven rounding holds. Error is half the interval width.
    double filleted = 0, error = 0;
    double value() const { return denominator.sign() ? round_off(numerator, denominator) : filleted; }
};

struct Mesh {
    std::vector<Point> points;
    std::vector<std::array<Id, 3>> triangles;
    std::vector<std::array<double, 3>> samples; // µm for round recipes
    bool empty_solid = false;
};

BRep build(const std::vector<Operation>& ops, Names* names = nullptr);
std::size_t num_vertices(const BRep& b);
Fraction volume(const BRep& bound); // mm³
std::string check(const BRep& bound); // Empty on success.
Mesh triangulate(const BRep& bound);
bool closed(const Mesh& mesh);
namespace freeform {
BRep build(const std::vector<Operation>& ops);
std::string check(const BRep& b);
Fraction volume(const BRep& b);
Mesh triangulate(const BRep& b);
}

} // namespace wkern
