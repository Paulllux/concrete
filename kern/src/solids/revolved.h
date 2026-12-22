#pragma once
// Solids of revolution with chamfered or filleted circular edges.
//
// The solid is a region in the meridian half-plane (r >= 0, t = z). The booleans of cylinder, cone, sphere and
// slab are exact with numbers a + b·√c. A chamfer replaces a corner by a segment, a fillet by a tangent arc.
// Those points and all integrals follow with proven intervals (algebra::volume::Series). Volume and area follow
// from Pappus-Guldin and Green, with one rounding to binary64.
#include <array>
#include <memory>
#include <string>
#include <string_view>
#include <vector>

namespace wkern::revolved {

struct Command;
struct Solid;

// The operations of case 'name' from a recipe bank (JSON list of objects with "name" and "ops"). Empty if the
// case is not in it.
std::shared_ptr<const Command> find(std::string_view bank, std::string_view name);
// Empty if the recipe is not a solid of revolution about the z axis with at least one circular edge operation.
// Throws Unsupported on a refusal.
std::shared_ptr<const Solid> build(const Command& command);

struct Measurement {
    double volume, total_area;
    double volume_error, area_error;      // half interval width before rounding
    std::array<double,3> centroid;          // mm
    std::array<std::array<double,3>,3> inertia; // mm⁵ about the centroid
    std::array<double,3> error_centroid;
    std::array<std::array<double,3>,3> error_inertia;
    std::size_t bits;                          // precision used
    std::size_t faces_face, faces_cylinder, faces_cone, faces_sphere, faces_torus;
    // centroid and inertia not computed (the harness takes those of the mesh)
    bool without_shape = false;
};
Measurement measure(const Solid& l);
// volume = measure(l).volume, for the check of the mesh.
void write_stl(const Solid& l, const std::string& path, double volume);
void write_step(const Solid& l, const std::string& path);
// Solid of revolution whose r² is piecewise quadratic in z per height (paraboloid, ellipsoid and hyperboloids
// of revolution, united or intersected with sphere, cone and cylinder). Empty if the recipe has no "quadric"
// or "ruled_surface"; throws Unsupported on a refusal.
struct Quadric;
std::shared_ptr<const Quadric> quadric(const Command& command);
// Active meridian after the booleans. On [u,v] r² = a z² + b z + c.
struct Conic { double u, v, a, b, c; };
std::vector<Conic> profile_quadric(std::string_view operations);
Measurement measure(const Quadric& k);
void write_stl(const Quadric& k, const std::string& path, double volume);
// Planar region (ellipses, rectangle, convex path) extruded per layer, each loop at height z shifted by w(z):
// fillets, chamfers and offsets of elliptical edges. Empty without "curve_prism".
struct CurvedPrism;
std::shared_ptr<const CurvedPrism> curved_prism(const Command& command);
Measurement measure(const CurvedPrism& k);
void write_stl(const CurvedPrism& k, const std::string& path, double volume);
// Triaxial ellipsoid (whole or upper half) and box with a cavity (ellipsoid of revolution), grown or shrunk.
// Empty if the recipe does not fit.
struct Ellipsoid;
struct BoxCavity;
std::shared_ptr<const Ellipsoid> ellipsoid(const Command& command);
std::shared_ptr<const BoxCavity> box_cavity(const Command& command);
Measurement measure(const Ellipsoid& e);
Measurement measure(const BoxCavity& d);
void write_stl(const Ellipsoid& e, const std::string& path, double volume);
void write_stl(const BoxCavity& d, const std::string& path, double volume);
struct SaddleDrum;
// Drum under a bilinear saddle roof (degree-1 B-spline), optionally bored or cut flat through the saddle point.
std::shared_ptr<const SaddleDrum> saddle_drum(const Command& command);
Measurement measure(const SaddleDrum& t);
void write_stl(const SaddleDrum& t, const std::string& path, double volume);
struct Villarceau;
// Ring torus cut through its center by a bitangent plane (Villarceau circles).
std::shared_ptr<const Villarceau> villarceau(const Command& command);
Measurement measure(const Villarceau& v);
void write_stl(const Villarceau& v, const std::string& path, double volume);
struct ArcPrism;
// Prism on a G1 outline of arcs and lines, optionally with a cylinder on one of its arcs.
std::shared_ptr<const ArcPrism> arc_prism(const Command& command);
Measurement measure(const ArcPrism& b);
void write_stl(const ArcPrism& b, const std::string& path, double volume);
// The outline of an arc prism below and above, piece by piece, for a B-rep shell.
struct PerimeterPiece { bool arc; double cx, cy, r, a0, da, sx, sy, ex, ey; };
struct ArcPrismShape { std::vector<PerimeterPiece> lower, upper; double z0, z1; char axis; bool crown; };
ArcPrismShape shape(const ArcPrism& b);

} // namespace wkern::revolved
