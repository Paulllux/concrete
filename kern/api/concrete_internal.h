#pragma once
// Internals of the API: the state of a solid and the bridge to the kernel's routes.
#include "concrete.h"
#include "../src/core/types.h"
#include "../src/nurbs/nurbs.h"
#include <optional>

namespace wkern::feat { struct Model; }

namespace concrete {

// One operation of the recipe for the exact kernel (same language as the brep-bench recipes).
// One of the 24 turns that carry the coordinate axes onto each other, as whole numbers: quarter turns about an axis, half turns about
// the diagonal of a side of a cube and thirds of a turn about the diagonal of the cube. Nothing for any other turn.
using CubeTurn = std::array<std::array<int,3>,3>;
std::optional<CubeTurn> cube_turn(P axis,double degrees);

struct ExactOp {
    std::string kind; // base, subtract, add, intersect, chamfer, fillet, shell, offset
    std::string shape;  // JSON of the shape for base/subtract/add/intersect
    std::vector<std::array<P,2>> edges; // chamfer/fillet: envelope per edge
    std::vector<P> face_points;           // shell: a point inside every open face; chamfer: inside every reference face
    double size=0;                       // distance, radius, thickness
    double second=0,degrees=0;           // chamfer with reference faces: the other distance, or the angle; draft: the angle
    P pull,neutral;                      // draft: the pull direction and a point of the neutral plane
    std::string json() const;
};

struct State {
    // Recipe for the exact kernel; empty for a free form (only the shell below).
    std::vector<ExactOp> ops;
    // Result of the exact kernel (one of the two) ...
    std::shared_ptr<const wkern::BRep> brep;
    std::shared_ptr<const wkern::feat::Model> model;
    // ... and the general B-rep with NURBS faces: at once for a free form, otherwise on first demand (mesh,
    // edges, faces, an operation outside the exact kernel).
    mutable std::shared_ptr<const wkern::nurbs::Solid> shell;
    bool open=false; // open sheet solid (shell only): edges with a single face, no volume
    mutable std::shared_ptr<const Mass> mass;
    mutable std::shared_ptr<const Mass> quadrature; // see quadrature_of
    mutable bool centroid=false; // the centroid in there is good to 1e-9 of the size of the solid
    mutable std::shared_ptr<const Display> display; // last requested, with its chord
    mutable double chord=0;
    mutable double fine_chord=0; // the chord of the mesh for the queries, once known
    // A rotated solid also remembers the solid before the rotation and the rotations themselves, symbolically
    // (point, axis and angle as given, on their grid). Two solids with exactly the same rotations are combined
    // in their own frame and the result is rotated afterwards: touching and coincidence are then decided on the
    // unrotated sizes (whole mm stay whole mm), not on the coordinates rounded after cos and sin.
    struct Rotation { P point,axis; double degrees=0; };
    std::shared_ptr<const State> local;
    std::vector<Rotation> rotations;
};

const wkern::nurbs::Solid& shell_of(const State&);
// Volume and area with their error bounds, centroid and inertia only where they come for free: for the checks of an operation.
// Measured once per solid.
const Mass& quadrature_of(const State&);
// The intersection of a and b; difference becomes a - b when the same operation gives it, otherwise it stays empty.
Solid intersection(const Solid& a,const Solid& b,std::optional<Solid>& difference);

// A recipe (the operations as JSON, without the brackets of the list) through the exact kernel, as Model builds
// it (model.cpp). empty: the kernel proved that the result has no volume (touching does not count); the state
// is then empty. A refusal throws, with the reason.
struct RecipeOutcome { std::shared_ptr<State> state; bool empty=false; };
RecipeOutcome build_ops(const std::string& ops);

// Mesh for the viewport (api/concrete_mesh.cpp).
Display remesh(const wkern::nurbs::Solid&,double chord);
// Points along an edge within the chord (both ends included).
// The polyline of a curve within a chord; at: its parameters.
std::vector<wkern::nurbs::P> sample_mesh(const wkern::nurbs::Curve&,double chord,std::vector<double>* at=nullptr);

// The kernel's reasons that code tests for.
inline bool is_empty_solid(const std::string& reason) { return reason=="empty solid"; }
inline bool mentions(const std::string& reason,std::initializer_list<const char*> texts) {
    for (const char* t:texts) if (reason.find(t)!=std::string::npos) return true;
    return false;
}

} // namespace concrete
