#pragma once
// Sweep of a profile along a path: recipe, solid and models.
#include "features/feature_model.h"

namespace wkern::sweep {

// Sizes in mm. A loop is a polygon or one center with positive radius.
struct Loop10 {
    std::vector<feat::P> points;
    feat::R radius;
};

struct Recipe {
    std::vector<Loop10> profile, end_profile;
    std::string kind, angle, ending = "flat", orientation = "perpendicular";
    // Nodes in path order, or a point on the axis and the axis direction.
    std::vector<feat::P> path;
    feat::R degrees, pitch, windings;
    std::optional<feat::Op> addition;
};

struct Solid {
    feat::Model model;
    Mesh mesh; // own sampling if the standard skin is not enough
};
Solid build(const Recipe& o, bool with_step);
// Fine mesh and STEP after a successful partial revolution.
feat::Model arc_model(const Recipe& o);

void polygon_path(const Recipe& o, feat::Model& m);
void varying(const Recipe& o, feat::Model& m);
void helix(const Recipe& o, feat::Model& m, Mesh& mesh, bool with_step);

} // namespace wkern::sweep
