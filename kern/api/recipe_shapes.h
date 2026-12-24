#pragma once
// The shapes of a recipe as data: numbers, profiles with arcs, walls, and a shape in another place or reflected. No solids here.
#include "concrete_internal.h"
#include "../src/core/recipe_json.h"
#include <array>
#include <optional>
#include <string>
#include <vector>

namespace concrete::recipe {
using W=wkern::parameters::W;
using NP=wkern::free11::P;

void require(bool ok,const std::string& reason);

// ---------------------------------------------------------------- values
W read_w(const std::string& json);
std::string text(const W&);
std::string number(double);
W w_number(double);
W w_text(const std::string&);
W w_list();
W w_point(NP);
double num(const W&);
NP point3(const W&);
NP np(P);
P cp(NP);
NP unit(NP);
bool is_expression(const W&); // "=H-150"
NP axis_of(const W&);         // "x", "y", "z" or a direction

// ---------------------------------------------------------------- profiles
// A corner of a closed profile, [x, y], [x, y, r] or [x, y, r, "large"] as in a sketch: its piece to the next corner is a line, or an
// arc of radius |r|, counter-clockwise when r > 0 and at most a half circle unless it is large.
struct Corner {
    double x=0,y=0,r=0;
    bool large=false;
};
std::vector<Corner> profile_of(const W&);
W w_profile(const std::vector<Corner>&);
bool has_arcs(const std::vector<Corner>&);
// The center of the arc from a to b.
std::array<double,2> center_of(const Corner& a,const Corner& b);
double signed_area(const std::vector<Corner>&); // positive when it runs counter-clockwise
std::vector<Corner> backwards(const std::vector<Corner>&);
// The profile with the side after corner i moved `left` to its left; the sides next to it stay where they are and become longer or
// shorter. Throws when they no longer meet.
std::vector<Corner> side_moved(std::vector<Corner>,std::size_t i,double left);

// ---------------------------------------------------------------- walls
// ["wall_z", line, left, right, closed, begin, height] (or _x, _y): along a line of corners, `left` to the left and `right` to the
// right of it as its profile has it, with mitred corners; closed (1) or with two ends (0).
bool is_wall(const std::string& kind);
bool is_prism(const std::string& kind);
// Its outline. An open wall: along the left side and back along the right. A closed one: the outer line, and the inner one after it.
struct Outline { std::vector<Corner> outer,inner; bool left_outside=true; };
Outline outline(const W& wall);
// The same shape in prisms: one, or for a closed wall the outer one and the one to take out of it. Any other shape as it is.
std::vector<W> without_walls(const W& shape);

// ---------------------------------------------------------------- places
// A turn of the coordinate axes onto each other, and then a shift. Sums keep to 1e-9 mm, so that they stay plain decimals.
struct Step {
    CubeTurn m{};
    NP d;
    static std::optional<Step> of(P axis,double degrees,NP d);
    static double plain(double x);
    NP turn(NP p) const;
    NP operator()(NP p) const;
};
// The same kind of shape in its new place, or nothing: then it needs a "rotate" around it.
std::optional<W> placed(W shape,const Step&);
// Reflected in the plane through the origin square to axis k: a shape, and an operation with its numbers filled in. Nothing for
// what has no such form.
std::optional<W> mirrored(W shape,int k);
std::optional<W> mirrored_operation(W operation,int k);

} // namespace concrete::recipe
