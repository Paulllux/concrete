#pragma once
#include "features/feature_model.h"
#include "core/recipe_json.h"

// Sheet metal as a union of planar sketch extrusions that touch only in seams.
//
//   ["sheet_metal", {"thickness": t, "pieces": [piece, ...]}]
//
// A piece lies in the frame (o, u, v) and is extruded over "depth" (default t) along u x v. It is a sketch
// with holes or a bend:
//   {"o": point, "u": direction, "v": direction, "sketch": [node, ...], "holes": [hole, ...]}
//   {"o": point, "u": direction, "v": direction, "depth": b, "bend": {"radius": r, "end": [a, b]}}
//   node:  [x, y] (line to the next), [x, y, r] (arc to the next, r > 0 counterclockwise),
//          ["seam", x, y] (straight seam to the next: another piece connects there, no side face).
//   hole:  [x, y, r] (round) or [x, y, r, stroke] (slot along v).
//   bend:   ring sector with inner radius r and outer radius r + t, from the u axis to the direction (a, b),
//          with a seam at both ends.
//   point: [x, y, z] or {"p": [x, y, z], "along": [[length, direction], ...]}.
// Directions are normalized exactly to length one. Every seam must face an equally large seam of another piece;
// otherwise the kernel refuses.
namespace wkern::sheet_metal {
feat::Model build(const parameters::W& command);
}
