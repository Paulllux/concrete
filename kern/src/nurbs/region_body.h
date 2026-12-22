#pragma once
#include "nurbs/nurbs.h"
#include "exact/plane_region.h"

namespace wkern::nurbs {
// A number of a recipe, exact: a JSON number or a fraction in a text ("-12/7").
algebra::Fraction fraction(const parameters::W&);
// {"x": [c0, c1, ...], "y": [...], "from": t0, "to": t1}, from and to 0 and 1 where they are not given.
exact::PlaneCurve plane_curve(const parameters::W&);
// ["region", ...] with its booleans, extruded, twisted or revolved (region_body.cpp). False for another recipe.
bool region_body(Solid&,const parameters::W& recipe);
// The face of a curve turned fully about z, outward on its right (z up); a horizontal line gives a plane ring or disk.
void turn_face(Solid&,const Curve& meridian);
// Bodies along the normals of a curve given by formulas (formula_body.cpp). False for another recipe.
bool formula_body(Solid&,const parameters::W& recipe);
}
