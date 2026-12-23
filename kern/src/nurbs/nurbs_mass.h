#pragma once
#include "nurbs/nurbs.h"
#include <optional>

// Building blocks of measuring a face (nurbs_mass.cpp).
namespace wkern::nurbs {
// Adaptive quadrature along an edge. noise: an absolute lower bound per unit of the parameter.
M boundary_integral(double a,double b,const std::function<M(double)>& f,int depth=0,double noise=0);
// A side of the patch that is one point (the pole of a sphere, the apex of a cone): fixed parameter (0: u, 1: v) and its value.
struct Side { int axis; double w; P point; };
std::vector<Side> degenerate_sides(const Patch&,double size);
double extent(const Patch&); // largest coordinate vector of its poles, at least 1
// A face of a cylinder, cone, sphere or torus, by its label, from its boundary alone; no value where that does not apply.
std::optional<M> revolved(const Solid&,const Field&);
}
