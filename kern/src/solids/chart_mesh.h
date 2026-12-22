#pragma once
// Mesh per face chart with shared edge samples, inner points and separated fans.
#include "core/types.h"

namespace wkern::freeform {
using Sample6=std::array<double,3>;
struct MeshChart {
    Shape shape; // box for a plane, otherwise cyl, cone or sphere
    Sample6 p,axis; // point on plane or center/base, unit normal or unit axis
    double r,h,end; // lower radius, height and upper radius
    Sample6 pole; // direction from the sphere center to a point outside the active region
    bool square=false;
};
// One chart per B-rep face. One row per edge, including start and end. mesh.samples holds the shared nodes and
// edge samples in input units.
void edge_mesh(const BRep& bound,const std::vector<MeshChart>& charts,
             const std::vector<std::vector<Id>>& rows,Mesh& mesh,bool repair);
// Insert inner points into a planar chart, keeping all edge chords.
void refine_chart(Mesh& chart,const std::vector<Sample6>& points);
void separate_fans(Mesh& mesh);
}
