#pragma once
// STL mesh of a B-rep and writing it as binary STL.
#include "core/types.h"

namespace wkern {

// Extra angle samples on small curved faces, with the existing mesh builder.
Mesh triangulate_stl(const BRep& bound);

// Binary STL in mm. Optionally also compares the volume of the rounded triangles with the exact B-rep volume in
// mm³.
void write_stl(const Mesh& mesh, const std::string& path, std::optional<double> volume = {});
// As write_stl, also for a solid with parts thinner than a float step, such as the slivers between the patches of a swept free body. Where write_stl
// refuses for that reason alone, every node keeps a place of its own at most a few float steps from the mesh, and only a triangle lower than that
// may turn over. The file stays closed. Not for a solid that may touch itself: that contact would open.
void write_thin_stl(const Mesh& mesh, const std::string& path, std::optional<double> volume = {});
// A solid thinner than the spacing of binary32 at its coordinates does not exist in a binary STL. Then the same mesh,
// with the same checks, goes out as STL text in doubles; if that fails too, the first reason stands.
void write_stl_or_text(const Mesh& mesh, const std::string& path, std::optional<double> volume = {});

} // namespace wkern
