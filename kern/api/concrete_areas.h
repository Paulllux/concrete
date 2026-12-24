#pragma once
// The areas that lines enclose in the plane: the faces of a planar graph.
#include <array>
#include <vector>

namespace concrete::areas {
using D2=std::array<double,2>;
struct Area {
    std::vector<std::vector<D2>> loops; // the outer one counterclockwise, then the holes clockwise
    D2 inside{};                        // a point well inside
};
// lines: each from node to node, as samples; they meet only at their ends, where they share a point within `same`. Lines that
// coincide may both be given. A line that ends inside an area does not divide it.
std::vector<Area> enclosed(std::vector<std::vector<D2>> lines,double same);
} // namespace concrete::areas
