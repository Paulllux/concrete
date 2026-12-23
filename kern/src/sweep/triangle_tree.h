#pragma once
// The nearest triangles to a point. A search meets boxes all over the memory, so most of its time goes into waiting for them: a node holds the
// boxes of its four children in single precision, rounded outward, and the triangles lie in the order of the tree (a wide bounding volume
// hierarchy: Wald, Benthin and Boulos 2008; Ernst and Greiner 2008). The distances themselves are in double precision.
#include "nurbs/box_tree.h"
#include <array>
#include <utility>
#include <vector>

namespace wkern::body_sweep {
using free11::P;
using Triangle=std::array<P,3>;
// Squared distance from p to a triangle. place: optional, where the nearest point lies between the corners: t0 + v (t1 - t0) + w (t2 - t0).
double squared_distance(P p,const Triangle& t,std::array<double,2>* place=nullptr);
class TriangleTree {
public:
    TriangleTree()=default;
    explicit TriangleTree(const std::vector<Triangle>& triangles);
    // The number of the triangle nearest to p, below the squared distance `least`, which becomes its own; near, if there is none. close: optional,
    // gets the number and squared distance of every triangle at most `beyond` farther away than the nearest one, and maybe of others: the
    // caller looks again.
    int nearest(P p,double& least,int near,double beyond=0,std::vector<std::pair<int,double>>* close=nullptr) const;
private:
    struct alignas(16) Node { float lo[3][4],hi[3][4]; int child[4]; };        // child: a node, or ~ the place of a triangle
    std::vector<Node> nodes_;
    std::vector<Triangle> triangle_;                   // in the order of the tree
    std::vector<int> number_;                          // of each of them, as it was given
    int build(const std::vector<box_tree::Box>& box,int from,int until,double margin);
    int halve(const std::vector<box_tree::Box>& box,int from,int until);
};
}
