#pragma once
// Certified bounds on the signed distance to a closed surface given by triangles: an adaptively sampled distance field (Frisken, Perry,
// Rockwood and Jones 2000). The distance is 1-Lipschitz, so at x it differs by at most |x - c| from its value at the center c of the cell
// of x. Cells are divided near the surface only.
//
// The side of a cell center does not come from a normal but from connection: the segment between two centers does not meet the surface if
// their distances to it add up to more than its length. Every connected group of centers then gets the winding number of its deepest one,
// which small gaps between the triangles do not disturb. A center whose side stays unknown gives no bound.
#include "nurbs/box_tree.h"
#include <array>
#include <vector>

namespace wkern::body_sweep {
using free11::P;
// The solid angle of a triangle seen from the origin, positive if it turns its back (Van Oosterom and Strackee 1983).
double solid_angle(P a,P b,P c);
class DistanceField {
public:
    // deviation: largest distance between the triangles and the surface they stand for; finest: size of the smallest cells.
    DistanceField(std::vector<std::array<P,3>> triangles,double deviation,double finest);
    // The signed distance (negative inside) lies between the two. Far away from the surface the bounds are poor but true.
    struct Bound { double low,high; };
    Bound at(P x) const;
    // Distance to the nearest triangle, exact; near: in, a triangle to begin with or -1; out, that triangle.
    double distance(P x,int& near) const;
    // The same, and in `close` every triangle that lies at most `beyond` farther away, with its distance, by number.
    double distance(P x,int& near,double beyond,std::vector<std::pair<int,double>>& close) const;
    // Where the point of a triangle nearest to x lies between its corners: (v, w) for t0 + v (t1 - t0) + w (t2 - t0).
    std::array<double,2> place(P x,int triangle) const;
    std::size_t cells() const { return cells_.size(); }
    std::size_t triangles() const { return triangle_.size(); }
    std::size_t unknown=0;                             // centers without a side
    P lo,hi;                                           // box around the surface
private:
    // d: from the center to its nearest triangle; child: the first of eight; side: +1 outside, -1 inside, 0 unknown. Small, for a search looks
    // at thousands of them all over the solid; the center follows from the way to the cell.
    struct Cell {
        double d=0;
        int child=-1;
        signed int nearest:30,side:2;
        Cell():nearest(0),side(0) {}
    };
    std::vector<std::array<P,3>> triangle_;
    box_tree::Tree tree_;
    std::vector<Cell> cells_;                          // first the grid of the coarsest cells
    P origin_;
    double size_=0,deviation_=0;
    int n_[3]={0,0,0};
    int find(P x,P& center) const;                     // the smallest cell around x, or -1
    P middle(int i,int j,int k) const { return origin_+P{(i+.5)*size_,(j+.5)*size_,(k+.5)*size_}; }     // of a coarsest cell
    static P part(P center,double h,int i) { return center+P{i&1?.25*h:-.25*h,i&2?.25*h:-.25*h,i&4?.25*h:-.25*h}; }     // of child i of a cell of size h
    double winding(P x) const;
    void sides(const std::vector<P>& center);
};
}
