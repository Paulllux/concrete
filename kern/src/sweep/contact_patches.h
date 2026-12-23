#pragma once
// The regions of a contact complex as polynomial patches: every region is cut into four-sided pieces, and each piece gets a tensor
// Chebyshev interpolant of the exact point, halved until the measured deviation is small enough.
//
// Sides stay shared. A patch knows each of its sides as a stretch of a curve with a number; two patches with stretches of the same
// curve agree there, and where one ends halfway along the other, that point becomes an extra vertex of the other's domain.
#include "core/lanes.h"
#include "sweep/contact_complex.h"
#include "sweep/plane_curve.h"
#include <functional>

namespace wkern::body_sweep {
struct ContactPatch {
    int region=-1;
    int na=0,nb=0;                                     // degrees
    std::vector<P> c;                                  // (na + 1) (nb + 1) coefficients, b runs fastest
    // Sides from (0,0) counterclockwise: the stretch [s0, s1] of curve number `curve`; -1: one point.
    struct Side { long long curve=-1; double s0=0,s1=0; };
    std::array<Side,4> side;
    std::vector<Xy> domain;                            // unit square with the extra vertices, counterclockwise
    // Per side of the domain the patch in the same list, and its side, along the same stretch of the same curve; {-1, -1} if that patch was
    // left out, or the side is one point.
    std::vector<std::array<int,2>> across;
    double fold_low=0,fold_high=0;                     // range of h over the nodes of a sheet
    double error=0;
    P operator()(double a,double b) const { P x; at(a,b,x,nullptr,nullptr); return x; }
    // Normal of the envelope: xa x xb points outward where h < 0.
    void at(double a,double b,P& x,P* xa,P* xb) const { series(c,a,b,x,xa,xb); }
    // The same for many a at one b, with the same bits: the sums over b are made once. slopes: xa and xb may be asked too.
    class Line {
    public:
        Line(const ContactPatch& q,double b,bool slopes);
        void at(double a,P& x,P* xa,P* xb) const;
    private:
        std::vector<lanes::Three> value,slope;         // per row
    };
    // Of a sheet with h of both signs: the outward normal of the body there, coefficients like c. Its sense is what counts.
    std::vector<P> normal;
    P outward(double a,double b) const { P x; series(normal,a,b,x,nullptr,nullptr); return x; }
private:
    void series(const std::vector<P>& c,double a,double b,P& x,P* xa,P* xb) const;
    template<class F> void rows(const std::vector<P>& c,double b,bool slopes,const F& row) const;
};

struct PatchOptions {
    // Deviation in mm: across the surface, along it, and on a side across the side (there two patches have to meet).
    double tol=2e-8,loose=1e-6,side=1e-7;
    // In every direction, where the patch has an edge of regression: there a shift along the surface moves the edge, and with it the tongue
    // of a swallowtail, which can be flatter than any of the three above.
    double crease=1e-9;
    // Without the pieces that locally lie inside at all moments around their own: strips of edges that are not convex, sheets with h > 0.
    bool visible=false;
    // Leaves a four-sided piece out before it becomes a patch; gets the piece as a function on the unit square.
    std::function<bool(const std::function<P(double,double)>& piece)> skip;
};
// Of the given regions; ContactPatch::region is the place in that list.
std::vector<ContactPatch> make_patches(const ContactComplex& c,const std::vector<ContactRegion>& regions,const PatchOptions& o={});
}
