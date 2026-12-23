#pragma once
// General motion of a rigid body: turns about fixed lines, each with an angle linear in t, one after the other, then a shift along
// a Bezier curve. With position, velocity and acceleration, and the velocity seen from the body.
#include "sweep/swept_internal.h"
#include "nurbs/patch.h"
#include <array>
#include <vector>

namespace wkern::body_sweep {
using free11::P;

struct Matrix {
    P x{1,0,0},y{0,1,0},z{0,0,1};       // columns
    P operator*(P p) const { return x*p.x+y*p.y+z*p.z; }
    Matrix operator*(const Matrix& b) const { return {*this*b.x,*this*b.y,*this*b.z}; }
    Matrix operator+(const Matrix& b) const { return {x+b.x,y+b.y,z+b.z}; }
    Matrix operator*(double k) const { return {x*k,y*k,z*k}; }
    P back(P p) const { return {dot(x,p),dot(y,p),dot(z,p)}; }   // transpose times p
};

class BodyMotion {
public:
    // The position A p + b of the body, and the velocity of its point p in body coordinates: w x p + v, with dw and dv their
    // derivatives in t.
    struct Moment {
        double t=0;
        Matrix A;
        P b,w,v,dw,dv;
        P world(P p) const { return A*p+b; }
        P body(P x) const { return A.back(x-b); }
        P speed(P p) const { return cross(w,p)+v; }
        P change(P p) const { return cross(dw,p)+dv; }
    };
    // ["rotations", t0, t1, [point, axis, degrees per unit of t], ..., ["bezier", [poles]]]
    static BodyMotion read(const swept10::Json& j);
    Moment operator()(double t) const;
    // The same without dw and dv, which stay zero: for position and velocity only.
    Moment velocity(double t) const;
    // The position only: w and v stay zero too.
    Moment place(double t) const;
    double from=0,until=1;
private:
    struct Turn { P c; double rate; Matrix K,K2; };     // K p = axis x p, and K K
    template<int order> Moment at(double t) const;      // up to this derivative
    std::vector<Turn> turns;
    std::vector<P> path;                 // poles over [from, until]; the shift is path(t) - path(from)
};
}
