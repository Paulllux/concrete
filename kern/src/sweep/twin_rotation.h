#pragma once
// Two coupled rotations: x = R_B(l t) (A + R_A(k t)(p - A) - B) + B. Everything that depends only on t is computed once
// per t: ask for the position, its inverse or the velocity field once and use it for every point at that t.
#include "sweep/sweep_body.h"

namespace wkern::body_sweep {
// Velocity in the frame of the solid at fixed t: k a x (p-A) + l c x (p - A + w), with c = R_A^T b, w = R_A^T (A-B).
struct Speed {
    V3 A,a,c,w;
    double k=0,l=0;
    V3 operator()(const V3& p) const {return k*cross(a,p-A)+l*cross(c,p-A+w);}
    // time derivative at a fixed point of the solid
    V3 rate(const V3& p) const {
        const V3 dc=-k*cross(a,c),dw=-k*cross(a,w);
        return l*(cross(dc,p-A+w)+cross(c,dw));
    }
};
struct Two {
    V3 A,a,B,b;
    double k=0,l=0;
    struct Position {
        V3 A,B;
        Turn a,b;
        V3 place(const V3& p) const {return b(A+a(p-A)-B)+B;}
        V3 direction(const V3& n) const {return b(a(n));}
    };
    struct Inverse {
        V3 A,B;
        Turn a,b;
        V3 operator()(const V3& x) const {return a(b(x-B)+B-A)+A;}
    };
    Position at(double t) const {return {A,B,{a,k*t},{b,l*t}};}
    Inverse back(double t) const {return {A,B,{a,-k*t},{b,-l*t}};}
    Speed speed(double t) const {
        const Turn r(a,-k*t);
        return {A,a,r(b),r(A-B),k,l};
    }
};
}
