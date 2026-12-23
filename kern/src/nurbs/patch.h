#pragma once
// Free faces: patches, operations and the build with quadrature and error estimate.
#include "core/instr.h"
#include "core/types.h"
#include <algorithm>
#include <cmath>
#include <functional>
#include <map>
#include <string_view>

namespace wkern::free11 {

using wkern::require;
inline constexpr double pi=pi_d;
// Second build for the convergence test, with other abscissas and a division twice as fine along every curved
// parameter direction.
#ifdef WKERN_FREE11_FINE
constexpr int quad_order=20,refinement=2;
#else
constexpr int quad_order=12,refinement=1;
#endif
struct P {
    double x=0,y=0,z=0;
    P operator+(P b) const { return {x+b.x,y+b.y,z+b.z}; }
    P operator-(P b) const { return {x-b.x,y-b.y,z-b.z}; }
    P operator*(double k) const { return {k*x,k*y,k*z}; }
    P operator/(double k) const { return {x/k,y/k,z/k}; }
    bool operator==(P b) const { return x==b.x && y==b.y && z==b.z; }
};
inline P cross(P a,P b) { return {a.y*b.z-a.z*b.y,a.z*b.x-a.x*b.z,a.x*b.y-a.y*b.x}; }
inline double dot(P a,P b) { return a.x*b.x+a.y*b.y+a.z*b.z; }
inline double norm(P a) { return instr::sqrt(dot(a,a)); }
struct Jet { P p,du,dv; };
using Row=std::vector<double>;
struct Patch {
    int gu=0,gv=0;
    Row ku,kv;
    std::vector<std::vector<P>> p; // [i][j]
    std::vector<Row> w;            // also filled for polynomials
    Jet operator()(double u,double v) const;
    void check() const;
};
Patch part(const Patch& l,double umin,double vmin);
Patch read_surface(std::string_view text,bool filling);
// Volume and area, with the first moments (the integrals of x, y and z over the volume) from the same points of the surface. The
// quadrature stops by volume and area alone, so that these do not depend on the moments; moment_scale > 0 makes the moments count too.
struct M {
    double v=0,a=0;
    double dv=0,da=0; // estimated absolute quadrature errors
    P m{0,0,0};
    double dm=0;
    M operator+(const M& b) const { return {v+b.v,a+b.a,dv+b.dv,da+b.da,m+b.m,dm+b.dm}; }
    M operator-(const M& b) const { return {v-b.v,a-b.a,dv+b.dv,da+b.da,m-b.m,dm+b.dm}; }
    M operator*(double k) const { return {v*k,a*k,dv*instr::abs(k),da*instr::abs(k),m*k,dm*instr::abs(k)}; }
    M& operator+=(const M& b) { return *this=*this+b; }
    static double sum(P p) { return instr::abs(p.x)+instr::abs(p.y)+instr::abs(p.z); }
};
inline thread_local double moment_scale=0; // size of a moment per area
M integral(double a,double b,const std::function<M(double)>& f);

struct Build {
    M m;
    Mesh mesh;
    std::map<std::string,int> faces;
};
}
