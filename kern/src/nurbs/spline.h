#pragma once
// Spline route: commands from the recipe, build and checks.

#include "core/instr.h"
#include "core/types.h"
#include <algorithm>
#include <cmath>
#include <functional>
#include <map>
#include <string_view>

namespace wkern::spline11 {

// All distances and points in mm. The STL writer expects samples in µm.
struct V { double x, y, z; };
inline V operator+(V a,V b) { return {a.x+b.x,a.y+b.y,a.z+b.z}; }
inline V operator-(V a,V b) { return {a.x-b.x,a.y-b.y,a.z-b.z}; }
inline V operator*(V a,double k) { return {a.x*k,a.y*k,a.z*k}; }
inline V operator*(double k,V a) { return a*k; }
inline V operator/(V a,double k) { return a*(1/k); }
inline double dot(V a,V b) { return a.x*b.x+a.y*b.y+a.z*b.z; }
inline V cross(V a,V b) { return {a.y*b.z-a.z*b.y,a.z*b.x-a.x*b.z,a.x*b.y-a.y*b.x}; }
inline double norm(V a) { return instr::sqrt(dot(a,a)); }
using wkern::require;
inline constexpr double pi=pi_d;

using Recipe=std::map<std::string,std::vector<double>>;
struct Command { std::string kind; Recipe sizes; };
struct Result {
    double volume=0, total_area=0, error=0;
    int face=0, remaining=0;
    Mesh mesh;
};
std::optional<Command> find(std::string_view bank,std::string_view name);
Result build(const Command& o);
Result prism(const Recipe& r);
// Proof that the sections along a cubic Bézier do not touch each other.
void check_normal_path(const std::vector<V>& p,double radius);
void check_profile(const std::vector<V>& p);
Result along_y(const Recipe& r,bool g2);

Id point(Mesh& mesh,V p);
void triangle(Mesh& mesh,Id a,Id b,Id c);
void quad(Mesh& mesh,Id a,Id b,Id c,Id d);
using Ring=std::vector<Id>;
void connect(Mesh& mesh,const Ring& lower,const Ring& upper);
void fan(Mesh& mesh,const Ring& edge,Id middle,bool times);

V bezier(const std::vector<V>& p,double t);
V derivative(const std::vector<V>& p,double t);
double integral(const std::function<double(double)>& f,double a=0,double b=1,double tol=0);

} // namespace wkern::spline11
