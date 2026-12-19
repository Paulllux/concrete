#pragma once
// Splineroute: opdrachten uit het recept, bouw en toetsen.

#include "instructie.h"
#include "kern.h"
#include <algorithm>
#include <cmath>
#include <functional>
#include <map>
#include <string_view>

namespace wkern::spline11 {

// Alle afstanden en punten in mm. De STL-schrijver verwacht monsters in µm.
struct V { double x, y, z; };
inline V operator+(V a,V b) { return {a.x+b.x,a.y+b.y,a.z+b.z}; }
inline V operator-(V a,V b) { return {a.x-b.x,a.y-b.y,a.z-b.z}; }
inline V operator*(V a,double k) { return {a.x*k,a.y*k,a.z*k}; }
inline V operator*(double k,V a) { return a*k; }
inline V operator/(V a,double k) { return a*(1/k); }
inline double dot(V a,V b) { return a.x*b.x+a.y*b.y+a.z*b.z; }
inline V kruis(V a,V b) { return {a.y*b.z-a.z*b.y,a.z*b.x-a.x*b.z,a.x*b.y-a.y*b.x}; }
inline double norm(V a) { return instr::sqrt(dot(a,a)); }
using wkern::eis;
inline constexpr double pi=pi_d;

using Recept=std::map<std::string,std::vector<double>>;
struct Opdracht { std::string soort; Recept maten; };
struct Resultaat {
    double inhoud=0, oppervlakte=0, fout=0;
    int vlak=0, overig=0;
    Net net;
};
std::optional<Opdracht> zoek(std::string_view bank,std::string_view naam);
Resultaat bouw(const Opdracht& o);
Resultaat prisma(const Recept& r);
// Bewijs dat de doorsneden langs een kubische Bézier elkaar niet raken.
void toets_normaalpad(const std::vector<V>& p,double straal);
void toets_profiel(const std::vector<V>& p);
Resultaat langs_y(const Recept& r,bool g2);

Id punt(Net& net,V p);
void driehoek(Net& net,Id a,Id b,Id c);
void vierhoek(Net& net,Id a,Id b,Id c,Id d);
using Ring=std::vector<Id>;
void verbind(Net& net,const Ring& onder,const Ring& boven);
void waaier(Net& net,const Ring& rand,Id midden,bool keer);

V bezier(const std::vector<V>& p,double t);
V afgeleide(const std::vector<V>& p,double t);
double integraal(const std::function<double(double)>& f,double a=0,double b=1,double tol=0);

} // namespace wkern::spline11
