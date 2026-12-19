#pragma once
// Vrije vlakken: lappen, bewerkingen en de bouw met kwadratuur en foutschatting.
#include "instructie.h"
#include "kern.h"
#include <algorithm>
#include <cmath>
#include <functional>
#include <map>
#include <string_view>

namespace wkern::vrij11 {

using wkern::eis;
inline constexpr double pi=pi_d;
// Tweede bouw voor de convergentieproef, met andere abscissen en een
// tweemaal zo fijne verdeling langs elke gekromde parameterrichting.
#ifdef WKERN_VRIJ11_FIJN
constexpr int orde=20,verfijning=2;
#else
constexpr int orde=12,verfijning=1;
#endif
struct P {
    double x=0,y=0,z=0;
    P operator+(P b) const { return {x+b.x,y+b.y,z+b.z}; }
    P operator-(P b) const { return {x-b.x,y-b.y,z-b.z}; }
    P operator*(double k) const { return {k*x,k*y,k*z}; }
    P operator/(double k) const { return {x/k,y/k,z/k}; }
    bool operator==(P b) const { return x==b.x && y==b.y && z==b.z; }
};
inline P kruis(P a,P b) { return {a.y*b.z-a.z*b.y,a.z*b.x-a.x*b.z,a.x*b.y-a.y*b.x}; }
inline double dot(P a,P b) { return a.x*b.x+a.y*b.y+a.z*b.z; }
inline double norm(P a) { return instr::sqrt(dot(a,a)); }
struct Jet { P p,du,dv; };
using Rij=std::vector<double>;
struct Lap {
    int gu=0,gv=0;
    Rij ku,kv;
    std::vector<std::vector<P>> p; // [i][j]
    std::vector<Rij> w;            // ook bij veeltermen gevuld
    Jet operator()(double u,double v) const;
    void toets() const;
};
Lap deel(const Lap& l,double umin,double vmin);
Lap lees_oppervlak(std::string_view tekst,bool vullen);
struct Op {
    std::string soort;
    Lap lap;
    Rij data;
};
struct M {
    double v=0,a=0;
    double dv=0,da=0; // geschatte absolute kwadratuurfouten
    M operator+(M b) const { return {v+b.v,a+b.a,dv+b.dv,da+b.da}; }
    M operator-(M b) const { return {v-b.v,a-b.a,dv+b.dv,da+b.da}; }
    M operator*(double k) const { return {v*k,a*k,dv*instr::abs(k),da*instr::abs(k)}; }
    M& operator+=(M b) { return *this=*this+b; }
};
// Divergentie van (0,0,z) = 1. De georiënteerde normaal draagt de jacobiaan.
inline M maat(Jet j) {
    P n=kruis(j.du,j.dv);
    return {j.p.z*n.z,norm(n)};
}
M integraal(double a,double b,const std::function<M(double)>& f);

struct Bouw {
    M m;
    Net net;
    std::map<std::string,int> vlakken;
    Id punt(P p); // mm, dezelfde knoop bij gedeelde grenzen
    void driehoek(Id a,Id b,Id c);
    void vierhoek(Id a,Id b,Id c,Id d);
    // [0,1]², oriëntatie volgens du x dv tenzij keer
    void rooster(int nu,int nv,const std::function<P(double,double)>& f,bool keer=false);
private:
    std::map<std::array<long long,3>,Id> ids;
};
void rond(Bouw& b,const Op& o);
void rol(Bouw& b,const Op& o);
std::optional<Bouw> bouw(std::string_view bank,std::string_view naam);
}
