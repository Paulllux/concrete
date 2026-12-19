#pragma once
// Krommen (lijn, cirkel, ellips, spline) en dragers (vlak tot B-spline) van de tabel-B-rep.
#include "vrij11.h"

namespace wkern::boot15 {
using namespace vrij11;
struct UV {
    double u=0,v=0;
    UV operator+(UV b) const { return {u+b.u,v+b.v}; }
    UV operator-(UV b) const { return {u-b.u,v-b.v}; }
    UV operator*(double k) const { return {u*k,v*k}; }
};

struct Assen { P o,x,y,z; double a=0,b=0; };
struct Kromme : Assen {
    int soort=0; // 0 rechte o+t*x (eenheidsvector), 1 cirkel, 2 ellips, 3 spline
    int g=0;
    Rij k;
    std::vector<P> p;
    P punt(double t, P* afgeleide=nullptr) const;
    double parameter(P q) const; // dichtstbij, spline in [0,1]
};

struct Drager : Assen {
    int soort=0; // 1 vlak, 2 cilinder, 3 kegel (b halve hoek in radialen), 4 torus, 5 bol, 6 spline, 7 extrusie
    Lap lap;
    Kromme basis;
    UV periode; // per as 0, 2*pi of 1 (gesloten spline)
    std::vector<std::pair<UV,P>> rooster;
    void start(); // bouw startrooster, periode al gezet
    Jet eval(UV uv) const; // bij periode continu doorlopen, extrusie basis(u)+z*v
    UV zoek(P q, std::optional<UV> zaad={}) const; // nabij zaad, inclusief uitrollen
};
}
