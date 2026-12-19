#pragma once
// Interne hulpmiddelen van de swept-route: vectoren, JSON, net, triangulatie, kwadratuur.
#include "instructie.h"
#include "kern.h"
#include <array>
#include <cmath>
#include <functional>
#include <map>
#include <string>
#include <string_view>
#include <vector>

namespace wkern::swept10 {

constexpr double PI = 3.14159265358979323846;

using V3 = std::array<double, 3>;
using V2 = std::array<double, 2>;

inline V3 operator+(const V3& a, const V3& b) { return {a[0]+b[0], a[1]+b[1], a[2]+b[2]}; }
inline V3 operator-(const V3& a, const V3& b) { return {a[0]-b[0], a[1]-b[1], a[2]-b[2]}; }
inline V3 operator*(double s, const V3& a) { return {s*a[0], s*a[1], s*a[2]}; }
inline double dot(const V3& a, const V3& b) { return a[0]*b[0] + a[1]*b[1] + a[2]*b[2]; }
inline V3 kruis(const V3& a, const V3& b) {
    return {a[1]*b[2]-a[2]*b[1], a[2]*b[0]-a[0]*b[2], a[0]*b[1]-a[1]*b[0]};
}
inline double norm(const V3& a) { return instr::sqrt(dot(a,a)); }
inline V3 eenheid(const V3& a) { return (1/norm(a))*a; }
// Twee eenheidsvectoren loodrecht op n en op elkaar, rechtshandig (u x v = n/|n|).
void basis_loodrecht(const V3& n, V3& u, V3& v);

[[noreturn]] void weiger(const std::string& reden);

// ---------------------------------------------------------------- JSON
struct Json {
    enum Soort { niets, getal, tekst, lijst, object } soort = niets;
    double g = 0;
    std::string s;
    std::vector<Json> a;
    std::vector<std::pair<std::string, Json>> o;
    const Json* veld(std::string_view k) const;
    const Json& operator[](std::size_t i) const;
    std::size_t size() const { return a.size(); }
    double num() const;
    V3 v3() const;
};
Json lees_json(std::string_view tekst);

// ---------------------------------------------------------------- net
struct Gaas {
    std::vector<V3> p;
    std::vector<std::array<Id, 3>> t;
    Id punt(const V3& q) { p.push_back(q); return Id(p.size() - 1); }
    void drie(Id a, Id b, Id c) { t.push_back({a, b, c}); }
    void vier(Id a, Id b, Id c, Id d) { drie(a, b, c); drie(a, c, d); }
    void voeg_toe(const Gaas& g);
    double inhoud() const;
    void keer_om();
    Net net() const;   // monsters in µm, ongebruikte punten weggelaten
};

// Veelhoek met gaten in het vlak: elke lus een rij (punt, knoop). De lus met de grootste
// oppervlakte is de buitenrand; de andere zijn gaten. Geeft driehoeken tegen de klok in (2D).
std::vector<std::array<Id, 3>> trianguleer(std::vector<std::vector<std::pair<V2, Id>>> lussen);
// Convexe romp van een puntenwolk, naar buiten gericht, toegevoegd aan g.
void romp(Gaas& g, const std::vector<V3>& punten);
// Convexe romp in 2D (tegen de klok in, zonder collineaire punten).
std::vector<V2> romp2(std::vector<V2> p);
double opp2(const std::vector<V2>& lus);       // ondertekend
double omtrek2(const std::vector<V2>& lus);

// ---------------------------------------------------------------- kwadratuur
// Gauss-Legendre met n knopen op [a, b] (n <= 200).
double gl(const std::function<double(double)>& f, double a, double b, int n = 64);
// Adaptief Gauss-Kronrod (7-15) tot relatieve tolerantie tol; gooit bij geen convergentie.
double gk(const std::function<double(double)>& f, double a, double b, double tol = 1e-13);

} // namespace wkern::swept10
