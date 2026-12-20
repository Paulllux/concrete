#pragma once
// Binnenkant van de Allplan-pariteit (concrete_pariteit.cpp, concrete_vragen.cpp, concrete_veelvlak.cpp):
// omzettingen tussen de API en de algemene B-rep, delen met holten, het net van een lichaam.
#include "concrete_intern.h"
#include "../src/lappen.h"
#include "../src/rolbal.h"
#include <string>
#include <vector>

namespace concrete::pariteit {
namespace nurbs=wkern::nurbs;
using NP=wkern::vrij11::P;

inline NP np(P p) { return {p.x,p.y,p.z}; }
inline P cp(NP p) { return {p.x,p.y,p.z}; }
inline P plus(P a,P b) { return {a.x+b.x,a.y+b.y,a.z+b.z}; }
inline P min(P a,P b) { return {a.x-b.x,a.y-b.y,a.z-b.z}; }
inline P maal(P a,double k) { return {a.x*k,a.y*k,a.z*k}; }
inline double inp(P a,P b) { return a.x*b.x+a.y*b.y+a.z*b.z; }
inline P uitp(P a,P b) { return {a.y*b.z-a.z*b.y,a.z*b.x-a.x*b.z,a.x*b.y-a.y*b.x}; }
double lengte(P a);
P eenheid(P a,const char* wat);
void eis(bool ok,const std::string& reden);

// Elke fout van de kern als Fout met de bewerking ervoor.
template<class F> auto vang(const std::string& wat,F f) -> decltype(f()) {
    try { return f(); }
    catch (const Fout&) { throw; }
    catch (const std::exception& e) { throw Fout(wat+": "+e.what()); }
}

nurbs::Kromme kern(const Kromme&);
std::vector<nurbs::Kromme> kern(const Pad&);
Kromme api(const nurbs::Kromme&);
bool gesloten(const Pad&);
std::vector<nurbs::Kromme> schets_krommen(const Schets&); // concrete.cpp
// Idem, met per kromme het middelpunt van een boog (niets bij een lijnstuk), exact waar het kan (src/schetsboog.h).
std::vector<nurbs::Kromme> schets_krommen(const Schets&,std::vector<std::optional<nurbs::P>>& middelpunten);
std::shared_ptr<Toestand> exact_recept(std::vector<ExactOp>); // concrete.cpp: recept door de exacte kern

// Een lichaam uit de algemene B-rep; open: een vlakkenlichaam (ribben met maar één vlak).
Lichaam vrij_lichaam(nurbs::Lichaam g,bool open=false);
// De algemene B-rep van een lichaam (exacte lichamen via hun STEP, één keer).
const nurbs::Lichaam& vorm(const Lichaam&,const char* wat);
// De romp van een B-rep (STEP-rondgang in het geheugen), voor de routes rolbal en noffset.
wkern::rolbal::Romp romp(const nurbs::Lichaam&);
// Samenhangende delen, elk met de holten die erin liggen (naar binnen gerichte schillen).
std::vector<nurbs::Lichaam> splits(const nurbs::Lichaam&);
// Uitkomst van een booleaanse bewerking met losse schillen: één deel met holten, of losse delen zonder.
nurbs::Lichaam pak_samen(const nurbs::Lichaam&,const char* wat);
// Gerichte inhoud uit een net (teken: naar buiten of naar binnen gericht).
double gerichte_inhoud(const nurbs::Lichaam&);
// Oppervlakte en zwaartepunt van een open vlakkenlichaam: vlakke vlakken (Green langs de rand) en
// volledige lappen exact met Gauss-Legendre; bijgesneden gekromde vlakken uit een fijn net.
void open_maat(const nurbs::Lichaam&,Massa&);
// Een doos als B-rep met vlakke vlakken: hoek o, ribben langs de (orthonormale) assen ex, ey, ez.
nurbs::Lichaam doos(P o,P ex,P ey,P ez,double a,double b,double c);
}
