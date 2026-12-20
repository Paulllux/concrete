#pragma once
#include "nurbs.h"
#include <array>
#include <optional>
#include <string>
#include <vector>

// Vrije-vormlichamen uit lappen en hun vereniging.
//
//   ["lappen", {"lappen": [lap, ...]}]            een gesloten lichaam
//   ["plus", ["lappen", {"lappen": [...]}]]       vereniging met het lichaam tot dusver
//
// Een lap is een rij rijen stuurpunten [[x,y,z], ...] (Bézier, graad = aantal - 1) of een B-splinelap
// {"graad": [p, q], "knopen": [[...], [...]], "polen": [[[x,y,z], ...], ...], "gewichten": ...}. Naaien:
// randen met dezelfde stuurpunten worden één ribbe, de lappen worden gelijk gericht en elke
// overblijvende gesloten vlakke randlus krijgt een vlak. Het lichaam wordt naar buiten gericht.
//
// Vereniging van twee gesloten schillen: snijlijnen tussen elk paar vlakken (randpunten van de
// ene op de drager van de andere, dan marcheren over beide dragers), vlakken splitsen langs die
// lijnen, elk deel klasseren met het windingsgetal van de andere schil, en samenvallende vlakke
// vlakken met tegengestelde normaal tegen elkaar wegstrepen. Een snijlijn mag in een hoekpunt
// van beide schillen eindigen (raakpunt).
//
// Algemene booleaanse bewerking van twee gesloten schillen (vlakke vlakken en rationale B-splines,
// ook met analytisch etiket): soort '+' vereniging, '-' verschil (a min b), '*' doorsnede. Elk
// vlak wordt langs de snijlijnen in gebieden gesplitst (een gesloten snijlijn binnen een vlak
// wordt een gat); een gebied blijft als het buiten (vereniging), binnen (doorsnede) of voor a
// buiten en voor b binnen (verschil, b omgekeerd gericht) de andere schil ligt. Samenvallende
// vlakke vlakken alleen bij de vereniging.
namespace wkern::lappen {
nurbs::Lichaam naai(const parameters::W& lichaam);
// Naai B-splinelappen (ook met knopen) tot een gesloten schil; vrije vlakke randlussen worden vlakken.
nurbs::Lichaam naai_lappen(const std::vector<vrij11::Lap>& laps);
nurbs::Lichaam verenig(const nurbs::Lichaam& a,const nurbs::Lichaam& b);
nurbs::Lichaam booleaans(const nurbs::Lichaam& a,const nurbs::Lichaam& b,char soort);
// Dezelfde bewerking met opties (de API, api/concrete_pariteit.cpp):
//   open_b    b mag een open vlakkenlichaam zijn (randribben zonder tegenribbe, buiten a): '*' houdt het
//             deel van a achter de vlakken (tegen hun normaal in), '-' het deel ervoor;
//   delen     de uitkomst mag uit losse schillen bestaan (holten worden niet ingedeeld);
//   inprent   alle gebieden van a blijven, gesplitst langs de snijlijnen met b; niets van b;
//   vlakken_a alleen deze vlakken van a snijden (leeg: alle).
//   op_b      (uit) elk vlak van a ligt op de rand van b, exact beslist (samenvallend met een vlak van b): bij een
//             verschil met dezelfde zin is a dan een deel van b en de lege uitkomst bewezen.
struct Opties { bool open_b=false,delen=false,inprent=false; std::vector<int> vlakken_a; bool* op_b=nullptr; };
nurbs::Lichaam booleaans(const nurbs::Lichaam& a,const nurbs::Lichaam& b,char soort,const Opties&);
// Losse schillen naast elkaar in één lichaam (gereedschap uit losse delen voor booleaans).
nurbs::Lichaam samen(const std::vector<nurbs::Lichaam>& delen);
// Ligt a aan de ene kant van een vlak en b aan de andere (hoogstens rakend)? Dan is de doorsnede leeg (zonder inhoud).
// Exact: elke pool van elke rand en elke lap (positieve gewichten) met orient3d tegenover drie exacte punten van het
// vlak. Kandidaten: een vlak loodrecht op een coördinaatas, de vlakken van de vlakke vlakken van beide, en het vlak door
// twee rechte ribben (een van elk) die in één vlak liggen. Niets gevonden: false (niet bewezen, geen uitspraak).
bool gescheiden(const nurbs::Lichaam& a,const nurbs::Lichaam& b);
// Ligt een naad van g (een ribbe tussen twee vlakken op dezelfde omwentelingsdrager, een keuze van de kern) bijna maar
// niet exact in het vlak van een vlak vlak van ander, dan g opnieuw opgebouwd met zijn naden buiten die vlakken
// (lappen_naden.cpp); anders niets. schaal: de maat van beide lichamen.
std::optional<nurbs::Lichaam> verleg_naden(const nurbs::Lichaam& g,const nurbs::Lichaam& ander,double schaal);
// Heeft g cilindervlakken zonder lap (nurbs::Lichaam::cilinder, zoals de lezer van .brep ze maakt), dan g opnieuw
// opgebouwd met elk gekromd vlak als exacte rationale lap met zijn drager als etiket (lappen_naden.cpp); anders niets.
std::optional<nurbs::Lichaam> als_lappen(const nurbs::Lichaam& g);
// De snede van het vlak (punt c, normaal n) met een analytische drager (bol, cilinder, kegel): een kegelsnede met
// een hoek als parameter (lappen_snede.cpp); niets als ze niet goed bepaald is (dan marcheren) of als er geen is.
struct Kegelsnede {
    int soort=0;              // 1 cilinder, 2 kegel, 3 bol (zoals nurbs::Analytisch)
    nurbs::P m,e1,e2,z,n,v;   // bol: middelpunt, assen; cilinder: o en de grondcirkel; kegel: top, eenheden ⟂ z
    double cz=0,teken=1,k=0,h=0;
    nurbs::P punt(double t) const;
    double hoek(nurbs::P p) const;            // de hoek van een punt op de kegelsnede, in (-pi, pi]
    nurbs::Kromme boog(double t0,double t1) const; // het stuk van t0 tot t1 > t0, exact
};
std::optional<Kegelsnede> vlak_snede(const nurbs::Analytisch& a,nurbs::P c,nurbs::P n);
// Lusvinder (lappen_lus.cpp): de drager van het ene vlak impliciet (vlak lineair, cilinder, kegel en bol als
// kwadratische vorm in homogene coördinaten), samengesteld met de lap van het andere. lus_punten geeft punten (u, v)
// op de lap waar elke gesloten snijlus doorheen moet (op de grenzen van een opdeling waarin geen lus binnen één stuk
// past), of beslist = false met de reden.
struct Impliciet { bool lineair=false; double n[4]={0,0,0,0}; double Q[4][4]={}; };
Impliciet impliciet_vlak(nurbs::P c,nurbs::P n);
std::optional<Impliciet> impliciet(const nurbs::Analytisch&);
struct LusUitkomst { std::vector<std::array<double,2>> punten; bool beslist=true; std::string reden; };
LusUitkomst lus_punten(const vrij11::Lap&,const Impliciet&,double u0,double u1,double v0,double v1);
nurbs::Lichaam bouw(const parameters::W& ops);
}
