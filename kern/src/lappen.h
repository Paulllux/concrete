#pragma once
#include "nurbs.h"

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
// Losse schillen naast elkaar in één lichaam (gereedschap uit losse delen voor booleaans).
nurbs::Lichaam samen(const std::vector<nurbs::Lichaam>& delen);
nurbs::Lichaam bouw(const parameters::W& ops);
}
