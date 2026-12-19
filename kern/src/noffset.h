#pragma once
#include "rolbal.h"
#include <vector>

// Offset, schil en lossing van een 2,5D-romp (route "rond").
//
//   ["offset", d]                                               groeien (d > 0) of krimpen (d < 0)
//   ["schil", {"soort": "vlakken", "punten": [p, ...]}, t]      hol maken, wanddikte t, open vlakken
//   ["lossing", {"soort": "vlakken", "punten": [p, ...]}, trekrichting, neutraal punt, graden]
//
// Een 2,5D-lichaam heeft een as a: elk vlak is een vlak loodrecht op a (een "kap") of een wand
// evenwijdig aan a (vlak of cilinder om een as evenwijdig aan a). Het is dan een stapel lagen
// [z_i, z_i+1] x R_i met R_i een vlak gebied van lijnstukken en cirkelbogen.
//
// Offset: de doorsnede op hoogte z van het lichaam gegroeid met d is de vereniging over de lagen van
// R_i gegroeid met s_i(z) = sqrt(d^2 - delta_i(z)^2), delta_i de afstand van z tot de laag. Krimpen is
// groeien van het complement. Een vlakke offset van een gebied: elk lijnstuk evenwijdig verschoven,
// elke boog met straal r +- s, elke bolle hoek een boog met straal s; alle kandidaten tegen elkaar
// gesneden en per stuk globaal op afstand getrimd (een proefpunt aan weerszijden). In de ruimte:
// een wand wordt een wand (vlak, cilinder), een bolle ribbe een cilinder of torus, een bolle hoek een
// bol. Tussen kritieke hoogten (laaggrenzen, kappen z_i +- d en gebeurtenissen waar een stuk van de
// doorsnede verdwijnt) blijft de opbouw van de doorsnede gelijk: elk stuk veegt een vlak, elk
// hoekpunt een snijlijn. Kappen komen uit het symmetrisch verschil van de doorsneden net onder en
// net boven een kritieke hoogte.
//
// Schil: het lichaam min zijn holte; de holte is het lichaam verlengd over de open kappen en dan
// gekrompen met t. Lossing: elke gekozen wand schuift per hoogte evenwijdig, s(z) = -(z - z0) tan a
// (vlak wordt schuin vlak, cilinder wordt kegel), de hoekpunten opnieuw gesneden met de buren.
namespace wkern::noffset {
rolbal::Romp offset(const rolbal::Romp&,double afstand);
// Groeien van een bol lichaam (elke ribbe bol of rakend): vlakken evenwijdig, bolle ribben worden buizen,
// hoekpunten bolstukken (noffset_bol.cpp). offset() neemt deze weg als het lichaam niet 2,5D is.
rolbal::Romp bolle_offset(const rolbal::Romp&,double afstand);
rolbal::Romp schil(const rolbal::Romp&,const std::vector<vrij11::P>& open,double dikte);
rolbal::Romp lossing(const rolbal::Romp&,const std::vector<vrij11::P>& vlakken,vrij11::P trek,
                     vrij11::P neutraal,double graden);
}
