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
// Groeien van een lichaam dat niet bol en niet 2,5D is (noffset_alg.cpp): de vereniging van het lichaam met de
// normaalvegen van zijn vlakken, de buizen om de scherpe bolle ribben en de bollen in de hoeken, exact.
rolbal::Romp algemene_offset(const rolbal::Romp&,double afstand);
// Schil van een lichaam dat niet 2,5D is: het lichaam min zijn holte, de holte het lichaam verlengd over de open vlakke
// vlakken (het prisma over elk open vlak, 2t naar buiten) en dan gekrompen met t (algemene_offset).
rolbal::Romp algemene_schil(const rolbal::Romp&,const std::vector<vrij11::P>& open,double dikte);
rolbal::Romp schil(const rolbal::Romp&,const std::vector<vrij11::P>& open,double dikte);
rolbal::Romp lossing(const rolbal::Romp&,const std::vector<vrij11::P>& vlakken,vrij11::P trek,
                     vrij11::P neutraal,double graden);
// Directe vlakbewerkingen op een 2,5D-lichaam (de API, Allplan FaceOffset en DeleteFace):
// verschuif_vlakken: gekozen wanden evenwijdig over d naar buiten (vlak blijft vlak, cilinder krijgt straal
//   r +- d), de buren snijden opnieuw; gekozen kappen schuiven langs de as (de wanden volgen);
// verwijder_vlakken: gekozen wanden weg, de buren verlengd tot ze elkaar snijden (een gat sluit).
rolbal::Romp verschuif_vlakken(const rolbal::Romp&,const std::vector<vrij11::P>& vlakken,double afstand);
rolbal::Romp verwijder_vlakken(const rolbal::Romp&,const std::vector<vrij11::P>& vlakken);
// De vlakken door de punten, aangevuld met buren op dezelfde drager (vlak of cilinder): per vlak 1 = gekozen.
std::vector<char> kies_vlakken(const rolbal::Romp&,const std::vector<vrij11::P>& punten,const char* wat);
// Vlakken verwijderen op een algemene romp (nverwijder.cpp): elke ribbe tussen een gekozen en een vrij vlak ligt in een
// lus van het vrije vlak die alleen uit zulke ribben bestaat (een gat of de voet van een uitsteeksel); die lus valt
// weg en het vrije vlak loopt over zijn eigen drager door. Moeten buren verlengd en opnieuw gesneden worden, dan
// verwijder_vlakken (2,5D). Anders een weigering met de reden.
rolbal::Romp verwijder_algemeen(const rolbal::Romp&,const std::vector<vrij11::P>& vlakken);
}
