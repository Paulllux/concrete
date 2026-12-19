#pragma once
// Begrenzen van kandidaatlappen tot een gerichte schil. Elke lap is een
// glad stuk van een omhullende, een eindstand of een ander grensvlak. De
// kern zoekt alle snijkrommen tussen de lappen, deelt elk parameterdomein
// in gebieden en houdt per gebied wat volgens de keuzefunctie op de rand
// van het resultaat ligt. Gedeelde zijden en snijkrommen worden gedeelde
// ribben; vrije dragers blijven parametrisch tot de STEP-schrijver ze past.
#include "veeglichaam.h"

namespace wkern::lichaam {
struct Kandidaat {
    Veld f;                 // du x dv naar buiten
    Drager d;               // "spline", of "plane" met c en eenheidsnormaal as naar buiten
    int deel=0;             // operand (0 of 1)
    std::vector<V2> domein; // tegen de klok in; leeg is het eenheidsvierkant
    std::string naam;       // voor meldingen
    // Optioneel: de normaal naar buiten per parameterpunt, voor een lap waar
    // een vouw door loopt (du x dv keert daar om). Elk behouden gebied krijgt
    // dan de zin van deze normaal in zijn inwendige.
    std::function<V3(double,double)> buiten;
    // De lap bevat een keerribbe: buurlappen snijden haar daar onder een kleine hoek, ook
    // waar de netten dat niet zien. De begrenzing zoekt dan ook startpunten uit de sprongen
    // van de keuzefunctie op de lap (zie veegtrim.cpp, rakend).
    bool keerribbe=false;
};
struct Begrenzing {
    std::vector<Kandidaat> lappen;
    // +1 punt ligt op de rand van het resultaat, -1 niet, 0 twijfel
    std::function<int(V3,int)> kies;
    // Optioneel: een 1-Lipschitz maat die positief is waar een punt zeker
    // niet op de rand ligt. Een lap valt dan alleen weg als dat met marge
    // op een dicht rooster geldt.
    std::function<double(V3,int)> marge;
    bool keer[2]{false,false};  // behouden vlakken van deze operand omkeren
    double schaal=1;
    double cel=0;               // celgrootte van de netten, 0 = schaal/120
};
void begrens(Schil&,const Begrenzing&);
}
