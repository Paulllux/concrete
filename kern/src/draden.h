#pragma once
// Deterministisch parallel werk (zie docs/SNELHEID.md).
//
// voor(n, f) roept f(i) aan voor i = 0 .. n-1, verdeeld over de ingestelde draden met een vaste toewijzing:
// taak i loopt op draad i mod d. Een taak schrijft alleen in haar eigen vak (bv. uit[i]) en leest niets wat een
// andere taak schrijft; wie de uitkomsten samenvoegt, doet dat daarna in indexvolgorde. Zo hangt geen enkel getal
// af van het aantal draden of van de volgorde waarin taken klaar zijn. De kern houdt geen gedeelde veranderlijke
// toestand bij: tabellen en tellers zijn draadlokaal, caches vergelijken op de volle inhoud.
//
// Een fout van een taak komt na afloop terug: die met de kleinste index (zoals in een gewone lus).
// Genest parallel werk (een taak die zelf voor() aanroept) loopt in de eigen draad, in volgorde.
// Draadlokale instellingen van de aanroeper (bv. detail::fijn_net) gelden niet in de andere draden: voor() hoort
// bij werk dat bij gewone instellingen begint (lichamen van een project, netten per lichaam).
#include <cstddef>
#include <functional>
#include <utility>

namespace wkern::draden {

// Aantal draden. 0: automatisch (de kernen van de machine, hoogstens 8). Zonder zet(): de omgevingsvariabele
// WKERN_DRADEN, anders automatisch. 1: alles in de aanroepende draad.
void zet(int n);
int aantal();
// true binnen een taak van voor() (daar loopt genest werk in volgorde).
bool binnen();

void voor_alle(std::size_t n,const std::function<void(std::size_t)>& f);
template<class F> void voor(std::size_t n,F&& f) {
    voor_alle(n,std::function<void(std::size_t)>(std::forward<F>(f)));
}

} // namespace wkern::draden
