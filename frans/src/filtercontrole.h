#pragma once

#include "semistatisch.h"

// Alleen de afzonderlijke tegenproef voert ook de langzame weg uit.
#ifdef WK_TOETS_FILTER
#include <stdexcept>
namespace frans::kern {
inline void toets(int snel, int traag, const char* waar, bool insluiting) {
    if ((traag || !insluiting) && snel != traag)
        throw std::logic_error(waar);
}
}
#define WK_EXACT(s, t) ::frans::kern::toets((s), (t), "filter en exacte waarde verschillen in " __FILE__, false)
#define WK_SCHIJF(s, t) ::frans::kern::toets((s), (t), "filter en insluiting verschillen in " __FILE__, true)
#else
#define WK_EXACT(s, t) ((void)0)
#define WK_SCHIJF(s, t) ((void)0)
#endif
