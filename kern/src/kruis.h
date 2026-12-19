#pragma once
// Twee cilinders met kruisende assen als exacte B-rep, met hun snijbogen.
#include "radicaal.h"

namespace wkern::vrij {
std::optional<BRep> kruis(const std::vector<Bewerking>& ops);
// Een langsribbe loopt van x0 naar x1 op de gemeenschappelijke loodlijn.
// P(x) = p + x u + a sqrt(A) + b sqrt(B) + h sqrt(A-B)
// A = R²-x², B = r²-(x-d)². Bij een dwarsribbe is x constant.
struct Kruisboog {
    algebra::Reeel x0,x1;
    Radicaal R,r,d;
    std::array<Radicaal,3> p,u,a,b,h;
};
std::optional<Kruisboog> kruisboog(const BRep& grens,Id ribbe);
std::optional<std::array<double,3>> kruispunt(const BRep& grens,Id ribbe,double t);
}
