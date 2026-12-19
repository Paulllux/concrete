#pragma once
// Biv: bivariate gehele veelterm in t en s, met de bewerkingen voor kritieke vezels.
#include "torus.h"
namespace omwenteling::detail {
using algebra::Poly;
using Biv = std::vector<Poly>; // oplopend in s, elk lid in Z[t]
void kort(Biv&);
Biv maal(const Biv&,const Biv&);
Biv min(Biv, const Biv&);
Biv ds(const Biv&);
Biv dt(Biv);
Poly inhoud(const Biv&);
Biv reduceer(Biv);
Poly vul_s(const Biv&, const Breuk&);
Poly vul_t(const Biv&, const Breuk&);
struct Paar {
    Reeel t,s;
    Reeel x;
    Poly T,D,S,E; // t=T(x)/D(x), s=S(x)/E(x)
    bool gekoppeld=false;
};
int teken_bij(const Biv& f,const Biv& g,const Paar& a);
Paar verenig(const Biv& f,const Paar& a);
Poly vul(const Biv&,const Paar&);
Poly vul(const Poly&,const Poly& teller,const Poly& noemer,int graad);
Paar vast(const Reeel& t,const Reeel& s);
std::vector<Paar> vezel(const Biv&,const Reeel& t);
}
