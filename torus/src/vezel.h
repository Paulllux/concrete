#pragma once
// Biv: bivariate integer polynomial in t and s, with the operations for critical fibers.
#include "torus.h"
namespace revolution::detail {
using algebra::Poly;
using Biv = std::vector<Poly>; // ascending in s, each term in Z[t]
void short_len(Biv&);
Biv mul(const Biv&,const Biv&);
Biv min(Biv, const Biv&);
Biv ds(const Biv&);
Biv dt(Biv);
Poly volume(const Biv&);
Biv reduce(Biv);
Poly fill_s(const Biv&, const Fraction&);
Poly fill_t(const Biv&, const Fraction&);
struct Pair {
    Real t,s;
    Real x;
    Poly T,D,S,E; // t=T(x)/D(x), s=S(x)/E(x)
    bool coupled=false;
};
int sign_at(const Biv& f,const Biv& g,const Pair& a);
Pair unite(const Biv& f,const Pair& a);
Poly fill(const Biv&,const Pair&);
Poly fill(const Poly&,const Poly& numerator,const Poly& denominator,int degree);
Pair fixed(const Real& t,const Real& s);
std::vector<Pair> fiber(const Biv&,const Real& t);
}
