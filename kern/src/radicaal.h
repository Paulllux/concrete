#pragma once
// Radicaal: exact getal in een meervoudig kwadratisch lichaam.
#include "vrij.h"

namespace wkern::vrij {
// Lineaire combinatie van wortels van positieve gehele getallen.
// Twee termen waarvan de verhouding van de worteltallen een kwadraat
// is, worden meteen samengevoegd. Zo is ook nul exact herkenbaar.
class Radicaal {
    using Q=algebra::Breuk;
    using Z=Geheel;
    Q basis;
    std::vector<std::pair<Z,Q>> termen;
    void voeg(const Z& w,const Q& a);
public:
    Radicaal()=default;
    Radicaal(Maat n):basis(n){}
    Radicaal(const Z& n):basis(n){}
    Radicaal(const Q& q):basis(q){}
    static Radicaal wortel(const Q& a);
    bool rationaal() const { return termen.empty(); }
    const Q& breuk() const {
        if (!rationaal()) throw NietOndersteund("irrationale coëfficiënt");
        return basis;
    }
    int teken() const;
    // Omsluit meteen de som. Dit vermijdt een primitief element van
    // hoge graad bij het meten van verschoven veelvlakken.
    algebra::inhoud::Reeks omsluit_som(const algebra::inhoud::Reeks& p) const {
        auto x=p.constante(algebra::inhoud::grenzen(basis));
        for (auto& t:termen)
            x=x+p.constante(algebra::inhoud::grenzen(t.second))*algebra::inhoud::wortel(p.constante(t.first));
        return x;
    }
    bool lineair(const Radicaal& w,algebra::Breuk& k,algebra::Breuk& m) const;
    double waarde() const;
    algebra::Reeel reeel() const;
    Radicaal operator-() const;
    friend Radicaal operator+(const Radicaal& a,const Radicaal& b);
    friend Radicaal operator-(const Radicaal& a,const Radicaal& b);
    friend Radicaal operator*(const Radicaal& a,const Radicaal& b);
    friend Radicaal operator/(const Radicaal& a,const Radicaal& b);
    friend int vergelijk(const Radicaal& a,const Radicaal& b) {
        return a.rationaal() && b.rationaal() ? vergelijk(a.basis,b.basis) : (a-b).teken();
    }
    friend algebra::Punt radicaalpunt(std::array<Radicaal,3> a,
                                      std::array<Radicaal,3> b,Radicaal w);
};
}
