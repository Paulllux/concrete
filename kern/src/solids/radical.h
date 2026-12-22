#pragma once
// Radical: exact number in a multiquadratic field.
#include "solids/free.h"

namespace wkern::freeform {
// Linear combination of roots of positive integers. Two terms whose radicands have a square ratio are merged at
// once. That way zero is also recognized exactly.
class Radical {
    using Q=algebra::Fraction;
    using Z=BigInt;
    Q base;
    std::vector<std::pair<Z,Q>> terms;
    void append(const Z& w,const Q& a);
public:
    Radical()=default;
    Radical(Coord n):base(n){}
    Radical(const Z& n):base(n){}
    Radical(const Q& q):base(q){}
    static Radical root(const Q& a);
    bool rational() const { return terms.empty(); }
    const Q& fraction() const {
        if (!rational()) throw Unsupported("irrational coefficient");
        return base;
    }
    int sign() const;
    // Enclose the sum at once. This avoids a primitive element of high degree when measuring shifted polyhedra.
    algebra::volume::Series enclose_sum(const algebra::volume::Series& p) const {
        auto x=p.constant(algebra::volume::bounds(base));
        for (auto& t:terms)
            x=x+p.constant(algebra::volume::bounds(t.second))*algebra::volume::root(p.constant(t.first));
        return x;
    }
    bool linear(const Radical& w,algebra::Fraction& k,algebra::Fraction& m) const;
    double value() const;
    algebra::Real real() const;
    Radical operator-() const;
    friend Radical operator+(const Radical& a,const Radical& b);
    friend Radical operator-(const Radical& a,const Radical& b);
    friend Radical operator*(const Radical& a,const Radical& b);
    friend Radical operator/(const Radical& a,const Radical& b);
    friend int compare(const Radical& a,const Radical& b) {
        return a.rational() && b.rational() ? compare(a.base,b.base) : (a-b).sign();
    }
    friend algebra::Point radical_point(std::array<Radical,3> a,
                                      std::array<Radical,3> b,Radical w);
};
}
