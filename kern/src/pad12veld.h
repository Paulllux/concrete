#pragma once
// Afstandsveld op een assenrooster, voor de netten van de padvegen.
#include "instructie.h"
#include "pad12.h"

namespace wkern::pad12 {
// Het nulvlak binnen een assenrooster.
struct Veld {
    Rij x,y,z;
    std::vector<double> f;
    size_t index(size_t i,size_t j,size_t k) const {return (k*y.size()+j)*x.size()+i;}
    void net(Bouw& b) const;
};
Rij asrij(double a,double b,double stap);
}
