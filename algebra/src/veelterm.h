#pragma once
// Poly: veelterm met gehele coëfficiënten, met resultanten en isolatie van reële wortels.

#include "breuk.h"
#include <memory>
#include <utility>
#include <vector>

namespace algebra {

// Coëfficiënten van laag naar hoog. De lege vector is nul.
class Poly {
    std::vector<Geheel> c_;
public:
    Poly() = default;
    Poly(std::int64_t n) : Poly(Geheel(n)) {}
    Poly(Geheel n) { if (n.teken()) c_.push_back(std::move(n)); }
    explicit Poly(std::vector<Geheel> c) : c_(std::move(c)) {
        while (!c_.empty() && !c_.back().teken()) c_.pop_back();
    }
    static Poly x() { return Poly(std::vector<Geheel>{0,1}); }
    int graad() const noexcept { return static_cast<int>(c_.size()) - 1; }
    const Geheel& operator[](int i) const noexcept {
        static const Geheel nul;
        return i < 0 || i > graad() ? nul : c_[i];
    }
    const std::vector<Geheel>& termen() const noexcept { return c_; }
};

Poly operator+(const Poly& a, const Poly& b);
Poly operator-(const Poly& a, const Poly& b);
Poly operator-(const Poly& a);
Poly operator*(const Poly& a, const Poly& b);
Poly afgeleide(const Poly& a);
Poly primitief(const Poly& a);  // inhoud 1, leidende coëfficiënt positief
Poly ggd(const Poly& a, const Poly& b);
Poly deel_exact(const Poly& a, const Poly& b); // in Z[x]
Poly kwadraatvrij(const Poly& a);
// a[i], b[i] zijn coëfficiënten bij y^i in Z[x]. Elimineert y.
Poly resultant(std::vector<Poly> a, std::vector<Poly> b);
Geheel resultant(const Poly& a, const Poly& b);

class Reeel {
    std::shared_ptr<const Poly> p_;
    mutable Breuk l_, h_;
    mutable int links_;
    mutable bool venster_bekend_ = false;
    mutable double onder_ = 0, boven_ = 0;
    Reeel(std::shared_ptr<const Poly> p, Breuk l, Breuk h, int s)
        : p_(std::move(p)), l_(std::move(l)), h_(std::move(h)), links_(s) {}
    friend std::vector<Reeel> isoleer(const Poly&);
public:
    Reeel(std::int64_t n = 0) : Reeel(Breuk(n)) {}
    Reeel(const Breuk& q);
    const Breuk& laag() const noexcept { return l_; }
    const Breuk& hoog() const noexcept { return h_; }
    const Poly& polynoom() const noexcept { return *p_; }
    bool exact_rationaal() const noexcept { return links_ == 0; }
    // Beide grenzen afgerond naar dichtstbij. Rond voor een insluiting
    // de eerste nog één stap omlaag en de tweede één stap omhoog.
    std::pair<double,double> benadering() const {
        if (!venster_bekend_) {
            onder_=l_.waarde();
            boven_=links_ ? h_.waarde() : onder_;
            venster_bekend_=true;
        }
        return {onder_,boven_};
    }
    void verfijn() const;
    void verfijn(int bits) const; // absolute breedte <= 2^(-bits)
};

std::vector<Reeel> isoleer(const Poly& p); // verschillende reële wortels in stijgende volgorde
int teken(const Poly& p, const Breuk& q);
int teken(const Poly& p, const Reeel& x);
inline int teken(const Poly& p, std::int64_t n) { return teken(p,Breuk(n)); }
int vergelijk(const Reeel& a, const Reeel& b);

// Voor onafhankelijk gedefinieerde getallen. Bij een gemeenschappelijke
// parameter is eerst rekenen in Poly en dan één tekenbepaling goedkoper.
Reeel operator+(const Reeel& a, const Reeel& b);
Reeel operator-(const Reeel& a, const Reeel& b);
Reeel operator-(const Reeel& a);
Reeel operator*(const Reeel& a, const Reeel& b);
Reeel operator/(const Reeel& a, const Reeel& b);
Reeel vierkantswortel(const Reeel& a);

} // namespace algebra
