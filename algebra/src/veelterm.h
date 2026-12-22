#pragma once
// Poly: polynomial with integer coefficients, with resultants and real root isolation.

#include "breuk.h"
#include <memory>
#include <utility>
#include <vector>

namespace algebra {

// Coefficients from low to high. The empty vector is zero.
class Poly {
    std::vector<BigInt> c_;
public:
    Poly() = default;
    Poly(std::int64_t n) : Poly(BigInt(n)) {}
    Poly(BigInt n) { if (n.sign()) c_.push_back(std::move(n)); }
    explicit Poly(std::vector<BigInt> c) : c_(std::move(c)) {
        while (!c_.empty() && !c_.back().sign()) c_.pop_back();
    }
    static Poly x() { return Poly(std::vector<BigInt>{0,1}); }
    int degree() const noexcept { return static_cast<int>(c_.size()) - 1; }
    const BigInt& operator[](int i) const noexcept {
        static const BigInt zero;
        return i < 0 || i > degree() ? zero : c_[i];
    }
    const std::vector<BigInt>& terms() const noexcept { return c_; }
};

Poly operator+(const Poly& a, const Poly& b);
Poly operator-(const Poly& a, const Poly& b);
Poly operator-(const Poly& a);
Poly operator*(const Poly& a, const Poly& b);
Poly derivative(const Poly& a);
Poly prim(const Poly& a);  // content 1, leading coefficient positive
Poly gcd(const Poly& a, const Poly& b);
Poly part_exact(const Poly& a, const Poly& b); // in Z[x]
Poly squarefree(const Poly& a);
// a[i], b[i] are the coefficients of y^i in Z[x]. Eliminates y.
Poly resultant(std::vector<Poly> a, std::vector<Poly> b);
BigInt resultant(const Poly& a, const Poly& b);

class Real {
    std::shared_ptr<const Poly> p_;
    mutable Fraction l_, h_;
    mutable int left_;
    mutable bool window_known_ = false;
    mutable double lower_ = 0, upper_ = 0;
    Real(std::shared_ptr<const Poly> p, Fraction l, Fraction h, int s)
        : p_(std::move(p)), l_(std::move(l)), h_(std::move(h)), left_(s) {}
    friend std::vector<Real> isolate(const Poly&);
public:
    Real(std::int64_t n = 0) : Real(Fraction(n)) {}
    Real(const Fraction& q);
    const Fraction& low() const noexcept { return l_; }
    const Fraction& high() const noexcept { return h_; }
    const Poly& poly() const noexcept { return *p_; }
    bool exact_rational() const noexcept { return left_ == 0; }
    // Both bounds rounded to nearest. For an enclosure, round the first
    // one more step down and the second one step up.
    std::pair<double,double> approximation() const {
        if (!window_known_) {
            lower_=l_.value();
            upper_=left_ ? h_.value() : lower_;
            window_known_=true;
        }
        return {lower_,upper_};
    }
    void refine() const;
    void refine(int bits) const; // absolute width <= 2^(-bits)
};

std::vector<Real> isolate(const Poly& p); // distinct real roots in increasing order
int sign(const Poly& p, const Fraction& q);
int sign(const Poly& p, const Real& x);
inline int sign(const Poly& p, std::int64_t n) { return sign(p,Fraction(n)); }
int compare(const Real& a, const Real& b);

// For independently defined numbers. With a shared parameter it is cheaper
// to compute in Poly first and then decide one sign.
Real operator+(const Real& a, const Real& b);
Real operator-(const Real& a, const Real& b);
Real operator-(const Real& a);
Real operator*(const Real& a, const Real& b);
Real operator/(const Real& a, const Real& b);
Real square_root(const Real& a);

} // namespace algebra
