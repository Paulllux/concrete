#pragma once
// BigInt: arbitrary-size integer, with gcd and rounding of a fraction.

#include <cstddef>
#include <cstdint>
#include <string>
#include <string_view>
#include <vector>

namespace algebra {

// Sign and magnitude. Up to 128 bits without heap allocation.
class BigInt {
public:
    BigInt() = default;
    BigInt(std::int64_t n) noexcept : negative_(n < 0) {
        const auto u = static_cast<Word>(n);
        small_[0] = negative_ ? 0 - u : u;
    }

    int sign() const noexcept {
        return count() == 0 ? 0 : negative_ ? -1 : 1;
    }
    std::string text() const;
    static BigInt read(std::string_view number);
    double approximation() const noexcept; // Toward zero, off by at most one step.
    BigInt shift(std::size_t n) const;
    BigInt right_floor(std::size_t n) const;
    BigInt part_floor(const BigInt& divisor) const;
    BigInt root_floor() const;

    std::size_t bits() const;
    friend int compare(const BigInt& a, const BigInt& b) noexcept;
    friend BigInt operator/(const BigInt& a, const BigInt& b);
    friend BigInt operator%(const BigInt& a, const BigInt& b);
    friend BigInt gcd(BigInt a, BigInt b);

    BigInt operator-() const;
    BigInt& operator+=(const BigInt& b);
    BigInt& operator-=(const BigInt& b);
    friend BigInt operator+(BigInt a, const BigInt& b) { a += b; return a; }
    friend BigInt operator-(BigInt a, const BigInt& b) { a -= b; return a; }
    friend BigInt operator*(const BigInt& a, const BigInt& b);
    friend double round_off(const BigInt& numerator, const BigInt& denominator);

private:
    using Word = std::uint64_t;
    Word small_[2]{};
    std::vector<Word> large_;
    bool negative_ = false;

    std::size_t count() const noexcept {
        return large_.empty() ? (small_[1] ? 2 : small_[0] ? 1 : 0) : large_.size();
    }
    const Word* data() const noexcept { return large_.empty() ? small_ : large_.data(); }
    Word* data() noexcept { return large_.empty() ? small_ : large_.data(); }
    // Division of magnitudes; source and divisor must not be an output argument.
    void part(const BigInt& b, BigInt* q, BigInt& r) const;
    void enlarge(std::size_t n);
    void shorten();
    int compare_abs(const BigInt& b) const;
    void tally(const BigInt& b, bool min);

};

double round_off(const BigInt& numerator, const BigInt& denominator);

int compare(const BigInt& a, const BigInt& b) noexcept;
BigInt gcd(BigInt a, BigInt b);
inline BigInt absolute(const BigInt& a) { return a.sign() < 0 ? -a : a; }
}
