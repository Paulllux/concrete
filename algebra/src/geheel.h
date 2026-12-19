#pragma once
// Geheel: geheel getal van willekeurige grootte (teken en grootte), met ggd en afronding van een breuk.

#include <cstddef>
#include <cstdint>
#include <string>
#include <string_view>
#include <vector>

namespace algebra {

// Teken en grootte. Tot en met 128 bits zonder heap.
class Geheel {
public:
    Geheel() = default;
    Geheel(std::int64_t n) noexcept : negatief_(n < 0) {
        const auto u = static_cast<Woord>(n);
        klein_[0] = negatief_ ? 0 - u : u;
    }

    int teken() const noexcept {
        return aantal() == 0 ? 0 : negatief_ ? -1 : 1;
    }
    std::string tekst() const;
    static Geheel lees(std::string_view getal);
    double benadering() const noexcept; // Naar nul, hoogstens één stap afwijking.
    Geheel schuif(std::size_t n) const;
    Geheel rechts_vloer(std::size_t n) const;
    Geheel deel_vloer(const Geheel& deler) const;
    Geheel wortel_vloer() const;

    std::size_t bits() const;
    friend int vergelijk(const Geheel& a, const Geheel& b) noexcept;
    friend Geheel operator/(const Geheel& a, const Geheel& b);
    friend Geheel operator%(const Geheel& a, const Geheel& b);
    friend Geheel ggd(Geheel a, Geheel b);

    Geheel operator-() const;
    Geheel& operator+=(const Geheel& b);
    Geheel& operator-=(const Geheel& b);
    friend Geheel operator+(Geheel a, const Geheel& b) { a += b; return a; }
    friend Geheel operator-(Geheel a, const Geheel& b) { a -= b; return a; }
    friend Geheel operator*(const Geheel& a, const Geheel& b);
    friend double rond_af(const Geheel& teller, const Geheel& noemer);

private:
    using Woord = std::uint64_t;
    Woord klein_[2]{};
    std::vector<Woord> groot_;
    bool negatief_ = false;

    std::size_t aantal() const noexcept {
        return groot_.empty() ? (klein_[1] ? 2 : klein_[0] ? 1 : 0) : groot_.size();
    }
    const Woord* data() const noexcept { return groot_.empty() ? klein_ : groot_.data(); }
    Woord* data() noexcept { return groot_.empty() ? klein_ : groot_.data(); }
    // Absolute deling, bron en deler mogen geen uitvoerargument zijn.
    void deel(const Geheel& b, Geheel* q, Geheel& r) const;
    void vergroot(std::size_t n);
    void verkort();
    int vergelijk_abs(const Geheel& b) const;
    void tel(const Geheel& b, bool min);

};

double rond_af(const Geheel& teller, const Geheel& noemer);

int vergelijk(const Geheel& a, const Geheel& b) noexcept;
Geheel ggd(Geheel a, Geheel b);
inline Geheel absoluut(const Geheel& a) { return a.teken() < 0 ? -a : a; }
}
