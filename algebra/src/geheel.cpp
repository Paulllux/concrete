// BigInt arithmetic: addition, multiplication, long division, binary gcd, square root and rounding.
#include "geheel.h"

#include <algorithm>
#include <cmath>
#include <cstring>
#include "woord128.h"
#include <limits>
#include <stdexcept>

namespace algebra {

void BigInt::enlarge(std::size_t n) {
    if (n <= 2 || n <= large_.size()) return;
    const bool small = large_.empty();
    large_.resize(n);
    if (small) {
        large_[0] = small_[0];
        large_[1] = small_[1];
    }
}

void BigInt::shorten() {
    if (!large_.empty()) {
        while (!large_.empty() && !large_.back()) large_.pop_back();
        if (large_.size() <= 2) {
            small_[0] = large_.empty() ? 0 : large_[0];
            small_[1] = large_.size() == 2 ? large_[1] : 0;
            large_.clear();
        }
    }
    if (count() == 0) negative_ = false;
}

int BigInt::compare_abs(const BigInt& b) const {
    const auto n = count(), m = b.count();
    if (n != m) return n < m ? -1 : 1;
    const auto* x = data();
    const auto* y = b.data();
    for (auto i = n; i-- > 0;) {
        if (x[i] != y[i]) return x[i] < y[i] ? -1 : 1;
    }
    return 0;
}

BigInt BigInt::operator-() const {
    BigInt r = *this;
    if (count()) r.negative_ = !negative_;
    return r;
}

void BigInt::tally(const BigInt& b, bool min) {
    const auto m = b.count();
    if (!m) return;
    const auto n = (std::max)(count(), m);
    const bool subtract = negative_ != (b.negative_ != min);
    const bool swap_ends = subtract && compare_abs(b) < 0;
    enlarge(n);
    auto* x = data();
    const auto* y = b.data();
    unsigned char transfer = 0;
    if (subtract) {
        if (swap_ends) negative_ = !negative_;
        for (std::size_t i = 0; i < n; ++i) {
            const Word a = x[i], c = i < m ? y[i] : 0;
            transfer = word::subtraction(transfer, swap_ends ? c : a, swap_ends ? a : c, x + i);
        }
        shorten();
    } else {
        for (std::size_t i = 0; i < n; ++i)
            transfer = word::add(transfer, x[i], i < m ? y[i] : 0, x + i);
        if (transfer) {
            enlarge(n + 1);
            data()[n] = 1;
        }
    }
}

BigInt& BigInt::operator+=(const BigInt& b) {
    tally(b, false);
    return *this;
}

BigInt& BigInt::operator-=(const BigInt& b) {
    tally(b, true);
    return *this;
}

BigInt operator*(const BigInt& a, const BigInt& b) {
    BigInt r;
    const auto n = a.count(), m = b.count();
    if (!n || !m) return r;
    r.negative_ = a.negative_ != b.negative_;
    const auto* x = a.data();
    const auto* y = b.data();
    if (n + m <= 3) {
        auto* z = r.small_;
        z[0] = word::multiply(x[0], y[0], z + 1);
        if (n + m == 3) {
            BigInt::Word high;
            const auto low = word::multiply(n == 2 ? x[1] : y[1], n == 2 ? y[0] : x[0], &high);
            high += word::add(0, z[1], low, z + 1);
            if (high) {
                r.enlarge(3);
                r.large_[2] = high;
            }
        }
        return r;
    }

    r.enlarge(n + m);
    auto* z = r.data();
    for (std::size_t i = 0; i < n; ++i) {
        BigInt::Word rest = 0;
        for (std::size_t j = 0; j < m; ++j) {
            BigInt::Word high;
            auto low = word::multiply(x[i], y[j], &high);
            high += word::add(0, low, rest, &low);
            high += word::add(0, low, z[i + j], z + i + j);
            rest = high;
        }
        z[i + m] = rest;
    }
    r.shorten();
    return r;
}

BigInt BigInt::read(std::string_view s) {
    const bool min = !s.empty() && s.front() == '-';
    if (min || (!s.empty() && s.front() == '+')) s.remove_prefix(1);
    if (s.empty()) throw std::invalid_argument("empty number");
    BigInt r;
    for (char c : s) {
        if (c < '0' || c > '9') throw std::invalid_argument("not an integer");
        r = r * 10 + (c - '0');
    }
    if (r.count()) r.negative_ = min;
    return r;
}

std::string BigInt::text() const {
    if (!count()) return "0";
    BigInt t = *this;
    std::string s;
    while (t.count()) {
        Word rest = 0;
        auto* w = t.data();
        for (auto i = t.count(); i-- > 0;)
            w[i] = word::part(rest, w[i], 10, &rest);
        s.push_back(static_cast<char>('0' + rest));
        t.shorten();
    }
    if (negative_) s.push_back('-');
    std::reverse(s.begin(), s.end());
    return s;
}

std::size_t BigInt::bits() const {
    const auto n = count();
    if (!n) return 0;
    const unsigned highest = word::highest_bit(data()[n - 1]);
    return 64 * (n - 1) + highest + 1;
}

double BigInt::approximation() const noexcept {
    if (large_.empty() && !small_[1] && small_[0]<(Word(1)<<53))
        return negative_ ? -double(small_[0]) : double(small_[0]);
    const auto n = bits();
    if (n > 1024) return negative_ ? -INFINITY : INFINITY;
    const auto step = n > 53 ? n - 53 : 0;
    const auto i = step / 64, d = step % 64;
    auto upper = data()[i] >> d;
    if (d && i + 1 < count()) upper |= data()[i + 1] << (64 - d);
    const double value = std::ldexp(double(upper), int(step));
    return negative_ ? -value : value;
}

BigInt BigInt::shift(std::size_t positions) const {
    const auto n = count();
    if (!n || !positions) return *this;
    const auto k = positions / 64, d = positions % 64;
    BigInt r;
    r.negative_ = negative_;
    r.enlarge(n + k + (d != 0));
    auto* z = r.data() + k;
    const auto* x = data();
    for (std::size_t i = 0; i < n; ++i) {
        z[i] |= x[i] << d;
        if (d) z[i + 1] = x[i] >> (64 - d);
    }
    r.shorten();
    return r;
}

BigInt BigInt::right_floor(std::size_t positions) const {
    const auto n = count(), k = positions / 64, d = positions % 64;
    if (k >= n) return negative_ ? -1 : 0;
    BigInt r;
    r.enlarge(n - k);
    const auto* x = data();
    auto* z = r.data();
    for (auto i = k; i < n; ++i) {
        z[i - k] = x[i] >> d;
        if (d && i + 1 < n) z[i - k] |= x[i + 1] << (64 - d);
    }
    r.shorten();
    if (negative_) {
        bool rest = (x[k] & ((Word(1) << d) - 1)) != 0;
        for (std::size_t i = 0; i < k && !rest; ++i) rest = x[i] != 0;
        if (rest) r += 1;
        r.negative_ = true;
    }
    return r;
}

int compare(const BigInt& a, const BigInt& b) noexcept {
    const int s = a.sign(), t = b.sign();
    return s == t ? s * a.compare_abs(b) : (s < t ? -1 : 1);
}

void BigInt::part(const BigInt& b, BigInt* q, BigInt& r) const {
    const auto n = count(), m = b.count();
    if (!m) throw std::domain_error("division by zero");
    if (compare_abs(b) < 0) { r = absolute(*this); return; }
    if (q) q->enlarge(n - m + 1);
    if (m == 1) {
        Word rest = 0;
        for (auto i = n; i-- > 0;) {
            const Word f = word::part(rest, data()[i], b.small_[0], &rest);
            if (q) q->data()[i] = f;
        }
        r.small_[0] = rest;
    } else {
        // Long division in base 2^64. Thanks to normalization the estimate
        // from the top words is at most two units too large.
        const auto d = 64*m - b.bits();
        BigInt v = b.shift(d);
        r = shift(d);
        r.negative_ = false;
        r.enlarge(n + 1);
        const auto* y = v.data();
        for (auto j = n - m + 1; j-- > 0;) {
            auto* x = r.data() + j;
            Word over;
            Word f = x[m] == y[m-1] ? UINT64_MAX : word::part(x[m],x[m-1],y[m-1],&over);
            Word carry = 0;
            for (std::size_t i = 0; i < m; ++i) {
                Word high;
                auto low = word::multiply(f,y[i],&high);
                high += word::add(0,low,carry,&low);
                carry = high + word::subtraction(0,x[i],low,x+i);
            }
            auto shortfall = word::subtraction(0,x[m],carry,x+m);
            while (shortfall) {
                --f;
                unsigned char c = 0;
                for (std::size_t i = 0; i < m; ++i)
                    c = word::add(c,x[i],y[i],x+i);
                shortfall = !word::add(c,x[m],0,x+m);
            }
            if (q) q->data()[j] = f;
        }
        r.shorten();
        if (d) r = r.right_floor(d);
    }
    if (q) q->shorten();
}

BigInt operator/(const BigInt& a, const BigInt& b) {
    BigInt q, r;
    a.part(b, &q, r);
    q.negative_ = q.count() && a.negative_ != b.negative_;
    return q;
}

BigInt operator%(const BigInt& a, const BigInt& b) {
    BigInt r;
    a.part(b, nullptr, r);
    r.negative_ = r.count() && a.negative_;
    return r;
}

BigInt gcd(BigInt a, BigInt b) {
    a.negative_ = b.negative_ = false;
    if (!a.count()) return b;
    if (!b.count()) return a;
    // Binary gcd, shifting in the existing storage, so the repeated
    // normalizations in an elimination need no temporary divisors.
    auto odd=[](BigInt& v) {
        auto* x=v.data();
        const auto n=v.count();
        std::size_t k=0;
        while (!x[k]) ++k;
        unsigned s = word::lowest_bit(x[k]);
        if (s || k) {
            std::size_t i=0;
            for (;i<n-k;++i) {
                auto w=x[i+k]>>s;
                if (s && i+k+1<n) w |= x[i+k+1]<<(64-s);
                x[i]=w;
            }
            for (;i<n;++i) x[i]=0;
            v.shorten();
        }
        return k*64+s;
    };
    std::size_t power=0;
    if (a.count()>1 && b.count()>1) {
        power=(std::min)(odd(a),odd(b));
        while (a.count()>1 && b.count()>1) {
            const auto ordering=a.compare_abs(b);
            if (!ordering) return a.shift(power);
            auto& large=ordering<0 ? b : a;
            large-=(ordering<0 ? a : b);
            odd(large);
        }
    }
    if (b.count()>1) std::swap(a,b);
    auto d = b.small_[0];
    if (d == 1) return BigInt(1).shift(power);
    BigInt::Word rest = 0;
    for (auto i = a.count(); i-- > 0;)
        (void)word::part(rest, a.data()[i], d, &rest);
    while (rest) {
        const auto v = d % rest;
        d = rest;
        rest = v;
    }
    BigInt r;
    r.small_[0] = d;
    return r.shift(power);
}

BigInt BigInt::part_floor(const BigInt& b) const {
    if (b.sign() <= 0) throw std::domain_error("non-positive divisor");
    BigInt q, r;
    part(b, &q, r);
    if (negative_ && r.sign()) q += 1;
    q.negative_ = negative_;
    return q;
}
BigInt BigInt::root_floor() const {
    if (negative_) throw std::domain_error("negative radicand");
    if (bits()>24) {
        BigInt x=BigInt(1).shift((bits()+1)/2);
        for (;;) {
            auto y=(x+*this/x).right_floor(1);
            if (compare(y,x)>=0) return x;
            x=std::move(y);
        }
    }
    BigInt r, w;
    // One root bit per two input bits. (2w+1)² - (2w)² = 4w+1.
    for (auto i = (bits() + 1) / 2; i-- > 0;) {
        r += r;
        r += r;
        r += BigInt((data()[i / 32] >> (2 * (i % 32))) & 3);
        w += w;
        auto step = w + w + 1;
        if (r.compare_abs(step) >= 0) {
            r -= step;
            w += 1;
        }
    }
    return w;
}

double round_off(const BigInt& numerator, const BigInt& denominator) {
    static_assert(std::numeric_limits<double>::is_iec559 && sizeof(double) == 8);
    if (!denominator.sign()) throw std::domain_error("division by zero");
    if (!numerator.sign()) return 0.;
    using U = std::uint64_t;
    const auto make = [&](U bits) {
        if (numerator.negative_ != denominator.negative_) bits |= U{1} << 63;
        double d;
        std::memcpy(&d, &bits, sizeof d);
        return d;
    };

    // Normalize the absolute fraction to [1,2).
    constexpr U infinite = U{2047} << 52;
    const auto a = numerator.bits(), b = denominator.bits();
    if (a > b && a - b > 1024) return make(infinite);
    if (b > a && b - a > 1075) return make(0);
    int e = a >= b ? static_cast<int>(a - b) : -static_cast<int>(b - a);
    BigInt p = e < 0 ? numerator.shift(-e) : numerator;
    BigInt q = e > 0 ? denominator.shift(e) : denominator;
    p.negative_ = q.negative_ = false;
    if (p.compare_abs(q) < 0) {
        p += p;
        --e;
    }
    if (e > 1023) return make(infinite);
    if (e < -1075) return make(0);
    if (e == -1075) return make(p.compare_abs(q) > 0 ? 1 : 0);

    // One integer division for the mantissa. Ties go to the even mantissa.
    BigInt part, surplus;
    p.shift((std::min)(52,e+1074)).part(q,&part,surplus);
    U mantissa = part.small_[0];
    surplus += surplus;
    const int rest = surplus.compare_abs(q);
    if (rest > 0 || (rest == 0 && (mantissa & 1))) ++mantissa;
    const U exponent = e < -1022 ? 0 : static_cast<U>(e + 1022);
    return make((exponent << 52) + mantissa);
}

}


