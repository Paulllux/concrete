// Rekenkunde van Geheel: optellen, vermenigvuldigen, lange deling, binaire ggd, wortel en afronding.
#include "geheel.h"

#include <algorithm>
#include <cmath>
#include <cstring>
#include "woord128.h"
#include <limits>
#include <stdexcept>

namespace algebra {

void Geheel::vergroot(std::size_t n) {
    if (n <= 2 || n <= groot_.size()) return;
    const bool klein = groot_.empty();
    groot_.resize(n);
    if (klein) {
        groot_[0] = klein_[0];
        groot_[1] = klein_[1];
    }
}

void Geheel::verkort() {
    if (!groot_.empty()) {
        while (!groot_.empty() && !groot_.back()) groot_.pop_back();
        if (groot_.size() <= 2) {
            klein_[0] = groot_.empty() ? 0 : groot_[0];
            klein_[1] = groot_.size() == 2 ? groot_[1] : 0;
            groot_.clear();
        }
    }
    if (aantal() == 0) negatief_ = false;
}

int Geheel::vergelijk_abs(const Geheel& b) const {
    const auto n = aantal(), m = b.aantal();
    if (n != m) return n < m ? -1 : 1;
    const auto* x = data();
    const auto* y = b.data();
    for (auto i = n; i-- > 0;) {
        if (x[i] != y[i]) return x[i] < y[i] ? -1 : 1;
    }
    return 0;
}

Geheel Geheel::operator-() const {
    Geheel r = *this;
    if (aantal()) r.negatief_ = !negatief_;
    return r;
}

void Geheel::tel(const Geheel& b, bool min) {
    const auto m = b.aantal();
    if (!m) return;
    const auto n = (std::max)(aantal(), m);
    const bool aftrekken = negatief_ != (b.negatief_ != min);
    const bool wissel = aftrekken && vergelijk_abs(b) < 0;
    vergroot(n);
    auto* x = data();
    const auto* y = b.data();
    unsigned char overdracht = 0;
    if (aftrekken) {
        if (wissel) negatief_ = !negatief_;
        for (std::size_t i = 0; i < n; ++i) {
            const Woord a = x[i], c = i < m ? y[i] : 0;
            overdracht = woord::aftrek(overdracht, wissel ? c : a, wissel ? a : c, x + i);
        }
        verkort();
    } else {
        for (std::size_t i = 0; i < n; ++i)
            overdracht = woord::optel(overdracht, x[i], i < m ? y[i] : 0, x + i);
        if (overdracht) {
            vergroot(n + 1);
            data()[n] = 1;
        }
    }
}

Geheel& Geheel::operator+=(const Geheel& b) {
    tel(b, false);
    return *this;
}

Geheel& Geheel::operator-=(const Geheel& b) {
    tel(b, true);
    return *this;
}

Geheel operator*(const Geheel& a, const Geheel& b) {
    Geheel r;
    const auto n = a.aantal(), m = b.aantal();
    if (!n || !m) return r;
    r.negatief_ = a.negatief_ != b.negatief_;
    const auto* x = a.data();
    const auto* y = b.data();
    if (n + m <= 3) {
        auto* z = r.klein_;
        z[0] = woord::vermenigvuldig(x[0], y[0], z + 1);
        if (n + m == 3) {
            Geheel::Woord hoog;
            const auto laag = woord::vermenigvuldig(n == 2 ? x[1] : y[1], n == 2 ? y[0] : x[0], &hoog);
            hoog += woord::optel(0, z[1], laag, z + 1);
            if (hoog) {
                r.vergroot(3);
                r.groot_[2] = hoog;
            }
        }
        return r;
    }

    r.vergroot(n + m);
    auto* z = r.data();
    for (std::size_t i = 0; i < n; ++i) {
        Geheel::Woord rest = 0;
        for (std::size_t j = 0; j < m; ++j) {
            Geheel::Woord hoog;
            auto laag = woord::vermenigvuldig(x[i], y[j], &hoog);
            hoog += woord::optel(0, laag, rest, &laag);
            hoog += woord::optel(0, laag, z[i + j], z + i + j);
            rest = hoog;
        }
        z[i + m] = rest;
    }
    r.verkort();
    return r;
}

Geheel Geheel::lees(std::string_view s) {
    const bool min = !s.empty() && s.front() == '-';
    if (min || (!s.empty() && s.front() == '+')) s.remove_prefix(1);
    if (s.empty()) throw std::invalid_argument("leeg getal");
    Geheel r;
    for (char c : s) {
        if (c < '0' || c > '9') throw std::invalid_argument("geen geheel getal");
        r = r * 10 + (c - '0');
    }
    if (r.aantal()) r.negatief_ = min;
    return r;
}

std::string Geheel::tekst() const {
    if (!aantal()) return "0";
    Geheel t = *this;
    std::string s;
    while (t.aantal()) {
        Woord rest = 0;
        auto* w = t.data();
        for (auto i = t.aantal(); i-- > 0;)
            w[i] = woord::deel(rest, w[i], 10, &rest);
        s.push_back(static_cast<char>('0' + rest));
        t.verkort();
    }
    if (negatief_) s.push_back('-');
    std::reverse(s.begin(), s.end());
    return s;
}

std::size_t Geheel::bits() const {
    const auto n = aantal();
    if (!n) return 0;
    const unsigned hoogste = woord::hoogste_bit(data()[n - 1]);
    return 64 * (n - 1) + hoogste + 1;
}

double Geheel::benadering() const noexcept {
    if (groot_.empty() && !klein_[1] && klein_[0]<(Woord(1)<<53))
        return negatief_ ? -double(klein_[0]) : double(klein_[0]);
    const auto n = bits();
    if (n > 1024) return negatief_ ? -INFINITY : INFINITY;
    const auto stap = n > 53 ? n - 53 : 0;
    const auto i = stap / 64, d = stap % 64;
    auto boven = data()[i] >> d;
    if (d && i + 1 < aantal()) boven |= data()[i + 1] << (64 - d);
    const double waarde = std::ldexp(double(boven), int(stap));
    return negatief_ ? -waarde : waarde;
}

Geheel Geheel::schuif(std::size_t posities) const {
    const auto n = aantal();
    if (!n || !posities) return *this;
    const auto k = posities / 64, d = posities % 64;
    Geheel r;
    r.negatief_ = negatief_;
    r.vergroot(n + k + (d != 0));
    auto* z = r.data() + k;
    const auto* x = data();
    for (std::size_t i = 0; i < n; ++i) {
        z[i] |= x[i] << d;
        if (d) z[i + 1] = x[i] >> (64 - d);
    }
    r.verkort();
    return r;
}

Geheel Geheel::rechts_vloer(std::size_t posities) const {
    const auto n = aantal(), k = posities / 64, d = posities % 64;
    if (k >= n) return negatief_ ? -1 : 0;
    Geheel r;
    r.vergroot(n - k);
    const auto* x = data();
    auto* z = r.data();
    for (auto i = k; i < n; ++i) {
        z[i - k] = x[i] >> d;
        if (d && i + 1 < n) z[i - k] |= x[i + 1] << (64 - d);
    }
    r.verkort();
    if (negatief_) {
        bool rest = (x[k] & ((Woord(1) << d) - 1)) != 0;
        for (std::size_t i = 0; i < k && !rest; ++i) rest = x[i] != 0;
        if (rest) r += 1;
        r.negatief_ = true;
    }
    return r;
}

int vergelijk(const Geheel& a, const Geheel& b) noexcept {
    const int s = a.teken(), t = b.teken();
    return s == t ? s * a.vergelijk_abs(b) : (s < t ? -1 : 1);
}

void Geheel::deel(const Geheel& b, Geheel* q, Geheel& r) const {
    const auto n = aantal(), m = b.aantal();
    if (!m) throw std::domain_error("deling door nul");
    if (vergelijk_abs(b) < 0) { r = absoluut(*this); return; }
    if (q) q->vergroot(n - m + 1);
    if (m == 1) {
        Woord rest = 0;
        for (auto i = n; i-- > 0;) {
            const Woord f = woord::deel(rest, data()[i], b.klein_[0], &rest);
            if (q) q->data()[i] = f;
        }
        r.klein_[0] = rest;
    } else {
        // Lange deling in basis 2^64. Door normalisatie is de schatting
        // uit de hoogste woorden hoogstens twee eenheden te groot.
        const auto d = 64*m - b.bits();
        Geheel v = b.schuif(d);
        r = schuif(d);
        r.negatief_ = false;
        r.vergroot(n + 1);
        const auto* y = v.data();
        for (auto j = n - m + 1; j-- > 0;) {
            auto* x = r.data() + j;
            Woord over;
            Woord f = x[m] == y[m-1] ? UINT64_MAX : woord::deel(x[m],x[m-1],y[m-1],&over);
            Woord draag = 0;
            for (std::size_t i = 0; i < m; ++i) {
                Woord hoog;
                auto laag = woord::vermenigvuldig(f,y[i],&hoog);
                hoog += woord::optel(0,laag,draag,&laag);
                draag = hoog + woord::aftrek(0,x[i],laag,x+i);
            }
            auto tekort = woord::aftrek(0,x[m],draag,x+m);
            while (tekort) {
                --f;
                unsigned char c = 0;
                for (std::size_t i = 0; i < m; ++i)
                    c = woord::optel(c,x[i],y[i],x+i);
                tekort = !woord::optel(c,x[m],0,x+m);
            }
            if (q) q->data()[j] = f;
        }
        r.verkort();
        if (d) r = r.rechts_vloer(d);
    }
    if (q) q->verkort();
}

Geheel operator/(const Geheel& a, const Geheel& b) {
    Geheel q, r;
    a.deel(b, &q, r);
    q.negatief_ = q.aantal() && a.negatief_ != b.negatief_;
    return q;
}

Geheel operator%(const Geheel& a, const Geheel& b) {
    Geheel r;
    a.deel(b, nullptr, r);
    r.negatief_ = r.aantal() && a.negatief_;
    return r;
}

Geheel ggd(Geheel a, Geheel b) {
    a.negatief_ = b.negatief_ = false;
    if (!a.aantal()) return b;
    if (!b.aantal()) return a;
    // Binaire ggd, met verschuiving in de bestaande opslag. De herhaalde
    // normalisaties in een eliminatie hebben zo geen tijdelijke delers nodig.
    auto oneven=[](Geheel& v) {
        auto* x=v.data();
        const auto n=v.aantal();
        std::size_t k=0;
        while (!x[k]) ++k;
        unsigned s = woord::laagste_bit(x[k]);
        if (s || k) {
            std::size_t i=0;
            for (;i<n-k;++i) {
                auto w=x[i+k]>>s;
                if (s && i+k+1<n) w |= x[i+k+1]<<(64-s);
                x[i]=w;
            }
            for (;i<n;++i) x[i]=0;
            v.verkort();
        }
        return k*64+s;
    };
    std::size_t macht=0;
    if (a.aantal()>1 && b.aantal()>1) {
        macht=(std::min)(oneven(a),oneven(b));
        while (a.aantal()>1 && b.aantal()>1) {
            const auto orde=a.vergelijk_abs(b);
            if (!orde) return a.schuif(macht);
            auto& groot=orde<0 ? b : a;
            groot-=(orde<0 ? a : b);
            oneven(groot);
        }
    }
    if (b.aantal()>1) std::swap(a,b);
    auto d = b.klein_[0];
    if (d == 1) return Geheel(1).schuif(macht);
    Geheel::Woord rest = 0;
    for (auto i = a.aantal(); i-- > 0;)
        (void)woord::deel(rest, a.data()[i], d, &rest);
    while (rest) {
        const auto v = d % rest;
        d = rest;
        rest = v;
    }
    Geheel r;
    r.klein_[0] = d;
    return r.schuif(macht);
}

Geheel Geheel::deel_vloer(const Geheel& b) const {
    if (b.teken() <= 0) throw std::domain_error("niet-positieve deler");
    Geheel q, r;
    deel(b, &q, r);
    if (negatief_ && r.teken()) q += 1;
    q.negatief_ = negatief_;
    return q;
}
Geheel Geheel::wortel_vloer() const {
    if (negatief_) throw std::domain_error("negatief worteltal");
    if (bits()>24) {
        Geheel x=Geheel(1).schuif((bits()+1)/2);
        for (;;) {
            auto y=(x+*this/x).rechts_vloer(1);
            if (vergelijk(y,x)>=0) return x;
            x=std::move(y);
        }
    }
    Geheel r, w;
    // Per twee invoerbits één wortelbit. (2w+1)² - (2w)² = 4w+1.
    for (auto i = (bits() + 1) / 2; i-- > 0;) {
        r += r;
        r += r;
        r += Geheel((data()[i / 32] >> (2 * (i % 32))) & 3);
        w += w;
        auto stap = w + w + 1;
        if (r.vergelijk_abs(stap) >= 0) {
            r -= stap;
            w += 1;
        }
    }
    return w;
}

double rond_af(const Geheel& teller, const Geheel& noemer) {
    static_assert(std::numeric_limits<double>::is_iec559 && sizeof(double) == 8);
    if (!noemer.teken()) throw std::domain_error("deling door nul");
    if (!teller.teken()) return 0.;
    using U = std::uint64_t;
    const auto maak = [&](U bits) {
        if (teller.negatief_ != noemer.negatief_) bits |= U{1} << 63;
        double d;
        std::memcpy(&d, &bits, sizeof d);
        return d;
    };

    // Normaliseer de absolute breuk tot [1,2).
    constexpr U oneindig = U{2047} << 52;
    const auto a = teller.bits(), b = noemer.bits();
    if (a > b && a - b > 1024) return maak(oneindig);
    if (b > a && b - a > 1075) return maak(0);
    int e = a >= b ? static_cast<int>(a - b) : -static_cast<int>(b - a);
    Geheel p = e < 0 ? teller.schuif(-e) : teller;
    Geheel q = e > 0 ? noemer.schuif(e) : noemer;
    p.negatief_ = q.negatief_ = false;
    if (p.vergelijk_abs(q) < 0) {
        p += p;
        --e;
    }
    if (e > 1023) return maak(oneindig);
    if (e < -1075) return maak(0);
    if (e == -1075) return maak(p.vergelijk_abs(q) > 0 ? 1 : 0);

    // Eén gehele deling voor de mantisse. Halverwege wint de even mantisse.
    Geheel deel, overschot;
    p.schuif((std::min)(52,e+1074)).deel(q,&deel,overschot);
    U mantisse = deel.klein_[0];
    overschot += overschot;
    const int rest = overschot.vergelijk_abs(q);
    if (rest > 0 || (rest == 0 && (mantisse & 1))) ++mantisse;
    const U exponent = e < -1022 ? 0 : static_cast<U>(e + 1022);
    return maak((exponent << 52) + mantisse);
}

}


