// Gehele veeltermen: pseudodeling, subresultanten, ggd, resultant en exacte isolatie van reële wortels.
#include "telprofiel.h"
#include "horner.h"
#include "veelterm.h"

#include <algorithm>
#include <cstdint>
#include <stdexcept>

namespace algebra {
namespace {
using Rij = std::vector<Geheel>;

bool nul(const Geheel& x) { return !x.teken(); }
bool nul(const Poly& x) { return x.graad() < 0; }

Geheel deelbaar(const Geheel& x, const Geheel& y) {
    if (!vergelijk(y,1)) return x;
    if (!vergelijk(y,-1)) return -x;
    auto q = x / y;
    if (vergelijk(q*y, x)) throw std::domain_error("geen gehele deling");
    return q;
}

Poly deelbaar(const Poly& x, const Poly& y) { return deel_exact(x,y); }

template<class T> void kort(std::vector<T>& a) {
    while (!a.empty() && nul(a.back())) a.pop_back();
}

// Bij een primitieve deler is deelbaarheid over Q ook deelbaarheid over Z.
// Test direct, zodat bij een exacte nul geen machten van lc(b) ontstaan.
bool delen(const Poly& a, const Poly& b, Rij* uit) {
    if (nul(a)) return true;
    if (b.graad() > a.graad()) return false;
    if (uit) uit->resize(std::size_t(a.graad()-b.graad())+1);
    Rij r = a.termen();
    const auto& d = b[b.graad()];
    while (r.size() >= b.termen().size()) {
        const auto k = r.size() - b.termen().size();
        Geheel q;
        if (d.bits() == 1) q = d.teken() > 0 ? r.back() : -r.back();
        else {
            q = r.back()/d;
            if (vergelijk(q*d,r.back())) return false;
        }
        r.pop_back();
        for (int j = 0; j < b.graad(); ++j) if (!nul(b[j])) r[k+j] -= q*b[j];
        if (uit) (*uit)[k] = std::move(q);
        kort(r);
    }
    return r.empty();
}

template<class T> T macht(T x, int n) {
    if (!n) return T(1);
    if (n == 1) return x;
    T y = macht(x*x, n/2);
    return (n & 1) ? x*y : std::move(y);
}

// Pseudorest lc(b)^(m-n+1) * (a mod b). Ook bij een graadsprong
// moeten de overgeslagen factoren in de uitkomst zitten.
template<class T> void pseudorest(std::vector<T>& a, const std::vector<T>& b) {
    const int n = int(b.size()) - 1;
    int stappen = int(a.size()) - n;
    while (a.size() >= b.size()) {
        const auto k = a.size() - b.size();
        T top = std::move(a.back());
        a.pop_back();
        for (auto& t : a) if (!nul(t)) t = t * b.back();
        for (int j = 0; j < n; ++j)
            if (!nul(b[j])) a[k+j] = a[k+j] - b[j]*top;
        kort(a);
        --stappen;
    }
    if (stappen && !a.empty()) {
        const T f = macht(b.back(), stappen);
        for (auto& t : a) t = t * f;
    }
}

// Subresultanten (Brown-Traub). Dezelfde recursie in Z en Z[x].
// De laatste niet-nulle rest is op inhoud na de ggd. Bij een laatste
// graadsprong > 1 is de constante rest zelf nog niet de resultant.
template<class T> T prs(std::vector<T> a, std::vector<T> b, std::vector<T>* deler = nullptr) {
    kort(a);
    kort(b);
    bool omkeer = false;
    if (a.size() < b.size()) {
        omkeer = !(a.size() & 1) && !(b.size() & 1);
        a.swap(b);
    }
    if (b.empty()) {
        if (deler) *deler = std::move(a);
        return T();
    }
    int n = int(b.size()) - 1;
    int d = int(a.size() - b.size());
    T c = -macht(b.back(),d);
    T beta((d & 1) ? 1 : -1);
    while (n > 0) {
        pseudorest(a,b);
        if (a.empty()) {
            if (deler) *deler = std::move(b);
            return T();
        }
        for (auto& t : a) if (!nul(t)) t = deelbaar(t,beta);
        a.swap(b);
        d = int(a.size() - b.size());
        n -= d;
        if (!n && deler) break;
        if (n) beta = -a.back()*macht(c,d);
        c = d == 1 ? -b.back() : deelbaar(macht(-b.back(),d),macht(c,d-1));
    }
    if (deler) *deler = {T(1)};
    return omkeer ? c : -c;
}

// Eén priem volstaat als certificaat van onderlinge ondeelbaarheid,
// mits beide graden behouden blijven. Anders volgt de gehele berekening.
bool relatief_priem(const Poly& x, const Poly& y) {
    using U = std::uint64_t;
    constexpr U p = 1000000007;
    const auto beeld = [&](const Poly& f) {
        std::vector<U> r;
        r.reserve(f.termen().size());
        for (const auto& c : f.termen()) {
            const auto v = static_cast<std::int64_t>((c % Geheel(p)).benadering());
            r.push_back(v < 0 ? U(v) + p : U(v));
        }
        return r;
    };
    auto a = beeld(x), b = beeld(y);
    if (!a.back() || !b.back()) return false;
    if (a.size() < b.size()) a.swap(b);
    while (b.size() > 1) {
        while (a.size() >= b.size()) {
            auto k = a.size() - b.size();
            auto t = a.back();
            a.pop_back();
            for (std::size_t j = 0; j < k; ++j) a[j] = a[j]*b.back() % p;
            for (std::size_t j = k; j < a.size(); ++j)
                a[j] = (a[j]*b.back() + p*p - t*b[j-k]) % p;
            while (!a.empty() && !a.back()) a.pop_back();
        }
        if (a.empty()) return false;
        a.swap(b);
    }
    return true;
}
} // namespace

Poly operator+(const Poly& a, const Poly& b) {
    Rij r = a.termen();
    if (b.graad() > a.graad()) r.resize(b.termen().size());
    for (int i = 0; i <= b.graad(); ++i) r[i] += b[i];
    return Poly(std::move(r));
}

Poly operator-(const Poly& a, const Poly& b) {
    Rij r = a.termen();
    if (b.graad() > a.graad()) r.resize(b.termen().size());
    for (int i = 0; i <= b.graad(); ++i) r[i] -= b[i];
    return Poly(std::move(r));
}
Poly operator-(const Poly& a) { return Poly() - a; }

Poly operator*(const Poly& a, const Poly& b) {
    if (nul(a) || nul(b)) return {};
    Rij r(std::size_t(a.graad()) + b.graad() + 1);
    for (int i = 0; i <= a.graad(); ++i) if (!nul(a[i]))
        for (int j = 0; j <= b.graad(); ++j) if (!nul(b[j]))
            r[i+j] += a[i]*b[j];
    return Poly(std::move(r));
}

Poly afgeleide(const Poly& a) {
    Rij r;
    for (int i = 1; i <= a.graad(); ++i) r.push_back(Geheel(i)*a[i]);
    return Poly(std::move(r));
}

Poly primitief(const Poly& a) {
    if (nul(a)) return {};
    Geheel g;
    for (const auto& t : a.termen()) {
        g = ggd(g,t);
        if (!vergelijk(g,1)) return a[a.graad()].teken() > 0 ? a : -a;
    }
    if (a[a.graad()].teken() < 0) g = -g;
    Rij r = a.termen();
    for (auto& t : r) t = t/g;
    return Poly(std::move(r));
}

Poly ggd(const Poly& a, const Poly& b) {
    if (nul(a)) return primitief(b);
    if (nul(b)) return primitief(a);
    if (!a.graad() || !b.graad() || relatief_priem(a,b)) return 1;
    Rij r;
    prs(primitief(a).termen(),primitief(b).termen(),&r);
    return primitief(Poly(std::move(r)));
}

Poly deel_exact(const Poly& a, const Poly& b) {
    if (nul(b)) throw std::domain_error("deling door nulveelterm");
    Rij q;
    if (!delen(a,b,&q)) throw std::domain_error("veelterm niet deelbaar");
    return Poly(std::move(q));
}

Poly kwadraatvrij(const Poly& a) {
    auto q = primitief(a);
    if (q.graad() <= 1) return q;
    auto g = ggd(q,afgeleide(q));
    return g.graad() ? deel_exact(q,g) : q;
}

Geheel resultant(const Poly& a, const Poly& b) { return prs(a.termen(),b.termen()); }
Poly resultant(std::vector<Poly> a, std::vector<Poly> b) {
    return prs(std::move(a),std::move(b));
}

namespace {
using Exp = std::int64_t;

// Een isolerend vak [u, u+1] * 2^-k. Bij gehele grenzen kan k negatief zijn.
Breuk roosterpunt(const Geheel& u, Exp k) {
    if (k <= 0) return Breuk(u.schuif(-k));
    if (!u.teken()) return Breuk();
    // Maak de noemer canoniek zonder een algemene ggd bij elke verfijning.
    auto t = u;
    while (k && t.teken()) {
        const auto half = t.rechts_vloer(1);
        if (vergelijk(half + half,t)) break;
        t = half;
        --k;
    }
    Breuk b(std::move(t));
    b.n = Geheel(1).schuif(k);
    return b;
}

struct Rooster {
    Geheel u;
    Exp k;
    explicit Rooster(const Reeel& x) {
        const auto& l = x.laag();
        const auto& h = x.hoog();
        const auto d = std::max(l.n.bits(),h.n.bits());
        auto links = l.t.schuif(d - l.n.bits());
        auto rechts = h.t.schuif(d - h.n.bits());
        const auto z = (rechts-links).bits() - 1;
        u = links.rechts_vloer(z);
        k = Exp(d) - 1 - Exp(z);
    }
};

// Evaluatie met de positieve factor 2^(graad * max(k,0)).
Geheel waarde(const Poly& p, const Geheel& u, Exp k) {
    if (!u.teken() || p.graad() <= 0)
        return p[0].schuif(k > 0 && p.graad() > 0 ? k*p.graad() : 0);
    auto y = p[p.graad()];
    if (k <= 0) {
        const auto t = u.schuif(-k);
        for (int i = p.graad()-1; i >= 0; --i) y = y*t + p[i];
    } else {
        for (int i = p.graad()-1; i >= 0; --i)
            y = y*u + p[i].schuif(k*(p.graad()-i));
    }
    return y;
}

// Lever bij een gehele berekening ook de waarde voor de volgende
// secant. Bij een gefilterd teken blijft de meegegeven nul staan.
int roosterteken(const Poly& p,const Geheel& u,Exp k,Geheel* volledig=nullptr) {
    if (p.graad()<=horner::maximum && k>=-384 && k<=384) {
        const double t=u.benadering();
        if (std::abs(t)<0x1p53) {
            double x=std::ldexp(t,-int(k));
            if (k<=0 && std::abs(x)<0x1p53) {
                // Een geheel getal dat naar |d| < 2^53 afrondt, is d zelf.
                double r=0;
                int j=p.graad();
                for (;j>=0;--j) {
                    double a=p[j].benadering(),q=r*x;
                    if (!(std::abs(a)<0x1p53 && std::abs(q)<0x1p53)) break;
                    r=q+a;
                    if (!(std::abs(r)<0x1p53)) break;
                }
                if (j<0) {
                    WK_TEL(veelterm,geheeldouble);
                    if (volledig) *volledig=Geheel(std::int64_t(r)); // k <= 0, schaal 1
                    return (r>0)-(r<0);
                }
            }
            auto v=horner::teken(p,{x,0});
            if (v.teken) {
                if (v.trap==horner::Trap::dubbel) WK_TEL(veelterm,dubbel);
                else WK_TEL(veelterm,horner);
                return v.teken;
            }
        }
    }
    WK_TEL(veelterm,geheel);
    auto y=waarde(p,u,k);
    int s=y.teken();
    if (volledig) *volledig=std::move(y);
    return s;
}

// Vervang z door 1 + z via Pascal.
void plus_een(Rij& a) {
    for (std::size_t j = 1; j < a.size(); ++j)
        for (auto i = a.size(); i-- > j;) a[i-1] += a[i];
}

int wissels(const Rij& a) {
    int s = 0, n = 0;
    for (const auto& t : a) if (const int v = t.teken()) {
        if (s && s != v && ++n > 1) return n;
        s = v;
    }
    return n;
}

// q(z) = (1+z)^n * p((l+h*z)/(1+z)), op positieve schaal.
// Rechts wordt q(1+2z) en links hetzelfde op de omgekeerde rij.
void rechterhelft(Rij& q) {
    plus_een(q);
    for (std::size_t i = 1; i < q.size(); ++i) q[i] = q[i].schuif(i);
}

// Voor ieder niet-leidend lid geldt |a_i/a_n| <= 2^(e*(n-i)).
// De som van de verhoudingen tot de leidende term is strikt < 1 vanaf 2^(e+1).
Exp grens(const Poly& p) {
    const int n = p.graad();
    const Exp b = Exp(p[n].bits());
    Exp e = 0;
    for (int i = 0; i < n; ++i) if (p[i].teken()) {
        const auto d = n-i;
        e = std::max(e, (Exp(p[i].bits())-b+d)/d);
    }
    return e+1;
}
} // namespace

Reeel::Reeel(const Breuk& q)
    : p_(std::make_shared<Poly>(Rij{-q.t,q.n})), l_(q), h_(q), links_(0) {}

std::vector<Reeel> isoleer(const Poly& f) {
    WK_TIJD(wortels);
    if (nul(f)) throw std::invalid_argument("nulveelterm heeft oneindig veel wortels");
    if (!f.graad()) return {};
    auto p = std::make_shared<const Poly>(kwadraatvrij(f));
    const int n = p->graad();
    if (n == 1) return {Reeel(Breuk(-(*p)[0],(*p)[1]))};
    std::vector<Reeel> uit;
    uit.reserve(n);
    const Exp e = grens(*p);
    struct Vak { Geheel u; Exp k; Rij q; };
    std::vector<Vak> stapel;
    Rij pos, neg;
    for (int i = 0; i <= n; ++i) {
        pos.push_back((*p)[i].schuif(e*i));
        neg.push_back((i & 1) ? -pos.back() : pos.back());
    }
    std::reverse(pos.begin(),pos.end());
    plus_een(pos);
    std::reverse(pos.begin(),pos.end());
    std::reverse(neg.begin(),neg.end());
    plus_een(neg);
    stapel.push_back({0,-e,std::move(pos)});
    if (!(*p)[0].teken()) stapel.push_back({0,0,{}});
    stapel.push_back({-1,-e,std::move(neg)});
    while (!stapel.empty()) {
        auto v = std::move(stapel.back());
        stapel.pop_back();
        if (v.q.empty()) {
            uit.emplace_back(roosterpunt(v.u,v.k));
            continue;
        }
        const int aantal = wissels(v.q);
        if (!aantal) continue;
        if (aantal == 1 && v.q.front().teken() && v.q.back().teken()) {
            uit.push_back(Reeel(p,roosterpunt(v.u,v.k),roosterpunt(v.u+1,v.k),
                                 v.q.front().teken()));
            continue;
        }
        auto rechts = v.q;
        rechterhelft(rechts);
        const bool midden = !rechts.front().teken();
        std::reverse(v.q.begin(),v.q.end());
        rechterhelft(v.q);
        std::reverse(v.q.begin(),v.q.end());
        v.u += v.u;
        ++v.k;
        stapel.push_back({v.u+1,v.k,std::move(rechts)});
        if (midden) stapel.push_back({v.u+1,v.k,{}});
        stapel.push_back(std::move(v));
    }
    return uit;
}

void Reeel::verfijn() const {
    if (!links_) return;
    venster_bekend_=false;
    auto r = Rooster(*this);
    auto m = r.u+r.u+1;
    const auto s = roosterteken(*p_,m,r.k+1);
    auto b = roosterpunt(m,r.k+1);
    if (!s) {
        links_ = 0;
        l_ = h_ = b;
    } else if (s == links_) l_ = std::move(b);
    else h_ = std::move(b);
}

void Reeel::verfijn(int bits) const {
    if (!links_) return;
    // In [u,u+1] * 2^-k is een van de twee tellers oneven. Voor
    // k > 0 heeft de grootste canonieke noemer dus precies k+1 bits.
    if (bits>0 && std::max(l_.n.bits(),h_.n.bits())>std::size_t(bits)) return;
    auto r = Rooster(*this);
    if (r.k >= bits) return;
    venster_bekend_=false;
    // Kwadratische intervalverfijning (QIR). De secant schat een deelvak
    // van breedte 2^-stap. Alleen een exact bewezen tekenwisseling telt.
    Exp stap = 2;
    Geheel a, b;
    bool bekend = false;
    while (r.k < bits) {
        stap = std::min(stap, bits-r.k);
        auto links = r.u.schuif(stap);
        Geheel i;
        if (stap > 1) {
            if (!bekend) {
                a = waarde(*p_,r.u,r.k);
                b = waarde(*p_,r.u+1,r.k);
                bekend = true;
            }
            i = a.schuif(stap)/(a-b);
        }
        auto t = links+i;
        const auto k = r.k+stap;
        Geheel eerste,tweede;
        const auto s = i.teken() ? roosterteken(*p_,t,k,&eerste) : links_;
        if (!s) {
            l_ = h_ = roosterpunt(t,k);
            links_ = 0;
            return;
        }
        const auto andere = s == links_ ? t+1 : t-1;
        const auto teken2 = roosterteken(*p_,andere,k,&tweede);
        if (!teken2) {
            l_ = h_ = roosterpunt(andere,k);
            links_ = 0;
            return;
        }
        if (stap == 1 || teken2 != s) {
            if (stap == 1) r.u = teken2 == links_ ? andere : t;
            else r.u = s == links_ ? t : andere;
            r.k = k;
            // Beide nieuwe grenzen hebben dezelfde positieve schaal
            // 2^(graad*max(k,0)). De secant vraagt precies deze waarden.
            // Een echte nul is hierboven al afgehandeld.
            bekend = k<bits && eerste.teken() && tweede.teken();
            if (bekend) {
                a=std::move(s==links_ ? eerste : tweede);
                b=std::move(s==links_ ? tweede : eerste);
            }
            stap *= 2;
        } else {
            stap /= 2;
        }
    }
    l_ = roosterpunt(r.u,r.k);
    h_ = roosterpunt(r.u+1,r.k);
}

int teken(const Poly& p, const Breuk& q) {
    if (p.graad() <= 0 || !q.teken()) return p[0].teken();
    const auto k = q.n.bits() - 1;
    if (!vergelijk(q.n,Geheel(1).schuif(k))) return roosterteken(p,q.t,Exp(k));
    if (auto z=horner::teken(p,horner::punt(q)).teken) return z;
    auto y = p[p.graad()], d = q.n;
    for (int i = p.graad()-1; i >= 0; --i) {
        y = y*q.t + p[i]*d;
        if (i) d = d*q.n;
    }
    return y.teken();
}

namespace {
// Horner op de gehele uiteinden, telkens met dezelfde noemer.
int intervalteken(const Poly& p, const Reeel& x) {
    const auto& l = x.laag();
    const auto& h = x.hoog();
    // Test de hele isolatie rond de benadering van de linkergrens.
    // Het teken in alleen het midden zou hier niet volstaan.
    auto links=horner::punt(l),rechts=horner::punt(h);
    links.e=(std::abs(rechts.h-links.h)+(links.e+rechts.e))*(1+0x1p-49);
    if (auto z=horner::teken(p,links).teken) return z;
    const auto k = std::max(l.n.bits(),h.n.bits()) - 1;
    auto u = l.t.schuif(k+1-l.n.bits()), v = h.t.schuif(k+1-h.n.bits());
    auto a = p[p.graad()], b = a;
    for (int i = p.graad()-1; i >= 0; --i) {
        // Het vak ligt aan één kant van nul. Bij negatieve parameters
        // wisselen de onderste en bovenste vermenigvuldigingsfactor.
        if (u.teken() < 0) std::swap(a,b);
        auto aa = a*(a.teken() < 0 ? v : u);
        auto bb = b*(b.teken() < 0 ? u : v);
        auto t = p[i].schuif(k*(p.graad()-i));
        a = aa+t;
        b = bb+t;
    }
    return a.teken() > 0 ? 1 : b.teken() < 0 ? -1 : 0;
}

void smaller(const Reeel& x) {
    if (x.exact_rationaal()) return;
    const auto k = Rooster(x).k;
    x.verfijn(int(std::max<Exp>(8,k*2)));
}
} // namespace

int teken(const Poly& p, const Reeel& x) {
    if (p.graad() <= 0) return p[0].teken();
    if (&p == &x.polynoom()) return 0;
    bool getest = false;
    while (!x.exact_rationaal()) {
        if (const int s = intervalteken(p,x)) return s;
        if (!getest) {
            if (delen(p,x.polynoom(),nullptr)) return 0;
            // De ggd deelt een kwadraatvrije veelterm met precies één
            // wortel in het gesloten interval. Een tekenwissel bewijst nul.
            const auto g = ggd(p,x.polynoom());
            if (g.graad() && teken(g,x.laag()) != teken(g,x.hoog())) return 0;
            getest = true;
        }
        smaller(x);
    }
    return teken(p,x.laag());
}

int vergelijk(const Reeel& a, const Reeel& b) {
    if (&a == &b) return 0;
    bool getest = false;
    for (;;) {
        if (a.exact_rationaal() && b.exact_rationaal()) return vergelijk(a.laag(),b.laag());
        if (vergelijk(a.hoog(),b.laag()) <= 0) return -1;
        if (vergelijk(b.hoog(),a.laag()) <= 0) return 1;
        // Kopieën van dezelfde isolatie kunnen hoogstens voor dezelfde
        // wortel overlappen. Verfijning kan die intervallen enkel verkleinen.
        if (&a.polynoom() == &b.polynoom()) return 0;
        if (a.exact_rationaal()) return -teken(Poly(Rij{-a.laag().t,a.laag().n}),b);
        if (b.exact_rationaal()) return teken(Poly(Rij{-b.laag().t,b.laag().n}),a);
        if (!getest) {
            const auto g = ggd(a.polynoom(),b.polynoom());
            if (g.graad()) {
                const auto& l = vergelijk(a.laag(),b.laag()) >= 0 ? a.laag() : b.laag();
                const auto& h = vergelijk(a.hoog(),b.hoog()) <= 0 ? a.hoog() : b.hoog();
                if (teken(g,l) != teken(g,h)) return 0;
            }
            getest = true;
        }
        smaller(a);
        smaller(b);
    }
}

namespace {
enum class Bewerking { plus, min, maal, deel };

Breuk pas_toe(Bewerking op, const Breuk& a, const Breuk& b) {
    switch (op) {
    case Bewerking::plus: return a+b;
    case Bewerking::min: return a-b;
    case Bewerking::maal: return a*b;
    case Bewerking::deel: return a/b;
    }
    throw std::logic_error("onbekende bewerking");
}

Poly definitie(const Reeel& x) {
    if (x.exact_rationaal()) return Poly(Rij{-x.laag().t,x.laag().n});
    return x.polynoom();
}

// Laat y=b en x de uitkomst zijn. Na substitutie van a wordt zijn
// definitie achtereenvolgens A(x-y), A(x+y), y^m A(x/y) of A(x*y).
Poly elimineer(Bewerking op, const Poly& a, const Poly& b) {
    const int m = a.graad();
    std::vector<Poly> f, g;
    for (const auto& c : b.termen()) g.emplace_back(c);
    if (op == Bewerking::plus || op == Bewerking::min) {
        const Poly x = Poly::x();
        f.emplace_back(a[m]);
        for (int i = m-1; i >= 0; --i) {
            f.emplace_back();
            for (int j = m-i; j > 0; --j)
                f[j] = f[j]*x + (op == Bewerking::plus ? -f[j-1] : f[j-1]);
            f[0] = f[0]*x + a[i];
        }
    } else {
        f.resize(m+1);
        for (int i = 0; i <= m; ++i) {
            Rij r(i+1);
            r.back() = a[i];
            f[op == Bewerking::maal ? m-i : i] = Poly(std::move(r));
        }
        // y=0 kan een nevenwortel van b zijn. Deze factor mag bij deling
        // nooit bijdragen en zou bij A(0)=0 de resultant identiek nul maken.
        if (op == Bewerking::deel && !b[0].teken()) g.erase(g.begin());
    }
    return resultant(std::move(f),std::move(g));
}

Reeel reken(Bewerking op, const Reeel& a, const Reeel& b) {
    if (op == Bewerking::deel) {
        if (!teken(Poly::x(),b)) throw std::domain_error("deling door nul");
        while (b.laag().teken()*b.hoog().teken() <= 0) smaller(b);
    }
    if (a.exact_rationaal() && b.exact_rationaal())
        return Reeel(pas_toe(op,a.laag(),b.laag()));
    if (op == Bewerking::min && &a == &b) return 0;
    if (op == Bewerking::deel && &a == &b) return 1;
    auto kandidaten = isoleer(elimineer(op,definitie(a),definitie(b)));
    while (kandidaten.size() > 1) {
        Breuk l = pas_toe(op,a.laag(),b.laag()), h = l;
        for (auto u : {&a.laag(),&a.hoog()}) for (auto v : {&b.laag(),&b.hoog()}) {
            auto t = pas_toe(op,*u,*v);
            if (vergelijk(t,l) < 0) l = t;
            if (vergelijk(t,h) > 0) h = t;
        }
        auto weg = [&](const Reeel& t) {
            return vergelijk(t.hoog(),l) < 0 || vergelijk(t.laag(),h) > 0;
        };
        kandidaten.erase(std::remove_if(kandidaten.begin(),kandidaten.end(),weg),kandidaten.end());
        if (kandidaten.size() > 1) {
            smaller(a);
            smaller(b);
            for (auto& t : kandidaten) smaller(t);
        }
    }
    if (kandidaten.empty()) throw std::logic_error("geen wortel bij algebraische bewerking");
    return std::move(kandidaten.front());
}
} // namespace

Reeel operator+(const Reeel& a, const Reeel& b) { return reken(Bewerking::plus,a,b); }
Reeel operator-(const Reeel& a, const Reeel& b) { return reken(Bewerking::min,a,b); }
Reeel operator-(const Reeel& a) { return Reeel(0)-a; }
Reeel operator*(const Reeel& a, const Reeel& b) { return reken(Bewerking::maal,a,b); }
Reeel operator/(const Reeel& a, const Reeel& b) { return reken(Bewerking::deel,a,b); }

Reeel vierkantswortel(const Reeel& a) {
    const auto x = Poly::x();
    const auto s = teken(x,a);
    if (s < 0) throw std::domain_error("negatief worteltal");
    if (!s) return 0;
    if (a.exact_rationaal()) {
        auto t = a.laag().t.wortel_vloer(), n = a.laag().n.wortel_vloer();
        if (!vergelijk(t*t,a.laag().t) && !vergelijk(n*n,a.laag().n))
            return Reeel(Breuk(t,n));
    }
    auto p = definitie(a);
    Rij c(2*p.graad()+1);
    for (int i = 0; i <= p.graad(); ++i) c[2*i] = p[i];
    auto l = x*x*a.laag().n-a.laag().t;
    auto h = x*x*a.hoog().n-a.hoog().t;
    for (auto& w : isoleer(Poly(std::move(c))))
        if (teken(x,w) > 0 && teken(l,w) >= 0 && teken(h,w) <= 0) return w;
    throw std::logic_error("geen positieve vierkantswortel");
}

} // namespace algebra
