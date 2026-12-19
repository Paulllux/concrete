// Inhoud van de doorsnede van twee dragers (bol, cilinder) met bewezen grenzen.
#include "paarinhoud.h"

#include <algorithm>
#include <stdexcept>

namespace wkern::vrij {
namespace {

namespace i = algebra::inhoud;
using algebra::Drager;
using algebra::Geheel;
using algebra::Soort;
using i::Grenzen;
// Eén coëfficiënt geeft de naar buiten afgeronde intervalbewerkingen van de rekenlaag.
using Band = i::Reeks;

Geheel kw(const Geheel& x) { return x*x; }
Geheel in(const i::Drie& a, const i::Drie& b) {
    return a[0]*b[0]+a[1]*b[1]+a[2]*b[2];
}
i::Drie as(const Drager& a) { return {a.as[0],a.as[1],a.as[2]}; }
i::Drie verschil(const Drager& a, const Drager& b) {
    return {Geheel(a.p[0])-b.p[0],Geheel(a.p[1])-b.p[1],Geheel(a.p[2])-b.p[2]};
}
Grenzen bereik(const Band& x) {
    return {x.c[0].l,x.c[0].h,Geheel(1).schuif(x.bits)};
}

// Alleen positief bewezen argumenten komen hier. Als de ondergrens nog nul
// omvat, herbereken dan met meer fractiebits. Dit verandert geen klasse.
struct Verfijn {};
const Band& positief(const Band& x) {
    if (x.c[0].l.teken() <= 0) throw Verfijn{};
    return x;
}

template<class F> Grenzen bereken(std::size_t bits, const F& f) {
    for (auto q = (std::max)(std::size_t(64),bits+32); ; q *= 2) {
        Band t{q,{{}}};
        try {
            return bereik(f(t,t.constante(i::cilinder(1,1,q))));
        } catch (const Verfijn&) {
            if (q >= 4096) throw std::domain_error("inhoud van dragerpaar onbeslist");
        }
    }
}

struct Integralen { Band K, E, I1, Pi; };

// s = sin(theta). K, E en Pi zijn de volledige Legendre-integralen
// met parameter m en karakteristiek n. I1 heeft teller s² i.p.v. 1 bij K.
// Voor Pi gebruiken we t=cot(theta). De integraal op [0,oneindig) is
//    (A t²+Z P)/(t²+P²) dt / sqrt((t²+h²)(t²+k²)).
// Substitueer y=(t-hk/t)/2 en voeg y en -y samen. De twee waarden van t
// zijn elkaars omgekeerde maal hk. Dit geeft exact de recursie hieronder.
Integralen elliptisch(const Band& pi, const Band& m, const Band& n) {
    auto h = m.constante(1), k = wortel(positief(1-m));
    auto P = wortel(positief(1-n)), A = h, Z = 1/positief(P);
    auto S = m/2;
    for (std::size_t j = 0; ; ++j) {
        auto d = h-k;
        if (d.c[0].l.teken() < 0) d.c[0].l = 0;
        auto term = (d*d)*Geheel(1).schuif(j)/4;
        if (vergelijk(d.c[0].l,1) <= 0 || j >= m.bits) {
            // In de AGM-formule voor E is elke volgende term hoogstens
            // de helft van de vorige. De resterende som ligt in [0,2 term].
            S.c[0].h += 2*term.c[0].h;
            auto M = h;
            M.c[0].l = k.c[0].l;
            auto K = pi/(2*positief(M));
            // A,Z,P blijven positief. Vervang beide wortelfactoren door
            // t²+h² resp. t²+k². Partiële breuken geven de twee grenzen.
            auto derde = (pi/2)*(A+Z/M)/(M+P);
            return {K,K*(1-S),K*S/positief(m),derde};
        }
        S = S+term;
        auto hk = h*k;
        auto g = hk/positief(P), nieuw = (A+Z/P)/2;
        Z = (Z+A*g)/2;
        A = std::move(nieuw);
        P = (P+g)/2;
        h = (h+k)/2;
        k = wortel(positief(hk));
    }
}

// x > 1. Na halveringen is tanh(acosh(x)/2)² kleiner dan 1/4.
// De positieve reeks van atanh laat dan een meetkundige staart toe.
Band acosh_band(Band x) {
    Geheel factor = 2;
    while (vergelijk(4*x.c[0].h,Geheel(5).schuif(x.bits)) > 0) {
        x = wortel((1+x)/2);
        factor = factor*2;
    }
    auto y = positief(x-1)/(x+1);
    if (vergelijk(4*y.c[0].h,Geheel(1).schuif(x.bits)) > 0) throw Verfijn{};
    auto macht = wortel(y), som = macht;
    for (Geheel j = 3; ; j += 2) {
        macht = macht*y;
        if (vergelijk(macht.c[0].h,2) <= 0) {
            som.c[0].h += 2*macht.c[0].h;
            return som*factor;
        }
        som = som+macht/j;
    }
}

} // namespace

Grenzen bolbol(const Drager& a, const Drager& b, std::size_t bits) {
    if (a.soort != Soort::bol || b.soort != Soort::bol)
        throw std::invalid_argument("twee bollen verwacht");
    const auto v = verschil(a,b);
    const auto D = in(v,v);
    const Geheel som = Geheel(a.r)+b.r, delta = Geheel(a.r)-b.r;
    if (vergelijk(D,kw(som)) >= 0) return {};
    if (vergelijk(D,kw(delta)) <= 0) return i::bol((std::min)(a.r,b.r),bits);
    // Som van de twee bolkappen met het gemeenschappelijke snijvlak als basis.
    return bereken(bits,[&](const Band& t, const Band& pi) {
        auto d = wortel(t.constante(D)), h = som-d;
        return pi*(h*h)*(2*som*d+(D-3*kw(delta)))/(12*d);
    });
}

Grenzen bolcilinder(const Drager& bol, const Drager& cil, std::size_t bits) {
    if (bol.soort != Soort::bol || cil.soort != Soort::cilinder)
        throw std::invalid_argument("bol en cilinder verwacht");
    const Geheel R = bol.r, r = cil.r;
    const auto v = verschil(bol,cil), u = as(cil);
    const auto N = in(u,u), D = N*in(v,v)-kw(in(v,u)); // afstand² = D/N
    if (vergelijk(D,N*kw(R+r)) >= 0) return {};
    const auto grens = vergelijk(D,N*kw(R-r));
    if (vergelijk(r,R) >= 0 && grens <= 0) return i::bol(R,bits);
    const auto binnen = vergelijk(D,N*kw(r));
    return bereken(bits,[&](const Band& t, const Band& pi) {
        auto geheel = pi*(4*R*R*R)/3;
        if (!D.teken()) {
            auto z = wortel(t.constante(kw(R)-kw(r)));
            return geheel-pi*z*(4*(kw(R)-kw(r)))/3;
        }
        // y is de gekwadrateerde afstand tot de lijn door het bolmiddelpunt
        // evenwijdig aan de cilinderas.
        // De schil draagt 2 sqrt(R²-y) phi(y) dy bij, met phi de halve
        // gedekte hoek. Integreer partieel en zet y=a+B sin²(theta).
        // Dan verschijnt (1-j sin²)² (1+H/(1+n sin²)) / sqrt(1-m sin²).
        auto d = wortel(positief(t.constante(D)/N));
        auto a = (r-d)*(r-d), A = kw(R)-a, L = 4*r*d;
        auto B = grens <= 0 ? L : A;
        auto m = B/positief(grens <= 0 ? A : L);
        auto j = B/positief(A);
        auto n = binnen ? B/positief(a) : t;
        auto H = binnen ? (r+d)/(r-d) : t;
        auto I = t, J = t;
        if (!grens) {
            // Acht. Na u=sin(theta) blijft (1-u²) du over.
            I = t.constante(2)/3;
            if (binnen) {
                auto w = wortel(positief(n));
                J = ((1+n)*atan(w)/positief(w)-1)/n;
            }
        } else {
            const auto e = elliptisch(pi,m,-n);
            // De integraal van d(s cos(theta) sqrt(1-m s²)) is nul.
            auto I2 = (2*(1+m)*e.I1-e.K)/(3*m);
            I = e.K-2*j*e.I1+j*j*I2;
            if (binnen) {
                auto J1 = (e.K-e.Pi)/positief(n), J2 = (e.I1-J1)/n;
                J = e.Pi-2*j*J1+j*j*J2;
            }
        }
        auto rand = binnen < 0 ? geheel : binnen == 0 ? geheel/2 : t;
        return rand-4*A*wortel(A*B/positief(L))*(I+H*J)/3;
    });
}

Grenzen cilindercilinder(const Drager& a, const Drager& b, std::size_t bits) {
    if (a.soort != Soort::cilinder || b.soort != Soort::cilinder)
        throw std::invalid_argument("twee cilinders verwacht");
    const Geheel R = (std::max)(a.r,b.r), r = (std::min)(a.r,b.r);
    const auto u = as(a), v = as(b);
    const i::Drie w{u[1]*v[2]-u[2]*v[1],u[2]*v[0]-u[0]*v[2],u[0]*v[1]-u[1]*v[0]};
    const auto N = in(w,w), D = kw(in(w,verschil(a,b)));
    if (!N.teken() || !D.teken()) return i::kruising(a,b,bits);
    if (vergelijk(D,N*kw(R+r)) >= 0) return {};
    const auto grens = vergelijk(D,N*kw(R-r));
    return bereken(bits,[&](const Band& t, const Band& pi) {
        auto d = wortel(positief(t.constante(D)/N));
        auto factor = wortel(t.constante(in(u,u)*in(v,v))/N);
        // P=(R²-x²)(r²-(x-d)²) heeft de geordende nulpunten -R,l,c,e.
        // Per eenheid hoogte x is de doorsnede 4 factor sqrt(P).
        auto l = d-r, c = grens < 0 ? d+r : t.constante(R);
        auto e = grens < 0 ? t.constante(R) : d+r;
        auto h = l+R;
        if (!grens) {
            // Dubbele bovengrens. Primitieve van (T-y) sqrt(y²-u²).
            auto z = h/2, T = c-(l-R)/2;
            auto s = wortel(positief(T*T-z*z));
            return 4*factor*(T*(T*s-z*z*acosh_band(T/positief(z)))/2-s*s*s/3);
        }
        auto n = (c-l)/positief(c+R);
        auto m = n*(e+R)/positief(e-l);
        auto f = elliptisch(pi,m,n);
        // x=-R+h/(1-n sin²(theta)). Trek d((x-d/2) sqrt(P)/3) af
        // zodat de teller boven sqrt(P) kwadratisch wordt in x+R.
        auto q0 = -R*(2*R+d)*((R+d)*(R+d)-kw(r));
        auto q2 = -(d*d+2*(kw(R)+kw(r)));
        auto q1 = d*(d*d+(5*kw(R)-kw(r)))-2*R*q2;
        // Pi2 heeft (1-n sin²)² in de noemer. Integreer de afgeleide van
        // sin(theta) cos(theta) sqrt(1-m sin²)/(1-n sin²) over het kwadrant.
        auto Pi2 = f.Pi-(n*f.E+(m-n)*f.K+(n*n-m)*f.Pi)/(2*positief(m-n)*positief(1-n));
        return 4*factor*(q0*f.K+h*(q1*f.Pi+h*q2*Pi2))/(3*wortel(positief((c+R)*(e-l))));
    });
}

Grenzen driekruising(const Geheel& r, std::size_t bits) {
    if (r.teken() <= 0) throw std::invalid_argument("positieve straal verwacht");
    // De 48 congruente gebieden 0 <= z <= y <= x, x²+y² <= r²
    // hebben elk inhoud integraal y (sqrt(r²-y²)-y) dy tot y=r/sqrt(2).
    return bereken(bits,[&](const Band& t, const Band&) {
        return 8*kw(r)*r*(2-wortel(t.constante(2)));
    });
}

std::array<Grenzen,3> schijfintegralen(const Geheel& r, const algebra::Reeel& x0,
                                       const algebra::Reeel& x1, std::size_t bits) {
    const algebra::Reeel grens{algebra::Breuk(r)};
    if (r.teken() <= 0 || vergelijk(x0,-grens) < 0 || vergelijk(x0,grens) > 0 ||
        vergelijk(x1,-grens) < 0 || vergelijk(x1,grens) > 0)
        throw std::invalid_argument("ongeldige schijfgrenzen");
    if (!vergelijk(x0,x1)) return {};
    const auto q = bits+32;
    const Band t{q,{{}}};
    auto primitieve = [&](const algebra::Reeel& x) {
        auto g = i::grenzen(x,q);
        auto z = t.constante(g), y2 = kw(r)-z*z;
        // Boven is al bewezen dat de exacte waarde niet negatief is.
        if (y2.c[0].l.teken() < 0) y2.c[0].l = 0;
        auto y = wortel(y2);
        // De halve hoek is ook aan de twee polen regulier.
        auto boog = z*y/2+kw(r)*atan(z/(r+y));
        auto kwadratisch = bereik(z*(y2+2*kw(r)))/3;
        if (x.exact_rationaal()) {
            const auto& a = x.laag();
            kwadratisch = i::grenzen(a*(algebra::Breuk(3*kw(r))-a*a)/3);
        }
        return std::array<Grenzen,3>{g,bereik(boog),kwadratisch};
    };
    auto a = primitieve(x0), b = primitieve(x1);
    return {b[0]-a[0],b[1]-a[1],b[2]-a[2]};
}

} // namespace wkern::vrij
