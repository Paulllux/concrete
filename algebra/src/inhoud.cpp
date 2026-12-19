// Inhouden en integralen met bewezen grenzen: doorsneden van kwadrieken, elliptische integralen, reeksen en flux.
#include "inhoud.h"
#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>

namespace algebra::inhoud {
namespace {

using Band = Reeks::Band;
using Bit = std::size_t;

void controle(bool geldig) {
    if (!geldig) throw std::invalid_argument("ongeldige maat of interval voor inhoud");
}

void geldig(const Grenzen& a) {
    controle(a.noemer.teken() > 0 && vergelijk(a.laag,a.hoog) <= 0);
}
bool zelfde_getal(const Grenzen& a, const Grenzen& b) {
    geldig(a);
    geldig(b);
    return !vergelijk(a.laag,a.hoog) && !vergelijk(b.laag,b.hoog)
           && !vergelijk(a.laag*b.noemer,b.laag*a.noemer);
}

Geheel geheel_af(const Geheel& t, const Geheel& d) {
    auto q = t.deel_vloer(d);
    int s = vergelijk((t-q*d)*2,d);
    if (s > 0 || (!s && (q%2).teken())) q += 1;
    return q;
}

Band punt(const Geheel& n) { return {n,n}; }
Band operator-(const Band& a) { return {-a.h,-a.l}; }
Band operator+(const Band& a, const Band& b) { return {a.l+b.l,a.h+b.h}; }
Band operator-(const Band& a, const Band& b) { return {a.l-b.h,a.h-b.l}; }
Band operator*(const Band& a, const Geheel& n) {
    return n.teken() < 0 ? Band{a.h*n,a.l*n} : Band{a.l*n,a.h*n};
}
Band operator/(const Band& a, const Geheel& n) {
    if (n.teken() < 0) return -a/(-n);
    return {a.l.deel_vloer(n),-(-a.h).deel_vloer(n)};
}
Band terug(const Band& a, Bit p) {
    return {a.l.rechts_vloer(p),-(-a.h).rechts_vloer(p)};
}
Band product(const Band& a, const Band& b) {
    if (!vergelijk(a.l,a.h)) return b*a.l;
    if (!vergelijk(b.l,b.h)) return a*b.l;
    if (a.l.teken() >= 0) return {b.l.teken() < 0 ? a.h*b.l : a.l*b.l,
                                  b.h.teken() < 0 ? a.l*b.h : a.h*b.h};
    if (a.h.teken() <= 0) return -product(-a,b);
    if (b.l.teken() >= 0) return a*b.h;
    if (b.h.teken() <= 0) return a*b.l;
    auto x = a*b.l, y = a*b.h;
    return {vergelijk(x.l,y.l) < 0 ? x.l : y.l, vergelijk(x.h,y.h) > 0 ? x.h : y.h};
}
// Een te breed deelinterval kan nul bevatten, ook als de functie regulier is.
struct Verfijn {};
Band deel(const Band& a, const Band& b, Bit p) {
    if (b.h.teken() < 0) return deel(-a,-b,p);
    if (b.l.teken() <= 0) throw Verfijn{};
    return {a.l.schuif(p).deel_vloer(a.l.teken() < 0 ? b.l : b.h),
            -(-a.h.schuif(p)).deel_vloer(a.h.teken() < 0 ? b.h : b.l)};
}
Band wortelband(const Band& a, Bit p) {
    if (a.l.teken() < 0) throw Verfijn{};
    auto lo = a.l.schuif(p).wortel_vloer();
    auto hi = vergelijk(a.l,a.h) ? a.h.schuif(p).wortel_vloer() : lo;
    if (vergelijk(hi*hi,a.h.schuif(p))) hi += 1;
    return {lo,hi};
}
Grenzen gr(const Band& a, Bit p) { return {a.l,a.h,Geheel(1).schuif(p)}; }
Band band(const Grenzen& g, Bit p) {
    geldig(g);
    return Band{g.laag.schuif(p),g.hoog.schuif(p)}/g.noemer;
}

// 0 <= t/n <= 1/2. Op de ingesloten x geldt |atan'| <= 1.
Band klein(const Geheel& t, const Geheel& n, Bit p) {
    if (!t.teken()) return {};
    Geheel x = t.schuif(p).deel_vloer(n), x2 = x*x;
    Band macht = punt(x), som{0,1};
    bool plus = true;
    for (Geheel i = 1; vergelijk(macht.h,1) > 0; i += 2) {
        som = som + macht/(plus ? i : -i);
        plus = !plus;
        macht = terug(macht*x2,2*p);
    }
    // Alternerende reeks. De eerstvolgende macht begrenst de staart.
    if (plus) som.h += macht.h;
    else som.l -= macht.h;
    return som;
}

Band machin(Bit p) { return klein(1,5,p)*16 - klein(1,239,p)*4; }
Band pi(Bit p) {
    static const Band p96 = machin(96);
    static const Band p128 = machin(128);
    static const Band p192 = machin(192);
    return p == 96 ? p96 : p == 128 ? p128 : p == 192 ? p192 : machin(p);
}
Band hoek(const Geheel& t, const Geheel& n, Bit p) {
    if (t.teken() < 0) return -hoek(-t,n,p);
    if (vergelijk(t*2,n) <= 0) return klein(t,n,p);
    if (vergelijk(t,n*2) >= 0) return pi(p)/2 - klein(n,t,p);
    return pi(p)/4 + (vergelijk(t,n) > 0 ? klein(t-n,t+n,p) : -klein(n-t,n+t,p));
}

} // namespace

Grenzen operator+(const Grenzen& a, const Grenzen& b) {
    geldig(a);
    geldig(b);
    if (!vergelijk(a.noemer,b.noemer))
        return {a.laag+b.laag,a.hoog+b.hoog,a.noemer};
    auto d = ggd(a.noemer,b.noemer), x = b.noemer/d, y = a.noemer/d;
    return {a.laag*x+b.laag*y,a.hoog*x+b.hoog*y,a.noemer*x};
}
Grenzen operator-(const Grenzen& a, const Grenzen& b) {
    return a+Grenzen{-b.hoog,-b.laag,b.noemer};
}
Grenzen operator*(const Grenzen& a, const Geheel& k) {
    return k.teken() < 0 ? Grenzen{a.hoog*k,a.laag*k,a.noemer}
                          : Grenzen{a.laag*k,a.hoog*k,a.noemer};
}
Grenzen operator/(const Grenzen& a, const Geheel& k) {
    controle(k.teken() != 0);
    return k.teken() < 0 ? Grenzen{-a.hoog,-a.laag,-a.noemer*k}
                          : Grenzen{a.laag,a.hoog,a.noemer*k};
}
Grenzen grenzen(const Reeel& x, Bit p) {
    controle(p <= Bit((std::numeric_limits<int>::max)()));
    x.verfijn(int(p));
    const auto& l = x.laag();
    const auto& h = x.hoog();
    if (!vergelijk(l.n,h.n)) return {l.t,h.t,l.n};
    return {l.t*h.n,h.t*l.n,l.n*h.n};
}

Bewijs rond(const Berekening& bereken, const Geheel& eenheid, Bit maximum) {
    controle(eenheid.teken() > 0 && maximum >= 96);
    for (Bit p = 96; ; p = p > maximum/2 ? maximum : 2*p) {
        auto g = bereken(p);
        geldig(g);
        auto d = g.noemer*eenheid;
        double l = rond_af(g.laag,d), h = rond_af(g.hoog,d);
        if (l == h && std::signbit(l) == std::signbit(h)) {
            auto n = geheel_af(g.laag,d);
            if (!vergelijk(n,geheel_af(g.hoog,d))) return {std::move(g),p,l,std::move(n)};
        }
        if (p == maximum) throw std::runtime_error("inhoudsinterval beslist afronding nog niet");
    }
}

Grenzen kegel(Geheel a, Geheel b, Geheel h, Bit p) {
    controle(a.teken() >= 0 && b.teken() >= 0 && h.teken() >= 0);
    return gr(pi(p)*((a*a+a*b+b*b)*h),p)/3;
}
Grenzen cilinder(Geheel r, Geheel h, Bit p) { return kegel(r,r,h,p); }
Grenzen bolzone(Geheel r, Geheel z0, Geheel z1, Bit p) {
    controle(vergelijk(-r,z0) <= 0 && vergelijk(z0,z1) <= 0 && vergelijk(z1,r) <= 0);
    return gr(pi(p)*((z1-z0)*(3*r*r-z0*z0-z0*z1-z1*z1)),p)/3;
}
Grenzen bol(Geheel r, Bit p) { return bolzone(r,-r,r,p); }
Grenzen torus(Geheel R, Geheel r, Bit p) {
    // Ook bij een spiltorus geeft dit het volume van het gebied met F < 0.
    controle(R.teken() >= 0 && r.teken() >= 0);
    auto x = pi(p);
    return gr(product(x,x)*(2*R*r*r),2*p);
}

Elliptisch elliptisch(Geheel a, Geheel R, Bit p) {
    controle(a.teken() >= 0 && vergelijk(a,R) < 0);
    // Bij nagenoeg gelijke stralen moet de begingrens voor b strikt positief zijn.
    p = (std::max)({p,R.bits()+1,Bit(32)});
    const Geheel r2 = R*R, k2 = a*a;
    Band A = punt(Geheel(1).schuif(p));
    Band B = wortelband(punt((r2-k2).schuif(p))/r2,p);
    Band S = punt(k2.schuif(p))/(2*r2);
    // M ligt tussen B en A. S = k²/2 + som 2^n c_{n+1}², c_{n+1}=(A_n-B_n)/2.
    for (Bit n = 0; ; ++n) {
        auto d = A-B;
        if (d.l.teken() < 0) d.l = 0;
        if (vergelijk(d.l,1) <= 0 || n >= p) {
            // c_{n+2} <= c_{n+1}/2. De staart is hoogstens tweemaal de eerste term.
            S.h += terug(punt((d.h*d.h).schuif(n)),p+1).h;
            break;
        }
        S = S + terug(product(d,d)*Geheel(1).schuif(n),p+2);
        auto oud = A;
        A = (A+B)/2;
        B = wortelband(product(oud,B),0);
    }
    auto K = deel(pi(p),Band{B.l*2,A.h*2},p);
    auto E = product(K,punt(Geheel(1).schuif(p))-S);
    return {gr(K,p),gr(terug(E,p),p)};
}

Grenzen kruising(Geheel R, Geheel a, Bit p) {
    if (vergelijk(R,a) < 0) std::swap(R,a);
    controle(a.teken() >= 0);
    if (!a.teken()) return {};
    if (!vergelijk(R,a)) {
        auto n = 16*R*R*R;
        return {n,n,3};
    }
    auto [K,E] = elliptisch(a,R,p);
    return (E*(R*R+a*a)-K*(R*R-a*a))*(8*R)/3;
}

Grenzen wandgat(Geheel buiten, Geheel binnen, Geheel a, Bit p) {
    controle(vergelijk(buiten,binnen) >= 0 && binnen.teken() >= 0 && a.teken() >= 0);
    if (!vergelijk(buiten,binnen)) return {};
    return (kruising(buiten,a,p)-kruising(binnen,a,p))/2;
}

namespace {

Reeks nul(Bit p, Bit aantal) {
    return {p,std::vector<Band>(aantal)};
}
void zelfde(const Reeks& a, const Reeks& b) {
    controle(a.bits == b.bits && !a.c.empty() && a.c.size() == b.c.size());
}
bool niet_nul(const Band& x) { return x.l.teken() || x.h.teken(); }
Band convolutie(const Reeks& a, const Reeks& b, Bit k, Bit begin, Bit eind) {
    Band som;
    for (Bit j = begin; j < eind; ++j) {
        if (niet_nul(a.c[j]) && niet_nul(b.c[k-j]))
            som = som + product(a.c[j],b.c[k-j]);
    }
    return terug(som,a.bits);
}
// De laatste coëfficiënt vervalt bij afleiden. Daarom steeds één extra orde.
Reeks afgeleide(const Reeks& a) {
    auto b = nul(a.bits,a.c.size());
    for (Bit j = 1; j < b.c.size(); ++j)
        b.c[j-1] = a.c[j]*Geheel(std::int64_t(j));
    return b;
}

} // namespace

Reeks Reeks::constante(const Geheel& n) const {
    auto b = nul(bits,c.size());
    b.c.at(0) = punt(n.schuif(bits));
    return b;
}
Reeks Reeks::constante(const Grenzen& g) const {
    auto b = nul(bits,c.size());
    b.c.at(0) = band(g,bits);
    return b;
}

Reeks operator+(const Reeks& a, const Reeks& b) {
    zelfde(a,b);
    auto x = nul(a.bits,a.c.size());
    for (Bit k = 0; k < x.c.size(); ++k) x.c[k] = a.c[k]+b.c[k];
    return x;
}
Reeks operator-(const Reeks& a, const Reeks& b) {
    zelfde(a,b);
    auto x = nul(a.bits,a.c.size());
    for (Bit k = 0; k < x.c.size(); ++k) x.c[k] = a.c[k]-b.c[k];
    return x;
}
Reeks operator*(const Reeks& a, const Reeks& b) {
    zelfde(a,b);
    auto x = nul(a.bits,a.c.size());
    for (Bit k = 0; k < x.c.size(); ++k) x.c[k] = convolutie(a,b,k,0,k+1);
    if (&a == &b && x.c[0].l.teken() < 0) x.c[0].l = 0;
    return x;
}
Reeks operator/(const Reeks& a, const Reeks& b) {
    zelfde(a,b);
    auto x = nul(a.bits,a.c.size());
    for (Bit k = 0; k < x.c.size(); ++k)
        x.c[k] = deel(a.c[k]-convolutie(x,b,k,0,k),b.c[0],x.bits);
    return x;
}
Reeks operator+(Reeks a, const Geheel& b) {
    a.c.at(0) = a.c[0]+punt(b.schuif(a.bits));
    return a;
}
Reeks operator-(Reeks a, const Geheel& b) { return std::move(a)+(-b); }
Reeks operator*(Reeks a, const Geheel& b) {
    for (auto& x : a.c) x = x*b;
    return a;
}
Reeks operator/(Reeks a, const Geheel& b) {
    for (auto& x : a.c) x = x/b;
    return a;
}
Reeks operator/(const Geheel& a, const Reeks& b) { return b.constante(a)/b; }
Reeks operator-(Reeks a) {
    for (auto& x : a.c) x = -x;
    return a;
}

Reeks wortel(const Reeks& a) {
    auto x = nul(a.bits,a.c.size());
    x.c.at(0) = wortelband(a.c.at(0),a.bits);
    auto d = x.c[0]*2;
    for (Bit k = 1; k < x.c.size(); ++k)
        x.c[k] = deel(a.c[k]-convolutie(x,x,k,1,k),d,x.bits);
    return x;
}
Reeks atan(const Reeks& a) {
    auto x = nul(a.bits,a.c.size());
    auto een = Geheel(1).schuif(a.bits);
    const auto& t = a.c.at(0);
    x.c[0] = hoek(t.l,een,a.bits);
    if (vergelijk(t.l,t.h)) x.c[0].h = hoek(t.h,een,a.bits).h;
    if (x.c.size() > 1) {
        auto d = afgeleide(a)/(1+a*a);
        for (Bit k = 1; k < x.c.size(); ++k) x.c[k] = d.c[k-1]/Geheel(std::int64_t(k));
    }
    return x;
}

namespace {

// Integreer over [0,1]. Op [m-h,m+h] is de restcoëfficiënt f^(N)/N!
// ingesloten op het hele interval. Alleen de even machten dragen bij.
template<class F> Band integreer(const F& f, Bit doel, Bit p) {
    const Bit N = 2*((doel+7)/8);
    struct Deel { Geheel midden; Bit diepte; };
    std::vector<Deel> stapel{{Geheel(1).schuif(p-1),1}};
    Band som;
    while (!stapel.empty()) {
        auto [m,d] = std::move(stapel.back());
        stapel.pop_back();
        Geheel h = Geheel(1).schuif(p-d);
        auto t = nul(p,N+2);
        t.c[0] = {m-h,m+h};
        t.c[1] = punt(Geheel(1).schuif(p));
        try {
            auto bereik = f(t);
            zelfde(t,bereik);
            const auto& x = bereik.c[0];
            const auto& rest = bereik.c[N];
            const Bit schaal = (std::max)({p,x.l.bits(),x.h.bits()});
            // Stuur de stap op de rest. De rest zelf wordt altijd meegerekend.
            if ((std::max)(rest.l.bits(),rest.h.bits()) + doel <= schaal + d*N + 16) {
                t.c[0] = punt(m);
                auto midden = f(t);
                zelfde(t,midden);
                auto y = rest/Geheel(std::int64_t(N+1));
                for (Bit k = N; k > 0; k -= 2)
                    y = terug(y,2*d) + midden.c[k-2]/Geheel(std::int64_t(k-1));
                som = som + terug(y,d-1);
                continue;
            }
        } catch (const Verfijn&) {
            // Splits om een nul uit de noemer of een negatieve wortelgrens te halen.
        }
        if (d >= p) throw std::domain_error("singuliere trimrand of te kleine werkprecisie");
        auto half = h.rechts_vloer(1);
        stapel.push_back({m+half,d+1});
        stapel.push_back({m-half,d+1});
    }
    return som;
}

Geheel in(const Drie& a, const Drie& b) {
    return a[0]*b[0]+a[1]*b[1]+a[2]*b[2];
}
Drie kruis(const Drie& a, const Drie& b) {
    return {a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]};
}
Drie drie(Vector a) { return {a[0],a[1],a[2]}; }
Drie verschil_van(Vector a, Vector b) {
    return {Geheel(a[0])-b[0],Geheel(a[1])-b[1],Geheel(a[2])-b[2]};
}
bool nulvector(const Drie& a) { return !a[0].teken() && !a[1].teken() && !a[2].teken(); }

// sqrt(n/d), met exacte herkenning van rationale gevallen.
Grenzen verhouding(Geheel n, Geheel d, Bit p) {
    auto g = ggd(n,d);
    n = n/g;
    d = d/g;
    auto a = n.wortel_vloer(), b = d.wortel_vloer();
    if (!vergelijk(a*a,n) && !vergelijk(b*b,d)) return {a,a,b};
    return gr(wortelband(punt(n.schuif(2*p))/d,0),p);
}

} // namespace

Grenzen kruising(Geheel R, Geheel a, const Drie& as1, const Drie& as2,
                 const Drie& verschil, Bit p) {
    if (vergelijk(R,a) < 0) std::swap(R,a);
    controle(a.teken() >= 0);
    if (!a.teken()) return {};
    auto n = kruis(as1,as2);
    auto Q = in(n,n), u = in(verschil,n);
    if (!Q.teken()) {
        controle(!nulvector(as1) && !nulvector(as2));
        auto v = kruis(as1,verschil);
        if (vergelijk(in(v,v),(R+a)*(R+a)*in(as1,as1)) >= 0) return {};
        throw std::domain_error("oneindig volume, gebruik parallel met een begrensde lengte");
    }
    if (vergelijk(u*u,(R+a)*(R+a)*Q) >= 0) return {};
    const auto factor = verhouding(in(as1,as1)*in(as2,as2),Q,p);
    Grenzen V;
    if (!u.teken()) {
        V = kruising(R,a,p);
    } else {
        // De wortels in stijgende volgorde zijn -R, d-a, min(R,d+a), max(R,d+a).
        // x = d-a + breedte*sin²(θ). Beide wortels aan de uiteinden verdwijnen.
        p = (std::max)(p,Bit(32));
        Bit q = p+Q.bits()+R.bits()+8;
        auto d = verhouding(u*u,Q,q);
        int raak = vergelijk(u*u,(R-a)*(R-a)*Q);
        auto integraal = integreer([&](const Reeks& t) {
            auto D = t.constante(d);
            auto breedte = raak <= 0 ? t.constante(2*a) : R+a-D;
            auto g = D+(R-a);
            auto c = (1-t*t)/(1+t*t), s = 2*t/(1+t*t);
            auto links = wortel(g+breedte*(s*s));
            auto rechts = raak == 0 ? wortel(breedte)*c
                : wortel((raak > 0 ? D-(R-a) : (R-a)-D)+breedte*(c*c));
            auto z = breedte*s*c;
            return 16*(z*z)*links*rechts/(1+t*t);
        },p,q);
        V = gr(integraal,q);
    }
    auto x = product({V.laag,V.hoog},{factor.laag,factor.hoog});
    return {x.l,x.h,V.noemer*factor.noemer};
}

Grenzen kruising(const Drager& a, const Drager& b, Bit p) {
    controle(a.soort == Soort::cilinder && b.soort == Soort::cilinder);
    return kruising(a.r,b.r,drie(a.as),drie(b.as),verschil_van(a.p,b.p),p);
}

Grenzen parallel(const Drager& x, const Drager& y, Geheel lengte, Bit p) {
    controle(x.soort == Soort::cilinder && y.soort == Soort::cilinder && lengte.teken() >= 0);
    auto u = drie(x.as), v = drie(y.as);
    controle(!nulvector(u) && !nulvector(v) && nulvector(kruis(u,v)));
    auto n = kruis(u,verschil_van(y.p,x.p));
    Geheel A = in(n,n), B = in(u,u), R = x.r, a = y.r;
    // d² = A/B. Kies bij raken dezelfde uitkomst als voor lege of volle overlap.
    auto boven = (R+a)*(R+a)*B-A, onder = A-(R-a)*(R-a)*B;
    if (boven.teken() <= 0) return {};
    if (onder.teken() <= 0) return cilinder((std::min)(x.r,y.r),lengte,p);
    auto s = wortelband(punt((boven*onder).schuif(2*p)),0);
    auto alpha = [&](const Geheel& z) {
        if (!z.teken()) return pi(p)/2;
        auto d = absoluut(z).schuif(p);
        Band t{hoek(s.l,d,p).l,hoek(s.h,d,p).h};
        return z.teken() > 0 ? t : pi(p)-t;
    };
    auto t = B*(R*R-a*a);
    return gr((alpha(A+t)*(R*R)+alpha(A-t)*(a*a)-s/(2*B))*lengte,p);
}

Grenzen coaxiaal(const std::vector<Drager>& dragers, Vector oorsprong, Vector as,
                 const Reeel& t0, const Reeel& t1, Bit p) {
    auto u = drie(as);
    Geheel Q = in(u,u);
    controle(!dragers.empty() && Q.teken() && vergelijk(t0,t1) <= 0);
    struct Profiel { Poly q; Geheel n; }; // kwadraat van de straal = q(t)/n
    std::vector<Profiel> profielen;
    std::vector<Reeel> knopen{t0,t1};
    auto splits = [&](const Poly& q) {
        if (q.graad() <= 0) return;
        for (auto& t : isoleer(q))
            if (vergelijk(t0,t) < 0 && vergelijk(t,t1) < 0) knopen.push_back(std::move(t));
    };
    for (const auto& d : dragers) {
        controle(d.soort == Soort::bol || d.soort == Soort::cilinder || d.soort == Soort::kegel);
        auto v = verschil_van(d.p,oorsprong);
        controle(nulvector(kruis(u,v)) && nulvector(kruis(u,drie(d.as))));
        auto z = Poly::x()*Q-in(u,v);
        auto r2 = Geheel(d.r)*d.r;
        Profiel profiel{r2,1};
        if (d.soort == Soort::bol) profiel = {Q*r2-z*z,Q};
        if (d.soort == Soort::kegel) profiel = {z*z*d.tan2.t,Q*d.tan2.n};
        splits(profiel.q);
        for (const auto& b : profielen) splits(profiel.q*b.n-b.q*profiel.n);
        profielen.push_back(std::move(profiel));
    }
    std::sort(knopen.begin(),knopen.end(),[](const auto& a, const auto& b) {
        return vergelijk(a,b) < 0;
    });
    Band som;
    for (Bit j = 1; j < knopen.size(); ++j) {
        const auto& a = knopen[j-1];
        const auto& b = knopen[j];
        if (!vergelijk(a,b)) continue;
        while (vergelijk(a.hoog(),b.laag()) >= 0) { a.verfijn(); b.verfijn(); }
        auto t = (a.hoog()+b.laag())/2;
        const Profiel* k = &profielen.front();
        for (const auto& f : profielen)
            if (teken(f.q*k->n-k->q*f.n,t) < 0) k = &f;
        if (teken(k->q,t) <= 0) continue;
        auto integraal = [&](const Reeel& x) {
            auto z = band(grenzen(x,p),p);
            auto v = z*(2*k->q[2])+punt((3*k->q[1]).schuif(p));
            v = terug(product(v,z),p)+punt((6*k->q[0]).schuif(p));
            return terug(product(v,z),p)/(6*k->n);
        };
        som = som+integraal(b)-integraal(a);
    }
    auto factor = product(pi(p),wortelband(punt(Q.schuif(2*p)),0));
    return gr(product(som,factor),3*p);
}

Mantel mantel(const Drager& d, Vector basis, int helft) {
    Mantel m{Mantel::vlak};
    m.centrum = drie(d.p);
    if (d.soort != Soort::bol) m.as = drie(d.as);
    if (basis != Vector{}) m.basis = drie(basis);
    else if (nulvector(kruis(m.as,m.basis))) m.basis = {0,1,0};
    controle(!nulvector(kruis(m.as,m.basis)));
    switch (d.soort) {
    case Soort::vlak: m.peil = d.d; break;
    case Soort::cilinder: m.soort = Mantel::recht; m.R = m.r = d.r; break;
    case Soort::kegel:
        controle(helft == 1 || helft == -1);
        m.soort = Mantel::kegel;
        m.r = d.tan2.t*helft;
        m.h = d.tan2.n;
        break;
    case Soort::bol:
    case Soort::torus: m.soort = Mantel::rond; m.R = d.R; m.r = d.r; break;
    }
    return m;
}

namespace {

struct Stelsel {
    Grenzen x,y,z,helling;
};

Stelsel stelsel(const Mantel& m, Bit p) {
    auto v = kruis(m.as,m.basis), u = kruis(v,m.as);
    auto projectie = [&](const Drie& richting, Geheel peil = 0) {
        auto d = in(richting,richting), n = in(m.centrum,richting)+peil;
        controle(d.teken() > 0);
        return verhouding(n*n,d,p)*n.teken();
    };
    Stelsel s{projectie(u),projectie(v),projectie(m.as,m.peil),{}};
    if (m.soort == Mantel::kegel) {
        controle(m.h.teken() > 0 && m.r.teken());
        s.helling = verhouding(absoluut(m.r),m.h,p)*m.r.teken();
    } else if (m.soort == Mantel::recht) {
        controle(m.h.teken() > 0 && m.R.teken() >= 0 && m.r.teken() >= 0);
    } else if (m.soort == Mantel::rond) {
        controle(m.R.teken() >= 0 && m.r.teken() > 0);
    }
    return s;
}

Reeks sinus(const Reeks& t) { return 2*t/(1+t*t); }
Reeks cosinus(const Reeks& t) { return (1-t*t)/(1+t*t); }

// Primitieve van X·(X_θ × X_v)/3 naar v.
// A = 1 en B = C·e(θ), of hun integralen over het gevraagde hoekinterval.
Reeks primitieve(const Mantel& m, const Stelsel& st, const Reeks& A, const Reeks& B,
                 const Reeks& v) {
    auto W = v.constante(st.z);
    if (m.soort == Mantel::vlak) return W*A*v/3;
    if (m.soort == Mantel::kegel) {
        auto k = v.constante(st.helling);
        return (B*k-A*W*absoluut(m.r)/m.h)*(v*v)/6;
    }
    const auto& R = m.R;
    const auto& r = m.r;
    if (m.soort == Mantel::recht) {
        const auto& h = m.h;
        auto l = r-R;
        return (A*(R*h-W*l)+B*h)*(v*(2*R*h)+(v*v)*l)/(6*h*h);
    }
    auto s = sinus(v), c = cosinus(v);
    if (m.achter) { s = -s; c = -c; }
    auto phi = 2*atan(v), T = A*R+B;
    return (A*(r*R)*phi+(A*(r*r)+T*R)*s+T*r*(phi+s*c)/2
            + W*A*((s*s)*r/2-c*R))*r/3;
}

Grenzen strook(const Mantel& m, const Stelsel& st, const Reeks& A, const Reeks& B,
               const Grenzen& v0, const Grenzen& v1) {
    if (zelfde_getal(v0,v1)) return {};
    auto x = primitieve(m,st,A,B,A.constante(v1))-primitieve(m,st,A,B,A.constante(v0));
    return gr(x.c[0],x.bits);
}

} // namespace

Grenzen flux(const Mantel& m, const std::vector<Rand>& randen, Bit p) {
    p = (std::max)(p,Bit(32));
    const Bit q = p+32;
    auto st = stelsel(m,q);
    Band som;
    for (const auto& rand : randen) {
        som = som + integreer([&](const Reeks& t) {
            auto [u,v] = rand(t);
            zelfde(t,u);
            zelfde(t,v);
            auto du = afgeleide(u);
            if (std::none_of(du.c.begin(),du.c.end(),niet_nul)) return du;
            auto B = t.constante(0);
            if (m.soort != Mantel::vlak) {
                B = t.constante(st.x)*cosinus(u)+t.constante(st.y)*sinus(u);
                du = 2*du/(1+u*u);
            }
            return -primitieve(m,st,t.constante(1),B,v)*du;
        },p,q);
    }
    return gr(som,q);
}

Grenzen vak(const Mantel& m, const Grenzen& u0, const Grenzen& u1,
            const Grenzen& v0, const Grenzen& v1, Bit p) {
    auto st = stelsel(m,p);
    if (zelfde_getal(u0,u1)) return {};
    auto t = nul(p,1), a = t.constante(u0), b = t.constante(u1);
    if (m.soort == Mantel::vlak) return strook(m,st,b-a,t,v0,v1);
    auto A = 2*(atan(b)-atan(a));
    auto B = t.constante(st.x)*(sinus(b)-sinus(a))-t.constante(st.y)*(cosinus(b)-cosinus(a));
    return strook(m,st,A,B,v0,v1);
}

Grenzen omloop(const Mantel& m, const Grenzen& v0, const Grenzen& v1, Bit p) {
    controle(m.soort != Mantel::vlak);
    auto t = nul(p,1);
    return strook(m,stelsel(m,p),t.constante(gr(pi(p)*2,p)),t,v0,v1);
}

} // namespace algebra::inhoud
