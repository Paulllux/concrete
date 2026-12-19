// Exacte klassering van een ringtorus tegenover een vlak, bol, cilinder, kegel of torus.
#include "torus.h"
#include "filter.h"
#include <algorithm>
#include <cmath>
#include <type_traits>

namespace omwenteling {
namespace {
using algebra::Poly;
using algebra::filter::Interval;
using T = Type;

template<class G> using V = std::array<G,3>;
template<class G> G kw(const G& x) { return x*x; }
template<class G> V<G> vector_van(Vector a) { return {G(a[0]),G(a[1]),G(a[2])}; }
template<class G> V<G> maal(const V<G>& a,const G& b) { return {a[0]*b,a[1]*b,a[2]*b}; }
template<class G> V<G> min(const V<G>& a,const V<G>& b) {
    return {a[0]-b[0],a[1]-b[1],a[2]-b[2]};
}
template<class G> G dot(const V<G>& a,const V<G>& b) {
    return a[0]*b[0]+a[1]*b[1]+a[2]*b[2];
}
template<class G> V<G> kruis(const V<G>& a,const V<G>& b) {
    return {a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]};
}
template<class G> G norm(const V<G>& a) { return dot(a,a); }

// De tekens betreffen het minimum en maximum van afstand² - drempel².
struct Bereik { int laag, hoog, raak; };

// Enkel bij discriminant nul. Bij een oneven multipliciteit komen beide
// tekens voor. Elke meervoudige reële wortel is een stationair contact.
Bereik meervoudig(const Poly& p, int midden) {
    int raak = 0;
    bool wissel = false;
    for (const auto& x : algebra::isoleer(p)) {
        int orde = 1;
        auto d = afgeleide(p);
        while (!teken(d,x)) {
            ++orde;
            d = afgeleide(d);
        }
        wissel |= (orde % 2 != 0);
        raak += (orde > 1);
    }
    if (wissel) return {-1,1,raak};
    if (!raak) return {midden,midden,0};
    return midden < 0 ? Bereik{-1,0,raak} : Bereik{0,1,raak};
}

template<class G> struct Toets {
    const V<G> c,n;
    const G N,D,R,r;
    bool beslist = true;

    explicit Toets(const Torus& a)
      : c(vector_van<G>(a.p)), n(vector_van<G>(a.as)), N(norm(n)),
        D(G(a.R.n)*G(a.r.n)), R(G(a.R.t)*G(a.r.n)), r(G(a.r.t)*G(a.R.n)) {}

    int teken_van(const G& x) {
        int s = x.teken();
        if constexpr (std::is_same_v<G,Interval>) {
            // Nul in een ingesloten interval is nooit een bewijs voor gelijkheid.
            if (!s || !std::isfinite(x.l) || !std::isfinite(x.h)) beslist = false;
        }
        return s;
    }
    // a+b√m, m strikt positief.
    int som(const G& a,const G& b,const G& m) {
        int i = teken_van(a), j = teken_van(b);
        if (!i || !j || i==j) return i ? i : j;
        return i*teken_van(kw(a)-kw(b)*m);
    }

    T vlak(const Drager& b) {
        auto u = vector_van<G>(b.as);
        G B = norm(u), K = norm(kruis(n,u));
        G X = N*kw(D*(G(b.d)-dot(u,c))), Y = kw(R)*K, Z = kw(r)*N*B;
        if (!teken_van(K)) {
            int s = teken_van(X-Z);
            return s > 0 ? T::leeg : s < 0 ? T::twee_cirkels : T::raakcirkel;
        }
        G J = X-Y-Z;
        int p = teken_van(kw(J)-G(4)*Y*Z);
        if (p < 0) return T::een_lus;
        if (teken_van(J) > 0) return p ? T::leeg : T::raakpunt;
        if (!teken_van(X)) {
            if (!p) return T::villarceau;
            if (!teken_van(dot(n,u))) return T::twee_cirkels;
        }
        return p ? T::twee_lussen : T::knoop;
    }

    T bol(const V<G>& v,const G& s) {
        G K = norm(kruis(n,v));
        G A = N*(norm(v)+kw(R));
        G U = A-N*kw(s+r), L = A-N*kw(s-r);
        if (!teken_van(K)) {
            int i = teken_van(U), j = teken_van(L);
            if (i > 0 || j < 0) return T::leeg;
            return !i || !j ? T::raakcirkel : T::twee_cirkels;
        }
        G B = G(2)*R;
        int i = som(U,G(0)-B,N*K), j = som(L,G(0)-B,N*K), k = teken_van(s-r);
        if (i > 0 || (k < 0 && j < 0)) return T::leeg;
        if (!i || (k < 0 && !j)) return T::raakpunt;
        if (!k && !j) return T::raakcirkel;
        if (k > 0) {
            int m = som(L,B,N*K);
            if (m <= 0) return m ? T::leeg : T::raakpunt;
        }
        // De twee zadelwaarden zijn de verste afstand op de nabije
        // meridiaan en de kortste afstand op de verre meridiaan.
        int a = k > 0 ? j : 1, b = som(U,B,N*K);
        if (!a && !b) return T::villarceau;
        if (!a || !b) return T::knoop;
        // Het bolcentrum ligt op beide raaklijnen aan de kerncirkel.
        if (k>0 && !teken_van(norm(v)+kw(r)-kw(R)-kw(s)) && !teken_van(dot(n,v)))
            return T::twee_cirkels;
        return a==b ? T::een_lus : T::twee_lussen;
    }

    T parallel(const V<G>& v,const G& s) {
        G K = norm(kruis(n,v)), u = R-r, w = R+r;
        if (!teken_van(K)) {
            int i = teken_van(s-u), j = teken_van(s-w);
            if (i < 0 || j > 0) return T::leeg;
            return !i || !j ? T::raakcirkel : T::twee_cirkels;
        }
        // Straalbereik van de geprojecteerde cilindercirkel [|d-s|,d+s].
        auto klein = [&](const G& h) {
            int i = teken_van(K-N*kw(s+h));
            if (i>=0) return i;
            return teken_van(s-h)>0 ? -teken_van(K-N*kw(s-h)) : -1;
        };
        auto groot = [&](const G& h) {
            return teken_van(s-h)>0 ? 1 : teken_van(K-N*kw(s-h));
        };
        int i = klein(w), j = groot(u);
        if (i>0 || j<0) return T::leeg;
        if (!i || !j) return T::raakpunt;
        int a = klein(u), b = groot(w);
        if (!a && !b) return T::twee_knopen;
        if (!a || !b) return T::knoop;
        return a==b ? T::een_lus : T::twee_lussen;
    }

    Bereik bereik(const G& K,const G& L,const G& M,const G& U) {
        // N K x² + K y² = R², afstandsvergelijking U+Lx-K²x²+My = 0.
        G S = kw(K);
        if (!teken_van(M)) {
            G f = (N*U-K*kw(R))*K, g = L*R;
            int i = som(f,g,N*K), j = som(f,G(0)-g,N*K);
            int h = (std::max)(i,j), raak = (!i)+(!j);
            if (teken_van(N*K*kw(L)-G(4)*kw(S)*kw(R)) < 0) {
                h = teken_van(G(4)*S*U+kw(L));
                if (!h) raak += 2;
            }
            return {(std::min)(i,j),h,raak};
        }
        // Eliminatie van y. Reële nulpunten heffen eenduidig op.
        G a = K*kw(S), b = G(-2)*K*S*L, c2 = K*(kw(L)-G(2)*S*U+N*kw(M)),
          d = G(2)*K*L*U, e = K*kw(U)-kw(M)*kw(R);
        G I = G(12)*a*e-G(3)*b*d+kw(c2);
        G J = G(72)*a*c2*e+G(9)*b*c2*d-G(27)*a*kw(d)-G(27)*kw(b)*e-G(2)*kw(c2)*c2;
        int disc = teken_van(G(4)*kw(I)*I-kw(J));
        if (!disc) {
            if constexpr (std::is_same_v<G,Geheel>)
                return meervoudig(Poly(std::vector<Geheel>{e,d,c2,b,a}),U.teken());
            return {0,0,0};
        }
        if (disc < 0) return {-1,1,0};
        // Positieve discriminant. Vier reële wortels precies wanneer
        // de gereduceerde kwartiek z⁴+pz²+qz+t voldoet aan p<0, 4t<p².
        if (teken_van(G(8)*a*c2-G(3)*kw(b)) < 0 &&
            teken_van(G(64)*kw(a)*a*e-G(16)*kw(a)*kw(c2)+G(16)*a*kw(b)*c2
                    -G(16)*kw(a)*b*d-G(3)*kw(kw(b))) < 0)
            return {-1,1,0};
        int i = teken_van(U);
        return {i,i,0};
    }

    T cilinder(const V<G>& v,const V<G>& b,const G& s) {
        V<G> w = kruis(n,b);
        G K = norm(w);
        if (!teken_van(K)) return parallel(v,s);
        G B = norm(b), j = dot(v,b);
        V<G> u = min(maal(b,N),maal(n,dot(n,b)));
        G L = G(2)*(B*dot(v,u)-j*K), M = G(2)*B*dot(v,w);
        auto grens = [&](const G& d) {
            return bereik(K,L,M,B*(norm(v)+kw(R)-kw(d))-kw(j));
        };
        auto buiten = grens(s+r);
        if (buiten.laag>0) return T::leeg;
        if (!buiten.laag) return buiten.raak==1 ? T::raakpunt : T::raakpunten;
        auto binnen = grens(s-r);
        if (teken_van(s-r)>0) {
            if (binnen.hoog<0) return T::leeg;
            if (!binnen.hoog) return binnen.raak==1 ? T::raakpunt : T::raakpunten;
        }
        return buiten.raak || binnen.raak ? T::raakgeval : T::algemeen;
    }

    T tweede(const Torus& b) {
        V<G> v = min(c,vector_van<G>(b.p));
        if (teken_van(norm(kruis(n,vector_van<G>(b.as)))) || teken_van(norm(kruis(n,v))))
            return T::niet_ondersteund;
        G E = G(b.R.n)*G(b.r.n), U = G(b.R.t)*G(b.r.n), s = G(b.r.t)*G(b.R.n);
        G A = kw(D*E)*norm(v)+kw(R*E-U*D);
        int i = teken_van(A-kw(r*E+s*D)), j = teken_van(A-kw(r*E-s*D));
        if (i>0 || j<0) return T::leeg;
        if (!j && !teken_van(A)) return T::samen;
        return !i || !j ? T::raakcirkel : T::twee_cirkels;
    }

    T kegel(const Kegel& b) {
        auto u = vector_van<G>(b.as), v = maal(min(vector_van<G>(b.p),c),D);
        if (teken_van(norm(kruis(n,u))) || teken_van(norm(kruis(n,v))))
            return T::niet_ondersteund;
        G A = D*G(b.onder)-R, C = D*G(b.boven)-R, H = D*G(b.hoogte);
        G W = C-A, B = norm(u), z = dot(v,u);
        int f0 = teken_van(kw(A)+norm(v)-kw(r));
        // z/√B is de getekende asafstand van beginpunt tot toruscentrum.
        int f1 = som(B*(kw(C)+norm(v)+kw(H)-kw(r)),G(2)*H*z,B);
        int g0 = som(B*A*W,H*z,B), g1 = som(B*(C*W+kw(H)),H*z,B);
        if (g0>=0 || g1<=0) {
            if (f0*f1>0) return T::leeg;
            return (!f0 && !g0) || (!f1 && !g1) ? T::raakcirkel : T::cirkel;
        }
        int disc = som(B*((kw(H)+kw(W))*kw(r)-kw(A*H))-kw(W*z),G(2)*A*H*W*z,B);
        if (disc<=0) return disc ? T::leeg : T::raakcirkel;
        int aantal = (f0>=0)+(f1>=0);
        return aantal==2 ? T::twee_cirkels : aantal ? T::cirkel : T::leeg;
    }

    T bepaal(const Partner& partner) {
        if (auto t = std::get_if<Torus>(&partner)) return tweede(*t);
        if (auto k = std::get_if<Kegel>(&partner)) return kegel(*k);
        const auto& d = std::get<Drager>(partner);
        if (d.soort==algebra::Soort::vlak) return vlak(d);
        V<G> v = maal(min(c,vector_van<G>(d.p)),D);
        if (d.soort==algebra::Soort::bol) return bol(v,D*G(d.r));
        if (d.soort==algebra::Soort::cilinder) return cilinder(v,vector_van<G>(d.as),D*G(d.r));
        return T::niet_ondersteund;
    }
};

void controle(const Torus& a) {
    if (a.as==Vector{} || a.r.teken()<=0 || vergelijk(a.R,a.r)<=0)
        throw std::invalid_argument("ringtorus vereist as en R > r > 0");
}
} // namespace

Klasse klasse(const Torus& a,const Partner& b) {
    if (auto d=std::get_if<Drager>(&b); d && d->soort==algebra::Soort::torus)
        return klasse(a,Torus{d->p,d->as,d->R,d->r});
    controle(a);
    if (auto t = std::get_if<Torus>(&b)) controle(*t);
    if (auto k = std::get_if<Kegel>(&b)) {
        if (k->as==Vector{} || k->hoogte<=0 || k->onder<0 || k->boven<0 || (!k->onder && !k->boven))
            throw std::invalid_argument("ongeldige kegel");
    }
    Toets<Interval> poging(a);
    auto uitkomst = poging.bepaal(b);
    if (poging.beslist) return {uitkomst,true};
    return {Toets<Geheel>(a).bepaal(b),false};
}

const char* naam(Type type) {
    switch (type) {
    case T::onbekend: return "onbekend";
    case T::niet_ondersteund: return "niet_ondersteund";
    case T::leeg: return "leeg";
    case T::samen: return "samen";
    case T::raakpunt: return "raakpunt";
    case T::raakpunten: return "raakpunten";
    case T::raakgeval: return "raakgeval";
    case T::raakcirkel: return "raakcirkel";
    case T::cirkel: return "cirkel";
    case T::twee_cirkels: return "twee_cirkels";
    case T::villarceau: return "villarceau";
    case T::knoop: return "knoop";
    case T::twee_knopen: return "twee_knopen";
    case T::een_lus: return "een_lus";
    case T::twee_lussen: return "twee_lussen";
    case T::algemeen: return "algemeen";
    }
    throw std::invalid_argument("onbekend snijtype");
}
} // namespace omwenteling
