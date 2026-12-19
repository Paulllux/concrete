// Herkenning en maten van basis en paal voor de rolbolovergang.
#include "rol9.h"
#include "randintegraal.h"

namespace wkern::bew {
namespace {

namespace ri=vrij::rand;
using ri::S;
R kw(const R& x) { return x*x; }

// Alleen de z-uitersten van de aanduiding zijn afgeronde wortels.
// Toets de analytische omhullende van de oorspronkelijke snijrand.
bool gekozen(const Op& o,P p,P q) {
    R marge2=dot(q-p,q-p)/kw(1000000000);
    int aantal=0;
    for (const auto& paar:o.randen) {
        bool past=true;
        for (int j=0;j<3;++j) {
            R a=std::min(paar[0][j],paar[1][j]);
            R b=std::max(paar[0][j],paar[1][j]);
            if (j<2 ? a!=p[j] || b!=q[j] : kw(a-p[j])>marge2 || kw(b-q[j])>marge2) past=false;
        }
        if (past) ++aantal;
    }
    return aantal==1;
}

bool tee(const Ops& ops,Rol& g) {
    const auto& x=ops[0];
    const auto& y=ops[1];
    if (x.as!=0 || y.soort!="plus" || y.vorm!="cyl" || y.as!=2 ||
        ops.back().randen.size()!=1) return false;
    g.bol=false;
    g.c=x.hoek; g.straal=x.straal;
    g.links=x.hoek[0]; g.rechts=g.links+x.lengte;
    g.a=g.b=y.hoek[0]; g.y=y.hoek[1]; g.s=y.straal; g.top=y.hoek[2]+y.lengte;
    const R d=g.s+g.r;
    if (g.y!=g.c[1] || g.a-d<=g.links || g.b+d>=g.rechts ||
        g.s>=g.straal || 2*kw(d)>=kw(g.straal+g.r)) return false;
    R h=wortel(kw(g.straal)-kw(g.s));
    if (kw(y.hoek[2]-g.c[2])>=kw(h)) return false;
    return gekozen(ops.back(),{g.a-g.s,g.y-g.s,g.c[2]+h},{g.b+g.s,g.y+g.s,g.c[2]+g.straal});
}

S schijf(const R& x) {
    const auto& b=x.i.c.front();
    return ri::van({b.l,b.h,Z(1).schuif(x.i.bits)});
}
R interval(S s) { return R(R(0).i.constante(ri::bereik(s))); }
struct Maten {
    S inhoud,opp;
    double norm() const { return std::max(inhoud.norm(),opp.norm()); }
    Maten ruim(double d) const { return {inhoud.ruim(d),opp.ruim(d)}; }
    Maten operator+(Maten t) const { return {inhoud+t.inhoud,opp+t.opp}; }
    Maten operator*(S s) const { return {inhoud*s,opp*s}; }
};

// De projectie van het raakspoor op de basis begrenst het te verwijderen
// kapje. Green levert beide integralen direct op die rand. Op de bol
// heeft een radiale functie f de primitieve ∫₀^ρ u f(u) du / ρ² bij
// (x dy − y dx). Op de x-cilinder volstaat x f(y) bij dy.
void raakspoor(const Rol& g,Model& m) {
    const S r=schijf(g.straal),s=schijf(g.s),d=schijf(g.s+g.r),D=schijf(g.straal+g.r);
    const S z=schijf(g.c[2]),top=schijf(g.top),k=r/D;
    const S a=schijf(g.bol?g.a-g.c[0]:R(0)),b=schijf(g.bol?g.b-g.c[0]:R(0));
    const R oppervlak=kw(g.b-g.a+2*(g.s+g.r));
    const R volume=oppervlak*g.straal;
    const S fs=1/schijf(oppervlak),fv=1/schijf(volume);
    auto meet=[&](S x,S y,S dx,S dy,S ds) {
        S h=ri::wortel(D*D-y*y-(g.bol?x*x:S(0)));
        S w=k*h,flux,huid;
        if (g.bol) {
            S kruis=k*k*(x*dy-y*dx);
            flux=kruis*(z/2+(r*r+r*w+w*w)/(3*(r+w)));
            huid=kruis*r/(r+w);
        } else {
            flux=x*k*dy*(z+w);
            huid=x*k*dy*r/w;
        }
        // De verticale paalwand tussen de raaklijn en de vlakke top
        // levert oppervlakte maar geen bijdrage aan de verticale flux.
        return Maten{-flux*fv,((top-z-h)*ds-huid)*fs};
    };
    Maten som;
    for (int zin:{1,-1}) {
        // t = tan(hoek/2) op het rechter bovenkwadrant. Links is de
        // richting gespiegeld en loopt de parameter van 1 naar 0.
        auto boog=[&](S t) {
            S k0=1/(1+t*t),u=zin*(1-t*t)*k0,v=2*t*k0;
            return meet((zin>0?b:a)+d*u,d*v,-d*v,d*u,s)*(2*k0);
        };
        som=som+ri::integraal(boog,true);
    }
    if (g.bol) {
        auto lijn=[&](S t){return meet(b+(a-b)*t,d,a-b,0,b-a);};
        som=som+ri::integraal(lijn,true);
    }
    m.inhoud=m.inhoud+2*volume*interval(som.inhoud);
    m.opp=m.opp+2*oppervlak*interval(som.opp);
}
}

bool rolbasis9(const Ops& ops,Model& m,Rol& g) {
    if (ops.size()!=3 || ops[0].vorm!="cyl" ||
        ops.back().soort!="afrond" || !ops.back().verloop.empty()) return false;
    for (auto& o:ops) if (o.draai) return false;
    g.r=ops.back().d;
    if (!tee(ops,g)) return false;
    if (g.top<=g.c[2]+g.straal+g.r) return false;
    // De kleinste norm van een convex mengsel van beide normalen
    // is ten minste sqrt((1-u)/2), u begrenst hun negatieve inproduct.
    // Zo raakt geen tweede rolbol hetzelfde punt van de strook.
    const R u=g.bol?(g.b-g.c[0]+g.s+g.r)/(g.straal+g.r):R(0);
    if (2*kw(g.r)>=(1-u)*kw(std::min(g.straal,g.s)+g.r)) return false;
    if (g.bol) {
        R t=wortel(kw(g.straal)-kw(g.buiten)),h=g.straal-t;
        R hoogte=g.c[2]+t-g.voet;
        m.inhoud=pi()*(kw(g.buiten)*hoogte+kw(h)*(g.straal-h/3));
        m.opp=pi()*(kw(g.buiten)+2*g.buiten*hoogte+2*g.straal*h);
    } else {
        m.inhoud=pi()*kw(g.straal)*(g.rechts-g.links);
        m.opp=2*pi()*g.straal*(g.straal+g.rechts-g.links);
    }
    R deksel=2*(g.b-g.a)*g.s+pi()*kw(g.s);
    m.inhoud=m.inhoud+g.top*deksel;
    m.opp=m.opp+deksel;
    raakspoor(g,m);
    return true;
}
}
