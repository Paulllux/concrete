// Flux en productintegralen langs de snijbogen van twee cilinders, met bewezen grenzen.
#include "boogflux.h"
#include "paarinhoud.h"

#include <algorithm>
#include <stdexcept>

namespace wkern::vrij {
namespace {

using Z = algebra::Geheel;
using V = algebra::inhoud::Drie;
using G = algebra::inhoud::Grenzen;
using I = algebra::inhoud::Reeks;

V geheel(const algebra::Vector& a) { return {a[0],a[1],a[2]}; }
Z in(const V& a,const V& b) { return a[0]*b[0]+a[1]*b[1]+a[2]*b[2]; }
Z klein(const Z& a,const Z& b) { return vergelijk(a,b)<0 ? a:b; }
Z groot(const Z& a,const Z& b) { return vergelijk(a,b)>0 ? a:b; }
I minimum(I a,const I& b) {
    a.c[0].l=klein(a.c[0].l,b.c[0].l);
    a.c[0].h=klein(a.c[0].h,b.c[0].h);
    return a;
}
I maximum(I a,const I& b) {
    a.c[0].l=groot(a.c[0].l,b.c[0].l);
    a.c[0].h=groot(a.c[0].h,b.c[0].h);
    return a;
}
I positief(I a) {
    if (a.c[0].h.teken()<0) throw std::invalid_argument("boog buiten cilinder");
    if (a.c[0].l.teken()<0) a.c[0].l=0;
    return a;
}

// Integraal van sqrt(u(u+p)) voor u van 0 tot 1. Gebruik achtereenvolgens
// atanh(1/z) = 2 atanh(1/(z+sqrt(z²-1))) en de positieve machtreeks.
I eerste_moment(const I& p,const I& w) {
    if (p.c[0].l.teken()<=0) {
        // u <= sqrt(u(u+p)) <= u+p/2, ook bij een dubbel nulpunt.
        auto x=p.constante(1)/2;
        x.c[0].h+=(p.c[0].h+1).rechts_vloer(1);
        return x;
    }
    auto z=w+wortel(p);
    Z factor=2;
    while (vergelijk(z.c[0].l,Z(3).schuif(p.bits))<0) {
        z=z+wortel(positief(z*z-1));
        factor=factor*2;
    }
    auto term=1/z, q=term*term, som=term;
    for (Z j=3; ; j+=2) {
        term=term*q;
        if (vergelijk(term.c[0].h,2)<=0) {
            som.c[0].h+=2*term.c[0].h;
            break;
        }
        som=som+term/j;
    }
    return ((2+p)*w-p*p*factor*som)/4;
}

// Tussen een nulpunt van de kwartiek en een punt in de nabije halve
// overlap. Meet t in de richting van het inwendige. De integraal is
//   ∫_0^T sqrt(t(t+A)(B-t)(C-t)) dt, 0 <= A, 0 < T <= B/2 <= C/2.
// Na t=T u blijft g²=F=(1-Tu/B)(1-Tu/C), met extra factor (1+Tu/A)
// als A voldoende groot is. De overige wortel integreren we per monoom.
I staart(I T,I A,I B,I C,const Z& Rr,std::size_t bits) {
    T=positief(T); A=positief(A);
    auto ruw=[&]() {
        auto bovengrens=T*Rr;
        bovengrens.c[0].l=0;
        return bovengrens;
    };
    if (T.c[0].l.teken()<=0 || B.c[0].l.teken()<=0) return ruw();
    auto h=T/B,k=T/C;
    const auto een=Z(1).schuif(T.bits);
    const bool ver=vergelijk(A.c[0].l,2*T.c[0].h)>=0;
    const auto l=ver ? T/A : T.constante(0);
    const auto rho=groot(groot(h.c[0].h,k.c[0].h),l.c[0].h);
    // De absolute som van de binomiaalcoëfficiënten van sqrt(1-u)
    // is 2. Voor drie factoren is de staart vanaf N dus <= 8 rho^N.
    // De momenten zijn kleiner dan 2, en (9/16)^5 < 1/16.
    if (vergelijk(rho*16,9*een)>0) return ruw();
    auto n=5*((bits+7)/4);
    if (vergelijk(2*rho,een)<=0) {
        auto winst=(std::max)(std::size_t(1),T.bits-rho.bits());
        n=(bits+3+winst)/winst;
    }
    const std::array<I,3> f{l-h-k,h*k-l*(h+k),h*k*l};
    auto p=ver ? T.constante(0):A/T;
    if (vergelijk(p.c[0].h,3*een)>0) return ruw();
    auto w=wortel(1+p);
    auto moment=ver ? T.constante(2)/3:eerste_moment(p,w);
    auto eind=w*(1+p);
    auto som=moment;
    std::array<I,3> g{T.constante(1),T.constante(0),T.constante(0)};
    for (std::size_t j=1;j<n;++j) {
        // 2 F g' = F' g. Drie voorgaande coëfficiënten volstaan.
        Z m=2*std::int64_t(j);
        I c=g[(j-1)%3]*f[0]*(3-m);
        if (j>=2) c=c+g[(j-2)%3]*f[1]*(6-m);
        if (ver && j>=3) c=c+g[(j-3)%3]*f[2]*(9-m);
        g[j%3]=c/m;
        // Integreer d[u^(j-1) (u(u+p))^(3/2)] voor opeenvolgende momenten.
        if (ver) moment=T.constante(2)/(m+3);
        else moment=(2*eind-p*moment*(m+1))/(m+4);
        som=som+g[j%3]*moment;
    }
    auto fout=Z(1).schuif(T.bits-bits);
    som.c[0].l-=fout;
    som.c[0].h+=fout;
    return T*wortel(B*C)*(ver ? wortel(A*T):T)*som;
}

struct Primitieve { I gemengd, enkel; bool rechts; };

// Teken van x-k-d met d=D/sqrt(L). Kwadrateren mag pas zodra de
// twee termen hetzelfde teken hebben. De Reeel blijft ongewijzigd.
int verschil(const algebra::Reeel& x,const Z& k,const Z& D,const Z& L) {
    auto t=algebra::Poly::x()-k;
    int s=teken(t,x);
    if (!s) return -D.teken();
    if (s!=D.teken()) return s;
    return s*teken(t*t*L-D*D,x);
}

} // namespace

G productintegraal(const algebra::Drager& a,const algebra::Drager& b,
                   const algebra::Reeel& x0,const algebra::Reeel& x1,
                   int nul0,int nul1,std::size_t bits) {
    if (a.soort!=algebra::Soort::cilinder || b.soort!=algebra::Soort::cilinder)
        throw std::invalid_argument("twee cilinders verwacht");
    const auto u=geheel(a.as),v=geheel(b.as);
    const V w{u[1]*v[2]-u[2]*v[1],u[2]*v[0]-u[0]*v[2],u[0]*v[1]-u[1]*v[0]};
    const auto L=in(w,w),D=in(w,geheel(b.p))-in(w,geheel(a.p));
    if (!L.teken()) throw std::invalid_argument("productintegraal bij evenwijdige assen");
    const Z R=a.r,r=b.r;
    const int volg=algebra::vergelijk(x0,x1);
    if (volg>0) throw std::invalid_argument("omgekeerde grenzen productintegraal");
    if (!volg) return {};
    auto controleer=[&](const algebra::Reeel& x,int masker) {
        int la=algebra::vergelijk(x,algebra::Reeel(-a.r));
        int ha=algebra::vergelijk(x,algebra::Reeel(a.r));
        int lb=verschil(x,-r,D,L), hb=verschil(x,r,D,L);
        if (la<0 || ha>0 || lb<0 || hb>0)
            throw std::invalid_argument("productintegraal buiten de projectie");
        const int exact=int(!lb || !hb)+2*int(!la || !ha);
        if (masker && masker!=exact) throw std::invalid_argument("verkeerd eindmasker productintegraal");
        return exact;
    };
    nul0=controleer(x0,nul0);
    nul1=controleer(x1,nul1);
    if (!D.teken() && a.r==b.r) return schijfintegralen(R,x0,x1,bits)[2];
    const I nul{bits+bits/2+32,{{}}};
    const auto nw=wortel(nul.constante(L)),d=D/nw;
    const auto l=maximum(nul.constante(-R),d-r), h=minimum(nul.constante(R),d+r);
    const auto buiten_l=minimum(nul.constante(-R),d-r), buiten_h=maximum(nul.constante(R),d+r);
    // Elke primitieve telt vanaf het dichtstbijzijnde nulpunt. De keuze
    // van ontwikkelpunt verandert alleen de rekenweg, nooit de integraal.
    auto waarde=[&](const algebra::Reeel& x,int masker,bool boven) -> std::pair<I,bool> {
        if (masker) return {nul,boven};
        const auto t=nul.constante(algebra::inhoud::grenzen(x,nul.bits));
        if ((2*t-l-h).c[0].l.teken()>0)
            return {-staart(h-t,buiten_h-h,h-l,h-buiten_l,R*r,bits),true};
        return {staart(t-l,l-buiten_l,h-l,buiten_h-l,R*r,bits),false};
    };
    auto links=waarde(x0,nul0,false),rechts=waarde(x1,nul1,true);
    auto som=rechts.first-links.first;
    if (links.second!=rechts.second) {
        // Sluit beide lokale primitieven in het midden op elkaar aan.
        const auto T=(h-l)/2;
        auto heel=staart(T,l-buiten_l,h-l,buiten_h-l,R*r,bits)
                 +staart(T,buiten_h-h,h-l,h-buiten_l,R*r,bits);
        som=som+heel*(rechts.second ? 1:-1);
    }
    return {som.c[0].l,som.c[0].h,Z(1).schuif(som.bits)};
}

G boogflux(const algebra::Drager& a,const algebra::Drager& b,int sy,int sz,
           const G& x0,const G& x1,int nul0,int nul1,std::size_t bits) {
    if (a.soort!=algebra::Soort::cilinder || b.soort!=algebra::Soort::cilinder ||
        (sy!=1 && sy!=-1) || (sz!=1 && sz!=-1) || nul0<0 || nul0>3 || nul1<0 || nul1>3)
        throw std::invalid_argument("ongeldige tak voor boogflux");
    const auto u=geheel(a.as),v=geheel(b.as),p=geheel(a.p),q=geheel(b.p);
    const V w{u[1]*v[2]-u[2]*v[1],u[2]*v[0]-u[0]*v[2],u[0]*v[1]-u[1]*v[0]};
    const auto N=in(u,u),M=in(v,v),L=in(w,w),D=in(u,v);
    if (!L.teken()) throw std::invalid_argument("boogflux bij evenwijdige assen");
    const Z R=a.r,r=b.r;
    const auto d0=in(w,q)-in(w,p);
    if (vergelijk(d0*d0,(R+r)*(R+r)*L)>=0) return {};
    const I nul{bits+bits/2+32,{{}}};
    const auto nw=wortel(nul.constante(L));
    const auto d=d0/nw, alpha=in(w,p)/nw, delta=alpha+d;
    const auto cosec=wortel(nul.constante(N*M))/nw, cot=D/nw;
    // O is de voet van de gemeenschappelijke loodlijn op as a.
    // U = O·u, V0 = O·v bij eenheidsassen. beta en gamma zijn de
    // projecties op de twee radiale richtingen loodrecht op w.
    const auto beta=(N*in(v,p)-D*in(u,p))/wortel(nul.constante(N*L));
    const auto gamma=(M*in(u,q)-D*in(v,q))/wortel(nul.constante(M*L));
    const auto U=gamma*cosec+beta*cot, V0=beta*cosec+gamma*cot;
    const auto l=maximum(nul.constante(-R),d-r), h=minimum(nul.constante(R),d+r);
    const auto buiten_l=minimum(nul.constante(-R),d-r), buiten_h=maximum(nul.constante(R),d+r);
    auto waarde=[&](const G& grens,int masker,bool boven) {
        const auto x=masker ? (boven ? h:l):nul.constante(grens);
        const auto t=x-d;
        const auto y=masker&1 ? nul:wortel(positief(r*r-t*t));
        const auto z=masker&2 ? nul:wortel(positief(R*R-x*x));
        // Gemengde teller boven sqrt(P), P=y²z², is 2P-(x+alpha)P'/2.
        // Na partiële integratie blijft 3∫sqrt(P)−(x+alpha)sqrt(P).
        auto enkel=U*sz*(3*R*R*atan(x/(R+z))+(x/2-alpha)*z)
                   +V0*sy*(3*r*r*atan(t/(r+y))+(t/2-delta)*y)
                   +(U*beta+V0*gamma)*x+cot*((R*R+r*r)*x+(alpha*x*x+delta*t*t)/2);
        auto rest=-(x+alpha)*y*z;
        bool rechts=masker ? boven : vergelijk((2*x-l-h).c[0].l,0)>0;
        if (!masker) {
            if (rechts) rest=rest-3*staart(h-x,buiten_h-h,h-l,h-buiten_l,R*r,bits);
            else rest=rest+3*staart(x-l,l-buiten_l,h-l,buiten_h-l,R*r,bits);
        }
        return Primitieve{rest,enkel,rechts};
    };
    auto a0=waarde(x0,nul0,false), a1=waarde(x1,nul1,true);
    auto som=((a1.gemengd-a0.gemengd)*cosec+(a1.enkel-a0.enkel)*(sy*sz))/3;
    if (a0.rechts!=a1.rechts) {
        const auto T=(h-l)/2;
        auto heel=staart(T,l-buiten_l,h-l,buiten_h-l,R*r,bits)
                 +staart(T,buiten_h-h,h-l,h-buiten_l,R*r,bits);
        som=som+heel*cosec*(a1.rechts ? 1:-1);
    }
    return {som.c[0].l,som.c[0].h,Z(1).schuif(som.bits)};
}

} // namespace wkern::vrij
