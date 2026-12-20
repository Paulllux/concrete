// De snede van een vlak met een analytische drager in gesloten vorm (docs/INGELEZEN.md): een kegelsnede, exact
// als rationale kwadratische kromme (op de afronding van de getallen na), in plaats van een gemarcheerde
// benadering. Geparametriseerd met een hoek t:
//   bol       de cirkel m + e1 cos t + e2 sin t (e1, e2 loodrecht op n, lengte de straal van de cirkel);
//   cilinder  het beeld van de grondcirkel o + x cos t + y sin t onder de evenwijdige projectie langs de as op het
//             vlak (affien: een ellips);
//   kegel     het beeld van de richtingen d(t) = s z + |k| (x cos t + y sin t) vanuit de top A onder de centrale
//             projectie op het vlak, A + d h / (n.d) (een ellips als het vlak elke beschrijvende van de kegelhelft
//             snijdt): polen A + h d_i / (n.d_i), gewichten w_i (n.d_i).
// Een stuk tussen twee hoeken wordt uit zijn eindhoeken opgebouwd (bogen van hoogstens 90 graden, bij de kegel 45),
// nooit uit een volle kromme geknipt: een knip vlak naast een knoop laat een vak van lengte nul achter.
//
// Alleen waar die vorm goed bepaald is: een vlak (bijna) evenwijdig aan de as van een cilinder, door de top van een
// kegel of evenwijdig aan een beschrijvende gaat naar het marcheren (de kegelsnede zou ontaarden of onbegrensd
// worden); geen tolerantie, een keuze van de methode.
#include "lappen.h"
#include "wis.h"
#include <cmath>

namespace wkern::lappen {
using nurbs::Analytisch;
using nurbs::Kromme;
using vrij11::P;

namespace {
P eenh(P a) { return a/norm(a); }
// Een eenheidsvector loodrecht op n.
P dwars(P n) {
    const P h=std::abs(n.x)<.9?P{1,0,0}:P{0,1,0};
    return eenh(h-n*dot(h,n));
}
}

P Kegelsnede::punt(double t) const {
    const double c=wis::cos(t),s=wis::sin(t);
    switch (soort) {
    case 3: return m+e1*c+e2*s;
    case 1: { const P q=m+e1*c+e2*s; return q-z*(dot(n,q-v)/cz); }
    default: { const P d=z*teken+(e1*c+e2*s)*k; return m+d*(h/dot(n,d)); }
    }
}
double Kegelsnede::hoek(P p) const {
    P w=p-m;
    if (soort==1 || soort==2) w=w-z*dot(w,z);
    return wis::atan2(dot(w,e2)/dot(e2,e2),dot(w,e1)/dot(e1,e1));
}
Kromme Kegelsnede::boog(double t0,double t1) const {
    const double stap=soort==2?wkern::pi_d/4:wkern::pi_d/2;
    const int N=std::max(1,int(std::ceil((t1-t0)/stap-1e-9)));
    std::vector<Kromme> st;
    for (int i=0;i<N;++i) {
        const double a=t0+(t1-t0)*i/N,b=i+1==N?t1:t0+(t1-t0)*(i+1)/N,mid=(a+b)/2,cw=wis::cos((b-a)/2);
        const double ca=wis::cos(a),sa=wis::sin(a),cb=wis::cos(b),sb=wis::sin(b),cm=wis::cos(mid)/cw,sm=wis::sin(mid)/cw;
        if (soort==3) { st.push_back(nurbs::bezier({m+e1*ca+e2*sa,m+e1*cm+e2*sm,m+e1*cb+e2*sb},{1,cw,1})); continue; }
        if (soort==1) {
            auto naar=[&](P q) { return q-z*(dot(n,q-v)/cz); };
            st.push_back(nurbs::bezier({naar(m+e1*ca+e2*sa),naar(m+e1*cm+e2*sm),naar(m+e1*cb+e2*sb)},{1,cw,1}));
            continue;
        }
        const P d0=z*teken+(e1*ca+e2*sa)*k,d1=z*teken+(e1*cm+e2*sm)*k,d2=z*teken+(e1*cb+e2*sb)*k;
        const double n0=dot(n,d0),n1=dot(n,d1),n2=dot(n,d2);
        const double w0=std::abs(n0),w1=cw*std::abs(n1),w2=std::abs(n2);
        st.push_back(nurbs::bezier({m+d0*(h/n0),m+d1*(h/n1),m+d2*(h/n2)},{1,w1/std::sqrt(w0*w2),1}));
    }
    return nurbs::keten(st);
}

std::optional<Kegelsnede> vlak_snede(const Analytisch& a,P c,P n) {
    n=eenh(n);
    const P z=eenh(a.z);
    Kegelsnede ks;
    ks.soort=a.soort; ks.n=n; ks.z=z; ks.v=c;
    switch (a.soort) {
    case 3: {
        // Bol: de cirkel met middelpunt o - n d en straal sqrt(r² - d²).
        const double d=dot(a.o-c,n);
        if (!(std::abs(d)<a.r)) return std::nullopt; // raakt of mist (exact beslist in booleaans): geen snijlijn
        const double rho=std::sqrt((a.r-d)*(a.r+d));
        ks.m=a.o-n*d; ks.e1=dwars(n)*rho; ks.e2=kruis(n,dwars(n))*rho;
        return ks;
    }
    case 1: {
        // Cilinder: de grondcirkel door o, langs de as op het vlak geprojecteerd.
        ks.cz=dot(n,z);
        if (!(std::abs(ks.cz)>=1e-3)) return std::nullopt;
        ks.m=a.o; ks.e1=dwars(z)*a.r; ks.e2=kruis(z,dwars(z))*a.r;
        return ks;
    }
    case 2: {
        // Kegel: elke richting d(t) (ook de middenrichtingen van bogen tot 45 graden, lengte tot 1 / cos 22,5 graden)
        // moet het vlak aan de kant van de kegelhelft snijden: n.d overal met het teken van h en ruim van nul.
        if (!(std::abs(a.k)>0)) return std::nullopt;
        ks.teken=a.k>0?1.:-1.; ks.k=std::abs(a.k);
        ks.m=a.o-z*(a.r/a.k);
        ks.h=dot(n,c-ks.m);
        ks.e1=dwars(z); ks.e2=kruis(z,ks.e1);
        const double nz=dot(n,z)*ks.teken,ns=wis::hypot(dot(n,ks.e1),dot(n,ks.e2));
        const double laag=std::abs(nz)-ks.k*ns/wis::cos(wkern::pi_d/8);
        if (!(laag>=1e-3*(1+ks.k)) || !(nz*ks.h>0)) return std::nullopt;
        return ks;
    }
    default: return std::nullopt;
    }
}
}
