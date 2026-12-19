// Afronding van een vrij vlak met kwartbogen: poollappen, bovenrand en certificaat.
#include "instructie.h"
#include "vrij11.h"
#include "wis.h"

namespace wkern::vrij11 {
namespace {

constexpr int rondom=256*verfijning;

struct Maten {
    P c;
    double r,z0,z1;
};

// Certificaat voor de hier gebruikte tensorproducten. De kwadratische
// kwartbogen hebben tan(hoek/2) = t / (sqrt(2)(1-t)+t), strikt stijgend.
// Dus één omloop, gesloten naad, en bij stijgende z alleen de aangegeven
// polen. Ook de offset en de normaal bij een pool
// gebruiken dit bewijs. Toets alle coëfficiënten vóór die afleidingen.
Maten toets(const Op& o) {
    const Lap& l=o.lap;
    const bool pool=o.soort=="groei";
    eis(pool || o.soort=="bovenrand","onbekende bewerking op rondlopende lap");
    eis(l.gu==2 && l.ku==Rij{0,0,0,.25,.25,.5,.5,.75,.75,1,1,1} &&
        (pool ? l.gv==2 && l.kv==Rij{0,0,0,.5,.5,1,1,1}
              : l.gv==1 && l.kv==Rij{0,0,1,1}), "afwijkende knopen rondlopende lap");
    const P c=pool ? P{l.p[0][0].x,0,0} : P{};
    const double r=pool ? l.p[0][2].x-c.x : l.p[0][0].x;
    const double z0=l.p[0].front().z,z1=l.p[0].back().z;
    eis(r>0 && z1>z0 && (pool ? z0==-r && z1==r : z0>=0),"ongeldige straal of hoogte");
    const Rij stralen=pool ? Rij{0,r,r,r,0} : Rij{r,r};
    const Rij hoogten=pool ? Rij{-r,-r,0,r,r} : Rij{z0,z1};
    const P boog[]={{1,0},{1,1},{0,1},{-1,1},{-1,0},{-1,-1},{0,-1},{1,-1}};
    const double w=instr::sqrt(.5);
    for (int i=0;i<9;++i) {
        const P basis=boog[i%8];
        for (std::size_t j=0;j<stralen.size();++j) {
            const P p=c+basis*stralen[j]+P{0,0,hoogten[j]};
            const double gewicht=(i%2 ? w : 1)*(pool && j%2 ? w : 1);
            eis(l.p[i][j]==p && l.w[i][j]==gewicht,"geen standaard kwadratische rondloop");
        }
    }
    return {c,r,z0,z1};
}

// Eén integraal per glad knoopvak. f levert de plaats en beide
// raakvectoren op het (eventueel getrimde of verschoven) vlak.
template<class F> M banen(const F& f,double begin,double eind) {
    M m;
    for (int i=0;i<4;++i)
        m+=integraal(begin,eind,[&](double v) {
            return integraal(i*.25,(i+1)*.25,[&](double u) { return maat(f(u,v)); });
        });
    return m;
}

// Een vlakke eindschijf deelt haar hele rand met het aangrenzende vlak.
template<class F> void schijf(Bouw& b,double r,double z,bool boven,const F& rand) {
    const double a=pi*r*r;
    b.m+=M{(boven?z:-z)*a,a};
    b.rooster(rondom,1,[&](double u,double t) {
        return t==0 ? P{0,0,z} : rand(u);
    },boven);
    ++b.vlakken["plane"];
}

void poollap(Bouw& b,const Lap& l,Maten d,double afstand) {
    // Uit het gecontroleerde tensorproduct volgt n=(S-C)/r, ook in de
    // limiet bij beide polen. n_u=S_u/r en n_v=S_v/r. Positieve schaal
    // bewaart injectiviteit op het open domein en sluit beide polen.
    const double k=afstand/d.r;
    auto vlak=[&](double u,double v) {
        const auto j=l(u,v);
        return Jet{j.p+(j.p-d.c)*k,j.du*(1+k),j.dv*(1+k)};
    };
    b.m+=banen(vlak,0,.5)+banen(vlak,.5,1);
    b.rooster(rondom,rondom/2,[&](double u,double v) { return vlak(u,v).p; });
    ++b.vlakken["other"];
}

void bovenrand(Bouw& b,const Lap& l,Maten d,double r) {
    const double z=d.z1-r;
    eis(r>0 && r<d.r && z>d.z0,"afronding bereikt de as of de bodem");
    const double einde=(z-d.z0)/(d.z1-d.z0);
    b.m+=banen(l,0,einde);
    b.rooster(rondom,1,[&](double u,double v) { return l(u,v*einde).p; });
    schijf(b,d.r,d.z0,false,[&](double u) { return l(u,0).p; });
    // De normaal van de mantel is radiaal. De middelpunten liggen r
    // naar binnen en r onder de kap. De kwartboog blijft buiten de as.
    auto ronding=[&](double u,double hoek) {
        auto j=l(u,einde);
        j.p.z=j.du.z=0;
        const double s=wis::sin(hoek),c=wis::cos(hoek),k=(d.r-r+r*c)/d.r;
        return Jet{j.p*k+P{0,0,z+r*s},j.du*k,j.p*(-r*s/d.r)+P{0,0,r*c}};
    };
    b.m+=banen(ronding,0,pi/2);
    b.rooster(rondom,32*verfijning,[&](double u,double t) {
        return t==0 ? l(u,einde).p : ronding(u,t*pi/2).p;
    });
    schijf(b,d.r-r,d.z1,true,[&](double u) { return ronding(u,pi/2).p; });
    ++b.vlakken["other"];
    ++b.vlakken["torus"];
}

} // namespace

void rond(Bouw& b,const Op& o) {
    const Maten d=toets(o);
    const auto& l=o.lap;
    if (o.soort=="bovenrand") {
        eis(o.data.size()==1,"straal van de afronding ontbreekt");
        return bovenrand(b,l,d,o.data[0]);
    }
    eis(o.data.size()==1 && o.data[0]>0,"ongeldige uitzetting");
    poollap(b,l,d,o.data[0]);
}
} // namespace wkern::vrij11
