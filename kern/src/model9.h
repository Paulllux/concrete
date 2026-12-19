#pragma once
// Lusmodel voor boringen, prisma's en dozen: getallen, lussen, stukken en maten.
#include "kern.h"
#include "inhoud.h"
#include <algorithm>
#include <cmath>
#include <functional>
#include <string>
#include <vector>

// Maten en coördinaten in mm.
namespace wkern::bew {
using Q=algebra::Breuk;
using Z=algebra::Geheel;
using I=algebra::inhoud::Reeks;
struct R {
    I i;
    std::optional<Q> q; // exacte rationale waarde indien bekend
    R(long long n=0);
    explicit R(Q x);
    explicit R(I x);
};
R operator+(const R&,const R&);
R operator-(const R&,const R&);
R operator-(const R&);
R operator*(const R&,const R&);
R operator/(const R&,const R&);
int teken(const R&); // onbeslist geeft een weigering
double ben(const R&);
double afgerond(const R&);
R abs(const R&);
R wortel(const R&);
R pi();
R atan(const R&);
R atan2(const R& y,const R& x);
R sin(const R&); // radialen
R cos(const R&);
R tan(const R&);
inline bool operator<(const R&a,const R&b){return teken(a-b)<0;}
inline bool operator<=(const R&a,const R&b){return teken(a-b)<=0;}
inline bool operator>(const R&a,const R&b){return b<a;}
inline bool operator>=(const R&a,const R&b){return b<=a;}
inline bool operator==(const R&a,const R&b){return teken(a-b)==0;}
inline bool operator!=(const R&a,const R&b){return !(a==b);}
using P=std::array<R,3>;
P operator+(const P&,const P&);
P operator-(const P&,const P&);
P operator-(const P&);
P operator*(const P&,const R&);
P operator*(const R&,const P&);
P operator/(const P&,const R&);
P kruis(const P&,const P&);
R dot(const P&,const P&);
R norm(const P&);
P een(const P&);
P as(int);
struct Knoop {P p; R d1,d2;};
struct Op {
    std::string soort,vorm; // basis, snij, etc. en box, prism_y, cyl, ...
    P hoek,maten,richting,neutraal;
    R straal,eindstraal,lengte,begin,eind; // torus: graden
    int as=2;
    std::vector<std::array<R,2>> profiel; // prisma: hoek[as] en lengte, overige assen in xyz-volgorde
    bool draai=false;
    P rotas,centrum,schuif;
    R graden;
    std::vector<std::array<P,2>> randen;
    std::vector<P> punten; // selectie of referentievlakken
    std::vector<Knoop> verloop;
    R d,d2,hoekgraden; // d = afstand/straal/dikte, d2=d bij gelijke afstanden
    bool met_hoek=false,scheiding=false,snij=false;
    std::string zijde;
};
using Ops=std::vector<Op>;

// Een lus wordt in de looprichting gegeven, per stuk het beginpunt.
// Cirkelboog van minder dan pi, of een kwartellips met loodrechte stralen.
using Vec=std::array<double,3>;
using Baan=std::function<Vec(double)>;
struct Rand {
    P p;
    std::string soort;
    P c;
    Baan baan; // alleen voor uitvoer van ruimtelijke raaklijnen
    Rand(P a):p(a){}
};
inline Rand boog(P a,P c){Rand r(a);r.soort="boog";r.c=c;return r;}
inline Rand ellips(P a,P c){Rand r(a);r.soort="ellips";r.c=c;return r;}
using Lus=std::vector<Rand>;
Lus keer(Lus);
Lus veelhoek(const std::vector<P>&);
struct Stuk {
    std::string type; // plane, cylinder, cone, torus, sphere
    P c,n;
    R r,s; // torus R,r; cone straal en halve tophoek in radialen
    std::vector<Lus> lussen;
    int deel;
    Baan middelpunten;
};
struct Model {
    R inhoud,opp;
    int deel=0; // 0 eerste lichaam, 1 tweede, -1 holte in eerste
    std::vector<Stuk> stukken;
    // Volgorde van de buitenlus bepaalt de uitwendige zin. Gaten lopen tegengesteld.
    void vlak(Lus l,std::vector<Lus> gaten={});
    void cilinder(Lus l,P c,P n,R r);
    void kegel(Lus l,P c,P n,R r,R hoek);
    void torus(Lus l,P c,P n,R groot,R klein);
    void bol(Lus l,P c,R r);
    void rol(Lus l,P c,P n,R r,R d);
    void verloop(Lus l);
};
// Leeg resultaat laat een recept over aan de bestaande bouwroutes.
std::optional<Model> bouw_bewerking(const Ops&);
R boogopp(R r,R s,R lengte,R halve_buitenhoek);
bool verloop9(const Ops&,Model&);
bool halve9(const Ops&,Model&);
void halve_huid(Model&,P basis,R straal,R hoogte,R d1,R d2,bool rond);
bool doos9(const Ops&,Model&);
bool schuinte9(const Ops&,Model&);
bool hoek9(const Ops&,Model&);
bool prisma9(const Ops&,Model&);
bool boring9(const Ops&,Model&);
bool editprofiel9(const Ops&,Model&);
bool editdoos9(const Ops&,Model&);
bool editboring9(const Ops&,Model&);
bool editas9(const Ops&,Model&);
// Afgeronde doos met kern [a,b] en straal r, inclusief maten.
// Kapgaten bij z=a[2]-r en b[2]+r in de zin van een gat. Maten zelf corrigeren.
void groeidoos(Model&,P a,P b,R r,std::vector<Lus> onder={},std::vector<Lus> boven={});
}
