#pragma once
#include "vrij11.h"
#include "parameters.h"
#include "spline11.h"
#include <memory>

namespace wkern::nurbs {
using namespace vrij11;

// Ingeklemde rationale B-splines op [0,1]. Polen in mm, niet homogeen.
struct Kromme {
    int g;
    Rij k;
    std::vector<P> p;
    Rij w;
    P operator()(double t) const;
    double gewicht(double t) const;
    std::pair<P,P> raak(double t) const;
};
Kromme bezier(std::vector<P> p,Rij w={});
Kromme lijn(P a,P b);
Kromme keer(Kromme);
Kromme rand(const Lap&,int i); // vanaf (0,0), tegen de klok in
using Lus=std::vector<Kromme>;
Kromme keten(const Lus& stukken);
Lus keer(Lus);
Lap regel(const Kromme& a,const Kromme& b);
Lap draai(const Kromme& profiel,double a,double b); // om z, hoek in radialen
// Zoals draai(profiel, eerste pi / 2, (eerste + k) pi / 2) voor 1 <= k <= 4 kwarten, met de hoeken exact: de
// eindpolen van elk kwart op de assen (cos en sin precies 0 of +-1, ook de naad na een volle omwenteling) en de
// middelpolen op (+-1, +-1) maal de straal.
Lap draai_kwarten(const Kromme& profiel,int eerste,int k);

// Een gerichte schil. Elke lus gebruikt de nummers van de gedeelde
// ribben vanaf 1, met een minteken voor gebruik tegen de kromme in.
struct Rib { Id a,b; Kromme kromme; };
// Optionele exacte drager voor STEP; meting en net blijven op de lap.
// soort 1 cilinder, 2 kegel (k = tangens halve tophoek), 3 bol, 4 torus (k = grote straal).
struct Analytisch { int soort=0; P o,z,x; double r=0,k=0; bool zin=true; };
struct Veld {
    std::vector<std::vector<int>> lussen;
    Lap lap;
    P c,n; // bij vlak en cilinder
    double straal=0;
    bool om=false,volledig=false;
    std::array<int,4> zijde{}; // volledige lap, 0 bij samengevallen zijde
    std::shared_ptr<const Analytisch> analytisch;
};
struct Lichaam {
    std::vector<P> punten;
    std::vector<Rib> ribben;
    std::vector<Veld> velden;
    // Eerste veld van iedere naar binnen gerichte gesloten holte.
    std::vector<Id> holten;
    // Losse delen toegestaan (zonder holten): elk samenhangend deel een eigen lichaam in STEP.
    bool delen=false;
    double afwijking=0; // grootste gemeten afwijking op benaderde vlakken in mm
    void schaal(double factor,P centrum={});
    void voeg(const Lap&,bool om=false);
    // De buitenlus loopt tegen de klok in gezien van buiten, ook bij om=true.
    void vlak(const Lus& buiten,const std::vector<Lus>& gaten={});
    void trim(const Lap&,const Lus& buiten,const std::vector<Lus>& gaten={},bool om=false);
    void cilinder(P oorsprong,P as,double straal,const Lus& buiten,bool om=false);
    void toets() const;
    Bouw meet_en_trianguleer(bool met_net=true) const; // zonder net: alleen de kwadratuur
    P moment() const; // eerste momenten (integraal van x, y, z over de inhoud), kwadratuur zoals de meting
private:
    Id punt(P p);
    int randnummer(const Kromme& k);
    void begrens(Veld&,const Lus& lus);
};

struct Kaart {
    const Veld& v;
    P x,y;
    double tol=1e-7; // grootste afstand van een randpunt tot de lap bij uv()
    mutable std::vector<P> rooster; // de 7 x 7 beginpunten van uv() op de lap, één keer berekend
    Kaart(const Veld&,P anker);
    P uv(P p) const;
    Jet oppervlak(double u,double v) const;
};
Net trianguleer(const Lichaam& g);
bool kwadriek(Lichaam&,const parameters::W& ops);
void offset_blok(Lichaam&,P laag,P hoog,double afstand,P boring={},double straal=0);
void snij_radiaal_onder(Lichaam&,const Lap&,P bodem,double straal,P hoogte);
void rol_dak(Lichaam&,const Lap&,double vloer,int randnummer,double straal);
bool verbinden(Lichaam&,const parameters::W&);
bool lossend(Lichaam&,const parameters::W&);
void sluit_prismas(Lichaam&,const std::vector<std::pair<P,P>>& blokken,double graden,double buiten,double binnen);
struct Overgang {
    double breedte,hoogte;
    enum Soort { boog,lijnstuk,conisch,g2 } soort=boog;
    double rho=0;
};
void bewerk_rand(Lichaam&,const Lichaam&,const std::string& keuze,Overgang);
void bewerk_hoek(Lichaam&,P laag,P hoog,int richting,int zijde1,int zijde2,Overgang);
void offset_prisma(Lichaam&,const Lichaam&,double afstand);
void offset_omwenteling(Lichaam&,const Lichaam&,double afstand,bool holte=false);
void verdik(Lichaam&,const Lap&,double afstand);
void geleiden(Lichaam&,const spline11::Opdracht&);
void snij_onder_vlak(Lichaam&,const Lap&,P hoogte); // z <= hoogte.x + hoogte.y*x + hoogte.z*y
void trek_blok_af(Lichaam&,const Lap&,P laag,P hoog);
void trek_cilinder_af(Lichaam&,const Lap&,P basis,double straal,double top);
void begrens_radiaal(Lichaam&,const Lap&,P bodem,double straal,double gat=0);
void kruis_daken(Lichaam&,const Lap&,double graden,double bodem);
void verenig_platen(Lichaam&,const Lap&,const Lap&,double vloer,double top);
void snij_ronde_lappen(Lichaam&,const Lap&,P verplaatsing);
void verenig_coaxiaal(Lichaam&,P basis,double r,double top,const Lap& binnen,
                      P buiten,double R,double eind);
Lichaam maak(const parameters::W& ops);
Lichaam maak(const spline11::Opdracht&);
}
