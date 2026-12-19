#pragma once
#include "swept10fam.h"

// Gerichte begrenzing van een lichaam. Alle afmetingen in mm.
// De domeinen van ribben en rechthoekige stukken zijn [0,1] en [0,1]^2.
namespace wkern::lichaam {
using namespace swept10;
using swept10::Recept;
using Kromme = std::function<V3(double)>;
using Lus = std::vector<Kromme>;
using Veld = std::function<V3(double,double)>;
inline Kromme lijn(V3 a,V3 b) {return [=](double t){return a+t*(b-a);};}
inline Kromme om(Kromme f) {return [=](double t){return f(1-t);};}
inline Lus om(Lus l) {Lus r; for(auto i=l.rbegin();i!=l.rend();++i) r.push_back(om(*i)); return r;}
inline Lus poly(const std::vector<V3>& p) {
    Lus r;
    for(size_t i=0;i<p.size();++i) r.push_back(lijn(p[i],p[(i+1)%p.size()]));
    return r;
}
struct Drager {
    std::string type="spline";
    V3 c{},as{};
    double r=0,s=0;
};
inline Drager cilinder(V3 c,V3 as,double r){return {"cylinder",c,eenheid(as),r};}
inline Drager bol(V3 c,double r){return {"sphere",c,{0,0,1},r};}
inline Drager torus(V3 c,V3 as,double R,double r){return {"torus",c,eenheid(as),R,r};}
// Radius r op de hoogte van c. Hoek in radialen, positief bij toenemende straal langs as.
inline Drager kegel(V3 c,V3 as,double r,double hoek){return {"cone",c,eenheid(as),r,hoek};}
inline Drager plat(){return {"plane"};}

struct Vlak {
    int deel;
    Drager d;
    bool positief;
    std::vector<std::vector<int>> lussen; // gerichte ribben vanaf 1
    Veld f;
    std::array<int,4> zijden{}; // ook nul bij een pool
    // Getrimd vrij vlak: f is de drager op [0,1]^2 en uv geeft elke rand van
    // de lussen in de parameters van f, ook de ingestorte (een pool). uvribbe
    // wijst per rand de plaats in lussen aan, of -1 voor een ingestorte rand.
    std::vector<std::vector<std::function<V2(double)>>> uv;
    std::vector<std::vector<int>> uvribbe;
    // Optioneel bij een vrij vlak: een gladde normaal naar buiten in de
    // parameters van f. Waar een vouw buiten het gebied door de drager loopt,
    // is dot(du x dv, normaal) de gladde voortzetting van |du x dv|.
    std::function<V3(double,double)> normaal;
    // Optioneel: punten in de parameters van f waar de drager ontaardt (de punt
    // van een zwaluwstaart op de rand): daar verdubbelt de afbeelding de hoeken.
    std::vector<V2> spits;
    // Optioneel: de schrijver toetst of de drager lineair is in een van zijn parameters
    // (een regelvlak) en schrijft het controlenet dan exact lineair in die richting.
    bool regeltoets=false;
    // Optioneel: het vlak heeft een hoek in een knoop waar het resultaat geen variëteit is
    // (veegknoop.cpp). Het net legt dan geen koorde tussen twee verschillende randen: het
    // vlak aan de overkant van de wig heeft dezelfde randknopen.
    bool knijp=false;
    // Optioneel: een eigen drager voor de STEP, de lap over het gebied van het vlak zelf
    // (veegeigen.cpp). Net en meting blijven f en uv gebruiken.
    Veld eigen;
    // Optioneel: vraag een eigen drager ook zonder spits: de drager f bevat buiten het gebied
    // een vouw (een lap met een keerribbe), waar een meter die de randen op de drager terugzoekt
    // een tweede plaats vindt.
    bool vouw=false;
    // Optioneel: de drager is sterk scheef (du en dv bijna tegengesteld, zoals een lap van een
    // omhullende waar de karakteristiek bijna langs zichzelf schuift). Het net (uvnet) klapt dan
    // om op de hoeken in de parameters na een vaste lineaire afbeelding die de drager gemiddeld
    // hoekgetrouw maakt, in plaats van op de hoeken in de ruimte.
    bool scheef_net=false;
};
struct Ribbe {int a,b; Kromme f;};
struct Schil {
    int deel=0; // 0 hoofdlichaam, -1 holte daarin, 1 ander lichaam
    std::vector<V3> punten;
    std::vector<Ribbe> ribben;
    std::vector<Vlak> vlakken;
    // Buitenlus tegen de klok gezien van buiten, gaten tegengesteld.
    void vlak(Lus buiten,std::vector<Lus> gaten={});
    // du x dv naar buiten, tenzij keer=true. Randen worden automatisch gekoppeld.
    // Geen volledige cirkel als één rand, deel bij voorkeur in halve cirkels.
    void stuk(Veld f,Drager d={},bool keer=false);
    // Willekeurig getrimd analytisch vlak. Positief bij uitwendige dragernormaal.
    void trim(Drager d,bool positief,Lus buiten,std::vector<Lus> gaten={});
    // Vrije drager f met du x dv naar buiten, begrensd door willekeurige lussen.
    // De eerste lus is de buitenrand. uv geeft elke ribbe in de parameters van f.
    void vrij(Veld f,std::vector<Lus> lussen,std::vector<std::vector<std::function<V2(double)>>> uv);
    void controle() const;
private:
    void voeg(Vlak v,std::vector<Lus> lussen);
};
struct Maat {double volume=0,opp=0;};
Maat meet(const Schil&);
Net net(const Schil&);
Schil veeg(const Json& opdracht);
void verenig(Schil&,const Json&);
void kruisend(Schil&,const Json&);
void worm(Schil&,const Json&);
void luspad(Schil&,const Json&);
Maat kegelmaat(const Schil&,const Vlak&,int,V3 oorsprong);
void vlakpad(Schil&,const Json&);
void langs_pad(Schil&,const Json&);
void schuif(Schil&,const Recept&);
void draai(Schil&,const Recept&);
void schroef(Schil&,const Recept&);
// Vlak profiel langs een onbegrensde schroef, met omwentelingsprofielen en prisma's.
void draadveeg(Schil&,const Json&);
// Schuine banen van een rechtopstaande bolkopfrees: onderste omhullende, afgetrokken van een doos.
void banen(Schil&,const Json&);
// Werkstuk min de banen van een reeks frezen na elkaar, als de uitkomst stervormig is vanuit het middelpunt
// van de bodem (met boringen langs stralen). Onwaar: de keten past niet in die vorm.
bool ster(Schil&,const Json&);
// Getrimd vlak op een bol, cilinder of torus: meting met Green in het parametervlak, en net.
Maat trimmaat(const Schil&,const Vlak&,int,V3 oorsprong);
void trimnet(const Schil&,const Vlak&,const std::vector<std::vector<Id>>&,Gaas&);
}
