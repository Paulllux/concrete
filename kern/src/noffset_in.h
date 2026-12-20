#pragma once
// Binnenkant van noffset: vlakke meetkunde (lijnstukken en bogen), ordenen op afstand, lagen.
#include "noffset.h"
#include <functional>
#include <memory>
#include <string>
#include <vector>

namespace wkern::noffset {
using vrij11::P;
using rolbal::Romp;
using rolbal::Drager;

struct Q { double x=0,y=0; };
inline Q operator+(Q a,Q b) { return {a.x+b.x,a.y+b.y}; }
inline Q operator-(Q a,Q b) { return {a.x-b.x,a.y-b.y}; }
inline Q operator*(Q a,double k) { return {a.x*k,a.y*k}; }
inline double dot(Q a,Q b) { return a.x*b.x+a.y*b.y; }
inline double kruis(Q a,Q b) { return a.x*b.y-a.y*b.x; }
double lengte(Q a);
inline Q rechts(Q t) { return {t.y,-t.x}; } // rechternormaal van een richting

// Lijnstuk of cirkelboog van a naar b. Boog: middelpunt c, straal r, beginhoek h0, gerichte zwaai dh
// (dh > 0 tegen de klok in). Het gebied ligt links van de looprichting.
struct El {
    bool boog=false;
    Q a,b,c;
    double r=0,h0=0,dh=0;
    long long sleutel=-1; // voortbrenger (zie Uitdr)
    bool om=false;        // tegen de richting van de voortbrenger in
    bool keerzijde=false; // offset voorbij het middelpunt: de voortbrenger ligt rechts
    Q punt(double t) const;
    Q raak(double t) const; // eenheidsraaklijn
    double lengte() const;
    double param(Q q) const; // parameter van het voetpunt (onbegrensd)
    El deel(Q p,Q q) const;  // deel van p naar q in dezelfde draairichting
    El keer() const;
};
El lijnstuk(Q a,Q b);
El cirkelboog(Q c,double r,Q a,Q b,int zin); // a == b: volle cirkel
double afstand(const El&,Q);
using Lus=std::vector<El>;
bool binnen(const std::vector<Lus>&,Q);
double randafstand(const std::vector<Lus>&,Q);
double oppervlak(const Lus&);
// Snijpunten van twee elementen (ook raak- en eindpunten, overlap: de eindpunten van de overlap).
struct Snij { double ta,tb; Q p; };
void snijpunten(const El&,const El&,std::vector<Snij>&,double tol,bool onbegrensd=false);
// Alle kandidaten tegen elkaar snijden; een stuk blijft als het lidmaatschap aan zijn twee kanten
// verschilt, gericht met het gebied links.
std::vector<El> orden(const std::vector<El>& rauw,const std::function<bool(Q)>& in,double tol,double proef);
// Idem met een klasse per stuk (deel van rauw[i] van t0 tot t1): +1 gebied links, -1 rechts, 0 geen rand.
using Klasse=std::function<int(const El& rauw,double t0,double t1)>;
std::vector<El> orden(const std::vector<El>& rauw,const Klasse& klasse,double tol);
int proef_klasse(const std::function<bool(Q)>& in,const El& e,double t0,double t1,double proef);
std::vector<Lus> lussen(std::vector<El> stukken,double tol);
std::vector<El> splits(const El&,const std::vector<Q>& punten,double tol);

// 2,5D: as a, vlak (e1, e2), lagen [z0, z1] x gebied.
struct Laag { double z0=0,z1=0; std::vector<Lus> lussen; std::vector<std::vector<int>> vlak; };
struct Lagen {
    P e1{1,0,0},e2{0,1,0},a{0,0,1};
    std::vector<Laag> lagen;
    double maat=1;
    P drie(Q q,double z) const { return e1*q.x+e2*q.y+a*z; }
    P richting(Q q) const { return e1*q.x+e2*q.y; }
    Q twee(P p) const { return {vrij11::dot(p,e1),vrij11::dot(p,e2)}; }
    double hoogte(P p) const { return vrij11::dot(p,a); }
};
Lagen lagen_uit(const Romp&,const P* as=nullptr); // as: opgelegde as (lossing)
// De laag op hoogte z (zijde -1: net eronder, +1: net erboven); -1 buiten het lichaam.
int laag_op(const Lagen&,double z,int zijde,double tol);

// Een doorsnede-uitdrukking: per hoogte kandidaatelementen met een voortbrenger, een lidmaatschap,
// en per voortbrenger het element op elke hoogte en zijn drager in de ruimte.
struct Uitdr {
    virtual ~Uitdr()=default;
    double proefmaat=1e-7; // afstand van de proefpunten naast een stuk
    virtual void rauw(double z,int zijde,std::vector<El>& uit) const=0;
    virtual bool in(Q x,double z,int zijde) const=0;
    // Ligt het stuk van t0 tot t1 van een kandidaat op de rand? +1 gebied links, -1 rechts, 0 niet.
    virtual int rand(const El& e,double t0,double t1,double z,int zijde) const;
    virtual El element(long long sleutel,double z) const=0;
    virtual Drager drager(long long sleutel) const=0;
    virtual void hoogtes(std::vector<double>& uit) const=0;
};
// Afstandsblad: lagen gegroeid (krimp = false) of het complement gegroeid en dan omgekeerd.
std::unique_ptr<Uitdr> afstand_blad(const Lagen&,double d,bool krimp,int blad);
std::unique_ptr<Uitdr> lichaam_blad(const Lagen&,int blad);
std::unique_ptr<Uitdr> verschil(std::unique_ptr<Uitdr> a,std::unique_ptr<Uitdr> b,int blad_b);
std::unique_ptr<Uitdr> lossing_blad(const Lagen&,const std::vector<char>& gekozen,double k,double z0,int blad);
// Gekozen wanden (per vlak van de romp) evenwijdig verschoven over d, of weggenomen (de buren verlengd).
std::unique_ptr<Uitdr> verschoven_blad(const Lagen&,const std::vector<char>& gekozen,double d,int blad);
std::unique_ptr<Uitdr> zonder_blad(const Lagen&,const std::vector<char>& gekozen,int blad);
// De romp van een uitdrukking (doorsneden, gebeurtenissen, vlakken, naaien).
Romp bouw(const Uitdr&,const Lagen&);
}
