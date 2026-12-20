// Proef van de Allplan-pariteit (concrete.h, sectie Allplan-pariteit): elke functie tegen een
// onafhankelijke controle (gesloten formule of fijne numerieke integratie).
//   wkern_pariteit_proef [uitmap]   schrijft per geval <naam>.step en een lijst pariteit.json in uitmap
// Eindigt met code 1 bij een afwijking. Twee runs moeten bit voor bit dezelfde uitvoer geven.
#include "concrete.h"
#include "concrete_pariteit.h"
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <functional>
#include <string>
#include <vector>

using namespace concrete;

namespace {
const double pi=3.14159265358979323846;
int fouten=0,gevallen=0;
std::string map;
std::string lijst; // pariteit.json

void vergelijk(const std::string& wat,double kern,double formule,double grens) {
    const double rel=formule!=0?std::abs(kern-formule)/std::abs(formule):std::abs(kern);
    const bool ok=rel<=grens;
    if (!ok) ++fouten;
    std::printf("  %-44s kern %.12g  controle %.12g  rel %.2e %s\n",wat.c_str(),kern,formule,rel,ok?"ok":"AFWIJKING");
}
void waar(const std::string& wat,bool b) {
    if (!b) ++fouten;
    std::printf("  %-44s %s\n",wat.c_str(),b?"ok":"AFWIJKING");
}
// STEP en een regel in pariteit.json: de verwachte inhoud (of oppervlakte bij open vlakken) voor de OCCT-toets.
void step(const std::string& naam,const Lichaam& l,double volume,double opp=0) {
    if (map.empty()) return;
    const std::string pad=map+"/"+naam+".step";
    l.schrijf_step(pad);
    char b[400];
    std::snprintf(b,sizeof b,"%s{\"naam\":\"%s\",\"step\":\"%s.step\",\"open\":%s,\"volume\":%.17g,\"oppervlakte\":%.17g}",
                  lijst.empty()?"":",\n",naam.c_str(),naam.c_str(),is_open(l)?"true":"false",volume,opp);
    lijst+=b;
}
void geval(const std::string& naam,const std::function<void()>& f) {
    ++gevallen;
    std::printf("%s\n",naam.c_str());
    const auto t0=std::chrono::steady_clock::now();
    try { f(); }
    catch (const std::exception& e) { ++fouten; std::printf("  FOUT: %s\n",e.what()); }
    const double ms=std::chrono::duration<double,std::milli>(std::chrono::steady_clock::now()-t0).count();
    std::fprintf(stderr,"%-28s %8.1f ms\n",naam.c_str(),ms);
}
double inhoud(const std::vector<Lichaam>& d) { double v=0; for (auto& x:d) v+=x.massa().volume; return v; }
// Een cilinder (as y, straal r, lengte L) vlak voor vlak met de bouwer, zoals een ingelezen lichaam (Parasolid,
// STEP): twee cirkelribben, twee vlakke kopvlakken en een mantel. Zo'n lichaam gaat door de algemene B-rep.
Lichaam bouwer_cilinder(double r,double L) {
    Bouwer b;
    const int p0=b.hoekpunt({r,0,0}),p1=b.hoekpunt({r,L,0});
    RibbeVorm c0;
    c0.soort=RibbeVorm::cirkel; c0.o={0,0,0}; c0.as={0,1,0}; c0.straal=r;
    RibbeVorm c1=c0;
    c1.o={0,L,0};
    const int e0=b.ribbe(p0,p0,c0),e1=b.ribbe(p1,p1,c1);
    DragerVorm v0,v1,m;
    v0.o={0,0,0}; v0.as={0,-1,0};
    v1.o={0,L,0}; v1.as={0,1,0};
    m.soort=VlakSoort::cilinder; m.o={0,0,0}; m.as={0,1,0}; m.x={1,0,0}; m.straal=r;
    const int f0=b.vlak(v0),f1=b.vlak(v1),f2=b.vlak(m);
    b.lus(f0,{-e0}); b.lus(f1,{e1}); b.lus(f2,{e0}); b.lus(f2,{-e1});
    return b.klaar();
}
// Een halve bol (y <= 0, straal r) vlak voor vlak met de bouwer, zoals Parasolid haar geeft: twee hoekpunten op de
// randcirkel (0, 0, -r) en (0, 0, r), twee halve cirkels, een bolvlak en een vlak vlak.
Lichaam bouwer_halve_bol(double r) {
    Bouwer b;
    const int p0=b.hoekpunt({0,0,-r}),p1=b.hoekpunt({0,0,r});
    RibbeVorm c1,c2;
    c1.soort=c2.soort=RibbeVorm::cirkel; c1.straal=c2.straal=r;
    c1.as={0,1,0}; c2.as={0,-1,0};
    const int e1=b.ribbe(p1,p0,c1),e2=b.ribbe(p1,p0,c2);
    DragerVorm bol,vlak;
    bol.soort=VlakSoort::bol; bol.as={0,-1,0}; bol.x={1,0,0}; bol.straal=r;
    vlak.as={0,-1,0};
    const int f0=b.vlak(bol,true),f1=b.vlak(vlak,false);
    b.lus(f0,{-e1,e2}); b.lus(f1,{e1,-e2});
    return b.klaar();
}
// Een halve cilinder (straal r, hoogte h, y >= 0, as z) met een cilindervlak zonder lap (nurbs::Lichaam::cilinder:
// middelpunt, as en straal), zoals de lezer van .brep-bestanden van OCCT hem maakt.
Lichaam halve_cilinder_zonder_lap(double r,double h) {
    namespace nb=wkern::nurbs;
    using NP=wkern::vrij11::P;
    const NP A{r,0,0},B{r,0,h},C{-r,0,h},D{-r,0,0},z{0,0,1};
    const auto boven=wkern::rolbal::boog({0,0,h},z,B,C),onder=wkern::rolbal::boog({0,0,0},z,A,D);
    nb::Lichaam g;
    g.cilinder({0,0,0},z,r,{onder,nb::lijn(D,C),nb::keer(boven),nb::lijn(B,A)},false);
    g.vlak({nb::lijn(A,B),nb::lijn(B,C),nb::lijn(C,D),nb::lijn(D,A)});
    g.vlak({boven,nb::lijn(C,B)});
    g.vlak({nb::lijn(A,D),nb::keer(onder)});
    return pariteit::vrij_lichaam(std::move(g));
}
Lichaam stadion(double L,double r,double h) {
    // Stadion in het xy-vlak, van z = h naar beneden geëxtrudeerd (de kern extrudeert langs -(u x v)).
    Schets s{{0,0,h},{1,0,0},{0,1,0},{}};
    s.lijn(0,-r).boog(L,-r,r).lijn(L,r).boog(0,r,r);
    return Lichaam::extrusie(s,h);
}
}

int main(int argc,char** argv) {
    if (argc>1) map=argv[1];
    // ------------------------------------------------------------------ bouwen
    geval("piramidestomp",[]{
        const double L=40,B=30,H=20,s=5;
        const auto l=piramidestomp({1,2,3},{1,0,0},{0,1,0},L,B,H,s);
        const double V=H/6*(L*B+(L-2*s)*(B-2*s)+4*(L-s)*(B-s));
        vergelijk("inhoud (prismatoïde)",l.massa().volume,V,1e-12);
        step("piramidestomp",l,V);
    });
    geval("omwenteling_deel",[]{
        // Rechthoek r 6..10, z 0..4 in het xz-vlak, 90 graden om z.
        Schets s{{0,0,0},{1,0,0},{0,0,1},{}};
        s.lijn(6,0).lijn(10,0).lijn(10,4).lijn(6,4);
        const auto l=omwenteling(s,{0,0,0},{0,0,1},90);
        const double V=pi*(100-36)*4/4;
        vergelijk("inhoud kwart ring",l.massa().volume,V,1e-9);
        step("omwenteling_deel",l,V);
    });
    geval("omwenteling_bol",[]{
        // Halve schijf (straal 5) in het xz-vlak om z: volle omwenteling (twee halve verenigd).
        Schets s{{0,0,0},{1,0,0},{0,0,1},{}};
        s.lijn(0,-5).boog(0,5,5);
        const auto l=omwenteling(s,{0,0,0},{0,0,1},360);
        const double V=4*pi*125/3;
        vergelijk("inhoud bol",l.massa().volume,V,1e-9);
        vergelijk("oppervlakte bol",l.massa().oppervlakte,4*pi*25,1e-9);
        step("omwenteling_bol",l,V);
        const auto d=omwenteling(s,{0,0,0},{0,0,1},270);
        vergelijk("inhoud driekwart bol",d.massa().volume,V*.75,1e-9);
    });
    geval("loft_met_gat",[]{
        auto vk=[](double z,double a){ return Schets::rechthoek({-a/2,-a/2,z},{1,0,0},{0,1,0},a,a); };
        const auto l=loft({vk(0,10),vk(10,10)},{vk(0,6),vk(10,6)});
        vergelijk("inhoud koker",l.massa().volume,(100-36)*10,1e-12);
        step("loft_met_gat",l,(100-36)*10);
    });

    geval("railveeg",[]{
        // Eén rail: een schijf (straal 2, vlak z = 0) evenwijdig langs een kubische Bézier die 10 stijgt:
        // elke horizontale snede is de verschoven schijf, inhoud pi r^2 * 10 (Cavalieri).
        const double r=2;
        Pad cirkel{Kromme::boog({0,0,0},{0,0,1},{r,0,0},180),Kromme::boog({0,0,0},{0,0,1},{-r,0,0},180)};
        Pad rail{Kromme::spline(3,{{r,0,0},{5,0,3},{8,3,6},{10,5,10}})};
        const auto a=railveeg(cirkel,rail);
        vergelijk("één rail: inhoud",a.massa().volume,pi*r*r*10,1e-9);
        step("railveeg_een",a,pi*r*r*10);
        // Twee rails die uiteenlopen: afgeknotte kegel (gelijkmatig geschaald) of elliptische stomp (gerekt).
        const double R=5,L=20;
        Pad c2{Kromme::boog({0,0,0},{1,0,0},{0,-r,0},180),Kromme::boog({0,0,0},{1,0,0},{0,r,0},180)};
        const Pad r1=polylijn({{0,-r,0},{L,-R,0}}),r2=polylijn({{0,r,0},{L,R,0}});
        const auto k=railveeg(c2,r1,r2,true);
        vergelijk("twee rails, geschaald: kegelstomp",k.massa().volume,pi*L/3*(r*r+r*R+R*R),1e-9);
        step("railveeg_twee",k,pi*L/3*(r*r+r*R+R*R));
        const auto e=railveeg(c2,r1,r2,false);
        vergelijk("twee rails, gerekt: elliptische stomp",e.massa().volume,pi*r*(r+R)/2*L,1e-9);
    });
    geval("veeg_langs",[]{
        // Schijf (straal 2) meedraaiend langs een kwartcirkel met straal 10: een kwart torus (Pappus).
        const double r=2,R=10;
        Pad cirkel{Kromme::boog({R,0,0},{0,1,0},{R+r,0,0},180),Kromme::boog({R,0,0},{0,1,0},{R-r,0,0},180)};
        Pad pad{Kromme::boog({0,0,0},{0,0,1},{R,0,0},90)};
        const auto t=veeg_langs(cirkel,pad);
        vergelijk("kwart torus: inhoud",t.massa().volume,pi*r*r*R*pi/2,1e-9);
        vergelijk("kwart torus: oppervlakte",t.massa().oppervlakte,2*pi*r*R*pi/2+2*pi*r*r,1e-9);
        step("veeg_langs",t,pi*r*r*R*pi/2);
        // Het pad moet bij het profiel beginnen: een profiel 5 mm ernaast (in zijn vlak) of 1 mm voor zijn vlak weigert
        // met de afstand in de reden (vroeger: stil een ander lichaam).
        auto weigert=[&](const Pad& p,const char* deel) {
            try { veeg_langs(p,pad); return false; }
            catch (const Fout& e) { std::printf("    %s\n",e.what()); return std::string(e.what()).find(deel)!=std::string::npos; }
        };
        Pad ernaast{Kromme::boog({R+5,0,0},{0,1,0},{R+5+r,0,0},180),Kromme::boog({R+5,0,0},{0,1,0},{R+5-r,0,0},180)};
        Pad ervoor{Kromme::boog({R,-1,0},{0,1,0},{R+r,-1,0},180),Kromme::boog({R,-1,0},{0,1,0},{R-r,-1,0},180)};
        waar("pad begint buiten het profiel: weigert",weigert(ernaast,"buiten het profiel"));
        waar("pad begint naast het vlak van het profiel: weigert",weigert(ervoor,"vlak van het profiel"));
    });

    // ------------------------------------------------------------------ booleans met lijsten, delen
    geval("booleans_lijst",[]{
        std::vector<Lichaam> gaten;
        for (int i=0;i<3;++i) gaten.push_back(Lichaam::cilinder({10.+20*i,10,-1},{0,0,1},4,12));
        const auto l=verschil(Lichaam::blok({0,0,0},{60,20,10}),gaten);
        const double V=60*20*10-3*pi*16*10;
        vergelijk("blok min drie cilinders",l.massa().volume,V,1e-12);
        const auto u=vereniging(Lichaam::blok({0,0,0},{10,10,10}),{Lichaam::blok({5,0,0},{10,10,10}),Lichaam::blok({0,5,0},{10,10,10})});
        vergelijk("vereniging van drie blokken",u.massa().volume,2000,1e-12);
        const auto s=doorsnede(Lichaam::blok({0,0,0},{10,10,10}),{Lichaam::bol({5,5,5},6),Lichaam::blok({0,0,0},{10,10,5})});
        vergelijk("doorsnede met lijst (halve bol-blok)",s.massa().volume,
                  [&]{ // blok 10 x 10 x 5 binnen de bol van straal 6: helft van (bol min zes kappen h = 1)
                       const double kap=pi*1*1*(3*6-1)/3; return (4*pi*216/3-6*kap)/2; }(),1e-9);
        step("booleans_lijst",l,V);
    });
    geval("delen_losse_lichamen",[]{
        // Twee losse stukken (algemene B-rep: een stadion en een verschoven kopie) als één lichaam.
        const auto a=stadion(20,5,10);
        const auto u=a.vereniging(a.verschoven({0,40,0}));
        const double V1=(20*10+pi*25)*10;
        vergelijk("vereniging van losse stukken",u.massa().volume,2*V1,1e-9);
        const auto d=delen(u);
        waar("twee delen",d.size()==2);
        vergelijk("inhoud van de delen",inhoud(d),2*V1,1e-9);
        step("delen_losse_lichamen",u,2*V1);
    });
    geval("delen_holte",[]{
        // Stadion min een kleiner stadion helemaal erbinnen: één deel met een holte.
        const auto a=stadion(20,5,10),b=stadion(10,2,4).verschoven({5,0,3});
        const auto h=a.verschil(b);
        const double V=(20*10+pi*25)*10-(10*4+pi*4)*4;
        vergelijk("inhoud met holte",h.massa().volume,V,1e-9);
        const auto d=delen(h);
        waar("één deel",d.size()==1);
        step("delen_holte",h,V);
    });

    // ------------------------------------------------------------------ snijden
    geval("snijd_met_vlak_exact",[]{
        // Bol (exacte kern) door een schuin vlak op afstand 2 van het middelpunt: kap pi h^2 (3r - h)/3.
        const double r=5,a=2,h=r-a;
        const P n{1/std::sqrt(3.),1/std::sqrt(3.),1/std::sqrt(3.)};
        const auto [voor,achter]=snijd_met_vlak(Lichaam::bol({1,2,3},r),{1+a*n.x,2+a*n.y,3+a*n.z},n);
        const double kap=pi*h*h*(3*r-h)/3;
        vergelijk("kap voor het vlak",voor.massa().volume,kap,1e-9);
        vergelijk("rest achter het vlak",achter.massa().volume,4*pi*r*r*r/3-kap,1e-9);
        step("snijd_met_vlak_voor",voor,kap);
        step("snijd_met_vlak_achter",achter,4*pi*r*r*r/3-kap);
        const auto [x,y]=snijd_met_vlak(Lichaam::bol({0,0,0},1),{0,0,5},{0,0,1});
        waar("vlak naast het lichaam: een lege kant",x.leeg() && !y.leeg());
    });
    geval("snijd_met_vlak_u",[]{
        // U-vormige plaat (algemene B-rep) dwars door beide benen gesneden: drie stukken.
        Schets s{{0,0,10},{1,0,0},{0,1,0},{}};
        s.lijn(0,0).lijn(30,0).lijn(30,40).lijn(20,40).lijn(20,10).lijn(10,10).lijn(10,40).lijn(0,40);
        const auto u=Lichaam::extrusie(s,10);
        const auto [voor,achter]=snijd_met_vlak(u,{0,25,0},{0,1,0});
        vergelijk("benen voor het vlak",voor.massa().volume,2*10*15*10,1e-12);
        vergelijk("rest achter het vlak",achter.massa().volume,30*40*10-10*30*10-2*10*15*10,1e-12);
        waar("voor: twee delen",delen(voor).size()==2);
        step("snijd_met_vlak_u",voor,2*10*15*10);
    });
    geval("snijd_met_vlakken",[]{
        // Blok [0,10]^2 x [-5,5] gesneden met een bilineaire lap (Coons uit vier lijnen) die er helemaal door gaat.
        const double z00=-1,z10=2,z11=0.5,z01=1;
        const auto lap=lappen_uit_randen({polylijn({{-1,-1,z00},{11,-1,z10},{11,11,z11},{-1,11,z01}},true)});
        waar("één open lap",lap.size()==1 && is_open(lap[0]));
        const auto st=snijd_met_vlakken(Lichaam::blok({0,0,-5},{10,10,10}),lap[0]);
        // Hoogte boven het blok in (x, y): bilineair; inhoud onder de lap = 100 * (gemiddelde hoogte + 5).
        auto z=[&](double x,double y){ const double u=(x+1)/12,v=(y+1)/12;
                                       return (1-u)*(1-v)*z00+u*(1-v)*z10+u*v*z11+(1-u)*v*z01; };
        const double onder=100*((z(0,0)+z(10,0)+z(10,10)+z(0,10))/4+5);
        waar("twee stukken",st.size()==2);
        vergelijk("onder de lap",st.at(0).massa().volume,onder,1e-9);
        vergelijk("boven de lap",st.at(1).massa().volume,1000-onder,1e-9);
        step("snijd_met_vlakken_onder",st.at(0),onder);
        step("lap_bilineair",lap[0],0,lap[0].massa().oppervlakte);
    });

    // ------------------------------------------------------------------ open vlakken
    geval("vlakstuk",[]{
        Pad cirkel{Kromme::boog({0,0,0},{0,0,1},{5,0,0},180),Kromme::boog({0,0,0},{0,0,1},{-5,0,0},180)};
        const auto v=vlakstuk(cirkel,{polylijn({{-1,-1,0},{1,-1,0},{1,1,0},{-1,1,0}},true)});
        waar("open",is_open(v));
        vergelijk("oppervlakte schijf met vierkant gat",v.massa().oppervlakte,pi*25-4,1e-13);
        step("vlakstuk",v,0,pi*25-4);
    });
    geval("lap_uit_randen",[]{
        // Zadel uit vier rechte randen: oppervlakte tegen een fijne middelpuntregel op de bilineaire vorm.
        const P a{0,0,0},b{10,0,3},c{10,10,0},d{0,10,3};
        const auto l=lappen_uit_randen({polylijn({a,b,c,d},true)}).at(0);
        double A=0;
        const int N=2000;
        for (int i=0;i<N;++i) for (int j=0;j<N;++j) {
            const double u=(i+.5)/N,v=(j+.5)/N;
            P su,sv;
            su.x=(1-v)*(b.x-a.x)+v*(c.x-d.x); su.y=(1-v)*(b.y-a.y)+v*(c.y-d.y); su.z=(1-v)*(b.z-a.z)+v*(c.z-d.z);
            sv.x=(1-u)*(d.x-a.x)+u*(c.x-b.x); sv.y=(1-u)*(d.y-a.y)+u*(c.y-b.y); sv.z=(1-u)*(d.z-a.z)+u*(c.z-b.z);
            const double nx=su.y*sv.z-su.z*sv.y,ny=su.z*sv.x-su.x*sv.z,nz=su.x*sv.y-su.y*sv.x;
            A+=std::sqrt(nx*nx+ny*ny+nz*nz)/N/N;
        }
        vergelijk("oppervlakte zadel (middelpuntregel 2000^2)",l.massa().oppervlakte,A,1e-6);
        step("lap_uit_randen",l,0,A);
    });

    // ------------------------------------------------------------------ vlakbewerkingen
    geval("inprenten",[]{
        const auto b=Lichaam::blok({0,0,0},{20,20,10});
        const int boven=b.vlak_bij({10,10,10});
        Pad cirkel{Kromme::boog({10,10,10},{0,0,1},{14,10,10},180),Kromme::boog({10,10,10},{0,0,1},{6,10,10},180)};
        const auto r=inprenten(b,{boven},cirkel);
        waar("één vlak meer",r.lichaam.aantal_vlakken()==b.aantal_vlakken()+1);
        waar("twee nieuwe vlakken",r.nieuwe_vlakken.size()==2);
        vergelijk("inhoud ongewijzigd",r.lichaam.massa().volume,4000,1e-12);
        vergelijk("oppervlakte ongewijzigd",r.lichaam.massa().oppervlakte,2*(400+200+200),1e-12);
        double schijf=0;
        for (int f:r.nieuwe_vlakken) { const P p=r.lichaam.punt_in_vlak(f); if (std::hypot(p.x-10,p.y-10)<4) schijf=1; }
        waar("een nieuw vlak binnen de cirkel",schijf==1);
        step("inprenten",r.lichaam,4000);
        // Een open lijn van rand tot rand op een zijvlak.
        const int voor=b.vlak_bij({10,0,5});
        const auto r2=inprenten(b,{voor},polylijn({{5,0,0},{15,0,10}}));
        waar("lijn: zijvlak in twee",r2.lichaam.aantal_vlakken()==b.aantal_vlakken()+1);
        vergelijk("lijn: inhoud ongewijzigd",r2.lichaam.massa().volume,4000,1e-12);
    });
    geval("schil_2_5d",[]{
        // Stadion (algemene B-rep), bovenvlak open, wand 1.
        const double L=20,r=5,h=10,t=1;
        const auto a=stadion(L,r,h);
        const auto s=schil(a,{a.vlak_bij({10,0,h})},t);
        const double V=(L*2*r+pi*r*r)*h-(L*2*(r-t)+pi*(r-t)*(r-t))*(h-t);
        vergelijk("inhoud schaal",s.massa().volume,V,1e-9);
        step("schil_2_5d",s,V);
    });
    geval("vlakken_verschoven",[]{
        // Exacte kern: bovenvlak van een blok met boring omhoog.
        const auto b=Lichaam::blok({0,0,0},{40,30,10})-Lichaam::cilinder({20,15,-1},{0,0,1},5,12);
        const auto x=vlakken_verschoven(b,{b.vlak_bij({5,5,10})},6);
        vergelijk("exact: bovenvlak +6",x.massa().volume,(40*30-pi*25)*16,1e-12);
        // Algemene B-rep. Een kogelvorm: rechthoek x 0..20, y -5..5 met een boog (straal 8, niet rakend) als kop.
        const double h=10,R=8,c=20-std::sqrt(R*R-25);
        Schets s{{0,0,h},{1,0,0},{0,1,0},{}};
        s.lijn(0,-5).boog(20,-5,R).lijn(20,5).lijn(0,5);
        const auto a=Lichaam::extrusie(s,h);
        auto opp=[&](double Rk,double y0,double y1) { // x van 0 tot de boog met straal Rk om (c, 0), y van y0 tot y1
            auto F=[&](double y){ return c*y+(y*std::sqrt(Rk*Rk-y*y)+Rk*Rk*std::asin(y/Rk))/2; };
            return F(y1)-F(y0);
        };
        vergelijk("2,5D: inhoud kogelvorm",a.massa().volume,opp(R,-5,5)*h,1e-9);
        const auto y=vlakken_verschoven(a,{a.vlak_bij({10,-5,5})},2);
        vergelijk("2,5D: zijwand +2 (snijdt de boog opnieuw)",y.massa().volume,opp(R,-7,5)*h,1e-9);
        const auto z=vlakken_verschoven(a,{a.vlak_bij({c+R,0,5})},2);
        vergelijk("2,5D: boog +2 (straal 10)",z.massa().volume,opp(R+2,-5,5)*h,1e-9);
        const auto k=vlakken_verschoven(a,{a.vlak_bij({10,0,h})},3);
        vergelijk("2,5D: bovenkap +3",k.massa().volume,opp(R,-5,5)*(h+3),1e-9);
        const auto p=stadion(20,5,10)-Lichaam::cilinder({10,0,-1},{0,0,1},2,12);
        const auto q=vlakken_verschoven(p,{p.vlak_bij({12,0,5})},-1);
        vergelijk("2,5D: boring wijder (wand -1)",q.massa().volume,(200+pi*25-pi*9)*10,1e-9);
        step("vlakken_verschoven",z,opp(R+2,-5,5)*h);
    });
    geval("vlakken_weg",[]{
        // Exacte kern: afronding van een blokribbe weg.
        const auto b=Lichaam::blok({0,0,0},{20,10,10});
        const auto rb=b.afgerond({b.ribbe_bij({20,5,10})},2);
        const auto x=vlakken_weg(rb,{rb.vlak_bij({19.2,5,9.6})});
        vergelijk("exact: afronding weg",x.massa().volume,2000,1e-12);
        // Algemene B-rep: rechthoek met afgeronde hoek (staand), afronding weg; plaat met boring, boring weg.
        Schets s{{0,0,10},{1,0,0},{0,1,0},{}};
        s.lijn(0,0).lijn(30,0).boog(30,15,5).lijn(25,20).lijn(0,20);
        const auto a=Lichaam::extrusie(s,10);
        const auto y=vlakken_weg(a,{a.vlak_bij({30-5+5/std::sqrt(2.),15+5/std::sqrt(2.),5})});
        vergelijk("2,5D: staande afronding weg",y.massa().volume,30*20*10,1e-9);
        const auto p=stadion(20,5,10)-Lichaam::cilinder({10,0,-1},{0,0,1},2,12);
        const auto z=vlakken_weg(p,{p.vlak_bij({12,0,5})});
        vergelijk("2,5D: boring weg",z.massa().volume,(200+pi*25)*10,1e-9);
        step("vlakken_weg",y,30*20*10);
    });

    // ------------------------------------------------------------------ vragen
    geval("dichtste_punt_en_normaal",[]{
        const auto bol=Lichaam::bol({1,2,3},5);
        const auto v=dichtste_punt(bol,{11,2,3});
        vergelijk("afstand tot de bol",v.afstand,5,1e-12);
        vergelijk("voetpunt x",v.punt.x,6,1e-12);
        const P n=normaal(bol,{1,9,3});
        vergelijk("normaal y",n.y,1,1e-12);
        const auto blok=Lichaam::blok({0,0,0},{10,10,10});
        vergelijk("afstand tot een ribbe",dichtste_punt(blok,{13,5,14}).afstand,5,1e-12);
        vergelijk("afstand tot een hoek",dichtste_punt(blok,{11,12,12}).afstand,3,1e-12);
        vergelijk("afstand binnen",dichtste_punt(blok,{5,5,8}).afstand,2,1e-12);
        const auto st=stadion(20,5,10);
        vergelijk("algemene B-rep: tot de ronde kop",dichtste_punt(st,{20+8*.6,8*.8,5}).afstand,3,1e-10);
    });
    geval("straal",[]{
        const auto c=Lichaam::cilinder({0,0,0},{0,0,1},1,2);
        const auto t=straal(c,{0,-3,0},{1,3,1});
        waar("raak",t.raak);
        vergelijk("punt x (Allplan-voorbeeld 0,8)",t.punt.x,0.8,1e-12);
        vergelijk("punt y (-0,6)",t.punt.y,-0.6,1e-12);
        vergelijk("normaal x (0,8)",t.normaal.x,0.8,1e-12);
        const auto m=straal(c,{0,0,1},{0,0,1});
        vergelijk("van binnen naar het deksel",m.punt.z,2,1e-12);
        waar("mis",!straal(c,{5,5,5},{1,0,0}).raak);
    });
    geval("kies_ribben",[]{
        // Een schuine straal langs een blok; de ribben binnen de zoekstraal tegen een onafhankelijke rekening
        // (de twaalf ribben als lijnstukken, afstand tot de rechte fijn bemonsterd).
        const auto b=Lichaam::blok({0,0,0},{10,10,10});
        const P o{12,-3,4},d{-0.3,1,0.2};
        const double zoek=2.5;
        const auto k=kies_ribben(b,o,d,zoek);
        const double ld=std::sqrt(d.x*d.x+d.y*d.y+d.z*d.z);
        auto tot_lijn=[&](P p){ const P x{p.x-o.x,p.y-o.y,p.z-o.z}; const double t=(x.x*d.x+x.y*d.y+x.z*d.z)/(ld*ld);
                               return std::sqrt(std::pow(x.x-t*d.x,2)+std::pow(x.y-t*d.y,2)+std::pow(x.z-t*d.z,2)); };
        std::vector<double> verwacht;
        for (int as=0;as<3;++as) for (int i=0;i<2;++i) for (int j=0;j<2;++j) {
            double best=1e300;
            for (int n=0;n<=200000;++n) {
                double c[3];
                c[as]=10.*n/200000; c[(as+1)%3]=10.*i; c[(as+2)%3]=10.*j;
                best=std::min(best,tot_lijn({c[0],c[1],c[2]}));
            }
            if (best<=zoek) verwacht.push_back(best);
        }
        std::sort(verwacht.begin(),verwacht.end());
        waar("aantal ribben binnen de zoekstraal",k.size()==verwacht.size() && !k.empty());
        for (std::size_t i=0;i<k.size() && i<verwacht.size();++i) vergelijk("afstand ribbe "+std::to_string(i),k[i].afstand,verwacht[i],1e-6);
    });
    geval("grenzen",[]{
        // Torus (cirkel om een schuine as, algemene B-rep): uitersten R sqrt(1 - a_k^2) + r rond het midden.
        const double R=10,r=2;
        const P as{0,0.6,0.8};
        const P x{1,0,0};
        Schets s{{R,0,0},{0,0.6,0.8},{1,0,0},{}};
        s.boog(0,-r,r).boog(0,r,r);
        const auto t=omwenteling(s,{0,0,0},as,360);
        vergelijk("torus inhoud",t.massa().volume,2*pi*pi*R*r*r,1e-9);
        const Doos d=grenzen(t);
        vergelijk("torus x-max",d.hoog.x,R+r,1e-12);
        vergelijk("torus y-max",d.hoog.y,R*std::sqrt(1-as.y*as.y)+r*std::sqrt(1.),1e-12);
        vergelijk("torus z-min",d.laag.z,-(R*std::sqrt(1-as.z*as.z)+r),1e-12);
        const auto c=Lichaam::cilinder({0,0,0},{1,1,0},3,10);
        const Doos e=grenzen(c);
        vergelijk("schuine cilinder x-max",e.hoog.x,10/std::sqrt(2.)+3/std::sqrt(2.),1e-12);
        vergelijk("schuine cilinder z-max",e.hoog.z,3,1e-12);
        const Doos p=grenzen(Lichaam::blok({0,0,0},{10,20,30}),{1/std::sqrt(2.),1/std::sqrt(2.),0},{-1/std::sqrt(2.),1/std::sqrt(2.),0},{0,0,1});
        vergelijk("blok in gedraaide assen",p.hoog.x,30/std::sqrt(2.),1e-12);
    });
    geval("botsen_en_snijden",[]{
        const auto a=Lichaam::blok({0,0,0},{10,10,10});
        waar("overlap: botsen",botsen(a,Lichaam::blok({5,5,5},{10,10,10})));
        waar("raken langs een vlak: niet botsen",!botsen(a,Lichaam::blok({10,0,0},{10,10,10})));
        waar("raken langs een vlak: wel snijden",snijden(a,Lichaam::blok({10,0,0},{10,10,10})));
        waar("los: niet snijden",!snijden(a,Lichaam::blok({11,0,0},{10,10,10})));
        const auto s=stadion(20,5,10);
        waar("algemene B-rep: overlap",botsen(s,Lichaam::bol({25,0,5},2)));
        waar("algemene B-rep: raken bol",!botsen(s,Lichaam::bol({27,0,5},2)) && snijden(s,Lichaam::bol({27,0,5},2)));
        waar("algemene B-rep: los",!snijden(s,Lichaam::bol({28,0,5},2)));
    });

    geval("vlak_los_spiegelen_schalen",[]{
        const auto b=Lichaam::blok({0,0,0},{10,20,30})-Lichaam::cilinder({5,10,-1},{0,0,1},3,32);
        const auto v=vlak_los(b,b.vlak_bij({5,1,30}));
        vergelijk("bovenvlak los: oppervlakte",v.massa().oppervlakte,200-pi*9,1e-13);
        const double V=6000-pi*9*30;
        const auto m=gespiegeld(b,{20,0,0},{1,1,0});
        vergelijk("gespiegeld: inhoud",m.massa().volume,V,1e-12);
        // Zwaartepunt (5, 10, 15) gespiegeld in x + y = 20: (10, 15, 15).
        vergelijk("gespiegeld: zwaartepunt x",m.massa().zwaartepunt.x,10,1e-6);
        const auto k=geschaald(b,2.5,{1,2,3});
        vergelijk("geschaald: inhoud",k.massa().volume,V*2.5*2.5*2.5,1e-12);
        step("gespiegeld",m,V);
        step("geschaald",k,V*2.5*2.5*2.5);
    });
    geval("ligging_hoekpunten",[]{
        const auto b=Lichaam::blok({0,0,0},{10,10,10});
        waar("binnen",ligging(b,{5,5,5})==-1);
        waar("op de rand",ligging(b,{5,5,10})==0);
        waar("buiten",ligging(b,{5,5,11})==1);
        const auto h=kies_hoekpunten(b,{10,10,20},{0,0,-1},0.1);
        waar("twee hoekpunten op de straal",h.size()==2);
    });

    // ------------------------------------------------------------------ net en B-rep
    geval("veelvlak",[]{
        const auto b=Lichaam::blok({0,0,0},{10,20,30});
        const auto v=veelvlak(b);
        waar("blok: 8 punten, 6 vlakken",v.punten.size()==8 && v.vlakken.size()==6);
        const auto t=uit_veelvlak(v);
        vergelijk("terug: inhoud",t.massa().volume,6000,1e-14);
        waar("terug: 6 vlakken",t.aantal_vlakken()==6);
        // L-vorm uit driehoeken: vlakke buren worden één vlak, de inhoud is exact die van het net.
        Veelvlak l;
        const double q[12][3]={{0,0,0},{20,0,0},{20,10,0},{10,10,0},{10,30,0},{0,30,0},
                               {0,0,5},{20,0,5},{20,10,5},{10,10,5},{10,30,5},{0,30,5}};
        for (auto& x:q) l.punten.push_back({x[0],x[1],x[2]});
        l.vlakken={{0,3,1},{1,3,2},{0,5,3},{3,5,4},{6,7,9},{7,8,9},{6,9,11},{9,10,11},
                   {0,1,7},{0,7,6},{1,2,8},{1,8,7},{2,3,9},{2,9,8},{3,4,10},{3,10,9},{4,5,11},{4,11,10},{5,0,6},{5,6,11}};
        const auto lb=uit_veelvlak(l);
        vergelijk("L-vorm: inhoud",lb.massa().volume,(20*10+10*20)*5,1e-14);
        waar("L-vorm: 8 vlakken",lb.aantal_vlakken()==8);
        step("veelvlak_l",lb,(20*10+10*20)*5);
        // Een cilinder als net en terug: de inhoud van het net, exact.
        const auto c=Lichaam::cilinder({0,0,0},{0,0,1},5,10);
        const auto cv=veelvlak(c);
        double V=0;
        for (auto& f:cv.vlakken) for (std::size_t i=1;i+1<f.size();++i) {
            const P a=cv.punten[std::size_t(f[0])],bq=cv.punten[std::size_t(f[i])],cq=cv.punten[std::size_t(f[i+1])];
            V+=(a.x*(bq.y*cq.z-bq.z*cq.y)-a.y*(bq.x*cq.z-bq.z*cq.x)+a.z*(bq.x*cq.y-bq.y*cq.x))/6;
        }
        const auto cb=uit_veelvlak(cv);
        vergelijk("cilindernet: inhoud van het net",cb.massa().volume,V,1e-12);
        vergelijk("cilindernet: dicht bij de cilinder",V,pi*250,2e-2);
    });

    // ------------------------------------------------------------------ robuust (docs/ROBUUST.md)
    // Een wand met een schuin gat: de mantel snijdt beide wandvlakken in een ellips. Inhoud van het gat in
    // de wand (Cavalieri): pi r² t / cos(hoek tussen as en wandnormaal). Het net van de viewport moet bouwen
    // (de ellipsranden werden bij het inlezen naast hun naad geknipt: een vak van lengte nul).
    geval("robuust_schuin_gat",[]{
        // Een open put (wanden 150) met het gat door de wand x = 0; de kap binnen ligt in de put.
        const double t=150,r=250;
        const auto put=Lichaam::blok({0,0,0},{2000,1500,1800})-Lichaam::blok({t,t,t},{1700,1200,1700});
        const double V0=2000.*1500*1800-1700.*1200*1650;
        const double assen[][3]={{5,0,0},{20,0,0},{30,0,0},{0,5,0},{0,20,0},{0,0,10},{0,0,20}};
        int i=0;
        for (auto& a:assen) {
            const double hz=a[0]*pi/180,hy=a[1]*pi/180,h2=a[2]*pi/180;
            P as{std::cos(hz)*std::cos(hy),std::sin(hy),std::sin(hz)*std::cos(hy)};
            if (h2!=0) as={std::cos(h2),std::sin(h2)*.6,std::sin(h2)*.8};
            const double c=as.x/std::sqrt(as.x*as.x+as.y*as.y+as.z*as.z);
            const auto w=put-Lichaam::cilinder({-300,750,900},as,r,800);
            const double V=V0-pi*r*r*t/c;
            char naam[64];
            std::snprintf(naam,sizeof naam,"gat %d: inhoud",i);
            vergelijk(naam,w.massa().volume,V,1e-12);
            const auto n=w.weergave(.5);
            double Vn=0;
            for (std::size_t k=0;k+2<n.driehoeken.size();k+=3) {
                auto q=[&](std::uint32_t j){ return P{n.punten[3*j],n.punten[3*j+1],n.punten[3*j+2]}; };
                const P A=q(n.driehoeken[k]),B=q(n.driehoeken[k+1]),C=q(n.driehoeken[k+2]);
                Vn+=(A.x*(B.y*C.z-B.z*C.y)-A.y*(B.x*C.z-B.z*C.x)+A.z*(B.x*C.y-B.y*C.x))/6;
            }
            std::snprintf(naam,sizeof naam,"gat %d: net van de viewport",i);
            vergelijk(naam,Vn,V,1e-3);
            if (i==0) step("robuust_schuin_gat",w,V);
            ++i;
        }
    });
    // Twee losse schuine staven (cilinder min een blok dat het einde schuin afsnijdt), verenigd: de inhoud
    // per staaf is pi r² maal de lengte van de as tot het snijvlak (het vlak snijdt de mantel rondom).
    geval("robuust_losse_staven",[]{
        const double r=15,h=1162.9425630903836;
        const P as{0.7747502219576794,0,0.6322674225171866};
        auto staaf=[&](double y) {
            return Lichaam::cilinder({55,y,15},as,r,h)-Lichaam::blok({925,-10,0},{400,750,1175});
        };
        const double V=pi*r*r*(925-55)/as.x;
        const auto a=staaf(15),b=staaf(215);
        vergelijk("staaf a: inhoud",a.massa().volume,V,1e-12);
        vergelijk("staaf b: inhoud",b.massa().volume,V,1e-12);
        waar("staaf b: net van de viewport",b.weergave(.5).driehoeken.size()==a.weergave(.5).driehoeken.size());
        const auto s=vereniging(a,{b});
        vergelijk("vereniging: inhoud",s.massa().volume,2*V,1e-9);
        waar("vereniging: twee delen",delen(s).size()==2);
        step("robuust_losse_staven",s,2*V);
    });
    // Een halve bol als bol doorsnede een blok dat haar raakt (vier zijden raken, het snijvlak gaat door het
    // middelpunt), het blok gedraaid zoals een script dat doet: as en hoek uit een matrix met cos 90° =
    // 6,1e-17. Inhoud 2/3 pi r³, oppervlakte 3 pi r².
    geval("robuust_halve_bol",[]{
        const double r=47,ruis=6.123233995736766e-17;
        const auto blok=Lichaam::blok({0,0,0},{2*r,2*r,r}).gedraaid({0,0,0},{-ruis,-1,-ruis},90)
                            .verschoven({-5.75583995599256e-15,-r,-r});
        const auto h=(Lichaam::bol({0,0,0},r)*blok).verschoven({650,0,690});
        const auto m=h.massa();
        vergelijk("inhoud",m.volume,2*pi*r*r*r/3,1e-13);
        vergelijk("oppervlakte",m.oppervlakte,3*pi*r*r,1e-13);
        const auto d=grenzen(h);
        vergelijk("grenzen x",d.hoog.x-d.laag.x,r,1e-13);
        step("robuust_halve_bol",h,2*pi*r*r*r/3);
    });
    // Een mof in het kopvlak van een koker: de snijder (loft van vierkanten, met een gat) heeft een doorsnede
    // precies in het kopvlak x = 0 van de koker; zijn ribben daar liggen in dat vlak. Inhoud: koker min de
    // afgeknotte piramide van x = 0 tot x = 30 (het deel voor x < 0 ligt buiten de koker), min het gat.
    geval("robuust_mof_in_kopvlak",[]{
        auto vierkant=[](double x,double h) { return polylijn({{x,-h,-h},{x,h,-h},{x,h,h},{x,-h,h}},true); };
        const double s0=40,s1=30,g=10,L=100,H=60,D=30;
        const auto koker=loft({vierkant(0,H),vierkant(L,H)},{});
        const auto mof=loft({vierkant(-20,s0),vierkant(0,s0),vierkant(D,s1)},{vierkant(-20,g),vierkant(0,g),vierkant(D,g)});
        const auto r=koker-mof;
        auto opp=[](double h){ return 4*h*h; };
        const double stomp=D/3*(opp(s0)+opp(s1)+std::sqrt(opp(s0)*opp(s1)));
        const double V=opp(H)*L-(stomp-opp(g)*D);
        vergelijk("inhoud",r.massa().volume,V,1e-12);
        waar("net van de viewport",!r.weergave(.5).driehoeken.empty());
        step("robuust_mof_in_kopvlak",r,V);
    });
    // Twee cilinders met gelijke straal waarvan de assen elkaar loodrecht snijden (roosterstaaf op een dwarse
    // staaf): de mantels snijden elkaar in twee ellipsen die elkaar kruisen waar ze raken. De staaf begint
    // op de as van de dwarse staaf en raakt het kopvlak y = 0 van die staaf langs een beschrijvende. Elk
    // lichaam met een tweede bewerking (een blok ver weg), zodat de vereniging de algemene B-rep gebruikt.
    // Inhoud: beide cilinders min de halve Steinmetz-doorsnede 8 r³ / 3.
    geval("robuust_gelijke_cilinders",[]{
        const double r=15,Ld=100,Ls=150;
        const auto dwars=Lichaam::cilinder({0,0,0},{0,1,0},r,Ld)-Lichaam::blok({-50,200,-50},{100,10,100});
        const auto staaf=Lichaam::cilinder({0,r,0},{1,0,0},r,Ls+50)-Lichaam::blok({Ls,-50,-50},{100,100,100});
        const auto u=vereniging(staaf,{dwars});
        const double V=pi*r*r*(Ld+Ls)-8*r*r*r/3;
        vergelijk("inhoud",u.massa().volume,V,1e-9);
        step("robuust_gelijke_cilinders",u,V);
    });
    // Afronden na afschuinen: een plaat met afgeschuinde bovenranden (d = 4), daarna de staande ribben
    // afgerond (r = 5). De staande ribben eindigen op de schuine vlakken; de afronding loopt door tot ze die
    // vlakken snijdt. Inhoud: plaat - afschuiningen (d² (L + B) - 4 d³ / 3) - per hoek (r² - pi r² / 4) h
    // en het stuk boven h onder de schuine vlakken: de integraal van min(x, y) over het hoekstuk buiten de
    // cirkel (Simpson, fijn).
    geval("robuust_afronden_na_afschuinen",[]{
        const double L=80,B=60,T=10,d=4,r=5,h=T-d;
        auto plaat=Lichaam::blok({0,0,0},{L,B,T});
        plaat=plaat.afgeschuind({plaat.ribbe_bij({L/2,0,T}),plaat.ribbe_bij({L/2,B,T}),plaat.ribbe_bij({0,B/2,T}),
                                  plaat.ribbe_bij({L,B/2,T})},d);
        const auto a=plaat.afgerond({plaat.ribbe_bij({0,0,h/2}),plaat.ribbe_bij({L,0,h/2}),plaat.ribbe_bij({0,B,h/2}),
                                     plaat.ribbe_bij({L,B,h/2})},r);
        auto f=[&](double x) {
            const double ym=r-std::sqrt(std::max(0.,r*r-(x-r)*(x-r)));
            return ym<=x ? ym*ym/2 : x*x/2+x*(ym-x);
        };
        // Simpson op [0, knik] en [knik, r] (de integrand knikt waar de cirkel de diagonaal kruist).
        auto simpson=[&](double p,double q) {
            const int n=200000;
            double s=f(p)+f(q);
            for (int i=1;i<n;++i) s+=f(p+(q-p)*i/n)*(i%2?4:2);
            return s*(q-p)/(3*n);
        };
        const double knik=r-r/std::sqrt(2.),I=simpson(0,knik)+simpson(knik,r);
        const double V=L*B*T-(d*d*(L+B)-4*d*d*d/3)-4*((r*r-pi*r*r/4)*h+I);
        vergelijk("inhoud",a.massa().volume,V,1e-10);
        step("robuust_afronden_na_afschuinen",a,V);
    });

    // Ingelezen lichamen (docs/INGELEZEN.md). Een cilinder uit de bouwer, gesneden met vlakken evenwijdig aan
    // de as: de snijlijnen vertrekken schuin van de kopcirkels. Het vlak telde een punt vlak naast een gebogen
    // rand aan de verkeerde kant (veelhoek van de monsters), de snijlijn kwam de kopvlakken niet in. Inhoud
    // voor het vlak: het cirkelsegment r² acos(d/r) - d sqrt(r² - d²) maal L.
    geval("ingelezen_cilinder_evenwijdig",[]{
        const double r=10,L=100;
        const auto c=bouwer_cilinder(r,L);
        for (double d:{5.,-3.,9.5}) {
            const auto [voor,achter]=snijd_met_vlak(c,{0,50,d},{0,0,1});
            const double V=(r*r*std::acos(d/r)-d*std::sqrt(r*r-d*d))*L;
            vergelijk("voor het vlak z = "+std::to_string(d),massa_kwadratuur(voor).volume,V,1e-12);
            vergelijk("achter het vlak z = "+std::to_string(d),massa_kwadratuur(achter).volume,pi*r*r*L-V,1e-12);
            if (d==5.) step("ingelezen_cilinder_evenwijdig",voor,V);
        }
    });
    // Snijden door de as of door de pool: het vlak valt (tot op afrondruis) langs de naden die de kern zelf
    // kiest om een volle band in lappen te delen (op een hoekpunt, en 90 of 180 graden verder). De naden worden
    // eerst verlegd (lappen_naden.cpp). Inhoud: de helft van de cilinder, een kwart van de bol.
    geval("ingelezen_cilinder_door_de_as",[]{
        const double r=10,L=100,s=std::sqrt(.5);
        const auto c=bouwer_cilinder(r,L);
        for (P n:{P{0,0,1},P{s,0,s},P{1,0,0}}) {
            const auto [voor,achter]=snijd_met_vlak(c,{0,50,0},n);
            const std::string wat=n.x==0?"z = 0":n.z==0?"x = 0":"x + z = 0";
            vergelijk("voor het vlak "+wat,massa_kwadratuur(voor).volume,pi*r*r*L/2,1e-12);
            vergelijk("achter het vlak "+wat,massa_kwadratuur(achter).volume,pi*r*r*L/2,1e-12);
            if (n.x==0) step("ingelezen_cilinder_door_de_as",voor,pi*r*r*L/2);
        }
        // Vlak naast de as (x = -3e-14 en 1e-13): het snijdt de kopcirkels vlak naast hun kwartknoop. Een knip daar liet
        // een vak van lengte 1e-17 achter en de meting weigerde; nu wordt de boog uit zijn eindpunten opgebouwd.
        for (double x:{-3e-14,1e-13}) {
            const auto [voor,achter]=snijd_met_vlak(c,{x,50,0},{1,0,0});
            const double V=pi*r*r*L/2-2*r*L*x;
            vergelijk("vlak x = "+std::to_string(x)+": voor",massa_kwadratuur(voor).volume,V,1e-12);
            vergelijk("vlak x = "+std::to_string(x)+": achter",massa_kwadratuur(achter).volume,pi*r*r*L-V,1e-12);
        }
        // Zwaartepunt van de halve cilinder: 4 r / (3 pi) van de as, midden van de lengte (eerste momenten over de
        // vlakke snede zonder waaier: een rand door het middelpunt van de waaier gaf alleen ruis).
        const auto [boven,onder]=snijd_met_vlak(c,{0,50,0},{0,0,1});
        const auto m=massa_kwadratuur(boven);
        vergelijk("zwaartepunt z van de bovenste helft",m.zwaartepunt.z,4*r/(3*pi),1e-12);
        vergelijk("zwaartepunt y van de bovenste helft",m.zwaartepunt.y,L/2,1e-12);
    });
    geval("ingelezen_halve_bol_door_de_pool",[]{
        const double r=50,s=std::sqrt(.5);
        const auto h=bouwer_halve_bol(r);
        for (P n:{P{0,0,1},P{1,0,0},P{s,0,s}}) {
            const auto [voor,achter]=snijd_met_vlak(h,{0,0,0},n);
            const std::string wat=n.x==0?"z = 0":n.z==0?"x = 0":"x + z = 0";
            vergelijk("voor het vlak "+wat,massa_kwadratuur(voor).volume,pi*r*r*r/3,1e-11);
            vergelijk("achter het vlak "+wat,massa_kwadratuur(achter).volume,pi*r*r*r/3,1e-11);
            if (n.x==0) step("ingelezen_halve_bol_door_de_pool",voor,pi*r*r*r/3);
        }
    });
    // Gesloten snijlussen zonder randpunt (lappen_lus.cpp). Vroeger viel zo'n lus weg: het verschil gaf het hele
    // lichaam terug, stil fout. (1) Een cilinder r = 1 (extrusie van een cirkel, algemene B-rep) min een cilinder
    // r = 3,9 loodrecht erop die een groef in de mantel snijdt zonder een rand te raken (de lus ligt tussen de naden).
    // Inhoud: pi r² L min de overlap, int 2 sqrt(1 - y²) 2 sqrt(3,9² - (y - 3,92)²) dy over [0,02, 1] (Simpson na
    // y = a + (b - a)(1 - cos t)/2, dat de wortels aan de uiteinden glad maakt). (2) Een halve bol (bouwer) min een blok
    // waarvan het bovenvlak de koepel in een volle cirkel snijdt die geen rand raakt: de kap valt weg.
    geval("lus_zonder_randpunt",[]{
        Schets c{{0,0,-12},{1,0,0},{0,-1,0},{}};
        c.boog(-1,0,1).boog(1,0,1);
        const auto staaf=Lichaam::extrusie(c,24);
        const auto g=staaf-Lichaam::cilinder({-22,3.92,0},{1,0,0},3.9,44);
        const double a=.02,b=1;
        auto f=[](double y){ return 4*std::sqrt(std::max(0.,1-y*y))*std::sqrt(std::max(0.,3.9*3.9-(y-3.92)*(y-3.92))); };
        const int n=200000;
        double S=0;
        for (int i=0;i<=n;++i) {
            const double t=pi*i/n,y=a+(b-a)*(1-std::cos(t))/2,w=(i==0||i==n)?1:(i%2?4:2);
            S+=w*f(y)*(b-a)*std::sin(t)/2;
        }
        const double overlap=S*pi/n/3,V=pi*24-overlap;
        vergelijk("cilinder met groef (inhoud)",massa_kwadratuur(g).volume,V,1e-9);
        const double R=50,h=20;
        const auto hb=bouwer_halve_bol(R)-Lichaam::blok({-100,-100,-100},{200,100-(R-h),200});
        vergelijk("halve bol min kap (inhoud)",massa_kwadratuur(hb).volume,2*pi*R*R*R/3-pi*h*h*(3*R-h)/3,1e-11);
    });
    // Zwaartepunt na afronden of afschuinen in de exacte kern (bewerkbaar model): het kwam uit het net in µm en
    // stond 1000 keer te ver (inhoud en oppervlakte klopten). Blok 10 x 20 x 30, de staande ribbe bij (10, 20)
    // afgerond (r = 2) of afgeschuind (2): het weggenomen hoekstuk (r² - pi r² / 4, of r² / 2) met zijn zwaartepunt.
    geval("zwaartepunt_na_randbewerking",[]{
        const double r=2,L=30,V=10*20*30;
        const auto b=Lichaam::blok({0,0,0},{10,20,L});
        for (bool rond:{true,false}) {
            const auto a=rond?b.afgerond({b.ribbe_bij({10,20,L/2})},r):b.afgeschuind({b.ribbe_bij({10,20,L/2})},r);
            const double A=rond?r*r-pi*r*r/4:r*r/2;
            const double x=rond?(r*r*r/2-pi*r*r/4*(r-4*r/(3*pi)))/A:r/3; // afstand van het zwaartepunt tot de hoek
            const double cx=(V*5-A*L*(10-x))/(V-A*L),cy=(V*10-A*L*(20-x))/(V-A*L);
            const auto m=a.massa();
            vergelijk(std::string(rond?"afgerond":"afgeschuind")+": inhoud",m.volume,V-A*L,1e-12);
            vergelijk(std::string(rond?"afgerond":"afgeschuind")+": zwaartepunt x",m.zwaartepunt.x,cx,1e-4);
            vergelijk(std::string(rond?"afgerond":"afgeschuind")+": zwaartepunt y",m.zwaartepunt.y,cy,1e-4);
            vergelijk(std::string(rond?"afgerond":"afgeschuind")+": zwaartepunt z",m.zwaartepunt.z,L/2,1e-4);
        }
    });
    // Een cilindervlak zonder lap (ingelezen uit een .brep-bestand) in een booleaanse bewerking: de algemene B-rep
    // weigerde ("cilindervlak in vereniging van vrije vormen niet ondersteund"). Nu eerst als exacte lap met de
    // cilinder als etiket. Inhoud: de halve cilinder min het blok x >= 4 (cirkelsegment maal de hoogte).
    geval("ingelezen_cilindervlak_zonder_lap",[]{
        const double r=10,h=20,d=4;
        const auto c=halve_cilinder_zonder_lap(r,h);
        vergelijk("inhoud halve cilinder",massa_kwadratuur(c).volume,pi*r*r*h/2,1e-12);
        const auto v=c-Lichaam::blok({d,-1,-1},{20,20,h+2});
        const double segment=(r*r*std::acos(d/r)-d*std::sqrt(r*r-d*d))/2;
        vergelijk("inhoud min blok",massa_kwadratuur(v).volume,(pi*r*r/2-segment)*h,1e-12);
        step("ingelezen_cilindervlak_zonder_lap",v,(pi*r*r/2-segment)*h);
    });

    if (!map.empty()) {
        if (FILE* f=std::fopen((map+"/pariteit.json").c_str(),"wb")) { std::fprintf(f,"[\n%s\n]\n",lijst.c_str()); std::fclose(f); }
    }
    std::printf("\n%d gevallen, %d afwijkingen\n",gevallen,fouten);
    return fouten?1:0;
}
