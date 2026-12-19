// Proef van de API: een put en een reeks vormen, gemeten tegen gesloten formules, met tijden.
//   wkern_concrete_proef [uitmap]   schrijft put.step en put.stl in uitmap (standaard: niets)
// Eindigt met code 1 bij een afwijking.
#include "concrete.h"
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <functional>
#include <string>
#include <vector>

using namespace concrete;

namespace {
const double pi=3.14159265358979323846;
int fouten=0;

void vergelijk(const char* wat,double kern,double formule,double grens) {
    const double rel=std::abs(kern-formule)/std::abs(formule);
    const bool ok=rel<=grens;
    if (!ok) ++fouten;
    std::printf("%-34s kern %.6f  formule %.6f  rel %.2e %s\n",wat,kern,formule,rel,ok?"ok":"AFWIJKING");
}
double ms(std::function<void()> f,int keer=9) {
    std::vector<double> t;
    for (int i=0;i<keer;++i) {
        const auto a=std::chrono::steady_clock::now();
        f();
        t.push_back(std::chrono::duration<double,std::milli>(std::chrono::steady_clock::now()-a).count());
    }
    std::sort(t.begin(),t.end());
    return t[t.size()/2];
}
// Ingesloten inhoud van het net (moet naar buiten gericht en gesloten zijn).
double net_inhoud(const Weergave& w) {
    double v=0;
    auto p=[&](std::uint32_t i){ return std::array<double,3>{w.punten[3*i],w.punten[3*i+1],w.punten[3*i+2]}; };
    for (std::size_t t=0;t<w.driehoeken.size();t+=3) {
        auto a=p(w.driehoeken[t]),b=p(w.driehoeken[t+1]),c=p(w.driehoeken[t+2]);
        v+=(a[0]*(b[1]*c[2]-b[2]*c[1])-a[1]*(b[0]*c[2]-b[2]*c[0])+a[2]*(b[0]*c[1]-b[1]*c[0]))/6;
    }
    return v;
}

struct PutMaten { double L=2000,B=1500,H=1800,wand=150,bodem=150,r1=250,r2=200,schuin=30; };

Lichaam bouw_put(const PutMaten& m) {
    Lichaam put=Lichaam::blok({0,0,0},{m.L,m.B,m.H})
              - Lichaam::blok({m.wand,m.wand,m.bodem},{m.L-2*m.wand,m.B-2*m.wand,m.H})
              - Lichaam::cilinder({-10,m.B/2,m.H/2},{1,0,0},m.r1,m.wand+20)
              - Lichaam::cilinder({m.L/2,-10,m.H/2},{0,1,0},m.r2,m.wand+20);
    // De vier buitenribben van de bovenrand.
    std::vector<int> rand;
    for (P q:{P{m.L/2,0,m.H},P{m.L/2,m.B,m.H},P{0,m.B/2,m.H},P{m.L,m.B/2,m.H}}) rand.push_back(put.ribbe_bij(q));
    return put.afgeschuind(rand,m.schuin);
}
}

int main(int argc,char** argv) {
    try {
        const PutMaten m;
        // Put: blok min binnenblok, twee ronde openingen in de wand, afgeschuinde bovenrand.
        const double c=m.schuin;
        const double omtrek=2*(m.L+m.B);
        const double V=m.L*m.B*m.H-(m.L-2*m.wand)*(m.B-2*m.wand)*(m.H-m.bodem)
                      -pi*(m.r1*m.r1+m.r2*m.r2)*m.wand-(c*c/2*omtrek-4*c*c*c/3);
        const double A0=2*(m.L*m.B+m.L*m.H+m.B*m.H)+2*(m.L-2*m.wand+m.B-2*m.wand)*(m.H-m.bodem)
                       +2*pi*(m.r1+m.r2)*m.wand-2*pi*(m.r1*m.r1+m.r2*m.r2);
        const double A=A0-(m.L*m.B-(m.L-2*c)*(m.B-2*c))-c*omtrek+c*std::sqrt(2.)*(omtrek-4*c);
        Lichaam put=bouw_put(m);
        const auto ma=put.massa();
        std::printf("put: route %s, %d vlakken, %d ribben\n",put.route().c_str(),put.aantal_vlakken(),put.aantal_ribben());
        vergelijk("put inhoud (mm3)",ma.volume,V,1e-12);
        vergelijk("put oppervlakte (mm2)",ma.oppervlakte,A,1e-12);
        const auto w=put.weergave(0.5);
        vergelijk("put inhoud uit het viewportnet",net_inhoud(w),V,2e-3);
        std::printf("net: %zu hoekpunten, %zu driehoeken, %zu vlakken, %zu ribben\n",w.punten.size()/3,
                    w.driehoeken.size()/3,w.vlakken.size(),w.ribben.size());
        for (auto& v:w.vlakken) std::printf("  vlak %2d %-8s %4u driehoeken, binnen (%.1f, %.1f, %.1f)\n",v.id,naam(v.soort),
                                         v.aantal,v.binnen.x,v.binnen.y,v.binnen.z);
        const double t_bouw=ms([&]{ bouw_put(m); });
        const double t_net=ms([&]{ bouw_put(m).weergave(0.5); });
        std::printf("tijd: bouwen %.2f ms, bouwen + net %.2f ms (mediaan van 9)\n",t_bouw,t_net);
        {
            // Uitsplitsing: booleans (exacte kern), ribbe kiezen (omzetting naar de B-rep), afschuinen, net.
            Lichaam a,b,c;
            const double t1=ms([&]{ a=Lichaam::blok({0,0,0},{m.L,m.B,m.H})-Lichaam::blok({m.wand,m.wand,m.bodem},{m.L-2*m.wand,m.B-2*m.wand,m.H})
                                     -Lichaam::cilinder({-10,m.B/2,m.H/2},{1,0,0},m.r1,m.wand+20)
                                     -Lichaam::cilinder({m.L/2,-10,m.H/2},{0,1,0},m.r2,m.wand+20); });
            std::vector<int> rand;
            for (P q:{P{m.L/2,0,m.H},P{m.L/2,m.B,m.H},P{0,m.B/2,m.H},P{m.L,m.B/2,m.H}}) rand.push_back(a.ribbe_bij(q));
            const double t3=ms([&]{ c=a.afgeschuind(rand,m.schuin); });
            const double t5=ms([&]{ b=a.verschoven({0,0,0}); });
            const double t6=ms([&]{ a.verschoven({0,0,0}).aantal_vlakken(); });
            int k=0;
            const double t7=ms([&]{ c.weergave(++k%2?0.5:0.4); });
            std::printf("  booleans %.2f ms, afschuinen %.2f ms, omzetting naar de algemene B-rep (STEP-rondgang) %.2f ms, "
                        "net %.2f ms\n",t1,t3,t6-t5,t7);
        }
        if (argc>1) {
            const std::string map=argv[1];
            put.schrijf_step(map+"/put.step");
            put.schrijf_stl(map+"/put.stl");
        }

        // Basisvormen.
        vergelijk("blok",Lichaam::blok({1,2,3},{10,20,30}).massa().volume,6000,1e-14);
        vergelijk("cilinder schuin",Lichaam::cilinder({0,0,0},{1,1,1},3,10).massa().volume,pi*9*10,1e-12);
        vergelijk("kegelstomp",Lichaam::kegel({0,0,0},{0,0,1},5,2,10).massa().volume,pi*10/3*(25+10+4),1e-12);
        vergelijk("bol",Lichaam::bol({1,1,1},4).massa().volume,4*pi*64/3,1e-12);
        vergelijk("torus schuin",Lichaam::torus({5,0,0},{0,1,1},10,2).massa().volume,2*pi*pi*10*4,1e-12);
        vergelijk("omwenteling",Lichaam::omwenteling({{6,0},{10,0},{10,4},{6,4}},{0,0,0},{1,0,0}).massa().volume,
                  pi*(100-36)*4,1e-12);
        vergelijk("verschoven blok min cilinder",(Lichaam::blok({0,0,0},{10,10,10})-Lichaam::cilinder({5,5,-1},{0,0,1},2,12))
                  .verschoven({3,4,5}).massa().volume,1000-pi*40,1e-12);
        vergelijk("gedraaid blok",Lichaam::blok({0,0,0},{10,20,30}).gedraaid({1,2,3},{1,1,0},37).massa().volume,6000,1e-12);
        // Draaizin en asrichting: exacte kern en starre beweging van de B-rep moeten hetzelfde doen.
        vergelijk("omwenteling om +x, zwaartepunt x",Lichaam::omwenteling({{6,0},{10,0},{10,4},{6,4}},{0,0,0},{1,0,0})
                  .massa().zwaartepunt.x,2,1e-12);
        vergelijk("blok 90 graden om z (exact), x",Lichaam::blok({0,0,0},{10,20,30}).gedraaid({0,0,0},{0,0,1},90)
                  .massa().zwaartepunt.x,-10,1e-12);
        {
            auto e=Lichaam::extrusie(Schets::rechthoek({0,0,30},{1,0,0},{0,1,0},10,20),30).gedraaid({0,0,0},{0,0,1},90);
            const auto z=e.massa().zwaartepunt;
            vergelijk("blok 90 graden om z (B-rep), x",z.x,-10,1e-9);
            vergelijk("blok 90 graden om z (B-rep), y",z.y,5,1e-9);
        }
        // Schets: rechthoek met halve cirkels (stadion), met en zonder lossing.
        Schets st{{0,0,0},{1,0,0},{0,1,0},{}};
        st.lijn(0,0).boog(60,0,20).lijn(60,40).boog(0,40,20);
        auto sta=Lichaam::extrusie(st,50);
        vergelijk("extrusie stadion",sta.massa().volume,(60*40+pi*400)*50,1e-9);
        vergelijk("extrusie cirkel",Lichaam::extrusie(Schets::cirkel({0,0,0},{1,0,0},{0,1,0},5),7).massa().volume,pi*25*7,1e-9);
        // Loft van een vierkant 20 naar een vierkant 10 over 30: afgeknotte piramide.
        auto loft=Lichaam::loft({Schets::rechthoek({0,0,0},{1,0,0},{0,1,0},20,20),
                                 Schets::rechthoek({5,5,30},{1,0,0},{0,1,0},10,10)});
        vergelijk("loft piramidestomp",loft.massa().volume,30./3*(400+100+200),1e-9);
        // Vrije boolean: stadion min een cilinder door het midden.
        auto gat=sta-Lichaam::cilinder({30,20,-60},{0,0,1},10,70);
        vergelijk("stadion min cilinder (nurbs)",gat.massa().volume,(60*40+pi*400-pi*100)*50,1e-9);
        // Afronden van een rechte ribbe: exacte kern; op een vrije vorm: rollende bol.
        auto blok=Lichaam::blok({0,0,0},{10,10,10});
        auto rond=blok.afgerond({blok.ribbe_bij({10,10,5})},2);
        vergelijk("blok, een ribbe afgerond",rond.massa().volume,1000-(4-pi)*10,1e-12);
        auto ex=Lichaam::extrusie(Schets::rechthoek({0,0,0},{1,0,0},{0,1,0},10,10),10);
        auto exr=ex.afgerond({ex.ribbe_bij({10,10,-5})},2);
        vergelijk("extrusie, ribbe afgerond (rolbal)",exr.massa().volume,1000-(4-pi)*10,1e-9);
        // Veeg: vierkant 2x2 langs een L-pad met verstek (inhoud = doorsnede x middellijn).
        auto veeg=Lichaam::veeg({{-1,0,-1},{1,0,-1},{1,0,1},{-1,0,1}},{{0,0,0},{0,10,0},{10,10,0}});
        vergelijk("veeg vierkant langs L (+x)",Lichaam::veeg({{0,-1,-1},{0,1,-1},{0,1,1},{0,-1,1}},{{0,0,0},{10,0,0},{10,10,0}}).massa().volume,80,1e-9);
        vergelijk("veeg vierkant langs L",veeg.massa().volume,4*20,1e-9);
        // Schil en offset (waar de exacte kern dat kan).
        try {
            auto doos=Lichaam::blok({0,0,0},{10,8,6});
            auto hol=doos.schil({doos.vlak_bij({5,4,6})},1);
            vergelijk("schil open bovenaan",hol.massa().volume,480-8*6*5,1e-12);
        } catch (const Fout& e) { std::printf("schil: geweigerd: %s\n",e.what()); }
        try {
            auto o=Lichaam::blok({0,0,0},{10,10,10}).offset(1);
            vergelijk("offset blok +1",o.massa().volume,1000+6*100+12*10*pi/4+4*pi/3,1e-12);
        } catch (const Fout& e) { std::printf("offset: geweigerd: %s\n",e.what()); }
        // Een weigering met reden.
        try {
            Lichaam leeg;
            leeg.massa();
            ++fouten;
        } catch (const Fout& e) { std::printf("leeg lichaam geweigerd: %s\n",e.what()); }
    } catch (const std::exception& e) {
        std::printf("FOUT: %s\n",e.what());
        return 1;
    }
    std::printf("%s\n",fouten?"AFWIJKINGEN":"alles ok");
    return fouten?1:0;
}
