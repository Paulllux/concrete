#pragma once
// Een synthetisch prefabproject van n elementen (zie docs/SNELHEID.md), voor de stresstoets (zwaar.cpp) en de
// proef van het project (proef_project.cpp). Alles volgt uit n en een vast zaad: dezelfde n, hetzelfde project.
//
//   kokers     rijen van twintig, kop tegen kop (raken); een deel recht, een deel een kwartslag gedraaid, elke vijfde
//              rij 30 graden schuin (gedeeld assenstelsel); een fractie met een eigen lengte (unieke vormen)
//   wanden     rijen van tien panelen naast elkaar (raken), met raamopening
//   kolommen   een raster, met balken erop (raken) die kop tegen kop liggen
//   putten     de put met twee openingen, vouten en afschuining; een deel 30 graden gedraaid
//   leidingen  per groep een wand met een breed raam (zonder afschuining) en drie buizen erdoor: vrij, door de
//              wand (overlap), op de dorpel (raken)
#ifndef ZWAAR_ZONDER_PROJECT
#include "project.h" // zonder: de aanroeper geeft zelf concrete::Plaatsing (meting met alleen Model, zie SNELHEID.md)
#endif

#include <cstdint>
#include <string>
#include <vector>

namespace zwaar {

inline std::string koker_json(double B,double H,double wand,double L,bool gat,bool sparing) {
    auto g=[](double x) { std::string s=std::to_string(x); s.erase(s.find_last_not_of('0')+1); if (s.back()=='.') s.pop_back(); return s; };
    std::string ops=
        "[\"basis\",[\"box\",[0,0,0],[\"=B+2*wand\",\"=L\",\"=H+2*wand\"]]],"
        "[\"min\",[\"box\",[\"=wand\",-10,\"=wand\"],[\"=B\",\"=L+20\",\"=H\"]]]";
    std::string boom="{\"naam\":\"koker\"},{\"naam\":\"opening\"}";
    if (gat) {
        ops+=",[\"min\",[\"cyl\",[\"=wand+B/2\",\"=L/2\",\"=wand+H-10\"],150,\"=wand+20\",\"z\"]]";
        boom+=",{\"naam\":\"gat\"}";
    }
    if (sparing) {
        ops+=",[\"min\",[\"box\",[\"=wand+100\",\"=L/2-150\",\"=H+2*wand-50\"],[300,300,60]]]";
        boom+=",{\"naam\":\"sparing\"}";
    }
    ops+=",[\"afschuin\",{\"soort\":\"randen\",\"lijst\":[]},\"=vout\"]";
    boom+=",{\"naam\":\"vouten\",\"verwijzingen\":[\"opening/*|opening/*\"]}";
    ops+=",[\"afschuin\",{\"soort\":\"randen\",\"lijst\":[]},20]";
    boom+=",{\"naam\":\"kant\",\"verwijzingen\":[\"koker/boven|koker/links\",\"koker/boven|koker/rechts\"]}";
    return "{\"naam\":\"koker\",\"parameters\":{\"B\":"+g(B)+",\"H\":"+g(H)+",\"wand\":"+g(wand)+",\"L\":"+g(L)+
           ",\"vout\":150},\"ops\":["+ops+"],\"boom\":["+boom+"],\"bereik\":{\"L\":[300,5000],\"vout\":[50,300]}}";
}

inline std::string wand_json(double L,double D,double H,double rx,double rz,double rb,double rh) {
    auto g=[](double x) { std::string s=std::to_string(x); s.erase(s.find_last_not_of('0')+1); if (s.back()=='.') s.pop_back(); return s; };
    return "{\"naam\":\"wand\",\"parameters\":{\"L\":"+g(L)+",\"D\":"+g(D)+",\"H\":"+g(H)+",\"rx\":"+g(rx)+",\"rz\":"+g(rz)+
           ",\"rb\":"+g(rb)+",\"rh\":"+g(rh)+"},\"ops\":["
           "[\"basis\",[\"box\",[0,0,0],[\"=L\",\"=D\",\"=H\"]]],"
           "[\"min\",[\"box\",[\"=rx\",-10,\"=rz\"],[\"=rb\",\"=D+20\",\"=rh\"]]],"
           "[\"afschuin\",{\"soort\":\"randen\",\"lijst\":[]},15]],"
           "\"boom\":[{\"naam\":\"wand\"},{\"naam\":\"raam\"},{\"naam\":\"kant\",\"verwijzingen\":"
           "[\"wand/links|wand/voor\",\"wand/achter|wand/links\",\"wand/rechts|wand/voor\",\"wand/achter|wand/rechts\"]}],"
           "\"bereik\":{\"L\":[500,8000]}}";
}

inline std::string kolom_json(double a,double H) {
    auto g=[](double x) { std::string s=std::to_string(x); s.erase(s.find_last_not_of('0')+1); if (s.back()=='.') s.pop_back(); return s; };
    return "{\"naam\":\"kolom\",\"parameters\":{\"a\":"+g(a)+",\"H\":"+g(H)+"},\"ops\":["
           "[\"basis\",[\"box\",[0,0,0],[\"=a\",\"=a\",\"=H\"]]],"
           "[\"afschuin\",{\"soort\":\"randen\",\"lijst\":[]},20]],"
           "\"boom\":[{\"naam\":\"kolom\"},{\"naam\":\"kant\",\"verwijzingen\":"
           "[\"kolom/links|kolom/voor\",\"kolom/achter|kolom/links\",\"kolom/rechts|kolom/voor\",\"kolom/achter|kolom/rechts\"]}],"
           "\"bereik\":{\"H\":[1000,8000]}}";
}

inline std::string balk_json(double L,double b,double h) {
    auto g=[](double x) { std::string s=std::to_string(x); s.erase(s.find_last_not_of('0')+1); if (s.back()=='.') s.pop_back(); return s; };
    return "{\"naam\":\"balk\",\"parameters\":{\"L\":"+g(L)+",\"b\":"+g(b)+",\"h\":"+g(h)+"},\"ops\":["
           "[\"basis\",[\"box\",[0,0,0],[\"=L\",\"=b\",\"=h\"]]],"
           "[\"min\",[\"box\",[\"=L/2-200\",-10,\"=h-80\"],[400,\"=b+20\",100]]],"
           "[\"afschuin\",{\"soort\":\"randen\",\"lijst\":[]},15]],"
           "\"boom\":[{\"naam\":\"balk\"},{\"naam\":\"nok\"},{\"naam\":\"kant\",\"verwijzingen\":"
           "[\"balk/onder|balk/voor\",\"balk/achter|balk/onder\"]}],"
           "\"bereik\":{\"L\":[1000,12000]}}";
}

inline std::string put_json() {
    return "{\"naam\":\"put\",\"parameters\":{\"L\":2000,\"B\":1500,\"H\":1800,\"wand\":150,\"bodem\":150,\"r1\":250,\"z1\":900,"
           "\"r2\":200,\"z2\":900,\"schuin\":30,\"vout\":100},\"ops\":["
           "[\"basis\",[\"box\",[0,0,0],[\"=L\",\"=B\",\"=H\"]]],"
           "[\"min\",[\"box\",[\"=wand\",\"=wand\",\"=bodem\"],[\"=L-2*wand\",\"=B-2*wand\",\"=H\"]]],"
           "[\"min\",[\"cyl\",[-10,\"=B/2\",\"=z1\"],\"=r1\",\"=wand+20\",\"x\"]],"
           "[\"min\",[\"cyl\",[\"=L/2\",-10,\"=z2\"],\"=r2\",\"=wand+20\",\"y\"]],"
           "[\"afschuin\",{\"soort\":\"randen\",\"lijst\":[]},\"=schuin\"],"
           "[\"afschuin\",{\"soort\":\"randen\",\"lijst\":[]},\"=vout\"]],"
           "\"boom\":[{\"naam\":\"put\"},{\"naam\":\"binnen\"},{\"naam\":\"gat1\"},{\"naam\":\"gat2\"},"
           "{\"naam\":\"schuin\",\"verwijzingen\":[\"put/boven|put/voor\",\"put/achter|put/boven\",\"put/boven|put/links\",\"put/boven|put/rechts\"]},"
           "{\"naam\":\"vout\",\"verwijzingen\":[\"binnen/onder|binnen/voor\",\"binnen/achter|binnen/onder\",\"binnen/links|binnen/onder\",\"binnen/onder|binnen/rechts\"]}],"
           "\"bereik\":{\"L\":[800,6000],\"B\":[800,6000],\"H\":[500,5000]}}";
}

// Een wandpaneel zonder afschuining (voor de groepjes met leidingen): basis min raam.
inline std::string wand_glad_json(double L,double D,double H,double rx,double rz,double rb,double rh) {
    auto g=[](double x) { std::string s=std::to_string(x); s.erase(s.find_last_not_of('0')+1); if (s.back()=='.') s.pop_back(); return s; };
    return "{\"naam\":\"wand\",\"parameters\":{\"L\":"+g(L)+",\"D\":"+g(D)+",\"H\":"+g(H)+",\"rx\":"+g(rx)+",\"rz\":"+g(rz)+
           ",\"rb\":"+g(rb)+",\"rh\":"+g(rh)+"},\"ops\":["
           "[\"basis\",[\"box\",[0,0,0],[\"=L\",\"=D\",\"=H\"]]],"
           "[\"min\",[\"box\",[\"=rx\",-10,\"=rz\"],[\"=rb\",\"=D+20\",\"=rh\"]]]],"
           "\"boom\":[{\"naam\":\"wand\"},{\"naam\":\"raam\"}],\"bereik\":{\"L\":[500,8000]}}";
}

inline std::string leiding_json(double r,double wand,double L) {
    auto g=[](double x) { std::string s=std::to_string(x); s.erase(s.find_last_not_of('0')+1); if (s.back()=='.') s.pop_back(); return s; };
    return "{\"naam\":\"leiding\",\"parameters\":{\"r\":"+g(r)+",\"wand\":"+g(wand)+",\"L\":"+g(L)+"},\"ops\":["
           "[\"basis\",[\"cyl\",[0,0,0],\"=r\",\"=L\",\"y\"]],"
           "[\"min\",[\"cyl\",[0,-10,0],\"=r-wand\",\"=L+20\",\"y\"]]],"
           "\"boom\":[{\"naam\":\"buis\"},{\"naam\":\"boring\"}]}";
}

// Vaste pseudotoeval (zelfde reeks op elk platform).
struct Toeval {
    std::uint64_t s;
    explicit Toeval(std::uint64_t z):s(z*2654435761ull+1) {}
    std::uint64_t volgende() { s=s*6364136223846793005ull+1442695040888963407ull; return s>>33; }
    double deel() { return double(volgende()%1000000)/1000000.0; }
};

struct Opties { int n=1000; double uniek=0.1; };

// Bouwt het project; geeft het aantal elementen per soortgroep terug in de volgorde koker, wand, kolom+balk, put, leiding.
// Proj: concrete::Project, of iets met dezelfde soort(), plaats() en zet_parameter().
template<class Proj> std::vector<int> maak(Proj& p,const Opties& o) {
    using namespace concrete;
    const int n=o.n;
    const int n_koker=n*40/100,n_wand=n*25/100,n_kb=n*24/100,n_put=n*8/100;
    const int n_leiding=n-n_koker-n_wand-n_kb-n_put;
    const double kokers[4][3]={{2000,1500,200},{2500,2000,250},{1500,1000,200},{3000,2000,300}};
    for (int i=0;i<4;++i)
        p.soort("koker"+std::to_string(i+1),Model::lees(koker_json(kokers[i][0],kokers[i][1],kokers[i][2],1000,i%2==1,i>=2)));
    const double wanden[6][7]={{3000,200,2800,1000,1000,1000,800},{2400,200,2800,700,900,900,1200},
                               {3600,250,3000,1200,1000,1200,900},{3000,200,3000,300,800,600,1500},
                               {2000,180,2600,600,900,800,800},{4000,250,3200,1500,1000,1000,1000}};
    for (int i=0;i<6;++i) {
        const auto& w=wanden[i];
        p.soort("wand"+std::to_string(i+1),Model::lees(wand_json(w[0],w[1],w[2],w[3],w[4],w[5],w[6])));
    }
    p.soort("kolom",Model::lees(kolom_json(400,3000)));
    p.soort("balk",Model::lees(balk_json(6000,400,600)));
    p.soort("put",Model::lees(put_json()));
    p.soort("leiding",Model::lees(leiding_json(300,40,1200)));
    p.soort("wand_glad",Model::lees(wand_glad_json(3000,200,2800,500,1000,2000,800)));
    Toeval t(12345);
    auto nm=[](const char* s,int i) { return std::string(s)+std::to_string(i); };

    // Kokers: rijen van twintig langs y in het assenstelsel van de rij (wereld = draaiing(x + verschuiving)), kop
    // tegen kop. Rechte rijen bij x >= 0, kwartslagrijen bij x < 0 (langs -x), schuine rijen (30 graden) ver weg.
    int k=0;
    for (int rij=0;k<n_koker;++rij) {
        const int soort=rij%4;
        double y=0;
        Plaatsing pl;
        double x0=rij*6000.0,y0=0;
        if (rij%5==4) { pl.as={0,0,1}; pl.graden=30; x0+=200000; }
        else if (rij%2==1) { pl.as={0,0,1}; pl.graden=90; y0=100; }
        for (int j=0;j<20 && k<n_koker;++j,++k) {
            double L=1000;
            const bool eigen=t.deel()<o.uniek;
            if (eigen) L=1000+double(t.volgende()%2000)/2; // eigen lengte op het halve mm
            pl.verschuiving={x0,y0+y,0};
            const std::string e=nm("k",k);
            p.plaats(e,"koker"+std::to_string(soort+1),pl);
            if (eigen) p.zet_parameter(e,"L",L);
            y+=L;
        }
    }
    // Wanden: rijen van tien naast elkaar langs x, ver van de kokers.
    int w=0;
    for (int rij=0;w<n_wand;++rij) {
        const int soort=rij%6;
        double x=0;
        Plaatsing pl;
        // Kwartslagrijen: panelen plat tegen elkaar (opgestapeld) bij x < 0.
        const bool kwart=rij%3==2;
        if (kwart) { pl.as={0,0,1}; pl.graden=90; }
        for (int j=0;j<10 && w<n_wand;++j,++w) {
            const double y0=-20000.0-rij*5000.0;
            pl.verschuiving=kwart?P{y0,100+x,0}:P{x,y0,0};
            p.plaats(nm("w",w),"wand"+std::to_string(soort+1),pl);
            x+=kwart?wanden[soort][1]:wanden[soort][0];
        }
    }
    // Kolommen in een raster met balken erop: elke balk rust op twee halve kolomkoppen, de balken kop tegen kop.
    int kb=0,kol=0,balk=0;
    for (int rij=0;kb<n_kb;++rij) {
        const double y0=60000.0+rij*8000.0;
        for (int j=0;j<12 && kb<n_kb;++j) {
            const double x0=j*6000.0;
            Plaatsing pl;
            pl.verschuiving={x0,y0,0};
            p.plaats(nm("kol",kol++),"kolom",pl);
            ++kb;
            if (j<11 && kb<n_kb) {
                pl.verschuiving={x0+200,y0,3000};
                p.plaats(nm("balk",balk++),"balk",pl);
                ++kb;
            }
        }
    }
    // Putten: in rijen; elke derde 30 graden gedraaid (gedeeld assenstelsel), ver van de rest.
    for (int i=0;i<n_put;++i) {
        Plaatsing pl;
        pl.verschuiving={-150000.0-(i%10)*4000.0,(i/10)*4000.0,0};
        if (i%3==2) { pl.as={0,0,1}; pl.graden=30; pl.verschuiving.x-=300000; pl.verschuiving.y-=300000; }
        p.plaats(nm("put",i),"put",pl);
    }
    // Leidingen: groepjes van een wand met raam (x 1000..2000, z 1000..1800) en buizen langs y erdoor.
    int l=0,g=0;
    while (l<n_leiding) {
        const double X=100000.0+g*5000.0,Y=-60000.0;
        p.plaats(nm("lw",g),"wand_glad",{{X,Y,0}});
        ++l;
        // Raam x 500..2500, z 1000..1800. As (x, z) en straal 300: door het raam, door de wand, op de dorpel.
        const double buizen[3][2]={{1100,1400},{250,1400},{1900,1300}};
        for (int j=0;j<3 && l<n_leiding;++j,++l)
            p.plaats(nm("lei",l),"leiding",{{X+buizen[j][0],Y-500,buizen[j][1]}});
        ++g;
    }
    return {n_koker,n_wand,n_kb,n_put,n_leiding};
}

} // namespace zwaar
