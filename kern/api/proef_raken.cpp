// Proef van raken in de algemene booleaanse bewerking: een rechte ribbe die een bol of cilinder in één punt raakt,
// en een snijlijn door de pool van een bol. Elk geval is exact goed (gesloten formule) of weigert met een reden;
// een andere maat zonder weigering is een afwijking.
//   wkern_raakproef_api
// Eindigt met code 1 bij een afwijking.
//
// Achtergrond: de wortelzoeker vond bij een rechte die een drager raakt naast het raakpunt een tweede wortel (de
// afstand groeit daar kwadratisch); bij een bol met de pool in dat punt (generator c68: een blok met een ribbe op de
// pool) knipte die de meridianen 6e-7 mm naast de pool, en de meting van zo'n bijgesneden bolvlak gaf stil een
// inhoud 5 % te klein.
#include "concrete.h"
#include <cmath>
#include <cstdio>
#include <exception>
#include <functional>
#include <string>
#include <vector>

using namespace concrete;

namespace {
const double pi=3.14159265358979323846;
int fouten=0;

// Een gedraaid blok met gehele hoekpunten: de ribbe e0 -> e1, de twee andere ribben uit e0 langs a en b.
Lichaam blok_op_ribbe(P e0,P e1,P a,P b) {
    auto plus=[](P p,P q){ return P{p.x+q.x,p.y+q.y,p.z+q.z}; };
    Veelvlak v;
    v.punten={e0,e1,plus(e0,a),plus(e1,a),plus(e0,b),plus(e1,b),plus(plus(e0,a),b),plus(plus(e1,a),b)};
    v.vlakken={{0,2,3,1},{4,5,7,6},{0,1,5,4},{2,6,7,3},{0,4,6,2},{1,3,7,5}};
    return uit_veelvlak(v);
}

// Exact goed of geweigerd; met moet_gelden ook geweigerd telt als afwijking.
void geval(const std::string& naam,const std::function<Lichaam()>& f,double inhoud,double opp,bool moet_gelden) {
    try {
        const Lichaam l=f();
        const Massa m=l.massa();
        const bool ok=std::abs(m.volume-inhoud)<=1e-10*inhoud && std::abs(m.oppervlakte-opp)<=1e-10*opp;
        if (!ok) ++fouten;
        std::printf("%-44s inhoud %.15g (%.15g) oppervlakte %.15g (%.15g) %s\n",naam.c_str(),m.volume,inhoud,
                    m.oppervlakte,opp,ok?"ok":"AFWIJKING");
    } catch (const std::exception& e) {
        if (moet_gelden) ++fouten;
        std::printf("%-44s geweigerd: %s%s\n",naam.c_str(),e.what(),moet_gelden?" AFWIJKING":"");
    }
}
}

int main() {
    const double vb=4*pi*1000/3,ab=4*pi*100;   // bol met straal 10
    // Generator c68: de ribbe (-15, 0, 10) - (15, 0, 10) van een blok 30 x 20 x 20, 3-4-5 gekanteld om x, rust op de
    // pool van de bol; het blok ligt verder buiten de bol (het raakt alleen in de pool).
    {
        const Lichaam bol=Lichaam::bol({0,0,0},10);
        const Lichaam blok=blok_op_ribbe({-15,0,10},{15,0,10},{0,12,16},{0,-16,12});
        geval("ribbe op de pool: vereniging",[&]{ return bol.vereniging(blok); },vb+12000,ab+3200,true);
        geval("ribbe op de pool: bol min blok",[&]{ return bol.verschil(blok); },vb,ab,true);
        geval("ribbe op de pool: blok min bol",[&]{ return blok.verschil(bol); },12000,3200,true);
        geval("ribbe op de pool, gedraaid: vereniging",[&]{ return bol.gedraaid({0,0,0},{1,0,0},90).vereniging(blok.gedraaid({0,0,0},{1,0,0},90)); },
              vb+12000,ab+3200,true);
    }
    // Dezelfde raking op de evenaar (in een naad van de bol) en op een cilindermantel (een rechte dwars op de as).
    {
        const Lichaam bol=Lichaam::bol({0,0,0},10);
        const Lichaam blok=blok_op_ribbe({10,-15,0},{10,15,0},{12,0,16},{16,0,-12});
        geval("ribbe op de evenaar: vereniging",[&]{ return bol.vereniging(blok); },vb+12000,ab+3200,true);
        geval("ribbe op de evenaar: bol min blok",[&]{ return bol.verschil(blok); },vb,ab,true);
        const Lichaam cil=Lichaam::cilinder({0,0,-20},{0,0,1},10,40);
        const Lichaam blok2=blok_op_ribbe({-15,10,0},{15,10,0},{0,16,-12},{0,12,16});
        const double vc=pi*100*40,ac=2*pi*100+2*pi*10*40;
        geval("ribbe op een cilinder: vereniging",[&]{ return cil.vereniging(blok2); },vc+12000,ac+3200,true);
        geval("ribbe op een cilinder: cilinder min blok",[&]{ return cil.verschil(blok2); },vc,ac,true);
    }
    // Een vlak door de pool (3y + 4z = 40, op afstand 8 van het middelpunt): de snijcirkel loopt door de pool. Het
    // stuk erboven is een kap met hoogte 2. Exact of geweigerd (een snijlijn door de pool van een lap).
    {
        const Lichaam bol=Lichaam::bol({0,0,0},10);
        const Lichaam blok=blok_op_ribbe({-15,-4,13},{15,-4,13},{0,16,-12},{0,12,16});
        const double kap=pi*4*(30-2)/3,kapopp=2*pi*10*2,schijf=pi*36;
        geval("vlak door de pool: bol min blok",[&]{ return bol.verschil(blok); },vb-kap,ab-kapopp+schijf,false);
        geval("vlak door de pool: doorsnede",[&]{ return bol.doorsnede(blok); },kap,kapopp+schijf,false);
    }
    if (fouten) { std::printf("%d afwijkingen\n",fouten); return 1; }
    std::printf("raakproef in orde\n");
    return 0;
}
