// Omwenteling van een vlakke schets om een as over een hoek (route "rond", gereedschap):
//
//   ["omwenteling", {"o": punt op de as, "as": richting, "x": richting van het beginhalfvlak,
//                    "schets": [knoop, ...], "hoek": graden}]
//
// De schets ligt in het halfvlak door de as met x: een knoop [a, rho] is het punt o + a as + rho x
// (rho >= 0). Knopen zoals bij de kamer: [a, rho] lijn naar de volgende, [a, rho, r] boog naar de
// volgende (r > 0 linksom om as x x), [a, rho, r, "groot"] boog groter dan een halve cirkel. De schets
// is gesloten. Het lichaam is de schets gedraaid van 0 tot hoek (0 < hoek < 360) om de as, rechtsom
// gezien langs de as.
//
// Elk element geeft een exacte drager: een lijn langs de as een cilinder, loodrecht op de as een vlak,
// schuin een kegel; een boog met zijn middelpunt op de as een bol, anders een torus om de as met grote
// straal de afstand van het middelpunt tot de as. Ligt dat middelpunt aan de overkant van de as (een
// boog die van de as af bolt met een middelpunt voorbij de as), dan is de torus een spiltorus en het
// vlak een deel van zijn binnenste (een citroen): grote straal negatief in de drager. Een element op de
// as zelf veegt niets en is de ribbe tussen de twee kapvlakken (de schets in het begin- en eindhalfvlak).
#include "rolbal.h"
#include "kern.h"
#include "parameters.h"
#include <algorithm>
#include <cmath>
#include "wis.h"

namespace wkern::rolbal {
namespace {
constexpr double pi=3.14159265358979323846;
P een(P a) { double l=norm(a); eis(l>0,"omwenteling: nulrichting"); return a/l; }
double getal(const parameters::W& w) { eis(w.soort=='#',"omwenteling: getal verwacht"); return std::stod(w.s); }
P punt(const parameters::W* w) {
    eis(w && w->soort=='[' && w->a.size()==3,"omwenteling: punt met drie getallen verwacht");
    return {getal(w->a[0]),getal(w->a[1]),getal(w->a[2])};
}
struct El {
    double a0,r0,a1,r1;   // begin en eind in (a, rho)
    bool boog=false,linksom=true;
    double ac=0,rc=0,R=0; // middelpunt en straal van een boog
};
}

Romp omwenteling(const parameters::W& w) {
    eis(w.soort=='{',"omwenteling: velden verwacht");
    const P o=punt(w.veld("o"));
    const P z=een(punt(w.veld("as")));
    P x=punt(w.veld("x"));
    x=een(x-z*dot(x,z));
    const P y=kruis(z,x);
    const auto* h=w.veld("hoek");
    eis(h,"omwenteling: hoek ontbreekt");
    const double hoek=getal(*h)*pi/180;
    eis(hoek>0 && hoek<2*pi-1e-12,"omwenteling: hoek tussen 0 en 360 graden (een volle omwenteling nog niet)");
    const auto* sch=w.veld("schets");
    eis(sch && sch->soort=='[' && sch->a.size()>=2,"omwenteling: schets met knopen verwacht");
    struct Knoop { double a,r,straal=0; bool groot=false; };
    std::vector<Knoop> kn;
    double maat=1;
    for (auto& q:sch->a) {
        eis(q.soort=='[' && q.a.size()>=2 && q.a.size()<=4,"omwenteling: knoop als [a, rho] of [a, rho, r]");
        Knoop k{getal(q.a[0]),getal(q.a[1])};
        eis(k.r>=0,"omwenteling: schets aan de andere kant van de as");
        if (q.a.size()>=3) k.straal=getal(q.a[2]);
        if (q.a.size()==4) { eis(q.a[3].s=="groot","omwenteling: vierde veld van een knoop is \"groot\""); k.groot=true; }
        maat=std::max({maat,std::abs(k.a),k.r,std::abs(k.straal)});
        kn.push_back(k);
    }
    maat+=norm(o);
    const double tol=1e-12*maat;
    std::vector<El> els;
    for (std::size_t i=0;i<kn.size();++i) {
        const auto& p=kn[i];
        const auto& q=kn[(i+1)%kn.size()];
        El e{p.a,p.r,q.a,q.r};
        const double L=wis::hypot(q.a-p.a,q.r-p.r);
        eis(L>tol,"omwenteling: twee gelijke knopen in de schets");
        if (p.straal!=0) {
            const double R=std::abs(p.straal);
            eis(R>L/2*(1-1e-12),"omwenteling: boogstraal kleiner dan de halve koorde");
            const double hh=std::sqrt(std::max(0.,R*R-L*L/4));
            const double ta=(q.a-p.a)/L,tr=(q.r-p.r)/L;
            e.boog=true; e.linksom=p.straal>0; e.R=R;
            const double s=(e.linksom!=p.groot)?1:-1;
            e.ac=(p.a+q.a)/2-tr*s*hh; e.rc=(p.r+q.r)/2+ta*s*hh;
        }
        els.push_back(e);
    }
    // Linksom in (a, rho): de binnenkant links van de looprichting.
    {
        double opp=0;
        for (auto& e:els) for (int j=0;j<32;++j) {
            auto pt=[&](double t) {
                if (!e.boog) return std::array<double,2>{e.a0+(e.a1-e.a0)*t,e.r0+(e.r1-e.r0)*t};
                double f0=wis::atan2(e.r0-e.rc,e.a0-e.ac),f1=wis::atan2(e.r1-e.rc,e.a1-e.ac);
                double d=f1-f0;
                if (e.linksom) { while (d<=0) d+=2*pi; } else { while (d>=0) d-=2*pi; }
                double f=f0+d*t;
                return std::array<double,2>{e.ac+e.R*wis::cos(f),e.rc+e.R*wis::sin(f)};
            };
            auto p=pt(j/32.),q=pt((j+1)/32.);
            opp+=p[0]*q[1]-p[1]*q[0];
        }
        eis(std::abs(opp)>1e-12*maat*maat,"omwenteling: schets zonder oppervlakte");
        if (opp<0) {
            std::reverse(els.begin(),els.end());
            for (auto& e:els) { std::swap(e.a0,e.a1); std::swap(e.r0,e.r1); e.linksom=!e.linksom; }
        }
    }
    auto in3=[&](double a,double r,double f) { return o+z*a+(x*wis::cos(f)+y*wis::sin(f))*r; };
    auto kromme=[&](const El& e,double f) {
        P a=in3(e.a0,e.r0,f),b=in3(e.a1,e.r1,f);
        if (!e.boog) return nurbs::lijn(a,b);
        P n=kruis(z,x*wis::cos(f)+y*wis::sin(f)); // normaal van het halfvlak: a x rho
        return boog(in3(e.ac,e.rc,f),e.linksom?n:n*-1.,a,b);
    };
    auto op_as=[&](double r) { return r<=tol; };
    // Een lus linksom om de uitwendige normaal n (gezien van buiten) maken.
    auto richt=[](nurbs::Lus& lus,P n) {
        P som{},c{};
        int m=0;
        for (auto& k:lus) for (int j=0;j<16;++j) { c=c+k(j/16.); ++m; }
        c=c/double(m);
        P vorige=lus.front()(0);
        for (auto& k:lus) for (int j=1;j<=16;++j) { P q=k(j/16.); som=som+kruis(vorige-c,q-c); vorige=q; }
        if (dot(som,n)<0) {
            std::reverse(lus.begin(),lus.end());
            for (auto& k:lus) k=nurbs::keer(k);
        }
    };
    std::vector<Stuk> uit;
    const double mid=hoek/2;
    for (auto& e:els) {
        if (!e.boog && op_as(e.r0) && op_as(e.r1)) continue; // op de as: de ribbe tussen de kappen
        Drager d;
        d.o=o; d.z=z; d.x=x;
        if (!e.boog) {
            if (std::abs(e.r1-e.r0)<=tol) { d.soort=Drager::cilinder; d.r=e.r0; }
            else if (std::abs(e.a1-e.a0)<=tol) { d.soort=Drager::vlak; d.o=o+z*e.a0; }
            else {
                d.soort=Drager::kegel; d.o=o+z*e.a0; d.r=e.r0;
                d.hoek=wis::atan2(e.r1-e.r0,e.a1-e.a0);
                if (d.hoek>pi/2) d.hoek-=pi;
                if (d.hoek<-pi/2) d.hoek+=pi;
            }
        } else if (std::abs(e.rc)<=tol) { d.soort=Drager::bol; d.o=o+z*e.ac; d.r=e.R; }
        else {
            eis(std::abs(std::abs(e.rc)-e.R)>tol,"omwenteling: hoorntorus nog niet");
            d.soort=Drager::torus; d.o=o+z*e.ac; d.R=e.rc; d.r=e.R;
        }
        // Uitwendige normaal in het midden van het element, halverwege de hoek.
        Kromme k=kromme(e,mid);
        auto [pm,tm]=k.raak(.5);
        P n=kruis(z,x*wis::cos(mid)+y*wis::sin(mid));
        P buiten=een(kruis(tm,n));
        P nn;
        d.voet(pm,nn,pm);
        Stuk s{d,dot(nn,buiten)>0,{}};
        nurbs::Lus lus;
        lus.push_back(kromme(e,0));
        if (!op_as(e.r1)) lus.push_back(boog(o+z*e.a1,z,in3(e.a1,e.r1,0),in3(e.a1,e.r1,hoek)));
        lus.push_back(nurbs::keer(kromme(e,hoek)));
        if (!op_as(e.r0)) lus.push_back(boog(o+z*e.a0,z,in3(e.a0,e.r0,hoek),in3(e.a0,e.r0,0)));
        richt(lus,buiten);
        s.lussen.push_back(lus);
        uit.push_back(std::move(s));
    }
    // Kapvlakken: de schets in het begin- en eindhalfvlak.
    for (double f:{0.,hoek}) {
        Drager d;
        d.soort=Drager::vlak; d.o=o;
        P n=kruis(z,x*wis::cos(f)+y*wis::sin(f));
        d.z=f==0?n*-1.:n; // naar buiten: tegen de draairichting in bij het begin
        d.x=x;
        Stuk s{d,true,{}};
        nurbs::Lus lus;
        for (auto& e:els) lus.push_back(kromme(e,f));
        richt(lus,d.z);
        s.lussen.push_back(lus);
        uit.push_back(std::move(s));
    }
    return naai(uit);
}
}
