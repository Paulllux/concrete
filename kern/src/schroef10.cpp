// Buis langs een schroeflijn met halve bollen aan de einden: net, maten en STEP.
#include "veeg10.h"
#include "wis.h"

namespace wkern::veeg {
using namespace bew;
namespace {

// u is radiaal, v = u × raaklijn. De volgorde (baan, profielhoek)
// geeft dus een uitwendige normaal. Alleen de uitvoer werkt in double.
struct Schroef {
    Vec basis;
    double hoek0, straal, spoed, windingen, buis, horizontaal, verticaal;

    auto snede(double t, double langs=0) const {
        const double a=hoek0+6.2831853071795864769*std::remainder(t,1.);
        const double x=wis::cos(a), y=wis::sin(a), z=basis[2]+spoed*t+langs*verticaal;
        return [=](double u, double v) -> Vec {
            const double dwars=langs*horizontaal-v*verticaal;
            return {basis[0]+(straal+u)*x-dwars*y,
                    basis[1]+(straal+u)*y+dwars*x,
                    z+v*horizontaal};
        };
    }

    Vec punt(double t, double u, double v, double langs=0) const {
        return snede(t,langs)(u,v);
    }
};

void buisnet(const Schroef& b, bool bol, Net& net) {
    const int n=std::max(1,int(std::ceil(120*b.windingen)));
    constexpr Id aantal=24;
    constexpr double hoek=6.2831853071795864769/aantal;
    // Elke dwarsdoorsnede als een regelmatige veelhoek van gelijke
    // oppervlakte: aantal × straal² × sin(hoek) / 2 = pi × buis².
    // Bij 24 zijden blijft de omstraal onder 1,006 maal de buisstraal,
    // binnen de vrije ruimte van 1% in de toets op dubbele dekking.
    const double straal=b.buis*std::sqrt(hoek/wis::sin(hoek));
    double x[aantal], y[aantal];
    for (Id j=0;j<aantal;++j) {
        x[j]=wis::cos(j*hoek);
        y[j]=wis::sin(j*hoek);
    }
    const int kap=bol ? aantal/2 : 1;
    const Id knopen=(n+2*kap-1)*aantal;
    net.monsters.reserve(knopen+2);
    net.driehoeken.reserve(2*knopen);
    // Op de halve bollen schuift de breedtecirkel langs de eindraaklijn.
    for (int i=1-kap;i<n+kap;++i) {
        const int k=std::clamp(i,0,n);
        const double h=hoek*(i-k)/2, r=straal*wis::cos(h), d=b.buis*wis::sin(h);
        const auto punt=b.snede(b.windingen*k/n,d);
        const Id rij=Id(net.monsters.size());
        for (Id j=0;j<aantal;++j) {
            net.monsters.push_back(punt(r*x[j],r*y[j]));
            if (!rij) continue;
            const Id a=rij+j, z=rij+(j+1)%aantal;
            net.driehoeken.push_back({a-aantal,a,z});
            net.driehoeken.push_back({a-aantal,z,z-aantal});
        }
    }
    const double d=bol ? b.buis : 0.;
    net.monsters.push_back(b.punt(0,0,0,-d));
    net.monsters.push_back(b.punt(b.windingen,0,0,d));
    for (Id j=0;j<aantal;++j) {
        const Id k=(j+1)%aantal, laatste=knopen-aantal;
        net.driehoeken.push_back({j,k,knopen});
        net.driehoeken.push_back({laatste+k,laatste+j,knopen+1});
    }
    for (auto& p:net.monsters) for (double& coord:p) coord*=1000;
}

struct Snede {
    P c, raaklijn;
    std::array<P,4> rand;
};

void buisstep(const Schroef& b, const Recept& o, const P& basis, const P& begin,
              const R& straal, const R& r, const R& lengte, Model& m) {
    // De drie controlepunten van de rationale kwartcirkel draaien mee.
    // Hun gewichten zijn constant, z is lineair. Op [-1,1] is het
    // monische knooppolynoom van de 10 Lobatto-punten (x²-1) U8 / 256,
    // absoluut hoogstens 1/256. De tiende afgeleide in x heeft norm
    // hoogstens (straal + sqrt(2) r) (pi/12)^10 bij stappen <= 30°.
    const int n=std::max(1,int(std::ceil(12*b.windingen)));
    const R a=pi()/12, a2=a*a, a4=a2*a2;
    if (12*o.windingen>n || (straal+2*r)*a4*a4*a2*100000000000LL>256*3628800)
        throw NietOndersteund("interpolatiefout van de schroeflijn in STEP niet begrensd tot 1e-11 mm");
    const P dwars=kruis(as(2),begin);
    auto snede=[&](int i) {
        const R t=o.windingen*i/n;
        const R hoek=2*pi()*(t-int(ben(t)+.5));
        const P u=cos(hoek)*begin+sin(hoek)*dwars;
        const P c=basis+straal*u+(o.spoed*t)*as(2);
        const P raaklijn=(2*pi()*straal*kruis(as(2),u)+o.spoed*as(2))/lengte;
        const P v=kruis(u,raaklijn);
        return Snede{c,raaklijn,{c+r*u,c+r*v,c-r*u,c-r*v}};
    };
    auto kap=[&](const Snede& s,int zin) {
        bew::Lus rand;
        for (auto& p:s.rand) rand.push_back(boog(p,s.c));
        if (zin>0) rand=keer(rand);
        if (o.einde=="vlak") m.vlak(std::move(rand));
        else {
            const auto pool=boog(s.c+zin*r*s.raaklijn,s.c);
            for (int j=0;j<4;++j)
                m.bol({rand[j],rand[(j+1)%4],pool},s.c,r);
        }
    };
    auto links=snede(0);
    kap(links,-1);
    for (int i=0;i<n;++i) {
        auto rechts=snede(i+1);
        auto baan=[b,i,n](double t,int j) {
            const double u=j==0 ? b.buis : j==2 ? -b.buis : 0.;
            const double v=j==1 ? b.buis : j==3 ? -b.buis : 0.;
            return b.punt(b.windingen*(i+t)/n,u,v);
        };
        for (int j=0;j<4;++j) {
            const int k=(j+1)%4;
            Rand heen(links.rand[j]), terug(rechts.rand[k]);
            heen.soort=terug.soort="schroef";
            heen.baan=[baan,j](double t){return baan(t,j);};
            terug.baan=[baan,k](double t){return baan(1-t,k);};
            m.stukken.push_back({"rolrand",{},{},r,0,
                {{heen,boog(rechts.rand[j],rechts.c),terug,boog(links.rand[k],links.c)}},
                m.deel,[baan](double t){return baan(t,-1);}});
        }
        links=std::move(rechts);
    }
    kap(links,1);
}
} // namespace

void schroeflijn(const Recept& o, Model& m, Net& net, bool met_step) {
    if (o.pad.size()!=2 || o.pad[1]!=as(2) || o.stand!="loodrecht" || o.toevoeging ||
        o.profiel.size()!=1 || o.profiel[0].punten.size()!=1 || !o.eindprofiel.empty() ||
        (o.einde!="vlak" && o.einde!="bol"))
        throw NietOndersteund("schroeflijn vergt één loodrechte schijf om een verticale as");
    const P start=o.profiel[0].punten[0], basis{o.pad[0][0],o.pad[0][1],start[2]};
    const R r=o.profiel[0].straal, straal=norm(start-basis);
    if (r<=0 || o.windingen<=0 || o.windingen>80)
        throw NietOndersteund("ongeldige buisstraal of windingental buiten (0,80]");
    // Bij dubbeldekking van x op t<s geldt voor f=|x-c|²/2 dat
    // f'(t)>=0 en f'(s)<=0, ook op de buitenste halve bollen.
    // De spoed sluit s-t>=pi uit. Voor s-t<pi is x (t.o.v. de as)
    // positief geprojecteerd op beide radiale richtingen en dus ook
    // op alle tussenliggende. Dan f''=h²+straal*(x.u)>0, h=spoed/2pi.
    // Neem ook ruimte voor de omstraal van de STL-veelhoek.
    if (100*straal<=101*r || 100*abs(o.spoed)<=404*r)
        throw NietOndersteund("vrije windingen van de schroeflijn niet bewezen");
    const R omtrek=2*pi()*straal, lengte=wortel(omtrek*omtrek+o.spoed*o.spoed);
    const R padlengte=o.windingen*lengte, schijf=pi()*r*r;
    // De kromtestraal is minstens de baanstraal. De factor 1+kappa*u
    // is positief en de lineaire term verdwijnt op schijf en cirkel.
    const bool bol=o.einde=="bol";
    m.inhoud=schijf*padlengte+(bol ? 4*r*schijf/3 : R(0));
    m.opp=2*pi()*r*padlengte+(bol ? 4 : 2)*schijf;
    const P u=(start-basis)/straal;
    const Schroef b{{ben(basis[0]),ben(basis[1]),ben(basis[2])},
                    wis::atan2(ben(u[1]),ben(u[0])),ben(straal),ben(o.spoed),ben(o.windingen),
                    ben(r),ben(omtrek/lengte),ben(o.spoed/lengte)};
    if (met_step) buisstep(b,o,basis,u,straal,r,lengte,m);
    else buisnet(b,bol,net);
}
} // namespace wkern::veeg
