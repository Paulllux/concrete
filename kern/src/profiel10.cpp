// Veeg van een vierkant profiel langs een bocht: regelvlakken, ruimtehoek en oppervlakte.
#include "veeg10.h"

namespace wkern::veeg {
using namespace bew;
using bew::Lus;
namespace {
using Ring = std::vector<P>;


// Halveer asinh(x) tot |sinh| <= 1. Dan is |tanh(halve hoek)| <= 1/2.
// In de reeks van atanh(t) is de staart vanaf graad 193 < 2^-192.
R arsinh(R x) {
    R factor = 2;
    while (x*x > 1) {
        x = x/wortel(2*(1+wortel(1+x*x)));
        factor = factor*2;
    }
    I t = (x/(1+wortel(1+x*x))).i;
    I q = t*t, som = t;
    for (int j=3; j<193; j+=2) {
        t = t*q;
        som = som+t/Z(j);
    }
    return factor*R(som+som.constante(algebra::inhoud::Grenzen{-1,1,Z(1).schuif(192)}));
}

R ruimtehoek(const P& a, const P& b, const P& c) {
    R x=norm(a), y=norm(b), z=norm(c);
    return 2*atan2(abs(dot(a,kruis(b,c))), x*y*z+x*dot(b,c)+y*dot(c,a)+z*dot(a,b));
}

// Regelvlak X=a+u e+v f+uv g. De vector N=X_u x X_v is affien
// en beschrijft een parallellogram op afstand h van de oorsprong.
// Voor r=|N| en y vanaf het voetpunt geldt in dat vlak
//   div(y (r+h²/r)) = 3r+h⁴/r³.
// De laatste term integreert tot h³ maal de ruimtehoek.
R regelopp(const P& a, const P& b, const P& c, const P& d) {
    P e=b-a, f=d-a, g=c-d-e;
    P k=kruis(e,f), u=kruis(e,g), v=kruis(g,f);
    P normaal=kruis(u,v);
    R J=norm(normaal);
    eis(J>0,"ontaard regelvlak");
    P n=normaal/J;
    R h=abs(dot(k,n));
    eis(h>0,"regelvlak met onbesliste normaal");
    P p[]={k,k+u,k+u+v,k+v};
    R som=-h*h*h*(ruimtehoek(p[0],p[1],p[2])+ruimtehoek(p[0],p[2],p[3]));
    for (int i=0; i<4; ++i) {
        P x=p[i], y=p[(i+1)%4], t=een(y-x);
        // De uitwendige conormaal t x n en zijn inproduct s met
        // de plaatsvector zijn constant op deze zijde.
        R s=dot(x,kruis(t,n)), l=wortel(s*s+h*h);
        R begin=dot(x,t), eind=dot(y,t);
        som=som+s*(eind*norm(y)-begin*norm(x)
                    +(l*l+2*h*h)*(arsinh(eind/l)-arsinh(begin/l)))/2;
    }
    return som/(3*J);
}

// Eén vierkante contour, vier lange wanden. h varieert lineair in theta.
// Met F'(x)=sqrt(x²+c²) zijn de bijdragen van de horizontale en verticale
// zijden samen d[2h(F(r+h)-F(r-h))]/dh per radiaal van de booghoek.
R bochtopp(R r, R a, R b, R hoek) {
    if (a==b) return 8*a*r*hoek;
    R k=(b-a)/hoek, c=abs(k);
    auto F=[&](R x) { return (x*wortel(x*x+c*c)+c*c*arsinh(x/c))/2; };
    auto G=[&](R h) { return 2*h*(F(r+h)-F(r-h)); };
    return (G(b)-G(a))/k;
}

// Begin- en eindring in het eigen profielvlak. Bij de kwartbocht
// is de eindring al een kwartslag teruggedraaid.
int vierkant(const Ring& p, const P& midden, const P& aslijn) {
    P x=p[0]-midden, y=p[1]-midden;
    eis(p[2]==midden-x && p[3]==midden-y && dot(x,y)==0 &&
        dot(x,x)==dot(y,y) && dot(x,x)>0 && dot(x,aslijn)==0 && dot(y,aslijn)==0,
        "profiel is geen gecentreerd vierkant loodrecht op het pad");
    return teken(dot(kruis(x,y),aslijn));
}

void bochtwand(Model& m, const Ring& a, const Ring& b, R hoek) {
    auto spiraal=[](P p) {
        Rand r(p);
        r.soort="spiraal";
        return r;
    };
    // De bestaande STEP-schrijver benadert de spiralen per 11,25°.
    constexpr int n=8;
    Ring onder=a;
    for (int i=1; i<=n; ++i) {
        R t=R(i)/n, x=i==n?R(0):cos(t*hoek), y=i==n?R(1):sin(t*hoek);
        Ring boven;
        for (int j=0; j<4; ++j) {
            P p=a[j]+(b[j]-a[j])*t;
            boven.push_back({x*p[0],y*p[0],p[2]});
        }
        for (int j=0; j<4; ++j) {
            int k=(j+1)%4;
            Lus l{spiraal(onder[k]),boven[k],spiraal(boven[j]),onder[j]};
            m.stukken.push_back({"schroefvlak",{},as(2),0,0,{std::move(l)},m.deel});
        }
        onder=std::move(boven);
    }
}
}

void veranderlijk(const Recept& o, Model& m) {
    const bool bocht=o.soort=="boog";
    const auto aantal=o.profiel.size();
    eis((bocht || o.soort=="lijn") && o.pad.size()==2 && (aantal==1 || aantal==2)
        && aantal==o.eindprofiel.size(),"verwacht vierkant met eventueel één vierkant gat");
    P begin=o.pad[0], eind=o.pad[1];
    if (bocht) {
        eis(begin==P{} && eind==as(2) && o.graden==90,"veranderlijk profiel buiten de kwartbocht");
        const auto& p=o.profiel[0].punten;
        eis(p.size()==4,"vier hoekpunten verwacht");
        begin=eind=(p[0]+p[2])/2;
        eis(begin[1]==0 && begin[0]>0,"boog begint buiten het positieve xz-halfvlak");
    }
    P richting=bocht?as(1):eind-begin;
    R hoek=bocht?pi()/2:R(0), lengte=bocht?begin[0]*hoek:norm(richting);
    eis(lengte>0,"leeg pad");
    Ring buiten0,buiten1;
    P straal0,straal1; // in de twee lokale profielvlakken, vóór de draaiing voor uitvoer
    std::vector<Lus> gaten0,gaten1;
    for (std::size_t i=0; i<aantal; ++i) {
        Ring a=o.profiel[i].punten, b=o.eindprofiel[i].punten;
        eis(o.profiel[i].straal==0 && o.eindprofiel[i].straal==0 &&
            a.size()==4 && b.size()==4,"twee vierkante veelhoeken verwacht");
        if (bocht) for (auto& p:b) p={p[1],-p[0],p[2]};
        int zin=vierkant(a,begin,richting), tekenlus=i?-1:1;
        eis(zin==vierkant(b,eind,richting),"tegengestelde profielzinnen");
        if (zin!=tekenlus) {
            std::swap(a[1],a[3]);
            std::swap(b[1],b[3]);
        }

        // Gelijke draairichting om de as houdt alle tussenprofielen
        // vierkant. De eerste straal kan niet door nul gaan. Bij gaten
        // eisen we een vaste oriëntatie en strikte insluiting aan beide einden.
        P x=a[0]-begin, y=b[0]-eind;
        bool recht=kruis(x,y)==P{};
        eis(dot(x,y)>0 && (recht || (!bocht && aantal==1)),"te grote of onvrije profielverdraaiing");
        if (!i) {
            straal0=x;
            straal1=y;
        } else {
            auto binnen=[](const P& u, const P& v) {
                return kruis(u,v)==P{} && dot(u,u)<dot(v,v);
            };
            eis(binnen(x,straal0) && binnen(y,straal1),
                "gat niet uitgelijnd of buiten de mantel");
        }

        // De oppervlakte van elke snede is het kwadraat van de
        // geïnterpoleerde zijvector. In de bocht is de gemiddelde
        // afstand van de snede tot de as gelijk aan de baanstraal.
        P u=a[1]-a[0], v=b[1]-b[0];
        R A=dot(u,u), B=dot(v,v);
        m.inhoud=m.inhoud+tekenlus*lengte*(A+dot(u,v)+B)/3;
        m.opp=m.opp+tekenlus*(A+B);
        if (bocht) {
            R h=abs(x[0]), k=abs(y[0]);
            eis(h==abs(x[2]) && begin[0]>h && begin[0]>k,"scheef vierkant of bocht raakt de as");
            m.opp=m.opp+bochtopp(begin[0],h,k,hoek);
            bochtwand(m,a,b,hoek);
            for (auto& p:b) p={0,p[0],p[2]};
        } else {
            // De vier wanden gaan door draaiing over 90° in elkaar over.
            m.opp=m.opp+4*(recht?norm(kruis((u+v)/2,b[0]-a[0])):regelopp(a[0],a[1],b[1],b[0]));
            for (int j=0; j<4; ++j) {
                int k=(j+1)%4;
                Lus l{a[j],a[k],b[k],b[j]};
                if (recht) m.vlak(std::move(l));
                else m.stukken.push_back({"bilineair",{},{},0,0,{std::move(l)},m.deel});
            }
        }
        if (!i) {
            buiten0=std::move(a);
            buiten1=std::move(b);
        } else {
            gaten0.push_back(keer(veelhoek(a)));
            gaten1.push_back(veelhoek(b));
        }
    }
    m.vlak(keer(veelhoek(buiten0)),std::move(gaten0));
    m.vlak(veelhoek(buiten1),std::move(gaten1));
}
} // namespace wkern::veeg
