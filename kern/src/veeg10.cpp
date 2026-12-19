// Veeg van een vlak profiel langs een pad: lichaam, net en STEP.
#include "veeg10.h"
#include "uitvoer9.h"

namespace wkern::veeg {
using namespace bew;
using bew::Lus;

Lichaam bouw(const Recept& o, bool met_step) {
    if (o.toevoeging) {
        if (o.soort=="schroeflijn" && o.toevoeging->vorm=="cyl")
            throw NietOndersteund("doorsnede van schroefbuis en staaf niet in gesloten vorm bewezen");
        throw NietOndersteund("vereniging na veeg niet ondersteund");
    }
    Lichaam l;
    if (o.soort=="schroeflijn") {
        schroeflijn(o,l.model,l.net,met_step);
        return l;
    }
    if (o.stand!="loodrecht" || o.einde!="vlak")
        throw NietOndersteund("loodrecht profiel en vlakke uiteinden vereist");
    if (o.soort=="veelhoekpad" && o.eindprofiel.empty()) veelhoekpad(o,l.model);
    else if (!o.eindprofiel.empty()) veranderlijk(o,l.model);
    else throw NietOndersteund("veegpad buiten bereik van de bouwroutes");
    if (!met_step) l.net=Huid(l.model).net(true);
    return l;
}

// STEP voor de vaste doorsnede. Draairand heeft de deelomwenteling al
// gebouwd. Gebruik op iedere parallel korte cirkelbogen (hoogstens 90°).
Model boogmodel(const Recept& o) {
    auto eis=[](bool ok) {
        if (!ok) throw NietOndersteund("STEP: profiel of as van de deelomwenteling buiten bereik");
    };
    eis(o.soort=="boog" && o.pad.size()==2 && o.pad[0]==P{} && o.pad[1]==as(2) &&
        o.graden>0 && o.graden<360 && !o.profiel.empty() && o.eindprofiel.empty());
    // Draairand trekt de gaten af met een vlakke boolean. De lussen zijn
    // alleen rechtstreeks bruikbaar als die bewerking ze intact laat.
    if (o.profiel.front().straal>0) eis(o.profiel.size()==1);
    else {
        eis(o.profiel.size()<=2);
        const auto& buiten=o.profiel.front().punten;
        for (std::size_t i=0;i<o.profiel.size();++i) {
            const auto& p=o.profiel[i].punten;
            eis(p.size()==4 && o.profiel[i].straal==0);
            for (int j=0;j<4;++j) {
                const P a=p[(j+1)%4]-p[j], b=p[(j+2)%4]-p[(j+1)%4];
                eis(a[0]*a[2]==0 && kruis(a,b)[1]!=0);
                if (i) for (int k:{0,2}) {
                    eis(std::min(buiten[0][k],buiten[2][k])<p[j][k] &&
                        p[j][k]<std::max(buiten[0][k],buiten[2][k]));
                }
            }
        }
    }
    std::vector<P> richtingen{as(0)};
    for (int i=1;i<=4;++i) {
        const bool laatste=o.graden<=90*i;
        const R h=laatste ? o.graden-90*(i-1) : R(90);
        const P x=richtingen.back(), y=kruis(as(2),x);
        richtingen.push_back(h==90 ? y : x*cos(h*pi()/180)+y*sin(h*pi()/180));
        if (laatste) break;
    }
    Model m;
    std::vector<Lus> begin,eind;
    for (const auto& lus:o.profiel) {
        const bool gat=!begin.empty(), rond=lus.straal>0;
        const P c=lus.punten.at(0);
        const R r=lus.straal;
        auto p=lus.punten;
        if (rond) {
            eis(p.size()==1 && c[0]>r);
            p={c+r*as(0),c+r*as(2),c-r*as(0),c-r*as(2)};
        }
        // De beginlus heeft uitwendige normaal -y. Een gat loopt andersom.
        R dubbel;
        for (std::size_t j=0;j<p.size();++j) {
            eis(p[j][0]>0 && p[j][1]==0);
            dubbel=dubbel-kruis(p[j],p[(j+1)%p.size()])[1];
        }
        eis(dubbel!=0);
        if ((dubbel<0)!=gat) std::reverse(p.begin(),p.end());
        auto snede=[&](const P& u) {
            Lus l;
            auto draai=[&](const P& q){return q[0]*u+q[2]*as(2);};
            for (auto& q:p) l.push_back(rond ? boog(draai(q),draai(c)) : Rand(draai(q)));
            return l;
        };
        auto a=snede(richtingen.front());
        begin.push_back(a);
        for (std::size_t i=1;i<richtingen.size();++i) {
            auto b=snede(richtingen[i]);
            for (std::size_t j=0;j<p.size();++j) {
                const auto k=(j+1)%p.size();
                Lus l{boog(a[j].p,p[j][2]*as(2)),b[j],boog(b[k].p,p[k][2]*as(2)),a[k]};
                if (rond) m.torus(std::move(l),c[2]*as(2),as(2),c[0],r);
                else if (p[j][2]==p[k][2]) m.vlak(std::move(l));
                else if (p[j][0]==p[k][0]) m.cilinder(std::move(l),{},as(2),p[j][0]);
                else eis(false);
            }
            a=std::move(b);
        }
        eind.push_back(keer(a));
    }
    m.vlak(begin.front(),{begin.begin()+1,begin.end()});
    m.vlak(eind.front(),{eind.begin()+1,eind.end()});
    return m;
}
} // namespace wkern::veeg
