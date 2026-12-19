#include "rolbal.h"
#include <algorithm>
#include <cmath>
#include <string>
#include "wis.h"

// Een kamer (gravure, uitsparing) frezen in een vlak vlak van de romp (zie rolbal.h).
//
// De schets ligt in het vlak door o, opgespannen door u en v; u x v is de uitwendige normaal van
// het gastvlak. De kamer gaat over de diepte tegen die normaal in. Het gastvlak krijgt de schets
// als gat, de bodem is de schets op diepte, elke schetsrand geeft een wand: een vlak bij een lijn,
// een cilinder bij een boog. De schets moet binnen het gastvlak liggen zonder zijn rand te raken,
// en de kamer mag geen ander vlak snijden; anders weigert de kern.
namespace wkern::rolbal {
namespace {
constexpr double pi=3.14159265358979323846;
P een(P a) { double l=norm(a); eis(l>0,"kamer: nulrichting"); return a/l; }

struct Rand2 { P a,b; bool boog=false; P c; bool linksom=true; double r=0; };

// Punt-in-veelhoek in (u, v).
bool binnen(const std::vector<std::pair<double,double>>& g,double x,double y) {
    bool in=false;
    for (std::size_t i=0,j=g.size()-1;i<g.size();j=i++)
        if ((g[i].second>y)!=(g[j].second>y) &&
            x<(g[j].first-g[i].first)*(y-g[i].second)/(g[j].second-g[i].second)+g[i].first) in=!in;
    return in;
}
}

Romp kamer(const Romp& r,const Kamer& k) {
    eis(k.diepte>0,"kamer: diepte moet positief zijn");
    eis(k.schets.size()>=2,"kamer: schets met te weinig knopen");
    const double maat=r.maat(),tol=1e-9*std::max(1.,maat);
    const P u=een(k.u),v0=k.v-u*dot(k.v,u);
    const P v=een(v0),n=kruis(u,v);
    auto in3=[&](double x,double y) { return k.o+u*x+v*y; };
    // Schetsranden in 3D.
    std::vector<Rand2> randen;
    const std::size_t m=k.schets.size();
    for (std::size_t i=0;i<m;++i) {
        auto& p=k.schets[i];
        auto& q=k.schets[(i+1)%m];
        Rand2 e;
        e.a=in3(p.x,p.y); e.b=in3(q.x,q.y);
        eis(norm(e.b-e.a)>tol,"kamer: twee gelijke knopen in de schets");
        if (p.r!=0) {
            // Boog naar de volgende knoop: middelpunt links van de koorde bij linksom.
            double R=std::abs(p.r),L=norm(e.b-e.a);
            eis(R>L/2*(1-1e-12),"kamer: boogstraal kleiner dan de halve koorde");
            double h=std::sqrt(std::max(0.,R*R-L*L/4));
            P mid=(e.a+e.b)/2,t=een(e.b-e.a),links=kruis(n,t);
            bool linksom=p.r>0;
            // Een kleine boog heeft zijn middelpunt aan de binnenkant van de draairichting.
            double z=(linksom!=p.groot)?1:-1;
            e.boog=true; e.c=mid+links*(z*h); e.linksom=linksom; e.r=R;
        }
        randen.push_back(e);
    }
    auto kromme=[&](const Rand2& e,P verschuif) {
        if (!e.boog) return nurbs::lijn(e.a+verschuif,e.b+verschuif);
        return boog(e.c+verschuif,e.linksom?n:n*-1.,e.a+verschuif,e.b+verschuif);
    };
    // Linksom om n maken.
    {
        double opp=0;
        std::vector<P> s;
        for (auto& e:randen) { Kromme c=kromme(e,{}); for (int j=0;j<32;++j) s.push_back(c(j/32.)); }
        for (std::size_t i=0;i<s.size();++i) opp+=dot(kruis(s[i]-k.o,s[(i+1)%s.size()]-k.o),n);
        if (opp<0) {
            std::reverse(randen.begin(),randen.end());
            for (auto& e:randen) { std::swap(e.a,e.b); e.linksom=!e.linksom; }
        }
    }
    // Het gastvlak: een vlak vlak door o met normaal n (uitwendig).
    auto stuk=stukken(r);
    int gast=-1;
    for (std::size_t f=0;f<r.vlakken.size();++f) {
        auto& d=r.vlakken[f].d;
        if (d.soort!=Drager::vlak) continue;
        P nf=r.vlakken[f].zin?d.z:d.z*-1.;
        if (norm(kruis(nf,n))>1e-9 || dot(nf,n)<0 || std::abs(dot(k.o-d.o,d.z))>tol) continue;
        // Ligt de schets binnen de buitenlus en buiten de gaten?
        bool ok=true;
        double afstand=1e300;
        std::vector<std::pair<double,double>> buiten;
        std::vector<std::vector<std::pair<double,double>>> gaten;
        for (std::size_t li=0;li<stuk[f].lussen.size();++li) {
            std::vector<std::pair<double,double>> g;
            for (auto& c:stuk[f].lussen[li]) for (int j=0;j<64;++j) {
                P q=c(j/64.)-k.o;
                g.push_back({dot(q,u),dot(q,v)});
            }
            double a=0;
            for (std::size_t i=0;i<g.size();++i) { auto& p=g[i]; auto& q=g[(i+1)%g.size()]; a+=p.first*q.second-q.first*p.second; }
            if (a>0 && buiten.empty()) buiten=g; else gaten.push_back(g);
            for (auto& e:randen) {
                Kromme c=kromme(e,{});
                for (int j=0;j<=64;++j) {
                    P q=c(j/64.)-k.o;
                    for (auto& p:g) afstand=std::min(afstand,wis::hypot(dot(q,u)-p.first,dot(q,v)-p.second));
                }
            }
        }
        if (buiten.empty()) continue;
        for (auto& e:randen) {
            Kromme c=kromme(e,{});
            for (int j=0;j<64 && ok;++j) {
                P q=c(j/64.)-k.o;
                double x=dot(q,u),y=dot(q,v);
                ok=binnen(buiten,x,y);
                for (auto& g:gaten) ok=ok && !binnen(g,x,y);
            }
        }
        if (!ok) continue;
        eis(afstand>1e-6*std::max(1.,maat),"kamer: schets raakt de rand van het gastvlak");
        eis(gast<0,"kamer: schets in meer dan één vlak");
        gast=int(f);
    }
    eis(gast>=0,"kamer: geen vlak vlak dat de schets bevat");
    // Geen ander vlak mag de kamer raken: omhullende dozen.
    P lo{1e300,1e300,1e300},hi{-1e300,-1e300,-1e300};
    auto neem=[&](P p) {
        lo={std::min(lo.x,p.x),std::min(lo.y,p.y),std::min(lo.z,p.z)};
        hi={std::max(hi.x,p.x),std::max(hi.y,p.y),std::max(hi.z,p.z)};
    };
    for (auto& e:randen) {
        Kromme c=kromme(e,{});
        for (int j=0;j<=64;++j) { neem(c(j/64.)-n*(k.diepte*1e-6)); neem(c(j/64.)-n*k.diepte); }
    }
    for (std::size_t f=0;f<stuk.size();++f) {
        if (int(f)==gast) continue;
        P a{1e300,1e300,1e300},b{-1e300,-1e300,-1e300};
        for (auto& l:stuk[f].lussen) for (auto& c:l) for (int j=0;j<=32;++j) {
            P p=c(j/32.);
            a={std::min(a.x,p.x),std::min(a.y,p.y),std::min(a.z,p.z)};
            b={std::max(b.x,p.x),std::max(b.y,p.y),std::max(b.z,p.z)};
        }
        bool los=a.x>hi.x+tol || b.x<lo.x-tol || a.y>hi.y+tol || b.y<lo.y-tol || a.z>hi.z+tol || b.z<lo.z-tol;
        eis(los,"kamer: de kamer komt bij een ander vlak (omhullende dozen overlappen)");
    }
    // Nieuwe vlakken.
    const P neer=n*-k.diepte;
    nurbs::Lus gat,bodem;
    for (auto it=randen.rbegin();it!=randen.rend();++it) gat.push_back(nurbs::keer(kromme(*it,{})));
    for (auto& e:randen) bodem.push_back(kromme(e,neer));
    stuk[gast].lussen.push_back(gat);
    Drager vloer;
    vloer.soort=Drager::vlak; vloer.o=k.o+neer; vloer.z=n; vloer.x=u;
    stuk.push_back(Stuk{vloer,true,{bodem}});
    for (auto& e:randen) {
        Drager d;
        bool zin=true;
        if (!e.boog) {
            d.soort=Drager::vlak; d.o=e.a; d.z=een(kruis(n,e.b-e.a)); d.x=een(e.b-e.a);
        } else {
            d.soort=Drager::cilinder; d.o=e.c; d.z=n; d.x=een(e.a-e.c); d.r=e.r;
            zin=!e.linksom; // linksom: de kamer ligt binnen de cilinder
        }
        nurbs::Lus lus{kromme(e,{}),nurbs::lijn(e.b,e.b+neer),nurbs::keer(kromme(e,neer)),nurbs::lijn(e.a+neer,e.a)};
        stuk.push_back(Stuk{d,zin,{lus}});
    }
    Romp nieuw=naai(stuk);
    nieuw.afwijking=r.afwijking;
    return nieuw;
}
}
