// Algemene offset (groeien met d > 0) van een lichaam dat niet bol en niet 2,5D is (een afgeronde doos met een blinde
// boring): de verzameling van alle punten binnen d van het lichaam S, exact als vereniging van eenvoudige stukken.
//
// Een punt p buiten S met afstand hoogstens d tot S heeft een dichtste punt q op de rand van S. Ligt q binnen een vlak,
// dan ligt p op de normaal van dat vlak in q, hoogstens d ver naar buiten; ligt q op een ribbe, dan binnen de buis met
// straal d om die ribbe (alleen bij een scherpe bolle ribbe: bij een holle of rakende ribbe is het dichtste punt een punt
// van een vlak); ligt q in een hoekpunt, dan binnen de bol met straal d (alleen waar scherpe bolle ribben samenkomen of
// eindigen). Dus
//
//     S + B(d) = S u (de normaalvegen van de vlakken) u (de buizen om de scherpe bolle ribben) u (de bollen in de hoeken).
//
// De normaalveeg van een vlak is {q + t n(q), q in het vlak, 0 <= t <= d}: begrensd door het vlak zelf, het verschoven
// vlak en per randribbe de strook tussen de ribbe en haar verschoven beeld. Voor een vlak, een cilinder en een bol is
// q -> q + d n(q) op de drager een lineaire afbeelding (verschuiving, schaling om de as, schaling om het middelpunt):
// het verschoven vlak, de verschoven randen en de stroken (regelvlakken tussen een ribbe en haar beeld) zijn dan exact.
// Een hol gekromd vlak met een straal tot d (de veeg loopt door de as) en andere dragers weigeren met de reden.
//
// De vereniging gaat door de algemene booleaanse bewerking (lappen::booleaans): samenvallende vlakken en stroken
// (een veeg en haar buur langs een rakende ribbe delen haar strook exact) en exact rakende dragers zijn daar beslist.
#include "noffset.h"
#include "exact_ligging.h"
#include "kern.h"
#include "lappen.h"
#include "step.h"
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <iterator>
#include <map>
#include <optional>
#include <string>
#include <vector>
#include "wis.h"

namespace wkern::noffset {
namespace {
using nurbs::Kromme;
using nurbs::Lichaam;
using nurbs::Veld;
using nurbs::Analytisch;
using vrij11::Lap;
using vrij11::P;
using vrij11::norm;
using vrij11::dot;
using vrij11::kruis;

// q -> A q + b, of (radiaal) q -> q + d w / r met w = q - o loodrecht op de as z (bij een bol z = 0: w = q - o): de
// normaalafbeelding van een cilinder of bol met straal r over d, dezelfde lineaire afbeelding (schaling met (r + d) / r
// om de as of het middelpunt), maar zo gerekend dat een coördinaat van w gelijk aan r precies d verschuift: het beeld
// van een punt op een rakende rechte valt dan precies samen met zijn beeld onder de verschuiving van het rakende vlak.
struct Afb {
    double A[3][3]={{1,0,0},{0,1,0},{0,0,1}};
    P b{};
    bool radiaal=false;
    P o{},z{};
    double r=1,d=0;
    P operator()(P q) const {
        if (radiaal) {
            P w=q-o;
            w=w-z*dot(w,z);
            return q+P{w.x/r*d,w.y/r*d,w.z/r*d};
        }
        return P{A[0][0]*q.x+A[0][1]*q.y+A[0][2]*q.z,A[1][0]*q.x+A[1][1]*q.y+A[1][2]*q.z,
                 A[2][0]*q.x+A[2][1]*q.y+A[2][2]*q.z}+b;
    }
};
Kromme beeld(Kromme k,const Afb& m) { for (auto& p:k.p) p=m(p); return k; }
Lap beeld(Lap l,const Afb& m) { for (auto& rij:l.p) for (auto& p:rij) p=m(p); return l; }

// q -> q + d n(q) op de drager van v (n de uitwendige normaal), met het etiket van het verschoven vlak.
struct Normaal { Afb m; std::shared_ptr<Analytisch> etiket; };
Normaal normaalafbeelding(const Veld& v,double d) {
    Normaal u;
    const Analytisch* a=v.analytisch.get();
    if (!v.lap.gu) {
        P n=v.n;
        if (a && a->soort==0) n=a->z*(a->zin?1.:-1.);
        n=n/norm(n);
        u.m.b=n*d;
        if (a) { u.etiket=std::make_shared<Analytisch>(*a); u.etiket->o=a->o+n*d; }
        return u;
    }
    eis(a && (a->soort==1 || a->soort==3),"offset: algemene offset alleen met vlakke, cilindrische en bolvormige vlakken");
    const double s=a->zin?1.:-1.;  // de uitwendige normaal is de natuurlijke (weg van as of middelpunt) of ertegenin
    const double r2=a->r+s*d;      // de straal van het evenwijdige vlak (Rossignac en Requicha 1986, 2.6: zelfde soort)
    eis(r2>0,"offset: een gekromd vlak met een straal tot de afstand (de normaalveeg loopt door de as of het middelpunt)");
    // Schaling met (r + s d) / r om het middelpunt (bol) of loodrecht op de as (cilinder), radiaal gerekend.
    u.m.radiaal=true;
    u.m.o=a->o;
    u.m.z=a->soort==3?P{}:a->z/norm(a->z);
    u.m.r=a->r;
    u.m.d=s*d;
    u.etiket=std::make_shared<Analytisch>(*a);
    u.etiket->r=r2;
    return u;
}

// De gerichte krommen van een lus van v.
std::vector<Kromme> lus(const Lichaam& g,const std::vector<int>& l) {
    std::vector<Kromme> uit;
    for (int id:l) {
        const Kromme& k=g.ribben[std::size_t(std::abs(id)-1)].kromme;
        uit.push_back(id>0?k:nurbs::keer(k));
    }
    return uit;
}

// Drie punten op de drager van een vlak vlak (punt, punt plus x, punt plus z x x).
bool drie(const Veld& v,std::array<std::array<double,3>,3>& p) {
    if (v.analytisch && v.analytisch->soort==0) {
        const auto& a=*v.analytisch;
        const P b=a.o+a.x,c=a.o+kruis(a.z,a.x);
        p={{{a.o.x,a.o.y,a.o.z},{b.x,b.y,b.z},{c.x,c.y,c.z}}};
        return true;
    }
    return false;
}

// Een stuk van de normaalveeg van vlak f van g als gesloten lichaam: tussen twee beelden van het vlak onder de
// afbeeldingen M0 (onder) en M1 (boven) van zijn drager, met de stroken tussen de beelden van zijn randen. Een beeld
// dat tot de as van een cilinder ineenvalt (onder of boven false) heeft geen vlak. Het gewone geval: M0 de identiteit,
// M1 de normaalafbeelding over de afstand. keer: het stuk ligt aan de andere kant van zijn beelden dan de
// normaalafbeelding zegt (voorbij de as van een hol cilindervlak): bovenkant en stroken omgekeerd gericht. binnen: het
// stuk ligt aan de materiaalkant van het vlak (krimpen): het hele stuk omgekeerd gericht, het vlak zelf zoals in g.
Lichaam veeg_tussen(const Lichaam& g,std::size_t f,const Afb& M0,const Afb& M1,bool onder,bool boven,
                    const std::shared_ptr<Analytisch>& etiket_boven,bool keer,bool binnen=false,
                    const std::shared_ptr<Analytisch>& etiket_onder=nullptr) {
    const Veld& v=g.velden[f];
    eis(!keer || v.lap.gu,"offset: omgekeerde veeg alleen van een gekromd vlak");
    // Het andere vlak aan een ribbe van f.
    auto buur=[&](int id)->const Veld* {
        for (std::size_t h=0;h<g.velden.size();++h) if (h!=f)
            for (auto& l:g.velden[h].lussen) for (int j:l) if (std::abs(j)==std::abs(id)) return &g.velden[h];
        return nullptr;
    };
    Lichaam s;
    std::vector<std::vector<Kromme>> lussen;
    for (auto& l:v.lussen) lussen.push_back(lus(g,l));
    // Onderkant: het vlak zelf (of zijn beeld onder M0), omgekeerd.
    if (onder) {
        std::vector<nurbs::Lus> lo;
        for (auto& l:lussen) { lo.emplace_back(); for (auto& k:l) lo.back().push_back(beeld(k,M0)); }
        std::vector<nurbs::Lus> gaten;
        for (std::size_t i=1;i<lo.size();++i) gaten.push_back(binnen?lo[i]:nurbs::keer(lo[i]));
        const nurbs::Lus buiten=binnen?lo[0]:nurbs::keer(lo[0]);
        if (!v.lap.gu) s.vlak(buiten,gaten);
        else s.trim(beeld(v.lap,M0),buiten,gaten,v.om==binnen);
        const Analytisch* ao=etiket_onder?etiket_onder.get():v.analytisch.get();
        if (ao) { auto a=std::make_shared<Analytisch>(*ao); a->zin=a->zin==binnen; s.velden.back().analytisch=a; }
    }
    // Bovenkant: het verschoven vlak.
    if (boven) {
        std::vector<nurbs::Lus> lb;
        for (auto& l:lussen) { lb.emplace_back(); for (auto& k:l) lb.back().push_back(keer?nurbs::keer(beeld(k,M1)):beeld(k,M1)); }
        if (keer) for (auto& l:lb) std::reverse(l.begin(),l.end());
        if (binnen) for (auto& l:lb) l=nurbs::keer(l);
        std::vector<nurbs::Lus> gaten(lb.begin()+1,lb.end());
        if (!v.lap.gu) s.vlak(lb[0],gaten);
        else s.trim(beeld(v.lap,M1),lb[0],gaten,(v.om!=keer)!=binnen);
        if (etiket_boven) {
            if (!binnen) s.velden.back().analytisch=etiket_boven;
            else { auto a=std::make_shared<Analytisch>(*etiket_boven); a->zin=!a->zin; s.velden.back().analytisch=a; }
        }
    }
    // Stroken: de regelvlakken tussen elke randribbe en haar beeld (de normalen langs de ribbe), altijd in de zin van de
    // ribbe zelf gemaakt (en zo nodig omgekeerd gericht): twee vlakken langs een rakende ribbe hebben dan precies
    // dezelfde strook, die de vereniging als samenvallend herkent.
    // Een vlakke strook (alle polen exact in één vlak: een lijnstuk op een vlak of een cilindermantel, een cirkel loodrecht
    // op de as) wordt een vlak vlak: zo herkent de vereniging haar samenvallen met een vlak vlak (de bodem van een boring).
    for (auto& l:v.lussen) for (int id:l) {
        const Kromme& k=g.ribben[std::size_t(std::abs(id)-1)].kromme;
        const Lap lap=nurbs::regel(beeld(k,M0),beeld(k,M1));
        const bool om=((id<0)!=keer)!=binnen;
        std::vector<std::array<double,3>> q;
        for (auto& rij:lap.p) for (P x:rij) q.push_back({x.x,x.y,x.z});
        std::size_t i1=0,i2=0;
        double l1=0,l2=0;
        for (std::size_t j=1;j<q.size();++j) {
            const double dx=q[j][0]-q[0][0],dy=q[j][1]-q[0][1],dz=q[j][2]-q[0][2],ll=dx*dx+dy*dy+dz*dz;
            if (ll>l1) { l1=ll; i1=j; }
        }
        const P a{q[0][0],q[0][1],q[0][2]},b{q[i1][0],q[i1][1],q[i1][2]};
        for (std::size_t j=1;j<q.size();++j) {
            const double ll=norm(kruis(b-a,P{q[j][0],q[j][1],q[j][2]}-a));
            if (ll>l2) { l2=ll; i2=j; }
        }
        bool plat=l2>0;
        for (auto& x:q) plat=plat && exact::orient3d(q[0].data(),q[i1].data(),q[i2].data(),x.data())==0;
        // De strook ligt op de drager van de buur langs de ribbe als die buur de normalen van dit vlak bevat: een
        // cilinder met de as evenwijdig aan de normaal van een vlak vlak (het gat in een vlak, verschoven langs zijn
        // normaal), of een vlak vlak waarin alle polen van de strook exact liggen. Dan krijgt de strook het etiket
        // van die buur: de vereniging herkent haar samenvallen met dat vlak exact (zelfde_oppervlak), in plaats van
        // een snijlijn te zoeken tussen twee stukken van hetzelfde oppervlak.
        const Veld* bv=buur(id);
        const Analytisch* ba=bv?bv->analytisch.get():nullptr;
        if (!plat) {
            s.voeg(lap,om);
            if (ba && ba->soort==1 && !v.lap.gu && v.analytisch && v.analytisch->soort==0) {
                const double za[3]={ba->z.x,ba->z.y,ba->z.z},zn[3]={v.analytisch->z.x,v.analytisch->z.y,v.analytisch->z.z};
                if (exact::evenwijdig(za,zn)) {
                    auto e=std::make_shared<Analytisch>(*ba);
                    const auto j=lap(.5,.5);
                    P nl=kruis(j.du,j.dv);
                    if (om) nl=nl*-1.;
                    const P zz=ba->z/norm(ba->z);
                    P rad=j.p-ba->o;
                    rad=rad-zz*dot(rad,zz);
                    e->zin=dot(nl,rad)>0;
                    s.velden.back().analytisch=e;
                }
            }
            continue;
        }
        nurbs::Lus rand{nurbs::rand(lap,0),nurbs::rand(lap,1),nurbs::rand(lap,2),nurbs::rand(lap,3)};
        s.vlak(om?nurbs::keer(rand):rand);
        std::array<std::array<double,3>,3> pb;
        if (ba && ba->soort==0 && drie(*bv,pb)) {
            bool in=true;
            for (auto& x:q) in=in && exact::orient3d(pb[0].data(),pb[1].data(),pb[2].data(),x.data())==0;
            if (in) {
                auto e=std::make_shared<Analytisch>(*ba);
                e->zin=dot(s.velden.back().n,ba->z)>0;
                s.velden.back().analytisch=e;
            }
        }
    }
    s.toets();
    return s;
}
// De normaalveeg van vlak f over de afstand d.
Lichaam veeg(const Lichaam& g,std::size_t f,double d) {
    const Normaal N=normaalafbeelding(g.velden[f],d);
    return veeg_tussen(g,f,Afb{},N.m,true,true,N.etiket,false);
}
// Krimpen: de veeg van vlak f van e naar buiten tot t naar binnen, {q + s n(q), -t <= s <= e}. Het deel naar buiten
// mag erbij: een punt p op afstand s <= e boven het vlak dat toch in S ligt, heeft op het lijnstuk naar zijn voetpunt
// een randpunt van S, dus afstand tot de rand onder s <= t, en hoort bij wat van S afgaat. Zo valt geen vlak van het stuk
// samen met een vlak van S (de vlakken van S liggen binnen het stuk); alleen de stroken van buren vallen samen (vlakken
// door de gedeelde ribbe). naar_as: de binnenkant valt op de as of het middelpunt (een bol vlak met straal tot t).
Lichaam veeg_krimp(const Lichaam& g,std::size_t f,double e,double t,const Afb* naar_as) {
    const Normaal N0=normaalafbeelding(g.velden[f],e);
    if (naar_as) return veeg_tussen(g,f,N0.m,*naar_as,true,false,nullptr,false,true,N0.etiket);
    const Normaal N1=normaalafbeelding(g.velden[f],-t);
    return veeg_tussen(g,f,N0.m,N1.m,true,true,N1.etiket,false,true,N0.etiket);
}
// q -> o + z h + k (q - o - z h): schaling met k loodrecht op de as (o, z) van een cilinder, langs de as niets.
Afb schaling_om_as(const Analytisch& a,double k) {
    Afb m;
    const P z=a.z/norm(a.z);
    const double zz[3]={z.x,z.y,z.z};
    for (int i=0;i<3;++i) for (int j=0;j<3;++j) m.A[i][j]=(i==j?k:0)+(1-k)*zz[i]*zz[j];
    m.b=a.o-m(a.o);
    return m;
}
// q -> o: alles op het middelpunt van een bol (de veeg van een bolvlak tot zijn middelpunt).
Afb op_middelpunt(const Analytisch& a) {
    Afb m;
    for (auto& rij:m.A) for (auto& x:rij) x=0;
    m.b=a.o;
    return m;
}

// Bol om c met straal d, en een buis (cilinder) met straal d om het lijnstuk a b, als gesloten lichamen.
P loodrecht_op(P z) {
    const P h=std::abs(z.x)<.9?P{1,0,0}:P{0,1,0};
    const P x=kruis(z,h);
    return x/norm(x);
}
Lichaam omwenteling(const std::vector<Kromme>& profiel,P o,P z,P x) {
    // Profiel in (rho, 0, h) rond de z-as, volle omwenteling in twee halve lappen; de lijnstukken loodrecht op de as
    // als vlakke vlakken.
    const P y=kruis(z,x);
    auto terug=[&](P q){ return o+x*q.x+y*q.y+z*q.z; };
    Lichaam g;
    for (auto& c:profiel) {
        bool op_as=true;
        for (auto& q:c.p) op_as=op_as && q.x==0;
        if (op_as) continue;
        std::array<Lap,2> l{nurbs::draai_kwarten(c,0,2),nurbs::draai_kwarten(c,2,2)};
        for (auto& lap:l) for (auto& rij:lap.p) for (auto& q:rij) q=terug(q);
        if (c.g==1 && c.p.size()==2 && c.p.front().z==c.p.back().z) {
            const nurbs::Lus k0{nurbs::rand(l[0],0),nurbs::rand(l[1],0)},k2{nurbs::rand(l[1],2),nurbs::rand(l[0],2)};
            const bool binnen0=c.p.front().x<c.p.back().x;
            const P r0=c.p.front(),r1=c.p.back();
            std::vector<nurbs::Lus> gaten;
            if ((binnen0?r0.x:r1.x)>0) gaten.push_back(binnen0?k0:k2);
            g.vlak(binnen0?k2:k0,gaten);
            continue;
        }
        for (auto& lap:l) g.voeg(lap);
    }
    g.toets();
    return g;
}
Lichaam bol(P c,double d) {
    const double h=std::sqrt(.5);
    const Kromme boog=nurbs::keten({nurbs::bezier({P{0,0,-d},P{d,0,-d},P{d,0,0}},{1,h,1}),
                                    nurbs::bezier({P{d,0,0},P{d,0,d},P{0,0,d}},{1,h,1})});
    Lichaam g=omwenteling({boog,nurbs::lijn(P{0,0,d},P{0,0,-d})},c,P{0,0,1},P{1,0,0});
    for (auto& v:g.velden) {
        auto a=std::make_shared<Analytisch>();
        a->soort=3; a->o=c; a->z=P{0,0,1}; a->x=P{1,0,0}; a->r=d; a->zin=true;
        v.analytisch=a;
    }
    return g;
}
Lichaam buis(P a,P b,double d) {
    const double L=norm(b-a);
    eis(L>0,"offset: ribbe van lengte nul");
    const P z=(b-a)/L,x=loodrecht_op(z);
    Lichaam g=omwenteling({nurbs::lijn(P{0,0,0},P{d,0,0}),nurbs::lijn(P{d,0,0},P{d,0,L}),nurbs::lijn(P{d,0,L},P{0,0,L}),
                           nurbs::lijn(P{0,0,L},P{0,0,0})},a,z,x);
    for (auto& v:g.velden) if (v.lap.gu) {
        auto e=std::make_shared<Analytisch>();
        e->soort=1; e->o=a; e->z=z; e->x=x; e->r=d; e->zin=true;
        v.analytisch=e;
    }
    return g;
}
// Een buis om een cirkelboog (middelpunt c, as z, straal rho) van a naar b: een torussector met vlakke kappen.
// m: een punt van de boog tussen a en b (de zin om z: de boog loopt van a naar b tegen de klok in om z, anders om -z).
Lichaam torusbuis(P c,P z,double rho,P a,P b,P m_boog,double d) {
    eis(d<rho,"offset: buis om een cirkelribbe met een straal tot de afstand (spiltorus)");
    const P x=(a-c)/norm(a-c);
    auto tegen_klok=[&](P zz,P q) { const P yy=kruis(zz,x); const double t=wis::atan2(dot(q-c,yy),dot(q-c,x)); return t>1e-12?t:t+2*wkern::pi_d; };
    if (tegen_klok(z,m_boog)>tegen_klok(z,b)) z=z*-1.;
    const P y=kruis(z,x);
    const double h=tegen_klok(z,b);
    const double w=std::sqrt(.5);
    // Doorsnede: een cirkel met straal d rond (rho, 0, 0) in het xz-vlak (vier kwarten).
    const P m{rho,0,0};
    std::vector<Kromme> kw;
    const P q[4]={m+P{d,0,0},m+P{0,0,d},m-P{d,0,0},m-P{0,0,d}};
    for (int i=0;i<4;++i) {
        const P p0=q[i],p1=q[(i+1)%4];
        kw.push_back(nurbs::bezier({p0,p0+(p1-m)*1.,p1},{1,w,1}));
    }
    auto terug=[&](P p){ return c+x*p.x+y*p.y+z*p.z; };
    Lichaam g;
    nurbs::Lus begin,eind;
    for (auto& k:kw) {
        Lap l=nurbs::draai(k,0,h);
        for (auto& rij:l.p) for (auto& p:rij) p=terug(p);
        Kromme b0=k;
        for (auto& p:b0.p) p=terug(p);
        b0.p=l.p.front();
        Kromme b1=k;
        b1.p=l.p.back();
        b1.w.clear();
        for (std::size_t j=0;j<k.p.size();++j) b1.w.push_back(l.w.back()[j]);
        begin.push_back(b0); eind.push_back(b1);
        g.voeg(l);
        auto e=std::make_shared<Analytisch>();
        e->soort=4; e->o=c; e->z=z; e->x=x; e->k=rho; e->r=d; e->zin=true;
        g.velden.back().analytisch=e;
    }
    if (h<2*wkern::pi_d-1e-12) { g.vlak(begin); g.vlak(nurbs::keer(eind)); }
    g.toets();
    return g;
}

// Een volle torus om de cirkel (middelpunt c, as z, straal rho) met buisstraal d: twee halve omwentelingen van de vier
// kwarten van de doorsnede (draai_kwarten: cos en sin op de kwarten precies), in een assenstelsel met x loodrecht op z
// (bij een as langs een coördinaatas zelf een coördinaatas): geen kappen en geen naad op een afgeronde hoek.
Lichaam volle_torus(P c,P z,double rho,double d) {
    eis(d<rho,"offset: buis om een cirkelribbe met een straal tot de afstand (spiltorus)");
    const P x=loodrecht_op(z),y=kruis(z,x);
    const double w=std::sqrt(.5);
    const P m{rho,0,0};
    const P q[4]={m+P{d,0,0},m+P{0,0,d},m-P{d,0,0},m-P{0,0,d}};
    auto terug=[&](P p){ return c+x*p.x+y*p.y+z*p.z; };
    Lichaam g;
    for (int i=0;i<4;++i) {
        const P p0=q[i],p1=q[(i+1)%4];
        const Kromme k=nurbs::bezier({p0,p0+(p1-m),p1},{1,w,1});
        for (int h=0;h<2;++h) {
            Lap l=nurbs::draai_kwarten(k,2*h,2);
            for (auto& rij:l.p) for (auto& p:rij) p=terug(p);
            g.voeg(l);
            auto e=std::make_shared<Analytisch>();
            e->soort=4; e->o=c; e->z=z; e->x=x; e->k=rho; e->r=d; e->zin=true;
            g.velden.back().analytisch=e;
        }
    }
    g.toets();
    return g;
}

// Het deel van de volle torus om een gesloten scherpe bolle cirkelribbe tussen een vlak vlak loodrecht op de as en een
// cilinder om die as dat niet al in de normaalvegen van beide vlakken ligt: de omwenteling van het kwart van de
// doorsnede tussen hun uitwendige normalen (sz langs de as, sr van de as af). Zijn twee vlakke kanten zijn precies de
// stroken van beide vegen langs de ribbe (een ring in het vlak, een cilinder met de straal van de ribbe), en de randen
// van het torusvlak precies de verschoven randen van beide vlakken: de vereniging ziet samenvallende vlakken en ribben,
// geen ribbe die alleen op een ander oppervlak ligt (de verschoven rand van het ene vlak ligt op de volle torus).
Lichaam torus_wig(P c,P z,double rho,double d,int sr,int sz) {
    // Naar de as toe (sr < 0) met d >= rho loopt het kwart over de as: alleen het deel met rho >= 0 (wat erover
    // ligt, ligt dichter bij de ribbe aan de overkant en zit in het deel van die kant). Dan wordt de ring een schijf en
    // eindigt de boog op de as in (0, sz a), a = sqrt(d^2 - rho^2): een stuk van een spiltorus met zijn top op de as.
    const bool over_as=sr<0 && d>=rho;
    const P x=loodrecht_op(z),y=kruis(z,x);
    const P m{rho,0,0};
    // De boog om m van p0 naar p1 (tegen de klok in, hoogstens een kwart): middelpool het snijpunt van de raaklijnen.
    auto boog_om_m=[&](P p0,P p1) {
        const P a=p0-m,b=p1-m;
        const double aa=dot(a,a),ab=dot(a,b);
        return nurbs::bezier({p0,m+(a+b)*(aa/(aa+ab)),p1},{1,std::sqrt((1+ab/aa)/2),1});
    };
    std::vector<Kromme> profiel;
    if (!over_as) {
        const P A{rho+sr*d,0,0},B{rho,0,sz*d};
        // Het kwart van A naar B om m, tegen de klok in in (rho, h): anders van B naar A.
        const bool tegen=sr*sz>0;
        const P van=tegen?A:B,naar=tegen?B:A;
        profiel={boog_om_m(van,naar),nurbs::lijn(naar,m),nurbs::lijn(m,van)};
    } else {
        const double a=std::sqrt(d*d-rho*rho);
        const P O{0,0,0},T{rho,0,sz*d},X{0,0,sz*a};
        if (sz>0) profiel={nurbs::lijn(m,T),boog_om_m(T,X),nurbs::lijn(X,O),nurbs::lijn(O,m)};
        else profiel={nurbs::lijn(m,O),nurbs::lijn(O,X),boog_om_m(X,T),nurbs::lijn(T,m)};
    }
    auto terug=[&](P q){ return c+x*q.x+y*q.y+z*q.z; };
    Lichaam g;
    for (const Kromme& k:profiel) {
        bool op_as=true;
        for (auto& q:k.p) op_as=op_as && q.x==0;
        if (op_as) continue;
        // Vier kwartslagen: elk vlak blijft binnen 170 graden om de as (één rationaal stuk na het inlezen).
        std::array<Lap,4> l{nurbs::draai_kwarten(k,0,1),nurbs::draai_kwarten(k,1,1),nurbs::draai_kwarten(k,2,1),
                            nurbs::draai_kwarten(k,3,1)};
        for (auto& lap:l) for (auto& rij:lap.p) for (auto& q:rij) q=terug(q);
        if (k.g==1 && k.p.front().z==k.p.back().z) {
            // De ring (of schijf) in het vlak.
            const nurbs::Lus k0{nurbs::rand(l[0],0),nurbs::rand(l[1],0),nurbs::rand(l[2],0),nurbs::rand(l[3],0)},
                             k2{nurbs::rand(l[3],2),nurbs::rand(l[2],2),nurbs::rand(l[1],2),nurbs::rand(l[0],2)};
            const bool binnen0=k.p.front().x<k.p.back().x;
            std::vector<nurbs::Lus> gaten;
            if ((binnen0?k.p.front().x:k.p.back().x)>0) gaten.push_back(binnen0?k0:k2);
            g.vlak(binnen0?k2:k0,gaten);
            auto e=std::make_shared<Analytisch>();
            e->soort=0; e->o=c; e->x=x; e->z=dot(g.velden.back().n,z)>0?z:z*-1.; e->zin=true;
            g.velden.back().analytisch=e;
            continue;
        }
        const bool boog=k.g==2;
        for (auto& lap:l) {
            g.voeg(lap);
            auto e=std::make_shared<Analytisch>();
            e->o=c; e->z=z; e->x=x;
            if (boog) { e->soort=4; e->k=rho; e->r=d; e->zin=true; }
            else { e->soort=1; e->r=rho; e->zin=sr<0; }
            g.velden.back().analytisch=e;
        }
    }
    g.toets();
    return g;
}

// De doos [laag - m, hoog + m] als gesloten lichaam (zes vlakke vlakken, buitenlussen tegen de klok in van buiten).
Lichaam doos(const double laag[3],const double hoog[3],double m) {
    const double a[3]={laag[0]-m,laag[1]-m,laag[2]-m},b[3]={hoog[0]+m,hoog[1]+m,hoog[2]+m};
    auto hoek=[&](int i){ return P{i&1?b[0]:a[0],i&2?b[1]:a[1],i&4?b[2]:a[2]}; };
    auto vlak=[&](Lichaam& g,int p,int q,int r,int s) {
        g.vlak({nurbs::lijn(hoek(p),hoek(q)),nurbs::lijn(hoek(q),hoek(r)),nurbs::lijn(hoek(r),hoek(s)),
                nurbs::lijn(hoek(s),hoek(p))});
        auto e=std::make_shared<Analytisch>();
        e->soort=0; e->o=g.velden.back().c; e->z=g.velden.back().n; e->x=loodrecht_op(e->z); e->zin=true;
        g.velden.back().analytisch=e;
    };
    Lichaam g;
    vlak(g,0,2,3,1); vlak(g,4,5,7,6); // z laag, z hoog
    vlak(g,0,1,5,4); vlak(g,2,6,7,3); // y laag, y hoog
    vlak(g,0,4,6,2); vlak(g,1,3,7,5); // x laag, x hoog
    g.toets();
    return g;
}

// Uitwendige normaal van vlak v in q (op de drager).
P normaal_in(const Veld& v,P q) {
    if (!v.lap.gu) return v.n;
    if (!v.analytisch) {
        // Een lap zonder drager: de normaal van de lap in het voetpunt van q.
        const nurbs::Kaart k(v,q);
        const P uv=k.uv(q);
        const auto j=k.oppervlak(uv.x,uv.y);
        P n=kruis(j.du,j.dv);
        n=n/norm(n);
        return v.om?n*-1.:n;
    }
    const Analytisch& a=*v.analytisch;
    P n;
    if (a.soort==3) n=q-a.o;
    else { const P z=a.z/norm(a.z); n=q-a.o; n=n-z*dot(n,z); }
    n=n/norm(n);
    return a.zin?n:n*-1.;
}
}

// Krimpen van een bol lichaam (elke ribbe bol of exact rakend). Voor een bol lichaam K is K |* t de doorsnede over alle
// eenheidsrichtingen n van de halfruimten n.x <= h_K(n) - t, h_K de steunfunctie (Rossignac en Requicha 1986, 2.4:
// (A n* B) |* t = (A |* t) n* (B |* t), met K de doorsnede van zijn steunhalfruimten). Per vlak:
// - een vlak vlak: zijn halfruimte, t naar binnen verschoven (de doorsnede met een prisma voorbij dat vlak eraf);
// - een bol cilinder- of bolvlak met straal r > t: zijn richtingen geven het evenwijdige vlak met straal r - t binnen
//   de wig van zijn normalen; eraf gaat zijn veeg van t naar buiten tot t naar binnen;
// - zo'n vlak met r <= t: elke normaal n ervan is een niet-negatieve combinatie a n1 + b n2 (a + b >= |a n1 + b n2|) van de
//   normalen van de vlakke vlakken die het langs zijn rechte randen raken; met n.(x - c) <= r - t <= 0 volgt de eis dan uit
//   die van n1 en n2: geen eigen stuk, de afronding verdwijnt en de vlakken ernaast snijden elkaar scherp. Voor een bolvlak
//   tussen zulke cilindervlakken (een hoekbol) evenzo. Anders een weigering.
// Een scherpe bolle ribbe geeft niets: ook haar richtingen zijn combinaties van die van haar twee vlakken.
using Vrij=std::vector<std::pair<P,P>>; // vlakken (punt, normaal) waarvan de scherpe ribben de opening niet beletten
static rolbal::Romp offset_intern(const rolbal::Romp& r,double d,const Vrij& vrij);
static rolbal::Romp bol_krimpen(const rolbal::Romp& r,const Lichaam& S,const std::vector<char>& soort,const std::vector<int>& heen,
                         const std::vector<int>& terug,double t,const Vrij& vrij) {
    double laag[3]={1e300,1e300,1e300},hoog[3]={-1e300,-1e300,-1e300};
    for (auto& p:S.punten) {
        const double c[3]={p.x,p.y,p.z};
        for (int j=0;j<3;++j) { laag[j]=std::min(laag[j],c[j]); hoog[j]=std::max(hoog[j],c[j]); }
    }
    const P midden{(laag[0]+hoog[0])/2,(laag[1]+hoog[1])/2,(laag[2]+hoog[2])/2};
    const double diag=norm(P{hoog[0]-laag[0],hoog[1]-laag[1],hoog[2]-laag[2]})+1;
    auto buur=[&](std::size_t f,int id)->int {
        const std::size_t e=std::size_t(std::abs(id)-1);
        return heen[e]==int(f)?terug[e]:heen[e];
    };
    // Een vlak vlak: zonder lap, of een lap zonder drager met al zijn polen exact in één vlak.
    auto plat=[&](const Veld& v) {
        if (!v.lap.gu) return true;
        if (v.analytisch) return v.analytisch->soort==0;
        std::vector<std::array<double,3>> q;
        for (auto& rij:v.lap.p) for (P x:rij) q.push_back({x.x,x.y,x.z});
        std::size_t i1=0,i2=0;
        for (std::size_t j=1;j<q.size() && !i1;++j) if (q[j]!=q[0]) i1=j;
        if (!i1) return false;
        for (std::size_t j=1;j<q.size() && !i2;++j) {
            const P a{q[i1][0]-q[0][0],q[i1][1]-q[0][1],q[i1][2]-q[0][2]},b{q[j][0]-q[0][0],q[j][1]-q[0][1],q[j][2]-q[0][2]};
            if (norm(kruis(a,b))>0) i2=j;
        }
        if (!i2) return false;
        for (auto& x:q) if (exact::orient3d(q[0].data(),q[i1].data(),q[i2].data(),x.data())!=0) return false;
        return true;
    };
    auto vlak_vlak=[&](int f) { return f>=0 && plat(S.velden[std::size_t(f)]); };
    // Een cilindervlak met r <= t zonder eigen stuk: elke rechte rand (langs de as) raakt een vlak vlak.
    auto cilinder_overbodig=[&](std::size_t f) {
        int lijnen=0;
        for (auto& l:S.velden[f].lussen) for (int id:l) {
            const std::size_t e=std::size_t(std::abs(id)-1);
            const Kromme& k=S.ribben[e].kromme;
            if (!(k.g==1 && k.p.size()==2)) continue;
            if (soort[e]!='r' || !vlak_vlak(buur(f,id))) return false;
            ++lijnen;
        }
        return lijnen>=2;
    };
    // Een hoekbol zonder eigen stuk: elke buur een rakend cilindervlak met dezelfde straal dat zelf geen stuk krijgt.
    auto bol_overbodig=[&](std::size_t f) {
        const Analytisch& a=*S.velden[f].analytisch;
        bool ok=true;
        for (auto& l:S.velden[f].lussen) for (int id:l) {
            const int g=buur(f,id);
            const std::size_t e=std::size_t(std::abs(id)-1);
            ok=ok && soort[e]=='r' && g>=0 && S.velden[std::size_t(g)].analytisch && S.velden[std::size_t(g)].analytisch->soort==1 &&
               S.velden[std::size_t(g)].analytisch->r==a.r && cilinder_overbodig(std::size_t(g));
        }
        return ok;
    };
    std::vector<Lichaam> stukken;
    std::vector<std::string> wat;
    std::vector<std::size_t> bollen,cilinders;
    // Krimp onder de kleinste straal: K = X + B(rho) met X = K |* rho (een bol lichaam met een gladde rand, elk vlak vlak of
    // bol met krommingsstraal >= rho: een bol met straal rho rolt vrij binnen K, Blaschke), en dan K |* t = X + B(rho - t)
    // (steunfuncties: h = h_X + rho - t; Rossignac en Requicha 1986, 2.5: afronden is krimpen en dan groeien). Dus eerst
    // tot rho krimpen (alle afrondingen met straal rho verdwijnen) en dan rho - t groeien: geen evenwijdige afronding
    // tegen een verschoven vlak samen te stellen. Ribben in een vrij vlak (de top van een verlengde schil) mogen scherp
    // zijn: daar wijkt het resultaat af, alleen boven dat vlak min 2 rho - t.
    {
        double rho=1e300;
        for (std::size_t f=0;f<S.velden.size();++f) {
            const Veld& v=S.velden[f];
            if (v.lap.gu && v.analytisch && (v.analytisch->soort==1 || v.analytisch->soort==3) && v.analytisch->zin)
                rho=std::min(rho,v.analytisch->r);
        }
        auto in_vrij=[&](const Veld& v) {
            if (v.lap.gu || !plat(v)) return false;
            for (auto& [o,n]:vrij) {
                bool op=std::abs(dot(n,v.n))==1;
                for (auto& l:v.lussen) for (int id:l) for (P x:S.ribben[std::size_t(std::abs(id)-1)].kromme.p)
                    op=op && dot(x-o,n)==0;
                if (op) return true;
            }
            return false;
        };
        bool glad=rho<1e300 && t<rho;
        for (std::size_t e=0;glad && e<soort.size();++e)
            if (soort[e]!='r') glad=in_vrij(S.velden[std::size_t(heen[e])]) || in_vrij(S.velden[std::size_t(terug[e])]);
        // Rechtstreeks. Verdwijnt elk gekromd vlak bij krimpen tot zijn straal (een bol cilindervlak dat langs zijn rechte
        // randen vlakke vlakken raakt, een hoekbol tussen zulke cilindervlakken met dezelfde straal), dan is K |* s voor s
        // vanaf de grootste straal R de snijding van de steunhalfruimten van de vlakke vlakken, elk s verschoven
        // (steunfunctie, offset.md 2), en met alle stralen gelijk aan R en een gladde rand K |* t = (K |* R) groei (R - t)
        // (Blaschke; Rossignac en Requicha 1986, 2.5). Die snijding en die groei rechtstreeks, met de exacte beslissingen
        // van de opening (rolbal::halfruimten): de topologie volgt uit de vlakken, elk hoekpunt wordt één keer berekend
        // (Sugihara en Iri: topologie eerst). De booleaanse weg hieronder snijdt K met prisma's precies langs de assen en
        // raaklijnen van de afrondingen (samenvallende ribben), wat in doubles alleen toevallig exact uitkomt. Weigert de
        // snijding, dan die weg.
        {
            double R=0;
            bool alle=true,gekromd=false;
            for (std::size_t f=0;f<S.velden.size() && alle;++f) {
                const Veld& v=S.velden[f];
                if (plat(v)) continue;
                gekromd=true;
                const Analytisch* a=v.analytisch.get();
                alle=a && a->zin && ((a->soort==1 && cilinder_overbodig(f)) || (a->soort==3 && bol_overbodig(f)));
                if (alle) R=std::max(R,a->r);
            }
            if (alle && gekromd && (t>=R || (glad && rho==R))) {
                double maat=1;
                for (auto& p:S.punten) maat=std::max({maat,std::abs(p.x),std::abs(p.y),std::abs(p.z)});
                std::vector<rolbal::Vlak> vl;
                for (std::size_t f=0;f<S.velden.size();++f) {
                    const Veld& v=S.velden[f];
                    if (!plat(v)) continue;
                    rolbal::Vlak w;
                    w.d.soort=rolbal::Drager::vlak;
                    if (v.analytisch && v.analytisch->soort==0) {
                        w.d.o=v.analytisch->o; w.d.z=v.analytisch->z; w.d.x=v.analytisch->x; w.zin=v.analytisch->zin;
                    } else {
                        const P q=S.punten[S.ribben[std::size_t(std::abs(v.lussen[0][0])-1)].a];
                        const P n=v.lap.gu?normaal_in(v,q):v.n;
                        w.d.o=q; w.d.z=n/norm(n); w.d.x=loodrecht_op(w.d.z); w.zin=true;
                    }
                    vl.push_back(w);
                }
                std::string reden;
                auto uit=t>=R?rolbal::halfruimten(vl,t,0,maat,reden):rolbal::halfruimten(vl,R,R-t,maat,reden);
                if (uit) {
                    uit->afwijking=std::max(uit->afwijking,r.afwijking);
                    return *uit;
                }
                if (omgeving_gezet("WKERN_ROND_SPOOR")) std::fprintf(stderr,"bol krimpen rechtstreeks: %s\n",reden.c_str());
            }
        }
        if (glad) {
            rolbal::Romp X=offset_intern(r,-rho,vrij);
            return offset(X,rho-t);
        }
        // Krimp voorbij de kleinste straal: eerst tot die straal (de afrondingen met die straal verdwijnen precies, de
        // verschoven vlakken gaan door hun raaklijnen), dan de rest: (K |* a) |* b = K |* (a + b) (Rossignac en Requicha
        // 1986, 2.5). Zo snijdt geen verschoven vlak vlak naast een raaklijn een strook van t - rho breed af.
        if (rho<1e300 && t>rho) {
            rolbal::Romp X=offset_intern(r,-rho,vrij);
            return offset(X,rho-t);
        }
    }
    for (std::size_t f=0;f<S.velden.size();++f) {
        const Veld& v=S.velden[f];
        if (plat(v)) continue;
        const Analytisch* a=v.analytisch.get();
        eis(a && (a->soort==1 || a->soort==3) && a->zin,
            "offset: krimpen van een bol lichaam alleen met vlakke en bolle cilinder- en bolvlakken");
        (a->soort==3?bollen:cilinders).push_back(f);
    }
    for (std::size_t f:bollen) {
        const Analytisch& a=*S.velden[f].analytisch;
        if (a.r>t) { stukken.push_back(veeg_krimp(S,f,t,t,nullptr)); wat.push_back("veeg van bolvlak "+std::to_string(f)); continue; }
        // Een hoekbol: elke buur een cilindervlak met dezelfde straal dat zelf geen stuk krijgt.
        bool ok=true;
        for (auto& l:S.velden[f].lussen) for (int id:l) {
            const int g=buur(f,id);
            const std::size_t e=std::size_t(std::abs(id)-1);
            ok=ok && soort[e]=='r' && g>=0 && S.velden[std::size_t(g)].analytisch && S.velden[std::size_t(g)].analytisch->soort==1 &&
               S.velden[std::size_t(g)].analytisch->r==a.r && cilinder_overbodig(std::size_t(g));
        }
        eis(ok,"offset: krimp tot voorbij de straal van een bolvlak dat niet tussen afrondingen langs vlakke vlakken ligt");
    }
    for (std::size_t f:cilinders) {
        const Analytisch& a=*S.velden[f].analytisch;
        if (a.r>t) { stukken.push_back(veeg_krimp(S,f,t,t,nullptr)); wat.push_back("veeg van cilindervlak "+std::to_string(f)); continue; }
        eis(cilinder_overbodig(f),"offset: krimp tot voorbij de straal van een cilindervlak dat niet langs vlakke vlakken rakend ligt");
    }
    // De halfruimten van de vlakke vlakken: een prisma voorbij het verschoven vlak, ruim over het lichaam.
    for (std::size_t f=0;f<S.velden.size();++f) {
        const Veld& v=S.velden[f];
        if (!plat(v)) continue;
        const P q=S.punten[S.ribben[std::size_t(std::abs(v.lussen[0][0])-1)].a];
        P n=v.lap.gu?normaal_in(v,q):v.n;
        if (v.analytisch && v.analytisch->soort==0) n=v.analytisch->z*(v.analytisch->zin?1.:-1.);
        n=n/norm(n);
        const double h=dot(n,q)-t;
        P c0=midden-n*(dot(n,midden)-h);
        const double nn[3]={n.x,n.y,n.z};
        double* cc[3]={&c0.x,&c0.y,&c0.z};
        for (int j=0;j<3;++j) if (std::abs(nn[j])==1) *cc[j]=nn[j]*h;
        const P u=loodrecht_op(n),w=kruis(n,u);
        const P b[4]={c0-u*diag-w*diag,c0+u*diag-w*diag,c0+u*diag+w*diag,c0-u*diag+w*diag};
        P o[4];
        for (int i=0;i<4;++i) o[i]=b[i]+n*(2*diag);
        Lichaam g;
        auto zijde=[&](P p0,P p1,P p2,P p3) {
            g.vlak({nurbs::lijn(p0,p1),nurbs::lijn(p1,p2),nurbs::lijn(p2,p3),nurbs::lijn(p3,p0)});
        };
        zijde(b[0],b[3],b[2],b[1]); // de onderkant op het verschoven vlak, naar -n gericht
        zijde(o[0],o[1],o[2],o[3]);
        for (int i=0;i<4;++i) zijde(b[i],b[(i+1)%4],o[(i+1)%4],o[i]);
        g.toets();
        stukken.push_back(std::move(g));
        wat.push_back("halfruimte van vlak "+std::to_string(f));
    }
    lappen::Opties o;
    const bool spoor=omgeving_gezet("WKERN_ROND_SPOOR");
    Lichaam U=S;
    for (std::size_t i=0;i<stukken.size();++i) {
        if (spoor) std::fprintf(stderr,"bol krimpen: aftrekking %zu van %zu, %s\n",i+1,stukken.size(),wat[i].c_str());
        try { U=lappen::booleaans(U,stukken[i],'-',o); }
        catch (const std::exception& e) {
            const std::string w=e.what();
            if (w.find("leeg")!=std::string::npos) throw NietOndersteund("offset: het lichaam krimpt helemaal weg ("+w+")");
            throw NietOndersteund(w+" (bij de "+wat[i]+")");
        }
    }
    eis(!U.velden.empty(),"offset: het lichaam krimpt helemaal weg");
    rolbal::Romp uit=rolbal::lees_step_tekst(step_tekst(U));
    uit.afwijking=std::max(uit.afwijking,r.afwijking);
    return uit;
}

rolbal::Romp algemene_offset(const rolbal::Romp& r,double d) { return offset_intern(r,d,{}); }
static rolbal::Romp offset_intern(const rolbal::Romp& r,double d,const Vrij& vrij) {
    eis(d!=0,"offset: afstand nul");
    // Krimpen is het complement groeien (Rossignac en Requicha 1986, 2.1: S |* t = c*((c*S) |* t)): van S gaan alle
    // punten binnen t van de rand af. Een punt p van S met afstand tot de rand onder t heeft een dichtste randpunt q
    // (2.6): binnen een vlak (p op de normaal naar binnen), op een ribbe die voor het complement bol is (een holle
    // ribbe van S: p in de buis), of in een hoekpunt van zulke ribben (p in de bol). Dus
    //     S |* t = S - (de vegen naar binnen) - (de buizen om de holle ribben) - (de bollen in hun hoeken),
    // dezelfde stukken als bij groeien met bol en hol verwisseld. Vlakken die verdwijnen volgen uit de aftrekking.
    const bool krimp=d<0;
    const double t=std::abs(d);
    const Lichaam S=rolbal::lichaam(r);
    double maat=1;
    for (auto& p:S.punten) maat=std::max({maat,std::abs(p.x),std::abs(p.y),std::abs(p.z)});
    // Per ribbe de twee vlakken (heen, terug) en of ze scherp en bol is.
    const std::size_t nr=S.ribben.size();
    std::vector<int> heen(nr,-1),terug(nr,-1);
    for (std::size_t f=0;f<S.velden.size();++f) for (auto& l:S.velden[f].lussen) for (int id:l)
        (id>0?heen:terug)[std::size_t(std::abs(id)-1)]=int(f);
    // Rakend (exact): vlak en cilinder (cilinder_raakt_vlak), twee dragers op hetzelfde oppervlak, cilinder en bol met
    // dezelfde straal en het middelpunt op de as.
    auto rakend=[&](const Veld& a,const Veld& b)->bool {
        const Analytisch* x=a.analytisch.get();
        const Analytisch* y=b.analytisch.get();
        if (!x || !y) return false;
        if (x->soort>y->soort) std::swap(x,y);
        const double zo[3]={y->o.x,y->o.y,y->o.z},zz[3]={y->z.x,y->z.y,y->z.z};
        if (x->soort==0 && y->soort==1) {
            std::array<std::array<double,3>,3> p;
            if (!drie(x==a.analytisch.get()?a:b,p)) return false;
            return exact::cilinder_raakt_vlak(p[0].data(),p[1].data(),p[2].data(),zo,zz,y->r)!=0;
        }
        if (x->soort==1 && y->soort==3) {
            const double xo[3]={x->o.x,x->o.y,x->o.z},xz[3]={x->z.x,x->z.y,x->z.z};
            return x->r==y->r && exact::bol_raakt_cilinder(zo,0,xo,xz,0);
        }
        if (x->soort==y->soort && (x->soort==1 || x->soort==3)) {
            const double xo[3]={x->o.x,x->o.y,x->o.z},xz[3]={x->z.x,x->z.y,x->z.z};
            if (x->soort==3) return x->o==y->o && x->r==y->r;
            // Dezelfde cilinder: gelijke straal, evenwijdige assen, het punt van de ene op de as van de andere.
            return x->r==y->r && exact::evenwijdig(xz,zz) && exact::bol_raakt_cilinder(zo,0,xo,xz,0);
        }
        return false;
    };
    std::vector<char> soort(nr,'h'); // 'r' rakend, 'b' scherp bol, 'h' scherp hol
    for (std::size_t e=0;e<nr;++e) {
        eis(heen[e]>=0 && terug[e]>=0,"offset: ribbe zonder twee vlakken");
        const Veld& v1=S.velden[std::size_t(heen[e])];
        const Veld& v2=S.velden[std::size_t(terug[e])];
        // Rakend: exact op de dragers, of door constructie (Romp::raak: een afronding raakt de vlakken waarop haar bol
        // rolde, ook waar dat in doubles niet exact uitkomt).
        if (rakend(v1,v2) || (v1.analytisch && v2.analytisch && rolbal::raken_door_constructie(r,*v1.analytisch,*v2.analytisch))) {
            soort[e]='r';
            continue;
        }
        const Kromme& k=S.ribben[e].kromme;
        auto [q,t]=k.raak(.5);
        const P n1=normaal_in(v1,q),n2=normaal_in(v2,q);
        const P c=kruis(n1,n2);
        const double s=dot(c,t)/std::max(1e-300,norm(t));
        eis(std::abs(s)>1e-9,"offset: ribbe tussen bijna rakende vlakken (niet exact rakend)");
        soort[e]=s>0?'b':'h';
    }
    // De ribben met een buis: bij groeien de scherpe bolle, bij krimpen de scherpe holle.
    const char buisribbe=krimp?'h':'b';
    if (krimp && std::find(soort.begin(),soort.end(),'h')==soort.end()) return bol_krimpen(r,S,soort,heen,terug,t,vrij);
    // De stukken: elke normaalveeg, elke buis om een scherpe bolle ribbe, elke bol in een hoek.
    std::vector<Lichaam> stukken,tot_as,over_as;
    std::vector<std::string> wat,wat_tot_as,wat_over_as;
    for (std::size_t f=0;f<S.velden.size();++f) {
        const Veld& v=S.velden[f];
        const Analytisch* a=v.analytisch.get();
        if (krimp && v.lap.gu && a && (a->soort==1 || a->soort==3) && a->zin && a->r<=t) {
            // Een bol gekromd vlak met een straal tot de krimp: de normalen naar binnen lopen door de as of het middelpunt
            // (de negatieve normaaloffset van een bol over zijn straal is zijn middelpunt, Rossignac en Requicha 1986,
            // 2.6). Alleen de sector tot de as of het middelpunt: een punt voorbij de as ligt op de normaal van het
            // verste punt van zijn doorsnedecirkel, niet van het dichtste, dus zijn dichtste randpunt ligt elders en
            // het stuk van dat punt bevat het (de globale trim voorbij de focale verzameling, vegen.md 1).
            const Afb as=a->soort==1?schaling_om_as(*a,0):op_middelpunt(*a);
            tot_as.push_back(veeg_krimp(S,f,t,t,&as));
            wat_tot_as.push_back("veeg van vlak "+std::to_string(f)+" naar binnen tot "+(a->soort==1?"de as":"het middelpunt"));
            continue;
        }
        if (!krimp && v.lap.gu && a && a->soort==1 && !a->zin && a->r<=d) {
            // Een hol cilindervlak met een straal tot de afstand: de normalen lopen door de as. Tot de as is de veeg de
            // sector van het vlak naar de as (het beeld valt op de as ineen); voorbij de as de sector naar het beeld met
            // k = (r - d) / r < 0, het vlak gedraaid om de as over een halve slag met straal d - r.
            // Beide stukken raken elkaar alleen langs de as: eerst alle sectoren tot de as (vóór de andere stukken: samen
            // vullen ze het holle vlak tot de as, en de vegen van de buren liggen daarna in het gevulde deel in plaats van
            // met hun randen op het holle vlak), die erover als laatste.
            const std::string naam="normaalveeg van vlak "+std::to_string(f)+" (hol, door de as)";
            tot_as.push_back(veeg_tussen(S,f,Afb{},schaling_om_as(*a,0),true,false,nullptr,false));
            wat_tot_as.push_back(naam+", tot de as");
            if (a->r<d) {
                auto e=std::make_shared<Analytisch>(*a);
                e->r=d-a->r;
                e->zin=true;
                over_as.push_back(veeg_tussen(S,f,schaling_om_as(*a,0),schaling_om_as(*a,(a->r-d)/a->r),false,true,e,true));
                wat_over_as.push_back(naam+", voorbij de as");
            }
            continue;
        }
        if (krimp) {
            // Naar buiten hoogstens t, en bij een hol gekromd vlak niet tot zijn as.
            const double e=v.lap.gu && a && !a->zin?std::min(t,a->r/2):t;
            stukken.push_back(veeg_krimp(S,f,e,t,nullptr));
        } else stukken.push_back(veeg(S,f,d));
        wat.push_back("normaalveeg van vlak "+std::to_string(f)+(v.lap.gu?" (lap)":" (vlak)"));
    }
    if (krimp) {
        // Eerst de sectoren tot een middelpunt, dan die tot een as, dan de rest: een punt van S waar een bolstuk, de
        // afrondingen eromheen en de vlakken samenkomen verliest zo eerst het stuk om het hoekpunt, dan de stukken langs
        // de ribben; in de andere volgorde raken de overgebleven stukken elkaar tussendoor alleen langs een ribbe (geen
        // variëteit).
        std::vector<std::size_t> volgorde(tot_as.size());
        for (std::size_t i=0;i<volgorde.size();++i) volgorde[i]=i;
        std::stable_sort(volgorde.begin(),volgorde.end(),[&](std::size_t i,std::size_t j) {
            return (wat_tot_as[i].find("middelpunt")!=std::string::npos)>(wat_tot_as[j].find("middelpunt")!=std::string::npos);
        });
        std::vector<Lichaam> l;
        std::vector<std::string> w;
        for (std::size_t i:volgorde) { l.push_back(std::move(tot_as[i])); w.push_back(wat_tot_as[i]); }
        tot_as=std::move(l);
        wat_tot_as=std::move(w);
    }
    stukken.insert(stukken.begin(),std::make_move_iterator(tot_as.begin()),std::make_move_iterator(tot_as.end()));
    wat.insert(wat.begin(),wat_tot_as.begin(),wat_tot_as.end());
    // Per scherpe bolle ribbe haar drager: een lijnstuk, of een cirkel (middelpunt, as, straal) op een cilinder loodrecht
    // op de as of op een bol, in een vlak vlak.
    // sr, sz: de uitwendige normaal van de cilinder van de as af (1) of ernaartoe (-1), en die van het vlak langs z.
    struct Buisdrager { bool lijn=false; P cm,z; double rho=0; bool op_bol=false; int sr=0,sz=0; };
    std::map<std::size_t,Buisdrager> buisdrager;
    std::map<Id,std::vector<std::size_t>> bij_punt;
    for (std::size_t e=0;e<nr;++e) if (soort[e]==buisribbe) {
        const Kromme& k=S.ribben[e].kromme;
        bij_punt[S.ribben[e].a].push_back(e);
        bij_punt[S.ribben[e].b].push_back(e);
        Buisdrager bd;
        if (k.g==1 && k.p.size()==2) { bd.lijn=true; buisdrager[e]=bd; continue; }
        // Een cirkelribbe: op een cilinder- of bolvlak en in een vlak vlak (bij een cilinder loodrecht op de as).
        const Veld& v1=S.velden[std::size_t(heen[e])];
        const Veld& v2=S.velden[std::size_t(terug[e])];
        const Veld* c=v1.analytisch && v1.analytisch->soort==1?&v1:v2.analytisch && v2.analytisch->soort==1?&v2:nullptr;
        const Veld* p=!v1.lap.gu?&v1:!v2.lap.gu?&v2:nullptr;
        const Veld* b=v1.analytisch && v1.analytisch->soort==3?&v1:v2.analytisch && v2.analytisch->soort==3?&v2:nullptr;
        if (!c && b && p && p->analytisch && p->analytisch->soort==0) {
            // Op een bol: de snijcirkel van het vlak met de bol, om de loodlijn van het middelpunt op het vlak.
            const Analytisch& a=*b->analytisch;
            bd.z=p->analytisch->z/norm(p->analytisch->z);
            bd.cm=a.o+bd.z*dot(k.p.front()-a.o,bd.z);
            bd.rho=norm(k.p.front()-bd.cm);
            bd.op_bol=true;
            buisdrager[e]=bd;
            continue;
        }
        eis(c && p,"offset: scherpe bolle ribbe die geen lijnstuk of cirkel op een cilinder of bol in een vlak is");
        const Analytisch& a=*c->analytisch;
        bd.z=a.z/norm(a.z);
        const double zz[3]={bd.z.x,bd.z.y,bd.z.z};
        std::array<std::array<double,3>,3> pp;
        eis(drie(*p,pp) && exact::loodrecht(zz,pp[0].data(),pp[1].data()) && exact::loodrecht(zz,pp[0].data(),pp[2].data()),
            "offset: cirkelribbe niet in een vlak loodrecht op de as");
        bd.cm=a.o+bd.z*dot(k.p.front()-a.o,bd.z);
        bd.rho=a.r;
        // De wig ligt tussen de normalen naar de kant van de offset: naar buiten bij groeien, naar binnen bij krimpen.
        bd.sr=(a.zin?1:-1)*(krimp?-1:1);
        bd.sz=(dot(normaal_in(*p,k.p.front()),bd.z)>0?1:-1)*(krimp?-1:1);
        buisdrager[e]=bd;
    }
    // Loopt een scherpe bolle ribbe in punt pi raaklijnig door in precies één andere (geen hoek)?
    // De richting van ribbe e vanuit haar begin of haar eind, het punt uit.
    auto richting=[&](std::size_t e,bool begin) {
        auto [q,t]=S.ribben[e].kromme.raak(begin?0.:1.);
        return (begin?t:t*-1.)/norm(t);
    };
    auto is_hoek=[&](Id pi) {
        const auto& rib=bij_punt.at(pi);
        if (rib.size()!=2) return true;
        // Een gesloten ribbe (begin en eind in pi) of twee ribben.
        const P r0=richting(rib[0],rib[0]==rib[1] || S.ribben[rib[0]].a==pi);
        const P r1=richting(rib[1],rib[0]!=rib[1] && S.ribben[rib[1]].a==pi);
        return dot(r0,r1)>-1+1e-12;
    };
    // Eén buis per keten van ribben op dezelfde drager die zonder hoek in elkaar overlopen (een cirkel die door de
    // naden van haar vlakken in stukken ligt): geen kappen in die naden. Een gesloten cirkel wordt een volle torus.
    auto zelfde_drager=[&](std::size_t e,std::size_t f) {
        const auto& a=buisdrager.at(e);
        const auto& b=buisdrager.at(f);
        if (a.lijn || b.lijn) return a.lijn && b.lijn;
        const double za[3]={a.z.x,a.z.y,a.z.z},zb[3]={b.z.x,b.z.y,b.z.z};
        return a.cm==b.cm && a.rho==b.rho && exact::evenwijdig(za,zb);
    };
    std::vector<char> in_keten(nr,0);
    for (auto& [e0,bd0]:buisdrager) {
        if (in_keten[e0]) continue;
        // Terug naar het begin van de keten (of rond, als ze gesloten is).
        std::size_t e=e0;
        Id v=S.ribben[e].a;
        bool gesloten=false;
        for (std::size_t stap=0;stap<=nr;++stap) {
            if (is_hoek(v)) break;
            const auto& rib=bij_punt.at(v);
            const std::size_t f=rib[0]==e?rib[1]:rib[0];
            if (!zelfde_drager(e,f)) break;
            const Id w=S.ribben[f].a==v?S.ribben[f].b:S.ribben[f].a;
            e=f; v=w;
            if (e==e0) { gesloten=true; break; }
        }
        // Vooruit vanaf (e, v): de ribben in volgorde en de punten.
        std::vector<std::size_t> keten;
        std::vector<Id> punten{v};
        for (std::size_t stap=0;stap<=nr;++stap) {
            keten.push_back(e);
            in_keten[e]=1;
            const Id w=S.ribben[e].a==v?S.ribben[e].b:S.ribben[e].a;
            punten.push_back(w);
            v=w;
            if (is_hoek(v)) break;
            const auto& rib=bij_punt.at(v);
            const std::size_t f=rib[0]==e?rib[1]:rib[0];
            if (!zelfde_drager(e,f) || in_keten[f]) break;
            e=f;
        }
        const P a=S.punten[punten.front()],b=S.punten[punten.back()];
        if (bd0.lijn) {
            stukken.push_back(buis(a,b,t));
            wat.push_back(keten.size()>1?"buis om "+std::to_string(keten.size())+" lijnstukken":"buis om een lijnstuk");
            continue;
        }
        const auto& bd=buisdrager.at(keten.front());
        if (gesloten && !bd.op_bol) {
            stukken.push_back(torus_wig(bd.cm,bd.z,bd.rho,t,bd.sr,bd.sz));
            wat.push_back("torus om een gesloten cirkelribbe");
            continue;
        }
        if (gesloten) {
            stukken.push_back(volle_torus(bd.cm,bd.z,bd.rho,t));
            wat.push_back("volle torus om een cirkel");
            continue;
        }
        // Een punt van de keten tussen a en b: het midden van de middelste ribbe.
        const std::size_t m=keten[keten.size()/2];
        stukken.push_back(torusbuis(bd.cm,bd.z,bd.rho,a,b,S.ribben[m].kromme(.5),t));
        wat.push_back(bd.op_bol?"buis om een cirkelribbe op een bol":"buis om een cirkelribbe");
    }
    // Een hoek: een punt waar scherpe bolle ribben eindigen of niet raaklijnig doorlopen.
    for (auto& [pi,rib]:bij_punt) if (is_hoek(pi)) { stukken.push_back(bol(S.punten[pi],t)); wat.push_back("bol in een hoek"); }
    for (std::size_t i=0;i<over_as.size();++i) { stukken.push_back(std::move(over_as[i])); wat.push_back(wat_over_as[i]); }
    lappen::Opties o;
    const bool spoor=omgeving_gezet("WKERN_ROND_SPOOR");
    Lichaam U=S;
    for (std::size_t i=0;i<stukken.size();++i) {
        if (spoor) std::fprintf(stderr,"algemene offset: %s %zu van %zu, %s\n",krimp?"aftrekking":"vereniging",i+1,stukken.size(),
                                wat[i].c_str());
        try { U=lappen::booleaans(U,stukken[i],krimp?'-':'+',o); }
        catch (const std::exception& e) {
            const std::string w=e.what();
            if (krimp && w.find("leeg")!=std::string::npos) throw NietOndersteund("offset: het lichaam krimpt helemaal weg ("+w+")");
            throw NietOndersteund(w+" (bij de "+wat[i]+")");
        }
    }
    eis(!U.velden.empty(),"offset: het lichaam krimpt helemaal weg");
    rolbal::Romp uit=rolbal::lees_step_tekst(step_tekst(U));
    uit.afwijking=std::max(uit.afwijking,r.afwijking);
    return uit;
}

rolbal::Romp algemene_schil(const rolbal::Romp& r,const std::vector<P>& open,double t) {
    eis(t>0,"schil: dikte moet positief zijn");
    const Lichaam S=rolbal::lichaam(r);
    // De open vlakken: elk een vlak vlak door een gekozen punt.
    std::vector<std::size_t> gekozen;
    for (P p:open) {
        int beste=-1;
        for (std::size_t f=0;f<S.velden.size() && beste<0;++f) {
            const Veld& v=S.velden[f];
            if (v.lap.gu) continue;
            if (std::abs(dot(v.n,p-v.c))>1e-9*std::max(1.,norm(p))) continue;
            // p binnen de buitenlus: de projectie op het vlak, de lus als veelhoek van monsters.
            const P x=loodrecht_op(v.n),y=kruis(v.n,x);
            std::vector<std::array<double,2>> veel;
            for (int id:v.lussen[0]) {
                const Kromme& k=S.ribben[std::size_t(std::abs(id)-1)].kromme;
                for (int i=0;i<16;++i) { const P q=k(id>0?i/16.:1-i/16.); veel.push_back({dot(q-v.c,x),dot(q-v.c,y)}); }
            }
            const double px=dot(p-v.c,x),py=dot(p-v.c,y);
            bool in=false;
            for (std::size_t i=0,j=veel.size()-1;i<veel.size();j=i++)
                if ((veel[i][1]>py)!=(veel[j][1]>py) &&
                    px<(veel[j][0]-veel[i][0])*(py-veel[i][1])/(veel[j][1]-veel[i][1])+veel[i][0]) in=!in;
            if (in) beste=int(f);
        }
        eis(beste>=0,"schil: geen vlak vlak door een gekozen punt");
        gekozen.push_back(std::size_t(beste));
    }
    eis(!gekozen.empty(),"schil: geen open vlak");
    // Het verlengde lichaam: S plus het prisma over elk open vlak (zijn normaalveeg over 2t).
    // Verlengd over 2 t + 2 rho (rho de grootste straal van een gekromd vlak): krimpt het verlengde lichaam via de
    // opening (bol_krimpen), dan wijkt de holte alleen af boven het open vlak plus 3 t, buiten het lichaam.
    double rho=0;
    for (auto& v:S.velden) if (v.lap.gu && v.analytisch) rho=std::max(rho,v.analytisch->r);
    const double h=2*t+2*rho;
    lappen::Opties o;
    Lichaam V=S;
    Vrij vrij;
    for (std::size_t f:gekozen) {
        try { V=lappen::booleaans(V,veeg(S,f,h),'+',o); }
        catch (const std::exception& e) { throw NietOndersteund(std::string("schil: verlengen over een open vlak: ")+e.what()); }
        const P n=S.velden[f].n/norm(S.velden[f].n);
        vrij.push_back({S.velden[f].c+n*h,n});
    }
    rolbal::Romp verlengd=rolbal::lees_step_tekst(step_tekst(V));
    rolbal::erf_raak(verlengd,r);
    rolbal::Romp holte=offset_intern(verlengd,-t,vrij);
    Lichaam U;
    try { U=lappen::booleaans(S,rolbal::lichaam(holte),'-',o); }
    catch (const std::exception& e) { throw NietOndersteund(std::string("schil: het lichaam min de holte: ")+e.what()); }
    rolbal::Romp uit=rolbal::lees_step_tekst(step_tekst(U));
    uit.afwijking=std::max({uit.afwijking,r.afwijking,holte.afwijking});
    return uit;
}
}
