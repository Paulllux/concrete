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

// q -> A q + b.
struct Afb {
    double A[3][3]={{1,0,0},{0,1,0},{0,0,1}};
    P b{};
    P operator()(P q) const {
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
    const double k=(a->r+s*d)/a->r;
    eis(k>0,"offset: een hol gekromd vlak met een straal tot de afstand (de normaalveeg loopt door de as of het middelpunt)");
    if (a->soort==3) {
        // Schaling om het middelpunt.
        for (int i=0;i<3;++i) for (int j=0;j<3;++j) u.m.A[i][j]=i==j?k:0;
        u.m.b=a->o*(1-k);
    } else {
        // Schaling met k loodrecht op de as (o, z), langs de as niets: A = k I + (1 - k) z z^T.
        const P z=a->z/norm(a->z);
        const double zz[3]={z.x,z.y,z.z};
        for (int i=0;i<3;++i) for (int j=0;j<3;++j) u.m.A[i][j]=(i==j?k:0)+(1-k)*zz[i]*zz[j];
        const P oA=u.m(a->o);
        u.m.b=a->o-oA;
    }
    u.etiket=std::make_shared<Analytisch>(*a);
    u.etiket->r=a->r*k;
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
// normaalafbeelding zegt (voorbij de as van een hol cilindervlak): bovenkant en stroken omgekeerd gericht.
Lichaam veeg_tussen(const Lichaam& g,std::size_t f,const Afb& M0,const Afb& M1,bool onder,bool boven,
                    const std::shared_ptr<Analytisch>& etiket_boven,bool keer) {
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
        for (std::size_t i=1;i<lo.size();++i) gaten.push_back(nurbs::keer(lo[i]));
        if (!v.lap.gu) s.vlak(nurbs::keer(lo[0]),gaten);
        else s.trim(beeld(v.lap,M0),nurbs::keer(lo[0]),gaten,!v.om);
        if (v.analytisch) { auto a=std::make_shared<Analytisch>(*v.analytisch); a->zin=!a->zin; s.velden.back().analytisch=a; }
    }
    // Bovenkant: het verschoven vlak.
    if (boven) {
        std::vector<nurbs::Lus> lb;
        for (auto& l:lussen) { lb.emplace_back(); for (auto& k:l) lb.back().push_back(keer?nurbs::keer(beeld(k,M1)):beeld(k,M1)); }
        if (keer) for (auto& l:lb) std::reverse(l.begin(),l.end());
        std::vector<nurbs::Lus> gaten(lb.begin()+1,lb.end());
        if (!v.lap.gu) s.vlak(lb[0],gaten);
        else s.trim(beeld(v.lap,M1),lb[0],gaten,v.om!=keer);
        if (etiket_boven) s.velden.back().analytisch=etiket_boven;
    }
    // Stroken: de regelvlakken tussen elke randribbe en haar beeld (de normalen langs de ribbe), altijd in de zin van de
    // ribbe zelf gemaakt (en zo nodig omgekeerd gericht): twee vlakken langs een rakende ribbe hebben dan precies
    // dezelfde strook, die de vereniging als samenvallend herkent.
    // Een vlakke strook (alle polen exact in één vlak: een lijnstuk op een vlak of een cilindermantel, een cirkel loodrecht
    // op de as) wordt een vlak vlak: zo herkent de vereniging haar samenvallen met een vlak vlak (de bodem van een boring).
    for (auto& l:v.lussen) for (int id:l) {
        const Kromme& k=g.ribben[std::size_t(std::abs(id)-1)].kromme;
        const Lap lap=nurbs::regel(beeld(k,M0),beeld(k,M1));
        const bool om=(id<0)!=keer;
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
// q -> o + z h + k (q - o - z h): schaling met k loodrecht op de as (o, z) van een cilinder, langs de as niets.
Afb schaling_om_as(const Analytisch& a,double k) {
    Afb m;
    const P z=a.z/norm(a.z);
    const double zz[3]={z.x,z.y,z.z};
    for (int i=0;i<3;++i) for (int j=0;j<3;++j) m.A[i][j]=(i==j?k:0)+(1-k)*zz[i]*zz[j];
    m.b=a.o-m(a.o);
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

// Uitwendige normaal van vlak v in q (op de drager).
P normaal_in(const Veld& v,P q) {
    if (!v.lap.gu) return v.n;
    const Analytisch& a=*v.analytisch;
    P n;
    if (a.soort==3) n=q-a.o;
    else { const P z=a.z/norm(a.z); n=q-a.o; n=n-z*dot(n,z); }
    n=n/norm(n);
    return a.zin?n:n*-1.;
}
}

rolbal::Romp algemene_offset(const rolbal::Romp& r,double d) {
    eis(d>0,"offset: algemene offset alleen groeien");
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
        if (rakend(v1,v2)) { soort[e]='r'; continue; }
        const Kromme& k=S.ribben[e].kromme;
        auto [q,t]=k.raak(.5);
        const P n1=normaal_in(v1,q),n2=normaal_in(v2,q);
        const P c=kruis(n1,n2);
        const double s=dot(c,t)/std::max(1e-300,norm(t));
        eis(std::abs(s)>1e-9,"offset: ribbe tussen bijna rakende vlakken (niet exact rakend)");
        soort[e]=s>0?'b':'h';
    }
    // De stukken: elke normaalveeg, elke buis om een scherpe bolle ribbe, elke bol in een hoek.
    std::vector<Lichaam> stukken,tot_as,over_as;
    std::vector<std::string> wat,wat_tot_as,wat_over_as;
    for (std::size_t f=0;f<S.velden.size();++f) {
        const Veld& v=S.velden[f];
        const Analytisch* a=v.analytisch.get();
        if (v.lap.gu && a && a->soort==1 && !a->zin && a->r<=d) {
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
        stukken.push_back(veeg(S,f,d));
        wat.push_back("normaalveeg van vlak "+std::to_string(f)+(v.lap.gu?" (lap)":" (vlak)"));
    }
    stukken.insert(stukken.begin(),std::make_move_iterator(tot_as.begin()),std::make_move_iterator(tot_as.end()));
    wat.insert(wat.begin(),wat_tot_as.begin(),wat_tot_as.end());
    // Per scherpe bolle ribbe haar drager: een lijnstuk, of een cirkel (middelpunt, as, straal) op een cilinder loodrecht
    // op de as of op een bol, in een vlak vlak.
    // sr, sz: de uitwendige normaal van de cilinder van de as af (1) of ernaartoe (-1), en die van het vlak langs z.
    struct Buisdrager { bool lijn=false; P cm,z; double rho=0; bool op_bol=false; int sr=0,sz=0; };
    std::map<std::size_t,Buisdrager> buisdrager;
    std::map<Id,std::vector<std::size_t>> bij_punt;
    for (std::size_t e=0;e<nr;++e) if (soort[e]=='b') {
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
        bd.sr=a.zin?1:-1;
        bd.sz=dot(normaal_in(*p,k.p.front()),bd.z)>0?1:-1;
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
            stukken.push_back(buis(a,b,d));
            wat.push_back(keten.size()>1?"buis om "+std::to_string(keten.size())+" lijnstukken":"buis om een lijnstuk");
            continue;
        }
        const auto& bd=buisdrager.at(keten.front());
        if (gesloten && !bd.op_bol) {
            stukken.push_back(torus_wig(bd.cm,bd.z,bd.rho,d,bd.sr,bd.sz));
            wat.push_back("torus om een gesloten cirkelribbe");
            continue;
        }
        if (gesloten) {
            stukken.push_back(volle_torus(bd.cm,bd.z,bd.rho,d));
            wat.push_back("volle torus om een cirkel");
            continue;
        }
        // Een punt van de keten tussen a en b: het midden van de middelste ribbe.
        const std::size_t m=keten[keten.size()/2];
        stukken.push_back(torusbuis(bd.cm,bd.z,bd.rho,a,b,S.ribben[m].kromme(.5),d));
        wat.push_back(bd.op_bol?"buis om een cirkelribbe op een bol":"buis om een cirkelribbe");
    }
    // Een hoek: een punt waar scherpe bolle ribben eindigen of niet raaklijnig doorlopen.
    for (auto& [pi,rib]:bij_punt) if (is_hoek(pi)) { stukken.push_back(bol(S.punten[pi],d)); wat.push_back("bol in een hoek"); }
    for (std::size_t i=0;i<over_as.size();++i) { stukken.push_back(std::move(over_as[i])); wat.push_back(wat_over_as[i]); }
    Lichaam U=S;
    lappen::Opties o;
    const bool spoor=omgeving_gezet("WKERN_ROND_SPOOR");
    for (std::size_t i=0;i<stukken.size();++i) {
        if (spoor) std::fprintf(stderr,"algemene offset: vereniging %zu van %zu, %s\n",i+1,stukken.size(),wat[i].c_str());
        try { U=lappen::booleaans(U,stukken[i],'+',o); }
        catch (const std::exception& e) { throw NietOndersteund(std::string(e.what())+" (bij de "+wat[i]+")"); }
    }
    rolbal::Romp uit=rolbal::lees_step_tekst(step_tekst(U));
    uit.afwijking=std::max(uit.afwijking,r.afwijking);
    return uit;
}
}
