// Naden van analytische dragers in de algemene booleaanse bewerking (docs/INGELEZEN.md).
//
// Een lap kan geen volle omloop om een as dragen: de kern deelt een cilinder-, kegel-, bol- of torusvlak bij het
// opbouwen (rolbal::lichaam) langs meridianen in stukken. Die naden zijn een vrije keuze van de kern, geen vorm:
// ze komen op bestaande hoekpunten en daarna op 90 of 180 graden ervan. Een snede door de as of door de pool (een
// put door zijn as gesneden, een halve bol door haar pool) valt dan precies of tot op afrondruis langs zo'n naad,
// en marcheren langs een rand kan niet ("snijlijn verlaat de vlakken", "marcheren convergeert niet").
//
// Herstelling zonder tolerantie op de vorm: ligt een naad van het ene lichaam (bijna, niet exact) in het vlak van
// een vlak vlak van het andere, dan worden de vlakken van elke drager eerst weer één vlak (de naden vallen weg) en
// opnieuw gedeeld met meridianen buiten de vlakken van het andere lichaam (bij een bol ook een andere as: zijn
// polen buiten die vlakken). Dezelfde opbouw als bij het inlezen, alleen de vrije keuze verschuift; elke lap blijft
// de exacte rationale vorm van dezelfde drager.
#include "lappen.h"
#include "rolbal.h"
#include "exact_ligging.h"
#include "wis.h"
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <map>

namespace wkern::lappen {
using nurbs::Analytisch;
using nurbs::Lichaam;
using nurbs::Veld;
using vrij11::P;
namespace {

bool zelfde_drager(const Analytisch& a,const Analytisch& b) {
    return a.soort==b.soort && a.o==b.o && a.z==b.z && a.x==b.x && a.r==b.r && a.k==b.k && a.zin==b.zin;
}

struct Gebruik { int veld=-1,lus=-1,plaats=-1; };
struct Naden {
    std::vector<Gebruik> heen,terug; // per ribbe
    std::vector<char> naad;          // ribbe tussen twee vlakken op dezelfde omwentelingsdrager
    bool iets=false;
};
Naden naden(const Lichaam& g) {
    Naden n;
    n.heen.resize(g.ribben.size()); n.terug.resize(g.ribben.size()); n.naad.assign(g.ribben.size(),0);
    for (std::size_t f=0;f<g.velden.size();++f) for (std::size_t l=0;l<g.velden[f].lussen.size();++l) {
        const auto& lus=g.velden[f].lussen[l];
        for (std::size_t i=0;i<lus.size();++i)
            (lus[i]>0?n.heen:n.terug)[std::size_t(std::abs(lus[i])-1)]={int(f),int(l),int(i)};
    }
    for (std::size_t r=0;r<g.ribben.size();++r) {
        const int a=n.heen[r].veld,b=n.terug[r].veld;
        if (a<0 || b<0 || a==b) continue;
        const auto& va=g.velden[std::size_t(a)];
        const auto& vb=g.velden[std::size_t(b)];
        if (!va.analytisch || !vb.analytisch || va.analytisch->soort<1 || va.analytisch->soort>4) continue;
        if (!zelfde_drager(*va.analytisch,*vb.analytisch)) continue;
        n.naad[r]=1;
        n.iets=true;
    }
    return n;
}

struct Doos { P lo{1e300,1e300,1e300},hi{-1e300,-1e300,-1e300};
    void neem(P p) { lo={std::min(lo.x,p.x),std::min(lo.y,p.y),std::min(lo.z,p.z)}; hi={std::max(hi.x,p.x),std::max(hi.y,p.y),std::max(hi.z,p.z)}; }
    bool raakt(const Doos& o,double m) const {
        return lo.x<=o.hi.x+m && o.lo.x<=hi.x+m && lo.y<=o.hi.y+m && o.lo.y<=hi.y+m && lo.z<=o.hi.z+m && o.lo.z<=hi.z+m;
    }
};
Doos doos_van(const Lichaam& g) { Doos d; for (auto& r:g.ribben) for (P p:r.kromme.p) d.neem(p); return d; }

// Een vlak vlak: een punt, de eenheidsnormaal, drie hoekpunten voor de exacte toets en de doos van de rand.
struct Vlakvlak { P c,n; std::array<double,3> a{},b{},e{}; bool drie=false; Doos d; };
std::vector<Vlakvlak> vlakke_vlakken(const Lichaam& g) {
    std::vector<Vlakvlak> uit;
    for (auto& v:g.velden) {
        if (v.lap.gu || v.straal) continue;
        Vlakvlak w;
        w.c=v.c; w.n=v.n;
        std::vector<P> q;
        for (auto& l:v.lussen) for (int id:l) {
            const auto& k=g.ribben[std::size_t(std::abs(id)-1)].kromme;
            for (P p:k.p) w.d.neem(p);
            // Beide eindpunten: met alleen het begin van elke ribbe (in haar eigen zin) kan een rechthoek twee keer
            // hetzelfde punt geven en geen drie punten opleveren.
            q.push_back(k.p.front());
            q.push_back(k.p.back());
        }
        if (q.size()>=3) {
            std::size_t b=0,c=0;
            double lb=0,lc=0;
            for (std::size_t k=1;k<q.size();++k) if (norm(q[k]-q[0])>lb) { lb=norm(q[k]-q[0]); b=k; }
            for (std::size_t k=1;k<q.size();++k) if (norm(kruis(q[b]-q[0],q[k]-q[0]))>lc) { lc=norm(kruis(q[b]-q[0],q[k]-q[0])); c=k; }
            if (lc>0) { w.a={q[0].x,q[0].y,q[0].z}; w.b={q[b].x,q[b].y,q[b].z}; w.e={q[c].x,q[c].y,q[c].z}; w.drie=true; }
        }
        uit.push_back(w);
    }
    return uit;
}

// Ligt een naad van g bijna (binnen 1e-9 van de maat: waar marcheren langs de rand niet meer kan), maar niet exact, in
// het vlak van een vlak vlak van het andere lichaam? Exact in het vlak behandelt de booleaanse bewerking zelf (een
// ribbe in een vlak). Verder weg is het een gewone snede naast een naad (een ruimere grens verlegde ook naden op
// 1e-4 mm, en de meting van zo'n stuk liep vast).
bool naad_bij_vlak(const Lichaam& g,const Naden& nd,const std::vector<Vlakvlak>& vlakken,double schaal) {
    const double grens=1e-9*schaal;
    for (std::size_t r=0;r<g.ribben.size();++r) if (nd.naad[r]) {
        const auto& k=g.ribben[r].kromme;
        Doos d;
        for (P p:k.p) d.neem(p);
        for (auto& w:vlakken) {
            if (!w.d.raakt(d,grens)) continue;
            bool bij=true;
            for (int i=0;i<=8 && bij;++i) bij=std::abs(dot(k(i/8.)-w.c,w.n))<=grens;
            if (!bij) continue;
            bool exact_in=w.drie;
            for (P p:k.p) {
                const double x[3]={p.x,p.y,p.z};
                exact_in=exact_in && exact::orient3d(w.a.data(),w.b.data(),w.e.data(),x)==0;
            }
            if (!exact_in) return true;
        }
    }
    return false;
}

rolbal::Drager drager_van(const Veld& v,bool& zin) {
    rolbal::Drager d;
    auto loodrecht=[](P z) {
        const P h=std::abs(z.x)<.9?P{1,0,0}:P{0,1,0};
        const P x=h-z*dot(h,z);
        return x/norm(x);
    };
    if (v.analytisch) {
        const auto& a=*v.analytisch;
        const rolbal::Drager::Soort s[]={rolbal::Drager::vlak,rolbal::Drager::cilinder,rolbal::Drager::kegel,
                                         rolbal::Drager::bol,rolbal::Drager::torus};
        d.soort=s[a.soort];
        d.o=a.o; d.z=a.z/norm(a.z); d.x=a.x; d.r=a.r;
        if (a.soort==2) d.hoek=wis::atan(a.k);
        if (a.soort==4) d.R=a.k;
        zin=a.zin;
        if (a.soort==0) { d.o=v.c; d.z=v.n; zin=true; }
        return d;
    }
    if (v.straal>0) {
        d.soort=rolbal::Drager::cilinder; d.o=v.c; d.z=v.n/norm(v.n); d.x=loodrecht(d.z); d.r=v.straal;
        zin=!v.om;
        return d;
    }
    if (!v.lap.gu) { d.soort=rolbal::Drager::vlak; d.o=v.c; d.z=v.n; zin=true; return d; }
    d.soort=rolbal::Drager::spline; d.lap=v.lap;
    zin=!v.om;
    return d;
}

// De as van een bol is vrij: zijn polen buiten de te vermijden vlakken en ver van de rand van het vlak. Uit een
// vaste rij kandidaten de as met de grootste kleinste afstand (rand tot de as, pool tot een vlak); bij gelijke
// stand de eerste.
void kies_bolas(rolbal::Drager& d,const std::vector<nurbs::Lus>& lussen,const std::vector<std::pair<P,P>>& vermijd) {
    const P x=d.x,y=kruis(d.z,d.x),z=d.z;
    std::vector<P> as{z,x,y};
    for (P a:{z+x,z-x,z+y,z-y,x+y,x-y,z+x+y,z-x+y,z+x-y,z-x-y}) as.push_back(a/norm(a));
    std::vector<P> rand;
    for (auto& l:lussen) for (auto& k:l) for (int i=0;i<16;++i) rand.push_back(k(i/16.));
    double beste=-1;
    P keus=z;
    for (P a:as) {
        double m=1e300;
        for (P p:rand) m=std::min(m,norm(kruis(p-d.o,a)));
        for (auto& [c,n]:vermijd) for (double s:{1.,-1.}) m=std::min(m,std::abs(dot(d.o+a*(s*d.r)-c,n)));
        if (m>beste*(1+1e-9)) { beste=m; keus=a; }
    }
    d.z=keus;
    const P h=std::abs(keus.x)<.9?P{1,0,0}:P{0,1,0};
    d.x=h-keus*dot(h,keus);
    d.x=d.x/norm(d.x);
}

// De vlakken van g als romp, met de vlakken op dezelfde omwentelingsdrager over hun naden samengevoegd, en
// opnieuw opgebouwd met naden buiten de te vermijden vlakken.
Lichaam herdeel(const Lichaam& g,const Naden& nd,const std::vector<std::pair<P,P>>& vermijd) {
    const std::size_t nv=g.velden.size();
    std::vector<std::size_t> groep(nv);
    for (std::size_t i=0;i<nv;++i) groep[i]=i;
    auto vind=[&](std::size_t i) { while (groep[i]!=i) i=groep[i]=groep[groep[i]]; return i; };
    for (std::size_t r=0;r<g.ribben.size();++r) if (nd.naad[r]) {
        const std::size_t a=vind(std::size_t(nd.heen[r].veld)),b=vind(std::size_t(nd.terug[r].veld));
        if (a!=b) groep[std::max(a,b)]=std::min(a,b);
    }
    rolbal::Romp romp;
    romp.punten=g.punten;
    std::vector<int> nieuw(g.ribben.size(),0);
    for (std::size_t r=0;r<g.ribben.size();++r) if (!nd.naad[r]) {
        romp.randen.push_back({int(g.ribben[r].a),int(g.ribben[r].b),g.ribben[r].kromme});
        nieuw[r]=int(romp.randen.size());
    }
    // Lussen van een groep: halfribben volgen; een naad brengt naar het buurvlak, verder na de tegenhalfribbe.
    std::vector<std::vector<std::vector<char>>> gebruikt(nv);
    for (std::size_t f=0;f<nv;++f) for (auto& l:g.velden[f].lussen) gebruikt[f].emplace_back(l.size(),0);
    auto id_bij=[&](const Gebruik& x) { return g.velden[std::size_t(x.veld)].lussen[std::size_t(x.lus)][std::size_t(x.plaats)]; };
    auto volgende=[&](Gebruik x) {
        const auto& lus=g.velden[std::size_t(x.veld)].lussen[std::size_t(x.lus)];
        x.plaats=int((std::size_t(x.plaats)+1)%lus.size());
        return x;
    };
    for (std::size_t f0=0;f0<nv;++f0) {
        if (vind(f0)!=f0) continue;
        rolbal::Vlak w;
        w.d=drager_van(g.velden[f0],w.zin);
        std::vector<nurbs::Lus> krommen;
        for (std::size_t f=0;f<nv;++f) if (vind(f)==f0)
            for (std::size_t l=0;l<g.velden[f].lussen.size();++l)
                for (std::size_t i=0;i<g.velden[f].lussen[l].size();++i) {
                    Gebruik s{int(f),int(l),int(i)};
                    const int id0=id_bij(s);
                    if (gebruikt[f][l][i] || nd.naad[std::size_t(std::abs(id0)-1)]) continue;
                    std::vector<int> lus;
                    nurbs::Lus kl;
                    Gebruik x=s;
                    for (std::size_t stap=0;;++stap) {
                        eis(stap<=4*g.ribben.size()+8,"naden verleggen: lus sluit niet");
                        gebruikt[std::size_t(x.veld)][std::size_t(x.lus)][std::size_t(x.plaats)]=1;
                        const int id=id_bij(x);
                        lus.push_back(id>0?nieuw[std::size_t(id-1)]:-nieuw[std::size_t(-id-1)]);
                        const auto& k=g.ribben[std::size_t(std::abs(id)-1)].kromme;
                        kl.push_back(id>0?k:nurbs::keer(k));
                        x=volgende(x);
                        for (std::size_t n=0;nd.naad[std::size_t(std::abs(id_bij(x))-1)];++n) {
                            eis(n<=g.ribben.size(),"naden verleggen: naden zonder einde");
                            const int z=id_bij(x);
                            x=volgende(z>0?nd.terug[std::size_t(z-1)]:nd.heen[std::size_t(-z-1)]);
                        }
                        if (x.veld==s.veld && x.lus==s.lus && x.plaats==s.plaats) break;
                        eis(!gebruikt[std::size_t(x.veld)][std::size_t(x.lus)][std::size_t(x.plaats)],"naden verleggen: lus kruist zichzelf");
                    }
                    w.lussen.push_back(lus);
                    krommen.push_back(kl);
                }
        eis(!w.lussen.empty(),"naden verleggen: vlak zonder lus");
        if (w.d.soort==rolbal::Drager::bol) kies_bolas(w.d,krommen,vermijd);
        romp.vlakken.push_back(std::move(w));
    }
    Lichaam uit=rolbal::lichaam(romp,vermijd);
    uit.delen=g.delen;
    uit.afwijking=g.afwijking;
    return uit;
}
}

std::optional<Lichaam> als_lappen(const Lichaam& g) {
    bool cilinder=false;
    for (auto& v:g.velden) cilinder=cilinder || v.straal>0;
    if (!cilinder || !g.holten.empty()) return std::nullopt;
    Lichaam uit=herdeel(g,naden(g),{});
    if (omgeving_gezet("WKERN_ROND_SPOOR"))
        std::fprintf(stderr,"boolean: cilindervlakken als lap: %zu vlakken werden %zu\n",g.velden.size(),uit.velden.size());
    return uit;
}

std::optional<Lichaam> verleg_naden(const Lichaam& g,const Lichaam& ander,double schaal) {
    if (!g.holten.empty()) return std::nullopt;
    const Naden nd=naden(g);
    if (!nd.iets) return std::nullopt;
    const auto vlakken=vlakke_vlakken(ander);
    if (!naad_bij_vlak(g,nd,vlakken,schaal)) return std::nullopt;
    // Alle vlakke vlakken van het andere lichaam die dit lichaam raken: daar komt geen naad.
    const Doos d=doos_van(g);
    std::vector<std::pair<P,P>> vermijd;
    for (auto& w:vlakken) if (w.d.raakt(d,1e-6*schaal)) vermijd.push_back({w.c,w.n/norm(w.n)});
    Lichaam uit=herdeel(g,nd,vermijd);
    if (omgeving_gezet("WKERN_ROND_SPOOR"))
        std::fprintf(stderr,"boolean: naden verlegd (een naad lag bijna in een vlak van het andere lichaam): %zu vlakken werden %zu\n",
                     g.velden.size(),uit.velden.size());
    return uit;
}
}
