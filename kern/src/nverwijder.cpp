// Vlakken verwijderen op een algemene romp (DeleteFace), zie noffset.h.
//
// De gekozen vlakken vormen een kenmerk (een gat, een boring, een uitsteeksel) als elke ribbe tussen een gekozen en een
// vrij vlak in een lus van dat vrije vlak ligt die alleen uit zulke ribben bestaat. Zo'n lus is de mond van het
// kenmerk in het buurvlak. Het kenmerk verwijderen is dan: de gekozen vlakken weg, en de mond valt weg uit de buur,
// die over haar eigen drager doorloopt (exact dezelfde drager; geen nieuwe meetkunde). Voorwaarden, elk met een
// eigen reden als ze niet gelden:
//   - de mond is een gat in de buur (geen buitenlus, en op een cilinder of kegel niet rond de as: een lus rond de as
//     sluit niet in het vlak zelf, daar moeten twee buren verlengd en samengevoegd worden);
//   - de buur houdt een rand;
//   - het lichaam hangt samen en niets anders dan de buur zelf ligt in de mond (geen hoekpunt in de mond, geen
//     ribbe die het vlak van de mond binnen de mond kruist);
//   - na het weglaten sluit de romp: elke ribbe precies twee keer, in tegengestelde zin.
// Lukt dat niet, dan de 2,5D-bewerking (noffset::verwijder_vlakken: buren verlengen en opnieuw snijden).
#include "noffset.h"
#include "kern.h"
#include <algorithm>
#include <cmath>
#include <map>
#include <string>
#include "wis.h"

namespace wkern::noffset {
namespace {
using rolbal::Drager;
using rolbal::Romp;
using vrij11::P;
using vrij11::dot;
using vrij11::kruis;
using vrij11::norm;
constexpr double pi=3.14159265358979323846;

P eenheid_v(P a) { const double l=norm(a); eis(l>0,"vlakken verwijderen: nulrichting"); return a/l; }

// De punten van een lus (elke ribbe in haar zin, n stappen per ribbe, zonder het laatste punt van een ribbe).
std::vector<P> lus_punten(const Romp& r,const std::vector<int>& lus,int n) {
    std::vector<P> uit;
    for (int id:lus) {
        const auto& k=r.randen[std::size_t(std::abs(id)-1)].k;
        for (int i=0;i<n;++i) uit.push_back(k(id>0?double(i)/n:1-double(i)/n));
    }
    return uit;
}

// Waarom de lus geen gat is in het vlak v (leeg als ze een gat is). Een gat loopt met de klok mee gezien van buiten
// (het vlak ligt links van de ribben, de buitenlus tegen de klok in).
std::string geen_gat(const Romp& r,const rolbal::Vlak& v,const std::vector<int>& lus) {
    const auto q=lus_punten(r,lus,32);
    const double zin=v.zin?1:-1;
    const auto& d=v.d;
    if (d.soort==Drager::vlak) {
        P a{};
        for (std::size_t i=0;i<q.size();++i) a=a+kruis(q[i]-q[0],q[(i+1)%q.size()]-q[0]);
        if (dot(a,d.z)*zin<0) return {};
        return "vlakken verwijderen: de mond is de buitenrand van een buurvlak (het vlak zou verdwijnen)";
    }
    if (d.soort==Drager::cilinder || d.soort==Drager::kegel) {
        // (u, v) op de drager: u de hoek om de as vanaf x, v langs de as. De zin van (u, v) tegen de natuurlijke
        // normaal van de drager uit voet().
        const P z=eenheid_v(d.z),x=eenheid_v(d.x-z*dot(d.x,z)),y=kruis(z,x);
        auto hoek=[&](P p){ const P e=p-d.o; return wis::atan2(dot(e,y),dot(e,x)); };
        double u0=hoek(q[0]),u=u0,opp=0,v=dot(q[0]-d.o,z);
        for (std::size_t i=1;i<=q.size();++i) {
            const P p=q[i%q.size()];
            double du=hoek(p)-std::fmod(u,2*pi);
            while (du>pi) du-=2*pi;
            while (du<-pi) du+=2*pi;
            const double un=u+du,vn=dot(p-d.o,z);
            opp+=(u*vn-un*v)/2;
            u=un; v=vn;
        }
        if (std::abs(u-u0)>pi)
            return "vlakken verwijderen: de mond loopt rond de as van een buurvlak (buren verlengen en samenvoegen)";
        // dp/du x dp/dv wijst van de as af (cilinder) of schuin ervan af (kegel met straal > 0).
        P n;
        const P p0=q[0];
        d.voet(p0,n,p0);
        const P e=p0-d.o,radiaal=e-z*dot(e,z);
        const double s=dot(n,radiaal)>0?1:-1;
        if (opp*s*zin<0) return {};
        return "vlakken verwijderen: de mond is de buitenrand van een buurvlak (het vlak zou verdwijnen)";
    }
    return "vlakken verwijderen: een mond in een bol-, torus- of B-splinevlak sluiten kan nog niet";
}

// Ligt q (in het vlak van de lus) binnen de veelhoek van de lus? Winding in het vlak loodrecht op n.
bool binnen_lus(const std::vector<P>& lus,P n,P q) {
    const P x=eenheid_v(std::abs(n.x)<.9?kruis(n,P{1,0,0}):kruis(n,P{0,1,0})),y=kruis(eenheid_v(n),x);
    double w=0;
    for (std::size_t i=0;i<lus.size();++i) {
        const P a=lus[i]-q,b=lus[(i+1)%lus.size()]-q;
        w+=wis::atan2(dot(a,x)*dot(b,y)-dot(a,y)*dot(b,x),dot(a,x)*dot(b,x)+dot(a,y)*dot(b,y));
    }
    return std::abs(w)>pi;
}
}

Romp verwijder_algemeen(const Romp& r,const std::vector<P>& punten) {
    const auto gekozen=kies_vlakken(r,punten,"vlakken verwijderen");
    const std::size_t n=r.vlakken.size();
    std::size_t aantal=0;
    for (char c:gekozen) aantal+=c?1:0;
    eis(aantal>0,"vlakken verwijderen: geen vlak gekozen");
    eis(aantal<n,"vlakken verwijderen: alle vlakken gekozen");
    std::vector<std::vector<std::size_t>> bij(r.randen.size());
    for (std::size_t f=0;f<n;++f) for (auto& l:r.vlakken[f].lussen) for (int id:l) bij[std::size_t(std::abs(id)-1)].push_back(f);
    auto naar_gekozen=[&](int id,std::size_t f) {
        for (std::size_t g:bij[std::size_t(std::abs(id)-1)]) if (g!=f && gekozen[g]) return true;
        return false;
    };
    std::string reden;
    struct Mond { std::size_t vlak; std::vector<int> lus; };
    std::vector<Mond> monden;
    std::vector<rolbal::Vlak> over;
    for (std::size_t f=0;f<n && reden.empty();++f) {
        if (gekozen[f]) continue;
        const auto& v=r.vlakken[f];
        rolbal::Vlak w=v;
        w.lussen.clear();
        for (auto& l:v.lussen) {
            std::size_t naar=0;
            for (int id:l) naar+=naar_gekozen(id,f)?1:0;
            if (naar==0) { w.lussen.push_back(l); continue; }
            if (naar<l.size()) {
                reden="vlakken verwijderen: een buurvlak moet over zijn drager verlengd en opnieuw gesneden worden "
                      "(een lus met gekozen en vrije ribben)";
                break;
            }
            reden=geen_gat(r,v,l);
            if (!reden.empty()) break;
            monden.push_back({f,l});
        }
        if (!reden.empty()) break;
        if (w.lussen.empty() && v.d.soort!=Drager::bol && v.d.soort!=Drager::torus)
            reden="vlakken verwijderen: een buurvlak houdt geen rand";
        over.push_back(std::move(w));
    }
    if (reden.empty() && monden.empty()) reden="vlakken verwijderen: de gekozen vlakken raken geen vrij vlak";
    if (reden.empty() && rolbal::delen(r).size()!=1) reden="vlakken verwijderen: het lichaam bestaat uit losse delen";
    // Niets anders in een mond: geen hoekpunt van een vrij vlak erin, en geen vrije ribbe die het vlak van de mond
    // binnen de mond kruist (alleen een vlakke mond; een gebogen mond wordt hierboven al geweigerd behalve op cilinder
    // en kegel, daar geldt dezelfde proef op de koorden niet en weigeren we als een vrije ribbe de mond nadert).
    if (reden.empty()) {
        const double maat=std::max(1.,r.maat()),tol=1e-9*maat;
        std::vector<char> in_mond(r.randen.size(),0),vrij(r.randen.size(),0);
        for (auto& m:monden) for (int id:m.lus) in_mond[std::size_t(std::abs(id)-1)]=1;
        for (std::size_t e=0;e<r.randen.size();++e) {
            bool alleen_gekozen=true;
            for (std::size_t g:bij[e]) alleen_gekozen=alleen_gekozen && gekozen[g];
            vrij[e]=!alleen_gekozen && !in_mond[e];
        }
        for (auto& m:monden) {
            const auto& d=r.vlakken[m.vlak].d;
            if (d.soort!=Drager::vlak) continue;
            const auto lus=lus_punten(r,m.lus,64);
            const P nz=eenheid_v(d.z);
            for (std::size_t e=0;e<r.randen.size() && reden.empty();++e) {
                if (!vrij[e]) continue;
                // ribben van het buurvlak zelf liggen in het vlak buiten de mond (andere lussen van hetzelfde vlak)
                bool eigen=false;
                for (auto& l:r.vlakken[m.vlak].lussen) for (int id:l) eigen=eigen || std::size_t(std::abs(id)-1)==e;
                if (eigen) continue;
                const auto& k=r.randen[e].k;
                const int stappen=64;
                double vorige=dot(k(0)-d.o,nz);
                for (int i=0;i<=stappen && reden.empty();++i) {
                    const double t=double(i)/stappen;
                    const P p=k(t);
                    const double h=dot(p-d.o,nz);
                    auto toets=[&](P q){
                        if (binnen_lus(lus,nz,q-nz*dot(q-d.o,nz)))
                            reden="vlakken verwijderen: een ander deel van het lichaam ligt in de mond van het kenmerk";
                    };
                    if (std::abs(h)<=tol) toets(p);
                    else if (i>0 && ((vorige<-tol && h>tol) || (vorige>tol && h<-tol))) {
                        // het snijpunt tussen t - 1/stappen en t, gehalveerd
                        double a=t-1./stappen,b=t,ha=vorige;
                        for (int j=0;j<60;++j) {
                            const double c=(a+b)/2,hc=dot(k(c)-d.o,nz);
                            if ((hc<0)==(ha<0)) { a=c; ha=hc; } else b=c;
                        }
                        toets(k((a+b)/2));
                    }
                    vorige=h;
                }
            }
        }
    }
    if (!reden.empty()) {
        // Buren verlengen en opnieuw snijden: de 2,5D-bewerking, anders de eerste reden.
        try { return verwijder_vlakken(r,punten); }
        catch (const NietOndersteund& e) { throw NietOndersteund(reden+"; 2,5D: "+e.what()); }
    }
    // De nieuwe romp: alleen de ribben en punten van de overgebleven lussen, opnieuw genummerd.
    Romp u;
    u.afwijking=r.afwijking;
    u.delen=r.delen;
    std::map<int,int> rand_nieuw,punt_nieuw;
    auto punt=[&](int i) {
        auto it=punt_nieuw.find(i);
        if (it!=punt_nieuw.end()) return it->second;
        const int j=int(u.punten.size());
        u.punten.push_back(r.punten[std::size_t(i)]);
        punt_nieuw[i]=j;
        return j;
    };
    std::vector<int> gebruik;
    for (auto& w:over) {
        for (auto& l:w.lussen) for (int& id:l) {
            const int e=std::abs(id);
            auto it=rand_nieuw.find(e);
            int ne;
            if (it!=rand_nieuw.end()) ne=it->second;
            else {
                const auto& rd=r.randen[std::size_t(e-1)];
                u.randen.push_back({punt(rd.a),punt(rd.b),rd.k});
                ne=int(u.randen.size());
                rand_nieuw[e]=ne;
                gebruik.push_back(0);
            }
            gebruik[std::size_t(ne-1)]+=id>0?1:-1;
            id=id>0?ne:-ne;
        }
        u.vlakken.push_back(std::move(w));
    }
    // Elke ribbe één keer in elke zin.
    std::vector<int> keer(u.randen.size(),0);
    for (auto& w:u.vlakken) for (auto& l:w.lussen) for (int id:l) ++keer[std::size_t(std::abs(id)-1)];
    for (std::size_t e=0;e<u.randen.size();++e)
        eis(keer[e]==2 && gebruik[e]==0,"vlakken verwijderen: de romp sluit niet na het weglaten van de monden");
    return u;
}
}
