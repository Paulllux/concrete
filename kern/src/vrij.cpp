// Vrije route: bouw, toets, inhoud en net van een lichaam via de gespecialiseerde bouwers.
#include "vrij.h"
#include "omwenteling.h"
#include "torusgroep.h"
#include "bocht.h"
#include "ringsnede.h"
#include "meridiaan.h"
#include "kruis.h"
#include "parallel.h"
#include "doorvoer.h"
#include "driekruising.h"
#include "driesnede.h"
#include "rondblok.h"
#include "dozen.h"
#include "boring.h"
#include "bolgat.h"
#include "overname.h"
#include "samen.h"
#include "dwars.h"
#include "draaiblok.h"
#include "snijrand.h"
#include <algorithm>
#include <cmath>
#include "wis.h"

namespace wkern {
std::size_t aantal_knopen(const BRep& b) {
    if (b.vrij && b.vrij->ringsnede) return vrij::ringknopen(b);
    if (b.vrij && b.vrij->polytoop) return vrij::polyknopen(b);
    if (b.vrij && b.vrij->snijgrens) return vrij::randknopen(b);
    return b.vrij ? b.vrij->knopen.size() : b.punten.size() + b.rond.size() + b.exact.size();
}
namespace vrij {
namespace i = algebra::inhoud;

BRep bouw(const std::vector<Bewerking>& ops) {
    if (ops.empty() || ops[0].soort!=Soort::basis) throw std::invalid_argument("basis ontbreekt");
    const auto& d=ops[0].draai;
    bool lokaal=true,genest=false;
    for (std::size_t j=1;j<ops.size();++j) {
        const auto& b=ops[j];
        genest|=b.soort==Soort::doorsnede;
        if (b.soort==Soort::basis || b.eenheid!=ops[0].eenheid) throw std::invalid_argument("ongeldige reeks");
        if (b.soort!=Soort::afrond_alles && (bool(d)!=bool(b.draai) || (d && !(*d==*b.draai)))) {
            lokaal=false;
        }
    }
    // De weergave past alleen een enkele gemeenschappelijke draaiing toe.
    if (d && d->binnen) lokaal=false;
    std::optional<BRep> uit;
    if (std::any_of(ops.begin(),ops.end(),[](auto& b){return bool(b.fijn);})) {
        if (auto p=snijrand(ops,lokaal)) return std::move(*p);
        throw NietOndersteund("gemengde roosters");
    }
    if (lokaal && ops.size()>1 && ops.back().vorm==Vorm::torus) {
        if (auto p=rondplaat(ops)) {
            p->vrij->eenheid=ops[0].eenheid;
            p->vrij->draai=d;
            return std::move(*p);
        }
    }
    if (!lokaal) {
        if (auto p=bocht(ops)) return std::move(*p);
        if (auto p=ringsnede(ops)) return std::move(*p);
    }
    if (ops.size()>1 && std::any_of(ops.begin(),ops.end(),[](auto& b) {
        return b.vorm==Vorm::torus && b.straal<=b.eindstraal;
    })) throw NietOndersteund("onbekende combinatie met toruspool");
    if (auto p=torusgroep(ops,lokaal)) return std::move(*p);
    if (genest) {
        if (lokaal) if (auto p=meridiaan(ops)) return std::move(*p);
        if (lokaal) try {
            if (auto p=overname(ops)) return std::move(*p);
        } catch (const NietOndersteund&) {
            // De snijkaart kan ook buiten de lokale grenzen van de mal werken.
        }
        if (auto p=draaiblok(ops)) return std::move(*p);
        if (auto p=snijrand(ops,lokaal)) return std::move(*p);
        throw NietOndersteund("drager buiten de snijkaart van een doorsnede");
    }
    if (!lokaal) {
        if (auto p=draaiblok(ops)) return std::move(*p);
        if (auto p=snijrand(ops,false)) return std::move(*p);
        throw NietOndersteund("verschillende lokale draaiingen");
    }
    try {
        if (!ops[0].plaats) {
            uit=omwenteling(ops);
            if (!uit) uit=meridiaan(ops);
            if (!uit) uit=parallel(ops);
        }
        if (!uit) uit=doorvoer(ops);
        if (!uit) try { uit=kruis(ops); }
        catch (const dwarsvlak::KapSnede&) {
            if (ops[0].plaats) throw;
            uit=samen(ops);
            if (!uit) throw;
        }
        if (!uit) uit=driekruising(ops);
        if (!uit) uit=driesnede(ops);
        if (!uit) uit=rondblok(ops);
        if (!uit) uit=dozen(ops);
        if (!uit) uit=boring(ops);
        if (!uit) uit=bolgat(ops);
        if (!uit) uit=overname(ops);
        if (!uit) uit=samen(ops);
    } catch (const NietOndersteund&) {
        if (auto p=snijrand(ops,true)) return std::move(*p);
        throw;
    }
    if (!uit) uit=snijrand(ops,true);
    if (!uit) throw NietOndersteund("combinatie van vrije dragers");
    uit->vrij->eenheid=ops[0].eenheid;
    uit->vrij->draai=d;
    uit->vrij->plaats=ops[0].plaats;
    return std::move(*uit);
}

Breuk inhoud(const BRep& b) {
    auto& g=*b.vrij;
    const auto e=Geheel(g.eenheid)*1000;
    const auto deler=e*e*e;
    const auto bewijs=i::rond(g.bereken,deler);
    const auto& v=bewijs.bereik;
    const auto breedte=v.hoog-v.laag;
    const auto fout=breedte.teken() ? std::nextafter(rond_af(breedte,v.noemer*deler*2),INFINITY) : 0.;
    return {0,0,bewijs.waarde,fout};
}

std::string toets(const BRep& b) {
    const auto& g=*b.vrij;
    if (b.plaats) return "niet-variëteit";
    if (g.ringsnede) return toets_ringsnede(b);
    if (g.polytoop) return toets_polytoop(b);
    if (g.snijgrens) return toets_snijrand(b);
    auto& h=b.halfribben;
    if (h.size()!=2*b.ribben.size()) return "aantal halfribben";
    std::vector<bool> bezocht(h.size()), lus(b.lussen.size()), punt(g.knopen.size()), vlak(b.vlakken.size());
    for (Id j=0;j<b.ribben.size();++j) {
        auto& e=b.ribben[j];
        if (e.a>=punt.size() || e.b>=punt.size() || e.heen>=h.size() || e.terug>=h.size() ||
            e.heen==e.terug || h[e.heen].begin!=e.a || h[e.terug].begin!=e.b ||
            h[e.heen].tegen!=e.terug || h[e.terug].tegen!=e.heen ||
            h[e.heen].ribbe!=j || h[e.terug].ribbe!=j) return "vrije ribbe";
        if (e.kromme.definitie!=geen && e.kromme.definitie>=g.krommen.size()) return "onbekende kromme";
    }
    for (Id k=0;k<b.schillen.size();++k) {
        if (b.schillen[k].vlakken.empty()) return "schil zonder vlak";
        for (auto f:b.schillen[k].vlakken) {
            if (f>=vlak.size() || vlak[f]) return "vrije schilverwijzing";
            vlak[f]=true;
            auto& v=b.vlakken[f];
            auto d=v.drager.definitie;
            if (v.schil!=k || d>=g.dragers.size() || (v.zin!=1 && v.zin!=-1)) return "vrije drager";
            for (auto l:v.lussen) {
                if (l>=lus.size() || lus[l] || b.lussen[l].vlak!=f) return "vrije lusverwijzing";
                lus[l]=true;
                Id start=b.lussen[l].begin, j=start;
                do {
                    if (j>=h.size() || bezocht[j] || h[j].lus!=l) return "gebroken vrije lus";
                    bezocht[j]=true;
                    Id a=h[j].begin, n=h[j].volgende;
                    if (n>=h.size() || h[n].begin!=h[h[j].tegen].begin) return "open vrije lus";
                    auto kap=g.kappen.find(d);
                    if (kap!=g.kappen.end() && !kap->second.lokaal.count(a)) return "ontbrekende kapknoop";
                    const auto& p=kap!=g.kappen.end() ? kap->second.lokaal.at(a) : g.knopen[a];
                    if (g.radialen.count(d) ? !op_radiaal(g,d,a) : !algebra::op_drager(g.dragers[d],p))
                        return "vrije knoop buiten drager";
                    punt[a]=true;
                    j=n;
                } while (j!=start);
            }
        }
    }
    for (auto rij:{&bezocht,&lus,&punt,&vlak})
        if (std::find(rij->begin(),rij->end(),false)!=rij->end()) return "los vrij grensstuk";
    return {};
}

Net trianguleer(const BRep& b) {
    auto& g=*b.vrij;
    if (b.vlakken.empty()) {
        Net leeg;
        leeg.leeg_lichaam=true;
        return leeg;
    }
    Net n=g.net(b);
    if (g.plaats) for (int j=0;j<3;++j) {
        double x=rond_af(g.plaats->oorsprong[j],g.plaats->noemer);
        for (auto& p:n.monsters) p[j]+=x;
    }
    if (g.eenheid!=1) for (auto& p:n.monsters) for (auto& x:p) x/=double(g.eenheid);
    // De gemeenschappelijke starre beweging blijft symbolisch tot de weergave.
    if (g.draai) {
        double t[10];
        for (int j=0;j<10;++j) t[j]=std::stod(g.draai->getallen[j]);
        const auto l=wis::hypot(t[0],t[1],t[2]);
        if (!(l>0)) throw std::invalid_argument("draaias nul");
        for (int j=0;j<3;++j) t[j]/=l;
        const double a=t[3]*pi_d/180, c=wis::cos(a), s=wis::sin(a);
        for (auto& p:n.monsters) {
            auto q=p;
            double dot=0;
            for (int j=0;j<3;++j) { q[j]-=t[j+4]*1000; dot+=q[j]*t[j]; }
            for (int j=0;j<3;++j) {
                int u=(j+1)%3,v=(j+2)%3;
                p[j]=1000*(t[j+4]+t[j+7])+c*q[j]+s*(t[u]*q[v]-t[v]*q[u])+(1-c)*dot*t[j];
            }
        }
    }
    return n;
}
}
}
