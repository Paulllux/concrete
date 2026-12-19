// Overname: een grens van een andere route omzetten naar de vrije representatie (dragers, inhoud, net).
#include "overname.h"
#include "radicaal.h"
#include "mal.h"
#include <algorithm>
#include <limits>

namespace wkern::vrij {
namespace {
using G = algebra::inhoud::Grenzen;
using Q = algebra::Breuk;

bool maak_lokaal(Bewerking& b) {
    b.algemeen = false;
    b.draai.reset();
    if (b.soort == Soort::afschuin || b.soort == Soort::afrond) return true;
    if (b.soort != Soort::basis && b.soort != Soort::plus && b.soort != Soort::min) return false;
    if (b.vorm == Vorm::prisma) return !b.profiel.empty();
    if (b.vorm == Vorm::box && !b.straal) return true;
    if ((b.vorm != Vorm::cyl && b.vorm != Vorm::box) || b.straal <= 0) return false;
    if (b.richting == Punt{}) return b.as >= 0 && b.as < 3 && b.maten[b.as] > 0;
    int as = -1;
    for (int k = 0; k < 3; ++k) if (b.richting[k]) {
        if (as != -1) return false;
        as = k;
    }
    if (b.lengte <= 0) return false;
    if (b.richting[as] < 0) {
        if (b.hoek[as] < (std::numeric_limits<Maat>::min)()+b.lengte)
            throw NietOndersteund("cilindergrens buiten 64 bits");
        b.hoek[as] -= b.lengte;
    }
    b.as = as;
    b.maten = {};
    b.maten[as] = b.lengte;
    b.richting[as] = 1;
    return true;
}

// Een rechthoek in het meridiaanvlak geeft twee kappen, een buitenmantel
// en eventueel de tegengesteld gerichte binnenmantel. De vier zijden
// moeten afwisselend horizontaal en verticaal zijn. Dan zijn de twee
// overstaande hoekpunten voldoende voor alle maten.
bool rechthoek(Bewerking& b,Maat& binnen) {
    auto& p=b.profiel;
    if (p.size()!=4 && !(p.size()==5 && p.front()==p.back())) return false;
    for (int j=0;j<4;++j) {
        int k=(j%2)^(p[0][0]==p[1][0] ? 0:1);
        auto& a=p[j]; auto& c=p[(j+1)%4];
        if (a[k]!=c[k] || a[1-k]==c[1-k]) return false;
    }
    binnen=std::min(p[0][0],p[2][0]);
    b.straal=std::max(p[0][0],p[2][0]);
    auto laag=std::min(p[0][1],p[2][1]),hoog=std::max(p[0][1],p[2][1]);
    constexpr Maat limiet=1000000000;
    if (binnen<0 || b.straal>limiet || b.hoek[2]<-limiet || b.hoek[2]>limiet ||
        laag< -limiet-b.hoek[2] || hoog>limiet-b.hoek[2]) return false;
    b.hoek[2]+=laag;
    b.lengte=hoog-laag;
    b.vorm=Vorm::cyl;
    b.richting={0,0,1};
    p.clear();
    return true;
}

// Eén gemeenschappelijke indeling van alle vlak- en cirkeldragers.
// Iedere buitenterm krijgt de gezamenlijke voorwaarden van zijn bladeren.
// Een latere snij C beperkt alle voorgaande positieve termen tot C.
// Voor negatieve termen volgt dit uit (A \ B) ∩ C = (A ∩ C) \ B.
std::optional<BRep> snijmal(std::vector<Bewerking>& ops) {
    mal::Model m;
    for (std::size_t j=0;j<ops.size();) {
        const auto soort=ops[j].soort;
        if (soort!=Soort::basis && soort!=Soort::plus && soort!=Soort::min && soort!=Soort::snij)
            return {};
        mal::Deel deel{soort!=Soort::min,{}};
        do {
            auto& op=ops[j++];
            if (op.eenheid!=ops.front().eenheid || op.plaats || op.fijn) return {};
            Maat binnen=0;
            if (op.vorm==Vorm::omw && !rechthoek(op,binnen)) return {};
            if (op.vorm!=Vorm::box && op.vorm!=Vorm::cyl) return {};
            op.soort=Soort::plus;
            if (!op.profiel.empty() || !maak_lokaal(op)) return {};
            m.voeg_toe(op);
            auto& eisen=m.delen.back().eisen;
            deel.eisen.insert(deel.eisen.end(),eisen.begin(),eisen.end());
            m.delen.pop_back();
            if (binnen) {
                mal::Doos vak{op.hoek,op.hoek};
                vak.b[2]+=op.lengte;
                for (int k:{0,1}) { vak.a[k]-=binnen; vak.b[k]+=binnen; }
                deel.eisen.push_back(m.rond(2,op.hoek,binnen,1,vak));
            }
        } while (j<ops.size() && ops[j].soort==Soort::doorsnede);
        if (soort==Soort::snij) {
            for (auto& d:m.delen) if (d.vult)
                d.eisen.insert(d.eisen.end(),deel.eisen.begin(),deel.eisen.end());
        } else m.delen.push_back(std::move(deel));
    }
    return mal::verbind(m,mal::sneden(m));
}

Radicaal rad(const Wortel& w) {
    Radicaal x(Q(w.a,w.d));
    if (w.b.teken()) x = x + Radicaal(Q(w.b,w.d))*Radicaal::wortel(w.c);
    return x;
}

algebra::Drager drager(const Drager& d) {
    if (d.as == 4) return algebra::vlak(d.normaal,d.peil);
    Punt n{}, c{};
    if (d.as >= 0 && d.as < 3) {
        n[d.as] = 1;
        return algebra::vlak(n,d.peil);
    }
    if (d.as == 3) {
        // De y-profielen (as 3) lopen in xz, de mal gebruikt cyclische assen.
        n[1] = 1;
        c = {d.cirkel.x,0,d.cirkel.z};
    } else if (d.as >= 5 && d.as <= 7) {
        const int as = d.as-5;
        n[as] = 1;
        c[(as+1)%3] = d.cirkel.x;
        c[(as+2)%3] = d.cirkel.z;
    } else throw std::logic_error("onbekende lokale drager");
    return algebra::cilinder(c,n,d.cirkel.r);
}

G grenzen(const BRep& b, std::size_t bits) {
    if (b.rond.empty() && b.exact.empty()) {
        const auto v = wkern::inhoud(b).teller;
        return {v,v};
    }
    auto [l,h] = b.exact.empty() ? detail::inhoudsgrenzen(b,bits) : detail::malgrenzen(b,bits);
    // De flux van inhoudsgrenzen en malgrenzen heeft al 10^9 in de gemeenschappelijke noemer staan.
    // Lever roosterstappen³. De decimale schaal geldt pas voor de totale som.
    return {std::move(l.teller),std::move(h.teller),l.noemer/1000000000};
}

// Een zeer korte kwartboog kan in het net in één x-kolom vallen, met
// verschillende z-waarden. Wissel dan voor het hele net naar de hoekkaart.
// Alle ribben, knopen, halfribben en hun oriëntaties blijven behouden.
Net hoekkaart(BRep b, Maat eenheid) {
    for (const auto& p : b.rond) b.exact.push_back({p.x,p.y,p.z});
    if (b.rondcontact) {
        const auto& p = *b.rondcontact;
        b.plaats = mal::Punt3{p.x,p.y,p.z};
    }
    for (auto& f : b.vlakken) f.drager = mal::drager(f.drager);
    for (auto& r : b.ribben) {
        auto& k = r.kromme;
        if (k.as != 3) continue;
        k.as = 6;
        std::swap(k.cirkel.x,k.cirkel.z);
        k.zin = -k.zin;
        k.vlak = {4,b.rond[r.a].y,{},{0,1,0}};
    }
    return malnet(b,eenheid);
}

Net bemonster(const BRep& b, Maat eenheid) {
    if (!b.rond.empty()) {
        for (const auto& r : b.ribben)
            if (r.kromme.as == 3 && b.rond[r.a].x.waarde() == b.rond[r.b].x.waarde())
                return hoekkaart(b,eenheid);
        return rondnet(b,eenheid);
    }
    if (!b.exact.empty()) return malnet(b,eenheid);
    Net n = wkern::trianguleer(b);
    if (!n.punten.empty()) {
        n.monsters.reserve(n.punten.size());
        for (auto p : n.punten)
            n.monsters.push_back({double(p[0]),double(p[1]),double(p[2])});
        n.punten.clear();
    }
    return n;
}
}

std::optional<BRep> overname(const std::vector<Bewerking>& ops) {
    if (ops.empty() || ops[0].soort != Soort::basis) return {};
    const Maat eenheid = ops[0].eenheid;
    auto lokaal = ops;
    // Behoud dezelfde lokale grens voor inhoud en net, inclusief de
    // contactmarkering voor dubbele ribben bij gesplitste materiaalwaaiers.
    BRep grens;
    const bool samengesteld=std::any_of(ops.begin(),ops.end(),[](auto& b) {
        return b.soort==Soort::doorsnede || b.vorm==Vorm::omw;
    });
    if (samengesteld) {
        auto g=snijmal(lokaal);
        if (!g) return {};
        grens=std::move(*g);
    } else {
        for (auto& b : lokaal)
            if (b.eenheid != eenheid || !maak_lokaal(b)) return {};
        grens=wkern::bouw(lokaal);
    }
    if (grens.vrij) {
        // Een geselecteerde ronde rand heeft al de vrije representatie.
        grens.vrij->eenheid=eenheid;
        grens.vrij->draai=ops.front().draai;
        return grens;
    }
    const auto bron = std::make_shared<const BRep>(std::move(grens));
    BRep b;
    b.vrij = std::make_shared<Geometrie>();
    auto& g = *b.vrij;
    if (samengesteld) b.plaats=bron->plaats;
    g.eenheid = eenheid;
    g.draai = ops[0].draai;
    g.bereken = [bron](std::size_t bits) { return grenzen(*bron,bits); };
    g.net = [bron,eenheid](const BRep&) { return bemonster(*bron,eenheid); };
    neem_grens_over(b,*bron);
    return b;
}

void neem_grens_over(BRep& b,const BRep& bron,const std::vector<algebra::Drager>& aanvullend,bool krommen) {
    auto& g=*b.vrij;
    b.genegeerd = bron.genegeerd;
    b.schillen = bron.schillen;
    b.vlakken = bron.vlakken;
    b.lussen = bron.lussen;
    b.ribben = bron.ribben;
    b.halfribben = bron.halfribben;
    g.knopen.reserve(aantal_knopen(bron));
    for (auto p : bron.punten) g.knopen.emplace_back(p);
    for (const auto& p : bron.rond)
        g.knopen.push_back(radicaalpunt({rad(p.x),p.y,rad(p.z)}, {}, Radicaal{}));
    for (const auto& p : bron.exact)
        g.knopen.push_back(radicaalpunt({rad(p[0]),rad(p[1]),rad(p[2])}, {}, Radicaal{}));
    g.dragers.reserve(b.vlakken.size());
    for (auto& f : b.vlakken) {
        auto& d = f.drager;
        if (d.as<0) g.dragers.push_back(aanvullend.at(d.definitie));
        else g.dragers.push_back(drager(d));
        d.definitie = Id(g.dragers.size()-1);
        d.as = -1;
    }
    auto buur = [&](Id h) -> const algebra::Drager& {
        const auto f = b.lussen[b.halfribben[h].lus].vlak;
        return g.dragers[b.vlakken[f].drager.definitie];
    };
    if (!krommen) {
        for (auto& r : b.ribben) { r.kromme.definitie = geen; r.kromme.as = -1; }
        return;
    }
    g.krommen.reserve(b.ribben.size());
    for (auto& r : b.ribben) {
        auto& k=r.kromme;
        k.definitie = Id(g.krommen.size());
        const auto& a=buur(r.heen);
        const auto& t=buur(r.terug);
        // De raakcirkel op een torus heeft dezelfde definitie als de
        // transversale snede van zijn hulpcilinder en het hoogtevlak.
        if (a.soort==algebra::Soort::torus || t.soort==algebra::Soort::torus)
            g.krommen.emplace_back(drager({k.as,0,k.cirkel}),drager(k.vlak));
        else g.krommen.emplace_back(a,t);
        k.as = -1;
    }
}
}
