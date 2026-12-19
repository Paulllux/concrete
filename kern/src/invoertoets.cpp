// Toetsen op de invoer en op smalle spleten, en de bouw van een lichaam voor export.
#include "invoertoets.h"
#include "snijvak.h"
#include <algorithm>
#include <charconv>
#include <cmath>

namespace wkern {
namespace {

using Punt2 = std::array<Maat, 2>;

int zijde(const Punt2& a, const Punt2& b, const Punt2& c) {
    // Ook het verschil van twee invoercoördinaten kan al meer dan 64 bits vragen.
    return ((Geheel(b[0])-a[0])*(Geheel(c[1])-a[1])
          - (Geheel(b[1])-a[1])*(Geheel(c[0])-a[0])).teken();
}

bool snijden(const Punt2& a, const Punt2& b, const Punt2& c, const Punt2& d) {
    for (int k = 0; k < 2; ++k)
        if (std::max(a[k],b[k]) < std::min(c[k],d[k]) ||
            std::max(c[k],d[k]) < std::min(a[k],b[k])) return false;
    // Bij collineaire zijden volstaat de bovenstaande toets op overlap.
    return zijde(a,b,c)*zijde(a,b,d) <= 0 && zijde(c,d,a)*zijde(c,d,b) <= 0;
}

void profiel(const std::vector<Punt2>& p, bool omwenteling) {
    auto n = p.size();
    if (n && p.front() == p.back()) --n; // expliciet gesloten invoer
    if (n < 3) throw NietOndersteund("te weinig profielpunten");
    for (std::size_t i = 0; i < n; ++i) {
        const auto& a = p[(i+n-1)%n];
        const auto& b = p[i];
        const auto& c = p[(i+1)%n];
        if (omwenteling && b[0] < 0)
            throw NietOndersteund("negatieve straal in omwentelingsprofiel");
        if (b == c) throw NietOndersteund("profielzijde zonder lengte");
        if (omwenteling && !b[0] && a[0] > 0 && c[0] > 0)
            throw NietOndersteund("los raakpunt van het profiel op de omwentelingsas");
        // De buurzijde mag alleen het gemeenschappelijke eindpunt delen.
        if (!zijde(a,b,c) && (b < std::min(a,c) || b > std::max(a,c)))
            throw NietOndersteund("teruglopende profielzijde");
        for (std::size_t j = i+2; j < n; ++j) {
            if (!i && j == n-1) continue;
            if (snijden(b,c,p[j],p[(j+1)%n]))
                throw NietOndersteund("zelfdoorsnijdend of zelfrakend profiel");
        }
    }
}

void plaatsing(const Plaatsing& draai) {
    bool as = false;
    for (std::size_t j = 0; j < draai.getallen.size(); ++j) {
        const auto& s = draai.getallen[j];
        const auto eind = s.data()+s.size();
        double x;
        auto r = std::from_chars(s.data(),eind,x);
        if (r.ec != std::errc{} || r.ptr != eind || !std::isfinite(x))
            throw NietOndersteund("ongeldige plaatsing");
        if (j < 3 && x != 0) as = true;
    }
    if (!as) throw NietOndersteund("draaias nul");
    if (draai.binnen) plaatsing(*draai.binnen);
}

int teken(Maat x) { return (x > 0) - (x < 0); }

// Een verdeling met een korte extra ribbe kan nog goed leesbaar zijn.
// Zoek een positieve spleet of strook op een vlak, met tegengestelde randen
// die over een stuk van hun lengte naar dezelfde exportpunten afronden.
void toets_spleten(const BRep& b,const std::vector<Bewerking>& ops) {
    using namespace vrij::rand;
    if (!b.vrij || !b.vrij->snijgrens || b.vrij->draai) return;
    const auto& g=*b.vrij->snijgrens;
    const auto& m=g.model;
    const auto een=1/(getal(b.vrij->eenheid)*1000);
    const auto schaal=m.schaal*een;
    const auto midden=m.oorsprong*een;
    const auto stap=Snijvak::bereik(schaal);
    const auto verschuiving=std::array{Snijvak::bereik(midden[0]),
        Snijvak::bereik(midden[1]),Snijvak::bereik(midden[2])};
    const auto& h=b.halfribben;
    struct Rechte { Id begin,eind; Snijvak vak; };
    std::vector<Rechte> lijnen;
    for (auto& f:b.vlakken) {
        const auto& d=m.d[f.drager.definitie];
        if (d.vorm!=Vorm::box) continue;
        const auto n=d.w*f.zin;
        // Op een asvlak is de normale coördinaat van beide punten exact
        // gelijk, ook als de intervalranden net om nul liggen.
        const bool asvlak=ops[d.op].vorm==Vorm::box && !ops[d.op].draai;
        lijnen.clear();
        for (auto l:f.lussen) {
            const auto start=b.lussen[l].begin;
            auto i=start;
            do {
                if (g.bogen[h[i].ribbe].tak->kaart.lijn) {
                    // Het interval over de twee eindpunten bevat de hele
                    // rechte én alle naar binary64 afgeronde coördinaten.
                    Rechte rand{h[i].begin,h[h[i].tegen].begin,{}};
                    for (int k=0;k<3;++k) {
                        auto a=Snijvak::bereik(g.knopen[rand.begin][k]);
                        auto e=Snijvak::bereik(g.knopen[rand.eind][k]);
                        auto x=verschuiving[k]+Snijvak::I(std::min(a.l,e.l),std::max(a.h,e.h))*stap;
                        rand.vak.laag[k]=x.l; rand.vak.hoog[k]=x.h;
                    }
                    lijnen.push_back(rand);
                }
                i=h[i].volgende;
            } while (i!=start);
        }
        for (auto& [a,e,eerste]:lijnen) {
            const auto& p=g.knopen[a];
            const auto u=g.knopen[e]-p;
            for (auto& [c,r,tweede]:lijnen) {
                if (c==a || c==e || r==a || r==e || eerste.los(tweede)) continue;
                const auto& q=g.knopen[c];
                const auto v=g.knopen[r]-q;
                if (in(u,v).teken()!=-1) continue;
                auto vv=in(v,v);
                if (vv.teken()!=1) continue;
                V vorig{};
                int kant=0;
                bool bewijs=true;
                for (double t:{.25,.5}) {
                    auto x=p+u*t;
                    auto s=in(x-q,v)/vv;
                    if (s.teken()!=1 || (1-s).teken()!=1) { bewijs=false; break; }
                    auto y=q+v*s;
                    // Het materiaal ligt links van beide gerichte kanten.
                    // Hetzelfde strikte teken aan beide uiteinden toont
                    // ook dat de strook daartussen nergens dichtloopt.
                    int z=in(n,kruis(u,y-x)).teken();
                    if (!z || (kant && kant!=z) || in(n,kruis(v,x-y)).teken()!=z) {
                        bewijs=false;
                        break;
                    }
                    kant=z;
                    bool ander=false;
                    for (int k=0;k<3;++k) {
                        if (asvlak && n[k].teken()) continue;
                        auto l=midden[k]+x[k]*schaal;
                        auto h0=midden[k]+y[k]*schaal;
                        if (!een_afronding(l,h0)) { bewijs=false; break; }
                        ander|=vorig[k].h!=l.h;
                        vorig[k]=l;
                    }
                    if (!bewijs || (t==.5 && !ander)) { bewijs=false; break; }
                }
                if (bewijs) throw NietOndersteund(kant>0
                    ? "positieve strookbreedte gaat verloren bij afronding in mm naar binary64"
                    : "positieve spleetbreedte gaat verloren bij afronding in mm naar binary64");
            }
        }
    }
}

} // namespace

void toets_invoer(const std::vector<Bewerking>& ops) {
    if (ops.empty() || ops.front().soort != Soort::basis)
        throw NietOndersteund("basis ontbreekt");
    for (const auto& b : ops) {
        if (&b != &ops.front() && b.soort == Soort::basis)
            throw NietOndersteund("tweede basis in het recept");
        if (b.draai) plaatsing(*b.draai);
        if (b.soort == Soort::afschuin || b.soort == Soort::afrond || b.soort == Soort::afrond_alles) {
            // De profielpunten van een randselectie vormen geen veelhoek.
            if (b.straal <= 0) throw NietOndersteund("niet-positieve randmaat");
            continue;
        }
        const auto* f = b.fijn.get();
        if (b.eenheid <= 0 || (f && f->noemer.teken() <= 0))
            throw NietOndersteund("ongeldige maateenheid");
        const int straal = f ? f->straal.teken() : teken(b.straal);
        switch (b.vorm) {
        case Vorm::omw:
            profiel(b.profiel, true);
            break;
        case Vorm::prisma:
            profiel(b.profiel, false);
            if (b.maten[1] <= 0) throw NietOndersteund("niet-positieve prismalengte");
            break;
        case Vorm::box:
            for (int j = 0; j < 3; ++j)
                if ((f ? f->maten[j].teken() : teken(b.maten[j])) <= 0)
                    throw NietOndersteund("niet-positieve blokmaat");
            break;
        case Vorm::bol:
            if (straal <= 0) throw NietOndersteund("niet-positieve bolstraal");
            break;
        case Vorm::cyl:
        case Vorm::kegel: {
            const int eind = f ? f->eindstraal.teken() : teken(b.eindstraal);
            const bool nul = f ? std::all_of(f->richting.begin(),f->richting.end(),
                [](const Geheel& x){ return !x.teken(); }) : b.richting == Punt{};
            if ((f ? f->lengte.teken() : teken(b.lengte)) <= 0 || nul)
                throw NietOndersteund("ongeldige lengte of as van cilinder of kegel");
            if (straal < 0 || eind < 0 || (!straal && (b.vorm == Vorm::cyl || !eind)))
                throw NietOndersteund("ongeldige straal van cilinder of kegel");
            break;
        }
        case Vorm::torus:
            if (b.eindstraal <= 0 || b.straal <= 0 ||
                b.hoeken[0] >= b.hoeken[1] || vergelijk(Geheel(b.hoeken[1])-b.hoeken[0],360000) > 0)
                throw NietOndersteund("ongeldige torus of hoekgrenzen");
            break;
        }
    }
}

// De STEP-uitvoer meldt een onzekerheid van 1e-9. Valt een lus na het samentrekken van haar
// ribben korter dan die onzekerheid terug op twee rechte ribben tussen dezelfde punten (of
// minder), dan heeft het vlak geen breedte: een raking die de kern niet besliste, bijvoorbeeld
// met een benaderd raakvlak. Weiger dan in plaats van een ongeldig lichaam te schrijven.
void toets_resolutie(const BRep& b) {
    using namespace vrij::rand;
    if (!b.vrij || !b.vrij->snijgrens) return;
    const auto& g=*b.vrij->snijgrens;
    const S schaal=g.model.schaal*(1/(getal(b.vrij->eenheid)*1000));
    const S grens2(1e-18);
    const auto& h=b.halfribben;
    for (auto& l:b.lussen) {
        std::size_t n=0,lang=0;
        bool recht=true;
        Id i=l.begin;
        do {
            const auto d=g.knopen[h[h[i].volgende].begin]-g.knopen[h[i].begin];
            ++n;
            if ((in(d,d)*schaal*schaal-grens2).teken()==1) {
                ++lang;
                recht=recht && g.bogen[h[i].ribbe].tak->kaart.lijn;
            }
            i=h[i].volgende;
        } while (i!=l.begin && n<=h.size());
        if (lang<n && lang<=2 && recht)
            throw NietOndersteund("vlak smaller dan de STEP-onzekerheid (1e-9): onbesliste raking");
    }
}

BRep bouw_voor_export(const std::vector<Bewerking>& ops) {
    toets_invoer(ops);
    BRep b;
    try { b=bouw(ops); }
    catch (const NietOndersteund&) {
        // De gewone lezer houdt ook reeksen met meerdere boorassen
        // op de route van bouw(). Bij een onopgeloste manteldoorsnede
        // kan de vrije snijkaart dezelfde dragers wél verwerken.
        if (ops.front().algemeen) throw;
        auto grens=vrij::snijrand(ops,true);
        if (!grens) throw;
        b=std::move(*grens);
    }
    if (b.vlakken.empty()) throw NietOndersteund("leeg lichaam");
    auto fout=toets(b);
    if (!fout.empty()) throw NietOndersteund(fout);
    if (b.vrij && b.vrij->ringsnede)
        throw NietOndersteund("schuine torusdoorsnede vereist twee lussen van een kwartiek in STEP");
    toets_spleten(b,ops);
    toets_resolutie(b);
    return b;
}

} // namespace wkern
