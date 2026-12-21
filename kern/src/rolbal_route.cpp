#include "rolbal.h"
#include "noffset.h"
#include "lappen.h"
#include "invoer.h"
#include "invoertoets.h"
#include "parameters.h"
#include "step.h"
#include <chrono>
#include <cstdio>
#include <optional>
#include <vector>
#include <string>

// De route "rond": het lichaam uit de exacte kern, dan de afrondingen in volgorde.
namespace wkern::rolbal {
namespace {
std::string json(const parameters::W& w) {
    switch (w.soort) {
    case '"': {
        std::string s="\"";
        for (char c:w.s) { if (c=='"' || c=='\\') s+='\\'; s+=c; }
        return s+"\"";
    }
    case '[': {
        std::string s="[";
        for (std::size_t i=0;i<w.a.size();++i) { if (i) s+=','; s+=json(w.a[i]); }
        return s+"]";
    }
    case '{': {
        std::string s="{";
        for (std::size_t i=0;i<w.o.size();++i) {
            if (i) s+=',';
            parameters::W k; k.soort='"'; k.s=w.o[i].first;
            s+=json(k)+":"+json(w.o[i].second);
        }
        return s+"}";
    }
    default: return w.s;
    }
}
double getal(const parameters::W& w) {
    eis(w.soort=='#',"afronden: getal verwacht");
    return std::stod(w.s);
}
P punt(const parameters::W& w) {
    eis(w.soort=='[' && w.a.size()==3,"afronden: punt met drie getallen verwacht");
    return {getal(w.a[0]),getal(w.a[1]),getal(w.a[2])};
}

// Een lichaam (exacte B-rep of nurbs-schil) via zijn eigen STEP als romp (als tekst, zonder bestand).
template<class L> Romp als_romp(const L& b,bool meerdere=false) {
    return lees_step_tekst(step_tekst(b),meerdere);
}
// Lichaam uit gewone bewerkingen in de exacte kern.
Romp csg(const parameters::W& l,bool meerdere=false) {
    eis(l.soort=='[',"rondrecept zonder lichaam");
    const std::string bank="[{\"naam\":\"lichaam\",\"ops\":"+json(l)+"}]";
    auto recept=zoek_recept(bank,"lichaam");
    eis(bool(recept),"rondrecept: lichaam onleesbaar");
    auto b=bouw_voor_export(recept());
    eis(b.genegeerd.empty(),"rondrecept: keuze in het lichaam overgeslagen");
    return als_romp(b,meerdere);
}
// Het tweede lichaam van een booleaanse bewerking: {"lichaam": [...]}, ["extrusie", {...}] of
// ["lappen", {...}]. Een lichaam uit gewone bewerkingen mag uit losse delen bestaan (een reeks
// boringen); elk deel is dan een eigen gereedschap.
std::vector<nurbs::Lichaam> gereedschap(const parameters::W& w) {
    if (w.soort=='{') {
        // Een gereedschap dat zelf uit bewerkingen van deze route bestaat: {"rond": [[...], ...]}.
        if (const auto* r=w.veld("rond")) return {bouw_route(*r)};
        // Losse delen (bv. alle letters): elk deel een gereedschap, samen één bewerking.
        if (const auto* d=w.veld("delen")) {
            eis(d->soort=='[' && !d->a.empty(),"rondrecept: delen als lijst van gereedschappen");
            std::vector<nurbs::Lichaam> uit;
            for (auto& x:d->a) for (auto& g:gereedschap(x)) uit.push_back(std::move(g));
            return {lappen::samen(uit)};
        }
        const auto* l=w.veld("lichaam");
        eis(l,"rondrecept: gereedschap zonder lichaam");
        std::vector<nurbs::Lichaam> uit;
        for (auto& d:delen(csg(*l,true))) uit.push_back(lichaam(d));
        return {lappen::samen(uit)};
    }
    eis(w.soort=='[' && w.a.size()==2 && w.a[0].soort=='"',"rondrecept: onbekend gereedschap");
    if (w.a[0].s=="extrusie") return {extrusie(w.a[1])};
    if (w.a[0].s=="omwenteling") return {lichaam(omwenteling(w.a[1]))};
    if (w.a[0].s=="lappen") return {lappen::naai(w.a[1])};
    throw NietOndersteund("rondrecept: onbekend gereedschap "+w.a[0].s);
}
}

nurbs::Lichaam bouw_route(const parameters::W& ops) {
    eis(!ops.a.empty() && ops.a[0].a.size()==2,"ongeldig rondrecept");
    const bool spoor=omgeving_gezet("WKERN_ROND_SPOOR"),tijd=omgeving_gezet("WKERN_KLOK");
    const auto t0=std::chrono::steady_clock::now();
    auto klok=[&](const char* wat) {
        if (tijd) std::fprintf(stderr,"route: %s na %.3f s\n",wat,
            std::chrono::duration<double>(std::chrono::steady_clock::now()-t0).count());
    };
    // Het lichaam uit gewone bewerkingen, een lappenlichaam: ["rond", {"lappen": {"lappen": [...]}}],
    // of een extrusie: ["rond", {"extrusie": {...}}].
    Romp romp;
    if (const auto* lp=ops.a[0].a[1].veld("lappen")) romp=als_romp(lappen::naai(*lp));
    else if (const auto* ex=ops.a[0].a[1].veld("extrusie")) romp=als_romp(extrusie(*ex,true));
    else if (const auto* oh=ops.a[0].a[1].veld("omhulsel")) romp=omhulsel(*oh);
    else {
        const auto* l=ops.a[0].a[1].veld("lichaam");
        eis(l && l->soort=='[',"rondrecept zonder lichaam");
        romp=csg(*l);
    }
    klok("lichaam");
    // Een keten van aftrekkingen sinds het laatste andere stuk: het lichaam ervoor en de gereedschappen. Krimpen verdeelt
    // exact over een verschil: (A -* B) |* t = (A |* t) -* (B |* t-groei) (Rossignac en Requicha 1986, 2.4).
    std::optional<Romp> keten_basis;
    std::vector<nurbs::Lichaam> keten_gereedschap;
    // Een lichaam uit de exacte kern als basis min gereedschappen: dezelfde keten.
    // Alleen als er meteen een krimp volgt (anders kost de keten tijd voor niets).
    const bool krimp_volgt=ops.a.size()>=2 && ops.a[1].soort=='[' && ops.a[1].a.size()==2 && ops.a[1].a[0].s=="offset" &&
                           getal(ops.a[1].a[1])<0;
    if (const auto* l=ops.a[0].a[1].veld("lichaam"); l && krimp_volgt) {
        bool alleen_min=l->soort=='[' && l->a.size()>=2;
        for (std::size_t j=1;alleen_min && j<l->a.size();++j)
            alleen_min=l->a[j].soort=='[' && l->a[j].a.size()==2 && l->a[j].a[0].s=="min";
        if (alleen_min) {
            parameters::W eerste;
            eerste.soort='[';
            eerste.a.push_back(l->a[0]);
            keten_basis=csg(eerste);
            for (std::size_t j=1;j<l->a.size();++j) {
                parameters::W g;
                g.soort='[';
                parameters::W b=l->a[j];
                b.a[0].s="basis";
                g.a.push_back(b);
                for (auto& d:delen(csg(g,true))) keten_gereedschap.push_back(lichaam(d));
            }
        }
    }
    // Raken door constructie (Romp::raak) van alle stappen tot hier: een feit over twee dragers blijft waar als een
    // latere stap de romp opnieuw maakt (booleaanse bewerking, offset, STEP).
    std::vector<Raak> feiten;
    auto verzamel=[&]() {
        Romp t;
        t.raak=feiten;
        erf_raak(romp,t);
        feiten=romp.raak;
    };
    for (std::size_t i=1;i<ops.a.size();++i) {
        verzamel();
        auto& op=ops.a[i].a;
        const bool aftrekking=op.size()==2 && op[0].s=="min";
        const bool offset_op=op.size()==2 && op[0].s=="offset";
        if (!aftrekking && !offset_op) { keten_basis.reset(); keten_gereedschap.clear(); }
        if (op.size()==2 && (op[0].s=="plus" || op[0].s=="min" || op[0].s=="snij")) {
            const char soort=op[0].s=="plus"?'+':op[0].s=="min"?'-':'*';
            auto c=lichaam(romp);
            klok("romp naar nurbs");
            if (spoor || tijd) std::fprintf(stderr,"boolean %c: lichaam %zu vlakken\n",soort,c.velden.size());
            auto delen=gereedschap(op[1]);
            klok("gereedschap");
            if (aftrekking) {
                if (!keten_basis) keten_basis=romp;
                for (auto& b:delen) keten_gereedschap.push_back(b);
            }
            eis(soort!='*' || delen.size()==1,"rondrecept: doorsnede met een gereedschap uit losse delen");
            for (auto& b:delen) {
                if (spoor || tijd) std::fprintf(stderr,"boolean %c: gereedschap %zu vlakken\n",soort,b.velden.size());
                c=lappen::booleaans(c,b,soort);
                if (spoor) std::fprintf(stderr,"boolean %c: uitkomst %zu vlakken\n",soort,c.velden.size());
            }
            klok("bewerking");
            romp=als_romp(c);
            klok("via STEP");
            continue;
        }
        // Vereniging met een lichaam dat alleen in samenvallende vlakke vlakken raakt (plak.cpp).
        if (op.size()==2 && op[0].s=="plak") {
            const auto& w=op[1];
            Romp g=w.soort=='[' && w.a.size()==2 && w.a[0].s=="omwenteling"?omwenteling(w.a[1])
                                                                            :als_romp(lappen::samen(gereedschap(w)));
            romp=plak(romp,g);
            continue;
        }
        if (op.size()==2 && op[0].s=="kamer") {
            Kamer k;
            auto veld=[&](const char* naam)->const parameters::W& {
                const auto* w=op[1].veld(naam);
                eis(w,(std::string("kamer: veld ontbreekt: ")+naam).c_str());
                return *w;
            };
            k.o=punt(veld("o")); k.u=punt(veld("u")); k.v=punt(veld("v"));
            k.diepte=getal(veld("diepte"));
            const auto& sch=veld("schets");
            eis(sch.soort=='[',"kamer: schets als lijst van knopen");
            for (auto& q:sch.a) {
                eis(q.soort=='[' && q.a.size()>=2 && q.a.size()<=4,"kamer: knoop als [x, y] of [x, y, r]");
                Kamer::Knoop kn;
                kn.x=getal(q.a[0]); kn.y=getal(q.a[1]);
                if (q.a.size()>=3) kn.r=getal(q.a[2]);
                if (q.a.size()==4) { eis(q.a[3].s=="groot","kamer: vierde veld van een knoop is \"groot\""); kn.groot=true; }
                k.schets.push_back(kn);
            }
            romp=kamer(romp,k);
            continue;
        }
        // Een gebied van een vlak verdikken langs zijn normaal (rolbal.h, verdikking).
        if (op.size()==2 && op[0].s=="verdik") {
            char soort='+';
            auto t=verdikking(romp,op[1],soort);
            klok("verdikking");
            auto c=lappen::booleaans(lichaam(romp),t,soort);
            romp=als_romp(c);
            romp.afwijking=std::max(romp.afwijking,t.afwijking);
            klok("verdikt");
            continue;
        }
        // Offset, schil en lossing van een 2,5D-romp (noffset.h).
        if (offset_op) {
            const double d=getal(op[1]);
            if (d<0 && keten_basis) {
                // Eerst het lichaam zelf; weigert dat, dan via de keten: het lichaam ervoor gekrompen, min elk
                // gereedschap gegroeid.
                std::string reden;
                try { romp=noffset::offset(romp,d); }
                catch (const NietOndersteund& e) {
                    reden=e.what();
                    try {
                        auto c=lichaam(noffset::offset(*keten_basis,d));
                        for (auto& b:keten_gereedschap) {
                            auto g=lichaam(noffset::offset(als_romp(b),-d));
                            c=lappen::booleaans(c,g,'-');
                        }
                        romp=als_romp(c);
                    } catch (const std::exception& e2) {
                        throw NietOndersteund(reden+"; als verschil (A - B) |* t = (A |* t) - (B groei t): "+e2.what());
                    }
                }
            } else romp=noffset::offset(romp,d);
            keten_basis.reset(); keten_gereedschap.clear();
            continue;
        }
        if ((op.size()==3 && op[0].s=="schil") || (op.size()==5 && op[0].s=="lossing")) {
            std::vector<P> vl;
            const auto* pt=op[1].veld("punten");
            eis(pt && pt->soort=='[',"schil of lossing: vlakkeuze met punten verwacht");
            for (auto& q:pt->a) vl.push_back(punt(q));
            romp=op[0].s=="schil"?noffset::schil(romp,vl,getal(op[2]))
                                 :noffset::lossing(romp,vl,punt(op[2]),punt(op[3]),getal(op[4]));
            continue;
        }
        // Vlakken verwijderen (DeleteFace): ["verwijder", {"soort": "vlakken", "punten": [p, ...]}] (nverwijder.cpp).
        if (op.size()==2 && op[0].s=="verwijder") {
            std::vector<P> vl;
            const auto* pt=op[1].veld("punten");
            eis(pt && pt->soort=='[',"vlakken verwijderen: vlakkeuze met punten verwacht");
            for (auto& q:pt->a) vl.push_back(punt(q));
            romp=noffset::verwijder_algemeen(romp,vl);
            continue;
        }
        eis(op.size()==3 && (op[0].s=="afrond" || op[0].s=="afschuin"),
            "rondrecept: alleen afrondingen, afschuiningen, kamers en booleaanse bewerkingen na het lichaam");
        const auto* soort=op[1].veld("soort");
        const auto* lijst=op[1].veld("lijst");
        eis(soort && (soort->s=="randen" || soort->s=="punten") && lijst && lijst->soort=='[',"afronden: randkeuze verwacht");
        std::vector<Keuze> k;
        for (auto& r:lijst->a) {
            if (soort->s=="punten") { P p=punt(r); k.push_back({p,p,true}); continue; }
            eis(r.soort=='[' && r.a.size()==2,"afronden: rand als [laag, hoog]");
            k.push_back({punt(r.a[0]),punt(r.a[1])});
        }
        if (const auto* st=op[1].veld("stralen")) {
            eis(st->soort=='[' && st->a.size()==k.size(),"afronden: stralen: één straal per keuze");
            for (std::size_t j=0;j<k.size();++j) { k[j].straal=getal(st->a[j]); eis(k[j].straal>0,"afronden: straal moet positief zijn"); }
        }
        // Verloop: ["afrond", keuze, {"verloop": [[punt, straal], ...]}] (zie rolbal.h).
        if (op[0].s=="afrond" && op[2].soort=='{') {
            const auto* vl=op[2].veld("verloop");
            eis(vl && vl->soort=='[',"afronden: straal of verloop verwacht");
            std::vector<std::pair<P,double>> verloop;
            for (auto& x:vl->a) {
                eis(x.soort=='[' && x.a.size()==2,"afronden: verloop als [punt, straal]");
                verloop.push_back({punt(x.a[0]),getal(x.a[1])});
            }
            romp=afronden(romp,k,verloop);
            continue;
        }
        romp=op[0].s=="afschuin"?afschuinen(romp,k,getal(op[2])):afronden(romp,k,getal(op[2]));
        klok("afronding");
    }
    auto g=lichaam(romp);
    g.delen=romp.delen;
    return g;
}
}
