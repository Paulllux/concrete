// Cyclische orde van halfribben bij een vertakking, beslist met de kiemen van de bogen.
#include "raakorde.h"
#include <optional>

namespace wkern::vrij::rand {
namespace {
struct Straal {
    const Boog& e;
    const D& ander;
    V v;
    int helft=0;
};

struct Orde {
    const Snijgrens& g;
    Id vlak;
    const V& p;
    V n;

    // Bij twee parallelle normalen verdwijnt hun kruisproduct. Op een
    // reguliere mantel blijft de hoek-hoogtekaart zelf wel bruikbaar.
    // Elke halve tak is een grafiek aan één zijde van de knoop. Rechts
    // loopt de klok van hoog naar laag, links van laag naar hoog.
    std::optional<bool> mantelorde(Id terug,Id a,Id b) const {
        const auto& e=g.bogen[terug/2];
        const auto& d=g.model.d[e.a];
        const auto& q=g.model.d[e.b];
        if (!d.mantel() || q.vorm==Vorm::box) return {};
        if ((d.r+d.k*in(p-d.p,d.w)).teken()!=1) return {};
        // De projectie langs de mantelnormaal is lokaal inverteerbaar
        // op de tweede drager zodra de normalen niet loodrecht staan.
        int zin=in(n,d.normaal(p)).teken();
        if (!zin) return {};
        auto rang=[&](Id h) {
            const auto& r=g.bogen[h/2];
            const auto& t=*r.tak;
            if (r.a!=e.a || r.b!=e.b || !t.hoogte || t.lineair) return -1;
            // y=(-b+z sqrt(disc))/a. De kaart is ook geknipt op a=0.
            int hoog=r.z*t.f.a.teken((r.l.t+r.h.t)*.5);
            if (!hoog) return -1;
            return h%2 ? (hoog<0?2:3) : (hoog>0?0:1);
        };
        int x=rang(terug),y=rang(a),z=rang(b);
        if (x<0 || y<0 || z<0 || x==y || x==z || y==z) return {};
        return (4+zin*(y-x))%4 < (4+zin*(z-x))%4;
    }

    Straal uit(Id h) const {
        const auto& e=g.bogen[h/2];
        const auto& t=*e.tak;
        const auto& k=t.kaart;
        const auto& d=g.model.d;
        S x=h%2 ? e.h.t:e.l.t;
        V v;
        if (!t.hoogte) {
            // Afgeleide van P(t)/D(t), op de positieve factor D na.
            S af=k.d.af(x);
            for (int j=0;j<3;++j) v[j]=k.p[j].af(x)-p[j]*af;
        } else {
            // Bij een keerpunt in de kaart kan dy/dt oneindig worden.
            // De snijrichting uit de twee normaalvectoren blijft daar
            // regulier. De tak bepaalt de zin, net als bij de opbouw.
            int tak=t.lineair ? t.f.b.teken((e.l.t+e.h.t)*.5):e.z;
            v=kruis(d[e.a].normaal(p),d[e.b].normaal(p))*(-tak);
        }
        if (h%2) v=v*(-1);
        if (in(v,v).teken()!=1)
            throw NietOndersteund("singuliere richting bij "+d[e.a].naam+" en "+d[e.b].naam);
        return {e,d[e.a==vlak?e.b:e.a],v};
    }

    int draai(const V& a,const V& b) const { return in(kruis(a,n),b).teken(); }

    // Op de drager is de kromme van a lokaal de grafiek y=f(x) met
    // x langs de raaklijn en y langs v×n. De ingesloten afgeleide in
    // y bepaalt welke kant positief is. Op een open snijboog is het
    // teken van iedere andere drager constant, want de kaart is bij
    // alle derde sneden geknipt. Dit beslist ook contact van hogere
    // orde zonder een afgeknotte Taylorreeks of een gekozen afstand.
    int zijde(const Straal& a,const Straal& b) const {
        int zin=in(a.ander.normaal(p),kruis(a.v,n)).teken();
        if (!zin) return 0;
        auto& e=b.e;
        auto monster=e.tak->punt((e.l.t+e.h.t)*.5,e.z);
        return zin*a.ander.f(monster).teken();
    }

    bool voor(const Straal& a,const Straal& b) const {
        if (a.helft!=b.helft) return a.helft>0;
        if (int z=draai(a.v,b.v)) return z>0;
        if (in(a.v,b.v).teken()>0) {
            if (int z=zijde(a,b)) return z>0;
            if (int z=zijde(b,a)) return z<0;
        }
        throw NietOndersteund("onbesliste raakorde bij "+a.ander.naam+" en "+b.ander.naam);
    }
};
}

bool eerder(const Snijgrens& g,Id vlak,int zin,Id knoop,Id terug,Id a,Id b) try {
    const auto& p=g.knopen[knoop];
    Orde o{g,vlak,p,g.model.d[vlak].normaal(p)*zin};
    if (auto z=o.mantelorde(terug,a,b)) return *z;
    auto x=o.uit(terug),v=o.uit(a),w=o.uit(b);
    // Kies een referentie buiten alle drie raaklijnen. De projecties
    // van twee coördinaatassen vormen een basis zodra de derde
    // normaalcomponent niet nul is. Iedere straal sluit één helling uit.
    for (int k=0;k<3;++k) if (o.n[k].teken()) {
        for (int j=0;j<=3;++j) {
            auto r=as((k+1)%3)+as((k+2)%3)*j;
            x.helft=o.draai(r,x.v); v.helft=o.draai(r,v.v); w.helft=o.draai(r,w.v);
            if (!x.helft || !v.helft || !w.helft) continue;
            bool eerste=o.voor(x,v),tweede=o.voor(x,w);
            return eerste!=tweede ? eerste:o.voor(v,w);
        }
    }
    throw NietOndersteund("onbesliste raakrichting op "+g.model.d[vlak].naam);
} catch (const Splits&) {
    throw NietOndersteund("onbesliste plaats op snijboog");
}
}
