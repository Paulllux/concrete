#pragma once
// Snijvak: gesloten begrenzing in de lokale snijkaart.
#include "snijkaart.h"

namespace wkern::vrij::rand {

// Gesloten begrenzingen in de lokale snijkaart. Alleen strikt gescheiden
// intervallen mogen elkaar uitsluiten, ook bij exact rakende dragers.
struct Snijvak {
    using I=algebra::filter::Interval;
    static constexpr double inf=algebra::filter::oneindig;
    double laag[3]={-inf,-inf,-inf},hoog[3]={inf,inf,inf};
    static I bereik(S x) {
        using namespace algebra::filter;
        const auto e=boven(abs(x.m)+abs(x.l)+x.e);
        if (!std::isfinite(e) || !std::isfinite(x.h)) return {-inf,inf};
        return {neer(x.h-e),op(x.h+e)};
    }
    bool leeg() const {
        return laag[0]>hoog[0] || laag[1]>hoog[1] || laag[2]>hoog[2];
    }
    bool los(const Snijvak& b) const {
        for (int k=0;k<3;++k) if (laag[k]>b.hoog[k] || hoog[k]<b.laag[k]) return true;
        return false;
    }
    void snij(const Snijvak& b) {
        for (int k=0;k<3;++k) {
            laag[k]=std::max(laag[k],b.laag[k]);
            hoog[k]=std::min(hoog[k],b.hoog[k]);
        }
    }
    void voeg(const Snijvak& b) {
        if (b.leeg()) return;
        if (leeg()) { *this=b; return; }
        for (int k=0;k<3;++k) {
            laag[k]=std::min(laag[k],b.laag[k]);
            hoog[k]=std::max(hoog[k],b.hoog[k]);
        }
    }
    void lijn(const Kaart& t) {
        using namespace algebra::filter;
        // De lijn heeft eenheidsnoemer. Los voor iedere coördinaat de
        // twee snijvoorwaarden op en snijd de parameterintervallen.
        I u(-1,1);
        for (int k=0;k<3;++k) {
            auto d=bereik(t.p[k].c[1]);
            if (!d.teken()) continue;
            auto x=(I(laag[k],hoog[k])-bereik(t.p[k].c[0]))*I(neer(1/d.h),op(1/d.l));
            u.l=std::max(u.l,x.l); u.h=std::min(u.h,x.h);
            if (u.l>u.h) { laag[0]=inf; hoog[0]=-inf; return; }
        }
        for (int k=0;k<3;++k) {
            auto x=bereik(t.p[k].c[0])+u*bereik(t.p[k].c[1]);
            laag[k]=std::max(laag[k],x.l);
            hoog[k]=std::min(hoog[k],x.h);
        }
    }
};

inline std::vector<Snijvak> snijvakken(const Model& m) {
    using namespace algebra::filter;
    std::vector<Snijvak> vak(m.d.size());
    Snijvak resultaat;
    for (auto& o:m.ops) {
        Snijvak groep;
        for (Id j=o.begin;j<o.eind;) {
            auto& d=m.d[j];
            Snijvak vorm;
            if (d.vorm==Vorm::box) {
                // De twee vrije kanten van elk vlak spannen zijn hele
                // rechthoek op. De eerste hoek bevat de vaste coördinaat.
                for (int k=0;k<3;++k) {
                    Interval stap[3]={Interval(0),Interval(0),Interval(0)};
                    for (int l=0;l<3;++l) {
                        auto x=Snijvak::bereik(m.d[j+2*l+1].p[k])-Snijvak::bereik(d.p[k]);
                        stap[l]={std::min(x.l,0.),std::max(x.h,0.)};
                    }
                    for (int l=0;l<6;++l) {
                        auto x=Snijvak::bereik(m.d[j+l].p[k])+stap[(l/2+1)%3]+stap[(l/2+2)%3];
                        vak[j+l].laag[k]=x.l;
                        vak[j+l].hoog[k]=x.h;
                    }
                }
                vorm=vak[j];
                vorm.voeg(vak[j+1]);
                j+=6;
            } else if (d.vorm==Vorm::bol) {
                for (int k=0;k<3;++k) {
                    auto x=Snijvak::bereik(d.p[k])+Interval(-d.r.norm(),d.r.norm());
                    vorm.laag[k]=x.l; vorm.hoog[k]=x.h;
                }
                vak[j++]=vorm;
            } else {
                // De mantel ligt in de convexe omhulling van de kappen.
                // De straalprojectie in k is r |w × e_k|, begrensd door
                // r maal de som van de overige absolute ascomponenten.
                for (Id l:{j+1,j+2}) {
                    const auto& p=m.d[l].p;
                    auto r=(d.r+d.k*in(d.w,p-d.p)).norm();
                    for (int k=0;k<3;++k) {
                        double straal=op(r*std::min(1.,op(d.w[(k+1)%3].norm()+d.w[(k+2)%3].norm())));
                        auto x=Snijvak::bereik(p[k])+Interval(-straal,straal);
                        vak[l].laag[k]=x.l; vak[l].hoog[k]=x.h;
                    }
                }
                vorm=vak[j+1];
                vorm.voeg(vak[j+2]);
                vak[j]=vorm;
                j+=3;
            }
            groep.snij(vorm);
        }
        for (Id j=o.begin;j<o.eind;++j) vak[j].snij(groep);
        if (o.soort==Soort::basis) resultaat=groep;
        if (o.soort==Soort::plus) resultaat.voeg(groep);
        if (o.soort==Soort::snij) resultaat.snij(groep);
    }
    for (Id j=0;j<m.d.size();++j) {
        vak[j].snij(resultaat);
        if (m.bron[j]!=j) vak[m.bron[j]].voeg(vak[j]);
    }
    return vak;
}
}
