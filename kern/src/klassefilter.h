#pragma once
// Snelle klasseringsfilters: ligt een bol (punt met straal) geheel binnen of buiten een bol, cilinder of kegel.
#include "kern.h"
#include "../../frans/src/filtercontrole.h"

namespace wkern::vrij {
// Zelfde omhulling als klasse(). -1 geheel binnen, +1 geheel buiten,
// 0 bewijst geen van beide, 2 vraagt alsnog de exacte berekening.
inline frans::kern::Besluit bolklasse(const Bewerking& b,const Punt& punt,Maat straal) {
    namespace k=frans::kern;
    if (straal<0 || b.straal<0 || b.eindstraal<0 || b.lengte<0) return {2,false};
    double x[3],p[3],n[3];
    for (int j=0;j<3;++j) {
        x[j]=double(punt[j]);
        p[j]=double(b.hoek[j]);
        n[j]=double(b.richting[j]);
    }
    double r=double(straal),a=double(b.straal);
    if (b.vorm==Vorm::bol) {
        auto buiten=k::bolpaar(x,p,a,r,true);
        if (buiten.teken>0) return buiten;
        if (b.straal<=straal) return {0,buiten.geheel};
        auto binnen=k::bolpaar(x,p,a,-r,true);
        if (binnen.teken==2) return binnen;
        return {binnen.teken<0 ? -1:0,buiten.geheel && binnen.geheel};
    }
    if ((b.vorm!=Vorm::cyl && b.vorm!=Vorm::kegel) || b.richting==Punt{}) return {2,false};
    // d² = |x-p|² - h², h = n.(x-p)/|n|. Elke kwadratische
    // vergelijking is met de positieve |n|² vermenigvuldigd.
    auto buiten=k::mantelpaar(x,p,n,double((std::max)(b.straal,b.eindstraal)),r,true);
    if (buiten.teken>0) return buiten;
    auto h=k::hoogte(x,p,n,true);
    if (h.teken==2) return h;
    if (!h.teken) return {0,buiten.geheel && h.geheel};
    auto laag=k::kap(x,p,n,0,r,true);
    if (laag.teken==2) return laag;
    bool heel=buiten.geheel && h.geheel && laag.geheel;
    if (h.teken<0) return {laag.teken>0 ? 1:0,heel};
    auto hoog=k::kap(x,p,n,double(b.lengte),r,true);
    if (hoog.teken==2) return hoog;
    heel &= hoog.geheel;
    if (hoog.teken>0) return {1,heel};
    Maat klein=b.vorm==Vorm::cyl ? b.straal:(std::min)(b.straal,b.eindstraal);
    if (laag.teken<=0 || b.lengte<=straal || klein<=straal) return {0,heel};
    auto kap=k::kap(x,p,n,double(b.lengte),-r,true);
    if (kap.teken==2) return kap;
    if (kap.teken>=0) return {0,heel && kap.geheel};
    auto binnen=k::mantelpaar(x,p,n,double(klein),-r,true);
    if (binnen.teken==2) return binnen;
    return {binnen.teken<0 ? -1:0,heel && kap.geheel && binnen.geheel};
}
}
