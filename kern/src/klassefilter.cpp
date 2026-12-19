// Afstandsparen van twee cilinders voor de klasseringsfilters.
#include "dwars.h"
#include "klassefilter.h"
#include "telprofiel.h"

namespace wkern::vrij::dwarsvlak {
int afstandspaar(const Bewerking& a,const Bewerking& b,const Basis& f) {
    // basis() heeft de niet-nulle asnormen en, bij twee cilinders,
    // niet-evenwijdigheid al getoetst. Verplaatsing langs een cilinderas
    // heeft geen invloed op de loodrechte afstand.
    double x[3],p[3],n[3],m[3];
    for (int j=0;j<3;++j) {
        x[j]=double(a.hoek[j]); p[j]=double(b.hoek[j]);
        n[j]=double(b.richting[j]); m[j]=double(a.richting[j]);
    }
    namespace k=frans::kern;
    auto snel=f.bol ? k::mantelpaar(x,p,n,double(a.straal),double(b.straal),true)
                    : k::kruispaar(x,p,n,m,double(a.straal),double(b.straal),true);
    auto exact=[&] { return vergelijk(absq(f.d),f.R+f.r); };
    if (snel.teken==2 || (f.bol && a.plaats) || a.straal<0 || b.straal<0) {
        WK_TEL(paar,geheel);
        return exact();
    }
    WK_EXACT(snel.teken,exact());
    if (snel.geheel) WK_TEL(paar,geheeldouble); else WK_TEL(paar,semi);
    return snel.teken;
}
}
