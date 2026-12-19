// Een lap als drager voorbij zijn parametergebied: voortzetting van het eerste of laatste vak.
#include "nurbs.h"
#include <algorithm>

namespace wkern::nurbs {
namespace {
// De basis van het eerste of laatste vak, ook iets buiten [0, 1]: het voortgezette veelterm- of
// rationale stuk (bij een kegelsnede dezelfde kegelsnede).
struct Rand {
    int eerste;
    double b[16]{1},d[16]{};
    Rand(double t,int g,const Rij& k) {
        eis(g<16,"graad te hoog");
        const double c=std::clamp(t,0.,1.);
        const int s=int(std::upper_bound(k.begin(),k.end()-g-1,c)-k.begin())-1;
        eerste=s-g;
        for (int h=1;h<=g;++h) {
            double over=0,vorig=0;
            for (int j=0;j<h;++j) {
                const double a=k[s+j+1-h],z=k[s+j+1];
                const double q=b[j]/(z-a);
                b[j]=over+(z-t)*q;
                over=(t-a)*q;
                if (h==g) d[j]=g*(vorig-q);
                vorig=q;
            }
            b[h]=over;
            if (h==g) d[h]=g*vorig;
        }
    }
};
}

// De lap als drager voorbij zijn parametergebied: het eerste of laatste vak in elke richting
// voortgezet (de veelterm of het rationale stuk van dat vak; binnen [0, 1] gelijk aan de lap).
Jet voortgezette_lap(const Lap& l,double u,double v) {
    Rand a(u,l.gu,l.ku),b(v,l.gv,l.kv);
    P s,su,sv;
    double h=0,hu=0,hv=0;
    for (int i=0;i<=l.gu;++i) {
        P r,rv;
        double z=0,zv=0;
        for (int j=0;j<=l.gv;++j) {
            const P q=l.p[a.eerste+i][b.eerste+j];
            const double k=l.w[a.eerste+i][b.eerste+j];
            const double t=k*b.b[j],tv=k*b.d[j];
            z+=t; zv+=tv;
            r=r+q*t; rv=rv+q*tv;
        }
        h+=z*a.b[i]; hu+=z*a.d[i]; hv+=zv*a.b[i];
        s=s+r*a.b[i]; su=su+r*a.d[i]; sv=sv+rv*a.b[i];
    }
    eis(h>0,"lap buiten zijn gebied ontaard");
    s=s/h;
    return {s,(su-s*hu)/h,(sv-s*hv)/h};
}
// Een lap iets buiten zijn parametergebied: een trimrand die tussen zijn monsters net buiten de
// lap van een bijgesneden drager loopt. Alleen voor kleine overschrijdingen.
Jet buiten_lap(const Lap& l,double u,double v) {
    eis(u>=-1e-3 && u<=1+1e-3 && v>=-1e-3 && v<=1+1e-3,"ver buiten het parametergebied");
    return voortgezette_lap(l,u,v);
}
}
