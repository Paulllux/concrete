// Maten van een pijpbocht en een schuine ringsnede met schijfrekenkunde.
#include "ringmaat.h"

namespace wkern::meting {
using namespace vrij::rand;

// Snijd op y=r sin(t). De twee rechthoeken van de rechte benen hebben
// een vierkant gemeen als s=r cos(t)>R. In het eerste kwadrant ligt
// de ringsector [a,b]. Integreer op 0<=t<=pi/2 en spiegel in y=0.
Som pijpbocht(Punt maten,S schaal,bool fijn) {
    auto R=getal(maten[0])/schaal,r=getal(maten[1])/schaal,L=getal(maten[2])/schaal;
    V knip{R/r,wortel((r-R)*(r+R))/r,0};
    auto deel=[&](V begin,V eind,bool overlap) {
        return boog(begin,eind,[&](V t,V dt) {
            S s=r*t[0],y=r*t[1],b=R+s;
            S a=overlap?S{}:R-s,q=overlap?s-R:S{};
            S a2=a*a,b2=b*b,q2=q*q;
            S v=4*L*s-q2+pi()*(b2-a2)/4;
            S m=2*L*s*(R-L/2)+q2*q/2+(b2*b-a2*a)/3;
            S xx=2*L*s*(R*R+(s*s+L*L)/3)-q2*q2/3+pi()*(b2*b2-a2*a2)/16;
            S xz=-2*L*L*s*R-q2*q2/4+(b2*b2-a2*a2)/8;
            // Op de mantel is de oppervlaktemaat r dt maal de lengte
            // van de zichtbare zijden en cirkelbogen in de doorsnede.
            Som z;
            z.a=r*(4*L-2*q+pi()*(a+b)/2);
            z.v=3*s*v;
            z.m[0]=z.m[2]=4*s*m;
            z.q[0][0]=z.q[2][2]=5*s*xx;
            z.q[0][2]=z.q[2][0]=5*s*xz;
            z.q[1][1]=5*s*y*y*v;
            return z*(2*(t[0]*dt[1]-t[1]*dt[0]));
        },fijn);
    };
    auto z=deel(as(0),knip,true)+deel(knip,as(1),false);
    z.a=z.a+2*pi()*r*r;
    return z;
}

// Voor een centrale snede blijven alle even momenten door puntsymmetrie
// precies voor de helft behouden. De vlakke snede heeft in poolrichting
// phi stralen sqrt(delta+d²) ± d, met d²=q+R² sin²(alpha) sin²(phi).
Som schuine_ring(const vrij::Ringsnede& ring,S schaal,bool fijn) {
    auto R=ring.R/schaal,r=ring.r/schaal,s=ring.sinus,c=ring.cosinus;
    auto r2=r*r,R2=R*R,delta=(R-r)*(R+r),q=(r-R*s)*(r+R*s);
    if (q.teken()!=1) throw NietOndersteund("onbesliste torusdoorsnede");
    auto z=boog(as(0),as(1),[&](V t,V dt) {
        auto u=t[0],v=t[1];
        auto d2=q+kw(R*s*v);
        Som deel;
        deel.a=8*wortel(d2)*wortel(delta+d2);
        // Bij vaste azimut is de doorsnede in (rho-R,z) een afgeknotte
        // schijf, met normaal n en afstand a van het midden. Het halve
        // koord b volgt zonder aftrekking uit de positieve speling q.
        auto l=wortel(c*c+kw(s*u)),nx=-s*u/l,nz=c/l,a=-R*nx;
        auto b=wortel(q+delta*kw(s*v))/l;
        auto b3=b*b*b,ab=a*b;
        // Alleen afwijkingen van een halve schijf blijven in het eerste
        // moment. De termen met asin(a/r) hebben voor x samen de factor
        // (R²+r²/4)r² cos(phi). Partiële integratie verwijdert asin.
        auto i1=-2*b3/3,nn=ab*(2*a*a-r2)/4,tt=(r2*ab-nn)/3;
        auto hoek=kw(v)*R*s*c*c/(l*l*l*b);
        auto x=u*(R2*ab+2*R*nx*i1+nn*nx*nx+tt*nz*nz)+(R2+r2/4)*r2*hoek;
        auto hoogte=R*nz*i1+nx*nz*(nn-tt);
        deel.m[0]=16*x;
        deel.m[2]=16*hoogte;
        return deel*(u*dt[1]-v*dt[0]);
    },fijn);
    auto volume=pi()*pi()*R*r2;
    z.a=z.a+2*pi()*pi()*R*r;
    z.v=3*volume;
    z.q[0][0]=z.q[1][1]=5*volume*(R2+3*r2/4)/2;
    z.q[2][2]=5*volume*r2/4;
    return z;
}
}
