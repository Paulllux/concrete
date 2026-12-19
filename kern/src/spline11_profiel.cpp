// Profielen met kwartische hoekvervanging (G2): hoekrand, goot en veeg langs y.
#include "instructie.h"
#include "spline11.h"
#include "wis.h"

namespace wkern::spline11 {
namespace {

// Kwartische hoekvervanging, het profiel loopt rechtsom in xz (normaal +y).
Resultaat hoekrand(const Recept& r,const std::vector<V>& p) {
    const auto& blok=r.at("blok");
    eis(r.size()==2 && blok.size()==3 && p.size()==5,"G2-rand verwacht blok en kwartiek");
    const double x=blok[0],y=blok[1],z=blok[2];
    eis(y>0 && 0<p[0].x && p[0].x<p[1].x && p[1].x<x &&
        0<p[4].z && p[4].z<p[3].z && p[3].z<z &&
        p[0].z==z && p[1].z==z && p[2].z==z && p[2].x==x && p[3].x==x && p[4].x==x,
        "geen monotone kwartiek met kromming nul aan beide einden");
    // De drie collineaire punten per einde verzekeren G2. x neemt toe,
    // z neemt af en de rest van de doorsnede blijft buiten de hoek.
    double vlak=p[0].x*z+integraal([&](double t) {
        return bezier(p,t).z*afgeleide(p,t).x;
    });
    double omtrek=x+z+p[0].x+p[4].z+integraal([&](double t) { return norm(afgeleide(p,t)); });
    Resultaat uit;
    uit.inhoud=vlak*y;
    uit.oppervlakte=2*vlak+y*omtrek;
    uit.vlak=6;
    uit.overig=1;
    Ring voor,achter;
    for (double v:{0.,y}) {
        Ring& rij=v==0 ? voor : achter;
        rij={punt(uit.net,{0,v,0}),punt(uit.net,{0,v,z})};
        for (int i=0;i<=256;++i) {
            V q=bezier(p,i/256.);
            rij.push_back(punt(uit.net,{q.x,v,q.z}));
        }
        rij.push_back(punt(uit.net,{x,v,0}));
        waaier(uit.net,rij,rij.front(),v==0);
    }
    verbind(uit.net,voor,achter);
    return uit;
}

Resultaat goot(const Recept& r,const std::vector<V>& p) {
    const auto& ys=r.at("y");
    const auto& d=r.at("naar_binnen");
    eis(r.size()==3 && p.size()==3 && ys.size()==2 && d.size()==1,"onvolledig gootprofiel");
    const double b=p[2].x,a=p[2].z,h=ys[1]-ys[0],s=d[0];
    eis(b>0 && a>0 && h>0 && s>0 && p[0].x==-b && p[0].z==a && p[1].x==0 && p[1].z==-a,
        "geen symmetrische parabolische goot");
    const double m=2*a/b;
    // Bij elke normale afstand u tot s is dx_u/dx = 1-u*kappa
    // positief. Op vaste x_u stijgt z_u strikt met u. De uiteinden
    // schuiven naar binnen zodat de domeinen in x_u genest blijven.
    eis(s*m<0.999999*b,"verdikking kan een keerpunt krijgen");
    double lengte=b*(wis::hypot(1.,m)+wis::asinh(m)/m);
    double hoek=2*wis::atan(m),vlak=s*(lengte-s*hoek/2);
    Resultaat uit;
    uit.inhoud=h*vlak;
    uit.oppervlakte=2*vlak+h*(2*lengte-s*hoek+2*s);
    uit.vlak=4;
    uit.overig=2;
    Ring kap[2];
    for (int k=0;k<2;++k) {
        Ring laag,hoog;
        for (int i=0;i<=512;++i) {
            V q=bezier(p,i/512.),v=afgeleide(p,i/512.);
            q.y=ys[k];
            laag.push_back(punt(uit.net,q));
            hoog.push_back(punt(uit.net,q+V{-v.z,0,v.x}*(s/norm(v))));
            if (i) {
                if (k) vierhoek(uit.net,laag[i],laag[i-1],hoog[i-1],hoog[i]);
                else vierhoek(uit.net,laag[i-1],laag[i],hoog[i],hoog[i-1]);
            }
        }
        kap[k]=std::move(laag);
        kap[k].insert(kap[k].end(),hoog.rbegin(),hoog.rend());
    }
    verbind(uit.net,kap[1],kap[0]);
    return uit;
}
}

Resultaat langs_y(const Recept& r,bool g2) {
    const auto& xy=r.at("bezier_xz");
    eis(xy.size()==(g2?10u:6u),"onverwachte graad in xz-profiel");
    std::vector<V> p;
    for (std::size_t i=0;i<xy.size();i+=2) p.push_back({xy[i],0,xy[i+1]});
    return g2?hoekrand(r,p):goot(r,p);
}

} // namespace wkern::spline11
