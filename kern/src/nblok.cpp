// Offset van een blok (afgeronde ribben en hoeken) als NURBS-schil, eventueel met een boring.
#include "nurbs.h"

namespace wkern::nurbs {
namespace {
// Het normaalveld op een ribbe doorloopt een kwartcirkel tussen de
// twee vlaknormalen. Op het hoekpunt bestrijkt het een boloctant.
Kromme kwart(P c,P u,P v) {
    return bezier({c+u,c+u+v,c+v},{1,std::sqrt(.5),1});
}
Lap octant(P c,P u,P v,P z) {
    auto k=kwart(c,u,v);
    Lap l{2,2,k.k,k.k,{},{}};
    for (std::size_t i=0;i<k.p.size();++i) {
        P p=k.p[i];
        double w=k.w[i];
        l.p.push_back({p,p+z,c+z});
        l.w.push_back({w,w*std::sqrt(.5),w});
    }
    return l;
}

// De vlakke einden houden een binnenlus, ook als de cilindrische
// binnenwand verdwijnt. Kap de cirkelboog dan op de as af, voor de
// terugkerende tak van de torus. De raaklijnen in de twee uiteinden
// bepalen de middenpool, de halve openingshoek bepaalt het gewicht.
void binnenwand(Lichaam& g,P a,P b,P as,double r,double d,std::vector<Lus>& onder,
                std::vector<Lus>& boven) {
    if (r==0) return;
    eis(r<std::min({as.x-a.x,b.x-as.x,as.y-a.y,b.y-as.y}),"boring raakt de zijwand na offset");
    auto wentel=[&](const Kromme& k,bool om) {
        auto l=draai(k,0,2*pi);
        for (auto& rij:l.p) for (P& p:rij) p=p+P{as.x,as.y,0};
        g.voeg(l,om);
        return l;
    };
    if (r>d) {
        auto l=wentel(lijn({r-d,0,a.z},{r-d,0,b.z}),true);
        if (d==0) {
            onder.push_back({rand(l,0)});
            boven.push_back({rand(l,2)});
        }
    }
    if (d==0) return;
    const double q=d>r?std::sqrt((d-r)*(d+r)):0;
    const double x=std::max(r-d,0.),m=d>r?r*(q/(d+q)):x;
    auto randboog=[&](double z,double teken) {
        auto k=bezier({{r,0,z+teken*d},{m,0,z+teken*d},{x,0,z+teken*q}},
                      {1,std::sqrt((1+q/d)/2),1});
        return rand(wentel(k,teken<0),0);
    };
    onder.push_back({randboog(a.z,-1)});
    boven.push_back({keer(randboog(b.z,1))});
}
}

void offset_blok(Lichaam& g,P laag,P hoog,double afstand,P boring,double straal) {
    eis(straal>=0,"negatieve boorstraal");
    // Bij krimp snijden de verplaatste vlakken elkaar weer haaks.
    // Voor de doorboring vergroot dan alleen de straal.
    const double krimp=std::max(0.,-afstand),d=std::max(0.,afstand);
    const P in{krimp,krimp,krimp},a=laag+in,b=hoog-in;
    eis(a.x<b.x && a.y<b.y && a.z<b.z,"geen positief blok na offset");
    std::vector<Lus> onder,boven;
    binnenwand(g,a,b,boring,straal>0?straal+krimp:0,d,onder,boven);

    const P p[]={a,{b.x,a.y,a.z},{b.x,b.y,a.z},{a.x,b.y,a.z},a};
    const P n[]={{0,-d,0},{d,0,0},{0,d,0},{-d,0,0}};
    const P h{0,0,b.z-a.z},z{0,0,d};
    Lus vloer,dak;
    for (int i=0;i<4;++i) {
        const P u=n[(i+3)%4],v=n[i],s=p[i],t=p[i+1];
        const P l=s+v,r=t+v;
        g.vlak({lijn(l,r),lijn(r,r+h),lijn(r+h,l+h),lijn(l+h,l)});
        vloer.push_back(lijn(s-z,t-z));
        dak.push_back(lijn(s+h+z,t+h+z));
        if (d==0) continue;
        g.voeg(regel(kwart(s,u,v),kwart(s+h,u,v)));
        g.voeg(regel(kwart(s,v,z*-1),kwart(t,v,z*-1)));
        g.voeg(regel(kwart(s+h,v,z),kwart(t+h,v,z)),true);
        g.voeg(octant(s,u,v,z*-1),true);
        g.voeg(octant(s+h,u,v,z));
    }
    g.vlak(keer(vloer),onder);
    g.vlak(dak,boven);
}
}
