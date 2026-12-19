// Een symmetrische kubische Bézier met één lus. Voor een staande
// rotatiefrees is op iedere hoogte precies de parallelverzameling van
// het pad nodig. Beperk iedere normaal eerst tot de eerste plaats waar
// een andere padstand even dichtbij komt. Dit trimt ook de vouwen van
// de binnenste parallelkromme op de afronding.
#include "veeglichaam.h"
#include <algorithm>
#include <cmath>
#include "wis.h"

namespace wkern::lichaam {
namespace {
constexpr V3 Z{0,0,1};

template<class F> double wortel(double a,double b,F f) {
    double l=f(a),h=f(b);
    if (l==0) return a;
    if (h==0) return b;
    if (!(l*h<0)) weiger("contact op het luspad ligt buiten het zoekinterval");
    for (int i=0;i<52;++i) {
        double m=(a+b)/2;
        if ((f(m)<0)==(l<0)) a=m; else b=m;
    }
    return (a+b)/2;
}

// Lokale coördinaten met de symmetrieas langs y. Voor -1 <= t <= 1:
//    C(t) = (B t³ - A t, H (1 - t²)).
struct Lusboog {
    V3 o,x,y;
    double A,B,H;
    V3 pad(double t) const {return o+t*(B*t*t-A)*x+H*(1-t*t)*y;}
    V3 af(double t) const {return (3*B*t*t-A)*x-2*H*t*y;}
    V3 normaal(double t) const {return eenheid(kruis(Z,af(t)));}
    V3 op(double t,double r) const {return pad(t)+r*normaal(t);}
    V3 raak(double t,double r) const {
        double d=norm(af(t));
        return (1-r*2*H*(A+3*B*t*t)/(d*d*d))*af(t);
    }
    double kruising() const {return std::sqrt(A/B);}
    double ascontact(double t) const {return (A-B*t*t)*norm(af(t))/(2*H);}

    // De getekende afstand langs N(t) tot het middelpunt van een cirkel
    // door C(t) en C(v), rakend in t. Deel teller en noemer door (v-t)²,
    // zodat de formule ook de kromtestraal geeft als v naar t gaat.
    double contact(double t,double v) const {
        double q=B*(t*t+t*v+v*v)-A,d=A+B*t*t+2*B*t*v;
        return norm(af(t))*(q*q+H*H*(t+v)*(t+v))/(2*H*d);
    }
    // Extremen naar v zijn de plaatsen van dubbelcontact. De teller
    // van de afgeleide is een positief veelvoud van (v+t) maal deze kubiek.
    double dubbel(double t,double v) const {
        return 3*B*B*B*t*v*(t*t+t*v+v*v)+2*A*B*B*(t*t+v*v)
            +B*(H*H-A*B)*t*v+A*(H*H-2*A*B);
    }
    // Voor AB < H² < 2AB is er precies één niet-negatieve oplossing
    // tot aan de drievoudige aansluiting dubbel(t,0)=0.
    double grens() const {return std::sqrt((2*A*B-H*H)/(2*B*B));}
    double ander(double t) const {
        return wortel(0,1,[&](double v){return dubbel(t,v);});
    }
    // Controleer ook de overige stationaire punten en de eindstanden.
    // Bij straal r op de gekozen normaal mag geen padpunt dichterbij liggen.
    void controle(double t,double r) const {
        auto check=[&](double v){
            if (norm(op(t,r)-pad(v))<std::abs(r)-1e-9) weiger("extra contact op het luspad");
        };
        check(-t);
        std::vector<double> k{-1,1};
        double a=9*B*B*B*t,b=6*B*B*B*t*t+4*A*B*B,c=B*t*(3*B*B*t*t+H*H-A*B);
        double d=b*b-4*a*c;
        if (d>=0 && a!=0) for (double z:{-1.,1.}) {
            double q=(-b+z*std::sqrt(d))/(2*a);
            if (std::abs(q)<1) k.push_back(q);
        }
        std::stable_sort(k.begin(),k.end());
        auto f=[&](double v){return dubbel(t,v);};
        for (size_t j=0;j<k.size();++j) {
            check(k[j]);
            if (j>0 && f(k[j-1])*f(k[j])<0) check(wortel(k[j-1],k[j],f));
        }
    }

    // De buitenste takken wisselen op de as en bij het snijden van
    // de linker en rechter parallel van de twee kruisende takken.
    V3 wissel(double r) const {
        double a=kruising(),u=a,v=-a;
        for (int i=0;i<24;++i) {
            V3 fout=op(v,-r)-op(u,r),p=raak(u,r),q=raak(v,-r);
            double det=kruis(p,q)[2];
            if (std::abs(det)<1e-10) weiger("rakende takken van de buitencontour");
            u+=kruis(fout,q)[2]/det;
            v+=kruis(fout,p)[2]/det;
            if (norm(fout)<1e-12) break;
        }
        double t=wortel(a,1,[&](double m){return ascontact(m)+r;});
        if (!(u>a && u<t && t<1 && v<0 && v>-a && norm(op(v,-r)-op(u,r))<1e-10))
            weiger("onzekere kruising van buitencontouren");
        return {t,u,v};
    }
};

Lusboog leeslus(const Json& j) {
    if (j.size()!=4) weiger("luspad vraagt vier stuurpunten");
    V3 p=j[0].v3(),q=j[1].v3(),r=j[2].v3(),s=j[3].v3();
    V3 o=.5*(p+s),x=eenheid(s-p),y=kruis(Z,x);
    double b=dot(s-p+3*(q-r),x)/8,a=b-.5*norm(s-p),h=.75*dot(q-o,y);
    if (!(norm(.5*(q+r)-o-(4*h/3)*y)<1e-10 && std::abs(dot(q-r,y))<1e-10 &&
        std::abs(q[2]-r[2])<1e-10 && std::abs(x[2])<1e-12 && a>0 && b>a && h>0 &&
        h*h>a*b && h*h<2*a*b))
        weiger("luspad vraagt een spiegelende kubiek met twee afzonderlijke krommingsmaxima");
    return {o,x,y,a,b,h};
}

struct Freeslus {
    Lusboog l;
    double R,r,z;
    // De actieradius op de afronding is R-r+r sin(alfa).
    double hoek(double straal) const {
        return wis::asin(std::clamp((straal-(R-r))/r,0.,1.));
    }
    V3 punt(double t,double a) const {
        return l.op(t,R-r+r*wis::sin(a))+(z-r*wis::cos(a))*Z;
    }
    Lus eiland(Schil& s) const {
        const double g=l.grens();
        const double keer=wortel(0,g,[&](double t){return l.dubbel(t,t);});
        if (!(l.contact(keer,keer)>R-r && l.ascontact(g)>R-r && l.ascontact(g)<R))
            weiger("binnenste vouw buiten het bereik van de afronding");
        double eind=wortel(g,l.kruising(),[&](double t){return l.ascontact(t)-(R-r);});
        for (int i=0;i<=256;++i) {
            double t=g+(eind-g)*i/256.;
            if (l.ascontact(t)>=R) weiger("eiland loopt door in de cilindermantel");
            l.controle(t,l.ascontact(t));
            t=keer*i/256.;
            l.controle(t,l.contact(t,l.ander(t)));
        }
        auto frees=*this;
        Lus gat;
        for (double zin:{1.,-1.}) {
            Lus helft;
            for (int k=0;k<3;++k) {
                // Twee takken sluiten op dezelfde boog aan, van het
                // drievoudige punt naar het keerpunt. De derde tak eindigt
                // op de as en sluit daar aan op de gespiegelde helft.
                auto f=[=](double u,double v) {
                    double t,a;
                    if (k==2) {
                        t=g+(eind-g)*u;
                        a=frees.hoek(frees.l.ascontact(t));
                    } else {
                        double x=keer*(k==0?u:1-u),y=frees.l.ander(x);
                        a=frees.hoek(frees.l.contact(x,y));
                        t=k==0?x:y;
                    }
                    return frees.punt(zin*t,a*v);
                };
                s.stuk(f,{},zin<0);
                helft.push_back([=](double u){return f(u,0);});
            }
            if (zin>0) helft=om(helft);
            gat.insert(gat.end(),helft.begin(),helft.end());
        }
        return gat;
    }
};

} // namespace

void luspad(Schil& s,const Json& o) {
    auto w=o.veld("werkstuk");
    auto& j=*o.veld("gereedschap");
    auto& m=*o.veld("beweging");
    if (!w || !is_soort(*w,"doos") || w->size()!=3 || !is_soort(j,"cilinder_met_voetronding")
        || !is_soort(m,"bezier_raaklijn")) weiger("zelfkruising vraagt een afgeronde cilinder en een doos");
    auto b=lees_doos(*w);
    auto l=leeslus(m[1]);
    V3 p=j[1].v3(),q=j[2].v3();
    double R=j[3].num(),r=j[4].num(),z=p[2]+r;
    if (!(R>r && r>0 && z<0 && q[2]>0 && p[0]==0 && p[1]==0 && q[0]==0 && q[1]==0 &&
          l.o[2]==b.hi[2] && p[2]+b.hi[2]>b.lo[2]))
        weiger("luspad vraagt een rechtopstaande afgeronde frees boven de bodem");
    for (int i=0;i<=256;++i) {
        double t=2*i/256.-1;
        V3 a=l.pad(t);
        for (int k:{0,1}) if (a[k]-R<=b.lo[k] || a[k]+R>=b.hi[k])
            weiger("luspad raakt de zijrand");
    }
    for (int i=0;i<=32;++i) {
        double d=R-r+r*i/32.;
        V3 c=l.wissel(d);
        for (int k=0;k<=64;++k) {
            double u=k/64.;
            l.controle(c[0]+u*(1-c[0]),-d);
            l.controle(c[1]+u*(1-c[1]),d);
            l.controle(c[2]*(1-u),-d);
        }
    }
    auto eiland=Freeslus{l,R,r,z}.eiland(s);
    auto cache=std::make_shared<std::map<double,V3>>();
    Lus top,bodem;
    for (double zin:{1.,-1.}) {
        Lus kap,vlak;
        for (int k=0;k<4;++k) {
            auto rand=[=](double u,double d) {
                auto i=cache->try_emplace(d,V3{});
                if (i.second) i.first->second=l.wissel(d);
                auto c=i.first->second;
                if (k==0) return l.op(zin*(c[0]+u*(1-c[0])),-d);
                if (k==1) return l.pad(zin)+d*(zin*wis::sin(PI*u)*eenheid(l.af(zin))-wis::cos(PI*u)*l.normaal(zin));
                if (k==2) return l.op(zin*(1-u*(1-c[1])),d);
                return l.op(zin*c[2]*(1-u),-d);
            };
            auto rond=[=](double u,double v) {
                double a=PI*v/2;
                return rand(u,R-r+r*wis::sin(a))+(z-r*wis::cos(a))*Z;
            };
            auto recht=[=](double u,double v){return rand(u,R)+(1-v)*z*Z;};
            s.stuk(rond,k==1?torus(l.pad(zin)+z*Z,Z,R-r,r):Drager{},zin>0);
            s.stuk(recht,k==1?cilinder(l.pad(zin),Z,R):Drager{},zin>0);
            kap.push_back([=](double u){return recht(u,1);});
            vlak.push_back([=](double u){return rond(u,0);});
        }
        if (zin<0) {kap=om(kap);vlak=om(vlak);}
        top.insert(top.end(),kap.begin(),kap.end());
        bodem.insert(bodem.end(),vlak.begin(),vlak.end());
    }
    s.vlak(bodem,{eiland});
    auto h=b.hoeken();
    for (int k=0;k<3;++k) for (int i=0;i<2;++i) {
        int a=i<<k,u=1<<((k+1)%3),v=1<<((k+2)%3);
        if (!i) std::swap(u,v);
        auto lus=poly({h[a],h[a|u],h[a|u|v],h[a|v]});
        if (k==2 && i) s.vlak(lus,{om(top)}); else s.vlak(lus);
    }
}
} // namespace wkern::lichaam
