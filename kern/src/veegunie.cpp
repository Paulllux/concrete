// Unie van een schroefveeg (schijf in een meridiaanvlak) met een cilinder.
// Zoek vrije snijlussen op het parameterdomein van de veeg. Geef beide
// oppervlakken dezelfde snijribben. De omtrekken van de stroken daarbuiten
// sluiten aan op de ongesneden delen van beide mantels.
#include "veeglichaam.h"
#include <algorithm>
#include <cmath>
#include "wis.h"

namespace wkern::lichaam {
namespace {

struct Schroefvlak {
    V3 o,x,y,z;
    double R,r,h,t0,t1;

    V3 straal(double t) const {return wis::cos(t)*x+wis::sin(t)*y;}
    V3 punt(double t,double u) const {
        return o+(R+r*wis::cos(u))*straal(t)+(h*t+r*wis::sin(u))*z;
    }
    V3 dt(double t,double u) const {return (R+r*wis::cos(u))*kruis(z,straal(t))+h*z;}
    V3 du(double t,double u) const {return -r*wis::sin(u)*straal(t)+r*wis::cos(u)*z;}
};

struct Staaf {
    V3 a,d,e,f;
    double L,b;
    V3 punt(double th,double l) const {return a+l*d+b*(wis::cos(th)*e+wis::sin(th)*f);}
    V3 radiaal(V3 p) const {return p-a-dot(p-a,d)*d;}
    double hoek(V3 p) const {return wis::atan2(dot(p-a,f),dot(p-a,e));}
    double peil(V3 p) const {return dot(p-a,d);}
};

struct Snede {
    Schroefvlak v;
    Staaf c;
    double t,u,w; // zoekvenster [t-w,t+w] x [u-pi,u+pi]
    double hoek=0,lo=0,hi=0;

    // Beperk het beeld van een parameterrechthoek tot een bol met straal E.
    // Op de mogelijke nulpunten moet de radiale afgeleide van de gekwadrateerde
    // afstand tot de as strikt positief zijn. Daarmee ligt op iedere straal
    // vanuit het centrum van het venster precies één snijpunt.
    void toets(double x,double y,double dx,double dy,int diepte=0) const {
        V3 p=v.punt(x,y),q=c.radiaal(p);
        double dt=wis::hypot(v.R+v.r,v.h)*dx,du=v.r*dy,E=dt+du+1e-10;
        if (norm(q)>c.b+E) return;
        double l=c.peil(p);
        if (w>0 && std::abs(x-t)+dx<w-1e-12 && std::abs(y-u)+dy<PI-1e-12 && l>E && l+E<c.L) {
            if (norm(q)+E<c.b) return;
            V3 m=(x-t)*v.dt(x,y)+(y-u)*v.du(x,y);
            double fout=E+std::abs(x-t)*(dt+du)+std::abs(y-u)*v.r*(dx+dy);
            if (dot(q,m)>E*norm(m)+c.b*fout+1e-9) return;
        }
        if (diepte>=30) weiger("snijlus niet vrij van de einden of niet stervormig in de schroefparameters");
        for (double z:{-1.,1.}) {
            if (dt>du) toets(x+z*dx/2,y,dx/2,dy,diepte+1);
            else toets(x,y+z*dy/2,dx,dy/2,diepte+1);
        }
    }

    // Van het midden naar een punt (a,b) op de genormaliseerde rechthoek.
    double snij(double a,double b) const {
        double links=0,rechts=1;
        for (int i=0;i<48;++i) {
            double k=(links+rechts)/2;
            V3 q=c.radiaal(v.punt(t+k*a*w,u+k*b*PI));
            if (dot(q,q)<c.b*c.b) links=k; else rechts=k;
        }
        return (links+rechts)/2;
    }
    V2 op_staaf(double a,double b) const {
        double k=snij(a,b);
        V3 p=v.punt(t+k*a*w,u+k*b*PI);
        if (std::abs(norm(c.radiaal(p))-c.b)>1e-10) weiger("onzekere snijlus op de staaf");
        return {hoek+std::remainder(c.hoek(p)-hoek,2*PI),c.peil(p)};
    }
};

// Alleen voorspellers van de vensters komen van een rooster. Verifieer
// vervolgens ook de ruimte ertussen over het hele parameterdomein.
std::vector<Snede> vensters(Schroefvlak v,Staaf c) {
    double duur=v.t1-v.t0;
    double resolutie=4*duur*wis::hypot(v.R+v.r,v.h)/std::min(v.r,c.b);
    if (!(resolutie<20000)) weiger("te lange schroefbaan voor de snijding met een cilinder");
    int n=std::max(32,int(std::ceil(resolutie)));
    double dt=duur/n;
    auto afstand=[&](double t,double u){return norm(c.radiaal(v.punt(t,u)));};
    std::vector<Snede> uit;
    int start=-1;
    double tx=0,ux=0,best=c.b;
    for (int i=0;i<=n;++i) {
        double t=v.t0+dt*i;
        bool binnen=false;
        for (int j=0;j<64;++j) {
            double u=2*PI*j/64;
            double m=afstand(t,u);
            if (m<c.b) binnen=true;
            if (m<best) {best=m;tx=t;ux=u;}
        }
        if (binnen && start<0) start=i;
        if (binnen || start<0) continue;
        // Zoek lokaal het punt dat het diepst in de cilinder ligt.
        for (double z=1;z>1e-8;z*=.5) for (double a:{-z,0.,z}) for (double b:{-z,0.,z}) {
            double t1=tx+a*dt,u1=ux+b*PI/32,m=afstand(t1,u1);
            if (m<best) {best=m;tx=t1;ux=u1;}
        }
        double w=1.5*std::max(tx-v.t0-(start-1)*dt,t-tx);
        uit.push_back({v,c,tx,ux,w});
        start=-1;best=c.b;
    }
    if (uit.empty() || start>=0) weiger("geen afzonderlijke snijlussen tussen schroef en cilinder");
    double begin=v.t0;
    auto toets_vrij=[&](double einde) {
        if (einde<=begin) weiger("overlappende vensters op de schroefmantel");
        Snede{v,c,0,0,0}.toets((begin+einde)/2,PI,(einde-begin)/2,PI);
    };
    double as=0;
    for (auto& g:uit) {
        toets_vrij(g.t-g.w);
        g.toets(g.t,g.u,g.w,PI);
        begin=g.t+g.w;
        // Kies één axiale naad voor alle stroken van de staaf.
        if (&g==&uit.front()) as=c.hoek(v.punt(g.t,g.u));
        g.hoek=as+PI*std::round((c.hoek(v.punt(g.t,g.u))-as)/PI);
        g.lo=c.L;g.hi=0;
        for (int j=0;j<96;++j) {
            double a=wis::cos(2*PI*j/96),b=wis::sin(2*PI*j/96);
            double m=std::max(std::abs(a),std::abs(b));
            auto p=g.op_staaf(a/m,b/m);
            g.lo=std::min(g.lo,p[1]);g.hi=std::max(g.hi,p[1]);
        }
        double marge=(g.hi-g.lo)/2;
        g.lo=std::max(0.,g.lo-marge);g.hi=std::min(c.L,g.hi+marge);
    }
    toets_vrij(v.t1);
    return uit;
}

// Een meridiaannaad per halve omtrek. Op de veeg loopt de parameter
// rond het gat tegen de klok in, op de cilindermantel met de klok mee.
void snijstroken(Schil& s,Snede g) {
    auto c=g.c;
    double z=(g.hi+g.lo)/2,h=(g.hi-g.lo)/2;
    double zin=g.op_staaf(1,0)[0]>g.op_staaf(-1,0)[0]?1.:-1.;
    auto drager=cilinder(c.a,c.d,c.b);
    constexpr V2 rand[]={{-1,-1},{1,-1},{1,0},{1,1},{-1,1},{-1,0},{-1,-1}};
    for (int i=0;i<6;++i) {
        V2 p=rand[i],q=rand[i+1];
        // Bij de vlakpassing en de meting komen veel punten op dezelfde
        // parameterstraal terug. Zoek de straal van de snede maar één keer.
        auto cache=std::make_shared<std::map<double,double>>();
        auto binnen=[=](double u) {
            double x=p[0]+u*(q[0]-p[0]),y=p[1]+u*(q[1]-p[1]);
            auto it=cache->try_emplace(u,0.);
            if (it.second) it.first->second=g.snij(x,y);
            return V3{x,y,it.first->second};
        };
        s.stuk([=](double u,double v) {
            auto a=binnen(u);
            double k=(1-v)*a[2]+v;
            return g.v.punt(g.t+k*a[0]*g.w,g.u+k*a[1]*PI);
        },{},true);
        // Verbind de snijboog met een zijde van de rechthoek op de
        // ontwikkelde cilinder. De Jacobiaan is lineair over de breedte.
        auto vlak=[=](double u,double v){
            auto a=binnen(u);
            V3 b=g.v.punt(g.t+a[2]*a[0]*g.w,g.u+a[2]*a[1]*PI);
            double th=std::remainder(c.hoek(b)-g.hoek,2*PI);
            return V3{g.hoek+(1-v)*th+v*zin*PI/2*a[0],(1-v)*c.peil(b)+v*(z-zin*h*a[1]),0};
        };
        for (int k=0;k<=128;++k) {
            double u=k/128.;
            auto a=vlak(u,0),b=vlak(u,1);
            if (!(std::abs(a[0]-g.hoek)<PI/2 && std::abs(a[1]-z)<h))
                weiger("snijlus buiten het cilindervenster");
            for (double v:{0.,1.}) {
                V3 du=vlak(u+1e-5,v)-vlak(u-1e-5,v);
                if (kruis(du,b-a)[2]<=1e-12) weiger("gevouwen aansluitstrook op de cilinder");
            }
        }
        s.stuk([=](double u,double v){
            auto a=vlak(u,v);
            return c.punt(a[0],a[1]);
        },drager);
    }
    for (double i:{-1.,0.}) s.stuk([=](double u,double v){
        return c.punt(g.hoek+PI*(.5+u),z+h*(i+v));
    },drager);
}

void huid(Schil& s,Schroefvlak v,Staaf c,std::vector<Snede> venster) {
    auto kap=[&](Kromme f,bool omkeren){
        Lus l{[=](double t){return f(PI*(t-1));},[=](double t){return f(PI*t);}};
        s.vlak(omkeren?om(l):l);
    };
    double begin=v.t0,naad=venster.front().u;
    kap([=](double u){return v.punt(begin,naad+u);},false);
    auto band=[&](double eind,double fase){
        double draai=std::remainder(fase-naad,2*PI);
        for (double i:{-1.,0.}) s.stuk([=](double x,double y){
            return v.punt(begin+(eind-begin)*x,naad+draai*x+PI*(i+y));
        });
    };
    for (auto& g:venster) {
        band(g.t-g.w,g.u);
        snijstroken(s,g);
        begin=g.t+g.w;naad=g.u;
    }
    band(v.t1,naad);
    kap([=](double u){return v.punt(v.t1,naad+u);},true);

    std::stable_sort(venster.begin(),venster.end(),[](auto& a,auto& b){return a.lo<b.lo;});
    double th=venster.front().hoek-PI/2;
    double l=0;
    auto vrij=[&](double hi) {
        if (hi==l) return;
        if (hi<l) weiger("overlappende vensters op de cilindermantel");
        for (double i:{0.,1.}) s.stuk([=](double u,double w){
            return c.punt(th+PI*(i+u),l+(hi-l)*w);
        },cilinder(c.a,c.d,c.b));
    };
    for (auto& g:venster) {vrij(g.lo);l=g.hi;}
    vrij(c.L);
    kap([=](double u){return c.punt(th+u,0);},true);
    kap([=](double u){return c.punt(th+u,c.L);},false);
}
} // namespace

void verenig(Schil& s,const Json& o) {
    const auto& g=*o.veld("gereedschap");
    auto w=o.veld("werkstuk");
    auto m=lees_beweging(*o.veld("beweging"));
    if (!(w && is_soort(*w,"cilinder_as") && is_soort(g,"schijf") &&
          m.soort==Beweging::schroef && !m.groei && !m.uitloop))
        weiger("unie vraagt een schroefveeg van een schijf en een cilinder");
    Staaf c{(*w)[1].v3(),eenheid((*w)[2].v3()),{},{},(*w)[3].num(),(*w)[4].num()};
    basis_loodrecht(c.d,c.e,c.f);
    V3 p=g[1].v3(),a=m.p+dot(p-m.p,m.as)*m.as,x=eenheid(p-a),y=kruis(m.as,x);
    Schroefvlak v{a,x,y,m.as,norm(p-a),g[3].num(),m.spoed/(2*PI),std::min(m.van,m.tot),std::max(m.van,m.tot)};
    if (!(norm(kruis(eenheid(g[2].v3()),y))<1e-10 && v.r>0 && v.R>v.r && c.L>0 && c.b>0 &&
          v.t1>v.t0 && std::abs(m.spoed)>2*v.r))
        weiger("schroefveeg vraagt een meridiaanschijf en vrije windingen");
    for (double t:{v.t0,v.t1}) {
        V3 midden=a+v.R*v.straal(t)+(v.h*t)*m.as;
        if (norm(c.radiaal(midden))<=c.b+v.r) weiger("cilinder kan de eindschijf van de schroefveeg raken");
    }
    // Als een schijf nergens door de andere mantel gaat, volstaat
    // één buitenpunt om volledige insluiting uit te sluiten.
    for (double l:{0.,c.L}) {
        bool buiten=false;
        for (int j=0;j<16;++j) {
            V3 q=c.punt(j*PI/8,l)-a;
            if (std::abs(norm(q-dot(q,m.as)*m.as)-v.R)>v.r) buiten=true;
        }
        if (!buiten) weiger("cilinderkap mogelijk ingesloten in de schroefveeg");
    }
    huid(s,v,c,vensters(v,c));
}
} // namespace wkern::lichaam
