// Een staande torus met as loodrecht op het raakvlak door de baanraaklijn
// en de verticaal. Neem het lokale stelsel (T,N,Z). Het torusprofiel heeft
// rho=R+r cos(a), y=r sin(a), rho²=x²+(z-h)². Bij rijden langs een vlakke
// baan met kromming k is de normaalcomponent van de snelheid evenredig met
//     x (rho-R+k R y).
// De doorsnede x=0 en het contact onder vaste hoek zijn beide nodig. Bij
// afnemende kromming begrenzen ze elkaar via dubbelcontact in twee standen.
// De andere begrenzingen komen van de begin- en eindstand en het blok.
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
    if (!(l*h<0)) weiger("dubbelcontact van de torus ligt buiten het zoekinterval");
    for (int i=0;i<50;++i) {
        double m=(a+b)/2;
        if ((f(m)<0)==(l<0)) a=m; else b=m;
    }
    return (a+b)/2;
}

struct Stand { double m,mp,q,k,y,rho,xc; };
struct Snede {
    double t,x,a;         // eerste stand
    double u,X,A;         // tweede stand
    double f;             // afwijking van de tweede torus
};
struct Wiel {
    V3 o,e,n;
    double L,M,R,r,h;
    V3 pad(double t) const {return o+L*t*e+L*M*t*t*(.5-t/3)*n;}
    Stand stand(double t) const {
        double m=M*t*(1-t),mp=M*(1-2*t),q=std::sqrt(1+m*m);
        double k=mp/(L*q*q*q),dk=(-2*M*q*q-3*m*mp*mp)/(L*L*q*q*q*q*q*q);
        double y=-r/std::sqrt(1+k*k*R*R),rho=R*(1-k*y);
        // Waar de afgeleide naar de baanstand zelf weer een nulpunt heeft.
        return {m,mp,q,k,y,rho,dk*R*R*y/(1+k*k*R*R)};
    }
    double breed(double rho) const {return std::sqrt(rho*rho-h*h);}
    double hoek(double t) const {auto s=stand(t);return wis::atan2(s.y,s.rho-R);}
    double rand(double a) const {return breed(R+r*wis::cos(a));}
    V3 punt(double t,double x,double a) const {
        auto s=stand(t);
        double y=r*wis::sin(a),rho=R+r*wis::cos(a);
        return pad(t)+((x-s.m*y)/s.q)*e+((s.m*x+y)/s.q)*n+(h-std::sqrt(rho*rho-x*x))*Z;
    }
    // Gegeven een karakteristiek punt in stand t, bepaal de ligging in de
    // stand t+d. Schrijf de impliciete torusvergelijking daar gedeeld door
    // d². Kleine verschillen al algebraïsch delen, ook wanneer d naar nul gaat.
    // S=sin(draaihoek)/d, C=(cos(draaihoek)-1)/d², D=(X-x)/d.
    Snede vergelijk(double t,double d,double x,bool midden=false,double a=0) const {
        auto [m,mp,q,k,y,rho,xc]=stand(t);
        double c=mp-M*d,b=mp/2-M*d/3,Q=std::sqrt(1+(m+d*c)*(m+d*c));
        double l=L*(q+d*b*m/q),B=L*b/q,S=c/(q*Q),cs=(1+m*(m+d*c))/(q*Q),C=-S*S/(1+cs);
        double W=-M/(q*Q)-mp*(2*m*c+d*c*c)/(q*q*Q*(q+Q))-k*L*m*b/q;
        bool vrij=a!=0;
        if (vrij) {y=r*wis::sin(a);rho=R+r*wis::cos(a);}
        else a=wis::atan2(y,rho-R);
        if (midden) x=d*(l-(y-d*d*B)*S/cs);
        double D=-l*cs+y*S-d*d*B*S+d*C*x,G=R/rho*(y*W-d*(l*C+B*S)+C*x);
        double X=x+d*D,Y=(y-d*d*B)*cs-(x-d*l)*d*S;
        double p2=rho*rho+d*D*(2*x+d*D);
        if (p2<=0) return {t,x,a,t+d,X,0,1e100};
        double p=std::sqrt(p2),E=D*(2*x+d*D)/(rho+p);
        double F;
        if (vrij) F=l*l-2*y*B+d*d*B*B-R/rho*D*D;
        else {
            // rho=R(1-ky), dus ook het overblijvende verschil heeft factor d.
            double v=b*m/q;
            F=d*(y*(k*L*L*(2*b*m+d*v*v)+2*L*M/(3*q))+d*B*B-G*(D-l*(1-k*y)));
        }
        F+=R/rho*E*E-2*x*G;
        return {t,x,a,t+d,X,wis::atan2(Y,p-R),F};
    }
    Snede midden(double t) const {
        auto s=stand(t);
        double stap=s.xc/(L*s.q);
        double d=wortel(stap/4,4*stap,[&](double v){return vergelijk(t,v,0,true).f;});
        return vergelijk(t,d,0,true);
    }
    Snede kap(double t,bool eind) const {
        double d=(eind?1.:0.)-t;
        if (t==0 && !eind) return vergelijk(0,0,0);
        // De wortel het verst van de as. Begin bij gelijke en tegengestelde
        // langscoördinaten, met de correctie voor de vouw bij het einde.
        double b=vergelijk(t,d,0).X;
        double x=-b/(1+vergelijk(t,d,1).X-b)+(eind?stand(t).xc/2:0);
        auto f=[&](double l){return vergelijk(t,d,l).f;};
        if (!(f(x)<0)) weiger("geen enkelvoudig zichtbaar contact met toruskap");
        double z=2.2*x;
        while (std::abs(z-x)>std::abs(x)*.1 && f((x+z)/2)>0) z=(x+z)/2;
        auto sn=vergelijk(t,d,wortel(x,z,f));
        if (std::abs(sn.f)>1e-8*L*L) weiger("onzekere snijlijn op toruskap");
        return sn;
    }
    Snede begin(double t) const {
        double a=hoek(t);
        double v=wortel(a-.25,a+.25,[&](double b){return vergelijk(t,-t,0,false,b).f;});
        return vergelijk(t,-t,0,false,v);
    }
};

using Grens=std::function<Snede(double)>;
Grens onthoud(Grens g) {
    auto cache=std::make_shared<std::map<double,Snede>>();
    return [=](double t) {
        auto [it,nieuw]=cache->try_emplace(t,Snede{});
        if (nieuw) it->second=g(t);
        return it->second;
    };
}

Wiel leeswiel(const Json& j,const Json& m,const Doos& b) {
    if (!is_soort(m,"bezier_raaklijn") || m[1].size()!=4) weiger("torus vraagt een kubisch raaklijnpad");
    auto tor=lees_torus(j);
    V3 p=m[1][0].v3(),q=m[1][1].v3(),s=m[1][2].v3(),t=m[1][3].v3();
    V3 e=eenheid(q-p),n=kruis(Z,e);
    double L=3*norm(q-p),M=6*dot(t-p,n)/L,h=tor.c[2]+p[2]-b.hi[2];
    if (!(L>0 && M>0 && std::abs(e[2])<1e-12 && norm(t-s-(q-p))<1e-10 &&
        norm(t-p-L*e-(L*M/6)*n)<1e-10))
        weiger("torus vraagt een vlakke symmetrische S-bocht met gelijkmatige langsverdeling");
    if (!(tor.c[0]==0 && tor.c[1]==0 && std::abs(tor.as[1])==1 &&
          tor.R>tor.r && tor.r>0 && h>=tor.r && h<tor.R-tor.r && b.maat(2)>tor.R+tor.r-h))
        weiger("torusas moet dwars op het pad en boven het blok liggen, de torus moet vrij blijven van de bodem");
    if (!(L>8*tor.R && M/L*(tor.R+tor.r)<.5))
        weiger("de torus is te groot voor de lengte of kromming van het pad");
    for (V3 a:{p,q,s,t}) for (int i=0;i<2;++i)
        if (a[i]-tor.R-tor.r<=b.lo[i] || a[i]+tor.R+tor.r>=b.hi[i]) weiger("torus kan zijvlak raken");
    return {p+(b.hi[2]-p[2])*Z,e,n,L,M,tor.R,tor.r,h};
}
} // namespace

void wielpad(Schil& s,const Json& o) {
    auto werk=o.veld("werkstuk");
    if (!werk || !is_soort(*werk,"doos") || werk->size()!=3) weiger("torus op pad vraagt een horizontaal blok");
    auto b=lees_doos(*werk);
    auto w=leeswiel(*o.veld("gereedschap"),*o.veld("beweging"),b);
    auto centraal=onthoud([=](double t){return w.midden(t);});
    auto begin=onthoud([=](double t){return w.begin(t);});
    auto min=onthoud([=](double t){return w.kap(t,false);});
    auto plus=onthoud([=](double t){return w.kap(t,true);});
    double a0=w.hoek(0),a1=w.hoek(1);
    auto c=centraal(0);
    double t0=c.u,j=c.x/w.rand(a0);
    double tf=wortel(0,1,[&](double t){return centraal(t).u-1;});
    double tm=wortel(0,tf,[&](double t){return centraal(t).u+t0-1;});
    double tn=wortel(0,2*w.stand(0).rho/w.L,[&](double t){return min(t).x+w.rand(w.hoek(t));});
    auto fractie=[=](Snede g){return g.X/w.rand(g.A);};
    double tj=wortel(0,tn,[&](double t){return fractie(min(t))-j;});
    double k=fractie(plus(1));
    if (!(t0>0 && t0<.5 && tn<tf && k>0 && k<1 && j>0 && j<1))
        weiger("overlappende snijlijnen van de toruskappen");
    Lus top;
    V3 hart=w.pad(.5);
    // De negatieve y-helft. De andere helft volgt uit de puntsymmetrie
    // van het pad, een halve draai in het horizontale vlak.
    for (bool spiegel:{false,true}) {
        auto draai=[=](V3 p){return spiegel?2*hart-p+2*(p[2]-hart[2])*Z:p;};
        auto stuk=[&](Veld f,Drager d=Drager{},bool keer=false){
            if (d.type=="torus") d.c=draai(d.c);
            Veld g=[=](double u,double v){return draai(f(u,v));};
            s.stuk(g,d,keer);
            return g;
        };
        auto start=torus(w.pad(0)+w.h*Z,w.n,w.R,w.r);
        auto eind=torus(w.pad(1)+w.h*Z,w.n,w.R,w.r);
        // Vanaf de onderste punt van de torus tot de achterste contactlijn.
        auto rug=stuk([=](double u,double v){
            double a=a0*(1-v);
            return w.punt(0,(u-1)*w.rand(a),a);
        },start);
        top.push_back([=](double u){return rug(0,1-u);});

        // De achterste karakteristiek eindigt bij dubbelcontact met de
        // beginkap. Een smalle strook van die kap blijft in het zicht.
        for (bool tweede:{false,true}) {
            auto gu=[=](double u){return min(tweede?tj+(tn-tj)*u:tj*u);};
            auto achter=stuk([=](double u,double v){
                auto g=gu(u);
                return w.punt(g.t,(v-1)*w.rand(g.a)+v*g.x,g.a);
            });
            top.push_back([=](double u){return achter(u,0);});
            auto strook=stuk([=](double u,double v) {
                auto g=gu(u);
                auto l=tweede?Snede{}:begin(t0*u);
                double a=(1-v)*g.A+v*(tweede?a0:l.A);
                double x=(1-v)*fractie(g)+v*(tweede?j+u*(1-j):fractie(l));
                return w.punt(0,x*w.rand(a),a);
            },start);
            if (tweede) top.push_back([=](double u){return strook(1,u);});
        }

        // De voorste karakteristiek grenst eerst aan het middendeel x=0
        // van een andere stand en vervolgens aan de eindkap. Verdeel de
        // middenlijn ook tegenover het einde van de gespiegelde beginkap.
        stuk([=](double u,double v){return w.punt(t0*u,0,(1-v)*begin(t0*u).a);});
        for (int i=0;i<3;++i) {
            double l=i==0?0:i==1?tm:tf,h=i==0?tm:i==1?tf:1;
            auto gu=[=](double u){return (i==2?plus:centraal)(l+(h-l)*u);};
            auto voor=stuk([=](double u,double v){
                auto g=gu(u);
                return w.punt(g.t,(1-v)*g.x+v*w.rand(g.a),g.a);
            },{},true);
            top.push_back([=](double u){return voor(u,1);});
            if (i<2) stuk([=](double u,double v){
                auto g=gu(u); return w.punt(g.u,0,(1-v)*g.A);
            });
        }
        // Dubbelcontact loopt uit op de eindkap. Beide kapdelen sluiten
        // onderaan aan op de beginkap van de gedraaide helft.
        stuk([=](double u,double v) {
            auto g=plus(tf+(1-tf)*u);
            double a=(1-v)*g.A;
            return w.punt(1,(1-v)*fractie(g)*w.rand(a),a);
        },eind);
        auto neus=stuk([=](double u,double v) {
            double a=(1-v)*a1;
            return w.punt(1,(u+(1-u)*(1-v)*k)*w.rand(a),a);
        },eind);
        top.push_back([=](double u){return neus(1,u);});
    }
    auto h=b.hoeken();
    for (int as=0;as<3;++as) for (int i=0;i<2;++i) {
        int a=i<<as,u=1<<((as+1)%3),v=1<<((as+2)%3);
        if (!i) std::swap(u,v);
        auto lus=poly({h[a],h[a|u],h[a|u|v],h[a|v]});
        if (as==2 && i) s.vlak(lus,{om(top)}); else s.vlak(lus);
    }
}
} // namespace wkern::lichaam
