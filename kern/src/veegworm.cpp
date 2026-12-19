// Een schroefdraad als gereedschap, draaiend om de eigen as terwijl
// het werkstuk draait. Een volle cyclus laat een tweedimensionale
// contactopgave over. Alle afstanden intern in stijging per radiaal.
#include "veeglichaam.h"
#include "swept10vorm.h"
#include <map>
#include <memory>
#include <tuple>
#include "wis.h"

namespace wkern::lichaam {
namespace {
template<class F> double wortel(double l,double r,const F& f) {
    const double a=f(l),b=f(r);
    if (std::abs(a)<1e-14) return l;
    if (std::abs(b)<1e-14) return r;
    if (!(a*b<0)) weiger("worm: nuldoorgang niet ingesloten");
    for (int i=0;i<54;++i) {
        const double t=.5*(l+r);
        if (t==l || t==r) break;
        if ((f(t)<0)==(a<0)) l=t; else r=t;
    }
    return .5*(l+r);
}

// Schroefas langs x door (x0,y0,z0), werkstukas langs z.
// In de draad is |x-x0-theta| modulo 2π begrensd door de halve
// draadbreedte. Schrijf alfa voor de azimut in het stelsel van de
// wormas en phi voor de azimut op het werkstuk. Omdat de draaihoek
// n*(alfa-phi) is, snijdt de beweging op een cirkel (rho,z) precies
// het bereik van x-x0-theta+n*alfa ± die breedte uit in n*phi.
struct Worm {
    dv::Stelsel s;
    int n;
    double L,x0,y0,z0,xl,xr,R,k,H,T,ri,ro,bodem,zi,zo;
    double tip() const {return PI/2-T*H;}
    double dak(double r) const {return zi+(zo-zi)*(r-ri)/(ro-ri);}
    V3 punt(int i,double r,double fase,double z) const {
        const double a=(2*PI*i+fase-x0)/n;
        return s.terug(L*V3{r*wis::cos(a),r*wis::sin(a),z});
    }
    Drager mantel(double r) const {return cilinder(s.p,s.a,r*L);}
};

Worm lees(const Json& o) {
    const auto* op=o.veld("bewerking");
    const auto* w=o.veld("werkstuk");
    if (!op || op->s!="verschil" || !w || !is_soort(*w,"omw") || (*w)[3].size()!=4)
        weiger("worm: verwacht verschil met een omwentelingslichaam met vierzijdig profiel");
    const auto& t=*o.veld("gereedschap");
    const auto& b=*o.veld("beweging");
    const double L=t.size()>7?t[7].num():1.;
    const auto ex=eenheid(t[1][1].v3()),ez=eenheid((*w)[2].v3());
    const dv::Stelsel s{(*w)[1].v3(),ex,kruis(ez,ex),ez};
    if (!(L>0 && std::abs(dot(ex,ez))<1e-12 && norm(ex-eenheid(b[3][1].v3()))<1e-12 &&
          norm(ez-eenheid(b[4][1].v3()))<1e-12 &&
          norm(kruis(ex,b[3][0].v3()-t[1][0].v3()))<1e-10*L &&
          norm(kruis(ez,b[4][0].v3()-s.p))<1e-10*L && b.size()==5))
        weiger("worm: de twee draaiassen moeten loodrecht op elkaar en langs de lichaamsassen staan");
    const double ratio=-b[3][2].num()/b[4][2].num();
    if (!(ratio>=2 && ratio<=256 && std::abs(ratio-std::round(ratio))<1e-12 &&
          std::abs(b[4][2].num()*(b[2].num()-b[1].num()))>=360-1e-10))
        weiger("worm: hele cyclus met gehele overbrengingsverhouding vereist");
    const auto& p=(*w)[3];
    if (p[0][0].num()!=p[1][0].num() || p[1][1].num()!=p[2][1].num() || p[0][1].num()!=p[3][1].num())
        weiger("worm: verwacht een vlakke bodem met cilindrische randen");
    const auto c=(1/L)*s.naar(t[1][0].v3());
    const double k=wis::tan(PI*t[4].num()/180);
    Worm d{s,int(std::round(ratio)),L,c[0],c[1],c[2],c[0]+t[2][0].num()/L,c[0]+t[2][1].num()/L,
           t[3].num()/L-k*c[0],k,t[5].num()/L,wis::tan(PI*t[6].num()/180),p[0][1].num()/L,
           p[1][1].num()/L,p[0][0].num()/L,p[3][0].num()/L,p[2][0].num()/L};
    if (!(d.ri>=0 && d.ro>d.ri && d.bodem<std::min(d.zi,d.zo) && d.H>0 &&
          d.k>=0 && d.R+d.k*d.xl>d.H && d.tip()>0 && d.T>0))
        weiger("worm: ongeldige maten");
    return d;
}

// Worm langs de cilindrische buitenrand. Slechts het boogdeel y>=a
// op de cirkel rho valt binnen de draad. De fasegrens ligt op de
// topribbe y=a of op een flank waar de afgeleide naar alfa nul is.
struct Wiel {
    Worm d;
    double voet(double z) const {
        const double r=d.R+d.H;
        return d.y0-std::sqrt(r*r-z*z);
    }
    double raak(double y,double z) const {
        const double v=d.y0-y,r=wis::hypot(v,z);
        return (y-d.n)/(d.T*v/r+z/(r*r));
    }
    void controle() const {
        const double Z=std::max(d.z0-d.bodem,d.zo-d.z0);
        if (!(d.k==0 && d.zi==d.zo && d.y0-d.ro>d.R-d.H && Z<d.R+d.H &&
              voet(0)>d.ri && voet(Z)<d.n && d.n<d.ro))
            weiger("worm: top of kern doorbreekt de schijf");
        const double xmax=std::sqrt(d.ro*d.ro-voet(0)*voet(0));
        if (!(d.xl< -xmax && d.xr>xmax)) weiger("worm: eindvlak in de schijf");
        // D=y-n-C*x. Bij D=0 moet rho(y) strikt stijgen: dan is er
        // per rho hoogstens één raakpunt. Isoleer tegelijk de ondergrens
        // van y*C²+y-n zodat de fase op het tipstuk toeneemt.
        constexpr int N=64;
        for (int j=0;j<N;++j) {
            const double l=Z*(2.*j/N-1),h=l+2*Z/N;
            const double zmin=std::max({0.,l,-h}),zmax=std::max(-l,h),a=voet(zmin);
            for (int i=0;i<N;++i) {
                const double p=a+(d.ro-a)*i/N,q=p+(d.ro-a)/N,v=d.y0-q;
                const double r=wis::hypot(v,zmin),s=wis::hypot(d.y0-p,zmax);
                const double C=d.T*v/s+l/(l<0?r*r:s*s);
                const double X=std::max(std::abs(p-d.n),std::abs(q-d.n))/C;
                const double E=2*X*X*std::max(0.,h)*(d.y0-p)/(r*r*r*r);
                if (!(C>0 && p*C*C+p>d.n && p*C>std::max(0.,d.n-p)/C+E))
                    weiger("worm: dubbel contact op de schijfrand mogelijk");
                const double fase=X*std::max(std::abs(1-d.n/p),std::abs(1-d.n/q))+
                    d.n*wis::pow(X/p,3)/3+wis::atan(std::max(0.,h)/v)+PI/2-d.T*(r-d.R);
                if (!(fase<PI)) weiger("worm: tandvlakken van de schijf kunnen elkaar snijden");
            }
        }
    }
    V2 flank(double z,int zin,bool tip,double u) const {
        z*=zin;
        const double a=voet(z);
        double x,y;
        if (tip) {y=a; x=u*raak(a,z);}
        else {
            const double eind=wortel(a,d.ro,[&](double v){return wis::hypot(v,raak(v,z))-d.ro;});
            y=a+(eind-a)*u;
            x=raak(y,z);
        }
        const double v=d.y0-y;
        const double f=x-d.n*wis::atan2(x,y)+wis::atan2(z,v)+PI/2-d.T*(wis::hypot(z,v)-d.R);
        return {wis::hypot(x,y),d.n*PI/2-PI+zin*f};
    }
};

void schijf(Schil& m,Worm d) {
    const Wiel wiel{d};
    wiel.controle();
    Lus onder,boven;
    for (int i=0;i<d.n;++i) {
        auto laag=[=](double v){return d.bodem+v*(d.zi-d.bodem);};
        auto voeg=[&](Veld f,Drager a=Drager{}) {
            m.stuk(f,a);
            onder.push_back([=](double u){return f(u,0);});
            boven.push_back([=](double u){return f(u,1);});
        };
        auto zijde=[=](int zin,bool tip) {
            return [=](double u,double v) {
                const double z=laag(v);
                auto p=wiel.flank(z-d.z0,zin,tip,zin>0?u:1-u);
                return d.punt(zin>0?i:i+1,p[0],p[1],z);
            };
        };
        voeg([=](double u,double v) {
            const double z=laag(v),a=wiel.voet(z-d.z0);
            const double f=d.n*PI/2-PI+wis::atan2(z-d.z0,d.y0-a)+(2*u-1)*d.tip();
            return d.punt(i,a,f,z);
        },torus(d.s.p+(d.L*d.z0)*d.s.a,d.s.a,d.L*d.y0,d.L*(d.R+d.H)));
        voeg(zijde(1,true));
        voeg(zijde(1,false));
        voeg([=](double u,double v) {
            const double z=laag(v);
            const double a=wiel.flank(z-d.z0,1,false,1)[1];
            const double b=wiel.flank(z-d.z0,-1,false,1)[1]+2*PI;
            return d.punt(i,d.ro,a+u*(b-a),z);
        },d.mantel(d.ro));
        voeg(zijde(-1,false));
        voeg(zijde(-1,true));
    }
    m.vlak(om(onder));
    m.vlak(boven);
}

// Worm over de ring. Bij vaste rho en v=z0-z is de afstand tot de
// steekkegel (radiaal gemeten) convex in y. De draadtip snijdt
// dus een interval uit. Op de beide topribben en bij stationaire
// fase op de flank vinden we de kandidaten voor de fasegrens.
struct Kroon {
    Worm d;
    double r;
    double x(double y) const {return std::sqrt((r-y)*(r+y));}
    double tip(double y) const {return d.R+d.H+d.k*x(y);}
    double vtip(double y) const {
        const double a=tip(y),b=y-d.y0;
        return std::sqrt((a-b)*(a+b));
    }
    double ytip(double v,double begin,double eind) const {
        return wortel(begin,eind,[&](double y){return wis::hypot(y-d.y0,v)-tip(y);});
    }
    double fase(double y,double v,int zin) const {
        const double w=y-d.y0;
        return x(y)+d.n*wis::asin(y/r)-wis::atan2(w,v)+PI/2+
            zin*(PI/2-d.T*(wis::hypot(w,v)-d.R-d.k*x(y)));
    }
    double afgeleide(double y,double v,int zin) const {
        const double w=y-d.y0,q=wis::hypot(w,v);
        return zin*((d.n-y)/x(y)-v/(q*q))-d.T*(w/q+d.k*y/x(y));
    }
    double boven(double v,double eind) const {
        return wortel(0,eind,[&](double y){return afgeleide(y,v,1);});
    }
    // Op de tweede flank kunnen de topribbe en een lokaal extremum
    // elkaar afwisselen. Zoek de eerste dalende nul van -fase' na
    // de voet. De twee kandidaatfasen zijn gelijk op de wisselkromme.
    struct Kandidaat {double y,winst;};
    Kandidaat tweede(double v,double a,double b) const {
        auto f=[&](double y){return afgeleide(y,v,-1);};
        auto df=[&](double y){
            const double w=y-d.y0,t=x(y),q=wis::hypot(w,v);
            return ((1-d.T*d.k)*r*r-d.n*y)/(t*t*t)-(2*v*w/q+d.T*v*v)/(q*q*q);
        };
        double c=b;
        if (df(b)>0) {
            if (df(a)>=0) return {b,-1};
            c=wortel(a,b,df);
        }
        if (f(c)>=0) return {b,-1};
        const double y=wortel(a,c,f);
        return {y,fase(b,v,-1)-fase(y,v,-1)};
    }
    // Controleer ook buiten de gekozen tak op een concurrerende fase.
    // Voor n<rho dalen (n-y)/x en -(y-y0)/q. Sluit de afgeleide in
    // met de eindwaarden en het bereik van v/q². Alleen intervallen
    // met een potentieel hoger maximum hoeven verder gesplitst.
    void controle(double v,int zin,double a,double b,double grens,int diepte=0) const {
        const double l=a-d.y0,h=b-d.y0;
        const double q0=wis::hypot(v,std::max({l,-h,0.})),q1=wis::hypot(v,std::max(-l,h));
        const double p=(d.n-b)/x(b)-v/(q0*q0),q=(d.n-a)/x(a)-v/(q1*q1);
        auto flank=[&](double y){return d.T*((y-d.y0)/wis::hypot(v,y-d.y0)+d.k*y/x(y));};
        const double laag=(zin>0?p:-q)-flank(b),hoog=(zin>0?q:-p)-flank(a);
        if (laag>=0 || hoog<=0) {
            if (zin*fase(laag>=0?b:a,v,zin)>grens) weiger("worm: concurrerende flank op topribbe");
            return;
        }
        const double m=.5*(a+b);
        if (zin*fase(m,v,zin)+std::max(-laag,hoog)*.5*(b-a)<=grens) return;
        if (diepte>=40) weiger("worm: fasegrens niet globaal");
        controle(v,zin,a,m,grens,diepte+1);
        controle(v,zin,m,b,grens,diepte+1);
    }
};

struct Snede {
    Kroon k;
    double y0,v0,yp,vp,ym,vm,vt,delta;
    explicit Snede(Kroon kroon):k(kroon) {
        const auto& d=k.d;
        y0=wortel(0,d.y0,[&](double y){return (y-d.y0)*k.x(y)+d.k*y*k.tip(y);});
        v0=k.vtip(y0);
        vt=d.z0-d.dak(k.r);
        if (!(vt>0 && v0>vt && d.z0-v0>d.bodem && d.T*vt>2))
            weiger("worm: onvolledige snede in het ringprofiel");
        const double links=k.ytip(vt,0,y0);
        yp=wortel(links,y0,[&](double y){return k.afgeleide(y,k.vtip(y),1);});
        vp=k.vtip(yp);
        ym=k.ytip(vp,y0,k.r);
        auto winst=[&](double v){return k.tweede(v,y0,k.ytip(v,y0,k.r)).winst;};
        auto opening=[&](double v) {
            const double y=k.ytip(v,y0,k.r);
            const auto ander=k.tweede(v,y0,y);
            return k.fase(k.boven(v,y0),v,1)-k.fase(y,v,-1)+std::max(0.,ander.winst)-2*PI;
        };
        delta=opening(vt);
        if (delta>0) vt=wortel(vt,vp,opening);
        vm=winst(vt)>0?wortel(vt,vp,winst):vt;
    }
    // (n*phi,z) langs de twee flanken van dezelfde resterende tand.
    // Eerst de beide tipribben, daarna de omhullende van de positieve
    // flank, desgevallend nog de negatieve flank na het dubbelcontact.
    V2 spoor(int stuk,int zin,double t) const {
        double y,v;
        if (stuk==0) {
            y=y0+t*((zin>0?yp:ym)-y0);
            v=k.vtip(y);
        } else {
            v=stuk==1?vp+t*(vm-vp):vm+t*(vt-vm);
            if (zin>0) y=k.boven(v,y0);
            else {
                y=k.ytip(v,y0,k.r);
                if (stuk==2) {
                    auto ander=k.tweede(v,y0,y);
                    if (ander.winst< -1e-8) weiger("worm: onbesliste wisselkromme");
                    y=ander.y;
                }
            }
        }
        return {k.fase(y,v,zin)+(zin<0?2*PI:0),k.d.z0-v};
    }
    void controle() const {
        for (int j=1;j<=32;++j) {
            const double v=v0+(vt-v0)*j/32;
            const double l=k.ytip(v,0,y0),h=k.ytip(v,y0,k.r);
            const double links=v>=vp?l:k.boven(v,y0),rechts=v>=vm?h:k.tweede(v,y0,h).y;
            const double a=k.fase(links,v,1),b=k.fase(rechts,v,-1);
            if (!(a>b && a-b<2*PI+1e-10)) weiger("worm: afgesneden tandtop voorbij de naad");
            k.controle(v,1,l,h,a+1e-10);
            k.controle(v,-1,l,h,1e-10-b);
        }
    }
};

// Het profiel is periodiek. Een snede op dezelfde straal kan voor
// alle tanden en bij beide aanliggende oppervlakken worden gebruikt.
struct Contact {
    Worm d;
    std::map<double,Snede> sneden;
    std::map<std::tuple<double,int,int,double>,V2> cache;
    const Snede& op(double r) {return sneden.try_emplace(r,Kroon{d,r}).first->second;}
    V2 spoor(double r,int stuk,int zin,double t) {
        auto [it,nieuw]=cache.try_emplace({r,stuk,zin,t});
        if (nieuw) it->second=op(r).spoor(stuk,zin,t);
        return it->second;
    }
    std::vector<double> knopen() {
        if (!(d.ri>std::max(d.y0,double(d.n)) && d.y0>d.R+d.H+d.k*d.ro &&
              d.xl>=0 && d.xl<d.ri && d.xr>=d.ro &&
              d.z0>std::max(d.zi,d.zo)))
            weiger("worm: draad raakt de ring bij een eindvlak of aan twee kanten van de as");
        std::vector<double> kn{d.ri,d.ro};
        auto grens=[&](double r) {
            const Kroon k{d,r};
            const auto& s=op(r);
            return k.tweede(s.vt,s.y0,k.ytip(s.vt,s.y0,r)).winst;
        };
        for (int j=0;j<64;++j) {
            const double a=d.ri+(d.ro-d.ri)*j/64,b=d.ri+(d.ro-d.ri)*(j+1)/64;
            const double p=d.k*d.y0/std::sqrt(a*a-d.y0*d.y0);
            const double v=d.z0-std::max(d.dak(a),d.dak(b));
            const double w=std::sqrt(a*a-d.xl*d.xl)-d.y0;
            if (!(p<1 && v*std::sqrt(1-p*p)>d.R-d.H+d.k*std::sqrt(b*b-d.y0*d.y0) &&
                  w>0 && wis::hypot(w,v)>d.R+d.H+d.k*d.xl))
                weiger("worm: tandvoet of einde bereikt de ring");
            op(a).controle();
            if ((op(a).delta>0)!=(op(b).delta>0))
                kn.push_back(wortel(a,b,[&](double r){return op(r).delta;}));
            if ((grens(a)>0)!=(grens(b)>0)) kn.push_back(wortel(a,b,grens));
        }
        op(d.ro).controle();
        std::stable_sort(kn.begin(),kn.end());
        return kn;
    }
};

void ring(Schil& m,Worm d) {
    auto c=std::make_shared<Contact>();
    c->d=d;
    const auto kn=c->knopen();
    for (size_t j=1;j<kn.size();++j) {
        const double a=kn[j-1],b=kn[j];
        const auto& midden=c->op((a+b)/2);
        const int laatste=midden.vm>midden.vt?2:1;
        const bool open=midden.delta<0;
        const auto rho=[=](double u){return u==1?b:a+(b-a)*u;};
        for (int i=0;i<d.n;++i) {
            // Bodem van de tandruimte. Bij cilindrische draad is
            // deze vlak, bij conische draad een omwentelingsvlak.
            m.stuk([=](double u,double v) {
                const double r=rho(u);
                const auto& s=c->op(r);
                return d.punt(i,r,s.k.fase(s.y0,s.v0,1)+(v-1)*2*d.tip(),d.z0-s.v0);
            },d.k==0?plat():Drager{});
            for (int stuk=0;stuk<=laatste;++stuk) for (int zin:{1,-1}) {
                m.stuk([=](double u,double v){
                    const double r=rho(u);
                    const auto p=c->spoor(r,stuk,zin,v);
                    return d.punt(i,r,p[0],p[1]);
                },{},zin<0);
            }
            if (open) {
                auto dak=d.zi==d.zo?plat():kegel(d.s.p+(d.L*d.zi)*d.s.a,d.s.a,d.L*d.ri,
                                                wis::atan((d.ro-d.ri)/(d.zo-d.zi)));
                m.stuk([=](double u,double v) {
                    const double r=rho(u);
                    const auto p=c->spoor(r,laatste,1,1),q=c->spoor(r,laatste,-1,1);
                    return d.punt(i,r,p[0]+(q[0]-p[0])*v,d.dak(r));
                },dak);
            }
        }
    }
    Lus rand[2];
    for (int buiten=0;buiten<2;++buiten) {
        const double r=buiten?d.ro:d.ri;
        const auto& s=c->op(r);
        const double voet=d.z0-s.v0,hoek=s.k.fase(s.y0,s.v0,1);
        const int laatste=s.vm>s.vt?2:1;
        for (int i=0;i<d.n;++i) {
            // Cilindrische rand onder de tandvoet en tussen de beide
            // flanken. Langs de hoogte sluiten de stroken op elkaar aan.
            for (int tand=0;tand<2;++tand) {
                const double a=tand?hoek:hoek-2*d.tip(),b=tand?hoek-2*d.tip()+2*PI:hoek;
                auto veld=[=](double u,double v) {
                    return d.punt(i,r,a+(b-a)*u,d.bodem+(voet-d.bodem)*v);
                };
                m.stuk(veld,d.mantel(r),!buiten);
                rand[buiten].push_back([=](double t){return veld(t,0);});
            }
            for (int stuk=0;stuk<=laatste;++stuk) {
                m.stuk([=](double u,double v){
                    const auto a=c->spoor(r,stuk,1,v),b=c->spoor(r,stuk,-1,v);
                    return d.punt(i,r,a[0]+(b[0]-a[0])*u,a[1]+(b[1]-a[1])*u);
                },d.mantel(r),!buiten);
            }
        }
    }
    m.vlak(om(rand[1]),{rand[0]});
}
}

void worm(Schil& m,const Json& o) {
    const auto d=lees(o);
    if (d.ri==0) schijf(m,d);
    else ring(m,d);
}
}
