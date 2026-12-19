// Stervormige vereniging van frezen: een werkstuk min de banen van een reeks frezen na elkaar.
//
// Een rij vegen waarvan elk werkstuk de uitkomst van de vorige veeg is, is het eerste werkstuk min de
// vereniging van alle banen. Kijk vanuit het middelpunt O van de bodem van het werkstuk. Neemt elke frees,
// eenmaal binnengegaan langs een straal uit O, de rest van die straal tot buiten het werkstuk weg (samen met
// de andere banen), dan blijft {r <= G(u)} over, met G(u) het minimum over de banen van de afstand waarop de
// straal in richting u de baan binnengaat. Dat wordt na afloop op steekproefstralen gecontroleerd.
//
// G bestaat uit stukken van bollen (een bolfrees in een punt of langs zijn as geschoven), tori (de bol van een
// bolfrees die om een as door O draait; de schacht wijst van O weg en komt dus nooit eerst), en de delen van
// het omwentelingsspoor van een rechtopstaande frees die om de z-as loopt (vlak, torus, cilinder), plus de
// randen van het werkstuk. Elk stuk geeft de intredeafstand langs een straal in gesloten vorm.
//
// Het domein is de halve bol van richtingen boven de bodem, stereografisch op de eenheidsschijf gelegd. Daarop
// dezelfde aanpak als bij de vereniging van banen over een vlak (veegbaan.cpp): rooster met onder- en
// bovengrenzen, snijkrommen per paar met marching squares en exacte nulpunten, snoeien langs de kromme, een
// vlakke graaf. Raken twee stukken elkaar in een punt van hun beider raaklijn (de lijn waar elk het doel raakt),
// dan is dat een zadelpunt met waarde nul: een kruispunt van vier takken, met Newton exact gevonden.
//
// Boringen (vlakke frees of boor langs een as door O) zijn niet stervormig: hun voetafdruk op G wordt een gat in
// de graaf, met wand, bodem en punt als getrimde cilinder, vlak en kegel. Volledige omlopen worden door een
// snede door de pool in tweeën gedeeld, zodat elk vlak minder dan een omwenteling beslaat.
#include "veeglichaam.h"
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <limits>
#include <map>
#include <string>
#include <unordered_map>
#include "wis.h"

namespace wkern::lichaam {
namespace {

using P2=std::array<double,2>;
inline P2 operator+(P2 a,P2 b){return {a[0]+b[0],a[1]+b[1]};}
inline P2 operator-(P2 a,P2 b){return {a[0]-b[0],a[1]-b[1]};}
inline P2 operator*(double s,P2 a){return {s*a[0],s*a[1]};}
using swept10::operator+;
using swept10::operator-;
using swept10::operator*;
inline double kr2(P2 a,P2 b){return a[0]*b[1]-a[1]*b[0];}
inline double in2(P2 a,P2 b){return a[0]*b[0]+a[1]*b[1];}
inline double lengte(P2 a){return wis::hypot(a[0],a[1]);}
constexpr double NaN=std::numeric_limits<double>::quiet_NaN();
constexpr double ONEINDIG=std::numeric_limits<double>::infinity();

template<class F> double wortel(F f,double a,double b,double fa,double fb) {
    if(fa==0) return a;
    if(fb==0) return b;
    double c=a,fc=fa,d=b-a,e=d;
    for(int i=0;i<200;++i) {
        if((fb>0)==(fc>0)) {c=a;fc=fa;d=e=b-a;}
        if(std::abs(fc)<std::abs(fb)) {a=b;b=c;c=a;fa=fb;fb=fc;fc=fa;}
        double tol=4e-16*std::abs(b)+1e-300,m=.5*(c-b);
        if(std::abs(m)<=tol || fb==0) return b;
        if(std::abs(e)>=tol && std::abs(fa)>std::abs(fb)) {
            double s=fb/fa,p,q;
            if(a==c) {p=2*m*s;q=1-s;}
            else {
                double r=fb/fc;
                q=fa/fc;
                p=s*(2*m*q*(q-r)-(b-a)*(r-1));
                q=(q-1)*(r-1)*(s-1);
            }
            if(p>0) q=-q; else p=-p;
            if(2*p<std::min(3*m*q-std::abs(tol*q),std::abs(e*q))) {e=d;d=p/q;}
            else {d=m;e=d;}
        } else {d=m;e=d;}
        a=b;fa=fb;
        b+=std::abs(d)>tol?d:(m>0?tol:-tol);
        fb=f(b);
        if(!std::isfinite(fb)) weiger("ster: nulpunt buiten het domein");
    }
    return b;
}

// Stereografisch vanuit de zuidpool: eenheidsschijf <-> richtingen met u_z >= 0.
inline V3 richting(P2 q) {double s=q[0]*q[0]+q[1]*q[1],k=1/(1+s); return {2*q[0]*k,2*q[1]*k,(1-s)*k};}
inline P2 kaartpunt(V3 u) {u=eenheid(u); double k=1/(1+u[2]); return {u[0]*k,u[1]*k};}
inline V3 loodrecht(V3 z) {V3 a=std::abs(z[2])<.7?V3{0,0,1}:V3{1,0,0}; return eenheid(kruis(z,a));}
inline V3 wentel3(V3 p,V3 k,double a) {double c=wis::cos(a),s=wis::sin(a); return c*p+s*kruis(k,p)+((1-c)*dot(k,p))*k;}
inline double hoek3(V3 a,V3 b) {return wis::atan2(norm(kruis(a,b)),dot(a,b));}

// Een stuk van G: intredeafstand langs de straal in richting u.
enum Eind {BAND0,BAND1,ONDER,ZIJ,STRAAL0,STRAAL1,HOOGTE0,HOOGTE1};
struct Stuk {
    int soort=0;                        // 0 bol, 1 torus, 2 vlak, 3 cilinder, 4 boring
    V3 c{}; double r=0;                 // bol
    V3 e{0,0,1}; double dc=0,Rc=0,rt=0; // torus: as e door O, kernmiddelpunt dc·e, kernstraal Rc, buisstraal rt
    bool band=false; V3 r0{},r1{}; double Phi=0;   // band: azimut in [0, Phi] vanaf r0, positief om e
    int boog=0;                         // torusbuis: 0 heel, -1 binnen-onder, +1 buiten-onder
    V3 n{}; double d=0,a=0,lo=-ONEINDIG,hi=ONEINDIG; // vlak p·n = d, straal om e in [lo,hi]; cilinder om e, straal a, hoogte in [lo,hi]
    double rb=0;                        // boring om e, straal rb, bodem op lo
    int eind[2]{-1,-1};                 // band: bollen aan begin en einde (G1)
    bool omloop=false;                  // deel van het omwentelingsspoor van een rechtopstaande frees
    std::vector<int> einden;

    void halfvlak(V3 u,double& ue,double& lv,V3& vh) const {
        ue=dot(u,e);
        V3 v=u-ue*e;
        lv=norm(v);
        vh=lv>1e-300?(1/lv)*v:loodrecht(e);
    }
    double tak(double ue,double lv,double s) const {
        double b=dc*ue+s*Rc*lv,k=rt*rt-dc*dc-Rc*Rc+b*b;
        if(!(k>=0)) return NaN;
        double t=b-std::sqrt(k);
        return t>0?t:NaN;
    }
    double hu(V3 u) const {
        switch(soort) {
        case 0: {double b=dot(c,u),k=r*r-dot(c,c)+b*b; if(!(k>0)) return NaN; double t=b-std::sqrt(k); return t>0?t:NaN;}
        case 1: {
            double ue,lv; V3 vh;
            halfvlak(u,ue,lv,vh);
            double t=tak(ue,lv,1);
            if(!band && !boog) {double t2=tak(ue,lv,-1); if(std::isfinite(t2) && !(t<=t2)) t=t2;}
            return t;
        }
        case 2: {double un=dot(u,n); return un>0?d/un:NaN;}
        case 3: {double ue=dot(u,e),lv=std::sqrt(std::max(0.,1-ue*ue)); return lv>0?a/lv:NaN;}
        }
        return NaN;
    }
    // Gradiënt van de intredeafstand naar u (als functie van de vector u in de formules van hu).
    V3 dhu(V3 u) const {
        switch(soort) {
        case 0: {double b=dot(c,u),k=r*r-dot(c,c)+b*b; return (1-b/std::sqrt(k))*c;}
        case 1: {
            double ue,lv; V3 vh;
            halfvlak(u,ue,lv,vh);
            double s=1;
            if(!band && !boog) {double t=tak(ue,lv,1),t2=tak(ue,lv,-1); if(std::isfinite(t2) && !(t<=t2)) s=-1;}
            double b=dc*ue+s*Rc*lv,k=rt*rt-dc*dc-Rc*Rc+b*b;
            return (1-b/std::sqrt(k))*(dc*e+(s*Rc)*vh);
        }
        case 2: {double un=dot(u,n); return (-d/(un*un))*n;}
        case 3: {double ue=dot(u,e),l2=std::max(0.,1-ue*ue); return (a*ue/(l2*std::sqrt(l2)))*e;}
        }
        return {NaN,NaN,NaN};
    }
    double h(P2 q) const {return hu(richting(q));}
    // Gradiënt van h in het kaartvlak (kettingregel met de afgeleide van de stereografische kaart).
    P2 dh(P2 q) const {
        double s=q[0]*q[0]+q[1]*q[1],k=1/(1+s),k2=k*k;
        V3 g=dhu(richting(q));
        V3 d0{2*k-4*q[0]*q[0]*k2,-4*q[0]*q[1]*k2,-4*q[0]*k2},d1{-4*q[0]*q[1]*k2,2*k-4*q[1]*q[1]*k2,-4*q[1]*k2};
        return {dot(g,d0),dot(g,d1)};
    }
    V3 punt(P2 q) const {V3 u=richting(q); return hu(u)*u;}
    double rand(P2 q) const {
        V3 u=richting(q);
        switch(soort) {
        case 0: {double b=dot(c,u); return r*r-dot(c,c)+b*b;}
        case 1: {
            double ue,lv; V3 vh;
            halfvlak(u,ue,lv,vh);
            double b=dc*ue+Rc*lv,k=rt*rt-dc*dc-Rc*Rc+b*b;
            if(!band && !boog) {double b2=dc*ue-Rc*lv; k=std::max(k,rt*rt-dc*dc-Rc*Rc+b2*b2);}
            return k;
        }
        case 2: return dot(u,n);
        case 3: return 1-std::abs(dot(u,e));
        }
        return -1;
    }
    double eindf(int soortf,P2 q) const {
        V3 u=richting(q);
        switch(soortf) {
        case BAND0: case BAND1: {
            double ue,lv; V3 vh;
            halfvlak(u,ue,lv,vh);
            return soortf==BAND0?dot(kruis(r0,vh),e):dot(kruis(vh,r1),e);
        }
        case ONDER: case ZIJ: {
            double ue,lv; V3 vh;
            halfvlak(u,ue,lv,vh);
            double t=tak(ue,lv,1);
            V3 w=t*u-(dc*e+Rc*vh);
            return soortf==ONDER?-dot(w,e):boog*dot(w,vh);
        }
        case STRAAL0: case STRAAL1: {
            V3 X=hu(u)*u;
            double rho=norm(X-dot(X,e)*e);
            return soortf==STRAAL0?rho-lo:hi-rho;
        }
        case HOOGTE0: return dot(hu(u)*u,e)-lo;
        case HOOGTE1: return hi-dot(hu(u)*u,e);
        }
        return 1;
    }
    bool binnen(P2 q) const {
        if(soort==4) return false;
        if(!std::isfinite(h(q)) || !(rand(q)>0)) return false;
        for(int f:einden) if(!(eindf(f,q)>=0)) return false;
        return true;
    }
    void maak_einden() {
        einden.clear();
        if(soort==1 && band) {einden.push_back(BAND0);einden.push_back(BAND1);}
        if(soort==1 && boog) {einden.push_back(ONDER);einden.push_back(ZIJ);}
        if(soort==2) {if(std::isfinite(lo)) einden.push_back(STRAAL0); if(std::isfinite(hi)) einden.push_back(STRAAL1);}
        if(soort==3) {if(std::isfinite(lo)) einden.push_back(HOOGTE0); if(std::isfinite(hi)) einden.push_back(HOOGTE1);}
    }
};

// Een stuk dat om de z-as symmetrisch is: alleen zo'n vlak kan rond de pool lopen.
bool om_z(const Stuk& S) {
    auto langs_z=[](V3 a){return std::abs(a[0])<=1e-12 && std::abs(a[1])<=1e-12;};
    switch(S.soort) {
    case 0: return wis::hypot(S.c[0],S.c[1])<=1e-12*norm(S.c);
    case 1: return !S.band && !S.boog && langs_z(S.e);
    case 2: return langs_z(S.n);
    case 3: case 4: return langs_z(S.e);
    }
    return false;
}

double boorf3(const Stuk& Z,V3 X) {double ax=dot(X,Z.e); V3 p=X-ax*Z.e; return dot(p,p)-Z.rb*Z.rb;}
double boorf(const Stuk& A,const Stuk& Z,P2 q) {return boorf3(Z,A.punt(q));}

// Kap van richtingen die een stuk kan raken: middelpunt en hoekstraal.
void kap(const Stuk& S,V3& m,double& w) {
    switch(S.soort) {
    case 0: m=eenheid(S.c); w=wis::asin(std::min(1.,S.r/norm(S.c))); return;
    case 1: {
        double dist=wis::hypot(S.dc,S.Rc),sil=wis::asin(std::min(1.,S.rt/dist));
        if(!S.band) {m=S.e; w=std::min(PI,PI/2-wis::atan2(S.dc,S.Rc)+sil); return;}
        V3 rm=wentel3(S.r0,S.e,S.Phi/2);
        V3 C0=S.dc*S.e+S.Rc*S.r0,Cm=S.dc*S.e+S.Rc*rm;
        m=eenheid(Cm);
        w=hoek3(C0,Cm)+sil;
        return;
    }
    case 4: m=S.e; w=1.02*wis::atan2(S.rb,S.lo); return;
    default: m={0,0,1}; w=PI; return;
    }
}

// Onder- en bovengrens van de intredeafstand over een kap (middelpunt uc, hoekstraal w).
// Onwaar: het stuk komt in de kap niet voor. Bovengrens oneindig als het stuk de kap niet helemaal dekt.
bool bolgrens(double dist,double rr,double bmin,double bmax,double& lo,double& up) {
    double sil=wis::asin(std::min(1.,rr/dist));
    if(bmin>=sil) return false;
    double s=wis::sin(bmin);
    lo=dist*wis::cos(bmin)-std::sqrt(std::max(0.,rr*rr-dist*dist*s*s));
    if(bmax<sil) {s=wis::sin(bmax); up=dist*wis::cos(bmax)-std::sqrt(std::max(0.,rr*rr-dist*dist*s*s));}
    else up=ONEINDIG;
    return true;
}
bool grenzen(const Stuk& S,V3 uc,double w,double& onder,double& boven) {
    boven=ONEINDIG;
    onder=-ONEINDIG;
    switch(S.soort) {
    case 0: {
        double b=hoek3(uc,S.c);
        return bolgrens(norm(S.c),S.r,std::max(0.,b-w),b+w,onder,boven);
    }
    case 1: {
        double dist=wis::hypot(S.dc,S.Rc),thC=wis::atan2(S.dc,S.Rc);
        double del=wis::asin(std::clamp(dot(uc,S.e),-1.,1.));
        double D=std::abs(del-thC),lo1=0,up1=ONEINDIG;
        bool aan=bolgrens(dist,S.rt,std::max(0.,D-w),D+w,lo1,up1);
        if(!S.band && !S.boog) {
            double D2=std::abs(PI-thC-del),lo2,up2;
            if(bolgrens(dist,S.rt,std::max(0.,D2-w),D2+w,lo2,up2)) {
                if(!aan) {lo1=lo2;up1=up2;aan=true;}
                else {lo1=std::min(lo1,lo2);up1=std::min(up1,up2);}
            }
        }
        if(!aan) return false;
        onder=lo1;
        bool dekt=S.boog==0;
        if(S.band) {
            V3 v=uc-dot(uc,S.e)*S.e;
            double lv=norm(v),spreid=PI,phi=0;
            if(lv>1e-12 && std::abs(del)+w<PI/2-1e-9)
                spreid=1.02*wis::asin(std::min(1.,wis::sin(w)/wis::cos(std::abs(del)+w)));
            if(lv>1e-12) {
                V3 vh=(1/lv)*v;
                phi=wis::atan2(dot(kruis(S.r0,vh),S.e),dot(S.r0,vh));
                if(phi<0) phi+=2*PI;
            }
            double afst=phi<=S.Phi?0:std::min(phi-S.Phi,2*PI-phi);
            if(spreid<PI && afst>spreid) return false;
            dekt=dekt && spreid<PI && phi-spreid>=0 && phi+spreid<=S.Phi;
        }
        if(dekt) boven=up1;
        return true;
    }
    case 2: {
        double g=hoek3(uc,S.n),gmin=std::max(0.,g-w);
        if(gmin>=PI/2) return false;
        // Een vlak loodrecht op zijn as met een begrensde straal [lo, hi] (en d > 0): alleen hoogten
        // el = 90° - g met d·cot(el) in [lo, hi] komen voor.
        if(!S.einden.empty() && norm(kruis(S.n,S.e))<=1e-12 && S.d>0) {
            double e0=PI/2-g-w,e1=PI/2-g+w;
            if(std::isfinite(S.hi)) e0=std::max(e0,wis::atan2(S.d,S.hi));
            if(std::isfinite(S.lo) && S.lo>0) e1=std::min(e1,wis::atan2(S.d,S.lo));
            if(e0>e1 || e1<=0) return false;
            gmin=std::max(0.,PI/2-e1);
        }
        onder=S.d/wis::cos(gmin);
        if(S.einden.empty() && g+w<PI/2) boven=S.d/wis::cos(g+w);
        return true;
    }
    case 3: {
        // Hoogte langs de as op de cilinder: a·tan(el); begrensde hoogten [lo, hi] beperken el.
        double els=wis::asin(std::clamp(dot(uc,S.e),-1.,1.)),el=std::abs(els);
        double e0=els-w,e1=els+w;
        if(std::isfinite(S.lo)) e0=std::max(e0,wis::atan2(S.lo,S.a));
        if(std::isfinite(S.hi)) e1=std::min(e1,wis::atan2(S.hi,S.a));
        if(e0>e1) return false;
        double emin=e0<=0 && e1>=0?0.:std::min(std::abs(e0),std::abs(e1));
        if(emin>=PI/2) return false;
        onder=S.a/wis::cos(emin);
        if(S.einden.empty() && el+w<PI/2) boven=S.a/wis::cos(el+w);
        return true;
    }
    case 4: return hoek3(uc,S.e)-w<=1.02*wis::atan2(S.rb,S.lo)+1e-9;
    }
    return false;
}

using Klok_=std::chrono::steady_clock;
double sinds(Klok_::time_point t){return std::chrono::duration<double>(Klok_::now()-t).count();}

struct Gebeurtenis {double s; int soort,wie,welk;}; // soort: 0 rand van het domein, 1 silhouet, 2 eind, 3 snijding, 4 kruispunt, 5 snede

struct Boog {
    int soort=0;              // 0 snijkromme, 1 G1-cirkel, 2 rand van het domein, 3 rand van een boring, 4 snede
    int P=-1,Q=-1;
    int links=-1,rechts=-1;
    std::vector<P2> p;
    int eind=0;
    bool xa=false,xb=false;   // begint of eindigt in een kruispunt
    int va=-1,vb=-1;
};

struct Knoop {P2 p{}; V3 X{}; int n=0;};

// Een baan voor de dekkingscontrole: wat de frees in die beweging wegneemt.
struct Baan {
    int soort=0;              // 0 bol draait om k door O, 1 bol schuift langs zijn as, 2 omloop om z, 3 boring
    V3 k{},a0{},a{};
    double Phi=0; bool vol=false;
    double cd=0,r=0,top=0,cin=0;
    double R=0,z=0,rc=0,L=0;
    double tip=0,tank=0;      // boring: punt langs de as, tangens van de halve tophoek (0: vlak)
    bool bevat(V3 p) const {
        const double m=1e-9;
        auto capsule=[&](V3 as,double c0) {
            double ax=dot(p,as);
            double perp=norm(p-ax*as);
            if(ax>=c0-m && ax<=top+m && perp<=r+m) return true;
            return norm(p-c0*as)<=r+m;
        };
        switch(soort) {
        case 0: {
            V3 ap=a0-dot(a0,k)*k,pp=p-dot(p,k)*k;
            double t=wis::atan2(dot(kruis(ap,pp),k),dot(ap,pp));
            if(!vol) {
                double lo=std::min(0.,Phi),hi=std::max(0.,Phi);
                double beste=t;
                for(double s2:{t-2*PI,t,t+2*PI}) if(s2>=lo && s2<=hi) beste=s2;
                if(beste<lo || beste>hi) beste=std::abs(t-lo)<std::abs(t-hi)?lo:hi;
                t=std::clamp(beste,lo,hi);
                if(capsule(wentel3(a0,k,lo),cd) || capsule(wentel3(a0,k,hi),cd)) return true;
            }
            return capsule(wentel3(a0,k,t),cd);
        }
        case 1: return capsule(a,cin);
        case 2: {
            double rho=wis::hypot(p[0],p[1]),hh=p[2]-z;
            if(hh<-m || hh>L+m) return false;
            double t=std::max(0.,hh),pr=t<rc?r-rc+std::sqrt(std::max(0.,rc*rc-(rc-t)*(rc-t))):r;
            return std::abs(rho-R)<=pr+m;
        }
        case 3: {
            double ax=dot(p,a);
            if(ax<tip-m || ax>top+m) return false;
            double perp=norm(p-ax*a),rr=tank>0?std::min(r,(ax-tip)*tank):r;
            return perp<=rr+m;
        }
        }
        return false;
    }
};

struct Ster {
    std::vector<Stuk> st;
    double hK=0;
    int nn=0;                 // cellen per as
    double g0=0,g0y=0;    // oorsprong van het rooster in x en y (verschillend: geen roosterlijn langs een diagonaal)
    std::vector<V3> cm;       // kapmiddelpunt per cel
    std::vector<double> cw;   // kaphoek per cel
    std::vector<std::vector<int>> over;
    std::vector<Boog> bogen;
    std::vector<P2> kruisp;    // gevonden kruispunten
    double eps=1e-12,epsf=1e-12,schaal=1;
    P2 tc{1,0},nc{0,1};
    bool toets=false;
    // Alleen voor de toetsuitvoer (WKERN_VEEGTOETS).
    double tijd_kruis=0,tijd_mars=0,tijd_snoei=0;
    size_t tel_cellen=0,tel_wissel=0;
    std::map<std::string,std::pair<size_t,size_t>> paartel;

    int cel(P2 q) const {
        int i=int(std::floor((q[0]-g0)/hK)),j=int(std::floor((q[1]-g0y)/hK));
        if(i<0 || j<0 || i>=nn || j>=nn) return -1;
        return j*nn+i;
    }
    void kandidaten(P2 a,P2 b,std::vector<int>& k) const {
        k.clear();
        double m=1e-9;
        int i0=int(std::floor((std::min(a[0],b[0])-m-g0)/hK)),i1=int(std::floor((std::max(a[0],b[0])+m-g0)/hK));
        int j0=int(std::floor((std::min(a[1],b[1])-m-g0y)/hK)),j1=int(std::floor((std::max(a[1],b[1])+m-g0y)/hK));
        for(int j=std::max(0,j0);j<=std::min(nn-1,j1);++j) for(int i=std::max(0,i0);i<=std::min(nn-1,i1);++i)
            for(int s:over[size_t(j*nn+i)]) k.push_back(s);
        std::stable_sort(k.begin(),k.end());
        k.erase(std::unique(k.begin(),k.end()),k.end());
    }
    bool g1(int a,int b) const {
        auto& A=st[size_t(a)];
        auto& B=st[size_t(b)];
        return (A.soort==1 && (A.eind[0]==b || A.eind[1]==b)) || (B.soort==1 && (B.eind[0]==a || B.eind[1]==a));
    }
    bool bij_kruis(P2 q) const {for(auto& x:kruisp) if(lengte(x-q)<1e-9) return true; return false;}
    // Laagste stuk in q; daarbinnen een boring: dan die boring.
    int minimum(P2 q,const std::vector<int>& k,double& z) const {
        int best=-1;
        z=ONEINDIG;
        for(int s:k) if(st[size_t(s)].binnen(q)) {
            double hv=st[size_t(s)].h(q);
            if(hv<z) {z=hv;best=s;}
        }
        if(best<0) return best;
        for(int s:k) if(st[size_t(s)].soort==4 && boorf(st[size_t(best)],st[size_t(s)],q)<0) return s;
        return best;
    }
    void kapvak(V3 m,double w,int& i0,int& i1,int& j0,int& j1) const;
    void rooster();
    void sporen();
    void spoor(int P,int Q,const std::vector<int>& cellen);
    void snoei(int P,int Q,const std::vector<P2>& keten,bool gesloten,bool xa,bool xb);
    void cirkels();
};

void Ster::kapvak(V3 m,double w,int& i0,int& i1,int& j0,int& j1) const {
    i0=0;j0=0;i1=nn-1;j1=nn-1;
    if(w>=PI/2+.4 || hoek3(m,{0,0,-1})<=w+.2) return;
    V3 x=loodrecht(m),y=kruis(m,x);
    double lo[2]={1e300,1e300},hi[2]={-1e300,-1e300};
    const int N=96;
    for(int i=0;i<=N;++i) {
        double t=2*PI*i/N;
        V3 u=wis::cos(w)*m+wis::sin(w)*(wis::cos(t)*x+wis::sin(t)*y);
        P2 q=kaartpunt(u);
        for(int k=0;k<2;++k) {lo[k]=std::min(lo[k],q[k]);hi[k]=std::max(hi[k],q[k]);}
    }
    P2 qm=kaartpunt(m);
    for(int k=0;k<2;++k) {lo[k]=std::min(lo[k],qm[k]);hi[k]=std::max(hi[k],qm[k]);}
    double marge=.002*(hi[0]-lo[0]+hi[1]-lo[1])+hK;
    i0=std::max(0,int(std::floor((lo[0]-marge-g0)/hK)));i1=std::min(nn-1,int(std::floor((hi[0]+marge-g0)/hK)));
    j0=std::max(0,int(std::floor((lo[1]-marge-g0y)/hK)));j1=std::min(nn-1,int(std::floor((hi[1]+marge-g0y)/hK)));
}

// ------------------------------------------------------------------ rooster en voorfilter
void Ster::rooster() {
    g0=-1-2.2371*hK;
    g0y=-1-2.6180*hK;
    nn=int(std::ceil((2+6*hK)/hK));
    const size_t N=size_t(nn)*size_t(nn);
    cm.resize(N);cw.resize(N);
    for(int j=0;j<nn;++j) for(int i=0;i<nn;++i) {
        P2 m{g0+(i+.5)*hK,g0y+(j+.5)*hK};
        V3 u=richting(m);
        double w=0;
        for(int k=0;k<4;++k) w=std::max(w,hoek3(u,richting({g0+(i+(k&1))*hK,g0y+(j+(k>>1))*hK})));
        cm[size_t(j*nn+i)]=u;cw[size_t(j*nn+i)]=1.02*w+1e-12;
    }
    std::vector<std::vector<std::pair<int,double>>> aanwezig(N);
    std::vector<double> boven(N,ONEINDIG);
    for(size_t s=0;s<st.size();++s) {
        V3 m; double w;
        kap(st[s],m,w);
        int i0,i1,j0,j1;
        kapvak(m,w,i0,i1,j0,j1);
        for(int j=j0;j<=j1;++j) for(int i=i0;i<=i1;++i) {
            size_t k=size_t(j*nn+i);
            double lo,up;
            if(!grenzen(st[s],cm[k],cw[k],lo,up)) continue;
            aanwezig[k].push_back({int(s),lo});
            boven[k]=std::min(boven[k],up);
        }
    }
    over.assign(N,{});
    const double tol=1e-9*schaal;
    for(size_t k=0;k<N;++k) for(auto& [s,lo]:aanwezig[k])
        if(st[size_t(s)].soort==4 || lo<=boven[k]+tol) over[k].push_back(s);
}

// ------------------------------------------------------------------ snijkrommen
void Ster::sporen() {
    // Paren per cel. In een cel met meer dan twee kandidaten worden de grenzen opnieuw bepaald op 4 x 4 deelcellen:
    // een punt van de snijkromme P = Q op de omhullende ligt in een deelcel waar P en Q allebei onder de bovengrens
    // blijven. Zo vallen paren weg die elkaar alleen onder een derde stuk snijden.
    std::map<std::pair<int,int>,std::vector<int>> paren;
    const double tol=1e-9*schaal;
    const int D=4;
    std::vector<std::pair<int,int>> celparen;
    std::vector<int> lev;
    std::vector<double> lo,up;
    std::vector<char> aan;
    auto voeg=[&](const std::vector<int>& o) {
        for(size_t a=0;a<o.size();++a) for(size_t b=a+1;b<o.size();++b) {
            int x=o[a],y=o[b];
            bool bx=st[size_t(x)].soort==4,by=st[size_t(y)].soort==4;
            if(bx && by) continue;
            if(g1(x,y)) continue;
            if(bx) std::swap(x,y);
            celparen.push_back({x,y});
        }
    };
    for(size_t k=0;k<over.size();++k) {
        auto& o=over[k];
        if(o.size()<2) continue;
        celparen.clear();
        if(o.size()==2) voeg(o);
        else {
            const int i=int(k)%nn,j=int(k)/nn;
            const double hs=hK/D;
            lo.resize(o.size());up.resize(o.size());aan.resize(o.size());
            for(int sj=0;sj<D;++sj) for(int si=0;si<D;++si) {
                const double x0=g0+i*hK+si*hs,y0=g0y+j*hK+sj*hs;
                V3 u=richting({x0+.5*hs,y0+.5*hs});
                double w=0;
                for(int c=0;c<4;++c) w=std::max(w,hoek3(u,richting({x0+(c&1)*hs,y0+(c>>1)*hs})));
                w=1.02*w+1e-12;
                double boven=ONEINDIG;
                for(size_t a=0;a<o.size();++a) {
                    aan[a]=grenzen(st[size_t(o[a])],u,w,lo[a],up[a]);
                    if(aan[a]) boven=std::min(boven,up[a]);
                }
                lev.clear();
                for(size_t a=0;a<o.size();++a)
                    if(aan[a] && (st[size_t(o[a])].soort==4 || lo[a]<=boven+tol)) lev.push_back(o[a]);
                voeg(lev);
            }
            std::stable_sort(celparen.begin(),celparen.end());
            celparen.erase(std::unique(celparen.begin(),celparen.end()),celparen.end());
        }
        for(auto& pq:celparen) paren[pq].push_back(int(k));
    }
    if(toets) std::fprintf(stderr,"ster: %zu stukken, %d x %d cellen, %zu paren\n",st.size(),nn,nn,paren.size());
    for(auto& [pq,cellen]:paren) spoor(pq.first,pq.second,cellen);
    if(toets) std::fprintf(stderr,"ster: kruispunten %.2f s, marching squares %.2f s (%zu cellen, %zu met tekenwissel), snoeien %.2f s\n",
                           tijd_kruis,tijd_mars,tel_cellen,tel_wissel,tijd_snoei);
    if(toets) for(auto& [k,v]:paartel) std::fprintf(stderr,"ster: paren %s: %zu paren, %zu cellen\n",k.c_str(),v.first,v.second);
}

// Punt op F = 0 bij koordepunt c, langs eenheidsnormaal n, binnen [-w, w].
template<class F> bool projecteer(F f,P2 c,P2 n,double w,P2& uit) {
    double fa=f(c-w*n),fb=f(c+w*n);
    auto g=[&](double t){return f(c+t*n);};
    if(std::isfinite(fa) && std::isfinite(fb) && (fa<0)!=(fb<0)) {
        uit=c+wortel(g,-w,w,fa,fb)*n;
        return true;
    }
    double f0=f(c);
    if(!std::isfinite(f0)) return false;
    if(f0==0) {uit=c;return true;}
    if(std::isfinite(fa) && (fa<0)!=(f0<0)) uit=c+wortel(g,-w,0.,fa,f0)*n;
    else if(std::isfinite(fb) && (fb<0)!=(f0<0)) uit=c+wortel(g,0.,w,f0,fb)*n;
    else return false;
    return true;
}

void Ster::spoor(int P,int Q,const std::vector<int>& cellen) {
    const Stuk& A=st[size_t(P)];
    const Stuk& B=st[size_t(Q)];
    const bool bz=B.soort==4;
    auto F=[&](P2 q){return bz?boorf(A,B,q):A.h(q)-B.h(q);};
    std::vector<int> in;
    for(int k:cellen) {
        int i=k%nn,j=k/nn;
        for(int b=-1;b<=1;++b) for(int a=-1;a<=1;++a) {
            int x=i+a,y=j+b;
            if(x>=0 && y>=0 && x<nn && y<nn) in.push_back(y*nn+x);
        }
    }
    std::stable_sort(in.begin(),in.end());
    in.erase(std::unique(in.begin(),in.end()),in.end());
    if(toets) {
        char sl[64];
        std::snprintf(sl,sizeof sl,"%d%s%s-%d%s%s",A.soort,A.band?"b":"",A.omloop?"o":"",B.soort,B.band?"b":"",B.omloop?"o":"");
        auto& pt=paartel[sl];
        pt.first+=1;pt.second+=in.size();
    }
    // Kruispunten: zadelpunten van F met waarde nul.
    auto tk=Klok_::now();
    std::vector<P2> xs;
    if(!bz) {
        const double tolX=1e-10*schaal;
        auto afgeleiden=[&](P2 m,double dd,double& f0,double& gx,double& gy,double& hxx,double& hyy,double& hxy) {
            f0=F(m);
            double a1=F(m+P2{dd,0}),a0=F(m-P2{dd,0}),b1=F(m+P2{0,dd}),b0=F(m-P2{0,dd});
            double c11=F(m+P2{dd,dd}),c01=F(m+P2{-dd,dd}),c10=F(m+P2{dd,-dd}),c00=F(m+P2{-dd,-dd});
            gx=(a1-a0)/(2*dd);gy=(b1-b0)/(2*dd);
            hxx=(a1-2*f0+a0)/(dd*dd);hyy=(b1-2*f0+b0)/(dd*dd);hxy=(c11-c01-c10+c00)/(4*dd*dd);
            return std::isfinite(f0+a1+a0+b1+b0+c11+c01+c10+c00);
        };
        for(int k:in) {
            int i=k%nn,j=k/nn;
            P2 m{g0+(i+.5)*hK,g0y+(j+.5)*hK};
            double f0,gx,gy,hxx,hyy,hxy;
            if(!afgeleiden(m,.25*hK,f0,gx,gy,hxx,hyy,hxy)) continue;
            double det=hxx*hyy-hxy*hxy;
            if(!(det<0)) continue;
            P2 x{m[0]-(hyy*gx-hxy*gy)/det,m[1]-(-hxy*gx+hxx*gy)/det};
            if(std::abs(x[0]-m[0])>.75*hK || std::abs(x[1]-m[1])>.75*hK) continue;
            // Newton op de exacte gradiënt van F (Hessiaan met centrale verschillen van die gradiënt): het
            // kruispunt ligt dan op afrondingsnauwkeurigheid vast, zodat de takken er glad uit vertrekken.
            auto G=[&](P2 q){P2 ga=A.dh(q),gb=B.dh(q); return P2{ga[0]-gb[0],ga[1]-gb[1]};};
            bool ok=false;
            double kleinste=ONEINDIG;
            for(int it=0;it<40;++it) {
                P2 g=G(x);
                const double e=1e-6*hK;
                P2 gx1=G(x+P2{e,0}),gx0=G(x-P2{e,0}),gy1=G(x+P2{0,e}),gy0=G(x-P2{0,e});
                if(!std::isfinite(g[0]+g[1]+gx1[0]+gx0[0]+gy1[0]+gy0[0]+gx1[1]+gx0[1]+gy1[1]+gy0[1])) break;
                double a=(gx1[0]-gx0[0])/(2*e),b=(gy1[0]-gy0[0])/(2*e),c=(gx1[1]-gx0[1])/(2*e),d=(gy1[1]-gy0[1])/(2*e);
                double dt=a*d-b*c;
                if(!(std::abs(dt)>0)) break;
                P2 stap{(d*g[0]-b*g[1])/dt,(-c*g[0]+a*g[1])/dt};
                x=x-stap;
                kleinste=std::min(kleinste,lengte(stap));
                if(lengte(stap)<1e-14) {ok=true;break;}
                if(lengte(x-m)>hK) break;
            }
            if(!ok && !(kleinste<1e-12)) continue;
            const double rand_=1e-9;
            if(x[0]<g0+i*hK-rand_ || x[0]>=g0+(i+1)*hK+rand_ || x[1]<g0y+j*hK-rand_ || x[1]>=g0y+(j+1)*hK+rand_) continue;
            if(!(std::abs(F(x))<=tolX)) continue;
            // Op een celgrens kan hetzelfde kruispunt vanuit twee cellen gevonden worden.
            bool dubbel=false;
            for(auto& y:xs) if(lengte(y-x)<1e-8) dubbel=true;
            if(dubbel) continue;
            xs.push_back(x);
            kruisp.push_back(x);
        }
    }
    tijd_kruis+=sinds(tk);
    auto tm=Klok_::now();
    const int ns=6;
    const double h=hK/ns;
    const long long NX=(long long)nn*ns+1;
    // F in een knoop van het deelrooster; deterministisch, dus gedeelde knopen van twee cellen zijn gelijk.
    auto knoop=[&](long long I,long long J) {return F({g0+double(I)*h,g0y+double(J)*h});};
    std::unordered_map<long long,int> ribpunt;
    std::vector<P2> punten;
    std::vector<char> iskruis;
    auto snijpunt=[&](long long I,long long J,int richting_)->int {
        long long key=(J*NX+I)*2+richting_;
        auto it=ribpunt.find(key);
        if(it!=ribpunt.end()) return it->second;
        P2 a{g0+double(I)*h,g0y+double(J)*h},b=a;
        b[size_t(richting_)]+=h;
        double fa=knoop(I,J),fb=richting_?knoop(I,J+1):knoop(I+1,J);
        double t=wortel([&](double t){return F(a+t*(b-a));},0.,1.,fa,fb);
        punten.push_back(a+t*(b-a));
        iskruis.push_back(0);
        int id=int(punten.size())-1;
        ribpunt.emplace(key,id);
        return id;
    };
    std::vector<std::array<int,2>> lijnen;
    // Blokken van 3 x 3 deelcellen rond elk kruispunt.
    std::unordered_map<long long,int> blok;
    for(size_t x=0;x<xs.size();++x) {
        long long I=(long long)std::floor((xs[x][0]-g0)/h),J=(long long)std::floor((xs[x][1]-g0y)/h);
        for(long long b=-1;b<=1;++b) for(long long a=-1;a<=1;++a) {
            long long key=(J+b)*NX+(I+a);
            if(blok.count(key)) weiger("ster: twee kruispunten te dicht bij elkaar");
            blok[key]=int(x);
        }
        punten.push_back(xs[x]);
        iskruis.push_back(1);
        int xid=int(punten.size())-1;
        int tel=0;
        auto rib=[&](long long I0,long long J0,int r) {
            double fa=knoop(I0,J0),fb=r?knoop(I0,J0+1):knoop(I0+1,J0);
            if(!std::isfinite(fa) || !std::isfinite(fb) || (fa>=0)==(fb>=0)) return;
            lijnen.push_back({xid,snijpunt(I0,J0,r)});
            ++tel;
        };
        for(long long t=-1;t<=1;++t) {
            rib(I+t,J-1,0);
            rib(I+t,J+2,0);
            rib(I-1,J+t,1);
            rib(I+2,J+t,1);
        }
        if(tel!=4) weiger("ster: kruispunt van snijkrommen niet op te lossen");
    }
    double v[ns+1][ns+1];
    for(int k:in) {
        long long ci=k%nn,cj=k/nn;
        bool pos=false,neg=false;
        for(int b=0;b<=ns;++b) for(int a=0;a<=ns;++a) {
            double f=knoop(ci*ns+a,cj*ns+b);
            v[b][a]=f;
            if(f>=0) pos=true;
            else if(f<0) neg=true;
        }
        ++tel_cellen;
        if(!(pos && neg)) continue;
        ++tel_wissel;
        for(long long J=cj*ns;J<cj*ns+ns;++J) for(long long I=ci*ns;I<ci*ns+ns;++I) {
            if(!blok.empty() && blok.count(J*NX+I)) continue;
            const long long a_=I-ci*ns,b_=J-cj*ns;
            double f[4]={v[b_][a_],v[b_][a_+1],v[b_+1][a_+1],v[b_+1][a_]};
            if(!std::isfinite(f[0]+f[1]+f[2]+f[3])) continue;
            bool s[4];
            for(int q=0;q<4;++q) s[q]=f[q]>=0;
            auto ribid=[&](int e) {
                switch(e) {
                case 0: return snijpunt(I,J,0);
                case 1: return snijpunt(I+1,J,1);
                case 2: return snijpunt(I,J+1,0);
                default: return snijpunt(I,J,1);
                }
            };
            bool wissel[4];
            int n=0;
            for(int e=0;e<4;++e) {wissel[e]=s[e]!=s[(e+1)%4]; if(wissel[e]) ++n;}
            if(n==0) continue;
            if(n==2) {
                int rib[2],m=0;
                for(int e=0;e<4;++e) if(wissel[e]) rib[m++]=ribid(e);
                lijnen.push_back({rib[0],rib[1]});
            } else {
                double fc=F({g0+(double(I)+.5)*h,g0y+(double(J)+.5)*h});
                if(!std::isfinite(fc)) continue;
                if((fc>=0)==s[0]) {lijnen.push_back({ribid(0),ribid(1)});lijnen.push_back({ribid(2),ribid(3)});}
                else {lijnen.push_back({ribid(3),ribid(0)});lijnen.push_back({ribid(1),ribid(2)});}
            }
        }
    }
    tijd_mars+=sinds(tm);
    if(lijnen.empty()) return;
    auto ts=Klok_::now();
    std::vector<std::vector<int>> buren(punten.size());
    for(size_t i=0;i<lijnen.size();++i) for(int e:lijnen[i]) buren[size_t(e)].push_back(int(i));
    std::vector<char> gebruikt(lijnen.size(),0);
    auto volg=[&](int start,int lijn,std::vector<int>& rij) {
        int p=start,l=lijn;
        while(l>=0 && !gebruikt[size_t(l)]) {
            gebruikt[size_t(l)]=1;
            int q=lijnen[size_t(l)][0]==p?lijnen[size_t(l)][1]:lijnen[size_t(l)][0];
            rij.push_back(q);
            p=q;
            if(buren[size_t(p)].size()!=2) break;
            int n=-1;
            for(int m:buren[size_t(p)]) if(!gebruikt[size_t(m)]) n=m;
            l=n;
        }
    };
    for(int ronde=0;ronde<2;++ronde) for(size_t p=0;p<punten.size();++p) {
        if(ronde==0 && buren[p].size()==2) continue;
        for(int l:buren[p]) if(!gebruikt[size_t(l)]) {
            std::vector<int> rij{int(p)};
            volg(int(p),l,rij);
            bool gesloten=ronde==1 && rij.size()>3 && rij.front()==rij.back();
            std::vector<P2> keten;
            for(int i:rij) keten.push_back(punten[size_t(i)]);
            if(gesloten) keten.pop_back();
            if(keten.size()>=2) snoei(P,Q,keten,gesloten,!gesloten && iskruis[size_t(rij.front())],
                                      !gesloten && iskruis[size_t(rij.back())]);
        }
    }
    tijd_snoei+=sinds(ts);
}

// Snoei een keten van P = Q (of van P op de rand van boring Q) tot de delen op de omhullende.
void Ster::snoei(int P,int Q,const std::vector<P2>& keten,bool gesloten,bool xa,bool xb) {
    const Stuk& A=st[size_t(P)];
    const Stuk& B=st[size_t(Q)];
    const bool bz=B.soort==4;
    auto F=[&](P2 q){return bz?boorf(A,B,q):A.h(q)-B.h(q);};
    std::vector<int> k;
    auto geldig=[&](P2 q) {
        if(in2(q,q)>1 || !A.binnen(q) || (!bz && !B.binnen(q))) return false;
        double z=A.h(q);
        for(int s:k) if(s!=P && s!=Q) {
            auto& S=st[size_t(s)];
            if(S.soort==4) {if(boorf(A,S,q)<-epsf) return false;}
            else if(S.binnen(q) && S.h(q)<z-eps) return false;
        }
        return true;
    };
    struct Stap {P2 p; int status; Gebeurtenis g;};
    const size_t n=keten.size(),m=gesloten?n:n-1;
    std::vector<std::vector<std::pair<Gebeurtenis,P2>>> gebeurt(m);
    std::vector<std::vector<int>> status(m);
    for(size_t i=0;i<m;++i) {
        P2 a=keten[i],b=keten[(i+1)%n];
        kandidaten(a,b,k);
        P2 d=b-a;
        double l=lengte(d);
        if(!(l>0)) {status[i]={0};continue;}
        P2 nrm{-d[1]/l,d[0]/l};
        const bool va=xa && i==0,vb=xb && i+1==m;
        auto gamma=[&](double s)->P2 {
            if(s<=0) return a;
            if(s>=1) return b;
            double w=.5*l;
            if(va) w=std::min(w,.6*s*l);
            if(vb) w=std::min(w,.6*(1-s)*l);
            P2 u;
            if(!projecteer(F,a+s*d,nrm,w,u)) {
                // Vlak bij een kruispunt zijn de takken rechte lijnen en F niet groter dan zijn ruis.
                if(((va || vb) && w<1e-7) || l<1e-10) return a+s*d;
                if(toets) {
                    V3 ua=richting(a),ub=richting(b);
                    std::fprintf(stderr,"ster: volgen P %d (soort %d) Q %d (soort %d) s %.6g w %.3g va %d vb %d n %zu i %zu "
                                 "a (%.6f, %.6f, %.6f) b (%.6f, %.6f, %.6f) F(a) %.3g F(b) %.3g F(m) %.3g\n",P,A.soort,Q,B.soort,s,w,
                                 int(va),int(vb),n,i,ua[0],ua[1],ua[2],ub[0],ub[1],ub[2],F(a),F(b),F(a+s*d));
                }
                weiger("ster: snijkromme niet te volgen");
            }
            return u;
        };
        std::vector<Gebeurtenis> g;
        auto kijk=[&](auto f,int soort,int wie,int welk) {
            double fa=f(a),fb=f(b);
            if(!std::isfinite(fa) || !std::isfinite(fb) || (fa<0)==(fb<0)) return;
            double s=wortel([&](double s){double v=f(gamma(s)); return std::isfinite(v)?v:(fa<0?1.:-1.);},0.,1.,fa,fb);
            g.push_back({s,soort,wie,welk});
        };
        kijk([&](P2 q){return 1-in2(q,q);},0,-1,0);
        kijk([&](P2 q){return in2(q,nc);},5,-1,0);
        auto domein=[&](int s) {
            auto& S=st[size_t(s)];
            kijk([&](P2 q){return S.rand(q);},1,s,0);
            for(int f:S.einden) kijk([&](P2 q){return S.eindf(f,q);},2,s,f);
        };
        domein(P);
        if(!bz) domein(Q);
        for(int s:k) if(s!=P && s!=Q) {
            auto& S=st[size_t(s)];
            if(S.soort==4) {kijk([&](P2 q){return boorf(A,S,q);},3,s,0);continue;}
            kijk([&](P2 q){return S.h(q)-A.h(q);},3,s,0);
            domein(s);
        }
        std::stable_sort(g.begin(),g.end(),[](auto& x,auto& y){return x.s<y.s;});
        std::vector<double> grens{0};
        for(auto& e:g) grens.push_back(e.s);
        grens.push_back(1);
        for(size_t j=0;j+1<grens.size();++j) {
            double s=.5*(grens[j]+grens[j+1]);
            status[i].push_back(grens[j+1]-grens[j]>0?geldig(gamma(s)):-1);
        }
        for(auto& e:g) gebeurt[i].push_back({e,gamma(e.s)});
    }
    std::vector<Stap> rij;
    for(size_t i=0;i<m;++i) {
        rij.push_back({keten[i],status[i][0],{0,i==0 && xa?4:-1,-1,0}});
        for(size_t j=0;j<gebeurt[i].size();++j)
            rij.push_back({gebeurt[i][j].second,status[i][j+1],gebeurt[i][j].first});
    }
    for(size_t i=0;i<rij.size();++i) if(rij[i].status<0) rij[i].status=i?rij[i-1].status:0;
    if(!gesloten) rij.push_back({keten.back(),0,{0,xb?4:-1,-1,0}});
    const size_t R=rij.size();
    auto nieuw=[&](std::vector<P2> pts,const Gebeurtenis& ga,const Gebeurtenis& gb) {
        if(A.omloop || B.omloop) weiger("ster: rand tussen twee delen van een omwentelingsspoor in de omhullende (G1-randen van een omloop ontbreken)");
        if(pts.size()<2) return;
        double lang=0;
        for(size_t i=0;i+1<pts.size();++i) lang+=lengte(pts[i+1]-pts[i]);
        if(lang<1e-7) return;
        bool xs[2]={ga.soort==4,gb.soort==4};
        const Gebeurtenis* ge[2]={&ga,&gb};
        for(int z=0;z<2;++z) {
            auto& e=*ge[z];
            P2 q=z?pts.back():pts.front();
            if(e.soort==1 || e.soort==2) {
                bool ok=false;
                if(bij_kruis(q)) {ok=true;xs[z]=true;}
                else if(e.soort==2 && e.wie>=0) {
                    auto& S=st[size_t(e.wie)];
                    if(S.soort==1 && S.band && (e.welk==BAND0 || e.welk==BAND1) && S.eind[e.welk==BAND0?0:1]>=0) ok=true;
                }
                if(!ok) {
                    if(toets) {
                        auto& W=st[size_t(e.wie>=0?e.wie:P)];
                        V3 u=richting(q);
                        std::fprintf(stderr,"ster: wand P %d (soort %d) Q %d (soort %d) gebeurtenis %d wie %d (soort %d) welk %d "
                                     "u (%.6f, %.6f, %.6f) hP %.9f hQ %.9f\n",P,A.soort,Q,B.soort,e.soort,e.wie,W.soort,e.welk,
                                     u[0],u[1],u[2],A.h(q),bz?0.:B.h(q));
                    }
                    weiger("ster: verticale wand van een baan in de omhullende");
                }
            }
        }
        Boog bo;
        bo.soort=bz?3:0;bo.P=P;bo.Q=Q;bo.p=std::move(pts);
        bo.xa=xs[0];bo.xb=xs[1];
        size_t mid=bo.p.size()/2;
        P2 t=bo.p[std::min(mid+1,bo.p.size()-1)]-bo.p[mid==bo.p.size()-1?mid-1:mid];
        P2 q=bo.p[mid];
        double l=lengte(t);
        P2 nl{-t[1]/l,t[0]/l};
        if(bo.p.size()==2 && !projecteer(F,.5*(bo.p[0]+bo.p[1]),nl,.5*l,q) && !projecteer(F,.5*(bo.p[0]+bo.p[1]),nl,2*l,q))
            weiger("ster: midden van een snijkromme");
        double f=F(q+1e-7*nl);
        if(!std::isfinite(f)) f=-F(q-1e-7*nl);
        if(bz) bo.links=f>0?P:Q;
        else bo.links=f>0?Q:P;
        bo.rechts=bo.links==P?Q:P;
        bogen.push_back(std::move(bo));
    };
    auto doorloop=[&](size_t start,bool rond) {
        std::vector<P2> pts;
        Gebeurtenis ga{};
        const size_t einde=rond?R:R;
        for(size_t k2=0;k2<=einde;++k2) {
            size_t i=rond?(start+k2)%R:k2;
            if(!rond && k2==R) break;
            bool aan=k2<R && rij[i].status && (rond || i+1<R);
            bool was=k2>0 && rij[rond?(i+R-1)%R:i-1].status;
            if(rond && k2==R) aan=false;
            if(!rond) {
                if(aan && i==0 && rij[0].g.soort!=4) weiger("ster: snijkromme loopt uit het rooster");
                if(was && !aan && i+1==R && rij[i].g.soort!=4) weiger("ster: snijkromme loopt uit het rooster");
            }
            if(aan && !was) {pts={rij[i].p};ga=rij[i].g;}
            else if(was && !aan) {pts.push_back(rij[i].p);nieuw(pts,ga,rij[i].g);pts.clear();}
            else if(aan) {
                pts.push_back(rij[i].p);
                if(rij[i].g.soort==5) {nieuw(pts,ga,rij[i].g);pts={rij[i].p};ga=rij[i].g;}
            }
        }
    };
    if(gesloten) {
        size_t start=R;
        for(size_t i=0;i<R;++i) if(rij[i].status!=rij[(i+R-1)%R].status) {start=i;break;}
        if(start==R) {
            if(!rij[0].status) return;
            // Volledig geldige lus: begin bij een snede, anders in drie stukken.
            size_t sn=R;
            for(size_t i=0;i<R;++i) if(rij[i].g.soort==5) {sn=i;break;}
            std::vector<P2> pts;
            if(sn<R) {
                Gebeurtenis ga=rij[sn].g;
                pts={rij[sn].p};
                for(size_t k2=1;k2<=R;++k2) {
                    size_t i=(sn+k2)%R;
                    pts.push_back(rij[i].p);
                    if(rij[i].g.soort==5) {nieuw(pts,ga,rij[i].g);pts={rij[i].p};ga=rij[i].g;}
                }
                return;
            }
            for(auto& r:rij) pts.push_back(r.p);
            size_t t1=pts.size()/3,t2=2*pts.size()/3;
            Gebeurtenis leeg{0,-1,-1,0};
            nieuw(std::vector<P2>(pts.begin(),pts.begin()+long(t1)+1),leeg,leeg);
            nieuw(std::vector<P2>(pts.begin()+long(t1),pts.begin()+long(t2)+1),leeg,leeg);
            std::vector<P2> laatste(pts.begin()+long(t2),pts.end());
            laatste.push_back(pts.front());
            nieuw(laatste,leeg,leeg);
            return;
        }
        doorloop(start,true);
        return;
    }
    doorloop(0,false);
}

// ------------------------------------------------------------------ G1-randen van de banden
void Ster::cirkels() {
    std::vector<int> k;
    for(size_t c=0;c<st.size();++c) {
        auto& L=st[c];
        if(L.soort!=1 || !L.band) continue;
        for(int e=0;e<2;++e) {
            int S=L.eind[e];
            if(S<0) continue;
            V3 re=e==0?L.r0:L.r1;
            V3 C=L.dc*L.e+L.Rc*re;
            double dist=norm(C);
            V3 g=(-1/dist)*C;
            V3 v=std::abs(dot(L.e,g))<.9?L.e:re;
            V3 gp=eenheid(v-dot(v,g)*g);
            double pm=wis::acos(std::min(1.,L.rt/dist));
            auto pt=[&](double psi){return C+(L.rt*wis::cos(psi))*g+(L.rt*wis::sin(psi))*gp;};
            auto xy=[&](double psi){return kaartpunt(pt(psi));};
            const int N=std::max(16,int(std::ceil(2*pm*L.rt/(dist*hK/6))));
            auto geldig=[&](double psi) {
                P2 q=xy(psi);
                if(in2(q,q)>1) return false;
                V3 X=pt(psi);
                double z=norm(X);
                for(int s:k) if(s!=int(c) && s!=S) {
                    auto& R=st[size_t(s)];
                    if(R.soort==4) {if(boorf3(R,X)<-epsf) return false;}
                    else if(R.binnen(q) && R.h(q)<z-eps) return false;
                }
                return true;
            };
            struct Stap {double psi; int status; int soort;};
            std::vector<Stap> rij;
            for(int i=0;i<N;++i) {
                double a=-pm+2*pm*i/N,b=-pm+2*pm*(i+1)/N;
                kandidaten(xy(a),xy(b),k);
                std::vector<std::pair<double,int>> g2;
                auto kijk=[&](auto f,int soort) {
                    double fa=f(a),fb=f(b);
                    if(!std::isfinite(fa) || !std::isfinite(fb) || (fa<0)==(fb<0)) return;
                    g2.push_back({wortel([&](double t){double v2=f(t); return std::isfinite(v2)?v2:(fa<0?1.:-1.);},a,b,fa,fb),soort});
                };
                kijk([&](double t){P2 q=xy(t); return 1-in2(q,q);},0);
                kijk([&](double t){return in2(xy(t),nc);},5);
                for(int s:k) if(s!=int(c) && s!=S) {
                    auto& R=st[size_t(s)];
                    if(R.soort==4) {kijk([&](double t){return boorf3(R,pt(t));},3);continue;}
                    kijk([&](double t){return R.h(xy(t))-norm(pt(t));},3);
                    kijk([&](double t){return R.rand(xy(t));},1);
                    for(int f:R.einden) kijk([&](double t){return R.eindf(f,xy(t));},2);
                }
                std::stable_sort(g2.begin(),g2.end());
                std::vector<double> grens{a};
                for(auto& x:g2) grens.push_back(x.first);
                grens.push_back(b);
                rij.push_back({a,geldig(.5*(grens[0]+grens[1])),-1});
                for(size_t j=0;j<g2.size();++j)
                    rij.push_back({g2[j].first,geldig(.5*(grens[j+1]+grens[j+2])),g2[j].second});
            }
            if(rij.front().status) weiger("ster: verticale wand aan het einde van een band");
            rij.push_back({pm,0,1});
            std::vector<double> psis;
            auto maak=[&]() {
                if(L.rt*(psis.back()-psis.front())<1e-7*dist) return;
                Boog bo;
                bo.soort=1;bo.P=int(c);bo.Q=S;bo.eind=e;
                for(double p:psis) bo.p.push_back(xy(p));
                if(bo.p.size()==2) bo.p.insert(bo.p.begin()+1,xy(.5*(psis[0]+psis[1])));
                size_t mid=bo.p.size()/2;
                P2 t=bo.p[std::min(mid+1,bo.p.size()-1)]-bo.p[mid-1];
                double l=lengte(t);
                P2 nl{-t[1]/l,t[0]/l},q=bo.p[mid];
                bool bandlinks=L.eindf(e==0?BAND0:BAND1,q+1e-7*nl)>0;
                bo.links=bandlinks?int(c):S;
                bo.rechts=bandlinks?S:int(c);
                bogen.push_back(std::move(bo));
            };
            for(size_t i=0;i<rij.size();++i) {
                bool aan=i+1<rij.size() && rij[i].status,was=i>0 && rij[i-1].status;
                if(aan && !was) psis={rij[i].psi};
                else if(was && !aan) {
                    if(rij[i].soort==1) weiger("ster: verticale wand aan het einde van een band");
                    psis.push_back(rij[i].psi);
                    maak();
                } else if(aan) {
                    psis.push_back(rij[i].psi);
                    if(rij[i].soort==5) {maak();psis={rij[i].psi};}
                }
            }
        }
    }
}

// Afstand van O tot een parallellogram p + s·u + t·v, (s, t) in [0, 1]².
double afstand_parallellogram(V3 p,V3 u,V3 v) {
    auto seg=[&](V3 a,V3 d){double dd=dot(d,d),t=dd>0?std::clamp(-dot(a,d)/dd,0.,1.):0; return norm(a+t*d);};
    double best=std::min({seg(p,u),seg(p,v),seg(p+u,v),seg(p+v,u)});
    V3 nv=kruis(u,v);
    double nn2=dot(nv,nv);
    if(nn2>0) {
        // voetpunt in het vlak
        double uu=dot(u,u),uv=dot(u,v),vv=dot(v,v),pu=-dot(p,u),pv=-dot(p,v),D=uu*vv-uv*uv;
        if(D>0) {
            double s=(pu*vv-pv*uv)/D,t=(pv*uu-pu*uv)/D;
            if(s>=0 && s<=1 && t>=0 && t<=1) best=std::min(best,norm(p+s*u+t*v));
        }
    }
    return best;
}

// Afstand van O tot de volle cilinder met as T + t·A, t in [0, L], en straal r.
double afstand_cilinder(V3 T,V3 A,double L,double r) {
    double t0=-dot(T,A),t=std::clamp(t0,0.,L);
    double rho=norm(T+t0*A),radiaal=std::max(0.,rho-r);
    return wis::hypot(t0-t,radiaal);
}

struct Gereedschap {
    int soort=0;             // 0 cilinder met voetronding, 1 vlakke cilinder, 2 boor
    V3 t0{},a{};              // punt en as in het raam van het pad
    double L=0,r=0,rc=0,tank=0;
};

}  // namespace

bool ster(Schil& s,const Json& o) {
    auto t0=std::chrono::steady_clock::now();
    const bool toets=omgeving_gezet("WKERN_VEEGTOETS");
    // De keten van vegen, buitenste eerst; alleen verschillen met een freesprogramma.
    std::vector<const Json*> vegen;
    const Json* w=&o;
    const Json* blok=nullptr;
    for(;;) {
        auto op=w->veld("bewerking");
        if(op && op->s!="verschil") return false;
        auto bw=w->veld("beweging");
        auto g=w->veld("gereedschap");
        auto ws=w->veld("werkstuk");
        if(!bw || !g || !ws || !is_soort(*bw,"pad")) return false;
        if(!is_soort(*g,"cilinder_met_voetronding") && !is_soort(*g,"cilinder") && !is_soort(*g,"boor")) return false;
        vegen.push_back(w);
        if(is_soort(*ws,"veeg")) {w=&(*ws)[1];continue;}
        if(!is_soort(*ws,"cilinder")) return false;
        blok=ws;
        break;
    }
    // Werkstuk: rechtopstaande cilinder. Alles wordt verschoven zodat het middelpunt O van de bodem in de
    // oorsprong ligt, en de uitkomst aan het eind terug (een starre beweging).
    const V3 b0=(*blok)[1].v3(),b1=(*blok)[2].v3()-b0;
    const double Rw=(*blok)[3].num();
    if(b1[0]!=0 || b1[1]!=0 || !(b1[2]>0) || !(Rw>0))
        weiger("ster: werkstuk moet een rechtopstaande cilinder zijn");
    const double Hw=b1[2],RB=wis::hypot(Rw,Hw),schaal=RB;
    const double tol=1e-12*schaal;

    Ster S;
    S.toets=toets;
    S.schaal=schaal;
    auto& st=S.st;
    std::vector<Baan> banen;
    struct Ring {double R,z; Gereedschap g; int baan;};
    std::vector<Ring> ringen;
    struct Duik {V3 tip; Gereedschap g;};
    std::vector<Duik> duiken;
    struct Boring {V3 a; double r,tip,top,tank; int baan;};
    std::vector<Boring> boringen;
    double rmin=ONEINDIG,cmax=0;

    for(const Json* v:vegen) {
        auto& j=*v->veld("gereedschap");
        Gereedschap G;
        V3 p0=j[1].v3(),p1=j[2].v3();
        G.t0=p0;G.L=norm(p1-p0);
        if(!(G.L>0)) weiger("ster: gereedschap zonder lengte");
        G.a=(1/G.L)*(p1-p0);
        G.r=j[3].num();
        if(is_soort(j,"cilinder_met_voetronding")) {G.soort=0;G.rc=j[4].num();}
        else if(is_soort(j,"cilinder")) G.soort=1;
        else {
            G.soort=2;
            double hoek=j[4].num()*PI/360;
            if(!(hoek>0 && hoek<PI/2)) weiger("ster: tophoek van de boor");
            G.tank=wis::tan(hoek);
        }
        if(!(G.r>0) || G.rc<0 || G.rc>G.r*(1+1e-12)) weiger("ster: maten van het gereedschap");
        const bool bol=G.soort==0 && std::abs(G.rc-G.r)<=1e-12*G.r;
        auto& m=*v->veld("beweging");
        if(m.size()<3) weiger("ster: leeg pad");
        V3 T=m[1].v3()-b0,A=G.a;  // de punt van de frees (p0 in zijn beschrijving) begint in het eerste punt van het pad
        for(size_t i=2;i<m.size();++i) {
            auto& mv=m[i];
            V3 T1=T,A1=A;
            bool schuif=is_soort(mv,"schuif");
            V3 dv{},k{};
            double hoek=0;
            if(schuif) {dv=mv[1].v3();T1=T+dv;}
            else if(is_soort(mv,"draai")) {
                V3 c=mv[1][0].v3()-b0;
                k=eenheid(mv[1][1].v3());
                hoek=mv[2].num()*PI/180;
                if(norm(c-dot(c,k)*k)>tol) weiger("ster: draaias niet door het middelpunt van de bodem van het werkstuk");
                T1=wentel3(T,k,hoek);A1=wentel3(A,k,hoek);
            } else weiger("ster: onbekende beweging in het pad");
            // Buiten de omhullende bol van het werkstuk: niets.
            // Een draaiing om een as door O behoudt de afstand tot O: de afstand van de volle cilinder om de as
            // (die elk gereedschap omvat) is dan exact; bij een schuifbeweging een ondergrens.
            double dmin=schuif?afstand_parallellogram(T,G.L*A,dv)-G.r:afstand_cilinder(T,A,G.L,G.r);
            if(dmin>=RB-tol) {T=T1;A=A1;continue;}
            const bool rechtop=norm(A-V3{0,0,1})<=1e-12;
            if(rechtop && std::min(T[2],T1[2])>=Hw-tol) {T=T1;A=A1;continue;}
            const bool radiaal=norm(kruis(A,eenheid(T)))<=1e-9 && dot(A,T)>0;
            if(bol && radiaal) {
                double cd=dot(T,A)+G.r;
                rmin=std::min(rmin,G.r);
                if(schuif) {
                    if(norm(kruis(dv,A))>1e-9*std::max(1.,norm(dv))) weiger("ster: bolfrees schuift niet langs zijn as");
                    double c1=dot(T1,A)+G.r;
                    Baan b;
                    b.soort=1;b.a=A;b.r=G.r;b.cin=std::min(cd,c1);b.top=std::max(cd,c1)-G.r+G.L;
                    banen.push_back(b);
                    Stuk p;
                    p.soort=0;p.c=b.cin*A;p.r=G.r;
                    st.push_back(p);
                    cmax=std::max(cmax,b.cin);
                } else {
                    V3 C0=cd*A;
                    double dc=dot(C0,k);
                    V3 Cp=C0-dc*k;
                    double Rc=norm(Cp);
                    Baan b;
                    b.soort=0;b.k=k;b.a0=A;b.Phi=hoek;b.vol=std::abs(hoek)>=2*PI-1e-12;b.cd=cd;b.r=G.r;b.top=cd-G.r+G.L;
                    banen.push_back(b);
                    cmax=std::max(cmax,cd);
                    if(Rc<=tol) {Stuk p; p.soort=0;p.c=C0;p.r=G.r; st.push_back(p);}
                    else {
                        Stuk p;
                        p.soort=1;p.rt=G.r;p.Rc=Rc;
                        V3 r0=(1/Rc)*Cp;
                        if(b.vol) {p.e=k;p.dc=dc;p.band=false;}
                        else {
                            if(std::abs(hoek)>=PI-1e-9) weiger("ster: draaiing van een bolfrees tussen 180 en 360 graden");
                            p.e=hoek>0?k:-1*k;
                            p.dc=dot(C0,p.e);
                            p.band=true;p.Phi=std::abs(hoek);p.r0=r0;p.r1=wentel3(r0,p.e,p.Phi);
                            Stuk e0,e1;
                            e0.soort=0;e0.c=C0;e0.r=G.r;
                            e1.soort=0;e1.c=p.dc*p.e+Rc*p.r1;e1.r=G.r;
                            p.eind[0]=int(st.size())+1;p.eind[1]=int(st.size())+2;
                            st.push_back(p);st.push_back(e0);st.push_back(e1);
                            T=T1;A=A1;
                            continue;
                        }
                        st.push_back(p);
                    }
                }
            } else if(rechtop && G.soort==0) {
                if(schuif && dv[0]==0 && dv[1]==0) {
                    duiken.push_back({T[2]<T1[2]?T:T1,G});
                } else if(!schuif && norm(k-V3{0,0,1})<=1e-12 && std::abs(hoek)>=2*PI-1e-12) {
                    double R=wis::hypot(T[0],T[1]);
                    Baan b;
                    b.soort=2;b.R=R;b.z=T[2];b.r=G.r;b.rc=G.rc;b.L=G.L;
                    banen.push_back(b);
                    ringen.push_back({R,T[2],G,int(banen.size())-1});
                } else weiger("ster: rechtopstaande frees: alleen volle omlopen om de z-as en verticale duiken");
            } else if((G.soort==1 || G.soort==2) && radiaal && schuif) {
                if(norm(kruis(dv,A))>1e-9*std::max(1.,norm(dv))) weiger("ster: boring niet langs de as");
                double ta=dot(T,A),tb=dot(T1,A);
                boringen.push_back({A,G.r,std::min(ta,tb),std::max(ta,tb)+G.L,G.soort==2?G.tank:0.,-1});
            } else if(bol) weiger("ster: bolfrees met een as die niet van het middelpunt weg wijst");
            else weiger("ster: beweging van dit gereedschap binnen het werkstuk niet ondersteund");
            T=T1;A=A1;
        }
    }
    // Duiken: binnen een omloop die in hetzelfde punt begint (een rechtopstaande frees wordt naar boven niet smaller).
    for(auto& d:duiken) {
        if(d.tip[2]+d.g.L<Hw-tol) weiger("ster: frees reikt bij een duik niet boven het werkstuk");
        bool binnen=false;
        for(auto& r:ringen) if(std::abs(wis::hypot(d.tip[0],d.tip[1])-r.R)<=tol && std::abs(d.tip[2]-r.z)<=tol &&
                               std::abs(r.g.r-d.g.r)<=tol && std::abs(r.g.rc-d.g.rc)<=tol) binnen=true;
        if(!binnen) weiger("ster: verticale duik zonder omloop op dezelfde plaats");
    }
    // Omlopen: per hoogte samengevoegd tot het spoor van overlappende ringen.
    std::stable_sort(ringen.begin(),ringen.end(),[](auto& x,auto& y){return x.z!=y.z?x.z<y.z:x.R<y.R;});
    for(size_t i=0;i<ringen.size();) {
        size_t j=i+1;
        while(j<ringen.size() && std::abs(ringen[j].z-ringen[i].z)<=tol && std::abs(ringen[j].g.r-ringen[i].g.r)<=tol &&
              std::abs(ringen[j].g.rc-ringen[i].g.rc)<=tol && ringen[j].R-ringen[j-1].R<=2*ringen[i].g.r+tol) ++j;
        const auto& G=ringen[i].g;
        double z=ringen[i].z,Rin=ringen[i].R,Ruit=ringen[j-1].R,f=G.r-G.rc;
        if(Rin-G.r<=tol) weiger("ster: omloop over de as");
        if(z<=tol) weiger("ster: omloop op de bodem");
        Stuk vl;
        vl.soort=2;vl.n={0,0,1};vl.d=z;vl.e={0,0,1};vl.lo=Rin-f;vl.hi=Ruit+f;vl.omloop=true;
        st.push_back(vl);
        if(G.rc>0) {
            Stuk bi,bu;
            bi.soort=1;bi.e={0,0,1};bi.dc=z+G.rc;bi.Rc=Rin-f;bi.rt=G.rc;bi.boog=-1;bi.omloop=true;
            bu=bi;bu.Rc=Ruit+f;bu.boog=1;
            st.push_back(bi);st.push_back(bu);
        }
        Stuk cw;
        cw.soort=3;cw.e={0,0,1};cw.a=Rin-G.r;cw.lo=z+G.rc;cw.hi=z+G.L;cw.omloop=true;
        st.push_back(cw);
        rmin=std::min(rmin,G.r);
        i=j;
    }
    // Randen van het werkstuk.
    {
        Stuk tv;
        tv.soort=2;tv.n={0,0,1};tv.d=Hw;
        st.push_back(tv);
        Stuk zc;
        zc.soort=3;zc.e={0,0,1};zc.a=Rw;
        st.push_back(zc);
    }
    // Bollen: dubbele weg, bollen binnen een torus of andere bol weg (een band verliest dan zijn eindbol).
    {
        const size_t N=st.size();
        std::vector<int> nieuw(N,-1),zelfde(N,-1);
        for(size_t i=0;i<N;++i) {
            if(st[i].soort!=0) continue;
            for(size_t j=0;j<i;++j) if(st[j].soort==0 && zelfde[j]<0 && norm(st[j].c-st[i].c)<=1e-9*schaal &&
                                         std::abs(st[j].r-st[i].r)<=tol) {zelfde[i]=int(j);break;}
        }
        std::vector<char> weg(N,0);
        for(size_t i=0;i<N;++i) {
            if(st[i].soort!=0 || zelfde[i]>=0) continue;
            const V3 c=st[i].c;
            const double r=st[i].r;
            for(size_t j=0;j<N && !weg[i];++j) {
                if(j==i) continue;
                auto& T=st[j];
                if(T.soort==0 && zelfde[j]<0 && norm(T.c-c)+r<=T.r+1e-9*schaal && (T.r>r+tol || j<i)) weg[i]=1;
                if(T.soort==1 && !T.boog) {
                    double ax=dot(c,T.e);
                    V3 pp=c-ax*T.e;
                    double rho=norm(pp);
                    // Een band (minder dan een halve omwenteling) bevat de bol alleen als die helemaal binnen zijn
                    // wig valt; zijn eigen eindbollen steken voor de helft buiten de wig.
                    if(T.band && (dot(c,kruis(T.e,T.r0))<r || dot(c,kruis(T.r1,T.e))<r)) continue;
                    if(wis::hypot(rho-T.Rc,ax-T.dc)+r<=T.rt+1e-9*schaal) weg[i]=1;
                }
            }
        }
        std::vector<Stuk> rest;
        for(size_t i=0;i<N;++i) {
            if(weg[i] || zelfde[i]>=0) continue;
            nieuw[i]=int(rest.size());
            rest.push_back(st[i]);
        }
        auto doel=[&](int i)->int {
            if(i<0) return -1;
            int k=zelfde[size_t(i)]>=0?zelfde[size_t(i)]:i;
            return weg[size_t(k)]?-1:nieuw[size_t(k)];
        };
        for(auto& p:rest) if(p.soort==1 && p.band) {p.eind[0]=doel(p.eind[0]);p.eind[1]=doel(p.eind[1]);}
        st.swap(rest);
    }
    for(auto& p:st) {
        p.maak_einden();
        if(p.soort==0 && norm(p.c)<=p.r+tol) weiger("ster: middelpunt van de bodem binnen een frees");
        if(p.soort==1 && wis::hypot(p.dc,p.Rc)<=p.rt+tol) weiger("ster: middelpunt van de bodem binnen een frees");
    }
    // Boringen: per as samengevoegd; de breedste reikt tot de omhullende.
    struct Groep {V3 a; std::vector<Boring> b; int stuk=-1;};
    std::vector<Groep> groepen;
    for(auto& b:boringen) {
        if(b.top<RB-tol) weiger("ster: boring reikt niet tot buiten het werkstuk");
        bool klaar=false;
        for(auto& g:groepen) if(norm(g.a-b.a)<=1e-9) {
            bool dubbel=false;
            for(auto& x:g.b) if(std::abs(x.r-b.r)<=tol && std::abs(x.tip-b.tip)<=tol && std::abs(x.tank-b.tank)<=1e-12) dubbel=true;
            if(!dubbel) g.b.push_back(b);
            klaar=true;
        }
        if(!klaar) groepen.push_back({b.a,{b},-1});
    }
    for(auto& g:groepen) {
        std::stable_sort(g.b.begin(),g.b.end(),[](auto& x,auto& y){return x.r>y.r;});
        for(size_t i=1;i<g.b.size();++i)
            if(!(g.b[i].r<g.b[i-1].r-tol) || !(g.b[i].tip<g.b[i-1].tip-tol)) weiger("ster: boringen op één as moeten smaller en dieper worden");
        for(auto& b:g.b) {
            Baan bn;
            bn.soort=3;bn.a=g.a;bn.r=b.r;bn.tip=b.tip;bn.top=b.top;bn.tank=b.tank;
            banen.push_back(bn);
        }
        Stuk z;
        z.soort=4;z.e=g.a;z.rb=g.b[0].r;z.lo=g.b[0].tip;
        if(g.b[0].tank>0) weiger("ster: boor zonder verzinking tot de omhullende");
        g.stuk=int(st.size());
        st.push_back(z);
        z.maak_einden();
    }
    for(size_t i=0;i<groepen.size();++i) for(size_t j=0;j<i;++j) {
        double hi_=wis::atan2(groepen[i].b[0].r,groepen[i].b[0].tip),hj=wis::atan2(groepen[j].b[0].r,groepen[j].b[0].tip);
        if(hoek3(groepen[i].a,groepen[j].a)<=hi_+hj) weiger("ster: boringen te dicht bij elkaar");
    }
    if(!(rmin<ONEINDIG) || !(cmax>0)) weiger("ster: geen frees die de omhullende vormt");
    double maxr=0;
    for(auto& g:groepen) maxr=std::max(maxr,g.b[0].r);
    S.eps=2e-14*schaal;
    S.epsf=2*std::max(maxr,1.)*S.eps;
    S.hK=std::min(.02,rmin/(16*cmax));

    // Snede door de pool: midden van de grootste opening tussen de lengten van de kenmerken (modulo 180 graden).
    {
        std::vector<std::pair<double,double>> iv;
        auto lengte_=[&](V3 u){return wis::atan2(u[1],u[0]);};
        auto voeg=[&](double l,double sp) {
            l=std::fmod(l,PI);
            if(l<0) l+=PI;
            iv.push_back({l-sp,l+sp});
            iv.push_back({l-sp+PI,l+sp+PI});
            iv.push_back({l-sp-PI,l+sp-PI});
        };
        for(auto& p:st) {
            if(p.soort==0 && wis::hypot(p.c[0],p.c[1])>tol) voeg(lengte_(p.c),0);
            if(p.soort==1 && p.band) {
                V3 rm=wentel3(p.r0,p.e,p.Phi/2);
                V3 Cm=p.dc*p.e+p.Rc*rm;
                if(wis::hypot(Cm[0],Cm[1])>tol) voeg(lengte_(Cm),0);
                if(std::abs(p.e[2])<1-1e-9) voeg(wis::atan2(p.e[0],-p.e[1]),0);
            }
            if(p.soort==4) {
                double bf=wis::atan2(p.rb,p.lo),lat=wis::asin(std::clamp(p.e[2],-1.,1.));
                double sp=std::abs(lat)+bf<PI/2-1e-6?wis::asin(std::min(1.,wis::sin(bf)/wis::cos(std::abs(lat)+bf))):PI;
                voeg(lengte_(p.e),1.05*sp);
            }
        }
        std::vector<double> pt;
        for(auto& [a,b]:iv) {pt.push_back(a);pt.push_back(b);}
        std::stable_sort(pt.begin(),pt.end());
        double beste=-1,keuze=PI/7;
        for(size_t i=0;i+1<pt.size();++i) {
            double m=.5*(pt[i]+pt[i+1]);
            if(m<0 || m>=PI) continue;
            bool vrij=true;
            for(auto& [a,b]:iv) if(m>a && m<b) {vrij=false;break;}
            if(vrij && pt[i+1]-pt[i]>beste) {beste=pt[i+1]-pt[i];keuze=m;}
        }
        // ook de middens tussen opeenvolgende kenmerken vermijden: neem het midden van de helft van de opening
        double lo_=keuze-beste/2,hi_=keuze+beste/2;
        keuze=lo_+.25*(hi_-lo_);
        S.tc={wis::cos(keuze),wis::sin(keuze)};
        S.nc={-S.tc[1],S.tc[0]};
        if(toets) std::fprintf(stderr,"ster: snede op %.6f graden\n",keuze*180/PI);
    }

    S.rooster();
    S.sporen();
    S.cirkels();
    auto& bg=S.bogen;
    if(toets) std::fprintf(stderr,"ster: %zu bogen, %zu kruispunten in %.2f s\n",bg.size(),S.kruisp.size(),
                           std::chrono::duration<double>(std::chrono::steady_clock::now()-t0).count());

    // -------------------------------------------------------------- knopen
    std::vector<Knoop> kn;
    std::unordered_map<long long,std::vector<int>> raster;
    const double ktol=1e-7,kcel=1e-6;
    double spreiding=0;
    auto knoop=[&](P2 p,V3 X)->int {
        long long i=(long long)std::floor(p[0]/kcel),jj=(long long)std::floor(p[1]/kcel);
        for(long long a=-1;a<=1;++a) for(long long b=-1;b<=1;++b) {
            auto it=raster.find((i+a)*1000003LL+(jj+b));
            if(it==raster.end()) continue;
            for(int v:it->second) if(lengte(kn[size_t(v)].p-p)<ktol) {
                spreiding=std::max(spreiding,lengte(kn[size_t(v)].p-p));
                auto& K=kn[size_t(v)];
                K.p=(1./(K.n+1))*(double(K.n)*K.p+p);
                K.X=(1./(K.n+1))*(double(K.n)*K.X+X);
                ++K.n;
                return v;
            }
        }
        kn.push_back({p,X,1});
        raster[i*1000003LL+jj].push_back(int(kn.size())-1);
        return int(kn.size())-1;
    };
    auto echt=[&](const Boog& g){return g.links>=0 && st[size_t(g.links)].soort!=4?g.links:g.rechts;};
    for(auto& g:bg) {
        int e=echt(g);
        g.va=knoop(g.p.front(),st[size_t(e)].punt(g.p.front()));
        g.vb=knoop(g.p.back(),st[size_t(e)].punt(g.p.back()));
    }
    std::vector<int> k;
    auto minimum=[&](P2 q,double& z) {
        S.kandidaten(q,q,k);
        int s2=S.minimum(q,k,z);
        if(s2<0) weiger("ster: geen stuk boven een richting");
        return s2;
    };
    auto echtmin=[&](P2 q) {
        S.kandidaten(q,q,k);
        double z;
        int best=-1;
        z=ONEINDIG;
        for(int s2:k) if(st[size_t(s2)].binnen(q)) {double hv=st[size_t(s2)].h(q); if(hv<z) {z=hv;best=s2;}}
        if(best<0) weiger("ster: geen stuk boven een richting");
        return best;
    };
    // Snede: eindpunten op de rand.
    for(double t:{-1.,1.}) {P2 q=t*S.tc; knoop(q,st[size_t(echtmin(q))].punt(q));}
    // Rand van het domein (de bodem).
    const size_t eersteRand=bg.size();
    {
        std::vector<std::pair<double,int>> op;
        for(size_t v=0;v<kn.size();++v) if(std::abs(lengte(kn[v].p)-1)<1e-9) op.push_back({wis::atan2(kn[v].p[1],kn[v].p[0]),int(v)});
        std::stable_sort(op.begin(),op.end());
        for(size_t i=0;i<op.size();++i) {
            auto [a,va]=op[i];
            auto [b,vb]=op[(i+1)%op.size()];
            if(i+1==op.size()) b+=2*PI;
            double z;
            int lab=minimum({wis::cos(.5*(a+b)),wis::sin(.5*(a+b))},z);
            Boog g;
            g.soort=2;g.P=lab;g.links=lab;g.rechts=-1;
            for(int q=0;q<=8;++q) {
                double t=a+(b-a)*q/8;
                P2 p{wis::cos(t),wis::sin(t)};
                g.p.push_back(p);
                double zz;
                int l2=minimum(p,zz);
                if(q>0 && q<8 && l2!=lab) weiger("ster: omhullende langs de bodem onvolledig");
            }
            g.va=va;g.vb=vb;
            bg.push_back(g);
        }
    }
    // Snede door de pool.
    {
        std::vector<std::pair<double,int>> op;
        for(size_t v=0;v<kn.size();++v) if(std::abs(in2(kn[v].p,S.nc))<1e-9 && lengte(kn[v].p)<=1+1e-9)
            op.push_back({in2(kn[v].p,S.tc),int(v)});
        std::stable_sort(op.begin(),op.end());
        for(size_t i=0;i+1<op.size();++i) {
            P2 a=kn[size_t(op[i].second)].p,e=kn[size_t(op[i+1].second)].p;
            double z;
            int lab=minimum(.5*(a+e),z);
            // Alleen een vlak dat rond de pool kan lopen (een stuk dat om de z-as symmetrisch is) wordt gesneden;
            // de andere vlakken blijven heel, zodat geen smalle repen naast de snede ontstaan.
            if(!om_z(st[size_t(lab)])) continue;
            for(int q=1;q<8;++q) {double zz; if(minimum(a+(q/8.)*(e-a),zz)!=lab) weiger("ster: snede kruist een rand buiten een knoop");}
            Boog g;
            g.soort=4;g.P=lab;g.links=lab;g.rechts=lab;g.p={a,e};
            g.va=op[i].second;g.vb=op[i+1].second;
            bg.push_back(g);
        }
    }
    if(toets) std::fprintf(stderr,"ster: %zu knopen, spreiding %.3g\n",kn.size(),spreiding);

    // -------------------------------------------------------------- vlakke graaf
    const size_t E=bg.size();
    auto richting_=[&](size_t hh)->double {
        const Boog& g=bg[hh/2];
        bool heen=hh%2==0;
        P2 v=heen?g.p.front():g.p.back();
        P2 w2=v;
        size_t n2=g.p.size();
        for(size_t i=1;i<n2;++i) {
            w2=heen?g.p[i]:g.p[n2-1-i];
            if(lengte(w2-v)>1e-6) break;
        }
        return wis::atan2(w2[1]-v[1],w2[0]-v[0]);
    };
    std::vector<std::vector<std::pair<double,size_t>>> uit(kn.size());
    for(size_t hh=0;hh<2*E;++hh) {
        const Boog& g=bg[hh/2];
        int v=hh%2==0?g.va:g.vb;
        uit[size_t(v)].push_back({richting_(hh),hh});
    }
    for(auto& u:uit) std::stable_sort(u.begin(),u.end());
    auto eindknoop=[&](size_t hh){const Boog& g=bg[hh/2]; return hh%2==0?g.vb:g.va;};
    auto linkslabel=[&](size_t hh){const Boog& g=bg[hh/2]; return hh%2==0?g.links:g.rechts;};
    std::vector<size_t> volgende(2*E);
    for(size_t hh=0;hh<2*E;++hh) {
        auto& u=uit[size_t(eindknoop(hh))];
        size_t t=hh^1,pos=u.size();
        for(size_t i=0;i<u.size();++i) if(u[i].second==t) pos=i;
        if(pos==u.size()) weiger("ster: graaf niet samenhangend");
        volgende[hh]=u[(pos+u.size()-1)%u.size()].second;
    }
    struct Cyclus {std::vector<size_t> h; int label; double opp; std::vector<P2> veelhoek;};
    std::vector<Cyclus> cycli;
    std::vector<char> bezocht(2*E,0);
    for(size_t h0=0;h0<2*E;++h0) if(!bezocht[h0]) {
        Cyclus cy;
        cy.label=linkslabel(h0);
        size_t hh=h0;
        while(!bezocht[hh]) {
            bezocht[hh]=1;
            if(linkslabel(hh)!=cy.label) {
                if(toets) {
                    size_t x=h0;
                    for(int q=0;q<40;++q) {
                        const Boog& g=bg[x/2];
                        P2 a=x%2?g.p.back():g.p.front(),e=x%2?g.p.front():g.p.back();
                        std::fprintf(stderr,"  h%zu soort %d P %d Q %d links %d  (%.9f,%.9f)->(%.9f,%.9f) kn %d->%d\n",x,g.soort,g.P,g.Q,
                                     linkslabel(x),a[0],a[1],e[0],e[1],x%2?g.vb:g.va,x%2?g.va:g.vb);
                        if(x==hh && q>0) break;
                        x=volgende[x];
                    }
                }
                weiger("ster: tegenstrijdige zijden van een cel");
            }
            cy.h.push_back(hh);
            const Boog& g=bg[hh/2];
            if(hh%2==0) for(size_t i=0;i+1<g.p.size();++i) cy.veelhoek.push_back(g.p[i]);
            else for(size_t i=g.p.size()-1;i>0;--i) cy.veelhoek.push_back(g.p[i]);
            hh=volgende[hh];
        }
        if(hh!=h0) weiger("ster: open cyclus in de graaf");
        double a=0;
        for(size_t i=0;i<cy.veelhoek.size();++i) a+=kr2(cy.veelhoek[i],cy.veelhoek[(i+1)%cy.veelhoek.size()]);
        cy.opp=a/2;
        cycli.push_back(std::move(cy));
    }
    std::vector<std::vector<size_t>> gaten(cycli.size());
    auto binnenveelhoek=[&](const std::vector<P2>& pg,P2 q) {
        bool in=false;
        for(size_t i=0,j2=pg.size()-1;i<pg.size();j2=i++)
            if((pg[i][1]>q[1])!=(pg[j2][1]>q[1]) &&
               q[0]<(pg[j2][0]-pg[i][0])*(q[1]-pg[i][1])/(pg[j2][1]-pg[i][1])+pg[i][0]) in=!in;
        return in;
    };
    for(size_t i=0;i<cycli.size();++i) {
        auto& cy=cycli[i];
        if(cy.label<0 || cy.opp>0) continue;
        size_t beste=cycli.size();
        for(size_t j2=0;j2<cycli.size();++j2) {
            auto& o2=cycli[j2];
            if(o2.label!=cy.label || !(o2.opp>0)) continue;
            if(!binnenveelhoek(o2.veelhoek,cy.veelhoek.front())) continue;
            if(beste==cycli.size() || o2.opp<cycli[beste].opp) beste=j2;
        }
        if(beste==cycli.size()) weiger("ster: gat zonder omringend vlak");
        gaten[beste].push_back(i);
    }

    // -------------------------------------------------------------- krommen
    auto punt3=[&](int v){return kn[size_t(v)].X;};
    std::vector<std::vector<Kromme>> delen(E);
    const double lmax=.3*rmin/cmax;
    for(size_t i=0;i<E;++i) {
        Boog& g=bg[i];
        auto& uitk=delen[i];
        if(g.soort==2) {
            const Stuk Sb=st[size_t(g.P)];
            P2 a=kn[size_t(g.va)].p,e=kn[size_t(g.vb)].p;
            double ta=wis::atan2(a[1],a[0]),te=wis::atan2(e[1],e[0]);
            while(te<=ta) te+=2*PI;
            uitk.push_back([Sb,ta,te](double t){double p=ta+t*(te-ta); return Sb.punt({wis::cos(p),wis::sin(p)});});
            continue;
        }
        if(g.soort==4) {
            const Stuk Sb=st[size_t(g.P)];
            P2 a=kn[size_t(g.va)].p,e=kn[size_t(g.vb)].p;
            uitk.push_back([Sb,a,e](double t){return Sb.punt(a+t*(e-a));});
            continue;
        }
        if(g.soort==1) {
            const Stuk& L=st[size_t(g.P)];
            V3 re=g.eind==0?L.r0:L.r1;
            V3 C=L.dc*L.e+L.Rc*re;
            V3 x=eenheid(-1*C),v=std::abs(dot(L.e,x))<.9?L.e:re,y=eenheid(v-dot(v,x)*x);
            auto hoek2=[&](int vv){V3 q=punt3(vv)-C; return wis::atan2(dot(q,y),dot(q,x));};
            double a=hoek2(g.va),e=hoek2(g.vb),r=L.rt;
            uitk.push_back([=](double t){double p=a+t*(e-a); return C+(r*wis::cos(p))*x+(r*wis::sin(p))*y;});
            continue;
        }
        std::vector<P2> p=g.p;
        p.front()=kn[size_t(g.va)].p;
        p.back()=kn[size_t(g.vb)].p;
        const Stuk A=st[size_t(g.P)];
        const Stuk B=st[size_t(g.Q)];
        const bool bz=B.soort==4;
        {
            std::vector<P2> q{p.front()};
            for(size_t k2=1;k2+1<p.size();++k2) if(lengte(p[k2]-q.back())>1e-7 && lengte(p[k2]-p.back())>1e-7) q.push_back(p[k2]);
            q.push_back(p.back());
            p.swap(q);
        }
        size_t i0=0;
        while(i0+1<p.size()) {
            size_t j2=i0+1;
            for(size_t k2=i0+2;k2<p.size();++k2) {
                P2 d=p[k2]-p[i0];
                double l=lengte(d);
                if(l>lmax) break;
                bool ok=true;
                for(size_t q=i0;q<k2 && ok;++q) {
                    P2 s2=p[q+1]-p[q];
                    double ls=lengte(s2);
                    if(ls>0 && in2(s2,d)<wis::cos(25*PI/180)*ls*l) ok=false;
                }
                if(!ok) break;
                j2=k2;
            }
            P2 a=p[i0],e=p[j2],d=e-a;
            double l=lengte(d),dev=0;
            for(size_t q=i0+1;q<j2;++q) dev=std::max(dev,std::abs(kr2(d,p[q]-a))/l);
            double w2=2*dev+.02*l+1e-12;
            P2 nrm{-d[1]/l,d[0]/l};
            bool xs=g.xa && i0==0,xe=g.xb && j2+1==p.size();
            auto projq=[A,B,bz,a,d,l,nrm,w2,xs,xe](double t)->P2 {
                auto F=[&](P2 q){return bz?boorf(A,B,q):A.h(q)-B.h(q);};
                double ww=w2;
                if(xs) ww=std::min(ww,.6*t*l);
                if(xe) ww=std::min(ww,.6*(1-t)*l);
                if(!(ww>1e-14)) return t<.5?a:a+d;
                const P2 c=a+t*d;
                if(!bz) {
                    // Newton langs de normaal met de exacte gradiënt; Brent alleen als dat niet lukt.
                    double sN=0,stap=1;
                    for(int it=0;it<10;++it) {
                        P2 q=c+sN*nrm,ga=A.dh(q),gb=B.dh(q);
                        double f=A.h(q)-B.h(q),df=(ga[0]-gb[0])*nrm[0]+(ga[1]-gb[1])*nrm[1];
                        if(!std::isfinite(f+df) || df==0) break;
                        stap=f/df;
                        sN-=stap;
                        if(!(std::abs(sN)<=ww)) break;
                        if(std::abs(stap)<=1e-15) return c+sN*nrm;
                    }
                    if(std::abs(sN)<=ww && std::abs(stap)<=1e-13) return c+sN*nrm;
                }
                P2 u;
                if(!projecteer(F,c,nrm,ww,u)) weiger("ster: rand van een cel niet te volgen");
                return u;
            };
            if(!xs && !xe) {
                uitk.push_back([A,projq](double t){return A.punt(projq(t));});
                i0=j2;
                continue;
            }
            // Binnen ~1e-8 van een kruispunt is F niet groter dan zijn afrondingsruis en zwerft de nulset. Daar
            // volgt de rand een kubische Hermite-boog: van het kruispunt (raaklijn langs de tak uit de Hessiaan)
            // tot het geprojecteerde punt op afstand 3e-5 (afgeleide met vier punten).
            struct Eind {bool aan=false; P2 p0{},m0{},p1{},m1{};};
            std::array<Eind,2> EH;
            const double th=std::min(.25,3e-5/l);
            auto G=[&](P2 q){P2 ga=A.dh(q),gb=B.dh(q); return P2{ga[0]-gb[0],ga[1]-gb[1]};};
            for(int z=0;z<2;++z) {
                if(!(z==0?xs:xe)) continue;
                const double tc=z==0?th:1-th,eps=th/4,ee=1e-6*S.hK;
                Eind& Z=EH[size_t(z)];
                Z.aan=true;
                Z.p0=z==0?a:a+d;
                Z.p1=projq(tc);
                Z.m1=(1/(12*eps))*((-1)*projq(tc+2*eps)+8*projq(tc+eps)+(-8)*projq(tc-eps)+projq(tc-2*eps));
                P2 gx1=G(Z.p0+P2{ee,0}),gx0=G(Z.p0-P2{ee,0}),gy1=G(Z.p0+P2{0,ee}),gy0=G(Z.p0-P2{0,ee});
                double Ah=(gx1[0]-gx0[0])/(2*ee),Ch=(gy1[1]-gy0[1])/(2*ee),Bh=.5*((gy1[0]-gy0[0])+(gx1[1]-gx0[1]))/(2*ee);
                // Takken: de richtingen v met v·Hv = 0. In de eigenbasis (l1 > 0 > l2) zijn dat
                // e1·sqrt(-l2) ± e2·sqrt(l1).
                const double mid=.5*(Ah+Ch),rad=wis::hypot(.5*(Ah-Ch),Bh),l1=mid+rad,l2=mid-rad;
                if(!(l1>0 && l2<0)) weiger("ster: kruispunt zonder twee takken");
                const double th0=.5*wis::atan2(2*Bh,Ah-Ch);
                const P2 e1{wis::cos(th0),wis::sin(th0)},e2{-wis::sin(th0),wis::cos(th0)};
                P2 r1=std::sqrt(-l2)*e1+std::sqrt(l1)*e2,r2=std::sqrt(-l2)*e1+(-std::sqrt(l1))*e2;
                r1=(1/lengte(r1))*r1;r2=(1/lengte(r2))*r2;
                P2 ch=z==0?Z.p1-Z.p0:Z.p0-Z.p1;
                P2 r=std::abs(in2(r1,ch))>=std::abs(in2(r2,ch))?r1:r2;
                if(in2(r,ch)<0) r=(-1)*r;
                if(in2(r,ch)<.9*lengte(ch)) weiger("ster: tak uit een kruispunt wijkt af van zijn raaklijn");
                Z.m0=(lengte(ch)/th)*r;
            }
            // Hermite-boog en projectie als aparte ribben: elk stuk is glad, zodat de kwadratuur snel convergeert.
            auto herm=[A,th](P2 P0,P2 M0,P2 P1,P2 M1)->Kromme {
                return [=](double s2) {
                    double s3=s2*s2*s2,ss=s2*s2;
                    return A.punt((2*s3-3*ss+1)*P0+((s3-2*ss+s2)*th)*M0+(-2*s3+3*ss)*P1+((s3-ss)*th)*M1);
                };
            };
            const double ta=EH[0].aan?th:0.,tb=EH[1].aan?1-th:1.;
            if(EH[0].aan) uitk.push_back(herm(EH[0].p0,EH[0].m0,EH[0].p1,EH[0].m1));
            uitk.push_back([A,projq,ta,tb](double t){return A.punt(projq(ta+t*(tb-ta)));});
            if(EH[1].aan) uitk.push_back(herm(EH[1].p1,EH[1].m1,EH[1].p0,EH[1].m0));
            i0=j2;
        }
    }
    if(toets) for(size_t i=0;i<E;++i) for(size_t j=0;j<delen[i].size();++j) for(double t:{0.,.5,1.}) {
        V3 X=delen[i][j](t);
        if(!std::isfinite(norm(X))) {
            auto& g=bg[i];
            std::fprintf(stderr,"ster: niet-eindig punt op boog %zu (soort %d, P %d soort %d, Q %d) deel %zu/%zu t %.1f, p (%.9f, %.9f) -> (%.9f, %.9f)\n",
                         i,g.soort,g.P,g.P>=0?st[size_t(g.P)].soort:-1,g.Q,j,delen[i].size(),t,g.p.front()[0],g.p.front()[1],g.p.back()[0],g.p.back()[1]);
        }
    }
    auto lus=[&](const std::vector<size_t>& hs) {
        Lus l;
        for(size_t hh:hs) {
            auto& d=delen[hh/2];
            if(hh%2==0) for(auto& f:d) l.push_back(f);
            else for(auto it=d.rbegin();it!=d.rend();++it) l.push_back(om(*it));
        }
        return l;
    };
    // -------------------------------------------------------------- vlakken van de omhullende
    size_t bovenvlakken=0;
    int bodem=-1;
    std::map<int,int> boorcyclus;
    for(size_t i=0;i<cycli.size();++i) {
        auto& cy=cycli[i];
        if(cy.label<0) {
            if(bodem>=0) weiger("ster: bodem in meer delen");
            bodem=int(i);
            continue;
        }
        if(!(cy.opp>0)) continue;
        const Stuk& P=st[size_t(cy.label)];
        if(P.soort==4) {
            if(boorcyclus.count(cy.label)) weiger("ster: voetafdruk van een boring in meer delen");
            if(!gaten[i].empty()) weiger("ster: voetafdruk van een boring met een eiland");
            boorcyclus[cy.label]=int(i);
            continue;
        }
        if(P.omloop) weiger("ster: voorbewerking zichtbaar in de omhullende (G1-randen van een omloop ontbreken)");
        std::vector<Lus> gat;
        for(size_t g2:gaten[i]) gat.push_back(lus(cycli[g2].h));
        if(P.soort==0) s.trim({"sphere",P.c,loodrecht(eenheid(P.c)),P.r,0},false,lus(cy.h),gat);
        else if(P.soort==1) s.trim(torus(P.dc*P.e,P.e,P.Rc,P.rt),false,lus(cy.h),gat);
        else if(P.soort==2) s.vlak(lus(cy.h),gat);
        else s.trim(cilinder({0,0,0},P.e,P.a),true,lus(cy.h),gat);
        ++bovenvlakken;
    }
    if(bodem<0) weiger("ster: bodem ontbreekt");
    s.vlak(lus(cycli[size_t(bodem)].h));
    // -------------------------------------------------------------- boringen
    for(auto& g:groepen) {
        auto it=boorcyclus.find(g.stuk);
        if(it==boorcyclus.end()) weiger("ster: boring raakt de omhullende niet");
        auto& cy=cycli[size_t(it->second)];
        const V3 a=g.a,w1=loodrecht(a),w2=kruis(a,w1);
        auto psi=[&](V3 X){return wis::atan2(dot(X,w2),dot(X,w1));};
        auto cirkelpunt=[&](double ax,double r,double p){return ax*a+(r*wis::cos(p))*w1+(r*wis::sin(p))*w2;};
        // De bodem ligt onder de omhullende.
        const double f1=g.b[0].tip,r1=g.b[0].r;
        for(int q=0;q<=32;++q) {
            V3 X=q<32?cirkelpunt(f1,r1,2*PI*q/32):f1*a;
            P2 qq=kaartpunt(X);
            double z;
            int lab=echtmin(qq);
            z=st[size_t(lab)].h(qq);
            if(!(norm(X)<z-1e-9*schaal)) weiger("ster: bodem van een boring snijdt de omhullende");
        }
        // Naadpunten: twee knopen van de voetafdruk, zo goed mogelijk tegenover elkaar.
        std::vector<int> kv;
        for(size_t hh:cy.h) kv.push_back(bg[hh/2].va==bg[hh/2].vb?bg[hh/2].va:(hh%2==0?bg[hh/2].va:bg[hh/2].vb));
        if(kv.size()<2) weiger("ster: voetafdruk van een boring zonder knopen");
        size_t ia=0,ib=1;
        double best=-1;
        for(size_t x=0;x<kv.size();++x) for(size_t y=x+1;y<kv.size();++y) {
            double dpsi=std::abs(std::remainder(psi(punt3(kv[x]))-psi(punt3(kv[y])),2*PI));
            if(dpsi>best) {best=dpsi;ia=x;ib=y;}
        }
        if(best<.5) weiger("ster: voetafdruk van een boring te klein");
        // Halve lussen van de voetafdruk: van naadpunt ia naar ib en terug, in de richting van de cyclus.
        std::vector<size_t> deel[2];
        int kant=0;
        for(size_t x=0;x<cy.h.size();++x) {
            size_t idx=(ia+x)%cy.h.size();
            if(idx==ib) kant=1;
            deel[kant].push_back(cy.h[idx]);
        }
        const double pa=psi(punt3(kv[ia])),pb=psi(punt3(kv[ib]));
        auto boog=[&](double ax,double r,double p0,double p1) {
            return Kromme([=](double t){double p=p0+t*(p1-p0); return ax*a+(r*wis::cos(p))*w1+(r*wis::sin(p))*w2;});
        };
        // psi loopt met de cyclus mee (tegen de klok in, van buiten gezien).
        double pb2=pb;
        while(pb2<=pa) pb2+=2*PI;
        double pa2=pa+2*PI;
        // Profiel: wanden en bodems van buiten naar binnen.
        double boven_r=r1,ax=f1;
        // bovenste wand
        for(int h2=0;h2<2;++h2) {
            Lus l=lus(deel[h2]);
            double van=h2==0?pa:pb2,tot=h2==0?pb2:pa2;
            V3 Xt=h2==0?punt3(kv[ib]):punt3(kv[ia]);
            V3 Xs=h2==0?punt3(kv[ia]):punt3(kv[ib]);
            l.push_back(lijn(Xt,cirkelpunt(f1,r1,tot)));
            l.push_back(boog(f1,r1,tot,van));
            l.push_back(lijn(cirkelpunt(f1,r1,van),Xs));
            s.trim(cilinder({0,0,0},a,r1),false,l);
        }
        for(size_t i=1;i<=g.b.size();++i) {
            const bool laatste=i==g.b.size();
            double rn=laatste?0:g.b[i].r;
            const Boring& vorige=g.b[i-1];
            // bodem op hoogte ax tussen rn en boven_r (bij een boor zonder volgende: kegel)
            if(laatste && vorige.tank>0) break;
            Lus buiten{boog(ax,boven_r,pa,pb2),boog(ax,boven_r,pb2,pa2)};
            if(rn>0) s.vlak(buiten,{{boog(ax,rn,pa2,pb2),boog(ax,rn,pb2,pa)}});
            else s.vlak(buiten);
            if(laatste) break;
            const Boring& b=g.b[i];
            double fc=b.tank>0?b.tip+b.r/b.tank:b.tip;
            if(fc>ax-tol) weiger("ster: punt van een boor boven de vorige bodem");
            for(int h2=0;h2<2;++h2) {
                double van=h2==0?pa:pb2,tot=h2==0?pb2:pa2;
                Lus l{boog(ax,rn,van,tot),lijn(cirkelpunt(ax,rn,tot),cirkelpunt(fc,rn,tot)),boog(fc,rn,tot,van),
                      lijn(cirkelpunt(fc,rn,van),cirkelpunt(ax,rn,van))};
                s.trim(cilinder({0,0,0},a,rn),false,l);
            }
            boven_r=rn;ax=fc;
            if(b.tank>0) {
                const bool eind=i+1==g.b.size();
                if(!eind) weiger("ster: boor met nog een boring eronder");
                V3 top=b.tip*a;
                for(int h2=0;h2<2;++h2) {
                    double van=h2==0?pa:pb2,tot=h2==0?pb2:pa2;
                    Lus l{boog(fc,rn,van,tot),lijn(cirkelpunt(fc,rn,tot),top),lijn(top,cirkelpunt(fc,rn,van))};
                    s.trim(kegel(fc*a,a,rn,wis::atan(b.tank)),false,l);
                }
                break;
            }
        }
    }
    // -------------------------------------------------------------- dekkingscontrole
    {
        std::vector<std::vector<int>> per(size_t(S.nn)*size_t(S.nn));
        for(size_t b=0;b<banen.size();++b) {
            auto& B=banen[b];
            V3 m{0,0,1};
            double wk=PI;
            if(B.soort==0) {
                if(B.vol) {
                    double el=wis::asin(std::clamp(dot(B.a0,B.k),-1.,1.));
                    m=B.k;wk=std::min(PI,PI/2-std::abs(el)+wis::asin(std::min(1.,B.r/B.cd))+.01);
                    if(el<0) m=-1*m;
                } else {
                    V3 am=wentel3(B.a0,B.k,B.Phi/2);
                    m=am;wk=hoek3(B.a0,am)+wis::asin(std::min(1.,B.r/B.cd))+.01;
                }
            } else if(B.soort==1) {m=B.a;wk=wis::asin(std::min(1.,B.r/B.cin))+.01;}
            else if(B.soort==3) {m=B.a;wk=wis::atan2(B.r,B.tip)+.01;}
            int i0,i1,j0,j1;
            S.kapvak(m,wk,i0,i1,j0,j1);
            for(int j=j0;j<=j1;++j) for(int i=i0;i<=i1;++i) {
                size_t c=size_t(j*S.nn+i);
                if(B.soort==2 || hoek3(S.cm[c],m)<=wk+S.cw[c]) per[c].push_back(int(b));
            }
        }
        size_t proeven=0;
        for(size_t i=0;i<cycli.size();++i) {
            auto& cy=cycli[i];
            if(cy.label<0 || st[size_t(cy.label)].soort==4) continue;
            const Stuk& P=st[size_t(cy.label)];
            size_t stap=std::max<size_t>(1,cy.veelhoek.size()/40);
            for(size_t q=0;q<cy.veelhoek.size();q+=stap) {
                P2 qq=cy.veelhoek[q];
                if(in2(qq,qq)>1) qq=(1/lengte(qq))*qq;
                V3 u=richting(qq);
                double G=P.hu(u);
                double uit_=ONEINDIG;
                if(u[2]>0) uit_=Hw/u[2];
                double rho=wis::hypot(u[0],u[1]);
                if(rho>0) uit_=std::min(uit_,Rw/rho);
                int c=S.cel(qq);
                if(c<0) continue;
                for(int j=0;j<16;++j) {
                    double r=G+(uit_-G)*(j+.5)/16;
                    V3 X=r*u;
                    bool ok=false;
                    for(int b:per[size_t(c)]) if(banen[size_t(b)].bevat(X)) {ok=true;break;}
                    ++proeven;
                    if(!ok) {
                        if(toets) std::fprintf(stderr,"ster: niet gedekt (%.6f, %.6f, %.6f)\n",X[0],X[1],X[2]);
                        weiger("ster: frezen nemen niet alles boven de omhullende weg (niet stervormig)");
                    }
                }
            }
        }
        if(toets) std::fprintf(stderr,"ster: dekking op %zu punten\n",proeven);
    }
    if(norm(b0)>0) {
        for(auto& p:s.punten) p=p+b0;
        for(auto& r:s.ribben) {auto f=r.f; r.f=[f,b0](double t){return f(t)+b0;};}
        for(auto& v:s.vlakken) v.d.c=v.d.c+b0;
    }
    if(toets) std::fprintf(stderr,"ster: %zu bovenvlakken, %zu vlakken, %zu ribben in %.2f s\n",bovenvlakken,
                           s.vlakken.size(),s.ribben.size(),
                           std::chrono::duration<double>(std::chrono::steady_clock::now()-t0).count());
    (void)eersteRand;
    return true;
}
}
