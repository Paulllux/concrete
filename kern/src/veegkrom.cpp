// Een lichaam met zes gekromde zijvlakken onder twee gekoppelde draaiingen.
//
// Het lichaam is het beeld van een doos [lo,hi] in drie parameters onder een
// gladde afbeelding Phi, zoals een tapse wormdraad (as, straal, fase). In het
// stelsel van het lichaam is de snelheid een affien veld V(p,t). Op een zijvlak
// met normaal n ligt een punt op de omhullende waar g = n.V = 0 (de
// karakteristiek). Per zijvlak met parameters (a,b) is de karakteristiek een
// grafiek a = X(b,t); over de tijd vormt ze bladen in (a,b,t). Op een ribbe raakt
// de omhullende waar de twee aangrenzende vlakken een tegengesteld teken van g
// hebben: die stukken vegen stroken. De achterkant in de beginstand (g < 0) en
// de voorkant in de eindstand (g > 0) sluiten de kandidaat.
//
// Elk blad, elke strook en elk begin- of eindstuk wordt een cel: een vierhoek
// waarvan elke zijde op een draagkromme ligt (het spoor van een blad op een
// rand van zijn vlak, de baan van een hoekpunt, een karakteristiek of een ribbe
// in de begin- of eindstand), een pool is, of een snede binnen hetzelfde blad.
// Waar een buurcel een hoek heeft op een gedeelde draagkromme, krijgt de zijde
// daar een extra hoekpunt, zodat gedeelde zijden precies passen. veegtrim
// begrenst de cellen met de diepte min_t afstand(M(t)^-1 x) als keuze.
#include "veegtrim.h"
#include <algorithm>
#include <array>
#include <cstdlib>
#include <iostream>
#include <map>
#include <memory>
#include <tuple>
#include "wis.h"

namespace wkern::lichaam {
namespace {
using Q = std::array<double,3>;

bool kromspoor() {static bool s=std::getenv("WKERN_KROMSPOOR")!=nullptr; return s;}

V3 wentel(V3 x,V3 as,double h) {
    double c=wis::cos(h);
    return c*x+wis::sin(h)*kruis(as,x)+((1-c)*dot(x,as))*as;
}

// x = R_B(l t) (A + R_A(k t)(p - A) - B) + B
struct Twee {
    V3 A,a,B,b;
    double k=0,l=0;
    V3 plaats(V3 p,double t) const {return wentel(A+wentel(p-A,a,k*t)-B,b,l*t)+B;}
    V3 terug(V3 x,double t) const {return wentel(wentel(x-B,b,-l*t)+B-A,a,-k*t)+A;}
    V3 richting(V3 n,double t) const {return wentel(wentel(n,a,k*t),b,l*t);}
};
// Snelheid in het lichaamsstelsel bij vaste t: k a x (p-A) + l c x (p - A + w).
struct Snelheid {
    V3 A,a,c,w;
    double k,l;
    V3 operator()(V3 p) const {return k*kruis(a,p-A)+l*kruis(c,p-A+w);}
};

// Een lichaam als beeld van een doos.
struct Lichaam6 {
    virtual ~Lichaam6()=default;
    Q lo{},hi{};
    virtual void raak(const Q& q,V3& x,V3 d[3]) const=0;  // punt en afgeleiden naar q
    virtual double afstand(V3 p) const=0;                  // < 0 binnen, ongeveer de afstand
    V3 punt(const Q& q) const {V3 x,d[3];raak(q,x,d);return x;}
};

// Tapse wormdraad (zie veegworm.cpp): as door P langs X, straal R0 + s tan(kegel)
// op afstand s langs de as, rechtse draad met stijging 1 per radiaal (na deling
// door L), trapezium met halve diepte H en flankhoek. q = (s, rho, sigma) met
// rho = r - R(s) en fase xi = s - theta = sigma (pi/2 - rho tan(flank)). De fase
// theta telt rechtsom X vanaf Z x X, met Z de z-as (of de y-as als X langs z ligt).
struct Draad : Lichaam6 {
    V3 P,X,e0,e1;
    double L=1,R0=0,k=0,H=0,T=0;
    void raak(const Q& q,V3& x,V3 d[3]) const override {
        const double s=q[0],rho=q[1],sig=q[2];
        const double r=R0+k*s+rho,w=PI/2-rho*T,th=s-sig*w;
        const double c=wis::cos(th),sn=wis::sin(th);
        const V3 er=c*e0+sn*e1,et=c*e1-sn*e0;
        x=P+L*(s*X+r*er);
        d[0]=L*(X+k*er+r*et);
        d[1]=L*(er+(r*sig*T)*et);
        d[2]=(-L*r*w)*et;
    }
    double afstand(V3 p) const override {
        const V3 d=(1/L)*(p-P);
        const double s=dot(d,X),y=dot(d,e0),z=dot(d,e1);
        const double r=wis::hypot(y,z),th=wis::atan2(z,y);
        const double rho=r-(R0+k*s);
        double xi=s-th;
        xi-=2*PI*std::floor((xi+PI)/(2*PI));
        const double cs=std::max(lo[0]-s,s-hi[0]);
        const double cr=(std::abs(rho)-H)/std::sqrt(1+k*k);
        const double sx=xi<0?-1.:1.;
        const double gn=std::sqrt((sx-T*k)*(sx-T*k)+1/(r*r)+T*T);
        const double cf=(std::abs(xi)-(PI/2-rho*T))/gn;
        return L*std::max({cs,cr,cf});
    }
};

std::shared_ptr<Draad> lees_draad(const Json& t) {
    if(!(t.size()==7 || t.size()==8)) weiger("worm: verwacht [as, bereik, straal, kegelhoek, halve diepte, flankhoek(, schaal)]");
    auto d=std::make_shared<Draad>();
    d->P=t[1][0].v3();
    if(!(norm(t[1][1].v3())>0)) weiger("worm: ongeldige as");
    d->X=eenheid(t[1][1].v3());
    V3 Z{0,0,1};
    if(std::abs(dot(Z,d->X))>.9) Z={0,1,0};
    Z=eenheid(Z-dot(Z,d->X)*d->X);
    d->e0=kruis(Z,d->X);
    d->e1=kruis(d->X,d->e0);
    d->L=t.size()>7?t[7].num():1.;
    if(!(d->L>0)) weiger("worm: ongeldige schaal");
    const double L=d->L;
    d->R0=t[3].num()/L;
    d->k=wis::tan(PI*t[4].num()/180);
    d->H=t[5].num()/L;
    d->T=wis::tan(PI*t[6].num()/180);
    d->lo={t[2][0].num()/L,-d->H,-1};
    d->hi={t[2][1].num()/L,d->H,1};
    if(!(d->hi[0]>d->lo[0] && d->H>0 && d->T>=0 && PI/2-d->H*d->T>0 && std::abs(t[4].num())<45))
        weiger("worm: ongeldige maten");
    // Het lichaam mag de as niet raken en niet over zichzelf vouwen.
    for(double s:{d->lo[0],d->hi[0]}) if(!(d->R0+d->k*s-d->H>0)) weiger("worm: draad raakt de as");
    if(!(2*(PI/2+d->H*d->T)<2*PI)) weiger("worm: windingen overlappen");
    return d;
}

template<class F> double los1(const F& f,double x,double h,double venster,const char* wat) {
    const double x0=x;
    double fx=f(x),d=0,dx=1e300;
    for(int it=0;it<40;++it) {
        if(it%3==0) {
            d=(f(x+h)-f(x-h))/(2*h);
            if(!(std::abs(d)>0)) weiger(std::string("kromme veeg: ")+wat+": afgeleide nul");
        }
        dx=fx/d;
        x-=dx;
        if(!(std::abs(x-x0)<=venster)) weiger(std::string("kromme veeg: ")+wat+" niet gevonden");
        fx=f(x);
        if(std::abs(dx)<=1e-15*(1+std::abs(x))) return x;
    }
    if(std::abs(dx)<=1e-11*(1+std::abs(x))) return x;
    weiger(std::string("kromme veeg: ")+wat+" convergeert niet");
}

template<class F> double halveer(const F& f,double l,double r) {
    const bool a=f(l)<0;
    for(int i=0;i<200;++i) {
        double m=.5*(l+r);
        if(m==l || m==r) break;
        if((f(m)<0)==a) l=m; else r=m;
    }
    return .5*(l+r);
}

struct Vlak6 {int k=0,zij=0,a=0,b=0;double sgn=1;};

// Een blad: een karakteristiek a = X(b,t) van een vlak over de tijd, op een rooster
// voortgezet over de hele rechthoek [b0,b1] x [t0,t1] (ook waar a buiten het vlak valt).
struct Blad {
    int f=-1,r=0;          // vlak, teken van dX/dt
    int nb=0,nt=0;
    std::vector<double> x; // (nt+1)*(nb+1)
    double ain=0,aout=0;   // zijde van binnenkomst en vertrek (a-waarde)
    int zin=-1,zuit=-1;    // die zijden als zijde van het vlak (1: a=a1, 3: a=a0)
};

enum Soort {T0,T1,IN,UIT,LEEG};
struct Stuk {double l,r;int lo,hi;};   // deelinterval van een blad in b

// Sleutel van een draagkromme: (soort, i, j, z).
// 0: spoor van blad j van vlak i op zijde z (parameter t)
// 1: baan van hoekpunt i (t)
// 2: karakteristiek van blad j van vlak i in stand z (b)
// 3: ribbe i in stand z (parameter langs de ribbe)
using Sleutel = std::array<int,4>;
const Sleutel GEEN{-1,0,0,0};

struct Zijde {
    Sleutel s=GEEN;
    std::function<double(double)> par;  // parameter op de draagkromme langs de zijde (0..1)
    std::vector<double> extra;          // ingevoegde hoekpunten (0..1)
};

struct Cel {
    std::function<V3(double,double)> f;     // zonder omkering
    std::function<V3(double,double)> n;     // normaal naar buiten (niet genormeerd)
    Zijde z[4];                              // v=0 (u 0..1), u=1 (v 0..1), v=1 (u 1..0), u=0 (v 1..0)
    bool vlak=false;                         // drager is een vlak
    bool vouw=false;                         // du x dv keert binnen de cel om
    std::string naam;
};

struct Krom {
    std::shared_ptr<const Lichaam6> L;
    Twee m;
    double t0=0,t1=0,S=1;
    std::array<Vlak6,6> vl;
    std::vector<Blad> bl;
    std::vector<std::vector<Stuk>> stukken;   // per blad

    Snelheid veld(double t) const {
        return {m.A,m.a,wentel(m.b,m.a,-m.k*t),wentel(m.A-m.B,m.a,-m.k*t),m.k,m.l};
    }
    double a0(int f) const {return L->lo[vl[f].a];}
    double a1(int f) const {return L->hi[vl[f].a];}
    double b0(int f) const {return L->lo[vl[f].b];}
    double b1(int f) const {return L->hi[vl[f].b];}
    Q qv(int f,double a,double b) const {
        Q q;
        q[vl[f].k]=vl[f].zij?L->hi[vl[f].k]:L->lo[vl[f].k];
        q[vl[f].a]=a;
        q[vl[f].b]=b;
        return q;
    }
    void normaal(int f,const Q& q,V3& x,V3& n) const {
        V3 d[3];
        L->raak(q,x,d);
        n=vl[f].sgn*eenheid(kruis(d[vl[f].a],d[vl[f].b]));
    }
    double g(int f,const Q& q,const Snelheid& V) const {
        V3 x,n;
        normaal(f,q,x,n);
        return dot(n,V(x));
    }
    double g(int f,double a,double b,const Snelheid& V) const {return g(f,qv(f,a,b),V);}

    // ------------------------------------------------------------ bladen
    double gok(const Blad& B,double b,double t) const {
        const int f=B.f;
        double u=(b-b0(f))/(b1(f)-b0(f))*B.nb,v=(t-t0)/(t1-t0)*B.nt;
        int j=std::clamp(int(std::floor(u)),0,B.nb-1),i=std::clamp(int(std::floor(v)),0,B.nt-1);
        u-=j;v-=i;
        auto X=[&](int ii,int jj){return B.x[size_t(ii*(B.nb+1)+jj)];};
        return (1-v)*((1-u)*X(i,j)+u*X(i,j+1))+v*((1-u)*X(i+1,j)+u*X(i+1,j+1));
    }
    double ha(int f) const {return 1e-6*(a1(f)-a0(f));}
    double hb(int f) const {return 1e-6*(b1(f)-b0(f));}
    double X(const Blad& B,double b,double t) const {
        const Snelheid V=veld(t);
        return los1([&](double a){return g(B.f,a,b,V);},gok(B,b,t),ha(B.f),.05*(a1(B.f)-a0(B.f)),"karakteristiek");
    }
    // Tijd waarop de karakteristiek bij b de zijde a = ac passeert.
    double Tz(const Blad& B,double ac,double b) const {
        // gok uit het rooster: de kolom bij b
        double vorig=gok(B,b,t0)-ac,best=t0;
        bool gevonden=false;
        for(int i=1;i<=B.nt && !gevonden;++i) {
            double t=t0+(t1-t0)*i/B.nt,nu=gok(B,b,t)-ac;
            if((vorig<0)!=(nu<0) || nu==0) {
                double tp=t-(t1-t0)/B.nt;
                best=nu==vorig?t:tp+(t-tp)*vorig/(vorig-nu);
                gevonden=true;
            }
            vorig=nu;
        }
        if(!gevonden) {
            // net buiten [t0,t1]: lineair doortrekken vanaf het dichtste eind
            const double ga=gok(B,b,t0)-ac,gb=gok(B,b,t1)-ac,sn=(gb-ga)/(t1-t0);
            if(std::abs(sn)>0) best=std::abs(ga)<std::abs(gb)?t0-ga/sn:t1-gb/sn;
        }
        return los1([&](double t){return g(B.f,ac,b,veld(t));},best,1e-7*(t1-t0),.1*(t1-t0),"doorgang");
    }
    // Plaats b op de zijde a = ac waar de karakteristiek op tijd t die zijde snijdt.
    double Bz(const Blad& B,double ac,double t,double gokb) const {
        const Snelheid V=veld(t);
        return los1([&](double b){return g(B.f,ac,b,V);},gokb,hb(B.f),.05*(b1(B.f)-b0(B.f)),"snijpunt met de rand");
    }

    void maak_bladen(int f) {
        const double A0=a0(f),A1=a1(f),B0=b0(f),B1=b1(f);
        const double ht=1e-6*(t1-t0);
        // Snelheden van de karakteristiek uit nullen op een grof rooster.
        double vt=0,vb=0;
        int nullen=0;
        for(int it=0;it<=32;++it) {
            const double t=t0+(t1-t0)*it/32;
            const Snelheid V=veld(t),Vm=veld(t-ht),Vp=veld(t+ht);
            for(int jb=0;jb<=8;++jb) {
                const double b=B0+(B1-B0)*jb/8;
                constexpr int N=256;
                double vorig=g(f,A0,b,V);
                for(int i=1;i<=N;++i) {
                    const double a=A0+(A1-A0)*i/N,nu=g(f,a,b,V);
                    if((vorig<0)!=(nu<0)) {
                        const double az=a-(A1-A0)/N*nu/(nu-vorig);
                        const double ga=(g(f,az+ha(f),b,V)-g(f,az-ha(f),b,V))/(2*ha(f));
                        const double gt=(g(f,az,b,Vp)-g(f,az,b,Vm))/(2*ht);
                        const double gb=(g(f,az,b+hb(f),V)-g(f,az,b-hb(f),V))/(2*hb(f));
                        if(!(std::abs(ga)>0)) weiger("kromme veeg: karakteristiek raakt een isolijn");
                        vt=std::max(vt,std::abs(gt/ga));
                        vb=std::max(vb,std::abs(gb/ga));
                        ++nullen;
                    }
                    vorig=nu;
                }
            }
        }
        if(!nullen) return;
        // Zaden op de middellijn, op een verlengd bereik in a.
        const double tm=(t0+t1)/2,bm=(B0+B1)/2;
        const double D=1.25*(vt*(t1-t0)/2+vb*(B1-B0)/2)+.05*(A1-A0);
        const Snelheid Vm=veld(tm);
        std::vector<double> zaad;
        {
            const int N=int(std::ceil((A1-A0+2*D)/(A1-A0)*400));
            double vorig=g(f,A0-D,bm,Vm);
            for(int i=1;i<=N;++i) {
                const double a=A0-D+(A1-A0+2*D)*i/N,nu=g(f,a,bm,Vm);
                if((vorig<0)!=(nu<0)) {
                    const double l=A0-D+(A1-A0+2*D)*(i-1)/N;
                    zaad.push_back(halveer([&](double x){return g(f,x,bm,Vm);},l,a));
                }
                vorig=nu;
            }
        }
        const int nb=16;
        const int nt=2*std::max(16,int(std::ceil(vt*(t1-t0)/(.02*(A1-A0))/2)));
        const size_t eerste=bl.size();
        for(double a:zaad) {
            Blad B;
            B.f=f;B.nb=nb;B.nt=nt;
            B.x.assign(size_t((nt+1)*(nb+1)),0);
            auto at=[&](int i,int j)->double&{return B.x[size_t(i*(nb+1)+j)];};
            const double ven=.05*(A1-A0);
            auto los=[&](double gk,double b,const Snelheid& V){
                return los1([&](double x){return g(f,x,b,V);},gk,ha(f),ven,"karakteristiek");
            };
            const int im=nt/2,jm=nb/2;
            std::vector<Snelheid> Vt;
            for(int i=0;i<=nt;++i) Vt.push_back(veld(t0+(t1-t0)*i/nt));
            at(im,jm)=los(a,bm,Vt[size_t(im)]);
            for(int s:{1,-1}) for(int i=im+s;i>=0 && i<=nt;i+=s) {
                const double gk=i==im+s?at(im,jm):2*at(i-s,jm)-at(i-2*s,jm);
                at(i,jm)=los(gk,bm,Vt[size_t(i)]);
            }
            for(int i=0;i<=nt;++i) for(int s:{1,-1}) for(int j=jm+s;j>=0 && j<=nb;j+=s) {
                double gk=j==jm+s?at(i,jm):2*at(i,j-s)-at(i,j-2*s);
                at(i,j)=los(gk,B0+(B1-B0)*j/nb,Vt[size_t(i)]);
            }
            // richting in de tijd
            int r=0;
            for(int j=0;j<=nb;++j) for(int i=0;i<nt;++i) {
                const double d=at(i+1,j)-at(i,j);
                const int s=d>1e-9*(A1-A0)?1:d< -1e-9*(A1-A0)?-1:0;
                if(s==0 || (r && s!=r)) weiger("kromme veeg: karakteristiek op vlak "+std::to_string(f)+" keert in de tijd");
                r=s;
            }
            B.r=r;
            B.ain=r<0?A1:A0;B.aout=r<0?A0:A1;
            B.zin=r<0?1:3;B.zuit=r<0?3:1;
            bl.push_back(std::move(B));
        }
        // Verschillende bladen blijven gescheiden.
        for(size_t i=eerste;i+1<bl.size();++i) for(size_t k=0;k<bl[i].x.size();++k)
            if(!(std::abs(bl[i].x[k]-bl[i+1].x[k])>1e-6*(A1-A0))) weiger("kromme veeg: twee karakteristieken vallen samen");
    }

    // Deelintervallen in b van een blad, met het soort onder- en bovengrens in t.
    void maak_stukken(size_t ib) {
        const Blad& B=bl[ib];
        const int f=B.f;
        const double A0=a0(f),A1=a1(f),B0=b0(f),B1=b1(f);
        constexpr int N=64;
        std::vector<double> bs,x0,x1;
        for(int j=0;j<=N;++j) {
            const double b=B0+(B1-B0)*j/N;
            bs.push_back(b);
            x0.push_back(X(B,b,t0));
            x1.push_back(X(B,b,t1));
        }
        std::vector<double> deel{B0,B1};
        for(int c=0;c<2;++c) for(double ac:{A0,A1}) {
            const auto& xs=c?x1:x0;
            const double tc=c?t1:t0;
            const Snelheid V=veld(tc);
            for(int j=0;j<N;++j) if((xs[size_t(j)]<ac)!=(xs[size_t(j)+1]<ac)) {
                const double l=bs[size_t(j)],r=bs[size_t(j)+1];
                const double gk=l+(r-l)*(ac-xs[size_t(j)])/(xs[size_t(j)+1]-xs[size_t(j)]);
                const double b=los1([&](double y){return g(f,ac,y,V);},gk,hb(f),r-l,"eind van een karakteristiek");
                if(b>B0 && b<B1) deel.push_back(b);
            }
        }
        std::stable_sort(deel.begin(),deel.end());
        std::vector<double> d2;
        for(double b:deel) if(d2.empty() || b-d2.back()>1e-12*(B1-B0)) d2.push_back(b);
        d2.back()=B1;
        const double pin=B.r*B.ain,puit=B.r*B.aout;
        std::vector<Stuk> st;
        for(size_t i=0;i+1<d2.size();++i) {
            const double bm=(d2[i]+d2[i+1])/2;
            const double p0=B.r*X(B,bm,t0),p1=B.r*X(B,bm,t1);
            if(p1<pin || p0>puit) continue;
            const int lo=p0>=pin?T0:IN,hi=p1<=puit?T1:UIT;
            if(!st.empty() && st.back().r==d2[i] && st.back().lo==lo && st.back().hi==hi) st.back().r=d2[i+1];
            else st.push_back({d2[i],d2[i+1],lo,hi});
        }
        stukken[ib]=st;
    }
    double ondergrens(const Blad& B,int soort,double b) const {return soort==T0?t0:Tz(B,B.ain,b);}
    double bovengrens(const Blad& B,int soort,double b) const {return soort==T1?t1:Tz(B,B.aout,b);}
};

// ------------------------------------------------------------ tuimelende diepte
struct Diepte {
    std::shared_ptr<const Lichaam6> L;
    Twee m;
    double t0,t1;
    static constexpr int N=512;
    std::vector<std::array<double,12>> R;   // M(t_i)^-1 als 3x3 en verschuiving
    void maak() {
        for(int i=0;i<=N;++i) {
            const double t=t0+(t1-t0)*i/N;
            const V3 o=m.terug({0,0,0},t);
            std::array<double,12> r{};
            for(int c=0;c<3;++c) {
                V3 e{0,0,0};e[c]=1;
                const V3 k=m.terug(e,t)-o;
                for(int j=0;j<3;++j) r[size_t(3*j+c)]=k[j];
            }
            for(int j=0;j<3;++j) r[size_t(9+j)]=o[j];
            R.push_back(r);
        }
    }
    double op(V3 x,int i) const {
        const auto& r=R[size_t(i)];
        V3 y{r[0]*x[0]+r[1]*x[1]+r[2]*x[2]+r[9],r[3]*x[0]+r[4]*x[1]+r[5]*x[2]+r[10],r[6]*x[0]+r[7]*x[1]+r[8]*x[2]+r[11]};
        return L->afstand(y);
    }
    double operator()(V3 x) const {
        std::vector<double> d(N+1);
        for(int i=0;i<=N;++i) d[size_t(i)]=op(x,i);
        double best=*std::min_element(d.begin(),d.end());
        for(int i=0;i<=N;++i) {
            if(!((i==0 || d[size_t(i)]<=d[size_t(i)-1]) && (i==N || d[size_t(i)]<=d[size_t(i)+1]))) continue;
            if(d[size_t(i)]>best+.05*S()) continue;
            double lo=t0+(t1-t0)*std::max(0,i-1)/N,hi=t0+(t1-t0)*std::min(N,i+1)/N;
            for(int k=0;k<50;++k) {
                double p=(2*lo+hi)/3,q=(lo+2*hi)/3;
                if(L->afstand(m.terug(x,p))<L->afstand(m.terug(x,q))) hi=q; else lo=p;
            }
            best=std::min(best,L->afstand(m.terug(x,(lo+hi)/2)));
        }
        return best;
    }
    double schaal=1;
    double S() const {return schaal;}
};
}

void krom_tuimel(Schil& schil,const Json& tool,const Json& bw) {
    auto K=std::make_shared<Krom>();
    Krom& W=*K;
    if(!is_soort(tool,"worm")) weiger("kromme veeg: gereedschap is geen worm");
    W.L=lees_draad(tool);
    if(bw.size()!=5) weiger("tuimeling vraagt twee assen");
    auto as=[&](const Json& j,V3& p,V3& r,double& k) {
        p=j[0].v3();
        if(!(norm(j[1].v3())>0)) weiger("tuimeling: ongeldige as");
        r=eenheid(j[1].v3());
        k=j[2].num();
    };
    as(bw[3],W.m.A,W.m.a,W.m.k);
    as(bw[4],W.m.B,W.m.b,W.m.l);
    W.t0=bw[1].num()*PI/180;
    W.t1=bw[2].num()*PI/180;
    if(!(W.t0<W.t1)) weiger("tuimeling: leeg hoekinterval");
    const Lichaam6& L=*W.L;
    const double t0=W.t0,t1=W.t1;
    // vlakken: 2k + zij, parameters de twee vrije assen in volgorde
    for(int k=0;k<3;++k) for(int zij=0;zij<2;++zij) {
        Vlak6 v;
        v.k=k;v.zij=zij;
        v.a=k==0?1:0;v.b=k==2?1:2;
        Q q;
        for(int i=0;i<3;++i) q[size_t(i)]=(L.lo[size_t(i)]+L.hi[size_t(i)])/2;
        q[size_t(k)]=zij?L.hi[size_t(k)]:L.lo[size_t(k)];
        V3 x,d[3];
        L.raak(q,x,d);
        v.sgn=dot(kruis(d[v.a],d[v.b]),(zij?1.:-1.)*d[k])>0?1:-1;
        W.vl[size_t(2*k+zij)]=v;
    }
    // schaal: omhullende doos van het geveegde lichaam
    {
        V3 lo{1e300,1e300,1e300},hi{-1e300,-1e300,-1e300};
        for(int it=0;it<=64;++it) for(int i=0;i<=4;++i) for(int j=0;j<=4;++j) for(int c=0;c<=4;++c) {
            if(i%4 && j%4 && c%4) continue;
            Q q{L.lo[0]+(L.hi[0]-L.lo[0])*i/4,L.lo[1]+(L.hi[1]-L.lo[1])*j/4,L.lo[2]+(L.hi[2]-L.lo[2])*c/4};
            V3 x=W.m.plaats(L.punt(q),t0+(t1-t0)*it/64);
            for(int a=0;a<3;++a){lo[a]=std::min(lo[a],x[a]);hi[a]=std::max(hi[a],x[a]);}
        }
        W.S=norm(hi-lo);
    }
    const double S=W.S;
    for(int f=0;f<6;++f) W.maak_bladen(f);
    W.stukken.resize(W.bl.size());
    for(size_t i=0;i<W.bl.size();++i) W.maak_stukken(i);
    if(kromspoor()) {
        std::cerr<<"kromme veeg: S="<<S<<", "<<W.bl.size()<<" bladen\n";
        for(size_t i=0;i<W.bl.size();++i) {
            std::cerr<<"  blad "<<i<<" vlak "<<W.bl[i].f<<" r "<<W.bl[i].r<<":";
            for(auto& s:W.stukken[i]) std::cerr<<" ["<<s.l<<","<<s.r<<" "<<s.lo<<"/"<<s.hi<<"]";
            std::cerr<<"\n";
        }
    }

    // ------------------------------------------------------------ ribben en hoekpunten
    struct Ribbe6 {int k1,z1,k2,z2,m;};
    std::vector<Ribbe6> ribben;
    std::map<std::array<int,4>,int> ribnr;
    for(int k1=0;k1<3;++k1) for(int k2=k1+1;k2<3;++k2) for(int z1=0;z1<2;++z1) for(int z2=0;z2<2;++z2) {
        ribnr[{k1,z1,k2,z2}]=int(ribben.size());
        ribnr[{k2,z2,k1,z1}]=int(ribben.size());
        ribben.push_back({k1,z1,k2,z2,3-k1-k2});
    }
    // ribbe langs zijde z van vlak f (0: b=b0, 1: a=a1, 2: b=b1, 3: a=a0)
    auto zijribbe=[&](int f,int z) {
        const auto& v=W.vl[size_t(f)];
        const int as2=(z==0||z==2)?v.b:v.a,zz=(z==1||z==2)?1:0;
        return ribnr.at({v.k,v.zij,as2,zz});
    };
    auto hoekpunt=[&](const Q& q) {
        int h=0;
        for(int i=0;i<3;++i) if(q[size_t(i)]>(L.lo[size_t(i)]+L.hi[size_t(i)])/2) h|=1<<i;
        return h;
    };

    // ------------------------------------------------------------ cellen
    std::vector<Cel> cellen;
    const double tt=t1-t0;
    auto plaats=[K](const Q& q,double t){return K->m.plaats(K->L->punt(q),t);};

    // Bladen: per stuk een cel, b = l + u (r - l), t = onder + v (boven - onder).
    for(size_t ib=0;ib<W.bl.size();++ib) {
        const int f=W.bl[ib].f;
        const double B0=W.b0(f),B1=W.b1(f);
        for(const Stuk& s:W.stukken[ib]) {
            Cel c;
            const size_t bi=ib;
            const Stuk st=s;
            auto tijd=[K,bi,st](double u,double v,double& b) {
                const Blad& B=K->bl[bi];
                b=st.l+u*(st.r-st.l);
                const double lo=K->ondergrens(B,st.lo,b),hi=K->bovengrens(B,st.hi,b);
                return lo+v*(hi-lo);
            };
            c.f=[K,bi,tijd](double u,double v) {
                double b;
                const double t=tijd(u,v,b);
                const Blad& B=K->bl[bi];
                return K->m.plaats(K->L->punt(K->qv(B.f,K->X(B,b,t),b)),t);
            };
            c.n=[K,bi,tijd](double u,double v) {
                double b;
                const double t=tijd(u,v,b);
                const Blad& B=K->bl[bi];
                V3 x,n;
                K->normaal(B.f,K->qv(B.f,K->X(B,b,t),b),x,n);
                return K->m.richting(n,t);
            };
            const int ib_=int(ib);
            // ondergrens en bovengrens: karakteristiek in de begin- of eindstand, of het
            // spoor op de eindzijde van het vlak (beide met parameter b)
            c.z[0]={s.lo==T0?Sleutel{2,f,ib_,0}:Sleutel{0,f,ib_,W.bl[ib].zin},[st](double w){return st.l+w*(st.r-st.l);},{}};
            c.z[2]={s.hi==T1?Sleutel{2,f,ib_,1}:Sleutel{0,f,ib_,W.bl[ib].zuit},[st](double w){return st.r+w*(st.l-st.r);},{}};
            auto knijp=[&](double b) {
                return std::abs(W.bovengrens(W.bl[ib],s.hi,b)-W.ondergrens(W.bl[ib],s.lo,b))<1e-9*tt;
            };
            if(s.r==B1) c.z[1]={{0,f,ib_,2},[tijd](double w){double b;return tijd(1,w,b);},{}};
            else if(knijp(s.r)) c.z[1].s={-2,0,0,0};
            if(s.l==B0) c.z[3]={{0,f,ib_,0},[tijd](double w){double b;return tijd(0,1-w,b);},{}};
            else if(knijp(s.l)) c.z[3].s={-2,0,0,0};
            c.naam="blad "+std::to_string(ib)+" vlak "+std::to_string(f)+" b "+std::to_string(s.l)+".."+std::to_string(s.r);
            cellen.push_back(std::move(c));
        }
    }

    // Sporen van de bladen op de zijden van hun vlak. Op een lange zijde (b vast)
    // is het spoor een functie van t; op een eindzijde (a vast) een functie t(b).
    struct Spoor {
        int blad,z;
        bool overt;        // p(t) op [s0,s1] in t, anders t(p) op [s0,s1] in p
        double s0,s1;
        Sleutel s;
        std::function<double(double)> y;
    };
    std::vector<std::vector<Spoor>> opribbe(ribben.size());
    for(size_t ib=0;ib<W.bl.size();++ib) {
        const Blad& B=W.bl[ib];
        const int f=B.f;
        const auto& st=W.stukken[ib];
        if(st.empty()) continue;
        const double B0=W.b0(f),B1=W.b1(f);
        for(int z=0;z<4;++z) {
            Spoor sp;
            sp.blad=int(ib);sp.z=z;sp.s={0,f,int(ib),z};
            const size_t bi=ib;
            if(z==0 || z==2) {
                const Stuk* s=nullptr;
                for(auto& x:st) if((z==0 && x.l==B0) || (z==2 && x.r==B1)) s=&x;
                if(!s) continue;
                const double b=z==0?B0:B1;
                sp.overt=true;
                sp.s0=W.ondergrens(B,s->lo,b);
                sp.s1=W.bovengrens(B,s->hi,b);
                if(!(sp.s1-sp.s0>1e-9*tt)) continue;
                sp.y=[K,bi,b](double t){return K->X(K->bl[bi],b,t);};
            } else {
                const bool in=z==B.zin;
                if(!in && z!=B.zuit) continue;
                double l=1e300,r=-1e300;
                for(auto& x:st) if((in && x.lo==IN) || (!in && x.hi==UIT)) {l=std::min(l,x.l);r=std::max(r,x.r);}
                if(!(r>l)) continue;
                for(auto& x:st) if(x.r>l && x.l<r && !((in && x.lo==IN) || (!in && x.hi==UIT)))
                    weiger("kromme veeg: spoor op de eindzijde van vlak "+std::to_string(f)+" niet samenhangend");
                const double ac=in?B.ain:B.aout;
                sp.overt=false;
                sp.s0=l;sp.s1=r;
                sp.y=[K,bi,ac](double b){return K->Tz(K->bl[bi],ac,b);};
            }
            opribbe[size_t(zijribbe(f,z))].push_back(sp);
        }
    }

    // Stroken langs de ribben: het gebied in (p,t) waar g1 en g2 een tegengesteld
    // teken hebben, in vakken tussen sporen. Met sporen p(t) in banden in t, met
    // sporen t(p) in banden in p.
    struct Vak {int lo,hi;double xa,xb;};
    for(size_t e=0;e<ribben.size();++e) {
        const auto& R=ribben[e];
        const int f1=2*R.k1+R.z1,f2=2*R.k2+R.z2,mm=R.m;
        const double P0=L.lo[size_t(mm)],P1=L.hi[size_t(mm)];
        Q basis{};
        basis[size_t(R.k1)]=R.z1?L.hi[size_t(R.k1)]:L.lo[size_t(R.k1)];
        basis[size_t(R.k2)]=R.z2?L.hi[size_t(R.k2)]:L.lo[size_t(R.k2)];
        auto qp=[basis,mm](double p){Q q=basis;q[size_t(mm)]=p;return q;};
        const int h0=hoekpunt(qp(P0)),h1=hoekpunt(qp(P1));
        const auto& sp=opribbe[e];
        bool overt=true;
        if(!sp.empty()) {
            overt=sp[0].overt;
            for(auto& x:sp) if(x.overt!=overt) weiger("kromme veeg: sporen van twee soorten op ribbe "+std::to_string(e));
        }
        const double X0=overt?t0:P0,X1=overt?t1:P1,Y0=overt?P0:t0,Y1=overt?P1:t1;
        const double tx=X1-X0;
        auto sil=[&](double x,double y) {
            const double t=overt?x:y,p=overt?y:x;
            const Snelheid V=W.veld(t);
            const Q q=qp(p);
            return W.g(f1,q,V)*W.g(f2,q,V)<0;
        };
        std::vector<double> ev{X0,X1};
        for(auto& s:sp) {ev.push_back(s.s0);ev.push_back(s.s1);}
        for(size_t i=0;i<sp.size();++i) for(size_t j=i+1;j<sp.size();++j) {
            if(W.bl[size_t(sp[i].blad)].f==W.bl[size_t(sp[j].blad)].f) continue;
            const double a=std::max(sp[i].s0,sp[j].s0),b=std::min(sp[i].s1,sp[j].s1);
            if(!(b>a)) continue;
            constexpr int M=64;
            auto d=[&](double x){return sp[i].y(x)-sp[j].y(x);};
            double vorig=d(a);
            for(int k=1;k<=M;++k) {
                const double x=a+(b-a)*k/M,nu=d(x);
                if((vorig<0)!=(nu<0)) ev.push_back(halveer(d,a+(b-a)*(k-1)/M,x));
                vorig=nu;
            }
        }
        std::stable_sort(ev.begin(),ev.end());
        std::vector<double> E;
        for(double x:ev) if(E.empty() || x-E.back()>1e-11*tx) E.push_back(x);
        E.back()=X1;
        std::vector<Vak> open,klaar;
        for(size_t i=0;i+1<E.size();++i) {
            const double xa=E[i],xb=E[i+1],xm=(xa+xb)/2;
            std::vector<std::pair<double,int>> rij{{Y0,-1},{Y1,-2}};
            for(size_t k=0;k<sp.size();++k)
                if(sp[k].s0<=xa+1e-11*tx && sp[k].s1>=xb-1e-11*tx) rij.push_back({sp[k].y(xm),int(k)});
            std::stable_sort(rij.begin(),rij.end());
            std::vector<Vak> nu;
            for(size_t k=0;k+1<rij.size();++k)
                if(sil(xm,(rij[k].first+rij[k+1].first)/2)) nu.push_back({rij[k].second,rij[k+1].second,xa,xb});
            std::vector<Vak> volgende;
            for(auto& o:nu) {
                bool verder=false;
                for(auto& x:open) if(x.lo==o.lo && x.hi==o.hi && x.xb==xa) {x.xb=xb;volgende.push_back(x);x.lo=-9;verder=true;break;}
                if(!verder) volgende.push_back(o);
            }
            for(auto& x:open) if(x.lo!=-9) klaar.push_back(x);
            open=volgende;
        }
        for(auto& x:open) klaar.push_back(x);
        for(auto& o:klaar) {
            Cel c;
            auto grens=[&](int id)->std::function<double(double)> {
                if(id==-1) return [Y0](double){return Y0;};
                if(id==-2) return [Y1](double){return Y1;};
                return sp[size_t(id)].y;
            };
            auto lo=grens(o.lo),hi=grens(o.hi);
            const double xa=o.xa,xb=o.xb;
            // (x,y) op het vak; horizontaal: v langs x (t), u langs y (p); verticaal omgekeerd
            auto xy=[lo,hi,xa,xb,overt](double u,double v,double& x) {
                const double s=overt?v:u,r=overt?u:v;
                x=xa+s*(xb-xa);
                const double a=lo(x);
                return a+r*(hi(x)-a);
            };
            auto pt=[xy,overt](double u,double v,double& t) {double x;const double y=xy(u,v,x);t=overt?x:y;return overt?y:x;};
            c.f=[K,pt,qp](double u,double v){double t;const double p=pt(u,v,t);return K->m.plaats(K->L->punt(qp(p)),t);};
            c.n=[K,pt,qp,f1,f2](double u,double v) {
                double t;
                const double p=pt(u,v,t);
                const Q q=qp(p);
                const Snelheid V=K->veld(t);
                V3 x,n1,n2;
                K->normaal(f1,q,x,n1);
                K->normaal(f2,q,x,n2);
                const double g1=dot(n1,V(x)),g2=dot(n2,V(x));
                return K->m.richting(std::abs(g2)*n1+std::abs(g1)*n2,t);
            };
            const int er=int(e);
            // sleutel van een grens in y en van een grens in x
            auto ygrens=[&](int id)->Sleutel {
                if(id>=0) return sp[size_t(id)].s;
                if(overt) return {1,id==-1?h0:h1,0,0};
                return {3,er,id==-1?0:1,0};
            };
            auto xgrens=[&](double x)->Sleutel {
                if(std::abs(hi(x)-lo(x))<=1e-9*(Y1-Y0)) return {-2,0,0,0};
                if(x==X0) return overt?Sleutel{3,er,0,0}:Sleutel{1,h0,0,0};
                if(x==X1) return overt?Sleutel{3,er,1,0}:Sleutel{1,h1,0,0};
                return GEEN;
            };
            // de parameter van een grens in y is x; van een grens in x is y
            auto xpar=[xa,xb](bool heen){return std::function<double(double)>([xa,xb,heen](double w){return heen?xa+w*(xb-xa):xb+w*(xa-xb);});};
            auto ypar=[lo,hi](double x,bool heen){return std::function<double(double)>([lo,hi,x,heen](double w){const double a=lo(x),b=hi(x);return heen?a+w*(b-a):b+w*(a-b);});};
            if(overt) {
                // v=0: x=xa (u heen), u=1: hi (v heen), v=1: x=xb (u terug), u=0: lo (v terug)
                c.z[0]={xgrens(xa),ypar(xa,true),{}};
                c.z[1]={ygrens(o.hi),xpar(true),{}};
                c.z[2]={xgrens(xb),ypar(xb,false),{}};
                c.z[3]={ygrens(o.lo),xpar(false),{}};
            } else {
                // v=0: lo (u heen), u=1: x=xb (v heen), v=1: hi (u terug), u=0: x=xa (v terug)
                c.z[0]={ygrens(o.lo),xpar(true),{}};
                c.z[1]={xgrens(xb),ypar(xb,true),{}};
                c.z[2]={ygrens(o.hi),xpar(false),{}};
                c.z[3]={xgrens(xa),ypar(xa,false),{}};
            }
            for(auto& z:c.z) if(z.s[0]<0) z.par=nullptr;
            c.naam="strook ribbe "+std::to_string(e)+" "+std::to_string(o.lo)+"/"+std::to_string(o.hi)+(overt?" t ":" p ")+std::to_string(xa)+".."+std::to_string(xb);
            cellen.push_back(std::move(c));
        }
    }

    // Begin- en eindstand: achterkant (g < 0) op t0, voorkant (g > 0) op t1.
    for(int cst=0;cst<2;++cst) {
        const double tc=cst?t1:t0;
        const Snelheid V=W.veld(tc);
        for(int f=0;f<6;++f) {
            const double A0=W.a0(f),A1=W.a1(f),B0=W.b0(f),B1=W.b1(f);
            struct Kar {int blad;double l,r;};
            std::vector<Kar> kar;
            for(size_t ib=0;ib<W.bl.size();++ib) {
                if(W.bl[ib].f!=f) continue;
                for(auto& s:W.stukken[ib]) {
                    if((cst==0 && s.lo!=T0) || (cst==1 && s.hi!=T1)) continue;
                    if(!kar.empty() && kar.back().blad==int(ib) && kar.back().r==s.l) kar.back().r=s.r;
                    else kar.push_back({int(ib),s.l,s.r});
                }
            }
            std::vector<double> br{B0,B1};
            for(auto& k:kar) {br.push_back(k.l);br.push_back(k.r);}
            std::stable_sort(br.begin(),br.end());
            std::vector<double> E;
            for(double b:br) if(E.empty() || b-E.back()>1e-12*(B1-B0)) E.push_back(b);
            E.back()=B1;
            struct Open {int lo,hi;double l,r;};
            std::vector<Open> open,klaar;
            for(size_t i=0;i+1<E.size();++i) {
                const double l=E[i],r=E[i+1],bm=(l+r)/2;
                std::vector<std::pair<double,int>> rij{{A0,-1},{A1,-2}};
                for(size_t k=0;k<kar.size();++k) if(kar[k].l<=l+1e-12*(B1-B0) && kar[k].r>=r-1e-12*(B1-B0))
                    rij.push_back({W.X(W.bl[size_t(kar[k].blad)],bm,tc),int(k)});
                std::stable_sort(rij.begin(),rij.end());
                std::vector<Open> nu;
                for(size_t k=0;k+1<rij.size();++k) {
                    const double am=(rij[k].first+rij[k+1].first)/2;
                    const double gv=W.g(f,am,bm,V);
                    if(cst==0?gv<0:gv>0) nu.push_back({rij[k].second,rij[k+1].second,l,r});
                }
                std::vector<Open> volgende;
                for(auto& o:nu) {
                    bool verder=false;
                    for(auto& x:open) if(x.lo==o.lo && x.hi==o.hi && x.r==l) {x.r=r;volgende.push_back(x);x.lo=-9;verder=true;break;}
                    if(!verder) volgende.push_back(o);
                }
                for(auto& x:open) if(x.lo!=-9) klaar.push_back(x);
                open=volgende;
            }
            for(auto& x:open) klaar.push_back(x);
            for(auto& o:klaar) {
                Cel c;
                auto grens=[&](int id)->std::function<double(double)> {
                    if(id==-1) return [A0](double){return A0;};
                    if(id==-2) return [A1](double){return A1;};
                    const size_t bi=size_t(kar[size_t(id)].blad);
                    return [K,bi,tc](double b){return K->X(K->bl[bi],b,tc);};
                };
                auto lo=grens(o.lo),hi=grens(o.hi);
                const double bl_=o.l,br_=o.r;
                auto ab=[lo,hi,bl_,br_](double u,double v,double& b){b=bl_+u*(br_-bl_);const double a=lo(b);return a+v*(hi(b)-a);};
                c.f=[K,ab,f,tc](double u,double v){double b;const double a=ab(u,v,b);return K->m.plaats(K->L->punt(K->qv(f,a,b)),tc);};
                c.n=[K,ab,f,tc](double u,double v){double b;const double a=ab(u,v,b);V3 x,n;K->normaal(f,K->qv(f,a,b),x,n);return K->m.richting(n,tc);};
                auto sleutel=[&](int id)->Sleutel {
                    if(id==-1) return {3,zijribbe(f,3),cst,0};
                    if(id==-2) return {3,zijribbe(f,1),cst,0};
                    return {2,f,kar[size_t(id)].blad,cst};
                };
                c.z[0]={sleutel(o.lo),[bl_,br_](double w){return bl_+w*(br_-bl_);},{}};
                c.z[2]={sleutel(o.hi),[bl_,br_](double w){return br_+w*(bl_-br_);},{}};
                auto breed=[&](double b){return std::abs(hi(b)-lo(b))>1e-9*(A1-A0);};
                if(o.r==B1) c.z[1]={{3,zijribbe(f,2),cst,0},[ab](double w){double b;return ab(1,w,b);},{}};
                else if(!breed(o.r)) c.z[1].s={-2,0,0,0};
                if(o.l==B0) c.z[3]={{3,zijribbe(f,0),cst,0},[ab](double w){double b;return ab(0,1-w,b);},{}};
                else if(!breed(o.l)) c.z[3].s={-2,0,0,0};
                {
                    // vlak als alle punten in het raakvlak van het midden liggen
                    const V3 m0=c.f(.5,.5),n0=eenheid(c.n(.5,.5));
                    bool vl=true;
                    for(int i=0;i<=4 && vl;++i) for(int j=0;j<=4 && vl;++j)
                        if(std::abs(dot(c.f(i/4.,j/4.)-m0,n0))>1e-12*S) vl=false;
                    c.vlak=vl;
                }
                c.naam=std::string(cst?"eind":"begin")+" vlak "+std::to_string(f)+" b "+std::to_string(o.l)+".."+std::to_string(o.r);
                cellen.push_back(std::move(c));
            }
        }
    }

    // ------------------------------------------------------------ vouwen, zin en hoekpunten op gedeelde zijden
    // Een vouw (keerribbe van de omhullende): du x dv keert om ten opzichte van de
    // normaal. Loopt de vouw als grafiek u = U(v) van v=0 naar v=1 (of v = V(u) van
    // u=0 naar u=1) door de cel, dan wordt de cel daar in twee cellen gedeeld.
    auto J=[](const Cel& c,double u,double v) {
        constexpr double h=1e-6;
        return dot(kruis(c.f(u+h,v)-c.f(u-h,v),c.f(u,v+h)-c.f(u,v-h)),c.n(u,v));
    };
    auto transponeer=[](const Cel& c) {
        Cel d=c;
        auto f=c.f,n=c.n;
        d.f=[f](double u,double v){return f(v,u);};
        d.n=[n](double u,double v){return n(v,u);};
        // zijden: v=0 (u heen) <- u=0 (v terug) omgekeerd, enz.
        auto om=[](Zijde z){if(z.par){auto p=z.par;z.par=[p](double w){return p(1-w);};}return z;};
        d.z[0]=om(c.z[3]);d.z[1]=om(c.z[2]);d.z[2]=om(c.z[1]);d.z[3]=om(c.z[0]);
        return d;
    };
    // De vouw als u = U(v) door Chebyshev-Lobatto-knopen; onwaar als dat niet past.
    auto vouwlijn=[&](const Cel& c,std::vector<double>& vk,std::vector<double>& uk) {
        constexpr int n=24,M=48;
        vk.clear();uk.clear();
        for(int k=0;k<=n;++k) {
            const double v=(1-wis::cos(PI*k/n))/2;
            std::vector<double> j(M+1);
            for(int i=0;i<=M;++i) j[size_t(i)]=J(c,double(i)/M,v);
            int wissel=0,plek=-1;
            for(int i=0;i<M;++i) if((j[size_t(i)]<0)!=(j[size_t(i)+1]<0)) {++wissel;plek=i;}
            if(wissel!=1) return false;
            vk.push_back(v);
            uk.push_back(halveer([&](double u){return J(c,u,v)*(j[0]<0?1:-1);},double(plek)/M,double(plek+1)/M));
        }
        return true;
    };
    {
        std::vector<Cel> nieuw;
        for(auto& c:cellen) {
            bool plus=false,min=false;
            for(int i=0;i<=8;++i) for(int j=0;j<=8;++j) {
                const double z=J(c,.02+.96*i/8,.02+.96*j/8);
                if(z>0) plus=true; else min=true;
            }
            if(!(plus && min)) {nieuw.push_back(c);continue;}
            // Standaard laat de cel de vouw in de lap, met de normaal naar buiten (Kandidaat::buiten):
            // de begrenzing sluit (eind van de keerribbe exact, bijna rakende krommen gezaaid).
            // Proefroute WKERN_KROMVOUW=deel: de cel gedeeld langs de keerribbe, zoals veegveelvlak;
            // die laat hier een open lus bij het eind van de keerribbe.
            const char* vkeus=std::getenv("WKERN_KROMVOUW");
            const std::string route=vkeus?vkeus:"heel";
            if(route!="deel") {Cel e=c;e.vouw=true;nieuw.push_back(e);continue;}
            std::vector<double> vk,uk;
            bool trans=false;
            Cel d=c;
            if(!vouwlijn(d,vk,uk)) {
                d=transponeer(c);
                trans=true;
                if(!vouwlijn(d,vk,uk)) weiger("kromme veeg: vouw in "+c.naam+" niet te ontleden");
            }
            (void)trans;
            auto U=[vk,uk](double v) {
                double teller=0,noemer=0;
                const size_t n=vk.size()-1;
                for(size_t k=0;k<=n;++k) {
                    if(v==vk[k]) return uk[k];
                    double w=(k%2?-1.:1.)/(v-vk[k]);
                    if(k==0 || k==n) w*=.5;
                    teller+=w*uk[k];noemer+=w;
                }
                return teller/noemer;
            };
            const double U0=uk.front(),U1=uk.back();
            for(int kant=0;kant<2;++kant) {
                Cel e=d;
                auto f=d.f,n=d.n;
                auto uu=[U,kant](double s,double v){const double w=U(v);return kant?w+s*(1-w):s*w;};
                e.f=[f,uu](double s,double v){return f(uu(s,v),v);};
                e.n=[n,uu](double s,double v){return n(uu(s,v),v);};
                auto deel=[](Zijde z,double a,double b) {
                    if(z.par){auto p=z.par;z.par=[p,a,b](double w){return p(a+w*(b-a));};}
                    return z;
                };
                // zijde 0 loopt over u (w = u), zijde 2 over 1-u
                if(kant==0) {
                    e.z[0]=deel(d.z[0],0,U0);
                    e.z[1]=Zijde{};
                    e.z[2]=deel(d.z[2],1-U1,1);
                } else {
                    e.z[0]=deel(d.z[0],U0,1);
                    e.z[2]=deel(d.z[2],0,1-U1);
                    e.z[3]=Zijde{};
                }
                e.naam=d.naam+(kant?" na vouw":" voor vouw");
                nieuw.push_back(e);
            }
        }
        cellen=std::move(nieuw);
    }
    for(auto& c:cellen) {
        constexpr double h=1e-5;
        V3 n=kruis(c.f(.5+h,.5)-c.f(.5-h,.5),c.f(.5,.5+h)-c.f(.5,.5-h));
        const double z=dot(n,c.n(.5,.5));
        if(!(std::abs(z)>0)) weiger("kromme veeg: ontaarde cel "+c.naam);
        if(c.vouw) continue;
        if(z<0) {
            auto f=c.f,nn=c.n;
            c.f=[f](double u,double v){return f(1-u,v);};
            c.n=[nn](double u,double v){return nn(1-u,v);};
            auto om=[](Zijde z){if(z.par){auto p=z.par;z.par=[p](double w){return p(1-w);};}return z;};
            Zijde z0=om(c.z[0]),z1=om(c.z[3]),z2=om(c.z[2]),z3=om(c.z[1]);
            c.z[0]=z0;c.z[1]=z1;c.z[2]=z2;c.z[3]=z3;
        }
        for(int i=0;i<=4;++i) for(int j=0;j<=4;++j) {
            const double u=.05+.9*i/4,v=.05+.9*j/4;
            V3 nn=kruis(c.f(u+h,v)-c.f(u-h,v),c.f(u,v+h)-c.f(u,v-h));
            if(!(dot(nn,c.n(u,v))>0)) weiger("kromme veeg: vouw in "+c.naam);
        }
    }
    std::map<Sleutel,std::vector<double>> hoeken;
    for(auto& c:cellen) for(auto& z:c.z) if(z.s[0]>=0) {
        hoeken[z.s].push_back(z.par(0));
        hoeken[z.s].push_back(z.par(1));
    }
    for(auto& [s,l]:hoeken) std::stable_sort(l.begin(),l.end());
    for(auto& c:cellen) for(auto& z:c.z) if(z.s[0]>=0) {
        const double p0=z.par(0),p1=z.par(1);
        const double schaal=std::max(1e-300,std::abs(p1-p0));
        for(double p:hoeken[z.s]) {
            if(!((p-p0)*(p1-p)>0)) continue;
            if(std::abs(p-p0)<1e-9*schaal || std::abs(p-p1)<1e-9*schaal) continue;
            z.extra.push_back(halveer([&](double x){return (z.par(x)-p)*(p1>p0?1:-1);},0,1));
        }
        std::stable_sort(z.extra.begin(),z.extra.end());
        std::vector<double> w;
        for(double x:z.extra) if(w.empty() ? x>1e-9 : x-w.back()>1e-9) w.push_back(x);
        while(!w.empty() && w.back()>1-1e-9) w.pop_back();
        z.extra=w;
    }

    // ------------------------------------------------------------ begrenzen
    Begrenzing b;
    b.schaal=S;
    for(auto& c:cellen) {
        Kandidaat k;
        k.f=c.f;
        k.naam=c.naam;
        bool extra=false;
        for(auto& z:c.z) if(!z.extra.empty()) extra=true;
        if(extra) {
            auto voeg=[&](V2 p){k.domein.push_back(p);};
            voeg({0,0});
            for(double w:c.z[0].extra) voeg({w,0});
            voeg({1,0});
            for(double w:c.z[1].extra) voeg({1,w});
            voeg({1,1});
            for(double w:c.z[2].extra) voeg({1-w,1});
            voeg({0,1});
            for(double w:c.z[3].extra) voeg({0,1-w});
        }
        if(c.vouw) {k.buiten=c.n;k.keerribbe=true;}
        if(c.vlak) {
            k.d=plat();
            k.d.c=c.f(.5,.5);
            k.d.as=eenheid(c.n(.5,.5));
        }
        b.lappen.push_back(std::move(k));
    }
    if(kromspoor()) {
        std::cerr<<"kromme veeg: "<<cellen.size()<<" cellen\n";
        for(auto& c:cellen) {
            std::cerr<<"  "<<c.naam<<" |";
            for(auto& z:c.z) {
                std::cerr<<" "<<z.s[0]<<","<<z.s[1]<<","<<z.s[2]<<","<<z.s[3]<<"+"<<z.extra.size();
                if(z.par) {std::cerr<<"["<<z.par(0);for(double w:z.extra) std::cerr<<" "<<z.par(w);std::cerr<<" "<<z.par(1)<<"]";}
            }
            std::cerr<<"\n";
        }
    }
    auto D=std::make_shared<Diepte>();
    D->L=W.L;D->m=W.m;D->t0=t0;D->t1=t1;D->schaal=S;
    D->maak();
    b.kies=[D,S](V3 x,int) {
        const double d=(*D)(x);
        if(d>-1e-9*S) return 1;
        if(d<-1e-6*S) return -1;
        return 0;
    };
    const size_t voor=schil.vlakken.size();
    begrens(schil,b);
    // De lappen zijn sterk scheef (de karakteristiek schuift bijna langs zichzelf): zie Vlak::scheef_net.
    for(size_t i=voor;i<schil.vlakken.size();++i) schil.vlakken[i].scheef_net=true;
}
}
