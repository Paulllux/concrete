// Een convex veelvlak tussen twee evenwijdige snijvlakken. Als het
// gemeenschappelijke draaipunt de top van de piramide is, beschrijft elke
// ribbe door de top een waaier. Het contact van een zijvlak is ook een
// rechte door de top. De zichtbaarheid is dan in één doorsnede op te lossen.
#include "veeglichaam.h"
#include <algorithm>
#include <memory>
#include "wis.h"

namespace wkern::lichaam {
namespace {
V3 wentel(V3 p,V3 n,double h) {
    return wis::cos(h)*p+wis::sin(h)*kruis(n,p)+((1-wis::cos(h))*dot(n,p))*n;
}
double richting(V2 p) {
    double h=wis::atan2(p[1],p[0]);
    return h<-PI/2?h+2*PI:h;
}
double lengte(V2 p) {return wis::hypot(p[0],p[1]);}

struct Omtrek {
    V3 O,Z,X,Y;
    double C,H,laag,hoog,kop,voet;
    V3 plaats(double s,V2 p) const {
        return O+(s*(C-H*p[1]))*(wis::cos(p[0])*X+wis::sin(p[0])*Y)+(s*(H+C*p[1]))*Z;
    }
    V2 normaliseer(V3 x) const {
        double a=dot(x,X),b=dot(x,Y),h=dot(x,Z),r=wis::hypot(a,b);
        return {wis::atan2(b,a),(C*h-H*r)/(C*r+H*h)};
    }
    // s = C rho + H z, u = C z - H rho. De beide eindkegels houden s
    // vast, de twee andere houden u resp. u/s vast.
    Drager eindvlak(double s) const {return kegel(O+(s*H)*Z,Z,s*C,-wis::atan(H/C));}
    Drager mantel(bool boven) const {
        double u=boven?kop:voet*hoog;
        return kegel(O+(hoog*H+C*u)*Z,Z,hoog*C-H*u,
                     boven?wis::atan(C/H):wis::atan((C-H*voet)/(H+C*voet)));
    }
};

struct Beweging2 {
    V3 A,B;
    double k,l;
    V3 plaats(V3 p,double t) const {return wentel(wentel(p,A,k*t),B,l*t);}
    V3 snelheid(double t) const {return k*A+l*wentel(B,A,-k*t);}
};

struct Piramide {
    Beweging2 baan;
    Omtrek w;
    V3 as;
    std::vector<V3> n;
    // Een vast punt op een ribbe of een bewegend punt op een vlak.
    // In het meedraaiende stelsel is v=omega x p. Uit n.p=n.v=0
    // volgt dat p de projectie van omega op het raakvlak volgt.
    V3 straal(int i,int j,double t) const {
        V3 v;
        if(j>=0) v=kruis(n[i],n[j]);
        else {
            auto a=baan.snelheid(t);
            v=a-dot(a,n[i])*n[i];
        }
        if(norm(v)<1e-12) weiger("gekoppelde draaiingen: heel zijvlak stationair");
        return (dot(v,as)>0?1.:-1.)*eenheid(v);
    }
    bool kandidaat(int i,int j,double t) const {
        V3 p=straal(i,j,t);
        for(size_t m=0;m<n.size();++m)
            if(int(m)!=i && int(m)!=j && dot(n[m],p)>0) return false;
        V3 a=baan.snelheid(t);
        if(j>=0) {
            V3 v=kruis(a,p);
            if(dot(v,n[i])*dot(v,n[j])>0) return false;
        } else {
            // De tweede afgeleide van de vlakvergelijking bij vast
            // wereldpunt moet positief zijn voor een buitenomhullende.
            V3 da=kruis(a,baan.k*baan.A);
            if(dot(p,kruis(a,kruis(a,n[i]))+kruis(da,n[i]))<=0) return false;
        }
        V3 x=baan.plaats(p,t);
        auto q=w.normaliseer(x);
        return dot(w.X,x)>0 && q[1]>=w.voet;
    }
    // Onafhankelijke insluitingstoets voor richtingen op de doorsnede.
    // Begrens de teruggetrokken eenheidsvector op het hele tijdinterval.
    // Beide rotaties samen geven |q''| <= (|k|+|l|)^2.
    bool bevat(V3 x,double a,double b) const {
        double t=(a+b)/2,h=(b-a)/2;
        auto q=wentel(wentel(x,baan.B,-baan.l*t),baan.A,-baan.k*t);
        auto dq=kruis(q,baan.snelheid(t));
        double m=(std::abs(baan.k)+std::abs(baan.l))*h;
        bool binnen=true;
        for(auto v:n) {
            double r=dot(v,q);
            if(r>std::abs(dot(v,dq))*h+.5*m*m+1e-14) return false;
            if(r>0) binnen=false;
        }
        return binnen || h<1e-12 || bevat(x,a,t) || bevat(x,t,b);
    }
};
using Curve=std::function<V2(double)>;
struct Tak {
    double a,b;
    Curve f;
    double parameter(double h) const {
        double x=a,y=b;
        for(int i=0;i<55;++i) {
            double m=(x+y)/2;
            if(richting(f(m))<h) x=m; else y=m;
        }
        return (x+y)/2;
    }
};
void sorteer(std::vector<double>& v) {
    std::stable_sort(v.begin(),v.end());
    v.erase(std::unique(v.begin(),v.end(),[](double a,double b){return b-a<1e-10;}),v.end());
}

// Verdeel de takken op hun eigen tijdgrenzen en op de snijpunten met de
// andere kandidaten. Bij een stervormige doorsnede blijft op elke straal
// vanaf het binnenpunt alleen de verste tak over.
std::vector<Tak> omhulling(std::shared_ptr<const Piramide> p,double a,double b) {
    std::vector<Tak> alle;
    double links=0,rechts=0;
    for(int i=0;i<int(p->n.size());++i) for(int j:{-1,(i+1)%int(p->n.size())}) {
        auto geldig=[&](double t){return p->kandidaat(i,j,t);};
        auto f=[=](double t){return p->w.normaliseer(p->baan.plaats(p->straal(i,j,t),t));};
        if(geldig(a) || geldig(b)) weiger("gekoppelde draaiingen: een eindstand ligt in het werkstuk");
        double vorig=a,start=a;
        bool bezig=false;
        for(int k=1;k<=512;++k) {
            double t=a+(b-a)*k/512;
            if(geldig(t)!=bezig) {
                double x=vorig,y=t;
                for(int l=0;l<55;++l) {
                    double m=(x+y)/2;
                    if(geldig(m)==bezig) x=m; else y=m;
                }
                if(!bezig) start=y;
                else {
                    double eind=x;
                    if(richting(f(start))>richting(f(eind))) std::swap(start,eind);
                    double hoek=richting(f(start));
                    for(int l=1;l<=32;++l) {
                        auto q=f(start+(eind-start)*l/32);
                        if(richting(q)<hoek-1e-9) weiger("gekoppelde draaiingen: niet-monotone contacttak");
                        hoek=richting(q);
                    }
                    alle.push_back({start,eind,f});
                    for(double h:{start,eind}) {
                        V2 q=f(h);
                        if(std::abs(q[1]-p->w.voet)<1e-9) {
                            links=std::min(links,q[0]);
                            rechts=std::max(rechts,q[0]);
                        }
                    }
                }
                bezig=!bezig;
            }
            vorig=t;
        }
    }
    if(!(links<0 && rechts>0)) weiger("gekoppelde draaiingen: opening niet aan beide kanten van de projectie");
    double begin=richting({rechts,p->w.voet}),eind=richting({links,p->w.voet});
    std::vector<double> knopen{begin,eind};
    for(auto& t:alle) for(double x:{t.a,t.b}) {
        double h=richting(t.f(x));
        if(h>begin && h<eind) knopen.push_back(h);
    }
    sorteer(knopen);
    auto kies=[&](double h) {
        double r=0;
        int idx=-1;
        for(int i=0;i<int(alle.size());++i) {
            auto& t=alle[i];
            if(h<richting(t.f(t.a)) || h>richting(t.f(t.b))) continue;
            double v=lengte(t.f(t.parameter(h)));
            if(v>r) {r=v;idx=i;}
        }
        if(idx<0) weiger("gekoppelde draaiingen: open takken tussen raaklijnen");
        return idx;
    };
    std::vector<Tak> uit;
    int laatste=-1;
    auto voeg=[&](int i,double x,double y){
        const auto& t=alle[i];
        double b0=t.parameter(y);
        if(i==laatste) uit.back().b=b0;
        else uit.push_back({t.parameter(x),b0,t.f});
        laatste=i;
    };
    for(size_t j=1;j<knopen.size();++j) {
        double x=knopen[j-1],y=knopen[j];
        int i=kies(x+(y-x)/64);
        double start=x;
        for(int n=1;n<32;++n) {
            double h=x+(y-x)*(n+.5)/32;
            int k=kies(h);
            if(k==i) continue;
            double l=h-(y-x)/32,r=h;
            for(int q=0;q<50;++q) {
                double m=(l+r)/2;
                if(kies(m)==i) l=m; else r=m;
            }
            voeg(i,start,l);
            start=l;
            i=k;
        }
        voeg(i,start,y);
    }
    // Controleer ook tussen de gevonden raakkromme en de oorsprong van
    // de stralen, en net buiten de zichtbare grens. Een gat langs de
    // straal of een bedekte rand sluit deze parametrisatie uit.
    auto toets=[&](V2 q,double f,bool binnen) {
        auto x=eenheid(p->w.plaats(1,{q[0]*f,q[1]*f})-p->w.O);
        if(p->bevat(x,a,b)!=binnen)
            weiger("gekoppelde draaiingen: zichtbaarheidstoets van de stervormige doorsnede mislukt");
    };
    for(auto& t:uit) for(int i=0;i<24;++i) {
        auto q=t.f(t.a+(t.b-t.a)*(i+.5)/24);
        for(double f:{0.,.25,.5,.75,.99,1.-1e-7}) toets(q,f,true);
        toets(q,1.+1e-7,false);
    }
    for(int i=0;i<32;++i) {
        V2 q{links+(rechts-links)*(i+.5)/32,p->w.voet};
        for(double f:{.25,.5,.75,1.}) toets(q,f,true);
    }
    return uit;
}

// Knip de meridiaanbanden op de beide kegels. Geef elke snijkromme
// slechts eenmaal door: de gekromde uitsparing is één lus per eindkegel.
// Houd de azimut van een breed periodiek vlak binnen een halve slag.
void sluit(Schil& s,Omtrek w,const std::vector<Tak>& takken) {
    if(takken.empty()) weiger("gekoppelde draaiingen: lege doorsnede");
    double breed=0,hoog=0;
    for(auto& t:takken) for(int j=0;j<=32;++j) {
        auto p=t.f(t.a+(t.b-t.a)*j/32);
        breed=std::max(breed,std::abs(p[0]));
        hoog=std::max(hoog,p[1]);
    }
    if(!(hoog<w.kop/w.hoog && breed<PI/4))
        weiger("gekoppelde draaiingen: doorsnede te breed of binnenkegel geraakt");
    double d=breed*1.25;
    double links=takken.back().f(takken.back().b)[0],rechts=takken.front().f(takken.front().a)[0];
    Lus snede[2];
    for(auto& t:takken) {
        auto vlak=[=](double u,double v) {
            double r=w.laag+v*(w.hoog-w.laag);
            return w.plaats(r,t.f(t.a+(t.b-t.a)*u));
        };
        s.stuk(vlak,{},true);
        for(int i:{0,1}) snede[i].push_back([=](double u){return vlak(u,i);});
    }
    for(int i:{0,1}) {
        double r=i?w.hoog:w.laag,H=w.kop/r;
        auto deel=[=](double x,double y,double h) -> wkern::lichaam::Kromme {
            return [=](double u){return w.plaats(r,{x+u*(y-x),h});};
        };
        Lus lus{deel(-d,links,w.voet)};
        for(auto it=snede[i].rbegin();it!=snede[i].rend();++it) lus.push_back(om(*it));
        lus.push_back(deel(rechts,d,w.voet));
        lus.push_back(lijn(w.plaats(r,{d,w.voet}),w.plaats(r,{d,H})));
        lus.push_back(deel(d,-d,H));
        lus.push_back(lijn(w.plaats(r,{-d,H}),w.plaats(r,{-d,w.voet})));
        s.trim(w.eindvlak(r),i!=0,i?lus:om(lus));
        for(int kant:{-1,1}) {
            auto rug=[=](double u,double v) {
                return w.plaats(r,{kant*(d+(PI-d)*u),w.voet+(H-w.voet)*v});
            };
            s.stuk(rug,w.eindvlak(r),(kant<0)==(i!=0));
        }
    }
    auto mantel=[&](double x,double y,bool boven) {
        auto f=[=](double u,double z){
            double r=w.laag+z*(w.hoog-w.laag);
            return w.plaats(r,{x+u*(y-x),boven?w.kop/r:w.voet});
        };
        s.stuk(f,w.mantel(boven),boven);
    };
    for(bool boven:{false,true}) {
        mantel(-PI,-d,boven);
        mantel(d,PI,boven);
    }
    mantel(-d,d,true);
    mantel(-d,links,false);
    mantel(rechts,d,false);
}

} // namespace

// Getrimde kegelmantel met positieve straal, buiten de top. De parameters
// zijn azimut en axiale hoogte. De oppervlaktefactor R(h)/cos(hoek) en de
// volumestroom p·n/3 hebben als gemeenschappelijke primitieve in de hoogte
// J(h) = h (R(0) + R(h))/2. Green herleidt beide tot dezelfde gerichte lus.
Maat kegelmaat(const Schil& s,const Vlak& v,int n,V3 oorsprong) {
    const auto& d=v.d;
    double k=wis::tan(d.s);
    Maat m;
    // Een lus door de top: in (azimut, hoogte) loopt de rand daar langs h = top over de hoek die de rest
    // van de lus niet terugdraait. Die bijdrage wordt apart opgeteld.
    auto topterm=[&](const std::vector<int>& l) {
        double wind=0,ht=-d.r/k;
        for(int id:l) {
            auto& f=s.ribben[std::abs(id)-1].f;
            wind+=(id>0?1:-1)*gl([&](double t) {
                double dt=std::min({1e-4,t/3,(1-t)/3});
                V3 df=(1/(12*dt))*(8*(f(t+dt)-f(t-dt))-(f(t+2*dt)-f(t-2*dt)));
                V3 q=f(t)-d.c;
                double h=dot(d.as,q),r=d.r+k*h;
                V3 e=(1/r)*(q-h*d.as);
                return dot(d.as,kruis(e,df))/r;
            },0,1,n);
        }
        // Richting van de laatste beschrijvende naar de top en van de eerste weg van de top.
        V3 ein{},eut{};
        for(size_t i=0;i<l.size();++i) {
            int id=l[i],jd=l[(i+1)%l.size()];
            auto& f=s.ribben[std::abs(id)-1].f;
            auto& g=s.ribben[std::abs(jd)-1].f;
            V3 x=f(id>0?1.:0.)-d.c;
            if(std::abs(d.r+k*dot(d.as,x))>1e-9*d.r) continue;
            V3 a=f(id>0?1-1e-6:1e-6)-d.c,b=g(jd>0?1e-6:1-1e-6)-d.c;
            ein=eenheid(a-dot(a,d.as)*d.as);
            eut=eenheid(b-dot(b,d.as)*d.as);
        }
        double dphi=-wind;
        V3 inte=kruis(d.as,ein)-kruis(d.as,eut);
        double jt=ht*d.r/2;
        m.opp+=(v.positief?1:-1)*(-jt*wis::hypot(1.,k)*dphi);
        m.volume+=-jt*((d.r-k*dot(d.c-oorsprong,d.as))*dphi+dot(d.c-oorsprong,inte))/3;
    };
    for(auto& l:v.lussen) {
        bool top=false;
        for(int id:l) {
            auto& e=s.ribben[std::abs(id)-1];
            for(V3 x:{s.punten[size_t(e.a)],s.punten[size_t(e.b)]})
                if(std::abs(d.r+k*dot(d.as,x-d.c))<=1e-9*d.r) top=true;
        }
        if(top) topterm(l);
    }
    for(auto& l:v.lussen) for(int id:l) {
        auto& f=s.ribben[std::abs(id)-1].f;
        auto pas=[&](bool opp) {
            return gl([&](double t) {
                double dt=std::min({1e-4,t/3,(1-t)/3});
                V3 df=(1/(12*dt))*(8*(f(t+dt)-f(t-dt))-(f(t+2*dt)-f(t-2*dt)));
                V3 q=f(t)-d.c;
                double h=dot(d.as,q),r=d.r+k*h;
                if(!(r>0)) weiger("getrimde kegel: rand loopt over de top");
                V3 e=(1/r)*(q-h*d.as);
                double j=h*(d.r+r)/2;
                double stroom=opp?wis::hypot(1.,k):(d.r+dot(d.c-oorsprong,e-k*d.as))/3;
                return -j*dot(d.as,kruis(e,df))*stroom/r;
            },0,1,n);
        };
        m.volume+=(id>0?1:-1)*pas(false);
        m.opp+=((id>0)==v.positief?1:-1)*pas(true);
    }
    return m;
}

void kruisend(Schil& s,const Json& o) {
    auto t=o.veld("gereedschap"),w=o.veld("werkstuk"),b=o.veld("beweging"),op=o.veld("bewerking");
    if(!(t && w && b && (!op || op->s=="verschil") && is_soort(*t,"draai") &&
         is_soort(*w,"omw") && is_soort(*b,"draaiingen") && (*b).size()==5))
        weiger("gekoppelde draaiingen: verschil met omwentelingslichaam vereist");
    auto& j=(*t)[1];
    if(!is_soort(j,"piramidestomp") || !is_soort(j[4],"trapezium"))
        weiger("gekoppelde draaiingen: gereedschap moet een convexe piramidestomp zijn");
    V3 O=j[1].v3();
    auto draai=[&](V3 p){return wentel(p,eenheid((*t)[2][1].v3()),(*t)[3].num()*PI/180);};
    auto p=std::make_shared<Piramide>();
    auto& g=p->w;
    auto& r=p->baan;
    r={eenheid((*b)[3][1].v3()),eenheid((*b)[4][1].v3()),(*b)[3][2].num(),(*b)[4][2].num()};
    if(norm(kruis((*b)[3][0].v3()-O,r.A))>1e-10 || norm(kruis((*b)[4][0].v3()-O,r.B))>1e-10)
        weiger("gekoppelde draaiingen: zichtbaarheid en afkappingen wisselen langs de beschrijvende bij scheve assen");
    if(norm(O-(*t)[2][0].v3())>1e-10 || norm(O-(*w)[1].v3())>1e-10)
        weiger("gekoppelde draaiingen: top en plaatsingscentrum vallen niet samen");
    V3 M=draai(j[2].v3()-O),V=eenheid(draai(j[3].v3()));
    p->as=eenheid(M);
    V3 U=kruis(V,p->as);
    g.O=O;
    g.Z=eenheid((*w)[2].v3());
    if(norm(kruis(g.Z,p->as))<1e-8 || std::abs(dot(V,p->as))>1e-10)
        weiger("gekoppelde draaiingen: ongeldige richting van afkappingsvlak");
    g.Y=eenheid(kruis(g.Z,p->as));
    g.X=kruis(g.Y,g.Z);
    auto& profiel=(*w)[3];
    if(profiel.size()!=4) weiger("gekoppelde draaiingen: vier begrenzende kegels vereist");
    double c=profiel[1][1].num()-profiel[2][1].num(),h=profiel[1][0].num()-profiel[2][0].num();
    g.H=h/wis::hypot(c,h);
    g.C=c/wis::hypot(c,h);
    double x[4],y[4];
    for(int i=0;i<4;++i) {
        double z=profiel[i][0].num(),rho=profiel[i][1].num();
        if(!(rho>0)) weiger("gekoppelde draaiingen: omwentelingsprofiel raakt de as");
        x[i]=g.C*rho+g.H*z;
        y[i]=g.C*z-g.H*rho;
    }
    g.laag=x[2];g.hoog=x[1];g.kop=y[1];g.voet=y[0]/x[0];
    if(!(g.C>0 && g.H>0 && g.hoog>g.laag && g.laag>0 && g.kop>0 && g.voet<0 && g.H+g.C*g.voet>0 &&
         std::abs(x[0]-x[1])<1e-10 && std::abs(x[2]-x[3])<1e-10 && std::abs(y[3]-g.voet*x[3])<1e-10))
        weiger("gekoppelde draaiingen: omwentelingsprofiel zonder evenwijdige eindvlakken");
    auto& q=j[4];
    double v=q[1].num(),u=q[2].num()/2,m=wis::tan(q[3].num()*PI/180);
    if(!(v>0 && u>v*std::abs(m))) weiger("gekoppelde draaiingen: ongeldige trapeziumdoorsnede");
    double a=(*b)[1].num()*PI/180,e=(*b)[2].num()*PI/180;
    if(!(a<e && a<=0 && e>=0 && (e-a)*(std::abs(r.k)+std::abs(r.l))<2*PI))
        weiger("gekoppelde draaiingen: geen enkelvoudig hoekvenster");
    if(!(wis::hypot(g.hoog,std::max(g.kop,-g.voet*g.hoog))<j[5][1].num()))
        weiger("gekoppelde draaiingen: verre afkapping kan snijden");
    std::vector<V3> hoeken;
    for(int i:{-1,1}) for(int l:{i,-i}) {
        auto z=M+(i*v)*V+(l*(u-i*v*m))*U;
        if(!(g.laag*dot(p->as,z)>j[5][0].num()*norm(z)))
            weiger("gekoppelde draaiingen: nabije afkapping kan snijden");
        hoeken.push_back(z);
        for(double t0:{a,e}) {
            auto f=r.plaats(z,t0);
            if(dot(g.X,f)<=0 || (g.C-g.voet*g.H)*dot(g.Z,f)>=(g.H+g.voet*g.C)*dot(g.X,f))
                weiger("gekoppelde draaiingen: eindstand niet geheel vrij van het werkstuk");
        }
    }
    for(size_t i=0;i<hoeken.size();++i) {
        auto n=eenheid(kruis(hoeken[i],hoeken[(i+1)%hoeken.size()]));
        p->n.push_back(dot(n,M)>0?-1*n:n);
    }
    sluit(s,g,omhulling(p,a,e));
}
} // namespace wkern::lichaam
