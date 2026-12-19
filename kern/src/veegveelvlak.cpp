// Een convex veelvlak onder twee gekoppelde draaiingen. In het stelsel van
// het lichaam is de snelheid een affien veld V(p) = w x p + c. Op een zijvlak
// met normaal n is n.V affien, dus de raaklijn van de omhullende op dat vlak
// is een rechte. Op een ribbe raakt de omhullende waar de twee aangrenzende
// vlakken een tegengesteld teken van n.V hebben. De gesloten raaklus wisselt
// van samenstelling als een rechte door een hoekpunt gaat; tussen twee zulke
// momenten is elk stuk van de lus een glad bewegend lijnstuk en dus een lap.
// Samen met de achterkant in de beginstand en de voorkant in de eindstand
// vormen de lappen een gesloten kandidaat, die veegtrim begrenst.
#include "veegtrim.h"
#include <algorithm>
#include <map>
#include <iostream>
#include <cstdlib>
#include "wis.h"

namespace wkern::lichaam {
namespace {
V3 wentel(V3 x,V3 as,double h) {
    double c=wis::cos(h);
    return c*x+wis::sin(h)*kruis(as,x)+((1-c)*dot(x,as))*as;
}

// x = R_B(l t) (A + R_A(k t)(p - A) - B) + B
struct Twee {
    V3 A,a,B,b;
    double k,l;
    V3 plaats(V3 p,double t) const {return wentel(A+wentel(p-A,a,k*t)-B,b,l*t)+B;}
    V3 terug(V3 x,double t) const {return wentel(wentel(x-B,b,-l*t)+B-A,a,-k*t)+A;}
    V3 richting(V3 n,double t) const {return wentel(wentel(n,a,k*t),b,l*t);}
    // R^T dx/dt = k a x (p-A) + l (R_A^T b) x (p - A + R_A^T (A-B))
    V3 snelheid(V3 p,double t) const {
        V3 c=wentel(b,a,-k*t);
        return k*kruis(a,p-A)+l*kruis(c,p-A+wentel(A-B,a,-k*t));
    }
};

struct Veelvlak {
    std::vector<V3> p;
    std::vector<std::vector<int>> vlak;  // tegen de klok in gezien van buiten
    std::vector<V3> n;
    std::vector<double> h;
    std::map<std::pair<int,int>,int> links;  // gerichte ribbe i->j hoort bij vlak
    void sluit() {
        for(int f=0;f<int(vlak.size());++f) {
            auto& v=vlak[f];
            V3 s{};
            for(size_t i=0;i<v.size();++i) s=s+kruis(p[v[i]],p[v[(i+1)%v.size()]]);
            if(!(norm(s)>0)) weiger("veelvlak: ontaard zijvlak");
            n.push_back(eenheid(s));
            h.push_back(dot(n.back(),p[v[0]]));
            for(size_t i=0;i<v.size();++i) links[{v[i],v[(i+1)%v.size()]}]=f;
        }
        for(auto& [e,f]:links) if(!links.count({e.second,e.first})) weiger("veelvlak: open rand");
        for(int f=0;f<int(vlak.size());++f) for(size_t i=0;i<p.size();++i)
            if(dot(n[f],p[i])>h[f]+1e-12*(1+std::abs(h[f]))) weiger("veelvlak niet convex");
    }
    double afstand(V3 q) const {
        double d=-1e300;
        for(size_t f=0;f<n.size();++f) d=std::max(d,dot(n[f],q)-h[f]);
        return d;
    }
};

// Een eindpunt van een stuk van de raaklus: op ribbe i->j een hoekpunt
// (soort 0 of 1) of het nulpunt van n_vlak.V langs de ribbe (soort 2).
struct Eind {int i,j,soort,vlak;};

struct Tuimel {
    Veelvlak v;
    Twee m;
    double ta,tb;
    double s(int f,V3 q,double t) const {return dot(v.n[f],m.snelheid(q,t));}
    V3 punt(const Eind& e,double t) const {
        if(e.soort==0) return v.p[e.i];
        if(e.soort==1) return v.p[e.j];
        double a=s(e.vlak,v.p[e.i],t),b=s(e.vlak,v.p[e.j],t);
        double l=a/(a-b);
        return v.p[e.i]+l*(v.p[e.j]-v.p[e.i]);
    }
    // Tijdsafgeleiden: van n.V in een vast lichaamspunt en van een eindpunt.
    double ds(int f,V3 q,double t) const {
        V3 c=wentel(m.b,m.a,-m.k*t),w=wentel(m.A-m.B,m.a,-m.k*t);
        V3 dc=-m.k*kruis(m.a,c),dw=-m.k*kruis(m.a,w);
        return dot(v.n[f],m.l*(kruis(dc,q-m.A+w)+kruis(c,dw)));
    }
    V3 dpunt(const Eind& e,double t) const {
        if(e.soort<2) return {0,0,0};
        double a=s(e.vlak,v.p[e.i],t),b=s(e.vlak,v.p[e.j],t);
        double da=ds(e.vlak,v.p[e.i],t),db=ds(e.vlak,v.p[e.j],t);
        return ((a*db-b*da)/((a-b)*(a-b)))*(v.p[e.j]-v.p[e.i]);
    }
    // det(dF/ds, dF/dt, buiten) in het lichaamsstelsel, affien in s.
    double vouw(const Eind& e1,const Eind& e2,double s,double t,V3 buiten) const {
        V3 p=punt(e1,t),q=punt(e2,t);
        V3 x=p+s*(q-p),dx=dpunt(e1,t)+s*(dpunt(e2,t)-dpunt(e1,t));
        return dot(kruis(q-p,m.snelheid(x,t)+dx),buiten);
    }
    double diepte(V3 x) const {
        constexpr int N=512;
        std::vector<double> d(N+1);
        for(int i=0;i<=N;++i) d[i]=v.afstand(m.terug(x,ta+(tb-ta)*i/N));
        double best=*std::min_element(d.begin(),d.end());
        for(int i=1;i<N;++i) if(d[i]<=d[i-1] && d[i]<=d[i+1]) {
            double lo=ta+(tb-ta)*(i-1)/N,hi=ta+(tb-ta)*(i+1)/N;
            for(int k=0;k<40;++k) {
                double p=(2*lo+hi)/3,q=(lo+2*hi)/3;
                if(v.afstand(m.terug(x,p))<v.afstand(m.terug(x,q))) hi=q; else lo=p;
            }
            best=std::min(best,v.afstand(m.terug(x,(lo+hi)/2)));
        }
        return best;
    }
};

std::vector<double> nulpunten(const std::function<double(double)>& f,double a,double b) {
    std::vector<double> r;
    constexpr int N=2048;
    double vorig=f(a);
    for(int i=1;i<=N;++i) {
        double t=a+(b-a)*i/N,nu=f(t);
        if((vorig<0)!=(nu<0)) {
            double lo=a+(b-a)*(i-1)/N,hi=t;
            bool teken=vorig<0;
            for(int k=0;k<80;++k) {
                double m=(lo+hi)/2;
                if((f(m)<0)==teken) lo=m; else hi=m;
            }
            r.push_back((lo+hi)/2);
        }
        vorig=nu;
    }
    return r;
}
}

namespace {
std::shared_ptr<Tuimel> lees_tuimel(Veelvlak v,const Json& bw) {
    if(bw.size()!=5) weiger("tuimeling vraagt twee assen");
    auto T=std::make_shared<Tuimel>();
    T->v=std::move(v);
    T->v.sluit();
    auto as=[&](const Json& j,V3& p,V3& r,double& k) {
        p=j[0].v3();
        if(!(norm(j[1].v3())>0)) weiger("tuimeling: ongeldige as");
        r=eenheid(j[1].v3());
        k=j[2].num();
    };
    as(bw[3],T->m.A,T->m.a,T->m.k);
    as(bw[4],T->m.B,T->m.b,T->m.l);
    T->ta=bw[1].num()*PI/180;
    T->tb=bw[2].num()*PI/180;
    if(!(T->ta<T->tb)) weiger("tuimeling: leeg hoekinterval");
    return T;
}

// Grootte van het geveegde gebied uit de hoeken in alle standen.
double veegmaat(const Tuimel& tu,V3& lo,V3& hi) {
    lo=tu.v.p[0];hi=lo;
    for(int i=0;i<=64;++i) for(auto q:tu.v.p) {
        V3 x=tu.m.plaats(q,tu.ta+(tu.tb-tu.ta)*i/64);
        for(int k=0;k<3;++k){lo[k]=std::min(lo[k],x[k]);hi[k]=std::max(hi[k],x[k]);}
    }
    return norm(hi-lo);
}

// De lappen van de omhullende van het geveegde veelvlak, als operand deel.
void omhulling(const std::shared_ptr<Tuimel>& T,Begrenzing& b,int deel) {
    const Tuimel& tu=*T;
    const Veelvlak& v=tu.v;
    const double ta=T->ta,tb=T->tb;
    // momenten waarop een raakrechte door een hoekpunt gaat
    std::vector<double> t{ta,tb};
    for(int f=0;f<int(v.vlak.size());++f) for(int q:v.vlak[f])
        for(double r:nulpunten([&](double x){return tu.s(f,v.p[q],x);},ta,tb)) t.push_back(r);
    // momenten waarop de raakrechten van beide vlakken van een ribbe elkaar op die ribbe ontmoeten
    for(auto& [ij,f]:v.links) {
        auto [i,j]=ij;
        if(i>j) continue;
        int g2=v.links.at({j,i});
        auto psi=[&,i=i,j=j,f=f](double x) {
            return tu.s(f,v.p[i],x)*tu.s(g2,v.p[j],x)-tu.s(f,v.p[j],x)*tu.s(g2,v.p[i],x);
        };
        for(double r:nulpunten(psi,ta,tb)) {
            double a=tu.s(f,v.p[i],r),c=tu.s(f,v.p[j],r);
            double l=a/(a-c);
            if(l>-.01 && l<1.01) t.push_back(r);
        }
    }
    std::stable_sort(t.begin(),t.end());
    std::vector<double> momenten;
    for(double x:t) if(momenten.empty() || x-momenten.back()>1e-9*(tb-ta)) momenten.push_back(x);
    momenten.back()=tb;
    // beperk de draaiing per lap
    std::vector<double> grens{momenten[0]};
    double snel=std::abs(T->m.k)+std::abs(T->m.l);
    for(size_t i=1;i<momenten.size();++i) {
        int n=std::max(1,int(std::ceil((momenten[i]-momenten[i-1])*snel/.5)));
        for(int j=1;j<=n;++j) grens.push_back(momenten[i-1]+(momenten[i]-momenten[i-1])*j/n);
    }
    grens.back()=tb;
    V3 lo,hi;
    const double S=veegmaat(tu,lo,hi);
    // Vouw van een lap: waar de raaklijn over een zijvlak (of langs een ribbe)
    // even stilstaat en terugkeert, keert de normaal van de lap om. In de
    // parameter langs het stuk is det(d/ds, d/dt, buiten) affien.
    auto J=[T](Eind e1,Eind e2,double s,double t,V3 buiten) {return T->vouw(e1,e2,s,t,buiten);};
    bool verzamel=false;
    std::vector<double> vouwmoment;
    auto voeg_lap=[&](Eind e1,Eind e2,double t0,double t1,V3 buiten,std::string naam) {
        if(verzamel) {
            // momenten waarop de vouw een einde van het stuk bereikt
            for(double s0:{0.,1.}) {
                auto g=[&](double t){return J(e1,e2,s0,t,buiten);};
                constexpr int N=32;
                double vorig=g(t0);
                for(int i=1;i<=N;++i) {
                    double ti=t0+(t1-t0)*i/N,nu=g(ti);
                    if((vorig<0)!=(nu<0) && vorig!=0 && nu!=0) {
                        double l=t0+(t1-t0)*(i-1)/N,r=ti;
                        bool teken=vorig<0;
                        for(int k=0;k<60;++k) {double m=(l+r)/2;if((g(m)<0)==teken) l=m; else r=m;}
                        double tv=(l+r)/2;
                        if(tv>t0+1e-9*(tb-ta) && tv<t1-1e-9*(tb-ta)) vouwmoment.push_back(tv);
                    }
                    vorig=nu;
                }
            }
            return;
        }
        {
            double tm=(t0+t1)/2,j0=J(e1,e2,0,tm,buiten),j1=J(e1,e2,1,tm,buiten);
            if(j0*j1<0) {
                // Twee lappen aan weerszijden van de vouw, elk naar buiten gericht.
                auto txt=[](Eind e){return std::to_string(e.i)+">"+std::to_string(e.j)+"/"+std::to_string(e.soort)+"/"+std::to_string(e.vlak);};
                for(int kant=0;kant<2;++kant) {
                    bool om=(kant==0?j0:j1)<0;
                    Kandidaat k;
                    k.deel=deel;
                    k.naam=naam+" "+txt(e1)+" "+txt(e2)+(kant?" vouw-1":" 0-vouw")+" t "+std::to_string(t0*180/PI)+".."+std::to_string(t1*180/PI);
                    k.f=[T,J,e1,e2,t0,t1,buiten,kant,om](double s,double r) {
                        double t=t0+r*(t1-t0);
                        double a0=J(e1,e2,0,t,buiten),a1=J(e1,e2,1,t,buiten);
                        // Niet afkappen: de voortzetting buiten het domein blijft glad.
                        double sv=a0/(a0-a1);
                        double lo=kant?sv:0,hi=kant?1:sv;
                        if(om) s=1-s;
                        double u=lo+s*(hi-lo);
                        V3 p=T->punt(e1,t),q=T->punt(e2,t);
                        return T->m.plaats(p+u*(q-p),t);
                    };
                    b.lappen.push_back(std::move(k));
                }
                return;
            }
        }
        auto veld=[T,e1,e2,t0,t1](double s,double r) {
            double t=t0+r*(t1-t0);
            V3 p=T->punt(e1,t),q=T->punt(e2,t);
            return T->m.plaats(p+s*(q-p),t);
        };
        double tm=(t0+t1)/2;
        constexpr double h=1e-5;
        V3 n=kruis(veld(.5+h,.5)-veld(.5-h,.5),veld(.5,.5+h)-veld(.5,.5-h));
        if(!(norm(n)>0)) weiger("tuimeling: stilstaand stuk van de raaklus");
        Kandidaat k;
        k.deel=deel;
        if(dot(n,T->m.richting(buiten,tm))<0) std::swap(e1,e2);
        auto txt=[](Eind e){return std::to_string(e.i)+">"+std::to_string(e.j)+"/"+std::to_string(e.soort)+"/"+std::to_string(e.vlak);};
        k.naam=naam+" "+txt(e1)+" "+txt(e2)+" t "+std::to_string(t0*180/PI)+".."+std::to_string(t1*180/PI);
        k.f=[T,e1,e2,t0,t1](double s,double r) {
            double t=t0+r*(t1-t0);
            V3 p=T->punt(e1,t),q=T->punt(e2,t);
            return T->m.plaats(p+s*(q-p),t);
        };
        b.lappen.push_back(std::move(k));
    };
    auto alle=[&](const std::vector<double>& grens) {
    for(size_t g=0;g+1<grens.size();++g) {
        double t0=grens[g],t1=grens[g+1],tm=(t0+t1)/2;
        // zijvlakken
        for(int f=0;f<int(v.vlak.size());++f) {
            auto& c=v.vlak[f];
            std::vector<Eind> e;
            for(size_t i=0;i<c.size();++i) {
                int p=c[i],q=c[(i+1)%c.size()];
                if((tu.s(f,v.p[p],tm)<0)!=(tu.s(f,v.p[q],tm)<0)) e.push_back({p,q,2,f});
            }
            if(e.empty()) continue;
            if(e.size()!=2) weiger("tuimeling: raakrechte snijdt een zijvlak meer dan tweemaal");
            voeg_lap(e[0],e[1],t0,t1,v.n[f],"vlak "+std::to_string(f));
        }
        // ribben
        for(auto& [ij,f]:v.links) {
            auto [i,j]=ij;
            if(i>j) continue;
            int g2=v.links.at({j,i});
            double fi=tu.s(f,v.p[i],tm),fj=tu.s(f,v.p[j],tm),gi=tu.s(g2,v.p[i],tm),gj=tu.s(g2,v.p[j],tm);
            std::vector<std::pair<double,Eind>> c{{0.,{i,j,0,-1}},{1.,{i,j,1,-1}}};
            if((fi<0)!=(fj<0)) c.push_back({fi/(fi-fj),{i,j,2,f}});
            if((gi<0)!=(gj<0)) c.push_back({gi/(gi-gj),{i,j,2,g2}});
            std::stable_sort(c.begin(),c.end(),[](auto& x,auto& y){return x.first<y.first;});
            for(size_t k=0;k+1<c.size();++k) {
                double l=(c[k].first+c[k+1].first)/2;
                if(!(c[k+1].first-c[k].first>1e-12)) continue;
                double sf=fi+l*(fj-fi),sg=gi+l*(gj-gi);
                if(sf*sg<0) voeg_lap(c[k].second,c[k+1].second,t0,t1,v.n[f]+v.n[g2],"ribbe");
            }
        }
    }
    };
    // Eerst de vouwmomenten, dan de lappen met die momenten als extra grenzen.
    verzamel=true;
    alle(grens);
    verzamel=false;
    if(!vouwmoment.empty()) {
        grens.insert(grens.end(),vouwmoment.begin(),vouwmoment.end());
        std::stable_sort(grens.begin(),grens.end());
        std::vector<double> g2;
        for(double x:grens) if(g2.empty() || x-g2.back()>1e-9*(tb-ta)) g2.push_back(x);
        g2.back()=tb;
        grens=g2;
    }
    alle(grens);
    // achterkant in de beginstand, voorkant in de eindstand
    for(int kant:{-1,1}) {
        double t0=kant<0?ta:tb;
        for(int f=0;f<int(v.vlak.size());++f) {
            auto& c=v.vlak[f];
            std::vector<V3> veel;
            for(size_t i=0;i<c.size();++i) {
                int p=c[i],q=c[(i+1)%c.size()];
                auto zijde=[&](double l){V3 x=v.p[p]+l*(v.p[q]-v.p[p]);return kant*tu.s(f,x,t0);};
                std::vector<double> l;
                if(zijde(0)>=0) l.push_back(0);
                int g2=v.links.at({q,p});
                for(int h:{f,g2}) {
                    double a=tu.s(h,v.p[p],t0),b2=tu.s(h,v.p[q],t0);
                    if((a<0)!=(b2<0)) {
                        double r=a/(a-b2);
                        if(r>0 && r<1 && zijde(r)>=-1e-14*S) l.push_back(r);
                    }
                }
                std::stable_sort(l.begin(),l.end());
                for(double r:l) {
                    V3 x=v.p[p]+r*(v.p[q]-v.p[p]);
                    if(veel.empty() || norm(veel.back()-x)>1e-12*S) veel.push_back(x);
                }
            }
            if(veel.size()>1 && norm(veel.front()-veel.back())<1e-12*S) veel.pop_back();
            if(veel.size()<3) continue;
            std::vector<V3> w;
            for(auto q:veel) w.push_back(T->m.plaats(q,t0));
            V3 nw=T->m.richting(v.n[f],t0);
            V3 X=eenheid(w[1]-w[0]);
            X=eenheid(X-dot(X,nw)*nw);
            V3 Y=kruis(nw,X);
            double mx=1e300,my=1e300,Mx=-1e300,My=-1e300;
            for(auto q:w) {
                double x=dot(q-w[0],X),y=dot(q-w[0],Y);
                mx=std::min(mx,x);my=std::min(my,y);Mx=std::max(Mx,x);My=std::max(My,y);
            }
            double L=std::max(Mx-mx,My-my);
            if(!(L>1e-9*S)) continue;
            V3 O=w[0]+mx*X+my*Y;
            Kandidaat k;
            k.deel=deel;
            for(auto q:w) k.domein.push_back({dot(q-O,X)/L,dot(q-O,Y)/L});
            double opp=0;
            for(size_t i=0;i<k.domein.size();++i) {
                auto a=k.domein[i],c2=k.domein[(i+1)%k.domein.size()];
                opp+=a[0]*c2[1]-a[1]*c2[0];
            }
            if(!(opp>1e-12)) continue;
            k.f=[O,X,Y,L](double u,double r){return O+(L*u)*X+(L*r)*Y;};
            k.d=plat();
            k.d.c=O;
            k.d.as=nw;
            k.naam=(kant<0?"begin ":"eind ")+std::to_string(f);
            b.lappen.push_back(std::move(k));
        }
    }
}
}

void veelvlak_tuimel(Schil& schil,const Json& tool,const Json& bw) {
    Veelvlak v;
    if(is_soort(tool,"doos")) {
        auto d=lees_doos(tool);
        for(int i=0;i<8;++i) v.p.push_back(d.punt(i&4?d.hi[0]:d.lo[0],i&2?d.hi[1]:d.lo[1],i&1?d.hi[2]:d.lo[2]));
        v.vlak={{0,1,3,2},{4,6,7,5},{0,4,5,1},{2,3,7,6},{0,2,6,4},{1,5,7,3}};
        // De volgorde hoort bij een rechtshandig stelsel van de doos.
        if(dot(kruis(d.e[0],d.e[1]),d.e[2])<0) for(auto& f:v.vlak) std::reverse(f.begin(),f.end());
    } else weiger("tuimeling: gereedschap is geen convex veelvlak");
    auto T=lees_tuimel(std::move(v),bw);
    Begrenzing b;
    V3 lo,hi;
    b.schaal=veegmaat(*T,lo,hi);
    const double S=b.schaal;
    omhulling(T,b,0);
    b.kies=[T,S](V3 x,int) {
        double d=T->diepte(x);
        if(d>-1e-9*S) return 1;
        if(d<-1e-6*S) return -1;
        return 0;
    };
    begrens(schil,b);
}

namespace {
V2 plus2(V2 a,V2 b){return {a[0]+b[0],a[1]+b[1]};}
V2 min2(V2 a,V2 b){return {a[0]-b[0],a[1]-b[1]};}
V2 maal2(double s,V2 a){return {s*a[0],s*a[1]};}
double kr2(V2 a,V2 b){return a[0]*b[1]-a[1]*b[0];}
double in2(V2 a,V2 b){return a[0]*b[0]+a[1]*b[1];}
double lengte2(V2 a){return wis::hypot(a[0],a[1]);}
// Een afgeknotte piramide over een trapezium, eventueel gedraaid om een as.
// De top is O, de afkappingen staan loodrecht op de richting naar P.
struct Stomp {
    Veelvlak v;
    bool lees(const Json& tool) {
        const Json* j=&tool;
        V3 ap{},ar{0,0,1};
        double hoek=0;
        if(is_soort(tool,"draai")) {
            if(tool.size()!=4) return false;
            j=&tool[1];
            ap=tool[2][0].v3();
            if(!(norm(tool[2][1].v3())>0)) return false;
            ar=eenheid(tool[2][1].v3());
            hoek=tool[3].num()*PI/180;
        }
        if(!is_soort(*j,"piramidestomp") || j->size()!=6 || !is_soort((*j)[4],"trapezium")) return false;
        auto draai=[&](V3 p){return ap+wentel(p-ap,ar,hoek);};
        auto richt=[&](V3 r){return wentel(r,ar,hoek);};
        V3 O=draai((*j)[1].v3()),M=draai((*j)[2].v3())-O;
        if(!(norm(M)>0) || !(norm((*j)[3].v3())>0)) return false;
        V3 as=eenheid(M),V=eenheid(richt((*j)[3].v3()));
        V=eenheid(V-dot(V,as)*as);
        V3 U=kruis(V,as);
        auto& q=(*j)[4];
        double h=q[1].num(),b=q[2].num()/2,m=wis::tan(q[3].num()*PI/180);
        double nabij=(*j)[5][0].num(),ver=(*j)[5][1].num();
        if(!(h>0 && b>h*std::abs(m) && nabij>0 && ver>nabij)) weiger("piramidestomp: ongeldige maten");
        std::vector<V3> z;
        for(int i:{-1,1}) for(int l:{i,-i}) z.push_back(M+(i*h)*V+(l*(b-i*h*m))*U);
        for(auto& r:z) if(!(dot(as,r)>0)) weiger("piramidestomp: trapezium niet voor de top");
        for(auto& r:z) v.p.push_back(O+(nabij/dot(as,r))*r);
        for(auto& r:z) v.p.push_back(O+(ver/dot(as,r))*r);
        v.vlak={{0,1,2,3},{4,5,6,7}};
        for(int k=0;k<4;++k) v.vlak.push_back({k,(k+1)%4,4+(k+1)%4,4+k});
        // naar buiten richten
        V3 c{};
        for(auto& p:v.p) c=c+(1./8)*p;
        for(auto& f:v.vlak) {
            V3 n{};
            for(size_t i=0;i<f.size();++i) n=n+kruis(v.p[f[i]]-c,v.p[f[(i+1)%f.size()]]-c);
            if(dot(n,v.p[f[0]]-c)<0) std::reverse(f.begin(),f.end());
        }
        return true;
    }
};

// Omwentelingslichaam van een veelhoek (z, rho) om een as.
struct Omw {
    V3 O,Z,X,Y;
    std::vector<V2> pr;  // (rho, z), tegen de klok in
    void lees(const Json& w) {
        if(!is_soort(w,"omw") || w.size()!=4) weiger("werkstuk is geen omwentelingslichaam");
        O=w[1].v3();
        if(!(norm(w[2].v3())>0)) weiger("omwentelingslichaam: ongeldige as");
        Z=eenheid(w[2].v3());
        V3 a=std::abs(Z[0])<.9?V3{1,0,0}:V3{0,1,0};
        X=eenheid(a-dot(a,Z)*Z);
        Y=kruis(Z,X);
        for(auto& q:w[3].a) {
            if(!(q[1].num()>0)) weiger("omwentelingslichaam: profiel raakt de as");
            pr.push_back({q[1].num(),q[0].num()});
        }
        if(pr.size()<3) weiger("omwentelingslichaam: profiel met minder dan drie hoeken");
        double opp=0;
        for(size_t i=0;i<pr.size();++i) opp+=kr2(pr[i],pr[(i+1)%pr.size()]);
        if(!(std::abs(opp)>0)) weiger("omwentelingslichaam: ontaard profiel");
        if(opp<0) std::reverse(pr.begin(),pr.end());
    }
    V3 punt(double th,V2 q) const {return O+(q[0]*wis::cos(th))*X+(q[0]*wis::sin(th))*Y+q[1]*Z;}
    // Ondertekende afstand in het meridiaanvlak, negatief binnen.
    double afstand(V3 x) const {
        V3 d=x-O;
        double z=dot(d,Z);
        V2 p{norm(d-z*Z),z};
        double best=1e300;
        bool in=false;
        for(size_t i=0,j=pr.size()-1;i<pr.size();j=i++) {
            V2 a=pr[j],b=pr[i],e=min2(b,a);
            double l=std::clamp(in2(min2(p,a),e)/in2(e,e),0.,1.);
            best=std::min(best,lengte2(min2(p,plus2(a,maal2(l,e)))));
            if(((a[1]>p[1])!=(b[1]>p[1])) && p[0]<(b[0]-a[0])*(p[1]-a[1])/(b[1]-a[1])+a[0]) in=!in;
        }
        return in?-best:best;
    }
    double maat() const {
        double r=0,lo=1e300,hi=-1e300;
        for(auto q:pr) {r=std::max(r,q[0]);lo=std::min(lo,q[1]);hi=std::max(hi,q[1]);}
        return std::sqrt(8*r*r+(hi-lo)*(hi-lo));
    }
    // Elke profielzijde in stukken van een achtste omwenteling.
    void lappen(Begrenzing& b,int deel) const {
        constexpr int N=8;
        for(size_t i=0;i<pr.size();++i) {
            V2 a=pr[i],c=pr[(i+1)%pr.size()];
            for(int k=0;k<N;++k) {
                double t0=2*PI*k/N,t1=2*PI*(k+1)/N;
                auto self=*this;
                Kandidaat kd;
                kd.deel=deel;
                kd.f=[self,a,c,t0,t1](double s,double r){return self.punt(t0+s*(t1-t0),plus2(a,maal2(r,min2(c,a))));};
                kd.naam="omw "+std::to_string(i)+" "+std::to_string(k);
                b.lappen.push_back(std::move(kd));
            }
        }
    }
};
}

// Twee gekoppelde draaiingen met scheve assen: de gesloten vorm van de
// gekruiste route geldt niet. Dan de algemene omhullende met begrenzing.
bool veelvlak_scheef(const Json& o) {
    auto t=o.veld("gereedschap"),w=o.veld("werkstuk"),b=o.veld("beweging"),op=o.veld("bewerking");
    if(!(t && w && b && op && op->s=="verschil" && is_soort(*t,"draai") && is_soort(*w,"omw") &&
         is_soort(*b,"draaiingen") && (*b).size()==5 && (*t).size()==4 && is_soort((*t)[1],"piramidestomp")))
        return false;
    V3 O=(*t)[1][1].v3();
    V3 A=eenheid((*b)[3][1].v3()),B=eenheid((*b)[4][1].v3());
    return norm(kruis((*b)[3][0].v3()-O,A))>1e-10 || norm(kruis((*b)[4][0].v3()-O,B))>1e-10;
}

void veelvlak_bewerking(Schil& schil,const Json& o) {
    Stomp st;
    if(!st.lees(*o.veld("gereedschap"))) weiger("gereedschap is geen piramidestomp");
    Omw w;
    w.lees(*o.veld("werkstuk"));
    auto T=lees_tuimel(std::move(st.v),*o.veld("beweging"));
    Begrenzing b;
    V3 lo,hi;
    double sv=veegmaat(*T,lo,hi);
    b.schaal=std::max(sv,w.maat());
    const double S=b.schaal;
    // De celmaat volgt het kleinste stuk van het gereedschap.
    double klein=1e300;
    for(auto& f:T->v.vlak) for(size_t i=0;i<f.size();++i)
        klein=std::min(klein,norm(T->v.p[f[i]]-T->v.p[f[(i+1)%f.size()]]));
    b.cel=std::min(S/120,klein/4);
    w.lappen(b,0);
    omhulling(T,b,1);
    b.keer[1]=true;
    b.kies=[T,w,S](V3 x,int deel) {
        // Beide afstanden zijn tot op de rekennauwkeurigheid bekend; dunne
        // gebieden tussen bijna samenvallende krommen hebben kleine afstanden.
        if(deel==0) {
            double d=T->diepte(x);
            if(d>1e-10*S) return 1;
            if(d<-1e-10*S) return -1;
            return 0;
        }
        double dw=w.afstand(x);
        if(dw>1e-10*S) return -1;
        double d=T->diepte(x);
        if(d<-1e-10*S) return -1;
        if(dw<-1e-10*S) return 1;
        return 0;
    };
    b.marge=[T,w](V3 x,int deel) {
        double d=T->diepte(x);
        return deel==0?-d:std::max(w.afstand(x),-d);
    };
    begrens(schil,b);
}
}
