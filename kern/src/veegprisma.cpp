// Vlakke starre bewegingen van een veelhoekig prisma. In het vlak leveren
// de hoeken hun baan, de zijden hun omhullende n.v=0. Een zichtbaarheidstoets
// in het meebewegende stelsel verwijdert ook de door andere standen bedekte
// stukken van de karakteristieke krommen.
#include "veeglichaam.h"
#include <algorithm>
#include <cmath>
#include "wis.h"

namespace wkern::lichaam {
namespace {
struct XY {
    double x=0,y=0;
    XY operator+(XY q) const {return {x+q.x,y+q.y};}
    XY operator-(XY q) const {return {x-q.x,y-q.y};}
    XY operator*(double k) const {return {k*x,k*y};}
    XY links() const {return {-y,x};}
    XY draai(XY q) const {return {x*q.x-y*q.y,y*q.x+x*q.y};}
    double lengte() const {return wis::hypot(x,y);}
};
XY punt(const Json& p){return {p[0].num(),p[1].num()};}
XY richting(double t){return {wis::cos(t),wis::sin(t)};}
double det(XY p,XY q){return p.x*q.y-p.y*q.x;}
double in(XY p,XY q){return p.x*q.x+p.y*q.y;}

struct Stand {
    XY o,ex{1,0},v; // v is de snelheid van de oorsprong in lokale coördinaten
    double w=0;
    XY wereld(XY p) const {return o+ex.draai(p);}
    XY lokaal(XY p) const {return XY{ex.x,-ex.y}.draai(p-o);}
    XY snelheid(XY p) const {return v+p.links()*w;}
};

using Baan=std::function<Stand(double)>;
using Profiel=std::vector<XY>;
using Tak=std::function<XY(double)>;
using Tijden=std::vector<double>;

Baan beweging(const Json& pad,int& stappen) {
    if (is_soort(pad,"bezier_raaklijn")) {
        const auto& cp=pad[1];
        if (cp.size()!=4) weiger("vlakpad vraagt een kubische Bézierkromme");
        XY p=punt(cp[0]),q=punt(cp[1]),r=punt(cp[2]),s=punt(cp[3]);
        XY a=(q-p)*3,b=(r-q*2+p)*3,c=s-r*3+q*3-p;
        return [=](double t){
            XY o=p+(a+(b+c*t)*t)*t;
            XY d=a+(b*2+c*(3*t))*t,dd=b*2+c*(6*t);
            double l=d.lengte();
            if (!(l>1e-10)) weiger("raaklijn onbepaald op het vlakpad");
            return Stand{o,d*(1/l),{l,0},det(d,dd)/(l*l)};
        };
    }
    double t0=pad[0].num()*PI/180,dt=pad[1].num()*PI/180-t0;
    struct Stap {XY p; double w;};
    std::vector<Stap> rij;
    double draaiing=0;
    for (size_t i=2;i<pad.size();++i) {
        auto& op=pad[i];
        if (is_soort(op,"draai") && op[2].num()!=0) {
            draaiing+=std::abs(dt*op[2].num());
            rij.push_back({punt(op[1]),op[2].num()});
        } else if (is_soort(op,"schuif_per_radiaal")) rij.push_back({punt(op[1]),0});
        else weiger("onbekende of stilstaande vlakbeweging");
    }
    if (!(draaiing>0 && draaiing<64*PI)) weiger("vlakpad zonder draaiing of met te veel omwentelingen");
    stappen=std::max(stappen,int(std::ceil(12*draaiing)));
    return [=](double u){
        double t=t0+dt*u;
        Stand s;
        XY afgeleid;
        for (auto k:rij) {
            if (k.w!=0) {
                XY a=richting(k.w*t);
                s.o=k.p+a.draai(s.o-k.p);
                s.ex=a.draai(s.ex);
                s.w+=dt*k.w;
                afgeleid=a.draai(afgeleid)+(s.o-k.p).links()*(k.w*dt);
            } else {
                s.o=s.o+k.p*t;
                afgeleid=afgeleid+k.p*dt;
            }
        }
        s.v=XY{s.ex.x,-s.ex.y}.draai(afgeleid);
        return s;
    };
}

template<class F> double nul(double a,double b,F f) {
    bool teken=f(a)<0;
    for (int j=0;j<52;++j) {
        double t=(a+b)/2;
        if ((f(t)<0)==teken) a=t; else b=t;
    }
    return (a+b)/2;
}
template<class F> void splits(Tijden& knopen,int n,F f) {
    double links=f(0);
    for (int i=1;i<=n;++i) {
        double b=double(i)/n,a=double(i-1)/n,rechts=f(b);
        if (links*rechts<0) knopen.push_back(nul(a,b,f));
        if (rechts==0 && links!=0) knopen.push_back(b);
        links=rechts;
    }
}
void orden(Tijden& k) {
    std::stable_sort(k.begin(),k.end());
    k.erase(std::unique(k.begin(),k.end(),[](double a,double b){return b-a<1e-9;}),k.end());
}

// Bij elk contact met een hoek wisselt óf de zijde óf de hoekbaan.
// De contactparameter op de lijn p+u*e is lineair oplosbaar.
std::vector<Tak> kandidaten(const Profiel& p,Baan baan,int n) {
    std::vector<Tak> uit;
    auto voeg=[&](Tak f,double a,double b){
        if (std::abs(a-b)>1e-10) uit.push_back([=](double t){return f(a+t*(b-a));});
    };
    bool gesloten=true;
    for (auto v:p) {
        auto q=baan(0).wereld(v);
        if (std::none_of(p.begin(),p.end(),[&](XY x){return (baan(1).wereld(x)-q).lengte()<1e-10;})) gesloten=false;
    }
    for (size_t i=0;i<p.size();++i) {
        XY a=p[i],e=p[(i+1)%p.size()]-a,g=a-p[(i+p.size()-1)%p.size()];
        if (e.lengte()<1e-9) weiger("samenvallende hoekpunten van het snijprisma");
        auto dwars=[=](XY v,XY q,double t){return det(v,baan(t).snelheid(q));};
        auto contact=[=](double t){
            auto s=baan(t);
            if (e.y==0 && s.v.y==0) return -a.x/e.x;
            if (s.w==0) return 1e30;
            return -det(e,s.snelheid(a))/(s.w*in(e,e));
        };
        Tijden k{0,1};
        splits(k,n,[&](double t){return dwars(e,a,t);});
        splits(k,n,[&](double t){return dwars(e,a+e,t);});
        splits(k,n,[&](double t){return dwars(g,a,t);});
        orden(k);
        for (size_t j=1;j<k.size();++j) {
            double l=k[j-1],r=k[j],t=(l+r)/2;
            if (det(g,e)>0 && dwars(g,a,t)*dwars(e,a,t)<0) {
                bool pos=dwars(g,a,t)>0;
                voeg([=](double z){return baan(z).wereld(a);},pos?l:r,pos?r:l);
            }
            if (contact(t)>0 && contact(t)<1) {
                auto f=[=](double z){return baan(z).wereld(a+e*contact(z));};
                auto zin=[&](double z){return in(baan(z).ex.draai(e),f(z+1e-6)-f(z-1e-6));};
                // Een keerpunt van de omhullende splitst de tak.
                Tijden h{0,1};
                splits(h,20,[&](double u){return zin(l+u*(r-l));});
                orden(h);
                for (size_t m=1;m<h.size();++m) {
                    double x=l+h[m-1]*(r-l),y=l+h[m]*(r-l);
                    if (zin((x+y)/2)<0) std::swap(x,y);
                    voeg(f,x,y);
                }
            }
        }
        if (!gesloten) for (double t:{0.,1.}) {
            Tijden h{0,1};
            double c=contact(t);
            if (c>0 && c<1) h={0,c,1};
            for (size_t j=1;j<h.size();++j) {
                double z=(h[j-1]+h[j])/2;
                if ((1-2*t)*dwars(e,a+e*z,t)>0)
                    voeg([=](double u){return baan(t).wereld(a+e*u);},h[j-1],h[j]);
            }
        }
    }
    return uit;
}

// Toets of q in een andere stand binnen het profiel ligt. De teruggetrokken
// baan heeft afgeleide -v(q). Splits de afstand tot iedere drager waar die
// afgeleide evenwijdig aan de zijde is. Een dwarse kruising binnen een zijde
// impliceert een open interval binnen het profiel.
struct Dekking {
    Baan baan;
    Profiel p;
    std::vector<Stand> reeks;
    Dekking(Baan b,Profiel profiel,int n):baan(b),p(profiel) {
        for (int i=0;i<=n;++i) reeks.push_back(baan(double(i)/n));
    }
    bool binnen(XY q) const {
        bool rechts=false;
        for (size_t i=0;i<p.size();++i) {
            XY a=p[i],b=p[(i+1)%p.size()],e=b-a;
            if (std::abs(det(e,q-a))<1e-10*e.lengte() && in(q-a,q-b)<=1e-10) return false;
            if ((a.y>q.y)!=(b.y>q.y) && a.x+(q.y-a.y)*e.x/e.y>q.x) rechts=!rechts;
        }
        return rechts;
    }
    bool bedekt(XY q) const {
        for (auto& s:reeks) if (binnen(s.lokaal(q))) return true;
        for (size_t i=0;i<p.size();++i) {
            XY a=p[i],e=p[(i+1)%p.size()]-a;
            auto h=[&](double t){return det(e,baan(t).lokaal(q)-a);};
            auto v=[&](Stand s){return det(e,s.snelheid(s.lokaal(q)));};
            auto f=[&](double t){return v(baan(t));};
            double l=0,vl=v(reeks.front()),hl=h(0),tol=1e-10*e.lengte();
            for (size_t k=1;k<reeks.size();++k) {
                double vr=v(reeks[k]),t=double(k)/(reeks.size()-1);
                if (vl*vr<=0 || k+1==reeks.size()) {
                    double r=vl*vr<0?nul(double(k-1)/(reeks.size()-1),t,f):t;
                    for (int j=0;j<2;++j) {
                        if (j==1 && (k+1!=reeks.size() || r==t)) break;
                        if (j==1) r=t;
                        double hr=h(r);
                        if ((hl>tol && hr<-tol) || (hl<-tol && hr>tol)) {
                            double z=nul(l,r,h);
                            double u=in(e,baan(z).lokaal(q)-a)/in(e,e);
                            if (u>1e-9 && u<1-1e-9) return true;
                        }
                        l=r; hl=hr;
                    }
                }
                vl=vr;
            }
        }
        return false;
    }
};

// Kruisingen van de kandidaatbogen. De koorden leveren beginwaarden
// voor Newton. De oplossing wordt op beide krommen gecontroleerd.
std::vector<Tijden> kruisingen(const std::vector<Tak>& tak,int n) {
    struct Koorde {
        size_t i;
        int j;
        XY p,d;
        double xmin,xmax,ymin,ymax;
    };
    std::vector<Koorde> lijst;
    std::vector<Tijden> knopen(tak.size(),{0,1});
    for (size_t i=0;i<tak.size();++i) {
        XY p=tak[i](0);
        for (int j=0;j<n;++j) {
            XY q=tak[i](double(j+1)/n);
            lijst.push_back({i,j,p,q-p,std::min(p.x,q.x),std::max(p.x,q.x),std::min(p.y,q.y),std::max(p.y,q.y)});
            p=q;
        }
    }
    std::stable_sort(lijst.begin(),lijst.end(),[](auto& a,auto& b){return a.xmin<b.xmin;});
    auto afgeleid=[](const Tak& f,double t){return (f(t+1e-6)-f(t-1e-6))*5e5;};
    for (size_t i=0;i<lijst.size();++i) for (size_t j=i+1;j<lijst.size();++j) {
        auto& a=lijst[i]; auto& b=lijst[j];
        if (b.xmin>a.xmax) break;
        if (a.ymax<b.ymin || b.ymax<a.ymin || (a.i==b.i && std::abs(a.j-b.j)<2)) continue;
        double d=det(a.d,b.d);
        if (std::abs(d)<1e-16) continue;
        double x=det(b.p-a.p,b.d)/d,y=det(b.p-a.p,a.d)/d;
        if (x<0 || x>1 || y<0 || y>1) continue;
        x=(a.j+x)/n; y=(b.j+y)/n;
        auto& f=tak[a.i]; auto& g=tak[b.i];
        for (int k=0;k<16;++k) {
            XY e=g(y)-f(x);
            if (e.lengte()<1e-13) break;
            XY df=afgeleid(f,x),dg=afgeleid(g,y);
            d=det(df,dg);
            if (std::abs(d)<1e-13) break;
            x+=det(e,dg)/d; y+=det(e,df)/d;
            if (x<-.01 || x>1.01 || y<-.01 || y>1.01) break;
        }
        if (x<0 || x>1 || y<0 || y>1 || (g(y)-f(x)).lengte()>1e-10) continue;
        if ((f(x)-f(0)).lengte()>2e-8 && (f(x)-f(1)).lengte()>2e-8) knopen[a.i].push_back(x);
        if ((g(y)-g(0)).lengte()>2e-8 && (g(y)-g(1)).lengte()>2e-8) knopen[b.i].push_back(y);
    }
    for (auto& k:knopen) orden(k);
    return knopen;
}

using Takken=std::vector<Tak>;
std::vector<Takken> omtrek(Takken tak,const Dekking& dek,XY centrum,double straal) {
    const size_t snijder=tak.size();
    if (straal>0) for (int i=0;i<2;++i)
        tak.push_back([=](double u){return centrum+richting(PI*(i+u))*straal;});
    auto knoop=kruisingen(tak,96);
    Takken rand;
    for (size_t i=0;i<tak.size();++i) {
        const auto& k=knoop[i];
        Tak f=tak[i];
        auto zichtbaar=[&](double u){
            XY q=f(u);
            return !(i<snijder && straal>0 && (q-centrum).lengte()>straal) && !dek.bedekt(q);
        };
        for (size_t j=1;j<k.size();++j) {
            double a=k[j-1],b=k[j];
            bool houden=zichtbaar((a+b)/2);
            if (houden!=zichtbaar(a+.2*(b-a)) || houden!=zichtbaar(a+.8*(b-a)))
                weiger("onzekere zichtgrens op het vlakpad");
            if (!houden) continue;
            if (i<snijder && straal>0) std::swap(a,b);
            rand.push_back([=](double t){return f(a+(b-a)*t);});
        }
    }
    std::vector<Takken> lussen;
    while (!rand.empty()) {
        lussen.push_back({rand.back()}); rand.pop_back();
        auto& lus=lussen.back();
        while ((lus.back()(1)-lus.front()(0)).lengte()>1e-8) {
            auto it=std::find_if(rand.begin(),rand.end(),[&](auto& f){return (f(0)-lus.back()(1)).lengte()<1e-8;});
            if (it==rand.end()) weiger("open contactlus op het vlakpad");
            lus.push_back(*it); rand.erase(it);
        }
    }
    return lussen;
}

// Een lijn of een cirkel in het vlak levert een vlak resp. een cilinder.
// Het gebogen deel van de overige regelvlakken wordt op de echte baan gepast.
Drager drager(Kromme f,V3 n) {
    V3 p=f(0),u=f(.5)-p,v=f(1)-p,w=kruis(u,v);
    auto past=[&](auto fout){
        for (int i=0;i<40;++i) if (!(fout(f((i+.5)/40))<1e-10)) return false;
        return true;
    };
    if (past([&](V3 q){return norm(kruis(q-p,v))/norm(v);})) return plat();
    if (norm(w)>1e-10) {
        V3 c=p+(.5/dot(w,w))*(dot(u,u)*kruis(v,w)+dot(v,v)*kruis(w,u));
        double r=norm(p-c);
        if (past([&](V3 q){return std::abs(norm(q-c)-r);})) return cilinder(c,n,r);
    }
    return {};
}

} // namespace

void vlakpad(Schil& s,const Json& o) {
    const auto& g=*o.veld("gereedschap");
    const auto& pad=(*o.veld("beweging"))[1];
    const auto* w=o.veld("werkstuk");
    bool dwars=is_soort(g,"prisma_y"),zak=w && is_soort(*w,"doos");
    auto plaats=[=](XY p,double z){return dwars?V3{p.x,-z,p.y}:V3{p.x,p.y,z};};
    V3 n=plaats({},1);
    Profiel profiel;
    double lo,hi;
    if (is_soort(g,"doos") && g.size()==3) {
        XY a=punt(g[1]),b=punt(g[2]);
        profiel={a,{b.x,a.y},b,{a.x,b.y}};
        lo=g[1][2].num(); hi=g[2][2].num();
    } else if (dwars || is_soort(g,"prisma_z")) {
        lo=dwars?-g[2].num():g[1].num(); hi=dwars?-g[1].num():g[2].num();
        for (auto& v:g[3].a) profiel.push_back(punt(v));
    } else weiger("vlakpad vraagt een prisma");
    double zin=0;
    for (size_t i=0;i<profiel.size();++i) zin+=det(profiel[i],profiel[(i+1)%profiel.size()]);
    if (!(zin>0 && profiel.size()>=3 && hi>lo)) weiger("prisma vraagt een positieve doorsnede en hoogte");
    XY c;
    double r=0;
    V3 onder{},boven{};
    if (zak) {
        onder=(*w)[1].v3();boven=(*w)[2].v3();
        if (dwars || !(onder[2]<lo && lo<boven[2] && boven[2]<hi))
            weiger("vlakpad vraagt een insteek in de bovenzijde van de doos");
        hi=boven[2];
    } else if (w) {
        if (!is_soort(*w,"cilinder")) weiger("vlakpad vraagt een cilindrisch werkstuk");
        V3 a=(*w)[1].v3(),b=(*w)[2].v3();
        c={a[0],dwars?a[2]:a[1]}; r=(*w)[3].num();
        double z0=std::min(dot(a,n),dot(b,n)),z1=std::max(dot(a,n),dot(b,n));
        if (!(r>0 && lo<z0 && z0<z1 && z1<hi && norm(kruis(n,b-a))<1e-10))
            weiger("snijprisma doorspant het werkstuk niet of staat scheef");
        lo=z0; hi=z1;
    }
    int stappen=72;
    Baan baan=beweging(pad,stappen);
    auto lussen=omtrek(kandidaten(profiel,baan,stappen),Dekking(baan,profiel,stappen),c,r);
    Lus laag,hoog;
    std::vector<Lus> gaten0,gaten1;
    for (auto& lus:lussen) {
        Lus l,h;
        double z=0;
        XY p=lus.front()(0);
        for (auto f:lus) {
            for (int i=0;i<48;++i) {
                auto q=f(i/48.);
                if (zak && !(onder[0]<q.x && q.x<boven[0] && onder[1]<q.y && q.y<boven[1]))
                    weiger("vlakpad loopt door de doosrand");
                z+=det(q-p,f((i+1)/48.)-p);
            }
            auto basis=[=](double u){return plaats(f(u),lo);};
            auto wand=[=](double u,double v){return plaats(f(u),lo+v*(hi-lo));};
            s.stuk(wand,drager(basis,n),zak);
            l.push_back(basis);h.push_back([=](double u){return wand(u,1);});
        }
        if (z>0) {
            if (!laag.empty()) weiger("meerdere buitenlussen bij vlakke prismaveeg");
            laag=l;hoog=h;
        } else {
            gaten0.push_back(om(l));gaten1.push_back(h);
        }
    }
    if (laag.empty()) weiger("vlakpad zonder restoppervlak");
    if (!zak) {
        s.vlak(om(laag),gaten0);s.vlak(hoog,gaten1);
    } else {
        if (!gaten0.empty()) weiger("eiland in een door het vlakpad gemaakte zak");
        s.vlak(laag);
        V3 a=onder,b=boven;
        std::vector<V3> l{a,{b[0],a[1],a[2]},{b[0],b[1],a[2]},{a[0],b[1],a[2]}},h;
        for (auto p:l) h.push_back({p[0],p[1],b[2]});
        s.vlak(om(poly(l)));
        for (int i=0;i<4;++i) {
            int j=(i+1)%4;
            s.vlak(poly({l[i],l[j],h[j],h[i]}));
        }
        s.vlak(poly(h),{om(hoog)});
    }
}
} // namespace wkern::lichaam
