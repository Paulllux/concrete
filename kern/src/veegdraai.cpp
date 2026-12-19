// Lichaamsveeg bij draaiing. Op elke cirkel om de as wordt de hoekverzameling
// van het gereedschap verlengd met het draai-interval. De rand van de projectie
// op (straal, hoogte) draagt de wanden, de uiterste hoeken de eindstanden.
#include "veeglichaam.h"
#include "swept10kromme.h"
#include <algorithm>
#include <memory>
#include "wis.h"

namespace wkern::lichaam {
namespace {
using namespace swept10::dv;
using Rand = wkern::lichaam::Kromme;
using Profiel = std::function<V2(double)>;

struct OmAs {
    Stelsel s;
    V3 punt(double r,double z,double h) const {
        return s.terug({r*wis::cos(h),r*wis::sin(h),z});
    }
    V3 op(V2 q,double h) const {return punt(q[0],q[1],h);}
    V3 draai(V3 q,double h) const {
        return s.terug({q[0]*wis::cos(h)-q[1]*wis::sin(h),q[0]*wis::sin(h)+q[1]*wis::cos(h),q[2]});
    }
};
struct Venster {
    double r0,r1,z0,z1,a,b;
};
double afstand(V2 a,V2 b) {return wis::hypot(a[0]-b[0],a[1]-b[1]);}
Profiel recht(V2 p,V2 q) {
    return [=](double u){return V2{p[0]+u*(q[0]-p[0]),p[1]+u*(q[1]-p[1])};};
}
Profiel terug(Profiel p) {return [=](double u){return p(1-u);};}

// Herken de elementaire meridianen. Alle andere behouden hun parametrisatie
// voor de gecontroleerde benadering van het omwentelingsvlak.
struct Vormlijn {
    Profiel f;
    Drager d;
};
Vormlijn vormlijn(OmAs as,Profiel f) {
    V2 p=f(0),m=f(0.5),q=f(1),e=min2(q,p),g=min2(m,p);
    double L=afstand(p,q),eps=2e-10*std::max(1.,L),det=kr(e,g);
    if(L<eps) weiger("draai: samenvallende uiteinden van een meridiaan");
    if(std::abs(det)<=eps*L) {
        bool lijnstuk=true;
        for(int i=1;i<32;++i) if(std::abs(kr(e,min2(f(i/32.),p)))>eps*L) lijnstuk=false;
        if(lijnstuk) {
            auto h=recht(p,q);
            V3 c=as.punt(0,m[1],0);
            if(std::abs(e[1])<=eps) return {h,plat()};
            if(std::abs(e[0])<=eps) return {h,cilinder(c,as.s.a,m[0])};
            return {h,kegel(c,as.s.a,m[0],wis::atan(e[0]/e[1]))};
        }
    } else {
        const double a=in2(e,e)/(2*det),b=in2(g,g)/(2*det);
        V2 c{p[0]+a*g[1]-b*e[1],p[1]-a*g[0]+b*e[0]};
        double r=afstand(p,c);
        bool boog=std::abs(c[0])<eps || c[0]>0;
        for(int i=1;i<32 && boog;++i)
            if(std::abs(afstand(f(i/32.),c)-r)>eps) boog=false;
        if(boog) {
            double t0=wis::atan2(p[1]-c[1],p[0]-c[0]),t1=wis::atan2(q[1]-c[1],q[0]-c[0]);
            if(det<0 && t1<t0) t1+=2*PI;
            if(det>0 && t1>t0) t1-=2*PI;
            auto h=[=](double u) {double t=t0+(t1-t0)*u;return V2{c[0]+r*wis::cos(t),c[1]+r*wis::sin(t)};};
            V3 C=as.punt(0,c[1],0);
            if(std::abs(c[0])<eps) return {h,bol(C,r)};
            return {h,torus(C,as.s.a,c[0],r)};
        }
    }
    return {f,{}};
}
void voeg(Lus& l,const Lus& b) {l.insert(l.end(),b.begin(),b.end());}

void dooswand(Schil& s,const Doos& d,int open=-1,Lus gat={}) {
    for(int k=0;k<3;++k) for(int kant=0;kant<=1;++kant) {
        int i=(k+1)%3,j=(k+2)%3;
        V3 p=d.punt(d.lo[0],d.lo[1],d.lo[2])+kant*d.maat(k)*d.e[k];
        V3 a=d.maat(i)*d.e[i],b=d.maat(j)*d.e[j];
        auto l=poly({p,p+a,p+a+b,p+b});
        if(!kant) l=om(l);
        if(2*k+kant==open) s.vlak(l,{gat});
        else s.vlak(l);
    }
}

// Doorlopende omwenteling van een georiënteerde meridiaangrens.
// De ingangen en uitgangen van de sector gebruiken dezelfde randfuncties.
void omwentel(Schil& s,OmAs as,double a,double b,std::vector<Profiel> rand,bool holte=false) {
    bool heel=b-a>=2*PI-1e-12;
    std::vector<Lus> begin,eind;
    std::vector<double> opp;
    while(!rand.empty()) {
        Lus l0,l1;
        V2 start=rand.back()(0),p=start;
        double A=0;
        do {
            auto it=std::find_if(rand.begin(),rand.end(),[&](Profiel f){return afstand(p,f(0))<1e-8;});
            if(it==rand.end()) weiger("draai: onderbroken meridiaangrens");
            auto stuk=vormlijn(as,*it);
            Profiel f=stuk.f;
            rand.erase(it);
            p=f(1);
            for(int j=0;j<8;++j) A+=kr(f(j/8.),f((j+1)/8.));
            if(!heel) {
                l0.push_back([=](double t){return as.op(f(t),a);});
                l1.push_back([=](double t){return as.op(f(t),b);});
            }
            if(f(0.5)[0]>1e-9) {
                int n=(int)std::ceil((b-a)/PI);
                for(int i=0;i<n;++i) {
                    auto h=[=](double u,double v){return as.op(f(v),a+(b-a)*((i+u)/n));};
                    s.stuk(h,stuk.d,holte);
                }
            }
        } while(afstand(start,p)>1e-8);
        begin.push_back(l0);
        eind.push_back(om(l1));
        opp.push_back(A);
    }
    if(!heel) {
        auto kap=[&](std::vector<Lus> l) {
            Lus buiten;
            std::vector<Lus> gaten;
            for(size_t i=0;i<l.size();++i) if(opp[i]>0) {
                if(!buiten.empty()) weiger("draai: sector valt uiteen");
                buiten=l[i];
            } else gaten.push_back(l[i]);
            if(buiten.empty()) weiger("draai: lege sector");
            s.vlak(buiten,gaten);
        };
        kap(begin);
        kap(eind);
    }
}

// Op een strook tussen opeenvolgende hoekpunthoogten beweegt elk snijpunt
// van een veelvlak met z=constant lineair. Voeg de hoogten toe waarop een
// voetpunt een zijde verlaat of twee uiterste stralen wisselen.
void wissels(const swept10::dv::Vorm& T,double z0,double z1,std::vector<double>& uit) {
    double m=(z0+z1)/2;
    auto h=T.veelhoek(m,0);
    if(!dynamic_cast<const Veelvlak*>(&T)) return;
    auto nul=[&](double a,double b){
        if(b==0) return;
        double z=m-a/b;
        if(z>z0 && z<z1) uit.push_back(z);
    };
    for(size_t i=0;i<h.size();++i) {
        auto p=h[i],q=h[(i+1)%h.size()];
        auto e=min2(q.p,p.p);
        nul(in2(p.p,e),in2(p.dp,e));
        nul(in2(q.p,e),in2(q.dp,e));
        nul(kr(p.p,e),kr(p.dp,e));
        for(size_t j=0;j<i;++j) {
            auto v=h[j];
            double a=in2(p.dp,p.dp)-in2(v.dp,v.dp),b=2*(in2(p.dp,p.p)-in2(v.dp,v.p)),c=in2(p.p,p.p)-in2(v.p,v.p);
            if(std::abs(a)<1e-12) {
                if(std::abs(b)>1e-12) nul(c,b);
            } else if(b*b>4*a*c) {
                double d=std::sqrt(b*b-4*a*c);
                nul(b+d,2*a);
                nul(b-d,2*a);
            }
        }
    }
}
void orden(std::vector<double>& z) {
    std::stable_sort(z.begin(),z.end());
    z.erase(std::unique(z.begin(),z.end(),[](double a,double b){return std::abs(a-b)<1e-9;}),z.end());
}

// Alle niet-horizontale randen van de schaduw. De snede op een gegeven
// hoogte moet één interval in straal zijn. Een kleine cirkel binnen een
// staande ring mag in twee bogen snijden als de draai de tussenruimte dekt.
using VormPtr = std::shared_ptr<const swept10::dv::Vorm>;
std::vector<Profiel> grenzen(VormPtr t,Venster w,bool snij) {
    std::vector<double> z{w.z0,w.z1};
    for(double x:t->knik) if(w.z0<x && x<w.z1) z.push_back(x);
    for(double x:{t->zlo,t->zhi}) if(w.z0<x && x<w.z1) z.push_back(x);
    orden(z);
    auto basis=z;
    for(size_t i=1;i<basis.size();++i) {
        double a=basis[i-1],b=basis[i];
        if(a<t->zlo || b>t->zhi) continue;
        wissels(*t,a,b,z);
        if(!snij) continue;
        for(bool buiten:{false,true}) for(double straal:{w.r0,w.r1}) {
            auto verschil=[&](double x){
                auto r=t->rho(x,x==a?1:x==b?-1:0);
                return (buiten?r.b:r.a)-straal;
            };
            double vorige=a,y=verschil(a);
            for(int j=1;j<=64;++j) {
                double v=j==64?b:a+(b-a)*j/64,x=verschil(v);
                if((x<0)!=(y<0)) {
                    double l=vorige,r=v;
                    for(int k=0;k<64;++k) {
                        double m=(l+r)/2;
                        if((verschil(m)<0)==(y<0)) l=m; else r=m;
                    }
                    z.push_back((l+r)/2);
                }
                vorige=v;
                y=x;
            }
        }
    }
    orden(z);
    // Per zijde: -1 het binnenste werkstukvlak, 0 de nabije rand van het
    // gereedschap, 1 de verre rand, 2 het buitenste werkstukvlak.
    std::vector<Profiel> rand;
    struct Band {int tak; bool op; double z0,z1;};
    std::vector<Band> banden;
    using Paar=std::pair<double,double>;
    std::vector<Paar> onder;
    for(size_t i=0;i<z.size();++i) {
        std::vector<Paar> boven,volgend;
        if(i+1<z.size()) {
            double a=z[i],b=z[i+1];
            auto midden=t->rho((a+b)/2,0),van=t->rho(a,1),tot=t->rho(b,-1);
            auto interval=[&](int k,int l) {
                auto r=[&](const Rho& x,int j){
                    return j<0?w.r0:j==2?w.r1:j==0?x.a:x.b;
                };
                boven.emplace_back(r(van,k),r(van,l));
                volgend.emplace_back(r(tot,k),r(tot,l));
                for(int j:{k,l}) {
                    bool op=j==l;
                    auto p=std::find_if(banden.rbegin(),banden.rend(),[&](const Band& v){
                        return v.tak==j && v.op==op && v.z1==a;
                    });
                    if(p!=banden.rend() && (j<0 || j==2)) p->z1=b;
                    else banden.push_back({j,op,a,b});
                }
            };
            if(!snij) {
                if(!midden.leeg) interval(0,1);
            } else if(midden.leeg || midden.b<=w.r0 || midden.a>=w.r1) interval(-1,2);
            else {
                if(midden.a>w.r0) interval(-1,0);
                if(midden.b<w.r1) interval(1,2);
            }
        }
        // Horizontale begrenzing is het verschil van beide eenzijdige limieten.
        std::vector<double> straal;
        for(auto& lijst:{boven,onder}) for(auto x:lijst) {
            straal.push_back(x.first);
            straal.push_back(x.second);
        }
        orden(straal);
        for(size_t k=1;k<straal.size();++k) {
            double x=straal[k-1],y=straal[k];
            auto in=[&](const std::vector<Paar>& lijst){
                for(auto v:lijst) if(v.first<(x+y)/2 && (x+y)/2<v.second) return true;
                return false;
            };
            if(in(boven)!=in(onder)) {
                if(in(onder)) std::swap(x,y);
                rand.push_back(recht({x,z[i]},{y,z[i]}));
            }
        }
        onder=volgend;
    }
    for(auto b:banden) {
        Profiel f=[=](double u) {
            double x=b.z0+(b.z1-b.z0)*u;
            if(b.tak<0 || b.tak==2) return V2{b.tak<0?w.r0:w.r1,x};
            auto h=t->rho(x,u==0?1:u==1?-1:0);
            return V2{b.tak?h.b:h.a,x};
        };
        rand.push_back(b.op?f:terug(f));
    }
    // Voeg collineaire stukken die door dezelfde drager worden gedragen samen.
    bool meer=true;
    while(meer) {
        meer=false;
        for(size_t i=0;i<rand.size() && !meer;++i) for(size_t j=0;j<rand.size();++j)
            if(i!=j && afstand(rand[i](1),rand[j](0))<1e-8) {
                V2 p=rand[i](0),q=rand[j](1),d=min2(q,p);
                if(afstand(p,q)<1e-9) continue;
                bool ok=true;
                for(size_t k:{i,j}) for(int n=0;n<9;++n)
                    if(std::abs(kr(d,min2(rand[k](n/8.),p)))>1e-10*afstand(p,q)) ok=false;
                if(!ok) continue;
                rand[i]=recht(p,q);
                rand.erase(rand.begin()+std::ptrdiff_t(j));
                meer=true;
                break;
            }
    }
    return rand;
}


// Deelomwenteling zonder omslag. De boog op elke cirkel wordt begrensd door
// de voorste en achterste takken van de doorsnede. Bij een insteek vervangt
// de ingang van het werkstuk de achterste tak.
struct Eind {
    double binnen,buiten; // hoeken van de beide raakpunten
    std::vector<std::pair<Veld,Drager>> kap; // u van binnen naar buiten, v van onder naar boven
};
Eind eindstand(const swept10::dv::Vorm& t,OmAs as,Profiel profiel,double h,bool voor,double midden) {
    auto st=dynamic_cast<const Staand*>(&t);
    auto hs=dynamic_cast<const Halfstaand*>(&t);
    if(st || hs) {
        V2 c=st?st->c:hs->c;
        double D=st?st->D:hs->D;
        double phi=h+hoek_rond(c,midden);
        if(hs && (kr(c,hs->n)>0)==voor) {
            double r=hs->r;
            auto f=[=](double u,double v) {return as.punt(D+(2*u-1)*r,profiel(v)[1],phi);};
            return {phi,phi,{{f,plat()}}};
        }
        OmAs plaats=as;
        plaats.s.p=as.punt(D,0,phi);
        Profiel radiaal=[=](double v){V2 q=profiel(v);return V2{q[0]-D,q[1]};};
        auto d=vormlijn(plaats,radiaal).d;
        auto f=[=](double u,double v){
            auto q=radiaal(v);
            return plaats.punt(q[0],q[1],phi+(voor?1:-1)*PI*(1-u));
        };
        return {phi,phi,{{f,d}}};
    }
    auto z0=profiel(0)[1],z1=profiel(1)[1];
    auto p=t.veelhoek((z0+z1)/2,0);
    if(p.empty() || !dynamic_cast<const Veelvlak*>(&t))
        weiger("deelomwenteling: contour van eindstand voor dit gereedschap onbekend");
    for(auto& q:p) if(in2(q.dp,q.dp)>1e-20) weiger("deelomwenteling: alleen prisma langs de draaias");
    auto r=rho_veelhoek(p);
    auto takken=takken_hoek(p,r.a,r.b,midden,voor?1:-1);
    Eind e{};
    V2 vorig{};
    for(auto& tak:takken) {
        size_t k=tak.ie;
        auto f=recht(p[k].p,p[(k+1)%p.size()].p);
        auto a=f(tak.t0),b=f(tak.t1);
        if(afstand(a,b)<1e-9) continue;
        if(e.kap.empty()) e.binnen=h+hoek_rond(a,midden);
        else if(afstand(a,vorig)>1e-8) weiger("deelomwenteling: niet-aaneensluitende eindtakken");
        e.buiten=h+hoek_rond(b,midden);
        vorig=b;
        auto kap=[=](double u,double v) {
            auto q=recht(a,b)(u);
            return as.draai({q[0],q[1],z0+(z1-z0)*v},h);
        };
        e.kap.push_back({kap,plat()});
    }
    if(e.kap.empty()) weiger("deelomwenteling: geen eindtakken");
    return e;
}

void sectorsnede(Schil& s,OmAs as,Venster w,bool onder,bool boven,const Lus& links,const Lus& rechts,
                  const Lus* schijf,const Lus* uitsparing) {
    for(double rad:{w.r0,w.r1}) {
        auto f=[=](double u,double v){
            return as.punt(rad,w.z0+v*(w.z1-w.z0),w.a+u*(w.b-w.a));
        };
        s.stuk(f,cilinder(as.s.p,as.s.a,rad),rad==w.r0);
    }
    auto rechthoek=[&](double h) {
        return poly({as.punt(w.r0,w.z0,h),as.punt(w.r1,w.z0,h),as.punt(w.r1,w.z1,h),as.punt(w.r0,w.z1,h)});
    };
    s.vlak(om(rechthoek(w.b)));
    auto ingang=rechthoek(w.a);

    if(onder && boven) weiger("deelomwenteling: twee losse ingangsgebieden");
    if((onder && schijf[0].empty()) || (boven && schijf[1].empty()))
        weiger("deelomwenteling: rand raakt het deksel in één punt");
    Lus gat=links;
    if(!boven && !schijf[1].empty()) gat.push_back(schijf[1].front());
    voeg(gat,om(rechts));
    if(!onder && !schijf[0].empty()) gat.push_back(om(schijf[0].front()));
    if(!onder && !boven) s.vlak(ingang,{gat});
    else {
        if(boven) std::rotate(gat.begin(),gat.begin()+std::ptrdiff_t(links.size()),gat.end());
        auto& e=ingang[boven?2:0];
        gat.insert(gat.begin(),lijn(e(0),gat.front()(0)));
        gat.push_back(lijn(gat.back()(1),e(1)));
        auto p=ingang.erase(ingang.begin()+(boven?2:0));
        ingang.insert(p,gat.begin(),gat.end());
        s.vlak(ingang);
    }
    for(int kant=0;kant<=1;++kant) {
        double h=kant?w.z1:w.z0;
        bool open=kant?boven:onder;
        if(!open && !schijf[kant].empty()) s.vlak(kant?om(schijf[kant]):schijf[kant]);
        auto boog=[=](double rad) -> Rand {return [=](double u){return as.punt(rad,h,w.a+(w.b-w.a)*u);};};
        auto l=boog(w.r0),r=boog(w.r1);
        Lus deksel;
        if(open) {
            auto& in=uitsparing[kant];
            deksel.push_back(lijn(l(0),in.front()(0)));
            voeg(deksel,in);
            deksel.push_back(lijn(in.back()(1),r(0)));
        } else deksel.push_back(lijn(l(0),r(0)));
        voeg(deksel,{r,lijn(r(1),l(1)),om(l)});
        s.vlak(kant?deksel:om(deksel));
    }
}

void deelomwenteling(Schil& s,OmAs as,const swept10::dv::Vorm& t,double a,double b,double midden,const Venster* venster) {
    bool snij=venster!=nullptr;
    Venster w=snij?*venster:Venster{};
    double z0=snij?std::max(w.z0,t.zlo):t.zlo,z1=snij?std::min(w.z1,t.zhi):t.zhi;
    if(!(z1>z0)) weiger("deelomwenteling: gereedschap naast de sector");
    std::vector<double> z{z0,z1};
    for(double x:t.knik) if(x>z0 && x<z1) z.push_back(x);
    orden(z);
    Lus links,rechts;
    Lus schijf[2],uitsparing[2];
    for(size_t i=1;i<z.size();++i) {
        double laag=z[i-1],hoog=z[i];
        auto meridiaan=[&](bool buiten) {
            Profiel profiel=[&](double v){
                double h=laag+v*(hoog-laag);
                auto q=t.rho(h,v==0?1:v==1?-1:0);
                return V2{buiten?q.b:q.a,h};
            };
            auto g=vormlijn(as,profiel);
            if(g.d.type=="spline") weiger("deelomwenteling: niet-elementaire meridiaan");
            return g;
        };
        auto l=meridiaan(false),r=meridiaan(true);
        Eind achter=snij?Eind{w.a,w.a,{}}:eindstand(t,as,r.f,a,false,midden);
        Eind voor=eindstand(t,as,r.f,b,true,midden);
        auto wand=[&](Vormlijn g,bool buiten) {
            double x=buiten?achter.buiten:achter.binnen,y=buiten?voor.buiten:voor.binnen;
            if(y-x>=2*PI || x>=y) weiger("deelomwenteling: overlapping bij een raakpunt");
            Veld h=[=](double u,double v){return as.op(g.f(v),x+(y-x)*u);};
            s.stuk(h,g.d,snij==buiten);
            if(snij) (buiten?rechts:links).push_back([=](double v){return h(0,v);});
            return h;
        };
        auto binnen=wand(l,false),buiten=wand(r,true);
        for(auto& k:voor.kap) s.stuk(k.first,k.second,!snij);
        for(auto& k:achter.kap) s.stuk(k.first,k.second,snij);
        for(int kant=0;kant<=1;++kant) {
            if(kant?i+1!=z.size():i!=1) continue;
            if(afstand(l.f(kant),r.f(kant))<1e-9) continue;
            auto neem=[=](Veld f) -> Rand {return [=](double u){return f(u,kant);};};
            auto kap=[&](const Eind& e) {Lus c;for(auto& x:e.kap) c.push_back(neem(x.first));return c;};
            Lus lus=kap(achter);
            if(snij) lus.push_back(lijn(binnen(0,kant),buiten(0,kant)));
            lus.push_back(neem(buiten));
            voeg(lus,om(kap(voor)));
            lus.push_back(om(neem(binnen)));
            schijf[kant]=lus;
            if(snij) uitsparing[kant]=om(Lus(lus.begin()+1,lus.end()));
        }
    }
    if(!snij) {
        if(!schijf[0].empty()) s.vlak(om(schijf[0]));
        if(!schijf[1].empty()) s.vlak(schijf[1]);
        return;
    }
    sectorsnede(s,as,w,z0==w.z0,z1==w.z1,links,rechts,schijf,uitsparing);
}

// Groef rondom een cilinder. Parameteriseer de takken van de omhullende
// langs de eigen raakkromme, ook nabij de verticale raaklijn aan de wortel.
void rondom(Schil& s,OmAs as,const Json& j,Venster w) {
    double R=w.r1;
    std::string reden;
    auto k=lees_krommen(j,as.s,0,R,reden);
    if(!reden.empty()) weiger("draai: "+reden);
    auto delen=stukken(k);
    double a=R;
    for(auto& x:delen) a=std::min({a,x.r0,x.r1});
    if(!(a>0 && a<R)) weiger("draai: geen groef tussen as en cilinder");
    Schaduw sch{k,delen,0,0};
    std::vector<Profiel> groef;
    auto punt=[&](V2 p,V2 q){if(afstand(p,q)>1e-9) groef.push_back(recht(p,q));};
    V2 start{0,w.z0},eind{0,w.z1};
    punt(start,{R,w.z0});
    for(int teken:{-1,1}) {
        auto E=sch.envelop(a,R,teken);
        if(teken<0) std::reverse(E.begin(),E.end());
        for(auto& e:E) {
            auto d=delen[e.s];
            double t0=sch.sigma(d,e.q0),t1=sch.sigma(d,e.q1);
            if(teken<0) std::swap(t0,t1);
            auto curve=k[d.k].f;
            Profiel f=[=](double u) {
                V3 p,dp;
                curve(t0+(t1-t0)*u,p,dp);
                return V2{wis::hypot(p[0],p[1]),p[2]};
            };
            for(int i=0;i<=64;++i) {
                double z=f(i/64.)[1];
                if(z<=w.z0 || z>=w.z1) weiger("draai: groef loopt door een kopvlak");
            }
            punt(groef.back()(1),f(0));
            groef.push_back(f);
        }
    }
    punt(groef.back()(1),{R,w.z1});
    punt({R,w.z1},eind);
    punt(eind,start);
    omwentel(s,as,0,2*PI,groef);
}


// Is de draaias in de schijf gelegen, dan verdwijnt de binnenwand. De twee
// eindbogen lopen door tot hun onderlinge snede in het bissectricevlak.
double eindboog(double D,double r,double hoek) {
    return PI-hoek/2+wis::asin(std::min(1.,D/r*wis::sin(hoek/2)));
}
void schuivende_schijf(Schil& s,OmAs as,double D,double r,double z0,double z1,
                       double a,double b,const Json* werk) {
    if(!(D>0 && D<r && b-a<=PI)) weiger("draai: binnenste contact van schijf niet eenduidig");
    Lus schijf[2];
    auto wand=[&](V3 c,double R,double x,double y){
        auto f=[=](double u,double v) {
            double h=x+(y-x)*u;
            return c+as.punt(R,z0+(z1-z0)*v,h)-as.s.p;
        };
        s.stuk(f,cilinder(c,as.s.a,R),werk!=nullptr);
        for(int i:{0,1}) schijf[i].push_back([=](double u){return f(u,i);});
    };
    bool snij=werk!=nullptr;
    Doos d;
    if(snij) {
        d=lees_doos(*werk);
        V3 p=as.s.p-d.o;
        if(norm(d.e[2]-as.s.a)>1e-10) weiger("draai: plaat niet haaks op rotatieas");
        double laag=d.lo[2]-dot(p,as.s.a),hoog=d.hi[2]-dot(p,as.s.a);
        if(z0<=laag || z0>=hoog || z1<=hoog) weiger("draai: ondiepe insteek door één kopvlak vereist");
        for(int i:{0,1}) if(dot(p,d.e[i])-D-r<=d.lo[i] || dot(p,d.e[i])+D+r>=d.hi[i])
            weiger("draai: insteek kan plaatrand raken");
        z1=hoog;
    }
    double v=eindboog(D,r,b-a);
    wand(as.punt(D,0,a),r,a-v,a);
    wand(as.s.p,D+r,a,b);
    wand(as.punt(D,0,b),r,b,b+v);
    s.vlak(snij?schijf[0]:om(schijf[0]));
    if(snij) dooswand(s,d,5,om(schijf[1]));
    else s.vlak(schijf[1]);
}

void bolboog(Schil& s,OmAs as,V3 m,double r,double a,double b) {
    double D=wis::hypot(m[0],m[1]),phi=wis::atan2(m[1],m[0]);
    if(!(b-a<=PI && D>0 && r>0 && std::abs(r-D)>1e-10))
        weiger("draai: hoornpunt of overlappende eindbogen van bol");
    a+=phi;
    b+=phi;
    double v0=wis::acos(std::min(1.,D/r));
    std::vector<double> knopen{-PI/2,-v0,v0,PI/2};
    orden(knopen);
    for(size_t i=1;i<knopen.size();++i) {
        double va=knopen[i-1],vb=knopen[i];
        bool binnen=D>=r*wis::cos((va+vb)/2);
        // z volgt de breedtehoek. Als de polaire straal nul wordt, stopt
        // de binnenmantel en begrenst het bissectricevlak de eindstanden.
        for(int kant:{-1,1}) {
            if(kant<0 && !binnen) continue;
            auto f=[=](double u,double v) {
                double h=va+(vb-va)*v;
                return as.punt(D+kant*r*wis::cos(h),m[2]+r*wis::sin(h),a+(b-a)*u);
            };
            s.stuk(f,torus(as.punt(0,m[2],0),as.s.a,D,r),kant<0);
        }
        for(int kant:{-1,1}) {
            double phi0=kant<0?a:b;
            V3 c=as.punt(D,m[2],phi0);
            auto f=[=](double u,double v){
                double h=va+(vb-va)*v,rr=r*wis::cos(h);
                double t=binnen?PI:eindboog(D,rr,b-a);
                return c+as.punt(rr,r*wis::sin(h),phi0+kant*t*u)-as.s.p;
            };
            s.stuk(f,bol(c,r),kant<0);
        }
    }
}

// Scheef geplaatste cilinder. In de basis (U,V) van het kopvlak zijn de
// twee n·v=0-oplossingen op een mantelcirkel diametraal. Valt de cilinder
// geheel naast het vlak door beide asrichtingen, dan houden de kopvlakken
// elk één teken van n·v, ook langs hun randen.
void scheef(Schil& s,OmAs as,V3 p,V3 q,double r,double a,double b,Venster w) {
    if(q[2]<p[2]) std::swap(p,q);
    auto A=eenheid(q-p);
    double st=wis::hypot(A[0],A[1]),ct=A[2];
    if(!(ct>1e-10 && st>1e-10 && b-a<=PI))
        weiger("draai: cilinder vereist een schuine as en hoogstens een halve draai");
    V3 X{A[0]/st,A[1]/st,0},V{-X[1],X[0],0},U=kruis(V,A);
    double y=dot(p,V);
    if(!(std::abs(y)>r)) weiger("draai: contactlijn over het vlakke eind van de schuine cilinder");
    // Op elke hoogte heeft de ellips van de verlengde mantel precies
    // één nabijste en één verste punt als het middelpunt verder van O
    // ligt dan de grootste afstand tot haar evolute.
    double d=st*r/ct;
    double lo=dot(p,X)-d*st,hi=dot(q,X)+d*st;
    double M=wis::hypot(std::max({lo,-hi,0.}),y);
    if(M<=r*st*st/(ct*ct)) weiger("draai: omvouwen contact op schuine cilinder");
    if(wis::hypot(std::max({dot(p,X),-dot(q,X),0.}),y)-r<=w.r0 ||
       wis::hypot(std::max(std::abs(dot(p,X)),std::abs(dot(q,X))),y)+r>=w.r1 ||
       p[2]-st*r<=w.z0 || q[2]+st*r>=w.z1)
        weiger("draai: schuine cilinder raakt werkstukrand");
    omwentel(s,as,0,2*PI,{
        recht({w.r0,w.z0},{w.r1,w.z0}),recht({w.r1,w.z0},{w.r1,w.z1}),
        recht({w.r1,w.z1},{w.r0,w.z1}),recht({w.r0,w.z1},{w.r0,w.z0})});
    s.deel=-1;
    auto hoek=[=](double v){return wis::atan2(ct*y,dot(p+v*(q-p),X));};
    auto mantel=[=](double u,double v,double h){
        double t=hoek(v)+u*PI;
        return as.draai(p+v*(q-p)+r*(wis::cos(t)*U+wis::sin(t)*V),h);
    };
    for(int k:{0,1}) {
        double h=k?a:b;
        V3 c=as.draai(p,h);
        s.stuk([=](double u,double v){return mantel(k+u,v,h);},cilinder(c,as.draai(q,h)-c,r),true);
        // De mantelboog bij u=k loopt omhoog voor de positieve helft.
        auto veld=[=](double u,double v){return mantel(k,v,a+(b-a)*u);};
        s.stuk(veld,{},k==0);
    }
    for(int k:{0,1}) {
        bool voor=(k==0)==(y>0);
        double h=voor?b:a;
        Lus l;
        for(int i:{0,1}) l.push_back([=](double u){return mantel(i+u,k,h);});
        s.vlak(k?om(l):l);
        // Alleen de helft waar kop en mantel een ander teken hebben
        // laat een spoor van de scherpe rand op de omhullende achter.
        auto veld=[=](double u,double v){return mantel((voor?1:0)+v,k,a+(b-a)*u);};
        s.stuk(veld,{},(k==0)==voor);
    }
}



// Een dwarscilinder snijdt ieder horizontaal vlak in een rechthoek.
// Bij een snijdende as zijn de buitenste hoekpunten op de beide uiteinden
// even ver van het snijpunt van de assen. Hun banen begrenzen elk een
// bolzone. De eindstanden ontmoeten elkaar langs de bissectricevlakken.
void dwars(Schil& s,OmAs as,double l,double h,double r,double z0,double a,double b) {
    double d=wis::tan((b-a)/2);
    if(!(b-a<PI && std::min(l,h)>r*std::max(d,1/d)))
        weiger("draai: eindstanden sluiten niet aan op de bolzone van de dwarscilinder");
    for(int k:{0,1}) {
        double L=k?l:h,phi=a+k*PI;
        auto deel=[=](double v){return V2{r*wis::sin((v-.5)*PI),r*wis::cos((v-.5)*PI)};};
        auto zone=[=](double u,double v) {
            auto p=deel(v);
            double hoek=wis::atan2(p[1],L);
            return as.punt(wis::hypot(p[1],L),z0+p[0],phi-hoek+u*(b-a+2*hoek));
        };
        s.stuk(zone,bol(as.punt(0,z0,0),wis::hypot(L,r)));
        for(int kant:{-1,1}) {
            double q=kant>0?phi+b-a:phi;
            auto zij=[=](double u,double v){
                auto p=deel(v);
                return as.draai({(1-u)*d*p[1]+u*L,kant*p[1],z0+p[0]},q);
            };
            V3 c=as.punt(0,z0,0);
            s.stuk(zij,cilinder(c,as.punt(1,z0,q)-c,r),kant>0);
            s.stuk([=](double u,double v){return as.punt(u*L,z0+kant*r,phi+v*(b-a));},plat(),kant<0);
        }
    }
}

// Ligt de rechthoek van de horizontale snede in een open kwadrant (raken
// van de assen toegestaan), dan begrenzen de twee overstaande hoeken de
// schaduw. De twee hoekenparen voeren elk één zijde van iedere eindstand.
void naast(Schil& s,OmAs as,double D,double l,double h,double r,double z0,double a,double b) {
    if(!(D>=r && l>=-1e-12 && h>l && b-a<=PI))
        weiger("draai: horizontale cilindersnede loopt over verschillende kwadranten");
    std::vector<double> knopen{-PI/2,PI/2};
    if(D==r && l==0) knopen.insert(knopen.begin()+1,0.);
    for(size_t i=1;i<knopen.size();++i) {
        double va=knopen[i-1],vb=knopen[i];
        auto punt=[=](double x,double y,double v,double phi){
            double t=va+(vb-va)*v;
            return as.draai({D+x*r*wis::cos(t),y,z0+r*wis::sin(t)},phi);
        };
        for(int kant:{-1,1}) {
            double phi=kant>0?b:a,y=kant>0?h:l;
            auto eind=[=](double u,double v){return punt(2*u-1,y,v,phi);};
            auto zij=[=](double u,double v){return punt(-kant,l+u*(h-l),v,phi);};
            auto wand=[=](double u,double v){return punt(kant,y,v,a+u*(b-a));};
            s.stuk(eind,plat(),kant>0);
            s.stuk(zij,cilinder(as.punt(D,z0,phi),as.draai({0,1,0},phi)-as.s.p,r),kant>0);
            Drager d;
            if(y==0) d=torus(as.punt(0,z0,0),as.s.a,D,r);
            s.stuk(wand,d,kant<0);
        }
    }
    for(int kant:{-1,1})
        s.stuk([=](double u,double v){
            return as.draai({D,l+u*(h-l),z0+kant*r},a+v*(b-a));
        },plat(),kant<0);
}

// Een kegel die de draaias snijdt in een inwendig punt O van zijn eigen
// as. Langs een straal door O hangt de afstand tot de grens enkel af van
// t = richting · kegelas. Op de mantel is die l*k/(sqrt(1-t²)-k*t),
// bij de voet het minimum met L/t. Het maximum over de beweging ligt dus
// op een van de twee uiterste t of op de randcirkel t=L/hypot(L,r).
void kruiskegel(Schil& s,OmAs as,V3 p,V3 q,double r,double a,double b) {
    V3 W=eenheid(q-p);
    double c=wis::hypot(W[0],W[1]),z=W[2],H=(b-a)/2;
    if(!(c>0 && z>0 && H<PI/2 && r>0))
        weiger("draai: kegel vereist een hellende as en een boog kleiner dan pi");
    double l=-dot(p,V3{W[0],W[1],0})/(c*c),L=norm(q-p)-l;
    V3 m=p+l*W;
    if(wis::hypot(m[0],m[1])>1e-10 || !(l>0 && L>0))
        weiger("draai: assen snijden niet binnen de kegel");
    double k=r/(l+L),delta=wis::atan(k),beta=wis::atan2(z,c),U=L/wis::hypot(L,r);
    if(!(delta<beta && beta+delta<PI/2 && U>wis::hypot(z,c*wis::cos(H))))
        weiger("draai: zichtbaar kopvlak of samenvallende raaklijn van de kegel");
    double midden=(a+b)/2+wis::atan2(W[1],W[0]);
    double grens=H+wis::acos(std::sqrt(U*U-z*z)/c);
    if(grens<=PI-H) weiger("draai: eindtak snijdt de binnenwand bij een korte boog");
    V3 O=as.punt(0,m[2],0);
    // In een meridiaan op hoek phi uit het midden geven de dichtste en
    // verste stand t = z sin(breedte)+g cos(breedte). Waar beide mantels
    // even ver reiken is asin(t_min)+asin(t_max)=-2 delta.
    auto groot=[=](double f){return c*wis::cos(std::max(0.,f-H));};
    auto klein=[=](double f){return c*wis::cos(std::min(PI,f+H));};
    auto naad=[=](double f){
        // Voor het gemiddelde x en het halve verschil y van beide t
        // geldt x²+k²y²=sin²(delta), met x<0. Dit is kwadratisch in tan.
        double d=wis::sin(delta),middenwaarde=(klein(f)+groot(f))/2,verschil=(groot(f)-klein(f))/2;
        double A=z*z-d*d,B=z*middenwaarde,C=middenwaarde*middenwaarde+k*k*verschil*verschil-d*d;
        if(B*B-A*C<0) weiger("draai: snijtak van de kegel verdwijnt");
        return wis::atan((-B-std::sqrt(B*B-A*C))/A);
    };
    double fractie=(PI/2-beta)/(PI/2+naad(PI-H));
    if(!(fractie>0 && fractie<1)) weiger("draai: kegeltop valt binnen de naad");
    auto snede=[=](double f) {
        double g=groot(f),y=naad(f);
        double top=f>=PI-H?-beta:fractie*(y+PI/2)-PI/2;
        double breedte=wis::atan2(z,f>grens?groot(grens):g);
        double halve=f>=grens?0:wis::acos(std::min(1.,U/wis::hypot(z,g)));
        if(!(top<y && y<breedte-halve && breedte+halve<PI/2))
            weiger("draai: snijtakken van de kegel wisselen");
        return std::array<double,6>{-PI/2,top,y,breedte-halve,breedte+halve,PI/2};
    };
    std::array<double,5> vakken{0,H,PI-H,grens,PI};
    for(size_t i=1;i<vakken.size();++i) for(int kant:{-1,1}) for(int vlak=0;vlak<5;++vlak) {
        double fa=vakken[i-1],fb=vakken[i],fm=(fa+fb)/2;
        bool zone=vlak==3,laag=vlak<2;
        if(zone && fa>=grens) continue;
        auto straal=[=](double f,double v){
            auto rij=snede(f);
            double t=rij[vlak]+v*(rij[vlak+1]-rij[vlak]);
            double x=wis::cos(t),y=wis::sin(t),g=laag?klein(f):groot(f);
            double h=wis::hypot(std::sqrt((c-g)*(c+g)),z*x-g*y);
            double d=zone?wis::hypot(L,r):l*k/(h-k*(z*y+g*x));
            return V2{d*x,m[2]+d*y};
        };
        Drager drager;
        if(zone) drager=bol(O,wis::hypot(L,r));
        else if(laag?fm>PI-H:fm<H) {
            // De stationaire stand volgt de meridiaan. De beschrijvende
            // lijn van de oorspronkelijke kegel wordt zelf een kegel.
            drager=vormlijn(as,[=](double v){return straal(fm,v);}).d;
        } else {
            // De extrema zijn vaste eindstanden. De drager is de eigen
            // kegel, met de naad en de kopcirkel als begrenzing.
            V3 n=as.punt(c,z,midden+kant*(laag?-H:H))-as.s.p;
            drager=kegel(O,n,k*l,delta);
        }
        auto f=[=](double u,double v){
            double phi=fa+(fb-fa)*(fb==grens?u*(2-u):u);
            return as.op(straal(phi,v),midden+kant*phi);
        };
        s.stuk(f,drager,kant<0);
    }
}


// Twee overlappende omwentelingslichamen op één as. Een doorsnede met een
// horizontaal vlak levert een schijf en een ellips. Neem per straal de
// vereniging van de geveegde hoekintervallen. Bij voldoende draai overlappen
// ze steeds en volstaat de voorste van de twee eindstanden. De sprong van
// de voorste hoek bij een radiaal raakpunt geeft óók een stuk omhullende.
template<class F> double overgang(double a,double b,F f) {
    if(!(f(a)<0 && f(b)>0)) weiger("draai: overgang tussen raakkrommen niet ingesloten");
    for(int i=0;i<64;++i) {
        double x=(a+b)/2;
        if(f(x)<0) a=x; else b=x;
    }
    return (a+b)/2;
}

struct Overlap {
    double D,R,r,c,tanhoek,midden,start;
    double contact[2]{},wissel[2]{};

    double straal(double h) const {return std::sqrt(std::max(0.,(R-h)*(R+h)));}
    V2 ellips(double h,double t) const {
        return {D+r*wis::cos(t),tanhoek*h+(r/c)*wis::sin(t)};
    }
    // Nulpunten van (x²+y²)' op de ellips. Onder de vooraf getoetste
    // krommingsgrens ligt er één op elk van de twee gekozen kwadranten.
    double raak(double h,int kant) const {
        double p=kant?PI:0,k=tanhoek,hoek=wis::atan(k*h/(c*D));
        for(int i=0;i<12;++i) {
            double u=wis::sin(hoek),v=wis::cos(hoek);
            double a=k*h/c+r*k*k*wis::sin(p+hoek),b=r*k*k*wis::cos(p+hoek);
            double stap=(D*u-a*v)/((D-b)*v+a*u);
            hoek-=stap;
            if(std::abs(stap)<1e-14) return p+hoek;
        }
        weiger("draai: radiale raaklijn van de ellips niet bepaald");
    }
    double radiaal(double h,int kant) const {
        auto p=ellips(h,raak(h,kant));
        return wis::hypot(p[0],p[1]);
    }
    double einde(double h,int kant) const {
        if(h<=start) return PI/2;
        if(h>=contact[kant]) return raak(h,kant);
        // Sectie van de cirkel waar de twee dragers elkaar snijden.
        double x=wis::asin(std::clamp((midden-h)/(r*tanhoek*c),-1.,1.));
        return kant?PI-x:x;
    }
    double boog(double h,int kant) const {
        if(h<=start) return PI/2;
        if(h>=wissel[kant]) return 0;
        double d=kant?-1.:1.;
        if(h<=contact[kant]) {
            auto p=ellips(h,einde(h,kant));
            return wis::atan2(p[1],d*(p[0]-D));
        }
        double x=radiaal(h,kant),y=straal(h);
        return wis::acos(std::clamp(d*((x-D)*(x+D)-y*y)/(2*D*y),-1.,1.));
    }
};

void verenig(Schil& s,OmAs as,Venster w,const Json& j,double a,double b) {
    if(j.size()!=3) weiger("draai: unie vereist twee overlappende gereedschappen");
    const Json* x=&j[1],*y=&j[2];
    if(is_soort(*x,"cilinder")) std::swap(x,y);
    if(!is_soort(*x,"bol") || !is_soort(*y,"cilinder"))
        weiger("draai: overlappende eindstanden alleen voor schijf- en ellipsdoorsneden");
    auto p=as.s.naar((*x)[1].v3()),u=as.s.naar((*y)[1].v3()),v=as.s.naar((*y)[2].v3());
    if(v[2]<u[2]) std::swap(u,v);
    auto n=eenheid(v-u);
    double R=(*x)[2].num(),r=(*y)[3].num(),D=wis::hypot(p[0],p[1]),z=p[2];
    double c=n[2],d=wis::hypot(n[0],n[1]),H=w.z1-z;
    if(!(D>R && R>r && r>0 && c>1e-9 && d>1e-9 && z-R>w.z0 && H>R))
        weiger("draai: unie vereist een interne bol en een hellende cilinder");
    if(norm(kruis(u-p,n))>1e-10 || norm(u-p)>=std::sqrt(R*R-r*r) || v[2]-r*d<=w.z1)
        weiger("draai: alleen coaxiale overlapping zonder zichtbare kopvlakken");
    if(std::abs(n[0]*p[0]+n[1]*p[1])>1e-10 || p[0]*n[1]-p[1]*n[0]<=0)
        weiger("draai: ellips beweegt niet tangentieel naar voren");
    double k=d/c,M=std::max(R,k*H+r/c);
    if(D-M<=w.r0 || D+M>=w.r1) weiger("draai: unie kan zijwand raken");
    double marge=wis::asin(M/D),phi=wis::atan2(p[1],p[0]);
    a+=phi;
    b+=phi;
    if(!(a+marge<w.a && a-marge>w.b-2*PI && b-marge>w.a && b+marge<w.b))
        weiger("draai: onvoldoende overlapping van de hoekintervallen");
    double m=c*std::sqrt(R*R-r*r);
    Overlap g{D,R,r,c,k,m,m-r*d};
    if(!(g.start>r*d && D>2*r*k*k && g.start>k*g.straal(g.start) && wis::hypot(D-r,k*H)<D))
        weiger("draai: niet-monotone overgang van schijf naar ellips");
    std::vector<double> knopen{-R,g.start,H};
    for(int i:{0,1}) {
        // Eerst loopt de snijcirkel over het raakpunt, daarna neemt
        // de ellips de radiale grens van de gezamenlijke schaduw over.
        g.contact[i]=overgang(g.start,R,[&](double h){return h-m+r*d*wis::sin(g.raak(h,i));});
        g.wissel[i]=overgang(g.contact[i],R,[&](double h){
            return (i?-1:1)*(g.radiaal(h,i)-D)-g.straal(h);
        });
        knopen.push_back(g.contact[i]);
        knopen.push_back(g.wissel[i]);
    }
    orden(knopen);
    Lus ingang[2],deksel[2],schijf[2];
    V3 C=as.punt(D,z,b);
    auto cirkel=bol(C,R),mantel=cilinder(C,as.draai({0,d,c},b)-as.s.p,r);
    auto band=torus(as.punt(0,z,0),as.s.a,D,R);
    for(size_t j0=1;j0<knopen.size();++j0) {
        double laag=knopen[j0-1],hoog=knopen[j0],mid=(laag+hoog)/2;
        auto hoogte=[=](double t) {
            if(t==0) return laag;
            if(t==1) return hoog;
            if(laag==-R) return R*wis::sin((PI/2+wis::asin(hoog/R))*t-PI/2);
            if(laag==g.start) t=t*t;
            if(hoog==g.wissel[0] || hoog==g.wissel[1]) t=t*(2-t);
            return laag+(hoog-laag)*t;
        };
        for(int i:{1,0}) {
            double teken=i?-1.:1.;
            bool eerste=mid<g.wissel[i];
            auto wand=[=](double f,double t) {
                double h=hoogte(t);
                if(eerste) return as.punt(D+teken*g.straal(h),z+h,w.a+f*(b-w.a));
                return as.punt(g.radiaal(h,i),z+h,w.a+f*(b-w.a));
            };
            s.stuk(wand,eerste?band:Drager{},!i);
            ingang[i].push_back([=](double t){return wand(0,t);});
            if(hoog==H) deksel[1].push_back([=](double f){return wand(i?f:1-f,1);});
            auto eind=[=](double f,double t) {
                double h=hoogte(t),q=g.straal(h),v0=f*g.boog(h,i);
                return as.draai({D+teken*q*wis::cos(v0),q*wis::sin(v0),z+h},b);
            };
            if(eerste) s.stuk(eind,cirkel,!i);
            if(mid>g.contact[i]) {
                auto sprong=[=](double f,double t) {
                    double h=hoogte(t);
                    auto e=g.ellips(h,g.raak(h,i));
                    auto q=eind(1,t)-as.s.p;
                    double begin=eerste?wis::atan2(dot(q,as.s.v),dot(q,as.s.u)):b;
                    double eindhoek=b+wis::atan2(e[1],e[0]);
                    double lengte=std::remainder(eindhoek-begin,2*PI);
                    return as.punt(wis::hypot(e[0],e[1]),z+h,eindhoek-(1-f)*lengte);
                };
                s.stuk(sprong,{},!i);
                if(hoog==H) deksel[1].insert(deksel[1].end()-(i?0:1),[=](double f){return sprong(i?f:1-f,1);});
            }
        }
        if(mid>g.start) {
            auto eind=[=](double f,double t) {
                double h=hoogte(t);
                auto q=g.ellips(h,(1-f)*g.einde(h,1)+f*g.einde(h,0));
                return as.draai({q[0],q[1],z+h},b);
            };
            s.stuk(eind,mantel);
            if(hoog==H) deksel[1].insert(deksel[1].begin()+2,[=](double f){return eind(f,1);});
        }
    }
    schijf[1]=om(deksel[1]);
    schijf[1].insert(schijf[1].begin(),lijn(deksel[1].front()(0),deksel[1].back()(1)));
    sectorsnede(s,as,w,false,true,ingang[1],ingang[0],schijf,deksel);
}

} // namespace

void draai(Schil& s,const Recept& r) {
    auto bw=r.beweging;
    auto& j=*r.gereedschap;
    OmAs as{stelsel(bw.p,bw.as)};
    double a=std::min(bw.van,bw.tot),b=std::max(bw.van,bw.tot);
    bool heel=b-a>=2*PI-1e-12;
    if(!(a<b)) weiger("draai: leeg hoekinterval");
    if(is_soort(j,"kegel") && !r.werkstuk && j[3].num()==0)
        return kruiskegel(s,as,as.s.naar(j[1].v3()),as.s.naar(j[2].v3()),j[4].num(),a,b);
    if(is_soort(j,"bol")) {
        if(r.werkstuk) weiger("draai: bolboog door een werkstuk");
        return bolboog(s,as,as.s.naar(j[1].v3()),j[2].num(),a,b);
    }
    if(is_soort(j,"cilinder") && !heel) {
        V3 p=as.s.naar(j[1].v3()),q=as.s.naar(j[2].v3());
        double R=j[3].num();
        if(wis::hypot(q[0]-p[0],q[1]-p[1])<1e-10 && wis::hypot(p[0],p[1])<R) {
            double phi=wis::atan2(p[1],p[0]);
            return schuivende_schijf(s,as,wis::hypot(p[0],p[1]),R,std::min(p[2],q[2]),std::max(p[2],q[2]),a+phi,b+phi,r.werkstuk);
        }
        if(!r.werkstuk && std::abs(q[2]-p[2])<1e-10) {
            V3 Y=eenheid(q-p),X=kruis(Y,V3{0,0,1});
            double l=dot(p,Y),h=dot(q,Y),D=dot(p,X),phi=wis::atan2(X[1],X[0]);
            if(std::abs(D)<1e-10)
                return dwars(s,as,-l,h,R,p[2],a+phi+PI/2,b+phi+PI/2);
            return naast(s,as,D,l,h,R,p[2],a+phi,b+phi);
        }
    }
    if(!r.werkstuk || is_soort(*r.werkstuk,"doos")) {
        VormPtr t=lees_vorm(j,as.s);
        if(!heel) {
            if(r.werkstuk) weiger("draai: insteek in niet-rotatiesymmetrisch werkstuk");
            double x,y;
            venster(*t,x,y);
            if(y-x>b-a || y-x+b-a>=2*PI) weiger("draai: hoekvensters overlappen");
            return deelomwenteling(s,as,*t,a,b,(x+y)/2,nullptr);
        }
        if(r.werkstuk) {
            Doos d=lees_doos(*r.werkstuk);
            double R=0;
            for(auto& x:t->bedekking()) R=std::max(R,wis::hypot(x.first[0],x.first[1])+x.second);
            for(int i=0;i<3;++i) for(double z:{t->zlo,t->zhi}) {
                double m=dot(as.punt(0,z,0)-d.o,d.e[i]),dr=R*norm(kruis(as.s.a,d.e[i]));
                if(m-dr<=d.lo[i] || m+dr>=d.hi[i]) weiger("draai: holte kan de doos raken");
            }
            dooswand(s,d);
            s.deel=-1;
        }
        return omwentel(s,as,0,2*PI,grenzen(t,{0,0,t->zlo,t->zhi,0,2*PI},false),s.deel<0);
    }
    auto& wj=*r.werkstuk;
    Venster w{};
    if(is_soort(wj,"ringsector")) {
        w={wj[1][0].num(),wj[1][1].num(),wj[2][0].num(),wj[2][1].num(),wj[3][0].num()*PI/180,wj[3][1].num()*PI/180};
        if(!(w.r0>0 && w.r1>w.r0 && w.z1>w.z0 && w.b>w.a && w.b-w.a<=PI))
            weiger("draai: onbekend sectorbereik");
        if(is_soort(j,"unie")) return verenig(s,as,w,j,a,b);
    } else if(is_soort(wj,"cilinder") || is_soort(wj,"buis")) {
        V3 p=as.s.naar(wj[1].v3()),q=as.s.naar(wj[2].v3());
        if(wis::hypot(p[0],p[1])>1e-10 || wis::hypot(q[0],q[1])>1e-10)
            weiger("draai: werkstuk niet concentrisch met de as");
        w={wj.size()>4?wj[3].num():0,wj[wj.size()-1].num(),std::min(p[2],q[2]),std::max(p[2],q[2]),0,2*PI};
        if(!heel && is_soort(j,"cilinder") && w.r0>0)
            return scheef(s,as,as.s.naar(j[1].v3()),as.s.naar(j[2].v3()),j[3].num(),a,b,w);
        if(!heel) weiger("draai: onvolledige omwenteling door een rond werkstuk");
        if(w.r0==0 && is_soort(j,"staand") && norm(kruis(as.s.a,j[2].v3()))>1e-10)
            return rondom(s,as,j,w);
    } else weiger("draai: werkstuk moet een doos, ringsector of cilinder zijn");
    VormPtr t=lees_vorm(j,as.s);
    if(!heel) {
        double x,y;
        venster(*t,x,y);
        if(a+y>=w.a || a+x<=w.b-2*PI || b+y>=w.a+2*PI) weiger("draai: sector al bij aanvang geraakt of dubbel doorlopen");
        if(b+x<=w.b) {
            if(b+x<=w.a || b+y>=w.b || b-a<y-x) weiger("draai: eindstand snijdt de ingang of uitgang");
            for(auto& p:t->bedekking()) {
                double D=wis::hypot(p.first[0],p.first[1]);
                if(D-p.second<=w.r0 || D+p.second>=w.r1) weiger("draai: eindstand raakt binnen- of buitenwand");
            }
            return deelomwenteling(s,as,*t,a,b,(x+y)/2,&w);
        }
    }
    omwentel(s,as,w.a,w.b,grenzen(t,w,true));
}
} // namespace wkern::lichaam
