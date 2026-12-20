// Rechte verplaatsing van een lichaam. Bij een doorsteek zijn alle sneden langs
// de schuifrichting in het werkstuk gelijk. Anders komen de zichtbare delen van
// de begin- en eindstand bij de baan van de karakteristieke krommen.
#include "veeglichaam.h"
#include "swept10vorm.h"
#include "swept10vx.h"
#include "wis.h"

namespace wkern::lichaam {
namespace {
using Punten=std::vector<V3>;
using Gaten=std::array<std::vector<Lus>,6>;

// De vlakken van de doos hebben nummers 2k (lo) en 2k+1 (hi).
void blok(Schil& s,const Doos& b,const Gaten& gaten) {
    auto h=b.hoeken();
    for (int k=0;k<3;++k) for (int z=0;z<2;++z) {
        int a=z<<k, i=1<<((k+1)%3), j=1<<((k+2)%3);
        if (!z) std::swap(i,j);
        s.vlak(poly({h[a],h[a|i],h[a|i|j],h[a|j]}),gaten[2*k+z]);
    }
}

Kromme boog(V3 c,V3 x,V3 y,double a,double b) {
    return [=](double t){
        double u=a+t*(b-a);
        return c+wis::cos(u)*x+wis::sin(u)*y;
    };
}

void strook(Schil& s,Kromme van,Kromme tot,Drager d,bool keer=false) {
    s.stuk([=](double u,double v){return (1-v)*van(u)+v*tot(u);},d,keer);
}

// Snijding van de veeg met een prisma met beschrijvenden langs d. De
// vlakke boolean houdt ook de snijpunten van alle bogen algebraïsch exact.
void door(Schil& s,const Recept& r,const Gereedschap& g,V3 x,V3 y,double lo,double hi) {
    const V3 n=eenheid(r.beweging.d);
    auto vlakpunt=[&](V3 p){return V2{dot(x,p),dot(y,p)};};
    double bereik=1;
    for (V3 e:{x,y,-1*x,-1*y}) bereik=std::max(bereik,g.steun(e));
    const Json& w=*r.werkstuk;
    std::vector<V2> p;
    if (is_soort(w,"doos")) {
        for (auto v:lees_doos(w).hoeken()) {
            p.push_back(vlakpunt(v));
            bereik=std::max(bereik,norm(v));
        }
    } else bereik=std::max(bereik,norm(w[1].v3())+w[3].num());
    Vlakbouw b{wis::exp2(std::ceil(wis::log2(2*bereik)))};
    std::vector<vx::Gebied> vormen{p.empty()?b.schijf(vlakpunt(w[1].v3()),w[3].num()):b.veelhoek(romp2(p))};
    for (auto& dl:g.delen) vormen.push_back(schaduw(b,dl,n,x,y));
    std::vector<int> ops(vormen.size(),2);
    ops[0]=0;
    auto q=vx::normaal(vx::csg(vormen,ops));
    auto punt=[=](const vx::Pt& v){return (vx::dbl(v.r)-b.U0)*x+vx::dbl(v.t)*y;};
    Lus begin,eind;
    std::vector<Lus> gaten0,gaten1;
    for (auto& cy:q) {
        Lus l,h;
        auto wand=[&](Kromme f,Drager d){
            auto a=[=](double u){return f(u)+lo*n;};
            auto z=[=](double u){return f(u)+hi*n;};
            strook(s,a,z,d);
            l.push_back(a); h.push_back(z);
        };
        for (auto& deel:cy) {
            V3 a=punt(deel.p),z=punt(deel.q);
            if (!deel.boog) {wand(lijn(a,z),plat()); continue;}
            V3 c=punt(deel.c), u=a-c, v=kruis(n,u);
            double hoek=wis::atan2(dot(z-c,v),dot(z-c,u));
            if (deel.ccw && hoek<=0) hoek+=2*PI;
            if (!deel.ccw && hoek>=0) hoek-=2*PI;
            int m=int(std::ceil(std::abs(hoek)/PI));
            for (int i=0;i<m;++i)
                wand(boog(c,u,v,hoek*i/m,hoek*(i+1)/m),cilinder(c,n,norm(u)));
        }
        // Eén buitenlus, eventueel meerdere gaten. Gebruik de winding van
        // de grens met inbegrip van de kromming op elk stuk.
        double draai=0;
        for (size_t i=0;i<l.size();++i) {
            const auto& f=l[i]; const auto& t=l[(i+1)%l.size()];
            V3 prev=f(.01)-f(0);
            for (int j=1;j<=100;++j) {
                V3 next=j==100?t(.01)-t(0):f(.01*(j+1))-f(.01*j);
                draai+=wis::atan2(dot(kruis(prev,next),n),dot(prev,next));
                prev=next;
            }
        }
        if (draai<0) {gaten0.push_back(om(l)); gaten1.push_back(h);}
        else {
            if (!begin.empty()) weiger("doorsteek met meerdere losse prismadelen");
            begin=om(l); eind=h;
        }
    }
    if (begin.empty()) weiger("doorsteek zonder restmateriaal");
    s.vlak(begin,gaten0);
    s.vlak(eind,gaten1);
}

// Draai de normaal om de ribbe langs de korte grotecirkelboog.
V3 wentel(V3 a,V3 b,double t) {
    const double hoek=wis::atan2(norm(kruis(a,b)),dot(a,b));
    if (hoek<1e-12) return a;
    if (PI-hoek<1e-10) weiger("afronding rond een scherpe vouw");
    return (1/wis::sin(hoek))*(wis::sin((1-t)*hoek)*a+wis::sin(t*hoek)*b);
}

struct Steunvlak {
    V3 n;
    double d;
    int zijde=-1;
};

Punten hoekpunten(const std::vector<Steunvlak>& vlakken) {
    std::vector<std::array<double,4>> p;
    for (auto& f:vlakken) p.push_back({f.n[0],f.n[1],f.n[2],f.d});
    return dv::Veelvlak(p).hp;
}

std::vector<Steunvlak> dooszijden(const Doos& b) {
    std::vector<Steunvlak> v;
    for (int k=0;k<3;++k) {
        double o=dot(b.o,b.e[k]);
        v.push_back({-1*b.e[k],-o-b.lo[k],2*k});
        v.push_back({b.e[k],o+b.hi[k],2*k+1});
    }
    return v;
}

// Bolgroei commuteert met schuiven. De bolsector op een hoekpunt is de
// doorsnede van de eenheidsbol met de normaalkegel, opgesplitst in driehoeken.
void ronding(Schil& s,const Punten& h,double r,const std::vector<Punten>& normaal,
             const std::map<std::pair<size_t,size_t>,V3>& ribbe) {
    for (auto& rand:ribbe) {
        auto [i,j]=rand.first;
        V3 a=rand.second;
        if (i>=j) continue;
        V3 b=ribbe.at({j,i}),p=h[i],q=h[j];
        s.stuk([=](double u,double v){return (1-u)*p+u*q+r*wentel(a,b,v);},cilinder(p,q-p,r),true);
    }
    for (size_t i=0;i<h.size();++i) {
        auto n=normaal[i];
        if (n.size()<3) weiger("afronding met onvolledige normaalkegel");
        V3 p=h[i],m{},x,y;
        for (auto a:n) m=m+a;
        basis_loodrecht(m,x,y);
        std::stable_sort(n.begin(),n.end(),[&](V3 a,V3 b){
            return wis::atan2(dot(a,y),dot(a,x))<wis::atan2(dot(b,y),dot(b,x));
        });
        for (size_t j=1;j+1<n.size();++j) {
            V3 a=n[0],b=n[j],c=n[j+1];
            s.stuk([=](double u,double v){return p+r*wentel(wentel(a,b,u),c,v);},bol(p,r));
        }
    }
}

// K + [0,d] heeft de steunvlakken van K en de banen van de silhouetribben.
// Snij daarna alle halfruimten tegelijk, inclusief de zijden van het werkstuk.
void veelvlak(Schil& s,const Json& j,V3 d,double r,const Doos* b) {
    std::vector<Steunvlak> v;
    if (is_soort(j,"doos")) v=dooszijden(lees_doos(j));
    else for (auto& q:j[1].a) {
        V3 n{q[0].num(),q[1].num(),q[2].num()};
        if (!(norm(n)>0)) weiger("veelvlak met onbepaalde normaal");
        v.push_back({eenheid(n),q[3].num()/norm(n)});
    }
    auto p=hoekpunten(v);
    double tol=1e-9*norm(d);
    for (auto a:p) tol=std::max(tol,1e-9*norm(a));
    std::vector<Steunvlak> w;
    auto voeg=[&](V3 n,double h){
        for (auto& q:w) if (norm(q.n-n)<1e-10) {
            if (h<q.d) q={n,h};
            return;
        }
        w.push_back({n,h});
    };
    for (auto& f:v) {
        double a=dot(f.n,d);
        voeg(f.n,f.d+std::max(0.,a));
        if (a<=tol) continue;
        for (auto& g:v) {
            double c=dot(g.n,d);
            if (c>=-tol) continue;
            int gemeen=0;
            for (auto vtx:p) if (std::abs(dot(vtx,f.n)-f.d)<tol && std::abs(dot(vtx,g.n)-g.d)<tol) ++gemeen;
            if (gemeen<2) continue;
            // Positieve combinatie van beide zijden met n.d = 0.
            V3 n=a*g.n-c*f.n;
            if (norm(n)>tol) voeg(eenheid(n),(a*g.d-c*f.d)/norm(n));
        }
    }
    if (b) {
        if (r>0) weiger("afgerond veelvlak doorsnijden met een doos");
        for (auto f:dooszijden(*b)) {
            for (auto& g:w)
                if (norm(g.n-f.n)<1e-10 && std::abs(g.d-f.d)<tol)
                    weiger("samenvallend steunvlak van veeg en werkstuk");
            w.push_back(f);
        }
    }
    auto h=hoekpunten(w);
    std::vector<Punten> normaal(h.size());
    std::map<std::pair<size_t,size_t>,V3> ribbe;
    Gaten gaten;
    bool open=false;
    for (auto& f:w) {
        V3 m{},x,y;
        std::vector<size_t> lijst;
        for (size_t i=0;i<h.size();++i) if (std::abs(dot(h[i],f.n)-f.d)<4*tol) {
            m=m+h[i]; lijst.push_back(i);
        }
        if (lijst.size()<3) continue;
        m=(1./lijst.size())*m;
        basis_loodrecht(f.n,x,y);
        auto hoek=[&](size_t i){return wis::atan2(dot(h[i]-m,y),dot(h[i]-m,x));};
        std::stable_sort(lijst.begin(),lijst.end(),[&](size_t i,size_t k){return hoek(i)<hoek(k);});
        Punten lus;
        for (size_t k=0;k<lijst.size();++k) {
            size_t i=lijst[k];
            lus.push_back(h[i]+r*f.n);
            normaal[i].push_back(f.n);
            ribbe[{i,lijst[(k+1)%lijst.size()]}]=f.n;
        }
        if (f.zijde>=0) {
            for (auto a:lus) for (auto g:dooszijden(*b))
                if (g.zijde!=f.zijde && dot(a,g.n)>g.d-tol)
                    weiger("gat van de veeg raakt een doosrand");
            gaten[f.zijde].push_back(om(poly(lus)));
            open=true;
        } else s.vlak(b?om(poly(lus)):poly(lus));
    }
    if (r>0) ronding(s,h,r,normaal,ribbe);
    if (b) {
        if (!open) weiger("convexe veeg geheel binnen het werkstuk");
        blok(s,*b,gaten);
    }
}

// Een omwentelingslichaam ("staand": voetpunt, as, profiel van bogen en lijnen in (langs de as, straal)) waarvan de as
// exact loodrecht op de beweging d staat, volledig door de doos langs as k. De omtreklijn naar d ligt dan in het vlak
// door de as loodrecht op d: de meridiaandoorsnede (het profiel en zijn spiegelbeeld, met de vlakke kop van de as tot
// het eerste en vanaf het laatste punt). Haar schaduw langs d op het grondvlak is het affiene beeld: lijnen en
// elliptische bogen. De wand van het gat is het prisma langs d erover: vlakke stroken en, over een boog, een stuk van
// de cirkelcilinder met as d door het middelpunt van die boog (de boog ligt in een vlak loodrecht op d). Onwaar (en
// niets gebouwd) als het gereedschap niet volledig door dit vlakkenpaar gaat of de schaduw de zijden raakt.
bool staande_doorsteek(Schil& s,const Doos& b,int k,V3 d,const Json& j) {
    const V3 voet=j[1].v3(),a=eenheid(j[2].v3());
    if (dot(a,d)!=0) return false;
    auto& pr=j[3];
    struct El { bool boog; V2 p,q,c; double r; };
    std::vector<El> prof;
    for (std::size_t i=0;i<pr.size();++i) {
        auto& e=pr[i];
        auto v2=[&](const Json& q){return V2{q[0].num(),q[1].num()};};
        if (is_soort(e,"lijn") && e.size()==3) prof.push_back({false,v2(e[1]),v2(e[2]),{},0});
        else if (is_soort(e,"boog") && e.size()==5) prof.push_back({true,v2(e[1]),v2(e[2]),v2(e[3]),e[4].num()});
        else weiger("staand: profiel van bogen en lijnen verwacht");
        if (i && wis::hypot(prof[i].p[0]-prof[i-1].q[0],prof[i].p[1]-prof[i-1].q[1])>1e-12*(1+std::abs(prof[i].p[0])+std::abs(prof[i].p[1])))
            weiger("staand: profiel niet aaneengesloten");
    }
    if (prof.empty()) weiger("staand: leeg profiel");
    for (auto& e:prof) if (e.p[1]<0 || e.q[1]<0) weiger("staand: profiel onder de as");
    // De omtrek in het meridiaanvlak: (x, s) met x langs a en s langs w = a x d; heen langs +s, terug langs -s.
    const V3 w=eenheid(kruis(a,d));
    std::vector<El> rand;
    const V2 begin=prof.front().p,eind=prof.back().q;
    if (begin[1]>0) rand.push_back({false,{begin[0],0},begin,{},0});
    for (auto& e:prof) rand.push_back(e);
    if (eind[1]>0) rand.push_back({false,eind,{eind[0],0},{},0});
    {   // het spiegelbeeld, achterwaarts
        const std::size_t n=rand.size();
        for (std::size_t i=n;i-->0;) {
            El e=rand[i];
            std::swap(e.p,e.q);
            e.p[1]=-e.p[1]; e.q[1]=-e.q[1]; e.c[1]=-e.c[1];
            rand.push_back(e);
        }
    }
    // Het gereedschap gaat volledig door het vlakkenpaar van as k (met een omhullende cilinder als bovengrens).
    const V3 n=b.e[k];
    double rmax=0,x0=1e300,x1=-1e300;
    for (auto& e:prof) {
        rmax=std::max({rmax,e.p[1],e.q[1]});
        if (e.boog) rmax=std::max(rmax,e.c[1]+e.r);
        x0=std::min({x0,e.p[0],e.q[0]}); x1=std::max({x1,e.p[0],e.q[0]});
    }
    {
        const V3 e=dot(d,n)<0?-1*n:n;
        const double lo=dot(b.o,e)+(dot(e,n)<0?-b.hi[k]:b.lo[k]),hi=lo+b.maat(k);
        auto steun=[&](V3 r){return std::max(dot(voet+x0*a,r),dot(voet+x1*a,r))+rmax*std::sqrt(std::max(0.,1-dot(a,r)*dot(a,r)));};
        if (!(steun(e)<lo && dot(d,e)-steun(-1*e)>hi)) return false;
    }
    const int i=(k+1)%3,jj=(k+2)%3;
    const double dk=dot(d,n);
    const V3 delta=(b.maat(k)/dk)*d;
    auto projecteer=[&](V3 p){return p+((b.lo[k]-dot(p-b.o,n))/dk)*d;};
    auto langs=[&](V3 e){return e-(dot(e,n)/dk)*d;};
    auto ruimte=[&](V2 q){return voet+q[0]*a+q[1]*w;};
    // Binnen de zijden, onder en boven: elk eindpunt, en van een boog ook de uiterste punten binnen haar hoekbereik
    // (c + cos t U + sin t V langs e is uiterst waar tan t = (V.e)/(U.e)).
    auto boogbereik=[&](const El& e,double& t0,double& dt){
        t0=wis::atan2(e.p[1]-e.c[1],e.p[0]-e.c[0]);
        dt=wis::atan2(e.q[1]-e.c[1],e.q[0]-e.c[0])-t0;
        while (dt>PI) dt-=2*PI;
        while (dt<-PI) dt+=2*PI;
    };
    for (auto& e:rand) for (int as_:{i,jj}) {
        std::vector<V3> pt{projecteer(ruimte(e.p)),projecteer(ruimte(e.q))};
        if (e.boog) {
            double t0,dt;
            boogbereik(e,t0,dt);
            const V3 c=projecteer(ruimte(e.c)),U=e.r*langs(a),V=e.r*langs(w);
            const double ts=wis::atan2(dot(V,b.e[as_]),dot(U,b.e[as_]));
            for (double t:{ts,ts+PI,ts-PI,ts+2*PI,ts-2*PI}) {
                const double f=(t-t0)/dt;
                if (dt!=0 && f>0 && f<1) pt.push_back(c+wis::cos(t)*U+wis::sin(t)*V);
            }
        }
        for (V3 p:pt) for (V3 q:{p,p+delta}) {
            const double v=dot(q-b.o,b.e[as_]);
            if (!(v>b.lo[as_] && v<b.hi[as_])) return false;
        }
    }
    Lus l,h;
    std::vector<Drager> dragers;
    for (auto& e:rand) {
        if (!e.boog) {
            const V3 p=projecteer(ruimte(e.p)),q=projecteer(ruimte(e.q));
            if (!(norm(q-p)>0)) continue;
            l.push_back(lijn(p,q)); h.push_back(lijn(p+delta,q+delta));
            dragers.push_back(plat());
            continue;
        }
        // De boog om c met straal r van p naar q, korter dan een halve cirkel, in (x, s); in de ruimte de affiene
        // ellips c' + cos t r a' + sin t r w'.
        double t0,dt;
        boogbereik(e,t0,dt);
        const V3 c=projecteer(ruimte(e.c)),U=e.r*langs(a),V=e.r*langs(w);
        l.push_back(boog(c,U,V,t0,t0+dt));
        h.push_back(boog(c+delta,U,V,t0,t0+dt));
        dragers.push_back(cilinder(ruimte(e.c),d,e.r));
    }
    double opp=0;
    const V3 o=projecteer(voet);
    for (auto& k_:l) for (int t=0;t<16;++t) opp+=dot(kruis(k_(t/16.)-o,k_((t+1)/16.)-o),n);
    if (opp<0) {
        l=om(l); h=om(h);
        std::reverse(dragers.begin(),dragers.end());
    }
    for (std::size_t q=0;q<l.size();++q) strook(s,l[q],h[q],dragers[q],true);
    Gaten gaten;
    gaten[2*k].push_back(l);
    gaten[2*k+1].push_back(om(h));
    blok(s,b,gaten);
    return true;
}

// Een cilinder (vaste straal over het profiel) schuin op de beweging, volledig door de doos langs as k. De schaduw langs d
// op het grondvlak is de bolle omhullende van de schaduwen van de twee eindcirkels: twee halve ellipsen (affiene beelden
// van halve cirkels) en twee lijnen evenwijdig aan de schaduw W van de as, rakend aan beide ellipsen. De wand van het gat
// is het prisma langs d erover: twee vlakke stroken en twee elliptische cilinderstroken (de randcirkels langs d geveegd).
// Staat de as exact loodrecht op d, dan zijn de ellipsen lijnstukken en alle stroken vlak. Onwaar (en niets gebouwd) als de
// schaduw niet binnen de zijden van het grond- en het bovenvlak valt: dan gaat het gat niet alleen door deze twee vlakken.
bool schuine_cilinder(Schil& s,const Doos& b,int k,V3 d,const Deel& dl) {
    int i=(k+1)%3,j=(k+2)%3;
    V3 n=b.e[k];
    double dk=dot(d,n);
    V3 delta=(b.maat(k)/dk)*d;
    auto projecteer=[&](V3 p){return p+((b.lo[k]-dot(p-b.o,n))/dk)*d;};
    double a0=dl.profiel[0][0],a1=a0,r=0;
    for (auto& q:dl.profiel) { a0=std::min(a0,q[0]); a1=std::max(a1,q[0]); r=std::max(r,q[1]); }
    for (auto& q:dl.profiel)
        if ((q[1]!=0 && q[1]!=r) || (q[0]!=a0 && q[0]!=a1))
            weiger("schuine doorsteek: alleen een cilinder schuin op de beweging");
    if (!(r>0 && a1>a0)) weiger("schuine doorsteek: lege cilinder");
    V3 e1=eenheid(kruis(dl.a,std::abs(dl.a[0])<.9?V3{1,0,0}:V3{0,1,0})),e2=kruis(dl.a,e1);
    // Een vector langs d in het grondvlak gelegd (de projectie van punten langs d is affien).
    auto langs=[&](V3 e){return e-(dot(e,n)/dk)*d;};
    const V3 c0=projecteer(dl.p+a0*dl.a),c1=projecteer(dl.p+a1*dl.a),U=r*langs(e1),V=r*langs(e2),W=c1-c0;
    auto kz=[&](V3 p,V3 q){return dot(kruis(p,q),n);};
    if (!(norm(W)>0)) weiger("schuine doorsteek: as langs de beweging");
    // Binnen de zijden van grond- en bovenvlak (de omhullende reikt even ver als de twee ellipsen).
    for (V3 c:{c0,c1}) for (V3 e:{c,c+delta}) for (int as_:{i,j}) {
        double w=dot(e-b.o,b.e[as_]),ra=wis::hypot(dot(U,b.e[as_]),dot(V,b.e[as_]));
        if (!(w-ra>b.lo[as_] && w+ra<b.hi[as_])) return false;
    }
    // Raakpunten: de afgeleide -sin f U + cos f V evenwijdig aan W.
    double f1=wis::atan2(kz(V,W),kz(U,W));
    // De helft van ellips 0 achter W (weg van ellips 1).
    {
        const double fm=f1+PI/2;
        if (dot(wis::cos(fm)*U+wis::sin(fm)*V,W)>0) f1+=PI;
    }
    // De ellipsen zijn lijnstukken als hun kleine halve as onder de resolutie van de romp ligt (1e-9 van de maat, de
    // afstand waarop het naaien twee punten als één ziet): een dunnere ellips is daar niet voor te stellen (haar toppen
    // keren binnen b^2/a, een vouw binnen een vlak). Exact nul als de as loodrecht op d staat.
    const double maat=wis::hypot(b.maat(0),b.maat(1),b.maat(2));
    const bool plat_=std::abs(kz(U,V))<=1e-9*maat*std::max(norm(U),norm(V));
    Lus l,h;
    std::vector<Drager> dragers;
    auto punt=[&](V3 c,double f){return c+wis::cos(f)*U+wis::sin(f)*V;};
    auto half=[&](V3 c,double f) {
        if (plat_) {
            l.push_back(lijn(punt(c,f),punt(c,f+PI)));
            h.push_back(lijn(punt(c,f)+delta,punt(c,f+PI)+delta));
            dragers.push_back(plat());
            return;
        }
        // Vier stukken per halve ellips (de meter van brep-bench meet een dunne ellips in twee kwarten soms fout; OCCT niet).
        const int stukken=4;
        for (int q=0;q<stukken;++q) {
            const double t0=f+q*PI/stukken,t1=t0+PI/stukken;
            l.push_back(boog(c,U,V,t0,t1));
            h.push_back(boog(c+delta,U,V,t0,t1));
            dragers.push_back({});
        }
    };
    // De omtrek: halve ellips 0, lijn, halve ellips 1, lijn.
    half(c0,f1);
    l.push_back(lijn(punt(c0,f1+PI),punt(c1,f1+PI)));
    h.push_back(lijn(punt(c0,f1+PI)+delta,punt(c1,f1+PI)+delta));
    dragers.push_back(plat());
    half(c1,f1+PI);
    l.push_back(lijn(punt(c1,f1),punt(c0,f1)));
    h.push_back(lijn(punt(c1,f1)+delta,punt(c0,f1)+delta));
    dragers.push_back(plat());
    // Linksom om n (het gat in het grondvlak, zoals in ellips()).
    double opp=0;
    for (auto& k_:l) for (int t=0;t<16;++t) opp+=kz(k_(t/16.)-c0,k_((t+1)/16.)-c0);
    if (opp<0) {
        l=om(l); h=om(h);
        std::reverse(dragers.begin(),dragers.end());
    }
    for (std::size_t q=0;q<l.size();++q) strook(s,l[q],h[q],dragers[q],true);
    Gaten gaten;
    gaten[2*k].push_back(l);
    gaten[2*k+1].push_back(om(h));
    blok(s,b,gaten);
    return true;
}

// Een schuine schaduw is de projectie van de eenheidsbol door een
// 2 bij 3 matrix F. De cirkelparams volgen uit de Cholesky-factor van F Fᵀ.
void ellips(Schil& s,const Doos& b,int k,V3 d,const Deel& dl) {
    int i=(k+1)%3,j=(k+2)%3;
    V3 x=b.e[i],y=b.e[j],n=b.e[k];
    double dk=dot(d,n);
    V3 delta=(b.maat(k)/dk)*d;
    auto projecteer=[&](V3 p){return p+((b.lo[k]-dot(p-b.o,n))/dk)*d;};
    auto rij=[&](V3 e){return e-(dot(d,e)/dk)*n;};
    Gaten gaten;
    auto voeg=[&](V3 p,V3 u,V3 v,bool kern,Drager drager){
        for (auto e:{p,p+delta}) for (int a:{i,j}) {
            double w=dot(e-b.o,b.e[a]),r=wis::hypot(dot(u,b.e[a]),dot(v,b.e[a]));
            if (!(w-r>b.lo[a] && w+r<b.hi[a])) weiger("elliptische schaduw raakt een zijvlak");
        }
        if (kern) s.deel++;
        Lus l,h;
        for (int a=0;a<4;++a) {
            double a0=a*PI/2,a1=a0+PI/2;
            l.push_back(boog(p,u,v,a0,a1));
            h.push_back(boog(p+delta,u,v,a0,a1));
            strook(s,l.back(),h.back(),drager,!kern);
        }
        if (kern) {
            s.vlak(om(l)); s.vlak(h); s.deel--;
        } else {
            gaten[2*k].push_back(l);
            gaten[2*k+1].push_back(om(h));
        }
    };
    if (dl.soort==Deel::ellipsoide) {
        V3 a=rij(x),c=rij(y);
        for (int z=0;z<3;++z) {a[z]*=dl.halfas[z]; c[z]*=dl.halfas[z];}
        double l=norm(a),m=dot(a,c)/l;
        voeg(projecteer(dl.c),l*x+m*y,std::sqrt(dot(c,c)-m*m)*y,false,{});
    } else {
        if (dl.soort!=Deel::omw || norm(kruis(dl.a,eenheid(d)))>1e-12)
            weiger("schuine doorsteek vraagt ellipsoïde of omwentelingsas langs de beweging");
        double r0=dl.profiel[0][1],r1=r0;
        for (auto& q:dl.profiel) { r0=std::min(q[1],r0); r1=std::max(q[1],r1); }
        auto voegstraal=[&](double r,bool kern) {
            V3 u=r*eenheid(kruis(d,n)),v=r*eenheid(kruis(n,u));
            voeg(projecteer(dl.p),u,(norm(d)/std::abs(dk))*v,kern,cilinder(dl.p,d,r));
        };
        voegstraal(r1,false);
        if (r0>0) voegstraal(r0,true);
    }
    blok(s,b,gaten);
}

// Horizontale doorsnede van een dwars verschoven rotatielichaam. Een
// schijf geeft twee halve cirkels en twee raaklijnen. Voor een ring blijft
// het snijgebied van de gaten in de twee eindstanden vrij.
struct Stadion {
    V3 p,d,x,y,n;
    Lus lus(double h,double r) const {
        V3 c=p+h*n;
        return {lijn(c-r*y,c+d-r*y),boog(c+d,r*x,r*y,-PI/2,PI/2),
                lijn(c+d+r*y,c+r*y),boog(c,r*x,r*y,PI/2,3*PI/2)};
    }
    void wand(Schil& s,std::function<V2(double)> meridiaan,Drager kop,Drager flank,bool keer) const {
        for (int z=0;z<2;++z) {
            double a=z?PI/2:-PI/2;
            V3 q=z?p:p+d, ex=x,ey=y,en=n,w=z?d:-1*d;
            kop.c=q+dot(kop.c-q,n)*n;
            if (flank.type=="cylinder") flank.c=q+(z?-1.:1.)*kop.r*ey;
            s.stuk([=](double u,double v){
                auto m=meridiaan(v);
                return q+m[0]*en+m[1]*(wis::cos(a+PI*u)*ex+wis::sin(a+PI*u)*ey);
            },kop,keer);
            s.stuk([=](double u,double v){
                auto m=meridiaan(v);
                return q+u*w+m[0]*en+(z?-1.:1.)*m[1]*ey;
            },flank,keer);
        }
    }
};

void ringvlak(Schil& s,Torus t,V3 d) {
    double l=norm(d),R=t.R,r=t.r;
    V3 n=t.as,x=eenheid(d),y=kruis(n,x),p=t.c;
    if (std::abs(dot(x,n))>1e-12) weiger("vrije schuif van een torus uit zijn vlak");
    if (l>=2*(R-r) && l<=2*R) weiger("binnenlens sluit of raakt bij een tussenhoogte");
    Stadion st{p,d,x,y,n};
    auto meridiaan=[=](double v){return V2{-r*wis::cos(PI*v),R+r*wis::sin(PI*v)};};
    st.wand(s,meridiaan,torus(p,n,R,r),cilinder(p,d,r),false);
    std::vector<Lus> gaten0,gaten1;
    if (l<2*(R-r)) {
        Lus l0,l1;
        for (int i=0;i<2;++i) {
            V3 c=p+double(i)*d;
            auto f=[=](double u,double v){
                double a=PI*v,q=R-r*wis::sin(a);
                double b=i*PI+(2*u-1)*wis::acos(l/(2*q));
                return c+q*(wis::cos(b)*x+wis::sin(b)*y)-r*wis::cos(a)*n;
            };
            s.stuk(f,torus(c,n,R,r),true);
            l0.push_back([=](double u){return f(u,0);});
            l1.push_back([=](double u){return f(u,1);});
        }
        gaten0.push_back(l0); gaten1.push_back(om(l1));
    }
    s.vlak(om(st.lus(-r,R)),gaten0);
    s.vlak(st.lus(r,R),gaten1);
}

// Afgeknotte kegel of cilinder met as loodrecht op het intreevlak,
// dwars over de plaat bewogen.
void dwars(Schil& s,const Doos& b,const Json& j,V3 d) {
    V3 p=j[1].v3(),q=j[2].v3(),n=eenheid(q-p),x=eenheid(d),y=kruis(n,x);
    double r0=j[3].num(),r1=is_soort(j,"cilinder")?r0:j[4].num();
    int zijde=-1; double h=0;
    for (auto& f:dooszijden(b)) if (norm(f.n-n)<1e-12) {
        zijde=f.zijde; h=f.d-dot(p,n);
    }
    if (zijde<0 || std::abs(dot(x,n))>1e-12 || !(h>0 && h<norm(q-p) && h<b.maat(zijde/2)))
        weiger("dwarsbeweging met onvolledig ingesloten basis of schuine as");
    double slope=(r1-r0)/norm(q-p),r=r0+h*slope;
    if (!(r0>=0 && r>0 && r1>=0)) weiger("leeg dwarsprofiel");
    for (auto& f:dooszijden(b))
        if (f.zijde/2!=zijde/2 && std::max(dot(p,f.n),dot(p+d,f.n))+std::max(r,r0)>=f.d)
            weiger("dwarsgroef raakt de rand van het werkstuk");
    Stadion st{p,d,x,y,n};
    auto kop=slope==0?cilinder(p,n,r0):kegel(p+h*n,n,r,wis::atan(slope));
    st.wand(s,[=](double t){return V2{t*h,r0+t*(r-r0)};},kop,plat(),true);
    if (r0>0) s.vlak(st.lus(0,r0));
    Gaten gaten;
    gaten[zijde].push_back(om(st.lus(h,r)));
    blok(s,b,gaten);
}

// Een cilinder schuin een plaat in, met de as in het vlak van de plaat
// en zonder zijwaartse component. Snij ook de eindstand af op het
// uittreevlak. De twee halve kopranden leveren scheve cilindervlakken.
void steekcilinder(Schil& s,const Doos& b,const Json& j,V3 d) {
    V3 p=j[1].v3()+d,q=j[2].v3()+d;
    if (dot(d,q-p)<0) std::swap(p,q);
    V3 a=eenheid(q-p),x=eenheid(d-dot(d,a)*a),y=kruis(a,x);
    double r=j[3].num(),dx=dot(x,d),h=0;
    int zijde=-1;
    if (!(r>0 && dx>0 && dot(a,d)>0)) weiger("onbepaalde cilinderstand bij schuine insteek");
    for (auto f:dooszijden(b)) {
        if (norm(f.n-x)<1e-12) {
            h=f.d-dot(p,x); zijde=f.zijde;
        } else if (norm(f.n+x)>1e-12) {
            double top=std::max(dot(f.n,p),dot(f.n,q))+std::max(0.,-dot(f.n,d))+r*norm(kruis(a,f.n));
            if (top>=f.d) weiger("schuine cilinder raakt een zijvlak");
        }
    }
    if (zijde<0 || h<=0) weiger("cilinderas schuiner dan het intreevlak of voorbij het uittreevlak");
    double z=h-b.maat(zijde/2);
    if (!(r-dx<z && z<-r && std::abs(h-r)>1e-9*r))
        weiger("cilinder moet geheel door het intreevlak tot vrij van de raakstand");
    const double hoek=h>r?0:wis::acos(h/r);
    auto projectie=[=](Kromme f,double hoogte){
        return [=](double u){V3 v=f(u); return v+((hoogte-dot(x,v-p))/dx)*d;};
    };
    Lus in,uit,kap;
    auto wand=[&](Kromme f,Drager drager){
        in.push_back(projectie(f,z));
        strook(s,in.back(),f,drager,true);
    };
    auto rand=[=](V3 c,double t0,double t1){return boog(c,r*x,r*y,t0,t1);};
    auto mantel=[&](double t0,double t1){
        auto begin=rand(p,t0,t1),eind=rand(q,t0,t1);
        wand(begin,{});
        strook(s,begin,eind,cilinder(p,a,r),true);
        kap.push_back(eind);
    };
    mantel(-PI/2,-hoek);
    if (hoek>0) {
        auto bo=projectie(rand(p,-hoek,hoek),h);
        wand(bo,{});
        V3 e0=p+h*x-r*wis::sin(hoek)*y,e1=p+h*x+r*wis::sin(hoek)*y;
        V3 f0=e0+(q-p),f1=e1+(q-p);
        kap.push_back(lijn(f0,f1));
        uit={bo,lijn(e1,f1),lijn(f1,f0),lijn(f0,e0)};
    }
    mantel(hoek,PI/2);
    wand(lijn(p+r*y,q+r*y),plat());
    kap.push_back(rand(q,PI/2,3*PI/2));
    wand(kap.back(),{});
    wand(lijn(q-r*y,p-r*y),plat());
    s.vlak(om(kap));
    Gaten gaten;
    gaten[zijde^1].push_back(in);
    if (!uit.empty()) gaten[zijde].push_back(om(uit));
    blok(s,b,gaten);
}

// Coördinaten in het vlak van de gereedschapsas a en de bewegingsrichting.
// x is de projectie van d op het meridiaanvlak loodrecht op a. Voor een
// toroidale afronding zijn de raakpunten n.d = 0 gegeven door de twee
// buishoeken alfa en alfa - pi bij azimut t.
struct Insteek {
    V3 x,y,a,w;
    double sinb,cosb,hoogte;
    int zijde;
    Insteek(const Doos& b,V3 d,V3 as):a(as),w(-1*eenheid(d)),zijde(-1) {
        cosb=dot(a,w); sinb=norm(kruis(a,w));
        if (!(cosb>1e-10 && sinb>1e-10)) weiger("as niet schuin of omgekeerd bij insteek");
        x=eenheid(cosb*a-w);
        y=kruis(a,x);
        for (auto& f:dooszijden(b)) if (norm(w-f.n)<1e-12) {
            zijde=f.zijde;
            hoogte=f.d;
        }
        if (zijde<0) weiger("beweging niet loodrecht op het intreevlak");
    }
    V3 straal(double t) const {return wis::cos(t)*x+wis::sin(t)*y;}
    double alfa(double t) const {return wis::atan2(sinb*wis::cos(t),cosb);}
    Kromme projectie(Kromme f) const {
        V3 n=w; double h=hoogte;
        return [=](double u){V3 p=f(u); return p+(h-dot(p,n))*n;};
    }
    void wand(Schil& s,Lus& lus,Kromme f,bool buiten,Drager drager={}) const {
        lus.push_back(projectie(f));
        strook(s,f,lus.back(),drager,buiten);
    }
    void toets(const Doos& b,V3 d,const std::function<double(V3)>& steun) const {
        for (auto f:dooszijden(b)) if (!(steun(f.n)<f.d))
            weiger("eindstand van het gereedschap niet geheel in de doos");
        if (!(norm(d)-steun(-1*w)>hoogte)) weiger("beginstand snijdt het intreevlak");
    }
};

// Cilinder met cirkelafronding aan het insteekeinde, eventueel tot aan de as.
void afgerond(Schil& s,const Doos& b,const Json& j,V3 d) {
    auto& pr=j[3];
    if (j.size()!=4 || pr.size()!=2 || !is_soort(pr[0],"boog") || !is_soort(pr[1],"lijn"))
        weiger("schuine profielinsteek vraagt een cilinder met cirkelafronding aan de voet");
    auto& bo=pr[0]; auto& li=pr[1];
    double r=bo[4].num(),R=bo[3][1].num(),h=bo[3][0].num(),H=li[2][0].num()-h;
    double tol=1e-10*(R+r);
    auto klopt=[&](const Json& q,double z,double rho){return wis::hypot(q[0].num()-z,q[1].num()-rho)<tol;};
    if (!(r>0 && R>=0 && H>0 && klopt(bo[1],h-r,R) && klopt(bo[2],h,R+r)
            && klopt(li[1],h,R+r) && klopt(li[2],h+H,R+r)))
        weiger("afronding niet tangentieel aan voet en cilinder");
    Insteek m(b,d,eenheid(j[2].v3()));
    V3 c=j[1].v3()+h*m.a+d;
    m.toets(b,d,[=](V3 v){
        double k=dot(v,m.a),t=norm(kruis(m.a,v));
        return dot(c,v)+R*t+(k<0?r:H*k+r*t);
    });
    Drager drager=R>0?torus(c,m.a,R,r):bol(c,r);
    auto punt=[=](double t,double u){return c+(R+r*wis::cos(u))*m.straal(t)+(r*wis::sin(u))*m.a;};
    Lus bodem,opening;
    for (int i=0;i<2;++i) {
        auto hoek=[=](double u){return (i-.5+u)*PI;};
        auto f=[=](double u,double v){
            double t=hoek(u);
            return punt(t,(v-1)*PI/2+v*std::min(0.,m.alfa(t)));
        };
        s.stuk(f,drager,true);
        if (R>0) bodem.push_back([=](double u){return f(u,0);});
        auto rand=[=](double u){return f(u,1);};
        if (!i) {
            auto kop=[=](double u){return rand(u)+H*m.a;};
            strook(s,rand,kop,cilinder(c,m.a,R+r),true);
            m.wand(s,opening,kop,true);
            m.wand(s,opening,lijn(kop(1),rand(1)),true,plat());
        } else {
            m.wand(s,opening,rand,true);
            m.wand(s,opening,lijn(rand(1),rand(1)+H*m.a),true,plat());
        }
    }
    if (R>0) s.vlak(bodem);
    Gaten gaten;
    gaten[m.zijde].push_back(om(opening));
    blok(s,b,gaten);
}

// Een torus in schuine stand. Na deling door het dubbele nulpunt bij
// contact op de binnenrand heeft de torusvergelijking langs d nog twee
// wortels. Bij een plooi is de afstand tot de eerstvolgende wortel
// 2R (sin(beta) cos(t) - g), met g² = r cos(beta)/(R f) - cos²(beta)
// en f² = cos²(beta) + sin²(beta) cos²(t). Dat stuk blijft een wand.
// Gebruik g als parameter, zodat beide takken glad blijven.
void steekring(Schil& s,const Doos& b,Torus t,V3 d) {
    Insteek m(b,d,dot(t.as,d)>0?-1*t.as:t.as);
    double R=t.R,r=t.r,c=m.cosb,a=m.sinb;
    V3 p=t.c+d;
    m.toets(b,d,[=](V3 v){return dot(p,v)+R*norm(kruis(v,m.a))+r;});
    if (r>=R*c || std::abs(r-R*c*c)<1e-10*R) weiger("sluitende of net plooiende binnenrand");
    const bool plooi=r>R*c*c;
    const double fc=wis::cbrt(r*c/R),gc=plooi?std::sqrt(fc*fc-c*c):0;
    auto azimut=[=](double g){
        double f=r*c/(R*(c*c+g*g));
        return wis::acos(std::sqrt(f*f-c*c)/a);
    };
    double t0=plooi?azimut(0.):PI/2;
    auto punt=[=](double u,double v){
        return p+(R+r*wis::cos(v))*m.straal(u)+r*wis::sin(v)*m.a;
    };
    Lus buiten,kern;
    for (double z:{1.,-1.}) {
        Lus l,h;
        auto deel=[&](std::function<V2(double)> bereik,bool binnen) {
            auto f=[=](double u,double v){
                auto q=bereik(u);
                return punt(z*q[0],(1-v)*q[1]+v*m.alfa(q[0]));
            };
            s.stuk(f,torus(p,m.a,R,r),z>0);
            m.wand(s,h,[=](double u){return f(u,1);},z>0);
            Kromme lage=[=](double u){return f(u,0);};
            if (binnen) m.wand(s,l,lage,z<0);
            return lage;
        };
        auto half=[=](double u){return V2{u,m.alfa(u)-PI};};
        Kromme begin=deel([=](double u){return half(t0*u);},!plooi);
        if (plooi) {
            Kromme laag=deel([=](double u){return half(azimut(gc*u));},false);
            Kromme hoog=deel([=](double u){
                double g=gc*(1-u),t1=azimut(g);
                V3 q=punt(t1,m.alfa(t1)-PI)-p+2*R*(a*wis::cos(t1)-g)*m.w;
                double x=dot(q,m.x),y=dot(q,m.y),t2=wis::atan2(y,x);
                double v=wis::atan2(dot(q,m.a),wis::hypot(x,y)-R);
                if (v>m.alfa(t2)) v-=2*PI;
                return V2{t2,v};
            },false);
            strook(s,laag,om(hoog),{},z<0);
            // De verticale rand bij dubbelcontact heeft een tussenknoop.
            // Laat een naad over de binnenwand bij die knoop eindigen.
            Kromme top=m.projectie(begin);
            double b1=norm(hoog(1)-begin(1))/norm(top(1)-begin(1));
            if (!(b1>0 && b1<1)) weiger("plooi buiten de opening");
            Kromme naad=[=](double u){return (1-b1)*begin(u)+b1*top(u);};
            strook(s,begin,naad,{},z<0);
            strook(s,naad,top,{},z<0);
            l.push_back(top);
        }
        deel([=](double u){return half(PI-t0+t0*u);},true);
        if (z<0) {l=om(l);h=om(h);}
        buiten.insert(buiten.end(),h.begin(),h.end());
        kern.insert(kern.end(),l.begin(),l.end());
    }
    Gaten gaten;
    gaten[m.zijde].push_back(om(buiten));
    s.vlak(kern);
    blok(s,b,gaten);
}

// Een geveegde bol door een plaat. Projectie en Minkowski-som met de
// bol commuteren, dus de contour is de parallelkromme op afstand r van
// de geprojecteerde baan, afgekapt bij alle onderlinge snijpunten.
struct Boogdeel {
    Kromme f;
    Drager drager;
};

std::vector<std::vector<Boogdeel>> buisschaduw(Kromme p,Kromme v,V3 n,double r,int aantal) {
    auto rechts=[=](double t){return r*eenheid(kruis(v(t),n));};
    auto kap=[=](double t,double z) {
        V3 x=z*rechts(t);
        return Boogdeel{boog(p(t),x,kruis(n,x),0,PI),cilinder(p(t),n,r)};
    };
    Boogdeel contour[4]={
        {[=](double t){return p(t)+rechts(t);},{}},
        kap(1,1),
        {[=](double t){return p(1-t)-rechts(1-t);},{}},
        kap(0,-1)
    };
    auto kruis2=[=](V3 x,V3 y){return dot(n,kruis(x,y));};
    // Koorden dienen enkel als startwaarde voor Newton, geen enkele
    // koorde wordt een ribbe van het resultaat.
    auto kruisingen=[&](int stappen) {
        struct Koorde {int i; double t,dt; V3 a,b;};
        std::vector<Koorde> k;
        std::array<std::vector<double>,4> knoop;
        for (int i=0;i<4;++i) {
            knoop[i]={0,1};
            int m=i%2?48:stappen;
            auto& f=contour[i].f;
            for (int z=0;z<m;++z) {
                double t=double(z)/m,h=1./m;
                k.push_back({i,t,h,f(t),f(t+h)-f(t)});
            }
        }
        auto afgeleid=[](const Kromme& f,double t){return 5e5*(f(t+1e-6)-f(t-1e-6));};
        for (size_t i=0;i<k.size();++i) for (size_t j=i+2;j<k.size();++j) {
            if (i==0 && j+1==k.size()) continue;
            auto& u=k[i]; auto& w=k[j];
            double d=kruis2(u.b,w.b);
            if (std::abs(d)<1e-14*norm(u.b)*norm(w.b)) continue;
            double x=kruis2(w.a-u.a,w.b)/d,y=kruis2(w.a-u.a,u.b)/d;
            if (x<0 || x>=1 || y<0 || y>=1) continue;
            x=u.t+x*u.dt; y=w.t+y*w.dt;
            auto& f=contour[u.i].f; auto& g=contour[w.i].f;
            for (int z=0;z<12;++z) {
                V3 df=afgeleid(f,x),dg=afgeleid(g,y),e=g(y)-f(x);
                d=kruis2(df,dg);
                if (std::abs(d)<1e-7*norm(df)*norm(dg)) weiger("rakende takken van de buisschaduw");
                x+=kruis2(e,dg)/d; y+=kruis2(e,df)/d;
                if (norm(e)<1e-12*r) break;
            }
            if (!(norm(f(x)-g(y))<1e-10*r && x>0 && x<1 && y>0 && y<1))
                weiger("onzekere kruising van de parallelkrommen");
            knoop[u.i].push_back(x);
            knoop[w.i].push_back(y);
        }
        for (auto& rij:knoop) std::stable_sort(rij.begin(),rij.end());
        return knoop;
    };
    auto grof=kruisingen(aantal),fijn=kruisingen(2*aantal);
    // De loodvoeten zijn de stationaire punten van de afstand. Een
    // contourpunt mag geen tweede winding dichterbij dan r hebben.
    auto zichtbaar=[&](V3 q) {
        auto afstand=[&](double t){return norm(p(t)-q);};
        auto daling=[&](double t){return dot(v(t),p(t)-q);};
        double best=std::min(afstand(0),afstand(1));
        for (int i=0;i<aantal;++i) {
            double a=double(i)/aantal,b=double(i+1)/aantal;
            if (daling(a)>0 || daling(b)<0) continue;
            for (int j=0;j<52;++j) {
                double c=(a+b)/2;
                if (daling(c)<0) a=c; else b=c;
            }
            best=std::min(best,afstand((a+b)/2));
        }
        if (best>r+1e-9*r) weiger("loodvoet ontbreekt op de geprojecteerde baan");
        return best>=r-1e-9*r;
    };
    std::vector<Boogdeel> vrij;
    for (int i=0;i<4;++i) {
        if (grof[i].size()!=fijn[i].size()) weiger("onzeker aantal snijpunten van de buisschaduw");
        Kromme f=contour[i].f;
        for (size_t j=1;j<fijn[i].size();++j) {
            double a=fijn[i][j-1],b=fijn[i][j];
            if (std::abs(b-grof[i][j])>1e-10 || b-a<1e-9) weiger("samenvallende takken van de buisschaduw");
            auto stuk=[=](double u){return f(a+(b-a)*u);};
            bool houden=zichtbaar(stuk(.5));
            for (double t:{.125,.875}) if (zichtbaar(stuk(t))!=houden) weiger("wisselende dekking van de buisschaduw");
            if (houden) vrij.push_back({stuk,contour[i].drager});
        }
    }
    std::vector<std::vector<Boogdeel>> lussen;
    while (!vrij.empty()) {
        auto deel=vrij.back(); vrij.pop_back();
        lussen.push_back({deel});
        auto& lus=lussen.back();
        while (norm(lus.front().f(0)-lus.back().f(1))>1e-9*r) {
            auto it=std::find_if(vrij.begin(),vrij.end(),[&](const auto& tak){return norm(tak.f(0)-lus.back().f(1))<1e-9*r;});
            if (it==vrij.end()) weiger("open lus in de buisschaduw");
            lus.push_back(*it);
            vrij.erase(it);
        }
    }
    return lussen;
}

void buisdoor(Schil& s,const Doos& b,const Json& j,V3 d) {
    if (!is_soort(j[1],"bol")) weiger("doorsteek van een geneste veeg vraagt een geveegde bol");
    auto bw=lees_beweging(j[2]);
    if (bw.soort!=Beweging::schroef || bw.groei || bw.uitloop) weiger("buisschaduw vraagt een constante schroefbeweging");
    V3 m=j[1][1].v3(),a=bw.as,n=eenheid(d);
    double r=j[1][2].num(),z=dot(m-bw.p,a),h=bw.spoed/(2*PI),dt=bw.tot-bw.van;
    V3 x=m-bw.p-z*a,y=kruis(a,x);
    double R=norm(x),c=std::abs(dot(n,a)),vmin=R*c-std::abs(h)*norm(kruis(a,n));
    if (!(r>0 && vmin>0 && vmin*vmin>R*r && std::abs(dt)>0 && std::abs(dt)<128*PI))
        weiger("omgeslagen parallelkromme of te lange buisbaan");
    // Norm van de afgeleide is minstens vmin per radiaal. De kromming
    // van de projectie is hoogstens R/vmin². Beide offsets blijven regulier.
    auto steun=[&](V3 e) {
        double f=dot(a,e);
        return dot(bw.p,e)+z*f+R*norm(kruis(a,e))+r+std::max(h*bw.van*f,h*bw.tot*f);
    };
    int zijde=-1; double lo=0,hi=0;
    for (auto& f:dooszijden(b)) {
        double k=f.d-b.maat(f.zijde/2);
        if (steun(f.n)<k && dot(d,f.n)-steun(-1*f.n)>f.d) {
            zijde=f.zijde;lo=k;hi=f.d;
        }
    }
    if (zijde<0) weiger("onvolledige doorsteek van een geveegde buis");
    for (auto& f:dooszijden(b)) if (f.zijde/2!=zijde/2 && steun(f.n)+std::max(0.,dot(d,f.n))>=f.d)
        weiger("buisschaduw kan de rand van de plaat raken");
    V3 e=dooszijden(b)[zijde].n;
    auto projecteer=[=](V3 q){return q-dot(n,q)*n;};
    auto p=[=](double u){
        double t=bw.van+dt*u;
        return projecteer(bw.p+(z+h*t)*a+wis::cos(t)*x+wis::sin(t)*y);
    };
    auto v=[=](double u){
        double t=bw.van+dt*u;
        return projecteer(dt*(h*a-wis::sin(t)*x+wis::cos(t)*y));
    };
    auto lussen=buisschaduw(p,v,n,r,std::max(64,int(std::ceil(std::abs(dt)*16))));
    Gaten gaten;
    int buiten=0,deel=0;
    for (auto& lus:lussen) {
        double zin=0;
        V3 o=lus.front().f(0);
        for (auto& tak:lus) for (int i=0;i<32;++i)
            zin+=dot(kruis(tak.f(i/32.)-o,tak.f((i+1)/32.)-o),n);
        if (zin<0) s.deel=++deel; else ++buiten;
        Lus l,u;
        for (auto& tak:lus) {
            Kromme f=tak.f;
            auto op=[=](double h0){return [=](double t){V3 q=f(t); return q+((h0-dot(q,e))/dot(n,e))*n;};};
            l.push_back(op(lo)); u.push_back(op(hi));
            strook(s,l.back(),u.back(),tak.drager,true);
        }
        if (zin<0) {s.vlak(l); s.vlak(om(u)); s.deel=0;}
        else {gaten[zijde^1].push_back(l);gaten[zijde].push_back(om(u));}
    }
    if (buiten!=1) weiger("buisschaduw zonder eenduidige buitenrand");
    blok(s,b,gaten);
}

} // namespace

void schuif(Schil& s,const Recept& r) {
    const auto& j=*r.gereedschap;
    const V3 d=r.beweging.d;
    double l=norm(d);
    if (!(l>0)) weiger("verschuiving van lengte nul");
    V3 n=eenheid(d);
    bool blokvorm=r.werkstuk && is_soort(*r.werkstuk,"doos");
    Doos b=blokvorm?lees_doos(*r.werkstuk):Doos{};
    bool rond=is_soort(j,"rond");
    const auto& bron=rond?j[1]:j;
    if (is_soort(bron,"doos") || is_soort(bron,"veelvlak")) {
        if (r.werkstuk && !blokvorm) weiger("veelvlak vraagt een doos als werkstuk");
        double straal=rond?j[2].num():0.;
        if (straal<0) weiger("negatieve afrondingsstraal");
        veelvlak(s,bron,d,straal,blokvorm?&b:nullptr);
        return;
    }
    if (!r.werkstuk) {
        if (is_soort(j,"torus")) {ringvlak(s,lees_torus(j),d); return;}
        weiger("vrije translatie vraagt een convex veelvlak of torus");
    }
    auto& w=*r.werkstuk;
    if (!blokvorm && !is_soort(w,"cilinder")) weiger("doorsteek vraagt prismatisch werkstuk of cilinder");
    if (blokvorm && is_soort(j,"veeg")) {buisdoor(s,b,j,d); return;}
    if (blokvorm && is_soort(j,"staand")) {
        // As loodrecht op de beweging, volledig door een vlakkenpaar: het prisma over de schaduw van de meridiaan.
        for (int k=0;k<3;++k) if (j.size()==4 && staande_doorsteek(s,b,k,d,j)) return;
        afgerond(s,b,j,d);
        return;
    }
    auto g=lees_gereedschap(j);
    if (!blokvorm) {
        V3 a=w[1].v3(),c=w[2].v3(),x,y;
        if (norm(kruis(n,eenheid(c-a)))>1e-12) weiger("translatie schuin op de staafas");
        double lo=std::min(dot(a,n),dot(c,n)),hi=std::max(dot(a,n),dot(c,n));
        if (!(g.steun(n)<lo && l-g.steun(-1*n)>hi)) weiger("onvolledige doorsteek van een staaf");
        basis_loodrecht(n,x,y);
        door(s,r,g,x,y,lo,hi);
        return;
    }
    bool schuin_buiten=false;
    for (int k=0;k<3;++k) {
        V3 e=dot(d,b.e[k])<0?-1*b.e[k]:b.e[k];
        double lo=dot(b.o,e)+(dot(e,b.e[k])<0?-b.hi[k]:b.lo[k]),hi=lo+b.maat(k);
        if (!(g.steun(e)<lo && dot(d,e)-g.steun(-1*e)>hi)) continue;
        if (norm(kruis(n,e))<1e-12 && !(g.delen.size()==1 && g.delen[0].soort==Deel::ellipsoide)) {
            V3 x=b.e[(k+1)%3];
            door(s,r,g,x,kruis(n,x),lo,hi);
        } else {
            if (g.delen.size()!=1) weiger("schuine doorsteek met samengesteld gereedschap");
            const Deel& dl=g.delen[0];
            if (dl.soort==Deel::omw && norm(kruis(dl.a,n))>1e-12) {
                // Een cilinder schuin op de beweging: door deze twee vlakken als de schaduw erbinnen valt, anders een
                // volgende as (het gereedschap kan langs meer assen volledig door de doos gaan).
                if (schuine_cilinder(s,b,k,d,dl)) return;
                schuin_buiten=true;
                continue;
            }
            ellips(s,b,k,d,dl);
        }
        return;
    }
    if (schuin_buiten) weiger("schuine doorsteek: de schaduw van de cilinder valt buiten de zijden van elk vlakkenpaar");
    if (is_soort(j,"torus")) {steekring(s,b,lees_torus(j),d); return;}
    if (is_soort(j,"cilinder") && std::abs(dot(n,eenheid(j[2].v3()-j[1].v3())))>1e-10) {
        steekcilinder(s,b,j,d); return;
    }
    if (is_soort(j,"kegel") || is_soort(j,"cilinder")) {dwars(s,b,j,d); return;}
    weiger("geen volledige doorsteek en geen ondersteunde eindstand");
}

} // namespace wkern::lichaam
