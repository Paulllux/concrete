// Begrenzen van kandidaatlappen. Zie veegtrim.h.
//
// 1. Elke lap krijgt een driehoeksnet in zijn parameterdomein. Snijdende
//    driehoeken van verschillende lappen geven startpunten; driehoeken bij
//    een gedeelde zijde of hoek van twee lappen tellen niet mee.
// 2. Vanaf elk startpunt volgt de kern de exacte snijkromme f_a = f_b met
//    een voorspeller langs de raaklijn en Newton op een loodvlak, tot de
//    kromme een domein verlaat of sluit.
// 3. Kruisen twee krommen in een domein, dan ontmoeten drie lappen elkaar.
//    Het tripelpunt wordt exact opgelost en splitst alle drie de krommen.
// 4. Per lap vormen de zijden en de krommestukken een vlakke graaf. Elk
//    gebied krijgt de uitspraak van de keuzefunctie in een binnenpunt.
// 5. Behouden gebieden worden vlakken van de schil: een vlak deel blijft
//    analytisch, een vrij deel krijgt de lap als drager op zijn omhullende
//    rechthoek in de parameters.
#include "veegtrim.h"
#include "zeker.h"
#include <algorithm>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <map>
#include <tuple>
#include <set>
#include <memory>
#include <unordered_map>
#include "wis.h"

namespace wkern::lichaam {
namespace {
using X4=std::array<double,4>;
V2 plus2(V2 a,V2 b){return {a[0]+b[0],a[1]+b[1]};}
V2 min2(V2 a,V2 b){return {a[0]-b[0],a[1]-b[1]};}
V2 maal2(double s,V2 a){return {s*a[0],s*a[1]};}
double kr2(V2 a,V2 b){return a[0]*b[1]-a[1]*b[0];}
double in2(V2 a,V2 b){return a[0]*b[0]+a[1]*b[1];}
double lengte2(V2 a){return wis::hypot(a[0],a[1]);}
bool spoor() {static bool s=std::getenv("WKERN_TRIMSPOOR")!=nullptr; return s;}

template<int N> bool los(std::array<std::array<double,N>,N> A,std::array<double,N> b,std::array<double,N>& x) {
    double schaal=0;
    for(auto& r:A) for(double v:r) schaal=std::max(schaal,std::abs(v));
    if(!(schaal>0)) return false;
    for(int c=0;c<N;++c) {
        int p=c;
        for(int r=c+1;r<N;++r) if(std::abs(A[r][c])>std::abs(A[p][c])) p=r;
        if(!(std::abs(A[p][c])>1e-14*schaal)) return false;
        std::swap(A[p],A[c]);
        std::swap(b[p],b[c]);
        for(int r=c+1;r<N;++r) {
            double m=A[r][c]/A[c][c];
            for(int k=c;k<N;++k) A[r][k]-=m*A[c][k];
            b[r]-=m*b[c];
        }
    }
    for(int r=N-1;r>=0;--r) {
        double s=b[r];
        for(int k=r+1;k<N;++k) s-=A[r][k]*x[k];
        x[r]=s/A[r][r];
    }
    return true;
}
double det3(V3 a,V3 b,V3 c){return dot(a,kruis(b,c));}
// Lagrange-interpolatie door (e[i], y[i]), geevalueerd in t (vaste volgorde).
template<class T> T lagrange(const std::vector<double>& e,const std::vector<T>& y,double t) {
    T r=y[0];
    for(auto& v:r) v=0;
    for(size_t i=0;i<e.size();++i) {
        double g=1;
        for(size_t j=0;j<e.size();++j) if(j!=i) g*=(t-e[j])/(e[i]-e[j]);
        for(size_t m=0;m<r.size();++m) r[m]+=g*y[i][m];
    }
    return r;
}
double lagrange0(const std::vector<double>& e,const std::vector<double>& y) {
    std::vector<std::array<double,1>> z;
    for(double v:y) z.push_back({v});
    return lagrange(e,z,0.)[0];
}

struct Lap {
    const Kandidaat* k=nullptr;
    std::vector<V2> dom;
    bool vierkant=true;
    std::vector<bool> pool;   // zijde valt samen tot een punt
    std::vector<V3> hoek3;
    // net
    std::vector<V2> uv;
    std::vector<V3> xyz;
    std::vector<std::array<int,3>> tri;
    std::vector<uint32_t> nabij;   // bit z: bij zijde z, bit 16+h: bij hoek h
    std::vector<std::array<int,2>> cel; // rooster (i,j); bij een veelhoek (-1,-1)
    std::vector<V2> midden;
    double grootte=0;              // celmaat in parameters bij een veelhoek
    bool weg=false;
    V3 f(V2 p) const {return k->f(p[0],p[1]);}
    void afg(V2 p,V3& x,V3& fu,V3& fv) const {
        constexpr double h=1e-6;
        x=f(p);
        fu=(.5/h)*(f({p[0]+h,p[1]})-f({p[0]-h,p[1]}));
        fv=(.5/h)*(f({p[0],p[1]+h})-f({p[0],p[1]-h}));
    }
    int n() const {return int(dom.size());}
    V2 zijde(int z,double s) const {
        V2 a=dom[z],b=dom[(z+1)%n()];
        return plus2(a,maal2(s,min2(b,a)));
    }
    // Ondertekende afstand tot zijde z, positief naar binnen.
    double binnen(int z,V2 p) const {
        V2 a=dom[z],b=dom[(z+1)%n()];
        V2 d=min2(b,a);
        return kr2(d,min2(p,a))/lengte2(d);
    }
    bool bevat(V2 p,double tol=1e-12) const {
        for(int z=0;z<n();++z) if(binnen(z,p)<-tol) return false;
        return true;
    }
};

struct Snij {
    int a=-1,b=-1;
    std::vector<X4> x;
    std::vector<V3> p;
    std::vector<int> knoop;   // -1 of nummer van het hoekpunt
    bool dicht=false;
    // raak: dichte stukken naar een ontaard eind; spits: zelfdoorsnijding loopt vast bij de diagonaal;
    // veelterm: het eind is exact bepaald en de raak dichte stukken plus het eind liggen op lijnen
    // evenwijdig aan de zijde: tussen hen volgt de kromme uit Lagrange-interpolatie in de afstand
    // tot de zijde (daar is Newton slecht geconditioneerd en kan van tak wisselen).
    struct Eind {int lap=-1,zijde=-1;double s=0;int raak=0;bool spits=false;bool veelterm=false;};
    Eind eind[2];
    std::vector<double> boog;  // booglengte langs de punten
    bool naad=false;           // hulpribbe in een lap: beide voetpunten gelijk
    // Staart van een zwaluwstaart: het laatste stuk tot het samenvalpunt als
    // functie van de scheiding rho: het midden is even in rho, de dwars-
    // component oneven. Newton bepaalt het midden langs de scheiding daar maar
    // tot op eps/rho^3 (de lap vouwt er), dus een gewogen kleinste-kwadraten-
    // veelterm in z = rho^2 door punten met ruime scheiding, vast in x0.
    struct Staart {
        static constexpr int P=6;
        bool aan=false;
        V2 w{0,0},n{0,0};
        V2 m0{0,0};double e0=0;     // in x0 (z = z0)
        double z0=0,zlo=0;          // pasgebied [zlo,z0]
        V2 am[P]{};double ae[P]{};  // Chebyshevcoefficienten
        X4 x0{};
        double r0=0;
        size_t i0=0;
        static void basis(double t,double* T) {
            T[0]=1;T[1]=t;
            for(int k=2;k<P;++k) T[k]=2*t*T[k-1]-T[k-2];
        }
        double t(double z) const {return (2*z-(zlo+z0))/(z0-zlo);}
        V2 midden(double z) const {
            double T[P];basis(t(z),T);
            V2 r{0,0};
            for(int k=0;k<P;++k) r=plus2(r,maal2(T[k],am[k]));
            return plus2(m0,maal2(z-z0,r));
        }
        double dwars(double z) const {
            double T[P];basis(t(z),T);
            double r=0;
            for(int k=0;k<P;++k) r+=T[k]*ae[k];
            return e0+(z-z0)*r;
        }
        double scheiding(const X4& y) const {return (y[0]-y[2])*w[0]+(y[1]-y[3])*w[1];}
        X4 punt(double rho) const {
            V2 c=midden(rho*rho);
            double q=rho*dwars(rho*rho);
            V2 d{rho*w[0]+q*n[0],rho*w[1]+q*n[1]};
            return {c[0]+d[0]/2,c[1]+d[1]/2,c[0]-d[0]/2,c[1]-d[1]/2};
        }
    } staart;
};

struct Werk : std::enable_shared_from_this<Werk> {
    Begrenzing opdracht;
    double S;
    double hcel;
    std::vector<Lap> lap;
    std::vector<Snij> snij;
    std::vector<V3> knopen;
    std::map<int,std::vector<V2>> spitsen;   // per lap: punten van zwaluwstaarten
    // contacten per paar lappen: maskers die samen niet als startpunt tellen
    std::map<std::pair<int,int>,std::vector<std::pair<uint32_t,uint32_t>>> contact;
    // gedeelde zijden: (lap,zijde) -> (lap,zijde)
    std::map<std::pair<int,int>,std::pair<int,int>> buur;
    // een lap met een keerribbe doet mee (Kandidaat::keerribbe): bijna rakende lappen zijn dan
    // gewoon, ook naar hoeken die een blad met een strook en een eindstand deelt
    bool keerribben=false;

    explicit Werk(const Begrenzing& o):opdracht(o),S(o.schaal),hcel(o.cel>0?o.cel:o.schaal/120) {}

    int knoop(V3 p) {
        for(int i=0;i<int(knopen.size());++i) if(norm(knopen[i]-p)<1e-9*S) return i;
        knopen.push_back(p);
        return int(knopen.size())-1;
    }

    // ------------------------------------------------------------ voorbereiding
    void lappen() {
        for(auto& k:opdracht.lappen) if(k.keerribbe) keerribben=true;
        for(auto& k:opdracht.lappen) {
            Lap l;
            l.k=&k;
            l.dom=k.domein;
            if(l.dom.empty()) l.dom={{0,0},{1,0},{1,1},{0,1}};
            else l.vierkant=false;
            if(l.dom.size()<3) weiger("begrenzing: domein met minder dan drie hoeken");
            double opp=0;
            for(int i=0;i<l.n();++i) opp+=kr2(l.dom[i],l.dom[(i+1)%l.n()]);
            if(!(opp>0)) weiger("begrenzing: domein niet tegen de klok in");
            for(int z=0;z<l.n();++z) {
                l.hoek3.push_back(l.f(l.dom[z]));
                bool p=true;
                for(int i=1;i<8 && p;++i) if(norm(l.f(l.zijde(z,i/8.))-l.f(l.dom[z]))>1e-9*S) p=false;
                l.pool.push_back(p);
            }
            lap.push_back(std::move(l));
        }
    }

    void voorkeuze() {
        if(spoor()) for(size_t i=0;i<lap.size();++i) std::cerr<<"lap "<<i<<" "<<lap[i].k->naam<<"\n";
        // Een lap die op alle proefpunten binnen het resultaat ligt, doet niet mee.
        for(auto& l:lap) {
            if(opdracht.marge && l.vierkant) {
                constexpr int n=48;
                std::vector<V3> x((n+1)*(n+1));
                for(int j=0;j<=n;++j) for(int i=0;i<=n;++i) x[j*(n+1)+i]=l.f({double(i)/n,double(j)/n});
                double h=0;
                for(int j=0;j<n;++j) for(int i=0;i<n;++i)
                    h=std::max(h,norm(x[j*(n+1)+i]-x[(j+1)*(n+1)+i+1]));
                h=std::max(h,0.)*.75+1e-9*S;
                // De maat is 1-Lipschitz: eerst een grof rooster (elke achtste knoop);
                // een fijn punt binnen een grove cel waarvoor de grens van een hoek al
                // met marge boven h ligt, hoeft niet meer uitgerekend.
                bool weg=true;
                std::vector<double> mv(x.size(),-1e300);
                std::vector<char> bekend(x.size(),0);
                constexpr int g=8;
                for(int j=0;j<=n && weg;j+=g) for(int i=0;i<=n && weg;i+=g) {
                    size_t k=size_t(j*(n+1)+i);
                    mv[k]=opdracht.marge(x[k],l.k->deel);
                    bekend[k]=1;
                    if(!(mv[k]>h)) weg=false;
                }
                for(int j=0;j<=n && weg;++j) for(int i=0;i<=n && weg;++i) {
                    size_t k=size_t(j*(n+1)+i);
                    if(bekend[k]) continue;
                    double grens=-1e300;
                    int i0=i/g*g,j0=j/g*g;
                    for(int jj:{j0,std::min(j0+g,n)}) for(int ii:{i0,std::min(i0+g,n)}) {
                        size_t c=size_t(jj*(n+1)+ii);
                        grens=std::max(grens,mv[c]-norm(x[k]-x[c]));
                    }
                    if(grens>h+1e-6*S) continue;
                    if(!(opdracht.marge(x[k],l.k->deel)>h)) weg=false;
                }
                l.weg=weg;
                continue;
            }
            bool alles=true;
            for(int i=1;i<8 && alles;++i) for(int j=1;j<8 && alles;++j) {
                V2 p;
                if(l.vierkant) p={i/8.,j/8.};
                else {
                    V2 c{0,0};
                    for(auto q:l.dom) c=plus2(c,q);
                    c=maal2(1./l.n(),c);
                    int z=(i*7+j)%l.n();
                    double a=i/8.,b=j/8.*(1-a);
                    p=plus2(c,plus2(maal2(a,min2(l.dom[z],c)),maal2(b,min2(l.dom[(z+1)%l.n()],c))));
                }
                if(opdracht.kies(l.f(p),l.k->deel)!=-1) alles=false;
            }
            // ook langs de zijden: een hoek van de lap kan alleen naar buiten steken
            for(int z=0;z<l.n() && alles;++z) for(int i=0;i<16 && alles;++i)
                if(opdracht.kies(l.f(l.zijde(z,i/16.)),l.k->deel)!=-1) alles=false;
            l.weg=alles;
        }
    }

    void netten() {
        for(auto& l:lap) {
            if(l.weg) continue;
            if(l.vierkant) {
                // Celmaat volgt de grootste lengte van de isolijnen.
                double lu=0,lv=0;
                constexpr int m=16;
                for(int j=0;j<=m;++j) {
                    double a=0,b=0;
                    for(int i=0;i<m;++i) {
                        a+=norm(l.f({(i+1.)/m,double(j)/m})-l.f({double(i)/m,double(j)/m}));
                        b+=norm(l.f({double(j)/m,(i+1.)/m})-l.f({double(j)/m,double(i)/m}));
                    }
                    lu=std::max(lu,a);
                    lv=std::max(lv,b);
                }
                int nu=std::clamp(int(std::ceil(lu/hcel)),8,180),nv=std::clamp(int(std::ceil(lv/hcel)),8,180);
                for(int j=0;j<=nv;++j) for(int i=0;i<=nu;++i) {
                    V2 p{double(i)/nu,double(j)/nv};
                    l.uv.push_back(p);
                    l.xyz.push_back(l.f(p));
                }
                auto id=[&](int i,int j){return j*(nu+1)+i;};
                constexpr int r=2;
                for(int j=0;j<nv;++j) for(int i=0;i<nu;++i) {
                    uint32_t m=0;
                    if(j<r) m|=1u;
                    if(i>=nu-r) m|=2u;
                    if(j>=nv-r) m|=4u;
                    if(i<r) m|=8u;
                    if(i<r && j<r) m|=1u<<16;
                    if(i>=nu-r && j<r) m|=1u<<17;
                    if(i>=nu-r && j>=nv-r) m|=1u<<18;
                    if(i<r && j>=nv-r) m|=1u<<19;
                    for(int t=0;t<2;++t) {
                        l.tri.push_back(t?std::array<int,3>{id(i,j),id(i+1,j+1),id(i,j+1)}
                                         :std::array<int,3>{id(i,j),id(i+1,j),id(i+1,j+1)});
                        l.nabij.push_back(m);
                        l.cel.push_back({i,j});
                        l.midden.push_back({(i+.5)/nu,(j+.5)/nv});
                    }
                }
            } else {
                V2 c{0,0};
                for(auto q:l.dom) c=plus2(c,q);
                c=maal2(1./l.n(),c);
                double groot=0;
                for(int z=0;z<l.n();++z) groot=std::max(groot,norm(l.hoek3[z]-l.f(c)));
                int m=std::clamp(int(std::ceil(groot/hcel)),2,60);
                double uvmaat=0;
                for(auto q:l.dom) uvmaat=std::max(uvmaat,lengte2(min2(q,c)));
                l.grootte=uvmaat/m;
                for(int z=0;z<l.n();++z) {
                    V2 a=l.dom[z],b=l.dom[(z+1)%l.n()];
                    int basis=int(l.uv.size());
                    std::vector<std::vector<int>> id(m+1);
                    for(int i=0;i<=m;++i) for(int j=0;j<=m-i;++j) {
                        V2 p=plus2(c,plus2(maal2(double(i)/m,min2(a,c)),maal2(double(j)/m,min2(b,c))));
                        id[i].push_back(int(l.uv.size()));
                        l.uv.push_back(p);
                        l.xyz.push_back(l.f(p));
                    }
                    (void)basis;
                    auto voeg=[&](int p,int q,int s) {
                        V2 mid=maal2(1./3,plus2(l.uv[p],plus2(l.uv[q],l.uv[s])));
                        uint32_t msk=0;
                        for(int y=0;y<l.n();++y) {
                            if(std::abs(l.binnen(y,mid))<2.5*l.grootte) msk|=1u<<y;
                            if(lengte2(min2(mid,l.dom[y]))<2.5*l.grootte) msk|=1u<<(16+y);
                        }
                        l.tri.push_back({p,q,s});
                        l.nabij.push_back(msk);
                        l.cel.push_back({-1,-1});
                        l.midden.push_back(mid);
                    };
                    for(int i=0;i<m;++i) for(int j=0;j<m-i;++j) {
                        voeg(id[i][j],id[i+1][j],id[i][j+1]);
                        if(j+1<m-i) voeg(id[i+1][j],id[i+1][j+1],id[i][j+1]);
                    }
                }
            }
        }
    }

    // Projecteer x op zijde z van lap l: parameter en afstand.
    std::pair<double,double> projecteer(const Lap& l,int z,V3 x) {
        int k=0;
        double best=1e300;
        constexpr int n=48;
        for(int i=0;i<=n;++i) {
            double d=norm(l.f(l.zijde(z,double(i)/n))-x);
            if(d<best){best=d;k=i;}
        }
        double a=std::max(0.,double(k-1)/n),b=std::min(1.,double(k+1)/n);
        for(int i=0;i<70;++i) {
            double p=(2*a+b)/3,q=(a+2*b)/3;
            if(norm(l.f(l.zijde(z,p))-x)<norm(l.f(l.zijde(z,q))-x)) b=q; else a=p;
        }
        double s=(a+b)/2;
        return {s,norm(l.f(l.zijde(z,s))-x)};
    }

    // Als projecteer, maar met elk plaatselijk minimum van de bemonstering: een
    // zijde die in de ruimte bijna op zichzelf terugkomt (over een vouw van de
    // drager) heeft meer dan een dal in de afstand.
    std::pair<double,double> projecteer_overal(const Lap& l,int z,V3 x) {
        constexpr int n=192;
        std::vector<double> d(n+1);
        for(int i=0;i<=n;++i) d[i]=norm(l.f(l.zijde(z,double(i)/n))-x);
        std::pair<double,double> best{0,1e300};
        for(int k=0;k<=n;++k) {
            if((k>0 && d[k-1]<d[k]) || (k<n && d[k+1]<d[k])) continue;
            double a=std::max(0.,double(k-1)/n),b=std::min(1.,double(k+1)/n);
            for(int i=0;i<80;++i) {
                double p=(2*a+b)/3,q=(a+2*b)/3;
                if(norm(l.f(l.zijde(z,p))-x)<norm(l.f(l.zijde(z,q))-x)) b=q; else a=p;
            }
            double s=(a+b)/2,e=norm(l.f(l.zijde(z,s))-x);
            if(e<best.second) best={s,e};
        }
        return best;
    }

    void contacten() {
        int n=int(lap.size());
        // omhullende dozen van de zijden
        std::vector<std::vector<std::array<V3,2>>> doos(n);
        for(int a=0;a<n;++a) for(int z=0;z<lap[a].n();++z) {
            V3 lo=lap[a].hoek3[z],hi=lo;
            for(int i=1;i<=16;++i) {
                V3 p=lap[a].f(lap[a].zijde(z,i/16.));
                for(int k=0;k<3;++k){lo[k]=std::min(lo[k],p[k]);hi[k]=std::max(hi[k],p[k]);}
            }
            for(int k=0;k<3;++k){double m=.05*hcel;lo[k]-=m;hi[k]+=m;}
            doos[a].push_back({lo,hi});
        }
        auto raakt=[](const std::array<V3,2>& p,const std::array<V3,2>& q) {
            for(int k=0;k<3;++k) if(p[1][k]<q[0][k] || q[1][k]<p[0][k]) return false;
            return true;
        };
        // Proefpunten per zijde (dezelfde als in projecteer) en de grootste afstand
        // tussen twee opeenvolgende: ligt een punt verder dan twee keer die afstand
        // van alle proefpunten, dan zeker niet binnen 1e-7 S van de zijde.
        std::vector<std::vector<std::vector<V3>>> monster(n);
        std::vector<std::vector<double>> gat(n);
        std::vector<std::vector<std::array<V3,5>>> vijf(n);
        for(int a=0;a<n;++a) for(int z=0;z<lap[a].n();++z) {
            std::vector<V3> m;
            double g=0;
            for(int i=0;i<=48;++i) {
                m.push_back(lap[a].f(lap[a].zijde(z,double(i)/48)));
                if(i) g=std::max(g,norm(m[size_t(i)]-m[size_t(i)-1]));
            }
            monster[a].push_back(std::move(m));
            gat[a].push_back(g);
            std::array<V3,5> v;
            for(int i=1;i<=5;++i) v[size_t(i)-1]=lap[a].f(lap[a].zijde(z,i/6.));
            vijf[a].push_back(v);
        }
        auto op_zijde=[&](int b,int zb,V3 x) {
            double best=1e300;
            for(auto& q:monster[b][size_t(zb)]) best=std::min(best,norm(q-x));
            if(best>1e-7*S+2*gat[b][size_t(zb)]) return false;
            return projecteer(lap[b],zb,x).second<1e-7*S;
        };
        for(int a=0;a<n;++a) for(int b=a;b<n;++b) {
            auto& A=lap[a];
            auto& B=lap[b];
            std::vector<std::pair<uint32_t,uint32_t>> c;
            // gedeelde zijden
            for(int za=0;za<A.n();++za) if(!A.pool[za]) for(int zb=0;zb<B.n();++zb) if(!B.pool[zb]) {
                if(a==b && za==zb) continue;
                if(!raakt(doos[a][za],doos[b][zb])) continue;
                int raak=0;
                for(int i=1;i<=5;++i) if(op_zijde(b,zb,vijf[a][size_t(za)][size_t(i)-1])) ++raak;
                if(raak>=3) {
                    c.push_back({1u<<za,1u<<zb});
                    if(raak==5) {
                        buur[{a,za}]={b,zb};
                        buur[{b,zb}]={a,za};
                    }
                }
            }
            // gedeelde hoeken en polen
            auto punten=[](const Lap& l) {
                std::vector<std::pair<V3,uint32_t>> r;
                for(int z=0;z<l.n();++z) {
                    uint32_t m=1u<<(16+z);
                    int v=(z+l.n()-1)%l.n();
                    if(l.pool[z]) m|=(1u<<z)|(1u<<(16+(z+1)%l.n()));
                    if(l.pool[v]) m|=1u<<v;
                    r.push_back({l.hoek3[z],m});
                }
                return r;
            };
            auto pa=punten(A),pb=punten(B);
            for(size_t i=0;i<pa.size();++i) for(size_t j=0;j<pb.size();++j) {
                if(a==b && i==j) continue;
                if(norm(pa[i].first-pb[j].first)<1e-7*S) c.push_back({pa[i].second,pb[j].second});
            }
            if(!c.empty()) contact[{a,b}]=c;
        }
        if(spoor()) for(int a=0;a<n;++a) {
            std::cerr<<"buren "<<a<<":";
            for(int z=0;z<lap[a].n();++z) {
                auto it=buur.find({a,z});
                if(it==buur.end()) std::cerr<<" -"; else std::cerr<<" "<<it->second.first<<"/"<<it->second.second;
            }
            std::cerr<<"\n";
        }
    }

    // ------------------------------------------------------------ startpunten
    struct Start {int a,b;V2 ua,ub;};
    std::vector<Start> starts;

    static bool tritri(const V3 p[3],const V3 q[3],double bp[2][3],double bq[2][3]) {
        auto vlak=[](const V3 t[3],V3& n,double& d) {
            n=kruis(t[1]-t[0],t[2]-t[0]);
            double l=norm(n);
            if(!(l>0)) return false;
            n=(1/l)*n;
            d=dot(n,t[0]);
            return true;
        };
        V3 np,nq;
        double dp,dq;
        if(!vlak(p,np,dp) || !vlak(q,nq,dq)) return false;
        V3 D=kruis(np,nq);
        if(norm(D)<1e-9) return false;
        // segment van driehoek t op het vlak (n,d): twee punten met barycentrische coordinaten
        auto snede=[&](const V3 t[3],V3 n,double d,double b[2][3],double s[2]) {
            double h[3];
            for(int i=0;i<3;++i) h[i]=dot(n,t[i])-d;
            if((h[0]>0 && h[1]>0 && h[2]>0) || (h[0]<0 && h[1]<0 && h[2]<0)) return false;
            int k=0;
            for(int i=0;i<3 && k<2;++i) {
                int j=(i+1)%3;
                if((h[i]<=0 && h[j]>0) || (h[i]>0 && h[j]<=0)) {
                    double l=h[i]/(h[i]-h[j]);
                    for(int m=0;m<3;++m) b[k][m]=0;
                    b[k][i]=1-l;
                    b[k][j]=l;
                    V3 x=(1-l)*t[i]+l*t[j];
                    s[k]=dot(D,x);
                    ++k;
                }
            }
            return k==2;
        };
        double sp[2],sq[2],cp[2][3],cq[2][3];
        if(!snede(p,nq,dq,cp,sp) || !snede(q,np,dp,cq,sq)) return false;
        if(sp[0]>sp[1]) {std::swap(sp[0],sp[1]);for(int m=0;m<3;++m) std::swap(cp[0][m],cp[1][m]);}
        if(sq[0]>sq[1]) {std::swap(sq[0],sq[1]);for(int m=0;m<3;++m) std::swap(cq[0][m],cq[1][m]);}
        double lo=std::max(sp[0],sq[0]),hi=std::min(sp[1],sq[1]);
        if(!(lo<hi)) return false;
        // Midden van de overlap in beide driehoeken.
        double m=(lo+hi)/2;
        auto mid=[&](double s[2],double c[2][3],double* o) {
            double l=s[1]>s[0]?(m-s[0])/(s[1]-s[0]):.5;
            for(int i=0;i<3;++i) o[i]=(1-l)*c[0][i]+l*c[1][i];
        };
        mid(sp,cp,bp[0]);
        mid(sq,cq,bq[0]);
        return true;
    }

    void startpunten() {
        struct T {int l,t;V3 lo,hi;};
        std::vector<T> alle;
        for(int i=0;i<int(lap.size());++i) {
            auto& L=lap[i];
            for(int t=0;t<int(L.tri.size());++t) {
                V3 a=L.xyz[L.tri[t][0]],b=L.xyz[L.tri[t][1]],c=L.xyz[L.tri[t][2]];
                if(!(norm(kruis(b-a,c-a))>1e-14*S*S)) continue;
                T e{i,t,a,a};
                for(auto p:{b,c}) for(int k=0;k<3;++k) {e.lo[k]=std::min(e.lo[k],p[k]);e.hi[k]=std::max(e.hi[k],p[k]);}
                alle.push_back(e);
            }
        }
        double H=2*hcel;
        auto sleutel=[](long long x,long long y,long long z){return (x*73856093LL)^(y*19349663LL)^(z*83492791LL);};
        std::map<long long,std::vector<int>> rooster;  // geordend: de volgorde van de paren ligt vast op elk platform
        auto cel=[&](double v){return (long long)std::floor(v/H);};
        for(int i=0;i<int(alle.size());++i) {
            auto& e=alle[i];
            for(long long x=cel(e.lo[0]);x<=cel(e.hi[0]);++x)
            for(long long y=cel(e.lo[1]);y<=cel(e.hi[1]);++y)
            for(long long z=cel(e.lo[2]);z<=cel(e.hi[2]);++z) rooster[sleutel(x,y,z)].push_back(i);
        }
        long long getoetst=0;
        for(auto& [k,lijst]:rooster) {
            for(size_t x=0;x<lijst.size();++x) for(size_t y=x+1;y<lijst.size();++y) {
                auto& e=alle[lijst[x]];
                auto& f=alle[lijst[y]];
                bool los_=false;
                for(int m=0;m<3;++m) if(e.hi[m]<f.lo[m] || f.hi[m]<e.lo[m]) los_=true;
                if(los_) continue;
                // Alleen in de cel van het laagste punt van de overlap.
                V3 o;
                for(int m=0;m<3;++m) o[m]=std::max(e.lo[m],f.lo[m]);
                if(sleutel(cel(o[0]),cel(o[1]),cel(o[2]))!=k) continue;
                const T* p=&e;
                const T* q=&f;
                if(p->l>q->l) std::swap(p,q);
                auto& A=lap[p->l];
                auto& B=lap[q->l];
                if(p->l==q->l) {
                    auto c1=A.cel[p->t],c2=A.cel[q->t];
                    if(c1[0]>=0) {if(std::abs(c1[0]-c2[0])<=2 && std::abs(c1[1]-c2[1])<=2) continue;}
                    else if(lengte2(min2(A.midden[p->t],A.midden[q->t]))<3*A.grootte) continue;
                }
                auto it=contact.find({p->l,q->l});
                if(it!=contact.end()) {
                    bool weg=false;
                    for(auto [ma,mb]:it->second) {
                        if(((A.nabij[p->t]&ma) && (B.nabij[q->t]&mb)) ||
                           (p->l==q->l && (A.nabij[q->t]&ma) && (B.nabij[p->t]&mb))) {weg=true;break;}
                    }
                    if(weg) continue;
                }
                ++getoetst;
                V3 tp[3],tq[3];
                for(int m=0;m<3;++m) {tp[m]=A.xyz[A.tri[p->t][m]];tq[m]=B.xyz[B.tri[q->t][m]];}
                double bp[2][3],bq[2][3];
                if(!tritri(tp,tq,bp,bq)) continue;
                V2 ua{0,0},ub{0,0};
                for(int m=0;m<3;++m) {
                    ua=plus2(ua,maal2(bp[0][m],A.uv[A.tri[p->t][m]]));
                    ub=plus2(ub,maal2(bq[0][m],B.uv[B.tri[q->t][m]]));
                }
                starts.push_back({p->l,q->l,ua,ub});
            }
        }
        if(spoor()) std::cerr<<"begrenzing: "<<alle.size()<<" driehoeken, "<<getoetst<<" paren, "<<starts.size()<<" startpunten\n";
        // Kanonieke volgorde: de krommen hangen niet af van hoe het rooster de paren aanbood.
        std::stable_sort(starts.begin(),starts.end(),[](const Start& p,const Start& q) {
            return std::tie(p.a,p.b,p.ua[0],p.ua[1],p.ub[0],p.ub[1])<std::tie(q.a,q.b,q.ua[0],q.ua[1],q.ub[0],q.ub[1]);
        });
        schud();
    }
    // Toets op volgorde-onafhankelijkheid: WKERN_TRIMSCHUD=<zaad> schudt de kandidaatparen
    // (Fisher-Yates met een vaste lineaire congruentie). Het lichaam mag er niet van afhangen.
    void schud() {
        const char* z=std::getenv("WKERN_TRIMSCHUD");
        if(!z) return;
        unsigned long long r=std::strtoull(z,nullptr,10)*2862933555777941757ULL+3037000493ULL;
        for(size_t i=starts.size();i>1;--i) {
            r=r*6364136223846793005ULL+1442695040888963407ULL;
            std::swap(starts[i-1],starts[size_t((r>>33)%i)]);
        }
    }

    // ------------------------------------------------------------ krommen volgen
    void stelsel(const Lap& A,const Lap& B,const X4& x,V3& F,V3 J[4]) const {
        V3 pa,ua,va,pb,ub,vb;
        A.afg({x[0],x[1]},pa,ua,va);
        B.afg({x[2],x[3]},pb,ub,vb);
        F=pa-pb;
        J[0]=ua;J[1]=va;J[2]=-1*ub;J[3]=-1*vb;
    }
    // Raakvector in de parameters, eenheidssnelheid in de ruimte.
    bool raak(const Lap& A,const Lap& B,const X4& x,X4& t) const {
        V3 F,J[4];
        stelsel(A,B,x,F,J);
        for(int i=0;i<4;++i) {
            V3 c[3];
            int k=0;
            for(int j=0;j<4;++j) if(j!=i) c[k++]=J[j];
            t[i]=(i%2?-1:1)*det3(c[0],c[1],c[2]);
        }
        double v=norm(t[0]*J[0]+t[1]*J[1]);
        if(!(v>1e-12*norm(J[0])*norm(J[1])*(1+norm(J[2])*norm(J[3])))) return false;
        for(auto& c:t) c/=v;
        return true;
    }
    // Newton met drie vergelijkingen en een lineaire nevenvoorwaarde c.x = c0.
    // Levenberg-Marquardt voor hetzelfde stelsel: waar twee lappen bijna raken
    // of een lap ontaardt is de Jacobiaan slecht bepaald; de ruimtelijke fout
    // blijft dan toch klein.
    bool newton_lm(const Lap& A,const Lap& B,X4& x,const X4& c,double c0) const {
        auto rest=[&](const X4& y,std::array<double,4>& r,std::array<std::array<double,4>,4>* M) {
            V3 F,J[4];
            stelsel(A,B,y,F,J);
            double g=-c0;
            for(int j=0;j<4;++j) g+=c[j]*y[j];
            for(int i=0;i<3;++i) r[i]=F[i];
            r[3]=g*S;
            if(M) {
                for(int i=0;i<3;++i) for(int j=0;j<4;++j) (*M)[i][j]=J[j][i];
                for(int j=0;j<4;++j) (*M)[3][j]=c[j]*S;
            }
            return F;
        };
        std::array<double,4> r;
        std::array<std::array<double,4>,4> M;
        rest(x,r,&M);
        auto som=[](const std::array<double,4>& r){double q=0;for(double v:r) q+=v*v;return q;};
        double e=som(r),lambda=-1;
        for(int it=0;it<200;++it) {
            std::array<std::array<double,4>,4> N{};
            std::array<double,4> g{},d;
            for(int i=0;i<4;++i) for(int j=0;j<4;++j) {
                for(int k=0;k<4;++k) N[i][j]+=M[k][i]*M[k][j];
            }
            for(int i=0;i<4;++i) for(int k=0;k<4;++k) g[i]-=M[k][i]*r[k];
            if(lambda<0) {lambda=0;for(int i=0;i<4;++i) lambda=std::max(lambda,N[i][i]);lambda*=1e-8;}
            for(int i=0;i<4;++i) N[i][i]+=lambda;
            if(!los<4>(N,g,d)) {lambda*=10;continue;}
            X4 y=x;
            for(int j=0;j<4;++j) y[j]+=d[j];
            std::array<double,4> ry;
            rest(y,ry,nullptr);
            double ey=som(ry);
            if(ey<e) {
                x=y;e=ey;lambda*=.2;
                rest(x,r,&M);
                if(std::sqrt(e)<1e-12*S) break;
            } else {
                lambda*=10;
                if(lambda>1e30) break;
            }
        }
        std::array<double,4> rr;
        V3 F=rest(x,rr,nullptr);
        return norm(F)<1e-11*S && std::abs(rr[3])<1e-9*S;
    }
    bool newton(const Lap& A,const Lap& B,X4& x,const X4& c,double c0,int max=30) const {
        for(int it=0;it<max;++it) {
            V3 F,J[4];
            stelsel(A,B,x,F,J);
            std::array<std::array<double,4>,4> M;
            std::array<double,4> r,d;
            for(int i=0;i<3;++i) {
                for(int j=0;j<4;++j) M[i][j]=J[j][i];
                r[i]=-F[i];
            }
            double g=-c0;
            for(int j=0;j<4;++j) {M[3][j]=c[j];g+=c[j]*x[j];}
            r[3]=-g;
            if(!los<4>(M,r,d)) return false;
            double groot=0;
            for(double v:d) groot=std::max(groot,std::abs(v));
            double s=groot>.05?.05/groot:1;
            for(int j=0;j<4;++j) x[j]+=s*d[j];
            if(s==1 && groot<1e-14) {
                V3 G,K[4];
                stelsel(A,B,x,G,K);
                return norm(G)<1e-11*S;
            }
        }
        V3 G,K[4];
        stelsel(A,B,x,G,K);
        return norm(G)<1e-11*S;
    }
    // Kortste Newtonstap naar de snijkromme.
    bool naar(const Lap& A,const Lap& B,X4& x) const {
        for(int it=0;it<40;++it) {
            V3 F,J[4];
            stelsel(A,B,x,F,J);
            if(norm(F)<1e-13*S) return true;
            std::array<std::array<double,3>,3> M;
            for(int i=0;i<3;++i) for(int j=0;j<3;++j) {
                M[i][j]=0;
                for(int k=0;k<4;++k) M[i][j]+=J[k][i]*J[k][j];
            }
            std::array<double,3> r{-F[0],-F[1],-F[2]},y;
            if(!los<3>(M,r,y)) return false;
            X4 d;
            double groot=0;
            for(int k=0;k<4;++k) {d[k]=J[k][0]*y[0]+J[k][1]*y[1]+J[k][2]*y[2];groot=std::max(groot,std::abs(d[k]));}
            double s=groot>.05?.05/groot:1;
            for(int k=0;k<4;++k) x[k]+=s*d[k];
            if(s==1 && groot<1e-15) break;
        }
        V3 F,J[4];
        stelsel(A,B,x,F,J);
        return norm(F)<1e-11*S;
    }
    V3 punt(const Lap& A,const X4& x) const {return A.f({x[0],x[1]});}
    // Gauss-Newton: het punt van lap L dat het dichtst bij p ligt.
    V2 projecteer_lap(const Lap& L,V3 p,V2 u) const {
        for(int it=0;it<30;++it) {
            V3 x,fu,fv;
            L.afg(u,x,fu,fv);
            V3 r=p-x;
            double a=dot(fu,fu),b=dot(fu,fv),c=dot(fv,fv),d=a*c-b*b;
            if(!(d>0)) break;
            double e=dot(fu,r),f=dot(fv,r);
            V2 du{(c*e-b*f)/d,(a*f-b*e)/d};
            u=plus2(u,du);
            if(lengte2(du)<1e-15) break;
        }
        return u;
    }
    // Een eindpunt vlak bij een hoek van een domein ligt in die hoek.
    void hoekpunt(int a,int b,X4& z) const {
        for(int deel=0;deel<2;++deel) {
            const Lap& L=lap[deel?b:a];
            const Lap& O=lap[deel?a:b];
            V2 u{z[2*deel],z[2*deel+1]};
            for(int h=0;h<L.n();++h) {
                // Een hoek die beide lappen delen is zeker een punt van de kromme. Loopt ze
                // er rakend naartoe, dan is het eind maar tot op de wortel van de rekenfout
                // bepaald en hangt het af van waar het volgen begon: de vangstraal is daar
                // ruim (ver onder de cel van het net, die twee takken niet scheidt).
                const double du=lengte2(min2(u,L.dom[h]));
                if(du>1e-6) {
                    if(du>1e-3) continue;
                    bool gedeeld=false;
                    V2 w{z[2*(1-deel)],z[2*(1-deel)+1]};
                    for(int g=0;g<O.n();++g) if(lengte2(min2(w,O.dom[g]))<1e-3 && norm(O.hoek3[g]-L.hoek3[h])<1e-10*S &&
                                                !(a==b && g==h)) gedeeld=true;
                    if(!gedeeld || !(norm(L.f(u)-L.hoek3[h])<1e-5*S)) continue;
                }
                V3 p=L.hoek3[h];
                V2 o{z[2*(1-deel)],z[2*(1-deel)+1]};
                V2 q=o;
                bool vast=false;
                for(int g=0;g<O.n();++g) if(lengte2(min2(o,O.dom[g]))<(du>1e-6?1e-3:1e-6) && norm(O.hoek3[g]-p)<1e-10*S) {q=O.dom[g];vast=true;}
                if(!vast) q=projecteer_lap(O,p,o);
                if(!(norm(O.f(q)-p)<1e-10*S)) continue;
                z[2*deel]=L.dom[h][0];z[2*deel+1]=L.dom[h][1];
                z[2*(1-deel)]=q[0];z[2*(1-deel)+1]=q[1];
                return;
            }
        }
    }
    bool binnen(int a,int b,const X4& x) const {
        return lap[a].bevat({x[0],x[1]}) && lap[b].bevat({x[2],x[3]});
    }

    // De kromme loopt naar zijde z van een lap die tot een punt is samengevallen:
    // ze eindigt in dat punt. De plaats langs die zijde volgt uit twee punten op
    // evenwijdige lijnen vlak ervoor (Richardson); x ligt binnen, z is de schatting.
    bool pooleind(int a,int b,const X4& x,const X4& z,int deel,int zz,std::vector<X4>& uit,Snij::Eind& eind) const {
        const Lap& A=lap[a];
        const Lap& B=lap[b];
        const Lap& L=deel?B:A;
        const Lap& O=deel?A:B;
        V3 P=L.hoek3[zz];
        V2 s0=L.dom[zz],s1=L.dom[(zz+1)%L.n()],d=min2(s1,s0);
        X4 c{0,0,0,0};
        c[2*deel]=-d[1];c[2*deel+1]=d[0];
        double c00=-d[1]*s0[0]+d[0]*s0[1];
        // Punten op lijnen die halverwege steeds dichter bij de pool liggen: bij
        // de pool is de plaats langs de zijde slecht bepaald, de dichte rij houdt
        // de gids nauwkeurig genoeg voor Newton.
        double sp[2];
        int n=0;
        X4 q=x;
        std::vector<X4> rij;
        const double bx=L.binnen(zz,{x[2*deel],x[2*deel+1]});
        double e0=std::min(1e-3,.5*bx);
        // Ligt x ver van de pool, dan eerst halverende stappen vanuit x met een
        // voorspeller: zo blijft de rij op dezelfde tak (bij de pool lopen twee
        // takken samen; een sprong van x naar e0 kan op de andere landen).
        std::vector<X4> voor;
        std::vector<std::pair<double,X4>> hist{{bx,x}};
        // Voorspeller: de raaklijn in x, daarna lineair door de laatste twee punten.
        X4 tx;
        double vx=0;
        if(raak(A,B,x,tx)) vx=kr2(d,{tx[2*deel],tx[2*deel+1]})/lengte2(d);
        auto voorspel=[&](double eps) {
            X4 p=hist.back().second;
            if(hist.size()>=2) {
                const auto& [ea,xa]=hist[hist.size()-2];
                const auto& [eb,xb]=hist.back();
                for(int m=0;m<4;++m) p[m]=xb[m]+(xb[m]-xa[m])*(eps-eb)/(eb-ea);
            } else if(std::abs(vx)>1e-12) for(int m=0;m<4;++m) p[m]+=tx[m]*(eps-bx)/vx;
            return p;
        };
        // Een stap telt alleen als Newton dicht bij de voorspelling blijft (binnen een
        // kwart van de stap); anders een kortere stap, tot driemaal.
        auto stap=[&](double eps,X4& p) {
            for(int poging=0;poging<4;++poging) {
                p=voorspel(eps);
                const X4 p0=p,&q=hist.back().second;
                bool ok=newton(A,B,p,c,c00+eps*lengte2(d));
                if(!ok) {p=p0;ok=newton_lm(A,B,p,c,c00+eps*lengte2(d));}
                double af=0,st=0;
                for(int m=0;m<4;++m) {af+=(p[m]-p0[m])*(p[m]-p0[m]);st+=(p0[m]-q[m])*(p0[m]-q[m]);}
                if(ok && af<=.0625*st && O.bevat({p[2*(1-deel)],p[2*(1-deel)+1]},1e-7)) return eps;
                eps=.5*(eps+hist.back().first);
            }
            return -1.;
        };
        for(double doel=.5*bx;doel>1.5*e0;) {
            X4 p;
            double eps=stap(doel,p);
            // Lukt een stap niet, dan stopt de rij hier: de punten tot nu liggen op de tak.
            if(!(eps>0)) break;
            voor.push_back(p);
            hist.push_back({eps,p});
            if(eps==doel) doel*=.5;
        }
        q=hist.back().second;
        for(int i=0;i<16 && e0>0 && voor.size()+rij.size()<3;++i) {
            double eps=e0*std::ldexp(1.,-i);
            X4 p;
            if(!voor.empty() || !rij.empty() || std::abs(vx)>1e-12) {
                // met voorspeller en toets op de tak, zoals de rij hierboven
                double e=stap(eps,p);
                if(!(e>0)) break;
                eps=e;
            } else {
                p=voorspel(eps);
                if(!newton(A,B,p,c,c00+eps*lengte2(d))) break;
            }
            if(!rij.empty()) {
                // Zijn beide lappen bij de pool ontaard (een hoek van de ene op de
                // pool van de andere), dan is het stelsel daar slecht bepaald:
                // stop bij een sprong.
                double dd=0;
                for(int m=0;m<4;++m) dd+=(p[m]-q[m])*(p[m]-q[m]);
                if(!(std::sqrt(dd)<8*eps*std::max(1.,lengte2(d)))) break;
            }
            q=p;
            rij.push_back(q);
            hist.push_back({eps,q});
            V2 u{q[2*deel],q[2*deel+1]};
            sp[0]=sp[1];
            sp[1]=in2(min2(u,s0),d)/in2(d,d);
            ++n;
        }
        bool goed=n>=2;
        double sl;
        // Met drie punten: de plaats langs de zijde is glad in de afstand tot de pool.
        // Houd alleen de drie verste punten van de rij (dichter bij de pool bepaalt
        // Newton haar slecht: de lappen raken er bijna) en extrapoleer kwadratisch;
        // tussen hen en de pool volgt de kromme uit Lagrange in de afstand
        // (eind.veelterm), want bij de pool lopen takken samen en Newton vanuit een
        // gids kan er naar een andere springen.
        const bool veelterm=voor.size()+rij.size()>=3;
        if(veelterm) {
            std::vector<double> e3;
            std::vector<double> s3;
            rij.insert(rij.begin(),voor.begin(),voor.end());
            rij.resize(3);
            for(int i=0;i<3;++i) {
                e3.push_back(hist[size_t(i)+1].first);
                V2 u{rij[size_t(i)][2*deel],rij[size_t(i)][2*deel+1]};
                s3.push_back(in2(min2(u,s0),d)/in2(d,d));
            }
            sl=lagrange0(e3,s3);
        }
        else if(goed) sl=2*sp[1]-sp[0];
        else sl=in2(min2({z[2*deel],z[2*deel+1]},s0),d)/in2(d,d);
        sl=std::clamp(sl,0.,1.);
        V2 uo=projecteer_lap(O,P,{z[2*(1-deel)],z[2*(1-deel)+1]});
        if(!(norm(O.f(uo)-P)<1e-9*S) || !O.bevat(uo,1e-7)) return false;
        V2 ul=L.zijde(zz,sl);
        X4 zf;
        zf[2*deel]=ul[0];zf[2*deel+1]=ul[1];
        zf[2*(1-deel)]=uo[0];zf[2*(1-deel)+1]=uo[1];
        hoekpunt(a,b,zf);
        uit.insert(uit.end(),rij.begin(),rij.end());
        uit.push_back(zf);
        eind={deel?b:a,zz,sl};
        if(veelterm) {eind.raak=3;eind.veelterm=true;}
        return true;
    }

    // Normaal du x dv met een vaste zin: de normaal naar buiten van de lap als die er is,
    // anders de normaal in een vast punt.
    double zin(const Lap& L,V2 p,V3 ref) const {
        V3 y,fu,fv;
        L.afg(p,y,fu,fv);
        return dot(kruis(fu,fv),L.k->buiten?L.k->buiten(p[0],p[1]):ref);
    }
    // Als zin, met afgeleiden van vierde orde (stap 1e-4): J wordt nul in een vouw en moet
    // daar tot ver onder de ruis van afg (1e-8) bepaald zijn.
    double zin4(const Lap& L,V2 p,V3 ref) const {
        constexpr double h=1e-4;
        auto d=[&](V2 e) {
            const V3 a=L.f(plus2(p,e)),b=L.f(min2(p,e)),c=L.f(plus2(p,maal2(2,e))),f=L.f(min2(p,maal2(2,e)));
            return (1/(12*h))*(8*(a-b)-(c-f));
        };
        const V3 fu=d({h,0}),fv=d({0,h});
        return dot(kruis(fu,fv),L.k->buiten?L.k->buiten(p[0],p[1]):ref);
    }
    // Een kromme loopt naar zijde z van lap L1 (deel van het paar a, b), die L1 deelt met
    // zijde z2 van lap l2 en waarlangs beide lappen raken, en eindigt daar in het eind van een
    // keerribbe van een van beide: de vouw (J = (du x dv).n = 0) treft de zijde. Het stelsel is
    // dan al op ruime afstand van de zijde slecht geconditioneerd (de lappen raken, en de
    // gespiegelde tak aan de andere kant van de vouw ligt dichtbij). Daarom:
    // - een rij punten op lijnen evenwijdig aan de zijde, vanaf x halverend, met een voorspeller,
    //   en alleen zolang Newton dicht bij de voorspelling blijft en de normaal van beide lappen
    //   haar zin houdt (zelfde tak);
    // - het eind exact uit F = 0 en J = 0 samen op de zijde: in (s1, s2), de plaatsen langs beide
    //   zijden, J(s) = 0 voor de lap die vouwt en de component van L1(s1) - L2(s2) langs de zijde
    //   (de zijden vallen in de ruimte samen). Newton, daarna de Krawczyk-toets (zeker.h) voor
    //   bestaan en uniciteit in een doos rond het nulpunt.
    // Geeft de drie verste punten van de rij (verste eerst) en s1, s2.
    bool vouweind(int a,int b,const X4& x,int deel,int z,int l2,int z2,std::vector<X4>& rij3,double& s1,double& s2) {
        const Lap& A=lap[a];
        const Lap& B=lap[b];
        const Lap& L1=deel?B:A;
        const Lap& L2=lap[l2];
        V2 a0=L1.dom[z],dz=min2(L1.dom[(z+1)%L1.n()],a0);
        const double ld=lengte2(dz);
        X4 c{0,0,0,0};
        c[2*deel]=-dz[1];c[2*deel+1]=dz[0];
        const double c00=-dz[1]*a0[0]+dz[0]*a0[1];
        const double b0=L1.binnen(z,{x[2*deel],x[2*deel+1]});
        if(!(b0>0)) return false;
        // zin van de normaal van beide lappen in x
        V3 ref[2];
        double zin0[2];
        for(int d=0;d<2;++d) {
            const Lap& M=d?B:A;
            V3 y,fu,fv;
            M.afg({x[2*d],x[2*d+1]},y,fu,fv);
            ref[d]=kruis(fu,fv);
            zin0[d]=zin(M,{x[2*d],x[2*d+1]},ref[d]);
            if(!(zin0[d]!=0)) return false;
        }
        X4 tx;
        double vx=0;
        if(raak(A,B,x,tx)) vx=kr2(dz,{tx[2*deel],tx[2*deel+1]})/ld;
        std::vector<std::pair<double,X4>> hist{{b0,x}};
        auto voorspel=[&](double eps) {
            X4 p=hist.back().second;
            if(hist.size()>=2) {
                const auto& [ea,xa]=hist[hist.size()-2];
                const auto& [eb,xb]=hist.back();
                for(int m=0;m<4;++m) p[m]=xb[m]+(xb[m]-xa[m])*(eps-eb)/(eb-ea);
            } else if(std::abs(vx)>1e-12) for(int m=0;m<4;++m) p[m]+=tx[m]*(eps-b0)/vx;
            return p;
        };
        auto stap=[&](double eps,X4& p) {
            for(int poging=0;poging<4;++poging) {
                p=voorspel(eps);
                const X4 p0=p,&q=hist.back().second;
                bool ok=newton(A,B,p,c,c00+eps*ld);
                if(!ok) {p=p0;ok=newton_lm(A,B,p,c,c00+eps*ld);}
                double af=0,st=0;
                for(int m=0;m<4;++m) {af+=(p[m]-p0[m])*(p[m]-p0[m]);st+=(p0[m]-q[m])*(p0[m]-q[m]);}
                bool tak=ok && af<=.0625*st && A.bevat({p[0],p[1]},1e-9) && B.bevat({p[2],p[3]},1e-9);
                for(int d=0;d<2 && tak;++d) if(!(zin(d?B:A,{p[2*d],p[2*d+1]},ref[d])*zin0[d]>0)) tak=false;
                if(tak) return eps;
                eps=.5*(eps+hist.back().first);
            }
            return -1.;
        };
        for(double doel=.5*b0;hist.size()<4;doel*=.5) {
            X4 p;
            const double eps=stap(doel,p);
            if(!(eps>0)) return false;
            hist.push_back({eps,p});
            doel=eps;
        }
        // drie verste punten van de rij (zonder x), plaats langs beide zijden
        std::vector<double> e3,p1,p2;
        V2 a2=L2.dom[z2],d2=min2(L2.dom[(z2+1)%L2.n()],a2);
        const int o=1-deel;
        for(size_t i=1;i<=3;++i) {
            const X4& p=hist[i].second;
            e3.push_back(hist[i].first);
            p1.push_back(in2(min2({p[2*deel],p[2*deel+1]},a0),dz)/in2(dz,dz));
            p2.push_back(in2(min2({p[2*o],p[2*o+1]},a2),d2)/in2(d2,d2));
        }
        const double sv=std::clamp(lagrange0(e3,p1),0.,1.),tv=std::clamp(lagrange0(e3,p2),0.,1.);
        // welke lap vouwt: tekenwissel van J langs de zijde in een venster rond de schatting
        const double w1=std::min(.25,2*e3[0]/ld);
        double w2=std::abs(p2[0]-tv);
        for(double q:p2) w2=std::max(w2,2*std::abs(q-tv));
        w2=std::min(.25,std::max(w2,w1));
        auto Jz=[&](const Lap& L,int zz,double s,V3 r){return zin4(L,L.zijde(zz,s),r);};
        auto wissel=[&](const Lap& L,int zz,double m,double w,double& r,V3& n0) {
            double lo=std::max(0.,m-w),hi=std::min(1.,m+w);
            V3 y,fu,fv;
            L.afg(L.zijde(zz,lo),y,fu,fv);
            n0=kruis(fu,fv);
            if(!(Jz(L,zz,lo,n0)*Jz(L,zz,hi,n0)<0)) return false;
            for(int i=0;i<60;++i) {
                const double mm=.5*(lo+hi);
                if(Jz(L,zz,mm,n0)*Jz(L,zz,lo,n0)>0) lo=mm; else hi=mm;
            }
            r=.5*(lo+hi);
            return true;
        };
        double r1=0,r2=0;
        V3 n1,n2;
        const bool v1=wissel(L1,z,sv,w1,r1,n1),v2=wissel(L2,z2,tv,w2,r2,n2);
        if(v1==v2) return false;
        // F = 0 en J = 0 op de zijde
        const Lap& LV=v1?L1:L2;
        const int zv=v1?z:z2;
        const V3 nv=v1?n1:n2;
        double jschaal;
        {
            V3 y,fu,fv;
            LV.afg(LV.zijde(zv,v1?r1:r2),y,fu,fv);
            jschaal=norm(fu)*norm(fv);
            if(!(jschaal>0)) return false;
        }
        auto g=[&](const zeker::Vec<2>& y) {
            // y[0] langs de zijde van L1, y[1] langs die van L2
            const V3 q1=L1.f(L1.zijde(z,y[0])),q2=L2.f(L2.zijde(z2,y[1]));
            const double hz=1e-6;
            const V3 t2=L2.f(L2.zijde(z2,y[1]+hz))-L2.f(L2.zijde(z2,y[1]-hz));
            const double jv=Jz(LV,zv,v1?y[0]:y[1],nv)/jschaal;
            return zeker::Vec<2>{jv,dot(q1-q2,t2)/norm(t2)};
        };
        zeker::Vec<2> y{v1?r1:projecteer(L1,z,L2.f(L2.zijde(z2,r2))).first,v1?projecteer(L2,z2,L1.f(L1.zijde(z,r1))).first:r2};
        if(!zeker::newton<2>(g,y,1e-5,.01,1e-10)) return false;
        if(!(y[0]>=0 && y[0]<=1 && y[1]>=0 && y[1]<=1)) return false;
        if(!(norm(L1.f(L1.zijde(z,y[0]))-L2.f(L2.zijde(z2,y[1])))<1e-9*S)) return false;
        if(!zeker::krawczyk<2>(g,y,1e-6,1e-5,1e-8)) return false;
        s1=y[0];s2=y[1];
        rij3.clear();
        for(size_t i=1;i<=3;++i) rij3.push_back(hist[i].second);
        return true;
    }

    // Volg vanaf x in richting r tot een rand of tot het startpunt.
    // Geeft punten (zonder x) en een eind.
    bool volg(int a,int b,X4 x,double richting,std::vector<X4>& uit,Snij::Eind& eind,V3 begin,bool& dicht) {
        const Lap& A=lap[a];
        const Lap& B=lap[b];
        // Stappen in de booglengte van de parameters (vier coordinaten): bij een
        // knijppunt van een geveegde ribbe staat de ruimtelijke snelheid stil,
        // de parameters lopen er regelmatig door.
        auto eenheid=[](X4& t) {
            double n=std::sqrt(t[0]*t[0]+t[1]*t[1]+t[2]*t[2]+t[3]*t[3]);
            for(auto& c:t) c/=n;
            return n;
        };
        X4 t;
        if(!raak(A,B,x,t)) weiger("begrenzing: raakcontact tussen twee lappen");
        for(auto& c:t) c*=richting;
        double rek=eenheid(t);   // parameters per lengte in de ruimte
        double h=std::min(.05,.5*hcel*rek),lengte=0;
        V3 vorig3;
        {V3 pa=punt(A,x);vorig3=pa;}
        for(int stap=0;stap<200000;++stap) {
            X4 p;
            for(int k=0;k<4;++k) p[k]=x[k]+h*t[k];
            double c0=0;
            for(int k=0;k<4;++k) c0+=t[k]*p[k];
            X4 y=p;
            bool ok=newton(A,B,y,t,c0,12);
            X4 ty;
            double rek_y=0;
            if(ok) ok=raak(A,B,y,ty);
            V3 py;
            double d=0;
            if(ok) {
                rek_y=eenheid(ty);
                double tt=0,dp=0;
                for(int k=0;k<4;++k) {tt+=ty[k]*t[k];dp+=(y[k]-x[k])*(y[k]-x[k]);}
                if(tt<0) {for(auto& c:ty) c=-c;tt=-tt;}
                dp=std::sqrt(dp);
                py=punt(A,y);
                d=norm(py-vorig3);
                if(!(tt>.995) || !(dp<2*h) || !(dp>.2*h) || !(d<hcel)) ok=false;
            }
            if(ok && a!=b && binnen(a,b,y)) {
                // Het exacte middelpunt moet bij de koorde liggen en binnen beide
                // domeinen: anders mist de stap een korte uitstap over een rand.
                // (Niet bij een zelfdoorsnijding: daar trekt de diagonaal Newton aan.)
                X4 m,r;
                double cm=0,dp=0;
                for(int k=0;k<4;++k) {m[k]=(x[k]+y[k])/2;r[k]=y[k]-x[k];cm+=r[k]*m[k];dp+=r[k]*r[k];}
                X4 me=m;
                bool okm=newton(A,B,me,r,cm,12);
                double dev=0;
                for(int k=0;k<4;++k) dev+=(me[k]-m[k])*(me[k]-m[k]);
                if(!okm || dev>.01*dp || !binnen(a,b,me)) ok=false;
            }
            if(!ok) {
                h*=.5;
                if(h<1e-11) {
                    // Een zelfdoorsnijding waarvan de twee voetpunten samenkomen:
                    // het stelsel ontaardt bij de diagonaal (de punt van een
                    // zwaluwstaart). Voorbij de punt is de kromme haar spiegelbeeld.
                    if(a==b && lengte2(V2{x[0]-x[2],x[1]-x[3]})<.05) {
                        eind=Snij::Eind{};
                        eind.spits=true;
                        return true;
                    }
                    // Een kromme die naar een gedeelde hoek van beide lappen loopt,
                    // waar ze elkaar raken of ontaarden, eindigt in die hoek.
                    for(int za=0;za<A.n();++za) for(int zb=0;zb<B.n();++zb) {
                        if(norm(A.hoek3[za]-B.hoek3[zb])>1e-9*S) continue;
                        if(a==b && za==zb) continue;
                        if(lengte2(min2(A.dom[za],{x[0],x[1]}))>.05 || lengte2(min2(B.dom[zb],{x[2],x[3]}))>.05) continue;
                        uit.push_back({A.dom[za][0],A.dom[za][1],B.dom[zb][0],B.dom[zb][1]});
                        eind={a,za,0.};
                        return true;
                    }
                    // Of naar een zijde van een lap die tot een punt is samengevallen.
                    for(int deel=0;deel<2;++deel) {
                        const Lap& L=deel?B:A;
                        V2 u{x[2*deel],x[2*deel+1]};
                        for(int z=0;z<L.n();++z) {
                            if(!L.pool[z] || L.binnen(z,u)>.05) continue;
                            if(norm(punt(A,x)-L.hoek3[z])>2*hcel) continue;
                            if(pooleind(a,b,x,x,deel,z,uit,eind)) return true;
                        }
                    }
                    if(spoor()) std::cerr<<"volgen lappen "<<a<<" "<<A.k->naam<<", "<<b<<" "<<B.k->naam
                                         <<" x="<<x[0]<<","<<x[1]<<","<<x[2]<<","<<x[3]<<" t="<<t[0]<<","<<t[1]<<","<<t[2]<<","<<t[3]<<"\n";
                    weiger("begrenzing: snijkromme niet te volgen");
                }
                continue;
            }
            if(binnen(a,b,y) && a!=b) {
                // Een kromme die midden in haar loop door de pool van een lap gaat:
                // in die lap raakt ze de samengevallen zijde en keert terug, met een
                // sprong langs de zijde. Ze eindigt hier in de pool; de tak erna
                // volgt vanuit een eigen startpunt en eindigt in dezelfde pool.
                bool pool_eind=false;
                for(int deel=0;deel<2 && !pool_eind;++deel) {
                    const Lap& L=deel?B:A;
                    V2 u{y[2*deel],y[2*deel+1]};
                    for(int z=0;z<L.n();++z) {
                        if(!L.pool[z] || !(L.binnen(z,u)<1e-3)) continue;
                        if(norm(py-L.hoek3[z])>hcel) continue;
                        if(pooleind(a,b,x,y,deel,z,uit,eind)) {pool_eind=true;break;}
                    }
                }
                if(pool_eind) return true;
            }
            if(!binnen(a,b,y)) {
                // Probeer de zijden in de volgorde waarin het stuk x->y ze kruist.
                struct Kand {double l;int deel,z;};
                std::vector<Kand> kand;
                for(int deel=0;deel<2;++deel) {
                    const Lap& L=deel?B:A;
                    V2 u0{x[2*deel],x[2*deel+1]},u1{y[2*deel],y[2*deel+1]};
                    for(int z=0;z<L.n();++z) {
                        double d0=L.binnen(z,u0),d1=L.binnen(z,u1);
                        if(d1<0 && d0>=d1) kand.push_back({d0<=0?0:d0/(d0-d1),deel,z});
                    }
                }
                std::stable_sort(kand.begin(),kand.end(),[](auto& p,auto& q){return p.l<q.l;});
                // Een kromme die naar een zijde loopt die beide lappen delen en
                // waarlangs ze raken (een omhullende en haar eindstand): de kromme
                // eindigt op die zijde, het stelsel is daar ontaard.
                // Met alleen_vouw geldt de uitgang alleen als het eind een vouw op de
                // zijde is; dan gaat ze voor op een gewone uitgang door die zijde (Newton
                // op de zijde zelf ligt daar overal op de kromme en kiest willekeurig).
                auto raakroute=[&](bool alleen_vouw)->bool {
                    for(auto& kd:kand) {
                        int l1=kd.deel?b:a,l2=kd.deel?a:b;
                        auto it=buur.find({l1,kd.z});
                        if(it==buur.end() || it->second.first!=l2) continue;
                        const Lap& L1=lap[l1];
                        const Lap& L2=lap[l2];
                        int z2=it->second.second;
                        X4 z;
                        for(int k=0;k<4;++k) z[k]=x[k]+kd.l*(y[k]-x[k]);
                        V3 p=punt(A,z);
                        auto [s1,d1]=projecteer(L1,kd.z,p);
                        V3 q=L1.f(L1.zijde(kd.z,s1));
                        auto [s2,d2]=projecteer(L2,z2,q);
                        if(!(d1<hcel) || !(d2<1e-8*S)) continue;
                        int raakstukken=0;
                        bool veelterm=false;
                        // Vouwt een lap met een keerribbe op de zijde, dan is het stelsel al ver
                        // van de zijde slecht geconditioneerd (de lappen raken er en de normaal van
                        // de vouwende lap verdwijnt): eerst de rij vanaf x (vouweind), zodat de
                        // veelterm het hele slecht bepaalde stuk dekt.
                        if(L1.k->keerribbe || L2.k->keerribbe) {
                            std::vector<X4> r3;
                            double t1=0,t2=0;
                            if(vouweind(a,b,x,kd.deel,kd.z,l2,z2,r3,t1,t2)) {
                                s1=t1;s2=t2;
                                uit.insert(uit.end(),r3.begin(),r3.end());
                                raakstukken=3;
                                veelterm=true;
                            }
                        }
                        // Nauwkeurig: punten op evenwijdige lijnen steeds dichter bij de
                        // zijde; de plaats langs de zijde is glad in de afstand (Richardson).
                        {
                            const Lap& L=L1;
                            V2 a0=L.dom[kd.z],dz=min2(L.dom[(kd.z+1)%L.n()],a0);
                            X4 c{0,0,0,0};
                            c[2*kd.deel]=-dz[1];c[2*kd.deel+1]=dz[0];
                            double c00=-dz[1]*a0[0]+dz[0]*a0[1];
                            double e0=std::min(1e-3,.5*L.binnen(kd.z,{x[2*kd.deel],x[2*kd.deel+1]}));
                            std::vector<X4> rij;
                            std::vector<double> sp,ep;
                            X4 q=x;
                            // Niet te dicht: bij een vouw op de zijde is het stelsel daar slecht
                            // geconditioneerd; extrapoleer met een derdegraadsveelterm.
                            for(int i=0;i<6 && e0>0 && !veelterm;++i) {
                                double eps=e0*std::ldexp(1.,-i);
                                X4 pq=q;
                                if(!newton(A,B,pq,c,c00+eps*lengte2(dz))) break;
                                if(!rij.empty()) {
                                    double dd=0;
                                    for(int m=0;m<4;++m) dd+=(pq[m]-q[m])*(pq[m]-q[m]);
                                    if(!(std::sqrt(dd)<8*eps)) break;
                                }
                                q=pq;
                                rij.push_back(q);
                                sp.push_back(in2(min2({q[2*kd.deel],q[2*kd.deel+1]},a0),dz)/in2(dz,dz));
                                ep.push_back(eps);
                            }
                            // Een vouw op de zijde: daar eindigt de tak (de normaal van een lap
                            // keert er om, de andere lap blijft regelmatig). Bepaal het eind exact
                            // als nulpunt van die normaal langs de zijde; houd alleen de drie
                            // verste punten van de rij (dichter bij de zijde is het stelsel slecht
                            // geconditioneerd en springt Newton naar de zijde zelf).
                            if(rij.size()>=3) {
                                std::vector<double> e3(ep.begin(),ep.begin()+3),s3(sp.begin(),sp.begin()+3);
                                double sv=std::clamp(lagrange0(e3,s3),0.,1.);
                                double w=std::min(.25,2*e0/lengte2(dz));
                                double sa=std::max(0.,sv-w),sb=std::min(1.,sv+w);
                                auto normaal=[](const Lap& L,int z,double t){V3 y,fu,fv;L.afg(L.zijde(z,t),y,fu,fv);return kruis(fu,fv);};
                                auto vouw=[&](const Lap& L,int z,double a,double b,double& r) {
                                    V3 n0=normaal(L,z,a);
                                    if(!(dot(n0,normaal(L,z,b))<0)) return false;
                                    for(int i=0;i<60;++i) {
                                        double m=.5*(a+b);
                                        if(dot(n0,normaal(L,z,m))>0) a=m; else b=m;
                                    }
                                    r=.5*(a+b);
                                    return true;
                                };
                                double r1=0,r2=0;
                                double ta=projecteer(L2,z2,L1.f(L1.zijde(kd.z,sa))).first,tb=projecteer(L2,z2,L1.f(L1.zijde(kd.z,sb))).first;
                                bool v1=vouw(L1,kd.z,sa,sb,r1),v2=vouw(L2,z2,std::min(ta,tb),std::max(ta,tb),r2);
                                if(v1!=v2) {
                                    if(v1) {s1=r1;s2=projecteer(L2,z2,L1.f(L1.zijde(kd.z,s1))).first;}
                                    else {s2=r2;s1=projecteer(L1,kd.z,L2.f(L2.zijde(z2,s2))).first;}
                                    uit.insert(uit.end(),rij.begin(),rij.begin()+3);
                                    raakstukken=3;
                                    veelterm=true;
                                    rij.clear();
                                }
                            }
                            // Haalt de rij geen drie punten (het stelsel is al voor 1e-3 van de zijde
                            // slecht geconditioneerd), dan een rij vanaf x en het eind exact uit
                            // F = 0 en J = 0 op de zijde.
                            if(!veelterm && rij.size()<3) {
                                std::vector<X4> r3;
                                double t1=0,t2=0;
                                if(vouweind(a,b,x,kd.deel,kd.z,l2,z2,r3,t1,t2)) {
                                    s1=t1;s2=t2;
                                    uit.insert(uit.end(),r3.begin(),r3.end());
                                    raakstukken=3;
                                    veelterm=true;
                                    rij.clear();
                                }
                            }
                            if(alleen_vouw && !veelterm) continue;
                            if(rij.size()>=4) {
                                const size_t n=rij.size();
                                double se=0;
                                for(size_t k=n-4;k<n;++k) {
                                    double g=1;
                                    for(size_t j=n-4;j<n;++j) if(j!=k) g*=(0-ep[j])/(ep[k]-ep[j]);
                                    se+=g*sp[k];
                                }
                                se=std::clamp(se,0.,1.);
                                V3 qe=L1.f(L1.zijde(kd.z,se));
                                auto [t2,e2]=projecteer(L2,z2,qe);
                                if(e2<1e-9*S) {s1=se;s2=t2;uit.insert(uit.end(),rij.begin(),rij.end());raakstukken=int(rij.size());}
                            }
                        }
                        V2 u1=L1.zijde(kd.z,s1),u2=L2.zijde(z2,s2);
                        if(kd.deel) uit.push_back({u2[0],u2[1],u1[0],u1[1]});
                        else uit.push_back({u1[0],u1[1],u2[0],u2[1]});
                        eind={l1,kd.z,s1,raakstukken};
                        eind.veelterm=veelterm;
                        return true;
                    }
                    return false;
                };
                if(raakroute(true)) return true;
                for(auto& kd:kand) {
                    const Lap& L=kd.deel?B:A;
                    if(L.pool[kd.z]) {
                        X4 z;
                        for(int k=0;k<4;++k) z[k]=x[k]+kd.l*(y[k]-x[k]);
                        if(pooleind(a,b,x,z,kd.deel,kd.z,uit,eind)) return true;
                        if(spoor()) std::cerr<<"pool: lappen "<<a<<" "<<A.k->naam<<", "<<b<<" "<<B.k->naam<<" zijde "<<kd.z<<" van "<<(kd.deel?b:a)
                                             <<" x="<<x[0]<<","<<x[1]<<","<<x[2]<<","<<x[3]<<"\n";
                        weiger("begrenzing: snijkromme door een pool");
                    }
                    X4 z;
                    for(int k=0;k<4;++k) z[k]=x[k]+kd.l*(y[k]-x[k]);
                    V2 s0=L.dom[kd.z],s1=L.dom[(kd.z+1)%L.n()];
                    V2 d=min2(s1,s0);
                    X4 c{0,0,0,0};
                    c[2*kd.deel]=-d[1];c[2*kd.deel+1]=d[0];
                    double cc=-d[1]*s0[0]+d[0]*s0[1];
                    if(!newton(A,B,z,c,cc)) continue;
                    V2 u{z[2*kd.deel],z[2*kd.deel+1]};
                    double s=in2(min2(u,s0),d)/in2(d,d);
                    // Ook een uitgang door een hoek die beide lappen delen.
                    if(s<-1e-7 || s>1+1e-7) continue;
                    if(!L.bevat(u,1e-7)) continue;
                    const Lap& O=kd.deel?A:B;
                    if(!O.bevat({z[2*(1-kd.deel)],z[2*(1-kd.deel)+1]},1e-7)) continue;
                    hoekpunt(a,b,z);
                    u={z[2*kd.deel],z[2*kd.deel+1]};
                    s=in2(min2(u,s0),d)/in2(d,d);
                    uit.push_back(z);
                    eind={kd.deel?b:a,kd.z,std::clamp(s,0.,1.)};
                    return true;
                }
                if(raakroute(false)) return true;
                // Een uitgang door een hoek die beide lappen delen.
                for(int za=0;za<A.n();++za) for(int zb=0;zb<B.n();++zb) {
                    if(norm(A.hoek3[za]-B.hoek3[zb])>1e-9*S) continue;
                    if(a==b && za==zb) continue;
                    if(lengte2(min2(A.dom[za],{y[0],y[1]}))>.05 || lengte2(min2(B.dom[zb],{y[2],y[3]}))>.05) continue;
                    if(norm(punt(A,x)-A.hoek3[za])>2*hcel) continue;
                    uit.push_back({A.dom[za][0],A.dom[za][1],B.dom[zb][0],B.dom[zb][1]});
                    eind={a,za,0.};
                    return true;
                }
                if(spoor()) {
                    std::cerr<<"uitgang lappen "<<a<<" "<<A.k->naam<<", "<<b<<" "<<B.k->naam<<" x="<<x[0]<<","<<x[1]<<","<<x[2]<<","<<x[3]
                             <<" y="<<y[0]<<","<<y[1]<<","<<y[2]<<","<<y[3]<<"\n";
                    for(auto& kd:kand) {
                        const Lap& L=kd.deel?B:A;
                        X4 z;
                        for(int k=0;k<4;++k) z[k]=x[k]+kd.l*(y[k]-x[k]);
                        V2 s0=L.dom[kd.z],s1=L.dom[(kd.z+1)%L.n()];
                        V2 d=min2(s1,s0);
                        X4 c{0,0,0,0};
                        c[2*kd.deel]=-d[1];c[2*kd.deel+1]=d[0];
                        double cc=-d[1]*s0[0]+d[0]*s0[1];
                        bool ok=newton(A,B,z,c,cc);
                        std::cerr<<"  kand l="<<kd.l<<" deel="<<kd.deel<<" z="<<kd.z<<" ok="<<ok<<" z="<<z[0]<<","<<z[1]<<","<<z[2]<<","<<z[3]<<"\n";
                    }
                }
                weiger("begrenzing: uitgang uit het domein niet op te lossen");
            }
            lengte+=d;
            uit.push_back(y);
            if(lengte>6*hcel && norm(py-begin)<std::max(1.5*d,1e-9*S)) {
                dicht=true;
                return true;
            }
            vorig3=py;
            x=y;
            t=ty;
            rek=rek_y;
            h=std::min({1.5*h,.05,.5*hcel*rek});
        }
        weiger("begrenzing: snijkromme te lang");
    }

    // Wissel de rollen van beide lappen in een kromme.
    static void wissel(Snij& s) {
        std::swap(s.a,s.b);
        for(auto& x:s.x) {std::swap(x[0],x[2]);std::swap(x[1],x[3]);}
    }
    bool bekend(int a,int b,V3 p) const {
        for(auto& c:snij) {
            if(!((c.a==a && c.b==b) || (c.a==b && c.b==a))) continue;
            if(norm(c.p.front()-p)<1e-9*S || norm(c.p.back()-p)<1e-9*S) return true;
        }
        return false;
    }
    void verbruik(const Snij& s,std::vector<bool>& gebruikt) {
        for(size_t j=0;j<starts.size();++j) {
            if(gebruikt[j] || std::min(starts[j].a,starts[j].b)!=std::min(s.a,s.b) ||
               std::max(starts[j].a,starts[j].b)!=std::max(s.a,s.b)) continue;
            V3 q=lap[starts[j].a].f(starts[j].ua);
            for(size_t k=0;k+1<s.p.size();++k) {
                V3 a=s.p[k],d=s.p[k+1]-a;
                double l=std::clamp(dot(q-a,d)/std::max(dot(d,d),1e-300),0.,1.);
                if(norm(a+l*d-q)<1.5*hcel) {gebruikt[j]=true;break;}
            }
        }
    }
    void bewaar(Snij s,std::vector<Snij::Eind>& open,std::vector<int>& van) {
        if(s.x.size()<2) return;
        for(auto& y:s.x) s.p.push_back(punt(lap[s.a],y));
        double l=0;
        for(size_t k=1;k<s.p.size();++k) l+=norm(s.p[k]-s.p[k-1]);
        if(!(l>1e-9*S)) return;
        if(s.a>s.b) wissel(s);
        snij.push_back(std::move(s));
        // Een kromme die een lap verlaat over een gedeelde zijde loopt door in de buurlap.
        int c=int(snij.size())-1;
        for(int e=0;e<2;++e) if(!snij[c].dicht && snij[c].eind[e].lap>=0) {open.push_back(snij[c].eind[e]);van.push_back(2*c+e);}
    }
    void vervolg(const Snij::Eind& e,int bron,std::vector<Snij::Eind>& open,std::vector<int>& van) {
        auto it=buur.find({e.lap,e.zijde});
        if(it==buur.end()) return;
        const Snij& c=snij[bron/2];
        int k=bron%2?int(c.x.size())-1:0;
        V3 p=c.p[k];
        int ander=c.a==e.lap?c.b:c.a;
        if(c.a==c.b) return;
        V2 uo=c.a==e.lap?V2{c.x[k][2],c.x[k][3]}:V2{c.x[k][0],c.x[k][1]};
        auto [nl,nz]=it->second;
        // Is de buurlap de andere lap zelf, dan loopt de kromme door als
        // zelfdoorsnijding van die lap (een blad dat over zichzelf vouwt).
        if(nl==ander && lengte2(min2(uo,lap[nl].zijde(nz,projecteer(lap[nl],nz,p).first)))<1e-6) return;
        // Ligt het punt ook op de rand van de andere lap, dan is er geen eenduidige voortzetting.
        for(int z=0;z<lap[ander].n();++z) if(std::abs(lap[ander].binnen(z,uo))<1e-6) return;
        if(bekend(ander,nl,p)) return;
        const Lap& N=lap[nl];
        double s=projecteer(N,nz,p).first;
        V2 un=N.zijde(nz,s);
        X4 x{uo[0],uo[1],un[0],un[1]};
        V2 s0=N.dom[nz],s1=N.dom[(nz+1)%N.n()],d=min2(s1,s0);
        X4 cc{0,0,-d[1],d[0]};
        if(!newton(lap[ander],N,x,cc,-d[1]*s0[0]+d[0]*s0[1])) return;
        X4 t;
        if(!raak(lap[ander],N,x,t)) return;
        double in=-d[1]*t[2]+d[0]*t[3];
        if(std::abs(in)<1e-9*lengte2(d)) return;
        if(spoor()) std::cerr<<"vervolg "<<ander<<" x "<<nl<<" vanuit kromme "<<bron/2<<" ("<<c.a<<","<<c.b<<") uo="<<uo[0]<<","<<uo[1]<<" un="<<un[0]<<","<<un[1]<<"\n";
        Snij n;
        n.a=ander;n.b=nl;
        n.eind[0]={nl,nz,std::clamp(in2(min2(un,s0),d)/in2(d,d),0.,1.)};
        std::vector<X4> voor;
        Snij::Eind ev;
        bool dicht=false;
        volg(n.a,n.b,x,in>0?1:-1,voor,ev,{1e300,1e300,1e300},dicht);
        n.x.push_back(x);
        n.x.insert(n.x.end(),voor.begin(),voor.end());
        if(ev.spits) {
            const size_t m=n.x.size();
            for(size_t k=m;k-->0;) n.x.push_back({n.x[k][2],n.x[k][3],n.x[k][0],n.x[k][1]});
            ev=n.eind[0];
        }
        n.eind[1]=ev;
        bewaar(std::move(n),open,van);
    }

    void krommen() {
        std::vector<bool> gebruikt(starts.size(),false);
        for(size_t i=0;i<starts.size();++i) {
            if(gebruikt[i]) continue;
            gebruikt[i]=true;
            auto st=starts[i];
            X4 x{st.ua[0],st.ua[1],st.ub[0],st.ub[1]};
            if(!naar(lap[st.a],lap[st.b],x) || !binnen(st.a,st.b,x)) continue;
            {
                // Bijna rakende lappen (ook twee stukken van hetzelfde vlak die elkaar
                // in een punt raken) geven geen bruikbaar startpunt.
                V3 p,u,v,q,w,z;
                lap[st.a].afg({x[0],x[1]},p,u,v);
                lap[st.b].afg({x[2],x[3]},q,w,z);
                V3 na=kruis(u,v),nb=kruis(w,z);
                if(!(norm(kruis(na,nb))>.02*norm(na)*norm(nb))) continue;
            }
            if(st.a==st.b && lengte2(min2({x[0],x[1]},{x[2],x[3]}))<1e-6) continue;
            size_t voorheen=snij.size();
            zaai(st.a,st.b,x);
            for(size_t c=voorheen;c<snij.size();++c) verbruik(snij[c],gebruikt);
        }
        if(spoor()) {
            std::cerr<<"begrenzing: "<<snij.size()<<" snijkrommen\n";
            for(auto& c:snij) {
                std::cerr<<"  "<<c.a<<" ("<<lap[c.a].k->naam<<") x "<<c.b<<" ("<<lap[c.b].k->naam<<") n="<<c.x.size()<<(c.dicht?" dicht":"");
                for(int e=0;e<2;++e) if(c.eind[e].lap>=0) std::cerr<<" eind "<<c.eind[e].lap<<"/"<<c.eind[e].zijde<<"/"<<c.eind[e].s<<(c.eind[e].raak?"/raak":"")<<(lap[c.eind[e].lap].pool[c.eind[e].zijde]?"/pool":"");
                std::cerr<<" van "<<c.p.front()[0]<<","<<c.p.front()[1]<<","<<c.p.front()[2]<<" tot "<<c.p.back()[0]<<","<<c.p.back()[1]<<","<<c.p.back()[2];
                std::cerr<<"\n";
            }
        }
    }
    // Volg een snijkromme door x in beide richtingen en daarna haar
    // voortzettingen over gedeelde zijden.
    void zaai(int a,int b,X4 x) {
        std::vector<Snij::Eind> open;
        std::vector<int> van;
        {
            Snij s;
            s.a=a;s.b=b;
            if(spoor()) std::cerr<<"start "<<s.a<<" x "<<s.b<<" bij "<<x[0]<<","<<x[1]<<","<<x[2]<<","<<x[3]<<"\n";
            V3 begin=punt(lap[s.a],x);
            std::vector<X4> voor,achter;
            Snij::Eind ev,ea;
            bool dicht=false,d2=false;
            volg(s.a,s.b,x,1,voor,ev,begin,dicht);
            if(dicht) {
                s.x.push_back(x);
                s.x.insert(s.x.end(),voor.begin(),voor.end());
                s.x.push_back(x);
                s.dicht=true;
            } else {
                volg(s.a,s.b,x,-1,achter,ea,begin,d2);
                if(d2) weiger("begrenzing: kromme sluit slechts in een richting");
                std::reverse(achter.begin(),achter.end());
                s.x=achter;
                s.x.push_back(x);
                s.x.insert(s.x.end(),voor.begin(),voor.end());
                if(ea.spits && ev.spits) weiger("begrenzing: zelfdoorsnijding tussen twee zwaluwstaarten");
                if(ea.spits) {
                    std::reverse(s.x.begin(),s.x.end());
                    std::swap(ea,ev);
                }
                if(ev.spits) {
                    // spiegel: de rest van de kromme na de punt
                    const size_t n=s.x.size();
                    for(size_t k=n;k-->0;) s.x.push_back({s.x[k][2],s.x[k][3],s.x[k][0],s.x[k][1]});
                    ev=ea;
                }
                s.eind[0]=ea;
                s.eind[1]=ev;
            }
            bewaar(std::move(s),open,van);
        }
        while(!open.empty()) {
            auto e=open.back();
            int bron=van.back();
            open.pop_back();
            van.pop_back();
            vervolg(e,bron,open,van);
        }
    }

    // ------------------------------------------------------------ bijna rakende snijkrommen
    // Bij een keerribbe snijden buurlappen een blad onder een kleine hoek (~1e-2 rad): de
    // driehoeken van de netten zien die krommen niet (de pijl van een driehoek is groter dan de
    // afstand tussen de lappen), en krommen() laat zo'n startpunt ook niet toe. Op een lap met
    // een keerribbe (Kandidaat::keerribbe) wordt daarom de keuzefunctie op rijen en kolommen
    // bemonsterd. Een sprong van +1 naar -1 die geen bekende kromme van die lap verklaart, ligt
    // op een andere lap: de lap met het voetpunt het dichtst bij het sprongpunt. Het snijpunt
    // van de rij met die lap volgt uit Newton in (plaats langs de rij, parameters van de andere
    // lap), met de Krawczyk-toets (zeker.h) voor bestaan en uniciteit in een doos eromheen;
    // daarna wordt de kromme vanuit dat punt gezaaid zoals in krommen().
    void rakend() {
        if(!opdracht.kies) return;
        const size_t n0=snij.size();
        const int nlap=int(lap.size());
        for(int l=0;l<nlap;++l) {
            if(lap[l].weg || !lap[l].k->keerribbe) continue;
            V2 lo=lap[l].dom[0],hi=lo;
            for(auto q:lap[l].dom) {lo={std::min(lo[0],q[0]),std::min(lo[1],q[1])};hi={std::max(hi[0],q[0]),std::max(hi[1],q[1])};}
            constexpr int NL=8,NM=96;
            for(int richting=0;richting<2;++richting) for(int j=0;j<NL;++j) {
                // rij: v vast (richting 0) of kolom: u vast (richting 1)
                const int r=richting;
                const double vast=lo[1-r]+(hi[1-r]-lo[1-r])*(j+.5)/NL;
                auto pt=[&](double s){V2 p;p[r]=lo[r]+(hi[r]-lo[r])*s;p[1-r]=vast;return p;};
                int vorig=0;
                double svorig=0;
                for(int i=0;i<=NM;++i) {
                    const double s=double(i)/NM;
                    const V2 p=pt(s);
                    if(!lap[l].bevat(p,0)) {vorig=0;continue;}
                    const int k=opdracht.kies(lap[l].f(p),lap[l].k->deel);
                    if(k==0) continue;
                    if(vorig!=0 && k!=vorig && !verklaard(l,pt(svorig),p)) zoek_rakend(l,r,vast,svorig,s,vorig,k,pt);
                    vorig=k;
                    svorig=s;
                }
            }
        }
        lijst_rakend(n0);
    }
    void lijst_rakend(size_t n0) {
        if(!spoor()) return;
        for(size_t i=n0;i<snij.size();++i) {
            auto& c=snij[i];
            std::cerr<<"  rakend "<<i<<": "<<c.a<<" ("<<lap[c.a].k->naam<<") x "<<c.b<<" ("<<lap[c.b].k->naam<<") n="<<c.x.size()<<(c.dicht?" dicht":"");
            for(int e=0;e<2;++e) if(c.eind[e].lap>=0) std::cerr<<" eind "<<c.eind[e].lap<<"/"<<c.eind[e].zijde<<"/"<<c.eind[e].s<<(c.eind[e].raak?"/raak":"");
            std::cerr<<" van "<<c.x.front()[0]<<","<<c.x.front()[1]<<","<<c.x.front()[2]<<","<<c.x.front()[3]<<" tot "<<c.x.back()[0]<<","<<c.x.back()[1]<<","<<c.x.back()[2]<<","<<c.x.back()[3]<<"\n";
        }
    }
    // Kruist een bekende kromme van lap l het stuk p-q (parameters van l)?
    bool verklaard(int l,V2 p,V2 q) const {
        for(auto& c:snij) for(int d=0;d<2;++d) {
            if((d?c.b:c.a)!=l) continue;
            for(size_t k=0;k+1<c.x.size();++k) {
                const V2 a{c.x[k][2*d],c.x[k][2*d+1]},b{c.x[k+1][2*d],c.x[k+1][2*d+1]};
                const double d1=kr2(min2(q,p),min2(a,p)),d2=kr2(min2(q,p),min2(b,p));
                const double d3=kr2(min2(b,a),min2(p,a)),d4=kr2(min2(b,a),min2(q,a));
                if((d1<=0)!=(d2<=0) && (d3<=0)!=(d4<=0)) return true;
            }
        }
        return false;
    }
    template<class P> void zoek_rakend(int l,int r,double vast,double s0,double s1,int k0,int k1,const P& pt) {
        const Lap& L=lap[l];
        // sprongpunt: halveren op de keuze (twijfel = 0 stopt het halveren)
        for(int it=0;it<48;++it) {
            const double m=.5*(s0+s1);
            const int k=opdracht.kies(L.f(pt(m)),L.k->deel);
            if(k==k0) s0=m; else if(k==k1) s1=m; else {s0=s1=m;break;}
        }
        const double sm=.5*(s0+s1);
        const V3 x=L.f(pt(sm));
        // de bedekkende lap: kleinste afstand tot een voetpunt
        int beste=-1;
        V2 bu{0,0};
        double bd=1e300;
        for(int m=0;m<int(lap.size());++m) {
            if(m==l || lap[m].weg || lap[m].xyz.empty()) continue;
            const Lap& M=lap[m];
            size_t kn=0;
            double dn=1e300;
            for(size_t i=0;i<M.xyz.size();++i) {const double d=norm(M.xyz[i]-x);if(d<dn){dn=d;kn=i;}}
            if(!(dn<2*hcel)) continue;
            const V2 u=projecteer_lap(M,x,M.uv[kn]);
            if(!M.bevat(u,1e-9)) continue;
            const double d=norm(M.f(u)-x);
            if(d<bd) {bd=d;beste=m;bu=u;}
        }
        if(spoor()) std::cerr<<"rakend: lap "<<l<<" "<<(r?"kolom":"rij")<<" "<<vast<<" sprong bij "<<sm<<" ("<<k0<<" -> "<<k1<<"), lap "<<beste<<" op "<<bd<<"\n";
        if(beste<0 || !(bd<1e-4*S)) return;
        const Lap& M=lap[beste];
        // snijpunt van de rij met lap M: L(pt(s)) = M(a, b), drie vergelijkingen in (s, a, b)
        auto g=[&](const zeker::Vec<3>& y) {
            const V3 d=L.f(pt(y[0]))-M.f({y[1],y[2]});
            return zeker::Vec<3>{d[0]/S,d[1]/S,d[2]/S};
        };
        zeker::Vec<3> y{sm,bu[0],bu[1]};
        if(!zeker::newton<3>(g,y,1e-7,.01,1e-13)) return;
        if(!zeker::krawczyk<3>(g,y,1e-6,1e-7,1e-14)) {
            if(spoor()) std::cerr<<"rakend: Krawczyk-toets faalt bij "<<y[0]<<"\n";
            return;
        }
        const V2 u=pt(y[0]);
        X4 p{u[0],u[1],y[1],y[2]};
        if(!binnen(l,beste,p)) return;
        const V3 q=L.f(u);
        for(auto& c:snij) {
            if(!((c.a==l && c.b==beste) || (c.a==beste && c.b==l))) continue;
            for(auto& z:c.p) if(norm(z-q)<1e-7*S) return;
        }
        if(spoor()) std::cerr<<"rakend: startpunt "<<l<<" x "<<beste<<" bij "<<p[0]<<","<<p[1]<<","<<p[2]<<","<<p[3]<<"\n";
        zaai(l,beste,p);
    }

    // ------------------------------------------------------------ tripelpunten
    struct Ingang {int lap;V2 uv;};
    bool drie(Ingang e[3]) const {
        std::array<double,6> y{e[0].uv[0],e[0].uv[1],e[1].uv[0],e[1].uv[1],e[2].uv[0],e[2].uv[1]};
        for(int it=0;it<40;++it) {
            V3 p[3],u[3],v[3];
            for(int i=0;i<3;++i) lap[e[i].lap].afg({y[2*i],y[2*i+1]},p[i],u[i],v[i]);
            V3 F1=p[0]-p[1],F2=p[0]-p[2];
            if(norm(F1)+norm(F2)<1e-13*S) break;
            std::array<std::array<double,6>,6> M{};
            std::array<double,6> r,d;
            for(int k=0;k<3;++k) {
                M[k][0]=u[0][k];M[k][1]=v[0][k];M[k][2]=-u[1][k];M[k][3]=-v[1][k];
                M[3+k][0]=u[0][k];M[3+k][1]=v[0][k];M[3+k][4]=-u[2][k];M[3+k][5]=-v[2][k];
                r[k]=-F1[k];r[3+k]=-F2[k];
            }
            if(!los<6>(M,r,d)) return false;
            double groot=0;
            for(double q:d) groot=std::max(groot,std::abs(q));
            double s=groot>.05?.05/groot:1;
            for(int k=0;k<6;++k) y[k]+=s*d[k];
            // Binnen de domeinen blijven: buiten een lap ligt de voortzetting
            // van haar formule, met eigen (ongeldige) oplossingen.
            for(int i=0;i<3;++i) if(lap[e[i].lap].vierkant)
                for(int k=0;k<2;++k) y[2*i+k]=std::clamp(y[2*i+k],0.,1.);
        }
        V3 p[3];
        for(int i=0;i<3;++i) {e[i].uv={y[2*i],y[2*i+1]};p[i]=lap[e[i].lap].f(e[i].uv);}
        for(int i=0;i<3;++i) if(!lap[e[i].lap].bevat(e[i].uv,1e-7)) return false;
        return norm(p[0]-p[1])+norm(p[0]-p[2])<1e-11*S;
    }

    // Raakpunt van twee lappen: twee snijkrommen van hetzelfde paar kruisen alleen waar de
    // lappen raken (daar is de doorsnede singulier, een X). Onbekenden (a, b) in R^4; het
    // vierkante stelsel: het verschil A(a) - B(b) heeft geen component in het raakvlak van A,
    // en de raakvectoren van B staan loodrecht op de normaal van A. Newton, daarna de
    // Krawczyk-toets (zeker.h) op een doos met straal 1e-6 rond de oplossing: bestaan en
    // uniciteit. 1: raakpunt (de normale afstand is nul), 0: de lappen raken er niet (de
    // veelhoeken kruisen waar de krommen elkaar alleen naderen), -1: niet op te lossen.
    int raakpunt(int la,int lb,std::array<double,4>& y) const {
        const Lap& A=lap[la];
        const Lap& B=lap[lb];
        const double S_=S;
        auto g=[&](const std::array<double,4>& z) {
            V3 pa,au,av,pb,bu,bv;
            A.afg({z[0],z[1]},pa,au,av);
            B.afg({z[2],z[3]},pb,bu,bv);
            V3 n=eenheid(kruis(au,av)),t1=eenheid(au),t2=kruis(n,t1),d=pa-pb;
            return std::array<double,4>{dot(d,t1)/S_,dot(d,t2)/S_,dot(n,bu)/norm(bu),dot(n,bv)/norm(bv)};
        };
        constexpr double h=1e-5;
        // g draagt de ruis van de eerste afgeleiden (~1e-10): stap tot 1e-8, de Krawczyk-toets beslist
        const bool conv=zeker::newton<4>(g,y,h,.02,1e-8);
        if(spoor()) std::cerr<<"raakpunt newton "<<la<<" x "<<lb<<" ("<<A.k->naam<<" / "<<B.k->naam<<") "<<conv<<" "<<y[0]<<","<<y[1]<<" / "<<y[2]<<","<<y[3]<<"\n";
        if(!conv) return -1;
        if(!A.bevat({y[0],y[1]},1e-9) || !B.bevat({y[2],y[3]},1e-9)) return -1;
        V3 pa,au,av;
        A.afg({y[0],y[1]},pa,au,av);
        const double gap=std::abs(dot(pa-B.f({y[2],y[3]}),eenheid(kruis(au,av))));
        if(spoor()) std::cerr<<"raakpunt "<<la<<" x "<<lb<<" @"<<y[0]<<","<<y[1]<<" / "<<y[2]<<","<<y[3]<<" afstand "<<gap<<"\n";
        if(!(gap<1e-9*S)) return 0;
        const bool zk=zeker::krawczyk<4>(g,y,1e-6,h,1e-9);
        if(spoor()) std::cerr<<"  krawczyk "<<zk<<"\n";
        if(!zk) return -1;
        // Dezelfde plaats in beide lappen: b als voetpunt van A(a) op B (Gauss-Newton; B is daar
        // regelmatig). Langs het raakvlak is a maar op de stap van Newton bepaald.
        const V3 doel=A.f({y[0],y[1]});
        for(int it=0;it<20;++it) {
            V3 pb,bu,bv;
            B.afg({y[2],y[3]},pb,bu,bv);
            V3 d=doel-pb;
            double e=dot(bu,bu),f=dot(bu,bv),gg=dot(bv,bv),r1=dot(bu,d),r2=dot(bv,d),det=e*gg-f*f;
            if(!(det>0)) return -1;
            double du=(gg*r1-f*r2)/det,dv=(e*r2-f*r1)/det;
            y[2]+=du;y[3]+=dv;
            if(std::abs(du)+std::abs(dv)<1e-15) break;
        }
        if(!(norm(doel-B.f({y[2],y[3]}))<1e-12*S)) return -1;
        return 1;
    }

    // Rond een raakpunt wisselen de vier sectoren tussen de twee krommen elkaar af. Bij een
    // vereniging of doorsnede houdt elke sector precies een van de twee lappen; houden beide
    // lappen dezelfde sector (een verschil van twee lichamen die aan dezelfde kant raken), dan
    // ligt daar een wig tussen de lappen die naar het raakpunt toe dun wordt, en raken twee
    // zulke wiggen elkaar in het raakpunt alleen: het resultaat is daar geen variëteit (alleen
    // gemeld; de knoop wordt na de begrenzing per waaier gesplitst).
    void knijp(int la,V2 a,int lb,V2 b) const {
        const Lap& A=lap[la];
        const Lap& B=lap[lb];
        constexpr int N=16;
        constexpr double eps=2e-2;
        int beide=0;
        for(int i=0;i<N;++i) {
            const double h=2*PI*(i+.5)/N;
            V2 q=plus2(a,V2{eps*wis::cos(h),eps*wis::sin(h)});
            if(!A.bevat(q,0)) continue;
            const V3 p=A.f(q);
            V2 r=b;
            for(int it=0;it<30;++it) {
                V3 pb,bu,bv;
                B.afg(r,pb,bu,bv);
                V3 d=p-pb;
                double e=dot(bu,bu),f=dot(bu,bv),g=dot(bv,bv),r1=dot(bu,d),r2=dot(bv,d),det=e*g-f*f;
                if(!(det>0)) break;
                r=plus2(r,V2{(g*r1-f*r2)/det,(e*r2-f*r1)/det});
            }
            if(!B.bevat(r,0)) continue;
            if(opdracht.kies(p,A.k->deel)==1 && opdracht.kies(B.f(r),B.k->deel)==1) ++beide;
        }
        if(spoor()) std::cerr<<"raakpunt "<<la<<" x "<<lb<<": "<<beide<<" van "<<N<<" richtingen houden beide lappen\n";
        // Houden beide lappen een sector, dan raken daar twee wiggen elkaar in het punt: de knoop
        // wordt na de begrenzing per waaier gesplitst (veegknoop.cpp), de stukken worden lichamen.
        (void)beide;
    }

    // exact: een bestaand punt binnen de grens wordt het ingevoegde punt (een kruising in een
    // raakpunt: de kromme moet daar precies door het gedeelde punt gaan).
    void voeg_in(Snij& c,V3 q,const Ingang e[3],bool exact=false) {
        // Kies de ordening van de ingangen die bij de laps van de kromme past.
        double best=1e300;
        X4 bx{};
        size_t bk=0;
        for(int i=0;i<3;++i) for(int j=0;j<3;++j) {
            if(i==j || e[i].lap!=c.a || e[j].lap!=c.b) continue;
            X4 x{e[i].uv[0],e[i].uv[1],e[j].uv[0],e[j].uv[1]};
            for(size_t k=0;k+1<c.x.size();++k) {
                double d=0;
                for(int m=0;m<4;++m) {
                    double a=c.x[k][m],b=c.x[k+1][m];
                    double lo=std::min(a,b),hi=std::max(a,b);
                    double dm=x[m]<lo?lo-x[m]:x[m]>hi?x[m]-hi:0;
                    d+=dm*dm;
                }
                if(d<best){best=d;bx=x;bk=k;}
            }
        }
        if(best>1e-4) {
            if(spoor()) {
                std::cerr<<"tripelpunt niet op kromme "<<c.a<<"x"<<c.b<<" best="<<best<<" q="<<q[0]<<","<<q[1]<<","<<q[2]<<" ingangen";
                for(int i=0;i<3;++i) std::cerr<<" "<<e[i].lap<<"@"<<e[i].uv[0]<<","<<e[i].uv[1];
                std::cerr<<"\n";
            }
            weiger("begrenzing: tripelpunt ligt niet op de kromme");
        }
        for(size_t k=0;k<c.p.size();++k) if(norm(c.p[k]-q)<1e-9*S) {
            if(exact) {c.x[k]=bx;c.p[k]=q;}
            if(c.knoop[k]<0) c.knoop[k]=knoop(q);
            return;
        }
        c.x.insert(c.x.begin()+bk+1,bx);
        c.p.insert(c.p.begin()+bk+1,q);
        c.knoop.insert(c.knoop.begin()+bk+1,knoop(q));
    }

    // ------------------------------------------------------------ zwaluwstaarten
    // Een zelfdoorsnijding van een lap waarvan de twee voetpunten in het midden
    // samenvallen, eindigt daar op een keerribbe. De kromme loopt in de vier
    // parameters spiegelsymmetrisch door de diagonaal: houd de helft tot het
    // samenvalpunt S. Het midden m = (u0+u1)/2 is even in de scheiding rho, dus
    // volgt S uit punten met kleine rho (Richardson in rho^2). Een hulpribbe van
    // S naar de rand van de lap, aan de kant die blijft, splitst het vlak dat
    // anders de keerribbe aan beide kanten zou gebruiken.
    void zwaluwen() {
        const size_t n0=snij.size();
        for(size_t ci=0;ci<n0;++ci) {
            if(snij[ci].a!=snij[ci].b || snij[ci].dicht) continue;
            {
                const X4 &u=snij[ci].x.front(),&v=snij[ci].x.back();
                if(!(std::abs(u[0]-v[2])+std::abs(u[1]-v[3])+std::abs(u[2]-v[0])+std::abs(u[3]-v[1])<1e-6)) continue;
            }
            Snij& c=snij[ci];
            const int l=c.a;
            const Lap& L=lap[l];
            auto delta=[](const X4& y){return V2{y[0]-y[2],y[1]-y[3]};};
            V2 w0=delta(c.x.front());
            size_t i=0;
            while(i+1<c.x.size() && in2(delta(c.x[i+1]),w0)>0) ++i;
            if(i+1>=c.x.size() || i==0) weiger("begrenzing: zwaluwstaart zonder samenvalpunt");
            // Begin bij een knoop met een ruime scheiding: bij kleine rho is het midden
            // langs de scheiding slecht bepaald (conditie 1/rho^3).
            while(i>1 && lengte2(delta(c.x[i]))<2e-2) --i;
            V2 wd=delta(c.x[i]);
            double r0=lengte2(wd);
            if(!(r0>0)) weiger("begrenzing: zwaluwstaart zonder samenvalpunt");
            wd=maal2(1/r0,wd);
            V2 wn{-wd[1],wd[0]};
            X4 cv{wd[0],wd[1],-wd[0],-wd[1]};
            const double rq=in2(delta(c.x[i]),wd);
            // punten van rq tot rq/3
            constexpr int NP=40;
            std::vector<X4> rij;
            std::vector<double> rho;
            {
                X4 q=c.x[i],vorig=c.x[i];
                double rv=rq;
                for(int k=1;k<=NP;++k) {
                    double rk=rq*(1-(2./3)*k/NP);
                    X4 y=q;
                    if(k>1) for(int m=0;m<4;++m) y[m]=q[m]+(q[m]-vorig[m])*(rv-rk)/(rho.size()>1?rho[rho.size()-2]-rv:rq-rv);
                    if(!newton(L,L,y,cv,rk,60)) weiger("begrenzing: samenvalpunt van een zwaluwstaart niet te bepalen");
                    vorig=q;q=y;rv=rk;
                    rij.push_back(y);rho.push_back(rk);
                }
            }
            auto& st=c.staart;
            st.aan=true;st.w=wd;st.n=wn;
            st.x0=c.x[i];st.r0=rq;
            st.z0=rq*rq;st.zlo=rho.back()*rho.back();
            st.m0={(c.x[i][0]+c.x[i][2])/2,(c.x[i][1]+c.x[i][3])/2};
            st.e0=in2(delta(c.x[i]),wn)/rq;
            {
                // gewogen kleinste kwadraten (gewicht rho^3: de ruis gaat als 1/rho^3)
                constexpr int P=Snij::Staart::P;
                double A[P][P]{},bm0[P]{},bm1[P]{},be[P]{};
                for(size_t k=0;k<rij.size();++k) {
                    double z=rho[k]*rho[k],g=wis::pow(rho[k]/rq,6);
                    double T[P];
                    Snij::Staart::basis(st.t(z),T);
                    for(auto& v:T) v*=z-st.z0;
                    const X4& y=rij[k];
                    double mm0=(y[0]+y[2])/2-st.m0[0],mm1=(y[1]+y[3])/2-st.m0[1],ee=in2(delta(y),wn)/rho[k]-st.e0;
                    for(int a=0;a<P;++a) {
                        for(int b=0;b<P;++b) A[a][b]+=g*T[a]*T[b];
                        bm0[a]+=g*T[a]*mm0;bm1[a]+=g*T[a]*mm1;be[a]+=g*T[a]*ee;
                    }
                }
                std::array<std::array<double,P>,P> M;
                std::array<double,P> r,x;
                double u0[P],u1[P];
                double* rechts[3]={bm0,bm1,be};
                double* uitk[3]={u0,u1,st.ae};
                for(int o=0;o<3;++o) {
                    for(int a=0;a<P;++a) {for(int c2=0;c2<P;++c2) M[a][c2]=A[a][c2];r[a]=rechts[o][a];}
                    if(!los<P>(M,r,x)) weiger("begrenzing: staart van een zwaluwstaart niet te passen");
                    for(int a=0;a<P;++a) uitk[o][a]=x[a];
                }
                for(int a=0;a<P;++a) st.am[a]={u0[a],u1[a]};
                double fout=0;
                for(size_t k=0;k<rij.size();++k) {
                    X4 y=st.punt(rho[k]);
                    double d=0;
                    for(int m=0;m<4;++m) d=std::max(d,std::abs(y[m]-rij[k][m]));
                    fout=std::max(fout,d*wis::pow(rho[k]/rq,3));
                }
                if(spoor()) std::cerr<<"  staart pasfout "<<fout<<"\n";
                // De punten dragen ruis (conditie 1/rho^3, gewogen ~1e-8 met willekeurig
                // teken); de veelterm middelt die uit. De grens toetst alleen het model,
                // met marge boven die ruis.
                if(!(fout<1e-7)) weiger("begrenzing: staart van een zwaluwstaart niet te passen");
            }
            V2 S0=st.midden(0);
            if(!L.bevat(S0,1e-9)) weiger("begrenzing: samenvalpunt van een zwaluwstaart buiten de lap");
            spitsen[l].push_back(S0);
            if(spoor()) {V3 s3=L.f(S0);std::cerr<<"zwaluwstaart lap "<<l<<" S="<<S0[0]<<","<<S0[1]<<" rho "<<rq<<" ruimte "<<s3[0]<<","<<s3[1]<<","<<s3[2]<<"\n";}
            std::vector<X4> x(c.x.begin(),c.x.begin()+i+1);
            for(double f:{.8,.6,.4,.25,.12,.05}) x.push_back(st.punt(f*rq));
            x.push_back({S0[0],S0[1],S0[0],S0[1]});
            c.x=x;
            c.p.clear();
            for(auto& y:c.x) c.p.push_back(punt(L,y));
            c.eind[1]=Snij::Eind{};
            // de kant die blijft: daar heeft du x dv dezelfde zin als in het midden
            // van de lap (een even aantal omslagen langs de weg erheen)
            V2 nrm=wn;
            V2 mid{0,0};
            for(auto qd:L.dom) mid=plus2(mid,qd);
            mid=maal2(1./L.n(),mid);
            auto omslagen=[&](V2 doel) {
                int tel=0;
                V3 vorige{};
                constexpr int N=600;
                for(int k=0;k<=N;++k) {
                    V2 uu=plus2(mid,maal2(double(k)/N,min2(doel,mid)));
                    V3 x3,fu,fv;
                    L.afg(uu,x3,fu,fv);
                    V3 nn=kruis(fu,fv);
                    if(k>0 && dot(nn,vorige)<0) ++tel;
                    vorige=nn;
                }
                return tel;
            };
            double eps=1e-4;
            int kant=0;
            if(L.k->buiten) {
                // De kant die blijft ligt niet achter de vouw: daar wijst du x dv
                // met de normaal naar buiten mee.
                auto zin=[&](V2 uu) {
                    V3 x3,fu,fv;
                    L.afg(uu,x3,fu,fv);
                    return dot(kruis(fu,fv),L.k->buiten(uu[0],uu[1]));
                };
                for(double e2:{1e-4,1e-3,1e-5}) {
                    double a1=zin(plus2(S0,maal2(e2,nrm))),a2=zin(plus2(S0,maal2(-e2,nrm)));
                    if(a1>0 && a2<0) {kant=1;break;}
                    if(a1<0 && a2>0) {kant=-1;break;}
                }
                if(!kant) weiger("begrenzing: kant van een zwaluwstaart niet te bepalen");
            }
            if(!kant) {
                // zonder normaalveld: een even aantal omslagen vanuit het midden
                int op=omslagen(plus2(S0,maal2(eps,nrm))),neer=omslagen(plus2(S0,maal2(-eps,nrm)));
                if(op%2==0 && neer%2==1) kant=1;
                else if(op%2==1 && neer%2==0) kant=-1;
                else weiger("begrenzing: kant van een zwaluwstaart niet te bepalen");
            }
            {
                // Toets met de keuzefunctie zelf: aan de kant die blijft ligt het
                // blad op de rand, aan de andere kant binnen het resultaat. (Bij
                // een gewone zwaluwstaart is dat de kant zonder vouw; bij het
                // einde van een dubbelkromme bij een opgeblazen pool niet altijd.)
                int keuze=0;
                for(double e2:{2e-3,5e-3,1e-2,2e-2,5e-2}) {
                    V2 p1=plus2(S0,maal2(e2,nrm)),p2=plus2(S0,maal2(-e2,nrm));
                    if(!L.bevat(p1,0) || !L.bevat(p2,0)) break;
                    int k1=opdracht.kies(L.f(p1),L.k->deel),k2=opdracht.kies(L.f(p2),L.k->deel);
                    if(k1==1 && k2==-1) {keuze=1;break;}
                    if(k1==-1 && k2==1) {keuze=-1;break;}
                }
                if(keuze && keuze!=kant) {
                    if(spoor()) std::cerr<<"  kant volgens de normaal "<<kant<<", volgens de keuze "<<keuze<<"\n";
                    kant=keuze;
                }
            }
            if(spoor()) std::cerr<<"  kant "<<kant<<"\n";
            // straal naar de rand die geen kromme kruist
            auto kruist=[&](V2 a0,V2 a1) {
                for(size_t cj=0;cj<snij.size();++cj) for(int d=0;d<2;++d) {
                    const Snij& k=snij[cj];
                    if((d?k.b:k.a)!=l || k.naad) continue;
                    for(size_t m=0;m+1<k.x.size();++m) {
                        V2 p0{k.x[m][2*d],k.x[m][2*d+1]},p1{k.x[m+1][2*d],k.x[m+1][2*d+1]};
                        V2 r=min2(a1,a0),t=min2(p1,p0);
                        double den=kr2(r,t);
                        if(den==0) continue;
                        double ta=kr2(min2(p0,a0),t)/den,tb=kr2(min2(p0,a0),r)/den;
                        if(ta>1e-9 && ta<=1 && tb>=0 && tb<=1) {
                            if(spoor()) std::cerr<<"  hulpribbe "<<a0[0]<<","<<a0[1]<<" -> "<<a1[0]<<","<<a1[1]<<" kruist kromme "<<cj<<" deel "<<d<<" stuk "<<m<<" ta "<<ta<<" tb "<<tb<<"\n";
                            return true;
                        }
                    }
                }
                return false;
            };
            bool klaar=false;
            for(int hk=0;hk<12 && !klaar;++hk) for(int sg:{1,-1}) {
                if(klaar || (hk==0 && sg<0)) continue;
                double h=sg*hk*7.5*PI/180;
                V2 d=maal2(kant,nrm);
                d={wis::cos(h)*d[0]-wis::sin(h)*d[1],wis::sin(h)*d[0]+wis::cos(h)*d[1]};
                double tmin=1e300;
                int zmin=-1;
                for(int zz=0;zz<L.n();++zz) {
                    V2 a0=L.dom[zz],a1=L.dom[(zz+1)%L.n()],e=min2(a1,a0);
                    double den=kr2(d,e);
                    if(std::abs(den)<1e-14) continue;
                    double t=kr2(min2(a0,S0),e)/den,u=kr2(min2(a0,S0),d)/den;
                    if(t>1e-9 && u>=-1e-12 && u<=1+1e-12 && t<tmin) {tmin=t;zmin=zz;}
                }
                if(zmin<0) continue;
                V2 Q=plus2(S0,maal2(tmin,d));
                if(kruist(S0,Q)) continue;
                Snij h2;
                h2.a=h2.b=l;
                h2.naad=true;
                constexpr int M=8;
                for(int k=0;k<=M;++k) {
                    V2 uu=plus2(S0,maal2(double(k)/M,min2(Q,S0)));
                    h2.x.push_back({uu[0],uu[1],uu[0],uu[1]});
                    h2.p.push_back(L.f(uu));
                }
                V2 a0=L.dom[zmin],e=min2(L.dom[(zmin+1)%L.n()],a0);
                h2.eind[1]={l,zmin,std::clamp(in2(min2(Q,a0),e)/in2(e,e),0.,1.)};
                snij.push_back(std::move(h2));
                klaar=true;
            }
            if(!klaar) weiger("begrenzing: geen vrije hulpribbe vanuit een zwaluwstaart");
        }
    }

    // Deel stuk k van een kromme in n stukken met exacte tussenpunten.
    bool verfijn(Snij& c,size_t k,int n) {
        const Lap& A=lap[c.a];
        const Lap& B=lap[c.b];
        X4 x0=c.x[k],x1=c.x[k+1],d;
        double l2=0;
        for(int m=0;m<4;++m) {d[m]=x1[m]-x0[m];l2+=d[m]*d[m];}
        if(!(l2>1e-16)) return false;
        std::vector<X4> nieuw;
        for(int i=1;i<n;++i) {
            X4 y;
            double c0=0;
            for(int m=0;m<4;++m) {y[m]=x0[m]+d[m]*i/n;c0+=d[m]*y[m];}
            if(!newton(A,B,y,d,c0)) return false;
            nieuw.push_back(y);
        }
        std::vector<V3> p;
        for(auto& y:nieuw) p.push_back(punt(A,y));
        c.x.insert(c.x.begin()+k+1,nieuw.begin(),nieuw.end());
        c.p.insert(c.p.begin()+k+1,p.begin(),p.end());
        return true;
    }

    void tripelpunten(int ronde=0) {
        // Een zelfdoorsnijding van een lap waarvan de twee voetpunten in het
        // midden samenvallen eindigt op een keerribbe (een zwaluwstaart). De
        // indeling kent geen kromme die in het inwendige van een lap eindigt.
        for(auto& c:snij) {
            if(c.a!=c.b || c.dicht) continue;
            const X4 &u=c.x.front(),&v=c.x.back();
            if(std::abs(u[0]-v[2])+std::abs(u[1]-v[3])+std::abs(u[2]-v[0])+std::abs(u[3]-v[1])<1e-6)
                weiger("begrenzing: zwaluwstaart (zelfdoorsnijding die op een keerribbe eindigt)");
        }
        // Een kromme die midden in haar loop een samengevallen zijde raakt, gaat
        // door het punt waar de lap ontaardt: haar voetpunt springt daar langs de
        // zijde en de parameterkromme is niet glad.
        // (De dichte rij punten naar een pooleind telt niet: daar loopt de kromme
        // niet meer van de zijde weg.)
        if(ronde==0) for(auto& c:snij) for(int d=0;d<2;++d) {
            const Lap& L=lap[d?c.b:c.a];
            for(int z=0;z<L.n();++z) {
                if(!L.pool[z]) continue;
                const size_t n=c.x.size();
                std::vector<double> b(n);
                for(size_t k=0;k<n;++k) b[k]=L.binnen(z,{c.x[k][2*d],c.x[k][2*d+1]});
                std::vector<double> voor(n),na(n);
                for(size_t k=0;k<n;++k) voor[k]=std::max(k?voor[k-1]:0.,b[k]);
                for(size_t k=n;k-->0;) na[k]=std::max(k+1<n?na[k+1]:0.,b[k]);
                for(size_t k=1;k+1<n;++k) if(b[k]<1e-3 && voor[k-1]>1e-2 && na[k+1]>1e-2) {
                    if(spoor()) std::cerr<<"pool midden in kromme "<<c.a<<" ("<<lap[c.a].k->naam<<") x "<<c.b<<" ("<<lap[c.b].k->naam<<") deel "<<d<<" zijde "<<z<<" k "<<k<<"/"<<n<<"\n";
                    weiger("begrenzing: snijkromme door het ontaarde punt van een lap (raaklijn door een hoekpunt)");
                }
            }
        }
        for(auto& c:snij) c.knoop.assign(c.x.size(),-1);
        struct Tak {int c,deel;};
        std::vector<std::pair<V3,std::array<Ingang,3>>> punten;
        std::vector<std::array<int,3>> krommen_;
        std::set<std::pair<int,size_t>> verfijnen;
        struct Kruising {V3 x;std::array<Ingang,3> e;int c1,c2;};
        std::vector<Kruising> kruisingen;
        for(int l=0;l<int(lap.size());++l) {
            std::vector<Tak> tak;
            for(int i=0;i<int(snij.size());++i) {
                if(snij[i].a==l) tak.push_back({i,0});
                if(snij[i].b==l && !snij[i].naad) tak.push_back({i,1});
            }
            for(size_t i=0;i<tak.size();++i) for(size_t j=i+1;j<tak.size();++j) {
                auto& c1=snij[tak[i].c];
                auto& c2=snij[tak[j].c];
                int d1=tak[i].deel,d2=tak[j].deel;
                auto uv=[](const Snij& c,int d,size_t k){return V2{c.x[k][2*d],c.x[k][2*d+1]};};
                for(size_t k=0;k+1<c1.x.size();++k) for(size_t m=0;m+1<c2.x.size();++m) {
                    V2 a=uv(c1,d1,k),b=uv(c1,d1,k+1),p=uv(c2,d2,m),q=uv(c2,d2,m+1);
                    if(std::max(a[0],b[0])<std::min(p[0],q[0]) || std::max(p[0],q[0])<std::min(a[0],b[0]) ||
                       std::max(a[1],b[1])<std::min(p[1],q[1]) || std::max(p[1],q[1])<std::min(a[1],b[1])) continue;
                    V2 r=min2(b,a),s=min2(q,p);
                    double den=kr2(r,s);
                    if(den==0) continue;
                    double t=kr2(min2(p,a),s)/den,u=kr2(min2(p,a),r)/den;
                    if(t<0 || t>=1 || u<0 || u>=1) continue;
                    // Eindpunten op dezelfde zijde zijn geen kruising.
                    bool rand1=(k==0 && t<1e-9) || (k+2==c1.x.size() && t>1-1e-9);
                    bool rand2=(m==0 && u<1e-9) || (m+2==c2.x.size() && u>1-1e-9);
                    if(rand1 && rand2) continue;
                    {
                        // Twee krommen die op dezelfde plaats eindigen (een kromme die over
                        // een gedeelde zijde doorloopt) kunnen daar net overlappen.
                        V2 x=plus2(a,maal2(t,r));
                        auto eindafst=[&](const Snij& c,int d) {
                            return std::min(lengte2(min2(x,uv(c,d,0))),lengte2(min2(x,uv(c,d,c.x.size()-1))));
                        };
                        if(eindafst(c1,d1)<1e-6 && eindafst(c2,d2)<1e-6) continue;
                        // Hetzelfde voor een kromme en haar voortzetting over een gedeelde
                        // zijde waarlangs de twee buurlappen raken: bij het gemeenschappelijke
                        // eind vallen beide lappen tot op tweede orde samen, de veelhoeken
                        // kunnen er op een afstand onder de cel van het net overlappen.
                        bool voortzetting=false;
                        if(!c1.dicht && !c2.dicht && tak[i].c!=tak[j].c) for(int e1=0;e1<2 && !voortzetting;++e1) for(int e2=0;e2<2;++e2) {
                            const auto& E1=c1.eind[e1];
                            const auto& E2=c2.eind[e2];
                            if(E1.lap<0 || E2.lap<0) continue;
                            V3 q1=e1?c1.p.back():c1.p.front(),q2=e2?c2.p.back():c2.p.front();
                            if(!(norm(q1-q2)<1e-9*S) || !(norm(lap[l].f(x)-q1)<hcel)) continue;
                            auto it=buur.find({E1.lap,E1.zijde});
                            if(it!=buur.end() && it->second==std::make_pair(E2.lap,E2.zijde)) {voortzetting=true;break;}
                        }
                        if(voortzetting) continue;
                    }
                    if(tak[i].c==tak[j].c && std::max(k,m)-std::min(k,m)<=1) continue;
                    auto ander=[&](const Snij& c,int d,size_t k,double t) {
                        int od=1-d;
                        V2 x{c.x[k][2*od],c.x[k][2*od+1]},y{c.x[k+1][2*od],c.x[k+1][2*od+1]};
                        return Ingang{od?c.b:c.a,plus2(x,maal2(t,min2(y,x)))};
                    };
                    Ingang e[3]={{l,plus2(a,maal2(t,r))},ander(c1,d1,k,t),ander(c2,d2,m,u)};
                    if(e[1].lap==e[2].lap && tak[i].c!=tak[j].c && e[1].lap!=l) {
                        // Twee snijkrommen van hetzelfde paar lappen: een kruising waar de
                        // lappen raken (zeker geisoleerd), of veelhoeken die elkaar alleen
                        // naderen (verfijnen).
                        const int lb=e[1].lap;
                        {
                            // al gevonden vanuit de andere lap
                            const V3 x0=lap[l].f(e[0].uv);
                            bool bekend_=false;
                            for(auto& kr:kruisingen) if(norm(kr.x-x0)<2*hcel &&
                               ((kr.c1==tak[i].c && kr.c2==tak[j].c) || (kr.c1==tak[j].c && kr.c2==tak[i].c))) bekend_=true;
                            if(bekend_) continue;
                        }
                        std::array<double,4> y{e[0].uv[0],e[0].uv[1],.5*(e[1].uv[0]+e[2].uv[0]),.5*(e[1].uv[1]+e[2].uv[1])};
                        int rp=raakpunt(l,lb,y);
                        if(rp<0) {
                            // vanuit de andere lap (de normaal van die lap als referentie)
                            std::array<double,4> z{.5*(e[1].uv[0]+e[2].uv[0]),.5*(e[1].uv[1]+e[2].uv[1]),e[0].uv[0],e[0].uv[1]};
                            rp=raakpunt(lb,l,z);
                            y={z[2],z[3],z[0],z[1]};
                        }
                        if(rp==0) {
                            verfijnen.insert({tak[i].c,k});
                            verfijnen.insert({tak[j].c,m});
                            continue;
                        }
                        if(rp<0) weiger("begrenzing: twee snijkrommen van dezelfde lappen kruisen (raakpunt niet zeker te isoleren)");
                        V3 x=lap[l].f({y[0],y[1]});
                        bool nieuw=true;
                        for(auto& kr:kruisingen) if(norm(kr.x-x)<1e-7*S) nieuw=false;
                        if(nieuw) kruisingen.push_back({x,{Ingang{l,{y[0],y[1]}},Ingang{lb,{y[2],y[3]}},Ingang{lb,{y[2],y[3]}}},tak[i].c,tak[j].c});
                        continue;
                    }
                    Ingang e0[3]={e[0],e[1],e[2]};
                    if(!drie(e)) {
                        if(spoor()) {
                            std::cerr<<"tripelpunt krommen "<<tak[i].c<<" ("<<c1.a<<"x"<<c1.b<<") "<<tak[j].c<<" ("<<c2.a<<"x"<<c2.b<<") k="<<k<<"/"<<c1.x.size()<<" m="<<m<<"/"<<c2.x.size()<<" t="<<t<<" u="<<u<<"\n  begin";
                            for(int q=0;q<3;++q) std::cerr<<" "<<e0[q].lap<<"@"<<e0[q].uv[0]<<","<<e0[q].uv[1];
                            std::cerr<<"\n  eind ";
                            for(int q=0;q<3;++q) std::cerr<<" "<<e[q].lap<<"@"<<e[q].uv[0]<<","<<e[q].uv[1];
                            std::cerr<<"\n";
                        }
                        // Geen oplossing binnen de drie domeinen: de veelhoeken kruisen
                        // waar de krommen elkaar alleen naderen. Verfijn beide stukken
                        // met exacte punten en deel opnieuw in.
                        verfijnen.insert({tak[i].c,k});
                        verfijnen.insert({tak[j].c,m});
                        continue;
                    }
                    V3 x=lap[l].f(e[0].uv);
                    {
                        // Op een zijde die twee van de drie lappen delen loopt een
                        // kromme door in de buurlap: geen tripelpunt.
                        bool zijde=false;
                        for(int p1=0;p1<3 && !zijde;++p1) for(int z=0;z<lap[e[p1].lap].n() && !zijde;++z) {
                            auto it=buur.find({e[p1].lap,z});
                            if(it==buur.end()) continue;
                            int ander=it->second.first;
                            bool deel=false;
                            for(int p2=0;p2<3;++p2) if(p2!=p1 && e[p2].lap==ander) deel=true;
                            if(deel && projecteer(lap[e[p1].lap],z,x).second<1e-8*S) zijde=true;
                        }
                        if(zijde) continue;
                    }
                    bool nieuw=true;
                    for(auto& [y,_]:punten) if(norm(y-x)<1e-9*S) nieuw=false;
                    if(!nieuw) continue;
                    punten.push_back({x,{e[0],e[1],e[2]}});
                    krommen_.push_back({tak[i].c,tak[j].c,-1});
                }
            }
        }
        if(!verfijnen.empty()) {
            if(ronde>=12) weiger("begrenzing: tripelpunt niet op te lossen");
            for(auto it=verfijnen.rbegin();it!=verfijnen.rend();++it)
                if(!verfijn(snij[it->first],it->second,8)) weiger("begrenzing: tripelpunt niet op te lossen");
            tripelpunten(ronde+1);
            return;
        }
        std::vector<int> derde(punten.size(),-1);
        bool ontbreekt=false;
        for(size_t i=0;i<punten.size();++i) {
            auto& [x,e]=punten[i];
            int c3=-1;
            double best=2*hcel;
            for(int c=0;c<int(snij.size());++c) {
                auto& s=snij[c];
                if(c==krommen_[i][0] || c==krommen_[i][1]) continue;
                bool past=(s.a==e[1].lap && s.b==e[2].lap) || (s.a==e[2].lap && s.b==e[1].lap);
                if(!past) continue;
                for(size_t k=0;k+1<s.p.size();++k) {
                    V3 a=s.p[k],d=s.p[k+1]-a;
                    double l=std::clamp(dot(x-a,d)/std::max(dot(d,d),1e-300),0.,1.);
                    double afst=norm(a+l*d-x);
                    if(afst<best){best=afst;c3=c;}
                }
            }
            if(c3<0) {
                if(spoor()) std::cerr<<"tripelpunt "<<x[0]<<","<<x[1]<<","<<x[2]<<" lappen "<<e[0].lap<<" "<<e[1].lap<<" "<<e[2].lap
                                     <<" krommen "<<krommen_[i][0]<<" "<<krommen_[i][1]<<" zonder derde kromme\n";
                if(ronde>=3) weiger("begrenzing: tripelpunt zonder derde snijkromme");
                // De derde kromme ontbrak tussen de startpunten: volg haar vanuit
                // het tripelpunt en deel daarna opnieuw in.
                ontbreekt=true;
                zaai(e[1].lap,e[2].lap,{e[1].uv[0],e[1].uv[1],e[2].uv[0],e[2].uv[1]});
            }
            derde[i]=c3;
        }
        if(ontbreekt) {
            tripelpunten(ronde+1);
            return;
        }
        for(size_t i=0;i<punten.size();++i) {
            auto& [x,e]=punten[i];
            for(int c:{krommen_[i][0],krommen_[i][1],derde[i]}) voeg_in(snij[c],x,e.data());
        }
        for(auto& kr:kruisingen) {
            knijp(kr.e[0].lap,kr.e[0].uv,kr.e[1].lap,kr.e[1].uv);
            for(int c:{kr.c1,kr.c2}) voeg_in(snij[c],kr.x,kr.e.data(),true);
        }
        if(spoor() && !kruisingen.empty()) std::cerr<<"begrenzing: "<<kruisingen.size()<<" kruisingen in een raakpunt\n";
        for(auto& c:snij) {
            c.knoop.front()=knoop(c.p.front());
            c.knoop.back()=knoop(c.p.back());
            int n=0;
            for(int k:c.knoop) if(k>=0) ++n;
            if(c.dicht && n<4) {
                size_t m=c.x.size()/2;
                if(c.knoop[m]<0) c.knoop[m]=knoop(c.p[m]);
                size_t m2=c.x.size()/4;
                if(c.knoop[m2]<0) c.knoop[m2]=knoop(c.p[m2]);
            }
            c.boog.assign(c.p.size(),0);
            for(size_t k=1;k<c.p.size();++k) {
                double q=0;
                for(int m=0;m<4;++m) q+=(c.x[k][m]-c.x[k-1][m])*(c.x[k][m]-c.x[k-1][m]);
                c.boog[k]=c.boog[k-1]+std::sqrt(q);
            }
            // Naar een ontaard eind (twee lappen die langs hun gedeelde zijde
            // raken) liggen de punten op lijnen evenwijdig aan die zijde, op
            // halverende afstanden: neem daar de booglengte evenredig met de
            // afstand tot de zijde, anders krijgt de ribbe een knik in haar
            // parameter.
            for(int e=0;e<2 && c.a!=c.b;++e) {
                const auto& E=c.eind[e];
                const size_t n=c.x.size();
                if(E.lap<0 || E.raak<=0 || size_t(E.raak)+2>n) continue;
                const int deel=E.lap==c.a?0:1;
                const Lap& L=lap[E.lap];
                auto plek=[&](size_t i){return e?n-1-i:i;};   // i=0 in het eind
                std::vector<double> eps(size_t(E.raak)+1);
                bool stijgt=true;
                for(size_t i=0;i<eps.size();++i) {
                    const X4& y=c.x[plek(i)];
                    eps[i]=std::max(0.,L.binnen(E.zijde,{y[2*deel],y[2*deel+1]}));
                    if(i && !(eps[i]>eps[i-1])) stijgt=false;
                }
                if(!stijgt || !(eps[0]<1e-9)) continue;
                const double B0=c.boog[plek(0)],B1=c.boog[plek(eps.size()-1)];
                for(size_t i=1;i+1<eps.size();++i) c.boog[plek(i)]=B0+(B1-B0)*eps[i]/eps.back();
            }
            if(c.staart.aan) {
                // staart: booglengte evenredig met de scheiding
                auto& st=c.staart;
                st.i0=c.x.size();
                for(size_t k=0;k<c.x.size();++k) if(c.x[k]==st.x0) st.i0=k;
                if(st.i0+2>c.x.size()) weiger("begrenzing: staart van een zwaluwstaart kwijt");
                const double B0=c.boog[st.i0],B1=c.boog.back();
                for(size_t k=st.i0+1;k+1<c.x.size();++k) {
                    double r=st.scheiding(c.x[k]);
                    if(!(r>0 && r<st.r0)) weiger("begrenzing: staart van een zwaluwstaart niet eenduidig");
                    c.boog[k]=B1-(B1-B0)*r/st.r0;
                }
                for(size_t k=st.i0+1;k<c.x.size();++k) if(!(c.boog[k]>c.boog[k-1])) weiger("begrenzing: staart van een zwaluwstaart niet eenduidig");
            }
        }
        if(spoor()) std::cerr<<"begrenzing: "<<punten.size()<<" tripelpunten\n";
    }

    // ------------------------------------------------------------ exacte punten op een kromme
    struct Kaart {
        const Werk* w;
        int c;
        std::shared_ptr<std::map<double,X4>> geheugen=std::make_shared<std::map<double,X4>>();
        // Gladde stukken (glad()): per stuk van de kromme een Chebyshevreeks in s.
        struct Glad {double s0=0,s1=0;std::vector<X4> a;X4 e0{},e1{};};
        std::shared_ptr<std::vector<Glad>> gladde;
        static X4 cheb(const std::vector<X4>& a,double t) {
            X4 b1{0,0,0,0},b2{0,0,0,0};
            for(size_t k=a.size();k-->1;) {
                X4 b0;
                for(int m=0;m<4;++m) b0[m]=2*t*b1[m]-b2[m]+a[k][m];
                b2=b1;b1=b0;
            }
            X4 r;
            for(int m=0;m<4;++m) r[m]=t*b1[m]-b2[m]+a[0][m];
            return r;
        }
        bool glad_x(double s,X4& r) const {
            if(!gladde) return false;
            for(auto& g:*gladde) {
                if(!(s>=g.s0 && s<=g.s1)) continue;
                const double t=std::clamp((2*s-g.s0-g.s1)/(g.s1-g.s0),-1.,1.);
                r=cheb(g.a,t);
                for(int m=0;m<4;++m) r[m]+=.5*(1-t)*g.e0[m]+.5*(1+t)*g.e1[m];
                return true;
            }
            return false;
        }
        // Bij een lap met een keerribbe raken de lappen elkaar naar het eind van de keerribbe (en
        // naar hoeken die een blad, een strook en een eindstand delen), en de vouwende lap drukt
        // daar een richting in de parameters samen: dwars op de kromme
        // bepaalt Newton een punt maar tot op de ruis van de lappen gedeeld door die kleine
        // singuliere waarde (gemeten 6e-10 in de parameters bij een restfout van 1e-14, ook als
        // verschuiving langs de kromme). Elk punt van die wolk ligt even goed op beide lappen,
        // maar de ruis breekt de randintegralen van de meting. Per stuk tussen twee opeenvolgende
        // knopen van de kromme (buiten de veelterm bij een exact eind) wordt de kromme daarom
        // bemonsterd in 17 Chebyshev-Lobatto-punten; is de staart van de reeks (graad 9 tot 16)
        // ruis boven 1e-12, dan geldt de reeks tot graad 8, met een lineaire correctie zodat de
        // knopen exact blijven. Getoetst: elk monster van de gladde kromme ligt op beide lappen
        // (1e-12 S), anders blijft Newton.
        void glad() {
            const Snij& k=w->snij[c];
            const Lap& A=w->lap[k.a];
            const Lap& B=w->lap[k.b];
            if(!w->keerribben || k.naad || k.staart.aan || k.x.size()<2 || k.a==k.b) return;
            const size_t n=k.x.size();
            size_t lo=0,hi=n-1;   // stukken [i, i+1] met lo <= i < hi buiten de veeltermen
            for(int e=0;e<2;++e) if(k.eind[e].veelterm && k.eind[e].raak>0 && size_t(k.eind[e].raak)+2<=n) {
                if(e) hi=n-1-size_t(k.eind[e].raak); else lo=size_t(k.eind[e].raak);
            }
            constexpr int N=16,D=8;
            std::vector<double> cs(N+1);
            for(int j=0;j<=N;++j) cs[size_t(j)]=wis::cos(PI*j/N);
            auto uit=std::make_shared<std::vector<Glad>>();
            int gedaan=0,getoetst=0;
            for(size_t i=lo;i<hi;++i) {
                const double s0=k.boog[i],s1=k.boog[i+1];
                if(!(s1>s0)) continue;
                std::vector<X4> y(N+1);
                for(int j=0;j<=N;++j) {
                    const double t=-cs[size_t(j)];
                    y[size_t(j)]=j==0?k.x[i]:j==N?k.x[i+1]:x(.5*(s0+s1)+.5*(s1-s0)*t);
                }
                std::vector<X4> a(N+1);
                for(int q=0;q<=N;++q) {
                    X4 som{0,0,0,0};
                    for(int j=0;j<=N;++j) {
                        const double wj=(j==0 || j==N)?.5:1;
                        // T_q(-cos(pi j/N)) = cos(pi q (N-j)/N)
                        const int mm=(q*(N-j))%(2*N);
                        const double T=cs[size_t(mm<=N?mm:2*N-mm)];
                        for(int m=0;m<4;++m) som[m]+=wj*y[size_t(j)][m]*T;
                    }
                    const double f=(q==0 || q==N)?1./N:2./N;
                    for(int m=0;m<4;++m) a[size_t(q)][m]=f*som[m];
                }
                double staart=0;
                for(int q=D+1;q<=N;++q) for(int m=0;m<4;++m) staart=std::max(staart,std::abs(a[size_t(q)][m]));
                if(!(staart>1e-12)) continue;
                ++getoetst;
                Glad gl;
                gl.s0=s0;gl.s1=s1;
                gl.a.assign(a.begin(),a.begin()+D+1);
                const X4 f0=cheb(gl.a,-1),f1=cheb(gl.a,1);
                for(int m=0;m<4;++m) {gl.e0[m]=y[0][m]-f0[m];gl.e1[m]=y[size_t(N)][m]-f1[m];}
                bool goed=true;
                for(int j=0;j<=2*N && goed;++j) {
                    const double t=-wis::cos(PI*j/(2*N));
                    X4 r=cheb(gl.a,t);
                    for(int m=0;m<4;++m) r[m]+=.5*(1-t)*gl.e0[m]+.5*(1+t)*gl.e1[m];
                    if(!(norm(A.f({r[0],r[1]})-B.f({r[2],r[3]}))<1e-12*w->S) || !A.bevat({r[0],r[1]},1e-9) || !B.bevat({r[2],r[3]},1e-9)) goed=false;
                }
                if(goed) {uit->push_back(std::move(gl));++gedaan;}
            }
            if(spoor() && getoetst) std::cerr<<"glad: kromme "<<c<<" ("<<k.a<<" x "<<k.b<<") "<<gedaan<<" van "<<getoetst<<" ruisende stukken glad\n";
            if(!uit->empty()) gladde=uit;
        }
        // Tweede afgeleiden van een ingeklemde kubische spline door de knopen
        // (booglengte in de parameters): een gids die twee keer afleidbaar is.
        std::shared_ptr<std::vector<X4>> M;
        void gids() {
            const Snij& k=w->snij[c];
            const Lap& A=w->lap[k.a];
            const Lap& B=w->lap[k.b];
            const size_t n=k.x.size();
            if(n<2 || k.naad) return;
            const auto& s=k.boog;
            for(size_t j=0;j+1<n;++j) if(!(s[j+1]-s[j]>1e-12)) return;
            X4 d0=raaklijn(k,A,B,0),d1=raaklijn(k,A,B,n-1);
            auto richt=[&](X4& d,size_t a,size_t b) {
                double tt=0;
                for(int m=0;m<4;++m) tt+=d[m]*(k.x[b][m]-k.x[a][m]);
                if(tt<0) for(auto& q:d) q=-q;
            };
            richt(d0,0,1);
            richt(d1,n-2,n-1);
            // tridiagonaal stelsel (Thomas)
            std::vector<double> a(n),b(n),cc(n);
            std::vector<X4> r(n);
            for(size_t j=0;j<n;++j) {
                double hl=j>0?s[j]-s[j-1]:0,hr=j+1<n?s[j+1]-s[j]:0;
                a[j]=hl;cc[j]=hr;b[j]=2*(hl+hr);
                for(int m=0;m<4;++m) {
                    double rechts=j+1<n?(k.x[j+1][m]-k.x[j][m])/hr:d1[m];
                    double links=j>0?(k.x[j][m]-k.x[j-1][m])/hl:d0[m];
                    r[j][m]=6*(rechts-links);
                }
            }
            for(size_t j=1;j<n;++j) {
                double f=a[j]/b[j-1];
                b[j]-=f*cc[j-1];
                for(int m=0;m<4;++m) r[j][m]-=f*r[j-1][m];
            }
            auto uit=std::make_shared<std::vector<X4>>(n);
            for(size_t j=n;j-->0;) for(int m=0;m<4;++m)
                (*uit)[j][m]=(r[j][m]-(j+1<n?cc[j]*(*uit)[j+1][m]:0))/b[j];
            M=uit;
        }
        // Raaklijn (parameters per booglengte) in knoop j. Waar de lappen bijna
        // raken of in een hoek samenkomen is de exacte raaklijn onbetrouwbaar:
        // dan de afgeleide van de parabool door drie opeenvolgende knopen.
        X4 raaklijn(const Snij& k,const Lap& A,const Lap& B,size_t j) const {
            const size_t n=k.x.size();
            X4 fd{0,0,0,0};
            const auto& s=k.boog;
            if(n==2) {
                double h=s[1]-s[0];
                for(int m=0;m<4;++m) fd[m]=(k.x[1][m]-k.x[0][m])/h;
            } else {
                size_t i=std::clamp<size_t>(j,1,n-2);
                double h1=s[i]-s[i-1],h2=s[i+1]-s[i];
                double a,b,c;
                if(!(h1>1e-13) || !(h2>1e-13)) {
                    size_t p=j>0?j-1:j,q=j+1<n?j+1:j;
                    double h=std::max(s[q]-s[p],1e-300);
                    for(int m=0;m<4;++m) fd[m]=(k.x[q][m]-k.x[p][m])/h;
                    a=b=c=0;
                    i=0;
                }
                else if(j==i) {a=-h2/(h1*(h1+h2));b=(h2-h1)/(h1*h2);c=h1/(h2*(h1+h2));}
                else if(j<i) {a=-(2*h1+h2)/(h1*(h1+h2));b=(h1+h2)/(h1*h2);c=-h1/(h2*(h1+h2));}
                else {a=h2/(h1*(h1+h2));b=-(h1+h2)/(h1*h2);c=(h1+2*h2)/(h2*(h1+h2));}
                if(i>0) for(int m=0;m<4;++m) fd[m]=a*k.x[i-1][m]+b*k.x[i][m]+c*k.x[i+1][m];
            }
            X4 t;
            if(!w->raak(A,B,k.x[j],t)) return fd;
            {
                double n=std::sqrt(t[0]*t[0]+t[1]*t[1]+t[2]*t[2]+t[3]*t[3]);
                for(auto& q:t) q/=n;
            }
            double tf=0,tt=0,ff=0;
            for(int m=0;m<4;++m) {tf+=t[m]*fd[m];tt+=t[m]*t[m];ff+=fd[m]*fd[m];}
            if(tf<0) {for(auto& q:t) q=-q;tf=-tf;}
            if(!(tf>.95*std::sqrt(tt*ff))) return fd;
            return t;
        }
        // Naar een ontaard eind (twee lappen die langs hun gedeelde zijde raken)
        // is het stelsel slecht geconditioneerd: Newton kan daar langs de kromme
        // verschuiven. Ligt de gids op de dichte stukken al op de kromme, dan geldt
        // die voor het hele stuk.
        bool gids_exact(const Snij& k,const Lap& A,const Lap& B,size_t j,double l,X4& r) const {
            if(!M) return false;
            const size_t n=k.x.size();
            bool dicht=(k.eind[1].raak>0 && j+1+size_t(k.eind[1].raak)>=n) || (k.eind[0].raak>0 && j<size_t(k.eind[0].raak));
            if(!dicht) return false;
            const auto& Q=*M;
            const double h=k.boog[j+1]-k.boog[j];
            auto gids=[&](double t) {
                double Aa=1-t,Bb=t;
                X4 x0;
                for(int m=0;m<4;++m) x0[m]=Aa*k.x[j][m]+Bb*k.x[j+1][m]+((Aa*Aa*Aa-Aa)*Q[j][m]+(Bb*Bb*Bb-Bb)*Q[j+1][m])*h*h/6;
                return x0;
            };
            for(double t:{.25,.5,.75}) {
                X4 x0=gids(t);
                if(!(norm(A.f({x0[0],x0[1]})-B.f({x0[2],x0[3]}))<1e-11*w->S)) return false;
            }
            r=gids(l);
            return true;
        }
        // Tussen een exact eind en zijn dichte stukken (eind.veelterm): Lagrange in de
        // afstand tot de zijde; de booglengte is daar evenredig met die afstand.
        bool veelterm_eind(const Snij& k,double s,X4& r) const {
            if(k.a==k.b) return false;
            const size_t n=k.x.size();
            for(int e=0;e<2;++e) {
                const auto& E=k.eind[e];
                if(!E.veelterm || E.raak<=0 || size_t(E.raak)+2>n) continue;
                const size_t m=size_t(E.raak);
                auto plek=[&](size_t i){return e?n-1-i:i;};   // i=0 in het eind
                const double B0=k.boog[plek(0)],B1=k.boog[plek(m)];
                if(e?!(s>=B1):!(s<=B1)) continue;
                const int deel=E.lap==k.a?0:1;
                const Lap& L=w->lap[E.lap];
                std::vector<double> eps(m+1,0.);
                std::vector<X4> y(m+1);
                for(size_t i=0;i<=m;++i) {
                    y[i]=k.x[plek(i)];
                    if(i) eps[i]=L.binnen(E.zijde,{y[i][2*deel],y[i][2*deel+1]});
                }
                r=lagrange(eps,y,eps[m]*(s-B0)/(B1-B0));
                return true;
            }
            return false;
        }
        X4 x(double s) const {
            {X4 r;if(glad_x(s,r)) return r;}
            auto it=geheugen->find(s);
            if(it!=geheugen->end()) return it->second;
            const Snij& k=w->snij[c];
            const Lap& A=w->lap[k.a];
            const Lap& B=w->lap[k.b];
            size_t j=std::upper_bound(k.boog.begin(),k.boog.end(),s)-k.boog.begin();
            j=std::clamp<size_t>(j,1,k.boog.size()-1)-1;
            double l=(s-k.boog[j])/std::max(k.boog[j+1]-k.boog[j],1e-300);
            X4 r;
            if(l<=0 && s==k.boog[j]) r=k.x[j];
            else if(l>=1 && s==k.boog[j+1]) r=k.x[j+1];
            else if(k.naad) for(int m=0;m<4;++m) r[m]=k.x[j][m]+l*(k.x[j+1][m]-k.x[j][m]);
            else if(veelterm_eind(k,s,r)) {}
            else if(k.staart.aan && j>=k.staart.i0) {
                const auto& st=k.staart;
                const double B0=k.boog[st.i0],B1=k.boog.back();
                r=st.punt(st.r0*(B1-s)/(B1-B0));
            }
            else if(gids_exact(k,A,B,j,l,r)) {}
            else {
                // Hermite in de ruimte, dan Newton op het loodvlak.
                double h=k.boog[j+1]-k.boog[j];
                X4 dir;
                for(int m=0;m<4;++m) dir[m]=k.x[j+1][m]-k.x[j][m];
                X4 x0,t;
                if(M) {
                    const auto& Q=*M;
                    double Aa=1-l,Bb=l;
                    for(int m=0;m<4;++m) {
                        x0[m]=Aa*k.x[j][m]+Bb*k.x[j+1][m]+((Aa*Aa*Aa-Aa)*Q[j][m]+(Bb*Bb*Bb-Bb)*Q[j+1][m])*h*h/6;
                        t[m]=dir[m]/h-(3*Aa*Aa-1)/6*h*Q[j][m]+(3*Bb*Bb-1)/6*h*Q[j+1][m];
                    }
                } else {
                    X4 t0=raaklijn(k,A,B,j),t1=raaklijn(k,A,B,j+1);
                    double tt=0;
                    for(int m=0;m<4;++m) tt+=t0[m]*dir[m];
                    if(tt<0) for(auto& q:t0) q=-q;
                    tt=0;
                    for(int m=0;m<4;++m) tt+=t1[m]*dir[m];
                    if(tt<0) for(auto& q:t1) q=-q;
                    double h00=2*l*l*l-3*l*l+1,h10=l*l*l-2*l*l+l,h01=-2*l*l*l+3*l*l,h11=l*l*l-l*l;
                    double d00=6*l*l-6*l,d10=3*l*l-4*l+1,d01=-6*l*l+6*l,d11=3*l*l-2*l;
                    for(int m=0;m<4;++m) {
                        x0[m]=h00*k.x[j][m]+h*h10*t0[m]+h01*k.x[j+1][m]+h*h11*t1[m];
                        t[m]=(d00*k.x[j][m]+h*d10*t0[m]+d01*k.x[j+1][m]+h*d11*t1[m])/h;
                    }
                }
                double c0=0;
                for(int m=0;m<4;++m) c0+=t[m]*x0[m];
                r=x0;
                bool gelukt=w->newton(A,B,r,t,c0);
                if(!gelukt) {r=x0;gelukt=w->newton_lm(A,B,r,t,c0);}
                // Bij een ontaard stelsel (een vouw op de rand) kan Newton naar een
                // andere tak lopen; ligt de gids zelf op de kromme, dan geldt die.
                auto gids_goed=[&]{
                    return norm(A.f({x0[0],x0[1]})-B.f({x0[2],x0[3]}))<1e-9*w->S && A.bevat({x0[0],x0[1]},1e-9) && B.bevat({x0[2],x0[3]},1e-9);
                };
                if(gelukt && !(A.bevat({r[0],r[1]},1e-7) && B.bevat({r[2],r[3]},1e-7)) && gids_goed()) r=x0;
                if(!gelukt && gids_goed()) {r=x0;gelukt=true;}
                if(!gelukt) {
                    if(spoor()) std::cerr<<"geen punt kromme "<<c<<" ("<<k.a<<" "<<A.k->naam<<" x "<<k.b<<" "<<B.k->naam<<") s="<<s<<" j="<<j<<"/"<<k.x.size()
                                         <<" x0="<<x0[0]<<","<<x0[1]<<","<<x0[2]<<","<<x0[3]<<" knopen "<<k.x[j][0]<<","<<k.x[j][1]<<","<<k.x[j][2]<<","<<k.x[j][3]
                                         <<" / "<<k.x[j+1][0]<<","<<k.x[j+1][1]<<","<<k.x[j+1][2]<<","<<k.x[j+1][3]<<"\n";
                    weiger("begrenzing: punt op een snijkromme niet op te lossen");
                }
                double sprong=0,koorde=0;
                for(int m=0;m<4;++m) {sprong+=(r[m]-x0[m])*(r[m]-x0[m]);koorde+=dir[m]*dir[m];}
                // Bij een pool of een bijna rakend paar is de plaats in de parameters
                // slecht bepaald: beoordeel de sprong dan in de ruimte.
                bool ruimte=norm(A.f({r[0],r[1]})-A.f({x0[0],x0[1]}))<.25*norm(k.p[j+1]-k.p[j]);
                // Ligt de gids zelf op beide lappen (bij een pool waar beide lappen
                // ontaarden), dan geldt de gids.
                if(sprong>.0625*koorde+1e-20 && !ruimte && gids_goed()) r=x0;
                else if(sprong>.0625*koorde+1e-20 && !ruimte) {
                    if(spoor()) std::cerr<<"sprong kromme "<<c<<" ("<<k.a<<" "<<A.k->naam<<" x "<<k.b<<" "<<B.k->naam<<") s="<<s<<" j="<<j<<"/"<<k.x.size()
                                         <<" sprong "<<std::sqrt(sprong)<<" koorde "<<std::sqrt(koorde)<<" x0="<<x0[0]<<","<<x0[1]<<","<<x0[2]<<","<<x0[3]<<" r="<<r[0]<<","<<r[1]<<","<<r[2]<<","<<r[3]<<"\n";
                    weiger("begrenzing: punt op een snijkromme springt naar een andere tak");
                }
            }
            geheugen->emplace(s,r);
            return r;
        }
    };

    // ------------------------------------------------------------ gebieden
    struct Rand {
        int van,naar;              // knopen in de graaf van de lap
        std::vector<V2> uv;        // veelhoek in de parameters
        int soort;                 // 0 zijde, 1 kromme
        int zijde=-1;double s0=0,s1=0;
        int c=-1,deel=0;double b0=0,b1=0;   // kromme met booglengtes
        double hoek=0;             // vertrekrichting
    };

    void gebieden(Schil& schil) {
        // knopen per zijde
        std::map<std::pair<int,int>,std::vector<std::pair<double,int>>> opzijde;
        for(auto& c:snij) for(int e=0;e<2;++e) {
            if(c.dicht || c.eind[e].lap<0) continue;
            int vid=c.knoop[e?c.x.size()-1:0];
            opzijde[{c.eind[e].lap,c.eind[e].zijde}].push_back({c.eind[e].s,vid});
            // Een kromme die door een kruising van twee lapgrenzen gaat, verlaat ook de
            // andere lap: het eind ligt dan ook op een zijde daarvan (welke lap het
            // volgen eerst verlaat, hangt anders af van waar het volgen begon).
            if(c.a==c.b || (c.eind[e].lap!=c.a && c.eind[e].lap!=c.b)) continue;
            const int o=c.eind[e].lap==c.a?c.b:c.a,d=o==c.a?0:1;
            const X4& x=c.x[e?c.x.size()-1:0];
            const V2 uv{x[2*d],x[2*d+1]};
            for(int z=0;z<lap[o].n();++z) {
                if(lap[o].pool[z] || !(std::abs(lap[o].binnen(z,uv))<1e-7) || !lap[o].bevat(uv,1e-7)) continue;
                auto pr=projecteer(lap[o],z,knopen[vid]);
                if(pr.second<1e-8*S) opzijde[{o,z}].push_back({pr.first,vid});
            }
        }
        // vereniging met de gedeelde zijde van de buurlap
        auto kopie=opzijde;
        for(auto& [sl,lijst]:kopie) {
            auto it=buur.find(sl);
            if(it==buur.end()) continue;
            auto [b,zb]=it->second;
            for(auto [s,vid]:lijst) {
                auto pr=projecteer(lap[b],zb,knopen[vid]);
                if(pr.second>1e-8*S) pr=projecteer_overal(lap[b],zb,knopen[vid]);
                if(pr.second>1e-8*S) weiger("begrenzing: knoop niet op de gedeelde zijde");
                opzijde[{b,zb}].push_back({pr.first,vid});
            }
        }
        int behouden=0,totaal=0;
        for(int l=0;l<int(lap.size());++l) {
            auto& L=lap[l];
            if(L.weg) continue;
            const int n=L.n();
            std::vector<int> hoekid(n);
            for(int z=0;z<n;++z) hoekid[z]=knoop(L.hoek3[z]);
            struct Knoop {V2 uv;int vid;};
            std::vector<Knoop> kn;
            auto knoopid=[&](V2 uv,int vid) {
                for(int i=0;i<int(kn.size());++i) if(kn[i].vid==vid && lengte2(min2(kn[i].uv,uv))<1e-7) return i;
                kn.push_back({uv,vid});
                return int(kn.size())-1;
            };
            std::vector<Rand> randen;
            for(int z=0;z<n;++z) {
                std::vector<std::pair<double,int>> r={{0.,hoekid[z]},{1.,hoekid[(z+1)%n]}};
                auto it=opzijde.find({l,z});
                if(it!=opzijde.end()) for(auto q:it->second) if(q.first>1e-12 && q.first<1-1e-12) r.push_back(q);
                std::stable_sort(r.begin(),r.end());
                std::vector<std::pair<double,int>> u;
                // Twee knopen op dezelfde plaats in de ruimte, met een kort stuk zijde ertussen,
                // zijn een knoop (anders een ribbe zonder lengte); een hoek van het domein gaat voor.
                auto kort=[&](double s0,double s1) {
                    if(s1-s0<=1e-9) return true;
                    if(s1-s0>1e-3) return false;
                    return norm(L.f(L.zijde(z,.5*(s0+s1)))-L.f(L.zijde(z,s0)))<1e-9*S;
                };
                for(auto q:r) {
                    if(u.empty() || q.second!=u.back().second || !kort(u.back().first,q.first)) u.push_back(q);
                    else if(q.first==1.) u.back().first=1.;
                }
                for(size_t i=0;i+1<u.size();++i) {
                    Rand e;
                    e.soort=0;e.zijde=z;e.s0=u[i].first;e.s1=u[i+1].first;
                    V2 a=L.zijde(z,e.s0),b=L.zijde(z,e.s1);
                    e.van=knoopid(a,u[i].second);
                    e.naar=knoopid(b,u[i+1].second);
                    e.uv={a,b};
                    V2 d=min2(b,a);
                    e.hoek=wis::atan2(d[1],d[0]);
                    randen.push_back(e);
                }
            }
            for(int c=0;c<int(snij.size());++c) for(int d=0;d<2;++d) {
                auto& k=snij[c];
                if((d?k.b:k.a)!=l || (d && k.naad)) continue;
                size_t i0=0;
                for(size_t i=1;i<k.x.size();++i) {
                    if(k.knoop[i]<0) continue;
                    Rand e;
                    e.soort=1;e.c=c;e.deel=d;e.b0=k.boog[i0];e.b1=k.boog[i];
                    for(size_t j=i0;j<=i;++j) e.uv.push_back({k.x[j][2*d],k.x[j][2*d+1]});
                    e.van=knoopid(e.uv.front(),k.knoop[i0]);
                    e.naar=knoopid(e.uv.back(),k.knoop[i]);
                    randen.push_back(e);
                    i0=i;
                }
            }
            // Vertrekrichtingen langs de veelhoek in de parameters. In een
            // hoek waar twee lappen raken is de exacte raaklijn onbepaald.
            auto richting=[](std::vector<V2> p) {
                double tot=0;
                for(size_t j=1;j<p.size();++j) tot+=lengte2(min2(p[j],p[j-1]));
                double d=std::min(1e-3,.3*tot);
                V2 r=min2(p.back(),p[0]);
                for(size_t j=1;j<p.size();++j) if(lengte2(min2(p[j],p[0]))>=d) {r=min2(p[j],p[0]);break;}
                return wis::atan2(r[1],r[0]);
            };
            for(auto& e:randen) if(e.soort==1) e.hoek=richting(e.uv);
            int m=int(randen.size());
            std::vector<std::vector<std::pair<double,int>>> rond(kn.size());
            auto terughoek=[&](const Rand& e) {
                if(e.soort==0) return e.hoek+PI;
                auto p=e.uv;
                std::reverse(p.begin(),p.end());
                return richting(p);
            };
            for(int i=0;i<m;++i) {
                rond[randen[i].van].push_back({randen[i].hoek,2*i});
                rond[randen[i].naar].push_back({terughoek(randen[i]),2*i+1});
            }
            for(auto& r:rond) {
                for(auto& q:r) q.first=std::remainder(q.first,2*PI);
                std::stable_sort(r.begin(),r.end());
            }
            auto doel=[&](int h){return h%2?randen[h/2].van:randen[h/2].naar;};
            auto volgende=[&](int h) {
                int w=doel(h),tw=h^1;
                auto& r=rond[w];
                for(size_t i=0;i<r.size();++i) if(r[i].second==tw) return r[(i+r.size()-1)%r.size()].second;
                weiger("begrenzing: halve rand niet rond zijn knoop");
            };
            auto lijn=[&](int h) {
                auto p=randen[h/2].uv;
                if(h%2) std::reverse(p.begin(),p.end());
                return p;
            };
            std::vector<bool> gezien(2*m,false);
            struct Cyclus {std::vector<int> h;double opp;std::vector<V2> veel;};
            std::vector<Cyclus> cycli;
            for(int h=0;h<2*m;++h) {
                if(gezien[h]) continue;
                Cyclus c;
                int g=h;
                for(int n_=0;n_<4*m+4 && !gezien[g];++n_) {
                    gezien[g]=true;
                    c.h.push_back(g);
                    auto p=lijn(g);
                    c.veel.insert(c.veel.end(),p.begin(),p.end()-1);
                    g=volgende(g);
                }
                if(g!=h) weiger("begrenzing: open cyclus in de indeling");
                c.opp=0;
                for(size_t i=0;i<c.veel.size();++i) c.opp+=kr2(c.veel[i],c.veel[(i+1)%c.veel.size()]);
                c.opp/=2;
                cycli.push_back(std::move(c));
            }
            auto binnenin=[](const std::vector<V2>& v,V2 p) {
                bool in=false;
                for(size_t i=0,j=v.size()-1;i<v.size();j=i++) {
                    if(((v[i][1]>p[1])!=(v[j][1]>p[1])) &&
                       p[0]<(v[j][0]-v[i][0])*(p[1]-v[i][1])/(v[j][1]-v[i][1])+v[i][0]) in=!in;
                }
                return in;
            };
            double domopp=0;
            for(int i=0;i<n;++i) domopp+=kr2(L.dom[i],L.dom[(i+1)%n]);
            domopp/=2;
            std::vector<int> pos,neg;
            int buiten=-1;
            for(int i=0;i<int(cycli.size());++i) {
                if(cycli[i].opp>0) pos.push_back(i);
                else if(std::abs(cycli[i].opp+domopp)<1e-9*domopp && buiten<0) buiten=i;
                else neg.push_back(i);
            }
            if(buiten<0) {
                if(spoor()) {
                    std::cerr<<"lap "<<l<<" "<<L.k->naam<<" domein "<<domopp<<" cycli:";
                    for(auto& c:cycli) std::cerr<<" "<<c.opp<<"("<<c.h.size()<<")";
                    std::cerr<<"\n";
                    for(auto& e:randen) std::cerr<<"  rand "<<e.soort<<" "<<e.van<<"->"<<e.naar<<" uv "<<e.uv.front()[0]<<","<<e.uv.front()[1]<<" -> "<<e.uv.back()[0]<<","<<e.uv.back()[1]<<"\n";
                }
                weiger("begrenzing: buitenrand van het domein niet gevonden");
            }
            std::vector<std::vector<int>> gaten(cycli.size());
            for(int g:neg) {
                int best=-1;
                for(int p:pos) if(binnenin(cycli[p].veel,cycli[g].veel[0]) &&
                                  (best<0 || cycli[p].opp<cycli[best].opp)) best=p;
                if(best<0) weiger("begrenzing: gat zonder omringend gebied");
                gaten[best].push_back(g);
            }
            for(int p:pos) {
                ++totaal;
                // binnenpunt zo ver mogelijk van de rand
                auto& c=cycli[p];
                V2 lo=c.veel[0],hi=lo;
                for(auto q:c.veel) for(int k=0;k<2;++k) {lo[k]=std::min(lo[k],q[k]);hi[k]=std::max(hi[k],q[k]);}
                std::vector<const std::vector<V2>*> alle{&c.veel};
                for(int g:gaten[p]) alle.push_back(&cycli[g].veel);
                auto afstand=[&](V2 q) {
                    double d=1e300;
                    for(auto v:alle) for(size_t i=0;i<v->size();++i) {
                        V2 a=(*v)[i],b=(*v)[(i+1)%v->size()],e=min2(b,a);
                        double t=std::clamp(in2(min2(q,a),e)/std::max(in2(e,e),1e-300),0.,1.);
                        d=std::min(d,lengte2(min2(q,plus2(a,maal2(t,e)))));
                    }
                    return d;
                };
                std::vector<std::pair<double,V2>> kandidaten;
                constexpr int N=24;
                for(int i=0;i<N;++i) for(int j=0;j<N;++j) {
                    V2 q{lo[0]+(hi[0]-lo[0])*(i+.5)/N,lo[1]+(hi[1]-lo[1])*(j+.5)/N};
                    if(!binnenin(c.veel,q)) continue;
                    bool gat=false;
                    for(int g:gaten[p]) if(binnenin(cycli[g].veel,q)) gat=true;
                    if(gat) continue;
                    kandidaten.push_back({afstand(q),q});
                }
                if(kandidaten.empty()) {
                    // Dun gebied: een punt binnen de veelhoek via de bolle hoek met
                    // de kleinste u en het dichtstbijzijnde hoekpunt in zijn driehoek.
                    const auto& v=c.veel;
                    const size_t n=v.size();
                    size_t i0=0;
                    for(size_t i=1;i<n;++i) if(v[i][0]<v[i0][0] || (v[i][0]==v[i0][0] && v[i][1]<v[i0][1])) i0=i;
                    V2 P=v[i0],A=v[(i0+n-1)%n],B=v[(i0+1)%n];
                    auto in_drie=[&](V2 q) {
                        double d1=kr2(min2(P,A),min2(q,A)),d2=kr2(min2(B,P),min2(q,P)),d3=kr2(min2(A,B),min2(q,B));
                        return (d1>0 && d2>0 && d3>0) || (d1<0 && d2<0 && d3<0);
                    };
                    int beste=-1;
                    double bd=1e300;
                    for(size_t i=0;i<n;++i) {
                        if(i==i0 || i==(i0+1)%n || i==(i0+n-1)%n || !in_drie(v[i])) continue;
                        double dd=lengte2(min2(v[i],P));
                        if(dd<bd){bd=dd;beste=int(i);}
                    }
                    V2 q=beste<0?maal2(1./3,plus2(P,plus2(A,B))):maal2(.5,plus2(P,v[beste]));
                    bool gat=false;
                    for(int g:gaten[p]) if(binnenin(cycli[g].veel,q)) gat=true;
                    if(!gat && binnenin(v,q)) kandidaten.push_back({afstand(q),q});
                }
                std::stable_sort(kandidaten.begin(),kandidaten.end(),[](auto& a,auto& b){return a.first>b.first;});
                int keus=0;
                for(size_t i=0;i<kandidaten.size() && i<8 && !keus;++i) keus=opdracht.kies(L.f(kandidaten[i].second),L.k->deel);
                if(!keus) keus=over_zijde(l,randen,c.h);
                if(!keus) {
                    if(spoor()) {
                        std::cerr<<"gebied lap "<<l<<" "<<L.k->naam<<" kandidaten "<<kandidaten.size()<<" opp "<<c.opp<<" lo "<<lo[0]<<","<<lo[1]<<" hi "<<hi[0]<<","<<hi[1];
                        if(!kandidaten.empty()) {V3 q=L.f(kandidaten[0].second);std::cerr<<" x "<<q[0]<<","<<q[1]<<","<<q[2]<<" afst "<<kandidaten[0].first;}
                        std::cerr<<"\n";
                    }
                    weiger("begrenzing: gebied niet in of uit te delen");
                }
                if(keus<0) continue;
                ++behouden;
                bool omkeren=false;
                if(L.k->buiten) {
                    // zin van het gebied: du x dv tegen de normaal naar buiten
                    double beste=0;
                    for(size_t i=0;i<kandidaten.size() && i<8;++i) {
                        V2 q=kandidaten[i].second;
                        V3 x3,fu,fv;
                        L.afg(q,x3,fu,fv);
                        V3 nn=kruis(fu,fv),bb=L.k->buiten(q[0],q[1]);
                        double z=dot(nn,bb)/std::max(norm(nn)*norm(bb),1e-300);
                        if(std::abs(z)>std::abs(beste)) beste=z;
                    }
                    if(!(std::abs(beste)>.05)) weiger("begrenzing: zin van een gebied op een vouw niet te bepalen");
                    omkeren=beste<0;
                }
                maak_vlak(schil,l,randen,c.h,gaten[p],cycli,omkeren);
                herkomst.push_back(l);
            }
        }
        if(spoor()) std::cerr<<"begrenzing: "<<behouden<<" van "<<totaal<<" gebieden behouden\n";
    }

    // Een dun gebied dat de keuzefunctie niet beslist (alle proefpunten in de twijfelband, bv.
    // tussen een gedeelde zijde en een bijna rakende kromme langs die zijde): over een gedeelde
    // zijde loopt de rand van het resultaat door, dus het gebied aan de overkant van een stuk
    // zijde van dit gebied heeft dezelfde uitspraak (anders zou dat stuk zijde een vrije ribbe
    // zijn). Het punt aan de overkant ligt op een loodlijn op de zijde van de buurlap, voor de
    // eerste kromme van die lap; geprobeerd op 1/2, 1/4, 3/4 ... van dat stuk.
    template<class R> int over_zijde(int l,const R& randen,const std::vector<int>& lus) {
        for(int h:lus) {
            const auto& e=randen[h/2];
            if(e.soort!=0 || !(std::abs(e.s1-e.s0)>1e-9)) continue;
            auto it=buur.find({l,e.zijde});
            if(it==buur.end()) continue;
            const auto [nl,nz]=it->second;
            const Lap& N=lap[nl];
            if(N.weg) continue;
            const V3 p=lap[l].f(lap[l].zijde(e.zijde,.5*(e.s0+e.s1)));
            const auto pr=projecteer(N,nz,p);
            if(!(pr.second<1e-8*S)) continue;
            const V2 a=N.zijde(nz,pr.first);
            const V2 d=min2(N.dom[(nz+1)%N.n()],N.dom[nz]);
            const V2 in=maal2(1/lengte2(d),V2{-d[1],d[0]});
            // vrij stuk van de loodlijn: tot de eerste kromme of zijde van de buurlap
            double t=1;
            for(int i=1;i<=64;++i) {
                const V2 q=plus2(a,maal2(i/64.,in));
                if(!N.bevat(q,0) || verklaard(nl,a,q)) {t=(i-1)/64.;break;}
            }
            if(!(t>0)) continue;
            for(double f:{.5,.25,.75,.125,.375,.625,.875}) {
                const int k=opdracht.kies(N.f(plus2(a,maal2(f*t,in))),N.k->deel);
                if(k) {
                    if(spoor()) std::cerr<<"gebied lap "<<l<<" "<<lap[l].k->naam<<": uitspraak "<<k<<" van lap "<<nl<<" over zijde "<<e.zijde<<"\n";
                    return k;
                }
            }
        }
        return 0;
    }

    template<class R,class C>
    void maak_vlak(Schil& schil,int l,const R& randen,const std::vector<int>& buitenrand,
                   const std::vector<int>& gat,const C& cycli,bool omkeren=false) {
        const Lap& L=lap[l];
        auto houd=shared_from_this();
        bool om=opdracht.keer[L.k->deel]!=omkeren;
        std::vector<std::vector<int>> lussen{buitenrand};
        for(int g:gat) lussen.push_back(cycli[g].h);
        // omhullende rechthoek in de parameters
        V2 lo{1e300,1e300},hi{-1e300,-1e300};
        for(auto& lus:lussen) for(int h:lus) for(auto q:randen[h/2].uv)
            for(int k=0;k<2;++k){lo[k]=std::min(lo[k],q[k]);hi[k]=std::max(hi[k],q[k]);}
        const bool plat=L.k->d.type=="plane";
        if(!plat) {
            for(int k=0;k<2;++k) {
                double m=.02*(hi[k]-lo[k])+1e-6;
                lo[k]-=m;hi[k]+=m;
                if(L.vierkant) {lo[k]=std::max(lo[k],0.);hi[k]=std::min(hi[k],1.);}
            }
        }
        auto naar_drager=[=](V2 p) {
            V2 q{(p[0]-lo[0])/(hi[0]-lo[0]),(p[1]-lo[1])/(hi[1]-lo[1])};
            if(om) q[0]=1-q[0];
            return q;
        };
        if(spoor()) {
            std::cerr<<"vlak uit lap "<<l<<":";
            for(auto& lus:lussen) {
                std::cerr<<" [";
                for(int h:lus) {
                    const Rand& e=randen[h/2];
                    V2 q=h%2?e.uv.back():e.uv.front();
                    V3 p=L.f(q);
                    if(e.soort==0) std::cerr<<" z"<<e.zijde; else std::cerr<<" k"<<e.c;
                    std::cerr<<(h%2?"-":"+")<<(e.soort?(e.deel?"d1":"d0"):"")<<"@"<<p[0]<<","<<p[1]<<","<<p[2]<<"/uv"<<q[0]<<","<<q[1];
                }
                std::cerr<<" ]";
            }
            std::cerr<<"\n";
        }
        std::vector<Lus> l3;
        std::vector<std::vector<std::function<V2(double)>>> luv;
        for(auto& lus:lussen) {
            Lus a;
            std::vector<std::function<V2(double)>> b;
            for(int h:lus) {
                const Rand& e=randen[h/2];
                bool terug=h%2;
                Kromme k3;
                std::function<V2(double)> kuv;
                if(e.soort==0) {
                    const Lap* P=&L;
                    int z=e.zijde;
                    double s0=e.s0,s1=e.s1;
                    if(terug) std::swap(s0,s1);
                    k3=[P,z,s0,s1,houd](double t){return P->f(P->zijde(z,s0+t*(s1-s0)));};
                    kuv=[P,z,s0,s1,naar_drager](double t){return naar_drager(P->zijde(z,s0+t*(s1-s0)));};
                } else {
                    auto kaart=kaarten.at(e.c);
                    double b0=e.b0,b1=e.b1;
                    if(terug) std::swap(b0,b1);
                    int d=e.deel;
                    const Lap* A=&lap[snij[e.c].a];
                    // In de einden precies de booglengte van de knoop (b0 + (b1 - b0) is niet altijd b1):
                    // in een raakpunt is het stelsel singulier en zou Newton er net naast landen.
                    k3=[kaart,b0,b1,A,houd](double t){X4 x=kaart.x(t>=1?b1:b0+t*(b1-b0));return A->f({x[0],x[1]});};
                    kuv=[kaart,b0,b1,d,naar_drager](double t){X4 x=kaart.x(t>=1?b1:b0+t*(b1-b0));return naar_drager({x[2*d],x[2*d+1]});};
                }
                a.push_back(k3);
                b.push_back(kuv);
            }
            if(om) {
                a=om_lus(a);
                std::reverse(b.begin(),b.end());
                for(auto& f:b) {auto g=f;f=[g](double t){return g(1-t);};}
            }
            l3.push_back(std::move(a));
            luv.push_back(std::move(b));
        }
        if(plat) {
            Drager d=L.k->d;
            if(om) d.as=-1*d.as;
            Lus buiten=l3[0];
            std::vector<Lus> gaten(l3.begin()+1,l3.end());
            schil.trim(d,true,buiten,gaten);
        } else {
            const Lap* P=&L;
            Veld g=[P,lo,hi,om,houd](double s,double r) {
                if(om) s=1-s;
                return P->f({lo[0]+s*(hi[0]-lo[0]),lo[1]+r*(hi[1]-lo[1])});
            };
            schil.vrij(g,l3,luv);
            schil.vlakken.back().regeltoets=true;
            if(auto it=spitsen.find(l);it!=spitsen.end())
                for(V2 q:it->second) schil.vlakken.back().spits.push_back(naar_drager(q));
            if(L.k->keerribbe) {
                // Bevat de drager (de omhullende rechthoek met marge) een stuk van de vouw, dan
                // vraagt het vlak een eigen drager (veegeigen.cpp): een lezer die de randen op de
                // drager terugzoekt, vindt ze anders ook op de teruggevouwen kant.
                bool plus=false,min=false;
                for(int i=0;i<=24;++i) for(int j=0;j<=24;++j) {
                    const V2 q{lo[0]+(hi[0]-lo[0])*i/24.,lo[1]+(hi[1]-lo[1])*j/24.};
                    const double z=zin(L,q,{0,0,0});
                    if(z>0) plus=true; else if(z<0) min=true;
                }
                schil.vlakken.back().vouw=plus && min;
            }
            if(L.k->buiten) {
                const Kandidaat* K=L.k;
                const bool tegen=opdracht.keer[L.k->deel];
                schil.vlakken.back().normaal=[K,lo,hi,om,tegen,houd](double s,double r) {
                    if(om) s=1-s;
                    V3 n=K->buiten(lo[0]+s*(hi[0]-lo[0]),lo[1]+r*(hi[1]-lo[1]));
                    return tegen?-1*n:n;
                };
            }
        }
    }
    static Lus om_lus(const Lus& l) {return om(l);}

    std::vector<Kaart> kaarten;
    std::vector<int> herkomst;
};
}

void spitsen(Schil&,size_t,double);  // veegspits.cpp
int eigen_dragers(Schil&,size_t);    // veegeigen.cpp
int knopen_los(Schil&,size_t);       // veegknoop.cpp

void begrens(Schil& s,const Begrenzing& o) {
    // De ribben en vlakken van de schil verwijzen naar de lappen en
    // snijkrommen. Het werk blijft bestaan zolang de schil het gebruikt.
    auto p=std::make_shared<Werk>(o);
    auto& w=*p;
    w.lappen();
    w.voorkeuze();
    w.netten();
    w.contacten();
    w.startpunten();
    w.krommen();
    w.rakend();
    w.zwaluwen();
    w.tripelpunten();
    for(int c=0;c<int(w.snij.size());++c) {
        w.kaarten.push_back({&w,c});
        w.kaarten.back().gids();
        w.kaarten.back().glad();
    }
    size_t eerste=s.vlakken.size();
    w.gebieden(s);
    if(spoor()) {
        std::cerr<<"begrenzing: "<<s.vlakken.size()<<" vlakken, "<<s.ribben.size()<<" ribben\n";
        std::vector<int> heen(s.ribben.size()),terug(s.ribben.size());
        for(size_t f=eerste;f<s.vlakken.size();++f) for(auto& l:s.vlakken[f].lussen) for(int k:l) ++(k>0?heen:terug)[std::abs(k)-1];
        for(size_t i=0;i<s.ribben.size();++i) if(heen[i]!=1 || terug[i]!=1) {
            std::cerr<<"  open ribbe "<<i<<" "<<heen[i]<<"/"<<terug[i]<<" vlakken:";
            for(size_t f=eerste;f<s.vlakken.size();++f) for(auto& l:s.vlakken[f].lussen) for(int k:l)
                if(std::abs(k)-1==int(i)) std::cerr<<" "<<w.herkomst[f-eerste]<<"("<<w.lap[w.herkomst[f-eerste]].k->naam<<")";
            auto& e=s.ribben[i];
            std::cerr<<" van "<<s.punten[e.a][0]<<","<<s.punten[e.a][1]<<","<<s.punten[e.a][2]<<" naar "<<s.punten[e.b][0]<<","<<s.punten[e.b][1]<<","<<s.punten[e.b][2]<<"\n";
        }
    }
    eigen_dragers(s,eerste);
    spitsen(s,eerste,o.schaal);
    knopen_los(s,eerste);
}
}
