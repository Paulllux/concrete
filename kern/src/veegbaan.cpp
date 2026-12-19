// Vereniging van schuine banen van een rechtopstaande bolkopfrees, afgetrokken van een doos.
//
// Een rechtopstaande bolkopfrees die alleen schuift en tot boven het werkstuk reikt, neemt in elke
// beweging alles weg boven de onderkant van zijn bolspoor (een capsule: een schuine cilinder om het
// pad van het bolmiddelpunt met een bol aan elk uiteinde). De vereniging van alle banen is dan het
// gebied boven de onderste omhullende G(x, y) = min_k g_k(x, y) van de onderkanten. Het resultaat is
// de doos onder G.
//
// De omhullende bestaat uit stukken van schuine cilinders, bollen en (waar niets snijdt) het
// bovenvlak. Een stuk is een hoogtefunctie over het xy-vlak. De cellen van de omhullende worden
// begrensd door
//   - snijkrommen P = Q van twee stukken (exact: punten door eendimensionale nulpunten),
//   - de raakcirkel tussen een cilinder en zijn eigen eindbol (G1-rand),
//   - de zijden van de doos.
// Ruimtelijke indeling: een rooster over de doos. Per roostercel blijven alleen de stukken over die
// daar volgens onder- en bovengrenzen (convexe capsules: maximum in de hoeken) minimaal kunnen zijn.
// Alleen paren die samen in een cel overblijven krijgen een snijkromme; die wordt met marching squares
// op de uitgebreide hoogtefuncties gevonden en daarna langs de kromme exact gesnoeid tegen de andere
// stukken (tekenwisselingen van verschillen en domeingrenzen, nulpunten met Brent).
// Wat overblijft is een vlakke graaf; zijn gebieden worden getrimde bol- en cilindervlakken.
#include "veeglichaam.h"
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <limits>
#include <map>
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

// Brent op [a,b] met f(a), f(b) van tegengesteld teken.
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
        if(!std::isfinite(fb)) weiger("banen: nulpunt buiten het domein");
    }
    return b;
}

// Een stuk van de omhullende: hoogtefunctie over het xy-vlak.
struct Stuk {
    int soort=0;              // 0 bol, 1 cilinder, 2 bovenvlak
    V3 c{};                   // middelpunt, beginpunt van de as of punt van het bovenvlak
    double r=0;
    V3 d{};                   // cilinder: eenheidsrichting
    double L=0;
    double ux=0,uy=0,tb=0,cb=1;
    int eind[2]{-1,-1};       // cilinder: bollen aan de uiteinden
    double lo[2]{},hi[2]{};
    // Uitgebreid: bol binnen zijn schijf, cilinder binnen zijn band (ook voorbij de uiteinden).
    double h(P2 q) const {
        if(soort==2) return c[2];
        double x=q[0]-c[0],y=q[1]-c[1];
        if(soort==0) {double k=r*r-x*x-y*y; return k>0?c[2]-std::sqrt(k):NaN;}
        double a=x*ux+y*uy,l=-x*uy+y*ux,k=r*r-l*l;
        return k>0?c[2]+a*tb-std::sqrt(k)/cb:NaN;
    }
    double rand(P2 q) const {
        if(soort==2) return 1;
        double x=q[0]-c[0],y=q[1]-c[1];
        if(soort==0) return r-wis::hypot(x,y);
        return r-std::abs(-x*uy+y*ux);
    }
    // Cilinder: plaats van het laagste punt langs de as.
    double as(P2 q) const {
        double x=q[0]-c[0],y=q[1]-c[1];
        double a=x*ux+y*uy,l=-x*uy+y*ux,k=std::max(0.,r*r-l*l);
        return a/cb-std::sqrt(k)*tb;
    }
    bool binnen(P2 q) const {
        if(soort==2) return true;
        if(!(rand(q)>0)) return false;
        if(soort==0) return true;
        double s=as(q);
        return s>=0 && s<=L;
    }
    V3 punt(P2 q) const {return {q[0],q[1],h(q)};}
};

struct Gebeurtenis {double s; int soort,wie;}; // soort: 0 zijde, 1 rand, 2 spooreinde, 3 snijding

struct Boog {
    int soort=0;              // 0 snijkromme, 1 G1-cirkel, 2 zijde van de doos
    int P=-1,Q=-1;            // snijkromme: twee stukken; cirkel: cilinder en bol; zijde: stuk
    int links=-1,rechts=-1;   // stukken links en rechts (−1 buiten de doos)
    std::vector<P2> p;
    int eind=0;               // cirkel: uiteinde
    int va=-1,vb=-1;
};

struct Knoop {P2 p{}; double z=0; int n=0;};

struct Omhullende {
    std::vector<Stuk> st;
    double x0,x1,y0,y1,ztop,zbot;
    double hK;                // roosterstap
    int nx=0,ny=0;
    double gx0=0,gy0=0;
    std::vector<std::vector<int>> over;   // per cel: stukken die daar minimaal kunnen zijn
    std::vector<Boog> bogen;
    double eps=1e-11;
    double lmaat=1;           // lengtemaat (honderdste van de schaal van het werkstuk): absolute grenzen schalen mee
    bool toets=false;

    int cel(double x,double y) const {
        int i=int(std::floor((x-gx0)/hK)),j=int(std::floor((y-gy0)/hK));
        if(i<0 || j<0 || i>=nx || j>=ny) return -1;
        return j*nx+i;
    }
    bool in_doos(P2 q) const {return q[0]>=x0 && q[0]<=x1 && q[1]>=y0 && q[1]<=y1;}
    // Kandidaten in de cellen die het vak [a,b] raken.
    void kandidaten(P2 a,P2 b,std::vector<int>& k) const {
        k.clear();
        double m=1e-3;
        int i0=int(std::floor((std::min(a[0],b[0])-m-gx0)/hK)),i1=int(std::floor((std::max(a[0],b[0])+m-gx0)/hK));
        int j0=int(std::floor((std::min(a[1],b[1])-m-gy0)/hK)),j1=int(std::floor((std::max(a[1],b[1])+m-gy0)/hK));
        for(int j=std::max(0,j0);j<=std::min(ny-1,j1);++j) for(int i=std::max(0,i0);i<=std::min(nx-1,i1);++i)
            for(int s:over[size_t(j*nx+i)]) k.push_back(s);
        std::stable_sort(k.begin(),k.end());
        k.erase(std::unique(k.begin(),k.end()),k.end());
    }
    bool g1(int a,int b) const {
        auto& A=st[size_t(a)];
        auto& B=st[size_t(b)];
        if(A.soort==1 && (A.eind[0]==b || A.eind[1]==b)) return true;
        if(B.soort==1 && (B.eind[0]==a || B.eind[1]==a)) return true;
        return false;
    }
    // Minimaal stuk in q (echte domeinen) onder de kandidaten.
    int minimum(P2 q,const std::vector<int>& k,double& z) const {
        int best=-1;
        z=std::numeric_limits<double>::infinity();
        for(int s:k) if(st[size_t(s)].binnen(q)) {
            double h=st[size_t(s)].h(q);
            if(h<z) {z=h;best=s;}
        }
        return best;
    }

    void rooster();
    void sporen();
    void spoor(int P,int Q,const std::vector<int>& cellen);
    void snoei(int P,int Q,const std::vector<P2>& keten,bool gesloten);
    void cirkels();
};

// ------------------------------------------------------------------ rooster en voorfilter
void Omhullende::rooster() {
    gx0=x0-2*hK;gy0=y0-2*hK;
    nx=int(std::ceil((x1+2*hK-gx0)/hK));
    ny=int(std::ceil((y1+2*hK-gy0)/hK));
    const size_t N=size_t(nx)*size_t(ny);
    std::vector<std::vector<int>> aanwezig(N);
    auto bereik=[&](const double* lo,const double* hi,int& i0,int& i1,int& j0,int& j1) {
        i0=std::max(0,int(std::floor((lo[0]-gx0)/hK)));i1=std::min(nx-1,int(std::floor((hi[0]-gx0)/hK)));
        j0=std::max(0,int(std::floor((lo[1]-gy0)/hK)));j1=std::min(ny-1,int(std::floor((hi[1]-gy0)/hK)));
    };
    for(size_t s=0;s<st.size();++s) {
        int i0,i1,j0,j1;
        if(st[s].soort==2) {i0=0;i1=nx-1;j0=0;j1=ny-1;}
        else bereik(st[s].lo,st[s].hi,i0,i1,j0,j1);
        for(int j=j0;j<=j1;++j) for(int i=i0;i<=i1;++i) aanwezig[size_t(j*nx+i)].push_back(int(s));
    }
    // Bovengrens: elke capsule (cilinder met eindbollen) en elke bol, waar hij de hele cel bedekt.
    std::vector<double> boven(N,ztop);
    for(size_t s=0;s<st.size();++s) {
        auto& S=st[s];
        if(S.soort==2) continue;
        int i0,i1,j0,j1;
        bereik(S.lo,S.hi,i0,i1,j0,j1);
        P2 a{S.c[0],S.c[1]},b=a;
        if(S.soort==1) b={S.c[0]+S.L*S.d[0],S.c[1]+S.L*S.d[1]};
        auto schaduw=[&](P2 q) {
            P2 ab=b-a;
            double t=in2(ab,ab)>0?std::clamp(in2(q-a,ab)/in2(ab,ab),0.,1.):0;
            return lengte(q-(a+t*ab))<S.r*(1-1e-9);
        };
        auto hoogte=[&](P2 q) {
            double z=std::numeric_limits<double>::infinity();
            if(S.binnen(q)) z=S.h(q);
            if(S.soort==1) for(int e:S.eind) if(e>=0 && st[size_t(e)].binnen(q)) z=std::min(z,st[size_t(e)].h(q));
            return z;
        };
        for(int j=j0;j<=j1;++j) for(int i=i0;i<=i1;++i) {
            double max=-std::numeric_limits<double>::infinity();
            bool ok=true;
            for(int k=0;k<4 && ok;++k) {
                P2 q{gx0+(i+(k&1))*hK,gy0+(j+(k>>1))*hK};
                if(!schaduw(q)) ok=false;
                else max=std::max(max,hoogte(q));
            }
            if(ok && std::isfinite(max)) boven[size_t(j*nx+i)]=std::min(boven[size_t(j*nx+i)],max);
        }
    }
    over.assign(N,{});
    for(int j=0;j<ny;++j) for(int i=0;i<nx;++i) {
        const size_t k=size_t(j*nx+i);
        double ax=gx0+i*hK,bx=ax+hK,ay=gy0+j*hK,by=ay+hK;
        for(int s:aanwezig[k]) {
            auto& S=st[size_t(s)];
            double onder;
            if(S.soort==2) onder=S.c[2];
            else if(S.soort==0) {
                double dx=std::max({ax-S.c[0],0.,S.c[0]-bx}),dy=std::max({ay-S.c[1],0.,S.c[1]-by});
                double rho=wis::hypot(dx,dy);
                if(rho>=S.r) continue;
                onder=S.c[2]-std::sqrt(S.r*S.r-rho*rho);
            } else {
                double amin=1e300,amax=-1e300,lmin=1e300,lmax=-1e300;
                for(int q=0;q<4;++q) {
                    double x=(q&1?bx:ax)-S.c[0],y=(q>>1?by:ay)-S.c[1];
                    double a=x*S.ux+y*S.uy,l=-x*S.uy+y*S.ux;
                    amin=std::min(amin,a);amax=std::max(amax,a);lmin=std::min(lmin,l);lmax=std::max(lmax,l);
                }
                double l=lmin<=0 && lmax>=0?0:std::min(std::abs(lmin),std::abs(lmax));
                if(l>=S.r) continue;
                double smin=amin/S.cb-S.r*std::max(S.tb,0.),smax=amax/S.cb+S.r*std::max(-S.tb,0.);
                if(smax<0 || smin>S.L) continue;
                onder=S.c[2]+std::min(amin*S.tb,amax*S.tb)-std::sqrt(S.r*S.r-l*l)/S.cb;
            }
            if(onder<=boven[k]+1e-9) over[k].push_back(s);
        }
    }
}

// ------------------------------------------------------------------ snijkrommen
void Omhullende::sporen() {
    std::map<std::pair<int,int>,std::vector<int>> paren;
    for(size_t k=0;k<over.size();++k) {
        auto& o=over[k];
        for(size_t a=0;a<o.size();++a) for(size_t b=a+1;b<o.size();++b) {
            if(g1(o[a],o[b])) continue;
            paren[{std::min(o[a],o[b]),std::max(o[a],o[b])}].push_back(int(k));
        }
    }
    if(toets) std::fprintf(stderr,"banen: %zu stukken, %d x %d cellen, %zu paren\n",st.size(),nx,ny,paren.size());
    for(auto& [pq,cellen]:paren) spoor(pq.first,pq.second,cellen);
}

void Omhullende::spoor(int P,int Q,const std::vector<int>& cellen) {
    const Stuk& A=st[size_t(P)];
    const Stuk& B=st[size_t(Q)];
    auto F=[&](P2 q){return A.h(q)-B.h(q);};
    // Cellen met een rand van één cel.
    std::vector<int> in;
    for(int k:cellen) {
        int i=k%nx,j=k/nx;
        for(int b=-1;b<=1;++b) for(int a=-1;a<=1;++a) {
            int x=i+a,y=j+b;
            if(x>=0 && y>=0 && x<nx && y<ny) in.push_back(y*nx+x);
        }
    }
    std::stable_sort(in.begin(),in.end());
    in.erase(std::unique(in.begin(),in.end()),in.end());
    const int ns=6;
    const double h=hK/ns;
    const long long NX=(long long)nx*ns+1;
    std::unordered_map<long long,double> waarde;
    auto knoop=[&](long long I,long long J) {
        long long key=J*NX+I;
        auto it=waarde.find(key);
        if(it!=waarde.end()) return it->second;
        double f=F({gx0+double(I)*h,gy0+double(J)*h});
        waarde.emplace(key,f);
        return f;
    };
    // Snijpunten op roosterribben, eenmaal per ribbe.
    std::unordered_map<long long,int> ribpunt;
    std::vector<P2> punten;
    auto snijpunt=[&](long long I,long long J,int richting)->int {
        long long key=(J*NX+I)*2+richting;
        auto it=ribpunt.find(key);
        if(it!=ribpunt.end()) return it->second;
        P2 a{gx0+double(I)*h,gy0+double(J)*h},b=a;
        b[size_t(richting)]+=h;
        double fa=knoop(I,J),fb=richting?knoop(I,J+1):knoop(I+1,J);
        double t=wortel([&](double t){return F(a+t*(b-a));},0.,1.,fa,fb);
        punten.push_back(a+t*(b-a));
        int id=int(punten.size())-1;
        ribpunt.emplace(key,id);
        return id;
    };
    std::vector<std::array<int,2>> lijnen;
    for(int k:in) {
        long long ci=k%nx,cj=k/nx;
        for(long long J=cj*ns;J<cj*ns+ns;++J) for(long long I=ci*ns;I<ci*ns+ns;++I) {
            double f[4]={knoop(I,J),knoop(I+1,J),knoop(I+1,J+1),knoop(I,J+1)};
            if(!std::isfinite(f[0]+f[1]+f[2]+f[3])) continue;
            bool s[4];
            for(int q=0;q<4;++q) s[q]=f[q]>=0;
            int rib[4];
            int n=0;
            auto ribid=[&](int e) {
                switch(e) {
                case 0: return snijpunt(I,J,0);
                case 1: return snijpunt(I+1,J,1);
                case 2: return snijpunt(I,J+1,0);
                default: return snijpunt(I,J,1);
                }
            };
            bool wissel[4];
            for(int e=0;e<4;++e) {wissel[e]=s[e]!=s[(e+1)%4]; if(wissel[e]) ++n;}
            if(n==0) continue;
            if(n==2) {
                int m=0;
                for(int e=0;e<4;++e) if(wissel[e]) rib[m++]=ribid(e);
                lijnen.push_back({rib[0],rib[1]});
            } else {
                double fc=F({gx0+(double(I)+.5)*h,gy0+(double(J)+.5)*h});
                if(!std::isfinite(fc)) continue;
                if((fc>=0)==s[0]) {
                    lijnen.push_back({ribid(0),ribid(1)});
                    lijnen.push_back({ribid(2),ribid(3)});
                } else {
                    lijnen.push_back({ribid(3),ribid(0)});
                    lijnen.push_back({ribid(1),ribid(2)});
                }
            }
        }
    }
    if(lijnen.empty()) return;
    // Ketens.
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
            int n=-1;
            for(int m:buren[size_t(p)]) if(!gebruikt[size_t(m)]) n=m;
            l=n;
        }
    };
    // Eerst open ketens (vanaf een punt met één buur), dan gesloten.
    for(int ronde=0;ronde<2;++ronde) for(size_t p=0;p<punten.size();++p) {
        if(ronde==0 && buren[p].size()!=1) continue;
        for(int l:buren[p]) if(!gebruikt[size_t(l)]) {
            std::vector<int> rij{int(p)};
            volg(int(p),l,rij);
            bool gesloten=rij.size()>3 && rij.front()==rij.back();
            std::vector<P2> keten;
            for(int i:rij) keten.push_back(punten[size_t(i)]);
            if(gesloten) keten.pop_back();
            if(keten.size()>=2) snoei(P,Q,keten,gesloten);
        }
    }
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
    if(std::isfinite(fa) && (fa<0)!=(f0<0)) uit=c+wortel(g,-w,0.,fa,f0)*n;
    else if(std::isfinite(fb) && (fb<0)!=(f0<0)) uit=c+wortel(g,0.,w,f0,fb)*n;
    else return false;
    return true;
}

// Snoei een keten van P = Q tot de delen waar P en Q de omhullende vormen.
void Omhullende::snoei(int P,int Q,const std::vector<P2>& keten,bool gesloten) {
    const Stuk& A=st[size_t(P)];
    const Stuk& B=st[size_t(Q)];
    auto F=[&](P2 q){return A.h(q)-B.h(q);};
    std::vector<int> k;
    const double x0_=x0,x1_=x1,y0_=y0,y1_=y1;
    auto geldig=[&](P2 q) {
        if(!in_doos(q) || !A.binnen(q) || !B.binnen(q)) return false;
        double z=A.h(q);
        for(int s:k) if(s!=P && s!=Q && st[size_t(s)].binnen(q) && st[size_t(s)].h(q)<z-eps) return false;
        return true;
    };
    struct Stap {P2 p; int status; Gebeurtenis g;};
    // Per segment: gebeurtenissen en de status erna.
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
        auto gamma=[&](double s)->P2 {
            if(s<=0) return a;
            if(s>=1) return b;
            P2 u;
            if(!projecteer(F,a+s*d,nrm,.5*l,u)) weiger("banen: snijkromme niet te volgen");
            return u;
        };
        std::vector<Gebeurtenis> g;
        auto kijk=[&](auto f,int soort,int wie) {
            double fa=f(a),fb=f(b);
            if(!std::isfinite(fa) || !std::isfinite(fb) || (fa<0)==(fb<0)) return;
            double s=wortel([&](double s){double v=f(gamma(s)); return std::isfinite(v)?v:(fa<0?1.:-1.);},0.,1.,fa,fb);
            g.push_back({s,soort,wie});
        };
        kijk([&](P2 q){return q[0]-x0_;},0,0);
        kijk([&](P2 q){return x1_-q[0];},0,1);
        kijk([&](P2 q){return q[1]-y0_;},0,2);
        kijk([&](P2 q){return y1_-q[1];},0,3);
        auto domein=[&](int s) {
            auto& S=st[size_t(s)];
            if(S.soort==2) return;
            kijk([&](P2 q){return S.rand(q);},1,s);
            if(S.soort==1) {
                kijk([&](P2 q){return S.as(q);},2,s);
                kijk([&](P2 q){return S.L-S.as(q);},2,s);
            }
        };
        domein(P);domein(Q);
        for(int s:k) if(s!=P && s!=Q) {
            auto& S=st[size_t(s)];
            kijk([&](P2 q){return S.h(q)-A.h(q);},3,s);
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
    // Doorloop: lijst van (punt, status van het stuk erna).
    std::vector<Stap> rij;
    for(size_t i=0;i<m;++i) {
        rij.push_back({keten[i],status[i][0],{0,-1,-1}});
        for(size_t j=0;j<gebeurt[i].size();++j)
            rij.push_back({gebeurt[i][j].second,status[i][j+1],gebeurt[i][j].first});
    }
    // Niet-gedefinieerde (lege) stukken erven de status van hun voorganger.
    for(size_t i=0;i<rij.size();++i) if(rij[i].status<0) rij[i].status=i?rij[i-1].status:0;
    if(!gesloten) rij.push_back({keten.back(),0,{0,-1,-1}});
    const size_t R=rij.size();
    auto nieuw=[&](std::vector<P2> pts,const Gebeurtenis& ga,const Gebeurtenis& gb) {
        for(auto* e:{&ga,&gb}) if(e->soort==1) weiger("banen: verticale wand van een baan in de omhullende");
        if(pts.size()<2) return;
        double lang=0;
        for(size_t i=0;i+1<pts.size();++i) lang+=lengte(pts[i+1]-pts[i]);
        if(lang<1e-8*lmaat) return;
        Boog b;
        b.soort=0;b.P=P;b.Q=Q;b.p=std::move(pts);
        // Links: het laagste van de twee.
        size_t mid=b.p.size()/2;
        P2 t=b.p[std::min(mid+1,b.p.size()-1)]-b.p[mid==b.p.size()-1?mid-1:mid];
        P2 q=b.p[mid];
        double l=lengte(t);
        P2 nl{-t[1]/l,t[0]/l};
        if(b.p.size()==2 && !projecteer(F,.5*(b.p[0]+b.p[1]),nl,.5*l,q) && !projecteer(F,.5*(b.p[0]+b.p[1]),nl,2*l,q)) {
            if(toets) std::fprintf(stderr,"midden: P %d Q %d (%.12f,%.12f)-(%.12f,%.12f) l=%g\n",P,Q,b.p[0][0],b.p[0][1],b.p[1][0],b.p[1][1],l);
            weiger("banen: midden van een snijkromme");
        }
        double f=F(q+(1e-6*lmaat)*nl);
        if(!std::isfinite(f)) f=-F(q-(1e-6*lmaat)*nl);
        b.links=f>0?Q:P;
        b.rechts=b.links==P?Q:P;
        bogen.push_back(std::move(b));
    };
    if(gesloten) {
        // Begin bij een overgang, anders is de hele lus geldig of ongeldig.
        size_t start=R;
        for(size_t i=0;i<R;++i) if(rij[i].status!=rij[(i+R-1)%R].status) {start=i;break;}
        if(start==R) {
            if(!rij[0].status) return;
            // Volledige gesloten boog: drie stukken.
            std::vector<P2> pts;
            for(auto& r:rij) pts.push_back(r.p);
            size_t t1=pts.size()/3,t2=2*pts.size()/3;
            Gebeurtenis leeg{0,-1,-1};
            nieuw(std::vector<P2>(pts.begin(),pts.begin()+long(t1)+1),leeg,leeg);
            nieuw(std::vector<P2>(pts.begin()+long(t1),pts.begin()+long(t2)+1),leeg,leeg);
            std::vector<P2> laatste(pts.begin()+long(t2),pts.end());
            laatste.push_back(pts.front());
            nieuw(laatste,leeg,leeg);
            return;
        }
        std::vector<P2> pts;
        Gebeurtenis ga{};
        for(size_t k2=0;k2<=R;++k2) {
            size_t i=(start+k2)%R;
            bool aan=k2<R && rij[i].status;
            bool was=k2>0 && rij[(i+R-1)%R].status;
            if(k2==R) aan=false;
            if(aan && !was) {pts={rij[i].p};ga=rij[i].g;}
            else if(was && !aan) {pts.push_back(rij[i].p);nieuw(pts,ga,rij[i].g);pts.clear();}
            else if(aan) pts.push_back(rij[i].p);
        }
        return;
    }
    std::vector<P2> pts;
    Gebeurtenis ga{};
    for(size_t i=0;i<R;++i) {
        bool aan=i+1<R && rij[i].status;
        bool was=i>0 && rij[i-1].status;
        if(aan && i==0) weiger("banen: snijkromme loopt uit het rooster");
        if(aan && !was) {pts={rij[i].p};ga=rij[i].g;}
        else if(was && !aan) {
            if(i+1==R) weiger("banen: snijkromme loopt uit het rooster");
            pts.push_back(rij[i].p);nieuw(pts,ga,rij[i].g);pts.clear();
        } else if(aan) pts.push_back(rij[i].p);
    }
}

// ------------------------------------------------------------------ G1-randen
void Omhullende::cirkels() {
    std::vector<int> k;
    for(size_t c=0;c<st.size();++c) {
        auto& L=st[c];
        if(L.soort!=1) continue;
        V3 w3{-L.uy,L.ux,0},m3=kruis(w3,L.d);
        for(int e=0;e<2;++e) {
            int S=L.eind[e];
            if(S<0) continue;
            V3 C=L.c+(e*L.L)*L.d;
            auto pt=[&](double psi){return C+(L.r*wis::cos(psi))*m3+(L.r*wis::sin(psi))*w3;};
            auto xy=[&](double psi)->P2 {V3 p=pt(psi); return {p[0],p[1]};};
            // snel: buiten de doos?
            if(C[0]+L.r<x0 || C[0]-L.r>x1 || C[1]+L.r<y0 || C[1]-L.r>y1) continue;
            const int N=std::max(16,int(std::ceil(PI*L.r/(hK/6))));
            auto geldig=[&](double psi) {
                P2 q=xy(psi);
                if(!in_doos(q)) return false;
                double z=pt(psi)[2];
                for(int s:k) if(s!=int(c) && s!=S && st[size_t(s)].binnen(q) && st[size_t(s)].h(q)<z-eps) return false;
                return true;
            };
            struct Stap {double psi; int status; int soort;};
            std::vector<Stap> rij;
            for(int i=0;i<N;++i) {
                double a=-PI/2+PI*i/N,b=-PI/2+PI*(i+1)/N;
                kandidaten(xy(a),xy(b),k);
                std::vector<std::pair<double,int>> g;
                auto kijk=[&](auto f,int soort) {
                    double fa=f(a),fb=f(b);
                    if(!std::isfinite(fa) || !std::isfinite(fb) || (fa<0)==(fb<0)) return;
                    g.push_back({wortel([&](double t){double v=f(t); return std::isfinite(v)?v:(fa<0?1.:-1.);},a,b,fa,fb),soort});
                };
                kijk([&](double t){return xy(t)[0]-x0;},0);
                kijk([&](double t){return x1-xy(t)[0];},0);
                kijk([&](double t){return xy(t)[1]-y0;},0);
                kijk([&](double t){return y1-xy(t)[1];},0);
                for(int s:k) if(s!=int(c) && s!=S) {
                    auto& R=st[size_t(s)];
                    kijk([&](double t){return R.h(xy(t))-pt(t)[2];},3);
                    if(R.soort!=2) kijk([&](double t){return R.rand(xy(t));},1);
                    if(R.soort==1) {
                        kijk([&](double t){return R.as(xy(t));},2);
                        kijk([&](double t){return R.L-R.as(xy(t));},2);
                    }
                }
                std::stable_sort(g.begin(),g.end());
                std::vector<double> grens{a};
                for(auto& x:g) grens.push_back(x.first);
                grens.push_back(b);
                rij.push_back({a,geldig(.5*(grens[0]+grens[1])),-1});
                for(size_t j=0;j<g.size();++j)
                    rij.push_back({g[j].first,geldig(.5*(grens[j+1]+grens[j+2])),g[j].second});
            }
            if(rij.front().status) weiger("banen: verticale wand aan het einde van een baan");
            rij.push_back({PI/2,0,1});
            std::vector<double> psis;
            for(size_t i=0;i<rij.size();++i) {
                bool aan=i+1<rij.size() && rij[i].status,was=i>0 && rij[i-1].status;
                if(aan && !was) psis={rij[i].psi};
                else if(was && !aan) {
                    if(rij[i].soort==1) weiger("banen: verticale wand aan het einde van een baan");
                    psis.push_back(rij[i].psi);
                    if(L.r*(psis.back()-psis.front())<1e-8*lmaat) continue;
                    Boog b;
                    b.soort=1;b.P=int(c);b.Q=S;b.eind=e;
                    for(double p:psis) b.p.push_back(xy(p));
                    // De cilinder ligt aan de kant van het spoor.
                    size_t mid=b.p.size()/2;
                    P2 t=b.p[std::min(mid+1,b.p.size()-1)]-b.p[mid==b.p.size()-1?mid-1:mid];
                    double l=lengte(t);
                    P2 nl{-t[1]/l,t[0]/l},q=b.p.size()==2?xy(.5*(psis[0]+psis[1])):b.p[mid];
                    double s=L.as(q+(1e-6*lmaat)*nl);
                    bool spoorlinks=e==0?s>0:s<L.L;
                    b.links=spoorlinks?int(c):S;
                    b.rechts=spoorlinks?S:int(c);
                    bogen.push_back(std::move(b));
                } else if(aan) psis.push_back(rij[i].psi);
            }
        }
    }
}

// ------------------------------------------------------------------ randen van de B-rep
struct Rand {
    std::vector<Kromme> delen;  // in de richting van de boog
};

}

void banen(Schil& s,const Json& o) {
    auto t0=std::chrono::steady_clock::now();
    const bool toets=omgeving_gezet("WKERN_VEEGTOETS");
    auto& j=*o.veld("gereedschap");
    auto& m=*o.veld("beweging");
    auto werk=o.veld("werkstuk");
    if(!werk || !is_soort(*werk,"doos") || werk->size()!=3) weiger("banen: werkstuk moet een doos langs de assen zijn");
    if(!is_soort(j,"cilinder_met_voetronding")) weiger("banen: alleen een rechtopstaande cilinder met voetronding");
    const V3 tp=j[1].v3(),tq=j[2].v3();
    const double R=j[3].num(),rc=j[4].num();
    if(tp[0]!=0 || tp[1]!=0 || tq[0]!=0 || tq[1]!=0 || !(tq[2]>tp[2]))
        weiger("banen: frees moet rechtop staan");
    if(std::abs(rc-R)>1e-12*R)
        weiger("banen: schuine schuifbewegingen vragen een bolkopfrees (voetronding gelijk aan de straal)");
    const double H=tq[2]-tp[2];
    Doos b=lees_doos(*werk);
    Omhullende omh;
    omh.toets=toets;
    omh.x0=b.lo[0];omh.x1=b.hi[0];omh.y0=b.lo[1];omh.y1=b.hi[1];omh.zbot=b.lo[2];omh.ztop=b.hi[2];
    const double schaal=std::max({1.,std::abs(b.lo[0]),std::abs(b.hi[0]),std::abs(b.lo[1]),std::abs(b.hi[1]),
                                  std::abs(b.lo[2]),std::abs(b.hi[2])});
    omh.lmaat=schaal/100;
    omh.eps=1e-11*omh.lmaat;
    // Bolmiddelpunten langs het pad.
    if(!is_soort(m,"pad") || m.size()<3) weiger("banen: pad verwacht");
    std::vector<V3> c{m[1].v3()+tp+V3{0,0,rc}};
    for(size_t i=2;i<m.size();++i) {
        if(!is_soort(m[i],"schuif")) weiger("banen: alleen schuifbewegingen");
        c.push_back(c.back()+m[i][1].v3());
    }
    // De frees moet in elke beweging die de doos raakt tot boven de doos reiken.
    const double tol=1e-12*schaal;
    for(size_t i=0;i+1<c.size();++i) {
        double lo[2],hi[2];
        for(int k=0;k<2;++k) {lo[k]=std::min(c[i][k],c[i+1][k])-R;hi[k]=std::max(c[i][k],c[i+1][k])+R;}
        if(hi[0]<omh.x0 || lo[0]>omh.x1 || hi[1]<omh.y0 || lo[1]>omh.y1) continue;
        double tip=std::min(c[i][2],c[i+1][2])-rc;
        if(tip+H<omh.ztop-tol) weiger("banen: frees reikt in een beweging niet boven het werkstuk");
    }
    // Bewegingen samenvoegen: nul weg, opeenvolgend collineair samen.
    std::vector<std::pair<V3,V3>> seg;
    for(size_t i=0;i+1<c.size();++i) {
        V3 a=c[i],e=c[i+1];
        if(norm(e-a)<=tol) continue;
        if(!seg.empty()) {
            auto& [p,q]=seg.back();
            V3 d1=q-p,d2=e-a;
            if(norm(q-a)<=tol && dot(d1,d2)>0 && norm(kruis(d1,d2))<=1e-12*norm(d1)*norm(d2)) {q=e;continue;}
        }
        seg.push_back({a,e});
    }
    // Stukken: cilinders per lijn (overlappende samen), bollen in de eindpunten.
    auto& st=omh.st;
    std::vector<V3> bollen;
    auto bol=[&](V3 p) {
        for(size_t i=0;i<bollen.size();++i) if(norm(bollen[i]-p)<=1e-9*schaal) return int(i);
        bollen.push_back(p);
        return int(bollen.size())-1;
    };
    struct Cil {V3 a,e;};
    std::vector<Cil> cil;
    for(auto& [a,e]:seg) {
        bol(a);bol(e);
        V3 d=e-a;
        if(wis::hypot(d[0],d[1])<=1e-12*norm(d)) continue;  // verticaal: alleen de onderste bol telt
        // Op dezelfde lijn als een bestaande cilinder? Dan samenvoegen.
        bool klaar=false;
        for(auto& x:cil) {
            V3 u=eenheid(x.e-x.a);
            if(norm(kruis(u,eenheid(d)))>1e-12) continue;
            if(norm(kruis(a-x.a,u))>1e-9*schaal) continue;
            double s0=0,s1=dot(x.e-x.a,u),ta=dot(a-x.a,u),te=dot(e-x.a,u);
            if(std::max(ta,te)<s0-tol || std::min(ta,te)>s1+tol) continue;
            double lo=std::min({s0,ta,te}),hi=std::max({s1,ta,te});
            V3 oud=x.a;
            x.a=oud+lo*u;x.e=oud+hi*u;
            klaar=true;
            break;
        }
        if(!klaar) cil.push_back({a,e});
    }
    // Bollen binnen een cilinder (op de as, niet aan een uiteinde) vallen weg.
    std::vector<int> bolstuk(bollen.size(),-1);
    for(size_t i=0;i<bollen.size();++i) {
        bool binnen=false;
        for(auto& x:cil) {
            V3 u=eenheid(x.e-x.a);
            double sa=dot(bollen[i]-x.a,u),l=norm(x.e-x.a);
            if(norm(kruis(bollen[i]-x.a,u))<=1e-9*schaal && sa>tol && sa<l-tol) {binnen=true;break;}
        }
        if(binnen) continue;
        Stuk p;
        p.soort=0;p.c=bollen[i];p.r=R;
        p.lo[0]=p.c[0]-R;p.hi[0]=p.c[0]+R;p.lo[1]=p.c[1]-R;p.hi[1]=p.c[1]+R;
        if(p.hi[0]<omh.x0 || p.lo[0]>omh.x1 || p.hi[1]<omh.y0 || p.lo[1]>omh.y1) continue;
        bolstuk[i]=int(st.size());
        st.push_back(p);
    }
    for(auto& x:cil) {
        Stuk p;
        p.soort=1;p.c=x.a;p.r=R;
        V3 d=x.e-x.a;
        p.L=norm(d);p.d=(1/p.L)*d;
        double hz=wis::hypot(d[0],d[1]);
        p.ux=d[0]/hz;p.uy=d[1]/hz;
        p.cb=hz/p.L;p.tb=d[2]/hz;
        if(std::abs(p.d[2])>=.7) weiger("banen: te steile schuine beweging");
        for(int k=0;k<2;++k) {
            p.lo[k]=std::min(x.a[k],x.e[k])-R;p.hi[k]=std::max(x.a[k],x.e[k])+R;
        }
        if(p.hi[0]<omh.x0 || p.lo[0]>omh.x1 || p.hi[1]<omh.y0 || p.lo[1]>omh.y1) continue;
        for(int k=0;k<2;++k) {
            size_t i=size_t(bol(k?x.e:x.a));
            if(i>=bolstuk.size()) weiger("banen: eindbol van een samengevoegde baan ontbreekt");
            p.eind[k]=bolstuk[i];
        }
        st.push_back(p);
    }
    {
        Stuk p;
        p.soort=2;p.c={0,0,omh.ztop};
        st.push_back(p);
    }
    // Niets mag door de bodem gaan.
    for(auto& p:st) if(p.soort!=2) {
        double laag=p.soort==0?p.c[2]-R:std::min(p.c[2],p.c[2]+p.L*p.d[2])-R;
        if(laag<=omh.zbot+tol) weiger("banen: frees snijdt door de bodem van het werkstuk");
    }
    omh.hK=R/8;
    omh.rooster();
    omh.sporen();
    omh.cirkels();
    auto t1=std::chrono::steady_clock::now();
    if(toets) std::fprintf(stderr,"banen: %zu bogen in %.2f s\n",omh.bogen.size(),
                           std::chrono::duration<double>(t1-t0).count());

    // -------------------------------------------------------------- knopen
    auto& bg=omh.bogen;
    std::vector<Knoop> kn;
    std::unordered_map<long long,std::vector<int>> raster;
    const double ktol=1e-7*omh.lmaat,kcel=1e-6*omh.lmaat;
    double spreiding=0;
    auto knoop=[&](P2 p,double z)->int {
        long long i=(long long)std::floor(p[0]/kcel),jj=(long long)std::floor(p[1]/kcel);
        for(long long a=-1;a<=1;++a) for(long long bb=-1;bb<=1;++bb) {
            auto it=raster.find((i+a)*1000003LL+(jj+bb));
            if(it==raster.end()) continue;
            for(int v:it->second) if(lengte(kn[size_t(v)].p-p)<ktol) {
                spreiding=std::max(spreiding,lengte(kn[size_t(v)].p-p));
                auto& K=kn[size_t(v)];
                K.p=(1./(K.n+1))*(double(K.n)*K.p+p);
                K.z=(K.n*K.z+z)/(K.n+1);
                ++K.n;
                return v;
            }
        }
        kn.push_back({p,z,1});
        raster[i*1000003LL+jj].push_back(int(kn.size())-1);
        return int(kn.size())-1;
    };
    auto hoogte=[&](const Boog& g,P2 p){return st[size_t(g.links>=0?g.links:g.rechts)].h(p);};
    for(auto& g:bg) {
        g.va=knoop(g.p.front(),hoogte(g,g.p.front()));
        g.vb=knoop(g.p.back(),hoogte(g,g.p.back()));
    }
    // Hoeken en zijden.
    const P2 hoek[4]={{omh.x0,omh.y0},{omh.x1,omh.y0},{omh.x1,omh.y1},{omh.x0,omh.y1}};
    std::vector<int> k;
    auto minimum=[&](P2 q,double& z) {
        omh.kandidaten(q,q,k);
        int s2=omh.minimum(q,k,z);
        if(s2<0) weiger("banen: geen stuk boven een punt van de doos");
        return s2;
    };
    int hv[4];
    for(int i=0;i<4;++i) {double z; minimum(hoek[i],z); hv[i]=knoop(hoek[i],z);}
    const size_t eersteZijde=bg.size();
    for(int zijde=0;zijde<4;++zijde) {
        P2 A=hoek[zijde],B=hoek[(zijde+1)%4];
        P2 d=B-A;
        double l=lengte(d);
        std::vector<std::pair<double,int>> op{{0.,hv[zijde]},{l,hv[(zijde+1)%4]}};
        for(size_t v=0;v<kn.size();++v) {
            if(int(v)==hv[zijde] || int(v)==hv[(zijde+1)%4]) continue;
            double t=in2(kn[v].p-A,d)/l,afst=std::abs(kr2(d,kn[v].p-A))/l;
            if(afst<1e-9*schaal && t>0 && t<l) op.push_back({t,int(v)});
        }
        std::stable_sort(op.begin(),op.end());
        for(size_t i=0;i+1<op.size();++i) {
            P2 a=kn[size_t(op[i].second)].p,e=kn[size_t(op[i+1].second)].p;
            double z;
            int lab=minimum(.5*(a+e),z);
            for(int q=1;q<8;++q) {
                double zz;
                int l2=minimum(a+(q/8.)*(e-a),zz);
                if(l2!=lab && st[size_t(lab)].h(a+(q/8.)*(e-a))>zz+1e-9) weiger("banen: omhullende langs een zijde onvolledig");
            }
            Boog g;
            g.soort=2;g.P=lab;g.links=lab;g.rechts=-1;g.p={a,e};
            g.va=op[i].second;g.vb=op[i+1].second;
            bg.push_back(g);
        }
    }
    (void)eersteZijde;
    if(toets) std::fprintf(stderr,"banen: %zu knopen, spreiding %.3g\n",kn.size(),spreiding);

    // -------------------------------------------------------------- vlakke graaf
    const size_t E=bg.size();
    auto richting=[&](size_t h)->double {
        const Boog& g=bg[h/2];
        bool heen=h%2==0;
        P2 v=heen?g.p.front():g.p.back();
        P2 w=v;
        size_t n2=g.p.size();
        for(size_t i=1;i<n2;++i) {
            w=heen?g.p[i]:g.p[n2-1-i];
            if(lengte(w-v)>1e-6*omh.lmaat) break;
        }
        return wis::atan2(w[1]-v[1],w[0]-v[0]);
    };
    std::vector<std::vector<std::pair<double,size_t>>> uit(kn.size());
    for(size_t h=0;h<2*E;++h) {
        const Boog& g=bg[h/2];
        int v=h%2==0?g.va:g.vb;
        uit[size_t(v)].push_back({richting(h),h});
    }
    for(auto& u:uit) std::stable_sort(u.begin(),u.end());
    auto eindknoop=[&](size_t h){const Boog& g=bg[h/2]; return h%2==0?g.vb:g.va;};
    auto linkslabel=[&](size_t h){const Boog& g=bg[h/2]; return h%2==0?g.links:g.rechts;};
    std::vector<size_t> volgende(2*E);
    for(size_t h=0;h<2*E;++h) {
        auto& u=uit[size_t(eindknoop(h))];
        size_t t=h^1,pos=u.size();
        for(size_t i=0;i<u.size();++i) if(u[i].second==t) pos=i;
        if(pos==u.size()) weiger("banen: graaf niet samenhangend");
        volgende[h]=u[(pos+u.size()-1)%u.size()].second;
    }
    struct Cyclus {std::vector<size_t> h; int label; double opp; std::vector<P2> veelhoek;};
    std::vector<Cyclus> cycli;
    std::vector<char> bezocht(2*E,0);
    for(size_t h0=0;h0<2*E;++h0) if(!bezocht[h0]) {
        Cyclus cy;
        cy.label=linkslabel(h0);
        size_t h=h0;
        while(!bezocht[h]) {
            bezocht[h]=1;
            if(linkslabel(h)!=cy.label) {
                if(toets) {
                    size_t x=h0;
                    for(int q=0;q<40;++q) {
                        const Boog& g=bg[x/2];
                        P2 a=x%2?g.p.back():g.p.front(),e=x%2?g.p.front():g.p.back();
                        std::fprintf(stderr,"  h%zu soort %d P %d Q %d links %d  (%.9f,%.9f)->(%.9f,%.9f) n=%zu kn %d->%d\n",x,g.soort,g.P,g.Q,
                                     linkslabel(x),a[0],a[1],e[0],e[1],g.p.size(),x%2?g.vb:g.va,x%2?g.va:g.vb);
                        if(x==h && q>0) break;
                        x=volgende[x];
                    }
                    auto toon=[&](int v){
                        std::fprintf(stderr," knoop %d (%.9f,%.9f):",v,kn[size_t(v)].p[0],kn[size_t(v)].p[1]);
                        for(auto& [hoek2,hh]:uit[size_t(v)]) std::fprintf(stderr," [h%zu %.4f L%d]",hh,hoek2,linkslabel(hh));
                        std::fprintf(stderr,"\n");
                    };
                    toon(eindknoop(h^1));
                    toon(eindknoop(h));
                }
                weiger("banen: tegenstrijdige zijden van een cel");
            }
            cy.h.push_back(h);
            const Boog& g=bg[h/2];
            if(h%2==0) for(size_t i=0;i+1<g.p.size();++i) cy.veelhoek.push_back(g.p[i]);
            else for(size_t i=g.p.size()-1;i>0;--i) cy.veelhoek.push_back(g.p[i]);
            h=volgende[h];
        }
        if(h!=h0) weiger("banen: open cyclus in de graaf");
        double a=0;
        for(size_t i=0;i<cy.veelhoek.size();++i) a+=kr2(cy.veelhoek[i],cy.veelhoek[(i+1)%cy.veelhoek.size()]);
        cy.opp=a/2;
        cycli.push_back(std::move(cy));
    }
    // Gaten bij hun vlak.
    std::vector<int> buiten;
    std::vector<std::vector<size_t>> gaten(cycli.size());
    auto binnen=[&](const std::vector<P2>& pg,P2 q) {
        bool in=false;
        for(size_t i=0,j2=pg.size()-1;i<pg.size();j2=i++)
            if((pg[i][1]>q[1])!=(pg[j2][1]>q[1]) &&
               q[0]<(pg[j2][0]-pg[i][0])*(q[1]-pg[i][1])/(pg[j2][1]-pg[i][1])+pg[i][0]) in=!in;
        return in;
    };
    for(size_t i=0;i<cycli.size();++i) {
        auto& cy=cycli[i];
        if(cy.label<0) continue;
        if(cy.opp>0) continue;
        size_t beste=cycli.size();
        for(size_t j2=0;j2<cycli.size();++j2) {
            auto& o2=cycli[j2];
            if(o2.label!=cy.label || !(o2.opp>0)) continue;
            if(!binnen(o2.veelhoek,cy.veelhoek.front())) continue;
            if(beste==cycli.size() || o2.opp<cycli[beste].opp) beste=j2;
        }
        if(beste==cycli.size()) weiger("banen: gat zonder omringend vlak");
        gaten[beste].push_back(i);
    }

    // -------------------------------------------------------------- krommen
    auto punt3=[&](int v){return V3{kn[size_t(v)].p[0],kn[size_t(v)].p[1],kn[size_t(v)].z};};
    std::vector<std::vector<Kromme>> delen(E);
    for(size_t i=0;i<E;++i) {
        Boog& g=bg[i];
        auto& uitk=delen[i];
        if(g.soort==2) {
            const Stuk S=st[size_t(g.P)];
            P2 a=kn[size_t(g.va)].p,e=kn[size_t(g.vb)].p;
            uitk.push_back([S,a,e](double t){P2 q=a+t*(e-a); return S.punt(q);});
            continue;
        }
        if(g.soort==1) {
            const Stuk& L=st[size_t(g.P)];
            V3 w3{-L.uy,L.ux,0},m3=kruis(w3,L.d);
            V3 C=L.c+(g.eind*L.L)*L.d;
            auto hoek2=[&](int v){V3 q=punt3(v)-C; return wis::atan2(dot(q,w3),dot(q,m3));};
            double a=hoek2(g.va),e=hoek2(g.vb),r=L.r;
            uitk.push_back([=](double t){double p=a+t*(e-a); return C+(r*wis::cos(p))*m3+(r*wis::sin(p))*w3;});
            continue;
        }
        // Snijkromme: deel in stukken die een grafiek boven hun koorde zijn.
        std::vector<P2> p=g.p;
        p.front()=kn[size_t(g.va)].p;
        p.back()=kn[size_t(g.vb)].p;
        const Stuk A=st[size_t(g.P)];
        const Stuk B=st[size_t(g.Q)];
        // Punten dichter dan 1e-6 bij elkaar weg (eindpunten blijven).
        {
            std::vector<P2> q{p.front()};
            for(size_t k2=1;k2+1<p.size();++k2) if(lengte(p[k2]-q.back())>1e-6*omh.lmaat && lengte(p[k2]-p.back())>1e-6*omh.lmaat) q.push_back(p[k2]);
            q.push_back(p.back());
            p.swap(q);
        }
        size_t i0=0;
        while(i0+1<p.size()) {
            size_t j2=i0+1;
            for(size_t k2=i0+2;k2<p.size();++k2) {
                P2 d=p[k2]-p[i0];
                double l=lengte(d);
                if(l>std::min(omh.lmaat,.3*R)) break;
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
            double w=2*dev+.02*l+1e-9;
            P2 nrm{-d[1]/l,d[0]/l};
            uitk.push_back([A,B,a,d,nrm,w](double t) {
                auto F=[&](P2 q){return A.h(q)-B.h(q);};
                P2 u;
                if(!projecteer(F,a+t*d,nrm,w,u)) weiger("banen: rand van een cel niet te volgen");
                return A.punt(u);
            });
            i0=j2;
        }
    }
    auto lus=[&](const std::vector<size_t>& hs) {
        Lus l;
        for(size_t h:hs) {
            auto& d=delen[h/2];
            if(h%2==0) for(auto& f:d) l.push_back(f);
            else for(auto it=d.rbegin();it!=d.rend();++it) l.push_back(om(*it));
        }
        return l;
    };
    // -------------------------------------------------------------- vlakken
    size_t bovenvlakken=0;
    for(size_t i=0;i<cycli.size();++i) {
        auto& cy=cycli[i];
        if(cy.label<0 || !(cy.opp>0)) continue;
        std::vector<Lus> gat;
        for(size_t g2:gaten[i]) gat.push_back(lus(cycli[g2].h));
        const Stuk& S=st[size_t(cy.label)];
        if(S.soort==2) s.vlak(lus(cy.h),gat);
        else if(S.soort==0) s.trim({"sphere",S.c,{1,0,0},S.r,0},false,lus(cy.h),gat);
        else s.trim(cilinder(S.c,S.d,S.r),false,lus(cy.h),gat);
        ++bovenvlakken;
    }
    // Zijden: onderrand, verticaal omhoog, bovenketen terug, verticaal omlaag.
    auto onder=[&](int i){return V3{hoek[i][0],hoek[i][1],omh.zbot};};
    for(int zijde=0;zijde<4;++zijde) {
        int A=zijde,B=(zijde+1)%4;
        Lus l{lijn(onder(A),onder(B)),lijn(onder(B),punt3(hv[B]))};
        // Bovenketen van B naar A: de zijbogen omgekeerd.
        std::vector<size_t> keten;
        for(size_t e2=eersteZijde;e2<E;++e2) {
            P2 d=hoek[B]-hoek[A];
            P2 a=kn[size_t(bg[e2].va)].p,e=kn[size_t(bg[e2].vb)].p;
            double l2=lengte(d);
            if(std::abs(kr2(d,a-hoek[A]))/l2<1e-9*schaal && std::abs(kr2(d,e-hoek[A]))/l2<1e-9*schaal &&
               in2(e-a,d)>0) keten.push_back(e2);
        }
        std::stable_sort(keten.begin(),keten.end(),[&](size_t x,size_t y) {
            return in2(kn[size_t(bg[x].va)].p-hoek[A],hoek[B]-hoek[A])>in2(kn[size_t(bg[y].va)].p-hoek[A],hoek[B]-hoek[A]);
        });
        for(size_t e2:keten) for(auto it=delen[e2].rbegin();it!=delen[e2].rend();++it) l.push_back(om(*it));
        l.push_back(lijn(punt3(hv[A]),onder(A)));
        s.vlak(l);
    }
    s.vlak({lijn(onder(0),onder(3)),lijn(onder(3),onder(2)),lijn(onder(2),onder(1)),lijn(onder(1),onder(0))});
    if(toets) std::fprintf(stderr,"banen: %zu bovenvlakken, %zu vlakken, %zu ribben in %.2f s\n",bovenvlakken,
                           s.vlakken.size(),s.ribben.size(),
                           std::chrono::duration<double>(std::chrono::steady_clock::now()-t0).count());
}
}
