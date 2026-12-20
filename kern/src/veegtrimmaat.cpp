// Meting en net van een getrimd vrij vlak (Schil::vrij): een drager f op
// [0,1]^2 met lussen die ook in de parameters van f gegeven zijn.
//
// Inhoud en oppervlakte met de stelling van Green: de integraal van g over
// het gebied is de kringintegraal van G(u,v) dv met G de primitieve van g
// in u vanaf u = 0. G volgt uit een tensorrooster van Gausspunten over het
// hele dragervierkant (g is daar glad), de kringintegraal uit de lussen.
#include "veeglichaam.h"
#include <algorithm>
#include <map>
#include <set>
#include <memory>
#include <cstdint>
#include "wis.h"

namespace wkern::lichaam {
namespace {
struct Gauss {std::vector<double> x,w;};  // op [0,1]
const Gauss& gauss(int n) {
    static thread_local std::map<int,Gauss> cache;
    auto it=cache.find(n);
    if(it!=cache.end()) return it->second;
    Gauss g;
    g.x.resize(n);
    g.w.resize(n);
    for(int i=0;i<n;++i) {
        double x=wis::cos(PI*(i+.75)/(n+.5));
        for(int it2=0;it2<100;++it2) {
            double p0=1,p1=x;
            for(int k=2;k<=n;++k) {double p2=((2*k-1)*x*p1-(k-1)*p0)/k;p0=p1;p1=p2;}
            double dp=n*(x*p1-p0)/(x*x-1);
            double dx=p1/dp;
            x-=dx;
            if(std::abs(dx)<1e-16) {
                p0=1;p1=x;
                for(int k=2;k<=n;++k) {double p2=((2*k-1)*x*p1-(k-1)*p0)/k;p0=p1;p1=p2;}
                dp=n*(x*p1-p0)/(x*x-1);
                g.x[i]=.5*(1-x);
                g.w[i]=1/((1-x*x)*dp*dp);
                break;
            }
        }
    }
    return cache.emplace(n,std::move(g)).first->second;
}
template<class F> V3 afgeleide(F f,double t) {
    double h=std::min({.0001,t/3,(1-t)/3});
    if(!(h>0)) h=1e-7;
    return (1/(12*h))*(8*(f(t+h)-f(t-h))-(f(t+2*h)-f(t-2*h)));
}
template<class F> V2 afgeleide2(F f,double t) {
    double h=std::min({.0001,t/3,(1-t)/3});
    if(!(h>0)) {
        // eenzijdig aan de einden
        h=1e-5;
        double s=t<.5?1:-1;
        V2 a=f(t),b=f(t+s*h),c=f(t+2*s*h);
        return {s*(-3*a[0]+4*b[0]-c[0])/(2*h),s*(-3*a[1]+4*b[1]-c[1])/(2*h)};
    }
    V2 a=f(t+h),b=f(t-h),c=f(t+2*h),d=f(t-2*h);
    return {(8*(a[0]-b[0])-(c[0]-d[0]))/(12*h),(8*(a[1]-b[1])-(c[1]-d[1]))/(12*h)};
}

// Primitieve in u van een glad veld, uit waarden in een rooster van
// K x K panelen met elk N x N Gausspunten.
struct Primitieve {
    int K,N;
    const Gauss& q;
    std::vector<double> knoop,gewicht,bary;
    std::vector<std::vector<double>> g;     // g[j][i]: rij j (v), kolom i (u)
    std::vector<std::vector<double>> cum;   // som over volle panelen links
    Primitieve(int K_,int N_):K(K_),N(N_),q(gauss(N_)) {
        knoop.resize(K*N);
        gewicht.resize(K*N);
        for(int p=0;p<K;++p) for(int i=0;i<N;++i) {knoop[p*N+i]=(p+q.x[i])/K;gewicht[p*N+i]=q.w[i]/K;}
        bary.resize(N);
        for(int i=0;i<N;++i) {
            double b=1;
            for(int k=0;k<N;++k) if(k!=i) b*=q.x[i]-q.x[k];
            bary[i]=1/b;
        }
    }
    void klaar() {
        cum.assign(K*N,std::vector<double>(K+1,0));
        for(int j=0;j<K*N;++j) for(int p=0;p<K;++p) {
            double s=0;
            for(int i=0;i<N;++i) s+=gewicht[p*N+i]*g[j][p*N+i];
            cum[j][p+1]=cum[j][p]+s;
        }
    }
    // Lagrangebasis op de Gausspunten van een paneel, x lokaal in [0,1].
    void basis(double x,std::vector<double>& L) const {
        L.assign(N,0);
        for(int i=0;i<N;++i) if(x==q.x[i]) {L[i]=1;return;}
        double s=0;
        for(int i=0;i<N;++i) {L[i]=bary[i]/(x-q.x[i]);s+=L[i];}
        for(auto& l:L) l/=s;
    }
};

struct Velden {
    Primitieve inhoud,opp;
    Velden(int K,int N):inhoud(K,N),opp(K,N) {}
    // G(u,v) voor beide velden
    std::pair<double,double> G(double u,double v) const {
        const auto& P=inhoud;
        const int K=P.K,N=P.N;
        u=std::clamp(u,0.,1.);
        v=std::clamp(v,0.,1.);
        int pu=std::min(int(u*K),K-1),pv=std::min(int(v*K),K-1);
        double a=double(pu)/K,lu=u*K-pu;
        // integralen van de basis van paneel pu over [a,u]
        std::vector<double> c(N,0),L;
        for(int k=0;k<N;++k) {
            P.basis(lu*P.q.x[k],L);
            double w=P.q.w[k]*(u-a);
            for(int i=0;i<N;++i) c[i]+=w*L[i];
        }
        std::vector<double> Lv;
        P.basis(v*K-pv,Lv);
        double gi=0,go=0;
        for(int jj=0;jj<N;++jj) {
            int j=pv*N+jj;
            double hi=inhoud.cum[j][pu],ho=opp.cum[j][pu];
            for(int i=0;i<N;++i) {hi+=c[i]*inhoud.g[j][pu*N+i];ho+=c[i]*opp.g[j][pu*N+i];}
            gi+=Lv[jj]*hi;
            go+=Lv[jj]*ho;
        }
        return {gi,go};
    }
};
}

// Het rooster hangt alleen af van het vlak, n en de oorsprong; meet() vraagt bij de hoogste orde
// dezelfde n met meer panelen langs de randen. Het laatste rooster blijft bewaard (zelfde getallen).
namespace {
struct Bewaard {const Vlak* v=nullptr;int n=0;V3 o{};std::shared_ptr<const Velden> w;};
Bewaard& bewaard() {static thread_local Bewaard b;return b;}
}
void uvmaat_vergeet() {bewaard()=Bewaard{};}

Maat uvmaat(const Vlak& v,int n,V3 oorsprong,int panelen) {
    const int K=4,N=std::max(8,n/4);
    auto& bw=bewaard();
    if(!(bw.w && bw.v==&v && bw.n==n && bw.o==oorsprong)) {
    auto nw=std::make_shared<Velden>(K,N);
    Velden& w=*nw;
    const int M=K*N;
    w.inhoud.g.assign(M,std::vector<double>(M));
    w.opp.g.assign(M,std::vector<double>(M));
    const auto& x=w.inhoud.knoop;
    for(int j=0;j<M;++j) for(int i=0;i<M;++i) {
        double u=x[i],t=x[j];
        auto p=afgeleide([&](double s){return v.f(s,t);},u);
        auto q=afgeleide([&](double r){return v.f(u,r);},t);
        V3 nrm=kruis(p,q);
        w.inhoud.g[j][i]=dot(v.f(u,t)-oorsprong,nrm)/3;
        if(v.normaal) {
            // glad over een vouw buiten het gebied
            V3 e=v.normaal(u,t);
            w.opp.g[j][i]=dot(nrm,e)/norm(e);
        } else w.opp.g[j][i]=norm(nrm);
    }
    w.inhoud.klaar();
    w.opp.klaar();
    bw=Bewaard{&v,n,oorsprong,nw};
    }
    const Velden& w=*bw.w;
    // kringintegraal over de lussen, per rand in vier panelen (of meer)
    const int m=panelen==4?std::max(3,n/4):24;
    const Gauss& g=gauss(m);
    double vi=0,vo=0;
    // panelen < 0: naar beide einden van elke rand geometrisch verfijnd, -panelen
    // panelen per stuk (een snijkromme met een staart naar een ontaard eind heeft
    // daar een kort stuk dat anders geparametriseerd is)
    std::vector<double> stukken{0,1};
    if(panelen<0) {
        stukken={0};
        for(int e=7;e>=1;--e) stukken.push_back(wis::pow(10.,-e));
        stukken.push_back(.5);
        for(int e=1;e<=7;++e) stukken.push_back(1-wis::pow(10.,-e));
        stukken.push_back(1);
    }
    const int per=panelen<0?-panelen:panelen;
    for(auto& lus:v.uv) for(auto& k:lus) for(size_t st=0;st+1<stukken.size();++st) {
        const double t0=stukken[st],t1=stukken[st+1];
        for(int p=0;p<per;++p) for(int i=0;i<m;++i) {
            double t=t0+(t1-t0)*(p+g.x[i])/per,wt=(t1-t0)*g.w[i]/per;
            V2 q=k(t);
            V2 d=afgeleide2(k,t);
            auto [a,b]=w.G(q[0],q[1]);
            vi+=wt*a*d[1];
            vo+=wt*b*d[1];
        }
    }
    return {vi,vo};
}
Maat uvmaat(const Vlak& v,int n,V3 oorsprong) {return uvmaat(v,n,oorsprong,4);}

namespace {
// Gerichte ribbe -> driehoek. Gesorteerd op de ribbe zoals een std::map, dus in dezelfde
// volgorde doorlopen; bij een ribbe die twee keer voorkomt geldt de laatste driehoek.
struct Heen {
    using Sleutel=std::pair<Id,Id>;
    using Paar=std::pair<Sleutel,int>;
    std::vector<Paar> v;
    void klaar() {
        std::stable_sort(v.begin(),v.end(),[](const Paar& a,const Paar& b){return a.first<b.first;});
        size_t n=0;
        for(size_t i=0;i<v.size();++i) if(i+1==v.size() || v[i+1].first!=v[i].first) v[n++]=v[i];
        v.resize(n);
    }
    std::vector<Paar>::const_iterator begin() const {return v.begin();}
    std::vector<Paar>::const_iterator end() const {return v.end();}
    std::vector<Paar>::const_iterator find(Sleutel k) const {
        auto it=std::lower_bound(v.begin(),v.end(),k,[](const Paar& a,const Sleutel& b){return a.first<b;});
        return it!=v.end() && it->first==k?it:v.end();
    }
    size_t count(Sleutel k) const {return find(k)!=v.end();}
};
// Kleinste hoek per geordend drietal knopen, in een open tabel. Waarde < 0: nog leeg.
struct Hoeken {
    std::vector<std::uint64_t> sleutel;
    std::vector<double> waarde;
    size_t gevuld=0;
    static constexpr std::uint64_t LEEG=~std::uint64_t(0);
    Hoeken():sleutel(1024,LEEG),waarde(1024,-1) {}
    size_t zoek(std::uint64_t k) const {
        size_t i=size_t((k*0x9E3779B97F4A7C15ull)>>20)&(sleutel.size()-1);
        while(sleutel[i]!=LEEG && sleutel[i]!=k) i=(i+1)&(sleutel.size()-1);
        return i;
    }
    // nullptr als de knoopnummers niet in de sleutel passen
    double* plek(Id a,Id b,Id c) {
        const std::uint64_t grens=std::uint64_t(1)<<21;
        if(std::uint64_t(a)>=grens || std::uint64_t(b)>=grens || std::uint64_t(c)>=grens) return nullptr;
        const std::uint64_t k=std::uint64_t(a)|std::uint64_t(b)<<21|std::uint64_t(c)<<42;
        size_t i=zoek(k);
        if(sleutel[i]==LEEG) {
            if(2*(gevuld+1)>sleutel.size()) {
                std::vector<std::uint64_t> s2(2*sleutel.size(),LEEG);
                std::vector<double> w2(2*waarde.size(),-1);
                s2.swap(sleutel);
                w2.swap(waarde);
                for(size_t j=0;j<s2.size();++j) if(s2[j]!=LEEG) {
                    size_t h=zoek(s2[j]);
                    sleutel[h]=s2[j];
                    waarde[h]=w2[j];
                }
                i=zoek(k);
            }
            sleutel[i]=k;
            ++gevuld;
        }
        return &waarde[i];
    }
};
}

// Driehoeken van het gebied in de parameters, daarna verfijnd door
// inwendige ribben te halveren en om te klappen: de randen blijven gedeeld
// met de buren. Lokale knopen: een pool komt met elk van zijn parameter-
// punten voor, met hetzelfde punt in de ruimte.
void uvnet(const Vlak& v,const std::vector<std::vector<Id>>& r,Gaas& g) {
    struct Knoop {V2 q;Id id;};
    std::vector<Knoop> kn;
    std::vector<std::vector<std::pair<V2,Id>>> lussen;
    // per randknoop de ribbe(n) waarop hij ligt: een hoekpunt ligt op twee
    std::vector<std::array<int,2>> opribbe;
    double rand=0;
    for(size_t l=0;l<v.uv.size();++l) {
        auto& rij=lussen.emplace_back();
        const size_t begin=kn.size();
        for(size_t k=0;k<v.uv[l].size();++k) {
            int plaats=v.uvribbe.at(l).at(k);
            if(plaats<0) {
                // ingestorte rand: het punt is het begin van de volgende ribbe
                size_t m=k;
                int p2=-1;
                for(size_t s2=1;s2<=v.uv[l].size() && p2<0;++s2) p2=v.uvribbe[l][(k+s2)%v.uv[l].size()];
                (void)m;
                if(p2<0) weiger("net: lus van alleen polen");
                int id=v.lussen[l][p2];
                auto& ids=r.at(std::abs(id)-1);
                Id pool=id>0?ids.front():ids.back();
                rij.push_back({v.uv[l][k](0),Id(kn.size())});
                kn.push_back({v.uv[l][k](0),pool});
                opribbe.push_back({-1,-1});
                continue;
            }
            int id=v.lussen[l][plaats];
            auto ids=r.at(std::abs(id)-1);
            if(id<0) std::reverse(ids.begin(),ids.end());
            int n=int(ids.size())-1;
            for(int j=0;j<n;++j) {
                V2 q=v.uv[l][k](double(j)/n);
                rij.push_back({q,Id(kn.size())});
                kn.push_back({q,ids[j]});
                opribbe.push_back({std::abs(id),-1});
                rand=std::max(rand,norm(g.p[ids[j+1]]-g.p[ids[j]]));
            }
        }
        // het eerste monster van een ribbe is ook het einde van de vorige
        const size_t n=kn.size()-begin;
        for(size_t i=0;i<n;++i) {
            auto& o=opribbe[begin+i];
            const auto& vorig=opribbe[begin+(i+n-1)%n];
            if(o[0]>=0 && vorig[0]!=o[0]) o[1]=vorig[0];
        }
    }
    // Een knoop waar het resultaat geen variëteit is (veegknoop.cpp), komt in een lus twee keer
    // voor op dezelfde plaats in de parameters, met verschillende knopen in de ruimte. Schuif elk
    // van die hoekpunten een fractie in zijn eigen hoek, zodat de veelhoek enkelvoudig wordt; de
    // punten in de ruimte blijven gelijk.
    {
        std::vector<std::pair<size_t,size_t>> plaats;
        for(size_t l=0;l<lussen.size();++l) for(size_t i=0;i<lussen[l].size();++i) plaats.push_back({l,i});
        std::vector<std::pair<size_t,size_t>> schuif;
        for(size_t a=0;a<plaats.size();++a) for(size_t b=a+1;b<plaats.size();++b) {
            const auto& x=lussen[plaats[a].first][plaats[a].second];
            const auto& y=lussen[plaats[b].first][plaats[b].second];
            if(x.first==y.first && kn[x.second].id!=kn[y.second].id) {schuif.push_back(plaats[a]);schuif.push_back(plaats[b]);}
        }
        for(auto [l,i]:schuif) {
            auto& rij=lussen[l];
            const size_t n=rij.size();
            V2 q=rij[i].first,a=rij[(i+n-1)%n].first,b=rij[(i+1)%n].first;
            V2 da{a[0]-q[0],a[1]-q[1]},db{b[0]-q[0],b[1]-q[1]};
            double la=wis::hypot(da[0],da[1]),lb=wis::hypot(db[0],db[1]);
            if(!(la>0 && lb>0)) continue;
            V2 r{da[0]/la+db[0]/lb,da[1]/la+db[1]/lb};
            double lr=wis::hypot(r[0],r[1]);
            if(!(lr>0)) continue;
            const double d=1e-3*std::min(la,lb);
            V2 nq{q[0]+d*r[0]/lr,q[1]+d*r[1]/lr};
            rij[i].first=nq;
            kn[rij[i].second].q=nq;
        }
    }
    // Bij v.scheef_net: een randknoop op een zijde van het dragervierkant ligt er precies op (de
    // randkrommen geven daar ruis als 1e-31). Anders legt de triangulatie langs die zijde
    // driehoeken zonder hoogte, het halveren zet knopen op de ribbe zelf, en die vallen in de
    // STL samen met de randmonsters ("samenvallende kanten").
    if(v.scheef_net) {
        auto vast=[](double& x) {if(std::abs(x)<1e-12) x=0; else if(std::abs(x-1)<1e-12) x=1;};
        for(auto& k:kn) {vast(k.q[0]);vast(k.q[1]);}
        for(auto& l:lussen) for(auto& [q,id]:l) {vast(q[0]);vast(q[1]);}
    }
    // Bij v.scheef_net: de parameters na een vaste lineaire afbeelding L waarin de drager gemiddeld
    // hoekgetrouw is (kleinste kwadraten over de randknopen: P = P0 + A q, L^T L = A^T A). Het
    // omklappen kiest dan op de hoeken daar en niet in de ruimte: bij een sterk scheve drager
    // (du en dv bijna tegengesteld) maken de hoeken in de ruimte smalle driehoeken in de
    // parameters, die in de ruimte omklappen; het halveren deelt die dan zonder einde verder.
    double La=1,Lb=0,Lc=1;
    if(v.scheef_net) {
        double n=0,qm[2]={0,0};
        V3 pm{};
        for(auto& k:kn) {qm[0]+=k.q[0];qm[1]+=k.q[1];pm=pm+g.p[k.id];n+=1;}
        qm[0]/=n;qm[1]/=n;pm=(1/n)*pm;
        double M00=0,M01=0,M11=0;
        V3 R0{},R1{};
        for(auto& k:kn) {
            const double a=k.q[0]-qm[0],b=k.q[1]-qm[1];
            const V3 x=g.p[k.id]-pm;
            M00+=a*a;M01+=a*b;M11+=b*b;
            R0=R0+a*x;R1=R1+b*x;
        }
        const double det=M00*M11-M01*M01;
        if(det>0) {
            const V3 A0=(1/det)*(M11*R0-M01*R1),A1=(1/det)*(M00*R1-M01*R0);
            const double G00=dot(A0,A0),G01=dot(A0,A1),G11=dot(A1,A1);
            if(G00>0) {
                const double a=std::sqrt(G00),b=G01/a,c2=G11-b*b;
                if(c2>0) {La=a;Lb=b;Lc=std::sqrt(c2);}
            }
        }
    }
    auto t=trianguleer(lussen);
    const Id nrand=Id(kn.size());
    // randknopen in de punt van een zwaluwstaart
    std::vector<bool> spits(kn.size(),false);
    for(size_t i=0;i<kn.size();++i) for(V2 q:v.spits)
        if(wis::hypot(kn[i].q[0]-q[0],kn[i].q[1]-q[1])<1e-7) spits[i]=true;
    // Een koorde tussen twee knopen van dezelfde ribbe kan ook in het buurvlak
    // liggen (dezelfde knopen): dan komt die ribbe twee keer voor in het net.
    auto koorde=[&](Id a,Id b) {
        if(a>=nrand || b>=nrand) return false;
        for(int x:opribbe[a]) for(int y:opribbe[b]) if(x>=0 && x==y) return true;
        // in een wig bij een knoop zonder variëteit: ook tussen twee verschillende randen
        if(v.knijp && kn[a].id!=kn[b].id) return true;
        return false;
    };
    std::vector<std::array<Id,3>> d(t.begin(),t.end());
    auto P=[&](Id i)->const V3& {return g.p[kn[i].id];};
    auto orient=[&](Id a,Id b,Id c) {
        V2 p=kn[a].q,q=kn[b].q,w=kn[c].q;
        return (q[0]-p[0])*(w[1]-p[1])-(q[1]-p[1])*(w[0]-p[0]);
    };
    // Zin van een driehoek ook na afronding naar STL-coordinaten (float in mm).
    auto stl=[](V3 p){for(auto& x:p) x=float(x*1000/1000);return p;};
    auto stabiel3=[&](const V3& x,const V3& y,const V3& z) {
        return dot(kruis(y-x,z-x),kruis(stl(y)-stl(x),stl(z)-stl(x)))>0;
    };
    auto stabiel=[&](Id a,Id b,Id c) {
        if(kn[a].id==kn[b].id || kn[b].id==kn[c].id || kn[a].id==kn[c].id) return true;
        return stabiel3(P(a),P(b),P(c));
    };
    // kleinste hoek van een driehoek in de ruimte
    // De hoek hangt alleen van de drie punten af en het omklappen vraagt ze elke ronde
    // opnieuw: bewaard per drietal (alleen opzoeken, geen doorlopen).
    Hoeken hoeken;
    auto hoek=[&](Id a,Id b,Id c) {
        double* plek=hoeken.plek(a,b,c);
        if(plek && *plek>=0) return *plek;
        double m=PI;
        if(v.scheef_net) {
            // in de parameters na L (een vlakke driehoek)
            V2 X[3];
            for(int i=0;i<3;++i) {const V2 q=kn[i==0?a:i==1?b:c].q;X[i]={La*q[0]+Lb*q[1],Lc*q[1]};}
            for(int i=0;i<3;++i) {
                const V2 x{X[(i+1)%3][0]-X[i][0],X[(i+1)%3][1]-X[i][1]},y{X[(i+2)%3][0]-X[i][0],X[(i+2)%3][1]-X[i][1]};
                m=std::min(m,wis::atan2(std::abs(x[0]*y[1]-x[1]*y[0]),x[0]*y[0]+x[1]*y[1]));
            }
        } else {
            V3 X[3]={P(a),P(b),P(c)};
            for(int i=0;i<3;++i) {
                V3 x=X[(i+1)%3]-X[i],y=X[(i+2)%3]-X[i];
                m=std::min(m,wis::atan2(norm(kruis(x,y)),dot(x,y)));
            }
        }
        if(plek) *plek=m;
        return m;
    };
    // gehalveerde ribben komen niet terug door omklappen
    std::set<std::pair<Id,Id>> gehalveerd;
    auto strikt=[&](Id a,Id b,Id c) {
        V2 p=kn[a].q,q=kn[b].q,w=kn[c].q;
        double l1=wis::hypot(q[0]-p[0],q[1]-p[1]),l2=wis::hypot(w[0]-p[0],w[1]-p[1]);
        return orient(a,b,c)>1e-9*l1*l2;
    };
    auto kaart=[&]() {
        Heen h;
        h.v.reserve(3*d.size());
        for(int i=0;i<int(d.size());++i) for(int j=0;j<3;++j) h.v.push_back({{d[i][j],d[i][(j+1)%3]},i});
        h.klaar();
        return h;
    };
    // Omklappen van inwendige ribben zolang de kleinste hoek erop vooruitgaat.
    // Na het halveren: geen omklap naar een diagonaal langer dan de grens die
    // langer is dan de oude, anders keert een gehalveerde ribbe telkens terug.
    double grens=1e300;
    auto klap=[&]() {
        for(int ronde=0;ronde<20;++ronde) {
            Heen heen=kaart();
            bool iets=false;
            std::vector<bool> veranderd(d.size(),false);
            for(auto& [e,t1]:heen) {
                if(e.first>e.second) continue;
                auto it=heen.find({e.second,e.first});
                if(it==heen.end()) continue;
                int t2=it->second;
                if(veranderd[t1] || veranderd[t2]) continue;
                Id a=e.first,b=e.second,c=0,dd=0;
                for(int j=0;j<3;++j) if(d[t1][j]!=a && d[t1][j]!=b) c=d[t1][j];
                for(int j=0;j<3;++j) if(d[t2][j]!=a && d[t2][j]!=b) dd=d[t2][j];
                if(c==dd || kn[c].id==kn[dd].id) continue;
                if(!strikt(a,dd,c) || !strikt(dd,b,c)) continue;
                if(heen.count({c,dd}) || heen.count({dd,c})) continue;
                if(koorde(c,dd)) continue;
                if(!stabiel(a,dd,c) || !stabiel(dd,b,c)) continue;
                if(koorde(a,b)) {
                    // altijd weg, ook als de hoeken er niet op vooruitgaan
                    d[t1]={a,dd,c};
                    d[t2]={dd,b,c};
                    veranderd[t1]=veranderd[t2]=true;
                    iets=true;
                    continue;
                }
                if(gehalveerd.count({std::min(c,dd),std::max(c,dd)})) continue;
                // Een koorde tussen twee randknopen mag altijd weg: dezelfde koorde
                // kan ook in het buurvlak liggen.
                if(grens<1e300 && !(a<nrand && b<nrand)) {
                    double nieuw=norm(P(c)-P(dd));
                    if(nieuw>grens && nieuw>norm(P(a)-P(b))) continue;
                }
                double voor=std::min(hoek(a,b,c),hoek(b,a,dd)),na=std::min(hoek(a,dd,c),hoek(dd,b,c));
                if(!(na>voor+1e-9)) continue;
                d[t1]={a,dd,c};
                d[t2]={dd,b,c};
                veranderd[t1]=veranderd[t2]=true;
                iets=true;
            }
            if(!iets) break;
        }
    };
    klap();
    // inwendige ribben langer dan anderhalve randmonsterafstand halveren
    double doel=1.5*rand;
    grens=doel;
    for(int ronde=0;ronde<30 && doel>0;++ronde) {
        Heen heen=kaart();
        struct Kand {double l;Id a,b;};
        std::vector<Kand> kand;
        // Ook de ribbe tegenover een hoek die in de ruimte gestrekt is en in de
        // parameters veel kleiner: daar vouwt de drager (de punt van een
        // zwaluwstaart) en is de hoek in de ruimte tweemaal die in de parameters.
        // Alleen in de punt zelf (een randknoop, door de begrenzing aangewezen):
        // elders zou de regel bij een ontaarde metriek (dicht bij een pool of
        // bij de punt) eindeloos verder delen.
        auto vouwhoek=[&](int t,Id a,Id b) {
            Id c=0;
            for(int j=0;j<3;++j) if(d[t][j]!=a && d[t][j]!=b) c=d[t][j];
            if(c>=nrand || !spits[c]) return false;
            V3 x=P(a)-P(c),y=P(b)-P(c);
            double h3=wis::atan2(norm(kruis(x,y)),dot(x,y));
            if(!(h3>PI*150/180)) return false;
            V2 pc=kn[c].q,pa=kn[a].q,pb=kn[b].q;
            V2 xa{pa[0]-pc[0],pa[1]-pc[1]},xb{pb[0]-pc[0],pb[1]-pc[1]};
            double h2=wis::atan2(std::abs(xa[0]*xb[1]-xa[1]*xb[0]),xa[0]*xb[0]+xa[1]*xb[1]);
            return h2<.75*h3;
        };
        for(auto& [e,i]:heen) {
            if(e.first>e.second) continue;
            auto j=heen.find({e.second,e.first});
            if(j==heen.end()) continue;
            double l=norm(P(e.first)-P(e.second));
            // De hoekregel is schaalvrij: bij een punt waar du x dv nul wordt blijft
            // ze gelden tot op floatprecisie. Daarom een ondergrens in de lengte.
            if(l>doel || (l>2e-2*doel && (vouwhoek(i,e.first,e.second) || vouwhoek(j->second,e.first,e.second))) ||
               (v.knijp && l>1e-6*doel && koorde(e.first,e.second))) kand.push_back({l,e.first,e.second});
        }
        if(kand.empty() || d.size()>60000) break;
        std::stable_sort(kand.begin(),kand.end(),[](auto& p,auto& q){return p.l>q.l;});
        std::vector<bool> veranderd(d.size(),false);
        int gesplitst=0;
        for(auto& c:kand) {
            auto i1=heen.find({c.a,c.b}),i2=heen.find({c.b,c.a});
            if(i1==heen.end() || i2==heen.end()) continue;
            int t1=i1->second,t2=i2->second;
            if(veranderd[t1] || veranderd[t2]) continue;
            V2 qa=kn[c.a].q,qb=kn[c.b].q,q{.5*(qa[0]+qb[0]),.5*(qa[1]+qb[1])};
            const V3 pm=v.f(q[0],q[1]);
            {
                // niet halveren als een nieuwe driehoek na afronding ontaardt
                auto derde=[&](int ti,Id a,Id b) {
                    for(int j=0;j<3;++j) if(d[ti][j]!=a && d[ti][j]!=b) return d[ti][j];
                    return a;
                };
                Id c1=derde(t1,c.a,c.b),c2=derde(t2,c.a,c.b);
                auto goed=[&](Id x,Id y) {   // driehoek (x, midden, y)
                    return kn[x].id==kn[y].id || stabiel3(P(x),pm,P(y));
                };
                if(!goed(c.a,c1) || !goed(c1,c.b) || !goed(c.b,c2) || !goed(c2,c.a)) continue;
            }
            Id mid=Id(kn.size());
            kn.push_back({q,g.punt(pm)});
            ++gesplitst;
            gehalveerd.insert({std::min(c.a,c.b),std::max(c.a,c.b)});
            auto splits=[&](int ti,Id a,Id b) {
                auto T=d[ti];
                int j=0;
                while(!(T[j]==a && T[(j+1)%3]==b)) ++j;
                Id c3=T[(j+2)%3];
                d[ti]={a,mid,c3};
                d.push_back({mid,b,c3});
                veranderd[ti]=true;
                veranderd.push_back(true);
            };
            splits(t1,c.a,c.b);
            splits(t2,c.b,c.a);
        }
        if(!gesplitst) break;
        klap();
    }
    // Een bijna platte driehoek kan bij het afronden naar STL-coordinaten
    // ontaarden of omklappen: kies dan de andere diagonaal van het paar met een
    // buur, mits beide nieuwe driehoeken ook na afronding hun zin houden.
    {
        Heen heen=kaart();
        for(size_t i=0;i<d.size();++i) {
            if(stabiel(d[i][0],d[i][1],d[i][2])) continue;
            bool ok=false;
            for(int j=0;j<3 && !ok;++j) {
                Id a=d[i][j],b=d[i][(j+1)%3],c=d[i][(j+2)%3];
                auto it=heen.find({b,a});
                if(it==heen.end()) continue;
                int e=it->second;
                Id h=0;
                for(int k=0;k<3;++k) if(d[e][k]!=a && d[e][k]!=b) h=d[e][k];
                if(h==c || kn[h].id==kn[c].id) continue;
                if(!(orient(c,a,h)>0) || !(orient(h,b,c)>0)) continue;
                if(heen.count({c,h}) || heen.count({h,c})) continue;
                if(!stabiel(c,a,h) || !stabiel(h,b,c)) continue;
                d[i]={c,a,h};
                d[e]={h,b,c};
                heen=kaart();
                ok=true;
            }
        }
    }
    for(auto& T:d) {
        Id a=kn[T[0]].id,b=kn[T[1]].id,c=kn[T[2]].id;
        if(a!=b && b!=c && c!=a) g.t.push_back({a,b,c});
    }
}
}
