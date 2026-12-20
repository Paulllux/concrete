// Meting van een getrimd vrij vlak, adaptief (Schil::vrij: drager f op [0,1]^2,
// lussen in de parameters van f).
//
// Zoals uvmaat (veegtrimmaat.cpp) met de stelling van Green: de integraal van g
// over het gebied is de kringintegraal van G(u,v) dv, met G de primitieve van g in u.
// Twee fouten, apart naar nul gebracht in plaats van samen de orde te verdubbelen:
//
// - het rooster van G. Het ligt over de omhullende rechthoek van de lussen (niet over
//   het hele dragervierkant) en groeit tot de kringintegraal over een vaste randverdeling
//   niet meer verandert;
// - de kringintegraal. Per rand panelen van Gausspunten; de afgeleide van de rand komt
//   uit de interpolant door die punten (geen eindige verschillen). Een paneel wordt
//   gehalveerd waar het van zijn twee helften verschilt: bij een knik van een stuksgewijs
//   berekende snijkromme, een staart naar een ontaard eind, een wortel aan een eind.
//
// Geeft false als een van beide niet convergeert; meet() valt dan terug op uvmaat.
#include "veeglichaam.h"
#include <algorithm>
#include <array>
#include <cmath>
#include <functional>
#include <iterator>
#include <map>
#include <memory>
#include <cstdlib>
#include <iostream>
#include "wis.h"

namespace wkern::lichaam {
namespace {
// Gauss-Legendre op [0,1], met barycentrische gewichten en de afgeleide van de
// interpolant in de knopen.
struct Regel {
    int n=0;
    std::vector<double> x,w,bary,D;
    // barycentrische gewichten en afgeleidematrix uit de knopen
    void afwerken() {
        bary.resize(n);
        for(int i=0;i<n;++i) {
            double b=1;
            for(int k=0;k<n;++k) if(k!=i) b*=x[i]-x[k];
            bary[i]=1/b;
        }
        D.assign(size_t(n)*n,0);
        for(int i=0;i<n;++i) {
            double s=0;
            for(int j=0;j<n;++j) if(j!=i) {
                double d=bary[j]/bary[i]/(x[i]-x[j]);
                D[size_t(i)*n+j]=d;
                s+=d;
            }
            D[size_t(i)*n+i]=-s;
        }
    }
    void basis(double t,double* L) const {
        for(int i=0;i<n;++i) if(t==x[i]) {
            for(int k=0;k<n;++k) L[k]=0;
            L[i]=1;
            return;
        }
        double s=0;
        for(int i=0;i<n;++i) {L[i]=bary[i]/(t-x[i]);s+=L[i];}
        for(int i=0;i<n;++i) L[i]/=s;
    }
};
const Regel& regel(int n) {
    static thread_local std::map<int,Regel> cache;
    auto it=cache.find(n);
    if(it!=cache.end()) return it->second;
    Regel g;
    g.n=n;
    g.x.resize(n);
    g.w.resize(n);
    auto legendre=[n](double x,double& dp) {
        double p0=1,p1=x;
        for(int k=2;k<=n;++k) {double p2=((2*k-1)*x*p1-(k-1)*p0)/k;p0=p1;p1=p2;}
        dp=n*(x*p1-p0)/(x*x-1);
        return p1;
    };
    for(int i=0;i<n;++i) {
        double x=wis::cos(PI*(i+.75)/(n+.5)),dp=0;
        for(int stap=0;stap<100;++stap) {
            double dx=legendre(x,dp)/dp;
            x-=dx;
            if(std::abs(dx)<1e-16) break;
        }
        legendre(x,dp);
        g.x[i]=.5*(1-x);
        g.w[i]=1/((1-x*x)*dp*dp);
    }
    g.afwerken();
    return cache.emplace(n,std::move(g)).first->second;
}

// Gauss-Lobatto op [0,1]: de einden zijn knopen, zodat opeenvolgende panelen van een
// rand in hetzelfde punt aansluiten.
const Regel& lobatto(int n) {
    static thread_local std::map<int,Regel> cache;
    auto it=cache.find(n);
    if(it!=cache.end()) return it->second;
    Regel g;
    g.n=n;
    g.x.resize(n);
    g.w.resize(n);
    const int N=n-1;
    for(int i=0;i<n;++i) {
        double x=i==0?1:i==N?-1:wis::cos(PI*i/N),p0=1,p1=x;
        for(int stap=0;stap<100;++stap) {
            p0=1;
            p1=x;
            for(int k=2;k<=N;++k) {double p2=((2*k-1)*x*p1-(k-1)*p0)/k;p0=p1;p1=p2;}
            if(i==0 || i==N) break;
            double dx=(x*p1-p0)/((N+1)*p1);
            x-=dx;
            if(std::abs(dx)<1e-16) {
                p0=1;
                p1=x;
                for(int k=2;k<=N;++k) {double p2=((2*k-1)*x*p1-(k-1)*p0)/k;p0=p1;p1=p2;}
                break;
            }
        }
        g.x[i]=.5*(1-x);
        g.w[i]=1/(N*(N+1)*p1*p1);
    }
    g.afwerken();
    return cache.emplace(n,std::move(g)).first->second;
}

template<class F> V3 afgeleide(F f,double t) {
    double h=std::min({.0001,t/3,(1-t)/3});
    return (1/(12*h))*(8*(f(t+h)-f(t-h))-(f(t+2*h)-f(t-2*h)));
}

// Dichtheden van inhoud en oppervlakte op K x K panelen van N x N Gausspunten over
// de rechthoek [u0,u1] x [v0,v1], met hun primitieve in u vanaf u0.
struct Rooster {
    static constexpr int NMAX=128;
    int K,N,M;
    double u0,u1,v0,v1;
    const Regel& q;
    std::vector<double> gi,go;   // [j*M+i]: rij j (v), kolom i (u)
    std::vector<double> ci,co;   // [j*(K+1)+p]: integraal over de panelen links van p
    Rooster(const Vlak& v,V3 oorsprong,int K_,int N_,double a0,double a1,double b0,double b1)
        :K(K_),N(N_),M(K_*N_),u0(a0),u1(a1),v0(b0),v1(b1),q(regel(N_)) {
        gi.resize(size_t(M)*M);
        go.resize(size_t(M)*M);
        ci.assign(size_t(M)*(K+1),0);
        co.assign(size_t(M)*(K+1),0);
        const double du=(u1-u0)/K,dv=(v1-v0)/K;
        for(int j=0;j<M;++j) {
            const double t=v0+dv*(j/N+q.x[j%N]);
            for(int i=0;i<M;++i) {
                const double u=u0+du*(i/N+q.x[i%N]);
                auto p=afgeleide([&](double s){return v.f(s,t);},u);
                auto r=afgeleide([&](double s){return v.f(u,s);},t);
                V3 nrm=kruis(p,r);
                gi[size_t(j)*M+i]=dot(v.f(u,t)-oorsprong,nrm)/3;
                if(v.normaal) {
                    // glad over een vouw buiten het gebied
                    V3 e=v.normaal(u,t);
                    go[size_t(j)*M+i]=dot(nrm,e)/norm(e);
                } else go[size_t(j)*M+i]=norm(nrm);
            }
            for(int p=0;p<K;++p) {
                double si=0,so=0;
                for(int i=0;i<N;++i) {
                    si+=q.w[i]*gi[size_t(j)*M+p*N+i];
                    so+=q.w[i]*go[size_t(j)*M+p*N+i];
                }
                ci[size_t(j)*(K+1)+p+1]=ci[size_t(j)*(K+1)+p]+du*si;
                co[size_t(j)*(K+1)+p+1]=co[size_t(j)*(K+1)+p]+du*so;
            }
        }
    }
    // Ligt het punt meer dan een afronding buiten de rechthoek?
    bool buiten(V2 p) const {
        const double e=1e-9;
        return p[0]<u0-e || p[0]>u1+e || p[1]<v0-e || p[1]>v1+e;
    }
    void G(V2 p,double& a,double& b) const {
        double x=std::clamp((p[0]-u0)/(u1-u0),0.,1.)*K,y=std::clamp((p[1]-v0)/(v1-v0),0.,1.)*K;
        int pu=std::min(int(x),K-1),pv=std::min(int(y),K-1);
        const double lu=x-pu,du=(u1-u0)/K;
        // integralen van de basis van paneel pu over [0,lu]
        double c[NMAX],L[NMAX];
        for(int i=0;i<N;++i) c[i]=0;
        for(int k=0;k<N;++k) {
            q.basis(lu*q.x[k],L);
            const double w=q.w[k]*lu*du;
            for(int i=0;i<N;++i) c[i]+=w*L[i];
        }
        q.basis(y-pv,L);
        a=b=0;
        for(int jj=0;jj<N;++jj) {
            const size_t j=size_t(pv)*N+jj;
            double hi=ci[j*(K+1)+pu],ho=co[j*(K+1)+pu];
            const double* ri=&gi[j*M+size_t(pu)*N];
            const double* ro=&go[j*M+size_t(pu)*N];
            for(int i=0;i<N;++i) {hi+=c[i]*ri[i];ho+=c[i]*ro[i];}
            a+=L[jj]*hi;
            b+=L[jj]*ho;
        }
    }
};

// Een paneel van een rand: de punten in de parameters en het gewicht maal dv.
constexpr int MP=13;
struct Paneel {
    double a,b;
    std::array<V2,MP> q;
    std::array<double,MP> wdv;
    Maat waarde;
};
Paneel paneel(const std::function<V2(double)>& k,double a,double b) {
    const Regel& g=lobatto(MP);
    Paneel p;
    p.a=a;
    p.b=b;
    // de einden precies in a en b: het volgende paneel begint in hetzelfde punt
    for(int i=0;i<MP;++i) p.q[i]=k(i==0?a:i==MP-1?b:a+(b-a)*g.x[i]);
    for(int i=0;i<MP;++i) {
        double d=0;
        for(int j=0;j<MP;++j) d+=g.D[size_t(i)*MP+j]*p.q[j][1];
        p.wdv[i]=g.w[i]*d;
    }
    return p;
}
bool reken(Paneel& p,const Rooster& r) {
    p.waarde={};
    bool binnen=true;
    for(int i=0;i<MP;++i) {
        if(r.buiten(p.q[i])) binnen=false;
        double a,b;
        r.G(p.q[i],a,b);
        p.waarde.volume+=p.wdv[i]*a;
        p.waarde.opp+=p.wdv[i]*b;
    }
    return binnen;
}
// Een stuk van een rand met zijn twee helften; fout = verschil tussen beide.
// Ruis op de rand zelf (een slecht geconditioneerde snijkromme) haalt halveren niet weg:
// de fout van de twee helften samen blijft die van het stuk, verdeeld over beide. Bij
// een knik of een wortel daalt de som; bij een kort afwijkend stuk blijft de fout in
// een van de helften. stil telt de generaties met ruisgedrag op rij; bij drie: vast.
struct Stuk {
    int rand;
    double ouderfout=-1;
    int stil=0;
    bool vast=false;
    bool nieuw=true;
    Paneel heel,links,rechts;
    Maat som() const {return {links.waarde.volume+rechts.waarde.volume,links.waarde.opp+rechts.waarde.opp};}
};
}

// L is de lengtemaat van de hele schil: de grens voor ruis op de randen is relatief
// tot het lichaam, zoals bij de hoogste orde van de ordeladder in meet().
bool uvmaat_adaptief(const Vlak& v,V3 oorsprong,double L,Maat& uit) {
    std::vector<const std::function<V2(double)>*> randen;
    for(auto& lus:v.uv) for(auto& k:lus) randen.push_back(&k);
    if(randen.empty()) return false;
    std::vector<Stuk> stukken;
    auto maak=[&](int rand,const Paneel* heel,double a,double b) {
        Stuk s;
        s.rand=rand;
        s.heel=heel?*heel:paneel(*randen[rand],a,b);
        s.links=paneel(*randen[rand],a,.5*(a+b));
        s.rechts=paneel(*randen[rand],.5*(a+b),b);
        return s;
    };
    for(int i=0;i<int(randen.size());++i) stukken.push_back(maak(i,nullptr,0,1));
    // omhullende rechthoek van de lussen, met een marge
    double lo[2]={1,1},hi[2]={0,0};
    for(auto& s:stukken) for(auto* p:{&s.links,&s.rechts}) for(auto& q:p->q) for(int c=0;c<2;++c) {
        if(!std::isfinite(q[c])) return false;
        lo[c]=std::min(lo[c],q[c]);
        hi[c]=std::max(hi[c],q[c]);
    }
    const double krap_lo[2]={lo[0],lo[1]},krap_hi[2]={hi[0],hi[1]};
    for(int c=0;c<2;++c) {
        const double m=.1*(hi[c]-lo[c])+1e-6;
        lo[c]=std::max(0.,lo[c]-m);
        hi[c]=std::min(1.,hi[c]+m);
        if(!(hi[c]>lo[c])) return false;
    }
    bool heelvlak=false;
    // krap: de rechthoek zonder marge (tweede poging, zie onder); een punt erbuiten is dan een mislukking
    bool krap=false;
    std::unique_ptr<Rooster> r,vorig;
    auto rooster=[&](int N) {
        vorig=std::move(r);
        r=heelvlak?std::make_unique<Rooster>(v,oorsprong,4,N,0.,1.,0.,1.)
                  :std::make_unique<Rooster>(v,oorsprong,2,N,lo[0],hi[0],lo[1],hi[1]);
    };
    // som over alle stukken met het rooster x; false als een punt buiten de rechthoek valt
    auto som=[&](Maat& m,double& fv,double& fo) {
        m={};
        fv=fo=0;
        for(auto& s:stukken) {
            Maat k=s.som();
            m.volume+=k.volume;
            m.opp+=k.opp;
            fv+=std::abs(k.volume-s.heel.waarde.volume);
            fo+=std::abs(k.opp-s.heel.waarde.opp);
        }
    };
    auto totaal=[&](const Rooster& x,Maat& m,double& fv,double& fo) {
        bool binnen=true;
        for(auto& s:stukken) for(auto* p:{&s.heel,&s.links,&s.rechts}) if(!reken(*p,x)) binnen=false;
        som(m,fv,fo);
        return binnen || heelvlak;
    };
    static const int ordes[]={8,12,16,24,32,48,64,96,128};
    size_t orde=0;
    Maat m;
    double fv=0,fo=0;
    // Het rooster verfijnen tot de kringintegraal over de huidige stukken stilstaat.
    auto verfijn_rooster=[&]() {
        for(;;) {
            if(!r) {
                rooster(ordes[orde]);
                if(!totaal(*r,m,fv,fo)) {
                    if(krap) return false;
                    heelvlak=true;
                    r.reset();
                    continue;
                }
            }
            if(vorig) {
                Maat a;
                double x,y;
                totaal(*vorig,a,x,y);
                totaal(*r,m,fv,fo);
                if(!std::isfinite(m.volume+m.opp)) return false;
                if(std::abs(a.volume-m.volume)<2.5e-11*(1+std::abs(m.volume)) &&
                   std::abs(a.opp-m.opp)<2.5e-11*(1+std::abs(m.opp))) return true;
            }
            if(++orde>=std::size(ordes)) return false;
            rooster(ordes[orde]);
            if(!totaal(*r,m,fv,fo)) {
                if(krap) return false;
                heelvlak=true;
                r.reset();
                vorig.reset();
            }
        }
    };
    static const bool spoor=std::getenv("WKERN_MEETSPOOR")!=nullptr;
    auto faal=[&](const char* waar) {
        if(spoor) std::cerr<<"  adaptief faalt: "<<waar<<" orde "<<ordes[std::min(orde,std::size(ordes)-1)]<<" heelvlak "<<heelvlak
            <<" stukken "<<stukken.size()<<" fout "<<fv<<" "<<fo<<" maat "<<m.volume<<" "<<m.opp<<"\n";
        return false;
    };
    if(!verfijn_rooster()) {
        // De drager kan net buiten het vlak ontaarden: een pool of vouw op de rand (de lap van een
        // omhullende, met marge voortgezet buiten haar domein). Dan heeft |du x dv| daar een knik en
        // convergeert de oppervlakte in de rechthoek met marge maar algebraisch. Tweede poging op
        // de omhullende rechthoek van de lussen zelf.
        if(heelvlak) return faal("rooster");
        krap=true;
        for(int c=0;c<2;++c) {lo[c]=krap_lo[c];hi[c]=krap_hi[c];}
        r.reset();
        vorig.reset();
        orde=0;
        if(!verfijn_rooster()) return faal("rooster krap");
    }
    // De randen verfijnen waar de fout zit.
    for(int ronde=0;;++ronde) {
        const double tv=5e-11*(1+std::abs(m.volume)),to=5e-11*(1+std::abs(m.opp));
        std::vector<size_t> rij;
        std::vector<double> fout(stukken.size()),dv(stukken.size()),dopp(stukken.size());
        for(size_t i=0;i<stukken.size();++i) {
            auto& s=stukken[i];
            Maat k=s.som();
            dv[i]=std::abs(k.volume-s.heel.waarde.volume);
            dopp[i]=std::abs(k.opp-s.heel.waarde.opp);
            fout[i]=std::max(dv[i]/tv,dopp[i]/to);
        }
        double open=0,ruisv=0,ruiso=0;
        for(size_t i=0;i<stukken.size();++i) {
            auto& s=stukken[i];
            if(s.nieuw) {
                s.nieuw=false;
                if(s.ouderfout>=0) {
                    // de twee helften van hetzelfde stuk staan naast elkaar
                    auto& z=stukken[i+1];
                    z.nieuw=false;
                    const double e=fout[i]+fout[i+1];
                    const bool ruis=e>=.6*s.ouderfout && std::min(fout[i],fout[i+1])>=.1*e;
                    s.stil=z.stil=ruis?s.stil+1:0;
                    s.vast=s.stil>=3;
                    z.vast=s.vast;
                }
            }
            if(s.vast) {
                ruisv+=dv[i];
                ruiso+=dopp[i];
            } else {
                open+=fout[i];
                rij.push_back(i);
            }
        }
        if(open<1) {
            // Ruis op de randen: zelfde grens als de ordeladder van meet().
            if(!(ruisv<1e-9*(L*L*L+std::abs(m.volume)) && ruiso<1e-9*(L*L+std::abs(m.opp))))
                return faal("ruis op een rand");
            // Met de fijnere randen opnieuw: staat het rooster nog stil?
            const size_t was=orde;
            if(!verfijn_rooster()) return faal("rooster na randen");
            if(orde==was) break;
            for(auto& s:stukken) s.nieuw=false;
            continue;
        }
        if(ronde>80 || stukken.size()>6000) return faal("randen");
        // De stukken met de grootste fout halveren, tot de rest samen onder de helft van de grens blijft.
        std::stable_sort(rij.begin(),rij.end(),[&](size_t a,size_t b){return fout[a]<fout[b];});
        double rest=0;
        std::vector<bool> deel(stukken.size(),false);
        for(size_t i:rij) {
            rest+=fout[i];
            if(rest>.5) deel[i]=true;
        }
        std::vector<Stuk> nieuw;
        bool binnen=true;
        nieuw.reserve(stukken.size()+stukken.size()/2);
        for(size_t i=0;i<stukken.size();++i) {
            auto& s=stukken[i];
            if(!deel[i]) {nieuw.push_back(s);continue;}
            if(!(s.links.b-s.links.a>1e-13)) return faal("stuk te kort");
            for(auto* h:{&s.links,&s.rechts}) {
                nieuw.push_back(maak(s.rand,h,h->a,h->b));
                nieuw.back().ouderfout=fout[i];
                nieuw.back().stil=s.stil;
                for(auto* p:{&nieuw.back().links,&nieuw.back().rechts}) if(!reken(*p,*r)) binnen=false;
            }
        }
        stukken.swap(nieuw);
        som(m,fv,fo);
        if(!binnen && krap) return faal("buiten de krappe rechthoek");
        if(!binnen && !heelvlak) {
            // een rand komt buiten de rechthoek: verder op het hele dragervierkant
            heelvlak=true;
            r.reset();
            vorig.reset();
            orde=0;
            if(!verfijn_rooster()) return faal("rooster heel vlak");
        }
    }
    if(spoor) std::cerr<<"  adaptief: orde "<<ordes[orde]<<" heelvlak "<<heelvlak<<" krap "<<krap<<" stukken "<<stukken.size()<<" randen "<<randen.size()
        <<" rechthoek "<<(hi[0]-lo[0])*(hi[1]-lo[1])<<"\n";
    if(!(m.opp>0 && std::isfinite(m.opp+m.volume))) return false;
    uit=m;
    return true;
}
}
