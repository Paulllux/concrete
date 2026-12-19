// Eigen drager voor een vlak bij een zwaluwstaart.
//
// De drager van een vrij vlak uit de begrenzing is de lap over de omhullende
// rechthoek van zijn lussen, met marge. Bij een zwaluwstaart bevat die rechthoek
// ook de andere tak van de dubbelkromme en de vouw van de lap, die op 1e-5 in de
// parameters langs de tak loopt (in de ruimte 1e-9 van de keerribbe). Een meter
// die de randen op de drager terugzoekt, vindt bij een punt van zo'n rand dan
// meer dan een plaats binnen zijn tolerantie (de andere tak, de vouw).
//
// Zo'n vlak krijgt in de STEP de lap over zijn eigen gebied als drager: een
// Coons-afbeelding van het eenheidsvierkant op het gebied in de parameters van de
// oude drager, met de rand van het vlak als rand van het vierkant. De drager bevat
// dan niets buiten het vlak; de randen (ribben in de ruimte) blijven dezelfde. Net
// en meting gebruiken de oude drager. De vier hoeken zijn de vier scherpste hoeken van de lus; elke zijde is
// een keten van randen, met de overgangen op veelvouden van een macht van een half
// (de B-spline krijgt daar een knoop: veegwand halveert, de meting deelt in vieren).
// Alleen als de afbeelding overal de zin houdt (Jacobiaan positief op een dicht
// rooster) en binnen de oude drager blijft; anders blijft het vlak zoals het was.
#include "veeglichaam.h"
#include <algorithm>
#include <cstdlib>
#include <iostream>
#include <memory>
#include "wis.h"

namespace wkern::lichaam {
bool ribbe_splitsen(Schil&,int,double,int);   // veegspits.cpp
double dichtste_plaats(const Kromme&,V3);      // veegspits.cpp
namespace {
bool spoor() {static bool s=std::getenv("WKERN_TRIMSPOOR")!=nullptr; return s;}

struct Rand {int id;std::function<V2(double)> uv;};
std::vector<Rand> randen(const Vlak& v,size_t l) {
    std::vector<Rand> r;
    for(size_t k=0;k<v.uv[l].size();++k) {
        int p=v.uvribbe[l][k];
        r.push_back({p<0?0:v.lussen[l][p],v.uv[l][k]});
    }
    return r;
}
void zet(Vlak& v,size_t l,const std::vector<Rand>& r) {
    v.lussen[l].clear();v.uv[l].clear();v.uvribbe[l].clear();
    for(auto& x:r) {
        v.uv[l].push_back(x.uv);
        if(x.id) {v.uvribbe[l].push_back(int(v.lussen[l].size()));v.lussen[l].push_back(x.id);}
        else v.uvribbe[l].push_back(-1);
    }
}
double kr(V2 a,V2 b) {return a[0]*b[1]-a[1]*b[0];}
V2 min(V2 a,V2 b) {return {a[0]-b[0],a[1]-b[1]};}
double lengte(V2 a) {return wis::hypot(a[0],a[1]);}

// Een zijde van het vierkant: een keten van randen, elk op [b[j], b[j+1]] van [0,1].
struct Zijde {
    std::vector<std::function<V2(double)>> stuk;
    std::vector<double> b;
    V2 operator()(double t) const {
        t=std::clamp(t,0.,1.);
        size_t j=0;
        while(j+2<b.size() && t>b[j+1]) ++j;
        return stuk[j]((t-b[j])/(b[j+1]-b[j]));
    }
};

// Overgangen op een rooster van 1/64 (de B-spline krijgt daar een knoop: veegwand halveert),
// zo dicht mogelijk bij de gevraagde plaatsen (oplopend in (0,1), een per overgang).
bool dyadisch(const std::vector<double>& doel,std::vector<double>& b) {
    constexpr double n=64;
    const size_t m=doel.size()+1;
    if(double(m)>n) return false;
    b.assign(m+1,0.);
    b[m]=1;
    for(size_t j=1;j<m;++j) {
        double x=std::round(doel[j-1]*n)/n;
        // minstens een stap na de vorige, en ruimte voor de rest
        x=std::max(x,b[j-1]+1/n);
        x=std::min(x,1-double(m-j)/n);
        if(!(x>b[j-1])) return false;
        b[j]=x;
    }
    return true;
}

// Coons-afbeelding van het vierkant op het gebied binnen vier zijden (ketens van krommen):
// onder (P0 -> P1, x), rechts (P1 -> P2, y), boven (P2 -> P3, in de looprichting van rechts naar
// links), links (P3 -> P0, van boven naar onder).
template<class Z> V2 coons(const Z& z,double x,double y) {
    const V2 o=z[0](x),r=z[1](y),b=z[2](1-x),l=z[3](1-y);
    const V2 P0=z[0](0),P1=z[1](0),P2=z[2](0),P3=z[3](0);
    V2 p;
    for(int k=0;k<2;++k)
        p[k]=(1-y)*o[k]+y*b[k]+(1-x)*l[k]+x*r[k]
            -((1-x)*(1-y)*P0[k]+x*(1-y)*P1[k]+x*y*P2[k]+(1-x)*y*P3[k]);
    return p;
}
// Toets van een afbeelding op een rooster van N x N cellen: binnen de oude drager en in elke
// cel beide driehoeken met de zin van de lus. Geeft de kleinste sinus van de hoek tussen de
// afgeleiden (in de parameters), of -1.
template<class F> double toets(const F& psi,int N,double zin) {
    std::vector<V2> p((N+1)*(N+1));
    for(int i=0;i<=N;++i) for(int j=0;j<=N;++j) {
        V2 q=psi(double(i)/N,double(j)/N);
        if(!(q[0]>=-1e-9 && q[0]<=1+1e-9 && q[1]>=-1e-9 && q[1]<=1+1e-9)) return -1;
        p[i*(N+1)+j]=q;
    }
    double kleinste=1;
    for(int i=0;i<N;++i) for(int j=0;j<N;++j) {
        const V2 a=p[i*(N+1)+j],b=p[(i+1)*(N+1)+j],c=p[(i+1)*(N+1)+j+1],d=p[i*(N+1)+j+1];
        const double t1=zin*kr(min(b,a),min(c,a)),t2=zin*kr(min(c,a),min(d,a));
        if(!(t1>0) || !(t2>0)) return -1;
        const V2 ps=min(b,a),pr=min(d,a);
        const double l=lengte(ps)*lengte(pr);
        if(l>0) kleinste=std::min(kleinste,zin*kr(ps,pr)/l);
    }
    return kleinste;
}

using UV=std::function<V2(double)>;
using Afb=std::function<V2(double,double)>;
// De beste Coons-afbeelding van het vierkant op het gebied binnen de lus (randen als krommen in de
// parameters van de drager, in de looprichting), of leeg.
Afb zoek(const std::vector<UV>& lus,int& keuzes_uit) {
    struct R_ {UV uv;};
    std::vector<R_> rij;
    for(auto& f:lus) rij.push_back({f});
    const size_t n=rij.size();
    keuzes_uit=0;
    if(n<4) return {};
    // de randen als veelhoeken in de parameters (voor het zoeken van de hoeken)
    constexpr int M=64;
    std::vector<std::vector<V2>> veel(n);
    std::vector<double> lang(n,0);
    for(size_t k=0;k<n;++k) {
        for(int i=0;i<=M;++i) veel[k].push_back(rij[k].uv(double(i)/M));
        for(int i=0;i<M;++i) lang[k]+=lengte(min(veel[k][i+1],veel[k][i]));
    }
    double opp=0;
    for(auto& q:veel) for(int i=0;i<M;++i) opp+=kr(q[i],q[i+1]);
    if(!(std::abs(opp)>0)) return {};
    const double zin=opp>0?1:-1;
    // draaihoek in elk hoekpunt (begin van rand k)
    auto raak=[](const std::function<V2(double)>& f,bool eind) {
        for(double h:{1./64,1./256,1./1024}) {
            V2 d=eind?min(f(1),f(1-h)):min(f(h),f(0));
            if(lengte(d)>0) return d;
        }
        return V2{0,0};
    };
    std::vector<size_t> kand;
    for(size_t k=0;k<n;++k) {
        V2 a=raak(rij[(k+n-1)%n].uv,true),b=raak(rij[k].uv,false);
        if(wis::atan2(zin*kr(a,b),a[0]*b[0]+a[1]*b[1])>15*PI/180) kand.push_back(k);
    }
    if(kand.size()<4 || kand.size()>14) return {};
    // De zijden bij een keuze van vier hoeken (looprichting). De overgangen van een zijde liggen
    // op de verhoudingen van de lengtes, of (variant 1-4) waar haar hoekpunten het dichtst bij de
    // overstaande zijde liggen: dan staan de sporten van de Coons-afbeelding ook in een sterk
    // gebogen strook (een vlak rond de tong van een zwaluwstaart) dwars.
    auto doelen=[&](const std::array<size_t,4>& hoek,int i) {
        std::vector<double> d,l;
        double tot=0;
        for(size_t k=hoek[i];k!=hoek[(i+1)%4];k=(k+1)%n) {l.push_back(lang[k]);tot+=lang[k];}
        double som=0;
        for(size_t j=0;j+1<l.size();++j) {som+=l[j];d.push_back(som/std::max(tot,1e-300));}
        return d;
    };
    auto zijden=[&](const std::array<size_t,4>& hoek,int variant,auto stuk,std::array<Zijde,4>& z) {
        std::array<std::vector<double>,4> d;
        for(int i=0;i<4;++i) d[i]=doelen(hoek,i);
        for(int i=0;i<4;++i) {
            z[i].stuk.clear();
            for(size_t k=hoek[i];k!=hoek[(i+1)%4];k=(k+1)%n) z[i].stuk.push_back(stuk(k));
        }
        if(variant) {
            const int i=variant-1,o=(i+2)%4;   // zijde i volgt de overstaande zijde o
            if(d[i].empty()) return false;
            Zijde zo;
            zo.stuk=z[o].stuk;
            if(!dyadisch(d[o],zo.b)) return false;
            constexpr int K=256;
            std::vector<V2> pt(K+1);
            for(int j=0;j<=K;++j) pt[j]=zo(double(j)/K);
            std::vector<double> nd;
            size_t k=hoek[i];
            for(size_t j=0;j<d[i].size();++j) {
                k=(k+1)%n;
                const V2 q=veel[k][0];
                int beste=0;
                double bd=1e300;
                for(int t=0;t<=K;++t) {double e=lengte(min(pt[t],q));if(e<bd) {bd=e;beste=t;}}
                const double x=1-double(beste)/K;   // de overstaande zijde loopt andersom
                if(!(x>0 && x<1) || (!nd.empty() && !(x>nd.back()))) return false;
                nd.push_back(x);
            }
            d[i]=nd;
        }
        for(int i=0;i<4;++i) if(!dyadisch(d[i],z[i].b)) return false;
        return true;
    };
    auto snel=[&](size_t k) {
        const std::vector<V2>* q=&veel[k];
        return std::function<V2(double)>([q,M](double t) {
            double x=std::clamp(t,0.,1.)*M;
            int i=std::min(int(x),M-1);
            x-=i;
            return V2{(*q)[i][0]+x*((*q)[i+1][0]-(*q)[i][0]),(*q)[i][1]+x*((*q)[i+1][1]-(*q)[i][1])};
        });
    };
    // alle keuzes van vier hoeken en varianten, de beste (grootste kleinste sinus) eerst
    struct Keuze {double q;std::array<size_t,4> hoek;int variant;};
    std::vector<Keuze> keuzes;
    const size_t m=kand.size();
    for(size_t a=0;a<m;++a) for(size_t b=a+1;b<m;++b) for(size_t c=b+1;c<m;++c) for(size_t d=c+1;d<m;++d)
    for(int variant=0;variant<5;++variant) {
        std::array<size_t,4> hoek{kand[a],kand[b],kand[c],kand[d]};
        std::array<Zijde,4> z;
        if(!zijden(hoek,variant,snel,z)) continue;
        double q=toets([&](double x,double y){return coons(z,x,y);},48,zin);
        if(q>1e-3) keuzes.push_back({q,hoek,variant});
    }
    std::stable_sort(keuzes.begin(),keuzes.end(),[](auto& x,auto& y){return x.q>y.q;});
    keuzes_uit=int(keuzes.size());
    for(size_t i=0;i<keuzes.size() && i<3;++i) {
        auto Z=std::make_shared<std::array<Zijde,4>>();
        if(!zijden(keuzes[i].hoek,keuzes[i].variant,[&](size_t k){return rij[k].uv;},*Z)) continue;
        Afb psi=[Z](double x,double y){return coons(*Z,x,y);};
        if(toets(psi,96,zin)>0) return psi;
    }
    return {};
}

bool eigen(Schil& s,size_t fi) {
    Vlak& v=s.vlakken[fi];
    if(!v.f || v.uv.size()!=1 || v.knijp) return false;
    std::vector<UV> lus;
    for(auto& r:randen(v,0)) lus.push_back(r.uv);
    int keuzes=0;
    Afb psi=zoek(lus,keuzes);
    if(!psi) {
        if(spoor()) std::cerr<<"eigen drager vlak "<<fi<<": geen Coons-afbeelding ("<<keuzes<<" keuzes)\n";
        return false;
    }
    const Veld f=v.f;
    v.eigen=[f,psi](double x,double y){V2 p=psi(x,y);return f(std::clamp(p[0],0.,1.),std::clamp(p[1],0.,1.));};
    v.regeltoets=false;
    if(spoor()) std::cerr<<"eigen drager vlak "<<fi<<"\n";
    return true;
}

// Een vlak rond de tong van een zwaluwstaart kan een smalle hals hebben (de dubbelkromme komt tot
// op 3e-3 van een zijde van de lap): dan staan de sporten van geen Coons-afbeelding dwars. Het vlak
// wordt daar gesplitst langs de kortste koorde tussen twee delen van de lus die langs de lus ver uit
// elkaar liggen (een rechte in de parameters), als beide delen een Coons-afbeelding hebben.
bool hals(Schil& s,size_t fi) {
    if(!s.vlakken[fi].f || s.vlakken[fi].uv.size()!=1 || s.vlakken[fi].knijp) return false;
    auto rij=randen(s.vlakken[fi],0);
    const size_t n=rij.size();
    constexpr int M=64;
    struct Monster {size_t k;double t;V2 p;double s;};
    std::vector<Monster> m;
    double tot=0;
    for(size_t k=0;k<n;++k) for(int i=0;i<M;++i) {
        V2 p=rij[k].uv(double(i)/M);
        if(!m.empty()) tot+=lengte(min(p,m.back().p));
        m.push_back({k,double(i)/M,p,tot});
    }
    tot+=lengte(min(m.front().p,m.back().p));
    auto binnen=[&](V2 q) {
        bool in=false;
        for(size_t i=0,j=m.size()-1;i<m.size();j=i++) {
            const V2 a=m[i].p,b=m[j].p;
            if(((a[1]>q[1])!=(b[1]>q[1])) && q[0]<(b[0]-a[0])*(q[1]-a[1])/(b[1]-a[1])+a[0]) in=!in;
        }
        return in;
    };
    // de koorde met de kleinste verhouding lengte / afstand langs de lus
    double beste=1e300;
    size_t ba=0,bb=0;
    for(size_t i=0;i<m.size();++i) for(size_t j=i+1;j<m.size();++j) {
        const double langs=std::min(m[j].s-m[i].s,tot-(m[j].s-m[i].s));
        const double d=lengte(min(m[i].p,m[j].p));
        if(!(langs>.1*tot) || !(d<beste*langs)) continue;
        bool goed=true;
        for(int k=1;k<8 && goed;++k) {
            const double t=k/8.;
            goed=binnen({m[i].p[0]+t*(m[j].p[0]-m[i].p[0]),m[i].p[1]+t*(m[j].p[1]-m[i].p[1])});
        }
        if(!goed) continue;
        beste=d/langs;ba=i;bb=j;
    }
    if(!(beste<.05)) return false;
    // verfijnen langs beide randen (afwisselend het dichtste punt)
    size_t ka=m[ba].k,kb=m[bb].k;
    double ta=m[ba].t,tb=m[bb].t;
    auto dicht=[](const UV& f,V2 q,double a,double b) {
        for(int i=0;i<60;++i) {
            double x1=(2*a+b)/3,x2=(a+2*b)/3;
            if(lengte(min(f(x1),q))<lengte(min(f(x2),q))) b=x2; else a=x1;
        }
        return (a+b)/2;
    };
    for(int it=0;it<8;++it) {
        ta=dicht(rij[ka].uv,rij[kb].uv(tb),std::max(0.,ta-1./M),std::min(1.,ta+1./M));
        tb=dicht(rij[kb].uv,rij[ka].uv(ta),std::max(0.,tb-1./M),std::min(1.,tb+1./M));
    }
    // een eind bij een hoekpunt wordt dat hoekpunt
    auto hoek=[](size_t& k,double& t,size_t n_) {if(t<1e-3) t=0; else if(t>1-1e-3) {t=0;k=(k+1)%n_;}};
    hoek(ka,ta,n);hoek(kb,tb,n);
    if(ka==kb || (ka>kb)) {
        if(ka==kb) return false;
        std::swap(ka,kb);std::swap(ta,tb);
    }
    const V2 pa=rij[ka].uv(ta),pb=rij[kb].uv(tb);
    // de twee lussen in de parameters: A van pa langs de lus tot pb, dan de koorde terug; B de rest
    auto stuk=[](const UV& f,double a,double b){return UV([f,a,b](double t){return f(a+t*(b-a));});};
    auto koorde=[](V2 a,V2 b){return UV([a,b](double t){return V2{a[0]+t*(b[0]-a[0]),a[1]+t*(b[1]-a[1])};});};
    std::vector<UV> A,B;
    if(ta>0) A.push_back(stuk(rij[ka].uv,ta,1)); else A.push_back(rij[ka].uv);
    for(size_t k=ka+1;k<kb;++k) A.push_back(rij[k].uv);
    if(tb>0) A.push_back(stuk(rij[kb].uv,0,tb));
    A.push_back(koorde(pb,pa));
    if(tb>0) B.push_back(stuk(rij[kb].uv,tb,1)); else B.push_back(rij[kb].uv);
    for(size_t k=(kb+1)%n;k!=ka;k=(k+1)%n) B.push_back(rij[k].uv);
    if(ta>0) B.push_back(stuk(rij[ka].uv,0,ta));
    B.push_back(koorde(pa,pb));
    int ka_=0,kb_=0;
    if(!zoek(A,ka_) || !zoek(B,kb_)) {
        if(spoor()) std::cerr<<"hals vlak "<<fi<<": delen zonder Coons-afbeelding\n";
        return false;
    }
    // splitsen: punten (bestaand hoekpunt of een nieuw punt op de ribbe), koorde als nieuwe ribbe
    const Veld g=s.vlakken[fi].f;
    auto punt=[&](size_t k,double t)->int {
        const int id=rij[k].id;
        if(!id) return -1;
        const auto& e=s.ribben[std::abs(id)-1];
        if(t==0) return id>0?e.a:e.b;
        const V2 q=rij[k].uv(t);
        const V3 x=g(q[0],q[1]);
        const double tr=dichtste_plaats(e.f,x);
        if(!(norm(e.f(tr)-x)<1e-9*std::max(1.,norm(x)))) return -1;
        s.punten.push_back(e.f(tr));
        const int iq=int(s.punten.size())-1;
        if(!ribbe_splitsen(s,std::abs(id)-1,tr,iq)) {s.punten.pop_back();return -1;}
        return iq;
    };
    // eerst toetsen dat beide eindpunten te maken zijn (geen ingestorte rand)
    if(!rij[ka].id || !rij[kb].id) return false;
    const int ia=punt(ka,ta);
    if(ia<0) return false;
    const int ib=punt(kb,tb);
    if(ib<0) weiger("hals: tweede eind van de koorde niet op zijn ribbe");
    {
        const V3 xa=s.punten[ia],xb=s.punten[ib],ga=g(pa[0],pa[1]),gb=g(pb[0],pb[1]);
        s.ribben.push_back({ia,ib,[g,pa,pb,xa,xb,ga,gb](double t) {
            V2 q{pa[0]+t*(pb[0]-pa[0]),pa[1]+t*(pb[1]-pa[1])};
            return g(q[0],q[1])+(1-t)*(xa-ga)+t*(xb-gb);
        }});
    }
    const int ic=int(s.ribben.size());
    // de lus na het splitsen: zoek de randen die in ia en ib eindigen
    auto r2=randen(s.vlakken[fi],0);
    const size_t n2=r2.size();
    auto eind=[&](const Rand& r)->int {
        if(!r.id) return -1;
        const auto& e=s.ribben[std::abs(r.id)-1];
        return r.id>0?e.b:e.a;
    };
    size_t ea=n2,eb=n2;
    for(size_t k=0;k<n2;++k) {if(eind(r2[k])==ia) ea=k; if(eind(r2[k])==ib) eb=k;}
    if(ea==n2 || eb==n2) weiger("hals: lus na het splitsen niet terug te vinden");
    std::vector<Rand> la,lb;
    for(size_t k=(ea+1)%n2;;k=(k+1)%n2) {la.push_back(r2[k]);if(k==eb) break;}
    la.push_back({-ic,koorde(pb,pa)});
    for(size_t k=(eb+1)%n2;;k=(k+1)%n2) {lb.push_back(r2[k]);if(k==ea) break;}
    lb.push_back({ic,koorde(pa,pb)});
    Vlak kopie=s.vlakken[fi];
    zet(s.vlakken[fi],0,la);
    zet(kopie,0,lb);
    s.vlakken.push_back(std::move(kopie));
    if(spoor()) std::cerr<<"hals vlak "<<fi<<": gesplitst in "<<fi<<" en "<<s.vlakken.size()-1<<", koorde "<<norm(s.punten[ia]-s.punten[ib])<<"\n";
    return true;
}
}

// Elk vrij vlak met een zwaluwstaart (Vlak::spits) of een vouw in de drager (Vlak::vouw) vanaf eerste
// krijgt zo mogelijk een eigen drager.
int eigen_dragers(Schil& s,size_t eerste) {
    int n=0;
    const size_t eind=s.vlakken.size();
    for(size_t fi=eerste;fi<eind;++fi) {
        if((s.vlakken[fi].spits.empty() && !s.vlakken[fi].vouw) || s.vlakken[fi].uv.empty()) continue;
        if(eigen(s,fi)) {++n;continue;}
        if(s.vlakken[fi].spits.empty()) continue;
        const size_t nieuw=s.vlakken.size();
        if(hals(s,fi) && eigen(s,fi) && eigen(s,nieuw)) n+=2;
    }
    return n;
}
}
