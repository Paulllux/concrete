// Dunne spitsen van een zwaluwstaart als eigen vlak.
//
// Waar een zwaluwstaart zeer dun is (de tak van de dubbelkromme ligt bijna op
// de vouw van de lap), loopt het vlak bij de punt uit in een spits: een zijde
// van de lap komt aan in een hoekpunt V en de korte tak van de dubbelkromme
// keert daar terug, langs dezelfde zijde, tot het samenvalpunt S. De spits is
// smal (de breedte is een klein deel van haar lengte) en ligt in de lap in het
// samengedrukte gebied bij de vouw: in de parameters van de lap is ze een gewoon
// driehoekje, in de ruimte bijna een lijn. Een meter die de randen op de drager
// terugzoekt, kan daar de richting dwars op de spits niet oplossen.
//
// Het vlak wordt gesplitst langs een korte snede van S naar het punt Q van de
// lange zijde dat het dichtst bij S ligt (in de parameters van de lap de korte
// tak verschoven naar Q). Het hoofdvlak houdt de lap als drager; de spits krijgt
// een Coons-vlak tussen haar drie randen (pool in V). De afwijking van dat vlak
// tegen de lap wordt over de spits gemeten en moet onder de pasgrens van de
// dragers liggen; anders blijft het vlak zoals het was.
#include "veeglichaam.h"
#include <algorithm>
#include <cstdlib>
#include <iostream>
#include <memory>
#include "wis.h"

namespace wkern::lichaam {
namespace {
bool spoor() {static bool s=std::getenv("WKERN_TRIMSPOOR")!=nullptr; return s;}

Kromme gericht(const Schil& s,int id) {
    Kromme f=s.ribben[std::abs(id)-1].f;
    if(id>0) return f;
    return [f](double t){return f(1-t);};
}
double lengte(const Kromme& f,int n=256) {
    double l=0;
    V3 p=f(0);
    for(int i=1;i<=n;++i) {V3 q=f(double(i)/n);l+=norm(q-p);p=q;}
    return l;
}
// Dichtste punt van f bij x op [a,b]: grof rooster, telkens verfijnd rond het beste monster.
double dichtst(const Kromme& f,V3 x,double a,double b) {
    for(int ronde=0;ronde<6;++ronde) {
        const int n=64;
        int beste=0;
        double d=1e300;
        for(int i=0;i<=n;++i) {
            double t=a+(b-a)*i/n,e=norm(f(t)-x);
            if(e<d) {d=e;beste=i;}
        }
        double h=(b-a)/n;
        double na=std::max(a,a+h*(beste-1)),nb=std::min(b,a+h*(beste+1));
        a=na;b=nb;
    }
    for(int i=0;i<80;++i) {
        double x1=(2*a+b)/3,x2=(a+2*b)/3;
        if(norm(f(x1)-x)<norm(f(x2)-x)) b=x2; else a=x1;
    }
    return (a+b)/2;
}
// Gladde monotone functie op [0,1] door haar waarden in de Chebyshev-Lobattopunten
// (barycentrische formule), met de omgekeerde door bisectie.
struct Cheb {
    static constexpr int n=17;
    double w[n]{};
    static double knoop(int k) {return .5*(1-wis::cos(PI*k/(n-1)));}
    double f(double x) const {
        double teller=0,noemer=0;
        for(int k=0;k<n;++k) {
            double d=x-knoop(k);
            if(d==0) return w[k];
            double g=(k%2?-1.:1.)*((k==0 || k==n-1)?.5:1.)/d;
            teller+=g*w[k];noemer+=g;
        }
        return teller/noemer;
    }
    double inv(double y) const {
        if(y<=0) return 0;
        if(y>=1) return 1;
        double a=0,b=1;
        for(int i=0;i<64;++i) {double m=(a+b)/2; if(f(m)<y) a=m; else b=m;}
        return (a+b)/2;
    }
    bool monotoon() const {
        double v=f(0);
        for(int i=1;i<=1024;++i) {double x=f(i/1024.); if(!(x>v)) return false; v=x;}
        return true;
    }
};

// Lussen van een vrij vlak als rij randen: ribbe (0 = ingestort) met zijn parameterkromme.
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
std::function<V2(double)> deel(std::function<V2(double)> f,double a,double b) {
    return [f,a,b](double t){return f(a+t*(b-a));};
}

// Splits ribbe r (index) in Q bij zijn parameter tr: r wordt a->Q, een nieuwe ribbe Q->b.
// Elk vlak dat r gebruikt krijgt beide delen; in een vrij vlak wordt de parameterkromme
// gesplitst waar haar beeld het dichtst bij Q ligt.
bool splits(Schil& s,int r,double tr,int q) {
    // eerst toetsen: elk gebruik in een vlak met lussen moet een vrij vlak zijn
    for(auto& v:s.vlakken) for(auto& l:v.lussen) for(int k:l) if(std::abs(k)==r+1 && v.uv.empty() && v.f) return false;
    Kromme f=s.ribben[r].f;
    const int b=s.ribben[r].b;
    s.ribben[r].f=[f,tr](double t){return f(t*tr);};
    s.ribben[r].b=q;
    s.ribben.push_back({q,b,[f,tr](double t){return f(tr+t*(1-tr));}});
    const int nieuw=int(s.ribben.size());
    const V3 Q=s.punten[q];
    for(auto& v:s.vlakken) for(size_t l=0;l<v.lussen.size();++l) {
        bool raak=false;
        for(int k:v.lussen[l]) raak|=std::abs(k)==r+1;
        if(!raak) continue;
        if(v.uv.empty()) {
            std::vector<int> n;
            for(int k:v.lussen[l]) {
                if(k==r+1) {n.push_back(r+1);n.push_back(nieuw);}
                else if(k==-r-1) {n.push_back(-nieuw);n.push_back(-r-1);}
                else n.push_back(k);
            }
            v.lussen[l]=n;
            continue;
        }
        auto rij=randen(v,l);
        std::vector<Rand> n;
        for(auto& x:rij) {
            if(std::abs(x.id)!=r+1) {n.push_back(x);continue;}
            auto uv=x.uv;
            const Veld g=v.f;
            Kromme beeld=[g,uv](double t){V2 p=uv(t);return g(p[0],p[1]);};
            // in de looprichting ligt Q bij tr (heen) of 1 - tr (terug)
            double m=dichtst(beeld,Q,0,1);
            if(x.id>0) {n.push_back({r+1,deel(uv,0,m)});n.push_back({nieuw,deel(uv,m,1)});}
            else {n.push_back({-nieuw,deel(uv,0,m)});n.push_back({-r-1,deel(uv,m,1)});}
        }
        zet(v,l,n);
    }
    return true;
}

// Probeer in vlak fi, lus l, de spits in het hoekpunt V na rand k af te splitsen. In V komt
// rand A aan en vertrekt rand B. Een van beide is kort en loopt vanaf V terug langs de
// andere (de lange) tot S; Q is het punt van de lange rand dat het dichtst bij S ligt.
bool spits(Schil& s,size_t fi,size_t l,size_t k,double schaal) {
    const bool zeg=std::getenv("WKERN_SPITSSPOOR")!=nullptr;
    auto rij=randen(s.vlakken[fi],l);
    const size_t n=rij.size();
    const Rand ra=rij[k],rb=rij[(k+1)%n];
    if(!ra.id || !rb.id) return false;
    Kromme A=gericht(s,ra.id),B=gericht(s,rb.id);
    const double La=lengte(A),Lb=lengte(B);
    const bool kortB=Lb<La;              // geval 1: B kort; geval 2: A kort
    const double Lk=std::min(La,Lb),Ll=std::max(La,Lb);
    if(!(Lk<.1*Ll) || !(Lk<1e-2*schaal)) return false;
    // de lange rand vanaf V, de korte vanaf V
    Kromme lang=kortB?Kromme([A](double t){return A(1-t);}):B;
    Kromme kort=kortB?B:Kromme([A](double t){return A(1-t);});
    const V3 V=kort(0),S=kort(1);
    // keert de korte rand in V terug langs de lange? (koorde over een kwart van de korte)
    double h=dichtst([&](double t){return V3{norm(lang(t)-V),0,0};},V3{.25*Lk,0,0},0,1);
    V3 dl=lang(h)-V,dk=kort(.25)-V;
    if(zeg) std::cerr<<"spits? vlak "<<fi<<" rand "<<k<<" kort "<<Lk<<" cos "<<dot(dl,dk)/(norm(dl)*norm(dk))<<"\n";
    if(!(dot(dl,dk)>.995*norm(dl)*norm(dk))) return false;
    // Q: het punt van de lange rand dat het dichtst bij S ligt
    const double hq=dichtst(lang,S,0,1);
    const V3 Q=lang(hq);
    const double breed=norm(Q-S);
    double breedste=breed;
    for(int i=1;i<16;++i) {
        V3 x=kort(i/16.);
        breedste=std::max(breedste,norm(lang(dichtst(lang,x,0,hq))-x));
    }
    if(zeg) std::cerr<<"  snede "<<breed<<" breedste "<<breedste<<" QV "<<norm(Q-V)<<"\n";
    if(!(breedste<.1*Lk) || !(norm(Q-V)>.5*Lk)) return false;
    Vlak& v=s.vlakken[fi];
    const Veld g=v.f;
    // Q en S in de parameters van het vlak
    const Rand& rl=kortB?ra:rb;
    Kromme beeldL=[g,uv=rl.uv](double t){V2 p=uv(t);return g(p[0],p[1]);};
    const double mq=dichtst(beeldL,Q,0,1);
    const V2 uq=rl.uv(mq),us=kortB?rb.uv(1):ra.uv(0),uV=rb.uv(0);
    const V3 q0=g(uq[0],uq[1]),s0=g(us[0],us[1]);
    if(zeg) std::cerr<<"  Q "<<norm(q0-Q)<<" S "<<norm(s0-S)<<"\n";
    if(!(norm(q0-Q)<1e-3*breed+1e-12) || !(norm(s0-S)<1e-3*breed+1e-12)) return false;
    // De snede van Q naar S: in de parameters de rechte van uq naar us, langs de gradient
    // bijgesteld tot de coordinaat langs de spits lineair verloopt (een niveaukromme dwars
    // op de spits, in de ruimte kort).
    const V3 as=eenheid(V-.5*(Q+S));
    auto x=[g,as,S](V2 p){return dot(g(p[0],p[1])-S,as);};
    const double x0=x(uq),x1=x(us);
    auto uvC=[x,uq,us,x0,x1](double t) {
        V2 p{uq[0]+t*(us[0]-uq[0]),uq[1]+t*(us[1]-uq[1])};
        if(t<=0) return uq;
        if(t>=1) return us;
        const double doel=x0+t*(x1-x0);
        for(int it=0;it<8;++it) {
            const double e=1e-7;
            double gu=(x({p[0]+e,p[1]})-x({p[0]-e,p[1]}))/(2*e),gv=(x({p[0],p[1]+e})-x({p[0],p[1]-e}))/(2*e);
            double n2=gu*gu+gv*gv;
            if(!(n2>0)) break;
            double r=(doel-x(p))/n2;
            p={p[0]+r*gu,p[1]+r*gv};
        }
        return p;
    };
    Kromme C=[g,uvC,Q,S,q0,s0](double t) {
        V2 p=uvC(t);
        return g(p[0],p[1])+(1-t)*(Q-q0)+t*(S-s0);
    };
    double uit=0;
    for(int i=0;i<=64;++i) {double t=i/64.;uit=std::max(uit,norm(C(t)-(Q+t*(S-Q))));}
    if(zeg) std::cerr<<"  snede uit de rechte "<<uit<<"\n";
    if(!(uit<2*breed+1e-12)) return false;
    // de snede kruist de korte rand niet in de parameters
    const Rand& rk=kortB?rb:ra;
    auto kuv=[&](double t){return kortB?rk.uv(t):rk.uv(1-t);};   // van V naar S
    auto luv=[&](double t){return kortB?rl.uv(1-t*(1-mq)):rl.uv(t*mq);};   // van V naar Q
    for(int i=0;i<32;++i) for(int j=0;j<32;++j) {
        if(i==31 && j==31) continue;
        V2 a=uvC(i/32.),b=uvC((i+1)/32.),c=kuv(j/32.),d=kuv((j+1)/32.);
        auto kant=[](V2 p,V2 q,V2 r){return (q[0]-p[0])*(r[1]-p[1])-(q[1]-p[1])*(r[0]-p[0]);};
        if(kant(a,b,c)*kant(a,b,d)<0 && kant(c,d,a)*kant(c,d,b)<0) {
            if(zeg) std::cerr<<"  snede kruist de korte rand ("<<i<<","<<j<<")\n";
            return false;
        }
    }
    // De spits houdt de lap als drager, in eigen parameters: een Coons-afbeelding van haar
    // driehoek in de parameters van de lap (s van V, een pool, naar de snede; t = 1 langs het
    // aankomende deel, t = 0 langs het vertrekkende). Een sport (vaste s) loopt van de korte
    // rand naar de lange, in de lap langs de kernrichting van de vouw: dwars op de spits.
    // s is de parameter van de korte rand; de lange rand wordt erbij gezocht op dezelfde
    // (geschaalde) plaats langs de spits, zodat een sport dwars op de spits staat.
    std::function<V2(double)> kortuv,languv;
    {
        auto ua=ra.uv,ub=rb.uv;
        const double m_=mq;
        if(kortB) {kortuv=ub;languv=[ua,m_](double r){return ua(1-r*(1-m_));};}
        else {kortuv=[ua](double r){return ua(1-r);};languv=[ub,m_](double r){return ub(r*m_);};}
    }
    const V3 langs=eenheid(.5*(Q+S)-V);
    auto plaats=[g,langs,V](const std::function<V2(double)>& u,double r){V2 p=u(r);return dot(g(p[0],p[1])-V,langs);};
    const double Xk=plaats(kortuv,1),Xl=plaats(languv,1);
    {
        double vk=0,vl=0;
        for(int i=1;i<=256;++i) {
            double a=plaats(kortuv,i/256.),b=plaats(languv,i/256.);
            if(!(a>vk) || !(b>vl)) {if(zeg) std::cerr<<"  niet monotoon langs de spits\n";return false;}
            vk=a;vl=b;
        }
    }
    auto sl=std::make_shared<Cheb>();
    for(int k=0;k<Cheb::n;++k) {
        const double doel=plaats(kortuv,Cheb::knoop(k))*Xl/Xk;
        double a=0,b=1;
        for(int i=0;i<60;++i) {double m=(a+b)/2; if(plaats(languv,m)<doel) a=m; else b=m;}
        sl->w[k]=k==0?0:k==Cheb::n-1?1:(a+b)/2;
    }
    if(!sl->monotoon()) {if(zeg) std::cerr<<"  koppeling langs de spits niet monotoon\n";return false;}
    std::function<V2(double)> langside=[languv,sl](double r){return languv(sl->f(r));};
    std::function<V2(double)> top=kortB?langside:kortuv,bodem=kortB?kortuv:langside;
    std::function<V2(double)> snede=kortB?std::function<V2(double)>([uvC](double t){return uvC(1-t);}):std::function<V2(double)>(uvC);
    // Een sport (vaste s) is de rechte in de parameters tussen de twee randen (Coons, met de
    // snede als vierde zijde); door de koppeling langs de spits staat ze dwars op de spits.
    const V2 eT=top(1),eB=bodem(1);
    auto uvP=[top,bodem,snede,eT,eB](double s_,double t) {
        V2 a=top(s_),b=bodem(s_),c=snede(t);
        return V2{t*a[0]+(1-t)*b[0]+s_*(c[0]-(t*eT[0]+(1-t)*eB[0])),
                  t*a[1]+(1-t)*b[1]+s_*(c[1]-(t*eT[1]+(1-t)*eB[1]))};
    };
    Veld G=[g,uvP](double s_,double t){V2 p=uvP(s_,t);return g(p[0],p[1]);};
    // toets: de sporten staan dwars op de spits
    double scheef=1;
    for(int i=1;i<8;++i) for(int j=0;j<=4;++j) {
        double s_=i/8.,t=j/4.,e=1e-6;
        V3 gs=G(s_+e,t)-G(s_-e,t),gt=G(s_,std::min(1.,t+e))-G(s_,std::max(0.,t-e));
        V3 kr=kruis(gs,gt);
        scheef=std::min(scheef,dot(kr,kr)/(dot(gs,gs)*dot(gt,gt)));
    }
    // en de afbeelding van de parameters houdt de zin (de lus blijft tegen de klok in)
    double zin=1e300;
    for(int i=1;i<8;++i) for(int j=1;j<8;++j) {
        double s_=i/8.,t=j/8.,e=1e-6;
        V2 a=uvP(s_+e,t),b=uvP(s_-e,t),c=uvP(s_,t+e),d=uvP(s_,t-e);
        zin=std::min(zin,(a[0]-b[0])*(c[1]-d[1])-(a[1]-b[1])*(c[0]-d[0]));
    }
    if(spoor() || zeg) std::cerr<<"spits in vlak "<<fi<<": lengte "<<Lk<<" breedte "<<breedste<<" snede "<<breed<<" sin^2 sporten "<<scheef<<" zin "<<zin<<"\n";
    if(!(zin>0) || !(scheef>1e-4)) return false;
    // splitsen: de lange rand in Q; de snede Q->S
    s.punten.push_back(Q);
    const int iq=int(s.punten.size())-1;
    const int il=std::abs(rl.id)-1;
    const double hl=kortB?1-hq:hq;                     // Q op de lange rand in de looprichting
    const double tr=rl.id>0?hl:1-hl;
    if(!splits(s,il,tr,iq)) {s.punten.pop_back();return false;}
    const int nieuw=int(s.ribben.size());
    int is;
    {
        const auto& ek=s.ribben[std::abs(rk.id)-1];
        is=kortB?(rk.id>0?ek.b:ek.a):(rk.id>0?ek.a:ek.b);
    }
    s.ribben.push_back({iq,is,C});
    const int ic=int(s.ribben.size());
    // het stuk van de lange rand aan de kant van V, in de looprichting van het vlak
    int deelV;
    if(kortB) deelV=rl.id>0?nieuw:-(il+1);
    else deelV=rl.id>0?il+1:-nieuw;
    Vlak& w=s.vlakken[fi];
    auto r2=randen(w,l);
    const size_t m=r2.size();
    size_t p=0;
    const int eerste=kortB?deelV:ra.id,tweede=kortB?rb.id:deelV;
    for(;p<m;++p) if(r2[p].id==eerste && r2[(p+1)%m].id==tweede) break;
    if(p==m) weiger("spits: lus na het splitsen niet terug te vinden");
    std::vector<Rand> hoofd;
    for(size_t i=0;i<m;++i) {
        if(i==p) {
            if(kortB) hoofd.push_back({ic,uvC});
            else hoofd.push_back({-ic,[uvC](double t){return uvC(1-t);}});
            continue;
        }
        if(i==(p+1)%m) continue;
        hoofd.push_back(r2[i]);
    }
    zet(w,l,hoofd);
    Vlak sp{w.deel,{},true,{},G};
    sp.normaal=w.normaal?std::function<V3(double,double)>([n=w.normaal,uvP](double s_,double t){V2 p=uvP(s_,t);return n(p[0],p[1]);}):nullptr;
    sp.lussen.emplace_back();sp.uv.emplace_back();sp.uvribbe.emplace_back();
    std::vector<Rand> rs;
    // aankomend deel: punt bij looprichting t; vertrekkend deel idem (s = parameter van de korte rand)
    if(kortB) rs.push_back({eerste,[sl](double t){return V2{sl->inv(1-t),1};}});
    else rs.push_back({eerste,[](double t){return V2{1-t,1};}});
    rs.push_back({0,[](double t){return V2{0,1-t};}});
    if(kortB) rs.push_back({tweede,[](double t){return V2{t,0};}});
    else rs.push_back({tweede,[sl](double t){return V2{sl->inv(t),0};}});
    rs.push_back({kortB?-ic:ic,[](double t){return V2{1,t};}});
    zet(sp,0,rs);
    s.vlakken.push_back(std::move(sp));
    return true;
}
}

// Voor veegeigen.cpp: een ribbe splitsen in een bestaand punt, en het dichtste punt op een kromme.
bool ribbe_splitsen(Schil& s,int r,double tr,int q) {return splits(s,r,tr,q);}
double dichtste_plaats(const Kromme& f,V3 x) {return dichtst(f,x,0,1);}

void spitsen(Schil& s,size_t eerste,double schaal) {
    const size_t eind=s.vlakken.size();
    for(size_t fi=eerste;fi<eind;++fi) {
        if(s.vlakken[fi].spits.empty() || s.vlakken[fi].uv.empty() || s.vlakken[fi].eigen) continue;
        for(size_t l=0;l<s.vlakken[fi].lussen.size();++l) {
            bool weer=true;
            while(weer) {
                weer=false;
                const size_t n=s.vlakken[fi].uv[l].size();
                for(size_t k=0;k<n;++k) if(spits(s,fi,l,k,schaal)) {weer=true;break;}
            }
        }
    }
}
}
