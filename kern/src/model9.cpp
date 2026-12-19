// Lusmodel: getallen R (exacte breuk of interval), stukken toevoegen en de keuze tussen de bouwstukken.
#include "model9.h"
#include "rol9.h"

namespace wkern::bew {
namespace inh=algebra::inhoud;
namespace {
const I basis{192,{{0,0}}};
bool nul(const R& a){return a.q && !a.q->teken();}
}
R::R(long long n):i(basis.constante(Z(n))),q(Q(n)){}
R::R(Q x):i(basis.constante(inh::grenzen(x))),q(std::move(x)){}
R::R(I x):i(std::move(x)){}
R operator+(const R&a,const R&b){return a.q&&b.q?R(*a.q + *b.q):R(a.i+b.i);}
R operator-(const R&a,const R&b){return a.q&&b.q?R(*a.q - *b.q):R(a.i-b.i);}
R operator-(const R&a){return a.q?R(-*a.q):R(-a.i);}
R operator*(const R&a,const R&b){
    if(nul(a)||nul(b)) return 0;
    return a.q&&b.q?R(*a.q * *b.q):R(a.i*b.i);
}
R operator/(const R&a,const R&b){
    if(!teken(b)) throw NietOndersteund("nul als deler");
    if(nul(a)) return 0;
    return a.q&&b.q?R(*a.q / *b.q):R(a.i/b.i);
}
int teken(const R& a){
    if(a.q) return a.q->teken();
    const auto& v=a.i.c[0];
    if(v.l.teken()>0 || v.h.teken()<0) return v.l.teken();
    if(!v.l.teken()&&!v.h.teken()) return 0;
    throw NietOndersteund("onbeslist teken bij bewerking");
}
double ben(const R&a){
    if(a.q) return a.q->waarde();
    const auto& v=a.i.c[0];
    return rond_af(v.h+v.l,Z(1).schuif(a.i.bits+1));
}
double afgerond(const R& a){
    if(a.q) return a.q->waarde();
    const auto& v=a.i.c[0];
    auto n=Z(1).schuif(a.i.bits);
    auto h=rond_af(v.h,n);
    if(h!=rond_af(v.l,n)) throw NietOndersteund("onbesliste afronding bij bewerking");
    return h;
}
R abs(const R&a){return teken(a)<0?-a:a;}
R wortel(const R&a){
    if(teken(a)<0) throw NietOndersteund("negatief wortelargument");
    if(a.q){
        auto t=a.q->t.wortel_vloer(),n=a.q->n.wortel_vloer();
        if(!vergelijk(t*t,a.q->t)&&!vergelijk(n*n,a.q->n)) return R(Q(t,n));
    }
    return R(inh::wortel(a.i));
}
R pi(){static const R p(inh::atan(R(1).i)*Z(4)); return p;}
R atan(const R&a){return nul(a)?R(0):R(inh::atan(a.i));}
R atan2(const R&y,const R&x){
    if(x>0) return atan(y/x);
    if(x<0) return atan(y/x)+(y<0?-pi():pi());
    if(y==0) throw NietOndersteund("hoek van nulvector");
    return teken(y)*pi()/2;
}
namespace {
// Taylor tot graad 95. De rest is ten hoogste 4^96/96! op [-4,4].
R reeks(const R& x,int start) {
    if(nul(x)) return 1-start;
    if(x*x>16) throw NietOndersteund("hoek buiten reeksbereik");
    I t=start?x.i:R(1).i, s=t, u=-x.i*x.i;
    for(int k=start+2;k<96;k+=2){
        t=(t*u)/Z(k*(k-1));
        s=s+t;
    }
    Z f(1),w=Z(1).schuif(192);
    for(int k=2;k<=96;++k) f=f*k;
    return R(s+basis.constante(inh::Grenzen{-w,w,f}));
}
}
R sin(const R&x){return reeks(x,1);}
R cos(const R&x){return reeks(x,0);}
R tan(const R&x){return sin(x)/cos(x);}
P operator+(const P&a,const P&b){return {a[0]+b[0],a[1]+b[1],a[2]+b[2]};}
P operator-(const P&a,const P&b){return {a[0]-b[0],a[1]-b[1],a[2]-b[2]};}
P operator-(const P&a){return {-a[0],-a[1],-a[2]};}
P operator*(const P&a,const R&k){return {a[0]*k,a[1]*k,a[2]*k};}
P operator*(const R&k,const P&a){return a*k;}
P operator/(const P&a,const R&k){return {a[0]/k,a[1]/k,a[2]/k};}
R dot(const P&a,const P&b){return a[0]*b[0]+a[1]*b[1]+a[2]*b[2];}
P kruis(const P&a,const P&b){return {a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]};}
R norm(const P&a){return wortel(dot(a,a));}
P een(const P&a){return a/norm(a);}
P as(int j){P a{};a.at(j)=1;return a;}

Lus keer(Lus l){
    Lus v;
    for(auto i=l.size();i>0;--i){
        auto r=l[i-1];
        r.p=l[i%l.size()].p;
        if(r.baan) r.baan=[baan=r.baan](double t){return baan(1-t);};
        v.push_back(std::move(r));
    }
    return v;
}
Lus veelhoek(const std::vector<P>& p){return {p.begin(),p.end()};}
void Model::vlak(Lus l,std::vector<Lus> gaten){
    gaten.insert(gaten.begin(),std::move(l));
    stukken.push_back({"plane",{},{},0,0,std::move(gaten),deel});
}
void Model::cilinder(Lus l,P c,P n,R r){stukken.push_back({"cylinder",c,n,r,0,{std::move(l)},deel});}
void Model::kegel(Lus l,P c,P n,R r,R hoek){stukken.push_back({"cone",c,n,r,hoek,{std::move(l)},deel});}
void Model::torus(Lus l,P c,P n,R groot,R klein){stukken.push_back({"torus",c,n,groot,klein,{std::move(l)},deel});}
void Model::bol(Lus l,P c,R r){stukken.push_back({"sphere",c,{},r,0,{std::move(l)},deel});}
void Model::rol(Lus l,P c,P n,R r,R d){stukken.push_back({"rol",c,n,r,d,{std::move(l)},deel});}

std::optional<Model> bouw_bewerking(const Ops& ops){
    if(ops.empty()) return {};
    const auto& vorm=ops.front().vorm;
    for(auto& o:ops) if(o.soort=="verwijder" || o.soort=="verplaats" || o.soort=="verschuif"){
        if(&o!=&ops.back() || ops.size()<2 || o.punten.empty())
            throw NietOndersteund("één afsluitende vlakbewerking met vlakkeuze verwacht");
        for(auto& g:ops) if(g.draai || g.soort=="doorsnede")
            throw NietOndersteund("vlakbewerking bij gedraaide of samengestelde operand");
        for(auto bouwstuk:{editprofiel9,editdoos9,editboring9,editas9}){
            Model m;
            if(bouwstuk(ops,m)) return m;
        }
        throw NietOndersteund("vlakbewerking of vlakkeuze niet ondersteund op deze grens");
    }
    // Een omwenteling die dit model niet behandelt, gaat naar een andere route.
    if(vorm!="box" && vorm.compare(0,6,"prism_")!=0 &&
       !(vorm=="cyl" && ops.size()>1 && (ops[1].vorm=="box" || ops.back().soort=="afrond")) &&
       !(vorm=="torus" && ops.front().eind-ops.front().begin==180)) return {};
    for(auto& o:ops) if(o.soort=="doorsnede")
        throw NietOndersteund("samengestelde min- of plusoperand bij bewerking");
    for(auto bouwstuk:{doos9,verloop9,prisma9,hoek9,boring9,schuinte9,halve9,rol9}){
        Model m;
        if(bouwstuk(ops,m)) return m;
    }
    return {};
}
}
