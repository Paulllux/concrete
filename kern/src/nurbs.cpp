// Basis van de NURBS-schil: krommen, ketens, omkeren en vergelijken van parametriseringen.
#include "nurbs.h"
#include <cstdio>
#include <numeric>
#include "wis.h"

namespace wkern::nurbs {
namespace {
constexpr double tol=1e-8;
void controle(const Kromme& k) {
    eis(k.g>=1 && k.g<=15 && k.p.size()>std::size_t(k.g) &&
        k.p.size()==k.w.size() && k.k.size()==k.p.size()+k.g+1 &&
        k.k.front()==0 && k.k[k.g]==0 && k.k[k.p.size()]==1 &&
        k.k.back()==1 && std::is_sorted(k.k.begin(),k.k.end()),"ongeldige ingeklemde kromme");
    for (std::size_t i=0;i<k.p.size();++i) {
        eis(k.w[i]>0 && std::isfinite(k.w[i]) && norm(k.p[i])<=1e5,"ongeldige pool");
        if (i) eis(k.k[i]<k.k[i+k.g],"te veel gelijke knopen in kromme");
    }
}
bool zelfde(const Kromme& a,const Kromme& b,bool terug) {
    // Dezelfde parametrisering, eventueel omgekeerd. Controle per
    // knoopvak, ook als de ene rand een hogere graad heeft gekregen.
    auto toets=[&](const Kromme& k,bool spiegel) {
        int n=a.g+b.g+1;
        for (std::size_t i=k.g;i<k.p.size();++i) if (k.k[i]<k.k[i+1])
            for (int j=0;j<n;++j) {
                double t=k.k[i]+(k.k[i+1]-k.k[i])*j/n;
                if (spiegel) t=1-t;
                if (norm(a(t)-b(terug?1-t:t))>tol) return false;
            }
        return true;
    };
    return toets(a,false) && toets(b,terug);
}
// Dezelfde kromme in een andere parametrisering (bv. een rolbalboog uit twee stukken): elk monster
// van a ligt binnen tol op b (dichtste punt: rooster, dan Newton).
bool zelfde_vorm(const Kromme& a,const Kromme& b) {
    for (int j=1;j<16;++j) {
        const P q=a(j/16.);
        double t=0,best=1e300;
        for (int i=0;i<=64;++i) {
            const double d=norm(b(i/64.)-q);
            if (d<best) { best=d; t=i/64.; }
        }
        for (int it=0;it<40;++it) {
            auto [p,d]=b.raak(t);
            const double dd=dot(d,d);
            if (!(dd>0)) break;
            const double nt=std::clamp(t-dot(p-q,d)/dd,0.,1.);
            if (std::abs(nt-t)<1e-15) { t=nt; break; }
            t=nt;
        }
        if (norm(b(t)-q)>tol) return false;
    }
    return true;
}
}

Kromme bezier(std::vector<P> p,Rij w) {
    eis(p.size()>=2 && p.size()<=16,"ongeldige Beziergraad");
    if (w.empty()) w.resize(p.size(),1);
    Rij k(p.size(),0);
    k.resize(2*p.size(),1);
    Kromme c{int(p.size())-1,std::move(k),std::move(p),std::move(w)};
    controle(c);
    return c;
}
Kromme lijn(P a,P b) { return bezier({a,b}); }
// Aaneensluitende Bezierstukken met eindgewicht één. Door de
// binnenknopen g keer in te voegen blijft de hele keten één kromme.
Kromme keten(const Lus& stukken) {
    eis(!stukken.empty(),"lege krommenketen");
    const int g=stukken.front().g;
    controle(stukken.front());
    Kromme k{g,Rij(g+1,0),{stukken.front().p.front()},{1}};
    for (std::size_t i=0;i<stukken.size();++i) {
        const auto& s=stukken[i];
        controle(s);
        eis(s.g==g && s.p.size()==std::size_t(g+1) && s.w.front()==1 && s.w.back()==1 &&
            norm(k.p.back()-s.p.front())<1e-10,"onverenigbare bogen");
        k.k.insert(k.k.end(),g,double(i+1)/stukken.size());
        k.p.insert(k.p.end(),s.p.begin()+1,s.p.end());
        k.w.insert(k.w.end(),s.w.begin()+1,s.w.end());
    }
    k.k.push_back(1);
    return k;
}
Kromme keer(Kromme k) {
    std::reverse(k.p.begin(),k.p.end());
    std::reverse(k.w.begin(),k.w.end());
    std::reverse(k.k.begin(),k.k.end());
    for (auto& t:k.k) t=1-t;
    return k;
}
Lus keer(Lus l) {
    std::reverse(l.begin(),l.end());
    for (auto& k:l) k=keer(std::move(k));
    return l;
}
Kromme rand(const Lap& l,int i) {
    if (i%2) {
        auto j=i==1?l.p.size()-1:0;
        Kromme k{l.gv,l.kv,l.p[j],l.w[j]};
        return i==1?k:keer(k);
    }
    Kromme k{l.gu,l.ku,{},{}};
    auto j=i==0?0:l.p.front().size()-1;
    for (std::size_t h=0;h<l.p.size();++h) {
        k.p.push_back(l.p[h][j]);
        k.w.push_back(l.w[h][j]);
    }
    return i==0?k:keer(k);
}
Lap regel(const Kromme& a,const Kromme& b) {
    controle(a); controle(b);
    eis(a.g==b.g && a.k==b.k,"regelvlak vraagt compatibele knopen");
    Lap l{a.g,1,a.k,{0,0,1,1},{},{}};
    for (std::size_t i=0;i<a.p.size();++i) {
        l.p.push_back({a.p[i],b.p[i]});
        l.w.push_back({a.w[i],b.w[i]});
    }
    return l;
}
Lap draai(const Kromme& profiel,double a,double b) {
    controle(profiel);
    eis(b>a && b-a<=2*pi+1e-12,"ongeldige draaihoek");
    int n=int(std::ceil((b-a)/(pi/2)-1e-13));
    eis(n>0,"te kleine draaihoek");
    Lap l{2,profiel.g,{0,0,0},profiel.k,{},{}};
    for (int i=0;i<=2*n;++i) {
        double t=a+(b-a)*i/(2*n),w=i%2?wis::cos((b-a)/(2*n)):1;
        if (i) l.ku.push_back(double((i+1)/2)/n);
        auto& rij=l.p.emplace_back();
        auto& gew=l.w.emplace_back();
        for (std::size_t j=0;j<profiel.p.size();++j) {
            auto p=profiel.p[j];
            eis(p.y==0 && p.x>=0,"profiel niet in positieve xz-halfvlak");
            rij.push_back({p.x*wis::cos(t)/w,p.x*wis::sin(t)/w,p.z});
            gew.push_back(w*profiel.w[j]);
        }
    }
    l.ku.push_back(1);
    return l;
}

Lap draai_kwarten(const Kromme& profiel,int eerste,int k) {
    controle(profiel);
    eis(k>=1 && k<=4 && eerste>=0,"ongeldig aantal kwarten");
    // cos t / cos(pi/4) en sin t / cos(pi/4) voor t = j pi/4: op de assen (even j) en op de diagonalen (oneven j).
    static const int c[8]={1,1,0,-1,-1,-1,0,1},s[8]={0,1,1,1,0,-1,-1,-1};
    const double w=wis::cos(pi/4);
    Lap l{2,profiel.g,{0,0,0},profiel.k,{},{}};
    for (int i=0;i<=2*k;++i) {
        if (i) l.ku.push_back(double((i+1)/2)/k);
        auto& rij=l.p.emplace_back();
        auto& gew=l.w.emplace_back();
        const double g=i%2?w:1;
        for (std::size_t j=0;j<profiel.p.size();++j) {
            const auto p=profiel.p[j];
            eis(p.y==0 && p.x>=0,"profiel niet in positieve xz-halfvlak");
            const int a=(2*eerste+i)%8;
            rij.push_back({p.x*c[a],p.x*s[a],p.z});
            gew.push_back(g*profiel.w[j]);
        }
    }
    l.ku.push_back(1);
    return l;
}

Id Lichaam::punt(P p) {
    for (Id i=0;i<punten.size();++i) if (norm(punten[i]-p)<=tol) return i;
    punten.push_back(p);
    return Id(punten.size()-1);
}

int Lichaam::randnummer(const Kromme& k) {
    controle(k);
    Id a=punt(k.p.front()),b=punt(k.p.back());
    if (a==b && std::all_of(k.p.begin(),k.p.end(),[&](P p){return norm(p-k.p.front())<tol;})) return 0;
    for (std::size_t i=0;i<ribben.size();++i) {
        const auto& e=ribben[i];
        if (e.b==a && e.a==b && zelfde(k,e.kromme,true)) return -int(i+1);
        if (e.a==a && e.b==b && zelfde(k,e.kromme,false)) return int(i+1);
    }
    // Dezelfde ribbe in een andere parametrisering: de eerste kromme blijft.
    for (std::size_t i=0;i<ribben.size();++i) {
        const auto& e=ribben[i];
        if (a!=b && e.b==a && e.a==b && zelfde_vorm(k,e.kromme)) return -int(i+1);
        if (a!=b && e.a==a && e.b==b && zelfde_vorm(k,e.kromme)) return int(i+1);
    }
    ribben.push_back({a,b,k});
    return int(ribben.size());
}

void Lichaam::begrens(Veld& v,const Lus& l) {
    auto& r=v.lussen.emplace_back();
    for (auto& k:l) if (int id=randnummer(k)) r.push_back(id);
    eis(!r.empty(),"lege grenslus");
}
void Lichaam::voeg(const Lap& l,bool om) {
    l.toets();
    auto& v=velden.emplace_back();
    v.lap=l; v.volledig=true; v.om=om;
    auto& r=v.lussen.emplace_back();
    for (int i=0;i<4;++i) {
        int id=v.zijde[i]=randnummer(rand(l,i));
        if (id) r.push_back(om?-id:id);
    }
    if (om) std::reverse(r.begin(),r.end());
    eis(!r.empty(),"volledig ontaarde lap");
}
void Lichaam::trim(const Lap& l,const Lus& buiten,const std::vector<Lus>& gaten,bool om) {
    l.toets();
    auto& v=velden.emplace_back();
    v.lap=l; v.om=om;
    begrens(v,buiten);
    for (auto& gat:gaten) begrens(v,gat);
}
void Lichaam::vlak(const Lus& buiten,const std::vector<Lus>& gaten) {
    auto& v=velden.emplace_back();
    begrens(v,buiten);
    for (auto& gat:gaten) begrens(v,gat);
    v.c=buiten.front().p.front();
    P n{};
    for (auto& k:buiten) {
        P a=k.p.front()-v.c;
        for (int i=1;i<=16;++i) {
            P b=k(i/16.)-v.c;
            n=n+kruis(a,b);
            a=b;
        }
    }
    eis(norm(n)>1e-16,"geen normaal voor vlakke lus");
    v.n=n/norm(n);
    for (auto& lus:v.lussen) for (int id:lus)
        for (P p:ribben[std::abs(id)-1].kromme.p)
            eis(std::abs(dot(v.n,p-v.c))<tol,"rand buiten vlakke drager");
}
void Lichaam::cilinder(P c,P as,double r,const Lus& buiten,bool om) {
    eis(norm(as)>0 && r>0,"ongeldige cilinder");
    auto& v=velden.emplace_back();
    v.c=c; v.n=as/norm(as); v.straal=r; v.om=om;
    begrens(v,buiten);
    for (auto& k:buiten) for (int i=0;i<=32;++i)
        eis(std::abs(norm(kruis(k(i/32.)-c,v.n))-r)<tol,"rand buiten cilinder");
}

void Lichaam::toets() const {
    eis(!velden.empty(),"geen vrije schil");
    std::vector<Id> heen(ribben.size(),geen),terug=heen,groep(velden.size());
    std::iota(groep.begin(),groep.end(),0);
    auto vind=[&](Id i){while (groep[i]!=i) i=groep[i]; return i;};
    for (Id j=0;j<velden.size();++j) for (auto& lus:velden[j].lussen) {
        Id begin=geen,eind=geen;
        for (int id:lus) {
            auto i=std::abs(id)-1;
            auto& e=ribben.at(i);
            Id a=id>0?e.a:e.b;
            if (begin==geen) begin=a;
            else eis(eind==a,"niet aansluitende ribben in lus");
            eind=id>0?e.b:e.a;
            auto& zijde=(id>0?heen:terug)[i];
            if (zijde!=geen && omgeving_gezet("WKERN_ROND_SPOOR")) {
                const P a=ribben[i].kromme.p.front(),b=ribben[i].kromme.p.back();
                std::fprintf(stderr,"toets: ribbe %zu (%g,%g,%g)-(%g,%g,%g) in vlak %zu en %zu in dezelfde zin\n",std::size_t(i),
                             a.x,a.y,a.z,b.x,b.y,b.z,std::size_t(zijde),std::size_t(j));
            }
            eis(zijde==geen,"ribbe dubbel in dezelfde zin gebruikt");
            zijde=j;
        }
        eis(begin!=geen && begin==eind,"open begrenzing in vrije schil");
    }
    for (std::size_t i=0;i<ribben.size();++i) {
        eis(heen[i]!=geen && terug[i]!=geen,"ribbe zonder tegenribbe in vrije schil");
        groep[vind(heen[i])]=vind(terug[i]);
    }
    Id begin=0;
    for (std::size_t j=0;j<=holten.size();++j) {
        Id eind=j<holten.size()?holten[j]:Id(velden.size());
        eis(begin<eind && eind<=velden.size(),"ongeldige schilgrens");
        if (!(delen && holten.empty())) for (Id i=begin;i<eind;++i) eis(vind(i)==vind(begin),"meerdere losse schillen");
        eis(vind(begin)>=begin && vind(begin)<eind,"holte deelt een ribbe met andere schil");
        begin=eind;
    }
}

void Lichaam::schaal(double factor,P centrum) {
    eis(factor>0 && std::isfinite(factor),"positieve schaalfactor verwacht");
    auto zet=[&](P& p) {
        p=centrum+(p-centrum)*factor;
        eis(std::isfinite(norm(p)),"schaal buiten rekenbereik");
    };
    for (P& p:punten) zet(p);
    for (auto& e:ribben) for (P& p:e.kromme.p) zet(p);
    for (auto& v:velden) {
        zet(v.c);
        v.straal*=factor;
        for (auto& rij:v.lap.p) for (P& p:rij) zet(p);
    }
    afwijking*=factor;
}
}
