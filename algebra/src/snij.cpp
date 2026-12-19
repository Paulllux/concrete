// Snijpunten van drie dragers met een Gröbnerbasis (Buchberger) en de quotiëntalgebra; keerpunten en doorsneden.
#include "snij.h"
#include "ruimte.h"
#include <algorithm>
#include <map>
#include <set>
#include <tuple>

namespace algebra {
namespace {
using namespace detail;

// Graded reverse lex, grootste monoom eerst.
struct Mon {
    int x[3]{};
    int graad() const { return x[0]+x[1]+x[2]; }
    bool operator<(const Mon& b) const {
        if (graad()!=b.graad()) return graad()>b.graad();
        for (int i=2;i>=0;--i) if (x[i]!=b.x[i]) return x[i]<b.x[i];
        return false;
    }
    bool deelt(const Mon& b) const {
        for (int i=0;i<3;++i) if (x[i]>b.x[i]) return false;
        return true;
    }
};
Mon operator+(Mon a,const Mon& b) {
    for (int i=0;i<3;++i) a.x[i]+=b.x[i];
    return a;
}
Mon operator-(Mon a,const Mon& b) {
    for (int i=0;i<3;++i) a.x[i]-=b.x[i];
    return a;
}
Mon verenig(Mon a,const Mon& b) {
    for (int i=0;i<3;++i) a.x[i]=(std::max)(a.x[i],b.x[i]);
    return a;
}
Mon eenheid(int i) { Mon m; m.x[i]=1; return m; }

struct Veel {
    std::map<Mon,Geheel> c;
    Veel()=default;
    Veel(Maat n):Veel(Geheel(n)) {}
    Veel(const Geheel& n) { if (n.teken()) c.emplace(Mon{},n); }
    Veel(Mon m) { c.emplace(m,1); }
    Mon kop() const { return c.begin()->first; }
    const Geheel& leider() const { return c.begin()->second; }
    void tel(Mon m,const Geheel& v) {
        if (!v.teken()) return;
        auto& a=c[m];
        a+=v;
        if (!a.teken()) c.erase(m);
    }
    void voeg(const Veel& b,Mon m,const Geheel& f) {
        for (auto& [k,v]:b.c) tel(k+m,f*v);
    }
    void maal(const Geheel& f) {
        if (vergelijk(f,1)) for (auto& a:c) a.second=a.second*f;
    }
    void kort(Geheel* noemer=nullptr) {
        if (c.empty()) return;
        Geheel g=noemer ? *noemer : Geheel(0);
        for (auto& a:c) {
            g=ggd(g,a.second);
            if (g.bits()==1) break;
        }
        if (!noemer && leider().teken()<0) g=-g;
        if (vergelijk(g,1)) {
            for (auto& a:c) a.second=a.second/g;
            if (noemer) *noemer=*noemer/g;
        }
    }
    Veel af(int i) const {
        Veel a;
        for (auto& [m,v]:c) if (m.x[i]) a.tel(m-eenheid(i),v*m.x[i]);
        return a;
    }
};
Veel operator+(Veel a,const Veel& b) { a.voeg(b,{},1); return a; }
Veel operator-(Veel a,const Veel& b) { a.voeg(b,{},-1); return a; }
Veel operator*(const Veel& a,const Veel& b) {
    Veel v;
    for (auto& [m,f]:a.c) v.voeg(b,m,f);
    return v;
}
Veel functie(const Drager& d) {
    return impliciet<Veel>(d,{eenheid(0),eenheid(1),eenheid(2)},1);
}

using Basis=std::vector<Veel>;
// Pseudodeling over Z, desgewenst met behoud van de exacte schaal.
void reduceer(Veel& a,const Basis& basis,Geheel* noemer=nullptr) {
    auto i=a.c.begin();
    while (i!=a.c.end()) {
        const auto m=i->first;
        const Veel* deler=nullptr;
        for (auto& b:basis) if (b.kop().deelt(m)) {
            if (!deler || b.c.size()<deler->c.size()) deler=&b;
        }
        if (!deler) { ++i; continue; }
        const auto& b=*deler;
        const auto g=ggd(b.leider(),i->second);
        const auto f=b.leider()/g, h=i->second/g;
        a.maal(f);
        if (noemer) *noemer=*noemer*f;
        a.voeg(b,m-b.kop(),-h);
        if (!a.c.empty() && a.leider().bits()>2048) a.kort(noemer);
        i=a.c.upper_bound(m);
    }
    a.kort(noemer);
}

// Buchberger met product- en ketencriterium. De wachtrij kiest eerst
// paren met een kleine graad van het kleinste gemene veelvoud.
Basis groebner(Basis invoer) {
    Basis basis;
    std::set<std::tuple<int,int,int>> paren;
    std::set<std::pair<int,int>> verwerkt;
    auto voeg=[&](Veel a) {
        reduceer(a,basis);
        if (a.c.empty()) return;
        int n=int(basis.size());
        for (int i=0;i<n;++i) {
            auto m=basis[i].kop(), b=a.kop();
            int d=verenig(m,b).graad();
            if (d==m.graad()+b.graad()) verwerkt.emplace(i,n);
            else paren.emplace(d,i,n);
        }
        basis.push_back(std::move(a));
    };
    for (auto& p:invoer) voeg(std::move(p));
    while (!paren.empty()) {
        if (!basis.back().kop().graad()) break;
        auto [graad,i,j]=*paren.begin();
        paren.erase(paren.begin());
        const auto& a=basis[i];
        const auto& b=basis[j];
        Mon m=verenig(a.kop(),b.kop());
        bool klaar=false;
        for (int h=0;h<int(basis.size());++h) {
            if (h==i || h==j || !basis[h].kop().deelt(m)) continue;
            if (verwerkt.count(std::minmax(i,h)) && verwerkt.count(std::minmax(j,h))) {
                klaar=true;
                break;
            }
        }
        verwerkt.emplace(i,j);
        if (klaar) continue;
        auto g=ggd(a.leider(),b.leider());
        Veel s;
        s.voeg(a,m-a.kop(),b.leider()/g);
        s.voeg(b,m-b.kop(),-(a.leider()/g));
        voeg(std::move(s));
    }
    return basis;
}

// Standaardmonomen vormen een basis van de eindige quotiëntruimte.
bool monomen(const Basis& basis,std::vector<Mon>& rij) {
    bool begrensd[3]{};
    for (auto& p:basis) {
        auto m=p.kop();
        if (!m.graad()) return true; // ideaal bevat 1
        for (int i=0;i<3;++i) if (m.x[i]==m.graad()) begrensd[i]=true;
    }
    if (!begrensd[0] || !begrensd[1] || !begrensd[2]) return false;
    std::set<Mon> gezien;
    rij.push_back({});
    for (size_t j=0;j<rij.size();++j) for (int i=0;i<3;++i) {
        auto m=rij[j]+eenheid(i);
        if (!gezien.insert(m).second) continue;
        if (std::none_of(basis.begin(),basis.end(),[m](auto& p){return p.kop().deelt(m);}))
            rij.push_back(m);
    }
    return true;
}
Ruimte matrices(const Basis& basis,const std::vector<Mon>& rij) {
    const auto n=rij.size();
    std::map<Mon,size_t> index;
    for (size_t j=0;j<n;++j) index[rij[j]]=j;
    Ruimte r{{},1};
    std::array<Rij,3> delers;
    for (int i=0;i<3;++i) {
        auto& m=r.m[i];
        m=Matrix(n,Rij(n));
        for (size_t j=0;j<n;++j) {
            Geheel d=1;
            Veel a(rij[j]+eenheid(i));
            reduceer(a,basis,&d);
            for (auto& [k,c]:a.c) m[j][index.at(k)]=c;
            delers[i].push_back(d);
            r.d=kgv(r.d,d);
        }
    }
    for (int i=0;i<3;++i) for (size_t j=0;j<n;++j) {
        auto f=r.d/delers[i][j];
        for (auto& x:r.m[i][j]) if (x.teken()) x=x*f;
    }
    return r;
}

// Tr(ab) heeft precies het nilradicaal als kern (karakteristiek nul).
// Bij een niet-eenvoudig raakpunt kan de oorspronkelijke algebra méér
// dan één generator nodig hebben. In het gereduceerde quotient volstaat T.
Matrix spoorvorm(const Ruimte& r,const std::vector<Mon>& rij) {
    const size_t n=rij.size();
    std::map<Mon,size_t> pos;
    std::vector<Matrix> maal(n,Matrix(n));
    Rij spoor(n);
    int graad=rij.back().graad();
    Rij schalen(graad+1,1);
    for (int i=1;i<=graad;++i) schalen[i]=schalen[i-1]*r.d;
    for (size_t j=0;j<n;++j) {
        const auto& m=rij[j];
        pos[m]=j;
        if (!j) {
            for (size_t k=0;k<n;++k) { maal[0][k].resize(n); maal[0][k][k]=1; }
        } else {
            int i=m.x[0]?0:m.x[1]?1:2;
            auto& vorig=maal[pos.at(m-eenheid(i))];
            for (size_t k=0;k<n;++k) maal[j][k]=pas_toe(r.m[i],vorig[k]);
        }
        for (size_t k=0;k<n;++k) spoor[j]+=maal[j][k][k];
        spoor[j]=spoor[j]*schalen[graad-m.graad()];
    }
    Matrix h(n,Rij(n));
    for (size_t j=0;j<n;++j) for (size_t i=0;i<n;++i)
        for (size_t k=0;k<n;++k) h[i][j]+=spoor[k]*maal[j][i][k];
    return h; // per rij een eigen niet-nulle schaal
}

Snede los_op(Basis invoer,std::shared_ptr<const Definitie> bron) {
    auto basis=groebner(std::move(invoer));
    std::vector<Mon> rij;
    if (!monomen(basis,rij)) return {{},true};
    if (rij.empty()) return {};
    auto r=matrices(basis,rij);
    Vorm v;
    // Een paar verschillende complexe punten sluit hoogstens twee k's uit.
    if (!zet_om(r,0,v) && !zet_om(r,1,v)) {
        auto h=spoorvorm(r,rij);
        Geheel k=0;
        while (!zet_om(r,k,v,h)) k+=1;
    }
    Snede s;
    for (auto& t:isoleer(v.f)) s.punten.emplace_back(t,v.p,v.d,bron);
    return s;
}
bool zelfde(const Drager& a,const Drager& b) {
    return a.soort==b.soort && a.p==b.p && a.as==b.as && a.r==b.r && a.R==b.R
        && !vergelijk(a.d,b.d) && !vergelijk(a.tan2,b.tan2);
}
// Twee onafhankelijke vlakken leveren onmiddellijk een rechte.
// Kies de vrije coördinaat bij de eerste niet-nulle 2x2-minor.
bool rechte(const Drager& a,const Drager& b,const Drager& c,
            const std::shared_ptr<const Definitie>& bron,Snede& uit) {
    for (int h=0;h<3;++h) {
        int i=(h+1)%3, j=(h+2)%3;
        Geheel d=Geheel(a.as[i])*b.as[j]-Geheel(a.as[j])*b.as[i];
        if (!d.teken()) continue;
        auto t=Poly::x();
        auto e=Poly(a.d)-t*a.as[h], f=Poly(b.d)-t*b.as[h];
        std::array<Poly,3> xyz;
        xyz[h]=t*d;
        xyz[i]=e*b.as[j]-f*a.as[j];
        xyz[j]=f*a.as[i]-e*b.as[i];
        auto g=impliciet(c,xyz,Poly(d));
        if (g.graad()<0) uit.component=true;
        else for (auto& w:isoleer(g)) uit.punten.emplace_back(w,xyz,d,bron);
        return true;
    }
    return false;
}
}

Snede snij(const Drager& a,const Drager& b,const Drager& c) {
    std::shared_ptr<const Definitie> bron=std::make_shared<Definitie>(Definitie{{a,b,c},{}});
    Snede uit;
    if (a.soort==Soort::vlak && b.soort==Soort::vlak && rechte(a,b,c,bron,uit)) return uit;
    if (b.soort==Soort::vlak && c.soort==Soort::vlak && rechte(b,c,a,bron,uit)) return uit;
    if (c.soort==Soort::vlak && a.soort==Soort::vlak && rechte(c,a,b,bron,uit)) return uit;
    return los_op({functie(a),functie(b),functie(c)},bron);
}
Snede keerpunten(const Drager& a,const Drager& b,Vector richting) {
    if (richting==Vector{}) throw std::invalid_argument("geen projectierichting");
    auto f=functie(a),g=functie(b);
    Veel h;
    for (int i=0;i<3;++i) {
        int j=(i+1)%3,k=(i+2)%3;
        h=h+Veel(richting[i])*(f.af(j)*g.af(k)-f.af(k)*g.af(j));
    }
    auto bron=std::make_shared<Definitie>(Definitie{{a,b},richting});
    return los_op({f,g,h},bron);
}

Doorsnede doorsnede(const Drager& a,const Drager& b,int as,const Reeel& t) {
    if (as<0 || as>=3) throw std::out_of_range("projectieas");
    Veel p;
    Poly f=t.exact_rationaal() ? Poly::x()*t.laag().n-t.laag().t : t.polynoom();
    for (int i=0;i<=f.graad();++i) {
        Mon m;
        m.x[as]=i;
        p.tel(m,f[i]);
    }
    auto bron=std::make_shared<Definitie>(Definitie{{a,b},{}});
    auto s=los_op({functie(a),functie(b),p},bron);
    if (s.component) return {{},true};
    std::vector<Punt> punten;
    for (auto& q:s.punten)
        if (f.graad()==1 || !vergelijk(coordinaat(q,as),t)) punten.push_back(q);
    std::sort(punten.begin(),punten.end(),[as](auto& u,auto& v){
        int c=langs(u,v,(as+1)%3);
        return (c ? c : langs(u,v,(as+2)%3))<0;
    });
    std::vector<Krommepunt> uit;
    for (auto& q:punten) uit.push_back({a,b,as,t,uit.size(),q});
    return {std::move(uit),false};
}
int vergelijk(const Krommepunt& a,const Krommepunt& b) {
    if (a.as!=b.as || a.tak!=b.tak || !zelfde(a.a,b.a) || !zelfde(a.b,b.b))
        throw std::invalid_argument("geen gemeenschappelijke tak");
    return volgorde(a.t,b.t);
}
} // namespace algebra
