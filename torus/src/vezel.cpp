// Bivariate gehele veeltermen in (t, s): afleiden, reduceren, specialiseren en eliminatie langs vezels.
#include "vezel.h"
#include "filter.h"
#include <algorithm>
#include <stdexcept>
namespace omwenteling::detail {
using algebra::teken;
using algebra::isoleer;
using algebra::deel_exact;
using algebra::primitief;

void kort(Biv& f) {
    while (!f.empty() && f.back().graad()<0) f.pop_back();
}
Biv maal(const Biv& a,const Biv& b) {
    if (a.empty() || b.empty()) return {};
    Biv c(a.size()+b.size()-1);
    for (size_t i=0;i<a.size();++i)
        for (size_t j=0;j<b.size();++j) c[i+j]=c[i+j]+a[i]*b[j];
    kort(c);
    return c;
}
Biv min(Biv a,const Biv& b) {
    if (a.size()<b.size()) a.resize(b.size());
    for (size_t i=0;i<b.size();++i) a[i]=a[i]-b[i];
    kort(a);
    return a;
}
Biv ds(const Biv& a) {
    Biv r;
    for (size_t j=1;j<a.size();++j) r.push_back(a[j]*Poly(j));
    kort(r);
    return r;
}
Biv dt(Biv a) {
    for (auto& x:a) x=afgeleide(x);
    kort(a);
    return a;
}
Poly inhoud(const Biv& a) {
    Poly g;
    for (auto& x:a) {
        g=ggd(g,x);
        if (!g.graad()) break;
    }
    return g;
}
static Biv schoon(Biv a) {
    kort(a);
    if (a.empty()) return a;
    auto d=inhoud(a);
    if (d.graad()>0) for (auto& x:a) x=deel_exact(x,d);
    Geheel g;
    for (auto& x:a) for (auto& c:x.termen()) g=ggd(g,c);
    if (g.bits()>1) for (auto& x:a) x=deel_exact(x,g);
    return a;
}
static void kort_bij(Biv& a,const Reeel* t) {
    while (!a.empty() && (t ? !teken(a.back(),*t) : a.back().graad()<0)) a.pop_back();
}
// Pseudodeling over Q(t), of gespecialiseerd in een geïsoleerde wortel.
static Biv deel(Biv a,const Biv& b,const Reeel* t=nullptr,bool quotient=false) {
    if (b.empty()) throw std::logic_error("lege deler");
    Biv q;
    if (quotient && a.size()>=b.size()) q.resize(a.size()-b.size()+1);
    while (a.size()>=b.size()) {
        auto k=a.size()-b.size();
        auto top=a.back(); a.pop_back();
        if (quotient) {
            for (auto& x:q) x=x*b.back();
            q[k]=top;
        }
        for (auto& x:a) x=x*b.back();
        for (size_t i=0;i+1<b.size();++i) a[i+k]=a[i+k]-top*b[i];
        kort_bij(a,t);
    }
    if (quotient && !a.empty()) throw std::logic_error("rest na factorisatie");
    return schoon(quotient ? q : a);
}
static Biv deler(Biv a,Biv b,const Reeel* t=nullptr) {
    while (b.size()>1) {
        Biv r=deel(a,b,t);
        a=std::move(b); b=std::move(r);
    }
    return b.empty() ? a : Biv{1};
}
Biv reduceer(Biv a) {
    a=schoon(a);
    if (a.size()<=1) return a;
    if (resultant(a,ds(a)).graad()<0) a=deel(a,deler(a,ds(a)),nullptr,true);
    return a;
}

Poly vul(const Poly& f,const Poly& x,const Poly& y,int n) {
    if (f.graad()<0) return {};
    Poly p=f[n],d=1;
    for (int j=n-1;j>=0;--j) {
        d=d*y;
        p=p*x+f[j]*d;
    }
    return p;
}
static int hoogte(const Biv& a) {
    int m=-1;
    for (auto& x:a) m=std::max(m,x.graad());
    return m;
}
Poly vul_s(const Biv& f, const Breuk& s) {
    Poly r;
    Geheel d=1;
    for (size_t i=f.size();i--;) {
        r=r*s.t+f[i]*d;
        d=d*s.n;
    }
    return r;
}
Poly vul_t(const Biv& f,const Breuk& t) {
    int n=hoogte(f);
    std::vector<Geheel> c;
    for (auto& p:f) c.push_back(vul(p,t.t,t.n,n)[0]);
    return Poly(std::move(c));
}
Poly vul(const Biv& f,const Paar& a) {
    int n=hoogte(f);
    Poly p,d=1;
    for (size_t i=f.size();i--;) {
        p=p*a.S+vul(f[i],a.T,a.D,n)*d;
        d=d*a.E;
    }
    return p;
}
Paar vast(const Reeel& t,const Reeel& s) {
    if (t.exact_rationaal()) return {t,s,s,t.laag().t,t.laag().n,Poly::x(),1};
    if (s.exact_rationaal()) return {t,s,t,Poly::x(),1,s.laag().t,s.laag().n};
    throw std::logic_error("twee onafhankelijke parameters");
}
static bool in_vak(const Reeel& s) {
    return vergelijk(s,-1)>=0 && vergelijk(s,1)<=0;
}
// Verander z=s+k*t in F. De coëfficiënten staan nu in Z[z], oplopend in t.
static Biv schuif(const Biv& f,int k) {
    Biv r;
    for (size_t i=f.size();i--;) {
        r=maal(r,{Poly::x(),-k});
        if (r.size()<f[i].termen().size()) r.resize(f[i].termen().size());
        for (int j=0;j<=f[i].graad();++j) r[j]=r[j]+f[i][j];
        kort(r);
    }
    return r;
}
static Poly macht(const Poly& p,int n) {
    if (!n) return 1;
    if (n==1) return p;
    auto m=macht(p*p,n/2);
    return n%2 ? m*p : m;
}
// De voorlaatste subresultant geeft de lineaire relatie tussen t en z.
// De schaling volgt dezelfde Brown-Traub-recursie als algebra::resultant.
static Biv relatie(Biv a,Biv b) {
    if (a.size()<b.size()) a.swap(b);
    if (b.size()<=2) return b;
    int d=int(a.size()-b.size());
    Poly c=-macht(b.back(),d),beta=d%2 ? 1 : -1;
    while (b.size()>2) {
        int n=int(a.size()-b.size())+1;
        while (a.size()>=b.size()) {
            auto k=a.size()-b.size();
            auto top=a.back(); a.pop_back();
            for (auto& x:a) x=x*b.back();
            for (size_t i=0;i+1<b.size();++i) a[i+k]=a[i+k]-b[i]*top;
            kort(a); --n;
        }
        if (a.empty()) return {};
        auto factor=macht(b.back(),n);
        for (auto& x:a) x=deel_exact(x*factor,beta);
        a.swap(b);
        d=int(a.size()-b.size());
        if (b.size()<=2) break;
        beta=-a.back()*macht(c,d);
        c=d==1 ? -b.back() : deel_exact(macht(-b.back(),d),macht(c,d-1));
    }
    return b;
}
static bool zelfde(const Reeel& t,const Poly& a,const Poly& d,const Reeel& x) {
    return teken(a*t.laag().n-d*t.laag().t,x)>=0 &&
           teken(a*t.hoog().n-d*t.hoog().t,x)<=0;
}
static void combinatie(std::vector<Paar>& uit,const Reeel& t,Biv f,const Reeel& gekozen) {
    kort_bij(f,&t);
    if (f.size()<=1) return;
    if (f.size()==2) {
        int zin=teken(f[1],t);
        auto a=-f[0]*zin,d=f[1]*zin;
        if (zelfde(gekozen,a,d,t)) uit.push_back({t,gekozen,t,Poly::x(),1,a,d});
        return;
    }
    for (int i:{0,-1,1}) {
        if (!teken(vul_s(f,i),t) && vergelijk(gekozen,i)) {
            combinatie(uit,t,deel(f,{-i,1},&t,true),gekozen);
            return;
        }
    }
    // Splits gemeenschappelijke wortels vóór de keuze van het primitieve element.
    auto discr=resultant(f,ds(f));
    if (!teken(discr,t)) {
        auto g=deler(f,ds(f),&t);
        if (g.size()<=1) throw std::logic_error("ontbrekende meervoudige wortel");
        combinatie(uit,t,g,gekozen);
        if (uit.empty()) combinatie(uit,t,deel(f,g,&t,true),gekozen);
        return;
    }
    if (t.exact_rationaal()) {
        for (auto& s:isoleer(vul_t(f,t.laag()))) if (in_vak(s)) uit.push_back(vast(t,s));
        return;
    }
    auto q=deel_exact(t.polynoom(),ggd(t.polynoom(),discr));
    if (q.graad()==1) {
        combinatie(uit,Reeel(Breuk(-q[0],q[1])),f,gekozen);
        return;
    }
    Biv a;
    for (auto& c:q.termen()) a.emplace_back(c);
    for (int k=0;;++k) {
        Biv b=schuif(f,k);
        auto p=primitief(resultant(a,b));
        if (p.graad()!=q.graad()*int(f.size()-1) || ggd(p,afgeleide(p)).graad()>0) continue;
        auto l=relatie(a,b);
        if (l.size()!=2 || ggd(l[1],p).graad()>0) continue;
        auto g=ggd(l[0],l[1]);
        auto A=deel_exact(-l[0],g), D=deel_exact(l[1],g);
        for (auto& z:isoleer(p)) {
            auto T=A,d=D;
            if (teken(d,z)<0) { T=-T; d=-d; }
            if (!zelfde(t,T,d,z)) continue;
            auto S=Poly::x()*d-T*k;
            if (!zelfde(gekozen,S,d,z)) continue;
            uit.push_back({t,gekozen,z,T,d,S,d});
            return;
        }
        return;
    }
}
// Een index van Cauchy over een geïsoleerde s-wortel levert het teken
// van g in die wortel. Alle coëfficiënten worden in dezelfde t geëvalueerd.
static void verklein(Biv& a,const Reeel& t) {
    auto& p=t.polynoom();
    for (int j=hoogte(a);j>=p.graad();--j) {
        std::vector<Geheel> c(j-p.graad());
        c.insert(c.end(),p.termen().begin(),p.termen().end());
        Poly h(std::move(c));
        for(auto& x:a) x=x*p[p.graad()]-h*x[j];
    }
    kort_bij(a,&t);
    Geheel g;
    for (auto& x:a) for (auto& y:x.termen()) {
        g=ggd(g,y);
        if (g.bits()==1) return;
    }
    if (g.teken()) for (auto& x:a) x=deel_exact(x,g);
}
static Biv rest(Biv a,const Biv& b,const Reeel& t) {
    int tekenfactor=1;
    const auto s=teken(b.back(),t);
    while (a.size()>=b.size()) {
        auto k=a.size()-b.size();
        auto top=a.back(); a.pop_back();
        for (auto& x:a) x=x*b.back();
        for (size_t j=0;j+1<b.size();++j) a[k+j]=a[k+j]-top*b[j];
        tekenfactor*=s;
        verklein(a,t);
    }
    if (tekenfactor<0) for (auto& x:a) x=-x;
    return a;
}
static std::vector<Biv> keten(Biv a,Biv b,const Reeel& t) {
    verklein(a,t); verklein(b,t);
    if (a.empty()) throw std::logic_error("verticale component");
    b=rest(b,a,t);
    std::vector<Biv> rij{a};
    while (!b.empty()) {
        rij.push_back(b);
        auto r=rest(a,b,t);
        for (auto& x:r) x=-x;
        a=std::move(b); b=std::move(r);
    }
    return rij;
}
static int wissel(const std::vector<Biv>& rij,const Reeel& t,const Breuk& s) {
    int n=0,vorig=0;
    for (auto& f:rij) {
        int i=teken(vul_s(f,s),t);
        if (i && vorig && i!=vorig) ++n;
        if (i) vorig=i;
    }
    return n;
}
int teken_bij(const Biv& f,const Biv& g,const Paar& a) {
    if (g.empty()) return 0;
    if (a.s.exact_rationaal()) return teken(vul_s(g,a.s.laag()),a.t);
    if (a.t.exact_rationaal()) return teken(vul_t(g,a.t.laag()),a.s);
    if (g.size()==1) return teken(g.front(),a.t);
    using algebra::filter::Interval;
    auto band=[](const Reeel& x) {
        x.verfijn(64);
        auto b=x.benadering();
        return Interval(algebra::filter::neer(b.first),algebra::filter::op(b.second));
    };
    auto t=band(a.t),s=band(a.s);
    Interval v(0);
    for (size_t j=g.size();j--;) {
        Interval w(0);
        for (int i=g[j].graad();i>=0;--i) w=w*t+Interval(g[j][i]);
        v=v*s+w;
    }
    if (std::isfinite(v.l) && std::isfinite(v.h) && v.teken()) return v.teken();
    if (!a.gekoppeld) return teken(vul(g,a),a.x);
    auto rij=keten(f,maal(ds(f),g),a.t);
    return wissel(rij,a.t,a.s.laag())-wissel(rij,a.t,a.s.hoog());
}
Paar verenig(const Biv& f,const Paar& a) {
    if (!a.gekoppeld) return a;
    if (a.t.exact_rationaal() || a.s.exact_rationaal()) return vast(a.t,a.s);
    // Als s zelf al de gezochte oplossing scheidt, geeft de lineaire
    // subresultant t zonder een nieuwe eliminatie met z=s+k*t.
    Biv p;
    for (auto& c:a.t.polynoom().termen()) p.emplace_back(c);
    auto l=relatie(p,schuif(f,0));
    if (l.size()==2 && teken(l[1],a.s)) {
        auto g=ggd(l[0],l[1]);
        auto t=deel_exact(-l[0],g),d=deel_exact(l[1],g);
        if (teken(d,a.s)<0) { t=-t; d=-d; }
        auto x=a.s;
        auto h=ggd(x.polynoom(),l[1]);
        if (h.graad()>0) {
            for (auto& s:isoleer(deel_exact(x.polynoom(),h))) {
                if (!vergelijk(s,x)) { x=s; break; }
            }
        }
        return {a.t,a.s,x,t,d,Poly::x(),1};
    }
    std::vector<Paar> kandidaten;
    combinatie(kandidaten,a.t,f,a.s);
    for (auto& kandidaat:kandidaten) if (!vergelijk(kandidaat.s,a.s)) return kandidaat;
    throw std::logic_error("geen gemeenschappelijk primitief element");
}
std::vector<Paar> vezel(const Biv& f,const Reeel& t) {
    std::vector<Paar> uit;
    if (t.exact_rationaal()) {
        for (auto& s:isoleer(vul_t(f,t.laag()))) if (in_vak(s)) uit.push_back(vast(t,s));
        return uit;
    }
    auto rij=keten(f,ds(f),t);
    if (wissel(rij,t,-1)==wissel(rij,t,1) && teken(vul_s(f,-1),t)) return uit;
    auto q=t.polynoom();
    auto speciaal=[&](const Poly& g) {
        if (g.graad()<1) return;
        auto d=ggd(q,g);
        if (d.graad()>0) q=teken(d,t) ? deel_exact(q,d) : d;
    };
    speciaal(f.back());
    speciaal(vul_s(f,-1));
    speciaal(vul_s(f,1));
    Biv lineair;
    if (rij.back().size()==2) {
        auto r=schoon(relatie(f,ds(f)));
        if (r.size()==2 && teken(r[1],t)) {
            if (teken(r[1],t)<0) { r[0]=-r[0]; r[1]=-r[1]; }
            Paar kandidaat{t,0,t,Poly::x(),1,-r[0],r[1]};
            if (!teken(vul(f,kandidaat),t) && !teken(vul(ds(f),kandidaat),t)) lineair=r;
        }
    }
    Biv a;
    for (auto& c:q.termen()) a.emplace_back(c);
    auto p=resultant(a,schuif(f,0));
    // Verwijder de bekende dubbele factoren vóór de wortelisolatie.
    // De gemeenschappelijke deler geldt voor alle door q beschreven
    // specialisaties waar de graden van de restketen behouden blijven.
    if (rij.back().size()>1) {
        auto h=primitief(resultant(a,schuif(lineair.empty()?rij.back():lineair,0)));
        if (h.graad()>0) {
            try { auto restp=deel_exact(p,h); deel_exact(restp,h); p=std::move(restp); }
            catch (const std::domain_error&) { /* andere specialisatie in q */ }
        }
    }
    for (auto& s:isoleer(p)) {
        if (!in_vak(s)) continue;
        if (s.exact_rationaal()) {
            if (!teken(vul_s(f,s.laag()),t)) uit.push_back(vast(t,s));
        } else if (wissel(rij,t,s.laag())>wissel(rij,t,s.hoog())) {
            if (!lineair.empty() && zelfde(s,-lineair[0],lineair[1],t))
                uit.push_back({t,s,t,Poly::x(),1,-lineair[0],lineair[1]});
            else uit.push_back({t,s,0,{},{},{},{},true});
        }
    }
    return uit;
}
}
