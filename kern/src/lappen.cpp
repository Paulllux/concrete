#include "lappen.h"
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <functional>
#include <chrono>
#include <map>
#include <memory>
#include <optional>
#include <set>
#include <tuple>
#include "doosboom.h"
#include "wis.h"

namespace wkern::lappen {
using namespace nurbs;
using nurbs::Kromme;
using nurbs::Lus;
using nurbs::Lichaam;
using nurbs::Veld;
using vrij11::Lap;
using vrij11::Jet;
using vrij11::P;
using W=parameters::W;
namespace {
using Q2=std::array<double,2>;
constexpr double tau=6.283185307179586;

double getal(const W& w) { eis(w.soort=='#',"getal verwacht in lap"); return std::stod(w.s); }
P punt(const W& w) {
    eis(w.soort=='[' && w.a.size()==3,"punt met drie getallen verwacht");
    return {getal(w.a[0]),getal(w.a[1]),getal(w.a[2])};
}

// B-splinelap: {"graad": [p, q], "knopen": [[u...], [v...]], "polen": [[[x,y,z], ...], ...]}
// (ingeklemde knopenrijen op [0, 1], optioneel "gewichten": [[w, ...], ...]).
Lap splinelap(const W& w) {
    const W* g=w.veld("graad");
    const W* k=w.veld("knopen");
    const W* p=w.veld("polen");
    eis(g && g->soort=='[' && g->a.size()==2 && k && k->soort=='[' && k->a.size()==2 && p && p->soort=='[',
        "lap: graad, knopen en polen verwacht");
    Lap l;
    l.gu=int(getal(g->a[0])); l.gv=int(getal(g->a[1]));
    eis(l.gu>=1 && l.gu<=15 && l.gv>=1 && l.gv<=15,"lap: graad 1 tot 15");
    for (auto& x:k->a[0].a) l.ku.push_back(getal(x));
    for (auto& x:k->a[1].a) l.kv.push_back(getal(x));
    for (auto& rij:p->a) {
        auto& r=l.p.emplace_back();
        for (auto& q:rij.a) r.push_back(punt(q));
        eis(r.size()==l.p.front().size(),"lap: rijen van gelijke lengte verwacht");
    }
    eis(l.ku.size()==l.p.size()+l.gu+1 && l.kv.size()==l.p.front().size()+l.gv+1,"lap: knopen passen niet bij de polen");
    const W* gw=w.veld("gewichten");
    for (std::size_t i=0;i<l.p.size();++i) {
        l.w.emplace_back(l.p[i].size(),1.);
        if (gw) for (std::size_t j=0;j<l.p[i].size();++j) l.w[i][j]=getal(gw->a.at(i).a.at(j));
    }
    l.toets();
    return l;
}

Lap bezierlap(const W& w) {
    if (w.soort=='{') return splinelap(w);
    eis(w.soort=='[' && w.a.size()>=2 && w.a.size()<=16,"lap: 2 tot 16 rijen stuurpunten verwacht");
    Lap l;
    l.gu=int(w.a.size())-1;
    for (auto& rij:w.a) {
        eis(rij.soort=='[' && rij.a.size()>=2 && rij.a.size()<=16 && rij.a.size()==w.a[0].a.size(),
            "lap: rijen van gelijke lengte verwacht");
        auto& r=l.p.emplace_back();
        for (auto& q:rij.a) r.push_back(punt(q));
        l.w.emplace_back(rij.a.size(),1.);
    }
    l.gv=int(w.a[0].a.size())-1;
    l.ku.assign(l.gu+1,0.); l.ku.resize(2*(l.gu+1),1.);
    l.kv.assign(l.gv+1,0.); l.kv.resize(2*(l.gv+1),1.);
    l.toets();
    return l;
}

bool ontaard(const Kromme& k) {
    for (auto& p:k.p) if (norm(p-k.p.front())>1e-12) return false;
    return true;
}
// 1: dezelfde stuurpunten, -1: omgekeerd, 0: verschillend.
int vergelijk_rand(const Kromme& a,const Kromme& b) {
    if (a.p.size()!=b.p.size()) return 0;
    bool z=true,t=true;
    const auto n=a.p.size();
    for (std::size_t i=0;i<n;++i) {
        z=z && norm(a.p[i]-b.p[i])<=1e-12;
        t=t && norm(a.p[i]-b.p[n-1-i])<=1e-12;
    }
    return z?1:t?-1:0;
}

Lichaam schil(const std::vector<Lap>& laps,const std::vector<char>& om) {
    Lichaam g;
    for (std::size_t i=0;i<laps.size();++i) g.voeg(laps[i],om[i]);
    std::vector<int> heen(g.ribben.size()),terug(g.ribben.size());
    for (auto& v:g.velden) for (auto& l:v.lussen) for (int id:l) ++(id>0?heen:terug)[std::abs(id)-1];
    // Een vrije ribbe wordt door het sluitvlak tegengesteld doorlopen.
    std::vector<std::pair<std::size_t,bool>> vrij;
    for (std::size_t i=0;i<g.ribben.size();++i) {
        eis(heen[i]<=1 && terug[i]<=1,"rand gedeeld door meer dan twee lappen");
        if (heen[i]+terug[i]==1) vrij.push_back({i,terug[i]==1});
    }
    auto begin=[&](std::size_t k){auto& e=g.ribben[vrij[k].first]; return vrij[k].second?e.a:e.b;};
    auto eind=[&](std::size_t k){auto& e=g.ribben[vrij[k].first]; return vrij[k].second?e.b:e.a;};
    std::vector<bool> klaar(vrij.size());
    std::vector<Lus> kappen;
    for (std::size_t s=0;s<vrij.size();++s) if (!klaar[s]) {
        Lus lus;
        std::size_t k=s;
        while (true) {
            klaar[k]=true;
            auto& e=g.ribben[vrij[k].first];
            lus.push_back(vrij[k].second?e.kromme:keer(e.kromme));
            if (eind(k)==begin(s)) break;
            std::size_t volgende=vrij.size();
            for (std::size_t j=0;j<vrij.size();++j) if (!klaar[j] && begin(j)==eind(k)) { volgende=j; break; }
            eis(volgende<vrij.size(),"open randlus bij het naaien");
            k=volgende;
        }
        kappen.push_back(std::move(lus));
    }
    for (auto& lus:kappen) g.vlak(lus);
    g.toets();
    return g;
}

// Gerichte inhoud (1/3 van de flux van p), grof bemonsterd: alleen voor de zin van de schil.
double gerichte_inhoud(const Lichaam& g) {
    double v=0;
    for (auto& f:g.velden) {
        if (f.lap.gu) {
            double s=0;
            for (int i=0;i<24;++i) for (int j=0;j<24;++j) {
                Jet x=f.lap((i+.5)/24,(j+.5)/24);
                s+=dot(x.p,kruis(x.du,x.dv));
            }
            v+=(f.om?-1:1)*s/(24.*24*3);
        } else {
            P a{};
            for (auto& l:f.lussen) for (int id:l) {
                auto& k=g.ribben[std::abs(id)-1].kromme;
                for (int j=0;j<64;++j) {
                    double t0=j/64.,t1=(j+1)/64.;
                    if (id<0) { t0=1-t0; t1=1-t1; }
                    a=a+kruis(k(t0),k(t1))*.5;
                }
            }
            v+=dot(f.c,a)/3;
        }
    }
    return v;
}

int vakken(const Kromme& k) {
    int n=0;
    for (std::size_t i=1;i<k.k.size();++i) if (k.k[i]>k.k[i-1]) ++n;
    return n;
}

// Eén knoop invoegen, in homogene coördinaten.
Kromme voeg_knoop(const Kromme& k,double t) {
    const int g=k.g;
    const int n=int(k.p.size());
    int s=g;
    while (s<n-1 && k.k[s+1]<=t) ++s;
    Kromme r{g,{},{},{}};
    for (int i=0;i<=n;++i) {
        if (i<=s-g) { r.p.push_back(k.p[i]); r.w.push_back(k.w[i]); }
        else if (i<=s) {
            const double a=(t-k.k[i])/(k.k[i+g]-k.k[i]);
            const double w=(1-a)*k.w[i-1]+a*k.w[i];
            r.p.push_back((k.p[i-1]*((1-a)*k.w[i-1])+k.p[i]*(a*k.w[i]))/w);
            r.w.push_back(w);
        } else { r.p.push_back(k.p[i-1]); r.w.push_back(k.w[i-1]); }
    }
    r.k=k.k;
    r.k.insert(r.k.begin()+s+1,t);
    return r;
}
std::pair<Kromme,Kromme> knip(Kromme k,double t) {
    eis(t>0 && t<1,"knip buiten de kromme");
    while (std::count(k.k.begin(),k.k.end(),t)<k.g) k=voeg_knoop(k,t);
    const int g=k.g;
    const int m=int(std::find(k.k.begin(),k.k.end(),t)-k.k.begin());
    const int c=m-1;
    Kromme a{g,{},{k.p.begin(),k.p.begin()+c+1},{k.w.begin(),k.w.begin()+c+1}};
    Kromme b{g,{},{k.p.begin()+c,k.p.end()},{k.w.begin()+c,k.w.end()}};
    for (int i=0;i<m;++i) a.k.push_back(k.k[i]/t);
    a.k.insert(a.k.end(),g+1,1.);
    b.k.assign(g+1,0.);
    for (std::size_t i=m+g;i<k.k.size();++i) b.k.push_back((k.k[i]-t)/(1-t));
    for (auto* x:{&a,&b}) { x->k.front()=0; x->k.back()=1; for (int i=0;i<=g;++i) { x->k[i]=0; x->k[x->k.size()-1-i]=1; } }
    return {a,b};
}

// ---------------------------------------------------------------- dragers en vlakken
// Bernstein-basis met afgeleide, ook buiten [0,1]: een Bézierlap loopt als veelterm door.
void bernstein(int g,double t,double* b,double* d) {
    double c[16];
    c[0]=1;
    for (int i=1;i<=g;++i) c[i]=c[i-1]*(g-i+1)/i;
    double pt[16],ps[16];                 // dezelfde machten, één keer per exponent
    for (int i=0;i<=g;++i) { pt[i]=wis::pow(t,i); ps[i]=wis::pow(1-t,i); }
    for (int i=0;i<=g;++i) {
        b[i]=c[i]*pt[i]*ps[g-i];
        d[i]=c[i]*((i?i*pt[i-1]*ps[g-i]:0)-(g-i?(g-i)*pt[i]*ps[g-i-1]:0));
    }
}
struct Opp {
    bool vlak=false;
    Lap l;
    P c,x,y;
    mutable std::vector<P> rooster;  // de 13 x 13 beginpunten van startpunt(), één keer berekend
    bool bezier() const { return l.ku.size()==std::size_t(2*(l.gu+1)) && l.kv.size()==std::size_t(2*(l.gv+1)); }
    Jet operator()(double u,double v) const {
        if (vlak) return {c+x*u+y*v,x,y};
        if (!bezier()) return l(std::clamp(u,0.,1.),std::clamp(v,0.,1.));
        double bu[16],du[16],bv[16],dv[16];
        bernstein(l.gu,u,bu,du); bernstein(l.gv,v,bv,dv);
        P s,su,sv;
        double h=0,hu=0,hv=0;
        for (int i=0;i<=l.gu;++i) for (int j=0;j<=l.gv;++j) {
            const double w=l.w[i][j];
            s=s+l.p[i][j]*(w*bu[i]*bv[j]); su=su+l.p[i][j]*(w*du[i]*bv[j]); sv=sv+l.p[i][j]*(w*bu[i]*dv[j]);
            h+=w*bu[i]*bv[j]; hu+=w*du[i]*bv[j]; hv+=w*bu[i]*dv[j];
        }
        s=s/h;
        return {s,(su-s*hu)/h,(sv-s*hv)/h};
    }
};

void startpunt(const Opp& o,P p,double& u,double& v) {
    if (o.vlak) { u=dot(p-o.c,o.x); v=dot(p-o.c,o.y); return; }
    if (o.rooster.empty())
        for (int i=0;i<=12;++i) for (int j=0;j<=12;++j) o.rooster.push_back(o(i/12.,j/12.).p);
    double best=1e300;
    for (int i=0;i<=12;++i) for (int j=0;j<=12;++j) {
        const double d=norm(o.rooster[std::size_t(i*13+j)]-p);
        if (d<best) { best=d; u=i/12.; v=j/12.; }
    }
}
double projecteer(const Opp& o,P p,double& u,double& v) {
    if (o.vlak) { u=dot(p-o.c,o.x); v=dot(p-o.c,o.y); return std::abs(dot(p-o.c,kruis(o.x,o.y))); }
    for (int i=0;i<60;++i) {
        Jet j=o(u,v);
        P r=p-j.p;
        const double a=dot(j.du,j.du),b=dot(j.du,j.dv),c=dot(j.dv,j.dv),d=a*c-b*b;
        if (!(d>1e-300)) break;
        const double e=dot(j.du,r),f=dot(j.dv,r);
        const double du=(c*e-b*f)/d,dv=(a*f-b*e)/d;
        const double u0=u,v0=v;
        u=std::clamp(u+du,-.3,1.3); v=std::clamp(v+dv,-.3,1.3);
        if (std::abs(du)+std::abs(dv)<1e-16) break;
        // Stilstand (ook tegen de grens): verdere stappen geven hetzelfde.
        if (u==u0 && v==v0) break;
    }
    return norm(p-o(u,v).p);
}

bool los3(const P& a,const P& b,const P& c,const P& r,P& x) {
    const double d=dot(a,kruis(b,c));
    if (!(std::abs(d)>1e-300)) return false;
    x={dot(r,kruis(b,c))/d,dot(a,kruis(r,c))/d,dot(a,kruis(b,r))/d};
    return true;
}
bool los4(double m[4][5],double x[4]) {
    for (int k=0;k<4;++k) {
        int p=k;
        for (int i=k+1;i<4;++i) if (std::abs(m[i][k])>std::abs(m[p][k])) p=i;
        if (!(std::abs(m[p][k])>1e-300)) return false;
        for (int j=0;j<5;++j) std::swap(m[k][j],m[p][j]);
        for (int i=k+1;i<4;++i) {
            const double f=m[i][k]/m[k][k];
            for (int j=k;j<5;++j) m[i][j]-=f*m[k][j];
        }
    }
    for (int k=3;k>=0;--k) {
        double s=m[k][4];
        for (int j=k+1;j<4;++j) s-=m[k][j]*x[j];
        x[k]=s/m[k][k];
    }
    return true;
}

bool in_veelhoek(const std::vector<std::vector<Q2>>& poly,Q2 q,double tol) {
    bool binnen=false;
    for (auto& l:poly) for (std::size_t i=0;i<l.size();++i) {
        const Q2 a=l[i],b=l[(i+1)%l.size()];
        const double ex=b[0]-a[0],ey=b[1]-a[1],L=ex*ex+ey*ey;
        const double t=L>0?std::clamp(((q[0]-a[0])*ex+(q[1]-a[1])*ey)/L,0.,1.):0.;
        const double dx=a[0]+t*ex-q[0],dy=a[1]+t*ey-q[1];
        if (tol>0 && dx*dx+dy*dy<=tol*tol) return true;
        if ((a[1]>q[1])!=(b[1]>q[1]) && q[0]<a[0]+(q[1]-a[1])*ex/ey) binnen=!binnen;
    }
    return binnen;
}

// Per lus van een veelhoek: de omhullende en de randen per strook in v (vakken op de hoogte), om
// in_veelhoek alleen de randen te laten toetsen die iets kunnen bijdragen (zelfde uitkomst).
struct Veelhoekindex {
    struct Lus { double x0,x1,y0,y1,h=1; std::vector<std::vector<std::uint32_t>> vak; };
    std::vector<Lus> lussen;
    explicit Veelhoekindex(const std::vector<std::vector<Q2>>& poly) {
        for (auto& l:poly) {
            Lus u{1e300,-1e300,1e300,-1e300};
            for (auto& q:l) { u.x0=std::min(u.x0,q[0]); u.x1=std::max(u.x1,q[0]); u.y0=std::min(u.y0,q[1]); u.y1=std::max(u.y1,q[1]); }
            const std::size_t n=l.size(),m=std::max<std::size_t>(1,std::min<std::size_t>(4096,n/4));
            u.h=(u.y1-u.y0)/double(m);
            u.vak.assign(m,{});
            for (std::size_t i=0;i<n;++i) {
                const Q2 a=l[i],b=l[(i+1)%n];
                for (std::size_t k=strook(u,std::min(a[1],b[1]));k<=strook(u,std::max(a[1],b[1]));++k)
                    u.vak[k].push_back(std::uint32_t(i));
            }
            lussen.push_back(std::move(u));
        }
    }
    static std::size_t strook(const Lus& u,double y) {
        if (!(u.h>0)) return 0;
        const double k=std::floor((y-u.y0)/u.h);
        return std::size_t(std::clamp(k,0.,double(u.vak.size()-1)));
    }
};
// Zoals in_veelhoek, met de index: een lus waar q (met tol en een marge voor afronding) buiten de omhullende
// ligt, draagt niets bij (geen rand binnen tol, en geen of een even aantal kruisingen); in een lus alleen
// de randen uit de stroken binnen tol van q (andere kruisen de lijn v = q niet en liggen verder dan tol).
bool in_veelhoek(const std::vector<std::vector<Q2>>& poly,const Veelhoekindex& ix,Q2 q,double tol) {
    bool binnen=false;
    for (std::size_t li=0;li<poly.size();++li) {
        auto& l=poly[li];
        auto& u=ix.lussen[li];
        const double marge=std::max(tol,0.)+1e-12*(1+std::abs(u.x0)+std::abs(u.x1)+std::abs(u.y0)+std::abs(u.y1));
        if (q[0]<u.x0-marge || q[0]>u.x1+marge || q[1]<u.y0-marge || q[1]>u.y1+marge) continue;
        const std::size_t k0=Veelhoekindex::strook(u,q[1]-marge),k1=Veelhoekindex::strook(u,q[1]+marge);
        const std::size_t n=l.size();
        std::vector<std::uint32_t> kandidaten;
        for (std::size_t k=k0;k<=k1;++k) kandidaten.insert(kandidaten.end(),u.vak[k].begin(),u.vak[k].end());
        if (k1>k0) {
            std::stable_sort(kandidaten.begin(),kandidaten.end());
            kandidaten.erase(std::unique(kandidaten.begin(),kandidaten.end()),kandidaten.end());
        }
        for (std::uint32_t i:kandidaten) {
            const Q2 a=l[i],b=l[(i+1)%n];
            const double ex=b[0]-a[0],ey=b[1]-a[1],L=ex*ex+ey*ey;
            const double t=L>0?std::clamp(((q[0]-a[0])*ex+(q[1]-a[1])*ey)/L,0.,1.):0.;
            const double dx=a[0]+t*ex-q[0],dy=a[1]+t*ey-q[1];
            if (tol>0 && dx*dx+dy*dy<=tol*tol) return true;
            if ((a[1]>q[1])!=(b[1]>q[1]) && q[0]<a[0]+(q[1]-a[1])*ex/ey) binnen=!binnen;
        }
    }
    return binnen;
}

struct Vl {
    int s=0;
    Id i=0;
    Opp o;
    bool om=false,volledig=false;
    std::vector<std::vector<int>> lussen;
    const Lichaam* g=nullptr;
    P lo,hi;
    double maat=1;
    Q2 q(double u,double v) const { return {u,om?-v:v}; }
    Q2 uv(Q2 x) const { return {x[0],om?-x[1]:x[1]}; }
    bool binnen(double u,double v,double tol) const {
        if (!o.vlak && (u<-tol || u>1+tol || v<-tol || v>1+tol)) return false;
        if (!o.vlak && volledig) return true;
        const auto& p=poly();
        if (!index_) index_=std::make_shared<const Veelhoekindex>(p);
        return in_veelhoek(p,*index_,q(u,v),tol*maat);
    }
    // De randen in de parameterkaart en de dozen van de stukken van de drager: pas gemaakt als ze
    // nodig zijn (een vlak ver van het andere lichaam krijgt ze nooit).
    const std::vector<std::vector<Q2>>& poly() const;
    const doosboom::Boom& boom() const;
    doosboom::Doos doos() const { return {lo,hi}; }
private:
    mutable std::vector<std::vector<Q2>> poly_;
    mutable bool poly_klaar_=false;
    mutable std::shared_ptr<const doosboom::Boom> boom_;
    mutable std::shared_ptr<const Veelhoekindex> index_;
};

std::vector<Q2> volg(const Vl& f,const Kromme& k,int n,bool terug) {
    std::vector<Q2> uit;
    double u=.5,v=.5;
    for (int j=0;j<=n;++j) {
        double t=double(j)/n;
        if (terug) t=1-t;
        const P p=k(t);
        if (!j) startpunt(f.o,p,u,v);
        projecteer(f.o,p,u,v);
        uit.push_back(f.q(u,v));
    }
    return uit;
}

const std::vector<std::vector<Q2>>& Vl::poly() const {
    if (poly_klaar_) return poly_;
    for (auto& l:lussen) {
        auto& p=poly_.emplace_back();
        for (int id:l) {
            auto& k=g->ribben[std::abs(id)-1].kromme;
            auto rij=volg(*this,k,std::max(32,16*vakken(k)),id<0);
            p.insert(p.end(),rij.begin(),rij.end()-1);
        }
    }
    poly_klaar_=true;
    return poly_;
}

// Een B-splinelap met de knopen tu en tv erbij (in homogene coördinaten, de vorm blijft).
Lap voeg_knopen_in(const Lap& l,const Rij& tu,const Rij& tv) {
    Lap r=l;
    if (!tu.empty()) {
        r.p.clear(); r.w.clear();
        for (std::size_t j=0;j<l.p[0].size();++j) {
            Kromme k{l.gu,l.ku,{},{}};
            for (std::size_t i=0;i<l.p.size();++i) { k.p.push_back(l.p[i][j]); k.w.push_back(l.w[i][j]); }
            for (double t:tu) k=voeg_knoop(k,t);
            if (r.p.empty()) { r.p.resize(k.p.size()); r.w.resize(k.p.size()); r.ku=k.k; }
            for (std::size_t i=0;i<k.p.size();++i) { r.p[i].push_back(k.p[i]); r.w[i].push_back(k.w[i]); }
        }
    }
    if (!tv.empty()) {
        for (std::size_t i=0;i<r.p.size();++i) {
            Kromme k{r.gv,l.kv,r.p[i],r.w[i]};
            for (double t:tv) k=voeg_knoop(k,t);
            r.p[i]=k.p; r.w[i]=k.w;
            if (i+1==r.p.size()) r.kv=k.k;
        }
    }
    return r;
}

// De dozen van de stukken van een lap: knopen ingevoegd tot minstens zestien vakken per richting;
// het stuk boven een vak ligt in de convexe omhulling van zijn (gu+1) x (gv+1) polen (bij
// positieve gewichten). Anders één doos om alle polen.
std::vector<doosboom::Doos> lapdozen(const Lap& l) {
    bool positief=true;
    for (auto& rij:l.w) for (double w:rij) positief=positief && w>0;
    doosboom::Doos alles;
    for (auto& rij:l.p) for (P p:rij) alles.neem(p);
    if (!positief) return {alles};
    constexpr int N=16;
    auto nieuw=[&](const Rij& k) {
        Rij t;
        for (int i=1;i<N;++i) {
            const double x=double(i)/N;
            if (std::find(k.begin(),k.end(),x)==k.end()) t.push_back(x);
        }
        return t;
    };
    const Lap f=voeg_knopen_in(l,nieuw(l.ku),nieuw(l.kv));
    std::vector<doosboom::Doos> uit;
    const int nu=int(f.p.size()),nv=int(f.p[0].size());
    for (int a=f.gu;a<nu;++a) if (f.ku[a]<f.ku[a+1])
        for (int b=f.gv;b<nv;++b) if (f.kv[b]<f.kv[b+1]) {
            doosboom::Doos d;
            for (int i=a-f.gu;i<=a;++i) for (int j=b-f.gv;j<=b;++j) d.neem(f.p[i][j]);
            uit.push_back(d);
        }
    if (uit.empty()) uit.push_back(alles);
    return uit;
}

const doosboom::Boom& Vl::boom() const {
    if (!boom_) boom_=std::make_shared<const doosboom::Boom>(o.vlak?std::vector<doosboom::Doos>{doos()}:lapdozen(o.l));
    return *boom_;
}

std::vector<Vl> lees_vlakken(const Lichaam& g,int s) {
    std::vector<Vl> uit;
    for (Id i=0;i<g.velden.size();++i) {
        auto& v=g.velden[i];
        eis(!v.straal,"cilindervlak in vereniging van vrije vormen niet ondersteund");
        Vl f;
        f.s=s; f.i=i; f.lussen=v.lussen; f.om=v.om; f.volledig=v.volledig; f.g=&g;
        f.lo={1e300,1e300,1e300}; f.hi=f.lo*-1;
        auto neem=[&](P p) {
            f.lo={std::min(f.lo.x,p.x),std::min(f.lo.y,p.y),std::min(f.lo.z,p.z)};
            f.hi={std::max(f.hi.x,p.x),std::max(f.hi.y,p.y),std::max(f.hi.z,p.z)};
        };
        if (v.lap.gu) {
            f.o.l=v.lap;
            for (auto& rij:v.lap.p) for (P p:rij) neem(p);
        } else {
            f.o.vlak=true; f.om=false; f.o.c=v.c;
            const P n=v.n,a=std::abs(n.x)<.9?P{1,0,0}:P{0,1,0};
            f.o.x=kruis(a,n); f.o.x=f.o.x/norm(f.o.x); f.o.y=kruis(n,f.o.x);
        }
        for (auto& l:v.lussen) for (int id:l) for (P p:g.ribben[std::abs(id)-1].kromme.p) neem(p);
        if (f.o.vlak) f.maat=std::max(1e-9,norm(f.hi-f.lo));
        uit.push_back(std::move(f));
    }
    return uit;
}

bool overlap(const Vl& a,const Vl& b,double marge) {
    return a.lo.x<=b.hi.x+marge && b.lo.x<=a.hi.x+marge && a.lo.y<=b.hi.y+marge && b.lo.y<=a.hi.y+marge &&
           a.lo.z<=b.hi.z+marge && b.lo.z<=a.hi.z+marge;
}

// ---------------------------------------------------------------- snijden
struct Treffer { double t,u,v; P p; };

std::vector<Treffer> kromme_op_vlak(const Kromme& k,const Vl& f,double schaal) {
    std::vector<Treffer> uit;
    const int n=std::max(96,48*vakken(k));
    auto newton=[&](double t,double u,double v)->std::optional<Treffer> {
        for (int i=0;i<60;++i) {
            auto [p,dp]=k.raak(std::clamp(t,0.,1.));
            Jet s=f.o(u,v);
            const P F=s.p-p;
            if (norm(F)<1e-15*schaal) break;
            P x;
            if (!los3(dp,s.du*-1,s.dv*-1,F,x)) return std::nullopt;
            const double t0=t,u0=u,v0=v;
            t+=x.x; u+=x.y; v+=x.z;
            if (!(std::abs(t)<10 && (f.o.vlak || (std::abs(u)<10 && std::abs(v)<10)))) return std::nullopt;
            if (t==t0 && u==u0 && v==v0) break;
        }
        if (norm(k(std::clamp(t,0.,1.))-f.o(u,v).p)>1e-11*schaal || t<-1e-12 || t>1+1e-12 || !f.binnen(u,v,1e-9))
            return std::nullopt;
        t=std::clamp(t,0.,1.);
        return Treffer{t,u,v,k(t)};
    };
    // Newton vanuit elk monster; een wortel telt alleen vanuit een naburig monster. Een monster
    // ver buiten de omhullende dozen van de stukken van de drager wordt niet geprojecteerd.
    const auto& boom=f.boom();
    double u=.5,v=.5;
    bool warm=false;
    for (int j=0;j<=n;++j) {
        const double t=double(j)/n;
        const P p=k(t);
        const double stap=norm(k(std::min(1.,t+1./n))-k(std::max(0.,t-1./n)));
        const double m=4*stap+1e-9*schaal;
        if (!boom.bij(p,m)) {
            warm=false;
            continue;
        }
        if (!warm) { startpunt(f.o,p,u,v); warm=true; }
        double afstand=projecteer(f.o,p,u,v);
        if (afstand>.2*schaal) { startpunt(f.o,p,u,v); afstand=projecteer(f.o,p,u,v); }
        if (afstand>4*stap+1e-9*schaal) continue;
        auto x=f.o.vlak?newton(t,u,v):newton(t,std::clamp(u,0.,1.),std::clamp(v,0.,1.));
        if (x && std::abs(x->t-t)<=1.5/n) uit.push_back(*x);
        // Een eindpunt dat op de drager ligt, ook zonder snijden (raakpunt).
        if ((j==0 || j==n) && afstand<1e-10*schaal && f.binnen(u,v,1e-9)) uit.push_back({t,u,v,p});
    }
    std::stable_sort(uit.begin(),uit.end(),[](auto& a,auto& b){return a.t<b.t;});
    // Raakt een eindpunt de drager, dan geeft afrondruis vlak ernaast schijnbare tekenwissels.
    std::vector<Treffer> eind;
    for (auto& x:uit) if (x.t==0 || x.t==1) eind.push_back(x);
    std::vector<Treffer> uniek;
    for (auto& x:uit) {
        bool weg=!uniek.empty() && norm(x.p-uniek.back().p)<=1e-9*schaal;
        if (x.t!=0 && x.t!=1) for (auto& e:eind) weg=weg || norm(x.p-e.p)<=1e-5*schaal;
        if (!weg) uniek.push_back(x);
    }
    return uniek;
}

// Ligt p op de kromme? Geeft de parameter of niets.
std::optional<double> op_kromme(const Kromme& k,P p,double tol) {
    const int n=std::max(64,32*vakken(k));
    int beste=0;
    double d=1e300;
    for (int j=0;j<=n;++j) { const double e=norm(k(double(j)/n)-p); if (e<d) { d=e; beste=j; } }
    double t=double(beste)/n;
    for (int i=0;i<50;++i) {
        auto [q,dq]=k.raak(t);
        const double l=dot(dq,dq);
        if (!(l>0)) break;
        const double dt=dot(p-q,dq)/l;
        t=std::clamp(t+dt,0.,1.);
        if (std::abs(dt)<1e-16) break;
    }
    if (norm(k(t)-p)>tol) return std::nullopt;
    return t;
}

// Kruisingen van twee krommen in één vlak met normaal n: (t1, t2) per snijpunt, en waar een eindpunt
// van de ene op de andere ligt. Bemonsterd in het vlak, daarna Newton op beide parameters.
std::vector<std::pair<double,double>> kruisingen(const Kromme& k1,const Kromme& k2,P n,double tol) {
    const P a=std::abs(n.x)<.9?P{1,0,0}:P{0,1,0};
    P ex=kruis(a,n);
    ex=ex/norm(ex);
    const P ey=kruis(n,ex)/norm(n);
    auto twee=[&](P p) { return Q2{dot(p,ex),dot(p,ey)}; };
    const int n1=std::max(64,32*vakken(k1)),n2=std::max(64,32*vakken(k2));
    std::vector<Q2> m1(n1+1),m2(n2+1);
    for (int i=0;i<=n1;++i) m1[i]=twee(k1(double(i)/n1));
    for (int j=0;j<=n2;++j) m2[j]=twee(k2(double(j)/n2));
    std::vector<std::pair<double,double>> uit;
    auto neem=[&](double t1,double t2) {
        for (auto& x:uit) if (norm(k1(x.first)-k1(t1))<=tol) return;
        uit.push_back({t1,t2});
    };
    auto newton=[&](double t1,double t2) {
        for (int it=0;it<60;++it) {
            auto [p1,d1]=k1.raak(std::clamp(t1,0.,1.));
            auto [p2,d2]=k2.raak(std::clamp(t2,0.,1.));
            const P F=p1-p2;
            const double a11=dot(d1,ex),a12=-dot(d2,ex),a21=dot(d1,ey),a22=-dot(d2,ey),det=a11*a22-a12*a21;
            if (!(std::abs(det)>1e-300)) return;
            const double f1=-dot(F,ex),f2=-dot(F,ey);
            const double o1=t1,o2=t2;
            t1+=(f1*a22-a12*f2)/det; t2+=(a11*f2-a21*f1)/det;
            if (!(t1>-.5 && t1<1.5 && t2>-.5 && t2<1.5)) return;
            if (t1==o1 && t2==o2) break;
        }
        if (t1<-1e-12 || t1>1+1e-12 || t2<-1e-12 || t2>1+1e-12) return;
        t1=std::clamp(t1,0.,1.); t2=std::clamp(t2,0.,1.);
        if (norm(k1(t1)-k2(t2))<=tol) neem(t1,t2);
    };
    for (int i=0;i<n1;++i) for (int j=0;j<n2;++j) {
        const Q2 p=m1[i],r={m1[i+1][0]-p[0],m1[i+1][1]-p[1]},q=m2[j],s={m2[j+1][0]-q[0],m2[j+1][1]-q[1]};
        const double d=r[0]*s[1]-r[1]*s[0];
        if (!(std::abs(d)>1e-300)) continue;
        const double w0=q[0]-p[0],w1=q[1]-p[1];
        const double u=(w0*s[1]-w1*s[0])/d,v=(w0*r[1]-w1*r[0])/d;
        if (u>-.25 && u<1.25 && v>-.25 && v<1.25) newton((i+std::clamp(u,0.,1.))/n1,(j+std::clamp(v,0.,1.))/n2);
    }
    for (int e=0;e<2;++e) {
        if (auto t=op_kromme(k2,k1(e),tol)) neem(e,*t);
        if (auto t=op_kromme(k1,k2(e),tol)) neem(*t,e);
    }
    return uit;
}

struct Knopen {
    std::vector<P> p;
    double tol;
    Id id(P q) {
        for (Id i=0;i<p.size();++i) if (norm(p[i]-q)<=tol) return i;
        p.push_back(q);
        return Id(p.size()-1);
    }
};

struct Punt4 { P p; double u,v,s,r; P t; };
struct Lijn {
    Id va=0,vb=0;
    std::size_t fa=0,fb=0;  // vlak van A en van B
    std::vector<Punt4> p;
    Kromme k;
};

struct Paar {
    const Vl& a;
    const Vl& b;
    double schaal;
    bool zelfde(double& u,double& v,double& s,double& r,P Q,P T) const {
        for (int i=0;i<60;++i) {
            Jet A=a.o(u,v),B=b.o(s,r);
            const P F=A.p-B.p;
            const double g=dot(A.p-Q,T);
            if (norm(F)<1e-15*schaal && std::abs(g)<1e-15*schaal) return true;
            double m[4][5]={{A.du.x,A.dv.x,-B.du.x,-B.dv.x,-F.x},{A.du.y,A.dv.y,-B.du.y,-B.dv.y,-F.y},
                            {A.du.z,A.dv.z,-B.du.z,-B.dv.z,-F.z},{dot(T,A.du),dot(T,A.dv),0,0,-g}};
            double x[4];
            if (!los4(m,x)) return false;
            const double u0=u,v0=v,s0=s,r0=r;
            u+=x[0]; v+=x[1]; s+=x[2]; r+=x[3];
            // Een vlak vlak heeft parameters in mm; alleen lapparameters zijn begrensd.
            if (!((a.o.vlak || (std::abs(u)<10 && std::abs(v)<10)) && (b.o.vlak || (std::abs(s)<10 && std::abs(r)<10))))
                return false;
            if (u==u0 && v==v0 && s==s0 && r==r0) break;
        }
        Jet A=a.o(u,v),B=b.o(s,r);
        return norm(A.p-B.p)<1e-12*schaal && std::abs(dot(A.p-Q,T))<1e-11*schaal;
    }
    P raak(double u,double v,double s,double r) const {
        Jet A=a.o(u,v),B=b.o(s,r);
        P t=kruis(kruis(A.du,A.dv),kruis(B.du,B.dv));
        const double l=norm(t);
        eis(l>1e-14,"rakende dragers langs een snijlijn");
        return t/l;
    }
};

// Marcheer vanaf een randpunt tot het volgende. Leeg als de lijn de vlakken niet in gaat.
std::optional<Lijn> marcheer(const Paar& pr,const Punt4& start,const std::vector<Punt4>& doelen,
                             std::vector<bool>& bezet,std::size_t zelf,double stap0) {
    auto binnen=[&](const Punt4& x,double tol){return pr.a.binnen(x.u,x.v,tol) && pr.b.binnen(x.s,x.r,tol);};
    Punt4 h=start;
    h.t=pr.raak(h.u,h.v,h.s,h.r);
    int richting=0;
    for (int z:{1,-1}) {
        Punt4 x=h;
        const P T=h.t*double(z);
        if (!pr.zelfde(x.u,x.v,x.s,x.r,h.p+T*(stap0*.05),T)) continue;
        if (binnen(x,0)) { richting=z; break; }
    }
    if (!richting) return std::nullopt;
    h.t=h.t*double(richting);
    Lijn lijn;
    lijn.p.push_back(h);
    double stap=stap0;
    for (int n=0;n<200000;++n) {
        // Een doel vlak voor ons sluit de lijn exact af.
        std::size_t beste=doelen.size();
        double afstand=1e300;
        for (std::size_t j=0;j<doelen.size();++j) if (j!=zelf && !bezet[j]) {
            const double d=norm(doelen[j].p-h.p);
            if (d<=stap*1.01 && dot(doelen[j].p-h.p,h.t)>0 && d<afstand) { afstand=d; beste=j; }
        }
        if (beste<doelen.size()) {
            Punt4 e=doelen[beste];
            e.t=pr.raak(e.u,e.v,e.s,e.r);
            if (dot(e.t,h.t)<0) e.t=e.t*-1.;
            lijn.p.push_back(e);
            bezet[beste]=true;
            return lijn;
        }
        Punt4 x=h;
        if (!pr.zelfde(x.u,x.v,x.s,x.r,h.p+h.t*stap,h.t)) {
            stap/=2;
            eis(stap>1e-9*pr.schaal,"snijlijn: marcheren convergeert niet");
            continue;
        }
        x.p=pr.a.o(x.u,x.v).p;
        x.t=pr.raak(x.u,x.v,x.s,x.r);
        if (dot(x.t,h.t)<0) x.t=x.t*-1.;
        if (dot(x.t,h.t)<wis::cos(.06)) {
            stap/=2;
            eis(stap>1e-9*pr.schaal,"snijlijn: te sterke kromming");
            continue;
        }
        if (!binnen(x,1e-12)) {
            stap/=2;
            eis(stap>1e-9*pr.schaal,"snijlijn verlaat de vlakken buiten een bekend randpunt");
            continue;
        }
        lijn.p.push_back(x);
        h=x;
        stap=std::min(stap*1.5,stap0);
    }
    throw NietOndersteund("snijlijn: te veel stappen");
}

// Hermite-stukken met de echte raakrichting; verfijn tot het midden op beide dragers ligt.
// Lengte van de raakarmen van een Hermite-stuk met koorde L en eenheidsraaklijnen ta, tb: die van de
// cirkelboog door beide eindpunten met die raaklijnen (L/3 voor een recht stuk). Een stuk volgt dan
// een kromme met traag veranderende kromming tot op de zesde orde in plaats van de vierde.
double arm(P ta,P tb,double L) {
    const double c=std::clamp(dot(ta,tb),-1.,1.);
    return 2*L/(3*(1+std::sqrt((1+c)/2)));
}

// Volgt het Hermite-stuk van p[i] naar p[k] (met de echte raakrichtingen) de marspunten ertussen
// binnen tol? Elk tussenpunt tegen het dichtste punt van het stuk (Newton vanaf de booglengte).
bool volgt(const std::vector<Punt4>& p,std::size_t i,std::size_t k,double tol) {
    const P a=p[i].p,b=p[k].p;
    const double L=norm(b-a);
    if (!(L>0) || dot(p[i].t,p[k].t)<wis::cos(.5)) return false;
    const double al=arm(p[i].t,p[k].t,L);
    const P c1=a+p[i].t*al,c2=b-p[k].t*al;
    auto h=[&](double s){ const double r=1-s; return a*(r*r*r)+c1*(3*r*r*s)+c2*(3*r*s*s)+b*(s*s*s); };
    auto dh=[&](double s){ const double r=1-s; return (c1-a)*(3*r*r)+(c2-c1)*(6*r*s)+(b-c2)*(3*s*s); };
    auto ddh=[&](double s){ return (c2-c1*2.+a)*(6*(1-s))+(b-c2*2.+c1)*(6*s); };
    double totaal=0;
    for (std::size_t m=i;m<k;++m) totaal+=norm(p[m+1].p-p[m].p);
    double l=0;
    for (std::size_t m=i+1;m<k;++m) {
        l+=norm(p[m].p-p[m-1].p);
        double s=l/totaal;
        for (int it=0;it<8;++it) {
            const P e=h(s)-p[m].p,d=dh(s);
            const double f=dot(e,d),df=dot(d,d)+dot(e,ddh(s));
            if (!(df>0)) break;
            s=std::clamp(s-f/df,0.,1.);
        }
        if (norm(h(s)-p[m].p)>tol) return false;
    }
    return true;
}

Kromme pas(const Paar& pr,std::vector<Punt4> p) {
    const double tol=1e-10*pr.schaal;
    // Marspunten die een langer stuk niet nodig heeft vallen weg (de mars zet een punt per kleine
    // stap; elk vak van de rand kost later bij het meten en snijden). De verfijning hieronder bewaakt
    // daarna het midden van elk stuk.
    {
        std::vector<Punt4> q{p.front()};
        for (std::size_t i=0;i+1<p.size();) {
            std::size_t j=i+1;
            for (std::size_t k=i+2;k<p.size() && k<=i+64 && volgt(p,i,k,tol);++k) j=k;
            q.push_back(p[j]);
            i=j;
        }
        p=std::move(q);
    }
    for (std::size_t i=0;i+1<p.size();) {
        const P a=p[i].p,b=p[i+1].p;
        const double L=norm(b-a);
        const P m=(a+b)*.5+(p[i].t-p[i+1].t)*(arm(p[i].t,p[i+1].t,L)*3/8);
        Punt4 x=p[i];
        x.u=(p[i].u+p[i+1].u)/2; x.v=(p[i].v+p[i+1].v)/2; x.s=(p[i].s+p[i+1].s)/2; x.r=(p[i].r+p[i+1].r)/2;
        eis(pr.zelfde(x.u,x.v,x.s,x.r,m,(b-a)/L),"snijlijn: midden niet te projecteren");
        x.p=pr.a.o(x.u,x.v).p;
        if (norm(x.p-m)<=tol || L<1e-7*pr.schaal) { ++i; continue; }
        x.t=pr.raak(x.u,x.v,x.s,x.r);
        if (dot(x.t,b-a)<0) x.t=x.t*-1.;
        p.insert(p.begin()+i+1,x);
        eis(p.size()<200000,"snijlijn: verfijning loopt uit");
    }
    Lus stukken;
    for (std::size_t i=0;i+1<p.size();++i) {
        const P a=p[i].p,b=p[i+1].p;
        const double L=norm(b-a);
        const double al=arm(p[i].t,p[i+1].t,L);
        stukken.push_back(bezier({a,a+p[i].t*al,b-p[i+1].t*al,b}));
    }
    return keten(stukken);
}

// Snijlijn van een verschoven lap met een vlak vlak, exact. De lap is graad 1 in v met rij 1 = rij 0
// + D (gelijke gewichten): een extrusie, ook een cilinder of kegel zonder tophoek van de kern. Ligt
// rij 0 in een vlak evenwijdig aan het snijvlak, dan is de snijlijn de isolijn v = s: dezelfde
// knopen, de polen van rij 0 verschoven. Zo krijgt een letter of een boring in een vlakke wand haar
// eigen kromme als rand in plaats van honderden Hermite-stukken.
std::optional<double> isolijn(const Vl& lap,const Vl& f,double schaal) {
    if (lap.o.vlak || !f.o.vlak) return std::nullopt;
    const Lap& l=lap.o.l;
    if (l.gv!=1 || l.kv.size()!=4 || l.p.empty() || l.p[0].size()!=2) return std::nullopt;
    P n=kruis(f.o.x,f.o.y);
    n=n/norm(n);
    const P D=l.p[0][1]-l.p[0][0];
    const double nD=dot(n,D);
    if (!(std::abs(nD)>1e-6*norm(D))) return std::nullopt;
    const double h0=dot(n,l.p[0][0]-f.o.c);
    for (std::size_t i=0;i<l.p.size();++i) {
        if (norm(l.p[i][1]-l.p[i][0]-D)>1e-12*schaal || l.w[i][0]!=l.w[i][1]) return std::nullopt;
        if (std::abs(dot(n,l.p[i][0]-f.o.c)-h0)>1e-12*schaal) return std::nullopt;
    }
    const double s=-h0/nD;
    if (!(s>-1e-9 && s<1+1e-9)) return std::nullopt;
    return s;
}
// Het stuk van de isolijn v = s van u0 tot u1 (ook terug), met exacte eindpunten.
Kromme iso_stuk(const Lap& l,double s,double u0,double u1,P a,P b) {
    Kromme k{l.gu,l.ku,{},{}};
    for (std::size_t i=0;i<l.p.size();++i) { k.p.push_back(l.p[i][0]+(l.p[i][1]-l.p[i][0])*s); k.w.push_back(l.w[i][0]); }
    const bool terug=u0>u1;
    double lo=std::clamp(std::min(u0,u1),0.,1.),hi=std::clamp(std::max(u0,u1),0.,1.);
    if (hi<1-1e-12) { k=knip(k,hi).first; lo/=hi; }
    if (lo>1e-12) k=knip(k,lo).second;
    if (terug) k=keer(k);
    k.p.front()=a; k.p.back()=b;
    return k;
}

// Windingsgetal van een gesloten net.
double winding(const Net& net,P q) {
    q=q*1000.;  // het net staat in µm
    double s=0;
    for (auto& d:net.driehoeken) {
        P a{net.monsters[d[0]][0]-q.x,net.monsters[d[0]][1]-q.y,net.monsters[d[0]][2]-q.z};
        P b{net.monsters[d[1]][0]-q.x,net.monsters[d[1]][1]-q.y,net.monsters[d[1]][2]-q.z};
        P c{net.monsters[d[2]][0]-q.x,net.monsters[d[2]][1]-q.y,net.monsters[d[2]][2]-q.z};
        const double la=norm(a),lb=norm(b),lc=norm(c),det=dot(a,kruis(b,c));
        // Een punt in het vlak van de driehoek (en erbuiten) ziet geen ruimtehoek.
        if (std::abs(det)<=1e-13*la*lb*lc) continue;
        s+=2*wis::atan2(det,la*lb*lc+dot(a,b)*lc+dot(a,c)*lb+dot(b,c)*la);
    }
    return s/(2*tau);
}

struct Half {
    Id van,naar;
    Kromme k;
    std::vector<Q2> q;
    bool koorde=false;
    int s=-1,r=-1,j=-1; // deelribbe (schil, ribbe, deel) van een randhalfribbe
    int lijn=-1;        // snijlijn van een koorde
};
Q2 sonde(const std::vector<Q2>& q,bool achter) {
    double totaal=0;
    for (std::size_t i=1;i<q.size();++i) totaal+=wis::hypot(q[i][0]-q[i-1][0],q[i][1]-q[i-1][1]);
    const double grens=std::max(totaal*.02,1e-300);
    const Q2 o=achter?q.back():q.front();
    double l=0;
    for (std::size_t j=1;j<q.size();++j) {
        const Q2 a=achter?q[q.size()-j]:q[j-1],b=achter?q[q.size()-1-j]:q[j];
        l+=wis::hypot(b[0]-a[0],b[1]-a[1]);
        if (l>=grens || j+1==q.size()) return {b[0]-o[0],b[1]-o[1]};
    }
    return {0,0};
}
double oppervlakte(const std::vector<Q2>& q) {
    double s=0;
    for (std::size_t i=0;i<q.size();++i) {
        const Q2 a=q[i],b=q[(i+1)%q.size()];
        s+=a[0]*b[1]-a[1]*b[0];
    }
    return s/2;
}
}

Lichaam naai(const W& lichaam) {
    const W* lijst=lichaam.veld("lappen");
    eis(lijst && lijst->soort=='[' && !lijst->a.empty(),"lappen ontbreken");
    std::vector<Lap> laps;
    for (auto& w:lijst->a) laps.push_back(bezierlap(w));
    // Optioneel "verplaats": [dx, dy, dz]: het lichaam als geheel verschoven (een starre beweging).
    if (const W* d=lichaam.veld("verplaats")) {
        const P v=punt(*d);
        for (auto& l:laps) for (auto& rij:l.p) for (auto& q:rij) q=q+v;
    }
    return naai_lappen(laps);
}

Lichaam naai_lappen(const std::vector<Lap>& laps) {
    eis(!laps.empty(),"lappen ontbreken");
    const std::size_t n=laps.size();
    struct Zijde { std::size_t lap; Kromme k; };
    std::vector<Zijde> zijden;
    for (std::size_t i=0;i<n;++i) for (int s=0;s<4;++s) {
        auto k=rand(laps[i],s);
        if (!ontaard(k)) zijden.push_back({i,k});
    }
    std::vector<std::vector<std::pair<std::size_t,int>>> buren(n);
    for (std::size_t a=0;a<zijden.size();++a) for (std::size_t b=a+1;b<zijden.size();++b)
        if (zijden[a].lap!=zijden[b].lap) if (int c=vergelijk_rand(zijden[a].k,zijden[b].k)) {
            buren[zijden[a].lap].push_back({zijden[b].lap,c});
            buren[zijden[b].lap].push_back({zijden[a].lap,c});
        }
    // Twee gelijk gerichte lappen doorlopen hun gedeelde rand tegengesteld.
    std::vector<int> om(n,-1);
    om[0]=0;
    std::vector<std::size_t> rij{0};
    for (std::size_t q=0;q<rij.size();++q) for (auto [j,c]:buren[rij[q]]) {
        const int f=om[rij[q]]^int(c==1);
        if (om[j]<0) { om[j]=f; rij.push_back(j); }
        else eis(om[j]==f,"lappen niet gelijk te richten");
    }
    eis(rij.size()==n,"lappen vormen geen samenhangend lichaam");
    std::vector<char> o(om.begin(),om.end());
    auto g=schil(laps,o);
    if (gerichte_inhoud(g)<0) {
        for (auto& x:o) x=!x;
        g=schil(laps,o);
    }
    return g;
}

Lichaam booleaans(const Lichaam& A,const Lichaam& B,char soort) {
    eis(soort=='+' || soort=='-' || soort=='*',"onbekende booleaanse bewerking");
    const bool spoor=omgeving_gezet("WKERN_ROND_SPOOR"),tijd=omgeving_gezet("WKERN_KLOK");
    const auto t0=std::chrono::steady_clock::now();
    auto klok=[&](const char* wat) {
        if (spoor || tijd) std::fprintf(stderr,"boolean: %s na %.3f s\n",wat,
            std::chrono::duration<double>(std::chrono::steady_clock::now()-t0).count());
    };
    A.toets();
    // Het gereedschap mag uit losse schillen bestaan (een reeks boringen): alleen gepaarde ribben.
    {
        std::vector<int> heen(B.ribben.size()),terug(B.ribben.size());
        for (auto& v:B.velden) for (auto& l:v.lussen) for (int id:l) ++(id>0?heen:terug)[std::abs(id)-1];
        for (std::size_t i=0;i<B.ribben.size();++i)
            eis(heen[i]==1 && terug[i]==1,"gereedschap: ribbe zonder tegenribbe");
    }
    std::vector<Vl> vl=lees_vlakken(A,0);
    const std::size_t nA=vl.size();
    for (auto& f:lees_vlakken(B,1)) vl.push_back(std::move(f));
    const Lichaam* bron[2]={&A,&B};
    klok("vlakken gelezen");
    P lo{1e300,1e300,1e300},hi=lo*-1;
    for (auto& f:vl) {
        lo={std::min(lo.x,f.lo.x),std::min(lo.y,f.lo.y),std::min(lo.z,f.lo.z)};
        hi={std::max(hi.x,f.hi.x),std::max(hi.y,f.hi.y),std::max(hi.z,f.hi.z)};
    }
    const double schaal=std::max(1e-9,norm(hi-lo));
    Knopen knopen{{},1e-9*schaal};

    std::vector<char> weg(vl.size());
    std::vector<std::vector<std::pair<int,std::vector<int>>>> extra(vl.size()); // gaten uit de andere schil
    // Plaatselijk werken: per vlak van A alleen de vlakken van B waarvan de omhullende doos de zijne
    // raakt (een boom over de dozen van B), oplopend zoals de volle dubbele lus.
    std::vector<std::vector<std::size_t>> kandidaten(nA);
    {
        std::vector<doosboom::Doos> dozen;
        for (std::size_t j=nA;j<vl.size();++j) dozen.push_back(vl[j].doos());
        const doosboom::Boom boomB(std::move(dozen));
        for (std::size_t i=0;i<nA;++i)
            for (std::size_t j:boomB.alle(vl[i].doos(),1e-9*schaal)) kandidaten[i].push_back(nA+j);
    }
    // Samenvallende vlakke vlakken met tegengestelde normaal: het ene ligt in het andere. Met dezelfde
    // normaal bij de vereniging: partner (zie verder).
    std::vector<long> partner(vl.size(),-1);
    std::set<std::pair<std::size_t,std::size_t>> naast_elkaar;  // vlak en vlakke lap naast elkaar in één vlak
    for (std::size_t i=0;i<nA;++i) for (std::size_t j:kandidaten[i]) {
        auto& a=vl[i];
        auto& b=vl[j];
        if (!overlap(a,b,1e-9*schaal)) continue;
        // Een vlak vlak, of een lap van graad 1 x 1 met vier polen in één vlak (de zijde van een
        // extrusie langs een rechte): normaal naar buiten en een punt.
        auto plat=[&](const Vl& f,P& n,P& c) {
            if (f.o.vlak) { n=kruis(f.o.x,f.o.y); c=f.o.c; return true; }
            const Lap& l=f.o.l;
            if (l.gu!=1 || l.gv!=1 || l.p.size()!=2 || l.p[0].size()!=2) return false;
            const P w=kruis(l.p[1][0]-l.p[0][0],l.p[0][1]-l.p[0][0]);
            const double lw=norm(w);
            if (!(lw>1e-12*schaal*schaal)) return false;
            n=w/lw; c=l.p[0][0];
            if (std::abs(dot(n,l.p[1][1]-c))>1e-12*schaal) return false;
            if (f.om) n=n*-1.;
            return true;
        };
        // Twee lappen: geen vlak dat de gaten kan dragen.
        if (!a.o.vlak && !b.o.vlak) continue;
        P na,nb,ca,cb;
        if (!plat(a,na,ca) || !plat(b,nb,cb)) continue;
        if (std::abs(std::abs(dot(na,nb))-1)>1e-12 || std::abs(dot(nb,ca-cb))>1e-9*schaal) continue;
        auto in=[&](const Vl& x,const Vl& y) {
            for (auto& l:y.poly()) for (Q2 q:l) {
                const P p=y.o(q[0],q[1]).p;
                double u,v;
                projecteer(x.o,p,u,v);
                if (!in_veelhoek(x.poly(),{u,v},-1)) return false;
            }
            return true;
        };
        auto los=[&](const Vl& x,const Vl& y) {
            for (auto& l:y.poly()) for (Q2 q:l) {
                const P p=y.o(q[0],q[1]).p;
                double u,v;
                projecteer(x.o,p,u,v);
                if (in_veelhoek(x.poly(),{u,v},-1)) return false;
            }
            return true;
        };
        const bool b_in_a=in(a,b),a_in_b=!b_in_a && in(b,a);
        // Naast elkaar in hetzelfde vlak: geen wisselwerking.
        if (!b_in_a && !a_in_b && los(a,b) && los(b,a)) {
            if (!a.o.vlak || !b.o.vlak) naast_elkaar.insert({i,j});
            continue;
        }
        // Bij het verschil wordt b omgekeerd: het ene vlak ligt dan in het andere als hun normalen
        // gelijk zijn (de mond van een kamer in het vlak waar ze begint).
        const bool tegen=dot(na,nb)<0;
        if (soort=='+' && !tegen && a.o.vlak && b.o.vlak) {
            if (partner[i]>=0 || partner[j]>=0) throw NietOndersteund("vlak met meer dan één samenvallend vlak");
            partner[i]=long(j); partner[j]=long(i);
            continue;
        }
        eis(soort=='+' ? tegen : true,"samenvallende vlakke vlakken met dezelfde normaal");
        if (soort=='*' || (soort=='-' && tegen)) throw NietOndersteund("samenvallende vlakke vlakken bij verschil of doorsnede");
        auto omgekeerd=[&](std::vector<int> l) {
            if (tegen) return l;
            std::reverse(l.begin(),l.end());
            for (int& id:l) id=-id;
            return l;
        };
        // De lussen van het binnenste vlak worden gaten in het buitenste: dat moet een vlak vlak zijn.
        if (b_in_a && !a.o.vlak) throw NietOndersteund("samenvallend vlak in een vlakke lap");
        if (a_in_b && !b.o.vlak) throw NietOndersteund("samenvallend vlak in een vlakke lap");
        if (b_in_a) { weg[j]=1; for (auto& l:b.lussen) extra[i].push_back({1,omgekeerd(l)}); }
        else if (a_in_b) { weg[i]=1; for (auto& l:a.lussen) extra[j].push_back({0,omgekeerd(l)}); }
        else throw NietOndersteund("deels samenvallende vlakke vlakken");
    }

    // Randpunten: ribben van de ene schil op de vlakken van de andere.
    std::map<std::pair<int,int>,std::vector<double>> knip_op;
    // Snijpunten van een ribbe met een vlak: elke ribbe grenst aan twee vlakken, één keer rekenen.
    std::map<std::tuple<int,int,std::size_t>,std::vector<Treffer>> treffers;
    const double ruim=1e-6*schaal;  // marge voor de dozen van de stukken van een lap
    // Samenvallende vlakke vlakken met dezelfde normaal bij de vereniging (deels overlappend, of het
    // ene in het andere): het vlak van A blijft heel, dat van B wordt gesplitst langs de rand van dat
    // van A en verliest het deel dat erin ligt, zodat het gedeelde stuk één keer blijft. Beide randen
    // worden geknipt waar ze elkaar kruisen. Een vlak van de andere schil dat helemaal aan één kant
    // van het gedeelde vlak ligt, raakt het alleen (langs de rand): dat paar wordt niet gesneden.
    std::set<std::pair<std::size_t,std::size_t>> raakt_alleen;
    auto een_kant=[&](const Vl& x,P c,P n) {
        double lo=1e300,hi=-1e300;
        const Lichaam& g=*bron[x.s];
        const Veld& v=g.velden[x.i];
        auto neem=[&](P p) { const double d=dot(p-c,n); lo=std::min(lo,d); hi=std::max(hi,d); };
        // De rand (polen van de randkrommen) en de lap: bij een volledige lap haar polen, bij een
        // bijgesneden lap (groter dan het vlak) een rooster van punten binnen het vlak.
        for (auto& l:x.lussen) for (int id:l) {
            const auto& k=g.ribben[std::abs(id)-1].kromme;
            for (double w:k.w) if (!(w>0)) return false;
            for (P p:k.p) neem(p);
        }
        if (v.lap.gu && x.volledig) {
            for (auto& rij:v.lap.w) for (double w:rij) if (!(w>0)) return false;
            for (auto& rij:v.lap.p) for (P p:rij) neem(p);
        } else if (v.lap.gu) {
            constexpr int N=16;
            for (int a=0;a<=N;++a) for (int b=0;b<=N;++b)
                if (x.binnen(double(a)/N,double(b)/N,0)) neem(x.o(double(a)/N,double(b)/N).p);
        }
        return lo>=-1e-9*schaal || hi<=1e-9*schaal;
    };
    for (std::size_t i=0;i<nA;++i) if (partner[i]>=0) {
        const std::size_t j=std::size_t(partner[i]);
        const P n=kruis(vl[i].o.x,vl[i].o.y),c=vl[i].o.c;
        for (std::size_t x:kandidaten[i]) if (x!=j && een_kant(vl[x],c,n)) raakt_alleen.insert({i,x});
        for (std::size_t y=0;y<nA;++y)
            if (y!=i && overlap(vl[y],vl[j],1e-9*schaal) && een_kant(vl[y],c,n)) raakt_alleen.insert({y,j});
        if (spoor) {
            std::fprintf(stderr,"boolean: samenvallend vlak %zu met %zu, raakparen",i,j-nA);
            for (auto [x,y]:raakt_alleen) std::fprintf(stderr," (%zu,%zu)",x,y-nA);
            std::fprintf(stderr,"\n");
        }
        for (auto& la:vl[i].lussen) for (int ida:la) for (auto& lb:vl[j].lussen) for (int idb:lb) {
            const int ra=std::abs(ida)-1,rb=std::abs(idb)-1;
            for (auto [t1,t2]:kruisingen(A.ribben[ra].kromme,B.ribben[rb].kromme,n,1e-9*schaal)) {
                if (t1>1e-12 && t1<1-1e-12) knip_op[{0,ra}].push_back(t1);
                if (t2>1e-12 && t2<1-1e-12) knip_op[{1,rb}].push_back(t2);
            }
        }
    }
    // Ligt p in het vlakke vlak f (strikt: niet op de rand), of in of op het vlak.
    auto in_vlak=[&](const Vl& f,P p,bool strikt) {
        double u=0,v=0;
        projecteer(f.o,p,u,v);
        const Q2 q=f.q(u,v);
        const double tol=1e-7*f.maat;
        if (!strikt) return in_veelhoek(f.poly(),q,tol);
        for (auto& l:f.poly()) for (std::size_t k=0;k<l.size();++k) {
            const Q2 a=l[k],b=l[(k+1)%l.size()];
            const double ex=b[0]-a[0],ey=b[1]-a[1],L=ex*ex+ey*ey;
            const double t=L>0?std::clamp(((q[0]-a[0])*ex+(q[1]-a[1])*ey)/L,0.,1.):0.;
            if (wis::hypot(a[0]+t*ex-q[0],a[1]+t*ey-q[1])<=tol) return false;
        }
        return in_veelhoek(f.poly(),q,-1);
    };
    auto randpunten=[&](std::size_t fi,std::size_t fj,std::vector<Punt4>& uit) {
        const Vl& rib_vlak=vl[fi];
        const Vl& ander=vl[fj];
        const Lichaam& g=*bron[rib_vlak.s];
        std::vector<int> gezien;
        for (auto& l:rib_vlak.lussen) for (int id:l) {
            const int r=std::abs(id)-1;
            if (std::find(gezien.begin(),gezien.end(),r)!=gezien.end()) continue;
            gezien.push_back(r);
            // Een ribbe die de omhullende doos van het andere vlak niet raakt, snijdt het niet.
            {
                const auto& k=g.ribben[r].kromme;
                P lo{1e300,1e300,1e300},hi=lo*-1.;
                for (P q:k.p) {
                    lo={std::min(lo.x,q.x),std::min(lo.y,q.y),std::min(lo.z,q.z)};
                    hi={std::max(hi.x,q.x),std::max(hi.y,q.y),std::max(hi.z,q.z)};
                }
                const double m=1e-9*schaal;
                if (lo.x>ander.hi.x+m || hi.x<ander.lo.x-m || lo.y>ander.hi.y+m || hi.y<ander.lo.y-m ||
                    lo.z>ander.hi.z+m || hi.z<ander.lo.z-m) continue;
                // Ook niet als ze geen doos van een stuk van de lap raakt.
                if (!ander.o.vlak && !ander.boom().raakt(doosboom::Doos{lo,hi},ruim)) continue;
            }
            auto [it,nieuw]=treffers.try_emplace({rib_vlak.s,r,fj});
            if (nieuw) it->second=kromme_op_vlak(g.ribben[r].kromme,ander,schaal);
            for (auto& t:it->second) {
                Punt4 x{t.p,0,0,0,0,{}};
                double u=.5,v=.5;
                startpunt(rib_vlak.o,t.p,u,v);
                projecteer(rib_vlak.o,t.p,u,v);
                if (rib_vlak.s==0) { x.u=u; x.v=v; x.s=t.u; x.r=t.v; }
                else { x.u=t.u; x.v=t.v; x.s=u; x.r=v; }
                if (t.t>1e-12 && t.t<1-1e-12) knip_op[{rib_vlak.s,r}].push_back(t.t);
                uit.push_back(x);
            }
        }
    };
    std::vector<Lijn> lijnen;
    // Tijd per deel (alleen met WKERN_KLOK).
    double t_rand=0,t_knip=0,t_mar=0;
    auto nu=[]{ return std::chrono::steady_clock::now(); };
    auto sinds=[&](auto a){ return std::chrono::duration<double>(nu()-a).count(); };
    for (std::size_t i=0;i<nA;++i) for (std::size_t j:kandidaten[i]) {
        if (weg[i] || weg[j] || !overlap(vl[i],vl[j],1e-9*schaal)) continue;
        if (!extra[i].empty() || !extra[j].empty()) continue;
        if (naast_elkaar.count({i,j})) continue;
        if (!raakt_alleen.empty() && raakt_alleen.count({i,j})) continue;
        if (vl[i].o.vlak && vl[j].o.vlak) {
            const P na=kruis(vl[i].o.x,vl[i].o.y),nb=kruis(vl[j].o.x,vl[j].o.y);
            if (norm(kruis(na,nb))<1e-12) continue;
        }
        // Geen stuk van de ene drager raakt een stuk van de andere: geen snijpunten.
        else if (!vl[i].boom().raakt(vl[j].boom(),ruim)) continue;
        std::vector<Punt4> pt;
        auto ta=nu();
        randpunten(i,j,pt);
        randpunten(j,i,pt);
        t_rand+=sinds(ta);
        std::vector<Punt4> uniek;
        for (auto& x:pt) {
            bool dubbel=false;
            for (auto& y:uniek) dubbel=dubbel || norm(x.p-y.p)<=1e-9*schaal;
            if (!dubbel) uniek.push_back(x);
        }
        if (omgeving_gezet("WKERN_ROND_SPOOR"))
            std::fprintf(stderr,"boolean: paar %zu %zu randpunten %zu\n",i,j-nA,uniek.size());
        if (uniek.empty()) continue;
        // Een randpunt op een ribbe van een van beide vlakken knipt die ribbe (ook waar
        // twee randen elkaar kruisen).
        ta=nu();
        for (std::size_t f:{i,j}) for (auto& l:vl[f].lussen) for (int id:l) {
            const int r=std::abs(id)-1;
            const auto& k=bron[vl[f].s]->ribben[r].kromme;
            // Een punt buiten de doos van de polen ligt niet op de ribbe (positieve gewichten).
            doosboom::Doos d;
            bool positief=true;
            for (P q:k.p) d.neem(q);
            for (double w:k.w) positief=positief && w>0;
            for (auto& x:uniek) if (!positief || doosboom::bij(d,x.p,1e-9*schaal)) if (auto t=op_kromme(k,x.p,1e-9*schaal))
                if (*t>1e-12 && *t<1-1e-12) knip_op[{vl[f].s,r}].push_back(*t);
        }
        t_knip+=sinds(ta);
        ta=nu();
        const Paar pr{vl[i],vl[j],schaal};
        const double stap=.004*std::min(norm(vl[i].hi-vl[i].lo),norm(vl[j].hi-vl[j].lo));
        std::vector<bool> bezet(uniek.size());
        for (std::size_t k=0;k<uniek.size();++k) if (!bezet[k]) {
            bezet[k]=true;
            auto l=marcheer(pr,uniek[k],uniek,bezet,k,stap);
            if (!l) continue;
            l->fa=i; l->fb=j;
            // Een extrusie tegen een vlak evenwijdig aan haar rand: de isolijn, anders gepast.
            std::optional<double> iso;
            const bool lap_a=!vl[i].o.vlak;
            if (vl[i].o.vlak!=vl[j].o.vlak) iso=lap_a?isolijn(vl[i],vl[j],schaal):isolijn(vl[j],vl[i],schaal);
            if (iso) {
                const Punt4 &a=l->p.front(),&b=l->p.back();
                l->k=iso_stuk((lap_a?vl[i]:vl[j]).o.l,*iso,lap_a?a.u:a.s,lap_a?b.u:b.s,a.p,b.p);
            } else l->k=pas(pr,l->p);
            l->va=knopen.id(l->p.front().p);
            l->vb=knopen.id(l->p.back().p);
            lijnen.push_back(std::move(*l));
        }
        t_mar+=sinds(ta);
    }
    if (tijd) std::fprintf(stderr,"boolean: randpunten %.3f s, knippen %.3f s, marcheren %.3f s, %zu snijlijnen\n",
                           t_rand,t_knip,t_mar,lijnen.size());

    klok("snijlijnen");
    // Deelribben: elke ribbe één keer geknipt, gedeeld door beide aangrenzende vlakken.
    struct Deel { Kromme k; Id a,b; };
    std::map<std::pair<int,int>,std::vector<Deel>> delen;
    auto deel=[&](int s,int r)->const std::vector<Deel>& {
        auto it=delen.find({s,r});
        if (it!=delen.end()) return it->second;
        auto& e=bron[s]->ribben[r];
        auto t=knip_op[{s,r}];
        std::stable_sort(t.begin(),t.end());
        std::vector<double> u;
        for (double x:t) if (u.empty() || x-u.back()>1e-9) u.push_back(x);
        std::vector<Deel> rij;
        Kromme rest=e.kromme;
        double vorig=0;
        Id begin=knopen.id(bron[s]->punten[e.a]);
        for (double x:u) {
            auto [a,b]=knip(rest,(x-vorig)/(1-vorig));
            const Id m=knopen.id(a.p.back());
            rij.push_back({a,begin,m});
            begin=m; rest=b; vorig=x;
        }
        rij.push_back({rest,begin,knopen.id(bron[s]->punten[e.b])});
        return delen[{s,r}]=std::move(rij);
    };

    // De andere schil als net, alleen als een gebied niet anders te klasseren is.
    Net net[2];
    bool netten[2]={false,false};
    auto buiten=[&](int s,P p){
        if (!netten[1-s]) { net[1-s]=trianguleer(*bron[1-s]); netten[1-s]=true; klok("net"); }
        return std::abs(winding(net[1-s],p))<.5;
    };
    // Welke delen blijven: vereniging de buitenste van beide, doorsnede de binnenste, verschil de
    // buitenste van A en de binnenste van B (omgekeerd gericht).
    auto houd=[&](int s,bool b){ return soort=='+'?b:soort=='*'?!b:(s==0?b:!b); };

    // Eerst alle gebieden met hun ligging: naast een snijlijn uit de normaal van het andere vlak
    // daar, anders van een buurgebied over een gedeelde deelribbe, als laatste met het windingsgetal.
    struct Gebied {
        std::size_t fi;
        Lus buiten;
        std::vector<Lus> gaten;
        bool volledig=false;
        int ligging=-1;                         // 0 buiten de andere schil, 1 binnen
        std::vector<std::array<int,3>> sleutels; // deelribben langs de rand
        std::function<std::optional<P>()> monster;
    };
    std::vector<Gebied> gebieden_alle;
    for (std::size_t fi=0;fi<vl.size();++fi) {
        if (weg[fi]) continue;
        const Vl& f=vl[fi];
        // Randhalfribben in de zin van de lus.
        auto h=std::make_shared<std::vector<Half>>();
        std::vector<std::vector<std::size_t>> lusdelen;
        bool gewijzigd=false;
        auto lus=[&](int s,const std::vector<int>& l) {
            auto& rij=lusdelen.emplace_back();
            for (int id:l) {
                auto& d=deel(s,std::abs(id)-1);
                gewijzigd=gewijzigd || d.size()>1;
                for (std::size_t j=0;j<d.size();++j) {
                    const std::size_t jj=id>0?j:d.size()-1-j;
                    auto& x=d[jj];
                    Half e{id>0?x.a:x.b,id>0?x.b:x.a,id>0?x.k:keer(x.k),{},false,s,std::abs(id)-1,int(jj)};
                    rij.push_back(h->size());
                    h->push_back(std::move(e));
                }
            }
        };
        for (auto& l:f.lussen) lus(f.s,l);
        for (auto& [s,l]:extra[fi]) lus(s,l);
        auto parameters=[h,&f]{
            for (auto& e:*h) if (e.q.empty()) e.q=volg(f,e.k,std::max(24,8*vakken(e.k)),false);
        };
        bool koorden=false;
        for (std::size_t li=0;li<lijnen.size();++li) {
            auto& l=lijnen[li];
            if (l.fa!=fi && l.fb!=fi) continue;
            const bool a=l.fa==fi;
            std::vector<Q2> q;
            for (auto& x:l.p) q.push_back(a?f.q(x.u,x.v):f.q(x.s,x.r));
            auto terug=q;
            std::reverse(terug.begin(),terug.end());
            koorden=true;
            h->push_back({l.va,l.vb,l.k,q,true,-1,-1,-1,int(li)});
            h->push_back({l.vb,l.va,keer(l.k),terug,true,-1,-1,-1,int(li)});
        }
        // Vlak van B met een samenvallend vlak van A: de stukken van diens rand binnen dit vlak.
        if (f.s==1 && partner[fi]>=0) {
            const Vl& ander=vl[std::size_t(partner[fi])];
            for (auto& l:ander.lussen) for (int id:l) for (auto& d:deel(0,std::abs(id)-1)) {
                if (!in_vlak(f,d.k(.5),true)) continue;
                auto q=volg(f,d.k,std::max(24,8*vakken(d.k)),false);
                auto terug=q;
                std::reverse(terug.begin(),terug.end());
                koorden=true;
                h->push_back({d.a,d.b,d.k,q,true,-1,-1,-1,-2});
                h->push_back({d.b,d.a,keer(d.k),terug,true,-1,-1,-1,-2});
            }
        }
        // Monster links van een halfribbe, binnen het gebied (vorm: buitenrand en gaten).
        auto monster=[h,&f](std::size_t x,const std::vector<std::vector<Q2>>* gebied,double d0)->std::optional<P> {
            const auto& q=(*h)[x].q;
            const std::size_t m=q.size()/2;
            const Q2 a=q[m>0?m-1:0],b=q[std::min(m+1,q.size()-1)];
            const double dx=b[0]-a[0],dy=b[1]-a[1],l=wis::hypot(dx,dy);
            if (!(l>0)) return std::nullopt;
            for (double d=d0;d>d0*5e-4;d/=2) {
                const double dd=d*(f.o.vlak?f.maat:1);
                const Q2 x={q[m][0]-dy/l*dd,q[m][1]+dx/l*dd};
                const Q2 uv=f.uv(x);
                if (!f.binnen(uv[0],uv[1],0)) continue;
                if (gebied && !in_veelhoek(*gebied,x,0)) continue;
                return f.o(uv[0],uv[1]).p;
            }
            return std::nullopt;
        };
        // Ligging naast een koorde: dicht bij de snijlijn, aan de kant van het gebied, tegen de
        // uitwendige normaal van het andere vlak.
        auto naast=[&,h](std::size_t x,const std::vector<std::vector<Q2>>& vorm)->int {
            auto p=monster(x,&vorm,1e-4);
            if (!p) return -1;
            const Lijn& l=lijnen[(*h)[x].lijn];
            const bool a=l.fa==fi;
            const Vl& g2=vl[a?l.fb:l.fa];
            const Punt4& m=l.p[l.p.size()/2];
            double u=a?m.s:m.u,v=a?m.r:m.v;
            projecteer(g2.o,*p,u,v);
            const Jet J=g2.o(u,v);
            const P n=kruis(J.du,J.dv)*(g2.om?-1.:1.);
            const double z=dot(*p-J.p,n);
            if (!(std::abs(z)>1e-14*schaal*norm(n))) return -1;
            return z<0?1:0;
        };
        if (!koorden) {
            Gebied gb;
            gb.fi=fi;
            const Veld& v=bron[f.s]->velden[f.i];
            gb.volledig=!gewijzigd && extra[fi].empty() && v.lap.gu && v.volledig;
            std::vector<Lus> lussen;
            for (auto& rij:lusdelen) {
                auto& l=lussen.emplace_back();
                for (auto j:rij) {
                    l.push_back((*h)[j].k);
                    // Een gat uit de andere schil (samenvallend vlak) ligt op die schil: geen buur.
                    if ((*h)[j].s==f.s) gb.sleutels.push_back({(*h)[j].s,(*h)[j].r,(*h)[j].j});
                }
            }
            gb.buiten=lussen.front();
            gb.gaten.assign(lussen.begin()+1,lussen.end());
            gb.monster=[h,parameters,monster]()->std::optional<P> {
                parameters();
                std::optional<P> p;
                for (std::size_t j=0;j<h->size() && !p;++j) p=monster(j,nullptr,.02);
                return p;
            };
            gebieden_alle.push_back(std::move(gb));
            continue;
        }
        parameters();
        // Gebieden: volg steeds de eerstvolgende halfribbe met de klok mee. Een cyclus met
        // positieve oppervlakte is een gebied, een negatieve een gat (een oorspronkelijk gat of
        // een gesloten snijlijn binnen het vlak) van het kleinste gebied dat haar bevat.
        std::multimap<Id,std::size_t> uit;
        for (std::size_t j=0;j<h->size();++j) uit.emplace((*h)[j].van,j);
        auto volgende=[&](std::size_t j) {
            const Q2 d=sonde((*h)[j].q,true);
            const double ain=wis::atan2(d[1],d[0]);
            std::size_t beste=h->size();
            double kleinste=1e300;
            auto [a,b]=uit.equal_range((*h)[j].naar);
            for (auto it=a;it!=b;++it) {
                const Q2 e=sonde((*h)[it->second].q,false);
                double cw=ain-wis::atan2(e[1],e[0]);
                while (cw<=1e-12) cw+=tau;
                while (cw>tau+1e-12) cw-=tau;
                if (cw<kleinste) { kleinste=cw; beste=it->second; }
            }
            eis(beste<h->size(),"open gebied bij splitsen van vlak");
            return beste;
        };
        struct Cyclus { std::vector<std::size_t> h; std::vector<Q2> poly; double opp; };
        std::vector<Cyclus> gebieden,gaten;
        std::vector<bool> gebruikt(h->size());
        for (std::size_t j=0;j<h->size();++j) if (!gebruikt[j]) {
            Cyclus c;
            std::size_t k=j;
            do {
                eis(!gebruikt[k] && c.h.size()<=h->size(),"ongeldige gebiedsgrens");
                gebruikt[k]=true;
                c.h.push_back(k);
                k=volgende(k);
            } while (k!=j);
            for (auto x:c.h) c.poly.insert(c.poly.end(),(*h)[x].q.begin(),(*h)[x].q.end()-1);
            c.opp=oppervlakte(c.poly);
            (c.opp>0?gebieden:gaten).push_back(std::move(c));
        }
        std::vector<std::vector<std::size_t>> van(gebieden.size());
        for (std::size_t j=0;j<gaten.size();++j) {
            // Proefpunt links van de gatrand (buiten het gat, in het omsluitende gebied).
            const auto& q=(*h)[gaten[j].h.front()].q;
            const std::size_t m=q.size()/2;
            const Q2 a=q[m>0?m-1:0],b=q[std::min(m+1,q.size()-1)];
            double lo0=1e300,hi0=-1e300,lo1=1e300,hi1=-1e300;
            for (Q2 x:gaten[j].poly) { lo0=std::min(lo0,x[0]); hi0=std::max(hi0,x[0]); lo1=std::min(lo1,x[1]); hi1=std::max(hi1,x[1]); }
            const double l=wis::hypot(b[0]-a[0],b[1]-a[1]),e=1e-4*std::max(hi0-lo0,hi1-lo1);
            const Q2 proef=l>0?Q2{q[m][0]-(b[1]-a[1])/l*e,q[m][1]+(b[0]-a[0])/l*e}:q[m];
            std::size_t beste=gebieden.size();
            for (std::size_t i=0;i<gebieden.size();++i)
                if (in_veelhoek({gebieden[i].poly},proef,0) &&
                    (beste==gebieden.size() || gebieden[i].opp<gebieden[beste].opp)) beste=i;
            eis(beste<gebieden.size(),"gebied zonder buitenrand");
            van[beste].push_back(j);
        }
        for (std::size_t i=0;i<gebieden.size();++i) {
            auto& c=gebieden[i];
            auto vorm=std::make_shared<std::vector<std::vector<Q2>>>();
            vorm->push_back(c.poly);
            for (auto j:van[i]) vorm->push_back(gaten[j].poly);
            Gebied gb;
            gb.fi=fi;
            std::vector<std::size_t> alle=c.h;
            for (auto j:van[i]) alle.insert(alle.end(),gaten[j].h.begin(),gaten[j].h.end());
            for (auto x:alle) {
                if ((*h)[x].koorde) { if (gb.ligging<0 && (*h)[x].lijn>=0) gb.ligging=naast(x,*vorm); }
                else if ((*h)[x].s==f.s) gb.sleutels.push_back({(*h)[x].s,(*h)[x].r,(*h)[x].j});
            }
            for (auto x:c.h) gb.buiten.push_back((*h)[x].k);
            for (auto j:van[i]) {
                auto& gat=gb.gaten.emplace_back();
                for (auto x:gaten[j].h) gat.push_back((*h)[x].k);
            }
            gb.monster=[h,vorm,alle,monster]()->std::optional<P> {
                std::optional<P> p;
                for (auto x:alle) if ((*h)[x].koorde && !p) p=monster(x,vorm.get(),.02);
                for (auto x:alle) if (!p) p=monster(x,vorm.get(),.02);
                return p;
            };
            gebieden_alle.push_back(std::move(gb));
        }
    }
    // Gebieden van samenvallende vlakken: een deelribbe in het andere vlak ligt op de andere schil
    // (geen buur erover). Wat van B in het vlak van A ligt, valt weg; het vlak van A blijft waar het
    // het andere vlak bedekt; de rest volgt het windingsgetal.
    for (auto& gb:gebieden_alle) if (partner[gb.fi]>=0) {
        const Vl& f=vl[gb.fi];
        const Vl& ander=vl[std::size_t(partner[gb.fi])];
        std::vector<std::array<int,3>> blijft;
        for (auto& k:gb.sleutels) if (!in_vlak(ander,delen.at({k[0],k[1]})[std::size_t(k[2])].k(.5),false)) blijft.push_back(k);
        gb.sleutels=std::move(blijft);
        auto p=gb.monster();
        eis(bool(p),"geen monsterpunt in gebied");
        if (f.s==1 && in_vlak(ander,*p,true)) gb.ligging=1;
        else if (gb.ligging<0) gb.ligging=(f.s==0 && in_vlak(ander,*p,false)) || buiten(f.s,*p)?0:1;
    }
    // Onbesliste gebieden: een buur over een gedeelde deelribbe (die niet op de andere schil ligt)
    // ligt aan dezelfde kant.
    {
        std::map<std::array<int,3>,std::vector<std::size_t>> bij;
        for (std::size_t i=0;i<gebieden_alle.size();++i)
            for (auto& k:gebieden_alle[i].sleutels) bij[k].push_back(i);
        std::vector<std::size_t> rij;
        for (std::size_t i=0;i<gebieden_alle.size();++i) if (gebieden_alle[i].ligging>=0) rij.push_back(i);
        for (std::size_t q=0;;++q) {
            if (q==rij.size()) {
                // Een samenhangend deel zonder snijlijn: één gebied met het windingsgetal.
                std::size_t i=0;
                while (i<gebieden_alle.size() && gebieden_alle[i].ligging>=0) ++i;
                if (i==gebieden_alle.size()) break;
                auto& gb=gebieden_alle[i];
                auto p=gb.monster();
                eis(bool(p),"geen monsterpunt in gebied");
                gb.ligging=buiten(vl[gb.fi].s,*p)?0:1;
                rij.push_back(i);
            }
            const auto& gb=gebieden_alle[rij[q]];
            for (auto& k:gb.sleutels) for (auto j:bij[k]) if (gebieden_alle[j].ligging<0) {
                gebieden_alle[j].ligging=gb.ligging;
                rij.push_back(j);
            }
        }
    }
    klok("gebieden geklasseerd");

    Lichaam g;
    // Gehouden gebieden van samenvallende vlakken: per vlak van A samen in één vlak (verderop).
    std::map<std::size_t,std::vector<const Gebied*>> samen_vlak;
    for (auto& gb:gebieden_alle) {
        const Vl& f=vl[gb.fi];
        if (!houd(f.s,gb.ligging==0)) continue;
        if (partner[gb.fi]>=0) { samen_vlak[f.s==0?gb.fi:std::size_t(partner[gb.fi])].push_back(&gb); continue; }
        const Veld& v=bron[f.s]->velden[f.i];
        const bool omkeren=soort=='-' && f.s==1;
        if (gb.volledig) g.voeg(v.lap,v.om!=omkeren);
        else {
            Lus buitenlus=gb.buiten;
            std::vector<Lus> gaten=gb.gaten;
            if (omkeren) { buitenlus=keer(buitenlus); for (auto& l:gaten) l=keer(l); }
            if (f.o.vlak) g.vlak(buitenlus,gaten);
            else g.trim(f.o.l,buitenlus,gaten,f.om!=omkeren);
        }
        if (v.analytisch) {
            if (!omkeren) g.velden.back().analytisch=v.analytisch;
            else {
                auto a=std::make_shared<Analytisch>(*v.analytisch);
                a->zin=!a->zin;
                g.velden.back().analytisch=a;
            }
        }
    }
    // Samenvallende vlakken: de randen van alle gehouden gebieden in het vlak, zonder de ribben die
    // twee ervan delen (tegengesteld doorlopen), opnieuw tot lussen gekoppeld; een lus tegen de klok
    // in (gezien van buiten) is een buitenrand, een andere een gat in de buitenrand die haar bevat.
    for (auto& [fa,rij]:samen_vlak) {
        const Vl& f=vl[fa];
        const double tol=1e-9*schaal;
        std::vector<Kromme> randen;
        for (const Gebied* gb:rij) {
            for (auto& k:gb->buiten) randen.push_back(k);
            for (auto& l:gb->gaten) for (auto& k:l) randen.push_back(k);
        }
        std::vector<char> weg(randen.size(),0);
        for (std::size_t x=0;x<randen.size();++x) for (std::size_t y=x+1;y<randen.size() && !weg[x];++y) {
            if (weg[y]) continue;
            const Kromme &a=randen[x],&b=randen[y];
            if (norm(a(0)-b(1))<=tol && norm(a(1)-b(0))<=tol && norm(a(.5)-b(.5))<=tol) weg[x]=weg[y]=1;
        }
        auto twee=[&](P q) { return Q2{dot(q-f.o.c,f.o.x),dot(q-f.o.c,f.o.y)}; };
        std::vector<char> klaar(randen.size(),0);
        struct Ring { Lus lus; std::vector<Q2> poly; double opp; };
        std::vector<Ring> ringen;
        for (std::size_t s0=0;s0<randen.size();++s0) if (!weg[s0] && !klaar[s0]) {
            Ring r;
            std::size_t k=s0;
            while (true) {
                klaar[k]=1;
                r.lus.push_back(randen[k]);
                for (int t=0;t<16;++t) r.poly.push_back(twee(randen[k](t/16.)));
                if (norm(randen[k](1)-randen[s0](0))<=tol) break;
                std::size_t volgende=randen.size();
                for (std::size_t j=0;j<randen.size();++j)
                    if (!weg[j] && !klaar[j] && norm(randen[j](0)-randen[k](1))<=tol) { volgende=j; break; }
                eis(volgende<randen.size(),"samenvallende vlakken: open rand na samenvoegen");
                k=volgende;
            }
            r.opp=oppervlakte(r.poly);
            ringen.push_back(std::move(r));
        }
        for (auto& r:ringen) if (r.opp>0) {
            std::vector<Lus> gaten;
            for (auto& h:ringen) if (h.opp<0 && in_veelhoek({r.poly},h.poly.front(),0)) {
                // Het kleinste omsluitende buitenrand krijgt het gat.
                bool kleinste=true;
                for (auto& r2:ringen) if (&r2!=&r && r2.opp>0 && r2.opp<r.opp && in_veelhoek({r2.poly},h.poly.front(),0)) kleinste=false;
                if (kleinste) gaten.push_back(h.lus);
            }
            g.vlak(r.lus,gaten);
            const Veld& v=bron[0]->velden[f.i];
            if (v.analytisch) g.velden.back().analytisch=v.analytisch;
        }
    }
    klok("vlakken opgebouwd");
    if (omgeving_gezet("WKERN_ROND_SPOOR")) {
        // Ribben die maar in één zin gebruikt worden (spoor bij een open uitkomst).
        std::vector<int> heen(g.ribben.size()),terug(g.ribben.size());
        for (auto& v:g.velden) for (auto& l:v.lussen) for (int id:l) ++(id>0?heen:terug)[std::abs(id)-1];
        bool open=false;
        for (std::size_t i=0;i<g.ribben.size();++i) if (heen[i]!=1 || terug[i]!=1) {
            open=true;
            const P a=g.ribben[i].kromme(0),b=g.ribben[i].kromme(1),m=g.ribben[i].kromme(.5);
            std::fprintf(stderr,"boolean: ribbe %zu heen %d terug %d (%.6g,%.6g,%.6g) (%.6g,%.6g,%.6g) (%.6g,%.6g,%.6g)\n",
                         i,heen[i],terug[i],a.x,a.y,a.z,m.x,m.y,m.z,b.x,b.y,b.z);
        }
        for (std::size_t j=0;open && j<g.velden.size();++j) {
            auto& v=g.velden[j];
            std::fprintf(stderr,"boolean: vlak %zu %s lussen %zu:",j,v.lap.gu?"lap":"vlak",v.lussen.size());
            for (auto& l:v.lussen) { for (int id:l) std::fprintf(stderr," %d",id); std::fprintf(stderr," |"); }
            std::fprintf(stderr,"\n");
        }
    }
    g.toets();
    return g;
}

Lichaam verenig(const Lichaam& A,const Lichaam& B) { return booleaans(A,B,'+'); }

Lichaam samen(const std::vector<Lichaam>& delen) {
    Lichaam g;
    for (auto& d:delen) {
        const Id p0=Id(g.punten.size()),r0=Id(g.ribben.size());
        g.punten.insert(g.punten.end(),d.punten.begin(),d.punten.end());
        for (auto e:d.ribben) { e.a+=p0; e.b+=p0; g.ribben.push_back(std::move(e)); }
        for (auto v:d.velden) {
            for (auto& l:v.lussen) for (int& id:l) id=id>0?id+int(r0):id-int(r0);
            for (int& id:v.zijde) if (id) id=id>0?id+int(r0):id-int(r0);
            g.velden.push_back(std::move(v));
        }
        g.afwijking=std::max(g.afwijking,d.afwijking);
    }
    return g;
}

Lichaam bouw(const W& ops) {
    eis(ops.soort=='[' && !ops.a.empty(),"lege lappenbewerking");
    auto& eerste=ops.a[0].a;
    eis(eerste.size()==2 && eerste[0].s=="lappen","eerste bewerking moet lappen zijn");
    Lichaam g=naai(eerste[1]);
    for (std::size_t i=1;i<ops.a.size();++i) {
        auto& op=ops.a[i].a;
        eis(op.size()==2 && op[0].s=="plus" && op[1].soort=='[' && op[1].a.size()==2 && op[1].a[0].s=="lappen",
            "alleen plus met een lappenlichaam ondersteund");
        g=verenig(g,naai(op[1].a[1]));
    }
    return g;
}
}
