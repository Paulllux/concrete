#include "rolbal.h"
#include "lappen.h"
#include "parameters.h"
#include <algorithm>
#include <cmath>
#include <functional>
#include <string>
#include <vector>
#include "wis.h"

// Een gebied van een vlak verdikken langs zijn normaal: een reliëf of nok op een vrij vlak (route rond).
//
//   ["verdik", {"gebieden": [{"vlak": punt, "o": punt, "as": richting, "straal": r}, ...], "afstand": d}]
//
// Per gebied kiest "vlak" het vlak van het lichaam (het vlak het dichtst bij dat punt; een B-splinevlak).
// Het gebied is het stuk van dat vlak binnen de cilinder r om de as door o: de cirkel r om o loodrecht op
// de as, langs de as op het vlak geprojecteerd (de snede van vlak en cilinder). Het gereedschap is het
// lichaam tussen de offsets van dat stuk vlak over -d/2 en d langs de uitwendige normaal:
//   - bovenvlak: de offset over d, een B-spline in de parameters van het vlak, gepast met C0-naden op de
//     knooplijnen van het vlak (daar is de offset maar eindig glad) tot de gemeten fout binnen de grens
//     valt; de grenskromme in de parameters is dezelfde als op het vlak zelf;
//   - zijwand: het regelvlak langs de normaal over de grenskromme (zijn lijnen staan loodrecht op het vlak);
//   - onderkant: de offset over -d/2, binnen het lichaam.
// De route verenigt het met het lichaam; de zijwand snijdt het vlak in de grenskromme. Met d < 0 wordt
// het gebied verdiept: het gereedschap ligt tussen d en |d|/2 en gaat eraf.
namespace wkern::rolbal {
namespace {
using vrij11::Jet;
constexpr double pi=3.14159265358979323846;
P eenheid(P a) { double l=norm(a); eis(l>0,"verdik: nulrichting"); return a/l; }
double det3(P a,P b,P c) { return dot(a,kruis(b,c)); }
double getal(const parameters::W& w) {
    eis(w.soort=='#',"verdik: getal verwacht");
    return std::stod(w.s);
}
P punt(const parameters::W& w) {
    eis(w.soort=='[' && w.a.size()==3,"verdik: punt met drie getallen verwacht");
    return {getal(w.a[0]),getal(w.a[1]),getal(w.a[2])};
}

// Het vlak van de romp het dichtst bij q: afstand tot de drager plus afstand tot de omhullende doos.
int kies_vlak(const Romp& r,P q) {
    int beste=-1;
    double bd=1e300;
    for (std::size_t f=0;f<r.vlakken.size();++f) {
        const auto& v=r.vlakken[f];
        double d;
        try { P n; d=norm(v.d.voet(q,n,q)-q); } catch (const std::exception&) { continue; }
        P lo{1e300,1e300,1e300},hi{-1e300,-1e300,-1e300};
        for (auto& l:v.lussen) for (int id:l) {
            const auto& e=r.randen[std::size_t(std::abs(id)-1)];
            for (int i=0;i<=8;++i) {
                P x=e.k(i/8.);
                lo={std::min(lo.x,x.x),std::min(lo.y,x.y),std::min(lo.z,x.z)};
                hi={std::max(hi.x,x.x),std::max(hi.y,x.y),std::max(hi.z,x.z)};
            }
        }
        P buiten{std::max({0.,lo.x-q.x,q.x-hi.x}),std::max({0.,lo.y-q.y,q.y-hi.y}),std::max({0.,lo.z-q.z,q.z-hi.z})};
        d+=norm(buiten);
        if (d<bd) { bd=d; beste=int(f); }
    }
    return beste;
}

struct Gebied {
    const Lap* L=nullptr;
    double teken=1;       // uitwendige normaal = teken * natuurlijke normaal van de lap
    P o,a,e1,e2;          // cirkel om o in het vlak (e1, e2), e1 x e2 = a langs de uitwendige normaal
    double r=0;
    double uc=0,vc=0,hc=0; // projectie van o langs a op de lap
    double u0=0,u1=1,v0=0,v1=1; // gebied van de lap
    double grens=0;       // toegestane rest van de projectie
};

// Newton voor L(u, v) = q + h a (punt van de lap langs a gezien).
bool projecteer(const Gebied& g,P q,double& u,double& v,double& h) {
    for (int i=0;i<80;++i) {
        Jet j=(*g.L)(u,v);
        P f=q+g.a*h-j.p;
        if (norm(f)<=g.grens) return true;
        P c=g.a*-1.;
        double D=det3(j.du,j.dv,c);
        if (!(std::abs(D)>0)) return false;
        u=std::clamp(u+det3(f,j.dv,c)/D,g.u0,g.u1);
        v=std::clamp(v+det3(j.du,f,c)/D,g.v0,g.v1);
        h+=det3(j.du,j.dv,f)/D;
    }
    Jet j=(*g.L)(u,v);
    return norm(g.a*h+q-j.p)<=g.grens*100;
}

// Parameters op de lap van het punt t (in [0, 1]) van de grenskromme; vanuit de projectie van o in vier
// stappen naar buiten (zonder geheugen: hetzelfde t geeft altijd hetzelfde punt).
std::pair<double,double> rand_uv(const Gebied& g,double t) {
    const double th=t>=1?0:2*pi*t;
    P e=g.e1*wis::cos(th)+g.e2*wis::sin(th);
    double u=g.uc,v=g.vc,h=g.hc;
    for (int k=1;k<=4;++k)
        eis(projecteer(g,g.o+e*(g.r*k/4),u,v,h),"verdik: de grenskromme valt buiten het gekozen vlak");
    return {u,v};
}
P normaal(const Gebied& g,const Jet& j) { return eenheid(kruis(j.du,j.dv))*g.teken; }

// Binnenknopen van een knopenrij strikt tussen a en b.
std::vector<double> binnenknopen(const Rij& k,double a,double b) {
    std::vector<double> uit;
    for (double x:k) if (x>a && x<b && (uit.empty() || x>uit.back())) uit.push_back(x);
    return uit;
}

// Tensorproduct-interpolatie van graad p op [0, 1]^2, n vakken per stuk tussen de breuken (C0-naden),
// in beide richtingen; n verdubbeld tot de gemeten fout (op 3 x 3 punten per cel) binnen tol valt.
Lap pas_lap(const std::function<P(double,double)>& F,const std::vector<double>& bu,const std::vector<double>& bv,
            int p,double tol,double& fout) {
    auto afstand3=[](const std::vector<double>& x,const std::vector<double>& y) {
        return wis::hypot(wis::hypot(x[0]-y[0],x[1]-y[1]),x[2]-y[2]);
    };
    // Stuksgewijze interpolatie met vaste n: zoals pas_stukken, maar overal dezelfde knopen.
    auto stukken=[&](const std::function<std::vector<double>(double)>& f,const std::vector<double>& br,int n,
                     const std::function<double(const std::vector<double>&,const std::vector<double>&)>& afst) {
        Pasvorm uit;
        for (std::size_t i=0;i+1<br.size();++i) {
            const double a=br[i],b=br[i+1];
            auto d=pas_graad([&](double s) { return f(s<=0?a:s>=1?b:a+(b-a)*s); },afst,0.,p,n,n);
            if (i==0) {
                for (int j=0;j<=p;++j) uit.knopen.push_back(a);
                uit.polen=d.polen;
            } else {
                for (int j=0;j<p;++j) uit.knopen.push_back(a);
                uit.polen.insert(uit.polen.end(),d.polen.begin()+1,d.polen.end());
            }
            for (std::size_t j=std::size_t(p)+1;j+std::size_t(p)+1<d.knopen.size();++j) uit.knopen.push_back(a+(b-a)*d.knopen[j]);
        }
        for (int j=0;j<=p;++j) uit.knopen.push_back(1.);
        return uit;
    };
    std::vector<double> BU{0.},BV{0.};
    BU.insert(BU.end(),bu.begin(),bu.end()); BU.push_back(1.);
    BV.insert(BV.end(),bv.begin(),bv.end()); BV.push_back(1.);
    Lap l;
    for (int n=1;;n*=2) {
        Rij ku;
        auto rij=[&](double y) {
            auto pv=stukken([&](double x) { P q=F(x,y); return std::vector<double>{q.x,q.y,q.z}; },BU,n,afstand3);
            ku=pv.knopen;
            std::vector<double> plat;
            for (auto& q:pv.polen) plat.insert(plat.end(),q.begin(),q.end());
            return plat;
        };
        auto poolafstand=[](const std::vector<double>& x,const std::vector<double>& y) {
            double m=0;
            for (std::size_t i=0;i+2<x.size();i+=3)
                m=std::max(m,wis::hypot(wis::hypot(x[i]-y[i],x[i+1]-y[i+1]),x[i+2]-y[i+2]));
            return m;
        };
        auto kol=stukken(rij,BV,n,poolafstand);
        const std::size_t mu=kol.polen.front().size()/3,mv=kol.polen.size();
        l=Lap{p,p,ku,kol.knopen,{},{}};
        l.p.assign(mu,std::vector<P>(mv));
        l.w.assign(mu,Rij(mv,1.));
        for (std::size_t j=0;j<mv;++j) for (std::size_t i=0;i<mu;++i)
            l.p[i][j]={kol.polen[j][3*i],kol.polen[j][3*i+1],kol.polen[j][3*i+2]};
        l.toets();
        // De fout tussen de interpolatiepunten.
        auto cellen=[&](const Rij& k) {
            std::vector<double> x;
            for (std::size_t i=0;i+1<k.size();++i) if (k[i+1]>k[i])
                for (double w:{.17,.5,.83}) x.push_back(k[i]+(k[i+1]-k[i])*w);
            return x;
        };
        fout=0;
        for (double x:cellen(ku)) for (double y:cellen(kol.knopen)) fout=std::max(fout,norm(l(x,y).p-F(x,y)));
        if (fout<=tol || n>=32) return l;
    }
}

Kromme kromme(const Pasvorm& pv,int van) {
    Kromme k{pv.g,pv.knopen,{},Rij(pv.polen.size(),1.)};
    for (auto& q:pv.polen) k.p.push_back({q[std::size_t(van)],q[std::size_t(van)+1],q[std::size_t(van)+2]});
    return k;
}

// Het gereedschap van één gebied: bovenvlak, twee halve zijwanden en onderkant als gesloten schil.
void relief(nurbs::Lichaam& g,const Gebied& G,double lo,double hi,double tol,double& afwijking) {
    const Lap& L=*G.L;
    // Breuken van een halve grenskromme: waar zij een knooplijn van de lap kruist.
    const auto ku=binnenknopen(L.ku,G.u0,G.u1),kv=binnenknopen(L.kv,G.v0,G.v1);
    double umin=1e300,umax=-1e300,vmin=1e300,vmax=-1e300;
    std::vector<Kromme> onder,boven;
    std::vector<Lap> wanden;
    for (int helft=0;helft<2;++helft) {
        const double t0=.5*helft,t1=t0+.5;
        auto tijd=[&](double s) { return s<=0?t0:s>=1?t1:t0+(t1-t0)*s; };
        const int N=64;
        std::vector<std::pair<double,double>> uv;
        for (int i=0;i<=N;++i) {
            uv.push_back(rand_uv(G,tijd(double(i)/N)));
            umin=std::min(umin,uv.back().first); umax=std::max(umax,uv.back().first);
            vmin=std::min(vmin,uv.back().second); vmax=std::max(vmax,uv.back().second);
        }
        std::vector<double> breuken{0.};
        for (int i=0;i<N;++i) for (int as=0;as<2;++as) for (double k:as?kv:ku) {
            auto c=[&](const std::pair<double,double>& q) { return (as?q.second:q.first)-k; };
            if (!(c(uv[std::size_t(i)])*c(uv[std::size_t(i)+1])<0)) continue;
            double a=double(i)/N,b=double(i+1)/N,ca=c(uv[std::size_t(i)]);
            for (int it=0;it<60;++it) {
                double m=.5*(a+b),cm=c(rand_uv(G,tijd(m)));
                if ((cm<0)==(ca<0)) { a=m; ca=cm; } else b=m;
            }
            breuken.push_back(.5*(a+b));
        }
        std::stable_sort(breuken.begin(),breuken.end());
        std::vector<double> br{0.};
        for (double x:breuken) if (x>br.back()+1e-9 && x<1-1e-9) br.push_back(x);
        br.push_back(1.);
        auto f=[&](double s) {
            auto [u,v]=rand_uv(G,tijd(s));
            Jet j=L(u,v);
            P n=normaal(G,j),a=j.p+n*lo,b=j.p+n*hi;
            return std::vector<double>{a.x,a.y,a.z,b.x,b.y,b.z};
        };
        auto afstand=[](const std::vector<double>& x,const std::vector<double>& y) {
            return std::max(wis::hypot(wis::hypot(x[0]-y[0],x[1]-y[1]),x[2]-y[2]),
                            wis::hypot(wis::hypot(x[3]-y[3],x[4]-y[4]),x[5]-y[5]));
        };
        auto pv=pas_stukken(f,afstand,tol,7,br);
        afwijking=std::max(afwijking,pv.fout);
        eis(pv.fout<=100*tol,"verdik: de grenskromme laat zich niet passen");
        onder.push_back(kromme(pv,0));
        boven.push_back(kromme(pv,3));
        wanden.push_back(nurbs::regel(onder.back(),boven.back()));
    }
    // Boven- en onderkant: de offset van de lap over het parametergebied van de grenskromme (met marge).
    const double mu=.1*(umax-umin)+1e-9,mv=.1*(vmax-vmin)+1e-9;
    const double a0=std::max(G.u0,umin-mu),a1=std::min(G.u1,umax+mu),b0=std::max(G.v0,vmin-mv),b1=std::min(G.v1,vmax+mv);
    std::vector<double> bu,bv;
    for (double k:binnenknopen(L.ku,a0,a1)) bu.push_back((k-a0)/(a1-a0));
    for (double k:binnenknopen(L.kv,b0,b1)) bv.push_back((k-b0)/(b1-b0));
    auto offset=[&](double s) {
        return [&,s](double x,double y) {
            Jet j=L(x>=1?a1:a0+(a1-a0)*x,y>=1?b1:b0+(b1-b0)*y);
            return j.p+normaal(G,j)*s;
        };
    };
    double fb=0,fo=0;
    Lap top=pas_lap(offset(hi),bu,bv,7,tol,fb),bodem=pas_lap(offset(lo),bu,bv,7,tol,fo);
    afwijking=std::max({afwijking,fb,fo});
    eis(fb<=100*tol && fo<=100*tol,"verdik: de offset laat zich niet passen");
    // Richting: de natuurlijke normaal van de pasvorm volgt die van de lap; de wanden wijzen naar buiten
    // als de grenskromme tegen de klok in om de uitwendige normaal loopt.
    const bool om=G.teken<0;
    for (auto& w:wanden) {
        Jet j=w(.5,.5);
        P n=kruis(j.du,j.dv),q=j.p-G.o;
        eis(dot(n,q-G.a*dot(q,G.a))>0,"verdik: zijwand naar binnen gericht");
        g.voeg(w);
    }
    g.trim(top,{boven[0],boven[1]},{},om);
    g.trim(bodem,nurbs::keer(nurbs::Lus{onder[0],onder[1]}),{},!om);
}
}

nurbs::Lichaam verdikking(const Romp& romp,const parameters::W& w,char& soort) {
    eis(w.soort=='{',"verdik: velden verwacht");
    const auto* gb=w.veld("gebieden");
    const auto* af=w.veld("afstand");
    eis(gb && gb->soort=='[' && !gb->a.empty() && af,"verdik: gebieden en afstand verwacht");
    const double d=getal(*af);
    eis(d!=0,"verdik: afstand nul");
    soort=d>0?'+':'-';
    const double lo=d>0?-d/2:d,hi=d>0?d:-d/2;
    const double maat=std::max(1.,romp.maat()),tol=1e-10*maat;
    std::vector<nurbs::Lichaam> delen;
    for (auto& x:gb->a) {
        auto veld=[&](const char* naam)->const parameters::W& {
            const auto* v=x.veld(naam);
            eis(v,(std::string("verdik: veld ontbreekt: ")+naam).c_str());
            return *v;
        };
        Gebied G;
        const int f=kies_vlak(romp,punt(veld("vlak")));
        eis(f>=0 && romp.vlakken[std::size_t(f)].d.soort==Drager::spline,"verdik: het gekozen vlak is geen B-splinevlak");
        const auto& vl=romp.vlakken[std::size_t(f)];
        G.L=&vl.d.lap;
        G.teken=vl.zin?1:-1;
        G.u0=G.L->ku.front(); G.u1=G.L->ku.back(); G.v0=G.L->kv.front(); G.v1=G.L->kv.back();
        G.o=punt(veld("o"));
        G.a=eenheid(punt(veld("as")));
        G.r=getal(veld("straal"));
        eis(G.r>0,"verdik: straal moet positief zijn");
        G.grens=1e-13*maat;
        // Projectie van o: vanaf het voetpunt van het gekozen punt.
        P n;
        P q=vl.d.voet(punt(veld("vlak")),n,punt(veld("vlak")));
        {
            double best=1e300;
            for (int i=0;i<=16;++i) for (int j=0;j<=16;++j) {
                double u=G.u0+(G.u1-G.u0)*i/16,v=G.v0+(G.v1-G.v0)*j/16;
                double e=norm((*G.L)(u,v).p-q);
                if (e<best) { best=e; G.uc=u; G.vc=v; }
            }
        }
        G.hc=dot(q-G.o,G.a);
        eis(projecteer(G,G.o,G.uc,G.vc,G.hc),"verdik: de as raakt het gekozen vlak niet");
        Jet j=(*G.L)(G.uc,G.vc);
        P N=normaal(G,j);
        eis(std::abs(dot(N,G.a))>.1,"verdik: de as ligt bijna in het vlak");
        if (dot(N,G.a)<0) { G.a=G.a*-1.; G.hc=-G.hc; }
        P h=std::abs(G.a.x)<.9?P{1,0,0}:P{0,1,0};
        G.e1=eenheid(kruis(h,G.a));
        G.e2=kruis(G.a,G.e1);
        nurbs::Lichaam g;
        relief(g,G,lo,hi,tol,g.afwijking);
        g.toets();
        delen.push_back(std::move(g));
    }
    if (delen.size()==1) return delen.front();
    double afw=0;
    for (auto& g:delen) afw=std::max(afw,g.afwijking);
    auto g=lappen::samen(delen);
    g.afwijking=std::max(g.afwijking,afw);
    return g;
}
}
