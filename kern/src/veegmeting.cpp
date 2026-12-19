// Meting en net van een geveegde schil: kwadratuur per vlak en driehoeken op de randen.
#include "veeglichaam.h"
#include <chrono>
#include <cstdlib>
#include <iostream>
#include <algorithm>
#include <numeric>
#include <limits>
#include "wis.h"

namespace wkern::lichaam {
Maat uvmaat(const Vlak&,int,V3);
Maat uvmaat(const Vlak&,int,V3,int);
void uvmaat_vergeet();
bool uvmaat_adaptief(const Vlak&,V3,double,Maat&);
void uvnet(const Vlak&,const std::vector<std::vector<Id>>&,Gaas&);
namespace {
template<class F> V3 afgeleide(F f,double t) {
    // De Gaussknopen liggen in het inwendige van het interval.
    double h=std::min({.0001,t/3,(1-t)/3});
    return (1/(12*h))*(8*(f(t+h)-f(t-h))-(f(t+2*h)-f(t-2*h)));
}

Maat integraal(const Schil& s,const Vlak& v,int n,V3 oorsprong) {
    if(v.f && !v.uv.empty()) return uvmaat(v,n,oorsprong);
    if(!v.f) {
        if(v.d.type=="cone") return kegelmaat(s,v,n,oorsprong);
        if(v.d.type=="sphere" || v.d.type=="cylinder" || v.d.type=="torus") return trimmaat(s,v,n,oorsprong);
        if(v.d.type!="plane") weiger("meting van getrimde niet-vlakke drager");
        double a=0;
        for(auto& l:v.lussen) for(int id:l) {
            auto& e=s.ribben[std::abs(id)-1];
            a+=(id>0?.5:-.5)*gl([&](double t) {
                return dot(kruis(e.f(t)-v.d.c,afgeleide(e.f,t)),v.d.as);
            },0,1,n);
        }
        return {dot(v.d.c-oorsprong,v.d.as)*a/3,v.positief?a:-a};
    }
    // Splits het domein als de gewone ordeverdubbeling haar
    // maximum bereikt bij een moeilijk uiteinde van een vlak.
    auto som=[&](const std::function<double(double)>& f) {
        if(n<=192) return gl(f,0,1,n);
        return gl(f,0,.5,n/2)+gl(f,.5,1,n/2);
    };
    auto pas=[&](bool opp) {
        return som([&](double u) {
            return som([&](double t) {
                auto p=afgeleide([&](double x){return v.f(x,t);},u);
                auto q=afgeleide([&](double y){return v.f(u,y);},t);
                V3 nrm=kruis(p,q);
                return opp?norm(nrm):dot(v.f(u,t)-oorsprong,nrm)/3;
            });
        });
    };
    return {pas(false),pas(true)};
}

bool recht(const Kromme& f) {
    V3 p=f(0),d=f(1)-p;
    double tol=1e-10*norm(d);
    for(int i=1;i<12;++i) if(norm(kruis(d,f(i/12.)-p))>tol) return false;
    return true;
}

using Reeks=std::vector<Id>;
using Rijen=std::vector<Reeks>;

// Houd tussenpunten op een rechte ribbe buiten de oorkeuze. Verdeel het
// aangrenzende oor daarna tot aan alle knopen van diezelfde ribbe.
void plat_net(const Vlak& v,const Rijen& r,Gaas& g) {
    V3 x,y;
    basis_loodrecht(v.d.as,x,y);
    std::vector<std::vector<std::pair<V2,Id>>> lussen;
    Rijen uitgesteld;
    for(const auto& l:v.lussen) {
        auto& rij=lussen.emplace_back();
        for(int k:l) {
            auto ids=r[std::abs(k)-1];
            if(k<0) std::reverse(ids.begin(),ids.end());
            V3 p=g.p[ids.front()],d=g.p[ids.back()]-p;
            bool lijnstuk=ids.size()>2 && std::all_of(ids.begin(),ids.end(),[&](Id i) {
                return norm(kruis(d,g.p[i]-p))<=1e-4*dot(d,d);
            });
            if(lijnstuk) uitgesteld.push_back(ids);
            for(size_t j=0;j+1<ids.size();++j) {
                auto q=g.p[ids[j]]-v.d.c;
                rij.push_back({{dot(q,x),dot(q,y)},ids[j]});
                if(lijnstuk) break;
            }
        }
    }
    auto t=trianguleer(lussen);
    for(auto& ids:uitgesteld) {
        bool ok=false;
        for(size_t i=0;i<t.size() && !ok;++i) for(int j=0;j<3;++j) {
            if(t[i][j]!=ids.front() || t[i][(j+1)%3]!=ids.back()) continue;
            Id top=t[i][(j+2)%3];
            t[i]={ids[0],ids[1],top};
            for(size_t k=1;k+1<ids.size();++k) t.push_back({ids[k],ids[k+1],top});
            ok=true;
            break;
        }
        if(!ok) weiger("tussenpunten van vlakke ribbe niet teruggevonden");
    }
    // Een bijna recht oor kan bij het afronden naar STL-coördinaten
    // omklappen. Vervang dan de diagonaal van het aangrenzende paar
    // door de andere, mits de vierhoek ook na afronding convex blijft.
    auto geldig=[&](Id a,Id b,Id c) {
        auto links=[&](V3 p,V3 q,V3 h){return dot(kruis(q-p,h-p),v.d.as)>0;};
        auto stl=[&](Id i) {
            V3 p=g.p[i];
            for(double& h:p) h=float(h*1000/1000);
            return p;
        };
        return links(g.p[a],g.p[b],g.p[c]) && links(stl(a),stl(b),stl(c));
    };
    for(auto& d:t) if(!geldig(d[0],d[1],d[2])) {
        bool ok=false;
        for(int i=0;i<3 && !ok;++i) {
            auto a=d[i],b=d[(i+1)%3],c=d[(i+2)%3];
            for(auto& e:t) if(!ok) for(int j=0;j<3;++j) {
                if(e[j]!=b || e[(j+1)%3]!=a) continue;
                auto h=e[(j+2)%3];
                if(geldig(c,a,h) && geldig(h,b,c)) {
                    d={c,a,h};
                    e={h,b,c};
                    ok=true;
                    break;
                }
            }
        }
        if(!ok) weiger("geen stabiele STL-diagonaal op een vlakke snede");
    }
    g.t.insert(g.t.end(),t.begin(),t.end());
}
}

Maat meet(const Schil& s) {
    Maat m;
    // De flux door een gesloten schil verandert niet bij een verschuiving
    // van de oorsprong. Houd de termen klein bij een verre plaatsing.
    V3 oorsprong{};
    if(s.punten.empty()) weiger("schil zonder hoekpunten");
    for(auto p:s.punten) oorsprong=oorsprong+p;
    oorsprong=(1./s.punten.size())*oorsprong;
    // Lengtemaat van de schil: de grootste afstand van een hoekpunt tot de oorsprong.
    double L=0;
    for(auto p:s.punten) L=std::max(L,norm(p-oorsprong));
    const bool klok=std::getenv("WKERN_MEETSPOOR")!=nullptr;
    uvmaat_vergeet();
    for(auto& v:s.vlakken) {
        const auto t0=std::chrono::steady_clock::now();
        int eind=0;
        // Getrimd vrij vlak: rooster en randen apart en adaptief; lukt dat niet, dan de ordeladder.
        if(Maat b;v.f && !v.uv.empty() && uvmaat_adaptief(v,oorsprong,L,b)) {
            m.volume+=b.volume;
            m.opp+=b.opp;
            if(klok) std::cerr<<"meet vlak "<<(&v-&s.vlakken[0])<<" n 0 "<<std::chrono::duration<double>(std::chrono::steady_clock::now()-t0).count()<<" s\n";
            continue;
        }
        auto a=integraal(s,v,12,oorsprong);
        for(int n:{24,48,96,192,384}) {
            auto b=integraal(s,v,n,oorsprong);
            if(!(b.opp>0 && std::isfinite(b.opp+b.volume))) weiger("ongeldige oppervlakte-integraal");
            bool gelijk=std::abs(a.volume-b.volume)<1e-9*(1+std::abs(b.volume)) &&
                        std::abs(a.opp-b.opp)<1e-9*(1+b.opp);
            // Bij de laatste orde: dezelfde grens relatief tot de maat van de schil, zodat
            // een vergroot lichaam dezelfde relatieve nauwkeurigheid krijgt als het origineel.
            bool laatste=n==384 || (n==192 && !v.f);
            if(!gelijk && laatste)
                gelijk=std::abs(a.volume-b.volume)<1e-9*(L*L*L+std::abs(b.volume)) &&
                       std::abs(a.opp-b.opp)<1e-9*(L*L+b.opp);
            a=b;
            eind=n;
            if(gelijk) break;
            if(laatste && v.f && !v.uv.empty()) {
                // Randen die alleen C1 zijn (stuksgewijs berekende snijkrommen)
                // convergeren traag in vier panelen per rand: neem er meer.
                auto c=uvmaat(v,384,oorsprong,64),d=uvmaat(v,384,oorsprong,128);
                if(std::abs(c.volume-d.volume)<1e-9*(L*L*L+std::abs(d.volume)) &&
                   std::abs(c.opp-d.opp)<1e-9*(L*L+d.opp) && d.opp>0 && std::isfinite(d.opp+d.volume)) {a=d;break;}
                // Een kort stuk aan het einde van een rand (de staart van een snijkromme
                // naar een ontaard eind): naar de einden verfijnde panelen.
                c=uvmaat(v,384,oorsprong,-8);
                d=uvmaat(v,384,oorsprong,-16);
                if(std::abs(c.volume-d.volume)<1e-9*(L*L*L+std::abs(d.volume)) &&
                   std::abs(c.opp-d.opp)<1e-9*(L*L+d.opp) && d.opp>0 && std::isfinite(d.opp+d.volume)) {a=d;break;}
            }
            if(laatste) weiger("oppervlakte-integraal convergeert niet");
        }
        m.volume+=a.volume;
        m.opp+=a.opp;
        if(klok) std::cerr<<"meet vlak "<<(&v-&s.vlakken[0])<<" n "<<eind<<" "<<std::chrono::duration<double>(std::chrono::steady_clock::now()-t0).count()<<" s\n";
    }
    uvmaat_vergeet();
    if(!(m.volume>0)) weiger("niet-positieve inhoud van de schil");
    return m;
}

Net net(const Schil& s) {
    Gaas g;
    g.p=s.punten;
    Rijen r(s.ribben.size());
    std::vector<int> n(r.size()+1,1);
    // Deel een gebogen ribbe één keer voor beide buren. Tegenover elkaar
    // liggende zijden van een parametergebied krijgen evenveel intervallen.
    for(size_t i=0;i<r.size();++i) {
        auto& f=s.ribben[i].f;
        if(recht(f)) continue;
        double hoek=0;
        V3 vorig=f(1./32)-f(0);
        for(int j=2;j<=32;++j) {
            V3 d=f(j/32.)-f((j-1)/32.);
            hoek+=wis::atan2(norm(kruis(vorig,d)),dot(vorig,d));
            vorig=d;
        }
        n[i+1]=std::clamp(int(hoek*16)+1,12,256);
    }
    // Ribben van getrimde vrije vlakken krijgen ook als rechte een
    // monsterafstand van ten hoogste een veertigste van de schil: het
    // inwendige net halveert alleen inwendige ribben.
    {
        V3 lo=s.punten.front(),hi=lo;
        for(auto p:s.punten) for(int k=0;k<3;++k) {lo[k]=std::min(lo[k],p[k]);hi[k]=std::max(hi[k],p[k]);}
        double h=norm(hi-lo)/40;
        for(auto& v:s.vlakken) if(v.f && !v.uv.empty()) for(auto& l:v.lussen) for(int k:l) {
            int i=std::abs(k)-1;
            auto& f=s.ribben[i].f;
            double lengte=0;
            for(int j=0;j<8;++j) lengte+=norm(f((j+1)/8.)-f(j/8.));
            if(h>0) n[i+1]=std::max(n[i+1],std::min(256,int(std::ceil(lengte/h))));
        }
    }
    // Een zeer korte ribbe kan na afronding zigzaggen. Zorg dat twee
    // opeenvolgende monsters verscheidene floatstappen uiteen liggen,
    // ook als de overliggende ribbe veel langer is.
    auto limiet=n;
    for(size_t i=0;i<r.size();++i) {
        const auto& f=s.ribben[i].f;
        double stap=8*std::numeric_limits<float>::epsilon()*std::max(norm(f(0)),norm(f(1)));
        double lengte=norm(f(.5)-f(0))+norm(f(1)-f(.5));
        limiet[i+1]=stap>0?int(std::clamp(lengte/stap,2.,256.)):256;
    }
    bool wijzig=true;
    while(wijzig) {
        wijzig=false;
        for(auto& v:s.vlakken) if(v.f) for(int i:{0,1}) {
            int a=std::abs(v.zijden[i]),b=std::abs(v.zijden[i+2]);
            if(a && b && limiet[a]!=limiet[b]) {
                limiet[a]=limiet[b]=std::min(limiet[a],limiet[b]);
                wijzig=true;
            }
            int m=std::max(n[a],n[b]);
            if(a && n[a]<m) {n[a]=m;wijzig=true;}
            if(b && n[b]<m) {n[b]=m;wijzig=true;}
        }
    }
    for(size_t i=1;i<n.size();++i) n[i]=std::min(n[i],limiet[i]);
    for(size_t i=0;i<r.size();++i) {
        auto& e=s.ribben[i];
        r[i].push_back(Id(e.a));
        for(int j=1;j<n[i+1];++j) r[i].push_back(g.punt(e.f(double(j)/n[i+1])));
        r[i].push_back(Id(e.b));
    }
    // Een smalle cel aan een pool of naad kan na afronding van een
    // hoekpunt omklappen. Kies een diagonaal die de oriëntatie bewaart.
    auto stabiel=[&](Id a,Id b,Id c) {
        if(a==b || b==c || c==a) return true;
        V3 x=g.p[a],y=g.p[b],z=g.p[c];
        auto stl=[](V3 p){for(auto& t:p) t=float(t*1000/1000);return p;};
        return dot(kruis(y-x,z-x),kruis(stl(y)-stl(x),stl(z)-stl(x)))>0;
    };
    auto drie=[&](Id a,Id b,Id c){if(a!=b && b!=c && a!=c) g.drie(a,b,c);};
    const bool klok=std::getenv("WKERN_MEETSPOOR")!=nullptr;
    for(auto& v:s.vlakken) {
        if(v.f && !v.uv.empty()) {
            const auto t0=std::chrono::steady_clock::now();
            const size_t was=g.t.size();
            uvnet(v,r,g);
            if(klok) std::cerr<<"net vlak "<<(&v-&s.vlakken[0])<<" driehoeken "<<g.t.size()-was<<" "
                <<std::chrono::duration<double>(std::chrono::steady_clock::now()-t0).count()<<" s\n";
            continue;
        }
        if(!v.f && (v.d.type=="sphere" || v.d.type=="cylinder" || v.d.type=="torus")) {
            trimnet(s,v,r,g);
            continue;
        }
        if(!v.f) {
            auto q=v;
            if(v.d.type=="cone" && v.positief==(v.d.s>0)) q.d.as=-1*q.d.as;
            plat_net(q,r,g);
            continue;
        }
        auto& z=v.zijden;
        int nu=std::max(n[std::abs(z[0])],n[std::abs(z[2])]);
        int nv=std::max(n[std::abs(z[1])],n[std::abs(z[3])]);
        if(!z[0] && !z[2]) nu=24;
        if(!z[1] && !z[3]) nv=24;
        auto rand=[&](int i,int j)->Id {
            int id=z[i];
            if(!id) {id=z[(i+1)%4];j=0;}
            if(!id) weiger("twee aangrenzende polen");
            return r[std::abs(id)-1][id<0?n[-id]-j:j];
        };
        Reeks a(nu+1),b(nu+1);
        for(int j=0;j<=nv;++j) {
            for(int i=0;i<=nu;++i) {
                if(j==0) b[i]=rand(0,i);
                else if(j==nv) b[i]=rand(2,nu-i);
                else if(i==0) b[i]=rand(3,nv-j);
                else if(i==nu) b[i]=rand(1,j);
                else b[i]=g.punt(v.f(double(i)/nu,double(j)/nv));
                if(i && j) {
                    Id p=a[i-1],q=a[i],h=b[i],k=b[i-1];
                    if((!stabiel(p,q,h) || !stabiel(p,h,k)) && stabiel(p,q,k) && stabiel(q,h,k)) {
                        drie(p,q,k);
                        drie(q,h,k);
                    } else {
                        drie(p,q,h);
                        drie(p,h,k);
                    }
                }
            }
            a.swap(b);
        }
    }
    return g.net();
}
}
