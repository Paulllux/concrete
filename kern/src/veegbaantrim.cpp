// Meting en net van een getrimd vlak op een bol, cilinder of torus.
//
// Het vlak is een gebied D in het parametervlak (u, v) van zijn drager S, begrensd door de
// ribben. Met de stelling van Green wordt elke oppervlakte-integraal over D een lijnintegraal
// over de rand:
//     ∫∫_D g du dv = ∮ G(u, v) dv,   G(u, v) = ∫_0^u g(s, v) ds.
// Oppervlakte: g = |S_u x S_v|. Flux voor de inhoud: g = (S - o)·(S_u x S_v).
// De naad (u = ±π) komt in de grootste opening van de hoekbedekking van de rand. Een vlak dat
// rondom de as loopt (of een pool bevat) heeft geen opening en wordt geweigerd.
#include "veeglichaam.h"
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <map>
#include "wis.h"

namespace wkern::lichaam {
namespace {

struct Kaart {
    int soort=0;  // 0 cilinder, 1 bol, 2 torus
    V3 c{},x{},y{},z{};
    double R=0,r=0;
    double u0=0;  // hoek van de naad tegenover x (in de oorspronkelijke basis)
    double r0=0;  // torus: tweede naad
    V3 S(double u,double v) const {
        double cu=wis::cos(u),su=wis::sin(u);
        V3 e=cu*x+su*y;
        if(soort==0) return c+v*z+R*e;
        if(soort==1) return c+(R*wis::sin(v))*e+(R*wis::cos(v))*z;
        return c+(R+r*wis::cos(v))*e+(r*wis::sin(v))*z;
    }
    V3 J(double u,double v) const {
        double cu=wis::cos(u),su=wis::sin(u);
        V3 e=cu*x+su*y,f=(-su)*x+cu*y;
        if(soort==0) return kruis(R*f,z);
        if(soort==1) return kruis((R*wis::sin(v))*f,(R*wis::cos(v))*e-(R*wis::sin(v))*z);
        double cv=wis::cos(v),sv=wis::sin(v);
        return kruis((R+r*cv)*f,(-r*sv)*e+(r*cv)*z);
    }
    // Binnenintegralen in gesloten vorm over u van 0 tot w, bij vaste v:
    //   A = ∫ |S_u x S_v| du,  B = ∫ (S - o)·(S_u x S_v) du.
    // Met e(u) = cos u x + sin u y is ∫ e du = sin w x + (1 - cos w) y; J is een combinatie van e en z.
    void binnen(double w,double v,V3 o,double& A,double& B) const {
        const V3 co=c-o,ie=wis::sin(w)*x+(1-wis::cos(w))*y;
        const double cz=dot(co,z),ce=dot(co,ie);
        if(soort==0) {A=w*R;B=R*(ce+R*w);return;}
        const double cv=wis::cos(v),sv=wis::sin(v);
        if(soort==1) {
            // J = R² sin v (-cos v z - sin v e)
            A=w*R*R*std::abs(sv);
            B=R*R*sv*(-w*(cz*cv+R)-sv*ce);
            return;
        }
        // torus: J = r ρ (sin v z + cos v e), ρ = R + r cos v
        const double rho=R+r*cv;
        A=w*r*std::abs(rho);
        B=rho*r*(w*(cz*sv+rho*cv+r*sv*sv)+cv*ce);
    }
    // Ruwe hoeken in de basis (x, y, z).
    double hoek(V3 p) const {V3 q=p-c; return wis::atan2(dot(q,y),dot(q,x));}
    double buis(V3 p) const {
        V3 q=p-c;
        double h=wis::hypot(dot(q,x),dot(q,y));
        return wis::atan2(dot(q,z),h-R);
    }
    V2 uv(V3 p) const {
        V3 q=p-c;
        double u=wis::atan2(dot(q,y),dot(q,x));
        if(soort==0) return {u,dot(q,z)};
        double h=wis::hypot(dot(q,x),dot(q,y));
        if(soort==1) return {u,wis::atan2(h,dot(q,z))};
        return {u,wis::atan2(dot(q,z),h-R)};
    }
};

V3 dragernormaal(const Drager& d,V3 p) {
    V3 q=p-d.c;
    if(d.type=="sphere") return eenheid(q);
    V3 v=q-dot(q,d.as)*d.as;
    if(d.type=="cylinder") return eenheid(v);
    return eenheid(q-d.r*eenheid(v)); // torus
}

std::vector<V3> randpunten(const Schil& s,const Vlak& v,int n=16) {
    std::vector<V3> p;
    for(auto& l:v.lussen) for(int id:l) {
        auto& e=s.ribben[std::abs(id)-1];
        for(int i=0;i<n;++i) p.push_back(e.f((i+.5)/n));
        p.push_back(s.punten[e.a]);
    }
    return p;
}

// Naad in het midden van de grootste opening van de hoeken.
double naad(std::vector<double> h,const char* wat) {
    std::stable_sort(h.begin(),h.end());
    double best=-1,plek=0;
    for(size_t i=0;i<h.size();++i) {
        double a=h[i],b=i+1<h.size()?h[i+1]:h[0]+2*PI;
        if(b-a>best) {best=b-a;plek=(a+b)/2;}
    }
    if(!(best>1e-3)) weiger(std::string("getrimd vlak rondom ")+wat);
    return plek;
}

Kaart kaart(const Schil& s,const Vlak& v) {
    Kaart k;
    auto& d=v.d;
    k.soort=d.type=="cylinder"?0:d.type=="sphere"?1:2;
    k.c=d.c;
    k.z=eenheid(d.as);
    basis_loodrecht(k.z,k.x,k.y);
    k.R=d.r;
    k.r=d.s;
    auto p=randpunten(s,v);
    std::vector<double> h;
    for(auto q:p) h.push_back(k.hoek(q));
    // Draai de basis zodat de naad (u = ±π) in de opening ligt.
    double a=naad(h,"de as")+PI;
    V3 x=wis::cos(a)*k.x+wis::sin(a)*k.y,y=kruis(k.z,x);
    k.x=x;k.y=y;
    if(k.soort==2) {
        std::vector<double> b;
        for(auto q:p) b.push_back(k.buis(q));
        k.r0=naad(b,"de buis")+PI;
    }
    return k;
}

template<class F> double afgeleide(F f,double t) {
    double h=std::min({1e-3,t/3,(1-t)/3});
    return (1/(12*h))*(8*(f(t+h)-f(t-h))-(f(t+2*h)-f(t-2*h)));
}

double normhoek(double a,double midden) {
    while(a-midden>PI) a-=2*PI;
    while(a-midden<-PI) a+=2*PI;
    return a;
}
}

Maat trimmaat(const Schil& s,const Vlak& v,int n,V3 oorsprong) {
    Kaart k=kaart(s,v);
    // Parameters zonder sprong: u rond 0, torus v rond k.r0.
    auto uv=[&](V3 p) {
        V2 w=k.uv(p);
        if(k.soort==2) w[1]=normhoek(w[1],k.r0);
        return w;
    };
    auto som=[&](const std::function<double(double)>& f) {
        if(n<=192) return gl(f,0,1,n);
        return gl(f,0,.5,n/2)+gl(f,.5,1,n/2);
    };
    double opp=0,flux=0;
    for(auto& l:v.lussen) for(int id:l) {
        auto& e=s.ribben[std::abs(id)-1];
        auto f=[&](double t){return e.f(id>0?t:1-t);};
        // Beide integranden in dezelfde knopen: bewaar de tweede bij de eerste.
        std::vector<std::pair<double,double>> tweede;
        opp+=som([&](double t) {
            V2 w=uv(f(t));
            double dv=afgeleide([&](double x){return uv(f(x))[1];},t);
            double A,B;
            k.binnen(w[0],w[1],oorsprong,A,B);
            tweede.push_back({t,B*dv});
            return A*dv;
        });
        flux+=som([&](double t) {
            for(auto& [x,y]:tweede) if(x==t) return y;
            weiger("knopen van de randintegraal verschillen");
        });
    }
    // Richting van de lussen in het parametervlak.
    auto& e=s.ribben[std::abs(v.lussen.front().front())-1];
    V3 p=e.f(.5);
    V2 w=uv(p);
    double sigma=dot(k.J(w[0],w[1]),dragernormaal(v.d,p))*(v.positief?1:-1)>0?1:-1;
    return {flux/3,sigma*opp};
}

void trimnet(const Schil& s,const Vlak& v,const std::vector<std::vector<Id>>& r,Gaas& g) {
    Kaart k=kaart(s,v);
    double sch=k.soort==2?k.r:k.R;
    // Spiegel u als de lussen in het parametervlak met de wijzers mee lopen: dan geeft de
    // triangulatie (tegen de klok in) meteen naar buiten gerichte driehoeken.
    auto& e0=s.ribben[std::abs(v.lussen.front().front())-1];
    V3 p0=e0.f(.5);
    V2 w0=k.uv(p0);
    if(k.soort==2) w0[1]=normhoek(w0[1],k.r0);
    const double spiegel=dot(k.J(w0[0],w0[1]),dragernormaal(v.d,p0))*(v.positief?1:-1)<0?-1:1;
    // Bol: centrale projectie op het raakvlak in de gemiddelde normaal, zodat grote cirkels
    // (zoals de raakcirkels van cilinders) rechte lijnen worden.
    V3 n0{},e1{},e2{};
    if(k.soort==1) {
        for(auto q:randpunten(s,v,4)) n0=n0+eenheid(q-k.c);
        n0=eenheid(n0);
        basis_loodrecht(n0,e1,e2);
    }
    const double kant=v.positief?1:-1;
    auto plat=[&](V3 p)->V2 {
        if(k.soort==1) {
            V3 q=p-k.c;
            double t=dot(q,n0);
            if(!(t>1e-3*k.R)) weiger("getrimd bolvlak groter dan een halve bol");
            return {kant*k.R*dot(q,e1)/t,k.R*dot(q,e2)/t};
        }
        V2 w=k.uv(p);
        if(k.soort==2) w[1]=normhoek(w[1],k.r0);
        if(k.soort==0) return {spiegel*k.R*w[0],w[1]};
        return {spiegel*k.R*w[0],sch*w[1]};
    };
    // Per ribbe de punten in het vlakke beeld. Bijna recht in de ruimte, of recht in het vlakke beeld (een
    // isolijn, zoals een raakcirkel): alleen het eerste punt in de veelhoek, de tussenpunten later als waaier
    // naar de overliggende top (zoals bij vlakke sneden). Een waaier over een lange gebogen isolijn van een
    // smal vlak geeft echter koorden die van het vlak afstaan. Eerste poging daarom: een gebogen isolijn gaat
    // helemaal in de veelhoek en het beeld wordt licht gekromd (x + eps y², y + eps x²), zodat haar punten
    // niet op één lijn liggen. Vindt het oren knippen dan geen oor, dan de waaier.
    struct Stuk2 {std::vector<Id> ids; std::vector<V2> q; bool recht=false,iso=false;};
    std::vector<std::vector<Stuk2>> stukken0;
    bool krom=false;
    double lo[2]={1e300,1e300},hi[2]={-1e300,-1e300};
    for(const auto& l:v.lussen) {
        auto& rij=stukken0.emplace_back();
        for(int id:l) {
            Stuk2 st;
            st.ids=r[std::abs(id)-1];
            if(id<0) std::reverse(st.ids.begin(),st.ids.end());
            for(Id i:st.ids) {
                st.q.push_back(plat(g.p[i]));
                for(int c=0;c<2;++c) {lo[c]=std::min(lo[c],st.q.back()[c]);hi[c]=std::max(hi[c],st.q.back()[c]);}
            }
            const auto& ids=st.ids;
            const auto& q=st.q;
            V3 a=g.p[ids.front()],d=g.p[ids.back()]-a;
            V2 a2=q.front(),d2{q.back()[0]-a2[0],q.back()[1]-a2[1]};
            double dd2=d2[0]*d2[0]+d2[1]*d2[1];
            st.recht=ids.size()>2 && std::all_of(ids.begin(),ids.end(),[&](Id i) {
                return norm(kruis(d,g.p[i]-a))<=1e-4*dot(d,d);
            });
            st.iso=ids.size()>2 && std::all_of(q.begin(),q.end(),[&](V2 x) {
                return std::abs(d2[0]*(x[1]-a2[1])-d2[1]*(x[0]-a2[0]))<=1e-9*dd2;
            });
            if(st.iso && !st.recht) krom=true;
            rij.push_back(std::move(st));
        }
    }
    std::vector<std::array<Id,3>> uitkomst;
    auto poging=[&](bool gekromd)->bool {
        auto stukken=stukken0;
        if(gekromd) {
            const double cx=.5*(lo[0]+hi[0]),cy=.5*(lo[1]+hi[1]),L=std::max({hi[0]-lo[0],hi[1]-lo[1],1e-300});
            const double eps=.01/L;
            for(auto& rij:stukken) for(auto& st:rij) for(auto& x:st.q) {
                double X=x[0]-cx,Y=x[1]-cy;
                x={X+eps*Y*Y,Y+eps*X*X};
            }
        }
        std::vector<std::vector<std::pair<V2,Id>>> lussen;
        std::vector<std::vector<Id>> uitgesteld;
        for(auto& rij0:stukken) {
            auto& rij=lussen.emplace_back();
            for(auto& st:rij0) {
                const bool waaier=st.recht || (st.iso && !gekromd);
                if(waaier) uitgesteld.push_back(st.ids);
                for(size_t j=0;j+1<st.ids.size();++j) {
                    rij.push_back({st.q[j],st.ids[j]});
                    if(waaier) break;
                }
            }
        }
        std::vector<std::array<Id,3>> t;
        if(gekromd) {
            try {t=trianguleer(lussen);}
            catch(const std::exception&) {return false;}
        } else t=trianguleer(lussen);
        // Lawson: draai binnenribben tot de triangulatie (met de rand als beperking) Delaunay is in het
        // vlakke beeld. Zo verdwijnen splinters uit drie bijna collineaire randpunten.
        {
            std::map<Id,V2> pos;
            for(auto& l:lussen) for(auto& [q,id]:l) pos[id]=q;
            auto P=[&](Id i){return pos.at(i);};
            auto o2=[](V2 a,V2 b,V2 c){return (b[0]-a[0])*(c[1]-a[1])-(b[1]-a[1])*(c[0]-a[0]);};
            auto incirkel=[&](V2 a,V2 b,V2 c,V2 d) {
                double ax=a[0]-d[0],ay=a[1]-d[1],bx=b[0]-d[0],by=b[1]-d[1],cx=c[0]-d[0],cy=c[1]-d[1];
                return (ax*ax+ay*ay)*(bx*cy-cx*by)-(bx*bx+by*by)*(ax*cy-cx*ay)+(cx*cx+cy*cy)*(ax*by-bx*ay);
            };
            // Met een stapel van te toetsen ribben en een rib-index die per draai wordt bijgewerkt.
            std::map<std::pair<Id,Id>,size_t> rib;
            std::vector<std::pair<Id,Id>> stapel;
            for(size_t i=0;i<t.size();++i) for(int j=0;j<3;++j) {
                rib[{t[i][j],t[i][(j+1)%3]}]=i;
                stapel.push_back({t[i][j],t[i][(j+1)%3]});
            }
            size_t grens=200*t.size()+1000;
            while(!stapel.empty() && grens-->0) {
                auto [a,b]=stapel.back();
                stapel.pop_back();
                auto it=rib.find({a,b}),jt=rib.find({b,a});
                if(it==rib.end() || jt==rib.end()) continue;
                size_t i=it->second,k2=jt->second;
                Id c=-1,d=-1;
                for(int j=0;j<3;++j) {
                    if(t[i][j]==a && t[i][(j+1)%3]==b) c=t[i][(j+2)%3];
                    if(t[k2][j]==b && t[k2][(j+1)%3]==a) d=t[k2][(j+2)%3];
                }
                // (a,b,c) tegen de klok in; d tegenover ab.
                if(!(incirkel(P(a),P(b),P(c),P(d))>0)) continue;
                if(!(o2(P(c),P(a),P(d))>0 && o2(P(d),P(b),P(c))>0)) continue;
                for(int q=0;q<3;++q) {rib.erase({t[i][q],t[i][(q+1)%3]});rib.erase({t[k2][q],t[k2][(q+1)%3]});}
                t[i]={c,a,d};
                t[k2]={d,b,c};
                for(int q=0;q<3;++q) {rib[{t[i][q],t[i][(q+1)%3]}]=i;rib[{t[k2][q],t[k2][(q+1)%3]}]=k2;}
                stapel.push_back({c,a});stapel.push_back({a,d});stapel.push_back({d,b});stapel.push_back({b,c});
            }
        }
        for(auto& ids:uitgesteld) {
            bool ok=false;
            for(size_t i=0;i<t.size() && !ok;++i) for(int j=0;j<3;++j) {
                if(t[i][j]!=ids.front() || t[i][(j+1)%3]!=ids.back()) continue;
                Id top=t[i][(j+2)%3];
                t[i]={ids[0],ids[1],top};
                for(size_t m=1;m+1<ids.size();++m) t.push_back({ids[m],ids[m+1],top});
                ok=true;
                break;
            }
            if(!ok) {
                if(gekromd) return false;
                weiger("tussenpunten van rechte ribbe op getrimd vlak niet teruggevonden");
            }
        }
        // Een bijna platte driehoek kan na afronding naar STL-coördinaten omklappen. Vervang dan de
        // diagonaal van het aangrenzende paar door de andere, als beide daarna goed gericht blijven.
        const double teken=v.positief?1:-1;
        auto geldig=[&](Id a,Id b,Id c) {
            auto stl=[&](Id i){V3 p=g.p[i]; for(double& h:p) h=float(h*1000/1000); return p;};
            V3 m=(1./3)*(g.p[a]+g.p[b]+g.p[c]);
            V3 n=teken*dragernormaal(v.d,m);
            return dot(kruis(g.p[b]-g.p[a],g.p[c]-g.p[a]),n)>0 &&
                   dot(kruis(stl(b)-stl(a),stl(c)-stl(a)),n)>0;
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
            if(!ok) {
                if(gekromd) return false;
                if(omgeving_gezet("WKERN_VEEGTOETS")) {
                    std::fprintf(stderr,"driehoek %s %zu lussen:",v.d.type.c_str(),v.lussen.size());
                    for(int q=0;q<3;++q) std::fprintf(stderr," (%.9f,%.9f,%.9f)",g.p[d[q]][0],g.p[d[q]][1],g.p[d[q]][2]);
                    V3 m=(1./3)*(g.p[d[0]]+g.p[d[1]]+g.p[d[2]]);
                    std::fprintf(stderr," opp %.3g\n",dot(kruis(g.p[d[1]]-g.p[d[0]],g.p[d[2]]-g.p[d[0]]),teken*dragernormaal(v.d,m)));
                }
                weiger("geen stabiele STL-diagonaal op een getrimd vlak");
            }
        }
        uitkomst=t;
        return true;
    };
    if(!krom || !poging(true)) poging(false);
    for(auto d:uitkomst) g.drie(d[0],d[1],d[2]);
}
}
