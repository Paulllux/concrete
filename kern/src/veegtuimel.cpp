// Ring die om twee assen tuimelt: omhullende uit offsetvlakken en eindringen, waar die lokaal sluit.
#include "veeglichaam.h"
#include <algorithm>
#include <memory>
#include "wis.h"

namespace wkern::lichaam {
namespace {
V3 wentel(V3 x,V3 as,double h) {
    double c=wis::cos(h);
    return c*x+wis::sin(h)*kruis(as,x)+((1-c)*dot(x,as))*as;
}

// Een ring om een as evenwijdig aan de eerste rotatieas. De verplaatsing
// van het middelpunt en de tweede draaiing bepalen samen de bewegende
// middencirkel. De twee normalen aan zijn spoor geven n.v=0 op de buis.
struct Rol {
    V3 A,B,z,n,c,x,y;
    double R,r,v,w,a,b;
    V3 punt(int kant,int zijde,double u,double q) const {
        double t=(kant>0?b:a)+kant*std::min(q,0.);
        auto h=wentel(c-A,z,v*t);
        auto e=wis::cos(u)*x+wis::sin(u)*y;
        auto p=A+h+R*e-B;
        auto D=v*kruis(z,h)+w*kruis(n,p);
        double d=dot(D,e),l=dot(D,z),m=wis::hypot(d,l);
        if(!(m>1e-6*R)) weiger("tuimeling: normale snelheid van de middencirkel verdwijnt");
        double k=std::max(q,0.)*R/r;
        auto U=(1/m)*(l*e-d*z),V=(1/m)*(d*e+l*z);
        return B+wentel(p+(zijde*r*wis::cos(k))*U+(kant*r*wis::sin(k))*V,n,w*t);
    }
    Drager kap(int kant) const {
        double t=kant>0?b:a;
        return torus(B+wentel(A+wentel(c-A,z,v*t)-B,n,w*t),wentel(z,n,w*t),R,r);
    }
    double afstand(V3 p,double t) const {
        auto q=wentel(p-B,n,-w*t)+B-A-wentel(c-A,z,v*t);
        double h=dot(z,q);
        return wis::hypot(h,norm(q-h*z)-R)-r;
    }
};

// Twee bijna samenvallende eindringen. Langs de snijlijn kan het
// contact aan beide zijden op de mantel (q<0) of op de kap (q>0)
// liggen. Neem als vrije parameter een combinatie van azimut en
// verschil van de twee boogparameters, ook waar de azimut omkeert.
struct Naad {
    Rol b;
    int zijde;
    double hoek(double t,V3 q,int kant) const {
        return kant>0?t+zijde*wis::cos(t)*(q[0]-q[1]):q[2];
    }
    V3 los(double t) const {
        Rol lokaal=b;
        lokaal.A=b.A-b.B;
        lokaal.c=b.c-b.B;
        lokaal.B={};
        auto f=[&](V3 q) {
            return lokaal.punt(1,zijde,hoek(t,q,1),q[0])-lokaal.punt(-1,zijde,q[2],q[1]);
        };
        V3 q{0,0,t};
        // Lokaal snijdt een cirkelboog zijn raaklijn op een afstand
        // van de orde sqrt(2*r*verschuiving). Start op de zichtbare kap.
        double verschil=dot(b.kap(1).c-b.kap(-1).c,wentel(wis::cos(t)*b.x+wis::sin(t)*b.y,b.n,b.w*b.b));
        double kap=std::sqrt(2*b.r*std::abs(verschil))/b.R;
        for(int i=0;i<64;++i) {
            if(i==32) {
                q=zijde*verschil>0?V3{kap,-kap/2,t}:V3{-kap/2,kap,t};
                q[2]=hoek(t,q,1);
            }
            auto h=f(q);
            V3 d[3];
            for(int j=0;j<3;++j) {
                V3 e{};
                double l=i<8?1e-7:1e-9;
                e[j]=l;
                d[j]=(.5/l)*(f(q+e)-f(q-e));
            }
            double a=dot(d[0],kruis(d[1],d[2]));
            if(!(std::abs(a)>1e-10*b.R*b.R*b.R)) weiger("tuimeling: raakcontact op de sluitnaad");
            V3 delta=(1/a)*V3{dot(h,kruis(d[1],d[2])),dot(h,kruis(d[2],d[0])),dot(h,kruis(d[0],d[1]))};
            if(norm(delta)<2e-11 && norm(h)<2e-11*b.R) return q-delta;
            double m=std::max({std::abs(delta[0]),std::abs(delta[1]),std::abs(delta[2])});
            double stap=std::min(1.,.02/m);
            if(i>=50) while(stap>1e-4 && norm(f(q-stap*delta))>norm(h)) stap*=.5;
            q=q-stap*delta;
        }
        weiger("tuimeling: geen enkelvoudige snijtak tussen de eindstanden bij "+std::to_string(t));
    }
};

double meng(double a,double b,double t) {return a+(b-a)*t;}

void sluit(Schil& s,Naad naad) {
    auto b=naad.b;
    int zijde=naad.zijde;
    std::vector<double> kn;
    constexpr int n=144;
    double t0=-PI/2;
    auto vorig=naad.los(t0);
    for(int i=1;i<=n;++i) {
        double t=t0+2*PI*i/n;
        auto q=naad.los(t);
        if(std::max(std::abs(q[0]),std::abs(q[1]))>.5*b.r/b.R)
            weiger("tuimeling: eindringen liggen te ver uit elkaar");
        for(int j:{0,1}) if((vorig[j]<0)!=(q[j]<0)) {
            double l=t-2*PI/n,h=t;
            for(int k=0;k<38;++k) {
                double m=(l+h)/2;
                if((naad.los(m)[j]<0)==(q[j]<0)) h=m; else l=m;
            }
            kn.push_back((l+h)/2);
        }
        vorig=q;
    }
    if(kn.size()!=4) weiger("tuimeling: meerdere wisselingen van kap en mantel");
    std::stable_sort(kn.begin(),kn.end());
    int dubbel=-1;
    for(int i=0;i<4;++i) {
        auto q=naad.los((kn[i]+(i<3?kn[i+1]:kn[0]+2*PI))/2);
        if(q[0]>0 && q[1]>0) dubbel=i;
    }
    if(dubbel<0) weiger("tuimeling: geen snede van beide eindkappen");
    auto grens=[&](int i) {
        int k=dubbel+i;
        return kn[k%4]+(k/4)*2*PI;
    };
    // De korte kap-kapsnede en de korte mantel-mantelsnede worden
    // door twee lange gemengde snijlijnen verbonden.
    auto cache=std::make_shared<std::map<double,V3>>();
    auto snede=[=](double t,int kant) {
        auto it=cache->try_emplace(t,V3{});
        if(it.second) it.first->second=naad.los(t);
        auto q=it.first->second;
        return V2{naad.hoek(t,q,kant),q[kant>0?0:1]};
    };
    double start=(grens(0)+grens(1))/2;
    double tussen[4]{start,start+PI-.15,start+PI+.15,start+2*PI};
    for(int kant:{-1,1}) {
        for(int j=1;j<=3;++j) {
            double l=grens(j),h=grens(j+1);
            bool kap=snede((l+h)/2,kant)[1]>0;
            if(kap && j==2) weiger("tuimeling: geen gemeenschappelijke mantelboog");
            // Concentreer de parameterpunten bij de overgangen naar dubbelcontact.
            auto naadpunt=[=](double u) {
                double x=j==2?u:u*(.005+.995*u*(3-2*u));
                return snede(meng(l,h,x),kant);
            };
            bool links=j==1;
            double a=naadpunt(0)[0],c=naadpunt(1)[0];
            double d=grens(links?0:5);
            if(kap) {
                if(links) a=snede(d,kant)[0]; else c=snede(d,kant)[0];
            }
            auto rand=[=](double u) {
                if(kap) return V2{meng(a,c,u),0};
                auto q=naadpunt(u);
                return V2{q[0],std::min(0.,q[1])};
            };
            double x=tussen[j-1],y=tussen[j];
            auto f=[=](double u,double v) {
                auto p=rand(u);
                return b.punt(kant,zijde,meng(meng(x,y,u),p[0],v),meng(-(b.b-b.a)/2,p[1],v));
            };
            s.stuk(f,{},kant*zijde<0);
            if(kap) {
                auto g=[=](double u,double v) {
                    auto p=naadpunt(u);
                    double t=links?l:h;
                    auto q=snede(meng(d,t,v),kant);
                    auto e=snede(t,kant);
                    double m=links?1-u:u;
                    double hoek=meng(meng(a,c,u),p[0],v)+m*(q[0]-meng(links?a:c,e[0],v));
                    return b.punt(kant,zijde,hoek,v*p[1]+m*(q[1]-v*e[1]));
                };
                s.stuk(g,b.kap(kant),kant*zijde<0);
            }
        }
    }
}

// Een open spoor kan aan het einde een plooi krijgen. Een punt van
// de binnenwand raakt de torus op t en ligt ook op de torus op t+h.
// Deel de impliciete torusvergelijking door de bekende dubbele wortel
// h=0. Zo blijft het stelsel ook bruikbaar aan de spits waar h naar
// nul gaat. Op een zelfsnede verdwijnen waarde en afgeleide allebei.
struct Plooi {
    Rol b;
    int kant=1;
    V2 contact(V2 x,double h) const {
        double t=(kant>0?b.b:b.a)-kant*x[1];
        auto p=b.punt(kant,-1,x[0],-x[1]);
        auto y=wentel(p-b.B,b.n,-b.w*t),z=wentel(b.c-b.A,b.z,b.v*t);
        constexpr int N=18;
        if(std::max(std::abs(b.w*h),std::abs(b.v*h))>.45)
            weiger("tuimeling: contact buiten het lokale bereik van de eindplooi");
        V3 q[N]{};
        q[0]=y+b.B-b.A-z;
        for(int i=1;i<N;++i) {
            y=(-kant*b.w/i)*kruis(b.n,y);
            z=(kant*b.v/i)*kruis(b.z,z);
            q[i]=y-z;
        }
        double d[N]{},f[N]{},R2=b.R*b.R;
        for(int i=0;i<N;++i) {
            for(int j=0;j<=i;++j) d[i]+=dot(q[j],q[i-j]);
            f[i]=-4*R2*d[i];
            for(int j=0;j<=i;++j) f[i]+=4*R2*dot(q[j],b.z)*dot(q[i-j],b.z);
        }
        d[0]+=R2-b.r*b.r;
        double a=0,c=0;
        for(int i=N-1;i>=2;--i) {
            for(int j=0;j<=i;++j) f[i]+=d[j]*d[i-j];
            c=c*h+a;
            a=a*h+f[i];
        }
        return {a,c};
    }
    V2 dubbel(V2 x,double h,bool eind=false) const {
        auto f=[&](V2 y) {return contact(y,eind?y[1]:h);};
        for(int i=0;i<24;++i) {
            auto a=f(x);
            V2 d[2];
            for(int j=0;j<2;++j) {
                V2 p=x;
                p[j]+=1.e-6;
                auto y=f(p);
                for(int k=0;k<2;++k) d[j][k]=1.e6*(y[k]-a[k]);
            }
            double m=d[0][0]*d[1][1]-d[0][1]*d[1][0];
            double u=(d[1][1]*a[0]-d[1][0]*a[1])/m,v=(d[0][0]*a[1]-d[0][1]*a[0])/m;
            x[0]-=u;x[1]-=v;
            if(wis::hypot(u,v)<2.e-13) return x;
            if(!(x[1]>-1e-4 && x[1]<b.b-b.a)) break;
        }
        weiger("tuimeling: dubbelcontact van de eindplooi niet enkelvoudig");
    }
    V2 op_kap(V2 x) const {
        double t=kant>0?b.b:b.a;
        auto p=b.punt(kant,-1,x[0],-x[1]);
        auto q=wentel(p-b.B,b.n,-b.w*t)+b.B-b.A-wentel(b.c-b.A,b.z,t*b.v);
        double u=wis::atan2(dot(q,b.y),dot(q,b.x));
        u+=2*PI*std::round((x[0]-u)/(2*PI));
        double k=2*wis::asin(norm(p-b.punt(kant,-1,u,0))/(2*b.r));
        if(!(norm(p-b.punt(kant,-1,u,k*b.r/b.R))<1e-10*b.R))
            weiger("tuimeling: snede op de onzichtbare helft van de eindkap");
        return {u,k};
    }
};

template<class F> double nulpunt(F f,double l,double h) {
    bool teken=f(l)<0;
    if((f(h)<0)==teken) weiger("tuimeling: meervoudige snede bij eindplooi");
    for(int i=0;i<46;++i) {
        double m=(l+h)/2;
        if((f(m)<0)==teken) l=m; else h=m;
    }
    return (l+h)/2;
}


V2 snij_plooi(Schil& s,Rol b,V2 spits,V2 knoop,double l,double r,double H) {
    bool keer=knoop[0]<spits[0];
    if(keer) {
        b.y=-1*b.y;
        knoop[0]*=-1;
        spits[0]*=-1;
        r=-l;
    }
    Plooi p{b};
    double h=knoop[1],links=p.op_kap(knoop)[0];
    double m=(links+r)/2,d=r-links;
    if(!(h>0 && d>0 && d<PI/2 && knoop[0]>spits[0] && spits[0]>links && h*3<b.b-b.a))
        weiger("tuimeling: meerdere omslagen in de snijlijn van de eindplooi");
    // Tussen dubbelcontact en eindkap blijft alleen de torusvergelijking
    // over. Snijd langs stralen om het omkeerpunt in de azimut te volgen.
    double hoek=wis::atan2(h,knoop[0]-m);
    auto cache=std::make_shared<std::map<double,V2>>();
    auto kaplijn=[=](double u) {
        auto i=cache->try_emplace(u,V2{});
        if(i.second) {
            double a=hoek*(1-u);
            auto punt=[&](double t){return V2{m+t*wis::cos(a),t*wis::sin(a)};};
            double t=nulpunt([&](double t){auto q=punt(t);return p.contact(q,q[1])[0];},0,1.3*d);
            i.first->second=punt(t);
        }
        return i.first->second;
    };
    double L=links-d,U=r+std::max(d,1.15*H);
    for(int j=0;j<3;++j) {
        auto boog=std::make_shared<std::map<double,V2>>();
        auto rand=[=](double u) {
            if(j==2) return kaplijn(u);
            auto i=boog->try_emplace(u,V2{});
            if(i.second) {
                V2 x=j==0?V2{links,0}:spits,y=j==0?spits:knoop;
                i.first->second=p.dubbel({meng(x[0],y[0],u),meng(x[1],y[1],u)},h*(j-1+u));
            }
            return i.first->second;
        };
        s.stuk([=](double u,double v) {
            auto x=rand(u);
            double a=j==1?meng(L,U,u):j==0?L:U;
            double q=j==1?H:j==0?H*u:H*(1-u);
            return b.punt(1,-1,meng(x[0],a,v),-meng(x[1],q,v));
        },{},keer);
    }
    // Aan weerszijden van het afgesneden stuk heeft de kap nog de
    // volledige halve doorsnede. De drie stukken delen een overrand.
    for(int j=0;j<3;++j) s.stuk([=](double u,double v) {
        auto q=j==1?p.op_kap(kaplijn(u)):V2{j==0?meng(L,links,u):meng(r,U,u),0};
        double a=j==1?meng(L,U,u):j==0?L:U;
        return b.punt(1,-1,meng(q[0],a,v),meng(q[1],PI,v)*b.r/b.R);
    },b.kap(1),!keer);
    return keer?V2{-U,-L}:V2{L,U};
}


// Als de buis de holte in het midden opvult, blijft aan elk
// uiteinde slechts een lens van de binnenwand over. Haar vrije
// rand loopt in omgekeerde zin over de rest van de eindring.
std::vector<V2> bogen(Plooi p,bool buiten) {
    auto kromming=[&](double u){return p.contact({u,0},0)[0];};
    std::vector<double> wortels;
    double stap=2*PI/256;
    for(int i=0;i<256;++i) if((kromming(i*stap)<0)!=(kromming((i+1)*stap)<0))
        wortels.push_back(nulpunt(kromming,i*stap,(i+1)*stap));
    std::vector<V2> v;
    for(size_t i=0;i<wortels.size();++i) {
        double l=wortels[i],r=i+1<wortels.size()?wortels[i+1]:wortels[0]+2*PI;
        if((kromming((l+r)/2)>0)==buiten) v.push_back({l,r});
    }
    return v;
}

std::vector<double> lens(Schil& s,Rol b,int k,int n) {
    Plooi p{b,k};
    std::vector<V2> zichtbaar;
    for(auto g:bogen(p,true)) {
        auto q=b.punt(k,-1,(g[0]+g[1])/2,0);
        bool vrij=true;
        for(int i=0;i<=128;++i) if(b.afstand(q,meng(b.a,b.b,i/128.))<-1e-8*b.r) vrij=false;
        if(vrij) zichtbaar.push_back(g);
    }
    if(zichtbaar.size()!=1) weiger("tuimeling: geen enkelvoudige zichtbare binnenboog aan het einde");
    double l=zichtbaar[0][0],r=zichtbaar[0][1];
    auto cache=std::make_shared<std::map<double,V3>>();
    auto rand=[=](double u) {
        auto i=cache->try_emplace(u,V3{});
        if(i.second) {
            double a=meng(l,r,u);
            auto f=[&](double t) {
                if(t*std::max(std::abs(b.v),std::abs(b.w))<.2) return p.contact({a,t},t)[0];
                return b.afstand(b.punt(k,-1,a,-t),k>0?b.b:b.a);
            };
            double h=0;
            if(u>0 && u<1) {
                double d=(b.b-b.a)/64;
                for(int j=1;j<=64;++j) if(f(j*d)<0) {
                    h=nulpunt(f,d*(j-1),d*j);
                    break;
                }
                if(h==0) weiger("tuimeling: de binnenwand bereikt de eindring niet opnieuw");
            }
            auto q=p.op_kap({a,h});
            q[0]+=2*PI*std::round((meng(l,r-2*PI,u)-q[0])/(2*PI));
            i.first->second={h,q[0],q[1]};
        }
        return i.first->second;
    };
    double vorig=l;
    for(int i=1;i<=128;++i) {
        auto v=rand(i/128.);
        if(!(v[1]<vorig)) weiger("tuimeling: snede van de binnenwand keert om op de eindkap");
        vorig=v[1];
    }
    std::vector<double> hoeken;
    for(int j=0;j<n;++j) {
        auto x=[=](double u){return (j+u)/n;};
        hoeken.push_back(meng(l,r,x(0)));
        s.stuk([=](double u,double v) {
            return b.punt(k,-1,meng(l,r,x(u)),-v*rand(x(u))[0]);
        },{},k<0);
        s.stuk([=](double u,double v) {
            return b.punt(k,-1,meng(l,r,x(u)),v*PI*b.r/b.R);
        },b.kap(k),k>0);
        s.stuk([=](double u,double v) {
            auto q=rand(x(u));
            return b.punt(k,-1,q[1],meng(q[2],PI,v)*b.r/b.R);
        },b.kap(k),k<0);
    }
    for(int j=n;j>0;--j) hoeken.push_back(rand(double(j)/n)[1]+2*PI);
    return hoeken;
}

void lenzen(Schil& s,Rol b) {
    constexpr int n=4;
    auto g=lens(s,b,-1,n),h=lens(s,b,1,n);
    // Koppel de verdeling van beide eindringen met zo weinig mogelijk torsie.
    auto verschil=[&](double a) {return std::remainder(a-g[0],2*PI);};
    auto klein=[&](double a,double c){return std::abs(verschil(a))<std::abs(verschil(c));};
    std::rotate(h.begin(),std::min_element(h.begin(),h.end(),klein),h.end());
    g.push_back(g[0]+2*PI);
    h.push_back(h[0]);
    h[0]=g[0]+verschil(h[0]);
    for(int j=0;j<2*n;++j) {
        h[j+1]+=2*PI*std::ceil((h[j]-h[j+1])/(2*PI));
        s.stuk([=](double u,double v) {
            double a=meng(g[j],g[j+1],u),d=meng(h[j],h[j+1],u);
            return b.punt(1,1,meng(a,d,v),(v-1)*(b.b-b.a));
        });
    }
}

void open_spoor(Schil& s,Rol b) {
    V3 e=b.c-b.A;
    if(norm(kruis(e,b.z))<1e-10*b.R) weiger("tuimeling: middelpunt op de eerste as");
    b.y=eenheid(kruis(b.z,e));
    b.x=kruis(b.y,b.z);
    Plooi p{b};
    auto plooien=bogen(p,false);
    if(plooien.empty()) {
        // Gewone open buis zonder zelfcontact. De twee halve eindringen
        // verbinden de offsetvlakken in de begin- en eindstand.
        for(int i=0;i<2;++i) {
            for(int j:{1,-1}) {
                s.stuk([=](double u,double v) {
                    return b.punt(1,j,PI*(i+u),(v-1)*(b.b-b.a));
                },{},j<0);
                s.stuk([=](double u,double v) {
                    return b.punt(j,-1,PI*(i+u),v*PI*b.r/b.R);
                },b.kap(j),j>0);
            }
        }
        return;
    }
    if(!bogen({b,-1},false).empty()) return lenzen(s,b);
    struct Vak {V2 spits,knoop;double l,r;};
    std::vector<Vak> v;
    double H=0;
    for(auto [l,r]:plooien) {
        if(r-l>PI/2) weiger("tuimeling: zelfcontact buiten de lokale eindplooi");
        auto spits=p.dubbel({(l+r)/2,0},0);
        // Volg de tak vanaf de spits tot het laatste contact op de eindstand valt.
        auto knoop=spits;
        double h=0;
        for(int j=0;j<64 && knoop[1]>h;++j) {
            h+=.1*(r-l);
            knoop=p.dubbel(knoop,h);
        }
        knoop=p.dubbel(knoop,0,true);
        H=std::max({H,1.5*spits[1],1.7*knoop[1]});
        v.push_back({spits,knoop,l,r});
    }
    if(v.empty() || !(H<b.b-b.a)) weiger("tuimeling: eindplooi loopt door tot de beginstand");
    std::vector<V2> sneden;
    for(auto& q:v) sneden.push_back(snij_plooi(s,b,q.spits,q.knoop,q.l,q.r,H));
    auto strook=[&](double l,double r,bool gewoon) {
        auto draai=[=](double u){return meng(l,r,u);};
        auto binnen=[=](double u,double v) {return b.punt(1,-1,draai(u),-meng(H,b.b-b.a,v));};
        s.stuk(binnen);
        if(gewoon) {
            s.stuk([=](double u,double v){return b.punt(1,-1,draai(u),-H*v);});
            s.stuk([=](double u,double v){return b.punt(1,-1,draai(u),PI*v*b.r/b.R);},b.kap(1),true);
        }
        s.stuk([=](double u,double v){return b.punt(-1,-1,draai(u),PI*v*b.r/b.R);},b.kap(-1));
        s.stuk([=](double u,double v){return b.punt(1,1,draai(u),-(b.b-b.a)*v);},{},true);
    };
    for(size_t i=0;i<sneden.size();++i) {
        double l=sneden[i][1],r=i+1<sneden.size()?sneden[i+1][0]:sneden[0][0]+2*PI;
        if(!(r>l)) weiger("tuimeling: overlappende plooien in de eindring");
        strook(sneden[i][0],l,false);
        int n=int(std::ceil((r-l)/PI));
        for(int j=0;j<n;++j) strook(meng(l,r,double(j)/n),meng(l,r,double(j+1)/n),true);
    }
}
}

// Of tuimel() de omhullende lokaal kan sluiten: geen singuliere contactlijn
// en bij een volle tweede draaiing een sluitnaad dicht bij elkaar. Anders
// gaat de ring naar de algemene begrenzing (veegring).
bool tuimel_lokaal(const Json& tool,const Json& m) {
    if(!is_soort(tool,"torus") || m.size()!=5) return true;
    auto ring=lees_torus(tool);
    if(norm(m[3][1].v3())==0 || norm(m[4][1].v3())==0) return true;
    Rol b{m[3][0].v3(),m[4][0].v3(),eenheid(m[3][1].v3()),eenheid(m[4][1].v3()),ring.c,{},{},
          ring.R,ring.r,m[3][2].num(),m[4][2].num(),m[1].num()*PI/180,m[2].num()*PI/180};
    if(!(std::abs(b.v)*(b.b-b.a)<4*PI && std::abs(b.w)*(b.b-b.a)<=2*PI+1e-12)) return true;
    if(norm(kruis(ring.as,b.z))>1e-12 || !(b.a<b.b)) return true;
    for(int teken:{1,-1}) {
        auto snelheid=[&](double t) {
            auto h=wentel(b.c-b.A,b.z,b.v*t);
            auto d=b.v*kruis(b.z,h)+b.w*kruis(b.n,b.A+h-b.B);
            auto q=kruis(b.z,d);
            if(norm(q)<1e-12*b.R) return 0.;
            auto e=teken*eenheid(q);
            return dot(b.z,d+b.w*b.R*kruis(b.n,e));
        };
        double vorig=snelheid(b.a);
        for(int i=1;i<=128;++i) {
            double nu=snelheid(meng(b.a,b.b,i/128.));
            if(vorig*nu<=0) return false;
            vorig=nu;
        }
    }
    if(std::abs(std::abs(b.w)*(b.b-b.a)-2*PI)>1e-12) return true;
    auto p=wentel(b.c-b.A,b.z,b.a*b.v)-wentel(b.c-b.A,b.z,b.b*b.v);
    return norm(p)<.1*b.r && norm(p)>1e-6*b.r;
}

void tuimel(Schil& s,const Json& tool,const Json& m) {
    if(!is_soort(tool,"torus") || m.size()!=5) weiger("tuimeling vraagt ring en twee assen");
    auto ring=lees_torus(tool);
    if(norm(m[3][1].v3())==0 || norm(m[4][1].v3())==0) weiger("tuimeling: ongeldige as");
    Rol b{m[3][0].v3(),m[4][0].v3(),eenheid(m[3][1].v3()),eenheid(m[4][1].v3()),ring.c,{},{},
          ring.R,ring.r,m[3][2].num(),m[4][2].num(),m[1].num()*PI/180,m[2].num()*PI/180};
    if(!(std::abs(b.v)*(b.b-b.a)<4*PI && std::abs(b.w)*(b.b-b.a)<=2*PI+1e-12))
        weiger("tuimeling: meervoudige windingen");
    if(norm(kruis(ring.as,b.z))>1e-12 || !(b.a<b.b)) weiger("tuimeling: eerste as niet evenwijdig aan ringas");
    // D.e van de middencirkel is de projectie van de snelheid van
    // haar middelpunt op de straal e. Voor beide loodrechte stralen
    // mag de tweede component D.z niet tegelijk nul worden.
    for(int teken:{1,-1}) {
        auto snelheid=[&](double t) {
            auto h=wentel(b.c-b.A,b.z,b.v*t);
            auto d=b.v*kruis(b.z,h)+b.w*kruis(b.n,b.A+h-b.B);
            auto q=kruis(b.z,d);
            if(norm(q)<1e-12*b.R) weiger("tuimeling: middelpunt beweegt langs de ringas");
            auto e=teken*eenheid(q);
            return dot(b.z,d+b.w*b.R*kruis(b.n,e));
        };
        double vorig=snelheid(b.a);
        for(int i=1;i<=128;++i) {
            double nu=snelheid(meng(b.a,b.b,i/128.));
            if(vorig*nu<=0) weiger("tuimeling: normale snelheid van de middencirkel verdwijnt, singuliere contactlijn");
            vorig=nu;
        }
    }
    if(std::abs(std::abs(b.w)*(b.b-b.a)-2*PI)>1e-12) {
        open_spoor(s,b);
    } else {
        auto p=wentel(b.c-b.A,b.z,b.a*b.v)-wentel(b.c-b.A,b.z,b.b*b.v);
        if(!(norm(p)<.1*b.r && norm(p)>1e-6*b.r))
            weiger("tuimeling: geen lokale sluitnaad tussen beide eindringen");
        b.y=eenheid(p);
        b.x=kruis(b.y,b.z);
        for(int kant:{1,-1}) {
            s.deel=kant==1?0:-1;
            sluit(s,{b,kant});
        }
    }
    // Zoek ook standminima tussen rasterpunten. Een sprong naar een
    // andere contacttak kan ver van de berekende snijlijn liggen.
    for(const auto& stuk:s.vlakken) {
        for(int i=0;i<=24;++i) for(int j=0;j<=16;++j) {
            V3 q=stuk.f(i/24.,j/16.);
            auto afstand=[&](double t) {
                double d=b.afstand(q,t);
                if(!(d>=-1e-8*b.r))
                    weiger("tuimeling: omhullende snijdt een andere stand van het gereedschap");
                return d;
            };
            double stap=(b.b-b.a)/128;
            double vorig=afstand(b.a),midden=afstand(b.a+stap);
            for(int k=2;k<=128;++k) {
                double t=b.a+k*stap,nu=afstand(t);
                if(midden<vorig && midden<=nu) {
                    double l=t-2*stap,h=t;
                    for(int n=0;n<26;++n) {
                        double u=(2*l+h)/3,v=(l+2*h)/3;
                        if(afstand(u)<afstand(v)) h=v; else l=u;
                    }
                }
                vorig=midden;
                midden=nu;
            }
        }
    }
}
}
