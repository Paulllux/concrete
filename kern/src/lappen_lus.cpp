// Gesloten snijlussen zonder randpunt (docs/INGELEZEN.md, "Lusvinder"). Het marcheren van de algemene booleans begint
// alleen in randpunten (een rand van het ene vlak op het andere). Een snijlus die helemaal binnen beide vlakken ligt
// (een bol die door een zijvlak van een blok steekt, een groef midden op een mantel) heeft er geen en viel weg: stil
// een fout antwoord.
//
// Gegarandeerd vinden: de drager van het ene vlak impliciet, f(X) = 0 (vlak: lineair; cilinder, kegel, bol: een
// kwadratische vorm in homogene coördinaten), samengesteld met de rationale lap van het andere vlak: in homogene
// coördinaten een veelterm, per knopenvak in Bernsteinvorm (graad p x q, of 2p x 2q bij een kwadriek). Het domein
// wordt gedeeld tot elk stuk ofwel één teken heeft (alle coëfficiënten, convexe omhulling: geen snijpunt) ofwel
// monotoon is in u of in v (alle coëfficiënten van de afgeleide één teken: elke tak van f = 0 in dat stuk is een
// grafiek en kan er niet in sluiten). Een gesloten lus loopt dan door een grens van een actief stuk; die
// kruisingen (nulpunten van een veelterm in één veranderlijke, ook in Bernsteinvorm) zijn de beginpunten.
// Lukt het delen niet binnen de grens (een raking: een kritiek punt van f op f = 0), dan weigeren met de reden.
// Sederberg en Meyers (1988), Sinha, Klassen en Wang (1985): een gesloten lus vraagt een kritiek punt.
#include "lappen.h"
#include <algorithm>
#include <cmath>
#include <vector>

namespace wkern::lappen {
using vrij11::Lap;
using vrij11::P;
namespace {
using H=std::array<double,4>; // homogeen punt (w x, w y, w z, w)

// Bernsteinpatch van graad (p, q) met zijn gebied in de parameters van de lap.
struct Patch { int p=0,q=0; std::vector<double> c; double u0=0,u1=1,v0=0,v1=1;
    double& at(int i,int j) { return c[std::size_t(i*(q+1)+j)]; }
    double at(int i,int j) const { return c[std::size_t(i*(q+1)+j)]; }
};

double binom(int n,int k) { double r=1; for (int i=1;i<=k;++i) r=r*(n-k+i)/i; return r; }

// Knoopinvoeging (Boehm) in een rij homogene punten.
void voeg_in(int g,std::vector<double>& k,std::vector<H>& p,double t) {
    int s=g;
    const int n=int(p.size());
    while (s<n-1 && k[std::size_t(s+1)]<=t) ++s;
    std::vector<H> r;
    for (int i=0;i<=n;++i) {
        if (i<=s-g) r.push_back(p[std::size_t(i)]);
        else if (i<=s) {
            const double a=(t-k[std::size_t(i)])/(k[std::size_t(i+g)]-k[std::size_t(i)]);
            H h;
            for (int d=0;d<4;++d) h[std::size_t(d)]=(1-a)*p[std::size_t(i-1)][std::size_t(d)]+a*p[std::size_t(i)][std::size_t(d)];
            r.push_back(h);
        } else r.push_back(p[std::size_t(i-1)]);
    }
    k.insert(k.begin()+s+1,t);
    p=std::move(r);
}

// De lap in Bézierstukken: elke binnenknoop tot veelvoud gelijk aan de graad. Per stuk de homogene polen.
struct Stuk { double u0,u1,v0,v1; std::vector<std::vector<H>> h; };
std::vector<Stuk> bezier_stukken(const Lap& l) {
    std::vector<std::vector<H>> net(l.p.size());
    for (std::size_t i=0;i<l.p.size();++i) for (std::size_t j=0;j<l.p[i].size();++j) {
        const double w=l.w[i][j];
        net[i].push_back({l.p[i][j].x*w,l.p[i][j].y*w,l.p[i][j].z*w,w});
    }
    auto vol=[](int g,const std::vector<double>& k) {
        std::vector<double> uit;
        for (std::size_t i=std::size_t(g)+1;i+std::size_t(g)+1<k.size();) {
            const double t=k[i];
            int m=0;
            while (i+std::size_t(m)<k.size() && k[i+std::size_t(m)]==t) ++m;
            for (int r=m;r<g;++r) uit.push_back(t);
            i+=std::size_t(m);
        }
        return uit;
    };
    std::vector<double> ku=l.ku,kv=l.kv;
    const auto tu=vol(l.gu,l.ku),tv=vol(l.gv,l.kv);
    // in u: per kolom
    if (!tu.empty()) {
        std::vector<std::vector<H>> uit;
        for (std::size_t j=0;j<net[0].size();++j) {
            std::vector<H> kol;
            for (auto& rij:net) kol.push_back(rij[j]);
            std::vector<double> k=l.ku;
            for (double t:tu) voeg_in(l.gu,k,kol,t);
            if (uit.empty()) { uit.resize(kol.size()); ku=k; }
            for (std::size_t i=0;i<kol.size();++i) uit[i].push_back(kol[i]);
        }
        net=std::move(uit);
    }
    if (!tv.empty()) for (std::size_t i=0;i<net.size();++i) {
        std::vector<double> k=l.kv;
        for (double t:tv) voeg_in(l.gv,k,net[i],t);
        if (i+1==net.size()) kv=k;
    }
    std::vector<Stuk> uit;
    const std::size_t nu=(net.size()-1)/std::size_t(l.gu),nv=(net[0].size()-1)/std::size_t(l.gv);
    for (std::size_t a=0;a<nu;++a) for (std::size_t b=0;b<nv;++b) {
        Stuk s;
        s.u0=ku[a*std::size_t(l.gu)+std::size_t(l.gu)]; s.u1=ku[(a+1)*std::size_t(l.gu)+std::size_t(l.gu)];
        s.v0=kv[b*std::size_t(l.gv)+std::size_t(l.gv)]; s.v1=kv[(b+1)*std::size_t(l.gv)+std::size_t(l.gv)];
        if (!(s.u1>s.u0) || !(s.v1>s.v0)) continue;
        for (int i=0;i<=l.gu;++i) {
            auto& rij=s.h.emplace_back();
            for (int j=0;j<=l.gv;++j) rij.push_back(net[a*std::size_t(l.gu)+std::size_t(i)][b*std::size_t(l.gv)+std::size_t(j)]);
        }
        uit.push_back(std::move(s));
    }
    return uit;
}

double qvorm(const double Q[4][4],const H& a,const H& b) {
    double s=0;
    for (int i=0;i<4;++i) for (int j=0;j<4;++j) s+=a[std::size_t(i)]*Q[i][j]*b[std::size_t(j)];
    return s;
}

// f samengesteld met een Bézierstuk, in Bernsteinvorm.
Patch samenstel(const Stuk& s,const Impliciet& f) {
    const int p=int(s.h.size())-1,q=int(s.h[0].size())-1;
    Patch r;
    r.u0=s.u0; r.u1=s.u1; r.v0=s.v0; r.v1=s.v1;
    if (f.lineair) {
        r.p=p; r.q=q; r.c.assign(std::size_t((p+1)*(q+1)),0.);
        for (int i=0;i<=p;++i) for (int j=0;j<=q;++j) {
            const H& h=s.h[std::size_t(i)][std::size_t(j)];
            r.at(i,j)=f.n[0]*h[0]+f.n[1]*h[1]+f.n[2]*h[2]+f.n[3]*h[3];
        }
        return r;
    }
    r.p=2*p; r.q=2*q; r.c.assign(std::size_t((2*p+1)*(2*q+1)),0.);
    for (int i=0;i<=p;++i) for (int i2=0;i2<=p;++i2) for (int j=0;j<=q;++j) for (int j2=0;j2<=q;++j2) {
        const double a=binom(p,i)*binom(p,i2)/binom(2*p,i+i2)*binom(q,j)*binom(q,j2)/binom(2*q,j+j2);
        r.at(i+i2,j+j2)+=a*qvorm(f.Q,s.h[std::size_t(i)][std::size_t(j)],s.h[std::size_t(i2)][std::size_t(j2)]);
    }
    return r;
}

// De Casteljau: een patch in twee helften langs u (as 0) of v (as 1).
std::pair<Patch,Patch> deel(const Patch& a,int as) {
    Patch l=a,r=a;
    if (as==0) {
        const double m=(a.u0+a.u1)/2;
        l.u1=m; r.u0=m;
        for (int j=0;j<=a.q;++j) {
            std::vector<double> b(std::size_t(a.p+1));
            for (int i=0;i<=a.p;++i) b[std::size_t(i)]=a.at(i,j);
            for (int k=0;k<=a.p;++k) {
                l.at(k,j)=b[0]; r.at(a.p-k,j)=b[std::size_t(a.p-k)];
                for (int i=0;i<a.p-k;++i) b[std::size_t(i)]=(b[std::size_t(i)]+b[std::size_t(i+1)])/2;
            }
        }
    } else {
        const double m=(a.v0+a.v1)/2;
        l.v1=m; r.v0=m;
        for (int i=0;i<=a.p;++i) {
            std::vector<double> b(std::size_t(a.q+1));
            for (int j=0;j<=a.q;++j) b[std::size_t(j)]=a.at(i,j);
            for (int k=0;k<=a.q;++k) {
                l.at(i,k)=b[0]; r.at(i,a.q-k)=b[std::size_t(a.q-k)];
                for (int j=0;j<a.q-k;++j) b[std::size_t(j)]=(b[std::size_t(j)]+b[std::size_t(j+1)])/2;
            }
        }
    }
    return {l,r};
}

// Nulpunten van een veelterm in één veranderlijke in Bernsteinvorm op [t0, t1]: tekenwisselingen, gedeeld tot één
// wisseling met een monotone veelterm (dan bisectie tot de laatste bit). Een stuk dat tot op de grens eps zowel
// positief als negatief kan zijn zonder wisseling (een dubbel nulpunt: de lus raakt de grens) telt als punt.
void nulpunten(std::vector<double> b,double t0,double t1,double eps,int diepte,std::vector<double>& uit,int& werk) {
    if (--werk<0) return;
    double lo=1e300,hi=-1e300;
    for (double x:b) { lo=std::min(lo,x); hi=std::max(hi,x); }
    if (lo>eps || hi<-eps) return;
    // Het hele stuk ligt binnen de grens bij nul (de rand ligt op f = 0, zoals een vlak evenwijdig aan een
    // cilinderas langs een beschrijvende): één punt is genoeg als beginpunt.
    if (lo>=-eps && hi<=eps) { uit.push_back((t0+t1)/2); return; }
    const int n=int(b.size())-1;
    auto waarde=[&](double s) { // de Casteljau op [0,1]
        std::vector<double> c=b;
        for (int k=1;k<=n;++k) for (int i=0;i<=n-k;++i) c[std::size_t(i)]=(1-s)*c[std::size_t(i)]+s*c[std::size_t(i+1)];
        return c[0];
    };
    bool pos=n>0,neg=n>0;
    for (int i=0;i<n;++i) { const double d=b[std::size_t(i+1)]-b[std::size_t(i)]; pos=pos && d>eps; neg=neg && d<-eps; }
    const bool monotoon=pos || neg;
    if (monotoon && (b[0]>0)!=(b[std::size_t(n)]>0)) {
        double a=0,c=1;
        for (int it=0;it<200;++it) {
            const double m=(a+c)/2;
            if (!(m>a && m<c)) break;
            ((waarde(m)>0)==(b[0]>0)?a:c)=m;
        }
        uit.push_back(t0+(t1-t0)*(a+c)/2);
        return;
    }
    if (diepte>=48 || t1-t0<1e-15) { uit.push_back((t0+t1)/2); return; }
    std::vector<double> l(b.size()),r(b.size()),c=b;
    for (int k=0;k<=n;++k) {
        l[std::size_t(k)]=c[0]; r[std::size_t(n-k)]=c[std::size_t(n-k)];
        for (int i=0;i<n-k;++i) c[std::size_t(i)]=(c[std::size_t(i)]+c[std::size_t(i+1)])/2;
    }
    const double m=(t0+t1)/2;
    nulpunten(l,t0,m,eps,diepte+1,uit,werk);
    nulpunten(r,m,t1,eps,diepte+1,uit,werk);
}
}

Impliciet impliciet_vlak(P c,P n) {
    Impliciet f;
    f.lineair=true;
    f.n[0]=n.x; f.n[1]=n.y; f.n[2]=n.z; f.n[3]=-(n.x*c.x+n.y*c.y+n.z*c.z);
    return f;
}

std::optional<Impliciet> impliciet(const nurbs::Analytisch& a) {
    if (a.soort<1 || a.soort>3) return std::nullopt;
    Impliciet f;
    const P z=a.z/norm(a.z);
    const double zz[3]={z.x,z.y,z.z};
    P o=a.o;
    double A[3][3];
    double r2=a.r*a.r;
    if (a.soort==3) { for (int i=0;i<3;++i) for (int j=0;j<3;++j) A[i][j]=i==j; }
    else if (a.soort==1) { for (int i=0;i<3;++i) for (int j=0;j<3;++j) A[i][j]=(i==j)-zz[i]*zz[j]; }
    else {
        if (!(std::abs(a.k)>0)) return std::nullopt;
        o=a.o-z*(a.r/a.k); // de top
        r2=0;
        for (int i=0;i<3;++i) for (int j=0;j<3;++j) A[i][j]=(i==j)-(1+a.k*a.k)*zz[i]*zz[j];
    }
    const double oo[3]={o.x,o.y,o.z};
    double Ao[3]={0,0,0},oAo=0;
    for (int i=0;i<3;++i) for (int j=0;j<3;++j) Ao[i]+=A[i][j]*oo[j];
    for (int i=0;i<3;++i) oAo+=oo[i]*Ao[i];
    for (int i=0;i<3;++i) { for (int j=0;j<3;++j) f.Q[i][j]=A[i][j]; f.Q[i][3]=f.Q[3][i]=-Ao[i]; }
    f.Q[3][3]=oAo-r2;
    return f;
}

LusUitkomst lus_punten(const Lap& lap,const Impliciet& f,double u0,double u1,double v0,double v1) {
    LusUitkomst uit;
    std::vector<Patch> werk;
    double groot=0;
    for (auto& s:bezier_stukken(lap)) {
        if (s.u1<u0 || s.u0>u1 || s.v1<v0 || s.v0>v1) continue;
        werk.push_back(samenstel(s,f));
        for (double x:werk.back().c) groot=std::max(groot,std::abs(x));
    }
    if (werk.empty() || !(groot>0)) return uit;
    // Afronding: elke coëfficiënt is een som van producten ter grootte van groot; 1e-12 daarvan is ruim boven de
    // afrondfout (een filter, geen tolerantie: wat erbinnen valt, telt als onbeslist en wordt verder gedeeld).
    const double eps=1e-12*groot;
    int budget=20000;
    std::vector<Patch> blad;
    while (!werk.empty()) {
        Patch a=std::move(werk.back());
        werk.pop_back();
        if (a.u1<u0 || a.u0>u1 || a.v1<v0 || a.v0>v1) continue;
        double lo=1e300,hi=-1e300;
        for (double x:a.c) { lo=std::min(lo,x); hi=std::max(hi,x); }
        if (lo>eps || hi<-eps) continue;
        auto monotoon=[&](int as) {
            bool pos=true,neg=true;
            const int pi=as==0?a.p:a.p+1,qj=as==0?a.q+1:a.q;
            if ((as==0?a.p:a.q)==0) return false;
            for (int i=0;i<pi;++i) for (int j=0;j<qj;++j) {
                const double d=as==0?a.at(i+1,j)-a.at(i,j):a.at(i,j+1)-a.at(i,j);
                pos=pos && d>eps; neg=neg && d<-eps;
            }
            return pos || neg;
        };
        if (monotoon(0) || monotoon(1)) { blad.push_back(std::move(a)); continue; }
        if (--budget<0 || (a.u1-a.u0)<1e-9 || (a.v1-a.v0)<1e-9) {
            uit.beslist=false;
            uit.reden="gesloten snijlus niet uit te sluiten (een raking: kritiek punt op de snijkromme)";
            return uit;
        }
        auto [l,r]=deel(a,(a.u1-a.u0)>=(a.v1-a.v0)?0:1);
        werk.push_back(std::move(l));
        werk.push_back(std::move(r));
    }
    // Kruisingen van f = 0 met de randen van de actieve bladeren.
    int nwerk=200000;
    for (auto& a:blad) {
        for (int z=0;z<4;++z) {
            std::vector<double> b;
            const bool langs_u=z<2;               // rand v = vast (rij j), langs u
            const int vast=z%2?(langs_u?a.q:a.p):0;
            if (langs_u) for (int i=0;i<=a.p;++i) b.push_back(a.at(i,vast));
            else for (int j=0;j<=a.q;++j) b.push_back(a.at(vast,j));
            std::vector<double> ts;
            if (langs_u) nulpunten(b,a.u0,a.u1,eps,0,ts,nwerk);
            else nulpunten(b,a.v0,a.v1,eps,0,ts,nwerk);
            for (double t:ts) {
                const std::array<double,2> q=langs_u?std::array<double,2>{t,vast?a.v1:a.v0}:std::array<double,2>{vast?a.u1:a.u0,t};
                if (q[0]<u0 || q[0]>u1 || q[1]<v0 || q[1]>v1) continue;
                bool al=false;
                for (auto& x:uit.punten) al=al || (std::abs(x[0]-q[0])<=1e-12 && std::abs(x[1]-q[1])<=1e-12);
                if (!al) uit.punten.push_back(q);
            }
        }
    }
    if (nwerk<0) { uit.beslist=false; uit.reden="gesloten snijlus: te veel kruisingen met de opdeling"; }
    return uit;
}
}
