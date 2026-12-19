// Vlakke meetkunde voor de offset: lijnstukken en cirkelbogen, snijpunten, ordenen met proefpunten
// aan weerszijden van elk stuk, en lussen.
#include "noffset_in.h"
#include "kern.h"
#include <algorithm>
#include <cmath>
#include "wis.h"

namespace wkern::noffset {
namespace {
constexpr double pi=3.14159265358979323846;
double hoek(Q v) { return wis::atan2(v.y,v.x); }
}

double lengte(Q a) { return wis::hypot(a.x,a.y); }

Q El::punt(double t) const {
    if (t==0) return a;
    if (t==1) return b;
    if (!boog) return a+(b-a)*t;
    double h=h0+dh*t;
    return {c.x+r*wis::cos(h),c.y+r*wis::sin(h)};
}
Q El::raak(double t) const {
    if (!boog) { Q d=b-a; return d*(1/noffset::lengte(d)); }
    double h=h0+dh*t,s=dh>0?1.:-1.;
    return {-wis::sin(h)*s,wis::cos(h)*s};
}
double El::lengte() const { return boog?r*std::abs(dh):noffset::lengte(b-a); }
double El::param(Q q) const {
    if (!boog) { Q d=b-a; return noffset::dot(q-a,d)/noffset::dot(d,d); }
    double d=hoek(q-c)-h0;
    d-=2*pi*std::round((d-dh/2)/(2*pi));
    return d/dh;
}
El El::deel(Q p,Q q) const {
    El e=*this;
    e.a=p; e.b=q;
    if (boog) {
        double tp=param(p),tq=param(q);
        e.h0=hoek(p-c);
        e.dh=dh*(tq-tp);
    }
    return e;
}
El El::keer() const {
    El e=*this;
    std::swap(e.a,e.b);
    if (boog) { e.h0=h0+dh; e.dh=-dh; }
    e.om=!om;
    return e;
}
El lijnstuk(Q a,Q b) { El e; e.a=a; e.b=b; return e; }
El cirkelboog(Q c,double r,Q a,Q b,int zin) {
    El e;
    e.boog=true; e.a=a; e.b=b; e.c=c; e.r=r;
    e.h0=hoek(a-c);
    if (lengte(a-b)<=1e-14*(1+r)) { e.dh=zin*2*pi; return e; }
    double d=hoek(b-c)-e.h0;
    if (zin>0) { while (d<=0) d+=2*pi; while (d>2*pi) d-=2*pi; }
    else { while (d>=0) d-=2*pi; while (d<-2*pi) d+=2*pi; }
    e.dh=d;
    return e;
}
double afstand(const El& e,Q q) {
    double t=e.param(q);
    if (!e.boog) return lengte(q-e.punt(std::clamp(t,0.,1.)));
    if (t>=0 && t<=1) return std::abs(lengte(q-e.c)-e.r);
    return std::min(lengte(q-e.a),lengte(q-e.b));
}
bool binnen(const std::vector<Lus>& lussen,Q x) {
    double som=0;
    auto koorde=[&](Q p,Q q) { return wis::atan2(kruis(p-x,q-x),dot(p-x,q-x)); };
    for (auto& l:lussen) for (auto& e:l) {
        if (!e.boog) { som+=koorde(e.a,e.b); continue; }
        int k=std::max(1,int(std::ceil(std::abs(e.dh)/(pi/2))));
        Q p=e.a;
        for (int i=1;i<=k;++i) {
            Q q=i==k?e.b:e.punt(double(i)/k);
            double h=koorde(p,q);
            if (lengte(x-e.c)<e.r) {
                double sx=kruis(q-p,x-p),sc=kruis(q-p,e.c-p);
                if (sx*sc<0) h+=e.dh>0?2*pi:-2*pi;
            }
            som+=h;
            p=q;
        }
    }
    return std::abs(std::round(som/(2*pi)))>0;
}
double randafstand(const std::vector<Lus>& lussen,Q x) {
    double d=1e300;
    for (auto& l:lussen) for (auto& e:l) d=std::min(d,afstand(e,x));
    return d;
}
double oppervlak(const Lus& l) {
    double s=0;
    for (auto& e:l) {
        s+=kruis(e.a,e.b)/2;
        if (e.boog) s+=e.r*e.r/2*(e.dh-wis::sin(e.dh));
    }
    return s;
}

void snijpunten(const El& A,const El& B,std::vector<Snij>& uit,double tol,bool onbegrensd) {
    const double la=std::max(A.lengte(),1e-300),lb=std::max(B.lengte(),1e-300);
    auto voeg=[&](Q p) {
        // Een eindpunt binnen tol: neem het eindpunt zelf (een naad tussen twee kandidaten).
        for (Q e:{A.a,A.b,B.a,B.b}) if (lengte(p-e)<=tol) { p=e; break; }
        double ta=A.param(p),tb=B.param(p);
        if (!onbegrensd) {
            if (ta<-tol/la || ta>1+tol/la || tb<-tol/lb || tb>1+tol/lb) return;
            ta=std::clamp(ta,0.,1.); tb=std::clamp(tb,0.,1.);
            if (lengte(p-A.a)<=tol) ta=0;
            if (lengte(p-A.b)<=tol && !(A.boog && std::abs(A.dh)>2*pi-1e-12)) ta=1;
            if (lengte(p-B.a)<=tol) tb=0;
            if (lengte(p-B.b)<=tol && !(B.boog && std::abs(B.dh)>2*pi-1e-12)) tb=1;
        }
        uit.push_back({ta,tb,p});
    };
    if (!A.boog && !B.boog) {
        Q d1=A.b-A.a,d2=B.b-B.a;
        double den=kruis(d1,d2);
        if (std::abs(den)>1e-13*la*lb) {
            Q w=B.a-A.a;
            double t=kruis(w,d2)/den;
            voeg(A.a+d1*t);
            return;
        }
        if (std::abs(kruis(B.a-A.a,d1))/la>tol) return;
        for (Q p:{A.a,A.b,B.a,B.b}) voeg(p);
        return;
    }
    if (A.boog!=B.boog) {
        const El& L=A.boog?B:A;
        const El& C=A.boog?A:B;
        Q d=L.b-L.a;
        double l=lengte(d);
        Q u=d*(1/l);
        double s0=dot(C.c-L.a,u),h=kruis(u,C.c-L.a);
        Q f=L.a+u*s0;
        if (std::abs(h)>C.r+tol) return;
        double w2=C.r*C.r-h*h;
        if (std::abs(std::abs(h)-C.r)<=tol || w2<=0) { voeg(f); return; }
        double w=std::sqrt(w2);
        voeg(f-u*w);
        voeg(f+u*w);
        return;
    }
    Q dc=B.c-A.c;
    double D=lengte(dc);
    if (D<=tol) {
        if (std::abs(A.r-B.r)>tol) return;
        for (Q p:{A.a,A.b,B.a,B.b}) voeg(p);
        return;
    }
    if (D>A.r+B.r+tol || D<std::abs(A.r-B.r)-tol) return;
    double x=(D*D+A.r*A.r-B.r*B.r)/(2*D),h2=A.r*A.r-x*x;
    Q basis=A.c+dc*(x/D);
    if (h2<=tol*tol) { voeg(basis); return; }
    double h=std::sqrt(h2);
    Q n{-dc.y/D,dc.x/D};
    voeg(basis-n*h);
    voeg(basis+n*h);
}

int proef_klasse(const std::function<bool(Q)>& in,const El& e,double t0,double t1,double proef) {
    const double tm=(t0+t1)/2;
    proef=std::min(proef,1e-3*e.lengte()*(t1-t0));
    Q m=e.punt(tm),t=e.raak(tm),nu{-t.y,t.x};
    bool L=in(m+nu*proef),R=in(m-nu*proef);
    return L==R?0:L?1:-1;
}
std::vector<El> orden(const std::vector<El>& rauw,const std::function<bool(Q)>& in,double tol,double proef) {
    return orden(rauw,[&](const El& e,double t0,double t1) { return proef_klasse(in,e,t0,t1,proef); },tol);
}
std::vector<El> orden(const std::vector<El>& rauw,const Klasse& klasse,double tol) {
    struct Sp { double t; Q p; };
    const std::size_t n=rauw.size();
    std::vector<std::vector<Sp>> sp(n);
    for (std::size_t i=0;i<n;++i) { sp[i].push_back({0,rauw[i].a}); sp[i].push_back({1,rauw[i].b}); }
    std::vector<Snij> s;
    for (std::size_t i=0;i<n;++i) for (std::size_t j=i+1;j<n;++j) {
        s.clear();
        snijpunten(rauw[i],rauw[j],s,tol);
        for (auto& x:s) { sp[i].push_back({x.ta,x.p}); sp[j].push_back({x.tb,x.p}); }
    }
    std::vector<El> uit;
    for (std::size_t i=0;i<n;++i) {
        const El& e=rauw[i];
        const double len=e.lengte();
        if (len<=tol) continue;
        auto& v=sp[i];
        std::stable_sort(v.begin(),v.end(),[](const Sp& x,const Sp& y) { return x.t<y.t; });
        std::vector<Sp> w;
        for (auto& x:v) {
            if (!w.empty() && (x.t-w.back().t)*len<=tol) {
                if (x.t==1) w.back()=x; // het eindpunt wint
                continue;
            }
            w.push_back(x);
        }
        for (std::size_t k=0;k+1<w.size();++k) {
            const double t0=w[k].t,t1=w[k+1].t;
            if ((t1-t0)*len<=tol) continue;
            El d=e;
            d.a=w[k].p; d.b=w[k+1].p;
            if (e.boog) { d.h0=e.h0+e.dh*t0; d.dh=e.dh*(t1-t0); }
            int z=klasse(e,t0,t1);
            if (z) uit.push_back(z>0?d:d.keer());
        }
    }
    // Dubbele stukken (samenvallende kandidaten) eenmaal; twee tegengestelde samenvallende stukken
    // begrenzen niets (een gebied zonder dikte) en vallen beide weg.
    std::vector<El> enkel;
    std::vector<char> weg;
    for (auto& e:uit) {
        bool dubbel=false;
        for (std::size_t k=0;k<enkel.size() && !dubbel;++k) {
            const El& f=enkel[k];
            if (lengte(e.punt(.5)-f.punt(.5))>tol) continue;
            if (lengte(e.a-f.a)<=tol && lengte(e.b-f.b)<=tol) dubbel=true;
            else if (lengte(e.a-f.b)<=tol && lengte(e.b-f.a)<=tol) { dubbel=true; weg[k]=1; }
        }
        if (!dubbel) { enkel.push_back(e); weg.push_back(0); }
    }
    std::vector<El> rest;
    for (std::size_t k=0;k<enkel.size();++k) if (!weg[k]) rest.push_back(enkel[k]);
    return rest;
}

std::vector<Lus> lussen(std::vector<El> s,double tol) {
    std::vector<Lus> uit;
    std::vector<char> gebruikt(s.size(),0);
    for (std::size_t i=0;i<s.size();++i) {
        if (gebruikt[i]) continue;
        gebruikt[i]=1;
        Lus l{s[i]};
        const Q begin=s[i].a;
        for (std::size_t stap=0;;++stap) {
            eis(stap<=s.size(),"offset: lus in de doorsnede sluit niet");
            Q eind=l.back().b;
            if (lengte(eind-begin)<=tol) break;
            Q terug=l.back().raak(1)*-1.;
            const double ht=hoek(terug);
            int beste=-1;
            double draai=1e300;
            for (std::size_t j=0;j<s.size();++j) {
                if (gebruikt[j] || lengte(s[j].a-eind)>tol) continue;
                double d=ht-hoek(s[j].raak(0));
                while (d<=1e-12) d+=2*pi;
                while (d>2*pi+1e-12) d-=2*pi;
                if (d<draai) { draai=d; beste=int(j); }
            }
            eis(beste>=0,"offset: open lus in de doorsnede");
            gebruikt[beste]=1;
            l.push_back(s[beste]);
        }
        uit.push_back(std::move(l));
    }
    return uit;
}

std::vector<El> splits(const El& e,const std::vector<Q>& punten,double tol) {
    const double len=e.lengte();
    std::vector<std::pair<double,Q>> t;
    for (Q p:punten) {
        if (lengte(p-e.a)<=tol || lengte(p-e.b)<=tol || afstand(e,p)>tol) continue;
        double s=e.param(p);
        if (s*len<=tol || (1-s)*len<=tol) continue;
        t.push_back({s,p});
    }
    if (t.empty()) return {e};
    std::stable_sort(t.begin(),t.end(),[](auto& x,auto& y) { return x.first<y.first; });
    std::vector<El> uit;
    double t0=0;
    Q p0=e.a;
    for (auto& [s,p]:t) {
        if ((s-t0)*len<=tol) continue;
        El d=e; d.a=p0; d.b=p;
        if (e.boog) { d.h0=e.h0+e.dh*t0; d.dh=e.dh*(s-t0); }
        uit.push_back(d);
        t0=s; p0=p;
    }
    El d=e; d.a=p0;
    if (e.boog) { d.h0=e.h0+e.dh*t0; d.dh=e.dh*(1-t0); }
    uit.push_back(d);
    return uit;
}
}
