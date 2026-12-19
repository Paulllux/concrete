#pragma once
// Lokale snijkaart: vectoren met schijfgetallen en de parametrisatie van snijtakken.
#include "snijrand.h"
#include "randnet.h"
#include "randpoly.h"
#include <memory_resource>

namespace wkern::vrij {
namespace rand {
using V=std::array<S,3>;
using G=algebra::inhoud::Grenzen;
V operator+(V,const V&);
V operator-(V,const V&);
V operator*(V,S);
S in(const V&,const V&);
V kruis(const V&,const V&);
V een(V);
V as(int);
V dwars(const V&);
bool nul(const V&);
V vector(const Punt&);
Monster6 monster(const V&);
S van(const G&);
struct D {
    Vorm vorm;
    Id op;
    std::string naam;
    V p,w;
    S r,h,k;
    V pool{};
    double span=4;
    bool gedeeld=false;
    bool mantel() const { return vorm==Vorm::cyl || vorm==Vorm::kegel; }
    S f(const V& x) const {
        auto u=x-p;
        auto z=in(w,u);
        if (vorm==Vorm::box) return z;
        if (vorm==Vorm::bol) return in(u,u)-r*r;
        auto rho=r+k*z;
        return in(u,u)-z*z-rho*rho;
    }
    V normaal(const V& x) const {
        if (vorm==Vorm::box) return w;
        auto u=x-p;
        if (vorm==Vorm::bol) return u;
        auto z=in(u,w);
        return u-w*(z+k*(r+k*z));
    }
};

struct Kwadratisch {
    P a,b,c; // a y² + 2 b y + c = 0
    P disc() const { return b*b-a*c; }
    P snij(const Kwadratisch& q) const {
        if (q.a.nul() && q.b.nul()) return q.c;
        auto t=b*q.c-c*q.b;
        if (a.nul() && q.a.nul()) return t;
        if (q.a.nul()) return a*q.c*q.c-q.b*t*4;
        if (a.nul()) return q.a*c*c+b*t*4;
        auto u=a*q.c-c*q.a;
        auto v=a*q.b-b*q.a;
        if (v.nul()) return u;
        return u*u-v*t*4;
    }
};
using VecP=std::array<P,3>;
P dot(const VecP&,const V&);
P dot(const VecP&,const VecP&);
struct Kaart {
    VecP p,v;
    P d;
    bool lijn=false;
    // X=(p(t)+y v(t))/d(t). Bij een lijn of cirkel is y=0.
    Kwadratisch beperk(const D& a) const {
        VecP x;
        for (int j=0;j<3;++j) x[j]=p[j]-d*a.p[j];
        auto z=dot(x,a.w),w=dot(v,a.w);
        if (a.vorm==Vorm::box) return {P{},w*.5,z};
        auto r=d*a.r+z*a.k,u=w*a.k;
        if (a.vorm==Vorm::bol) return {dot(v,v),dot(x,v),dot(x,x)-r*r};
        return {dot(v,v)-w*w-u*u,dot(x,v)-z*w-r*u,dot(x,x)-z*z-r*r};
    }
};
struct Tak {
    Kaart kaart;
    Kwadratisch f;
    P disc;
    bool hoogte=false, lineair=false;
    // Een tweede schrijfwijze voor de begrensde tak bij a=0 voorkomt
    // verlies van cijfers en een kunstmatige pool in de integraal.
    S y(S t,int z,S w) const {
        S b=f.b(t);
        if (lineair) return -f.c(t)/(2*b);
        S a=f.a(t),d=b+w*z;
        if (d.marge()>0 && (b.h*z>=0 || !a.teken())) return -f.c(t)/d;
        return (w*z-b)/a;
    }
    V punt(S t,int z,bool keer=false) const {
        S u;
        if (hoogte) u=y(t,z,keer || lineair ? S{} : wortel(disc(t)));
        V p;
        auto d=1/kaart.d(t);
        for (int j=0;j<3;++j) p[j]=(kaart.p[j](t)+u*kaart.v[j](t))*d;
        return p;
    }
};
struct Grens {
    S t;
    bool keer=false;
};
struct Boog {
    std::shared_ptr<const Tak> tak;
    Grens l,h;
    int z;
    Id a,b;
    int richting;
};
struct Vormdeel {
    Soort soort;
    Id begin,eind;
};
struct Model {
    std::vector<D> d;
    std::vector<Vormdeel> ops;
    std::vector<Id> bron;
    std::vector<int> zin;
    S schaal;
    V oorsprong;
    bool materiaal(const std::pmr::vector<int>& teken,Id a,int x,Id b,int y) const {
        bool m=false;
        for (auto& o:ops) {
            bool binnen=true;
            for (Id j=o.begin;j<o.eind;++j) {
                Id i=bron[j];
                if ((i==a ? x : i==b ? y : teken[i])*zin[j]>0) { binnen=false; break; }
            }
            if (o.soort==Soort::min) m=m&&!binnen;
            else if (o.soort==Soort::snij) m=m&&binnen;
            else m=m||binnen;
        }
        return m;
    }
};

}
struct Snijgrens {
    rand::Model model;
    std::vector<rand::Boog> bogen;
    std::vector<rand::V> knopen;
    std::vector<int> omlopen;
};
}

