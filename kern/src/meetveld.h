#pragma once
// Randintegralen over vlak, cilinder, kegel en bol met schijfgetallen: flux en momenten.
#include "randintegraal.h"

// Alle berekeningen in deze kaart gebruiken de naar buiten begrensde
// schijven van de snijrand. Compileer met /fp:strict.
namespace wkern::vrij::rand {
inline S pi() {
    static const S p=van(algebra::inhoud::cilinder(1,1,192));
    return p;
}
inline S getal(const algebra::Breuk& q) { return van(algebra::inhoud::grenzen(q)); }
inline S ree(const algebra::Reeel& x) { return van(algebra::inhoud::grenzen(x,200)); }
inline S kw(S a) { return a*a; }
inline S lengte(const V& p) { return wortel(in(p,p)); }
inline V radiaal(const V& p,const V& w) { return p-w*in(w,p); }

// Gerichte oppervlakte, flux van X, die van X_i X en die van X_i X_j X.
// De delers uit de divergentiestelling zijn resp. 3, 4 en 5.
struct Som {
    S a,v;
    V m{};
    std::array<V,3> q{};
    Som operator+(const Som& b) const {
        Som t{a+b.a,v+b.v,m+b.m};
        for (int i=0;i<3;++i) t.q[i]=q[i]+b.q[i];
        return t;
    }
    Som operator*(S s) const {
        Som t{a*s,v*s,m*s};
        for (int i=0;i<3;++i) t.q[i]=q[i]*s;
        return t;
    }
    double norm() const {
        double n=std::max(a.norm(),v.norm());
        for (int i=0;i<3;++i) {
            n=std::max(n,m[i].norm());
            for (auto k:q[i]) n=std::max(n,k.norm());
        }
        return n;
    }
    Som ruim(double r) const {
        Som t=*this;
        t.a=a.ruim(r); t.v=v.ruim(r);
        for (int i=0;i<3;++i) {
            t.m[i]=m[i].ruim(r);
            for (int j=0;j<3;++j) t.q[i][j]=q[i][j].ruim(r);
        }
        return t;
    }
};

inline Som monsterflux(S a,S v,const V& p) {
    Som s{a,v,p*v};
    for (int i=0;i<3;++i) s.q[i]=s.m*p[i];
    return s;
}

// Integreer over de waaier van c naar de gerichte rand op een vlak.
// Bij een rechte zijde zijn de barycentrische momenten direct bekend.
inline Som driehoek(const V& c,const V& p,const V& q,const V& w) {
    S a=in(w,kruis(p-c,q-c))*.5,v=a*in(c,w);
    V u=c+p+q;
    Som s{a,v,u*(v/3)};
    for (int i=0;i<3;++i)
        s.q[i]=(u*u[i]+c*c[i]+p*p[i]+q*q[i])*(v/12);
    return s;
}

// Voor kegel en bol is (X-C).n constant, resp. nul en r. Voor een
// homogene f van graad k geldt curl(f C×X) = (k+2)f C - X (C.grad f).
// Daarmee volgt de flux van f X recursief uit de rand en het oppervlak.
// Op de eenheidsbol geven de eerste twee sferische harmonischen
// integraal n = N en integraal nn' = (A I + n N' + N n') / 3 onder
// het randintegraalteken, met N = (X-C)×dX/2.
inline Som rondveld(const V& c,const V& x,const V& dx,S a,S r=0) {
    V u=x-c,N=kruis(u,dx)*.5;
    S b=in(c,kruis(x,dx));
    Som s{a,b*.5+r*a};
    s.m=(x*b+c*s.v)*(S(1)/3)+(c*a+N*r)*r;
    for (int i=0;i<3;++i) {
        s.q[i]=(x*(x[i]*b)+s.m*c[i]+c*s.m[i])*.25
               +(c*(a*c[i])+(c*N[i]+N*c[i])*r
                 +(as(i)*(a*r)+u*N[i]+N*u[i])*(r/3))*r;
    }
    return s;
}

// Vlak, cilinder, kegel en bol delen dezelfde gerichte randparameter.
// Op de cilinder is -z r dθ een primitieve. Op de kegel verdwijnt
// de schijnbare pool van dθ door r² al vóór het integreren.
struct Veld {
    Vorm soort;
    V p,w; // punt op vlak, aspunt, top of bolmiddelpunt en eenheidsas
    S r,k; // straal of getekende radiale helling
    V pool{};
    Som operator()(const V& x,const V& dx) const {
        V u=x-p;
        if (soort==Vorm::bol) {
            S a=-r*in(pool,kruis(u,dx))/(r-in(pool,u));
            return rondveld(p,x,dx,a,r);
        }
        auto det=in(w,kruis(u,dx));
        if (soort==Vorm::kegel)
            return rondveld(p,x,dx,-det*wortel(1+k*k)/(2*k));
        if (soort==Vorm::box) {
            S a=det*.5,v=a*in(p,w);
            Som s{a,v,(p+u*(S(2)/3))*v};
            for (int i=0;i<3;++i)
                s.q[i]=(p*p[i]+(p*u[i]+u*p[i])*(S(2)/3)+u*(u[i]*.5))*v;
            return s;
        }
        S z=in(w,u),a=-z*det/r;
        V e=u-w*z,h=w*z,mid=x-h*.5;
        S v=a*(r+in(p,e)/r);
        Som s=monsterflux(a,v,mid);
        for (int i=0;i<3;++i) s.q[i]=s.q[i]+h*(h[i]*v/12);
        return s;
    }
};

// Cirkelboog in een rechtshandig assenpaar. Neem tan(hoek/2) als
// parameter. De aanroepende code splitst voor de antipode.
template<class F> Som boog(V a,V b,const F& f,bool fijn,int diepte=0) {
    auto c=in(a,b);
    auto v=b-a*c;
    if (c.h<-.25) {
        if (diepte>4) throw NietOndersteund("onbepaalde boogzin");
        auto m=een(a+b);
        return boog(a,m,f,fijn,diepte+1)+boog(m,b,f,fijn,diepte+1);
    }
    // v/(1+c) heeft lengte tan(hoek/2). Dit werkt ook bij heel
    // kleine hoeken, zonder de aftrekking 1-c.
    v=v*(1/(1+c));
    auto r=in(v,v);
    return integraal([&](S u) {
        auto y=r*u*u,inv=1/(1+y);
        auto p=(a*(1-y)+v*(2*u))*inv;
        auto dp=(v*(1-y)-a*(2*r*u))*(2*inv*inv);
        return f(p,dp);
    },fijn);
}

inline Som hele_bol(V c,S r,int zin) {
    return rondveld(c,c,{},4*pi()*r*r*zin,r);
}
}
