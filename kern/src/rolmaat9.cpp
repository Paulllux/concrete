// Maten van de rolbolstrook tussen paal en basis, met schijfrekenkunde en Gaussregel.
#include "rol9.h"
#include "randintegraal.h"

// De schijfrekenkunde en de Gaussregel vereisen /fp:strict.
namespace wkern::bew {
namespace {
namespace schijf=vrij::rand;
using schijf::S;
using schijf::Splits;

S naar_schijf(const R& x) {
    auto& t=x.i.c.front();
    return schijf::van({t.l,t.h,Z(1).schuif(x.i.bits)});
}
R naar_reeks(S x) { return R(R(0).i.constante(schijf::bereik(x))); }

struct Bijdrage {
    S opp,inhoud;
    Bijdrage operator+(const Bijdrage& b) const { return {opp+b.opp,inhoud+b.inhoud}; }
    Bijdrage operator*(S s) const { return {opp*s,inhoud*s}; }
    double norm() const { return std::max(opp.norm(),inhoud.norm()); }
    Bijdrage ruim(double e) const { return {opp.ruim(e),inhoud.ruim(e)}; }
};

// Dubbele halvering van asin(q) geeft atan(v). De analytische reeks
// convergeert op de hele complexe schijf. Bij |v|<=1/4 begrenst
// (1/4)^61 / (61*(1-1/16)) de rest na dertig termen.
S buitenhoek(S q,S s) {
    S u=q/(1+s),v=u/(1+wortel(1+u*u));
    if (!(v.norm()<=.25)) throw Splits{};
    static const S halfpi=naar_schijf(pi()/2);
    static const auto coef=[] {
        std::array<S,30> c;
        for (int j=0;j<30;++j) c[j]=S(1)/(2*j+1);
        return c;
    }();
    S x=-v*v,p=coef[29];
    for (int j=28;j>=0;--j) p=coef[j]+x*p;
    return halfpi-4*(p*v).ruim(0x1p-126);
}

struct Rolbaan {
    bool bol;
    S r,R,z0,a,b,y,rho;

    // x,y zijn de horizontale coördinaten t.o.v. de as of het bolcentrum.
    // T is de eenheidsraaklijn in het grondvlak en k de kromming daar.
    Bijdrage strook(S x,S h,S nx,S ny,S tx,S ty,S k) const {
        S g=wortel(R*R-h*h-(bol?x*x:S(0)));
        S dz=-(h*ty+(bol?x*tx:S(0)))/g;
        S ll=1+dz*dz;
        S q=(h*ny+(bol?x*nx:S(0)))/R;
        S s=wortel(1-q*q);
        S gamma=buitenhoek(q,s);
        // De boogrichting U=n cos(beta) + B sin(beta) met
        // B=(w-q*n)/s heeft U'.C'=k cos(beta)+j sin(beta).
        S j=((bol?ll:ty*ty+dz*dz)/R-q*k)/s;
        // Positieve jacobiaan op de hele strook, inclusief de eindbogen.
        if ((ll*ll-r*r*(k*k+j*j)).teken()!=1) throw Splits{};
        S a1=1-q,a2=(gamma-s*q)*.5,a3=a1*a1*(2+q)/3;
        // J_i = integraal sin(beta)^i (|C'|² - r U'.C') d beta.
        S J0=ll*gamma-r*(k*s+j*a1);
        S J1=ll*a1-r*(k*s*s*.5+j*a2);
        S J2=ll*a2-r*(k*s*s*s/3+j*a3);
        S bz=g/(R*s);
        return Bijdrage{J0,bz*((z0+g)*J1-r*bz*J2)}*(1/wortel(ll));
    }

    Bijdrage meet() const {
        Bijdrage uit;
        // Integratie over de grondbooglengte. Op de vier kwartbogen
        // doorloopt t = tan(phi/2) het eenheidsinterval. De integralen
        // hangen niet af van de gekozen doorloopzin.
        for (int sy:{-1,1}) {
            if ((b-a).teken()) {
                uit=uit+schijf::integraal([&](S t) {
                    return strook(a+t*(b-a),y+sy*rho,0,sy,1,0,0);
                },false)*(b-a);
            }
            for (int sx:{-1,1}) {
                uit=uit+schijf::integraal([&](S t) {
                    S d=1/(1+t*t),c=(1-t*t)*d,s=2*t*d;
                    S nx=sx*c,ny=sy*s;
                    auto x=(sx<0?a:b)+rho*nx;
                    return strook(x,y+rho*ny,nx,ny,-sx*s,sy*c,1/rho)*(2*d);
                },false)*rho;
            }
        }
        return uit*r;
    }
};
}

void rolmaat9(const Rol& l,Model& m) {
    R a=l.a-l.c[0],b=l.b-l.c[0],y=l.y-l.c[1];
    auto grens=l.straal-l.s;
    if (l.r<=0 || l.s<=0 || a>b || grens<=0 ||
        (l.bol?std::max(a*a,b*b):R(0))+y*y>=grens*grens)
        throw NietOndersteund("rolstrook tot aan de evenaar");
    Rolbaan baan{l.bol,naar_schijf(l.r),naar_schijf(l.straal+l.r),naar_schijf(l.c[2]),
              naar_schijf(a),naar_schijf(b),naar_schijf(y),naar_schijf(l.s+l.r)};
    if (a!=b && (baan.b-baan.a).teken()!=1)
        throw NietOndersteund("onbesliste lengte van de rolbaan");
    auto som=baan.meet();
    m.opp=m.opp+naar_reeks(som.opp);
    m.inhoud=m.inhoud+naar_reeks(som.inhoud);
}
}
