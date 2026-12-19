// Schuine sneden en halve cilinders met afronding of afschuining: maten met elliptische integralen.
#include "model9.h"

namespace wkern::bew {
namespace {

// E(k) is dalend op [0,1). De bestaande AGM-insluiting voor rationale
// moduli volstaat dus ook voor de sinus van de werkelijke snijhoek.
R elliptische_e(const R& k) {
    auto b=k.i.bits;
    auto& t=k.i.c[0];
    auto s=Z(1).schuif(b);
    if (t.l.teken()<=0 || vergelijk(t.h,s)>=0)
        throw NietOndersteund("onbesliste modulus van schuine ellips");
    auto laag=algebra::inhoud::elliptisch(t.h,s,b).E;
    auto hoog=algebra::inhoud::elliptisch(t.l,s,b).E;
    return R(k.i.constante(algebra::inhoud::Grenzen{
        laag.laag*hoog.noemer,hoog.hoog*laag.noemer,laag.noemer*hoog.noemer}));
}
}

bool schuinte9(const Ops& ops,Model& m) {
    if (ops.size()!=3 || ops[0].vorm!="cyl" || ops[1].soort!="snij" || ops[1].vorm!="box" ||
        !ops[1].draai || ops[2].soort!="offset" || ops[2].snij || ops[2].d<=0) return false;
    auto& cil=ops[0];
    if (cil.draai || cil.as<0) return false;
    auto& doos=ops[1];
    auto o=cil.hoek,z=as(cil.as);
    auto r=cil.straal,d=ops[2].d;
    auto u=een(doos.rotas);
    auto hoek=doos.graden*pi()/180;
    auto cs=cos(hoek),sn=sin(hoek);
    P n{},x{};
    R h,s,c;
    bool gevonden=false;
    for (int k=0;k<3;++k) {
        auto e=as(k);
        auto w=e*cs+kruis(u,e)*sn+u*(u[k]*(1-cs));
        for (int zijde:{-1,1}) {
            auto a=w*zijde;
            auto p=dot(a,doos.centrum+doos.schuif-o)+zijde*(doos.hoek[k]-doos.centrum[k])
                +(zijde>0 ? doos.maten[k]:R(0));
            auto dwars=a;
            dwars[cil.as]=0;
            auto lengte=norm(dwars);
            auto uitloop=r*lengte;
            auto boven=cil.lengte*a[cil.as];
            // De maxima van a.X op beide eindschijven sluiten alle
            // overige snijvlakken uit. De actieve snede loopt overal
            // strikt tussen de twee kappen van de invoercilinder.
            if (uitloop<=p && uitloop+boven<=p) continue;
            if (gevonden || lengte<=0 || p<=uitloop || p+uitloop>=boven) return false;
            n=a; s=lengte; c=a[cil.as];
            h=p/c;
            x=-dwars/s;
            gevonden=true;
        }
    }
    if (!gevonden) return false;

    // Tegenoverliggende beschrijvenden hebben gelijke boogsnelheid
    // op de ellips en supplementaire buitenhoeken. De bijdrage aan
    // de totale gemiddelde kromming is pi/4 maal de ellipsomtrek.
    auto p=pi();
    auto v=p*r*r*h;
    auto a=p*r*(2*h+r+r/c);
    auto krom=p*(h+p*r/2+r*elliptische_e(s)/c);
    m.inhoud=v+d*(a+d*(krom+4*p*d/3));
    m.opp=a+d*(2*krom+4*p*d);

    auto y=kruis(z,x);
    auto centrum=o+z*h,top=centrum+n*d,bodem=o-z*d;
    std::array<P,4> radiaal{x,y,-x,-y};
    std::array<P,4> laag,buiten,rand,hoog,kap,voet;
    for (int i=0;i<4;++i) {
        auto& b=radiaal[i];
        laag[i]=bodem+b*r;
        voet[i]=o+b*r;
        buiten[i]=o+b*(r+d);
        rand[i]=centrum+b*r+z*(r*s/c*(i==0?1:i==2?-1:0));
        hoog[i]=rand[i]+b*d;
        kap[i]=rand[i]+n*d;
    }
    Lus onder,boven;
    for (int i=0;i<4;++i) {
        auto j=(i+1)%4;
        onder.push_back(boog(laag[i],bodem));
        boven.push_back(ellips(kap[i],top));
        m.torus({boog(laag[i],bodem),boog(laag[j],voet[j]),boog(buiten[j],o),
                 boog(buiten[i],voet[i])},o,z,r,d);
        m.cilinder({boog(buiten[i],o),buiten[j],ellips(hoog[j],centrum),hoog[i]},o,z,r+d);
        m.rol({ellips(hoog[i],centrum),boog(hoog[j],rand[j]),ellips(kap[j],top),
               boog(kap[i],rand[i])},centrum,n,r,d);
    }
    m.vlak(keer(std::move(onder)));
    m.vlak(std::move(boven));
    return true;
}

namespace {
// T(j,n) = integraal (1-cos q)^j (1-sin q)^n dq voor 0..pi/2.
// Integratie per delen geeft j T(j,0) = (2j-1)T(j-1,0) - 1.
// Terugwaarts rekent dit stabiel, vanuit de zekere bovengrens 2.
// T(j,1) = T(j,0) - 1/(j+1). Voor n>=2 volgt de reductie uit
// (1-sin q)^2 = 2(1-sin q) - cos² q.
using Rij=std::vector<I>;
Rij momenten(int m) {
    Rij a(m+1);
    auto v=R(0).i.constante(algebra::inhoud::Grenzen{0,2,1});
    for (int j=m+192;j>=1;--j) {
        v=(v*Z(j)+Z(1))/Z(2*j-1);
        if (j<=m+1) a[j-1]=v;
    }
    return a;
}

R strookoppervlak(R r,R d1,R d2,bool rond) {
    auto k=(d2-d1)/(pi()*r);
    if (2*std::max(d1,d2)>r || k*k>R(Q(1,64)))
        throw NietOndersteund("te steil of te breed verloop op cirkelrand");
    // d verandert lineair over pi. In een meridiaan is x=1-cos q
    // voor een afronding en x in [0,1] voor een afschuining.
    // Het oppervlakte-element gedeeld door d*r (en bij afschuinen
    // ook door sqrt(2)) is sqrt((1-x*d/r)^2+k^2*f), met
    // f = (1-sin q-cos q)^2 = 2*x*(1-sin q), resp. f = 1/2.
    constexpr int N=18,J=96;
    Rij m;
    auto a=(d1/r).i,b=(d2/r).i,s=R(1).i,p=s;
    for (int j=0;j<J;++j) {
        p=p*b; s=s*a+p;
        m.push_back(r.i*s/Z(j+2)); // gemiddelde van d*(d/r)^j
    }
    I een=R(1).i;
    auto som=rond ? m[0]*(pi().i/2)-m[1]*(pi().i/2-1) : m[0]-m[1]/2;
    Rij vorig,huidig;
    if (rond) {
        vorig=momenten(J+2*N);
        for (int j=0;j<=J+2*N;++j) huidig.push_back(vorig[j]-een/Z(j+1));
    }
    auto factor=een;
    auto kw=k.i*k.i;
    if (!rond) kw=kw/2;
    for (int n=1;n<=N;++n) {
        if (rond && n>1) {
            Rij nieuw;
            for (int j=0;j<=J+2*N-n;++j)
                nieuw.push_back((huidig[j]+vorig[j+1])*2-vorig[j]-vorig[j+2]);
            vorig.swap(huidig); huidig.swap(nieuw);
        }
        factor=factor*kw*Z(3-2*n)/Z(2*n);
        I deel=R(0).i;
        Z binom=1;
        for (int j=0;j<J;++j) {
            auto t=rond ? huidig[j+n]*Z(1).schuif(n) : een/Z(j+1);
            deel=deel+m[j]*t*binom;
            binom=(binom*(j+2*n-1))/(j+1);
        }
        som=som+factor*deel;
    }
    // Voor de alternerende wortelreeks is het argument <= 1/16,
    // dus de staart is <= 2^-76. In (1-x*d/r)^(1-2n) is de
    // termverhouding vanaf j=96 kleiner dan 3/4. Over alle n samen
    // is 4 * som_{n=1..18} binom(94+2n,96) * 2^(-96-6n) < 2^-82.
    // Beide grenzen zijn per eenheid d, voor integratie over q of x.
    auto fout=een.constante(algebra::inhoud::Grenzen{-1,1,Z(1).schuif(75)});
    return pi()*r*(rond?R(1):wortel(2))*(R(som)+R(fout)*2*std::max(d1,d2));
}
}

bool halve9(const Ops& ops,Model& m) {
    if (ops.size()!=3 || ops[0].vorm!="cyl" || ops[0].draai || ops[0].as!=2 ||
        ops[1].soort!="snij" || ops[1].vorm!="box" || ops[1].draai) return false;
    auto& o=ops[2];
    bool rond=o.soort=="afrond";
    if ((!rond && o.soort!="afschuin") || o.randen.size()!=1 || o.verloop.size()!=2) return false;
    auto r=ops[0].straal,h=ops[0].lengte;
    auto p=ops[0].hoek;
    auto a=ops[1].hoek-p,b=a+ops[1].maten;
    if (a[0]!=0 || b[0]<r || a[1]>-r || b[1]<r || a[2]>0 || b[2]<h) return false;
    auto x=p+P{0,-r,h},y=p+P{0,r,h};
    auto& e=o.randen.front();
    for (int j=0;j<3;++j) if (std::min(e[0][j],e[1][j])!=x[j] ||
        std::max(e[0][j],e[1][j])!=(j==0?p[0]+r:y[j])) return false;
    auto i=o.verloop[0],j=o.verloop[1];
    if (i.p==y) std::swap(i,j);
    if (i.p!=x || j.p!=y || i.d1!=i.d2 || j.d1!=j.d2 || !o.punten.empty()) return false;
    auto u=i.d1,v=j.d1;
    if (std::min(u,v)<=0 || std::max(u,v)>=h || u==v) return false;
    auto p2=(u*u+u*v+v*v)/3,p3=(u+v)*(u*u+v*v)/4;
    auto vlak=rond ? 1-pi()/4 : R(Q(1,2));
    auto moment=rond ? R(Q(5,6))-pi()/4 : R(Q(1,6));
    m.inhoud=pi()*(r*r*h/2-r*vlak*p2+moment*p3);
    m.opp=pi()*(r*r+r*h-r*(u+v)+p2/2)+2*r*h-vlak*(u*u+v*v)
          +strookoppervlak(r,u,v,rond);
    halve_huid(m,p,r,h,u,v,rond);
    return true;
}
}
