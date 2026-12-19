// Splineroute: net, kwadratuur en toetsen voor vormen met kubische splines.
#include "instructie.h"
#include "spline11.h"

namespace wkern::spline11 {

Id punt(Net& net,V p) {
    Id i=Id(net.monsters.size());
    net.monsters.push_back({1000*p.x,1000*p.y,1000*p.z});
    return i;
}

void driehoek(Net& net,Id a,Id b,Id c) {
    if (a!=b && b!=c && c!=a) net.driehoeken.push_back({a,b,c});
}

void vierhoek(Net& net,Id a,Id b,Id c,Id d) {
    driehoek(net,a,b,c);
    driehoek(net,a,c,d);
}

void verbind(Net& net,const Ring& onder,const Ring& boven) {
    eis(onder.size()==boven.size() && onder.size()>=3,"ongelijke ringen");
    for (std::size_t i=0;i<onder.size();++i) {
        auto j=(i+1)%onder.size();
        vierhoek(net,onder[i],onder[j],boven[j],boven[i]);
    }
}

void waaier(Net& net,const Ring& rand,Id midden,bool keer) {
    for (std::size_t i=0;i<rand.size();++i) {
        Id a=rand[i],b=rand[(i+1)%rand.size()];
        if (keer) std::swap(a,b);
        driehoek(net,midden,a,b);
    }
}

namespace {
V casteljau(V* q,int n,double t) {
    while (--n>0) for (int i=0;i<n;++i) q[i]=(1-t)*q[i]+t*q[i+1];
    return q[0];
}

struct Knoop { double x,w; };
constexpr Knoop gl8[]={
    {0.18343464249564980,0.36268378337836198},{0.52553240991632899,0.31370664587788729},
    {0.79666647741362674,0.22238103445337447},{0.96028985649753623,0.10122853629037626}
};
constexpr Knoop gl16[]={
    {0.09501250983763744,0.18945061045506850},{0.28160355077925891,0.18260341504492359},
    {0.45801677765722739,0.16915651939500254},{0.61787624440264375,0.14959598881657673},
    {0.75540440835500303,0.12462897125553387},{0.86563120238783174,0.09515851168249278},
    {0.94457502307323258,0.06225352393864789},{0.98940093499164993,0.02715245941175409}
};

// Iedere aanroep betreft één glad stuk. De aanroeper splitst vooraf bij
// knopen, wisselingen van drager en verticale raaklijnen. De absolute
// tolerantie gaat bij halvering voor de helft naar elk kind.
double som(const std::function<double(double)>& f,double a,double b,double tol,int diepte) {
    const double m=(a+b)/2,h=(b-a)/2;
    auto gauss=[&](const auto& regel) {
        double s=0;
        for (auto k:regel) s+=k.w*(f(m-h*k.x)+f(m+h*k.x));
        return s*h;
    };
    const double laag=gauss(gl8),hoog=gauss(gl16);
    eis(std::isfinite(laag) && std::isfinite(hoog),"ongeldige integrand");
    if (instr::abs(laag-hoog)<=tol+1e-13*instr::abs(hoog)) return hoog;
    eis(diepte>0 && m!=a && m!=b,"kwadratuur convergeert onvoldoende");
    return som(f,a,m,tol/2,diepte-1)+som(f,m,b,tol/2,diepte-1);
}
}

double integraal(const std::function<double(double)>& f,double a,double b,double tol) {
    return a==b ? 0 : som(f,a,b,tol,20);
}

V bezier(const std::vector<V>& p,double t) {
    eis(!p.empty() && p.size()<=5,"onbekende Béziergraad");
    V q[5];
    std::copy(p.begin(),p.end(),q);
    return casteljau(q,int(p.size()),t);
}

V afgeleide(const std::vector<V>& p,double t) {
    eis(p.size()>=2 && p.size()<=5,"onbekende Béziergraad");
    V q[4];
    int n=int(p.size())-1;
    for (int i=0;i<n;++i) q[i]=n*(p[i+1]-p[i]);
    return casteljau(q,n,t);
}

Resultaat bouw(const Opdracht& o) {
    const auto& r=o.maten;
    Resultaat m;
    try {
        if (o.soort=="prisma") m=prisma(r);
        else if (o.soort=="verdik_y" || o.soort=="g2_y") m=langs_y(r,o.soort=="g2_y");
        else throw NietOndersteund("onbekende splinebewerking");
    } catch (const std::out_of_range&) {
        throw NietOndersteund("ontbrekende maten in splineopdracht");
    }
    // Marge op de relatieve stopdrempel voor de kwadratuur, de
    // berekening van de integrand en de samenstelling van de stukken.
    if (m.fout==0) m.fout=2e-12*m.oppervlakte;
    eis(m.inhoud>0 && m.oppervlakte>0 && std::isfinite(m.inhoud) &&
        std::isfinite(m.oppervlakte) && m.fout>=0 && m.fout<=1e-8*m.oppervlakte,
        "ongeldige meting van vrije vorm");
    return m;
}

} // namespace wkern::spline11
