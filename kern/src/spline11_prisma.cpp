// Prisma op een periodieke kubische spline, eventueel afgerond: net en maten.
#include "instructie.h"
#include "spline11.h"
#include "wis.h"

namespace wkern::spline11 {
namespace {

using Boog=std::vector<V>;
double det(V a,V b) { return a.x*b.y-a.y*b.x; }

// Uniforme periodieke kubiek, één Bézierstuk van knoop i tot knoop i+1.
Boog span(const Boog& p,std::size_t i) {
    const auto n=p.size();
    const V a=p[(i+n-1)%n],b=p[i],c=p[(i+1)%n],d=p[(i+2)%n];
    return {(a+4*b+c)/6,(2*b+c)/3,(b+2*c)/3,(b+4*c+d)/6};
}

// Alternatief voor een stervormige doorsnede. De bovenhelft loopt
// strikt naar links met y>0, de onderhelft is zijn spiegelbeeld. Dit
// laat een zichzelf kruisende stuurveelhoek toe, ook bij een dunne hals.
bool gespiegeld(const Boog& p) {
    const auto n=p.size();
    if (n%2 || p[0].y!=0 || p[n/2].y!=0) return false;
    for (std::size_t i=0;i<n/2;++i) {
        V q=p[(n-i)%n];
        if (p[i].x!=q.x || p[i].y!=-q.y || p[i].x<=p[i+1].x) return false;
        auto b=span(p,i);
        for (int j=0;j<=3;++j) {
            if ((i || j) && (i+1!=n/2 || j!=3) && !(b[j].y>1e-8)) return false;
        }
    }
    return true;
}

// Voldoende voorwaarden voor de hele strook C+sN, N de linkernormaal:
//   det(C,C') > s |C'|  en  s |C''| < |C'|².
// De eerste maakt de poolhoek strikt stijgend, de tweede bewaart de
// richting van de raaklijn en de positieve jacobiaan. De ringen kunnen
// dus ook onderling niet snijden (op vaste hoek daalt de straal met s).
// Bernstein-omhulsels, zo nodig op kortere stukken. Binnen een bewezen
// stuk liggen alle punten in het open halfvlak det(p,d[0])>0.
double ster(const Boog& b,double r,int diepte) {
    V d[3];
    for (int i=0;i<3;++i) d[i]=3*(b[i+1]-b[i]);
    double snel=0,min2=dot(d[0],d[0]),steun=det(b[0],d[0]);
    for (V v:d) {
        snel=std::max(snel,norm(v));
        for (V w:d) min2=std::min(min2,dot(v,w));
        for (V p:b) steun=std::min(steun,det(p,v));
    }
    double versnelling=2*std::max(norm(d[1]-d[0]),norm(d[2]-d[1]));
    if (steun>r*snel+1e-8 && min2>r*versnelling+1e-8)
        return wis::atan2(det(b[0],b[3]),dot(b[0],b[3]));
    eis(diepte>0,"regelmatige enkelvoudige parallelkromme niet bewezen");
    V a=(b[0]+b[1])/2,c=(b[1]+b[2])/2,e=(b[2]+b[3])/2;
    V l=(a+c)/2,h=(c+e)/2,m=(l+h)/2;
    return ster({b[0],a,l,m},r,diepte-1)+ster({m,h,e,b[3]},r,diepte-1);
}

void sluit(Net& net,const Ring& rand,double z,bool spiegel,bool bodem) {
    if (!spiegel) {
        waaier(net,rand,punt(net,{0,0,z}),bodem);
        return;
    }
    auto n=rand.size();
    for (std::size_t i=0;i<n/2;++i) {
        Id a=rand[i],b=rand[i+1],c=rand[n-i-1],d=rand[(n-i)%n];
        if (bodem) vierhoek(net,d,c,b,a);
        else vierhoek(net,a,b,c,d);
    }
}

void prismanet(Net& net,const std::vector<Boog>& stukken,double h,double r,bool rond,bool spiegel) {
    struct Monster { V p,n; };
    std::vector<Monster> omtrek;
    for (auto& b:stukken) for (int j=0;j<128;++j) {
        double t=j/128.;
        V d=afgeleide(b,t);
        omtrek.push_back({bezier(b,t),V{-d.y,d.x,0}/norm(d)});
    }
    auto laag=[&](double z,double s) {
        Ring rand;
        for (auto& a:omtrek) rand.push_back(punt(net,a.p+a.n*s+V{0,0,z}));
        return rand;
    };
    auto bodem=laag(0,0),vorig=laag(h-r,0);
    sluit(net,bodem,0,spiegel,true);
    verbind(net,bodem,vorig);
    if (r>0) {
        const int n=rond?48:1;
        for (int i=1;i<=n;++i) {
            double hoek=pi*i/(2*n);
            Ring rij=i==n?laag(h,r):laag(h-r+r*wis::sin(hoek),r*(1-wis::cos(hoek)));
            verbind(net,vorig,rij);
            vorig.swap(rij);
        }
    }
    sluit(net,vorig,h,spiegel,false);
}
}

void toets_profiel(const std::vector<V>& p) {
    eis(p.size()>=4,"te weinig polen voor periodieke kubiek");
    if (gespiegeld(p)) return;
    double hoek=0;
    for (std::size_t i=0;i<p.size();++i) hoek+=ster(span(p,i),0,10);
    eis(instr::abs(hoek-2*pi)<1e-10,"spline windt niet eenmaal rond de oorsprong");
}

Resultaat prisma(const Recept& maten) {
    const auto& xy=maten.at("periodiek3");
    const auto& hoogte=maten.at("hoogte");
    const bool rond=maten.count("afronding")!=0,schuin=maten.count("afschuining")!=0;
    eis(hoogte.size()==1 && xy.size()%2==0 && xy.size()>=8 && xy.size()<=128 &&
        maten.size()==(rond||schuin?3u:2u),"ongeldige periodieke doorsnede of randbewerking");
    const double h=hoogte[0];
    double r=0;
    if (rond || schuin) {
        auto& d=maten.at(rond?"afronding":"afschuining");
        eis(d.size()==1 && d[0]>0,"ongeldige randmaat");
        r=d[0];
    }
    eis(r<h,"randbewerking bereikt de bodem");
    Boog p;
    for (std::size_t i=0;i<xy.size();i+=2) p.push_back({xy[i],xy[i+1],0});
    bool spiegel=r==0 && gespiegeld(p);
    double hoek=0,vlak=0,l=0;
    std::vector<Boog> stukken;
    for (std::size_t i=0;i<p.size();++i) {
        auto b=span(p,i);
        if (!spiegel) hoek+=ster(b,r,10);
        vlak+=integraal([&](double t) { return det(bezier(b,t),afgeleide(b,t))/2; });
        l+=integraal([&](double t) { return norm(afgeleide(b,t)); });
        stukken.push_back(std::move(b));
    }
    eis(spiegel || instr::abs(hoek-2*pi)<1e-10,"spline windt niet eenmaal rond de oorsprong");
    // De enkelvoudige C²-kromme draait netto 2*pi. Op afstand s zijn
    // lengte en vlakmaat L-2*pi*s en A-s*L+pi*s². Integreer naar z in
    // de randstrook, bij de afronding s=r(1-cos t), z=h-r+r sin t.
    const double j1=r*r*(rond?1-pi/4:0.5),j2=r*r*r*(rond?5./3-pi/2:1./3);
    const double strook=rond?r*(pi*l/2-2*pi*r*(pi/2-1)):instr::sqrt(2.)*r*(l-pi*r);
    Resultaat uit;
    uit.inhoud=h*vlak-j1*l+pi*j2;
    uit.oppervlakte=2*vlak+(h-2*r)*l+pi*r*r+strook;
    uit.vlak=2;
    uit.overig=r>0?2:1;
    prismanet(uit.net,stukken,h,r,rond,spiegel);
    return uit;
}

} // namespace wkern::spline11
