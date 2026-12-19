// Ringtorus gesneden door een scheef vlak door het middelpunt: exacte B-rep, inhoud en net.
#include "ringsnede.h"
#include "draaiblok.h"
#include "netinstelling.h"
#include "snijkaart.h"
#include <algorithm>
#include <cmath>
#include "wis.h"

namespace wkern::vrij {
namespace {
using rand::S;

S verschil(const Ringsnede& s) {
    S h=s.R*s.sinus;
    return (s.r-h)*(s.r+h);
}

// De omhullende bol met straal R+r sluit de vijf andere bakzijden uit.
// Het bovenvlak z=0 draait om y. Gebruik de decimale hoek met bewezen
// grenzen. Vlak bij de dubbele raking kan binary64 de kant verwisselen.
bool herken(const Bewerking& t,const Bewerking& bak,Ringsnede& s) {
    if (t.vorm!=Vorm::torus || t.hoek!=Punt{} || t.draai || t.plaats || t.fijn ||
        t.straal<=t.eindstraal || t.eindstraal<=0 ||
        vergelijk(Geheel(t.hoeken[1])-t.hoeken[0],360000) ||
        bak.vorm!=Vorm::box || !bak.draai || bak.plaats || bak.fijn ||
        t.eenheid<=0 || bak.eenheid!=t.eenheid) return false;
    auto maat=Geheel(t.straal)+t.eindstraal;
    for (int i=0;i<3;++i) {
        auto l=Geheel(bak.hoek[i]),h=l+bak.maten[i];
        if (vergelijk(l,-maat)>=0 || (i==2 ? h.teken()!=0 : vergelijk(h,maat)<=0)) return false;
    }
    auto m=beweging(*bak.draai,t.eenheid,224);
    for (int j:{1,3,4,6,7,9,11}) if (m[j].laag.teken() || m[j].hoog.teken()) return false;
    if (vergelijk(m[5].laag,m[5].noemer) || vergelijk(m[5].hoog,m[5].noemer)) return false;
    s.plaatsing=*bak.draai;
    s.R=rand::getal(s.groot=t.straal);
    s.r=rand::getal(s.klein=t.eindstraal);
    s.cosinus=rand::van(m[0]);
    s.sinus=rand::van(m[8]);
    return s.cosinus.teken()==1 && s.sinus.teken()==1 && verschil(s).teken()==1;
}

// In de vlakbasis schrijft de torusvergelijking bij een poolhoek met
// cosinus u en straal t als (t²-(R²-r²))² = 4 t² (r²-R² sin²(alpha) u²).
// Het rechterlid is strikt positief bij t>0, ook voor u=±1. De twee
// positieve oplossingen zijn dus overal verschillend. Knip beide
// lussen op de vier assen. Het vlak loopt buiten linksom, binnen rechtsom.
void begrens(BRep& b,Ringsnede& s) {
    b.schillen.push_back({{0,1}});
    for (Id j=0;j<2;++j) {
        Drager d{-1,0};
        d.definitie=j;
        b.vlakken.push_back({d,1,0,{2*j,2*j+1}});
    }
    b.lussen={{1,0},{9,0},{0,1},{8,1}};
    constexpr int u[]={1,0,-1,0},v[]={0,1,0,-1};
    for (Id j=0;j<8;++j) {
        const Id k=j/4,a=4*k+(j+(k?3:1))%4,c=4*k+(j+(k?1:3))%4;
        s.knopen[j]={u[j%4],v[j%4],k?-1:1};
        b.ribben.push_back({j,a,2*j,2*j+1,{-1}});
        b.halfribben.push_back({j,2*a,2*j+1,2+k,j});
        b.halfribben.push_back({a,2*c+1,2*j,k,j});
    }
}

// Bij vaste azimut is de snede van het materiaal een afgeknotte
// meridiaanschijf. De twee uiteinden van de cirkelboog vormen tevens
// de grenzen van de vlakke strook. De kleine radicand bij de x-as
// wordt als som van twee positieve bijdragen berekend.
Net ringnet(const BRep& b) {
    const auto& g=*b.vrij;
    const auto& s=*g.ringsnede;
    const double R=s.R.h,r=s.r.h,c=s.cosinus.h,h=s.sinus.h;
    const double q=verschil(s).h,delta=(R-r)*(R+r),pi=pi_d;
    auto aantal=[&](double maat,double laag,double hoog) {
        return Id(std::clamp(std::ceil(pi*std::sqrt(maat/(1600.*g.eenheid))*.25),laag,hoog))*4;
    };
    const Id n=aantal(R+r,detail::netminimum(16.,32.),128);
    const Id m=aantal(r,detail::netminimum(8.,16.),64);
    Net net;
    std::vector<Id> begin;
    for (Id j=0;j<n;++j) {
        begin.push_back(Id(net.monsters.size()));
        double x=wis::cos(2*pi*j/n),y=wis::sin(2*pi*j/n);
        if (j%(n/2)==0) y=0;
        if (j%(n/2)==n/4) x=0;
        const double t=h*x,a2=c*c+t*t,a=std::sqrt(a2);
        const double d=std::sqrt(q+delta*(h*y)*(h*y)),hoek=wis::atan2(d,-R*t);
        // De sluitkoorde ligt in de kap. Eén tussenmonster blijft nodig
        // om de meridiaan en de kap een eigen triangulatie te geven.
        Id k=std::max(Id(2),Id(std::ceil(m*hoek/pi)));
        for (Id i=0;i<=k;++i) {
            double rho,z;
            if (i==0 || i==k) {
                double f=i ? (R*c+d)/a2:delta/(R*c+d);
                rho=c*f; z=t*f;
            } else {
                double w=(2.*i/k-1)*hoek;
                rho=R+(r/a)*(c*wis::sin(w)+t*wis::cos(w));
                z=(r/a)*(t*wis::sin(w)-c*wis::cos(w));
            }
            net.monsters.push_back({x*rho,y*rho,z});
        }
    }
    begin.push_back(Id(net.monsters.size()));
    for (Id j=0;j<n;++j) {
        Id l=begin[j],a=begin[j+1]-1-l,k=(j+1)%n,u=begin[k],d=begin[k+1]-1-u;
        Id i=0,v=0;
        while (i<a || v<d) {
            if ((2*i+1)*d < (2*v+1)*a) {
                net.driehoeken.push_back({l+i,u+v,l+i+1});
                ++i;
            } else {
                net.driehoeken.push_back({l+i,u+v,u+v+1});
                ++v;
            }
        }
        net.driehoeken.push_back({l+a,u+d,u});
        net.driehoeken.push_back({l+a,u,l});
    }
    return net;
}
}

std::optional<BRep> ringsnede(const std::vector<Bewerking>& ops) {
    if (ops.size()!=2 || ops[0].soort!=Soort::basis ||
        (ops[1].soort!=Soort::snij && ops[1].soort!=Soort::doorsnede)) return {};
    auto i=ops[0].vorm==Vorm::torus?0:1;
    auto s=std::make_shared<Ringsnede>();
    if (!herken(ops[i],ops[1-i],*s)) return {};
    BRep b;
    b.vrij=std::make_shared<Geometrie>();
    auto& g=*b.vrij;
    g.eenheid=ops[i].eenheid;
    begrens(b,*s);
    g.ringsnede=s;
    g.net=ringnet;
    // Puntspiegeling in de oorsprong verwisselt de twee helften.
    g.bereken=[s](std::size_t bits) { return algebra::inhoud::torus(s->groot,s->klein,bits)/2; };
    return b;
}

std::size_t ringknopen(const BRep& b) { return b.vrij->ringsnede->knopen.size(); }

std::string toets_ringsnede(const BRep& b) {
    const auto& s=*b.vrij->ringsnede;
    if (s.groot<=s.klein || s.klein<=0 || verschil(s).teken()!=1 ||
        s.cosinus.teken()!=1 || s.sinus.teken()!=1) return "onbesliste tak van ringsnede";
    if (b.schillen.size()!=1 || b.schillen[0].holte || b.schillen[0].vlakken!=std::vector<Id>{0,1} ||
        b.vlakken.size()!=2 || b.lussen.size()!=4 || b.halfribben.size()!=16 || b.ribben.size()!=8)
        return "onvolledige ringsnede";
    std::array<bool,16> gezien{};
    for (Id f=0;f<2;++f) {
        const auto& v=b.vlakken[f];
        if (v.schil || v.zin!=1 || v.drager.definitie!=f || v.lussen.size()!=2)
            return "ongeldig vlak van ringsnede";
        for (Id k=0;k<2;++k) {
            const Id l=v.lussen[k];
            if (l>=4 || b.lussen[l].vlak!=f) return "onbekende lus van ringsnede";
            Id h=b.lussen[l].begin;
            for (int j=0;j<4;++j) {
                if (h>=16 || gezien[h]) return "onderbroken lus van ringsnede";
                gezien[h]=true;
                const auto& t=b.halfribben[h];
                if (t.lus!=l || t.begin>=8 || t.ribbe>=8 || t.tegen>=16 || t.volgende>=16)
                    return "onbekende halfribbe van ringsnede";
                const auto& e=b.ribben[t.ribbe];
                const auto& o=b.halfribben[t.tegen];
                if (o.tegen!=h || o.ribbe!=t.ribbe || o.begin>=8 ||
                    o.begin!=b.halfribben[t.volgende].begin || (f?e.heen:e.terug)!=h ||
                    (f?e.a:e.b)!=t.begin || (f?e.b:e.a)!=o.begin) return "open ringsnede";
                const auto& a=s.knopen[t.begin];
                const auto& c=s.knopen[o.begin];
                int tak=k?-1:1,zin=f?tak:-tak;
                if (a.tak!=tak || c.tak!=tak || a.u*a.u+a.v*a.v!=1 ||
                    c.u!=-zin*a.v || c.v!=zin*a.u) return "verkeerde takvolgorde van ringsnede";
                h=t.volgende;
            }
            if (h!=b.lussen[l].begin) return "onjuiste omloop van ringsnede";
        }
    }
    return {};
}
}
