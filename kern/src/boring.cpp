// Boringen door een blok in de vrije route: gaten, kappen, mantels, inhoud en net.
#include "boring.h"
#include "dozen.h"
#include "vrij.h"
#include "radicaal.h"
#include <algorithm>
#include <charconv>
#include <cmath>
#include "wis.h"

namespace wkern::vrij {
namespace {
namespace i=algebra::inhoud;
using Z=Geheel;
using Q=algebra::Breuk;
using X=algebra::Reeel;
using Poly=algebra::Poly;
using M=std::array<double,3>;
using G=i::Grenzen;

Maat maat(const Z& v) {
    auto s=v.tekst();
    Maat m;
    if (std::from_chars(s.data(),s.data()+s.size(),m).ec!=std::errc{})
        throw NietOndersteund("te grote schaal kegel");
    return m;
}
Q kw(Q a) { return a*a; }
struct Gat {
    int z;
    Q x[2],y[2],r[2],h[2];
    Q a,b,c; // inverse van de kwadratische vorm in de twee dwarscoördinaten
    Q top,dx,dy,topafstand;
    bool bol=false;
    Z van,tot;
    Q links[2],rechts[2];
    Bewerking doos,vorm;
    algebra::Drager mantel;
    bool snij,plus;
};

// Projecteer langs de beschrijvende op de beide vlakken. Het steunpunt
// met uitwendige normaal n ligt op C + r M n / sqrt(n' M n).
std::optional<Gat> vrij_gat(Bewerking d,Bewerking v,int z,bool snij,bool plus) {
    int x=(z+1)%3,y=(z+2)%3;
    auto u=v.richting;
    if (v.vorm==Vorm::bol) {
        Gat g{};
        g.z=z; g.bol=true; g.doos=d; g.a=g.c=1;
        g.mantel=algebra::bol(v.hoek,v.straal);
        for (int j:{x,y})
            if (vergelijk(Z(v.hoek[j])-v.straal,d.hoek[j])<=0 ||
                vergelijk(Z(v.hoek[j])+v.straal,Z(d.hoek[j])+d.maten[j])>=0) return {};
        Z l=Z(d.hoek[z])-v.hoek[z],h=l+d.maten[z];
        if (vergelijk(l,v.straal)>=0 || vergelijk(h,-Z(v.straal))<=0) return {};
        g.van=vergelijk(l,-Z(v.straal))<0 ? -Z(v.straal):l;
        g.tot=vergelijk(h,v.straal)>0 ? Z(v.straal):h;
        bool open=false;
        for (int k=0;k<2;++k) {
            g.x[k]=v.hoek[x]; g.y[k]=v.hoek[y]; g.h[k]=Z(d.hoek[z])+Z(k)*d.maten[z];
            auto t=k?h:l;
            if (vergelijk(absoluut(t),v.straal)<0) { g.r[k]=1; open=true; }
        }
        if (!open || snij) return {};
        return g;
    }
    if (!u[z]) return {};
    Z N=Z(u[x])*u[x]+Z(u[y])*u[y]+Z(u[z])*u[z];
    const bool kegel=v.vorm==Vorm::kegel;
    const bool schuin=kegel && (u[x] || u[y]);
    Q helling,det,ellips;
    const Z W=N-Z(u[z])*u[z];
    Z L;
    Gat g{};
    g.snij=snij; g.z=z; g.plus=plus; g.vorm=v;
    if (kegel) {
        if (v.straal==v.eindstraal) return {};
        Q t(Z(v.straal)*v.lengte,Z(v.straal)-v.eindstraal);
        auto top=v.hoek;
        helling=Q(Z(v.eindstraal)-v.straal,v.lengte);
        if (schuin) {
            L=N.wortel_vloer();
            if (v.straal && vergelijk(L*L,N)) return {};
            g.topafstand=t;
            g.top=t*u[z]/L;
            g.dx=t*u[x]/L; g.dy=t*u[y]/L;
            ellips=1+kw(helling);
            det=Q(Z(u[z])*u[z])-kw(helling)*W;
            if (det.teken()<=0) return {};
        } else {
            g.top=Q(top[z])+t*(u[z]<0?-1:1);
            top[z]=0;
        }
        g.mantel=algebra::kegel(top,u,kw(helling));
    } else g.mantel=algebra::cilinder(v.hoek,u,v.straal);
    g.doos=d;
    const Q tx(u[x],u[z]),ty(u[y],u[z]);
    g.a=1+kw(tx); g.b=tx*ty; g.c=1+kw(ty);
    if (schuin) {
        // Met e = u/|u|, helling k en q=(ex,ey) is de kwadratische
        // vorm in de doorsnede I-(1+k²) q q'. Haar determinant is det/N.
        // Neem N/det in de inverse op, zodat de resterende factor
        // |r0 ez+k dz| rationaal is en lineair blijft tussen de kappen.
        Q f=Q(N)/det;
        g.a=f*(1+ellips*u[x]*u[x]/det);
        g.b=f*ellips*u[x]*u[y]/det;
        g.c=f*(1+ellips*u[y]*u[y]/det);
    }
    for (int k=0;k<2;++k) {
        g.h[k]=Z(d.hoek[z])+Z(k)*d.maten[z];
        Q dz=g.h[k]-v.hoek[z];
        g.x[k]=Q(v.hoek[x])+dz*tx; g.y[k]=Q(v.hoek[y])+dz*ty;
        g.r[k]=v.straal;
        if (schuin) {
            Q rad=Q(Z(v.straal)*u[z],L)+helling*dz;
            g.r[k]=u[z]>0 ? rad : -rad;
            if (g.r[k].teken()<=0) return {};
            Q verschuiving=(ellips*u[z]*dz+helling*v.straal*L)/det;
            g.x[k]=Q(v.hoek[x])+verschuiving*u[x];
            g.y[k]=Q(v.hoek[y])+verschuiving*u[y];
            // Bereik van de projectie op de as over de volledige
            // ellipsschijf. Ook het tussenstuk ligt dan tussen de
            // eindvlakken van de kegel, want alle steunfuncties zijn
            // affien in dz op deze ene kegelhelft.
            auto midden=(Radicaal::wortel(N)*(dz*u[z])+helling*v.straal*W)/det;
            auto bereik=Radicaal::wortel(kw(rad)*W*N)/det;
            if ((midden-bereik).teken()<=0 || vergelijk(midden+bereik,v.lengte)>=0) return {};
        } else if (kegel) {
            Q t=dz*(u[z]<0?-1:1)/v.lengte;
            if (t.teken()<0 || vergelijk(t,1)>0) return {};
            if (plus && (!t.teken() || !vergelijk(t,1))) return {};
            g.r[k]=g.r[k]+t*(Z(v.eindstraal)-v.straal);
            if (g.r[k].teken()<=0) return {};
        } else {
            // Hoogte langs de cilinderas is dz*|u|/uz met uitslag
            // r*sqrt(ux²+uy²)/|uz|. Kwadrateer alleen na tekentoets.
            Q p=dz*(u[z]<0?-1:1);
            Q t=kw(g.r[k])*(N-Z(u[z])*u[z]);
            if (p.teken()<0 || vergelijk(kw(p)*N,t)<0) return {};
            Q h=Q(v.lengte)*absoluut(Z(u[z]));
            Q over=kw(h)-kw(p)*N-t;
            if (over.teken()<0 || vergelijk(kw(over),4*kw(p)*N*t)<0) return {};
            if (plus && (!vergelijk(kw(p)*N,t) || !vergelijk(kw(over),4*kw(p)*N*t))) return {};
        }
        auto past=[&](int j,Q m,Q w) {
            Q l=m-d.hoek[j],r=Q(d.maten[j])-l;
            return l.teken()>0 && r.teken()>0 && vergelijk(kw(l),w)>0 && vergelijk(kw(r),w)>0;
        };
        if (!past(x,g.x[k],kw(g.r[k])*g.a) || !past(y,g.y[k],kw(g.r[k])*g.c)) return {};
    }
    return g;
}

algebra::Punt steun(const Gat& g,int k,int j,bool lokaal=false) {
    int z=g.z,x=(z+1)%3,y=(z+2)%3;
    Q w=j%2 ? g.c:g.a,t=g.r[k]*(j<2?1:-1)/w;
    std::array<Q,3> c{},m{};
    if (g.bol) w=kw(g.mantel.r)-kw(g.h[k]-g.mantel.p[z]);
    c[x]=lokaal ? g.x[k]-g.dx : g.x[k];
    c[y]=lokaal ? g.y[k]-g.dy : g.y[k];
    c[z]=lokaal ? g.h[k]-g.top:g.h[k];
    m[x]=t*(j%2 ? g.b:g.a); m[y]=t*(j%2 ? g.c:g.b);
    std::array<Poly,3> p;
    Z d=1;
    for (int i=0;i<3;++i) d=d*c[i].n*m[i].n;
    for (int i=0;i<3;++i) p[i]=Poly(c[i].t*(d/c[i].n))+Poly::x()*(m[i].t*(d/m[i].n));
    return algebra::Punt(vierkantswortel(X(w)),std::move(p),Poly(d));
}
void ring(BRep& b,const Gat& g,int k,Id kap,Id mantel) {
    auto& geo=*b.vrij;
    Id p=Id(geo.knopen.size()),h=Id(b.halfribben.size());
    Kromme c{-1};
    c.definitie=Id(geo.krommen.size());
    auto vlak=geo.dragers[b.vlakken[kap].drager.definitie];
    if (g.top.teken()) {
        auto h1=g.h[k]-g.top;
        Punt normaal{}; normaal[g.z]=maat(h1.n);
        vlak=algebra::vlak(normaal,h1.t);
    }
    geo.krommen.emplace_back(g.mantel,vlak);
    const bool positief=g.snij==bool(k);
    auto lus=[&](Id f,Id j) {
        auto l=Id(b.lussen.size());
        b.vlakken[f].lussen.push_back(l);
        b.lussen.push_back({j,f});
        return l;
    };
    Id l=lus(positief?kap:mantel,h),r=lus(positief?mantel:kap,h+1);
    for (Id j=0;j<4;++j) {
        geo.knopen.push_back(steun(g,k,j));
        if (g.top.teken())
            geo.kappen.at(b.vlakken[mantel].drager.definitie).lokaal.emplace(p+j,steun(g,k,j,true));
        Id a=p+j,e=p+(j+1)%4,i=Id(b.ribben.size());
        b.ribben.push_back({a,e,h+2*j,h+2*j+1,c});
        b.halfribben.push_back({a,h+2*((j+1)%4),h+2*j+1,l,i});
        b.halfribben.push_back({e,h+2*((j+3)%4)+1,h+2*j,r,i});
    }
}
// Volg dezelfde beschrijvende van de ellips naar de eindcirkel.
// De projectie op de as gebruikt raw = u.(P-P0). Door teller en
// noemer met |u| te vermenigvuldigen blijft ook bij een topkegel
// de deler een rationale uitdrukking met hoogstens één vierkantswortel.
void kop(BRep& b,const Gat& g,int k,Id wand) {
    using R=Radicaal;
    using V=std::array<R,3>;
    auto& geo=*b.vrij;
    const auto& v=g.vorm;
    auto u=v.richting;
    int z=g.z,x=(z+1)%3,y=(z+2)%3;
    int einde=k^(u[z]<0);
    Maat hoogte=einde ? v.lengte : 0;
    Maat r1=v.vorm==Vorm::cyl ? v.straal : v.eindstraal;
    Maat straal=einde ? r1 : v.straal;
    if (!straal) return; // een top heeft geen vlakke eindschijf
    Z N,d;
    for (int j=0;j<3;++j) {
        N+=Z(u[j])*u[j];
        d+=Z(u[j])*v.hoek[j];
    }
    R lengte=R::wortel(N);
    Q helling(Z(r1)-v.straal,v.lengte);
    Id kap=Id(b.vlakken.size()),p=Id(geo.knopen.size()),h=Id(b.halfribben.size());
    Drager vlak{-1,0}; vlak.definitie=Id(geo.dragers.size());
    geo.dragers.push_back(algebra::vlak(u,d));
    if (hoogte) geo.kappen.emplace(vlak.definitie,Eindkap{u,hoogte,{},{}});
    b.vlakken.push_back({vlak,einde?1:-1,0,{}});
    b.schillen[0].vlakken.push_back(kap);
    Kromme c{-1}; c.definitie=Id(geo.krommen.size());
    // De snijcirkel is in de teruggeschoven kapkaart ook de doorsnede
    // met de coaxiale cilinder van de betreffende eindstraal.
    geo.krommen.emplace_back(algebra::cilinder(v.hoek,u,straal),geo.dragers.back());
    auto lus=[&](Id f,Id j) {
        auto l=Id(b.lussen.size());
        b.vlakken[f].lussen.push_back(l);
        b.lussen.push_back({j,f});
        return l;
    };
    Id l=lus(k?kap:wand,h),r=lus(k?wand:kap,h+1);
    auto mantelid=b.vlakken[wand].drager.definitie;
    for (Id j=0;j<4;++j) {
        auto w=j%2 ? g.c : g.a;
        R factor=R::wortel(w)*(g.r[k]*(j<2?1:-1)/w);
        V q{};
        q[x]=factor*(j%2 ? g.b : g.a)+(g.x[k]-v.hoek[x]);
        q[y]=factor*(j%2 ? g.c : g.b)+(g.y[k]-v.hoek[y]);
        q[z]=g.h[k]-v.hoek[z];
        auto raw=q[0]*u[0]+q[1]*u[1]+q[2]*u[2];
        auto schaal=lengte*straal/(lengte*v.straal+raw*helling);
        V lokaal{},punt{};
        for (int i=0;i<3;++i) {
            lokaal[i]=(q[i]-raw*u[i]/N)*schaal+v.hoek[i];
            punt[i]=lokaal[i]+R(hoogte)*u[i]/lengte;
        }
        geo.knopen.push_back(radicaalpunt(punt,{},R(0)));
        if (hoogte) geo.kappen.at(vlak.definitie).lokaal.emplace(p+j,radicaalpunt(lokaal,{},R(0)));
        if (g.top.teken()) {
            punt[x]=punt[x]-g.dx; punt[y]=punt[y]-g.dy; punt[z]=punt[z]-g.top;
            geo.kappen.at(mantelid).lokaal.emplace(p+j,radicaalpunt(punt,{},R(0)));
        }
        Id a=p+j,e=p+(j+1)%4,i=Id(b.ribben.size());
        b.ribben.push_back({a,e,h+2*j,h+2*j+1,c});
        b.halfribben.push_back({a,h+2*((j+1)%4),h+2*j+1,l,i});
        b.halfribben.push_back({e,h+2*((j+3)%4)+1,h+2*j,r,i});
    }
}

G inhoud_gat(const Gat& g,std::size_t bits) {
    if (g.bol) return i::bolzone(g.mantel.r,g.van,g.tot,bits);
    const auto& d=g.doos;
    const Q r=g.r[0],s=g.r[1];
    Q factor=(kw(r)+r*s+kw(s))*d.maten[g.z]/3;
    auto h=vierkantswortel(X(g.a*g.c-kw(g.b)));
    auto p=i::cilinder(1,1,bits);
    auto w=i::grenzen(h,bits);
    G v{p.laag*w.laag*factor.t,p.hoog*w.hoog*factor.t,p.noemer*w.noemer*factor.n};
    if (g.plus) {
        const auto& a=g.vorm;
        auto r1=a.vorm==Vorm::cyl ? a.straal : a.eindstraal;
        return v-i::kegel(a.straal,r1,a.lengte,bits);
    }
    return v;
}

// Een scheidingsvlak voor het net moet volledig vrij zijn. De extrema
// van een affiene steunfunctie liggen op de twee eindvlakken. Rond de
// breedte naar buiten op het invoerrooster voor deze voldoende voorwaarde.
void bereik(Gat& g) {
    for (int j=0;j<2;++j) {
        auto& m=j?g.y:g.x;
        for (int k=0;k<2;++k) {
            auto w=g.bol ? kw(g.mantel.r):kw(g.r[k])*(j?g.c:g.a);
            auto t=(w.t/w.n).wortel_vloer();
            if (vergelijk(t*t*w.n,w.t)<0) t+=1;
            if (!k || vergelijk(g.links[j],m[k]-t)>0) g.links[j]=m[k]-t;
            if (!k || vergelijk(g.rechts[j],m[k]+t)<0) g.rechts[j]=m[k]+t;
        }
    }
}

Net net_gaten(const std::vector<Gat>& gaten,int as) {
    constexpr Id m=128;
    Net n;
    auto voeg=[&](int z,double u,double v,double h) {
        Id i=Id(n.monsters.size());
        auto& p=n.monsters.emplace_back();
        p[(z+1)%3]=u; p[(z+2)%3]=v; p[z]=h;
        return i;
    };
    auto drie=[&](Id i,Id j,Id k,bool om) {
        if (om) std::swap(i,j);
        n.driehoeken.push_back({i,j,k});
    };
    auto brug=[&](Id i,Id j,Id k,Id l,bool om) { drie(i,j,k,om); drie(i,k,l,om); };
    auto verbind=[&](Id a,Id b,bool om) {
        for (Id j=0;j<m;++j) {
            auto t=(j+1)%m;
            brug(a+j,a+t,b+t,b+j,om);
        }
    };
    const double pi=pi_d;
    Id vorige[2][4]{};
    for (std::size_t vak=0;vak<gaten.size();++vak) {
        auto& g=gaten[vak];
        const auto& d=g.doos;
        int z=g.z,x=(z+1)%3,y=(z+2)%3;
        const double a=g.a.waarde(),b=g.b.waarde(),c=g.c.waarde();
        Id hoek[2][4]{},ringid[2]{geen,geen};
        double laag[2]={double(d.hoek[x]),double(d.hoek[y])};
        double hoog[2]={laag[0]+double(d.maten[x]),laag[1]+double(d.maten[y])};
        if (vak) laag[as]=((gaten[vak-1].rechts[as]+g.links[as])/2).waarde();
        if (vak+1<gaten.size()) hoog[as]=((g.rechts[as]+gaten[vak+1].links[as])/2).waarde();
        auto omtrek=[&](double u,double v,double r,double h) {
            Id start=Id(n.monsters.size());
            for (Id j=0;j<m;++j) {
                auto t=2*pi*j/m;
                auto l=wis::cos(t),s=wis::sin(t),du=a*l+b*s,dv=b*l+c*s;
                auto w=r/std::sqrt(l*du+s*dv);
                voeg(z,u+w*du,v+w*dv,h);
            }
            return start;
        };
        for (int k=0;k<2;++k) {
            const double u=g.x[k].waarde(),v=g.y[k].waarde(),h=g.h[k].waarde();
            if (g.r[k].teken()) {
                double r=g.bol ? std::sqrt((kw(g.mantel.r)-kw(g.h[k]-g.mantel.p[z])).waarde()):g.r[k].waarde();
                ringid[k]=omtrek(u,v,r,h);
            }
            Id i=ringid[k];
            if (g.snij) {
                auto p=voeg(z,u,v,h);
                for (Id j=0;j<m;++j) drie(p,i+j,i+(j+1)%m,!k);
                continue;
            }
            for (Id j=0;j<4;++j) {
                const bool px=j==0 || j==3,py=j<2;
                if (vak && !(as?py:px)) hoek[k][j]=vorige[k][j^(as?3:1)];
                else hoek[k][j]=voeg(z,px?hoog[0]:laag[0],py?hoog[1]:laag[1],h);
            }
            if (i==geen) {
                brug(hoek[k][0],hoek[k][1],hoek[k][2],hoek[k][3],!k);
                continue;
            }
            for (Id j=0;j<4;++j) {
                auto p=hoek[k][j];
                drie(hoek[k][(j+3)%4],p,i+j*m/4,!k);
                for (Id t=j*m/4;t<(j+1)*m/4;++t) drie(p,i+(t+1)%m,i+t,!k);
            }
        }
        if (g.plus) {
            const auto& v=g.vorm;
            auto u=v.richting;
            double l=wis::hypot(double(u[0]),double(u[1]),double(u[2]));
            M richting{double(u[0])/l,double(u[1])/l,double(u[2])/l};
            Maat r1=v.vorm==Vorm::cyl ? v.straal : v.eindstraal;
            for (int k:{0,1}) {
                bool einde=bool(k)!=(u[z]<0);
                double r=double(einde ? r1 : v.straal);
                auto midden=Id(n.monsters.size());
                M p;
                for (int j=0;j<3;++j) p[j]=double(v.hoek[j])+richting[j]*(einde ? double(v.lengte) : 0.);
                n.monsters.push_back(p);
                Id omtrekId=ringid[k];
                if (r>0) {
                    omtrekId=Id(n.monsters.size());
                    for (Id j=0;j<m;++j) {
                        M q=n.monsters[ringid[k]+j];
                        double langs=0;
                        for (int i=0;i<3;++i) {
                            q[i]-=double(v.hoek[i]);
                            langs+=q[i]*richting[i];
                        }
                        for (int i=0;i<3;++i) q[i]-=langs*richting[i];
                        double s=r/wis::hypot(q[0],q[1],q[2]);
                        for (int i=0;i<3;++i) q[i]=p[i]+s*q[i];
                        n.monsters.push_back(q);
                    }
                    verbind(omtrekId,ringid[k],k!=0);
                }
                for (Id j=0;j<m;++j) drie(midden,omtrekId+j,omtrekId+(j+1)%m,!k);
            }
        } else if (!g.bol) verbind(ringid[0],ringid[1],!g.snij);
        else {
            auto u=g.x[0].waarde(),v=g.y[0].waarde(),R=double(g.mantel.r),cz=double(g.mantel.p[z]);
            auto hoek_van=[&](Z t) { return wis::atan2(t.benadering(),std::sqrt((Z(g.mantel.r)*g.mantel.r-t*t).benadering())); };
            const auto l=hoek_van(g.van),h=hoek_van(g.tot);
            Id a0=ringid[0];
            for (Id j=1;j<=m/2;++j) {
                double w=l+(h-l)*j/(m/2);
                Id a1=j==m/2 ? ringid[1]:omtrek(u,v,R*wis::cos(w),cz+R*wis::sin(w));
                if (a0==geen || a1==geen) {
                    auto p=voeg(z,u,v,cz+(a0==geen?-R:R));
                    Id t=a0==geen ? a1:a0;
                    for (Id k=0;k<m;++k) drie(p,t+k,t+(k+1)%m,a1==geen);
                } else verbind(a0,a1,true);
                a0=a1;
            }
        }
        if (!g.snij) for (Id j=0;j<4;++j) {
            auto t=(j+1)%4;
            if (!(vak && j==Id(as+1)) && !(vak+1<gaten.size() && j==Id((as+3)%4)))
                brug(hoek[0][j],hoek[0][t],hoek[1][t],hoek[1][j],false);
            for (int k=0;k<2;++k) vorige[k][j]=hoek[k][j];
        }
    }
    return n;
}
}

std::optional<BRep> boring(const std::vector<Bewerking>& ops) {
    if (ops.size()<2) return {};
    bool snij=ops[1].soort==Soort::snij,plus=ops[1].soort==Soort::plus;
    if ((snij || plus) && ops.size()!=2) return {};
    int k=(snij || plus) && ops[1].vorm==Vorm::box ? 1:0;
    auto& d=ops[k];
    if (d.vorm!=Vorm::box || d.straal) return {};
    for (std::size_t j=1;j<ops.size();++j) {
        auto& v=ops[j-k];
        if ((v.vorm!=Vorm::cyl && v.vorm!=Vorm::kegel && !(ops.size()>2 && v.vorm==Vorm::bol)) ||
            (!snij && !plus && v.soort!=Soort::min)) return {};
    }
    for (int z=0;z<3;++z) {
        std::vector<Gat> gaten;
        for (std::size_t j=1;j<ops.size();++j) {
            auto g=vrij_gat(d,ops[j-k],z,snij,plus);
            if (!g) break;
            if (ops.size()>2) bereik(*g);
            gaten.push_back(std::move(*g));
        }
        if (gaten.size()!=ops.size()-1) continue;
        int as=0;
        if (gaten.size()>1) for (;as<2;++as) {
            std::stable_sort(gaten.begin(),gaten.end(),[&](auto& l,auto& r){ return vergelijk(l.links[as],r.links[as])<0; });
            bool vrij=true;
            for (std::size_t j=1;j<gaten.size();++j)
                if (vergelijk(gaten[j-1].rechts[as],gaten[j].links[as])>=0) vrij=false;
            if (vrij) break;
        }
        if (as==2) continue;
        BRep b;
        Id kap[2]{geen,geen};
        if (snij) {
            b.vrij=std::make_shared<Geometrie>();
            b.schillen.emplace_back();
            Punt u{}; u[z]=1;
            for (Id j=0;j<2;++j) {
                kap[j]=j;
                b.vrij->dragers.push_back(algebra::vlak(u,gaten[0].h[j].t));
                Drager a{-1,0}; a.definitie=j;
                b.vlakken.push_back({a,j?1:-1,0,{}});
                b.schillen[0].vlakken.push_back(j);
            }
        } else {
            auto blok=d;
            blok.soort=Soort::basis;
            auto doos=dozen({blok});
            if (!doos) return {};
            b=std::move(*doos);
            for (Id j=0;j<b.vlakken.size();++j) {
                auto& f=b.vlakken[j];
                if (b.vrij->dragers[f.drager.definitie].as[z]) kap[f.zin>0]=j;
            }
        }
        for (auto& g:gaten) {
            Drager m{-1,0}; m.definitie=Id(b.vrij->dragers.size());
            b.vrij->dragers.push_back(g.mantel);
            if (g.top.teken()) {
                Punt u{}; u[z]=1;
                if (g.topafstand.teken())
                    b.vrij->kappen.emplace(m.definitie,Eindkap{g.mantel.as,0,{},g.topafstand});
                else b.vrij->kappen.emplace(m.definitie,Eindkap{u,0,{},g.top});
            }
            Id wand=geen;
            for (int j=0;j<2;++j) if (g.r[j].teken()) {
                if (wand==geen || plus) {
                    wand=Id(b.vlakken.size());
                    b.vlakken.push_back({m,(snij || plus)?1:-1,0,{}});
                    b.schillen[0].vlakken.push_back(wand);
                }
                ring(b,g,j,kap[j],wand);
                if (plus) kop(b,g,j,wand);
            }
        }
        auto rij=std::make_shared<const std::vector<Gat>>(std::move(gaten));
        b.vrij->bereken=[rij,snij,inhoud=Z(d.maten[0])*d.maten[1]*d.maten[2]](std::size_t p) {
            G v;
            for (auto& g:*rij) v=v+inhoud_gat(g,p);
            return snij ? v:i::grenzen(Q(inhoud))-v;
        };
        b.vrij->net=[rij,as](const BRep&){return net_gaten(*rij,as);};
        return b;
    }
    return {};
}
}
