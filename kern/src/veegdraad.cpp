// Een vlak profiel geveegd langs een onbegrensde schroefbeweging om de z-as,
// samen met omwentelingsprofielen en rechte prisma's langs die as.
//
// In elk halfvlak door de as (straal rho, hoogte z) is de doorsnede een
// booleaanse combinatie van veelhoeken: de vaste omwentelingsprofielen, de
// kopieën van het geveegde profiel die met de hoek phi omhoog schuiven
// (spoed*phi/2pi) en de stralen door een prisma. Elke rand ligt op een lijn
// nr*rho + nz*z = d(phi) met vaste normaal. Tussen twee gebeurtenissen, waar
// drie lijnen door één punt gaan, blijft de combinatoriek van de doorsnede
// gelijk en volgt elk hoekpunt uit twee vaste lijnen. Elke rand veegt dan een
// strook over het hoekinterval: een stuk cilinder, kegel of vlak, of een stuk
// schroefvlak (spline). Vaste horizontale randen die bij elke hoek bestaan
// worden één vlak; de randen tussen twee zulke vlakken vormen een keten met
// haar eigen gebeurtenissen.
#include "veeglichaam.h"
#include <algorithm>
#include <map>
#include "wis.h"

namespace wkern::lichaam {
namespace {
constexpr double TWEEPI=2*PI;

struct Lijn {
    double nr=0,nz=0,d0=0,d1=0;
    bool prisma=false;
    double pd=0,pa=0,ha=0,hb=0; // prisma: hoeken van de eindpunten van de zijde
    double d(double f) const {return prisma?pd/wis::cos(f-pa):d0+d1*f;}
    bool vast() const {return !prisma && d1==0;}
};
struct Punt {double r,z;};
struct Seg {Punt a,b; int lijn;};
using Veelhoek=std::vector<Seg>;
struct Vak {double a,b; int la,lb;};
using Vakken=std::vector<Vak>;

Vakken vereniging(Vakken a,const Vakken& b,double eps) {
    a.insert(a.end(),b.begin(),b.end());
    std::stable_sort(a.begin(),a.end(),[](const Vak& x,const Vak& y){return x.a<y.a;});
    Vakken r;
    for(auto& v:a) {
        if(!r.empty() && v.a<=r.back().b+eps) {
            if(v.b>r.back().b+eps) {r.back().b=v.b;r.back().lb=v.lb;}
        } else r.push_back(v);
    }
    return r;
}
Vakken doorsnede(const Vakken& a,const Vakken& b,double eps) {
    Vakken r;
    for(auto& x:a) for(auto& y:b) {
        Vak v=x;
        if(y.a>v.a+eps) {v.a=y.a;v.la=y.la;}
        if(y.b<v.b-eps) {v.b=y.b;v.lb=y.lb;}
        if(v.b>v.a+eps) r.push_back(v);
    }
    std::stable_sort(r.begin(),r.end(),[](const Vak& x,const Vak& y){return x.a<y.a;});
    return r;
}
Vakken verschil(const Vakken& a,const Vakken& b,double eps) {
    Vakken r;
    for(auto& x:a) {
        Vakken rest{x};
        for(auto& y:b) {
            Vakken nieuw;
            for(auto& v:rest) {
                if(y.b<=v.a+eps || y.a>=v.b-eps) {nieuw.push_back(v);continue;}
                if(y.a>v.a+eps) nieuw.push_back({v.a,y.a,v.la,y.la});
                if(y.b<v.b-eps) nieuw.push_back({y.b,v.b,y.lb,v.lb});
            }
            rest=std::move(nieuw);
        }
        r.insert(r.end(),rest.begin(),rest.end());
    }
    std::stable_sort(r.begin(),r.end(),[](const Vak& x,const Vak& y){return x.a<y.a;});
    return r;
}

struct Knoop {
    int op=0; // 0 blad, 1 unie, 2 verschil, 3 doorsnede
    int blad=-1;
    std::vector<Knoop> k;
};
struct Blad {
    int soort=0; // 0 omwenteling, 1 geveegd profiel, 2 prisma
    std::vector<Punt> p;
    std::vector<int> lijn;
    std::vector<std::vector<int>> kopie;
    int kmin=0;
    double z0=0,z1=0;
    int onder=-1,boven=-1;
};
// Een keten tussen twee vaste eindranden, met haar lijnen in lusvolgorde.
struct Bouw {
    int voor=-1,na=-1;
    std::vector<int> l;
    bool operator==(const Bouw& b) const {return voor==b.voor && na==b.na && l==b.l;}
};
struct Interval {double a,b; Bouw k;};

struct Draad {
    std::vector<Lijn> lijnen;
    std::vector<Blad> bladen;
    Knoop boom;
    double spoed=0,schaal=1,eps=1e-10;
    double zlo=1e300,zhi=-1e300,rmax=0;
    int as=-1;
    std::vector<double> vaste_hoeken;

    int lijn(Lijn l) {
        double n=wis::hypot(l.nr,l.nz);
        if(!(n>0)) weiger("draad: rand zonder lengte");
        l.nr/=n;l.nz/=n;l.d0/=n;l.d1/=n;
        if(l.nr<0 || (l.nr==0 && l.nz<0)) {l.nr=-l.nr;l.nz=-l.nz;l.d0=-l.d0;l.d1=-l.d1;}
        if(std::abs(l.nr)<1e-15) l.nr=0;
        if(std::abs(l.nz)<1e-15) l.nz=0;
        for(size_t i=0;i<lijnen.size();++i) {
            auto& m=lijnen[i];
            if(m.prisma || std::abs(m.nr-l.nr)>1e-12 || std::abs(m.nz-l.nz)>1e-12) continue;
            if(std::abs(m.d0-l.d0)<=1e-12*schaal && std::abs(m.d1-l.d1)<=1e-12*schaal) return int(i);
        }
        lijnen.push_back(l);
        return int(lijnen.size())-1;
    }
    int rand(Punt p,Punt q,double d1=0) {
        if(wis::hypot(q.r-p.r,q.z-p.z)<=1e-12*schaal) weiger("draad: rand zonder lengte");
        Lijn l;
        l.nr=q.z-p.z;l.nz=p.r-q.r;
        l.d0=l.nr*p.r+l.nz*p.z;
        l.d1=l.nz*d1;
        return lijn(l);
    }
    Punt snij(int a,int b,double f) const {
        auto& p=lijnen[a];auto& q=lijnen[b];
        double det=p.nr*q.nz-p.nz*q.nr;
        if(std::abs(det)<1e-12) weiger("draad: evenwijdige buurranden");
        double x=p.d(f),y=q.d(f);
        return {(x*q.nz-y*p.nz)/det,(p.nr*y-q.nr*x)/det};
    }
    double straal(int l,double z,double f) const {
        auto& m=lijnen[l];
        return (m.d(f)-m.nz*z)/m.nr;
    }

    // ------------------------------------------------------------ recept
    std::vector<Punt> punten(const Json& j) {
        std::vector<Punt> p;
        if(j.soort!=Json::lijst || j.size()<3) weiger("draad: veelhoek van minstens drie punten verwacht");
        for(auto& q:j.a) {
            if(q.soort!=Json::lijst || q.size()!=2) weiger("draad: punt (straal, hoogte) verwacht");
            p.push_back({q[0].num(),q[1].num()});
        }
        return p;
    }
    Knoop lees(const Json& j) {
        if(j.soort!=Json::lijst || j.size()<2 || j[0].soort!=Json::tekst) weiger("draad: ongeldige deelvorm");
        const auto& s=j[0].s;
        Knoop k;
        if(s=="unie" || s=="verschil" || s=="doorsnede") {
            k.op=s=="unie"?1:s=="verschil"?2:3;
            for(size_t i=1;i<j.size();++i) k.k.push_back(lees(j[i]));
            if(k.k.size()<2) weiger("draad: bewerking met minstens twee delen");
            return k;
        }
        Blad b;
        if(s=="draaiing") {
            b.soort=0;
            b.p=punten(j[1]);
            for(auto& q:b.p) {
                if(q.r<0) weiger("draad: omwentelingsprofiel voorbij de as");
                rmax=std::max(rmax,q.r);zlo=std::min(zlo,q.z);zhi=std::max(zhi,q.z);
            }
        } else if(s=="prisma") {
            if(j.size()!=4) weiger("draad: prisma met grondvlak, onder en boven verwacht");
            b.soort=2;
            b.p=punten(j[1]);
            b.z0=j[2].num();b.z1=j[3].num();
            if(!(b.z1>b.z0)) weiger("draad: prisma zonder hoogte");
            for(auto& q:b.p) rmax=std::max(rmax,wis::hypot(q.r,q.z));
            zlo=std::min(zlo,b.z0);zhi=std::max(zhi,b.z1);
        } else weiger("draad: onbekende deelvorm "+s);
        bladen.push_back(b);
        k.blad=int(bladen.size())-1;
        return k;
    }
    void lijnen_maken(const std::vector<Punt>& profiel) {
        schaal=wis::hypot(rmax,zhi-zlo);
        eps=1e-10*schaal;
        as=lijn({1,0,0,0});
        for(auto& b:bladen) {
            const size_t n=b.p.size();
            if(b.soort==0) for(size_t i=0;i<n;++i) b.lijn.push_back(rand(b.p[i],b.p[(i+1)%n]));
            if(b.soort==2) {
                // Elke zijde ligt op m.x=pd met pd>0. In het halfvlak een
                // staande lijn op de straal pd/cos(phi-pa).
                for(size_t i=0;i<n;++i) {
                    Punt p=b.p[i],q=b.p[(i+1)%n];
                    double mx=q.z-p.z,my=p.r-q.r,l=wis::hypot(mx,my);
                    if(!(l>1e-12*schaal)) weiger("draad: prismazijde zonder lengte");
                    mx/=l;my/=l;
                    double pd=mx*p.r+my*p.z;
                    if(pd<0) {pd=-pd;mx=-mx;my=-my;}
                    if(pd<=1e-9*schaal) weiger("draad: prismazijde door de as");
                    Lijn m;
                    m.nr=1;m.prisma=true;m.pd=pd;m.pa=wis::atan2(my,mx);
                    m.ha=wis::atan2(p.z,p.r);m.hb=wis::atan2(q.z,q.r);
                    lijnen.push_back(m);
                    b.lijn.push_back(int(lijnen.size())-1);
                    double h=wis::atan2(p.z,p.r);
                    vaste_hoeken.push_back(h<0?h+TWEEPI:h);
                }
                b.onder=lijn({0,1,b.z0,0});
                b.boven=lijn({0,1,b.z1,0});
            }
        }
        // Kopieën van het profiel die bij een hoek in [0,2pi] de vaste vormen kunnen raken,
        // op afstand |spoed| van elkaar; ze schuiven met spoed*phi/2pi (links: omlaag).
        double lo=1e300,hi=-1e300;
        for(auto& q:profiel) {
            if(q.r<0) weiger("draad: profiel voorbij de as");
            lo=std::min(lo,q.z);hi=std::max(hi,q.z);
        }
        const double P=std::abs(spoed);
        Blad b;
        b.soort=1;
        b.p=profiel;
        b.kmin=int(std::floor((zlo-hi)/P))-2;
        int kmax=int(std::ceil((zhi-lo)/P))+2;
        if(kmax-b.kmin>4000) weiger("draad: te veel windingen");
        for(int k=b.kmin;k<=kmax;++k) {
            std::vector<int> l;
            for(size_t i=0;i<profiel.size();++i) {
                Punt p=profiel[i],q=profiel[(i+1)%profiel.size()];
                p.z+=P*k;q.z+=P*k;
                l.push_back(rand(p,q,spoed/TWEEPI));
            }
            b.kopie.push_back(l);
        }
        bladen.push_back(b);
    }

    // ------------------------------------------------------------ halfvlak
    std::vector<std::vector<Veelhoek>> segmenten(double f) const {
        std::vector<std::vector<Veelhoek>> uit(bladen.size());
        for(size_t ib=0;ib<bladen.size();++ib) {
            auto& b=bladen[ib];
            const size_t n=b.p.size();
            if(b.soort==0) {
                Veelhoek v;
                for(size_t i=0;i<n;++i) v.push_back({b.p[i],b.p[(i+1)%n],b.lijn[i]});
                uit[ib].push_back(v);
            } else if(b.soort==1) {
                const double s=spoed*f/TWEEPI;
                for(size_t k=0;k<b.kopie.size();++k) {
                    const double h=std::abs(spoed)*(b.kmin+int(k))+s;
                    Veelhoek v;
                    for(size_t i=0;i<n;++i) {
                        Punt p=b.p[i],q=b.p[(i+1)%n];
                        v.push_back({{p.r,p.z+h},{q.r,q.z+h},b.kopie[k][i]});
                    }
                    uit[ib].push_back(v);
                }
            } else {
                const double cx=wis::cos(f),cy=wis::sin(f);
                std::vector<std::pair<double,int>> t;
                int binnen=0;
                for(size_t i=0;i<n;++i) {
                    Punt p=b.p[i],q=b.p[(i+1)%n];
                    if((p.z>0)!=(q.z>0) && p.r+(0-p.z)*(q.r-p.r)/(q.z-p.z)>0) binnen^=1;
                    double ex=q.r-p.r,ey=q.z-p.z,nm=cx*ey-cy*ex;
                    if(std::abs(nm)<1e-14*wis::hypot(ex,ey)) continue;
                    double s=-(cx*p.z-cy*p.r)/nm,tt=(p.r*ey-p.z*ex)/nm;
                    if(s>=0 && s<1 && tt>0) t.push_back({tt,b.lijn[i]});
                }
                std::stable_sort(t.begin(),t.end());
                if(binnen) t.insert(t.begin(),{0.,as});
                for(size_t i=0;i+1<t.size();i+=2) {
                    double a=t[i].first,c=t[i+1].first;
                    uit[ib].push_back({{{a,b.z0},{c,b.z0},b.onder},{{c,b.z0},{c,b.z1},t[i+1].second},
                                       {{c,b.z1},{a,b.z1},b.boven},{{a,b.z1},{a,b.z0},t[i].second}});
                }
            }
        }
        return uit;
    }
    Vakken eval(const Knoop& k,const std::vector<Vakken>& b) const {
        if(!k.op) return b[k.blad];
        Vakken r=eval(k.k[0],b);
        for(size_t i=1;i<k.k.size();++i) {
            auto v=eval(k.k[i],b);
            r=k.op==1?vereniging(r,v,eps):k.op==2?verschil(r,v,eps):doorsnede(r,v,eps);
        }
        return r;
    }

    // De lussen van de doorsnede bij hoek f, als rij lijnen tegen de klok in
    // (het lichaam links van elke rand).
    std::vector<std::vector<int>> snede(double f) const {
        auto segs=segmenten(f);
        std::vector<double> zs;
        std::vector<const Seg*> schuin;
        for(auto& b:segs) for(auto& v:b) for(auto& s:v) {
            zs.push_back(s.a.z);zs.push_back(s.b.z);
            if(s.a.z!=s.b.z) schuin.push_back(&s);
        }
        for(size_t i=0;i<schuin.size();++i) for(size_t j=i+1;j<schuin.size();++j) {
            auto& s=*schuin[i];auto& t=*schuin[j];
            if(s.lijn==t.lijn) continue;
            auto& p=lijnen[s.lijn];auto& q=lijnen[t.lijn];
            double det=p.nr*q.nz-p.nz*q.nr;
            if(std::abs(det)<1e-12) continue;
            double z=(p.nr*q.d(f)-q.nr*p.d(f))/det;
            double lo=std::max(std::min(s.a.z,s.b.z),std::min(t.a.z,t.b.z));
            double hi=std::min(std::max(s.a.z,s.b.z),std::max(t.a.z,t.b.z));
            if(z>lo && z<hi) zs.push_back(z);
        }
        std::stable_sort(zs.begin(),zs.end());
        std::vector<double> z;
        for(double x:zs) if(z.empty() || x>z.back()+eps) z.push_back(x);
        struct Laag {double z0,z1; Vakken v;};
        std::vector<Laag> lagen;
        for(size_t i=0;i+1<z.size();++i) {
            const double zm=(z[i]+z[i+1])/2;
            std::vector<Vakken> blad(bladen.size());
            for(size_t ib=0;ib<bladen.size();++ib) for(auto& v:segs[ib]) {
                std::vector<std::pair<double,int>> x;
                for(auto& s:v) if(std::min(s.a.z,s.b.z)<zm && zm<std::max(s.a.z,s.b.z))
                    x.push_back({straal(s.lijn,zm,f),s.lijn});
                if(x.size()%2) weiger("draad: open doorsnede");
                std::stable_sort(x.begin(),x.end());
                Vakken w;
                for(size_t k=0;k<x.size();k+=2)
                    if(x[k+1].first>x[k].first+eps) w.push_back({x[k].first,x[k+1].first,x[k].second,x[k+1].second});
                blad[ib]=vereniging(blad[ib],w,eps);
            }
            lagen.push_back({z[i],z[i+1],eval(boom,blad)});
        }
        if(!lagen.empty() && (!lagen.front().v.empty() || !lagen.back().v.empty()))
            weiger("draad: geveegd profiel niet begrensd door de vaste vormen");
        struct Rand {Punt a,b; int lijn;};
        std::vector<Rand> randen;
        auto op=[&](int l,double h){return Punt{straal(l,h,f),h};};
        for(auto& L:lagen) for(auto& v:L.v) {
            randen.push_back({op(v.lb,L.z0),op(v.lb,L.z1),v.lb});
            randen.push_back({op(v.la,L.z1),op(v.la,L.z0),v.la});
        }
        auto horizontaal=[&](double h,double r) {
            for(auto& b:segs) for(auto& v:b) for(auto& s:v)
                if(s.a.z==s.b.z && std::abs(s.a.z-h)<=eps &&
                   r>std::min(s.a.r,s.b.r)-eps && r<std::max(s.a.r,s.b.r)+eps) return s.lijn;
            weiger("draad: horizontale rand zonder drager");
        };
        for(size_t i=0;i<=lagen.size();++i) {
            double h=i<lagen.size()?lagen[i].z0:lagen.back().z1;
            Vakken onder,boven;
            if(i>0) for(auto& v:lagen[i-1].v) onder.push_back({op(v.la,h).r,op(v.lb,h).r,v.la,v.lb});
            if(i<lagen.size()) for(auto& v:lagen[i].v) boven.push_back({op(v.la,h).r,op(v.lb,h).r,v.la,v.lb});
            for(auto& v:verschil(boven,onder,eps)) randen.push_back({{v.a,h},{v.b,h},horizontaal(h,(v.a+v.b)/2)});
            for(auto& v:verschil(onder,boven,eps)) randen.push_back({{v.b,h},{v.a,h},horizontaal(h,(v.a+v.b)/2)});
        }
        // Koppel de randen tot lussen.
        std::vector<int> volgorde(randen.size());
        for(size_t i=0;i<randen.size();++i) volgorde[i]=int(i);
        std::stable_sort(volgorde.begin(),volgorde.end(),[&](int a,int b){return randen[a].a.z<randen[b].a.z;});
        std::vector<double> sleutel;
        for(int i:volgorde) sleutel.push_back(randen[i].a.z);
        const double tol=10*eps;
        std::vector<char> gebruikt(randen.size(),0);
        std::vector<std::vector<int>> lussen;
        for(size_t s=0;s<randen.size();++s) {
            if(gebruikt[s]) continue;
            std::vector<int> lus;
            size_t i=s;
            while(true) {
                gebruikt[i]=1;
                lus.push_back(randen[i].lijn);
                Punt e=randen[i].b;
                if(wis::hypot(e.r-randen[s].a.r,e.z-randen[s].a.z)<=tol && lus.size()>1) {
                    // Sluit alleen als geen andere vrije rand hier begint.
                    bool ander=false;
                    for(auto it=std::lower_bound(sleutel.begin(),sleutel.end(),e.z-tol);
                        it!=sleutel.end() && *it<=e.z+tol;++it) {
                        int j=volgorde[it-sleutel.begin()];
                        if(!gebruikt[j] && std::abs(randen[j].a.r-e.r)<=tol) ander=true;
                    }
                    if(ander) weiger("draad: doorsnede raakt zichzelf in een punt");
                    break;
                }
                int volgende=-1,aantal=0;
                for(auto it=std::lower_bound(sleutel.begin(),sleutel.end(),e.z-tol);
                    it!=sleutel.end() && *it<=e.z+tol;++it) {
                    int j=volgorde[it-sleutel.begin()];
                    if(!gebruikt[j] && std::abs(randen[j].a.r-e.r)<=tol) {volgende=j;++aantal;}
                }
                if(aantal!=1) weiger(aantal?"draad: doorsnede raakt zichzelf in een punt":"draad: open lus in de doorsnede");
                i=size_t(volgende);
            }
            // Voeg opeenvolgende stukken op dezelfde lijn samen.
            std::vector<int> l;
            for(int x:lus) if(l.empty() || l.back()!=x) l.push_back(x);
            while(l.size()>1 && l.front()==l.back()) l.pop_back();
            if(l.size()<3) weiger("draad: ontaarde lus");
            lussen.push_back(l);
        }
        return lussen;
    }

    // ------------------------------------------------------------ gebeurtenissen
    bool op_segment(int l,Punt p,const std::vector<std::vector<Veelhoek>>& segs) const {
        for(auto& b:segs) for(auto& v:b) for(auto& s:v) {
            if(s.lijn!=l) continue;
            double dr=s.b.r-s.a.r,dz=s.b.z-s.a.z,ll=dr*dr+dz*dz;
            double t=((p.r-s.a.r)*dr+(p.z-s.a.z)*dz)/ll;
            if(t>-1e-9 && t<1+1e-9) return true;
        }
        return false;
    }
    std::vector<double> gebeurtenissen() const {
        std::vector<double> h{0,TWEEPI};
        for(double x:vaste_hoeken) h.push_back(x);
        std::vector<int> affien;
        for(size_t i=0;i<lijnen.size();++i) if(!lijnen[i].prisma) affien.push_back(int(i));
        const double s=std::abs(spoed)/TWEEPI;
        for(size_t a=0;a<affien.size();++a) for(size_t b=a+1;b<affien.size();++b) {
            auto& p=lijnen[affien[a]];auto& q=lijnen[affien[b]];
            double det=p.nr*q.nz-p.nz*q.nr;
            if(std::abs(det)<1e-12) continue;
            for(size_t c=b+1;c<affien.size();++c) {
                auto& r=lijnen[affien[c]];
                auto drie=[&](double x,double y,double z) {
                    return x*(q.nr*r.nz-q.nz*r.nr)-y*(p.nr*r.nz-p.nz*r.nr)+z*det;
                };
                double v0=drie(p.d0,q.d0,r.d0),v1=drie(p.d1,q.d1,r.d1);
                if(std::abs(v1)<=1e-12*s) continue;
                double f=-v0/v1;
                if(!(f>1e-12 && f<TWEEPI-1e-12)) continue;
                Punt x=snij(affien[a],affien[b],f);
                if(x.r<-eps || x.r>rmax+eps || x.z<zlo-eps || x.z>zhi+eps) continue;
                auto segs=segmenten(f);
                if(op_segment(affien[a],x,segs) && op_segment(affien[b],x,segs) && op_segment(affien[c],x,segs))
                    h.push_back(f);
            }
        }
        // Een prismazijde langs een hoekpunt op vaste straal, binnen haar eigen hoekbereik.
        struct Hoekpunt {int a,b; double r;};
        std::vector<Hoekpunt> vast;
        for(size_t a=0;a<affien.size();++a) for(size_t b=a+1;b<affien.size();++b) {
            auto& p=lijnen[affien[a]];auto& q=lijnen[affien[b]];
            double det=p.nr*q.nz-p.nz*q.nr;
            if(std::abs(det)<1e-12 || std::abs(p.d1*q.nz-q.d1*p.nz)>1e-12*s) continue;
            vast.push_back({affien[a],affien[b],snij(affien[a],affien[b],0).r});
        }
        auto rond=[](double x){x=std::fmod(x,TWEEPI);return x<0?x+TWEEPI:x;};
        for(size_t im=0;im<lijnen.size();++im) {
            auto& m=lijnen[im];
            if(!m.prisma) continue;
            double begin=m.ha,span=rond(m.hb-m.ha);
            if(span>PI) {begin=m.hb;span=TWEEPI-span;}
            for(auto& v:vast) {
                if(!(v.r>m.pd)) continue;
                double w=wis::acos(m.pd/v.r);
                for(double f:{rond(m.pa-w),rond(m.pa+w)}) {
                    if(rond(f-begin)>span+1e-12) continue;
                    auto segs=segmenten(f);
                    Punt x=snij(v.a,v.b,f);
                    if(op_segment(v.a,x,segs) && op_segment(v.b,x,segs) && x.z>=zlo-eps && x.z<=zhi+eps)
                        h.push_back(f);
                }
            }
        }
        std::stable_sort(h.begin(),h.end());
        std::vector<double> u;
        for(double x:h) if(u.empty() || x>u.back()+1e-9) u.push_back(x);
        if(u.back()<TWEEPI) u.back()=TWEEPI;
        return u;
    }
};

Drager drager_van(const Lijn& l,double z) {
    if(l.prisma || (l.nr==0 && l.d1==0)) return plat();
    if(l.d1!=0) return {};
    if(l.nz==0) return cilinder({0,0,0},{0,0,1},l.d0);
    return kegel({0,0,z},{0,0,1},(l.d0-l.nz*z)/l.nr,wis::atan(-l.nz/l.nr));
}
}

void draadveeg(Schil& s,const Json& o) {
    Draad d;
    auto g=o.veld("gereedschap"),bw=o.veld("beweging"),w=o.veld("werkstuk"),op=o.veld("bewerking");
    if(!is_soort(*g,"profiel") || g->size()!=2) weiger("draad: gereedschap [\"profiel\", punten] verwacht");
    if(!bw || !is_soort(*bw,"schroef") || bw->size()!=2) weiger("draad: schroefbeweging verwacht");
    auto& b=(*bw)[1];
    auto as=b.veld("as"),sp=b.veld("spoed");
    if(!as || !sp) weiger("draad: as en spoed verwacht");
    if(b.veld("van") || b.veld("tot")) weiger("draad: een profiel veegt hier enkel langs een onbegrensde schroef");
    V3 o0=(*as)[0].v3(),o1=(*as)[1].v3();
    if(norm(o0)!=0 || o1[0]!=0 || o1[1]!=0 || !(o1[2]>0)) weiger("draad: schroefas buiten de z-as");
    d.spoed=sp->num();
    if(d.spoed==0) weiger("draad: spoed nul");
    if(!w || !op) weiger("draad: werkstuk en bewerking verwacht");
    auto profiel=d.punten((*g)[1]);
    Knoop werk=d.lees(*w),veeg;
    std::vector<std::pair<int,Knoop>> daarna;
    Knoop venster;
    bool met_venster=false;
    if(auto v=o.veld("venster")) {venster=d.lees(*v);met_venster=true;}
    if(auto n=o.veld("daarna")) for(auto& x:n->a) {
        if(x.soort!=Json::lijst || x.size()!=2 || x[0].soort!=Json::tekst) weiger("draad: [bewerking, vorm] verwacht");
        int k=x[0].s=="unie"?1:x[0].s=="verschil"?2:x[0].s=="doorsnede"?3:0;
        if(!k) weiger("draad: onbekende bewerking "+x[0].s);
        daarna.push_back({k,d.lees(x[1])});
    }
    if(d.bladen.empty() || d.rmax<=0) weiger("draad: geen vaste vorm");
    d.lijnen_maken(profiel);
    veeg.blad=int(d.bladen.size())-1;
    if(met_venster) {Knoop k;k.op=3;k.k={veeg,venster};veeg=k;}
    int bew=op->s=="unie"?1:op->s=="verschil"?2:op->s=="doorsnede"?3:0;
    if(!bew) weiger("draad: onbekende bewerking "+op->s);
    d.boom.op=bew;
    d.boom.k={werk,veeg};
    for(auto& [k,v]:daarna) {Knoop n;n.op=k;n.k={d.boom,v};d.boom=n;}

    // Doorsneden tussen de gebeurtenissen.
    auto h=d.gebeurtenissen();
    struct Deel {double a,b; std::vector<std::vector<int>> lussen;};
    std::vector<Deel> delen;
    // Een prismazijde volgt de hoek niet affien. Haar ontmoetingen met
    // bewegende hoekpunten zijn niet vooraf bepaald: toets daar dat de
    // doorsnede over het hele interval dezelfde blijft.
    auto kanon=[](std::vector<std::vector<int>> l) {
        for(auto& x:l) {
            auto best=x;
            for(size_t i=1;i<x.size();++i) {
                std::vector<int> y(x.begin()+i,x.end());
                y.insert(y.end(),x.begin(),x.begin()+i);
                if(y<best) best=y;
            }
            x=best;
        }
        std::stable_sort(l.begin(),l.end());
        return l;
    };
    for(size_t i=0;i+1<h.size();++i) {
        delen.push_back({h[i],h[i+1],d.snede((h[i]+h[i+1])/2)});
        bool prisma=false;
        for(auto& l:delen.back().lussen) for(int k:l) prisma|=d.lijnen[k].prisma;
        if(!prisma) continue;
        auto ref=kanon(delen.back().lussen);
        for(double t:{.125,.375,.625,.875})
            if(kanon(d.snede(h[i]+t*(h[i+1]-h[i])))!=ref)
                weiger("draad: prismazijde ontmoet een bewegend hoekpunt (gebeurtenis niet bepaald)");
    }
    // Vaste eindranden: horizontaal, onbeweeglijk en bij elke hoek aanwezig.
    std::map<int,int> telling;
    for(auto& x:delen) {
        std::map<int,int> hier;
        for(auto& l:x.lussen) for(int k:l) ++hier[k];
        for(auto [k,n]:hier) {
            auto& m=d.lijnen[k];
            if(k==d.as || (!m.prisma && m.nr==0 && m.d1==0)) {
                if(n!=1) telling[k]=-1000000;
                else ++telling[k];
            }
        }
    }
    std::vector<char> eind(d.lijnen.size(),0);
    for(auto [k,n]:telling) if(n==int(delen.size())) eind[k]=1;
    // Ketens per deel.
    std::map<std::pair<int,int>,std::vector<Interval>> ketens;
    for(auto& x:delen) {
        for(auto& l:x.lussen) {
            std::vector<size_t> e;
            for(size_t i=0;i<l.size();++i) if(eind[l[i]]) e.push_back(i);
            if(e.empty()) weiger("draad: lus zonder vast eindvlak");
            for(size_t j=0;j<e.size();++j) {
                Bouw k;
                k.voor=l[e[j]];
                k.na=l[e[(j+1)%e.size()]];
                for(size_t i=(e[j]+1)%l.size();i!=e[(j+1)%e.size()];i=(i+1)%l.size()) k.l.push_back(l[i]);
                auto& rij=ketens[{k.voor,k.na}];
                if(!rij.empty() && rij.back().b==x.a && rij.back().k==k) rij.back().b=x.b;
                else rij.push_back({x.a,x.b,k});
            }
        }
    }
    for(auto& [sl,rij]:ketens) {
        if(rij.front().a!=0 || rij.back().b!=TWEEPI) weiger("draad: wisselende lussen in de doorsnede");
        for(size_t i=1;i<rij.size();++i) if(rij[i].a!=rij[i-1].b) weiger("draad: wisselende lussen in de doorsnede");
        // Geen volledige cirkel als één rand.
        std::vector<Interval> fijn;
        for(auto& x:rij) {
            int n=std::max(1,int(std::ceil((x.b-x.a)/(PI/2)-1e-12)));
            for(int i=0;i<n;++i) fijn.push_back({x.a+(x.b-x.a)*i/n,i+1==n?x.b:x.a+(x.b-x.a)*(i+1)/n,x.k});
        }
        rij=fijn;
    }
    auto hoekpunten=[&](const Bouw& k,double f) {
        std::vector<int> l{k.voor};
        l.insert(l.end(),k.l.begin(),k.l.end());
        l.push_back(k.na);
        std::vector<Punt> p;
        for(size_t i=0;i+1<l.size();++i) p.push_back(d.snij(l[i],l[i+1],f));
        return p;
    };
    const double tol=1e-9*d.schaal;
    // Stroken.
    for(auto& [sl,rij]:ketens) {
        const size_t n=rij.size();
        for(size_t j=0;j<n;++j) {
            auto& x=rij[j];
            if(x.k.l.empty()) continue;
            auto& vorig=rij[(j+n-1)%n];
            auto& volgend=rij[(j+1)%n];
            auto hier_a=hoekpunten(x.k,x.a),hier_b=hoekpunten(x.k,x.b);
            auto ander_a=hoekpunten(vorig.k,j?x.a:TWEEPI),ander_b=hoekpunten(volgend.k,j+1<n?x.b:0.);
            ander_a.insert(ander_a.end(),hier_a.begin(),hier_a.end());
            ander_b.insert(ander_b.end(),hier_b.begin(),hier_b.end());
            std::vector<int> l{x.k.voor};
            l.insert(l.end(),x.k.l.begin(),x.k.l.end());
            l.push_back(x.k.na);
            for(size_t i=1;i+1<l.size();++i) {
                auto splits=[&](const std::vector<Punt>& p,const std::vector<Punt>& q) {
                    Punt A=p[i-1],B=p[i];
                    double dr=B.r-A.r,dz=B.z-A.z,L=wis::hypot(dr,dz);
                    std::vector<double> u{0};
                    if(L>tol) for(auto c:q) {
                        double t=((c.r-A.r)*dr+(c.z-A.z)*dz)/(L*L);
                        double e=wis::hypot(c.r-A.r-t*dr,c.z-A.z-t*dz);
                        if(e<tol && t*L>tol && (1-t)*L>tol) u.push_back(t);
                    }
                    std::stable_sort(u.begin()+1,u.end());
                    std::vector<double> v{0};
                    for(size_t k=1;k<u.size();++k) if((u[k]-v.back())*L>tol) v.push_back(u[k]);
                    v.push_back(1);
                    return v;
                };
                auto bu=splits(hier_a,ander_a),tu=splits(hier_b,ander_b);
                const Lijn L0=d.lijnen[l[i-1]],L1=d.lijnen[l[i]],L2=d.lijnen[l[i+1]];
                const double fa=x.a,fb=x.b;
                auto snij=[](const Lijn& p,const Lijn& q,double f) {
                    double det=p.nr*q.nz-p.nz*q.nr,u=p.d(f),v=q.d(f);
                    return Punt{(u*q.nz-v*p.nz)/det,(p.nr*v-q.nr*u)/det};
                };
                Veld f=[=](double u,double v) {
                    double ph=fa+(fb-fa)*v;
                    Punt A=snij(L0,L1,ph),B=snij(L1,L2,ph);
                    double r=A.r+u*(B.r-A.r),z=A.z+u*(B.z-A.z);
                    return V3{r*wis::cos(ph),r*wis::sin(ph),z};
                };
                Punt m=d.snij(l[i-1],l[i],(fa+fb)/2),m2=d.snij(l[i],l[i+1],(fa+fb)/2);
                Drager dr=drager_van(L1,(m.z+m2.z)/2);
                // Sporten van de onderrand naar de bovenrand zonder T-knopen.
                size_t a=0,c=0;
                while(a+1<bu.size() || c+1<tu.size()) {
                    size_t a2=a,c2=c;
                    if(a+1==bu.size()) ++c2;
                    else if(c+1==tu.size()) ++a2;
                    else if(std::abs(bu[a+1]-tu[c+1])<1e-12) {++a2;++c2;}
                    else if(bu[a+1]<tu[c+1]) ++a2;
                    else ++c2;
                    const double b0=bu[a],b1=bu[a2],t0=tu[c],t1=tu[c2];
                    s.stuk([=](double p,double q) {
                        double lo=b0+p*(b1-b0),hi=t0+p*(t1-t0);
                        return f(lo+q*(hi-lo),q);
                    },dr,true);
                    a=a2;c=c2;
                }
            }
        }
    }
    // Eindvlakken.
    for(size_t c=0;c<d.lijnen.size();++c) {
        if(!eind[c] || int(c)==d.as) continue;
        const std::vector<Interval>* voor=nullptr;
        const std::vector<Interval>* na=nullptr;
        for(auto& [sl,rij]:ketens) {
            if(sl.second==int(c)) voor=&rij;
            if(sl.first==int(c)) na=&rij;
        }
        if(!voor || !na) weiger("draad: eindvlak zonder buren");
        // Het hoekpunt aan het einde van de keten ervoor en aan het begin van die erna.
        auto spoor=[&](const std::vector<Interval>& rij,bool laatste,bool stijgend) {
            Lus l;
            std::vector<Kromme> k;
            for(auto& x:rij) {
                size_t idx=laatste?x.k.l.size():0;
                std::vector<int> ls{x.k.voor};
                ls.insert(ls.end(),x.k.l.begin(),x.k.l.end());
                ls.push_back(x.k.na);
                const Lijn p=d.lijnen[ls[idx]],q=d.lijnen[ls[idx+1]];
                const double fa=x.a,fb=x.b;
                k.push_back([=](double t) {
                    double ph=fa+(fb-fa)*t;
                    double det=p.nr*q.nz-p.nz*q.nr,u=p.d(ph),v=q.d(ph);
                    double r=(u*q.nz-v*p.nz)/det,z=(p.nr*v-q.nr*u)/det;
                    return V3{r*wis::cos(ph),r*wis::sin(ph),z};
                });
            }
            if(stijgend) return Lus(k.begin(),k.end());
            for(auto i=k.rbegin();i!=k.rend();++i) l.push_back(om(*i));
            return l;
        };
        auto P=hoekpunten((*voor)[0].k,(*voor)[0].a).back();
        auto Q=hoekpunten((*na)[0].k,(*na)[0].a).front();
        bool bodem=Q.r>P.r;
        // Beide sporen houden hun kant: geen wissel van binnen en buiten, geen as bij sommige hoeken.
        for(auto& x:*voor) for(double f:{x.a,x.b})
            if((hoekpunten(x.k,f).back().r<=tol)!=(P.r<=tol)) weiger("draad: eindvlak raakt de as bij sommige hoeken");
        for(auto& x:*na) for(double f:{x.a,x.b})
            if((hoekpunten(x.k,f).front().r<=tol)!=(Q.r<=tol)) weiger("draad: eindvlak raakt de as bij sommige hoeken");
        Punt binnen=bodem?P:Q;
        Lus bl=bodem?spoor(*na,false,false):spoor(*voor,true,true);
        std::vector<Lus> gaten;
        if(binnen.r>tol) gaten.push_back(bodem?spoor(*voor,true,true):spoor(*na,false,false));
        s.vlak(bl,gaten);
    }
}
}
