// Schroefbeweging van een lichaam. In het asstelsel blijft (r,z-h*phi)
// vast langs een baan met stijging h per radiaal. Op een cilinder r=constant
// liggen de uitersten op een ribbe of op n.v=0. We volgen die krommen in
// hun eigen parameter (ook bij verticale raaklijn in het r,z-vlak).
#include "veeglichaam.h"
#include "swept10kromme.h"
#include <set>
#include "wis.h"

namespace wkern::lichaam {
namespace {
using dv::Stelsel;
using dv::hoek_rond;

struct Gang {
    Stelsel s;
    Beweging b;
    double h;
    double stijging(double a) const {
        const double n=a/(2*PI);
        return n*(b.spoed+n*b.groei);
    }
    double draaihoek(double dz) const {
        if (b.groei==0) return dz/h;
        const double d=b.spoed*b.spoed+4*b.groei*dz;
        if (d<=0) weiger("schroef: niet-monotone stijging");
        return 4*PI*dz/(b.spoed+std::sqrt(d));
    }
    V3 pool(double r,double a,double z) const {return s.terug({r*wis::cos(a),r*wis::sin(a),z});}
    V3 op(V3 p,double a,double z) const {
        const double c=wis::cos(a),d=wis::sin(a);
        return s.terug({c*p[0]-d*p[1],d*p[0]+c*p[1],z});
    }
    Drager mantel(double r) const {return cilinder(s.p,s.a,r);}
};

struct Profiel {
    // Vanaf de kleinste straal naar buiten, onder en boven in z-h*phi.
    Lus onder,boven;
    double binnen=0,buiten=0,referentie=0;
};

// Splits alleen bij overgangen tussen beschrijvenden. Een extremum
// van een onzichtbare raakkromme vraagt geen extra vlak in de schil.
Lus contact(const Schaduw& sch,double a,double b,int zin,bool spline) {
    std::vector<Envelop> takken;
    for (auto e:sch.envelop(a,b,zin)) {
        if (!takken.empty() && takken.back().s==e.s) takken.back().q1=e.q1;
        else takken.push_back(e);
    }
    Lus uit;
    for (auto e:takken) {
        const auto& stuk=sch.S[e.s];
        const auto f=sch.K[stuk.k].f;
        auto parameter=[&](double q) {
            if (std::abs(q-stuk.r0)<1e-13*b) return stuk.s0;
            if (std::abs(q-stuk.r1)<1e-13*b) return stuk.s1;
            return sch.sigma(stuk,q);
        };
        const double x=parameter(e.q0),y=parameter(e.q1);
        std::vector<double> kn{x};
        if (spline) {
            for (double t=std::floor(std::min(x,y))+1;t<std::max(x,y);t+=1)
                if (std::min(std::abs(x-t),std::abs(y-t))>1e-12) kn.push_back(t);
            if (x>y) std::reverse(kn.begin()+1,kn.end());
        }
        kn.push_back(y);
        for (size_t j=1;j<kn.size();++j) {
            const double l=kn[j-1],r=kn[j];
            uit.push_back([=](double u){V3 p,d; f(l+(r-l)*u,p,d); return p;});
        }
    }
    if (uit.empty()) weiger("schroef: onvolledige omhullende");
    return uit;
}

Profiel omhullende(const std::vector<swept10::Kromme>& krommen,double h,double R,bool spline) {
    const auto takken=stukken(krommen);
    if (takken.empty()) weiger("schroef: geen regelmatige karakteristieken");
    double a=1e300,b=0,hm=0;
    for (auto& t:takken) {
        b=std::max({b,t.r0,t.r1});
        if (std::min(t.r0,t.r1)>=a) continue;
        a=std::min(t.r0,t.r1);
        V3 p,d;
        krommen[t.k].f(t.r0<t.r1?t.s0:t.s1,p,d);
        hm=wis::atan2(p[1],p[0]);
    }
    b=std::min(b,R);
    if (!(a>1e-9*R && b>a+1e-9*R)) weiger("schroef: raaklijn op de as of buiten het werkstuk");
    const Schaduw sch{krommen,takken,h,hm};
    return {contact(sch,a,b,-1,spline),contact(sch,a,b,1,spline),a,b,hm};
}

// Voor een recht prisma is de hoogte op elke snijdende cirkel tussen
// deksels vrij. Dus de twee uiterste hoeken op de veelhoek, elk op een
// ander deksel, volstaan. Ook geldig bij variabele stijging.
Profiel prismaprofiel(const dv::Vorm& t,double R,double hoekspan) {
    const auto Q=t.veelhoek((t.zlo+t.zhi)/2,0);
    if (Q.size()<3) weiger("schroef: lege prismadoorsnede");
    const size_t n=Q.size();
    int minima=0;
    for (size_t i=0;i<n;++i) {
        const auto p=Q[i].p, e=dv::min2(Q[(i+1)%n].p,p), d=dv::min2(p,Q[(i+n-1)%n].p);
        if (wis::hypot(Q[i].dp[0],Q[i].dp[1])>1e-11) weiger("schroef: scheef prisma");
        if (dv::in2(p,d)<=0 && dv::in2(p,e)>=0 && wis::hypot(p[0],p[1])<R) ++minima;
        const double l=dv::in2(e,e), u=-dv::in2(p,e)/l;
        if (u>0 && u<1 && std::abs(dv::kr(p,e))<R*std::sqrt(l)) ++minima;
    }
    const auto rho=dv::rho_veelhoek(Q);
    const double a=rho.a,hm=wis::atan2(rho.pa[1],rho.pa[0]);
    if (minima!=1 || !(a>1e-9*R && a<R && rho.b>R))
        weiger("schroef: geen enkelvoudige prismasnede tot aan de staafmantel");
    if (hoekspan>=2*PI) weiger("schroef: windingen overlappen tot op de bodem");
    auto zijde=[&](double b,int zin) {
        Lus l;
        for (auto k:dv::takken_hoek(Q,a,b,hm,zin)) {
            const auto p=Q[k.ie].p, e=dv::min2(Q[(k.ie+1)%n].p,p);
            auto op=[&](double u){return V3{p[0]+u*e[0],p[1]+u*e[1],zin>0?t.zlo:t.zhi};};
            const V3 x=op(k.t0),y=op(k.t1);
            if (norm(y-x)>1e-11*R) l.push_back(lijn(x,y));
        }
        if (l.empty()) weiger("schroef: geen snijdende beitelrand");
        return l;
    };
    auto hoek=[&](double r,int teken) {
        double v; int i,sg;
        if (!dv::uiterste_hoek(Q,r,hm,teken,v,i,sg)) weiger("schroef: ontbrekende hoekgrens");
        return v;
    };
    // Op elke ribbe loopt de hoek monotoon. Als aanliggende windingen
    // elkaar ontmoeten, knippen op hun eerste gemeenschappelijke helix.
    double breed=hoekspan;
    bool monotoon=true;
    for (int zin:{1,-1}) {
        double uiterste=0;
        for (auto& f:zijde(R,zin)) {
            auto v=[=](V3 p){return zin*(hoek_rond({p[0],p[1]},hm)-hm);};
            uiterste=std::max({uiterste,v(f(0)),v(f(1))});
            if (v(f(1))<v(f(0))-1e-12) monotoon=false;
        }
        breed+=uiterste;
    }
    double b=R;
    if (breed>=2*PI) {
        if (!monotoon) weiger("schroef: meerdere mogelijke kamstralen");
        double lo=a,hi=R;
        for (int i=0;i<60;++i) {
            const double m=(lo+hi)/2;
            (hoekspan+hoek(m,1)-hoek(m,-1)<2*PI?lo:hi)=m;
        }
        b=(lo+hi)/2;
    }
    return {zijde(b,1),zijde(b,-1),a,b,hm};
}

// Sluit een reeks gelijk verdeelde horizontale doorsneden met de
// overeenkomstige mantelstukken. Afgeknotte banen kunnen tot één punt
// samentrekken op een van beide eindvlakken.
struct Band {
    Veld f; // parameters langs de doorsnede en absolute z
    Drager d;
};
using Omtrek=std::vector<Band>;
Lus doorsnede(const Omtrek& c,double z,double schaal) {
    Lus uit;
    for (const auto& band:c) {
        auto f=band.f;
        if (norm(f(1,z)-f(0,z))>1e-10*schaal) uit.push_back([=](double u){return f(u,z);});
    }
    return uit;
}
void mantels(Schil& m,const Omtrek& c,double laag,double hoog,double hoek,bool keer=false) {
    if (!(hoog>laag && hoek>=0 && hoek<=512*PI)) weiger("schroef: ongeldige lengte of te veel windingen");
    const int n=std::max(1,int(std::ceil(hoek/(8*PI)-1e-12)));
    for (int j=0;j<n;++j) {
        const double a=laag+(hoog-laag)*j/n,b=laag+(hoog-laag)*(j+1)/n;
        for (const auto& band:c) {
            auto f=band.f;
            m.stuk([=](double u,double v){return f(u,a+(b-a)*v);},band.d,keer);
        }
    }
}

void door_staaf(Schil& m,Gang g,const Profiel& p,double laag,double hoog,double stop,double top) {
    const double hm=p.referentie;
    auto hoek=[=](V3 x,double z) {
        return hoek_rond({x[0],x[1]},hm)+std::min(g.b.tot,g.draaihoek(z-x[2]));
    };
    Omtrek c;
    auto boog=[&](V3 x,V3 y,double r,bool buiten) {
        auto span=[=](double z){return hoek(y,z)-hoek(x,z)+(buiten?2*PI:0);};
        if (span(laag)<-1e-9) weiger("schroef: zelfdoorsnijdende kanaalwand");
        const double da=std::max(span(laag),span(top));
        if (da<1e-10) return;
        const int n=std::max(1,int(std::ceil(da/PI)));
        for (int i=0;i<n;++i)
            c.push_back({[=](double u,double z){
                return g.pool(r,hoek(x,z)+(u+i)/n*span(z),z);
            },g.mantel(r)});
    };
    auto wand=[&](Kromme k) {
        c.push_back({[=](double u,double z){
            const auto x=k(u);
            return g.op(x,std::min(g.b.tot,g.draaihoek(z-x[2])),z);
        },{}});
    };
    boog(p.boven.front()(0),p.onder.front()(0),p.binnen,false);
    for (auto& k:p.onder) wand(k);
    const size_t voor=c.size();
    boog(p.onder.back()(1),p.boven.back()(1),p.buiten,true);
    const size_t na=c.size();
    for (auto& k:om(p.boven)) wand(k);
    m.vlak(om(doorsnede(c,laag,p.buiten)));
    const double zref=p.boven.front()(0)[2];
    auto span=[=](double a,double b) {return g.draaihoek(b-zref)-g.draaihoek(a-zref);};
    if (stop>laag) mantels(m,c,laag,std::min(stop,top),span(laag,std::min(stop,top)));
    if (stop<top) {
        if (stop<=laag || top>=hoog) weiger("schroef: onvolledige eindstand in de staaf");
        for (size_t i=1;i<voor;++i) c[i].d=plat();
        mantels(m,c,stop,top,span(stop,top));
    }
    if (top==hoog) m.vlak(doorsnede(c,hoog,p.buiten));
    else {
        // De schijf boven de eindstand is heel. Enkel het uitgesneden
        // deel van de cirkel wordt aan de onderzijde opnieuw begrensd.
        Omtrek vol(c.begin()+voor,c.begin()+na),kap(c.begin()+na,c.end());
        kap.insert(kap.end(),c.begin(),c.begin()+voor);
        const double a=hoek(p.boven.back()(1),top), b=hoek(p.onder.back()(1),top);
        if (!(b>a && b-a<PI)) weiger("schroef: te brede eindsnede");
        const double r=p.buiten;
        vol.push_back({[=](double u,double){return g.pool(r,a+(b-a)*u,top);},g.mantel(r)});
        kap.push_back({[=](double u,double){return g.pool(r,b+(a-b)*u,top);},g.mantel(r)});
        m.vlak(doorsnede(kap,top,r));
        for (auto& band:vol) {
            const auto f=band.f;
            band.f=[=](double u,double z){return f(u,top)+(z-top)*g.s.a;};
        }
        mantels(m,vol,top,hoog,0);
        m.vlak(doorsnede(vol,hoog,r));
    }
}

// Ingesloten radiaal prisma. De uiterste straal ligt op twee hoekpunten.
// Boven de buitenste zijwand blijven daarom aanvankelijk twee afzonderlijke
// bogen op dezelfde cirkel over. De twee standen van de wand snijden elkaar
// op de bissectrice totdat hun snijpunt de hoekpunten bereikt.
void ingesloten(Schil& m,Gang g,const Doos& doos,double R,double laag,double hoog) {
    const auto as=g.s.a;
    auto radial=doos.e[0];
    if (std::abs(dot(radial,as))>1e-11 || norm(doos.e[2]-as)>1e-11 ||
        g.b.groei || g.b.uitloop) weiger("schroef: holte vraagt een radiaal prisma met vaste spoed");
    g.s.u=radial;
    g.s.v=kruis(as,radial);
    const auto o=g.s.naar(doos.o);
    const double a=o[0]+doos.lo[0],b=o[0]+doos.hi[0],c=o[1]+doos.hi[1];
    const double p=o[2]+doos.lo[2],q=o[2]+doos.hi[2],h=g.h;
    const double r=wis::hypot(b,c),gamma=wis::atan2(c,b),d=(q-p)/h,T=g.b.tot-g.b.van;
    if (!(a>0 && c>0 && r<R && std::abs(c+o[1]+doos.lo[1])<1e-11*R &&
          T>d && d>2*gamma && d+2*wis::atan2(c,a)<2*PI-1e-9))
        weiger("schroef: geen gescheiden windingen met gesloten buitenwand");
    const double z0=p+h*g.b.van,z1=q+h*g.b.tot;
    if (!(laag<z0 && z1<hoog)) weiger("schroef: holte raakt eindvlak");

    Omtrek vol;
    for (int i=0;i<2;++i) vol.push_back({[=](double u,double z){
        return g.pool(R,PI*(u+i),z);
    },g.mantel(R)});
    mantels(m,vol,laag,hoog,0);
    m.vlak(om(doorsnede(vol,laag,R)));
    m.vlak(doorsnede(vol,hoog,R));
    m.deel=-1;

    const auto links=[=](double z){return std::max(g.b.van,(z-q)/h);};
    const auto rechts=[=](double z){return std::min(g.b.tot,(z-p)/h);};
    const double start=q+h*g.b.van,stop=p+h*g.b.tot;
    const std::vector<double> kn{z0,z0+2*h*gamma,start,stop,z1-2*h*gamma,z1};
    for (size_t j=1;j<kn.size();++j) {
        const double l=kn[j-1],s=kn[j],mid=(l+s)/2;
        const bool open=rechts(mid)-links(mid)<2*gamma;
        const Drager dl=l<start?plat():Drager{},dr=s>stop?plat():Drager{};
        Omtrek lus;
        auto breedte=[=](double z) {return (rechts(z)-links(z))*(open?1.:0.5)+(open?0.:gamma);};
        lus.push_back({[=](double u,double z){return g.op({a,-c*u,0},links(z),z);},dl});
        lus.push_back({[=](double u,double z){return g.op({a+(b-a)*u,-c,0},links(z),z);},dl});
        lus.push_back({[=](double u,double z){
            return g.pool(r,links(z)-gamma+u*breedte(z),z);
        },g.mantel(r)});
        if (open) {
            auto y=[=](double z){return b*wis::tan((rechts(z)-links(z))/2);};
            lus.push_back({[=](double u,double z){return g.op({b,-c+(c-y(z))*u,0},rechts(z),z);},dr});
            lus.push_back({[=](double u,double z){return g.op({b,c-(c-y(z))*(1-u),0},links(z),z);},dl});
        }
        lus.push_back({[=](double u,double z){
            return g.pool(r,rechts(z)+gamma-(1-u)*breedte(z),z);
        },g.mantel(r)});
        lus.push_back({[=](double u,double z){return g.op({b-(b-a)*u,c,0},rechts(z),z);},dr});
        lus.push_back({[=](double u,double z){return g.op({a,c*(1-u),0},rechts(z),z);},dr});
        lus.push_back({[=](double u,double z){
            return g.pool(a,(1-u)*rechts(z)+u*links(z),z);
        },g.mantel(a)});
        mantels(m,lus,l,s,(s-l)/h,true);
        if (l==z0) m.vlak(doorsnede(lus,l,R));
        if (s==z1) m.vlak(om(doorsnede(lus,s,R)));
    }
    m.deel=0;
}

void staaf(Schil& m,Gang g,const Json& tool,const Json& werk) {
    const V3 x=g.s.naar(werk[1].v3()),y=g.s.naar(werk[2].v3());
    const double R=werk[3].num(),laag=std::min(x[2],y[2]),hoog=std::max(x[2],y[2]);
    if (!(R>0 && hoog>laag && wis::hypot(x[0],x[1])<1e-11*R && wis::hypot(y[0],y[1])<1e-11*R))
        weiger("schroef: staaf niet op de as");
    const double start=g.stijging(g.b.van),eind=g.stijging(g.b.tot);
    if (is_soort(tool,"doos") || is_soort(tool,"veelvlak")) {
        const auto t=dv::lees_vorm(tool,g.s);
        for (double z:t->knik) if (z>t->zlo+1e-10*R && z<t->zhi-1e-10*R)
            weiger("schroef: wisselende prismadoorsnede");
        if (is_soort(tool,"doos") && t->zlo+start>laag && t->zhi+eind<hoog) {
            ingesloten(m,g,lees_doos(tool),R,laag,hoog);
            return;
        }
        if (!(t->zhi+start<laag && t->zlo+eind>laag)) weiger("schroef: startvlak binnen de staaf");
        const double span=g.draaihoek(laag-t->zlo)-g.draaihoek(laag-t->zhi);
        const auto p=prismaprofiel(*t,R,span);
        if (p.buiten<R && (g.b.groei || t->zlo+eind<=hoog)) weiger("schroef: veranderlijke kamstraal");
        if (g.b.uitloop) {
            // Terugtrekking langs de lokale +x-as. In de staaf alleen
            // een radiaal steunvlak, zodat de laatste stand alles dekt.
            if (!is_soort(tool,"doos") || tool.size()!=3 || p.onder.size()!=1 || p.boven.size()!=1 ||
                std::abs(p.referentie)>1e-12 || lees_doos(tool).hi[0]<R || norm(g.s.u-V3{1,0,0})>1e-12)
                weiger("schroef: terugtrekking buiten de eindstand");
        }
        door_staaf(m,g,p,laag,hoog,t->zlo+eind,std::min(hoog,t->zhi+eind));
    } else {
        if (g.b.groei || g.b.uitloop) weiger("schroef: variabele stijging alleen voor rechte prisma's");
        std::string reden;
        const auto k=lees_krommen(tool,g.s,g.h,R,reden);
        if (!reden.empty()) weiger("schroef: "+reden);
        // De projectie bij h=0 bepaalt het hoogtebereik binnen de staaf.
        const bool spline=is_soort(tool,"spline_staaf");
        const auto vlak=omhullende(lees_krommen(tool,g.s,0,R,reden),0,R,spline);
        for (auto& l:{vlak.boven,vlak.onder}) for (auto& f:l) for (int i=0;i<=128;++i) {
            const double z=f(i/128.)[2];
            if (!(z+start<laag-1e-6*R && z+eind>hoog+1e-6*R))
                weiger("schroef: onvolledige doorgang van het gereedschap");
        }
        const auto p=omhullende(k,g.h,R,spline);
        if (p.buiten<R) weiger("schroef: kanaal bereikt de buitenmantel niet");
        const auto takken=stukken(k);
        const Schaduw sch{k,takken,g.h,p.referentie};
        for (int i=0;i<=128;++i) {
            const double r=std::min(R,p.binnen+(R-p.binnen)*i/128);
            double a,b; size_t j;
            if (!sch.uiterst(r,1,a,j) || !sch.uiterst(r,-1,b,j) || a-b>=g.b.spoed*(1-1e-8))
                weiger("schroef: windingen raken elkaar bij gebogen gereedschap");
        }
        door_staaf(m,g,p,laag,hoog,hoog,hoog);
    }
}

struct Sector {
    double r[2],z[2],a[2];
    double hoek(double t) const {return a[0]+t*(a[1]-a[0]);}
    double hoogte(double t) const {return z[0]+t*(z[1]-z[0]);}
};

// Hoekvenster uit omgeschreven bollen rond beide asuiteinden.
// Alleen een enkelvoudige doorgang laat de start- en eindstand weg.
void doorgang(const Json& j,Gang g,Sector w) {
    if (is_soort(j,"unie")) {
        for (size_t i=1;i<j.size();++i) doorgang(j[i],g,w);
        return;
    }
    const bool bal=is_soort(j,"bol"),k=is_soort(j,"kegel");
    if (!bal && !k && !is_soort(j,"cilinder")) weiger("schroefsector: onbekend hoekvenster");
    const double r=bal?j[2].num():k?std::max(j[3].num(),j[4].num()):j[3].num();
    if (!(r>0)) weiger("schroefsector: lege straal");
    for (int i=1;i<=(bal?1:2);++i) {
        const auto p=g.s.naar(j[i].v3());
        const double d=wis::hypot(p[0],p[1]),a=hoek_rond({p[0],p[1]},w.hoek(.5)-.5*(g.b.van+g.b.tot));
        if (!(d>r)) weiger("schroefsector: gereedschap rond de as");
        const double e=wis::asin(r/d);
        if (!(a+g.b.van+e<w.a[0] && a+g.b.van-e>w.a[1]-2*PI &&
              a+g.b.tot-e>w.a[1] && a+g.b.tot+e<w.a[0]+2*PI))
            weiger("schroefsector: eindstand of tweede doorgang in het werkstuk");
    }
}

// Een cilinder dwars door beide platte kappen, as tangentieel
// gekanteld. In het vlak loodrecht op de gereedschapsas ligt het
// raakpunt op straal (u,v) met v=m*u. n.v=0 elimineert daar y.
void door_kappen(Schil& model,Gang g,Sector w,V3 A,V3 B,double r) {
    if (A[2]>B[2]) std::swap(A,B);
    const auto M=.5*(A+B),n=eenheid(B-A);
    const double D=wis::hypot(M[0],M[1]),c=n[2],s=(M[0]*n[1]-M[1]*n[0])/D,h=g.h;
    if (!(D>r && c>0 && std::abs(n[0]*M[0]+n[1]*M[1])<1e-12*D))
        weiger("schroefsector: cilinderas niet tangentieel gekanteld");
    const double a=hoek_rond({M[0],M[1]},w.hoek(.5)-.5*(g.b.van+g.b.tot));
    const double q0=w.z[0]-M[2]-h*(w.a[1]-a),q1=w.z[1]-M[2]-h*(w.a[0]-a);
    const double Z=std::max(std::abs(q0),std::abs(q1)),X=D-r,H=std::abs(s)*h;
    // Ondergrens op de afgeleide naar m en dus een bovengrens
    // op |m|. Ook de koorde tussen beide uitersten moet passen:
    // op vaste (u,v) is z-h*phi strikt stijgend langs de as.
    const double C=c*(c*D-s*h),d=C-s*s*r-H*(c+H*D/(X*X));
    if (!(d>0 && c*X>H)) weiger("schroefsector: meerdere raakkrommen mogelijk");
    const double lim=std::abs(s)*Z/d,V=r*lim,P=(V+std::abs(s)*Z)/(c*X-H);
    if (!(Z+h*P+std::abs(s)*V<c*norm(B-A)/2 && X>w.r[0] &&
          wis::hypot(D+r,(V+std::abs(s)*Z)/(c-H/X))<w.r[1]))
        weiger("schroefsector: schuine cilinder snijdt niet vrij door beide kappen");
    for (int i=0;i<2;++i) {
        model.deel=i;
        const double teken=i?1.:-1.;
        Veld wand=[=](double u,double v) {
            double l=-lim,t=lim;
            const double z=w.hoogte(v),f=w.hoek(u),q=z-M[2]-h*(f-a);
            for (int j=0;j<52;++j) {
                const double m=(l+t)/2,x=teken*r/std::sqrt(1+m*m);
                const double psi=wis::atan(m*(c-s*h/(D+x)));
                (m*(C-s*s*x)-s*h*psi<s*q?l:t)=m;
            }
            const double m=(l+t)/2,x=D+teken*r/std::sqrt(1+m*m);
            return g.pool(wis::hypot(x,m*(c*x-s*h)),f,z);
        };
        Veld mantel=[=](double u,double v){return g.pool(w.r[i],w.hoek(u),w.hoogte(v));};
        model.stuk(mantel,g.mantel(w.r[i]),i==0);
        model.stuk(wand,{},i==1);
        const auto binnen=i?wand:mantel,buiten=i?mantel:wand;
        for (int j=0;j<2;++j) {
            auto tussen=[=](double u,double v,double t){
                return (1-t)*binnen(u,v)+t*buiten(u,v);
            };
            model.stuk([=](double t,double u){return tussen(u,j,t);},plat(),j==0);
            model.stuk([=](double t,double v){return tussen(j,v,t);},plat(),j==1);
        }
    }
    model.deel=0;
}

// Trek de veeg af in de vier platte grensvlakken. De gesplitste
// sectorranden en snijkrommen lopen al met het materiaal links.
void sluit(Schil& m,Lus randen,double schaal) {
    std::vector<Lus> lussen;
    std::vector<V3> vectoren;
    while (!randen.empty()) {
        Lus l{randen.back()}; randen.pop_back();
        const auto p=l[0](0);
        while (norm(p-l.back()(1))>1e-9*schaal) {
            const auto q=l.back()(1);
            const auto i=std::find_if(randen.begin(),randen.end(),[&](auto& f){return norm(q-f(0))<1e-9*schaal;});
            if (i==randen.end()) weiger("schroefsector: grensvlak niet gesloten");
            l.push_back(*i);
            randen.erase(i);
        }
        V3 som{},vorige{};
        for (auto& f:l) for (int i=1;i<=16;++i) {
            const auto v=f(i/16.)-p;
            som=som+kruis(vorige,v);
            vorige=v;
        }
        lussen.push_back(std::move(l));
        vectoren.push_back(som);
        if (norm(som)>norm(vectoren.front())) {
            std::swap(vectoren.front(),vectoren.back());
            std::swap(lussen.front(),lussen.back());
        }
    }
    if (lussen.empty()) weiger("schroefsector: leeg grensvlak");
    // Een open sleuf kan een deksel opdelen in twee losse vlakken.
    for (size_t j=1;j<vectoren.size();++j)
        if (dot(vectoren[j],vectoren[0])>0) {
            if (lussen.size()!=2) weiger("schroefsector: gaten in een gedeeld grensvlak");
            for (auto& l:lussen) m.vlak(std::move(l));
            return;
        }
    auto buiten=lussen.front();
    lussen.erase(lussen.begin());
    m.vlak(std::move(buiten),std::move(lussen));
}

// Een profielstuk in de schroefschaduw. Op elke sectorhoek beperken de
// kappen het domein van de karakteristiek. De snijpunten lopen mee als
// parameterranden, zodat ook een kegelwand één glad stuk blijft.
using Tak=std::function<V2(double)>;
struct Knip {
    int links=-1,rechts=-1; // -1 volledige rand, 0 onderkap, 1 bovenkap
    double a=0,b=1;
};
double nulpunt(Tak const& f,double z,double a,double b) {
    if (f(a)[1]==z) return a;
    if (f(b)[1]==z) return b;
    const bool stijgt=f(a)[1]<z;
    for (int i=0;i<54;++i) {
        const double t=(a+b)/2;
        ((f(t)[1]<z)==stijgt?a:b)=t;
    }
    return (a+b)/2;
}
Knip knip(Tak const& f,double dz,Sector w) {
    Knip k;
    auto code=[=](double z){return z<w.z[0]?0:z>w.z[1]?1:-1;};
    int v=code(f(0)[1]+dz);
    bool bereikt=v<0;
    for (int j=1;j<=64;++j) {
        int t=code(f(j/64.)[1]+dz);
        if (t==v) continue;
        if (v>=0) {
            if (bereikt) weiger("schroefsector: meerdere intervallen op een tak");
            k.links=v;
            k.a=nulpunt(f,w.z[v]-dz,(j-1)/64.,j/64.);
            bereikt=true;
        }
        if (t>=0) {
            k.rechts=t;
            k.b=nulpunt(f,w.z[t]-dz,(j-1)/64.,j/64.);
        }
        v=t;
    }
    if (!bereikt) k.a=k.b=0;
    return k;
}

void sector(Schil& m,Gang g,const Json& tool,const Json& werk) {
    const Sector w{{werk[1][0].num(),werk[1][1].num()},{werk[2][0].num(),werk[2][1].num()},
                   {werk[3][0].num()*PI/180,werk[3][1].num()*PI/180}};
    if (!(w.r[0]>0 && w.r[1]>w.r[0] && w.z[1]>w.z[0] && w.a[1]>w.a[0] &&
          w.a[1]-w.a[0]<PI && !g.b.groei && !g.b.uitloop)) weiger("schroefsector: ongeldige maten of beweging");
    doorgang(tool,g,w);
    // Een bol of staande kegelstomp snijdt elke concentrische cilinder
    // in één stuk. Dit blijft zo bij een unie met gemeenschappelijke as
    // en middelpunt op de cilinderas, binnen de beide eindvlakken.
    if (is_soort(tool,"cilinder") || is_soort(tool,"kegel")) {
        const auto a=g.s.naar(tool[1].v3()),b=g.s.naar(tool[2].v3());
        if (wis::hypot(b[0]-a[0],b[1]-a[1])>1e-11*norm(b-a)) {
            if (is_soort(tool,"kegel")) weiger("schroefsector: scheve kegelstomp");
            door_kappen(m,g,w,a,b,tool[3].num());
            return;
        }
    } else if (is_soort(tool,"unie")) {
        if (tool.size()!=3) weiger("schroefsector: geen samenhangsbewijs voor deze unie");
        const auto& bal=is_soort(tool[1],"bol")?tool[1]:tool[2];
        const auto& cil=is_soort(tool[1],"bol")?tool[2]:tool[1];
        if (!is_soort(bal,"bol") || !is_soort(cil,"cilinder")) weiger("schroefsector: ongelijksoortige delen");
        const auto c=g.s.naar(bal[1].v3()),a=g.s.naar(cil[1].v3()),b=g.s.naar(cil[2].v3());
        if (wis::hypot(a[0]-c[0],a[1]-c[1])+wis::hypot(b[0]-c[0],b[1]-c[1])>1e-11*w.r[1] ||
            (a[2]-c[2])*(b[2]-c[2])>0) weiger("schroefsector: bol niet op de staande cilinderas");
    }
    std::string reden;
    const auto p=omhullende(lees_krommen(tool,g.s,g.h,w.r[1],reden),g.h,w.r[1],false);
    if (!(p.binnen>w.r[0] && p.buiten<w.r[1])) weiger("schroefsector: snede raakt de mantel");
    Lus zijde[2],kap[2];
    auto wand=[&](Tak f,Drager d) {
        const auto k0=knip(f,g.h*w.a[0],w),k1=knip(f,g.h*w.a[1],w);
        if (k0.b<=k0.a && k1.b<=k1.a && knip(f,g.h*w.hoek(.5),w).b==0) return;
        if (k0.b<=k0.a || k1.b<=k1.a || k0.links!=k1.links || k0.rechts!=k1.rechts)
            weiger("schroefsector: knik passeert een deksel binnen de sector");
        Veld v=[=](double u,double t){
            const double a=w.hoek(t),dz=g.h*a;
            auto grens=[&](int i,double x,double y){
                if (i<0 || t==0) return x;
                if (t==1) return y;
                return nulpunt(f,w.z[i]-dz,std::min(x,y),std::max(x,y));
            };
            const double l=grens(k0.links,k0.a,k1.a),r=grens(k0.rechts,k0.b,k1.b);
            const auto q=f(l+(r-l)*u);
            return g.pool(q[0],a,q[1]+dz);
        };
        m.stuk(v,d);
        zijde[0].push_back([=](double u){return v(1-u,0);});
        zijde[1].push_back([=](double u){return v(u,1);});
        if (k0.links>=0) kap[k0.links].push_back([=](double t){return v(0,t);});
        if (k0.rechts>=0) kap[k0.rechts].push_back([=](double t){return v(1,1-t);});
    };
    const double hm=p.referentie;
    auto schaduw=[=](V3 x){return V2{wis::hypot(x[0],x[1]),x[2]-g.h*hoek_rond({x[0],x[1]},hm)};};
    for (auto k:p.onder) wand([=](double u){return schaduw(k(u));},{});
    for (auto k:om(p.boven)) wand([=](double u){return schaduw(k(u));},{});
    for (int i=0;i<2;++i) {
        const double a=schaduw(i?p.onder.back()(1):p.boven.front()(0))[1];
        const double b=schaduw(i?p.boven.back()(1):p.onder.front()(0))[1];
        const double r=i?p.buiten:p.binnen;
        if (std::abs(b-a)>1e-10*w.r[1])
            wand([=](double u){return V2{r,a+(b-a)*u};},g.mantel(r));
    }
    for (int i=0;i<2;++i) for (int j=0;j<2;++j) {
        std::vector<double> rr{w.r[0],w.r[1]};
        for (auto& f:zijde[i]) for (double t:{0.,1.}) {
            const V3 x=g.s.naar(f(t));
            if (std::abs(x[2]-w.z[j])<1e-10*w.r[1]) rr.push_back(wis::hypot(x[0],x[1]));
        }
        std::stable_sort(rr.begin(),rr.end());
        if (rr.size()%2) weiger("schroefsector: onvolledige snede op ribbe");
        for (size_t k=0;k<rr.size();k+=2) {
            auto x=g.pool(rr[k],w.a[i],w.z[j]),y=g.pool(rr[k+1],w.a[i],w.z[j]);
            if (i!=j) std::swap(x,y);
            zijde[i].push_back(lijn(x,y));
            kap[j].push_back(lijn(y,x));
        }
    }
    for (int i=0;i<2;++i) {
        auto f=[=](double u,double v){return g.pool(w.r[i],w.hoek(u),w.hoogte(v));};
        m.stuk(f,g.mantel(w.r[i]),i==0);
        for (int j=0;j<2;++j) {
            zijde[j].push_back([=](double v){return f(j,i==j?1-v:v);});
            kap[j].push_back([=](double u){return f(i==j?u:1-u,j);});
        }
    }
    for (int i=0;i<2;++i) {
        sluit(m,kap[i],w.r[1]);
        sluit(m,zijde[i],w.r[1]);
    }
}

// Convexe romp. Als n.v op elk steunvlak zijn teken behoudt in het
// hele hoekvenster tussen mogelijke passages, snijdt een baan het
// lichaam in één interval. De gemeenschappelijke grens van de voor-
// en achtervlakken bestaat dan precies uit de meelopende ribben.
void vrije_romp(Schil& m,Gang g,const Json& tool) {
    std::vector<V3> punten;
    V3 som{};
    for (const auto& k:tool[1].a) {
        const auto p=k.v3();
        punten.push_back(p);
        const auto q=p-g.s.p;
        som=som+(q-dot(q,g.s.a)*g.s.a);
    }
    if (!(norm(som)>0)) weiger("schroef: romp rond de as");
    g.s.u=eenheid(som);
    g.s.v=kruis(g.s.a,g.s.u);
    V3 lo{1e300,1e300,1e300},hi=-1*lo;
    for (auto& p:punten) {
        p=g.s.naar(p);
        for (int j=0;j<3;++j) {
            lo[j]=std::min(lo[j],p[j]);
            hi[j]=std::max(hi[j],p[j]);
        }
    }
    if (!(lo[0]>0 && (hi[2]-lo[2])/g.h+wis::atan2(hi[1],lo[0])-wis::atan2(lo[1],lo[0])<2*PI-1e-10))
        weiger("schroef: opeenvolgende windingen van de romp mogelijk in contact");
    // Op de korte cirkelboog in x>0 loopt y monotoon en x is concaaf
    // in y. Het minimum van x ligt dus aan een uiteinde.
    hi[0]=wis::hypot(hi[0],std::max(-lo[1],hi[1]));
    Gaas basis;
    romp(basis,punten);
    using Rand=std::set<std::pair<Id,Id>>;
    struct Steun {V3 n; bool voor; Rand rand;};
    std::vector<Steun> vlakken;
    auto voeg=[](Rand& r,Id i,Id j){if (!r.erase({j,i})) r.insert({i,j});};
    Rand achter;
    for (auto& t:basis.t) {
        const V3 a=basis.p[t[0]],b=basis.p[t[1]],c=basis.p[t[2]];
        const auto n=eenheid(kruis(b-a,c-a));
        auto it=std::find_if(vlakken.begin(),vlakken.end(),[&](const Steun& v){return norm(v.n-n)<1e-12;});
        if (it==vlakken.end()) {
            const double zin=dot(n,V3{-a[1],a[0],g.h})>0?1.:-1.;
            for (double x:{lo[0],hi[0]}) for (double y:{lo[1],hi[1]})
                if (!(zin*dot(n,V3{-y,x,g.h})>1e-10*hi[0]))
                    weiger("schroef: karakteristiek binnen een steunvlak van de romp");
            vlakken.push_back({n,zin>0,{}});
            it=vlakken.end()-1;
        }
        for (int i=0;i<3;++i) {
            voeg(it->rand,t[i],t[(i+1)%3]);
            if (!it->voor) voeg(achter,t[i],t[(i+1)%3]);
        }
    }
    auto stand=[=](V3 p,double hoek){return g.op(p,hoek,p[2]+g.h*hoek);};
    for (auto& vlak:vlakken) {
        const double a=vlak.voor?g.b.tot:g.b.van;
        auto& rand=vlak.rand;
        std::vector<V3> lus;
        if (rand.empty()) weiger("schroef: lege romprand");
        Id i=rand.begin()->first;
        while (!rand.empty()) {
            auto it=rand.lower_bound({i,0});
            if (it==rand.end() || it->first!=i) weiger("schroef: open romprand");
            lus.push_back(stand(basis.p[i],a));
            i=it->second;
            rand.erase(it);
        }
        m.vlak(poly(lus));
    }
    Omtrek rand;
    for (auto [i,j]:achter) {
        auto f=lijn(basis.p[j],basis.p[i]);
        rand.push_back({[=](double u,double a){return stand(f(u),a);},{}});
    }
    mantels(m,rand,g.b.van,g.b.tot,g.b.tot-g.b.van);
}

// Bol op een schroeflijn. Afstanden in eenheden van de baanstraal.
// Iedere normaalcirkel staat loodrecht op de baansnelheid. De overige
// standen knippen daarvan een boog weg als de buis door zichzelf gaat.
struct Buis {
    double r,h,L,T;
    struct Botsing {
        double a,b,c;
        double marge() const {return wis::hypot(b,c)-a;}
        double hoek() const {return wis::acos(std::clamp(-a/wis::hypot(b,c),-1.,1.))-wis::atan2(c,b);}
    };
    // Het teken van a+b*cos(u)-c*sin(u) beslist of de normaal op
    // hoek u buiten de bol d radialen verder ligt. Gebruik de limiet
    // bij d=0 (kromming), ook voor de hoek bij de vouw.
    Botsing botsing(double d) const {
        const double s=d==0?1.:wis::sin(.5*d)/(.5*d);
        const double f=.5*s*s;
        const double g=d<1e-3?d*(1.-d*d/20)/6:(d-wis::sin(d))/(d*d);
        return {f+.5*h*h,r*f,r*h*g/L};
    }
    // Op de normaalsnede: (f,g) is de integraal van
    // (1-t)*(cos(dt),sin(dt)), dus de afgeleide is hoogstens 1/6.
    void controle(double d,double teken) const {
        for (int n=16;n<=4096;n*=2) {
            double marge=1e300;
            for (int i=0;i<n;++i) marge=std::min(marge,teken*botsing(d*(i+.5)/n).marge());
            if (marge>(1+r)*d/(12*n)+1e-12) return;
        }
        weiger("bolschroef: overgang tussen vrije mantel en zelfcontact onbeslist");
    }
    // Eerste dubbelcontact van twee normaalcirkels. Bij hoekafstand 2q
    // moeten de raakvoorwaarden en de gelijke afstanden tegelijk gelden.
    // In het middenstelsel volgt y=z=0, x=-h² q/sin(q). Zoek waar de
    // afstand tot een van de beide centra de bolstraal wordt.
    double contacttijd() const {
        if (r<L*L) {
            controle(std::min(T,2*r/h),-1);
            return 0;
        }
        const double b=h*h;
        auto k=[](double q){return q==0?-1.:-q/wis::tan(q);};
        auto afstand=[=](double q,double v){return 1+b*((1+b)*q*q+v*(b*v-2));};
        double l=0,u=PI;
        for (int i=0;i<60;++i) {
            const double m=.5*(l+u);
            (b*k(m)<1?l:u)=m;
        }
        // -q cot(q) stijgt. Vóór b*k=1 daalt de tweede term, begrens
        // per interval de eerste term rechts en de tweede links.
        for (int i=0;i<512;++i)
            if (!(afstand(l*(i+1)/512,k(l*i/512))<r*r-1e-10))
                weiger("bolschroef: mogelijk vroeg dubbelcontact");
        u=PI;
        for (int i=0;i<60;++i) {
            const double m=.5*(l+u);
            (afstand(m,k(m))<r*r?l:u)=m;
        }
        const double D=l+u;
        if (!(D>1.5*PI && D<2*PI && T>D && 2*r/h<3*PI))
            weiger("bolschroef: niet enkelvoudige naad tussen windingen");
        controle(D,1);
        const double a=botsing(D).hoek();
        if (!(a<PI/2 && std::abs(2*r*wis::sin(a)/L-h*D)<1e-9))
            weiger("bolschroef: dubbelcontact ligt niet op eerste raakboog");
        // Tot D daalt de contacthoek: haar afgeleide kan enkel nul
        // worden bij dubbelcontact. Vanaf D tot 2π is de afstand op
        // die hoek convex. Voor 2π..3π is sin(d)>=0 en d>D.
        return D;
    }
};

void vrije_bol(Schil& m,Gang g,const Json& tool) {
    const V3 c=g.s.naar(tool[1].v3());
    const double r=tool[2].num(),R=wis::hypot(c[0],c[1]),T=g.b.tot-g.b.van;
    if (!(R>0 && r>0 && T<256*PI)) weiger("bolschroef: ongeldige straal of te veel windingen");
    const double h=g.h/R,L=wis::hypot(1.,h),f0=wis::atan2(c[1],c[0])+g.b.van;
    const Buis buis{r/R,h,L,T};
    const double D=buis.contacttijd();
    const auto centrum=[=](double t){return g.pool(R,f0+t,c[2]+g.h*(g.b.van+t));};
    const auto hoek=[=](double t){return D>0?buis.botsing(std::min(t,D)).hoek():PI;};
    const auto punt=[=](double t,double u) {
        const double x=R+r*wis::cos(u),z=r*wis::sin(u)/L;
        return g.op({x,-h*z,0},f0+t,c[2]+g.h*(g.b.van+t)+z);
    };
    // Dezelfde knopen aan weerszijden van het dubbelcontact. Daardoor
    // delen beide mantelstukken één ruimtelijke ribbe langs de hele naad.
    std::vector<double> kn{0,T};
    const double stap=D>0?D:2*PI;
    for (double t=stap;t<T-1e-10;t+=stap) {
        kn.push_back(t);
        if (D>0) kn.push_back(T-t);
    }
    std::stable_sort(kn.begin(),kn.end());
    kn.erase(std::unique(kn.begin(),kn.end(),[](double a,double b){return b-a<1e-10;}),kn.end());
    Lus kap[2];
    for (size_t j=1;j<kn.size();++j) {
        const double l=kn[j-1],s=kn[j];
        auto tijd=[=](double v){return l+(s-l)*v;};
        for (int i=0;i<2;++i) {
            Veld f=[=](double u,double v) {
                const double t=tijd(u);
                return punt(t,i?v*hoek(T-t):(v-1)*hoek(t));
            };
            m.stuk(f);
            if (j==1) kap[0].push_back([=](double v){return f(0,v);});
            if (j+1==kn.size()) kap[1].push_back([=](double v){return f(1,1-v);});
            if (i==0 && s<=D+1e-10) kap[0].push_back([=](double u){return f(1-u,0);});
            if (i==1 && l>=T-D-1e-10) kap[1].push_back([=](double u){return f(u,1);});
        }
    }
    for (int i=0;i<2;++i) {
        const double t=i?T:0.,a=f0+t;
        const V3 midden=centrum(t);
        const V3 pool=((i?1.:-1.)/L)*((-wis::sin(a))*g.s.u+wis::cos(a)*g.s.v+h*g.s.a);
        for (auto& f:kap[i]) {
            V3 vorig=f(0)-midden;
            for (int k=1;k<=64;++k) {
                const auto x=f(k/64.)-midden;
                if (!(dot(pool,kruis(vorig,x))>0)) weiger("bolschroef: geen stervormige bolkap");
                vorig=x;
            }
            m.stuk([=](double u,double v){
                return midden+r*eenheid((1-v)*(f(u)-midden)+(v*r)*pool);
            },bol(midden,r));
        }
    }
}
}

void schroef(Schil& m,const Recept& r) {
    const auto b=r.beweging;
    if (!(b.spoed>0 && b.tot>b.van && b.groei>=0 && b.uitloop>=0 && b.spoed+b.groei*b.van/PI>0))
        weiger("schroef: alleen monotone rechtse windingen");
    const Gang g{dv::stelsel(b.p,b.as),b,b.spoed/(2*PI)};
    if (!r.werkstuk) {
        if (b.groei || b.uitloop) weiger("schroef: vrije beweging vraagt vaste spoed");
        if (is_soort(*r.gereedschap,"romp")) vrije_romp(m,g,*r.gereedschap);
        else if (is_soort(*r.gereedschap,"bol")) vrije_bol(m,g,*r.gereedschap);
        else weiger("schroef: vrije beweging alleen met bol of convexe romp");
    }
    else if (is_soort(*r.werkstuk,"cilinder")) staaf(m,g,*r.gereedschap,*r.werkstuk);
    else if (is_soort(*r.werkstuk,"ringsector")) sector(m,g,*r.gereedschap,*r.werkstuk);
    else weiger("schroef: werkstuk moet een staaf of ringsector op de schroefas zijn");
}
}
