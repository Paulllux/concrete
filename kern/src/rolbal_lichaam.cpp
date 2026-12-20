#include "rolbal.h"
#include <algorithm>
#include <cmath>
#include <map>
#include <memory>
#include <cstdio>
#include <cstring>
#include "wis.h"

// Romp naar nurbs::Lichaam: vlakke vlakken direct, gekromde vlakken als exacte rationale lap
// over hun parametergebied met de analytische drager als STEP-etiket. Een vlak dat een volle
// omloop om zijn as maakt (een band) wordt eerst langs twee meridianen in tweeën gedeeld.
namespace wkern::nurbs {
Jet voortgezette_lap(const Lap&,double u,double v);
}
namespace wkern::rolbal {
namespace {
constexpr double pi=3.14159265358979323846;
P een(P a) { double l=norm(a); eis(l>0,"afronden: nulrichting"); return a/l; }

// Homogene knoopinvoeging (Boehm) in een rationale kromme.
void voeg_knoop(Kromme& k,double t) {
    int g=k.g;
    std::size_t s=g;
    while (s+1<k.p.size() && k.k[s+1]<=t) ++s;
    std::vector<P> p; Rij w;
    for (std::size_t i=0;i<=k.p.size();++i) {
        if (i+g<=s) { p.push_back(k.p[i]); w.push_back(k.w[i]); continue; }
        if (i>s) { p.push_back(k.p[i-1]); w.push_back(k.w[i-1]); continue; }
        double a=(t-k.k[i])/(k.k[i+g]-k.k[i]);
        double wi=(1-a)*k.w[i-1]+a*k.w[i];
        // Ten opzichte van de vorige pool: een coördinaat die beide polen delen blijft exact.
        p.push_back(k.p[i-1]+(k.p[i]-k.p[i-1])*(a*k.w[i]/wi));
        w.push_back(wi);
    }
    k.k.insert(k.k.begin()+s+1,t);
    k.p=std::move(p); k.w=std::move(w);
}
int veelvoud(const Kromme& k,double t) { return int(std::count(k.k.begin(),k.k.end(),t)); }
}

Kromme boog(P c,P n,P a,P b) {
    n=een(n);
    P x=a-c;
    double rho=norm(x);
    eis(rho>0,"afronden: boog zonder straal");
    P ex=x/rho,ey=kruis(n,ex);
    P d=b-c;
    double hoek=wis::atan2(dot(d,ey),dot(d,ex));
    if (hoek<=1e-14) hoek+=2*pi;
    int m=std::max(1,int(std::ceil(hoek/(pi/2)-1e-13)));
    double h=hoek/(2*m),w=wis::cos(h);
    nurbs::Lus delen;
    P vorige=a;
    for (int i=0;i<m;++i) {
        double t=2*h*i;
        P mid=c+(ex*wis::cos(t+h)+ey*wis::sin(t+h))*(rho/w);
        P eind=i+1==m?b:c+(ex*wis::cos(t+2*h)+ey*wis::sin(t+2*h))*rho;
        delen.push_back(nurbs::bezier({vorige,mid,eind},{1,w,1}));
        vorige=eind;
    }
    return nurbs::keten(delen);
}

Kromme deelkromme(const Kromme& k0,double t0,double t1) {
    eis(t0<t1,"afronden: lege deelkromme");
    Kromme k=k0;
    for (double t:{t0,t1}) if (t>0 && t<1) while (veelvoud(k,t)<k.g) voeg_knoop(k,t);
    std::size_t a=0,b=k.p.size()-1;
    if (t0>0) { a=std::find(k.k.begin(),k.k.end(),t0)-k.k.begin()-1; }
    if (t1<1) { b=std::find(k.k.begin(),k.k.end(),t1)-k.k.begin()-1; }
    Kromme r;
    r.g=k.g;
    r.p.assign(k.p.begin()+a,k.p.begin()+b+1);
    r.w.assign(k.w.begin()+a,k.w.begin()+b+1);
    r.k.assign(k.k.begin()+a,k.k.begin()+b+k.g+2);
    // Op [0, 1] tussen de nieuwe eindknopen; de buitenste knoop doet bij een geklemde kromme niet mee.
    double lo=r.k[r.g],hi=r.k[r.k.size()-1-r.g];
    for (double& t:r.k) t=(t-lo)/(hi-lo);
    for (int i=0;i<=r.g;++i) { r.k[i]=0; r.k[r.k.size()-1-i]=1; }
    return r;
}

// De kromme aan haar begin verlengd langs de veelterm (of het rationale stuk) van haar eerste vak, tot
// het punt het dichtst bij q: dezelfde kromme op een langer gebied (de polen van het eerste vak zijn de
// bloesem van dat vak in de nieuwe knopen), weer op [0, 1]. Een pool verschuiven zou haar buigen.
Kromme verleng_begin(const Kromme& k,P q) {
    const int g=k.g;
    eis(int(k.p.size())>g && k.k.size()==k.p.size()+std::size_t(g)+1,"afronden: kromme zonder vak om te verlengen");
    struct H { P p; double w; };
    auto polen=[&](double a) {
        std::vector<H> uit;
        for (int i=0;i<=g;++i) {
            std::vector<H> d;
            for (int j=0;j<=g;++j) d.push_back({k.p[std::size_t(j)]*k.w[std::size_t(j)],k.w[std::size_t(j)]});
            for (int r=1;r<=g;++r) {
                const double u=r<=g-i?a:k.k[std::size_t(g+r-(g-i))];
                for (int j=g;j>=r;--j) {
                    const double lo=k.k[std::size_t(j)],hi=k.k[std::size_t(j+g-r+1)];
                    const double al=(u-lo)/(hi-lo);
                    d[std::size_t(j)]={d[std::size_t(j-1)].p*(1-al)+d[std::size_t(j)].p*al,d[std::size_t(j-1)].w*(1-al)+d[std::size_t(j)].w*al};
                }
            }
            uit.push_back(d[std::size_t(g)]);
        }
        return uit;
    };
    auto punt=[&](double a) { auto h=polen(a).front(); return h.p/h.w; };
    const double vak=k.k[std::size_t(g)+1]-k.k[std::size_t(g)];
    auto [p0,d0]=k.raak(0);
    eis(norm(d0)>0 && vak>0,"afronden: kromme zonder raaklijn om te verlengen");
    double a=dot(q-p0,d0)/dot(d0,d0);
    for (int i=0;i<40;++i) {
        const double h=1e-6*vak;
        const P x=punt(a),d=(punt(a+h)-punt(a-h))/(2*h),dd=(punt(a+h)-x*2+punt(a-h))/(h*h);
        const double noemer=dot(d,d)+dot(x-q,dd);
        if (!(std::abs(noemer)>0)) break;
        const double st=-dot(x-q,d)/noemer;
        a+=st;
        if (std::abs(st)<1e-14*vak) break;
    }
    eis(a<0 && a>-2*vak,"afronden: verlenging van een ribbe buiten haar eerste vak");
    Kromme r=k;
    auto h=polen(a);
    for (int i=0;i<=g;++i) { r.p[std::size_t(i)]=h[std::size_t(i)].p/h[std::size_t(i)].w; r.w[std::size_t(i)]=h[std::size_t(i)].w; }
    for (int i=0;i<=g;++i) r.k[std::size_t(i)]=a;
    const double lo=a,hi=r.k.back();
    for (double& t:r.k) t=(t-lo)/(hi-lo);
    for (int i=0;i<=g;++i) { r.k[std::size_t(i)]=0; r.k[r.k.size()-1-std::size_t(i)]=1; }
    return r;
}

namespace {
// Is k een cirkelboog (rationaal kwadratisch)? Dan middelpunt en draairichting.
bool cirkelboog(const Kromme& k,P& c,P& n) {
    if (k.g!=2) return false;
    P a=k(0),m=k(.5),b=k(1);
    P u=m-a,w=b-a;
    if (norm(w)<1e-12*(1+norm(a))) { w=k(.25)-a; u=k(.75)-a; }
    P nn=kruis(u,w);
    if (norm(nn)<1e-300) return false;
    double uu=dot(u,u),ww=dot(w,w),uw=dot(u,w),det=uu*ww-uw*uw;
    if (std::abs(det)<1e-300) return false;
    double al=(ww*uu-uw*ww)/(2*det),be=(uu*ww-uw*uu)/(2*det);
    c=a+u*al+w*be;
    double R=norm(a-c);
    for (int i=1;i<16;++i) if (std::abs(norm(k(i/16.)-c)-R)>1e-9*(1+R)) return false;
    // Een volle cirkel (ringribbe): a en m liggen tegenover elkaar, dan de normaal uit het kwart.
    n=norm(kruis(a-c,m-c))>1e-12*R*R?een(kruis(a-c,m-c)):een(kruis(a-c,k(.25)-c));
    return true;
}
}
// Een deel van een ribbe. Een cirkelboog blijft een cirkelboog in de vaste parametrisering van
// boog(): dan hebben gedeelde randen in beide vlakken dezelfde kromme en vallen ze samen met de
// randen van een volledige lap.
Kromme deelrand(const Kromme& k,double t0,double t1) {
    P c,n;
    if (cirkelboog(k,c,n)) {
        P a=k(t0),b=k(t1);
        if (norm(a-b)>1e-12*(1+norm(a-c))) return boog(c,n,a,b);
    }
    return deelkromme(k,t0,t1);
}
bool is_cirkelboog(const Kromme& k) { P c,n; return cirkelboog(k,c,n); }

double dichtst(const Kromme& k,P q) {
    double best=1e300,t=0;
    const int n=64;
    for (int i=0;i<=n;++i) {
        double s=double(i)/n,d=norm(k(s)-q);
        if (d<best) { best=d; t=s; }
    }
    for (int i=0;i<40;++i) {
        auto [p,d]=k.raak(t);
        double h=1e-6;
        auto [p2,d2]=k.raak(std::min(1.,t+h));
        double dd=dot(d,d)+dot(p-q,(d2-d)/h);
        if (!(std::abs(dd)>0)) break;
        double st=-dot(p-q,d)/dd;
        double nt=std::clamp(t+st,0.,1.);
        if (std::abs(nt-t)<1e-15) { t=nt; break; }
        t=nt;
    }
    return t;
}

// Voetpunt van q op een lap (s, su, sv uit E) met de volle Newtonstap: de gradiënt van |s - q|^2 / 2 en
// zijn Hessiaan met de tweede afgeleiden uit gedifferentieerde eerste afgeleiden. De gewone stap in het
// raakvlak verwaarloost de kromming; op een afstand gelijk aan de kromtestraal (de bol van een afronding
// op een cilinder met dezelfde straal) schiet hij telkens even ver over en komt hij niet tot rust.
// Het verschil e = q - s staat loodrecht op beide raakvectoren (een echt voetpunt).
bool loodrecht(P e,P su,P sv) {
    const double l=norm(e);
    if (l<=1e-11) return true; // q op de lap
    return std::abs(dot(e,su))<=1e-9*l*norm(su) && std::abs(dot(e,sv))<=1e-9*l*norm(sv);
}
template<class E> bool voet_newton(const E& eval,P q,double& bu,double& bv,double lo,double hi) {
    const double h=1e-6;
    for (int i=0;i<50;++i) {
        P s,su,sv,a,au,av,b,bu2,bv2;
        eval(bu,bv,s,su,sv);
        const P e=s-q;
        const double g1=dot(su,e),g2=dot(sv,e);
        eval(std::clamp(bu+h,lo,hi),bv,a,au,av);
        eval(std::clamp(bu-h,lo,hi),bv,b,bu2,bv2);
        const double hu=std::clamp(bu+h,lo,hi)-std::clamp(bu-h,lo,hi);
        const P suu=(au-bu2)/hu,suv1=(av-bv2)/hu;
        eval(bu,std::clamp(bv+h,lo,hi),a,au,av);
        eval(bu,std::clamp(bv-h,lo,hi),b,bu2,bv2);
        const double hv=std::clamp(bv+h,lo,hi)-std::clamp(bv-h,lo,hi);
        const P svv=(av-bv2)/hv,suv2=(au-bu2)/hv,suv=(suv1+suv2)*.5;
        const double a11=dot(su,su)+dot(suu,e),a12=dot(su,sv)+dot(suv,e),a22=dot(sv,sv)+dot(svv,e);
        const double det=a11*a22-a12*a12;
        if (!(std::abs(det)>1e-300)) return false;
        const double du=-(a22*g1-a12*g2)/det,dv=-(a11*g2-a12*g1)/det;
        const double nu=std::clamp(bu+du,lo,hi),nv=std::clamp(bv+dv,lo,hi);
        const bool klaar=std::abs(nu-bu)+std::abs(nv-bv)<1e-14;
        bu=nu; bv=nv;
        if (klaar) break;
    }
    P s,su,sv;
    eval(bu,bv,s,su,sv);
    return loodrecht(q-s,su,sv);
}
namespace {
// Het dichtste roosterpunt (dichtste_roosterpunt), bij gelijke afstand het eerste (zoals een doorloop in volgorde), via een k-d-boom:
// een tak valt alleen af als zijn afstand tot het splitsvlak al groter is dan de beste afstand (de berekende
// afstand tot een punt is nooit kleiner dan het berekende verschil in één coördinaat).
double coord(P p,int a) { return a==0?p.x:a==1?p.y:p.z; }
void bouw_boom(Drager::Rooster& r,int lo,int hi) {
    if (hi-lo<=1) return;
    P mn=r.p[std::size_t(r.boom[lo])],mx=mn;
    for (int i=lo;i<hi;++i) {
        const P q=r.p[std::size_t(r.boom[i])];
        mn={std::min(mn.x,q.x),std::min(mn.y,q.y),std::min(mn.z,q.z)};
        mx={std::max(mx.x,q.x),std::max(mx.y,q.y),std::max(mx.z,q.z)};
    }
    const P d=mx-mn;
    const int a=d.x>=d.y && d.x>=d.z ? 0 : d.y>=d.z ? 1 : 2;
    const int mid=(lo+hi)/2;
    std::nth_element(r.boom.begin()+lo,r.boom.begin()+mid,r.boom.begin()+hi,[&](int x,int y) {
        const double cx=coord(r.p[std::size_t(x)],a),cy=coord(r.p[std::size_t(y)],a);
        return cx<cy || (cx==cy && x<y);
    });
    r.as[std::size_t(mid)]=static_cast<unsigned char>(a);
    bouw_boom(r,lo,mid);
    bouw_boom(r,mid+1,hi);
}
void bouw_boom(Drager::Rooster& r) {
    r.boom.resize(r.p.size());
    for (std::size_t i=0;i<r.p.size();++i) r.boom[i]=int(i);
    r.as.assign(r.p.size(),0);
    bouw_boom(r,0,int(r.p.size()));
}
void zoek_dichtst(const Drager::Rooster& r,int lo,int hi,P q,double& best,int& bi) {
    if (hi<=lo) return;
    const int mid=(lo+hi)/2,k=r.boom[std::size_t(mid)];
    const double d=norm(r.p[std::size_t(k)]-q);
    if (d<best || (d==best && k<bi)) { best=d; bi=k; }
    if (hi-lo==1) return;
    const int a=r.as[std::size_t(mid)];
    const double v=coord(q,a)-coord(r.p[std::size_t(k)],a);
    if (v<0) { zoek_dichtst(r,lo,mid,q,best,bi); if (!(-v>best)) zoek_dichtst(r,mid+1,hi,q,best,bi); }
    else { zoek_dichtst(r,mid+1,hi,q,best,bi); if (!(v>best)) zoek_dichtst(r,lo,mid,q,best,bi); }
}
int dichtste_roosterpunt(const Drager::Rooster& r,P q) {
    double best=1e300;
    int bi=0;
    zoek_dichtst(r,0,int(r.p.size()),q,best,bi);
    return bi;
}
}

namespace {
bool zelfde_q(P a,P b) { return std::memcmp(&a,&b,sizeof a)==0; }
}
P Drager::voet(P q,P& n,P hint) const {
    P d=q-o;
    auto radiaal=[&](P v,double& h) {
        h=dot(v,z);
        P r=v-z*h;
        if (norm(r)<1e-11*(1+norm(v))) {
            P w=hint-o;
            r=w-z*dot(w,z);
            if (norm(r)<1e-300) r=x;
        }
        return een(r);
    };
    double h;
    switch (soort) {
    case vlak: n=z; return q-z*dot(d,z);
    case cilinder: { P e=radiaal(d,h); n=e; return o+z*h+e*r; }
    case bol: {
        if (norm(d)<1e-11*(1+norm(q))) d=hint-o;
        n=een(d); return o+n*r;
    }
    case kegel: {
        P e=radiaal(d,h);
        double rho=dot(d,e);
        double sa=wis::sin(hoek),ca=wis::cos(hoek);
        double s=(rho-r)*sa+h*ca;
        n=e*ca-z*sa;
        return o+e*(r+s*sa)+z*(s*ca);
    }
    case torus: {
        P e=radiaal(d,h);
        double rho=dot(d,e);
        double a=rho-R,b=h,l=wis::hypot(a,b);
        if (l<1e-11*(1+R)) {
            P w=hint-o; double hh=dot(w,z); P ew=w-z*hh;
            a=norm(ew)-R; b=hh; l=wis::hypot(a,b);
            eis(l>0,"afronden: projectie op torusmidden");
        }
        a/=l; b/=l;
        n=e*a+z*b;
        return o+e*(R+r*a)+z*(r*b);
    }
    case spline: {
        // Een Bézierlap (één stuk in beide richtingen) loopt als veelterm door voorbij zijn rand:
        // een voetpunt net over de naad met het buurstuk blijft dan exact.
        const bool bezier=lap.ku.size()==std::size_t(2*(lap.gu+1)) && lap.kv.size()==std::size_t(2*(lap.gv+1));
        auto zelfde_rooster=[&] {
            if (!rooster) return false;
            if (getoetst==rooster.get()) return true;
            const Lap& a=rooster->lap;
            const bool zelfde=a.gu==lap.gu && a.gv==lap.gv && a.ku==lap.ku && a.kv==lap.kv && a.p==lap.p && a.w==lap.w;
            if (zelfde) getoetst=rooster.get();
            return zelfde;
        };
        if (bezier) {
            auto bern=[](int g,double t,double* b,double* d) {
                // Bernstein van graad g en hun afgeleiden (uit die van graad g - 1), ook buiten [0, 1].
                double tp[17],sp[17];
                tp[0]=sp[0]=1;
                for (int i=1;i<=g;++i) { tp[i]=tp[i-1]*t; sp[i]=sp[i-1]*(1-t); }
                double c=1,e[16];
                for (int i=0;i<=g;++i) {
                    if (i) c=c*(g-i+1)/i;
                    b[i]=c*tp[i]*sp[g-i];
                }
                c=1;
                for (int i=0;i<g;++i) { if (i) c=c*(g-i)/i; e[i]=c*tp[i]*sp[g-1-i]; }
                for (int i=0;i<=g;++i) d[i]=g*((i?e[i-1]:0)-(i<g?e[i]:0));
            };
            auto evalueer=[&](double u,double v,P& s,P& su,P& sv) {
                double bu[16],du[16],bv[16],dv[16];
                bern(lap.gu,u,bu,du); bern(lap.gv,v,bv,dv);
                P a,au,av; double h=0,hu=0,hv=0;
                for (int i=0;i<=lap.gu;++i) for (int j=0;j<=lap.gv;++j) {
                    const double w=lap.w[i][j];
                    a=a+lap.p[i][j]*(w*bu[i]*bv[j]); au=au+lap.p[i][j]*(w*du[i]*bv[j]); av=av+lap.p[i][j]*(w*bu[i]*dv[j]);
                    h+=w*bu[i]*bv[j]; hu+=w*du[i]*bv[j]; hv+=w*bu[i]*dv[j];
                }
                s=a/h; su=(au-s*hu)/h; sv=(av-s*hv)/h;
            };
            if (!zelfde_rooster()) {
                auto nieuw=std::make_shared<Rooster>();
                nieuw->lap=lap;
                for (int i=0;i<=16;++i) for (int j=0;j<=16;++j) {
                    P s,su,sv;
                    evalueer(i/16.,j/16.,s,su,sv);
                    nieuw->p.push_back(s);
                }
                bouw_boom(*nieuw);
                rooster=nieuw;
                getoetst=rooster.get();
            }
            const Rooster& ro=*rooster;
            if (ro.heeft && zelfde_q(ro.vq,q)) { n=ro.vn; return ro.vs; }
            const int k=dichtste_roosterpunt(*rooster,q);
            double bu=(k/17)/16.,bv=(k%17)/16.;
            P s,su,sv;
            bool rust=false;
            for (int i=0;i<60;++i) {
                evalueer(bu,bv,s,su,sv);
                P m=kruis(su,sv);
                double mm=dot(m,m);
                eis(mm>1e-30,"afronden: singulier splinevlak");
                P e=q-s;
                double du=dot(kruis(e,sv),m)/mm,dv=dot(kruis(su,e),m)/mm;
                double nu=std::clamp(bu+du,-.25,1.25),nv=std::clamp(bv+dv,-.25,1.25);
                bool klaar=std::abs(nu-bu)+std::abs(nv-bv)<1e-14;
                bu=nu; bv=nv;
                if (klaar) { rust=true; break; }
            }
            if (!rust || (evalueer(bu,bv,s,su,sv),!loodrecht(q-s,su,sv))) {
                // Niet tot rust gekomen, of tot rust op de grens van het zoekgebied geklemd na een
                // stap die steeds verder overschoot.
                double au=bu,av=bv;
                if (voet_newton(evalueer,q,au,av,-.25,1.25)) { bu=au; bv=av; }
            }
            evalueer(bu,bv,s,su,sv);
            n=een(kruis(su,sv));
            ro.heeft=true; ro.vq=q; ro.vs=s; ro.vn=n;
            return s;
        }
        if (!zelfde_rooster()) {
            auto nieuw=std::make_shared<Rooster>();
            nieuw->lap=lap;
            for (int i=0;i<=16;++i) for (int j=0;j<=16;++j) nieuw->p.push_back(lap(i/16.,j/16.).p);
            bouw_boom(*nieuw);
            rooster=nieuw;
            getoetst=rooster.get();
        }
        const Rooster& ro=*rooster;
        if (ro.heeft && zelfde_q(ro.vq,q)) { n=ro.vn; return ro.vs; }
        const int k=dichtste_roosterpunt(*rooster,q);
        double bu=(k/17)/16.,bv=(k%17)/16.;
        bool rust=false;
        // Tot rust als de stap onder 1e-14 valt (zoals de projectie in de boolean; 1e-15 lag in de
        // ruis van de stap en kostte de laatste stappen).
        for (int i=0;i<60;++i) {
            auto jt=lap(bu,bv);
            P m=kruis(jt.du,jt.dv);
            double mm=dot(m,m);
            eis(mm>1e-30,"afronden: singulier splinevlak");
            P e=q-jt.p;
            double du=dot(kruis(e,jt.dv),m)/mm,dv=dot(kruis(jt.du,e),m)/mm;
            double nu=std::clamp(bu+du,0.,1.),nv=std::clamp(bv+dv,0.,1.);
            bool klaar=std::abs(nu-bu)+std::abs(nv-bv)<1e-14;
            bu=nu; bv=nv;
            if (klaar) { rust=true; break; }
        }
        auto binnen=[&](double u,double v,P& s,P& su,P& sv) { auto jt=lap(u,v); s=jt.p; su=jt.du; sv=jt.dv; };
        auto buiten=[&](double u,double v,P& s,P& su,P& sv) { auto jt=nurbs::voortgezette_lap(lap,u,v); s=jt.p; su=jt.du; sv=jt.dv; };
        if (!rust) {
            double au=bu,av=bv;
            if (voet_newton(binnen,q,au,av,0.,1.)) { bu=au; bv=av; }
        }
        if (bu==0 || bu==1 || bv==0 || bv==1) {
            // Op de rand van het gebied geklemd: ligt het voetpunt erbuiten, dan op de voortzetting van
            // het randvak (zoals een Bézierlap als veelterm doorloopt). Een afronding waarvan de gids
            // voorbij het eind van zijn ribbe verlengd is, rolt zo glad verder over de drager.
            double au=bu,av=bv;
            bool klaar=false;
            for (int i=0;i<60 && !klaar;++i) {
                auto jt=nurbs::voortgezette_lap(lap,au,av);
                P m=kruis(jt.du,jt.dv);
                double mm=dot(m,m);
                if (!(mm>1e-30)) break;
                P e=q-jt.p;
                double du=dot(kruis(e,jt.dv),m)/mm,dv=dot(kruis(jt.du,e),m)/mm;
                double nu=std::clamp(au+du,-.25,1.25),nv=std::clamp(av+dv,-.25,1.25);
                klaar=std::abs(nu-au)+std::abs(nv-av)<1e-14;
                au=nu; av=nv;
            }
            if (!klaar) { au=bu; av=bv; klaar=voet_newton(buiten,q,au,av,-.25,1.25); }
            const double ver=std::max({-au,au-1,-av,av-1});
            if (klaar && ver>1e-12) {
                auto jt=nurbs::voortgezette_lap(lap,au,av);
                n=een(kruis(jt.du,jt.dv));
                ro.heeft=true; ro.vq=q; ro.vs=jt.p; ro.vn=n;
                return jt.p;
            }
        }
        auto jt=lap(bu,bv);
        n=een(kruis(jt.du,jt.dv));
        ro.heeft=true; ro.vq=q; ro.vs=jt.p; ro.vn=n;
        return jt.p;
    }
    }
    return q;
}

std::vector<Stuk> stukken(const Romp& r) { return stukken(r,false); }

// kleef: een eindpool die verder dan 1e-8 (de puntgrens van het nurbs-lichaam) van het gedeelde hoekpunt
// van de romp ligt, wordt op dat punt gezet (twee afrondingen die elkaar in een raakpunt ontmoeten,
// rekenen het met een verschil tot 1e-9 van de maat); andere krommen blijven ongewijzigd.
std::vector<Stuk> stukken(const Romp& r,bool kleef) {
    std::vector<Stuk> s;
    for (auto& v:r.vlakken) {
        Stuk t{v.d,v.zin,{}};
        for (auto& l:v.lussen) {
            auto& lus=t.lussen.emplace_back();
            for (int i:l) {
                const auto& e=r.randen.at(std::abs(i)-1);
                Kromme k=e.k;
                if (kleef) {
                    if (norm(k.p.front()-r.punten[e.a])>1e-8) k.p.front()=r.punten[e.a];
                    if (norm(k.p.back()-r.punten[e.b])>1e-8) k.p.back()=r.punten[e.b];
                }
                lus.push_back(i>0?k:nurbs::keer(k));
            }
        }
        s.push_back(std::move(t));
    }
    return s;
}

Romp naai(const std::vector<Stuk>& s) {
    Romp r;
    double maat=1;
    for (auto& t:s) for (auto& l:t.lussen) for (auto& k:l) maat=std::max({maat,std::abs(k.p.front().x),
        std::abs(k.p.front().y),std::abs(k.p.front().z)});
    const double tol=1e-9*maat;
    auto punt=[&](P p) {
        for (std::size_t i=0;i<r.punten.size();++i) if (norm(r.punten[i]-p)<=tol) return int(i);
        r.punten.push_back(p);
        return int(r.punten.size()-1);
    };
    for (auto& t:s) {
        Vlak v{t.d,t.zin,{}};
        for (auto& l:t.lussen) {
            std::vector<int> ids;
            for (auto& k:l) {
                int a=punt(k.p.front()),b=punt(k.p.back());
                if (a==b) {
                    bool nul=true;
                    for (int i=1;i<8;++i) nul=nul && norm(k(i/8.)-k.p.front())<=tol;
                    if (nul) continue;
                }
                P m=k(.5);
                int id=0;
                for (std::size_t i=0;i<r.randen.size() && !id;++i) {
                    auto& e=r.randen[i];
                    if (e.a==a && e.b==b && norm(e.k(.5)-m)<=10*tol) id=int(i+1);
                    else if (e.a==b && e.b==a && norm(e.k(.5)-m)<=10*tol) id=-int(i+1);
                }
                if (!id) { r.randen.push_back({a,b,k}); id=int(r.randen.size()); }
                ids.push_back(id);
            }
            if (!ids.empty()) v.lussen.push_back(ids);
        }
        if (!v.lussen.empty()) r.vlakken.push_back(std::move(v));
    }
    return r;
}

namespace {
// Parameters (hoek om de as, tweede parameter) op een omwentelingsdrager.
struct UV { double u,v; };
P lokaal_y(const Drager& d) { return kruis(d.z,d.x); }
UV param(const Drager& d,P q) {
    P e=q-d.o,y=lokaal_y(d);
    double h=dot(e,d.z);
    double px=dot(e,d.x),py=dot(e,y),rho=wis::hypot(px,py);
    double u=wis::atan2(py,px);
    switch (d.soort) {
    case Drager::cilinder: case Drager::kegel: return {u,h};
    case Drager::bol: return {u,wis::atan2(h,rho)};
    case Drager::torus: {
        double v=wis::atan2(h,rho-d.R);
        while (v-d.v0>pi) v-=2*pi;
        while (v-d.v0<=-pi) v+=2*pi;
        return {u,v};
    }
    default: break;
    }
    return {0,0};
}
bool omwenteling(const Drager& d) {
    return d.soort==Drager::cilinder || d.soort==Drager::kegel || d.soort==Drager::bol || d.soort==Drager::torus;
}
double draai_bij(double a,double ref) {
    while (a-ref>pi) a-=2*pi;
    while (a-ref<-pi) a+=2*pi;
    return a;
}
// Monsters langs een lus, de hoek doorlopend uitgerold.
// Op de pool van een bol of de top van een kegel is de hoek onbepaald.
bool pool(const Drager& d,P p) {
    P e=p-d.o;
    double h=dot(e,d.z),rho=norm(e-d.z*h);
    if (d.soort==Drager::bol) return rho<1e-9*d.r;
    if (d.soort==Drager::kegel) return rho<1e-9*(1+std::abs(d.r));
    if (d.soort==Drager::torus) return rho<1e-9*(1+std::abs(d.R)); // top van een spiltorus (r > |R|), ook een citroen (R < 0)
    return false;
}
std::vector<UV> uitrol(const Drager& d,const nurbs::Lus& l,double ref,int n=24) {
    std::vector<UV> r;
    double vu=ref,vv=0;
    bool eerste=true;
    for (auto& k:l) for (int i=0;i<n;++i) {
        P p=k(double(i)/n);
        auto q=param(d,p);
        q.u=pool(d,p)?vu:draai_bij(q.u,vu);
        if (d.soort==Drager::torus) { if (!eerste) q.v=draai_bij(q.v,vv); }
        vu=q.u; vv=q.v; eerste=false;
        r.push_back(q);
    }
    return r;
}
// Omloop om de as; polen tellen niet mee, de sprong erover gaat de korte weg.
double omloop(const Drager& d,const nurbs::Lus& l) {
    const int n=24;
    double som=0,vorige=0,eerste=0;
    bool begonnen=false;
    for (auto& k:l) for (int i=0;i<n;++i) {
        P p=k(double(i)/n);
        if (pool(d,p)) continue;
        double u=param(d,p).u;
        if (!begonnen) { eerste=vorige=u; begonnen=true; continue; }
        double w=draai_bij(u,vorige);
        som+=w-vorige;
        vorige=w;
    }
    if (!begonnen) return 0;
    som+=draai_bij(eerste,vorige)-vorige;
    return som;
}

Kromme lijnstuk(P a,P b) { return nurbs::lijn(a,b); }

// De rationale lap van een omwentelingsdrager over [u0,u1] x [v0,v1].
// Eén rationaal kwadratisch stuk voor een boog onder de 170 graden: geen binnenknoop,
// zodat de randkwadratuur van een bijgesneden lap geen knik in de integrand ziet.
Kromme boog1(P c,P n,P a,P b) {
    n=een(n);
    P x=a-c;
    double rho=norm(x);
    P ex=x/rho,ey=kruis(n,ex),d=b-c;
    double hoek=wis::atan2(dot(d,ey),dot(d,ex));
    if (hoek<0) hoek+=2*pi;
    eis(hoek<170*pi/180,"afronden: boog te groot voor één stuk");
    double h=hoek/2,w=wis::cos(h);
    P mid=c+(ex*wis::cos(h)+ey*wis::sin(h))*(rho/w);
    return nurbs::bezier({a,mid,b},{1,w,1});
}
constexpr double groot_stuk=170*pi/180;

// De rationale lap van een omwentelingsdrager over [u0,u1] x [v0,v1]. Met enkel: één stuk per
// richting (bijgesneden vlakken), anders kwartstukken zoals de randen (volledige lappen).
Lap dek(const Drager& d,double u0,double u1,double v0,double v1,bool enkel) {
    Kromme profiel;
    const P n{0,-1,0};
    auto arc=[&](P c,P a,P b) { return enkel?boog1(c,n,a,b):boog(c,n,a,b); };
    switch (d.soort) {
    case Drager::cilinder: profiel=lijnstuk({d.r,0,v0},{d.r,0,v1}); break;
    case Drager::kegel: {
        double t=wis::tan(d.hoek);
        profiel=lijnstuk({std::max(0.,d.r+v0*t),0,v0},{std::max(0.,d.r+v1*t),0,v1});
        break;
    }
    case Drager::bol:
        profiel=arc({},{d.r*wis::cos(v0),0,d.r*wis::sin(v0)},{d.r*wis::cos(v1),0,d.r*wis::sin(v1)});
        break;
    case Drager::torus:
        profiel=arc({d.R,0,0},{d.R+d.r*wis::cos(v0),0,d.r*wis::sin(v0)},{d.R+d.r*wis::cos(v1),0,d.r*wis::sin(v1)});
        break;
    default: throw NietOndersteund("afronden: geen omwentelingsdrager");
    }
    for (auto& p:profiel.p) { if (std::abs(p.y)<1e-300) p.y=0; if (p.x<0 && p.x>-1e-12) p.x=0; }
    Lap l;
    if (!enkel) {
        // Een gebied van (op afrondruis na) k kwartslagen krijgt k kwartstukken, zoals boog().
        double k=std::round((u1-u0)/(pi/2));
        if (k>=1 && std::abs(u1-u0-k*pi/2)<1e-9) { double m=(u0+u1)/2; u0=m-k*pi/4; u1=m+k*pi/4; }
        l=nurbs::draai(profiel,u0,u1);
    }
    else {
        eis(u1-u0<groot_stuk,"afronden: bijgesneden vlak te breed voor één stuk");
        double h=(u1-u0)/2,w=wis::cos(h);
        l=Lap{2,profiel.g,{0,0,0,1,1,1},profiel.k,{},{}};
        for (int i=0;i<3;++i) {
            double a=u0+h*i,s=i==1?1/w:1;
            auto& rij=l.p.emplace_back();
            auto& gew=l.w.emplace_back();
            for (std::size_t j=0;j<profiel.p.size();++j) {
                P p=profiel.p[j];
                rij.push_back({p.x*wis::cos(a)*s,p.x*wis::sin(a)*s,p.z});
                gew.push_back((i==1?w:1)*profiel.w[j]);
            }
        }
    }
    P y=lokaal_y(d);
    for (auto& rij:l.p) for (auto& p:rij) p=d.o+d.x*p.x+y*p.y+d.z*p.z;
    return l;
}

// Vlakken waarin geen naad mag komen te liggen (zie lichaam(romp, vermijd)): punt en eenheidsnormaal.
using Vermijd=std::vector<std::pair<P,P>>;
// Ligt de meridiaan u van de drager (tussen de hoogtes v0 en v1) in of vlak bij een te vermijden vlak? Drie
// punten van de meridiaan binnen 2 % van de straal van het vlak. Alleen een keuze van een vrije parameter (waar
// de kern een band deelt), geen beslissing over de vorm: ruim genomen, zodat de naad in algemene ligging komt.
bool meridiaan_vermeden(const Drager& d,double u,double v0,double v1,const Vermijd* vm) {
    if (!vm || vm->empty()) return false;
    const P er=d.x*wis::cos(u)+lokaal_y(d)*wis::sin(u);
    auto punt=[&](double v) {
        switch (d.soort) {
        case Drager::cilinder: return d.o+d.z*v+er*d.r;
        case Drager::kegel: return d.o+d.z*v+er*std::max(0.,d.r+v*wis::tan(d.hoek));
        case Drager::bol: return d.o+d.z*(d.r*wis::sin(v))+er*(d.r*wis::cos(v));
        default: return d.o+d.z*(d.r*wis::sin(v))+er*(d.R+d.r*wis::cos(v));
        }
    };
    const double grens=.02*(std::abs(d.r)+std::abs(d.R))+1e-9;
    for (auto& [c,n]:*vm) {
        bool in=true;
        for (double v:{v0,(v0+v1)/2,v1}) in=in && std::abs(dot(punt(v)-c,n))<=grens;
        if (in) return true;
    }
    return false;
}
// Hoogtebereik van een stuk op zijn drager (zoals gebied()).
std::pair<double,double> hoogtes(const Stuk& s) {
    double v0=1e300,v1=-1e300;
    const double ref=param(s.d,s.lussen.front().front().p.front()).u;
    for (auto& l:s.lussen) for (auto& q:uitrol(s.d,l,ref,24)) { v0=std::min(v0,q.v); v1=std::max(v1,q.v); }
    return {v0,v1};
}

// Deel een band langs N meridianen u + j 2pi/N: twee helften tussen twee omlopende lussen, vier
// kwarten rond een top of pool (een kegel met zijn top of een bolkap met haar pool in het vlak).
// Snijpunten op bestaande hoekpunten hebben de voorkeur: dan blijft elke zijde één rand. Geen meridiaan in
// een te vermijden vlak (vm).
std::vector<Stuk> deel_band(const Stuk& s,const Vermijd* vm=nullptr) {
    const auto& d=s.d;
    std::vector<int> band;
    for (std::size_t i=0;i<s.lussen.size();++i)
        if (std::abs(omloop(d,s.lussen[i]))>pi) band.push_back(int(i));
    if (band.empty()) return {s};
    // Eén omlopende lus: een kegel met zijn top of een bolkap met zijn pool in het vlak.
    P top{};
    if (band.size()==1) {
        if (d.soort==Drager::kegel) top=d.o-d.z*(d.r/wis::tan(d.hoek));
        else if (d.soort==Drager::torus && d.r>=d.R) {
            // Spil- of hoorntorus: de top op de as aan de kant van het vlak.
            const double h=std::sqrt(d.r*d.r-d.R*d.R);
            top=d.o+d.z*(dot(s.lussen[band[0]].front().p.front()-d.o,d.z)>=0?h:-h);
        } else {
            eis(d.soort==Drager::bol,"afronden: band met één omlopende lus op deze drager");
            bool noord=(omloop(d,s.lussen[band[0]])>0)==s.zin;
            top=d.o+d.z*(noord?d.r:-d.r);
        }
    }
    eis(band.size()==1 || band.size()==2,"afronden: band met meer dan twee omlopende lussen");
    const int N=band.size()==1?4:2;
    const double stap=2*pi/N;
    auto op_een=[&](double a,double u,double tol) {
        for (int j=0;j<N;++j) { double m=u+j*stap; if (std::abs(draai_bij(a,m)-m)<tol) return true; }
        return false;
    };
    // Kandidaten: hoekpunthoeken van de banden; anders het midden tussen hoekpunten.
    std::vector<double> kandidaten;
    for (int b:band) for (auto& k:s.lussen[b]) kandidaten.push_back(param(d,k.p.front()).u);
    auto vrij_van_gaten=[&](double u) {
        for (std::size_t i=0;i<s.lussen.size();++i) {
            if (std::find(band.begin(),band.end(),int(i))!=band.end()) continue;
            auto m=uitrol(d,s.lussen[i],u);
            double lo=1e300,hi=-1e300;
            for (auto q:m) { lo=std::min(lo,q.u); hi=std::max(hi,q.u); }
            for (int j=-N;j<=N;++j) for (double k:{-2*pi,0.,2*pi}) { double w=u+j*stap; if (w+k>lo-1e-9 && w+k<hi+1e-9) return false; }
        }
        return true;
    };
    auto score=[&](double u) {
        int n=0;
        for (int b:band) for (auto& k:s.lussen[b]) {
            double a=param(d,k.p.front()).u;
            if (op_een(a,u,1e-9)) ++n;
        }
        return n;
    };
    // Een meridiaan waarop een rand ligt (de raaklijn van een afronding op een cilinder) kan geen naad zijn.
    auto langs_rand=[&](double u) {
        for (auto& l:s.lussen) for (auto& k:l) {
            bool op=true;
            for (double t:{.25,.5,.75}) {
                P p=k(t);
                if (pool(d,p)) continue;
                double a=param(d,p).u;
                op=op && op_een(a,u,1e-7);
            }
            if (op) return true;
        }
        return false;
    };
    std::pair<double,double> vb{0,0};
    if (vm && !vm->empty()) vb=hoogtes(s);
    auto vermeden=[&](double u) {
        for (int j=0;j<N;++j) if (meridiaan_vermeden(d,u+j*stap,vb.first,vb.second,vm)) return true;
        return false;
    };
    double beste=0; int bs=-1;
    for (double u:kandidaten) if (vrij_van_gaten(u) && !langs_rand(u) && !vermeden(u) && score(u)>bs) { bs=score(u); beste=u; }
    if (bs<0) {
        for (int i=0;i<64 && bs<0;++i) { double u=-pi+2*pi*(i+.5)/64; if (vrij_van_gaten(u) && !langs_rand(u) && !vermeden(u)) { bs=0; beste=u; } }
        eis(bs>=0,"afronden: geen vrije meridiaan om de band te delen");
    }
    // Snij elke bandlus op beide meridianen.
    auto snij=[&](nurbs::Lus l,double u) {
        nurbs::Lus r;
        for (auto& k:l) {
            const int n=64;
            double ref=param(d,k.p.front()).u;
            std::vector<double> a(n+1);
            for (int i=0;i<=n;++i) { a[i]=draai_bij(param(d,k(double(i)/n)).u,ref); ref=a[i]; }
            double doel=draai_bij(u,a[0]);
            bool gesneden=false;
            for (int i=0;i<n && !gesneden;++i) {
                double lo=a[i]-doel,hi=a[i+1]-doel;
                for (double kk:{0.,2*pi,-2*pi}) {
                    double l1=lo+kk,h1=hi+kk;
                    if ((l1<0 && h1>=0) || (l1>0 && h1<=0)) {
                        double t0=double(i)/n,t1=double(i+1)/n,f0=l1;
                        for (int it=0;it<80;++it) {
                            double tm=(t0+t1)/2;
                            double fm=draai_bij(param(d,k(tm)).u,doel-kk)-(doel-kk);
                            if ((fm<0)==(f0<0)) { t0=tm; f0=fm; } else t1=tm;
                        }
                        double t=(t0+t1)/2;
                        if (t>1e-9 && t<1-1e-9) {
                            r.push_back(deelrand(k,0,t));
                            r.push_back(deelrand(k,t,1));
                            r[r.size()-2].p.back()=r.back().p.front();
                            gesneden=true;
                        }
                        break;
                    }
                }
            }
            if (!gesneden) r.push_back(k);
        }
        return r;
    };
    std::vector<nurbs::Lus> lussen=s.lussen;
    for (int b:band) for (int j=0;j<N;++j) lussen[b]=snij(lussen[b],beste+j*stap);
    // Verdeel de stukken van de banden over de sectoren.
    auto sector=[&](double u) {
        double w=draai_bij(u,beste+pi)-beste;
        return std::clamp(int(std::floor(w/stap)),0,N-1);
    };
    auto helft_van=[&](const Kromme& k) { return sector(param(d,k(.5)).u); };
    auto op_meridiaan=[&](P p,double u) { return std::abs(draai_bij(param(d,p).u,u)-u)<1e-7; };
    std::vector<Stuk> uit(N,Stuk{d,s.zin,{}});
    for (int h=0;h<N;++h) {
        double ub=beste+h*stap,ue=ub+stap;
        // Elke band levert één doorlopend stuk binnen de helft.
        std::vector<nurbs::Lus> delen;
        for (int b:band) {
            auto& l=lussen[b];
            int n=int(l.size()),start=-1;
            for (int i=0;i<n;++i) if (helft_van(l[i])==h && helft_van(l[(i+n-1)%n])!=h) start=i;
            if (start<0 && omgeving_gezet("WKERN_ROND_SPOOR")) {
                std::fprintf(stderr,"band niet te delen: soort %d o=(%g,%g,%g) N %d sector %d beste %g stukken",int(d.soort),d.o.x,d.o.y,d.o.z,N,h,beste);
                for (auto& k:l) std::fprintf(stderr," [u %g..%g s%d]",param(d,k(0)).u,param(d,k(1)).u,helft_van(k));
                std::fprintf(stderr,"\n");
            }
            eis(start>=0,"afronden: band niet te delen");
            nurbs::Lus stuk;
            for (int i=0;i<n;++i) { auto& k=l[(start+i)%n]; if (helft_van(k)!=h) break; stuk.push_back(k); }
            delen.push_back(stuk);
        }
        nurbs::Lus lus;
        auto naad=[&](P p,P q) {
            if (d.soort==Drager::cilinder || d.soort==Drager::kegel) return nurbs::lijn(p,q);
            bool pool=band.size()==1 && norm(p-top)<1e-9*(1+d.r);
            double um=param(d,pool?q:p).u;
            P y=lokaal_y(d);
            P er=d.x*wis::cos(um)+y*wis::sin(um);
            P c=d.soort==Drager::torus?d.o+er*d.R:d.o;
            P nn=kruis(er,d.z);
            double vp=param(d,p).v,vq=param(d,q).v;
            return vp<vq?boog(c,nn,p,q):nurbs::keer(boog(c,nn,q,p));
        };
        if (band.size()==1) {
            auto& a=delen[0];
            lus.insert(lus.end(),a.begin(),a.end());
            P p=a.back().p.back(),q=a.front().p.front();
            eis(op_meridiaan(p,ub) || op_meridiaan(p,ue),"afronden: bandstuk eindigt niet op een meridiaan");
            lus.push_back(naad(p,top));
            lus.push_back(naad(top,q));
        }
        for (int i=0;i<2 && band.size()==2;++i) {
            auto& a=delen[i];
            auto& b=delen[1-i];
            lus.insert(lus.end(),a.begin(),a.end());
            P p=a.back().p.back(),q=b.front().p.front();
            eis(op_meridiaan(p,ub) || op_meridiaan(p,ue),"afronden: bandstuk eindigt niet op een meridiaan");
            if (d.soort==Drager::cilinder || d.soort==Drager::kegel) lus.push_back(nurbs::lijn(p,q));
            else {
                double um=param(d,p).u;
                P y=lokaal_y(d);
                P er=d.x*wis::cos(um)+y*wis::sin(um);
                P c=d.soort==Drager::torus?d.o+er*d.R:d.o;
                P nn=kruis(er,d.z);
                double vp=param(d,p).v,vq=param(d,q).v;
                lus.push_back(vp<vq?boog(c,nn,p,q):nurbs::keer(boog(c,nn,q,p)));
            }
        }
        uit[h].lussen.push_back(lus);
        for (std::size_t i=0;i<lussen.size();++i) {
            if (std::find(band.begin(),band.end(),int(i))!=band.end()) continue;
            if (sector(param(d,lussen[i].front()(.5)).u)==h) uit[h].lussen.push_back(lussen[i]);
        }
    }
    return uit;
}

// Gebied van een lus in (u,v), uitgerold rond de hoek van het eerste punt.
struct Gebied { double u0,u1,v0,v1; };
Gebied gebied(const Stuk& s) {
    double ref=param(s.d,s.lussen.front().front().p.front()).u;
    Gebied g{1e300,-1e300,1e300,-1e300};
    for (auto& l:s.lussen) {
        auto m=uitrol(s.d,l,ref,48);
        std::size_t j=0;
        for (auto& k:l) for (int i=0;i<48;++i,++j) {
            auto q=m[j];
            if (!pool(s.d,k(i/48.))) { g.u0=std::min(g.u0,q.u); g.u1=std::max(g.u1,q.u); }
            g.v0=std::min(g.v0,q.v); g.v1=std::max(g.v1,q.v);
        }
    }
    // Hoekpunten exact meenemen.
    for (auto& l:s.lussen) for (auto& k:l) for (P p:{k.p.front(),k.p.back()}) {
        if (pool(s.d,p)) continue;
        auto q=param(s.d,p);
        q.u=draai_bij(q.u,(g.u0+g.u1)/2);
        g.u0=std::min(g.u0,q.u); g.u1=std::max(g.u1,q.u);
    }
    return g;
}
// De monsters van gebied() kunnen het uiterste van een gebogen rand missen (tot (1/48)^2/8 van zijn
// tweede afgeleide, bij een afrondingsrand meer dan de marge van de lap). Ligt het echte uiterste
// (gulden snede rond het beste monster) buiten de lap met zijn marge, dan wordt de lap tot daar
// verruimd: elke rand ligt op zijn vlak.
Gebied dek_randen(const Stuk& s,Gebied g) {
    const double mu=std::max(1e-7,(g.u1-g.u0)*1e-6),mv=std::max(1e-7*(1+std::abs(g.v1)),(g.v1-g.v0)*1e-6);
    const double mid_u=(g.u0+g.u1)/2,mid_v=(g.v0+g.v1)/2;
    Gebied r=g;
    for (auto& l:s.lussen) for (auto& k:l) for (int as=0;as<2;++as) {
        auto waarde=[&](double t,bool& geldig) {
            P p=k(t);
            auto q=param(s.d,p);
            geldig=as==1 || !pool(s.d,p);
            if (as==0) return draai_bij(q.u,mid_u);
            return s.d.soort==Drager::torus?draai_bij(q.v,mid_v):q.v;
        };
        for (int zin:{-1,1}) {
            int beste=-1;
            double bw=-1e300;
            bool geldig;
            for (int i=0;i<=48;++i) {
                double w=zin*waarde(i/48.,geldig);
                if (geldig && w>bw) { bw=w; beste=i; }
            }
            if (beste<0) continue;
            double a=std::max(0,beste-1)/48.,b=std::min(48,beste+1)/48.;
            constexpr double gs=0.6180339887498949;
            double x1=b-gs*(b-a),x2=a+gs*(b-a);
            double f1=zin*waarde(x1,geldig),f2=zin*waarde(x2,geldig);
            for (int it=0;it<80 && b-a>1e-15;++it) {
                if (f1<f2) { a=x1; x1=x2; f1=f2; x2=a+gs*(b-a); f2=zin*waarde(x2,geldig); }
                else { b=x2; x2=x1; f2=f1; x1=b-gs*(b-a); f1=zin*waarde(x1,geldig); }
            }
            const double x=zin*std::max(bw,std::max(f1,f2));
            if (as==0 && zin>0 && x>g.u1+mu) r.u1=std::max(r.u1,x);
            if (as==0 && zin<0 && x<g.u0-mu) r.u0=std::min(r.u0,x);
            if (as==1 && zin>0 && x>g.v1+mv) r.v1=std::max(r.v1,x);
            if (as==1 && zin<0 && x<g.v0-mv) r.v0=std::min(r.v0,x);
        }
    }
    return r;
}
bool rechthoek(const Stuk& s,const Gebied& g) {
    if (s.lussen.size()!=1) return false;
    double mu=(g.u0+g.u1)/2;
    double su=std::max(1e-9,(g.u1-g.u0)*1e-9),sv=std::max(1e-9,(g.v1-g.v0)*1e-9);
    int zijden=0;
    for (auto& k:s.lussen.front()) {
        double u0=1e300,u1=-1e300,v0=1e300,v1=-1e300;
        for (int i=0;i<=8;++i) {
            P p=k(i/8.);
            auto q=param(s.d,p);
            q.u=draai_bij(q.u,mu);
            bool pool=(s.d.soort==Drager::bol && std::abs(std::abs(q.v)-pi/2)<1e-9) ||
                      (s.d.soort==Drager::kegel && std::abs(s.d.r+q.v*wis::tan(s.d.hoek))<1e-9) ||
                      (s.d.soort==Drager::torus && rolbal::pool(s.d,p));
            if (!pool) { u0=std::min(u0,q.u); u1=std::max(u1,q.u); }
            v0=std::min(v0,q.v); v1=std::max(v1,q.v);
        }
        bool vast_u=u1-u0<su && (std::abs(u0-g.u0)<su || std::abs(u0-g.u1)<su);
        bool vast_v=v1-v0<sv && (std::abs(v0-g.v0)<sv || std::abs(v0-g.v1)<sv);
        if (!vast_u && !vast_v) return false;
        ++zijden;
    }
    return zijden<=4;
}
}

// Een rechthoekig vlak dat de volledige lap over zijn gebied is: elke lusrand is een rand van die
// lap, met dezelfde parametrisering.
bool volledige_lap(const Stuk& s,const Gebied& gb) {
    if (!rechthoek(s,gb)) return false;
    Lap lap=dek(s.d,gb.u0,gb.u1,gb.v0,gb.v1,false);
    // Niet ruimer dan de afstand waarop de schil twee hoekpunten als één ziet (1e-8 mm): een volledige lap neemt de
    // zijden van de lap als randen, en een buur die de eigen rand houdt, moet in dezelfde hoekpunten eindigen.
    double sch=std::min(1e-8,1e-9*std::max(1.,norm(s.d.o)+s.d.r+s.d.R));
    for (auto& k:s.lussen.front()) {
        bool gevonden=false;
        for (int i=0;i<4 && !gevonden;++i) {
            Kromme r=nurbs::rand(lap,i);
            for (bool om:{false,true}) {
                Kromme q=om?nurbs::keer(r):r;
                bool zelfde=true;
                for (double tt:{0.,.25,.5,.75,1.}) zelfde=zelfde && norm(q(tt)-k(tt))<sch;
                gevonden=gevonden || zelfde;
            }
        }
        if (!gevonden) {
            if (omgeving_gezet("WKERN_ROND_SPOOR")) {
                std::fprintf(stderr,"geen lapzijde: soort %d u %.17g..%.17g v %g..%g kromme g%d n%zu (%g,%g,%g)->(%g,%g,%g) m(%g,%g,%g)\n",int(s.d.soort),gb.u0,gb.u1,gb.v0,gb.v1,
                             k.g,k.p.size(),k(0).x,k(0).y,k(0).z,k(1).x,k(1).y,k(1).z,k(.5).x,k(.5).y,k(.5).z);
                for (int i=0;i<4;++i) { Kromme r=nurbs::rand(lap,i); std::fprintf(stderr,"   zijde %d g%d n%zu (%g,%g,%g)->(%g,%g,%g) m(%g,%g,%g)\n",i,r.g,r.p.size(),r(0).x,r(0).y,r(0).z,r(1).x,r(1).y,r(1).z,r(.5).x,r(.5).y,r(.5).z); }
            }
            return false;
        }
    }
    return true;
}

// Deel een vlak (geen band) langs de meridiaan u = uc in twee zijden. Elke lus wordt op
// de meridiaan geknipt; de snijpunten liggen langs de meridiaan afwisselend onder en boven
// het vlak en worden twee aan twee met een naad verbonden. Gaten gaan naar de buitenlus
// die ze omvat.
std::vector<Stuk> deel_meridiaan(const Stuk& s,double mid,double uc) {
    const auto& d=s.d;
    auto u_van=[&](P p) { return draai_bij(param(d,p).u,mid); };
    // Oriëntatie van (u,v) tegenover de uitwendige normaal.
    int zin;
    {
        P q=s.lussen.front().front()(.5);
        double h=1e-6;
        auto uv=param(d,q);
        Drager dd=d;
        auto punt=[&](double u,double v) {
            P y=lokaal_y(dd),er=dd.x*wis::cos(u)+y*wis::sin(u);
            switch (dd.soort) {
            case Drager::cilinder: return dd.o+er*dd.r+dd.z*v;
            case Drager::kegel: return dd.o+er*(dd.r+v*wis::tan(dd.hoek))+dd.z*v;
            case Drager::bol: return dd.o+(er*wis::cos(v)+dd.z*wis::sin(v))*dd.r;
            default: return dd.o+er*(dd.R+dd.r*wis::cos(v))+dd.z*(dd.r*wis::sin(v));
            }
        };
        P du=punt(uv.u+h,uv.v)-punt(uv.u-h,uv.v),dv=punt(uv.u,uv.v+h)-punt(uv.u,uv.v-h),n;
        d.voet(q,n,q);
        if (!s.zin) n=n*-1.;
        zin=dot(kruis(du,dv),n)>0?1:-1;
    }
    struct Snee { P p; double v; int lus; std::size_t stuk; int richting; };
    std::vector<nurbs::Lus> lussen;
    std::vector<Snee> sneden;
    for (std::size_t li=0;li<s.lussen.size();++li) {
        nurbs::Lus uit;
        for (auto& k:s.lussen[li]) {
            const int n=96;
            std::vector<double> ts{0};
            double vorige=u_van(k(0))-uc;
            for (int i=1;i<=n;++i) {
                double ti=double(i)/n,f=u_van(k(ti))-uc;
                if ((vorige<0)!=(f<0) && std::abs(f-vorige)<pi) {
                    double t0=double(i-1)/n,t1=ti,f0=vorige;
                    for (int it=0;it<80;++it) {
                        double tm=(t0+t1)/2,fm=u_van(k(tm))-uc;
                        if ((fm<0)==(f0<0)) { t0=tm; f0=fm; } else t1=tm;
                    }
                    double tm=(t0+t1)/2;
                    eis(tm>1e-9 && tm<1-1e-9,"afronden: meridiaan door een hoekpunt");
                    ts.push_back(tm);
                }
                vorige=f;
            }
            ts.push_back(1);
            for (std::size_t i=1;i<ts.size();++i) {
                Kromme stuk=ts.size()==2?k:deelrand(k,ts[i-1],ts[i]);
                if (!uit.empty() && i>1) stuk.p.front()=uit.back().p.back();
                uit.push_back(stuk);
                if (i+1<ts.size()) {
                    P p=stuk.p.back();
                    int r=u_van(stuk(.5))<uc?1:-1; // van zijde A (u<uc) naar B
                    sneden.push_back({p,param(d,p).v,int(li),uit.size()-1,r});
                }
            }
        }
        lussen.push_back(uit);
    }
    eis(sneden.size()%2==0,"afronden: oneven aantal sneden met de meridiaan");
    if (sneden.empty()) return {s};
    std::vector<int> volgorde(sneden.size());
    for (std::size_t i=0;i<volgorde.size();++i) volgorde[i]=int(i);
    std::stable_sort(volgorde.begin(),volgorde.end(),[&](int a,int b) { return sneden[a].v<sneden[b].v; });
    std::vector<int> paar(sneden.size(),-1);
    for (std::size_t i=0;i+1<volgorde.size();i+=2) {
        auto& a=sneden[volgorde[i]];
        auto& b=sneden[volgorde[i+1]];
        // Onderrand: het vlak ligt erboven.
        eis(a.richting*zin>0 && b.richting*zin<0,"afronden: sneden met de meridiaan wisselen niet af");
        paar[volgorde[i]]=volgorde[i+1];
        paar[volgorde[i+1]]=volgorde[i];
    }
    auto naad=[&](P p,P q) {
        if (d.soort==Drager::cilinder || d.soort==Drager::kegel) return nurbs::lijn(p,q);
        double um=param(d,p).u;
        P y=lokaal_y(d),er=d.x*wis::cos(um)+y*wis::sin(um);
        P c=d.soort==Drager::torus?d.o+er*d.R:d.o;
        P nn=kruis(er,d.z);
        double vp=param(d,p).v,vq=param(d,q).v;
        return vp<vq?boog(c,nn,p,q):nurbs::keer(boog(c,nn,q,p));
    };
    // Snede na stuk (lus, index): het eindpunt van dat stuk.
    std::map<std::pair<int,std::size_t>,int> na;
    for (std::size_t i=0;i<sneden.size();++i) na[{sneden[i].lus,sneden[i].stuk}]=int(i);
    std::vector<std::vector<bool>> gebruikt(lussen.size());
    for (std::size_t i=0;i<lussen.size();++i) gebruikt[i].assign(lussen[i].size(),false);
    std::vector<nurbs::Lus> nieuw[2];
    for (std::size_t li=0;li<lussen.size();++li) for (std::size_t si=0;si<lussen[li].size();++si) {
        if (gebruikt[li][si]) continue;
        bool kruist=false;
        for (auto& sn:sneden) kruist=kruist || sn.lus==int(li);
        int zijde=u_van(lussen[li][si](.5))<uc?0:1;
        nurbs::Lus lus;
        if (!kruist) {
            for (std::size_t j=0;j<lussen[li].size();++j) gebruikt[li][j]=true;
            nieuw[zijde].push_back(lussen[li]);
            continue;
        }
        int l=int(li); std::size_t k=si;
        for (int stap=0;stap<100000;++stap) {
            if (gebruikt[l][k]) break;
            gebruikt[l][k]=true;
            lus.push_back(lussen[l][k]);
            auto it=na.find({l,k});
            if (it==na.end()) { k=(k+1)%lussen[l].size(); continue; }
            int j=paar[it->second];
            lus.push_back(naad(sneden[it->second].p,sneden[j].p));
            l=sneden[j].lus; k=(sneden[j].stuk+1)%lussen[l].size();
        }
        nieuw[zijde].push_back(lus);
    }
    // Buitenlussen en gaten per zijde.
    std::vector<Stuk> uit;
    for (int z=0;z<2;++z) {
        auto veelhoek=[&](const nurbs::Lus& l) {
            std::vector<UV> r;
            for (auto& k:l) for (int i=0;i<16;++i) { auto q=param(d,k(i/16.)); q.u=draai_bij(q.u,mid); r.push_back(q); }
            return r;
        };
        auto opp=[&](const std::vector<UV>& r) {
            double a=0;
            for (std::size_t i=0;i<r.size();++i) { auto& p=r[i]; auto& q=r[(i+1)%r.size()]; a+=p.u*q.v-q.u*p.v; }
            return a/2*zin;
        };
        auto binnen=[&](const std::vector<UV>& r,UV q) {
            bool in=false;
            for (std::size_t i=0,j=r.size()-1;i<r.size();j=i++)
                if ((r[i].v>q.v)!=(r[j].v>q.v) && q.u<(r[j].u-r[i].u)*(q.v-r[i].v)/(r[j].v-r[i].v)+r[i].u) in=!in;
            return in;
        };
        std::vector<int> buiten;
        for (std::size_t i=0;i<nieuw[z].size();++i) if (opp(veelhoek(nieuw[z][i]))>0) buiten.push_back(int(i));
        for (int b:buiten) {
            Stuk st{d,s.zin,{nieuw[z][b]}};
            auto vb=veelhoek(nieuw[z][b]);
            for (std::size_t i=0;i<nieuw[z].size();++i) {
                if (std::find(buiten.begin(),buiten.end(),int(i))!=buiten.end()) continue;
                auto q=param(d,nieuw[z][i].front()(.5)); q.u=draai_bij(q.u,mid);
                if (binnen(vb,q)) st.lussen.push_back(nieuw[z][i]);
            }
            uit.push_back(st);
        }
    }
    return uit;
}

namespace {
// Deel een omwentelingsvlak tot elk stuk binnen 170 graden ligt of een volledige lap is. Geen meridiaan in een
// te vermijden vlak (vm).
void deel_breed(std::vector<Stuk> werk,std::vector<Stuk>& alle,const Vermijd* vm=nullptr) {
    while (!werk.empty()) {
        Stuk t=werk.back(); werk.pop_back();
        auto gb=gebied(t);
        if (gb.u1-gb.u0<groot_stuk-1e-3 || volledige_lap(t,gb)) { alle.push_back(t); continue; }
        if (omgeving_gezet("WKERN_ROND_SPOOR"))
            std::fprintf(stderr,"breed: soort %d u %g..%g v %g..%g lussen %zu krommen %zu o=(%g,%g,%g)\n",int(t.d.soort),
                         gb.u0,gb.u1,gb.v0,gb.v1,t.lussen.size(),t.lussen.front().size(),t.d.o.x,t.d.o.y,t.d.o.z);
        double mid=(gb.u0+gb.u1)/2,uc=mid;
        // Weg van hoekpunten, en van de naden tussen de stukken van een rand die geen cirkelboog is: die
        // wordt door knoopinvoeging geknipt (deelkromme), en een knip vlak naast een bestaande knoop laat
        // een vak van lengte nul achter (een cirkelboog wordt uit zijn eindpunten opnieuw opgebouwd). De
        // meridiaan is een vrije keuze: hij komt in algemene ligging tegenover de rand.
        std::vector<double> naden;
        for (auto& l:t.lussen) for (auto& k:l) {
            P c,n;
            if (cirkelboog(k,c,n)) continue;
            for (std::size_t i=1;i+1<k.k.size();++i)
                if (k.k[i]>0 && k.k[i]<1 && k.k[i]!=k.k[i-1]) naden.push_back(param(t.d,k(k.k[i])).u);
        }
        for (int poging=0;poging<20;++poging) {
            bool vrij=true;
            for (auto& l:t.lussen) for (auto& k:l)
                vrij=vrij && std::abs(draai_bij(param(t.d,k.p.front()).u,mid)-uc)>1e-4;
            for (double u:naden) vrij=vrij && std::abs(draai_bij(u,mid)-uc)>1e-4;
            vrij=vrij && !meridiaan_vermeden(t.d,uc,gb.v0,gb.v1,vm);
            if (vrij) break;
            uc=mid+(gb.u1-gb.u0)*0.0123*(poging+1)*(poging%2?1:-1);
        }
        auto delen=deel_meridiaan(t,mid,uc);
        eis(delen.size()>=2,"afronden: breed vlak niet te delen");
        for (auto& x:delen) werk.push_back(x);
    }
}
// Een splinevlak met een samengevallen rand (een driezijdig vlak met een top) waarvan de lus precies
// uit de overige randen van zijn lap bestaat: de volledige lap, want de top is een singulier punt van
// de parametrisering en kan niet in een trimlus liggen.
// Een volle torus: één vlak dat alleen door zijn twee naden begrensd is (een parallel om de as en een meridiaan om
// de buis, elk heen en terug, alle vier gesloten in hetzelfde punt). Het loopt in beide richtingen rond en past in
// geen lap; het wordt een rooster van 4 x 4 rechthoeken in (u, v) met cirkelbogen als randen (elk 90 graden om de
// as en 90 graden om de buis). De hoekpunten liggen op de drager, het eerste is het punt van de naden zelf; elke
// rand wordt één keer gemaakt en door beide buren gebruikt.
bool deel_volle_torus(const Stuk& s,std::vector<Stuk>& uit) {
    const auto& d=s.d;
    if (d.soort!=Drager::torus || !(d.R>d.r) || !(d.r>0) || s.lussen.size()!=1 || s.lussen[0].size()!=4) return false;
    const double maat=d.R+d.r;
    for (auto& k:s.lussen[0]) if (norm(k.p.front()-k.p.back())>1e-9*maat) return false;
    for (auto& k:s.lussen[0]) if (norm(k.p.front()-s.lussen[0][0].p.front())>1e-9*maat) return false;
    constexpr int N=4;
    const P q=s.lussen[0][0].p.front();
    const UV a=param(d,q);
    const P y=lokaal_y(d);
    std::array<std::array<P,N>,N> p;
    for (int i=0;i<N;++i) for (int j=0;j<N;++j) {
        if (!i && !j) { p[0][0]=q; continue; }
        const double u=a.u+2*pi*i/N,v=a.v+2*pi*j/N;
        const P er=d.x*wis::cos(u)+y*wis::sin(u);
        p[i][j]=d.o+er*(d.R+d.r*wis::cos(v))+d.z*(d.r*wis::sin(v));
    }
    // par[i][j]: parallel op v_j van u_i naar u_i+1; mer[i][j]: meridiaan op u_i van v_j naar v_j+1.
    std::array<std::array<Kromme,N>,N> par,mer;
    for (int i=0;i<N;++i) for (int j=0;j<N;++j) {
        const double v=a.v+2*pi*j/N,u=a.u+2*pi*i/N;
        par[i][j]=boog(d.o+d.z*(d.r*wis::sin(v)),d.z,p[i][j],p[(i+1)%N][j]);
        const P er=d.x*wis::cos(u)+y*wis::sin(u);
        mer[i][j]=boog(d.o+er*d.R,kruis(er,d.z),p[i][j],p[i][(j+1)%N]);
    }
    for (int i=0;i<N;++i) for (int j=0;j<N;++j) {
        nurbs::Lus l{par[i][j],mer[(i+1)%N][j],nurbs::keer(par[i][(j+1)%N]),nurbs::keer(mer[i][j])};
        if (!s.zin) l=nurbs::keer(l);
        uit.push_back(Stuk{d,s.zin,{l}});
    }
    return true;
}

bool lap_met_top(const Stuk& s) {
    if (s.d.soort!=Drager::spline || s.lussen.size()!=1) return false;
    const auto& lap=s.d.lap;
    double maat=1;
    for (auto& rij:lap.p) for (P q:rij) maat=std::max({maat,std::abs(q.x),std::abs(q.y),std::abs(q.z)});
    const double tol=1e-9*maat;
    std::vector<Kromme> randen;
    for (int i=0;i<4;++i) {
        Kromme k=nurbs::rand(lap,i);
        bool nul=true;
        for (P q:k.p) nul=nul && norm(q-k.p.front())<=tol;
        if (!nul) randen.push_back(k);
    }
    const auto& lus=s.lussen.front();
    if (randen.size()==4 || randen.size()!=lus.size()) return false;
    for (auto& k:lus) {
        bool gevonden=false;
        for (auto& e:randen) {
            const bool heen=norm(k.p.front()-e.p.front())<=tol && norm(k.p.back()-e.p.back())<=tol;
            const bool terug=norm(k.p.front()-e.p.back())<=tol && norm(k.p.back()-e.p.front())<=tol;
            if ((heen || terug) && norm(k(.5)-e(.5))<=tol) gevonden=true;
        }
        if (!gevonden) return false;
    }
    return true;
}
// Een kegel- of bolstuk met zijn top of pool als hoekpunt kan alleen als volledige lap (de top is
// een singulier punt van elke parametrisering). Heeft de rand tegenover de top meer dan één kromme,
// dan wordt het stuk per kromme in sectoren gedeeld, met naden van elk hoekpunt naar de top.
bool deel_top(const Stuk& s,std::vector<Stuk>& uit) {
    if (s.lussen.size()!=1 || (s.d.soort!=Drager::kegel && s.d.soort!=Drager::bol)) return false;
    auto& l=s.lussen.front();
    const int n=int(l.size());
    if (n<=3) return false;
    int in=-1;
    for (int i=0;i<n;++i) if (pool(s.d,l[i].p.back())) in=i;
    if (in<0) return false;
    const auto& d=s.d;
    P top=l[in].p.back();
    auto naad=[&](P p,P q) {
        if (d.soort==Drager::kegel) return nurbs::lijn(p,q);
        P m=pool(d,p)?q:p;
        double um=param(d,m).u;
        P y=lokaal_y(d),er=d.x*wis::cos(um)+y*wis::sin(um);
        P nn=kruis(er,d.z);
        double vp=param(d,p).v,vq=param(d,q).v;
        if (pool(d,p)) vp=dot(p-d.o,d.z)>0?pi/2:-pi/2;
        if (pool(d,q)) vq=dot(q-d.o,d.z)>0?pi/2:-pi/2;
        return vp<vq?boog(d.o,nn,p,q):nurbs::keer(boog(d.o,nn,q,p));
    };
    const int out=(in+1)%n;
    std::vector<Kromme> keten;
    for (int i=(out+1)%n;i!=in;i=(i+1)%n) keten.push_back(l[i]);
    if (keten.size()<2) return false;
    for (std::size_t j=0;j<keten.size();++j) {
        Kromme a=j==0?l[out]:naad(top,keten[j].p.front());
        Kromme b=j+1==keten.size()?l[in]:naad(keten[j].p.back(),top);
        uit.push_back(Stuk{d,s.zin,{nurbs::Lus{a,keten[j],b}}});
    }
    return true;
}

}
// Een gedeelde rand die in één vlak geknipt is, ook in zijn buren knippen.
void knip_gedeeld(std::vector<Stuk>& alle) {
    std::vector<P> knopen;
    double maat=1;
    for (auto& s:alle) for (auto& l:s.lussen) for (auto& k:l) {
        knopen.push_back(k.p.front());
        maat=std::max({maat,std::abs(k.p.front().x),std::abs(k.p.front().y),std::abs(k.p.front().z)});
    }
    const double tol=1e-9*maat;
    for (auto& s:alle) for (auto& l:s.lussen) {
        nurbs::Lus uit;
        for (auto& k0:l) {
            std::vector<Kromme> stapel{k0};
            while (!stapel.empty()) {
                Kromme k=stapel.back(); stapel.pop_back();
                P lo=k.p.front(),hi=lo;
                for (P q:k.p) {
                    lo={std::min(lo.x,q.x),std::min(lo.y,q.y),std::min(lo.z,q.z)};
                    hi={std::max(hi.x,q.x),std::max(hi.y,q.y),std::max(hi.z,q.z)};
                }
                bool geknipt=false;
                for (P v:knopen) {
                    if (v.x<lo.x-tol || v.y<lo.y-tol || v.z<lo.z-tol || v.x>hi.x+tol || v.y>hi.y+tol || v.z>hi.z+tol) continue;
                    if (norm(v-k.p.front())<=tol || norm(v-k.p.back())<=tol) continue;
                    double tv=dichtst(k,v);
                    if (tv<=1e-9 || tv>=1-1e-9 || norm(k(tv)-v)>tol) continue;
                    Kromme a=deelrand(k,0,tv),b=deelrand(k,tv,1);
                    a.p.back()=v; b.p.front()=v;
                    stapel.push_back(b); stapel.push_back(a);
                    geknipt=true;
                    break;
                }
                if (!geknipt) uit.push_back(k);
            }
        }
        l=uit;
    }
}

nurbs::Lichaam lichaam(const Romp& romp) { return lichaam(romp,{}); }

nurbs::Lichaam lichaam(const Romp& romp,const std::vector<std::pair<P,P>>& vermijd) {
    const Vermijd* vm=vermijd.empty()?nullptr:&vermijd;
    std::vector<Stuk> alle;
    for (auto& s:stukken(romp,true)) {
        if (s.d.soort==Drager::torus) {
            // De naad van de buishoek tegenover het midden van het vlak.
            double c=0,sn=0;
            for (auto& l:s.lussen) for (auto& k:l) for (int i=0;i<8;++i) {
                P e=k(i/8.)-s.d.o,y=kruis(s.d.z,s.d.x);
                double h=dot(e,s.d.z),rho=wis::hypot(dot(e,s.d.x),dot(e,y));
                double v=wis::atan2(h,rho-s.d.R);
                c+=wis::cos(v); sn+=wis::sin(v);
            }
            if (wis::hypot(c,sn)>1e-9) s.d.v0=wis::atan2(sn,c);
        }
        if (deel_volle_torus(s,alle)) continue;
        if (omwenteling(s.d)) deel_breed(deel_band(s,vm),alle,vm);
        else alle.push_back(s);
    }
    // Knippen in de buren kan een volledige lap breken: dan alsnog delen, en opnieuw knippen.
    for (int ronde=0;;++ronde) {
        knip_gedeeld(alle);
        std::vector<Stuk> nieuw;
        bool meer=false;
        for (auto& t:alle) {
            if (omwenteling(t.d) && deel_top(t,nieuw)) { meer=true; continue; }
            if (omwenteling(t.d)) {
                auto gb=gebied(t);
                if (!(gb.u1-gb.u0<groot_stuk-1e-3) && !volledige_lap(t,gb)) { deel_breed({t},nieuw,vm); meer=true; continue; }
            }
            nieuw.push_back(t);
        }
        alle=std::move(nieuw);
        if (!meer) break;
        eis(ronde<6,"afronden: vlakken blijven te breed na het knippen");
    }
    nurbs::Lichaam g;
    g.afwijking=romp.afwijking;
    for (auto& s:alle) {
        auto& d=s.d;
        if (d.soort==Drager::vlak) {
            P nrm=d.z*(s.zin?1.:-1.);
            std::size_t buiten=0;
            for (std::size_t i=0;i<s.lussen.size();++i) {
                P a{};
                P c=s.lussen[i].front().p.front();
                P vorige=c;
                for (auto& k:s.lussen[i]) for (int j=1;j<=16;++j) { P q=k(j/16.); a=a+kruis(vorige-c,q-c); vorige=q; }
                if (dot(a,nrm)>0) { buiten=i; break; }
            }
            std::vector<nurbs::Lus> gaten;
            for (std::size_t i=0;i<s.lussen.size();++i) if (i!=buiten) gaten.push_back(s.lussen[i]);
            g.vlak(s.lussen[buiten],gaten);
            // De drager zelf (punt, normaal en richting uit STEP, exact) blijft bij het vlak: een beslissing over
            // ligging in dat vlak gebeurt later op de drager, niet op de afgeronde punten van zijn randen.
            auto a=std::make_shared<nurbs::Analytisch>();
            a->soort=0; a->o=d.o; a->z=d.z; a->x=d.x; a->zin=s.zin;
            g.velden.back().analytisch=a;
            continue;
        }
        Lap lap;
        bool vol=false;
        if (d.soort==Drager::spline) { lap=d.lap; vol=lap_met_top(s); }
        else {
            auto gb=gebied(s);
            eis(gb.u1-gb.u0<2*pi-1e-9,"afronden: vlak omloopt zijn as");
            vol=volledige_lap(s,gb);
            auto maak=[&](Gebied gb) {
                double mu=vol?0:std::max(1e-7,(gb.u1-gb.u0)*1e-6),mv=vol?0:std::max(1e-7*(1+std::abs(gb.v1)),(gb.v1-gb.v0)*1e-6);
                if (d.soort==Drager::bol) { gb.v0=std::max(-pi/2,gb.v0-mv); gb.v1=std::min(pi/2,gb.v1+mv); }
                else if (d.soort==Drager::kegel) {
                    double t=wis::tan(d.hoek),apex=-d.r/t;
                    gb.v0-=mv; gb.v1+=mv;
                    if (t>0) gb.v0=std::max(gb.v0,apex); else if (t<0) gb.v1=std::min(gb.v1,apex);
                } else { gb.v0-=mv; gb.v1+=mv; }
                return dek(d,gb.u0-mu,gb.u1+mu,gb.v0,gb.v1,!vol);
            };
            lap=maak(vol?gb:dek_randen(s,gb));
        }
        // Oriëntatie van de lap tegenover de uitwendige normaal.
        auto j=lap(.5,.5);
        P ln=kruis(j.du,j.dv),nn;
        d.voet(j.p,nn,j.p);
        if (!s.zin) nn=nn*-1.;
        bool om=dot(ln,nn)<0;
        if (omgeving_gezet("WKERN_ROND_SPOOR")) {
            std::fprintf(stderr,"vlak %zu soort %d lussen %zu vol %d om %d krommen",g.velden.size(),int(d.soort),
                         s.lussen.size(),int(vol),int(om));
            for (auto& l:s.lussen) std::fprintf(stderr," %zu",l.size());
            std::fprintf(stderr," o=(%g,%g,%g) z=(%g,%g,%g) r=%g\n",d.o.x,d.o.y,d.o.z,d.z.x,d.z.y,d.z.z,d.r);
        }
        if (!vol && omgeving_gezet("WKERN_ROND_SPOOR")) {
            nurbs::Veld v; v.lap=lap;
            nurbs::Kaart kaart(v,s.lussen.front().front()(.5));
            double sprong=0,fout=0;
            for (auto& l:s.lussen) for (auto& k:l) {
                try {
                    P vorige=kaart.uv(k(0));
                    for (int i=1;i<=200;++i) {
                        P q=k(i/200.),w=kaart.uv(q);
                        sprong=std::max(sprong,norm(w-vorige));
                        fout=std::max(fout,norm(lap(w.x,w.y).p-q));
                        vorige=w;
                    }
                } catch (const std::exception& x) {
                    std::fprintf(stderr,"   kromme g%d n%zu (%g,%g,%g)->(%g,%g,%g): %s\n",k.g,k.p.size(),k(0).x,k(0).y,k(0).z,
                                 k(1).x,k(1).y,k(1).z,x.what());
                    for (int i=0;i<=200;++i) {
                        P q=k(i/200.);
                        double best=1e100; P w;
                        for (int a=0;a<=40;++a) for (int b=0;b<=40;++b) {
                            double f=norm(lap(a/40.,b/40.).p-q);
                            if (f<best) { best=f; w={a/40.,b/40.,0}; }
                        }
                        for (int it=0;it<200;++it) {
                            auto j=lap(w.x,w.y);
                            P nn=kruis(j.du,j.dv),d=q-j.p;
                            double du=dot(kruis(d,j.dv),nn)/dot(nn,nn),dv=dot(kruis(j.du,d),nn)/dot(nn,nn);
                            w.x=std::clamp(w.x+du,0.,1.); w.y=std::clamp(w.y+dv,0.,1.);
                        }
                        double f=norm(lap(w.x,w.y).p-q);
                        if (f>1e-8) std::fprintf(stderr,"      i %d q (%.9g,%.9g,%.9g) uv (%g,%g) afstand %g\n",i,q.x,q.y,q.z,w.x,w.y,f);
                    }
                }
            }
            std::fprintf(stderr,"   sprong %g fout %g\n",sprong,fout);
            if (omgeving_gezet("WKERN_ROND_KROMMEN")) for (auto& l:s.lussen) for (auto& k:l) {
                P a=kaart.uv(k(0)),b=kaart.uv(k(1));
                std::fprintf(stderr,"      g%d n%zu (%.4f,%.4f)->(%.4f,%.4f) xyz (%.3f,%.3f,%.3f)->(%.3f,%.3f,%.3f)\n",k.g,k.p.size(),
                             a.x,a.y,b.x,b.y,k(0).x,k(0).y,k(0).z,k(1).x,k(1).y,k(1).z);
            }
        }
        if (vol) g.voeg(lap,om);
        else {
            std::size_t buiten=0;
            if (s.lussen.size()>1) {
                double best=-1;
                nurbs::Veld tijdelijk; tijdelijk.lap=lap;
                for (std::size_t i=0;i<s.lussen.size();++i) {
                    double lo[2]={1e300,1e300},hi[2]={-1e300,-1e300};
                    for (auto& k:s.lussen[i]) for (int t=0;t<8;++t) {
                        nurbs::Kaart kaart(tijdelijk,k(.5));
                        P q=kaart.uv(k(t/8.));
                        lo[0]=std::min(lo[0],q.x); hi[0]=std::max(hi[0],q.x);
                        lo[1]=std::min(lo[1],q.y); hi[1]=std::max(hi[1],q.y);
                    }
                    double a=(hi[0]-lo[0])*(hi[1]-lo[1]);
                    if (a>best) { best=a; buiten=i; }
                }
            }
            std::vector<nurbs::Lus> gaten;
            for (std::size_t i=0;i<s.lussen.size();++i) if (i!=buiten) gaten.push_back(s.lussen[i]);
            g.trim(lap,s.lussen[buiten],gaten,om);
        }
        // Een citroen (torus met R < 0) heeft geen torusdrager in STEP: de exacte rationale lap.
        if (d.soort!=Drager::spline && !(d.soort==Drager::torus && d.R<0)) {
            auto a=std::make_shared<nurbs::Analytisch>();
            a->soort=d.soort==Drager::cilinder?1:d.soort==Drager::kegel?2:d.soort==Drager::bol?3:4;
            a->o=d.o; a->z=d.z; a->x=d.x;
            a->r=d.r;
            a->k=d.soort==Drager::torus?d.R:d.soort==Drager::kegel?wis::tan(d.hoek):0;
            a->zin=s.zin;
            g.velden.back().analytisch=a;
        }
    }
    if (omgeving_gezet("WKERN_ROND_SPOOR")) {
        std::vector<int> heen(g.ribben.size(),-1),terug(g.ribben.size(),-1);
        for (std::size_t j=0;j<g.velden.size();++j) for (auto& l:g.velden[j].lussen) for (int id:l) {
            int& z=(id>0?heen:terug)[std::abs(id)-1];
            if (z>=0) {
                auto& e=g.ribben[std::abs(id)-1];
                P m=e.kromme(.5);
                std::fprintf(stderr,"DUBBEL rib %d in vlak %d en %zu m(%.4f,%.4f,%.4f)\n",std::abs(id)-1,z,j,m.x,m.y,m.z);
            }
            z=int(j);
        }
        for (std::size_t j=0;j<g.velden.size();++j) for (auto& l:g.velden[j].lussen) for (std::size_t q=0;q<l.size();++q) {
            auto& e=g.ribben[std::abs(l[q])-1];
            auto& f=g.ribben[std::abs(l[(q+1)%l.size()])-1];
            const auto eind=l[q]>0?e.b:e.a,begin=l[(q+1)%l.size()]>0?f.a:f.b;
            if (eind!=begin) {
                P x=g.punten[eind],y=g.punten[begin];
                std::fprintf(stderr,"OPEN lus in vlak %zu na rib %d: (%.9g,%.9g,%.9g) naar (%.9g,%.9g,%.9g)\n",j,std::abs(l[q])-1,
                             x.x,x.y,x.z,y.x,y.y,y.z);
            }
        }
        for (std::size_t i=0;i<g.ribben.size();++i) if (heen[i]<0 || terug[i]<0) {
            auto& e=g.ribben[i];
            P a=g.punten[e.a],b=g.punten[e.b],m=e.kromme(.5);
            std::fprintf(stderr,"LOS rib %zu heen %d terug %d g%d (%.4f,%.4f,%.4f)-(%.4f,%.4f,%.4f) m(%.4f,%.4f,%.4f)\n",i,heen[i],terug[i],
                         e.kromme.g,a.x,a.y,a.z,b.x,b.y,b.z,m.x,m.y,m.z);
        }
    }
    return g;
}
}
