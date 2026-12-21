#include "rolbal.h"
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <functional>
#include <limits>
#include <map>
#include <memory>
#include <set>
#include "filter.h"
#include "wis.h"

// Afronden met een rollende bol (zie rolbal.h).
namespace wkern::rolbal {
namespace {
constexpr double pi=3.14159265358979323846;
constexpr double geen=std::numeric_limits<double>::quiet_NaN();
P een(P a) { double l=norm(a); eis(l>0,"afronden: nulrichting"); return a/l; }
std::string getal(double x) { char b[32]; std::snprintf(b,sizeof b,"%.6g",x); return b; }

struct Doos { P lo{1e300,1e300,1e300},hi{-1e300,-1e300,-1e300}; };
// Omhullende doos van een kromme, uitersten per as nagezocht tussen de monsters.
Doos doos(const Kromme& k) {
    const int n=128;
    std::vector<P> m(n+1);
    for (int i=0;i<=n;++i) m[i]=k(double(i)/n);
    Doos d;
    auto as=[](P p,int a) { return a==0?p.x:a==1?p.y:p.z; };
    for (int a=0;a<3;++a) for (int s:{-1,1}) {
        int b=0;
        for (int i=1;i<=n;++i) if (s*as(m[i],a)>s*as(m[b],a)) b=i;
        double lo=std::max(0.,(b-1.)/n),hi=std::min(1.,(b+1.)/n);
        for (int it=0;it<100;++it) {
            double x=lo+(hi-lo)/3,y=hi-(hi-lo)/3;
            if (s*as(k(x),a)>s*as(k(y),a)) hi=y; else lo=x;
        }
        double w=std::max(s*as(m[b],a),s*as(k((lo+hi)/2),a))*s;
        if (s<0) { if (a==0) d.lo.x=w; else if (a==1) d.lo.y=w; else d.lo.z=w; }
        else { if (a==0) d.hi.x=w; else if (a==1) d.hi.y=w; else d.hi.z=w; }
    }
    return d;
}

struct Normaal { P q,n; }; // voetpunt en uitwendige normaal
Normaal uitwendig(const Vlak& f,P c,P hint) {
    P n;
    P q=f.d.voet(c,n,hint);
    return {q,f.zin?n:n*-1.};
}
double afstand_tot(const Vlak& f,P x) { auto a=uitwendig(f,x,x); return dot(x-a.q,a.n); }

// Een vlakke drager loodrecht op een as: die as (0, 1, 2), met s de uitwendige normaal langs de as (1 of -1); anders -1.
int as_van(const Vlak& F,int& s) {
    if (F.d.soort!=Drager::vlak) return -1;
    const double z[3]={F.d.z.x,F.d.z.y,F.d.z.z};
    int as=-1;
    for (int i=0;i<3;++i) if (z[i]!=0) { if (as>=0) return -1; as=i; }
    if (as<0) return -1;
    s=(z[as]>0)==F.zin?1:-1;
    return as;
}
double coord(P p,int i) { return i==0?p.x:i==1?p.y:p.z; }
// Het middelpunt van een bol met straal r aan de kant sigma van vlakke dragers loodrecht op verschillende assen ligt
// langs elk van die assen op o_i + s sigma r: een exacte som van twee doubles, één keer afgerond (IEEE 754), dus de
// dichtste double. Elke afronding die zo'n vlak raakt, krijgt zo langs die as dezelfde coördinaat, en een vlak dat
// over r verschuift (o_i - s r) valt er precies op: samenvallen dat in de exacte meetkunde geldt, geldt dan ook in
// doubles (één afronding van dezelfde exacte waarde, Yap 1997: exacte constructie, hier zonder uitbreiding nodig).
// De Newton-iteratie hieronder komt op enkele ulp na op die waarde, maar per afronding anders.
double verschoven(const Vlak& F,int as,int s,double sigma,double r) { return coord(F.d.o,as)+(s*sigma)*r; }

// Middelpunt van de bol die beide vlakken raakt in het dwarsvlak (e,T).
bool rol(const Vlak& A,const Vlak& B,double r,double sigma,P e,P T,P& c,double schaal) {
    {
        int sa=0,sb=0;
        const int ia=as_van(A,sa),ib=as_van(B,sb);
        if (ia>=0 && ib>=0 && ia!=ib) {
            // Twee vlakken loodrecht op verschillende assen: twee coördinaten exact (zie verschoven), de derde uit het
            // dwarsvlak T.(c - e) = 0, exact als breuk en één keer afgerond. Dezelfde voorwaarde op de determinant als
            // de iteratie.
            const P nA=uitwendig(A,c,e).n,nB=uitwendig(B,c,e).n;
            if (!(std::abs(dot(nA,kruis(nB,T)))>=1e-14)) return false;
            const int k=3-ia-ib;
            double x[3];
            x[ia]=verschoven(A,ia,sa,sigma,r);
            x[ib]=verschoven(B,ib,sb,sigma,r);
            const double t[3]={T.x,T.y,T.z},ev[3]={e.x,e.y,e.z};
            if (t[ia]==0 && t[ib]==0) x[k]=ev[k];
            else {
                using algebra::filter::binair;
                const algebra::Breuk w=binair(t[0])*binair(ev[0])+binair(t[1])*binair(ev[1])+binair(t[2])*binair(ev[2])-
                                       binair(t[ia])*binair(x[ia])-binair(t[ib])*binair(x[ib]);
                x[k]=(w/binair(t[k])).waarde();
            }
            c={x[0],x[1],x[2]};
            return true;
        }
    }
    for (int it=0;it<60;++it) {
        auto a=uitwendig(A,c,e),b=uitwendig(B,c,e);
        double f[3]={dot(c-a.q,a.n)-sigma*r,dot(c-b.q,b.n)-sigma*r,dot(T,c-e)};
        P rij[3]={a.n,b.n,T};
        double det=dot(rij[0],kruis(rij[1],rij[2]));
        if (!(std::abs(det)>=1e-14)) return false;
        P k0=kruis(rij[1],rij[2]),k1=kruis(rij[2],rij[0]),k2=kruis(rij[0],rij[1]);
        P d=(k0*-f[0]+k1*-f[1]+k2*-f[2])/det;
        c=c+d;
        if (norm(d)<1e-15*schaal) break;
    }
    auto a=uitwendig(A,c,e),b=uitwendig(B,c,e);
    return std::abs(dot(c-a.q,a.n)-sigma*r)<1e-10*schaal && std::abs(dot(c-b.q,b.n)-sigma*r)<1e-10*schaal &&
           std::abs(dot(T,c-e))<1e-10*schaal;
}
// Middelpunt van de bol die drie vlakken raakt.
bool hoekbol(const std::array<const Vlak*,3>& f,double r,double sigma,P v,P& c,double schaal) {
    {
        // Drie vlakken loodrecht op de drie assen: elke coördinaat exact (zie verschoven).
        int s[3]={0,0,0},as[3];
        for (int i=0;i<3;++i) as[i]=as_van(*f[i],s[i]);
        if (as[0]>=0 && as[1]>=0 && as[2]>=0 && as[0]!=as[1] && as[1]!=as[2] && as[0]!=as[2]) {
            double x[3];
            for (int i=0;i<3;++i) x[as[i]]=verschoven(*f[i],as[i],s[i],sigma,r);
            c={x[0],x[1],x[2]};
            return true;
        }
    }
    for (int it=0;it<60;++it) {
        Normaal a[3];
        double g[3];
        for (int i=0;i<3;++i) { a[i]=uitwendig(*f[i],c,v); g[i]=dot(c-a[i].q,a[i].n)-sigma*r; }
        double det=dot(a[0].n,kruis(a[1].n,a[2].n));
        if (std::abs(det)<1e-12) return false;
        P k0=kruis(a[1].n,a[2].n),k1=kruis(a[2].n,a[0].n),k2=kruis(a[0].n,a[1].n);
        P d=(k0*-g[0]+k1*-g[1]+k2*-g[2])/det;
        c=c+d;
        if (norm(d)<1e-15*schaal) break;
    }
    for (int i=0;i<3;++i) {
        auto a=uitwendig(*f[i],c,v);
        if (std::abs(dot(c-a.q,a.n)-sigma*r)>1e-10*schaal) return false;
    }
    return true;
}
P startbol(const std::array<const Vlak*,3>& f,double r,double s,P v) {
    P n[3];
    for (int j=0;j<3;++j) n[j]=uitwendig(*f[j],v,v).n;
    double det=dot(n[0],kruis(n[1],n[2]));
    eis(std::abs(det)>1e-9,"afronden: hoek met evenwijdige vlakken");
    return v+(kruis(n[1],n[2])+kruis(n[2],n[0])+kruis(n[0],n[1]))*(s*r/det);
}

// Krommesoort uit monsters: punt, lijn of cirkelboog (exact), anders niet.
struct Vorm { int soort=-1; P c,n; double R=0; }; // 0 punt, 1 lijn, 2 cirkel
Vorm herken(const std::vector<P>& m,double tol) {
    Vorm v;
    bool punt=true;
    for (P p:m) punt=punt && norm(p-m.front())<=tol;
    if (punt) { v.soort=0; v.c=m.front(); return v; }
    P a=m.front(),b=m.back();
    if (norm(b-a)>tol) {
        P u=een(b-a);
        bool lijn=true;
        for (P p:m) lijn=lijn && norm(kruis(p-a,u))<=tol;
        if (lijn) { v.soort=1; return v; }
    }
    P p=m.front(),q=m[m.size()/3],s=m[2*m.size()/3];
    P n=kruis(q-p,s-p);
    if (norm(n)<1e-300) return v;
    n=een(n);
    P u=q-p,w=s-p;
    double uu=dot(u,u),ww=dot(w,w),uw=dot(u,w),det=uu*ww-uw*uw;
    if (std::abs(det)<1e-300) return v;
    double al=(ww*uu-uw*ww)/(2*det),be=(uu*ww-uw*uu)/(2*det);
    P c=p+u*al+w*be;
    double R=norm(p-c);
    for (P x:m) if (std::abs(norm(x-c)-R)>tol || std::abs(dot(x-c,n))>tol) return v;
    v.soort=2; v.c=c; v.n=n; v.R=R;
    return v;
}
// Lijn of cirkelboog van a naar b, de draairichting door een tussenpunt.
Kromme maak(const Vorm& v,P a,P b,P mid) {
    if (v.soort==1) return nurbs::lijn(a,b);
    P n=v.n;
    P ex=een(a-v.c),ey=kruis(n,ex);
    double hm=wis::atan2(dot(mid-v.c,ey),dot(mid-v.c,ex));
    double hb=wis::atan2(dot(b-v.c,ey),dot(b-v.c,ex));
    if (hm<0) hm+=2*pi;
    if (hb<=1e-14) hb+=2*pi;
    if (hm>hb) n=n*-1.;
    return boog(v.c,n,a,b);
}

// Rationale Bézier ook buiten [0,1]: de Casteljau in homogene coördinaten, met de exacte
// afgeleide naar s (het verschil van de twee punten op het voorlaatste niveau).
P casteljau(const Kromme& b,double s,P* afgeleide=nullptr) {
    std::vector<std::array<double,4>> h(b.p.size());
    for (std::size_t i=0;i<b.p.size();++i) {
        double w=b.w.empty()?1:b.w[i];
        h[i]={b.p[i].x*w,b.p[i].y*w,b.p[i].z*w,w};
    }
    const std::size_t n=h.size()-1;
    std::array<double,4> d{0,0,0,0};
    for (std::size_t r=1;r<=n;++r) {
        if (r==n) for (int c=0;c<4;++c) d[c]=double(n)*(h[1][c]-h[0][c]);
        for (std::size_t i=0;i+r<h.size();++i)
            for (int c=0;c<4;++c) h[i][c]=h[i][c]*(1-s)+h[i+1][c]*s;
    }
    P p{h[0][0]/h[0][3],h[0][1]/h[0][3],h[0][2]/h[0][3]};
    if (afgeleide) *afgeleide=(P{d[0],d[1],d[2]}-p*d[3])/h[0][3];
    return p;
}
// Koorde van een kromme rond t, binnen [0, 1]: richting en snelheid zonder de afgeleide in
// het eindpunt (die is nul bij een dubbele eindpool, zoals in benaderde snijlijnen).
P koorde(const Kromme& k,double t,double h=1e-3) {
    double a=std::max(0.,t-h),b=std::min(1.,t+h);
    return (k(b)-k(a))/(b-a);
}
// Eenheidsraaklijn van een ribbe tussen twee vlakken: het kruisproduct van hun normalen
// (exact op de snijlijn), gericht zoals de kromme; tussen rakende vlakken de koorde.
P raaklijn(const Kromme& k,double t,const std::function<P(P)>& kruis_n) {
    P c=koorde(k,t);
    if (kruis_n) {
        P n=kruis_n(k(t));
        if (norm(n)>1e-7) return dot(n,c)<0?een(n)*-1.:een(n);
    }
    return een(c);
}

// Geleidende ribbe. Een lijn of kegelsnede wordt buiten haar einden verlengd met haar eerste en
// laatste Bézierstuk (een cirkel blijft op de cirkel). Een andere kromme wordt vervangen door een
// gladde kromme op haar booglengte die buiten de einden doorloopt langs de snijlijn van de twee
// (verlengde) dragers, over de gegeven lengte: één pasvorm van graad 7, zodat de familie van
// dwarsvlakken (en dus het rolbalvlak) ook door de eindpunten glad blijft. Dat de gids niet exact is
// doet er niet toe: de bollen worden in elk dwarsvlak exact tegen de dragers berekend.
struct Gids {
    Kromme k,kop,staart,glad;
    double a=1,b=0,gem=1,e0=0,e1=0;
    bool bez[2]={true,true};
    P v[2],T[2];
    std::function<P(P)> kruis_n;
    std::function<P(P,P)> snede; // punt op beide dragers in het vlak door x loodrecht op T
    std::function<bool(P,P,P&)> snede_vanaf; // idem, Newton vanaf het gegeven punt
    // Koordegids: het punt van de snijlijn van beide dragers in het vlak loodrecht op de koorde
    // van de ribbe, op afstand tau x koorde van het begin. Exact, analytisch in tau en door beide
    // eindpunten; geldig zolang de snijlijn de vlakken overal doorsnijdt.
    bool koorde_gids=false;
    P k0,kd; double kl=0;
    std::vector<std::pair<double,double>> ktab; // (tau van k(t), t) oplopend
    // Asgids: hetzelfde in de vlakken door de as van een omwentelingsdrager (cilinder, kegel of
    // torus) van een van beide vlakken, onder de hoek f0 + tau df om die as; voor een ribbe die om
    // de as loopt en de koorde niet volgt (de ribbe om het halfronde eind van een wand).
    bool as_gids=false;
    P ao,ax,ay,az; double f0=0,df=0;
    // Het dwarsvlak van de gids bij tau: een punt en de normaal in de looprichting.
    P vlak_o(double tau) const { return as_gids?ao:k0+kd*(tau*kl); }
    P vlak_n(double tau) const {
        if (!as_gids) return kd;
        const double f=f0+tau*df;
        return (ay*wis::cos(f)-ax*wis::sin(f))*(df>0?1.:-1.);
    }
    // p om de as gedraaid over hoek h.
    P draai_om(P p,double h) const {
        const P q=p-ao,w=q-az*dot(q,az);
        return ao+az*dot(q,az)+w*wis::cos(h)+kruis(az,w)*wis::sin(h);
    }
    Gids(const Kromme& r,std::function<P(P)> kn,std::function<P(P,P)> sn={},double verleng=0,
         std::function<bool(P,P,P&)> sv={},const std::vector<std::pair<P,P>>& assen={})
        :k(r),kruis_n(std::move(kn)),snede(std::move(sn)),snede_vanaf(std::move(sv)) {
        for (double x:k.k) if (x>1e-12 && x<1-1e-12) { a=std::min(a,x); b=std::max(b,x); }
        if (a>b) { a=1; b=0; }
        kop=deelkromme(k,0,a);
        staart=deelkromme(k,b,1);
        double l=0;
        for (int i=0;i<64;++i) l+=norm(k((i+1)/64.)-k(i/64.));
        gem=std::max(l,1e-300);
        for (int z=0;z<2;++z) {
            double d=norm(k.raak(z).second),c=norm(koorde(k,z,1e-4));
            bez[z]=k.g<=2 && d>.5*c && d<2*c && c>.1*gem; // lijn of kegelsnede: exact verlengbaar
            T[z]=raaklijn(k,z,kruis_n);
            v[z]=T[z]*gem;
        }
        if (!bez[0] || !bez[1]) {
            maak_koorde(verleng);
            for (auto& [o,z]:assen) if (!koorde_gids) maak_as(o,z,verleng);
            if (!koorde_gids) maak_glad(verleng);
        }
    }
    // Startpunt voor de koordegids bij tau: het ribbepunt met dezelfde koordeafstand, buiten de
    // ribbe langs de eindraaklijn (de asgids: het eindpunt om de as gedraaid).
    P koorde_start(double tau) const {
        if (as_gids && tau<=ktab.front().first) return draai_om(k(0),(tau-ktab.front().first)*df);
        if (as_gids && tau>=ktab.back().first) return draai_om(k(1),(tau-ktab.back().first)*df);
        if (tau<=ktab.front().first) return k(0)+T[0]*((tau-ktab.front().first)*kl/std::max(1e-300,dot(T[0],kd)));
        if (tau>=ktab.back().first) return k(1)+T[1]*((tau-ktab.back().first)*kl/std::max(1e-300,dot(T[1],kd)));
        auto it=std::lower_bound(ktab.begin(),ktab.end(),std::make_pair(tau,-1e300));
        auto p=std::prev(it);
        double t=p->second+(it->second-p->second)*(tau-p->first)/(it->first-p->first);
        return k(t);
    }
    bool koorde_punt(double tau,P& uit) const {
        P x=koorde_start(tau);
        return snede_vanaf(vlak_o(tau),vlak_n(tau),x) && (uit=x,true);
    }
    void maak_koorde(double verleng) {
        if (!snede_vanaf || !kruis_n) return;
        k0=k(0);
        P d=k(1)-k(0);
        kl=norm(d);
        if (!(kl>1e-9*gem)) return; // gesloten of bijna gesloten ribbe
        kd=d/kl;
        const int N=512;
        double vorige=-1e300;
        for (int i=0;i<=N;++i) {
            double t=double(i)/N;
            double tau=dot(k(t)-k0,kd)/kl;
            if (!(tau>vorige)) return; // niet monotoon langs de koorde
            vorige=tau;
            ktab.push_back({tau,t});
            if (dot(raaklijn(k,t,kruis_n),kd)<.2) return;
        }
        e0=bez[0]?0:std::min(1.,verleng/kl);
        e1=bez[1]?0:std::min(1.,verleng/kl);
        toets_verlenging();
        koorde_gids=true;
    }
    // Toets de verlenging: de snijlijn moet bestaan en de dwarsvlakken blijven doorsnijden.
    void toets_verlenging() {
        for (int i=0;i<=16;++i) {
            for (double tau:{-e0*i/16.,1+e1*i/16.}) {
                P q;
                if (!koorde_punt(tau,q)) { if (tau<0) e0=e0*(i-1)/16.; else e1=e1*(i-1)/16.; continue; }
                P n=kruis_n(q);
                if (norm(n)<1e-7 || std::abs(dot(een(n),vlak_n(tau)))<.2) { if (tau<0) e0=e0*(i-1)/16.; else e1=e1*(i-1)/16.; }
            }
        }
    }
    // Asgids om de as (o, z): de hoek om de as moet langs de ribbe strikt monotoon lopen (minder
    // dan een volle omloop) en de ribbe moet de vlakken door de as overal doorsnijden.
    void maak_as(P o,P z,double verleng) {
        if (!snede_vanaf || !kruis_n || !(norm(z)>0)) return;
        z=een(z);
        P q0=k(0)-o;
        q0=q0-z*dot(q0,z);
        if (!(norm(q0)>1e-6*gem)) return;
        const P ex=een(q0),ey=kruis(z,ex);
        const int N=512;
        std::vector<std::pair<double,double>> tab;
        double vorige=0,straal=0;
        for (int i=0;i<=N;++i) {
            const double t=double(i)/N;
            const P q=k(t)-o,w=q-z*dot(q,z);
            const double rho=norm(w);
            if (!(rho>1e-6*gem)) return; // de ribbe raakt de as
            double h=wis::atan2(dot(q,ey),dot(q,ex));
            while (h-vorige>pi) h-=2*pi;
            while (h-vorige<-pi) h+=2*pi;
            if (i>0 && !((h-vorige)*(tab.size()>1?tab.back().first-tab.front().first:h-vorige)>0)) return;
            vorige=h;
            tab.push_back({h,t});
            straal+=rho/(N+1);
            if (std::abs(dot(raaklijn(k,t,kruis_n),kruis(z,w/rho)))<.2) return;
        }
        const double totaal=tab.back().first;
        if (!(std::abs(totaal)>1e-6) || std::abs(totaal)>2*pi*(1-1e-6)) return;
        as_gids=true; ao=o; az=z; ax=ex; ay=ey; f0=0; df=totaal;
        ktab.clear();
        for (auto& [h,t]:tab) ktab.push_back({h/totaal,t});
        // Verlenging over de gevraagde booglengte, samen minder dan een volle omloop.
        const double L=std::abs(totaal)*straal,rest=std::max(0.,(2*pi*.95-std::abs(totaal))/(2*std::abs(totaal)));
        e0=bez[0]?0:std::min({1.,verleng/L,rest});
        e1=bez[1]?0:std::min({1.,verleng/L,rest});
        toets_verlenging();
        koorde_gids=true;
    }
    // Parameter van de gladde gids bij t (t = 0 en 1 in de eindpunten van de ribbe).
    double glad_u(double t) const { return (t+e0)/(1+e0+e1); }
    bool in_glad(double t) const { return !glad.p.empty() && t>=-e0 && t<=1+e1; }
    // Het laatste punt en de laatste raaklijn: een afronding vraagt ze voor dezelfde t telkens opnieuw
    // (mid, rij, raak), en bij de koordegids kost elk punt een snede van beide dragers. Na de bouw
    // verandert de gids niet meer; de sleutel is het bitpatroon van t.
    mutable bool punt_bekend=false,raak_bekend=false;
    mutable double punt_t=0,raak_t=0;
    mutable P punt_w,raak_w;
    static bool zelfde_t(double a,double b) { return std::memcmp(&a,&b,sizeof a)==0; }
    P punt(double t) const {
        if (punt_bekend && zelfde_t(punt_t,t)) return punt_w;
        const P q=punt_reken(t);
        punt_bekend=true; punt_t=t; punt_w=q;
        return q;
    }
    P raak(double t) const {
        if (raak_bekend && zelfde_t(raak_t,t)) return raak_w;
        const P q=raak_reken(t);
        raak_bekend=true; raak_t=t; raak_w=q;
        return q;
    }
    P punt_reken(double t) const {
        if (koorde_gids && t>=-e0 && t<=1+e1) {
            if (t==0) return k(0);
            if (t==1) return k(1);
            P q;
            if (koorde_punt(t,q)) return q;
            throw NietOndersteund("afronden: snijlijn van de dragers niet te volgen langs de koorde");
        }
        if (in_glad(t)) return glad(std::clamp(glad_u(t),0.,1.));
        if (t>=0 && t<=1) return k(t);
        int z=t<0?0:1;
        if (bez[z]) return t<0?casteljau(kop,t/a):casteljau(staart,(t-b)/(1-b));
        P x=k(z)+v[z]*(t-z);
        return snede?snede(x,T[z]):x;
    }
    P raak_reken(double t) const {
        int z=t<0?0:1;
        if (koorde_gids && t>=-e0 && t<=1+e1) {
            P n=kruis_n(punt(t));
            const P r=vlak_n(t);
            if (norm(n)>1e-7) return dot(n,r)<0?een(n)*-1.:een(n);
            return r;
        }
        if (in_glad(t)) {
            double u=std::clamp(glad_u(t),0.,1.);
            P c=koorde(glad,u);
            if (kruis_n) {
                P n=kruis_n(glad(u));
                if (norm(n)>1e-7) return dot(n,c)<0?een(n)*-1.:een(n);
            }
            return een(c);
        }
        if (t>=0 && t<=1) return raaklijn(k,t,kruis_n);
        if (!bez[z]) {
            if (!kruis_n || !snede) return T[z];
            P n=kruis_n(punt(t));
            return norm(n)>1e-7?(dot(n,T[z])<0?een(n)*-1.:een(n)):T[z];
        }
        P d;
        if (t<0) casteljau(kop,t/a,&d); else casteljau(staart,(t-b)/(1-b),&d);
        return een(d);
    }
    double snelheid(double) const { return gem; }
    void maak_glad(double verleng) {
        const int N=1024;
        static const double gx[4]={-.8611363115940526,-.3399810435848563,.3399810435848563,.8611363115940526};
        static const double gw[4]={.3478548451374538,.6521451548625461,.6521451548625461,.3478548451374538};
        auto stuk=[&](double t0,double t1) {
            double s=0;
            for (int j=0;j<4;++j) s+=gw[j]*norm(k.raak((t0+t1)/2+(t1-t0)/2*gx[j]).second);
            return s*(t1-t0)/2;
        };
        std::vector<double> s(N+1,0.);
        for (int i=0;i<N;++i) s[i+1]=s[i]+stuk(double(i)/N,double(i+1)/N);
        const double L=s[N];
        eis(L>0,"afronden: ribbe zonder lengte");
        gem=L;
        auto t_van=[&](double tau) {
            double doel=tau*L;
            int i=int(std::upper_bound(s.begin(),s.end(),doel)-s.begin())-1;
            i=std::clamp(i,0,N-1);
            double lo=double(i)/N,hi=double(i+1)/N;
            for (int it=0;it<60 && hi-lo>1e-17;++it) {
                double m=(lo+hi)/2;
                if (s[i]+stuk(double(i)/N,m)<doel) lo=m; else hi=m;
            }
            return (lo+hi)/2;
        };
        e0=bez[0]?0:std::min(1.,verleng/L);
        e1=bez[1]?0:std::min(1.,verleng/L);
        for (int z=0;z<2;++z) v[z]=T[z]*L;
        double grootte=1;
        for (P q:k.p) grootte=std::max({grootte,std::abs(q.x),std::abs(q.y),std::abs(q.z)});
        auto F=[&](double u) {
            double tau=-e0+(1+e0+e1)*u;
            P q;
            if (tau<=0) { q=k(0)+v[0]*tau; if (tau<0 && snede) q=snede(q,T[0]); }
            else if (tau>=1) { q=k(1)+v[1]*(tau-1); if (tau>1 && snede) q=snede(q,T[1]); }
            else q=k(t_van(tau));
            return std::vector<double>{q.x,q.y,q.z};
        };
        auto pv=pas_graad(F,[](const std::vector<double>& x,const std::vector<double>& y) {
                              return norm(P{x[0]-y[0],x[1]-y[1],x[2]-y[2]});
                          },1e-11*grootte,7,2,512);
        glad=Kromme{};
        glad.g=pv.g; glad.k=pv.knopen;
        for (auto& w:pv.polen) glad.p.push_back({w[0],w[1],w[2]});
        glad.w.assign(glad.p.size(),1.);
    }
};

// Punt op de boog van a naar b om c, s = 0 in a en 1 in b.
P boogpunt(P c,P a,P b,double s) {
    P u=a-c,v=b-c;
    double r=norm(u);
    double th=wis::atan2(norm(kruis(u,v)),dot(u,v));
    if (th<1e-14) return a;
    P e=een(v-u*(dot(u,v)/dot(u,u)));
    return c+u*wis::cos(s*th)+e*(r*wis::sin(s*th));
}
double boogparam(P c,P a,P b,P x) {
    P u=a-c,v=b-c,w=x-c;
    P n=kruis(u,v);
    double th=wis::atan2(norm(n),dot(u,v));
    n=een(n);
    return wis::atan2(dot(kruis(u,w),n),dot(u,w))/th;
}

// Secansmethode; true als |h| binnen tol valt.
template<class F> bool wortel(F h,double t,double dt,double& uit,double tol) {
    double a=t,fa=h(a),b=t+dt,fb=h(b);
    for (int it=0;it<80;++it) {
        if (!std::isfinite(fa) || !std::isfinite(fb)) return false;
        if (std::abs(fb)<=tol) { uit=b; return true; }
        if (fb==fa) return false;
        double c=b-fb*(b-a)/(fb-fa);
        a=b; fa=fb; b=c; fb=h(b);
    }
    if (!std::isfinite(fb)) return false;
    uit=b;
    return std::abs(fb)<=tol;
}

// Vloeiende stap van 0 naar 1 met de eerste zeven afgeleiden nul aan beide einden (C7, dus ook C2):
// s^8 sum_k C(7+k,k) C(15,7-k) (-s)^k. Zo blijft het rolbalvlak over de zonegrens glad genoeg voor
// één B-splinelap van graad 7 zonder knik (een C0-naad in de lap breekt de trimkwadratuur).
double stap(double s) {
    s=std::clamp(s,0.,1.);
    static const double c[8]={6435,-40040,108108,-163800,150150,-83160,25740,-3432};
    double p=0;
    for (int k=7;k>=0;--k) p=p*s+c[k];
    double s8=s*s*s*s; s8*=s8;
    return s8*p;
}

struct Afronding {
    int rand=0,L=-1,R=-1;
    double sigma=1,r=0,schaal=1;
    // Setback: aan einde z gaat de straal over [zone[z][0], zone[z][1]] (in t) vloeiend van r naar
    // hoek[z], de straal van de bolhoek; zone[z][1] ligt in het dwarsvlak van het hoekmiddelpunt.
    double hoek[2]={0,0},zone[2][2]={{0,0},{0,0}};
    // Verloop: de straal lineair langs een rechte ribbe, w0 in wa en w1 in wb (doorsneden loodrecht op de
    // ribbe blijven cirkelbogen met die straal).
    bool wet=false;
    double w0=0,w1=0;
    P wa,wb;
    bool variabel() const { return wet || hoek[0]>0 || hoek[1]>0; }
    double straal(double t) const {
        double x=r;
        if (wet) x=w0+(w1-w0)*dot(g->punt(t)-wa,wb-wa)/dot(wb-wa,wb-wa);
        if (hoek[0]>0) x+=(hoek[0]-r)*stap((zone[0][0]-t)/(zone[0][0]-zone[0][1]));
        if (hoek[1]>0) x+=(hoek[1]-r)*stap((t-zone[1][0])/(zone[1][1]-zone[1][0]));
        return x;
    }
    const Vlak* A=nullptr;
    const Vlak* B=nullptr;
    // Verdwijnend vlak: de vlakken van de ribbe zelf, als de bol op het volgende vlak rolt (anders leeg).
    const Vlak* A0=nullptr;
    const Vlak* B0=nullptr;
    std::shared_ptr<Gids> g;
    std::vector<std::pair<double,P>> warm; // oplopend in t
    double T[2]={0,1};                    // ruggengraat in hoekpunt a (0) en b (1)
    double tz[2][2]={{0,0},{1,1}};        // [einde][zijde: 0 L, 1 R] einde van de contactkromme
    P pz[2][2];
    double Ta=0,Tb=1;                     // bereik van het rolbalvlak
    Drager vlak;
    bool zin=true;
    Kromme k[2];
    bool nul[2]={false,false};

    P start(double t) const {
        P p=g->punt(t);
        if (A0 || B0) {
            // Vanaf de bol tegen de vlakken van de ribbe zelf (zijn contact valt buiten het opgegeten vlak).
            const Vlak& a0=A0?*A0:*A;
            const Vlak& b0=B0?*B0:*B;
            P nA=uitwendig(a0,p,p).n,nB=uitwendig(b0,p,p).n;
            const P c0=p+(nA+nB)*(sigma*straal(t)/(1+dot(nA,nB)));
            P c=c0;
            return rol(a0,b0,straal(t),sigma,p,g->raak(t),c,schaal)?c:c0;
        }
        P nA=uitwendig(*A,p,p).n,nB=uitwendig(*B,p,p).n;
        return p+(nA+nB)*(sigma*straal(t)/(1+dot(nA,nB)));
    }
    bool mid(double t,P& c) const {
        P e=g->punt(t),T=g->raak(t);
        if (!warm.empty()) {
            auto it=std::lower_bound(warm.begin(),warm.end(),t,[](const std::pair<double,P>& x,double y) { return x.first<y; });
            if (it==warm.end()) --it;
            else if (it!=warm.begin() && t-std::prev(it)->first<it->first-t) --it;
            c=it->second;
            if (rol(*A,*B,straal(t),sigma,e,T,c,schaal)) return true;
        }
        c=start(t);
        return rol(*A,*B,straal(t),sigma,e,T,c,schaal);
    }
    P mid(double t) const {
        P c;
        if (!mid(t,c)) {
            if (omgeving_gezet("WKERN_ROND_SPOOR")) {
                P e=g->punt(t),x=start(t);
                auto fa=uitwendig(*A,x,e),fb=uitwendig(*B,x,e);
                std::fprintf(stderr,"geen bol: rand %d t %.9g gids (%g,%g,%g) start (%g,%g,%g) voet L (%g,%g,%g) R (%g,%g,%g)\n",rand,t,e.x,e.y,e.z,x.x,x.y,x.z,
                             fa.q.x,fa.q.y,fa.q.z,fb.q.x,fb.q.y,fb.q.z);
            }
            throw NietOndersteund("afronden: geen bol die beide vlakken raakt");
        }
        return c;
    }
    void rij(double t,P& c,P& qL,P& qR) const {
        c=mid(t);
        P e=g->punt(t);
        qL=uitwendig(*A,c,e).q;
        qR=uitwendig(*B,c,e).q;
    }
    // Doorsnede in het dwarsvlak bij t, s = 0 in het contactpunt op A en 1 op B: de boog van de bol, of bij een
    // afschuining (koorde) het lijnstuk tussen beide contactpunten. Beide liggen in het vlak loodrecht op de
    // ruggengraat door het middelpunt (de karakteristieke cirkel van een buisvlak ligt in dat normaalvlak).
    bool koorde=false;
    P punt(double t,double s) const {
        P c,qL,qR;
        rij(t,c,qL,qR);
        if (koorde) return qL+(qR-qL)*s;
        return boogpunt(c,qL,qR,s);
    }
    // Raaklijn aan de ruggengraat: loodrecht op beide normalen in de raakpunten.
    P raak(double t,P c) const {
        P e=g->punt(t);
        P x=kruis(uitwendig(*A,c,e).n,uitwendig(*B,c,e).n);
        x=een(x);
        return dot(x,g->raak(t))<0?x*-1.:x;
    }
    double breedte(double t) const { return 3*r/std::max(1e-300,g->snelheid(t)); }
};

// Dwarsvlak van de afronding door x: t met (x - c(t)).c'(t) = 0, vanaf t0.
// d = afstand tot de bolbuis, s = plaats op de boog.
bool projecteer(const Afronding& a,P x,double t0,double& t,double& s,double& d) {
    bool ok=true;
    auto h=[&](double tt) {
        P c;
        if (!a.mid(tt,c)) { ok=false; return geen; }
        return dot(x-c,a.raak(tt,c));
    };
    double uit;
    if (!wortel(h,t0,1e-7*(1+std::abs(t0)),uit,1e-12*a.schaal) || !ok) return false;
    t=uit;
    P c,qL,qR;
    a.rij(t,c,qL,qR);
    if (a.koorde) {
        // Afstand tot de koorde in het dwarsvlak, positief weg van het middelpunt (zoals buiten de bolbuis).
        const P u=qR-qL;
        const double uu=dot(u,u);
        if (!(uu>0)) return false;
        const P w=qL-c,n=w-u*(dot(w,u)/uu);
        if (!(norm(n)>0)) return false;
        s=dot(x-qL,u)/uu;
        d=dot(x-qL,een(n));
        return true;
    }
    d=norm(x-c)-a.r;
    s=boogparam(c,qL,qR,x);
    return true;
}

// Een snijlijn als functie van p in [0, pmax]: per p een wortel t van h(p, t).
struct Spoor {
    std::function<double(double,double)> h;
    std::function<bool(double)> geldig; // na de laatste h-evaluatie
    std::map<double,double> t;
    double tol=1e-12,dt=1e-7;
    double gok(double p) const { return schat(t,p); }
    static double schat(const std::map<double,double>& t,double p) {
        auto it=t.lower_bound(p);
        if (it==t.end()) {
            auto b=std::prev(it);
            if (b==t.begin()) return b->second;
            auto a=std::prev(b);
            return b->second+(b->second-a->second)*(p-b->first)/(b->first-a->first);
        }
        if (it->first==p || it==t.begin()) return it->second;
        auto a=std::prev(it);
        return a->second+(it->second-a->second)*(p-a->first)/(it->first-a->first);
    }
    bool los(double p,double& uit) {
        double g0=gok(p);
        if (wortel([&](double x) { return h(p,x); },g0,dt,uit,tol) && geldig(p)) { t[p]=uit; return true; }
        return false;
    }
    double bij(double p) {
        double u;
        if (!los(p,u)) {
            if (omgeving_gezet("WKERN_ROND_SPOOR")) {
                double g0=gok(p);
                std::fprintf(stderr,"spoor: p %.17g gok %.17g h(gok) %g geldig %d tol %g\n",p,g0,h(p,g0),int(geldig(p)),tol);
                double a=g0,fa=h(p,a),b=g0+dt,fb=h(p,b);
                for (int it=0;it<12;++it) {
                    std::fprintf(stderr,"   it %d t %.17g h %.6g geldig %d\n",it,b,fb,int(geldig(p)));
                    if (fb==fa) break;
                    double c=b-fb*(b-a)/(fb-fa); a=b; fa=fb; b=c; fb=h(p,b);
                }
            }
            throw NietOndersteund("afronden: snijlijn niet te volgen");
        }
        return u;
    }
};
// Zoek een wortel van h(p, .) in [lo, hi] met geldig, het dichtst bij voorkeur.
bool zoek(Spoor& sp,double p,double lo,double hi,double voorkeur,double& uit) {
    const int M=600;
    double best=geen,afst=1e300;
    double tp=lo,fp=sp.h(p,tp);
    bool gp=std::isfinite(fp) && sp.geldig(p);
    for (int k=1;k<=M;++k) {
        double tq=lo+(hi-lo)*k/M,fq=sp.h(p,tq);
        bool gq=std::isfinite(fq) && sp.geldig(p);
        if (gp && gq && (fp<0)!=(fq<0)) {
            double a=tp,b=tq,fa=fp;
            for (int it=0;it<200 && b-a>1e-15*(1+std::abs(a));++it) {
                double m=(a+b)/2,fm=sp.h(p,m);
                if ((fm<0)==(fa<0)) { a=m; fa=fm; } else b=m;
            }
            double x=(a+b)/2;
            sp.h(p,x);
            if (sp.geldig(p) && std::abs(x-voorkeur)<afst) { afst=std::abs(x-voorkeur); best=x; }
        }
        tp=tq; fp=fq; gp=gq;
    }
    if (!std::isfinite(best)) return false;
    double u;
    uit=best;
    if (wortel([&](double x) { return sp.h(p,x); },best,sp.dt,u,sp.tol) && sp.geldig(p)) uit=u;
    if (!(std::abs(sp.h(p,uit))<=sp.tol*1e3 && sp.geldig(p))) return false;
    sp.t[p]=uit;
    return true;
}

// Kromme door een geparametriseerde reeks punten, verfijnd tot de gemeten fout binnen tol valt.
Kromme pas_kromme(const std::function<P(double)>& f,double tol,P begin,P eind,double& fout) {
    auto pv=pas_graad([&](double u) { P p=f(u); return std::vector<double>{p.x,p.y,p.z}; },
                        [](const std::vector<double>& a,const std::vector<double>& b) {
                            return norm(P{a[0]-b[0],a[1]-b[1],a[2]-b[2]});
                        },tol,7,2,512);
    if (!(pv.fout<=tol)) {
        if (omgeving_gezet("WKERN_ROND_SPOOR")) {
            std::fprintf(stderr,"snijlijn (%g,%g,%g)-(%g,%g,%g) fout %g:\n",begin.x,begin.y,begin.z,eind.x,eind.y,eind.z,pv.fout);
            for (int i=0;i<=16;++i) { P q=f(i/16.); std::fprintf(stderr,"   u %g (%.12g,%.12g,%.12g)\n",i/16.,q.x,q.y,q.z); }
        }
        throw NietOndersteund("afronden: snijlijn niet binnen de grens benaderd ("+getal(pv.fout)+" mm)");
    }
    fout=pv.fout;
    Kromme k;
    k.g=pv.g; k.k=pv.knopen;
    for (auto& v:pv.polen) k.p.push_back({v[0],v[1],v[2]});
    k.w.assign(k.p.size(),1.);
    k.p.front()=begin; k.p.back()=eind;
    return k;
}

// Determinant van een n x n matrix (n <= 6) met gedeeltelijke spilkeuze.
double det_n(double (*m)[6],int n) {
    double a[6][6];
    for (int i=0;i<n;++i) for (int j=0;j<n;++j) a[i][j]=m[i][j];
    double d=1;
    for (int k=0;k<n;++k) {
        int sp=k;
        for (int i=k+1;i<n;++i) if (std::abs(a[i][k])>std::abs(a[sp][k])) sp=i;
        if (!(std::abs(a[sp][k])>0)) return 0;
        if (sp!=k) { for (int j=0;j<n;++j) std::swap(a[k][j],a[sp][j]); d=-d; }
        d*=a[k][k];
        for (int i=k+1;i<n;++i) {
            const double f=a[i][k]/a[k][k];
            for (int j=k;j<n;++j) a[i][j]-=f*a[k][j];
        }
    }
    return d;
}

// Een snijkromme die in één vlak ligt, exact: een lijn of cirkelboog (herken), anders een kegelsnede als één
// rationaal kwadratisch stuk. Een vlakke doorsnede van een kwadriek (vlak, cilinder, kegel) is een kegelsnede:
// in de coördinaten van het vlak blijft één vergelijking van de tweede graad over. De kegelsnede gaat door vijf
// punten van de kromme (de nulvector van het 5 x 6-stelsel, uit de minoren); de raaklijnen in de eindpunten
// komen uit haar gradiënt, de middelste pool is het snijpunt van die raaklijnen, en het gewicht volgt uit de
// barycentrische coördinaten (b0, b1, b2) van een punt van de kromme in de driehoek van de polen:
// w² = b1² / (4 b0 b2) (de impliciete vorm van de rationale kwadratische Bézier, Farin). f(u) geeft punten van
// de kromme (u in [0, 1], p0 en p1 de eindpunten), res(x) de afstand van x tot de dragers. Aanvaard als elk
// monster van de kromme binnen ok van het stuk ligt en elk punt van het stuk binnen ok van de dragers; fout is
// de grootste gemeten afstand.
bool vlakke_snede(const std::function<P(double)>& f,P p0,P p1,const std::function<double(P)>& res,double tol,double ok,
                  Kromme& uit,double& fout) {
    const int N=32;
    std::vector<P> m;
    for (int j=0;j<=N;++j) m.push_back(j==0?p0:j==N?p1:f(double(j)/N));
    auto toets=[&](const Kromme& k) {
        double g=0;
        for (int j=1;j<N;++j) {
            const double x=std::abs(res(k(double(j)/N)));
            if (!(x<=ok)) return false;
            g=std::max(g,x);
        }
        for (int j=1;j<N;++j) {
            const double x=norm(k(dichtst(k,m[j]))-m[j]);
            if (!(x<=ok)) return false;
            g=std::max(g,x);
        }
        fout=g;
        return true;
    };
    const Vorm v=herken(m,tol);
    if (v.soort==0) return false;
    if (v.soort==1 || v.soort==2) {
        const Kromme k=maak(v,p0,p1,m[N/2]);
        if (!toets(k)) return false;
        uit=k;
        return true;
    }
    const double lu=norm(p1-p0);
    if (!(lu>tol)) return false;
    const P e1=(p1-p0)/lu;
    int jv=-1;
    double ver=0;
    for (int j=1;j<N;++j) { const double d=norm(kruis(m[j]-p0,e1)); if (d>ver) { ver=d; jv=j; } }
    if (jv<0 || !(ver>tol)) return false;
    const P nv=een(kruis(e1,m[jv]-p0)),e2=kruis(nv,e1);
    for (P q:m) if (std::abs(dot(q-p0,nv))>tol) return false;
    // Coördinaten in het vlak, geschaald op de koorde.
    auto xy=[&](P q) { return std::array<double,2>{dot(q-p0,e1)/lu,dot(q-p0,e2)/lu}; };
    const int sel[5]={0,N/4,N/2,3*N/4,N};
    double rij[5][6];
    for (int r=0;r<5;++r) {
        const auto c=xy(m[sel[r]]);
        const double w[6]={c[0]*c[0],c[0]*c[1],c[1]*c[1],c[0],c[1],1};
        for (int j=0;j<6;++j) rij[r][j]=w[j];
    }
    double k6[6];
    for (int kol=0;kol<6;++kol) {
        double sub[6][6];
        for (int r=0;r<5;++r) for (int j=0,jj=0;j<6;++j) if (j!=kol) sub[r][jj++]=rij[r][j];
        k6[kol]=((kol%2)?-1.:1.)*det_n(sub,5);
    }
    // G(x, y) = A x² + B x y + C y² + D x + E y + F; raaklijn (-G_y, G_x).
    auto raak=[&](std::array<double,2> c) {
        const double gx=2*k6[0]*c[0]+k6[1]*c[1]+k6[3],gy=k6[1]*c[0]+2*k6[2]*c[1]+k6[4];
        return std::array<double,2>{-gy,gx};
    };
    const auto a0=xy(p0),a2=xy(p1),t0=raak(a0),t2=raak(a2);
    const double dn=t0[0]*t2[1]-t0[1]*t2[0];
    if (!(std::abs(dn)>1e-12*wis::hypot(t0[0],t0[1])*wis::hypot(t2[0],t2[1]))) return false;
    const double sp=((a2[0]-a0[0])*t2[1]-(a2[1]-a0[1])*t2[0])/dn;
    const std::array<double,2> a1{a0[0]+sp*t0[0],a0[1]+sp*t0[1]};
    // Barycentrisch het midden van de kromme in de driehoek a0, a1, a2.
    const auto mc=xy(m[N/2]);
    auto opp=[](std::array<double,2> x,std::array<double,2> y,std::array<double,2> z) {
        return (y[0]-x[0])*(z[1]-x[1])-(y[1]-x[1])*(z[0]-x[0]);
    };
    const double T=opp(a0,a1,a2);
    if (!(std::abs(T)>0)) return false;
    const double b0=opp(mc,a1,a2)/T,b1=opp(a0,mc,a2)/T,b2=opp(a0,a1,mc)/T;
    if (!(b0>0 && b1>0 && b2>0)) return false;
    const double w=b1/(2*std::sqrt(b0*b2));
    if (!(w>1e-3 && w<1e3)) return false;
    const P P1=p0+e1*(a1[0]*lu)+e2*(a1[1]*lu);
    const Kromme k=nurbs::bezier({p0,P1,p1},{1,w,1});
    if (!toets(k)) return false;
    uit=k;
    return true;
}

struct Las { Kromme k; int f1,f2; };

// Twee krommen die in een gewoon hoekpunt raakend op elkaar aansluiten als één kromme: een lijn of
// cirkelboog exact, anders twee B-splines van dezelfde graad achter elkaar (C0-knoop).
bool voeg_aan(const Kromme& a,const Kromme& b,double tol,Kromme& uit) {
    std::vector<P> m;
    for (int i=0;i<=16;++i) m.push_back(a(i/16.));
    for (int i=1;i<=16;++i) m.push_back(b(i/16.));
    Vorm v=herken(m,tol);
    if (v.soort==1) { uit=nurbs::lijn(a.p.front(),b.p.back()); return true; }
    if (v.soort==2 && norm(a.p.front()-b.p.back())>tol) { uit=maak(v,a.p.front(),b.p.back(),a.p.back()); return true; }
    if (a.g!=b.g) return false;
    double la=0,lb=0;
    for (int i=0;i<16;++i) { la+=norm(a((i+1)/16.)-a(i/16.)); lb+=norm(b((i+1)/16.)-b(i/16.)); }
    const double s=la/(la+lb);
    uit=Kromme{};
    uit.g=a.g;
    // knopen: die van a op [0,s] zonder de laatste g+1, de naad g keer, die van b op [s,1] zonder de eerste g+1
    for (std::size_t i=0;i+a.g+1<a.k.size();++i) uit.k.push_back(a.k[i]*s);
    for (int i=0;i<a.g;++i) uit.k.push_back(s);
    for (std::size_t i=b.g+1;i<b.k.size();++i) uit.k.push_back(s+(1-s)*b.k[i]);
    Rij wa=a.w.empty()?Rij(a.p.size(),1.):a.w,wb=b.w.empty()?Rij(b.p.size(),1.):b.w;
    if (std::abs(wa.back()-wb.front())>1e-12) { // gewichten op de naad gelijk maken
        double f=wa.back()/wb.front();
        for (double& w:wb) w*=f;
    }
    uit.p=a.p; uit.w=wa;
    uit.p.insert(uit.p.end(),b.p.begin()+1,b.p.end());
    uit.w.insert(uit.w.end(),wb.begin()+1,wb.end());
    return uit.k.size()==uit.p.size()+uit.g+1;
}

// Hoekpunten met precies twee ribben tussen dezelfde twee vlakken die raakend doorlopen (zoals de
// booleaanse bewerkingen ze laten staan waar een ander lichaam een ribbe raakte) worden verwijderd:
// de afronding ziet dan één ribbe.
Romp vereenvoudig(const Romp& r,double tol) {
    const int nr=int(r.randen.size());
    std::vector<int> links(nr,-1),rechts(nr,-1);
    for (int f=0;f<int(r.vlakken.size());++f) for (auto& l:r.vlakken[f].lussen) for (int id:l)
        (id>0?links:rechts)[std::abs(id)-1]=f;
    std::vector<std::vector<int>> bij(r.punten.size());
    for (int i=0;i<nr;++i) { bij[r.randen[i].a].push_back(i); if (r.randen[i].b!=r.randen[i].a) bij[r.randen[i].b].push_back(i); }
    std::vector<bool> weg(r.punten.size(),false);
    for (std::size_t v=0;v<r.punten.size();++v) {
        if (bij[v].size()!=2) continue;
        int i=bij[v][0],j=bij[v][1];
        if (r.randen[i].a==r.randen[i].b || r.randen[j].a==r.randen[j].b) continue;
        if (std::set<int>{links[i],rechts[i]}!=std::set<int>{links[j],rechts[j]}) continue;
        // Raakt de keten door: de koorderichtingen weg van v tegengesteld.
        P ti=koorde(r.randen[i].k,r.randen[i].a==int(v)?0:1,1e-4)*(r.randen[i].a==int(v)?1.:-1.);
        P tj=koorde(r.randen[j].k,r.randen[j].a==int(v)?0:1,1e-4)*(r.randen[j].a==int(v)?1.:-1.);
        if (dot(een(ti),een(tj))>-1+1e-9) continue;
        weg[v]=true;
    }
    if (std::find(weg.begin(),weg.end(),true)==weg.end()) return r;
    // Per vlak de lussen als krommen; opeenvolgende krommen over een verwijderd hoekpunt samenvoegen.
    std::map<std::pair<int,int>,Kromme> gemaakt; // (begin, eind) -> samengevoegde kromme
    auto stuk=stukken(r);
    std::vector<Stuk> uit;
    for (std::size_t f=0;f<r.vlakken.size();++f) {
        Stuk st{stuk[f].d,stuk[f].zin,{}};
        for (std::size_t li=0;li<r.vlakken[f].lussen.size();++li) {
            auto& ids=r.vlakken[f].lussen[li];
            const int n=int(ids.size());
            auto begin=[&](int k) { int id=ids[k]; auto& e=r.randen[std::abs(id)-1]; return id>0?e.a:e.b; };
            // Start op een hoekpunt dat blijft.
            int s0=-1;
            for (int k=0;k<n && s0<0;++k) if (!weg[begin(k)]) s0=k;
            if (s0<0) { st.lussen.push_back(stuk[f].lussen[li]); continue; }
            nurbs::Lus lus;
            for (int k=0;k<n;) {
                int a=(s0+k)%n;
                int pa=begin(a);
                Kromme c=stuk[f].lussen[li][a];
                int m=1;
                while (k+m<n && weg[begin((s0+k+m)%n)]) {
                    Kromme d;
                    int b=(s0+k+m)%n;
                    if (!voeg_aan(c,stuk[f].lussen[li][b],tol,d)) break;
                    c=d; ++m;
                }
                int pe=begin((s0+k+m)%n);
                if (m>1) {
                    auto it=gemaakt.find({pe,pa});
                    if (it!=gemaakt.end()) c=nurbs::keer(it->second);
                    else gemaakt[{pa,pe}]=c;
                }
                lus.push_back(c);
                k+=m;
            }
            st.lussen.push_back(lus);
        }
        uit.push_back(st);
    }
    Romp nieuw=naai(uit);
    nieuw.afwijking=r.afwijking;
    return nieuw;
}

Kromme eindboog(P c,P p,P q,double tol,bool& nul) {
    nul=norm(p-q)<=tol;
    if (nul) return {};
    P n=kruis(p-c,q-c);
    eis(norm(n)>tol*tol,"afronden: eindboog onbepaald");
    return boog(c,een(n),p,q);
}
}

namespace {
// Parameters (u, v) van het voetpunt van q op een B-splinelap: Newton vanaf (u, v) (warm), of eerst
// het dichtste punt van een rooster als koud; binnen [0, 1].
void lap_uv(const Lap& lap,P q,double& bu,double& bv,bool koud) {
    if (koud) {
        double best=1e300;
        for (int i=0;i<=32;++i) for (int j=0;j<=32;++j) {
            const double s=norm(lap(i/32.,j/32.).p-q);
            if (s<best) { best=s; bu=i/32.; bv=j/32.; }
        }
    }
    for (int i=0;i<60;++i) {
        auto jt=lap(bu,bv);
        const P m=kruis(jt.du,jt.dv);
        const double mm=dot(m,m);
        if (!(mm>1e-30)) return;
        const P e=q-jt.p;
        const double nu=std::clamp(bu+dot(kruis(e,jt.dv),m)/mm,0.,1.),nv=std::clamp(bv+dot(kruis(jt.du,e),m)/mm,0.,1.);
        const bool klaar=std::abs(nu-bu)+std::abs(nv-bv)<1e-15;
        bu=nu; bv=nv;
        if (klaar) break;
    }
}

// Waar een contactkromme een knooplijn van haar B-splinedrager kruist: daar is het rolbalvlak maar
// eindig glad (de drager is er C1 of C2), dus een breukpunt voor de pasvorm. contact(u) geeft het
// contactpunt op parameter u in [0, 1] van het rolbalvlak.
std::vector<double> knoopkruisingen(const Lap& lap,const std::function<P(double)>& contact) {
    std::vector<double> uit;
    for (int richting=0;richting<2;++richting) {
        std::vector<double> knoop;
        for (double k:richting?lap.kv:lap.ku)
            if (k>1e-12 && k<1-1e-12 && (knoop.empty() || k!=knoop.back())) knoop.push_back(k);
        if (knoop.empty()) continue;
        double pu=.5,pv=.5;
        auto par=[&](double u,double& su,double& sv) { lap_uv(lap,contact(u),su,sv,false); return richting?sv:su; };
        lap_uv(lap,contact(0),pu,pv,true);
        double vorige=richting?pv:pu;
        const int n=96;
        for (int k=1;k<=n;++k) {
            const double u1=double(k)/n;
            double su=pu,sv=pv;
            const double w1=par(u1,su,sv);
            for (double kn:knoop) if ((vorige-kn)*(w1-kn)<0) {
                double lo=double(k-1)/n,hi=u1,flo=vorige-kn,bu=pu,bv=pv;
                for (int it=0;it<50;++it) {
                    const double m=(lo+hi)/2;
                    double mu=bu,mv=bv;
                    const double fm=par(m,mu,mv)-kn;
                    if ((fm<0)==(flo<0)) { lo=m; flo=fm; bu=mu; bv=mv; } else hi=m;
                }
                uit.push_back((lo+hi)/2);
            }
            vorige=w1; pu=su; pv=sv;
        }
    }
    return uit;
}

// Afronden (afschuin = false) of afschuinen: een afschuining is de koorde van de rollende bol tussen
// zijn contactpunten (vlak, kegel of geregeld B-splinevlak), met de straal waarvoor de contactpunten
// op de gevraagde afstand van de ribbe liggen.
// Ribben splitsen in de gegeven punten (elk op de dichtstbijzijnde ribbe): een nieuw hoekpunt, de ribbe
// in twee stukken, beide lussen bijgewerkt.
Romp splits(Romp r,const std::vector<P>& punten) {
    for (P q:punten) {
        int best=-1;
        double d=1e300,tb=0;
        for (int i=0;i<int(r.randen.size());++i) {
            double t=dichtst(r.randen[i].k,q),a=norm(r.randen[i].k(t)-q);
            if (a<d) { d=a; best=i; tb=t; }
        }
        eis(best>=0 && d<=1e-7*std::max(1.,r.maat()) && tb>1e-9 && tb<1-1e-9,"afronden: setbackpunt niet op een ribbe");
        Rand e=r.randen[best];
        int np=int(r.punten.size()),nj=int(r.randen.size());
        r.punten.push_back(q);
        Kromme k1=deelkromme(e.k,0,tb),k2=deelkromme(e.k,tb,1);
        k1.p.back()=q; k2.p.front()=q;
        r.randen[best]={e.a,np,k1};
        r.randen.push_back({np,e.b,k2});
        for (auto& f:r.vlakken) for (auto& l:f.lussen) {
            std::vector<int> nieuw;
            for (int id:l) {
                if (id==best+1) { nieuw.push_back(best+1); nieuw.push_back(nj+1); }
                else if (id==-(best+1)) { nieuw.push_back(-(nj+1)); nieuw.push_back(-(best+1)); }
                else nieuw.push_back(id);
            }
            l=nieuw;
        }
    }
    return r;
}

// Plan voor een keten langs een verdwijnend vlak, na het splitsen van haar ribben: per stuk (een punt
// erop) het vlak M dat verdwijnt en het volgende vlak F waarop de bol rolt, en de middelpunten van de
// bollen waar de keten van het ene volgende vlak op het andere overgaat.
struct Plan {
    struct Deel { P punt; int M=-1,F=-1; };
    std::vector<Deel> delen;
    std::vector<P> bollen;
    bool deels=false;   // M verdwijnt maar over een deel van de ribbe (F == M: het stuk rolt gewoon op M)
};


// Keuze op een omhullende doos waar geen enkele ribbe die doos heeft: de ribbe ligt in de romp in
// stukken (een cirkel die bij het schrijven of door een boolean gesplitst is). Dan de ketens van
// ribben binnen de doos die in hun gedeelde hoekpunten raakend op elkaar aansluiten en samen
// precies die doos vullen. Geeft het aantal gekozen ribben.
int gesplitst(const Romp& r,const std::vector<std::vector<int>>& bij,const Keuze& k,double t,
              std::vector<bool>& gekozen,std::vector<double>& straal_van,double straal) {
    const int nr=int(r.randen.size());
    std::vector<char> binnen(nr,0);
    std::vector<Doos> dozen(nr);
    for (int i=0;i<nr;++i) {
        if (r.randen[i].a==r.randen[i].b) continue; // gesloten ribbe: haar doos is de hele kromme
        dozen[i]=doos(r.randen[i].k);
        const Doos& d=dozen[i];
        binnen[i]=d.lo.x>=k.laag.x-t && d.lo.y>=k.laag.y-t && d.lo.z>=k.laag.z-t &&
                  d.hi.x<=k.hoog.x+t && d.hi.y<=k.hoog.y+t && d.hi.z<=k.hoog.z+t;
        if (omgeving_gezet("WKERN_ROND_SPOOR") && !(d.lo.x>k.hoog.x+t || d.hi.x<k.laag.x-t || d.lo.y>k.hoog.y+t || d.hi.y<k.laag.y-t || d.lo.z>k.hoog.z+t || d.hi.z<k.laag.z-t))
            std::fprintf(stderr,"keuze: ribbe %d %d-%d binnen %d doos (%g,%g,%g)-(%g,%g,%g)\n",i,r.randen[i].a,r.randen[i].b,int(binnen[i]),d.lo.x,d.lo.y,d.lo.z,d.hi.x,d.hi.y,d.hi.z);
    }
    auto richting=[&](int i,int v) { // eenheidsrichting weg van hoekpunt v
        const auto& e=r.randen[i];
        return e.a==v?een(koorde(e.k,0)):een(koorde(e.k,1))*-1.;
    };
    std::vector<char> gezien(nr,0);
    int n=0;
    for (int i=0;i<nr;++i) if (binnen[i] && !gezien[i]) {
        std::vector<int> rij{i};
        gezien[i]=1;
        for (std::size_t q=0;q<rij.size();++q) {
            const int j=rij[q];
            for (int v:{r.randen[j].a,r.randen[j].b}) for (int m:bij[v])
                if (binnen[m] && !gezien[m] && dot(richting(j,v),richting(m,v))<-1+1e-4) { gezien[m]=1; rij.push_back(m); }
        }
        if (rij.size()<2) continue;
        Doos d;
        for (int j:rij) {
            const Doos& e=dozen[j];
            d.lo={std::min(d.lo.x,e.lo.x),std::min(d.lo.y,e.lo.y),std::min(d.lo.z,e.lo.z)};
            d.hi={std::max(d.hi.x,e.hi.x),std::max(d.hi.y,e.hi.y),std::max(d.hi.z,e.hi.z)};
        }
        if (norm(d.lo-k.laag)<=t && norm(d.hi-k.hoog)<=t)
            for (int j:rij) { gekozen[j]=true; straal_van[j]=straal; ++n; }
    }
    return n;
}

Romp bewerk(const Romp& r0,const std::vector<Keuze>& keuzes,double maat_in,bool afschuin,bool eerste=true,const Plan* plan=nullptr,
            const std::vector<std::pair<P,double>>* verloop=nullptr,bool openen=true) {
    eis(maat_in>0,afschuin?"afschuinen: afstand moet positief zijn":"afronden: straal moet positief zijn");
    double straal=maat_in;
    const double maat=r0.maat(),tol=1e-9*std::max(1.,maat),grens=1e-11*std::max(1.,maat);
    const Romp r=eerste?vereenvoudig(r0,tol):r0;
    const bool spoor=omgeving_gezet("WKERN_ROND_SPOOR");
    const int nr=int(r.randen.size()),nf=int(r.vlakken.size());
    double afwijking=r.afwijking;
    std::vector<int> links(nr,-1),rechts(nr,-1);
    for (int f=0;f<nf;++f) for (auto& l:r.vlakken[f].lussen) for (int id:l)
        (id>0?links:rechts)[std::abs(id)-1]=f;
    for (int i=0;i<nr;++i) eis(links[i]>=0 && rechts[i]>=0,"afronden: open romp");
    std::vector<std::vector<int>> bij(r.punten.size());
    for (int i=0;i<nr;++i) { bij[r.randen[i].a].push_back(i); if (r.randen[i].b!=r.randen[i].a) bij[r.randen[i].b].push_back(i); }

    auto normaal=[&](int f,P p) { return uitwendig(r.vlakken[f],p,p).n; };
    // nL x nR van ribbe i, voor haar raaklijn.
    auto kruis_van=[&](int i) {
        int L=links[i],R=rechts[i];
        return std::function<P(P)>([&r,L,R](P p) {
            return kruis(uitwendig(r.vlakken[L],p,p).n,uitwendig(r.vlakken[R],p,p).n);
        });
    };
    auto richting=[&](int i,double t) { return raaklijn(r.randen[i].k,t,kruis_van(i)); };
    auto glad=[&](int i) {
        P p=r.randen[i].k(.5);
        return norm(kruis(normaal(links[i],p),normaal(rechts[i],p)))<1e-9;
    };
    std::vector<bool> gekozen(nr,false);
    std::vector<double> straal_van(nr,maat_in);
    for (auto& k:keuzes) {
        eis(!(afschuin && k.straal>0),"afschuinen: één afstand voor alle ribben");
        int n=0;
        double t=std::max(1e-6,1e-7*maat);
        if (k.punt) {
            // De ribbe door het punt: de dichtstbijzijnde, binnen 1e-6 van de maat.
            int best=-1;
            double d=1e300;
            for (int i=0;i<nr;++i) {
                auto& e=r.randen[i];
                double a=norm(e.k(dichtst(e.k,k.laag))-k.laag);
                if (a<d) { d=a; best=i; }
            }
            if (!(best>=0 && d<=1e-6*std::max(1.,maat)))
                throw NietOndersteund("afronden: geen ribbe door het punt ("+getal(k.laag.x)+", "+getal(k.laag.y)+", "+
                                      getal(k.laag.z)+"), dichtstbij op "+getal(d));
            gekozen[best]=true;
            straal_van[best]=k.straal>0?k.straal:maat_in;
            continue;
        }
        for (int i=0;i<nr;++i) {
            auto d=doos(r.randen[i].k);
            if (norm(d.lo-k.laag)<=t && norm(d.hi-k.hoog)<=t) { gekozen[i]=true; straal_van[i]=k.straal>0?k.straal:maat_in; ++n; }
        }
        if (n==0) n=gesplitst(r,bij,k,t,gekozen,straal_van,k.straal>0?k.straal:maat_in);
        eis(n>0,"afronden: geen ribbe in de keuze");
    }
    auto raak=[&](int i,int v,int z) { // raakvector weg van hoekpunt v, einde z
        auto& e=r.randen[i];
        (void)v; (void)e;
        return z==0?richting(i,0):richting(i,1)*-1.;
    };
    auto einde=[&](int i,int v) { return r.randen[i].a==v?0:1; };
    for (bool verder=true;verder;) {
        verder=false;
        for (int i=0;i<nr;++i) if (gekozen[i]) for (int z=0;z<2;++z) {
            int v=z?r.randen[i].b:r.randen[i].a;
            P t=raak(i,v,z);
            for (int j:bij[v]) if (!gekozen[j] && j!=i && !glad(j)) for (int y=0;y<2;++y) {
                if ((y?r.randen[j].b:r.randen[j].a)!=v) continue;
                if (!(dot(raak(j,v,y),t)<-1+1e-9)) {
                    if (spoor && dot(raak(j,v,y),t)<-.99)
                        std::fprintf(stderr,"keten %d -> %d niet: raaklijnen 1 + cos %g in (%g,%g,%g)\n",i,j,1+dot(raak(j,v,y),t),
                                     r.punten[v].x,r.punten[v].y,r.punten[v].z);
                    continue;
                }
                // Alleen een echte voortzetting: in v dezelfde twee vlaknormalen (de afronding
                // loopt glad door), niet een ribbe die toevallig in het verlengde ligt.
                P p=r.punten[v];
                P a1=normaal(links[i],p),b1=normaal(rechts[i],p),a2=normaal(links[j],p),b2=normaal(rechts[j],p);
                // Gelijk op 1e-7, of op 1e-5 van de hoek tussen beide vlakken (een raakpunt tussen twee
                // benaderde dragers: een scherpe ribbe verdraagt meer verschil dan een bijna gladde).
                const double grens=std::max(1e-7,1e-5*norm(a1-b1));
                bool zelfde=(norm(a1-a2)<grens && norm(b1-b2)<grens) || (norm(a1-b2)<grens && norm(b1-a2)<grens);
                // En dezelfde soort ribbe: een holle ribbe loopt niet door in een bolle (de verstekrand
                // van twee bolle afrondingen onder een holle hoek heeft dezelfde normalen).
                const P di=t*(z==0?1.:-1.),dj=raak(j,v,y)*(y==0?1.:-1.);
                const double ci=dot(kruis(a1,b1),di),cj=dot(kruis(a2,b2),dj);
                if (spoor) std::fprintf(stderr,"keten %d -> %d in (%g,%g,%g): normalen %g %g, zin %g\n",i,j,p.x,p.y,p.z,
                                        std::min(norm(a1-a2),norm(a1-b2)),std::min(norm(b1-b2),norm(b1-a2)),ci*cj);
                if (zelfde && ci*cj>0) { gekozen[j]=true; straal_van[j]=straal_van[i]; verder=true; }
            }
        }
    }
    for (int i=0;i<nr;++i) if (gekozen[i]) eis(!glad(i),"afronden: gekozen ribbe tussen rakende vlakken");
    // Alle ribben van een convex veelvlak met één straal: de opening (rolbal_opening.cpp) als de rollende bol per
    // ribbe niet dezelfde vlakken geeft (verdwijnende vlakken, nieuwe ribben, hoeken met meer dan drie vlakken).
    // Kan de opening niet bouwen (gekrompen veelvlak leeg, plat, of een raking die de invoer niet beslist), dan de
    // rollende bol; weigert die, dan met de reden van de opening.
    if (openen && eerste && !plan && !verloop && !afschuin && std::find(gekozen.begin(),gekozen.end(),false)==gekozen.end()) {
        bool een_straal=true;
        for (auto& k:keuzes) een_straal=een_straal && !(k.straal>0 && k.straal!=maat_in);
        std::string reden;
        if (een_straal) {
            if (auto o=opening(r,maat_in,reden)) {
                if (spoor) std::fprintf(stderr,"opening: %zu vlakken, %zu ribben, %zu hoekpunten\n",o->vlakken.size(),o->randen.size(),o->punten.size());
                return *o;
            }
            if (spoor && !reden.empty()) std::fprintf(stderr,"opening: %s\n",reden.c_str());
            if (!reden.empty()) {
                try { return bewerk(r0,keuzes,maat_in,afschuin,eerste,plan,verloop,false); }
                catch (const NietOndersteund&) { throw NietOndersteund(reden); }
            }
        }
    }
    if (afschuin) {
        // Hoek psi tussen de uitwendige normalen; de bol ligt in de wig van pi - psi, zijn contactpunten
        // op r / tan((pi - psi) / 2) van de ribbe. Eén afstand vraagt dus overal dezelfde hoek.
        double psi=-1;
        for (int i=0;i<nr;++i) if (gekozen[i]) for (double t:{.125,.5,.875}) {
            P p=r.randen[i].k(t);
            double h=wis::acos(std::clamp(dot(normaal(links[i],p),normaal(rechts[i],p)),-1.,1.));
            if (psi<0) psi=h;
            else if (std::abs(h-psi)>1e-9) throw NietOndersteund("afschuinen: hoek tussen de vlakken niet overal gelijk");
        }
        straal=maat_in*wis::tan((pi-psi)/2);
    }

    // Verloop: per hoekpunt van de gekozen ribben een straal; een punt binnen een ribbe (een knik in het
    // verloop) splitst die ribbe eerst. Gelijke stralen aan beide einden: een vaste straal; anders
    // lineair langs een rechte ribbe.
    std::map<int,std::pair<double,double>> wet_van;
    if (verloop && !afschuin) {
        const double pt=1e-6*std::max(1.,maat);
        std::map<int,double> in_punt;
        std::vector<P> binnen;
        for (auto& [p,rr]:*verloop) {
            eis(rr>0,"afronden: verloop met een straal die niet positief is");
            int beste=-1;
            double d=1e300,bt=0;
            for (int i=0;i<nr;++i) if (gekozen[i]) {
                double t=dichtst(r.randen[i].k,p),a=norm(r.randen[i].k(t)-p);
                if (a<d) { d=a; beste=i; bt=t; }
            }
            eis(beste>=0 && d<=pt,"afronden: verlooppunt niet op een gekozen ribbe");
            const auto& e=r.randen[beste];
            int v=norm(r.punten[e.a]-p)<=pt?e.a:norm(r.punten[e.b]-p)<=pt?e.b:-1;
            if (v<0) { binnen.push_back(e.k(bt)); continue; }
            auto it=in_punt.find(v);
            eis(it==in_punt.end() || std::abs(it->second-rr)<=1e-12*rr,"afronden: twee stralen in één hoekpunt van het verloop");
            in_punt[v]=rr;
        }
        if (!binnen.empty()) {
            eis(eerste,"afronden: verlooppunt na het splitsen nog binnen een ribbe");
            std::vector<Keuze> k2;
            for (int i=0;i<nr;++i) if (gekozen[i]) {
                const auto& e=r.randen[i];
                double t=.5;
                for (double kand:{.5,.37,.63,.21,.79}) {
                    bool vrij=true;
                    for (P q:binnen) vrij=vrij && norm(e.k(kand)-q)>1e-3*std::max(1.,maat);
                    if (vrij) { t=kand; break; }
                }
                P q=e.k(t);
                k2.push_back({q,q,true,0.});
            }
            return bewerk(splits(r,binnen),k2,maat_in,false,false,plan,verloop);
        }
        for (int i=0;i<nr;++i) if (gekozen[i]) {
            const auto& e=r.randen[i];
            auto a=in_punt.find(e.a),b=in_punt.find(e.b);
            eis(a!=in_punt.end() && b!=in_punt.end(),"afronden: verloop zonder straal in een eindpunt van een gekozen ribbe");
            straal_van[i]=std::max(a->second,b->second);
            if (std::abs(a->second-b->second)<=1e-12*straal_van[i]) continue;
            const P A=r.punten[e.a],B=r.punten[e.b];
            bool recht=norm(B-A)>pt;
            for (double t:{.25,.5,.75}) recht=recht && norm(kruis(e.k(t)-A,een(B-A)))<=1e-9*std::max(1.,maat);
            eis(recht,"afronden: verloop met ongelijke stralen alleen langs een rechte ribbe");
            wet_van[i]={a->second,b->second};
        }
    }

    double grootste=straal;
    for (int i=0;i<nr;++i) if (gekozen[i] && !afschuin) grootste=std::max(grootste,straal_van[i]);
    std::map<int,Afronding> rol_van;
    for (int i=0;i<nr;++i) if (gekozen[i]) {
        Afronding a;
        a.rand=i; a.L=links[i]; a.R=rechts[i];
        P p=r.randen[i].k(.5),T=richting(i,.5);
        P nL=normaal(a.L,p),nR=normaal(a.R,p);
        a.sigma=dot(nR,kruis(nL,T))<0?-1:1;
        a.r=afschuin?straal:straal_van[i]; a.schaal=std::max(1.,maat); a.koorde=afschuin;
        if (auto w=wet_van.find(i);w!=wet_van.end()) {
            a.wet=true; a.w0=w->second.first; a.w1=w->second.second;
            a.wa=r.punten[r.randen[i].a]; a.wb=r.punten[r.randen[i].b];
        }
        a.A=&r.vlakken[a.L]; a.B=&r.vlakken[a.R];
        const Vlak* fL=&r.vlakken[a.L];
        const Vlak* fR=&r.vlakken[a.R];
        const double sch=a.schaal;
        // Assen voor een asgids: van de omwentelingsdragers van beide vlakken.
        std::vector<std::pair<P,P>> assen;
        for (const Vlak* f:{fL,fR})
            if (f->d.soort==Drager::cilinder || f->d.soort==Drager::kegel || f->d.soort==Drager::torus) assen.push_back({f->d.o,f->d.z});
        a.g=std::make_shared<Gids>(r.randen[i].k,kruis_van(i),[fL,fR,sch](P x,P T) {
            P c=x;
            return rol(*fL,*fR,0,1,x,T,c,sch)?c:x;
        },4*grootste,[fL,fR,sch](P e,P T,P& c) { return rol(*fL,*fR,0,1,e,T,c,sch); },assen);
        rol_van[i]=a;
    }
    // Afschuinen op gelijke afstand meet de afstand langs elk zijvlak, dwars op de ribbe. De koorde van de rollende
    // bol legt de contactpunten op die afstand zolang elk zijvlak dwars op de ribbe recht is (vlak, of een cilinder of
    // kegel langs een parallelcirkel): dan ligt het lijnstuk van de ribbe naar het contactpunt in het vlak en is het
    // de afstand lang. Is een zijvlak daar gekromd (een cilinder langs zijn beschrijvende, een bol, torus of lap),
    // dan valt het contact elders: weigeren.
    if (afschuin) for (auto& [i,a]:rol_van) for (double t:{.25,.5,.75}) {
        P c,qL,qR;
        a.rij(t,c,qL,qR);
        const P e=a.g->punt(t);
        for (int z=0;z<2;++z) {
            const P q=z?qR:qL;
            const Vlak& F=z?*a.B:*a.A;
            const P m=(e+q)*.5;
            const double af=std::abs(norm(q-e)-maat_in),buiten=norm(uitwendig(F,m,m).q-m);
            if (spoor && !(af<=1e-9*a.schaal && buiten<=1e-9*a.schaal))
                std::fprintf(stderr,"afschuinen: rand %d t %g zijde %d (soort %d): afstand %g naast %g, midden %g buiten het vlak\n",i,t,z,int(F.d.soort),norm(q-e),maat_in,buiten);
            if (!(af<=1e-9*a.schaal && buiten<=1e-9*a.schaal))
                throw NietOndersteund("afschuinen: zijvlak dwars op de ribbe gekromd (de afstand langs het vlak is niet die van de rollende bol)");
        }
    }

    // Verdwijnend vlak. Valt het contact van de bol op een zijvlak M voorbij de overkant van M, over een
    // gladde naad naar het volgende vlak F, dan rolt de bol op F verder: de afronding ligt tussen het
    // andere zijvlak en F, de ribbe blijft de gids (haar dwarsvlakken), en M verdwijnt. Dat geldt alleen
    // als heel M zo opgegeten wordt (al zijn ribben gekozen of een gladde naad naar zo'n F); anders
    // blijft alles zoals het was. Waar het contact op F een naad tussen twee volgende vlakken kruist,
    // wordt de ribbe eerst gesplitst: elk stuk rolt op één vlak.
    struct Over { int zijde=0,M=-1,F=-1; };
    std::map<int,Over> over;
    std::set<int> weg,deels_M;
    if (!afschuin) {
        // Een gladde naad, ook tussen benaderde dragers (twee afrondingen die in elkaar overgaan).
        auto zacht=[&](int j) {
            const P p=r.randen[j].k(.5);
            return norm(kruis(normaal(links[j],p),normaal(rechts[j],p)))<1e-6;
        };
        // Afstand van q tot de rand van vlak f, positief binnen het vlak; m = de dichtste ribbe.
        auto zijde=[&](int f,P q,int& m)->double {
            double best=1e300,uit=0;
            m=-1;
            for (auto& l:r.vlakken[f].lussen) for (int id:l) {
                const int j=std::abs(id)-1;
                const auto& k=r.randen[j].k;
                const double t=dichtst(k,q);
                const P x=k(t);
                const double d=norm(x-q);
                if (!(d<best)) continue;
                best=d; m=j;
                P T=koorde(k,t);
                if (id<0) T=T*-1.;
                uit=dot(q-x,kruis(normaal(f,x),T))/std::max(1e-300,norm(T));
            }
            return uit;
        };
        auto vind=[&](const Afronding& a,int s,Over& uit)->bool {
            const double t=.5;
            P c=a.start(t);
            const P e=a.g->punt(t),T=a.g->raak(t);
            if (!rol(*a.A,*a.B,a.r,a.sigma,e,T,c,a.schaal)) return false;
            const int M=s?a.R:a.L,S=s?a.L:a.R;
            int m=-1;
            if (!(zijde(M,uitwendig(r.vlakken[M],c,e).q,m)<-1e-6*a.schaal)) return false;
            if (m<0 || m==a.rand || gekozen[m] || !zacht(m)) return false;
            int F=links[m]==M?rechts[m]:links[m];
            for (int it=0;it<8;++it) {
                if (F==M || F==S) return false;
                P c2=c;
                if (!rol(r.vlakken[S],r.vlakken[F],a.r,a.sigma,e,T,c2,a.schaal)) return false;
                int m2=-1;
                if (zijde(F,uitwendig(r.vlakken[F],c2,e).q,m2)>=-1e-7*a.schaal) { uit.zijde=s; uit.M=M; uit.F=F; return true; }
                if (m2<0 || gekozen[m2] || !zacht(m2)) return false;
                F=links[m2]==F?rechts[m2]:links[m2];
            }
            return false;
        };
        if (plan) {
            for (auto& [i,a]:rol_van) for (auto& d:plan->delen) {
                const auto& k=r.randen[i].k;
                if (norm(k(dichtst(k,d.punt))-d.punt)>1e-7*a.schaal || (a.L!=d.M && a.R!=d.M)) continue;
                if (d.F!=d.M) over[i]={a.L==d.M?0:1,d.M,d.F};
                break;
            }
        } else for (auto& [i,a]:rol_van) for (int s=0;s<2;++s) {
            Over o;
            if (vind(a,s,o)) { over[i]=o; break; }
        }
        std::set<int> Ms;
        for (auto& [i,o]:over) Ms.insert(o.M);
        if (eerste && !plan && !over.empty()) {
            // Langs de keten wisselt het volgende vlak waar de bol een naad tussen twee volgende vlakken
            // bereikt: het punt van die naad waar de bol die daar raakt ook het zijvlak van de ribbe raakt
            // (binnen dat zijvlak). Dat hoeft niet in een dwarsvlak binnen de ribbe te liggen (naast een
            // hoekpunt van de keten ligt het soms net in de verlenging van de gids). Daarom krijgt een
            // ribbe met n wissels n + 1 stukken, elk met zijn volgende vlak, en eindigt elk stuk in het
            // dwarsvlak van de wisselbol en niet in het splitspunt.
            Plan nieuw;
            std::vector<P> knip;
            std::vector<Keuze> k2;
            bool goed=true;
            std::map<int,std::set<int>> naden_van;
            for (int M:Ms) {
                std::set<int> eigen;
                for (auto& l:r.vlakken[M].lussen) for (int id:l) eigen.insert(std::abs(id)-1);
                auto& naden=naden_van[M];
                for (int m:eigen) if (!gekozen[m]) for (int v:{r.randen[m].a,r.randen[m].b})
                    for (int j:bij[v]) if (!eigen.count(j) && !gekozen[j] && zacht(j)) naden.insert(j);
            }
            for (auto& [i,a]:rol_van) {
                const auto& ek=r.randen[i].k;
                int M=-1;
                for (int m:Ms) if (a.L==m || a.R==m) M=m;
                if (over.count(i)) M=over[i].M;
                if (M<0) { const P q=ek(.5); k2.push_back({q,q,true,a.r}); continue; }
                const int Si=a.L==M?a.R:a.L;
                const Vlak& S=r.vlakken[Si];
                struct Kruis { double t; P c; int j; };
                std::vector<Kruis> kr;
                for (int j:naden_van[M]) {
                    const auto& nk=r.randen[j].k;
                    auto midden=[&](double s) { const P x=nk(s); return x+normaal(links[j],x)*(a.sigma*a.r); };
                    auto g=[&](double s) { return afstand_tot(S,midden(s))-a.sigma*a.r; };
                    const int N=64;
                    double sp=0,gp=g(0);
                    for (int n=1;n<=N;++n) {
                        const double sq=double(n)/N,gq=g(sq);
                        if (std::isfinite(gp) && std::isfinite(gq) && (gp<0)!=(gq<0)) {
                            double lo=sp,hi=sq,flo=gp;
                            for (int it=0;it<200 && hi-lo>1e-16;++it) {
                                const double mm=(lo+hi)/2,fm=g(mm);
                                if ((fm<0)==(flo<0)) { lo=mm; flo=fm; } else hi=mm;
                            }
                            const P cs=midden((lo+hi)/2);
                            double t;
                            auto f=[&](double x) { return dot(a.g->raak(x),cs-a.g->punt(x)); };
                            bool ok=false;
                            try { ok=wortel(f,dichtst(ek,cs),1e-6,t,1e-13*a.schaal) && t>-.5 && t<1.5; } catch (const NietOndersteund&) {}
                            if (ok) {
                                const P p=a.g->punt(t);
                                int m=-1;
                                const double binnen=zijde(Si,uitwendig(S,cs,p).q,m);
                                const bool hoek=norm(p-ek(0))<=1e-6*a.schaal || norm(p-ek(1))<=1e-6*a.schaal;
                                if (spoor) std::fprintf(stderr,"verdwijnend vlak %d: rand %d naad %d t %g punt (%g,%g,%g) binnen %g hoek %d\n",M,i,j,t,p.x,p.y,p.z,binnen,int(hoek));
                                if (norm(p-cs)<4*a.r && binnen>=-1e-7*a.schaal && !hoek) kr.push_back({t,cs,j});
                            }
                        }
                        sp=sq; gp=gq;
                    }
                }
                std::stable_sort(kr.begin(),kr.end(),[](const Kruis& x,const Kruis& y) { return x.t<y.t; });
                const int n=int(kr.size());
                if (n==0) {
                    const P q=ek(.5);
                    k2.push_back({q,q,true,a.r});
                    if (over.count(i)) nieuw.delen.push_back({q,M,over[i].F});
                    continue;
                }
                // Het volgende vlak voor en na elke wissel: aan welke kant van de naad het contact net
                // voorbij de wissel ligt.
                std::vector<int> voorF(n),naF(n);
                for (int k=0;k<n;++k) {
                    const int j=kr[k].j,Pv=links[j],Qv=rechts[j];
                    const double t=kr[k].t+1e-3;
                    P c=kr[k].c;
                    const P e=a.g->punt(t);
                    if (!rol(S,r.vlakken[Pv],a.r,a.sigma,e,a.g->raak(t),c,a.schaal)) { goed=false; break; }
                    const P q=uitwendig(r.vlakken[Pv],c,e).q;
                    const auto& nk=r.randen[j].k;
                    const double sj=dichtst(nk,q);
                    const P x=nk(sj);
                    const bool na=dot(q-x,kruis(normaal(Pv,x),koorde(nk,sj)))>0;
                    naF[k]=na?Pv:Qv; voorF[k]=na?Qv:Pv;
                    if (k>0 && naF[k-1]!=voorF[k]) goed=false;
                }
                if (!goed) break;
                std::vector<double> sn(n);
                // Het splitspunt bij de wissel, maar elk stuk minstens een halve straal lang (of een deel
                // van een korte ribbe): de bol van een stuk bestaat alleen dicht bij zijn eigen bereik.
                const double kort=.5*a.r/std::max(1e-300,a.g->gem);
                for (int k=0;k<n;++k)
                    sn[k]=std::clamp(kr[k].t,std::min({.75*(k+1)/(n+1),.25*(k+1),(k+1)*kort}),1-std::min({.75*(n-k)/(n+1),.25*(n-k),(n-k)*kort}));
                for (int k=0;k<=n;++k) {
                    const double t0=k?sn[k-1]:0,t1=k<n?sn[k]:1;
                    const P q=a.g->punt((t0+t1)/2);
                    k2.push_back({q,q,true,a.r});
                    nieuw.delen.push_back({q,M,k<n?voorF[k]:naF[n-1]});
                }
                for (int k=0;k<n;++k) { knip.push_back(a.g->punt(sn[k])); nieuw.bollen.push_back(kr[k].c); }
            }
            if (goed && !knip.empty()) return bewerk(splits(r,knip),k2,maat_in,afschuin,false,&nieuw);
        }
        // Deels verdwijnend vlak. Het contact op een zijvlak M kruist over een stuk van de ribbe de overkant
        // van M (een gladde naad naar F): daar is M smaller dan de afronding vraagt. De ribbe wordt gesplitst
        // waar de bol die de naad raakt ook het andere zijvlak raakt; ertussen rolt de bol op F, erbuiten op
        // M, en de naad eindigt in beide wisselpunten op de contactkromme.
        auto deels_plan=[&]()->std::optional<Romp> {
            Plan nieuw;
            nieuw.deels=true;
            std::vector<P> knip;
            std::vector<Keuze> k2;
            bool goed=true;
            for (auto& [i,a]:rol_van) {
                const auto& ek=r.randen[i].k;
                struct Kruis { double t; P c; int j,M; };
                std::vector<Kruis> kr;
                for (int s=0;s<2 && goed;++s) {
                    const int M=s?a.R:a.L,Si=s?a.L:a.R;
                    const Vlak& S=r.vlakken[Si];
                    for (auto& l:r.vlakken[M].lussen) for (int id:l) {
                        const int j=std::abs(id)-1;
                        if (j==i || gekozen[j] || !zacht(j)) continue;
                        const int F=links[j]==M?rechts[j]:links[j];
                        if (F==M || F==Si) continue;
                        // Een naad in een hoekpunt van de ribbe hoort bij de keten (raaklijnketen, naadwissel).
                        const auto &ei=r.randen[i],&ej=r.randen[j];
                        if (ej.a==ei.a || ej.a==ei.b || ej.b==ei.a || ej.b==ei.b) continue;
                        const auto& nk=r.randen[j].k;
                        auto midden=[&](double x) { const P q=nk(x); return q+normaal(M,q)*(a.sigma*a.r); };
                        // Alleen waar de naad binnen bereik van de bol langs de ribbe ligt.
                        auto g=[&](double x) {
                            const P q=nk(x);
                            if (norm(ek(dichtst(ek,q))-q)>4*a.r) return geen;
                            return afstand_tot(S,midden(x))-a.sigma*a.r;
                        };
                        const int N=64;
                        double sp=0,gp=g(0);
                        for (int n=1;n<=N;++n) {
                            const double sq=double(n)/N,gq=g(sq);
                            if (std::isfinite(gp) && std::isfinite(gq) && (gp<0)!=(gq<0)) {
                                double lo=sp,hi=sq,flo=gp;
                                for (int it=0;it<200 && hi-lo>1e-16;++it) {
                                    const double mm=(lo+hi)/2,fm=g(mm);
                                    if (!std::isfinite(fm)) break;
                                    if ((fm<0)==(flo<0)) { lo=mm; flo=fm; } else hi=mm;
                                }
                                const P cs=midden((lo+hi)/2);
                                double t;
                                auto f=[&](double x) { return dot(a.g->raak(x),cs-a.g->punt(x)); };
                                bool ok=false;
                                try { ok=wortel(f,dichtst(ek,cs),1e-6,t,1e-13*a.schaal) && t>1e-6 && t<1-1e-6; } catch (const NietOndersteund&) {}
                                if (ok) {
                                    const P p=a.g->punt(t);
                                    int m=-1;
                                    const double binnen=zijde(Si,uitwendig(S,cs,p).q,m);
                                    if (spoor) std::fprintf(stderr,"deels verdwijnend vlak %d: rand %d naad %d t %g punt (%g,%g,%g) binnen %g\n",M,i,j,t,p.x,p.y,p.z,binnen);
                                    if (norm(p-cs)<4*a.r && binnen>=-1e-7*a.schaal) kr.push_back({t,cs,j,M});
                                }
                            }
                            sp=sq; gp=gq;
                        }
                    }
                }
                std::stable_sort(kr.begin(),kr.end(),[](const Kruis& x,const Kruis& y) { return x.t<y.t; });
                const int n=int(kr.size());
                if (n==0) { const P q=ek(.5); k2.push_back({q,q,true,a.r}); continue; }
                // Eén zijvlak per ribbe; de ribbe begint en eindigt op M zelf.
                const int M=kr[0].M,Si=a.L==M?a.R:a.L;
                const Vlak& S=r.vlakken[Si];
                std::vector<int> voorF(n),naF(n);
                for (int k=0;k<n && goed;++k) {
                    if (kr[k].M!=M) { goed=false; break; }
                    const int j=kr[k].j,Pv=links[j],Qv=rechts[j];
                    const double t=kr[k].t+1e-3;
                    P c=kr[k].c;
                    const P e=a.g->punt(t);
                    if (!rol(S,r.vlakken[Pv],a.r,a.sigma,e,a.g->raak(t),c,a.schaal)) { goed=false; break; }
                    const P q=uitwendig(r.vlakken[Pv],c,e).q;
                    const auto& nk=r.randen[j].k;
                    const double sj=dichtst(nk,q);
                    const P x=nk(sj);
                    const bool na=dot(q-x,kruis(normaal(Pv,x),koorde(nk,sj)))>0;
                    naF[k]=na?Pv:Qv; voorF[k]=na?Qv:Pv;
                    if (k>0 && naF[k-1]!=voorF[k]) goed=false;
                }
                if (goed && (voorF[0]!=M || naF[n-1]!=M)) goed=false;
                if (!goed) break;
                std::vector<double> sn(n);
                const double kort=.5*a.r/std::max(1e-300,a.g->gem);
                for (int k=0;k<n;++k)
                    sn[k]=std::clamp(kr[k].t,std::min({.75*(k+1)/(n+1),.25*(k+1),(k+1)*kort}),1-std::min({.75*(n-k)/(n+1),.25*(n-k),(n-k)*kort}));
                for (int k=0;k<=n;++k) {
                    const double t0=k?sn[k-1]:0,t1=k<n?sn[k]:1;
                    const P q=a.g->punt((t0+t1)/2);
                    k2.push_back({q,q,true,a.r});
                    nieuw.delen.push_back({q,M,k<n?voorF[k]:naF[n-1]});
                }
                for (int k=0;k<n;++k) { knip.push_back(a.g->punt(sn[k])); nieuw.bollen.push_back(kr[k].c); }
            }
            if (goed && !knip.empty()) return bewerk(splits(r,knip),k2,maat_in,afschuin,false,&nieuw);
            return std::nullopt;
        };
        if (eerste && !plan && over.empty())
            if (auto uit=deels_plan()) return *uit;
        // Heel M moet verdwijnen.
        const bool deels=plan && plan->deels;
        std::map<int,std::set<int>> volgende;
        for (auto& [i,o]:over) volgende[o.M].insert(o.F);
        bool heel=true;
        for (int M:Ms) for (auto& l:r.vlakken[M].lussen) for (int id:l) {
            const int j=std::abs(id)-1;
            const int ander=links[j]==M?rechts[j]:links[j];
            const bool goed=gekozen[j]?(over.count(j) && over[j].M==M):(zacht(j) && volgende[M].count(ander));
            if (!goed && spoor) std::fprintf(stderr,"verdwijnend vlak %d: ribbe %d (gekozen %d, naar vlak %d) houdt het vlak in stand\n",M,j,int(gekozen[j]),ander);
            heel=heel && goed;
        }
        // Het midden van een ribbe ligt voorbij de naad maar het vlak blijft elders staan: ook deels.
        if (!heel && !deels && eerste && !plan && !over.empty())
            if (auto uit=deels_plan()) return *uit;
        if (!heel && !deels) over.clear();
        for (auto& [i,o]:over) {
            auto& a=rol_van[i];
            a.A0=a.A; a.B0=a.B;
            if (o.zijde==0) { a.L=o.F; a.A=&r.vlakken[o.F]; } else { a.R=o.F; a.B=&r.vlakken[o.F]; }
            if (deels) deels_M.insert(o.M); else weg.insert(o.M);
            if (spoor) std::fprintf(stderr,"verdwijnend vlak %d: rand %d rolt op vlak %d (soort %d)\n",o.M,i,o.F,int(r.vlakken[o.F].d.soort));
        }
    }

    // Hoekpunten: 1 raaklijnketen, 2 bolhoek, 3 loodrecht eindvlak, 4 verstek, 5 schuin eindvlak,
    // 7 knijpende hoek.
    struct Hoek { int soort=0; P c; std::vector<int> gekozen,vrij; int A=-1,B=-1,C=-1,G=-1; double R=0; };
    std::map<int,Hoek> hoeken;
    // Straal van afronding i in hoekpunt v (bij een verloop die van dat einde).
    auto straal_bij=[&](int i,int v) {
        const auto& a=rol_van.at(i);
        if (!a.wet) return a.r;
        return v==r.randen[i].a?a.w0:a.w1;
    };

    // Knijpende hoek: een ribbe in een raaklijnketen waarlangs de bol niet past (het zijvlak B is
    // daar sterker gekromd dan de bol, zoals een hoekafronding met een kleinere straal). De bol rolt
    // langs de buurribbe p tot hij ook het zijvlak van de andere buur q raakt (middelpunt c, raakpunt T
    // op het gedeelde vlak A) en gaat daar verder langs q: op A knijpen beide contactkrommen samen in
    // T. Tussen T en de contactkromme op B (waar de offset van B het offsetvlak van A snijdt, ook al
    // past de bol er niet) sluit een driezijdig vlak: in elk halfvlak door de normaal van A in T de
    // kegelsnede die A in T en B in zijn contactpunt raakt, met het gewicht van de cirkelboog over
    // dezelfde hoek. Langs een cilindrische buurafronding is dat precies haar vlakke doorsnede.
    // Raakt de hoekbol B zelf (B is daar een cilinder of torus met de straal van de bol om een as door
    // het middelpunt, zoals de holle overgang van een profiel met dezelfde straal), dan is het knijpvlak
    // een stuk van die bol en eindigen beide buren op hun doorsnede door het middelpunt.
    struct Knijp { int A=-1,B=-1,p=-1,q=-1,vp=-1,vq=-1; double r=0,sigma=1; bool bol=false; P c,T,nA,P0,Q0; Kromme b;
                   bool drie=false; int naad[2]={-1,-1}; P voetP,voetQ,XP,XQ; };
    std::map<int,Knijp> knijp_van;
    if (!afschuin) {
        auto past=[&](const Afronding& a) {
            for (double t:{.25,.5,.75}) {
                P c=a.start(t);
                const P e=a.g->punt(t),T=a.g->raak(t);
                const double ar=a.straal(t);
                if (!rol(*a.A,*a.B,ar,a.sigma,e,T,c,a.schaal)) {
                    if (spoor) std::fprintf(stderr,"past: t %g rolt niet\n",t);
                    return false;
                }
                // De bol raakt, maar mag het vlak rond zijn raakpunt niet doorsnijden (kromming).
                for (const Vlak* F:{a.A,a.B}) {
                    const auto u=uitwendig(*F,c,e);
                    // Een echt voetpunt: het middelpunt ligt op de normaal (niet op de rand van een lap geklemd).
                    if (norm(kruis(c-u.q,u.n))>1e-7*a.schaal) {
                        if (spoor) std::fprintf(stderr,"past: t %g geen voetpunt (%g) op vlak %s (soort %d)\n",t,norm(kruis(c-u.q,u.n)),F==a.A?"A":"B",int(F->d.soort));
                        return false;
                    }
                    const P t1=een(kruis(u.n,T));
                    for (P d:{t1,t1*-1.,T,T*-1.}) {
                        const P x=uitwendig(*F,u.q+d*(.05*ar),u.q).q;
                        if (norm(x-c)<ar-1e-9*a.schaal) {
                            if (spoor) std::fprintf(stderr,"past: t %g doorsneden (%g) op vlak soort %d\n",t,ar-norm(x-c),int(F->d.soort));
                            return false;
                        }
                    }
                }
            }
            return true;
        };
        std::vector<int> krap;
        for (auto& [i,a]:rol_van) if (r.randen[i].a!=r.randen[i].b && !past(a)) krap.push_back(i);
        if (spoor) std::fprintf(stderr,"knijp: %zu van %zu ribben zonder bol\n",krap.size(),rol_van.size());
        for (int i:krap) {
            auto& e=r.randen[i];
            const auto& a=rol_van[i];
            int buur[2]={-1,-1};
            bool ok=true;
            for (int z=0;z<2 && ok;++z) {
                const int v=z?e.b:e.a;
                int n=0;
                for (int j:bij[v]) if (j!=i && gekozen[j]) { buur[z]=j; ++n; }
                ok=n==1 && std::find(krap.begin(),krap.end(),buur[z])==krap.end() &&
                   dot(raak(i,v,z),raak(buur[z],v,einde(buur[z],v)))<-1+1e-9;
            }
            if (spoor) std::fprintf(stderr,"knijp rand %d: buren %d %d ok %d\n",i,buur[0],buur[1],int(ok));
            if (!ok || buur[0]==buur[1]) continue;
            const auto& p=rol_van[buur[0]];
            const auto& q=rol_van[buur[1]];
            if (straal_bij(buur[0],e.a)!=a.r || straal_bij(buur[1],e.b)!=a.r || p.sigma!=a.sigma || q.sigma!=a.sigma) continue;
            Knijp K;
            for (int f:{a.L,a.R}) if ((f==p.L || f==p.R) && (f==q.L || f==q.R)) K.A=f;
            if (K.A<0) continue;
            K.B=a.L==K.A?a.R:a.L;
            const int SP=p.L==K.A?p.R:p.L,SQ=q.L==K.A?q.R:q.L;
            if (SP==SQ || SP==K.B || SQ==K.B) continue;
            K.p=buur[0]; K.q=buur[1]; K.vp=e.a; K.vq=e.b; K.r=a.r; K.sigma=a.sigma;
            std::array<const Vlak*,3> f{&r.vlakken[K.A],&r.vlakken[SP],&r.vlakken[SQ]};
            const P m=e.k(.5);
            P n3[3];
            for (int j=0;j<3;++j) n3[j]=uitwendig(*f[j],m,m).n;
            if (std::abs(dot(n3[0],kruis(n3[1],n3[2])))<1e-9) continue;
            P c=m+n3[0]*(K.sigma*K.r);
            if (!hoekbol(f,K.r,K.sigma,m,c,std::max(1.,maat))) continue;
            K.c=c;
            const auto vA=uitwendig(r.vlakken[K.A],c,m);
            K.T=vA.q; K.nA=vA.n;
            K.bol=std::abs(afstand_tot(r.vlakken[K.B],c)-K.sigma*K.r)<=1e-9*std::max(1.,maat);
            knijp_van[i]=K;
        }
        for (auto& [i,K]:knijp_van) {
            rol_van.erase(i);
            gekozen[i]=false;
            for (int z=0;z<2;++z) {
                Hoek h;
                const int v=z?K.vq:K.vp;
                for (int j:bij[v]) (gekozen[j]?h.gekozen:h.vrij).push_back(j);
                h.soort=7; h.c=K.c; h.G=i; h.R=K.r;
                hoeken[v]=h;
            }
            if (spoor) std::fprintf(stderr,"knijp rand %d: buren %d %d, A %d B %d, c (%g,%g,%g) T (%g,%g,%g)\n",i,K.p,K.q,K.A,K.B,
                                    K.c.x,K.c.y,K.c.z,K.T.x,K.T.y,K.T.z);
        }
    }
    for (auto& [i,a]:rol_van) for (int v:{r.randen[i].a,r.randen[i].b}) {
        if (hoeken.count(v)) continue;
        Hoek h;
        for (int j:bij[v]) (gekozen[j]?h.gekozen:h.vrij).push_back(j);
        auto zijvlakken=[&](int j) { return std::set<int>{links[j],rechts[j]}; };
        if (h.gekozen.size()==2) {
            int x=h.gekozen[0],y=h.gekozen[1];
            if (dot(raak(x,v,einde(x,v)),raak(y,v,einde(y,v)))<-1+1e-9) h.soort=1;
            else {
                if (h.vrij.size()!=1) throw NietOndersteund("afronden: hoekpunt met twee afrondingen zonder raaklijn en "+
                                                            std::to_string(h.vrij.size())+" andere ribben");
                auto& p=rol_van[x];
                auto& q=rol_van[y];
                if (p.sigma!=q.sigma) throw NietOndersteund("afronden: verstek tussen een bolle en een holle afronding");
                int B=-1,n=0;
                for (int f:{p.L,p.R}) if (f==q.L || f==q.R) { B=f; ++n; }
                eis(n==1,"afronden: verstek zonder één gedeeld vlak");
                h.B=B; h.A=p.L==B?p.R:p.L; h.C=q.L==B?q.R:q.L;
                if (zijvlakken(h.vrij[0])!=std::set<int>{h.A,h.C})
                    throw NietOndersteund("afronden: verstek met een vrije ribbe buiten de twee zijvlakken");
                std::array<const Vlak*,3> f{&r.vlakken[h.A],&r.vlakken[h.B],&r.vlakken[h.C]};
                if (p.r!=q.r) throw NietOndersteund("afronden: verstek tussen afrondingen met verschillende straal");
                h.R=p.r;
                P c=startbol(f,h.R,p.sigma,r.punten[v]);
                eis(hoekbol(f,h.R,p.sigma,r.punten[v],c,std::max(1.,maat)),"afronden: geen bol die de drie vlakken van het verstek raakt");
                h.c=c; h.soort=4;
            }
        } else if (h.gekozen.size()==3 && h.vrij.empty()) {
            std::set<int> vlakken;
            for (int j:h.gekozen) { vlakken.insert(links[j]); vlakken.insert(rechts[j]); }
            eis(vlakken.size()==3,"afronden: hoek van drie afrondingen tussen meer dan drie vlakken");
            double s=rol_van[h.gekozen[0]].sigma;
            for (int j:h.gekozen) if (rol_van[j].sigma!=s) throw NietOndersteund("afronden: gemengde hoek (bol en hol)");
            std::array<const Vlak*,3> f;
            int k=0;
            for (int x:vlakken) f[k++]=&r.vlakken[x];
            // Setback (Varady en Rockwood): bij ongelijke stralen gaat elke afronding vloeiend naar de
            // grootste straal van de hoek, en de hoek sluit met een bol van die straal.
            h.R=0;
            for (int j:h.gekozen) h.R=std::max(h.R,rol_van[j].r);
            P c=startbol(f,h.R,s,r.punten[v]);
            eis(hoekbol(f,h.R,s,r.punten[v],c,std::max(1.,maat)),"afronden: geen bol die de drie vlakken raakt");
            h.soort=2; h.c=c;
        } else if (h.gekozen.size()==1) {
            int i=h.gekozen[0];
            auto& e=r.randen[i];
            if (e.a==e.b) {
                eis(dot(raak(i,v,0),raak(i,v,1))<-1+1e-9,"afronden: gesloten ribbe met een knik");
                h.soort=1;
            } else {
                auto& a=rol_van[i];
                std::set<int> eind;
                for (int j:h.vrij) for (int f:zijvlakken(j)) if (f!=a.L && f!=a.R) eind.insert(f);
                P T=richting(i,einde(i,v));
                if (eind.size()>1) {
                    // Meer vlakken in het hoekpunt: de afronding eindigt op het vlakke vlak
                    // loodrecht op de ribbe (het zijvlak dat er niet aan grenst, krijgt een
                    // nieuwe rand langs dat vlak).
                    std::vector<int> loodrecht;
                    for (int f:eind) {
                        auto& d=r.vlakken[f].d;
                        if (d.soort==Drager::vlak && norm(kruis(d.z,T))<1e-9) loodrecht.push_back(f);
                    }
                    if (loodrecht.size()!=1) throw NietOndersteund("afronden: afronding eindigt tussen "+std::to_string(eind.size())+" vlakken");
                    h.G=loodrecht.front();
                    h.soort=6;
                    hoeken[v]=h;
                    continue;
                }
                if (eind.size()!=1) throw NietOndersteund("afronden: afronding eindigt tussen "+std::to_string(eind.size())+" vlakken");
                h.G=*eind.begin();
                auto& G=r.vlakken[h.G];
                if (G.d.soort==Drager::vlak && norm(kruis(G.d.z,T))<1e-9) h.soort=3;
                else {
                    if (h.vrij.size()!=2) throw NietOndersteund("afronden: schuin eindvlak met "+std::to_string(h.vrij.size())+" vrije ribben");
                    h.soort=5;
                }
            }
        } else throw NietOndersteund("afronden: hoekpunt met "+std::to_string(h.gekozen.size())+
                                     " afrondingen en "+std::to_string(h.vrij.size())+" andere ribben");
        if (h.soort==1) for (int j:h.gekozen) if (straal_bij(j,v)!=straal_bij(h.gekozen[0],v))
            throw NietOndersteund("afronden: raaklijnketen met verschillende stralen");
        // Afschuinen: dezelfde hoeken als de rollende bol, met de koorde als doorsnede (raaklijnketen, bolhoek,
        // loodrecht en schuin eindvlak, verstek). Een eindvlak over een hoekpunt met meer vlakken nog niet.
        if (afschuin && h.soort!=1 && h.soort!=2 && h.soort!=3 && h.soort!=4 && h.soort!=5)
            throw NietOndersteund("afschuinen: afschuining eindigt tussen meer vlakken in één hoekpunt (soort "+
                                  std::to_string(h.soort)+")");
        hoeken[v]=h;
    }

    // Een schuin eindvlak op een vlakke B-splinelap (een regelvlak tussen twee evenwijdige lijnen, het
    // sluitvlak van een lappenlichaam): de snede met de afronding kan voorbij de rand van de lap lopen,
    // en een lap houdt daar op. Zo'n lap is een vlak; reken verder met het vlak als drager.
    {
        Romp r2;
        bool vlakker=false;
        for (auto& [v,h]:hoeken) if (h.soort==5 && h.G>=0) {
            const Drager& d=(vlakker?r2:r).vlakken[h.G].d;
            if (d.soort!=Drager::spline) continue;
            auto j=d.lap(.5,.5);
            P n=kruis(j.du,j.dv);
            if (!(norm(n)>0)) continue;
            n=een(n);
            bool plat=true;
            for (auto& rij:d.lap.p) for (P p:rij) plat=plat && std::abs(dot(p-j.p,n))<=1e-12*std::max(1.,maat);
            if (!plat) continue;
            if (!vlakker) { r2=r; vlakker=true; }
            Drager e;
            e.soort=Drager::vlak; e.o=j.p; e.z=n; e.x=een(j.du);
            r2.vlakken[h.G].d=e;
            if (spoor) std::fprintf(stderr,"eindvlak %d: vlakke lap als vlak\n",h.G);
        }
        if (vlakker) return bewerk(r2,keuzes,maat_in,afschuin,eerste,plan,verloop);
    }
    // Overgangszones: een afronding die in een bolhoek met grotere straal eindigt, gaat over een
    // lengte 4 |R - r| voor het dwarsvlak van het hoekmiddelpunt vloeiend naar die straal (de
    // helling van de straal blijft onder 0,8).
    for (auto& [i,a]:rol_van) for (int z=0;z<2;++z) {
        int v=z==0?r.randen[i].a:r.randen[i].b;
        auto& h=hoeken[v];
        if (h.soort!=2 || h.R==a.r) continue;
        eis(r.randen[i].a!=r.randen[i].b,"afronden: setback op een gesloten ribbe");
        auto f=[&](double t) { return dot(a.g->raak(t),h.c-a.g->punt(t)); };
        double tc;
        if (!wortel(f,double(z),1e-6,tc,1e-13*a.schaal)) throw NietOndersteund("afronden: setback: dwarsvlak van de hoekbol niet gevonden");
        const double snel=norm(a.g->punt(tc+1e-4)-a.g->punt(tc-1e-4))/2e-4;
        const double dt=4*std::abs(h.R-a.r)/snel;
        a.hoek[z]=h.R;
        a.zone[z][0]=z?tc-dt:tc+dt; a.zone[z][1]=tc;
    }
    for (auto& [i,a]:rol_van) if (a.hoek[0]>0 && a.hoek[1]>0)
        eis(a.zone[0][0]<a.zone[1][0],"afronden: setbacks overlappen op een korte ribbe");
    for (auto& [i,a]:rol_van) for (int z=0;z<2;++z) if (a.hoek[z]>0) {
        double t0=std::min(a.zone[z][0],a.zone[z][1]),t1=std::max(a.zone[z][0],a.zone[z][1]);
        eis(t0>-1e-9 && t1<1+1e-9,"afronden: setback langer dan de ribbe");
    }
    if (eerste) {
        // Het overgangsstuk wordt een eigen vlak: de ribbe wordt gesplitst waar de zone begint, zodat
        // het deel met vaste straal een exacte cilinder of torus blijft en het overgangsvlak een lap
        // met weinig knopen (een lap over de hele ribbe vraagt honderden knopen). Dan opnieuw, met
        // elke gekozen ribbe als punt.
        std::vector<P> knip;
        for (auto& [i,a]:rol_van) for (int z=0;z<2;++z) if (a.hoek[z]>0) {
            double t=a.zone[z][0];
            if (t>1e-9 && t<1-1e-9) knip.push_back(a.g->punt(t));
        }
        if (!knip.empty()) {
            std::vector<Keuze> k2;
            for (auto& [i,a]:rol_van) {
                const auto& e=r.randen[i];
                double t=.5;
                for (double kand:{.5,.37,.63,.21,.79}) {
                    bool vrij=true;
                    for (P q:knip) vrij=vrij && norm(e.k(kand)-q)>1e-3*std::max(1.,maat);
                    if (vrij) { t=kand; break; }
                }
                P q=e.k(t);
                k2.push_back({q,q,true,afschuin?0.:a.r});
            }
            return bewerk(splits(r,knip),k2,maat_in,afschuin,false,nullptr,verloop);
        }
    }

    std::set<std::pair<int,int>> eind_open;
    // Ruggengraat: warme monsters en de grenzen in de hoekpunten.
    for (auto& [i,a]:rol_van) {
        auto& e=r.randen[i];
        int spannen=0;
        for (std::size_t j=1;j<e.k.k.size();++j) if (e.k.k[j]>e.k.k[j-1]) ++spannen;
        const int n=std::clamp(32*spannen,32,512);
        for (int j=0;j<=n;++j) {
            double t=double(j)/n;
            P c=a.start(t);
            P p=a.g->punt(t),T=a.g->raak(t);
            if (!rol(*a.A,*a.B,a.straal(t),a.sigma,p,T,c,a.schaal)) {
                if (spoor) {
                    auto x=uitwendig(*a.A,c,p),y=uitwendig(*a.B,c,p);
                    std::fprintf(stderr,"ruggengraat rand %d t %g: geen bol, p (%g,%g,%g) c (%g,%g,%g) fA %g fB %g warm %zu\n",i,t,p.x,p.y,p.z,c.x,c.y,c.z,
                                 dot(c-x.q,x.n)-a.sigma*a.straal(t),dot(c-y.q,y.n)-a.sigma*a.straal(t),a.warm.size());
                }
                // Geen bol in dit monster (een stuk langs een verdwijnend vlak reikt voorbij zijn volgende
                // vlak): het monster valt weg; wie de bol daar toch nodig heeft, weigert zelf (mid).
                if (a.warm.empty()) continue;
                c=a.warm.back().second;
                if (!rol(*a.A,*a.B,a.straal(t),a.sigma,p,T,c,a.schaal)) continue;
            }
            a.warm.push_back({t,c});
        }
        eis(!a.warm.empty(),"afronden: geen bol die beide vlakken raakt");
        for (int z=0;z<2;++z) {
            int v=z==0?e.a:e.b;
            auto& h=hoeken[v];
            a.T[z]=z;
            if (!a.g->glad.p.empty()) {
                // De gladde gids gaat op zijn pasfout na door het hoekpunt: het dwarsvlak erdoor.
                P hp=r.punten[v];
                auto f=[&](double t) { return dot(a.g->raak(t),hp-a.g->punt(t)); };
                double t;
                if (wortel(f,double(z),1e-6,t,1e-13*a.schaal)) a.T[z]=t;
            }
            const double t_hoek=a.T[z];
            if (h.soort==2 || h.soort==4 || h.soort==7) {
                // Het dwarsvlak door het hoekmiddelpunt.
                auto f=[&](double t) { return dot(a.g->raak(t),h.c-a.g->punt(t)); };
                double t;
                if (!wortel(f,double(z),1e-6,t,1e-13*a.schaal)) {
                    // Insluiten en halveren rond het hoekpunt.
                    double lo=z-.5,hi=z+.5,best=geen;
                    const int M=200;
                    double tp=lo,fp=f(tp);
                    for (int k=1;k<=M;++k) {
                        double tq=lo+(hi-lo)*k/M,fq=f(tq);
                        if (std::isfinite(fp) && std::isfinite(fq) && (fp<0)!=(fq<0)) {
                            double x0=tp,x1=tq,f0=fp;
                            for (int it=0;it<200 && x1-x0>1e-16;++it) {
                                double xm=(x0+x1)/2,fm=f(xm);
                                if ((fm<0)==(f0<0)) { x0=xm; f0=fm; } else x1=xm;
                            }
                            double x=(x0+x1)/2;
                            if (!std::isfinite(best) || std::abs(x-z)<std::abs(best-z)) best=x;
                        }
                        tp=tq; fp=fq;
                    }
                    if (spoor) {
                        std::fprintf(stderr,"hoekbol %d (soort %d) rand %d: halveren t %g f %g, hoek (%g,%g,%g), ribbe (%g,%g,%g)-(%g,%g,%g) g%d n%zu\n",v,h.soort,i,best,
                                     std::isfinite(best)?f(best):geen,h.c.x,h.c.y,h.c.z,e.k(0).x,e.k(0).y,e.k(0).z,e.k(1).x,e.k(1).y,e.k(1).z,e.k.g,e.k.p.size());
                        for (double s:{-.02,-.01,-.001,-1e-6,0.,1e-6,.001,.01,.02}) {
                            P q=a.g->punt(z+s),T=a.g->raak(z+s);
                            std::fprintf(stderr,"   t %g f %g p (%g,%g,%g) T (%g,%g,%g)\n",z+s,f(z+s),q.x,q.y,q.z,T.x,T.y,T.z);
                        }
                    }
                    eis(std::isfinite(best) && std::abs(f(best))<1e-10*a.schaal,"afronden: hoekbol niet op de ruggengraat");
                    t=best;
                }
                a.T[z]=t;
                P c=a.mid(t);
                if (spoor && !(norm(c-h.c)<1e-8*a.schaal))
                    std::fprintf(stderr,"hoekbol %d (soort %d) rand %d t %g: bol (%g,%g,%g) hoek (%g,%g,%g) verschil %g\n",v,h.soort,i,t,
                                 c.x,c.y,c.z,h.c.x,h.c.y,h.c.z,norm(c-h.c));
                eis(norm(c-h.c)<1e-8*a.schaal,"afronden: hoekbol niet op de ruggengraat");
            }
            P c=h.c;
            // Geen bol in het eind van een stuk langs een verdwijnend vlak: het stuk eindigt eerder, in de
            // wisselbol (zie verder); blijft het eind open, dan weigert de afronding.
            if (h.soort!=2 && !a.mid(a.T[z],c)) {
                if (!plan) a.mid(a.T[z]);
                eind_open.insert({i,z});
                continue;
            }
            P p=a.g->punt(a.T[z]);
            a.tz[z][0]=a.tz[z][1]=a.T[z];
            a.pz[z][0]=uitwendig(*a.A,c,p).q;
            a.pz[z][1]=uitwendig(*a.B,c,p).q;
            if (h.soort==7) {
                // Op het gedeelde vlak tot het knijppunt, op het zijvlak tot het hoekpunt.
                auto& K=knijp_van[h.G];
                const int sA=a.L==K.A?0:1;
                (i==K.p?K.voetP:K.voetQ)=a.pz[z][1-sA];
                if (!K.bol) {
                    const P cv=a.mid(t_hoek),pv=a.g->punt(t_hoek);
                    a.tz[z][1-sA]=t_hoek;
                    a.pz[z][1-sA]=uitwendig(sA==0?*a.B:*a.A,cv,pv).q;
                }
                a.pz[z][sA]=K.T;
                (i==K.p?K.P0:K.Q0)=a.pz[z][1-sA];
            }
        }
        if (e.a==e.b) { a.pz[1][0]=a.pz[0][0]; a.pz[1][1]=a.pz[0][1]; }
    }

    // Knijpende hoek naast leunende wanden: staat de naad tussen het zijvlak van een buur en B niet in het
    // dwarsvlak door het hoekpunt, dan ligt het contactpunt van de buur in het hoekpunt (P0, Q0) naast de
    // naad, en de vlakke doorsnede van een buur die geen cilinder is, is geen kegelsnede. Dan eindigen beide
    // buren in het dwarsvlak door het hoekmiddelpunt (hun eindboog, een cirkel door T) en loopt het
    // knijpvlak in drie stukken rond: over het zijvlak van p tot de naad, over B van naad tot naad en over
    // het zijvlak van q. Op de zijvlakken is zijn contactkromme die van de buur, voorbij het hoekmiddelpunt.
    for (auto& [i,K]:knijp_van) if (!K.bol) {
        const double sch=std::max(1.,maat);
        // Ook als een buur geen cilinder is (zijn ruggengraat is geen rechte): zijn vlakke doorsnede is dan
        // geen kegelsnede, zijn eindboog wel een cirkel.
        bool scheef=false,naden=true;
        for (int z=0;z<2;++z) {
            const int j=z?K.q:K.p,v=z?K.vq:K.vp;
            const auto& a=rol_van[j];
            const int S=a.L==K.A?a.R:a.L;
            if (a.warm.size()>=2) {
                const P c0=a.warm.front().second,l=een(a.warm.back().second-c0);
                for (auto& [t,c]:a.warm) if (norm(kruis(c-c0,l))>1e-9*sch) scheef=true;
            }
            for (int e2:bij[v]) if (!gekozen[e2] && e2!=i && std::set<int>{links[e2],rechts[e2]}==std::set<int>{S,K.B}) K.naad[z]=e2;
            if (K.naad[z]<0) { naden=false; continue; }
            const auto& k=r.randen[K.naad[z]].k;
            const P x=z?K.Q0:K.P0;
            if (norm(k(dichtst(k,x))-x)>1e-9*sch) scheef=true;
        }
        if (!scheef || !naden) continue;
        K.drie=true;
        for (int z=0;z<2;++z) {
            const int j=z?K.q:K.p,v=z?K.vq:K.vp,ze=einde(j,v);
            auto& a=rol_van[j];
            const int sA=a.L==K.A?0:1;
            const Vlak& fS=r.vlakken[sA==0?a.R:a.L];
            a.tz[ze][1-sA]=a.T[ze];
            a.pz[ze][1-sA]=z?K.voetQ:K.voetP;
            (z?K.Q0:K.P0)=a.pz[ze][1-sA];
            // Waar de naad het offsetvlak van A snijdt: daar raakt de bol van de buur het zijvlak in de naad.
            const auto& k=r.randen[K.naad[z]].k;
            const double t0=r.randen[K.naad[z]].a==v?0.:1.;
            auto f=[&](double t) {
                const P x=k(t);
                const auto n=uitwendig(fS,x,x);
                return afstand_tot(r.vlakken[K.A],x+n.n*(K.sigma*K.r))-K.sigma*K.r;
            };
            const int M=400;
            double lo=t0,flo=f(lo),hi=geen;
            for (int m=1;m<=M;++m) {
                const double t=t0+(1-2*t0)*m/M,ft=f(t);
                if (std::isfinite(flo) && std::isfinite(ft) && (flo<0)!=(ft<0)) { hi=t; break; }
                lo=t; flo=ft;
            }
            if (!std::isfinite(hi)) throw NietOndersteund("afronden: knijpende hoek: de naad bereikt de bol van de buur niet");
            for (int m=0;m<100;++m) {
                const double t=(lo+hi)/2,ft=f(t);
                if ((ft<0)==(flo<0)) { lo=t; flo=ft; } else hi=t;
            }
            (z?K.XQ:K.XP)=k((lo+hi)/2);
        }
        if (spoor) std::fprintf(stderr,"knijp rand %d in drie stukken: P0 (%g,%g,%g) XP (%g,%g,%g) XQ (%g,%g,%g) Q0 (%g,%g,%g)\n",i,
                                K.P0.x,K.P0.y,K.P0.z,K.XP.x,K.XP.y,K.XP.z,K.XQ.x,K.XQ.y,K.XQ.z,K.Q0.x,K.Q0.y,K.Q0.z);
    }

    // Raaklijnketen: twee afrondingen sluiten aan waar hun ruggengraten elkaar raken. Bij een
    // zijvlak loodrecht op het gedeelde vlak is dat het dwarsvlak door het hoekpunt; staat het
    // schuin (lossing) en is het buurvlak gebogen, dan ligt het raakpunt er iets naast en hield de
    // keten anders een spleet. Het raakpunt: waar de bol van b het zijvlak van a raakt, dus waar de
    // afstand van zijn middelpunt tot dat zijvlak minimaal is (een enkelvoudige wortel van de
    // afgeleide); daarna het dwarsvlak van a door dat middelpunt.
    for (auto& [v,h]:hoeken) if (h.soort==1 && h.gekozen.size()==2) {
        auto& a=rol_van[h.gekozen[0]];
        auto& b=rol_van[h.gekozen[1]];
        if (a.variabel() || b.variabel() || a.rand==b.rand) continue;
        const int za=einde(a.rand,v),zb=einde(b.rand,v);
        if (plan && ((over.count(a.rand) && over.count(b.rand)) || (plan->deels && over.count(a.rand)!=over.count(b.rand)))) {
            // Wissel van het volgende vlak: beide stukken eindigen in het dwarsvlak van de wisselbol.
            const P* bol=nullptr;
            for (auto& c:plan->bollen) {
                bool raakt=norm(c-r.punten[v])<8*a.r;
                for (const Vlak* F:{a.A,a.B,b.A,b.B}) raakt=raakt && std::abs(afstand_tot(*F,c)-a.sigma*a.r)<1e-8*a.schaal;
                if (raakt) { bol=&c; break; }
            }
            if (bol) {
                for (auto* x:{&a,&b}) {
                    const int z=x==&a?za:zb;
                    auto f=[&](double t) { return dot(x->g->raak(t),*bol-x->g->punt(t)); };
                    double t;
                    eis(wortel(f,double(z),1e-6,t,1e-13*x->schaal),"afronden: overgang naar het volgende vlak niet op de ruggengraat");
                    const P c=x->mid(t),p=x->g->punt(t);
                    eis(norm(c-*bol)<1e-8*x->schaal,"afronden: overgang naar het volgende vlak niet op de ruggengraat");
                    eind_open.erase({x->rand,z});
                    x->T[z]=t;
                    x->tz[z][0]=x->tz[z][1]=t;
                    x->pz[z][0]=uitwendig(*x->A,c,p).q;
                    x->pz[z][1]=uitwendig(*x->B,c,p).q;
                }
                // Dezelfde bol: dezelfde contactpunten (op het gedeelde vlak en op de naad).
                // Een stuk dat gewoon op M rolt (deels verdwijnend vlak): de zijde van M.
                auto kant=[&](const Afronding& x,const Afronding& y) { return over.count(x.rand)?over[x.rand].zijde:(x.L==over[y.rand].M?0:1); };
                const int sa=kant(a,b),sb=kant(b,a);
                b.pz[zb][sb]=a.pz[za][sa];
                b.pz[zb][1-sb]=a.pz[za][1-sa];
                if (spoor) std::fprintf(stderr,"wissel %d: randen %d %d, T %g en %g\n",v,a.rand,b.rand,a.T[za],b.T[zb]);
                continue;
            }
        }
        int gedeeld=-1;
        for (int x:{a.L,a.R}) if (x==b.L || x==b.R) gedeeld=x;
        if (gedeeld<0) continue;
        const int SA=a.L==gedeeld?a.R:a.L,SB=b.L==gedeeld?b.R:b.L;
        if (SA==SB) continue;
        // Twee stukken van één glad splinevlak met een rechte naad (regellijn): beide afrondingen
        // eindigen waar hun contactkromme de naad kruist (daar raakt dezelfde bol beide stukken).
        if (r.vlakken[SA].d.soort==Drager::spline && r.vlakken[SB].d.soort==Drager::spline) {
            if (h.vrij.size()!=1) continue;
            const auto& naad=r.randen[h.vrij[0]].k;
            const P n0=naad(0),n1=naad(1);
            if (!(norm(n1-n0)>0) || herken({n0,naad(.25),naad(.5),naad(.75),n1},1e-9*a.schaal).soort!=1) continue;
            const P sd=een(n1-n0);
            auto snede=[&](Afronding& x,int z,int S,double& t)->bool {
                const int kant=x.L==S?0:1;
                auto phi=[&](double tt)->double {
                    P c;
                    if (!x.mid(tt,c)) return geen;
                    const P p=x.g->punt(tt);
                    const auto u=uitwendig(kant==0?*x.A:*x.B,c,p);
                    const P m=een(kruis(sd,u.n));
                    return dot(u.q-n0,m);
                };
                double t1=x.T[z],t2=x.T[z]+(z==0?.01:-.01),f1=phi(t1),f2=phi(t2);
                for (int it=0;it<60;++it) {
                    if (!std::isfinite(f1) || !std::isfinite(f2) || !(std::abs(f2-f1)>0)) break;
                    const double t3=t2-f2*(t2-t1)/(f2-f1);
                    if (!std::isfinite(t3) || std::abs(t3-x.T[z])>.2) {
                        // Op het plateau van de ruis (f1 en f2 verschillen alleen in de laatste bits)
                        // schiet de secant weg; ligt f2 dan al binnen de grens, dan is dat de wortel.
                        if (std::abs(f2)<1e-9*x.schaal) break;
                        return false;
                    }
                    t1=t2; f1=f2; t2=t3; f2=phi(t2);
                    if (std::abs(t2-t1)<1e-15) break;
                }
                if (!(std::abs(f2)<1e-9*x.schaal)) return false;
                t=t2;
                return true;
            };
            double ta,tb;
            if (!snede(a,za,SA,ta) || !snede(b,zb,SB,tb)) continue;
            if (spoor) std::fprintf(stderr,"naad %d: randen %d %d, T %g -> %g en %g -> %g\n",v,a.rand,b.rand,a.T[za],ta,b.T[zb],tb);
            a.T[za]=ta; b.T[zb]=tb;
            for (auto* x:{&a,&b}) {
                const int z=x==&a?za:zb;
                P c=x->mid(x->T[z]),p=x->g->punt(x->T[z]);
                x->tz[z][0]=x->tz[z][1]=x->T[z];
                x->pz[z][0]=uitwendig(*x->A,c,p).q;
                x->pz[z][1]=uitwendig(*x->B,c,p).q;
            }
            const int ga=a.L==gedeeld?0:1,gb=b.L==gedeeld?0:1;
            b.pz[zb][gb]=a.pz[za][ga];
            b.pz[zb][1-gb]=a.pz[za][1-ga];
            continue;
        }
        P c0;
        if (!a.mid(a.T[za],c0)) continue;
        P cb0;
        if (!b.mid(b.T[zb],cb0)) continue;
        const double voor=norm(c0-cb0);
        if (!(voor>1e-12*a.schaal)) continue;
        const double hd=1e-5;
        auto helling=[&](double t)->double {
            P p,q;
            if (!b.mid(t-hd,p) || !b.mid(t+hd,q)) return geen;
            P m;
            if (!b.mid(t,m)) return geen;
            const auto n=uitwendig(r.vlakken[SA],m,m).n;
            return dot(n,(q-p)*(1/(2*hd)));
        };
        // Secant op de helling vanaf het hoekpunt.
        double t1=b.T[zb],t2=b.T[zb]+(zb==0?.01:-.01),g1=helling(t1),g2=helling(t2);
        bool ok=std::isfinite(g1) && std::isfinite(g2);
        for (int it=0;ok && it<60;++it) {
            if (!(std::abs(g2-g1)>0)) break;
            const double t3=t2-g2*(t2-t1)/(g2-g1);
            if (!std::isfinite(t3) || std::abs(t3-b.T[zb])>.3) { ok=false; break; }
            t1=t2; g1=g2; t2=t3; g2=helling(t2);
            if (!std::isfinite(g2)) { ok=false; break; }
            if (std::abs(t2-t1)<1e-15) break;
        }
        if (!ok) continue;
        const double tb=t2;
        P cb;
        if (!b.mid(tb,cb)) continue;
        // Dwarsvlak van a door cb: Newton op (c_a(t) - cb).c_a'(t) = 0.
        double ta=a.T[za];
        for (int it=0;it<40;++it) {
            P p,q,m;
            if (!a.mid(ta-hd,p) || !a.mid(ta+hd,q) || !a.mid(ta,m)) { ok=false; break; }
            const P v1=(q-p)*(1/(2*hd)),v2=(q-m*2.+p)*(1/(hd*hd));
            const double g=dot(m-cb,v1),gp=dot(v1,v1)+dot(m-cb,v2);
            if (!(std::abs(gp)>0)) break;
            const double st=-g/gp;
            ta+=std::clamp(st,-.05,.05);
            if (std::abs(st)<1e-15) break;
        }
        P ca;
        if (!ok || !a.mid(ta,ca)) continue;
        const double na=norm(ca-cb);
        if (spoor) std::fprintf(stderr,"keten %d: randen %d %d (vlakken %d %d %d) afstand %g -> %g, T %g -> %g en %g -> %g\n",v,a.rand,b.rand,gedeeld,SA,SB,voor,na,
                                a.T[za],ta,b.T[zb],tb);
        // Alleen een kleine verschuiving (binnen de straal) is een raakpunt van dezelfde keten.
        if (!(na<=1e-9*a.schaal) || !(na<voor) || norm(ca-c0)>a.r || norm(cb-cb0)>b.r) continue;
        a.T[za]=ta; b.T[zb]=tb;
        for (auto* x:{&a,&b}) {
            const int z=x==&a?za:zb;
            P c=x->mid(x->T[z]),p=x->g->punt(x->T[z]);
            x->tz[z][0]=x->tz[z][1]=x->T[z];
            x->pz[z][0]=uitwendig(*x->A,c,p).q;
            x->pz[z][1]=uitwendig(*x->B,c,p).q;
        }
        // Dezelfde bol: dezelfde contactpunten (op afrondingsruis na).
        const int ga=a.L==gedeeld?0:1,gb=b.L==gedeeld?0:1;
        b.pz[zb][gb]=a.pz[za][ga];
        b.pz[zb][1-gb]=a.pz[za][1-ga];
    }
    eis(eind_open.empty(),"afronden: geen bol die beide vlakken raakt");

    // Raaklijnketen over een gladde naad die schuin in de keten aankomt (twee benaderde dragers die
    // elkaar raken): waar de ruggengraten elkaar raken is dan slecht bepaald en het contact komt naast
    // de naad uit. Alleen dan: de wisselbol is de bol die het zijvlak in een punt van de naad raakt en
    // ook het gedeelde vlak (een enkelvoudige wortel langs de naad); beide stukken eindigen in zijn
    // dwarsvlak en de naad eindigt in dat punt.
    if (!afschuin) for (auto& [v,h]:hoeken) if (h.soort==1 && h.gekozen.size()==2 && h.vrij.size()==1) {
        auto& a=rol_van[h.gekozen[0]];
        auto& b=rol_van[h.gekozen[1]];
        if (a.variabel() || b.variabel() || a.rand==b.rand) continue;
        const int j=h.vrij[0];
        const auto& nk=r.randen[j].k;
        if (r.randen[j].a==r.randen[j].b) continue;
        const int za=einde(a.rand,v),zb=einde(b.rand,v);
        int gedeeld=-1;
        for (int x:{a.L,a.R}) if (x==b.L || x==b.R) gedeeld=x;
        if (gedeeld<0) continue;
        const int SA=a.L==gedeeld?a.R:a.L,SB=b.L==gedeeld?b.R:b.L;
        if (SA==SB || !((links[j]==SA && rechts[j]==SB) || (links[j]==SB && rechts[j]==SA))) continue;
        {
            const P p=nk(.5);
            if (!(norm(kruis(normaal(SA,p),normaal(SB,p)))<1e-6)) continue;
        }
        const double eps=1e-7*std::max(1.,maat);
        bool raakt=false;
        for (auto* x:{&a,&b}) {
            const int z=x==&a?za:zb;
            for (int s=0;s<2;++s) { const P q=x->pz[z][s]; raakt=raakt || norm(nk(dichtst(nk,q))-q)<=eps; }
        }
        if (raakt) continue;
        const bool om=r.randen[j].b==v;
        auto plaats=[&](double u) { return om?1-u:u; };
        auto midden=[&](double u) { const P x=nk(plaats(u)); return x+normaal(SA,x)*(a.sigma*a.r); };
        auto g=[&](double u) { return afstand_tot(r.vlakken[gedeeld],midden(u))-a.sigma*a.r; };
        const int N=256;
        double up=0,gp=g(0),wortel_u=-1;
        for (int n=1;n<=N && wortel_u<0;++n) {
            const double uq=double(n)/N,gq=g(uq);
            if (std::isfinite(gp) && std::isfinite(gq) && (gp<0)!=(gq<0)) {
                double lo=up,hi=uq,flo=gp;
                for (int it=0;it<200 && hi-lo>1e-16;++it) {
                    const double mm=(lo+hi)/2,fm=g(mm);
                    if ((fm<0)==(flo<0)) { lo=mm; flo=fm; } else hi=mm;
                }
                wortel_u=(lo+hi)/2;
            }
            up=uq; gp=gq;
        }
        if (wortel_u<0) continue;
        const P cs=midden(wortel_u),xs=nk(plaats(wortel_u));
        double tn[2];
        P cn[2];
        bool ok=true;
        for (auto* x:{&a,&b}) {
            const int z=x==&a?za:zb,w=x==&a?0:1;
            auto f=[&](double t) { return dot(x->g->raak(t),cs-x->g->punt(t)); };
            ok=ok && wortel(f,x->T[z],1e-6,tn[w],1e-13*x->schaal) && x->mid(tn[w],cn[w]) && norm(cn[w]-cs)<1e-6*x->schaal &&
               norm(cs-r.punten[v])<8*x->r;
        }
        if (spoor) std::fprintf(stderr,"naadwissel %d: randen %d %d naad %d u %g ok %d\n",v,a.rand,b.rand,j,wortel_u,int(ok));
        if (!ok) continue;
        for (auto* x:{&a,&b}) {
            const int z=x==&a?za:zb,w=x==&a?0:1,sg=x->L==gedeeld?0:1;
            x->T[z]=tn[w];
            x->tz[z][0]=x->tz[z][1]=tn[w];
            x->pz[z][sg]=uitwendig(r.vlakken[gedeeld],cs,cs).q;
            x->pz[z][1-sg]=xs;
        }
    }

    std::vector<Las> lassen;
    std::map<std::pair<int,int>,P> eind_vrij; // (ribbe, hoekpunt) -> nieuw eindpunt
    auto vlak_id=[&](int i) { return nf+i; };
    auto bol_id=[&](int v) { return nf+nr+v; };

    // Verstek: twee afrondingen op een gedeeld vlak B, vrije ribbe tussen A en C.
    for (auto& [v,h]:hoeken) if (h.soort==4) {
        auto& a=rol_van[h.gekozen[0]];
        auto& b=rol_van[h.gekozen[1]];
        int z1=einde(a.rand,v),z2=einde(b.rand,v);
        int sB1=a.L==h.B?0:1,sA1=1-sB1,sB2=b.L==h.B?0:1,sC2=1-sB2;
        double t1s=a.T[z1],t2s=b.T[z2];
        P voetB=uitwendig(r.vlakken[h.B],h.c,h.c).q;
        double t2gok=t2s,s2=sB2;
        std::map<double,double> t2bij{{0.,t2s}}; // t2 langs het verstek, als beginwaarde
        auto binnen=[&](double s) { return (s-sB2)*(sC2-sB2)>0; };
        Spoor m;
        // Een flauw verstek (de ribben maken in het hoekpunt een kleine hoek, zoals op de knik tussen twee
        // wanden die elkaar onder enkele graden snijden): beide afrondingen snijden elkaar dan onder die
        // hoek en een fout in de wortel telt in het snijpunt met 1 / sin(hoek). De wortels evenredig
        // nauwkeuriger, zodat de snijlijn binnen dezelfde grens blijft.
        const double flauw=norm(kruis(raak(a.rand,v,z1),raak(b.rand,v,z2)));
        const double scherpte=flauw<0.25?std::max(flauw*flauw,1e-3):1.;
        if (spoor && scherpte<1) std::fprintf(stderr,"verstek %d: flauw, sin %g\n",v,flauw);
        m.tol=1e-12*a.schaal*scherpte; m.dt=1e-7;
        m.h=[&](double sig,double t1) {
            P x;
            try { x=a.punt(t1,sB1+(sA1-sB1)*sig); } catch (const NietOndersteund&) { return geen; }
            double t2,d;
            if (!projecteer(b,x,Spoor::schat(t2bij,sig),t2,s2,d)) return geen;
            t2gok=t2;
            return d;
        };
        m.geldig=[&](double) { return binnen(s2); };
        m.t[0]=t1s;
        const double sig0=1./16,W=a.breedte(t1s);
        double t10;
        eis(zoek(m,sig0,t1s-W,t1s+W,t1s,t10),"afronden: verstek zonder snijlijn");
        t2bij[sig0]=t2gok;
        // Volg tot het contact met A (sig = 1) of tot de boog van b zijn C-contact bereikt.
        double sigQ=1,vorig=sig0;
        bool opC=false;
        auto voorbijC=[&](double s) { return (s-sC2)*(sB2-sC2)<=0; };
        for (int k=1;;++k) {
            double sig=std::min(1.,sig0+k/32.);
            double t1;
            bool ok=wortel([&](double x) { return m.h(sig,x); },m.gok(sig),m.dt,t1,m.tol);
            eis(ok && (binnen(s2) || voorbijC(s2)),"afronden: verstek niet te volgen");
            if (voorbijC(s2)) {
                double lo=vorig,hi=sig;
                for (int it=0;it<100 && hi-lo>1e-15;++it) {
                    double mm=(lo+hi)/2,tm;
                    eis(wortel([&](double x) { return m.h(mm,x); },m.gok(mm),m.dt,tm,m.tol),"afronden: verstek niet te volgen");
                    if (voorbijC(s2)) hi=mm; else { lo=mm; m.t[mm]=tm; t2bij[mm]=t2gok; }
                }
                sigQ=lo; opC=true;
                break;
            }
            m.t[sig]=t1;
            t2bij[sig]=t2gok;
            vorig=sig;
            if (sig>=1) break;
        }
        // Q en zijn plaats op b.
        double t1Q=m.t.count(sigQ)?m.t[sigQ]:m.bij(sigQ);
        m.h(sigQ,t1Q);
        P Q=a.punt(t1Q,sB1+(sA1-sB1)*sigQ);
        double t2Q,s2Q,dQ;
        eis(projecteer(b,Q,t2gok,t2Q,s2Q,dQ),"afronden: verstek niet te projecteren");
        double fout=0;
        auto geldig_m=m.geldig;
        m.geldig=[&](double) { return binnen(s2) || std::abs(s2-sC2)<1e-6; };
        // Afstand tot een afschuining (koorde in het dwarsvlak), vanaf t0.
        auto tot=[&](const Afronding& x,double t0,P q)->double {
            double tq,sq,dq;
            if (!projecteer(x,q,t0,tq,sq,dq)) return geen;
            return dq;
        };
        // Twee afschuiningen snijden elkaar in een vlakke kromme als een van beide een vlak is: exact (lijn of
        // kegelsnede); anders, en bij afrondingen, de pasvorm.
        auto snijlijn=[&](const std::function<P(double)>& f,P begin,P eind,const std::function<double(P)>& res) {
            Kromme k;
            double fk=0;
            if (afschuin && vlakke_snede(f,begin,eind,res,1e-10*a.schaal,std::max(grens,1e-9*a.schaal),k,fk)) { fout=fk; return k; }
            return pas_kromme(f,grens,begin,eind,fout);
        };
        Kromme M=snijlijn([&](double u) {
            double sig=u*sigQ;
            if (u<=0) return voetB;
            double t1=m.t.count(sig)?m.t[sig]:m.bij(sig);
            return a.punt(t1,sB1+(sA1-sB1)*sig);
        },voetB,Q,[&](P x) { return std::max(std::abs(tot(a,t1s,x)),std::abs(tot(b,t2s,x))); });
        afwijking=std::max(afwijking,fout);
        lassen.push_back({M,vlak_id(a.rand),vlak_id(b.rand)});
        // Van Q langs het andere zijvlak naar de vrije ribbe.
        P X=Q;
        double tX=opC?t1Q:t2Q;
        if (!opC) {
            // Op A: snijlijn van b met A, van s2Q naar sC2.
            auto& fA=r.vlakken[h.A];
            Spoor n;
            n.tol=1e-12*a.schaal*scherpte; n.dt=1e-7;
            n.h=[&](double s,double t2) {
                try { return afstand_tot(fA,b.punt(t2,s2Q+(sC2-s2Q)*s)); } catch (const NietOndersteund&) { return geen; }
            };
            n.geldig=[](double) { return true; };
            n.t[0]=t2Q;
            for (int k=1;k<=32;++k) n.bij(k/32.);
            tX=n.t[1.];
            X=b.punt(tX,sC2);
            if (norm(X-Q)>tol*10) {
                Kromme N=snijlijn([&](double u) {
                    if (u<=0) return Q;
                    double t2=n.t.count(u)?n.t[u]:n.bij(u);
                    return b.punt(t2,s2Q+(sC2-s2Q)*u);
                },Q,X,[&](P x) { return std::max(std::abs(afstand_tot(fA,x)),std::abs(tot(b,t2Q,x))); });
                afwijking=std::max(afwijking,fout);
                lassen.push_back({N,vlak_id(b.rand),h.A});
            } else X=Q;
            a.tz[z1][sA1]=t1Q; a.pz[z1][sA1]=Q;
            b.tz[z2][sC2]=tX; b.pz[z2][sC2]=X;
        } else {
            // Op C: snijlijn van a met C, van sigQ naar het A-contact.
            auto& fC=r.vlakken[h.C];
            double s1Q=sB1+(sA1-sB1)*sigQ;
            Spoor n;
            n.tol=1e-12*a.schaal*scherpte; n.dt=1e-7;
            n.h=[&](double s,double t1) {
                try { return afstand_tot(fC,a.punt(t1,s1Q+(sA1-s1Q)*s)); } catch (const NietOndersteund&) { return geen; }
            };
            n.geldig=[](double) { return true; };
            n.t[0]=t1Q;
            for (int k=1;k<=32;++k) n.bij(k/32.);
            tX=n.t[1.];
            X=a.punt(tX,sA1);
            if (norm(X-Q)>tol*10) {
                Kromme N=snijlijn([&](double u) {
                    if (u<=0) return Q;
                    double t1=n.t.count(u)?n.t[u]:n.bij(u);
                    return a.punt(t1,s1Q+(sA1-s1Q)*u);
                },Q,X,[&](P x) { return std::max(std::abs(afstand_tot(fC,x)),std::abs(tot(a,t1Q,x))); });
                afwijking=std::max(afwijking,fout);
                lassen.push_back({N,vlak_id(a.rand),h.C});
            } else X=Q;
            a.tz[z1][sA1]=tX; a.pz[z1][sA1]=X;
            b.tz[z2][sC2]=t2Q; b.pz[z2][sC2]=Q;
        }
        (void)geldig_m;
        a.tz[z1][sB1]=t1s; a.pz[z1][sB1]=voetB;
        b.tz[z2][sB2]=t2s; b.pz[z2][sB2]=voetB;
        eind_vrij[{h.vrij[0],v}]=X;
        if (spoor) std::fprintf(stderr,"verstek %d: randen %d %d P*(%g,%g,%g) Q(%g,%g,%g) op %s X(%g,%g,%g)\n",v,a.rand,b.rand,
                                h.c.x,h.c.y,h.c.z,Q.x,Q.y,Q.z,opC?"C":"A",X.x,X.y,X.z);
    }

    // Schuin eindvlak G: de afronding eindigt op haar snede met G.
    for (auto& [v,h]:hoeken) if (h.soort==5) {
        auto& a=rol_van[h.gekozen[0]];
        int z=einde(a.rand,v);
        auto& G=r.vlakken[h.G];
        // De snede wordt gevolgd vanaf de kant waar ze het eindvlak gewoon snijdt (raakt het
        // eindvlak een zijvlak, dan is dat eind een dubbele wortel); p loopt van daar naar de
        // overkant, s = p of 1 - p.
        bool om=false;
        Spoor n;
        n.tol=1e-12*a.schaal; n.dt=1e-7;
        n.h=[&](double p,double t) {
            try { return afstand_tot(G,a.punt(t,om?1-p:p)); } catch (const NietOndersteund&) { return geen; }
        };
        n.geldig=[](double) { return true; };
        double W=a.breedte(a.T[z]),t0;
        // Eerst de snede aan de kant van de afronding zelf (een cilindrisch eindvlak kan haar ook
        // voorbij het hoekpunt nog eens snijden), dan aan beide kanten.
        double eps=1e-9*(1+std::abs(a.T[z]));
        // Een gewone wortel: de helling naar t is niet (bijna) nul.
        auto gewoon=[&](double t) {
            const double d=1e-4*std::max(1e-6,W);
            double g=std::abs(n.h(0,t+d)-n.h(0,t-d))/(2*d);
            return g>1e-3*a.r/std::max(1e-300,W);
        };
        auto begin=[&]() {
            n.t.clear();
            if ((z==1?zoek(n,0,a.T[z]-W,a.T[z]+eps,a.T[z],t0):zoek(n,0,a.T[z]-eps,a.T[z]+W,a.T[z],t0)) && gewoon(t0)) return true;
            n.t.clear();
            return zoek(n,0,a.T[z]-W,a.T[z]+W,a.T[z],t0) && gewoon(t0);
        };
        bool gevonden=begin();
        if (!gevonden) { om=true; gevonden=begin(); }
        if (!gevonden && spoor) {
            auto& e=r.randen[a.rand];
            std::fprintf(stderr,"eindvlak %d rand %d (%g,%g,%g)-(%g,%g,%g) z %d: geen snede met vlak %d (soort %d), L %d R %d\n",v,a.rand,
                         e.k(0).x,e.k(0).y,e.k(0).z,e.k(1).x,e.k(1).y,e.k(1).z,z,h.G,int(G.d.soort),a.L,a.R);
        }
        if (!gevonden && spoor) {
            om=false;
            for (int k=-40;k<=40;++k) {
                double t=a.T[z]+W*k/2.;
                std::fprintf(stderr,"   t %g (%+g W): h(s=0) %g h(.5) %g h(1) %g\n",t,k/2.,n.h(0,t),n.h(.5,t),n.h(1,t));
            }
        }
        eis(gevonden,"afronden: afronding snijdt haar eindvlak niet");
        for (int k=1;k<=32;++k) n.bij(k/32.);
        // Een eindpunt waar het eindvlak het zijvlak raakt, is een dubbele wortel: daar convergeert
        // de secant maar tot de wortel van de fout. Verfijn met Newton op de afgeleide naar t.
        for (double pv:{0.,1.}) {
            double t=n.t[pv];
            const double d=1e-4*std::max(1e-6,W);
            auto g=[&](double x) { return (n.h(pv,x+d)-n.h(pv,x-d))/(2*d); };
            double h0=std::abs(n.h(pv,t));
            double helling=std::abs(g(t)),gewoon=std::abs(g(n.t[.5]));
            if (!(helling<1e-3*gewoon)) continue;
            for (int it=0;it<20;++it) {
                double gt=g(t),g2=(g(t+d)-g(t-d))/(2*d);
                if (!(std::abs(g2)>0)) break;
                double st=-gt/g2;
                if (std::abs(st)>100*d) break;
                t+=st;
                if (std::abs(st)<1e-15*(1+std::abs(t))) break;
            }
            if (std::abs(n.h(pv,t))<=std::max(h0,n.tol)) n.t[pv]=t;
        }
        auto t_bij=[&](double s) { double p=om?1-s:s; return n.t.count(p)?n.t[p]:n.bij(p); };
        P p0=a.punt(t_bij(0),0),p1=a.punt(t_bij(1),1);
        double fout=0;
        Kromme k;
        bool exact=false;
        if (afschuin && G.d.soort==Drager::vlak) {
            // Een afschuining (vlak, cilinder of kegel bij een rechte of cirkelvormige ruggengraat) gesneden door
            // een vlak: een lijn of kegelsnede, exact als ze vlak blijkt (anders de pasvorm).
            auto res=[&](P x)->double {
                double tq,sq,dq;
                if (!projecteer(a,x,t_bij(.5),tq,sq,dq)) return geen;
                return std::max(std::abs(afstand_tot(G,x)),std::abs(dq));
            };
            double fk=0;
            exact=vlakke_snede([&](double u) { return a.punt(t_bij(u),u); },p0,p1,res,1e-10*a.schaal,std::max(grens,1e-9*a.schaal),k,fk);
            if (exact) fout=fk;
            if (spoor) std::fprintf(stderr,"eindvlak %d: afschuining, vlakke snede %d fout %g\n",v,int(exact),fk);
        } else if (!a.variabel() && G.d.soort==Drager::vlak) {
            // Een cilinder (rechte ruggengraat, vaste straal) gesneden door een vlak: een ellipsboog,
            // exact als rationale kwadratische Bézier. Een volgende afronding langs deze rand
            // gebruikt haar dan als kegelsnede (dwarsvlakken loodrecht op de raaklijn, zodat ze in
            // een raaklijnketen sluit op de afronding van de rechte buurribbe).
            std::vector<P> c;
            for (int j=0;j<=8;++j) c.push_back(a.mid(a.T[0]+(a.T[1]-a.T[0])*j/8.));
            const P d0=c.back()-c.front();
            if (spoor) std::fprintf(stderr,"eindvlak %d: ruggengraat %d\n",v,herken(c,1e-10*a.schaal).soort);
            if (norm(d0)>1e-9*a.schaal && herken(c,1e-10*a.schaal).soort==1) {
                const P d=een(d0),n=een(G.d.z);
                const double nd=dot(n,d);
                if (std::abs(nd)>1e-6) {
                    const P O=c.front()+d*(dot(n,G.d.o-c.front())/nd);
                    const P w0=p0-O-d*dot(p0-O,d);
                    if (norm(w0)>1e-9*a.schaal) {
                        const P e1=een(w0),e2=kruis(d,e1);
                        auto E=[&](P e) { return (e-d*(dot(n,e)/nd))*a.r; };
                        const P E1=E(e1),E2=E(e2),w1=p1-O;
                        double th=wis::atan2(dot(w1,e2),dot(w1,e1));
                        const double hm=th/2,wm=wis::cos(hm);
                        if (wm>1e-3) {
                            k=nurbs::bezier({p0,O+(E1*wis::cos(hm)+E2*wis::sin(hm))*(1/wm),p1},{1,wm,1});
                            double f=0;
                            for (int j=1;j<8;++j) {
                                const P q=k(j/8.),w=q-O-d*dot(q-O,d);
                                f=std::max({f,std::abs(afstand_tot(G,q)),std::abs(norm(w)-a.r)});
                            }
                            const P m=a.punt(t_bij(.5),.5);
                            f=std::max(f,norm(k(.5)-m));
                            exact=f<=std::max(grens,1e-9*a.schaal) && norm(O+E1-p0)<=1e-9*a.schaal;
                            if (spoor) std::fprintf(stderr,"eindvlak %d: ellipsboog fout %g, begin %g, exact %d\n",v,f,norm(O+E1-p0),int(exact));
                            if (exact) fout=f;
                        }
                    }
                }
            }
        }
        if (!exact) k=pas_kromme([&](double u) { return a.punt(t_bij(u),u); },grens,p0,p1,fout);
        afwijking=std::max(afwijking,fout);
        lassen.push_back({k,vlak_id(a.rand),h.G});
        if (spoor) std::fprintf(stderr,"eindvlak %d rand %d z %d T %g W %g om %d t0 %g t1 %g p0 (%g,%g,%g) p1 (%g,%g,%g) L %d R %d G %d\n",v,a.rand,z,a.T[z],W,int(om),
                                t_bij(0),t_bij(1),p0.x,p0.y,p0.z,p1.x,p1.y,p1.z,a.L,a.R,h.G);
        a.tz[z][0]=t_bij(0); a.pz[z][0]=p0;
        a.tz[z][1]=t_bij(1); a.pz[z][1]=p1;
        for (int j:h.vrij) {
            int ander=links[j]==h.G?rechts[j]:links[j];
            eind_vrij[{j,v}]=ander==a.L?p0:p1;
        }
    }

    // Rolbalvlakken en contactkrommen.
    for (auto& [i,a]:rol_van) {
        auto& e=r.randen[i];
        a.Ta=std::min({a.T[0],a.tz[0][0],a.tz[0][1]});
        a.Tb=std::max({a.T[1],a.tz[1][0],a.tz[1][1]});
        if (spoor && !(a.Tb>a.Ta))
            std::fprintf(stderr,"lege afronding rand %d (%g,%g,%g)-(%g,%g,%g): T %g..%g tz0 %g %g tz1 %g %g L %d R %d hoeken %d (soort %d) %d (soort %d)\n",i,e.k(0).x,e.k(0).y,e.k(0).z,e.k(1).x,e.k(1).y,e.k(1).z,a.T[0],a.T[1],
                         a.tz[0][0],a.tz[0][1],a.tz[1][0],a.tz[1][1],a.L,a.R,e.a,hoeken[e.a].soort,e.b,hoeken[e.b].soort);
        eis(a.Tb>a.Ta,"afronden: lege afronding");
        int spannen=0;
        for (std::size_t j=1;j<e.k.k.size();++j) if (e.k.k[j]>e.k.k[j-1]) ++spannen;
        const int n=std::clamp(32*spannen,32,512);
        std::vector<P> c,q[2];
        for (int j=0;j<=n;++j) {
            double t=a.Ta+(a.Tb-a.Ta)*j/n;
            P x,qL,qR;
            a.rij(t,x,qL,qR);
            c.push_back(x); q[0].push_back(qL); q[1].push_back(qR);
        }
        for (int z=0;z<2;++z) {
            auto& h=hoeken[z==0?e.a:e.b];
            if (h.soort==2 && a.T[z]==(z==0?a.Ta:a.Tb)) (z==0?c.front():c.back())=h.c;
        }
        double vt=1e-9*std::max(1.,maat);
        Vorm rug=herken(c,vt);
        if (a.variabel()) rug.soort=-1;
        // Een kort stuk tussen twee wissels langs een verdwijnend vlak: over zo'n lengte is een rechte of
        // een cirkel niet van de echte ruggengraat te onderscheiden op de richting (alleen op de plaats).
        if ((a.A0 || a.B0) && rug.soort>0 && vt>1e-7*norm(c.back()-c.front())) rug.soort=-1;
        a.zin=a.sigma<0;
        bool exact=true;
        if (afschuin && rug.soort>=0 && rug.soort<=2) {
            // Afschuining met een exacte drager: vlak (rechte ruggengraat), kegel, cilinder of vlakke
            // ring (cirkel als ruggengraat), door de koorden tussen de contactkrommen.
            eis(rug.soort!=0,"afschuinen: ribbe zonder lengte");
            const P qa=q[0][n/2],qb=q[1][n/2],m=(qa+qb)*.5,x0=c[n/2];
            if (rug.soort==1) {
                P lang=een(c.back()-c.front());
                a.vlak.soort=Drager::vlak; a.vlak.o=qa;
                a.vlak.z=een(kruis(lang,qb-qa)); a.vlak.x=lang;
            } else {
                const P as=rug.n;
                auto voet=[&](P x) { return rug.c+as*dot(x-rug.c,as); };
                P ca=voet(qa),cb=voet(qb),xa=qa,xb=qb;
                double ra=norm(qa-ca),rb=norm(qb-cb);
                if (std::abs(dot(cb-ca,as))<=vt) {
                    a.vlak.soort=Drager::vlak; a.vlak.o=ca; a.vlak.z=as; a.vlak.x=een(qa-ca);
                } else if (std::abs(rb-ra)<=vt) {
                    a.vlak.soort=Drager::cilinder; a.vlak.o=ca; a.vlak.z=een(cb-ca); a.vlak.r=ra; a.vlak.x=een(qa-ca);
                } else {
                    if (rb<ra) { std::swap(ca,cb); std::swap(ra,rb); std::swap(xa,xb); }
                    a.vlak.soort=Drager::kegel; a.vlak.o=ca; a.vlak.z=een(cb-ca); a.vlak.r=ra;
                    a.vlak.hoek=wis::atan2(rb-ra,norm(cb-ca)); a.vlak.x=een(xa-ca);
                }
            }
            P nn;
            a.vlak.voet(m,nn,m);
            a.zin=dot(nn,a.sigma<0?m-x0:x0-m)>0;
        } else if (rug.soort==0) {
            a.vlak.soort=Drager::bol; a.vlak.o=c.front(); a.vlak.r=a.r;
            P z;
            if (herken(q[0],vt).soort==0) z=een(c.front()-q[0].front());
            else if (herken(q[1],vt).soort==0) z=een(c.front()-q[1].front());
            else z=een(kruis(q[0].front()-c.front(),q[1].front()-c.front()));
            a.vlak.z=z;
            a.vlak.x=een(kruis(z,std::abs(z.z)<.7?P{0,0,1}:P{1,0,0}));
        } else if (rug.soort==1) {
            a.vlak.soort=Drager::cilinder; a.vlak.o=c.front(); a.vlak.r=a.r;
            a.vlak.z=een(c.back()-c.front());
            a.vlak.x=een(kruis(a.vlak.z,std::abs(a.vlak.z.z)<.7?P{0,0,1}:P{1,0,0}));
        } else if (rug.soort==2) {
            eis(rug.R>a.r*(1+1e-12),"afronden: torus met grote straal onder de buisstraal");
            a.vlak.soort=Drager::torus; a.vlak.o=rug.c; a.vlak.z=rug.n; a.vlak.R=rug.R; a.vlak.r=a.r;
            a.vlak.x=een(c.front()-rug.c);
        } else {
            // Rationaal B-splinevlak: per dwarsdoorsnede de exacte boog als kwadratisch stuk,
            // de homogene rijen kubisch geïnterpoleerd langs de ruggengraat.
            exact=false;
            auto rijen=[&](double u)->std::vector<double> {
                double t=a.Ta+(a.Tb-a.Ta)*u;
                P x,qL,qR;
                a.rij(t,x,qL,qR);
                P p=qL-x,s=qR-x;
                if (afschuin) { P m=(qL+qR)*.5; return {qL.x,qL.y,qL.z,m.x,m.y,m.z,1.,qR.x,qR.y,qR.z}; }
                double th=wis::atan2(norm(kruis(p,s)),dot(p,s));
                eis(th<170*pi/180,"afronden: rolbalboog te wijd voor één rationaal stuk");
                double w=wis::cos(th/2);
                P m=x+een(p+s)*(a.straal(t)/w);
                return {qL.x,qL.y,qL.z,m.x*w,m.y*w,m.z*w,w,qR.x,qR.y,qR.z};
            };
            auto punt=[](const std::vector<double>& h,double v) {
                double b0=(1-v)*(1-v),b1=2*v*(1-v),b2=v*v,W=b0+b1*h[6]+b2;
                return P{(b0*h[0]+b1*h[3]+b2*h[7])/W,(b0*h[1]+b1*h[4]+b2*h[8])/W,(b0*h[2]+b1*h[5]+b2*h[9])/W};
            };
            // Breukpunten alleen waar de gids zijn gladde verlenging verlaat.
            std::vector<double> breuken{0.};
            const bool gladde_gids=a.g->koorde_gids || !a.g->glad.p.empty();
            std::vector<double> kandidaten;
            for (int z=0;z<2;++z) if (!a.g->bez[z]) kandidaten.push_back(gladde_gids?(z?1+a.g->e1:-a.g->e0):double(z));
            for (double t:kandidaten) if (t>a.Ta && t<a.Tb) {
                double u=(t-a.Ta)/(a.Tb-a.Ta);
                if (u>1e-6 && u<1-1e-6) breuken.push_back(u);
            }
            std::stable_sort(breuken.begin(),breuken.end());
            breuken.push_back(1.);
            auto rijafstand=[&](const std::vector<double>& x,const std::vector<double>& y) {
                double m=0;
                for (double v:{0.,.25,.5,.75,1.}) m=std::max(m,norm(punt(x,v)-punt(y,v)));
                return m;
            };
            auto pv=pas_stukken(rijen,rijafstand,grens,7,breuken);
            if (!(pv.fout<=grens) && !gladde_gids) {
                // Een gids uit stukken (een kegelsnede in rationale stukken) heeft in zijn binnenknopen
                // een sprong in de parametersnelheid: daar breken.
                std::vector<double> b2=breuken;
                b2.pop_back();
                const auto& kk=a.g->k.k;
                for (std::size_t j=1;j+1<kk.size();++j) if (kk[j]>1e-9 && kk[j]<1-1e-9 && kk[j]!=kk[j-1]) {
                    const double u=(kk[j]-a.Ta)/(a.Tb-a.Ta);
                    if (u>1e-6 && u<1-1e-6) b2.push_back(u);
                }
                std::stable_sort(b2.begin(),b2.end());
                b2.push_back(1.);
                if (b2.size()>breuken.size()) {
                    auto pv2=pas_stukken(rijen,rijafstand,grens,7,b2);
                    if (spoor) std::fprintf(stderr,"rolbalvlak rand %d: %zu breuken in de gids, fout %g -> %g\n",i,b2.size()-breuken.size(),pv.fout,pv2.fout);
                    if (pv2.fout<pv.fout) pv=std::move(pv2);
                }
            }
            if (!(pv.fout<=grens)) {
                // Een B-splinedrager met binnenknopen is over zijn knooplijnen maar eindig glad: breken
                // waar een contactkromme een knooplijn kruist, en waar de gids (op beide dragers) dat
                // doet: daar knikt de richting van de dwarsdoorsnede.
                std::vector<double> b3=breuken;
                b3.pop_back();
                for (int s=0;s<2;++s) {
                    const Vlak& F=r.vlakken[s?a.R:a.L];
                    if (F.d.soort!=Drager::spline) continue;
                    for (double u:knoopkruisingen(F.d.lap,[&](double u) {
                        P x,qL,qR;
                        a.rij(a.Ta+(a.Tb-a.Ta)*u,x,qL,qR);
                        return s?qR:qL;
                    })) if (u>1e-6 && u<1-1e-6) b3.push_back(u);
                    for (double u:knoopkruisingen(F.d.lap,[&](double u) { return a.g->punt(a.Ta+(a.Tb-a.Ta)*u); }))
                        if (u>1e-6 && u<1-1e-6) b3.push_back(u);
                }
                std::stable_sort(b3.begin(),b3.end());
                std::vector<double> b4;
                for (double u:b3) if (b4.empty() || u-b4.back()>1e-6) b4.push_back(u);
                b4.push_back(1.);
                if (b4.size()>breuken.size()) {
                    auto pv3=pas_stukken(rijen,rijafstand,grens,7,b4);
                    if (spoor) std::fprintf(stderr,"rolbalvlak rand %d: %zu knooplijnen, fout %g -> %g\n",i,b4.size()-breuken.size(),pv.fout,pv3.fout);
                    if (pv3.fout<pv.fout) pv=std::move(pv3);
                }
                // Kruisen contactkromme en gids dezelfde knooplijn vlak na elkaar (een regelvlak: de
                // knooplijn is een regellijn), dan is het stuk ertussen smaller dan een knoopafstand
                // mag zijn. Zo'n smal stuk krijgt één vak; helpt dat niet, dan zulke breuken samennemen.
                auto te_fijn=[](const Pasvorm& q) {
                    for (std::size_t j=1;j<q.knopen.size();++j)
                        if (q.knopen[j]>q.knopen[j-1] && q.knopen[j]-q.knopen[j-1]<1e-6) return true;
                    return false;
                };
                if (pv.fout<=grens && te_fijn(pv)) {
                    auto pv4=pas_stukken(rijen,rijafstand,grens,7,b4,1e-3);
                    if (spoor) std::fprintf(stderr,"rolbalvlak rand %d: smalle stukken met een vak, fout %g, te fijn %d\n",i,pv4.fout,int(te_fijn(pv4)));
                    if (pv4.fout<=grens) pv=std::move(pv4);
                }
                for (double samen:{1e-5,1e-4}) {
                    if (!(pv.fout<=grens) || !te_fijn(pv)) break;
                    std::vector<double> b5;
                    for (double u:b3) if (u>samen && u<1-samen && (b5.empty() || u-b5.back()>samen)) b5.push_back(u);
                    b5.insert(b5.begin(),0.);
                    b5.push_back(1.);
                    auto pv5=pas_stukken(rijen,rijafstand,grens,7,b5,1e-3);
                    if (spoor) std::fprintf(stderr,"rolbalvlak rand %d: knooplijnen binnen %g samen (%zu), fout %g (grens %g), te fijn %d\n",i,samen,b5.size()-2,pv5.fout,grens,int(te_fijn(pv5)));
                    if (pv5.fout<=grens && !te_fijn(pv5)) pv=std::move(pv5);
                }
            }
            if (!(pv.fout<=grens) && spoor)
                std::fprintf(stderr,"rolbalvlak rand %d niet benaderd: fout %g, L %d (soort %d) R %d (soort %d), T %g..%g, gids koorde %d glad %d\n",i,pv.fout,
                             a.L,int(r.vlakken[a.L].d.soort),a.R,int(r.vlakken[a.R].d.soort),a.Ta,a.Tb,int(a.g->koorde_gids),int(!a.g->glad.p.empty()));
            if (!(pv.fout<=grens)) throw NietOndersteund("afronden: rolbalvlak niet binnen de grens benaderd ("+getal(pv.fout)+" mm)");
            afwijking=std::max(afwijking,pv.fout);
            Lap lap;
            lap.gu=pv.g; lap.gv=2; lap.ku=pv.knopen; lap.kv={0,0,0,1,1,1};
            for (auto& h:pv.polen) {
                eis(h[6]>1e-4,"afronden: negatief gewicht in het rolbalvlak");
                lap.p.push_back({P{h[0],h[1],h[2]},P{h[3]/h[6],h[4]/h[6],h[5]/h[6]},P{h[7],h[8],h[9]}});
                lap.w.push_back({1,h[6],1});
            }
            lap.toets();
            a.vlak.soort=Drager::spline; a.vlak.lap=lap; a.vlak.rooster.reset(); a.vlak.getoetst=nullptr;
            auto j=lap(.5,.5);
            P x=a.mid(a.Ta+(a.Tb-a.Ta)*.5);
            P uit=a.sigma<0?j.p-x:x-j.p;
            a.zin=dot(kruis(j.du,j.dv),uit)>0;
            for (int s=0;s<2;++s) {
                Kromme rail;
                rail.g=pv.g; rail.k=pv.knopen;
                for (auto& rij:lap.p) rail.p.push_back(rij[2*s]);
                rail.w.assign(rail.p.size(),1.);
                double u0=(a.tz[0][s]-a.Ta)/(a.Tb-a.Ta),u1=(a.tz[1][s]-a.Ta)/(a.Tb-a.Ta);
                Kromme k=rail;
                if (u0>0 || u1<1) k=deelkromme(rail,std::max(0.,u0),std::min(1.,u1));
                k.p.front()=a.pz[0][s]; k.p.back()=a.pz[1][s];
                a.k[s]=k;
                a.nul[s]=false;
            }
            if (spoor) std::fprintf(stderr,"afronding rand %d: B-spline %zu x 3 polen, fout %g mm\n",i,lap.p.size(),pv.fout);
        }
        if (exact) for (int s=0;s<2;++s) {
            Vorm v=herken(q[s],vt);
            if (v.soort==0) { a.nul[s]=true; continue; }
            if (v.soort<0) throw NietOndersteund("afronden: contactkromme op een exact rolbalvlak is geen lijn of cirkel");
            P mid;
            {
                P x,qL,qR;
                a.rij((a.tz[0][s]+a.tz[1][s])/2,x,qL,qR);
                mid=s?qR:qL;
            }
            a.k[s]=maak(v,a.pz[0][s],a.pz[1][s],mid);
        }
        if (spoor) std::fprintf(stderr,"afronding rand %d soort %d sigma %g T %g..%g bereik %g..%g L %d R %d c0 (%g,%g,%g)\n",i,rug.soort,a.sigma,
                                a.T[0],a.T[1],a.Ta,a.Tb,a.L,a.R,c.front().x,c.front().y,c.front().z);
    }

    // Knijpvlakken.
    auto knijp_id=[&](int i) { return nf+nr+int(r.punten.size())+i; };
    std::vector<Stuk> knijpstukken;
    // Het knijpvlak in drie stukken (zie boven): elk stuk een bundel kegelsneden van T naar zijn
    // contactkromme op één vlak (zijvlak van p, B, zijvlak van q); de grenzen tussen de stukken liggen in
    // de halfvlakken door de naden, de buitenste zijn de eindbogen van de buren.
    auto knijp_drie=[&](int i,Knijp& K) {
        const Vlak& fA=r.vlakken[K.A];
        const double sch=std::max(1.,maat);
        const P as=K.nA*K.sigma;
        auto vlak_in=[&](P x) { P d=x-K.T; return een(d-as*dot(d,as)); };
        const P ep=vlak_in(K.P0),eq=vlak_in(K.Q0),y=kruis(as,ep);
        double Phi=wis::atan2(dot(eq,y),dot(eq,ep));
        auto richting_u=[&](double u) { return ep*wis::cos(u*Phi)+y*wis::sin(u*Phi); };
        if (dot(richting_u(.5),r.randen[i].k(.5)-K.T)<0) Phi+=Phi>0?-2*pi:2*pi;
        eis(std::abs(Phi)<170*pi/180,"afronden: knijpende hoek te wijd");
        auto hoek_van=[&](P x) {
            const P e=vlak_in(x);
            double g=wis::atan2(dot(e,y),dot(e,ep));
            if (Phi>0 && g<0) g+=2*pi;
            if (Phi<0 && g>0) g-=2*pi;
            return g/Phi;
        };
        const double uP=hoek_van(K.XP),uQ=hoek_van(K.XQ);
        if (spoor) std::fprintf(stderr,"knijpvlak rand %d in drie stukken: hoek %g, naden op u %g en %g\n",i,Phi,uP,uQ);
        eis(uP>1e-6 && uP<uQ-1e-6 && uQ<1-1e-6,"afronden: knijpende hoek: de naden liggen niet tussen de eindbogen");
        const int zP=rol_van[K.p].L==K.A?rol_van[K.p].R:rol_van[K.p].L,zQ=rol_van[K.q].L==K.A?rol_van[K.q].R:rol_van[K.q].L;
        struct Snede { P b,M; double w=0; };
        // Contactpunt op F in het halfvlak u: x = T + s e + h as op F, met de offset van x op de offset van A.
        auto los=[&](const Vlak& F,double u,double& s,double& h)->Snede {
            const P e=richting_u(u);
            auto G=[&](double s1,double h1,double& f1,double& f2,Normaal* uit=nullptr) {
                const P x=K.T+e*s1+as*h1;
                const auto nb=uitwendig(F,x,x);
                f1=dot(x-nb.q,nb.n);
                f2=afstand_tot(fA,nb.q+nb.n*(K.sigma*K.r))-K.sigma*K.r;
                if (uit) *uit=nb;
            };
            Normaal nb;
            bool ok=false;
            const double d=1e-6*sch;
            for (int it2=0;it2<60;++it2) {
                double f1,f2,a1,a2,b1,b2;
                G(s,h,f1,f2,&nb);
                if (!(std::isfinite(f1) && std::isfinite(f2))) break;
                if (std::abs(f1)<1e-12*sch && std::abs(f2)<1e-12*sch) { ok=true; break; }
                G(s+d,h,a1,a2); G(s,h+d,b1,b2);
                const double j11=(a1-f1)/d,j21=(a2-f2)/d,j12=(b1-f1)/d,j22=(b2-f2)/d,det=j11*j22-j12*j21;
                if (!(std::abs(det)>1e-14)) break;
                s-=(f1*j22-f2*j12)/det;
                h-=(j11*f2-j21*f1)/det;
            }
            if (!ok) throw NietOndersteund("afronden: knijpende hoek: geen contactpunt op het zijvlak");
            Snede sn;
            sn.b=nb.q;
            const P dr=kruis(nb.n,kruis(e,as));
            const double ds=dot(dr,e),dh=dot(dr,as),sb=dot(sn.b-K.T,e),hb=dot(sn.b-K.T,as);
            eis(std::abs(dh)>1e-9*std::abs(ds) && std::abs(dh)>0,"afronden: knijpende hoek: zijvlak evenwijdig aan het gedeelde vlak");
            const double sM=sb-hb/dh*ds;
            eis(sM>0 && sb>0,"afronden: knijpende hoek: ontaarde doorsnede");
            sn.M=K.T+e*sM;
            sn.w=std::sqrt(std::max(0.,(1+dot(K.nA,nb.n))/2));
            eis(sn.w>1e-3,"afronden: knijpende hoek: boog te wijd voor één rationaal stuk");
            return sn;
        };
        // De grenskegelsneden: de eindbogen van de buren en de doorsneden door de naden, exact door hun punt.
        auto grens_snede=[&](const Vlak& F,double u,P x) {
            const P e=richting_u(u);
            double s=dot(x-K.T,e),h=dot(x-K.T,as);
            Snede sn=los(F,u,s,h);
            sn.b=x;
            return sn;
        };
        const Snede g0=grens_snede(r.vlakken[zP],0.,K.P0),gP=grens_snede(r.vlakken[K.B],uP,K.XP),
                    gQ=grens_snede(r.vlakken[K.B],uQ,K.XQ),g1=grens_snede(r.vlakken[zQ],1.,K.Q0);
        auto kegel=[&](const Snede& g) { return nurbs::bezier({K.T,g.M,g.b},{1,g.w,1}); };
        struct Deel { Drager d; bool zin; Kromme rail; };
        auto deel=[&](const Vlak& F,double u0,double u1,const Snede& s0,const Snede& s1)->Deel {
            std::map<double,std::pair<double,double>> warm;
            warm[0.]={dot(s0.b-K.T,richting_u(u0)),dot(s0.b-K.T,as)};
            auto snede=[&](double t)->Snede {
                auto it=warm.lower_bound(t);
                if (it==warm.end() || (it!=warm.begin() && t-std::prev(it)->first<it->first-t)) --it;
                double s=it->second.first,h=it->second.second;
                const Snede sn=los(F,u0+(u1-u0)*t,s,h);
                warm[t]={s,h};
                return sn;
            };
            for (int k=1;k<=64;++k) snede(k/64.);
            auto rijen=[&](double t)->std::vector<double> {
                const auto sn=snede(std::clamp(t,0.,1.));
                return {sn.b.x,sn.b.y,sn.b.z,sn.M.x*sn.w,sn.M.y*sn.w,sn.M.z*sn.w,sn.w};
            };
            auto punt=[&](const std::vector<double>& h,double v) {
                double b0=(1-v)*(1-v),b1=2*v*(1-v),b2=v*v,W=b0+b1*h[6]+b2;
                return P{(b0*K.T.x+b1*h[3]+b2*h[0])/W,(b0*K.T.y+b1*h[4]+b2*h[1])/W,(b0*K.T.z+b1*h[5]+b2*h[2])/W};
            };
            auto rijafstand=[&](const std::vector<double>& x,const std::vector<double>& y2) {
                double m=0;
                for (double v:{.25,.5,.75,1.}) m=std::max(m,norm(punt(x,v)-punt(y2,v)));
                return m;
            };
            auto pv=pas_graad(rijen,rijafstand,grens,7,2,512);
            if (!(pv.fout<=grens)) throw NietOndersteund("afronden: knijpvlak niet binnen de grens benaderd ("+getal(pv.fout)+" mm)");
            afwijking=std::max(afwijking,pv.fout);
            Lap lap;
            lap.gu=pv.g; lap.gv=2; lap.ku=pv.knopen; lap.kv={0,0,0,1,1,1};
            for (auto& h:pv.polen) {
                eis(h[6]>1e-4,"afronden: negatief gewicht in het knijpvlak");
                lap.p.push_back({K.T,P{h[3]/h[6],h[4]/h[6],h[5]/h[6]},P{h[0],h[1],h[2]}});
                lap.w.push_back({1,h[6],1});
            }
            lap.p.front()={K.T,s0.M,s0.b}; lap.w.front()={1,s0.w,1};
            lap.p.back()={K.T,s1.M,s1.b}; lap.w.back()={1,s1.w,1};
            lap.toets();
            Kromme rail;
            rail.g=pv.g; rail.k=pv.knopen;
            for (auto& rij:lap.p) rail.p.push_back(rij[2]);
            rail.w.assign(rail.p.size(),1.);
            Drager d;
            d.soort=Drager::spline; d.lap=lap; d.rooster.reset(); d.getoetst=nullptr;
            const auto j=lap(.5,.5);
            const P uit=K.sigma>0?K.c-j.p:j.p-K.c;
            if (spoor) std::fprintf(stderr,"knijpvlak rand %d, stuk u %g..%g: %zu x 3 polen, fout %g mm\n",i,u0,u1,lap.p.size(),pv.fout);
            return Deel{d,dot(kruis(j.du,j.dv),uit)>0,rail};
        };
        const Deel dP=deel(r.vlakken[zP],0.,uP,g0,gP),dB=deel(r.vlakken[K.B],uP,uQ,gP,gQ),dQ=deel(r.vlakken[zQ],uQ,1.,gQ,g1);
        const Kromme sp=kegel(g0),cP=kegel(gP),cQ=kegel(gQ),sq=kegel(g1);
        // De eindbogen liggen op de buurafrondingen.
        for (int z=0;z<2;++z) {
            const auto& buur=rol_van[z?K.q:K.p];
            for (double v:{.25,.5,.75}) {
                const P x=(z?sq:sp)(v);
                P n;
                const P voet=buur.vlak.voet(x,n,x);
                if (!(norm(x-voet)<=1e-8*sch)) {
                    if (spoor) std::fprintf(stderr,"knijpvlak rand %d: eindboog %d v %g op %g van de buurafronding %d\n",i,z,v,norm(x-voet),z?K.q:K.p);
                    throw NietOndersteund("afronden: knijpende hoek: eindboog niet op de buurafronding");
                }
            }
        }
        K.b=K.vp==r.randen[i].a?dB.rail:nurbs::keer(dB.rail);
        lassen.push_back({sp,vlak_id(K.p),knijp_id(i)});
        lassen.push_back({sq,vlak_id(K.q),knijp_id(i)+2*nr});
        lassen.push_back({dP.rail,zP,knijp_id(i)});
        lassen.push_back({dQ.rail,zQ,knijp_id(i)+2*nr});
        eind_vrij[{K.naad[0],K.vp}]=K.XP;
        eind_vrij[{K.naad[1],K.vq}]=K.XQ;
        const Deel* delen3[3]={&dP,&dB,&dQ};
        nurbs::Lus lussen3[3]={{dP.rail,nurbs::keer(cP),sp},{dB.rail,nurbs::keer(cQ),cP},{dQ.rail,nurbs::keer(sq),cQ}};
        for (int s=0;s<3;++s) {
            const Deel* dl=delen3[s];
            nurbs::Lus& lus=lussen3[s];
            // De lus tegen de klok in om de uitwendige normaal.
            const auto j=dl->d.lap(.5,.5);
            const P uit=K.sigma>0?K.c-j.p:j.p-K.c;
            P opp{};
            std::vector<P> hoekp;
            for (auto& k:lus) for (int n=0;n<8;++n) hoekp.push_back(k(n/8.));
            for (std::size_t n=0;n<hoekp.size();++n) opp=opp+kruis(hoekp[n]-K.T,hoekp[(n+1)%hoekp.size()]-K.T);
            if (dot(opp,uit)<0) lus=nurbs::keer(lus);
            knijpstukken.push_back(Stuk{dl->d,dl->zin,{lus}});
        }
    };
    for (auto& [i,K]:knijp_van) {
        if (K.drie) { knijp_drie(i,K); continue; }
        const Vlak& fA=r.vlakken[K.A];
        const Vlak& fB=r.vlakken[K.B];
        const double sch=std::max(1.,maat);
        const P as=K.nA*K.sigma;
        auto vlak_in=[&](P x) { P d=x-K.T; return een(d-as*dot(d,as)); };
        const P ep=vlak_in(K.P0),eq=vlak_in(K.Q0),y=kruis(as,ep);
        double Phi=wis::atan2(dot(eq,y),dot(eq,ep));
        auto richting_u=[&](double u) { return ep*wis::cos(u*Phi)+y*wis::sin(u*Phi); };
        if (dot(richting_u(.5),r.randen[i].k(.5)-K.T)<0) Phi+=Phi>0?-2*pi:2*pi;
        eis(std::abs(Phi)<170*pi/180,"afronden: knijpende hoek te wijd");
        // Contactpunt op B in het halfvlak u: x = T + s e + h as op B, met de offset van x op de offset van A.
        std::map<double,std::pair<double,double>> warm;
        warm[0.]={dot(K.P0-K.T,ep),dot(K.P0-K.T,as)};
        struct Snede { P b,M; double w=0; };
        auto snede=[&](double u)->Snede {
            const P e=richting_u(u);
            auto it=warm.lower_bound(u);
            if (it==warm.end() || (it!=warm.begin() && u-std::prev(it)->first<it->first-u)) --it;
            double s=it->second.first,h=it->second.second;
            auto F=[&](double s1,double h1,double& f1,double& f2,Normaal* uit=nullptr) {
                const P x=K.T+e*s1+as*h1;
                const auto nb=uitwendig(fB,x,x);
                f1=dot(x-nb.q,nb.n);
                f2=afstand_tot(fA,nb.q+nb.n*(K.sigma*K.r))-K.sigma*K.r;
                if (uit) *uit=nb;
            };
            Normaal nb;
            bool ok=false;
            const double d=1e-6*sch;
            for (int it2=0;it2<60;++it2) {
                double f1,f2,a1,a2,b1,b2;
                F(s,h,f1,f2,&nb);
                if (!(std::isfinite(f1) && std::isfinite(f2))) break;
                if (std::abs(f1)<1e-12*sch && std::abs(f2)<1e-12*sch) { ok=true; break; }
                F(s+d,h,a1,a2); F(s,h+d,b1,b2);
                const double j11=(a1-f1)/d,j21=(a2-f2)/d,j12=(b1-f1)/d,j22=(b2-f2)/d,det=j11*j22-j12*j21;
                if (!(std::abs(det)>1e-14)) break;
                s-=(f1*j22-f2*j12)/det;
                h-=(j11*f2-j21*f1)/det;
            }
            if (!ok) throw NietOndersteund("afronden: knijpende hoek: geen contactpunt op het zijvlak");
            warm[u]={s,h};
            Snede sn;
            sn.b=nb.q;
            const P dr=kruis(nb.n,kruis(e,as));
            const double ds=dot(dr,e),dh=dot(dr,as),sb=dot(sn.b-K.T,e),hb=dot(sn.b-K.T,as);
            eis(std::abs(dh)>1e-9*std::abs(ds) && std::abs(dh)>0,"afronden: knijpende hoek: zijvlak evenwijdig aan het gedeelde vlak");
            const double sM=sb-hb/dh*ds;
            eis(sM>0 && sb>0,"afronden: knijpende hoek: ontaarde doorsnede");
            sn.M=K.T+e*sM;
            sn.w=std::sqrt(std::max(0.,(1+dot(K.nA,nb.n))/2));
            eis(sn.w>1e-3,"afronden: knijpende hoek: boog te wijd voor één rationaal stuk");
            return sn;
        };
        for (int k=1;k<=64;++k) snede(k/64.);
        auto rijen=[&](double u)->std::vector<double> {
            const auto sn=snede(std::clamp(u,0.,1.));
            return {sn.b.x,sn.b.y,sn.b.z,sn.M.x*sn.w,sn.M.y*sn.w,sn.M.z*sn.w,sn.w};
        };
        auto punt=[&](const std::vector<double>& h,double v) {
            double b0=(1-v)*(1-v),b1=2*v*(1-v),b2=v*v,W=b0+b1*h[6]+b2;
            return P{(b0*K.T.x+b1*h[3]+b2*h[0])/W,(b0*K.T.y+b1*h[4]+b2*h[1])/W,(b0*K.T.z+b1*h[5]+b2*h[2])/W};
        };
        auto rijafstand=[&](const std::vector<double>& x,const std::vector<double>& y2) {
            double m=0;
            for (double v:{.25,.5,.75,1.}) m=std::max(m,norm(punt(x,v)-punt(y2,v)));
            return m;
        };
        auto pv=pas_graad(rijen,rijafstand,grens,7,2,512);
        if (spoor && !(pv.fout<=grens)) for (int k=0;k<=32;++k) {
            const auto sn=snede(k/32.);
            std::fprintf(stderr,"knijpvlak rand %d u %g: b (%.9g,%.9g,%.9g) M (%.9g,%.9g,%.9g) w %.9g\n",i,k/32.,sn.b.x,sn.b.y,sn.b.z,sn.M.x,sn.M.y,sn.M.z,sn.w);
        }
        if (!(pv.fout<=grens)) throw NietOndersteund("afronden: knijpvlak niet binnen de grens benaderd ("+getal(pv.fout)+" mm)");
        afwijking=std::max(afwijking,pv.fout);
        const auto s0=snede(0),s1=snede(1);
        Lap lap;
        lap.gu=pv.g; lap.gv=2; lap.ku=pv.knopen; lap.kv={0,0,0,1,1,1};
        for (auto& h:pv.polen) {
            eis(h[6]>1e-4,"afronden: negatief gewicht in het knijpvlak");
            lap.p.push_back({K.T,P{h[3]/h[6],h[4]/h[6],h[5]/h[6]},P{h[0],h[1],h[2]}});
            lap.w.push_back({1,h[6],1});
        }
        lap.p.front()={K.T,s0.M,K.P0}; lap.w.front()={1,s0.w,1};
        lap.p.back()={K.T,s1.M,K.Q0}; lap.w.back()={1,s1.w,1};
        lap.toets();
        Kromme rail;
        rail.g=pv.g; rail.k=pv.knopen;
        for (auto& rij:lap.p) rail.p.push_back(rij[2]);
        rail.w.assign(rail.p.size(),1.);
        const Kromme sp=nurbs::bezier({K.T,s0.M,K.P0},{1,s0.w,1}),sq=nurbs::bezier({K.T,s1.M,K.Q0},{1,s1.w,1});
        // De zijkrommen liggen op de buurafrondingen (exact bij een cilinder).
        for (int z=0;z<2;++z) {
            const auto& buur=rol_van[z?K.q:K.p];
            for (double v:{.25,.5,.75}) {
                const P x=(z?sq:sp)(v);
                P n;
                const P voet=buur.vlak.voet(x,n,x);
                if (!(norm(x-voet)<=1e-8*sch) && spoor)
                    std::fprintf(stderr,"knijpvlak rand %d: zijkromme %d v %g op %g van de buurafronding %d (soort %d)\n",i,z,v,norm(x-voet),z?K.q:K.p,int(buur.vlak.soort));
                if (!(norm(x-voet)<=1e-8*sch))
                    throw NietOndersteund("afronden: knijpende hoek naast een afronding die geen cilinder is");
            }
        }
        K.b=K.vp==r.randen[i].a?rail:nurbs::keer(rail);
        lassen.push_back({sp,vlak_id(K.p),knijp_id(i)});
        lassen.push_back({sq,vlak_id(K.q),knijp_id(i)});
        Drager d;
        d.soort=Drager::spline; d.lap=lap; d.rooster.reset(); d.getoetst=nullptr;
        const auto j=lap(.5,.5);
        const P uit=K.sigma>0?K.c-j.p:j.p-K.c;
        nurbs::Lus lus{rail,nurbs::keer(sq),sp};
        // De lus tegen de klok in om de uitwendige normaal.
        P opp{};
        std::vector<P> hoekp;
        for (auto& k:lus) for (int n=0;n<8;++n) hoekp.push_back(k(n/8.));
        for (std::size_t n=0;n<hoekp.size();++n) opp=opp+kruis(hoekp[n]-K.T,hoekp[(n+1)%hoekp.size()]-K.T);
        if (dot(opp,uit)<0) lus=nurbs::keer(lus);
        knijpstukken.push_back(Stuk{d,dot(kruis(j.du,j.dv),uit)>0,{lus}});
        if (spoor) std::fprintf(stderr,"knijpvlak rand %d: %zu x 3 polen, fout %g mm, hoek %g\n",i,lap.p.size(),pv.fout,Phi);
    }

    // Eindbogen: raaklijnketens, bolhoeken en loodrechte eindvlakken.
    for (auto& [i,a]:rol_van) for (int z=0;z<2;++z) {
        int v=z==0?r.randen[i].a:r.randen[i].b;
        auto& h=hoeken[v];
        if (h.soort!=1 && h.soort!=2 && h.soort!=3 && h.soort!=6) continue;
        P c=h.soort==2?h.c:a.mid(a.T[z]);
        bool nul;
        // Zoals het rolbalvlak hem doorloopt: bij b van R naar L, bij a van L naar R.
        Kromme k;
        if (afschuin) {
            P b=z==1?a.pz[1][1]:a.pz[0][0],e=z==1?a.pz[1][0]:a.pz[0][1];
            nul=norm(e-b)<=tol;
            if (!nul) k=nurbs::lijn(b,e);
        } else k=z==1?eindboog(c,a.pz[1][1],a.pz[1][0],tol,nul):eindboog(c,a.pz[0][0],a.pz[0][1],tol,nul);
        if (nul) { eis(h.soort!=2,"afronden: lege eindboog bij een bolhoek"); continue; }
        int ander=-1;
        if (h.soort==1) {
            ander=vlak_id(i);
            for (int j:h.gekozen) if (j!=i) ander=vlak_id(j);
        } else if (h.soort==2) ander=bol_id(v);
        else ander=h.G;
        lassen.push_back({k,vlak_id(i),ander});
    }

    // Eindvlak over een hoekpunt met meer vlakken: het zijvlak dat niet aan het eindvlak grenst,
    // krijgt een rand langs het eindvlak van het hoekpunt naar zijn contactpunt.
    for (auto& [v,h]:hoeken) if (h.soort==6) {
        int i=h.gekozen[0];
        auto& a=rol_van[i];
        int z=einde(i,v);
        for (int s=0;s<2;++s) {
            int S=s?a.R:a.L;
            bool grenst=false;
            for (int j:h.vrij) grenst=grenst || std::set<int>{links[j],rechts[j]}==std::set<int>{S,h.G};
            if (grenst) continue;
            eis(r.vlakken[S].d.soort==Drager::vlak,"afronden: zijvlak naast een eindvlak over het hoekpunt is niet vlak");
            if (norm(a.pz[z][s]-r.punten[v])>tol) lassen.push_back({nurbs::lijn(r.punten[v],a.pz[z][s]),S,h.G});
        }
    }

    // Lussen sluiten met lassen van het vlak.
    auto vul=[&](int f,P p,P q,nurbs::Lus& uit)->bool {
        if (norm(p-q)<=tol*10) return true;
        std::vector<int> pad;
        std::vector<bool> op(lassen.size(),false);
        std::function<bool(P,int)> verder=[&](P x,int diepte)->bool {
            if (norm(x-q)<=tol*10) return true;
            if (diepte==4) return false;
            for (std::size_t j=0;j<lassen.size();++j) if (!op[j] && (lassen[j].f1==f || lassen[j].f2==f)) {
                auto& k=lassen[j].k;
                for (int om=0;om<2;++om) {
                    P b=om?k.p.back():k.p.front(),e=om?k.p.front():k.p.back();
                    if (norm(b-x)>tol*10) continue;
                    op[j]=true; pad.push_back(om?-int(j)-1:int(j)+1);
                    if (verder(e,diepte+1)) return true;
                    op[j]=false; pad.pop_back();
                }
            }
            return false;
        };
        if (!verder(p,0)) return false;
        for (int id:pad) { auto& k=lassen[std::abs(id)-1].k; uit.push_back(id>0?k:nurbs::keer(k)); }
        return true;
    };
    auto sluit=[&](int f,const nurbs::Lus& lus)->nurbs::Lus {
        nurbs::Lus dicht;
        for (std::size_t j=0;j<lus.size();++j) {
            dicht.push_back(lus[j]);
            P p=lus[j].p.back(),q=lus[(j+1)%lus.size()].p.front();
            if (!vul(f,p,q,dicht)) {
                if (spoor) {
                    std::fprintf(stderr,"gat in vlak %d van (%.12g,%.12g,%.12g) naar (%.12g,%.12g,%.12g); lassen van dit vlak:\n",f,p.x,p.y,p.z,q.x,q.y,q.z);
                    for (auto& l:lassen) if (l.f1==f || l.f2==f)
                        std::fprintf(stderr,"   (%.12g,%.12g,%.12g)-(%.12g,%.12g,%.12g) %d %d\n",l.k.p.front().x,l.k.p.front().y,l.k.p.front().z,
                                     l.k.p.back().x,l.k.p.back().y,l.k.p.back().z,l.f1,l.f2);
                }
                throw NietOndersteund("afronden: gat in een lus na het afronden");
            }
        }
        return dicht;
    };
    auto nieuw_eind=[&](int j,int v,P& p)->bool {
        auto f=eind_vrij.find({j,v});
        if (f!=eind_vrij.end()) { p=f->second; return true; }
        auto it=hoeken.find(v);
        if (it==hoeken.end()) return false;
        auto& k=r.randen[j].k;
        for (int i:it->second.gekozen) {
            auto& a=rol_van[i];
            for (int z=0;z<2;++z) {
                if ((z==0?r.randen[i].a:r.randen[i].b)!=v) continue;
                for (int s=0;s<2;++s) {
                    P q=a.pz[z][s];
                    double t=dichtst(k,q);
                    if (norm(k(t)-q)<=1e-7*std::max(1.,maat)) { p=q; return true; }
                }
            }
        }
        if (it->second.soort==6) return false; // ribbe van een ander vlak in het hoekpunt: blijft
        if (spoor) {
            const P h=r.punten[v];
            std::fprintf(stderr,"ribbe %d in hoekpunt %d (%g,%g,%g) soort %d, (%g,%g,%g)-(%g,%g,%g):\n",j,v,h.x,h.y,h.z,it->second.soort,k(0).x,k(0).y,k(0).z,k(1).x,k(1).y,k(1).z);
            for (int i:it->second.gekozen) {
                auto& a=rol_van[i];
                for (int z=0;z<2;++z) {
                    if ((z==0?r.randen[i].a:r.randen[i].b)!=v) continue;
                    for (int s2=0;s2<2;++s2) { P q=a.pz[z][s2]; std::fprintf(stderr,"   rand %d z %d s %d contact (%g,%g,%g) afstand %g\n",i,z,s2,q.x,q.y,q.z,norm(k(dichtst(k,q))-q)); }
                }
            }
        }
        throw NietOndersteund("afronden: niet gekozen ribbe raakt de afronding niet in haar contactkromme");
    };

    // Verdwenen vlakken: de naad naar het volgende vlak wordt de contactkromme daarop (de stukken in de
    // volgorde en de richting van de naad); een naad tussen twee volgende vlakken eindigt op de contactkromme.
    std::map<int,std::vector<std::pair<double,Kromme>>> vervang;
    std::set<int> naad_weg;
    for (int M:weg) for (auto& l:r.vlakken[M].lussen) for (int id:l) if (!gekozen[std::abs(id)-1]) naad_weg.insert(std::abs(id)-1);
    // Deels verdwenen vlakken: de naad blijft buiten de wisselpunten staan.
    std::set<int> naad_deels,naad_kies=naad_weg;
    for (int M:deels_M) for (auto& l:r.vlakken[M].lussen) for (int id:l) if (!gekozen[std::abs(id)-1]) naad_kies.insert(std::abs(id)-1);
    for (auto& [i,o]:over) {
        auto& a=rol_van[i];
        if (a.nul[o.zijde]) continue;
        const Kromme& kc=a.k[o.zijde];
        const P mid=kc(.5);
        int best=-1;
        double d=1e300,tb=0;
        for (int m:naad_kies) {
            if (!((links[m]==o.M && rechts[m]==o.F) || (links[m]==o.F && rechts[m]==o.M))) continue;
            const double t=dichtst(r.randen[m].k,mid),x=norm(r.randen[m].k(t)-mid);
            if (x<d) { d=x; best=m; tb=t; }
        }
        eis(best>=0,"afronden: verdwijnend vlak zonder naad naar het volgende vlak");
        const bool om=dot(koorde(kc,.5),koorde(r.randen[best].k,tb))<0;
        vervang[best].push_back({tb,om?nurbs::keer(kc):kc});
        if (deels_M.count(o.M)) naad_deels.insert(best);
    }
    // De naad van een deels verdwenen vlak: haar stukken buiten de contactkrommen, en (voor het volgende
    // vlak) de contactkrommen ertussen.
    auto naad_stukken=[&](int m,bool met) {
        nurbs::Lus uit2;
        const Kromme& k=r.randen[m].k;
        double cur=0;
        P pc=k.p.front();
        auto stuk=[&](double t0,P p0,double t1,P p1) {
            if (!(t1-t0>1e-9)) return;
            Kromme d2=deelkromme(k,t0,t1);
            d2.p.front()=p0; d2.p.back()=p1;
            uit2.push_back(d2);
        };
        for (auto& x:vervang[m]) {
            const P p0=x.second.p.front(),p1=x.second.p.back();
            const double t0=dichtst(k,p0),t1=dichtst(k,p1);
            eis(norm(k(t0)-p0)<=1e-7*std::max(1.,maat) && norm(k(t1)-p1)<=1e-7*std::max(1.,maat) && t0>=cur-1e-9 && t1>t0,
                "afronden: contactkromme eindigt niet op de naad van het deels verdwijnende vlak");
            stuk(cur,pc,t0,p0);
            if (met) uit2.push_back(x.second);
            cur=t1; pc=p1;
        }
        stuk(cur,pc,1,k.p.back());
        return uit2;
    };
    for (auto& [m,rij]:vervang)
        std::stable_sort(rij.begin(),rij.end(),[](const std::pair<double,Kromme>& x,const std::pair<double,Kromme>& y) { return x.first<y.first; });
    for (int m:naad_weg) for (int v:{r.randen[m].a,r.randen[m].b}) {
        if (hoeken.count(v)) continue;
        for (int j:bij[v]) {
            if (naad_weg.count(j) || gekozen[j] || eind_vrij.count({j,v})) continue;
            const auto& k=r.randen[j].k;
            double d=1e300;
            P p;
            for (auto& [i,o]:over) {
                auto& a=rol_van[i];
                for (int z=0;z<2;++z) {
                    const P q=a.pz[z][o.zijde];
                    const double x=norm(k(dichtst(k,q))-q);
                    if (x<d) { d=x; p=q; }
                }
            }
            if (spoor && !(d<=1e-7*std::max(1.,maat))) std::fprintf(stderr,"verdwijnend vlak: naad %d in hoekpunt %d op %g van de contactkromme\n",j,v,d);
            if (!(d<=1e-7*std::max(1.,maat)))
                throw NietOndersteund("afronden: naad van het volgende vlak kruist de contactkromme niet in een hoekpunt");
            eind_vrij[{j,v}]=p;
        }
    }

    std::vector<Stuk> uit;
    for (int f=0;f<nf;++f) {
        if (weg.count(f)) continue;
        auto& F=r.vlakken[f];
        Stuk s{F.d,F.zin,{}};
        std::vector<nurbs::Lus> reeksen,heel_lus;
        for (auto& l:F.lussen) {
            nurbs::Lus lus;
            for (int id:l) {
                int i=std::abs(id)-1;
                if (naad_deels.count(i)) {
                    auto rij=naad_stukken(i,!deels_M.count(f));
                    if (id>0) for (auto& x:rij) lus.push_back(x);
                    else for (auto x=rij.rbegin();x!=rij.rend();++x) lus.push_back(nurbs::keer(*x));
                    continue;
                }
                if (naad_weg.count(i)) {
                    if (auto vv=vervang.find(i);vv!=vervang.end()) {
                        const auto& rij=vv->second;
                        if (id>0) for (auto& x:rij) lus.push_back(x.second);
                        else for (auto x=rij.rbegin();x!=rij.rend();++x) lus.push_back(nurbs::keer(x->second));
                    }
                    continue;
                }
                if (auto kn=knijp_van.find(i);kn!=knijp_van.end()) {
                    // Op A knijpen de contactkrommen samen; op B de contactkromme van het knijpvlak.
                    if (f==kn->second.B) lus.push_back(id>0?kn->second.b:nurbs::keer(kn->second.b));
                    continue;
                }
                if (gekozen[i]) {
                    auto& a=rol_van[i];
                    if (deels_M.count(f) && over.count(i) && over[i].M==f) continue;  // hier is het vlak verdwenen
                    int z=f==a.L?0:1;
                    if (!a.nul[z]) lus.push_back(id>0?a.k[z]:nurbs::keer(a.k[z]));
                    continue;
                }
                auto& e=r.randen[i];
                Kromme k=e.k;
                P pa,pb;
                bool na=nieuw_eind(i,e.a,pa),nb=nieuw_eind(i,e.b,pb);
                if (na || nb) {
                    // Een nieuw eind voorbij het eind van de ribbe (een eindvlak dat de afronding pas
                    // voorbij het hoekpunt snijdt): de ribbe langs haar eigen eindvak verlengen.
                    const double ver=1e-5*std::max(1.,maat);
                    if (na && norm(k(dichtst(k,pa))-pa)>ver && dichtst(k,pa)==0) k=verleng_begin(k,pa);
                    if (nb && norm(k(dichtst(k,pb))-pb)>ver && dichtst(k,pb)==1) k=nurbs::keer(verleng_begin(nurbs::keer(k),pb));
                    double t0=na?dichtst(k,pa):0,t1=nb?dichtst(k,pb):1;
                    if (spoor && !(t0<t1))
                        std::fprintf(stderr,"vlak %d ribbe %d (%g,%g,%g)-(%g,%g,%g): t0 %g t1 %g pa (%g,%g,%g) pb (%g,%g,%g)\n",f,i,k(0).x,k(0).y,k(0).z,k(1).x,k(1).y,k(1).z,
                                     t0,t1,pa.x,pa.y,pa.z,pb.x,pb.y,pb.z);
                    k=deelkromme(k,t0,t1);
                    if (na) k.p.front()=pa;
                    if (nb) k.p.back()=pb;
                }
                lus.push_back(id>0?k:nurbs::keer(k));
            }
            if (deels_M.count(f) && !lus.empty()) {
                // Het vlak valt uiteen waar het verdwenen is: elke gesloten reeks krommen is een eigen vlak.
                const double kier=1e-7*std::max(1.,maat);
                nurbs::Lus deel;
                std::vector<nurbs::Lus> delen;
                for (std::size_t j=0;j<lus.size();++j) {
                    deel.push_back(lus[j]);
                    if (norm(lus[j].p.back()-lus[(j+1)%lus.size()].p.front())>kier) { delen.push_back(deel); deel.clear(); }
                }
                if (!deel.empty()) {
                    // De reeks loopt rond: het staartstuk hoort voor het eerste deel.
                    if (delen.empty()) delen.push_back(deel);
                    else { deel.insert(deel.end(),delen[0].begin(),delen[0].end()); delen[0]=deel; }
                }
                // Een lus zonder gat blijft een lus van het vlak; de andere reeksen gaan naar het vlak.
                if (delen.size()==1 && norm(delen[0].back().p.back()-delen[0].front().p.front())<=kier && deel.size()==lus.size()) heel_lus.push_back(delen[0]);
                else for (auto& d2:delen) reeksen.push_back(d2);
                continue;
            }
            if (!lus.empty()) s.lussen.push_back(sluit(f,lus));
        }
        if (deels_M.count(f)) {
            // Reeksen die op elkaar aansluiten horen bij dezelfde lus (een vlak met gaten in zijn rand; ook
            // reeksen uit verschillende lussen: de afronding verbindt het gat met de buitenrand). Elke
            // gesloten reeks is een eigen vlak.
            const double kier=1e-7*std::max(1.,maat);
            for (std::size_t x=0;x<reeksen.size();++x) {
                bool verder=true;
                while (verder && norm(reeksen[x].back().p.back()-reeksen[x].front().p.front())>kier) {
                    verder=false;
                    for (std::size_t y=x+1;y<reeksen.size();++y) if (norm(reeksen[y].front().p.front()-reeksen[x].back().p.back())<=kier) {
                        reeksen[x].insert(reeksen[x].end(),reeksen[y].begin(),reeksen[y].end());
                        reeksen.erase(reeksen.begin()+std::ptrdiff_t(y));
                        verder=true;
                        break;
                    }
                }
            }
            for (auto& d2:reeksen) {
                if (spoor) for (auto& x:d2) std::fprintf(stderr,"deels verdwenen vlak %d: stuk (%.9g,%.9g,%.9g)-(%.9g,%.9g,%.9g)\n",f,x.p.front().x,x.p.front().y,x.p.front().z,x.p.back().x,x.p.back().y,x.p.back().z);
                if (spoor) std::fprintf(stderr,"deels verdwenen vlak %d: einde deel\n",f);
                eis(norm(d2.back().p.back()-d2.front().p.front())<=kier,"afronden: deels verdwenen vlak sluit niet");
            }
            if (reeksen.size()>1 && !heel_lus.empty()) throw NietOndersteund("afronden: deels verdwenen vlak valt uiteen en heeft nog een hele lus");
            if (reeksen.size()<=1) {
                Stuk een{F.d,F.zin,{}};
                for (auto& d2:reeksen) een.lussen.push_back(sluit(f,d2));
                for (auto& d2:heel_lus) een.lussen.push_back(sluit(f,d2));
                if (!een.lussen.empty()) uit.push_back(een);
            } else for (auto& d2:reeksen) uit.push_back(Stuk{F.d,F.zin,{sluit(f,d2)}});
        }
        if (!s.lussen.empty()) uit.push_back(s);
    }
    // Raken door constructie (Romp::raak): het rolbalvlak raakt de twee vlakken waarop de bol rolt (de omhullende van de
    // bollen raakt elk vlak in de contactkromme), een bolhoek de afrondingen met zijn straal die erin uitlopen. Alleen
    // analytische dragers van een afronding met vaste straal; een afschuining raakt niets.
    std::vector<Raak> feiten;
    auto analytisch=[](const Drager& d) { return d.soort!=Drager::spline && !(d.soort==Drager::torus && d.R<0); };
    for (auto& [i,a]:rol_van) {
        nurbs::Lus lus;
        if (!a.nul[1]) lus.push_back(a.k[1]);
        if (!a.nul[0]) lus.push_back(nurbs::keer(a.k[0]));
        eis(!lus.empty(),"afronden: rolbalvlak zonder contactkrommen");
        uit.push_back(Stuk{a.vlak,a.zin,{sluit(vlak_id(i),lus)}});
        if (!afschuin && !a.variabel() && analytisch(a.vlak))
            for (const Vlak* F:{a.A,a.B}) if (analytisch(F->d)) feiten.push_back(Raak{a.vlak,F->d});
    }
    for (auto& s:knijpstukken) uit.push_back(s);
    // Bolhoeken.
    for (auto& [v,h]:hoeken) if (h.soort==2) {
        std::vector<Kromme> bogen;
        for (auto& l:lassen) if (l.f2==bol_id(v)) bogen.push_back(nurbs::keer(l.k));
        eis(!bogen.empty(),"afronden: bolhoek zonder bogen");
        nurbs::Lus lus{bogen[0]};
        std::vector<bool> op(bogen.size(),false); op[0]=true;
        for (std::size_t n=1;n<bogen.size();++n) {
            bool ok=false;
            for (std::size_t j=0;j<bogen.size() && !ok;++j) if (!op[j] && norm(bogen[j].p.front()-lus.back().p.back())<=tol*10) {
                lus.push_back(bogen[j]); op[j]=true; ok=true;
            }
            eis(ok,"afronden: bolhoek niet gesloten");
        }
        Drager d;
        if (afschuin) {
            // Drie afschuiningen in één hoek: elk eindigt in het dwarsvlak door het middelpunt van de hoekbol met de
            // koorde tussen twee van zijn raakpunten; de drie koorden sluiten de driehoek door de drie raakpunten
            // (de koorde van het bolstuk), een vlak. Uitwendige normaal zoals die van de bol.
            eis(lus.size()==3,"afschuinen: hoek van drie afschuiningen zonder drie koorden");
            const P p0=lus[0].p.front(),p1=lus[1].p.front(),p2=lus[2].p.front();
            P n=kruis(p1-p0,p2-p0);
            eis(norm(n)>tol*tol,"afschuinen: hoek van drie afschuiningen zonder vlak");
            n=een(n);
            if (dot(n,p0-h.c)<0) n=n*-1.;
            d.soort=Drager::vlak; d.o=p0; d.z=n; d.x=een(p1-p0);
            uit.push_back(Stuk{d,rol_van[h.gekozen[0]].sigma<0,{lus}});
            continue;
        }
        d.soort=Drager::bol; d.o=h.c; d.r=h.R;
        // Het hoekstuk rond de evenaar van zijn bol, ver van beide polen.
        P m{};
        for (auto& k:lus) for (int j=0;j<8;++j) m=m+een(k(j/8.)-h.c);
        d.x=een(m);
        P as=std::abs(d.x.x)<=std::abs(d.x.y) && std::abs(d.x.x)<=std::abs(d.x.z)?P{1,0,0}:std::abs(d.x.y)<=std::abs(d.x.z)?P{0,1,0}:P{0,0,1};
        d.z=een(kruis(d.x,as));
        uit.push_back(Stuk{d,rol_van[h.gekozen[0]].sigma<0,{lus}});
        for (int j:h.gekozen) if (auto a=rol_van.find(j);a!=rol_van.end())
            if (!a->second.variabel() && a->second.r==h.R && analytisch(a->second.vlak)) feiten.push_back(Raak{d,a->second.vlak});
    }
    Romp nieuw=naai(uit);
    nieuw.afwijking=afwijking;
    nieuw.raak=std::move(feiten);
    return nieuw;
}
}

Romp afronden(const Romp& r,const std::vector<Keuze>& keuzes,double straal) {
    Romp u=bewerk(r,keuzes,straal,false);
    erf_raak(u,r);
    return u;
}
Romp afronden(const Romp& r,const std::vector<Keuze>& keuzes,const std::vector<std::pair<P,double>>& verloop) {
    eis(!verloop.empty(),"afronden: leeg verloop");
    double grootste=0;
    for (auto& v:verloop) grootste=std::max(grootste,v.second);
    return bewerk(r,keuzes,grootste,false,true,nullptr,&verloop);
}
Romp afschuinen(const Romp& r,const std::vector<Keuze>& keuzes,double afstand) {
    Romp u=bewerk(r,keuzes,afstand,true);
    erf_raak(u,r);
    return u;
}
}
