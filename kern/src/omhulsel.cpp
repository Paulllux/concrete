// Convex omhulsel van twee cirkels in verschillende vlakken (route "rond"):
//
//   ["rond", {"omhulsel": [{"middelpunt": c, "normaal": n, "straal": r}, {...}]}]
//
// De rand van het omhulsel bestaat uit lijnstukken P1 P2 tussen een punt van elke cirkel waar één
// vlak beide cirkels raakt en beide aan dezelfde kant laat (een steunvlak): het vlak bevat de raaklijnen
// van beide cirkels in P1 en P2. Langs zo'n lijnstuk is het raakvlak vast: het vlak is ontwikkelbaar.
// P1 = C1(t), P2 = C2(s) met
//
//   F(t, s) = (P2 - P1) . (T1(t) x T2(s)) = 0,   (c1 - P1) . m en (c2 - P2) . m van hetzelfde teken,
//   m = T1 x (P2 - P1).
//
// De paren (t, s) vormen een gesloten kromme. Snijdt elke cirkel het vlak van de andere, dan heeft elke
// cirkel een verborgen boog en een zichtbare boog (een vouwrand van het omhulsel). De kromme heeft dan
// vier bijzondere punten: twee waar de twee steunvlakken bij een punt van C1 samenvallen (het einde van
// de zichtbare boog van C1, F = F_s = 0) en twee voor C2 (F = F_t = 0). Daartussen lopen t en s beide
// monotoon; elk van de vier stukken geeft een vlak: het regelvlak tussen het stuk van C1 en dat van C2,
// geparametriseerd met lambda ~ t + s (dan zijn t en s gladde functies, ook in de bijzondere punten).
// De lijnstukken P1(lambda) en P2(lambda) worden samen als B-spline van graad 7 gepast tot 1e-11 van de
// maat (gemeten); het vlak is hun regelvlak. Randen: exacte cirkelbogen en de lijnstukken in de bijzondere
// punten.
//
// Ligt een cirkel geheel aan één kant van het vlak van de andere (dan is zijn schijf een vlak van het
// omhulsel), dan weigert de kern nog.
#include "rolbal.h"
#include "kern.h"
#include "parameters.h"
#include <algorithm>
#include <cmath>
#include <functional>
#include "wis.h"

namespace wkern::rolbal {
namespace {
constexpr double pi=3.14159265358979323846;
P een(P a) { double l=norm(a); eis(l>0,"omhulsel: nulrichting"); return a/l; }

struct Cirkel {
    P c,n,e,f;
    double r=0;
    P p(double t) const { return c+(e*wis::cos(t)+f*wis::sin(t))*r; }
    P raak(double t) const { return f*wis::cos(t)-e*wis::sin(t); }
    P straal(double t) const { return e*wis::cos(t)+f*wis::sin(t); }
};

struct Hulp {
    Cirkel a,b;
    double maat=1;
    double F(double t,double s) const { return dot(b.p(s)-a.p(t),kruis(a.raak(t),b.raak(s))); }
    double Ft(double t,double s) const { return dot(b.p(s)-a.p(t),kruis(a.straal(t)*-1.,b.raak(s))); }
    double Fs(double t,double s) const { return dot(b.p(s)-a.p(t),kruis(a.raak(t),b.straal(s)*-1.)); }
    bool steun(double t,double s) const {
        P m=kruis(a.raak(t),b.p(s)-a.p(t));
        double x=dot(m,a.c-a.p(t)),y=dot(m,b.c-b.p(s));
        return x*y>0;
    }
    // Wortels van g op [0, 2 pi) door bemonstering en halvering.
    static std::vector<double> wortels(const std::function<double(double)>& g,int n=720) {
        std::vector<double> uit;
        double x0=0,g0=g(0);
        for (int i=1;i<=n;++i) {
            double x1=2*pi*i/n,g1=g(x1);
            if (g0==0) uit.push_back(x0);
            else if ((g0<0)!=(g1<0) && g1!=0) {
                double lo=x0,hi=x1,glo=g0;
                for (int k=0;k<200 && hi-lo>1e-16*(1+std::abs(hi));++k) {
                    double m=(lo+hi)/2,gm=g(m);
                    if ((gm<0)==(glo<0)) { lo=m; glo=gm; } else hi=m;
                }
                uit.push_back((lo+hi)/2);
            }
            x0=x1; g0=g1;
        }
        return uit;
    }
    std::vector<double> s_bij(double t) const {
        std::vector<double> uit;
        for (double s:wortels([&](double s) { return F(t,s); })) if (steun(t,s)) uit.push_back(s);
        return uit;
    }
    std::vector<double> t_bij(double s) const {
        std::vector<double> uit;
        for (double t:wortels([&](double t) { return F(t,s); })) if (steun(t,s)) uit.push_back(t);
        return uit;
    }
    // Newton op F = 0, G = 0.
    template<class G,class Gt,class Gs>
    bool newton(double& t,double& s,G g,Gt gt,Gs gs) const {
        for (int i=0;i<80;++i) {
            double f=F(t,s),h=g(t,s);
            double a11=Ft(t,s),a12=Fs(t,s),a21=gt(t,s),a22=gs(t,s);
            double det=a11*a22-a12*a21;
            if (!(std::abs(det)>0)) return false;
            double dt=(f*a22-a12*h)/det,ds=(a11*h-a21*f)/det;
            t-=dt; s-=ds;
            if (std::abs(dt)+std::abs(ds)<1e-15) return true;
        }
        return std::abs(F(t,s))<1e-12*maat*maat;
    }
};

double hoek_bij(double x,double ref) {
    while (x-ref>pi) x-=2*pi;
    while (x-ref<=-pi) x+=2*pi;
    return x;
}

Cirkel lees(const parameters::W& w) {
    auto getal=[](const parameters::W& x) { eis(x.soort=='#',"omhulsel: getal verwacht"); return std::stod(x.s); };
    auto punt=[&](const parameters::W* x) {
        eis(x && x->soort=='[' && x->a.size()==3,"omhulsel: punt met drie getallen verwacht");
        return P{getal(x->a[0]),getal(x->a[1]),getal(x->a[2])};
    };
    Cirkel c;
    c.c=punt(w.veld("middelpunt"));
    c.n=een(punt(w.veld("normaal")));
    const auto* r=w.veld("straal");
    eis(r,"omhulsel: straal ontbreekt");
    c.r=getal(*r);
    eis(c.r>0,"omhulsel: straal moet positief zijn");
    P x=kruis(c.n,P{0,0,1});
    if (norm(x)<.5) x=kruis(c.n,P{1,0,0});
    // e loodrecht op n, f = n x e; zonder voorkeur: e langs n x z.
    c.e=een(kruis(x,c.n));
    c.f=kruis(c.n,c.e);
    return c;
}

// Cirkelboog van C(t0) naar C(t1) langs de cirkel (t1 > t0: linksom om n).
Kromme boog_op(const Cirkel& c,double t0,double t1) {
    return boog(c.c,t1>t0?c.n:c.n*-1.,c.p(t0),c.p(t1));
}
}

Romp omhulsel(const parameters::W& w) {
    eis(w.soort=='[' && w.a.size()==2,"omhulsel: twee cirkels verwacht");
    Hulp H{lees(w.a[0]),lees(w.a[1])};
    H.maat=std::max({1.,norm(H.a.c),norm(H.b.c),H.a.r,H.b.r});
    eis(norm(kruis(H.a.n,H.b.n))>1e-9,"omhulsel: cirkels in evenwijdige vlakken nog niet");
    // Snijdt elke cirkel het vlak van de andere?
    auto snijdt=[](const Cirkel& c,const Cirkel& v) {
        double h=dot(c.c-v.c,v.n),k=norm(kruis(c.n,v.n))*c.r;
        return std::abs(h)<k;
    };
    eis(snijdt(H.a,H.b) && snijdt(H.b,H.a),
        "omhulsel: een cirkel ligt aan één kant van het vlak van de andere (dan is zijn schijf een vlak): nog niet");
    // Zichtbare boog van C1: de t met steunvlakken, één aaneengesloten stuk (cyclisch).
    const int N=720;
    std::vector<char> zicht(N);
    for (int i=0;i<N;++i) zicht[i]=!H.s_bij(2*pi*i/N).empty();
    int begin=-1;
    for (int i=0;i<N;++i) if (zicht[i] && !zicht[(i+N-1)%N]) { eis(begin<0,"omhulsel: meer dan één zichtbare boog"); begin=i; }
    eis(begin>=0,"omhulsel: geen verborgen boog op de eerste cirkel");
    int eind=begin;
    while (zicht[(eind+1)%N]) eind=(eind+1)%N;
    // De samenvallende steunvlakken aan beide einden: F = F_s = 0.
    auto samen_t=[&](int i,double& t,double& s) {
        t=2*pi*i/N;
        auto ss=H.s_bij(t);
        eis(ss.size()==2,"omhulsel: geen twee steunvlakken naast het einde van de zichtbare boog");
        s=(ss[0]+hoek_bij(ss[1],ss[0]))/2;
        eis(H.newton(t,s,[&](double x,double y) { return H.Fs(x,y); },
                     [&](double x,double y) { return (H.Fs(x+1e-7,y)-H.Fs(x-1e-7,y))/2e-7; },
                     [&](double x,double y) { return (H.Fs(x,y+1e-7)-H.Fs(x,y-1e-7))/2e-7; }),
            "omhulsel: einde van de zichtbare boog niet gevonden");
    };
    double ta,sa,tb,sb;
    samen_t(begin,ta,sa);
    samen_t(eind,tb,sb);
    tb=hoek_bij(tb,ta); if (tb<=ta) tb+=2*pi;
    // Zichtbare boog van C2 en zijn einden: F = F_t = 0.
    std::vector<char> zicht2(N);
    for (int i=0;i<N;++i) zicht2[i]=!H.t_bij(2*pi*i/N).empty();
    int b2=-1;
    for (int i=0;i<N;++i) if (zicht2[i] && !zicht2[(i+N-1)%N]) { eis(b2<0,"omhulsel: meer dan één zichtbare boog op de tweede cirkel"); b2=i; }
    eis(b2>=0,"omhulsel: geen verborgen boog op de tweede cirkel");
    int e2=b2;
    while (zicht2[(e2+1)%N]) e2=(e2+1)%N;
    auto samen_s=[&](int i,double& t,double& s) {
        s=2*pi*i/N;
        auto tt=H.t_bij(s);
        eis(tt.size()==2,"omhulsel: geen twee steunvlakken naast het einde van de zichtbare boog");
        t=(tt[0]+hoek_bij(tt[1],tt[0]))/2;
        eis(H.newton(t,s,[&](double x,double y) { return H.Ft(x,y); },
                     [&](double x,double y) { return (H.Ft(x+1e-7,y)-H.Ft(x-1e-7,y))/2e-7; },
                     [&](double x,double y) { return (H.Ft(x,y+1e-7)-H.Ft(x,y-1e-7))/2e-7; }),
            "omhulsel: einde van de zichtbare boog niet gevonden");
    };
    double tc,sc,td,sd;
    samen_s(b2,tc,sc);
    samen_s(e2,td,sd);
    // Alles uitgerold rond (ta, sa): t in [ta, tb], s rond sa.
    tc=hoek_bij(tc,(ta+tb)/2); td=hoek_bij(td,(ta+tb)/2);
    sb=hoek_bij(sb,sa); sc=hoek_bij(sc,sa); sd=hoek_bij(sd,sa);
    if (sc<sd) { std::swap(sc,sd); std::swap(tc,td); }
    eis(ta<tc && tc<tb && ta<td && td<tb && sd<sa && sa<sc,"omhulsel: onverwachte opbouw van de steunvlakken");
    // Vier stukken van de kromme, elk van (t0, s0) naar (t1, s1) met t en s monotoon.
    struct Stukje { double t0,s0,t1,s1; };
    const Stukje stukken[4]={{ta,sa,tc,sc},{tc,sc,tb,sb},{ta,sa,td,sd},{td,sd,tb,sb}};
    std::vector<double> bijzonder_t={ta,tb,tc,td},bijzonder_s={sa,sb,sc,sd};
    const P binnen=(H.a.c+H.b.c)/2;
    std::vector<Stuk> vlakken;
    double afwijking=0;
    for (const auto& k:stukken) {
        const double Dt=k.t1-k.t0,Ds=k.s1-k.s0;
        // Punt bij lambda: F = 0 en (t - t0)/Dt + (s - s0)/Ds = 2 lambda; begin uit een tabel.
        const int M=2048;
        std::vector<double> T(M+1),S(M+1);
        T[0]=k.t0; S[0]=k.s0; T[M]=k.t1; S[M]=k.s1;
        auto los=[&](double l,double& t,double& s) {
            for (int i=0;i<100;++i) {
                double f=H.F(t,s),g=(t-k.t0)/Dt+(s-k.s0)/Ds-2*l;
                double a11=H.Ft(t,s),a12=H.Fs(t,s),a21=1/Dt,a22=1/Ds;
                double det=a11*a22-a12*a21;
                eis(std::abs(det)>0,"omhulsel: ontaarde stap");
                double dt=(f*a22-a12*g)/det,ds=(a11*g-a21*f)/det;
                t-=dt; s-=ds;
                if (std::abs(dt)+std::abs(ds)<1e-15) break;
            }
        };
        for (int i=1;i<M;++i) {
            double t=T[i-1],s=S[i-1];
            // Voorspel langs de vorige stap.
            if (i>1) { t+=T[i-1]-T[i-2]; s+=S[i-1]-S[i-2]; }
            else { t=k.t0+Dt/M; s=k.s0+Ds/M; }
            los(double(i)/M,t,s);
            T[i]=t; S[i]=s;
        }
        for (int i=1;i<=M;++i)
            eis((T[i]-T[i-1])*Dt>=-1e-12 && (S[i]-S[i-1])*Ds>=-1e-12,"omhulsel: t of s niet monotoon langs een stuk");
        auto punt=[&](double l,double& t,double& s) {
            if (l<=0) { t=k.t0; s=k.s0; return; }
            if (l>=1) { t=k.t1; s=k.s1; return; }
            int i=std::min(M-1,int(l*M));
            double x=l*M-i;
            t=T[i]+(T[i+1]-T[i])*x; s=S[i]+(S[i+1]-S[i])*x;
            los(l,t,s);
        };
        const double grens=1e-11*H.maat;
        auto pv=pas_graad([&](double l) {
                              double t,s; punt(l,t,s);
                              P p=H.a.p(t),q=H.b.p(s);
                              return std::vector<double>{p.x,p.y,p.z,q.x,q.y,q.z};
                          },
                          [](const std::vector<double>& x,const std::vector<double>& y) {
                              return std::max(norm(P{x[0]-y[0],x[1]-y[1],x[2]-y[2]}),norm(P{x[3]-y[3],x[4]-y[4],x[5]-y[5]}));
                          },grens,7,2,512);
        eis(pv.fout<=grens,"omhulsel: regelvlak niet binnen de grens gepast");
        afwijking=std::max(afwijking,pv.fout);
        Kromme k1,k2;
        k1.g=k2.g=pv.g; k1.k=k2.k=pv.knopen;
        for (auto& v:pv.polen) { k1.p.push_back({v[0],v[1],v[2]}); k2.p.push_back({v[3],v[4],v[5]}); }
        k1.w.assign(k1.p.size(),1.); k2.w=k1.w;
        k1.p.front()=H.a.p(k.t0); k1.p.back()=H.a.p(k.t1);
        k2.p.front()=H.b.p(k.s0); k2.p.back()=H.b.p(k.s1);
        Stuk st;
        st.d.soort=Drager::spline;
        st.d.lap=nurbs::regel(k1,k2);
        // Rand: C1 van t0 naar t1, lijnstuk, C2 van s1 naar s0, lijnstuk; gesplitst in de bijzondere punten.
        auto stukken_tussen=[](std::vector<double> bij,double x0,double x1) {
            std::vector<double> uit={x0};
            std::stable_sort(bij.begin(),bij.end());
            if (x1>x0) { for (double x:bij) if (x>x0+1e-12 && x<x1-1e-12) uit.push_back(x); }
            else { for (auto it=bij.rbegin();it!=bij.rend();++it) if (*it<x0-1e-12 && *it>x1+1e-12) uit.push_back(*it); }
            uit.push_back(x1);
            return uit;
        };
        nurbs::Lus lus;
        auto rt=stukken_tussen(bijzonder_t,k.t0,k.t1);
        for (std::size_t i=1;i<rt.size();++i) lus.push_back(boog_op(H.a,rt[i-1],rt[i]));
        lus.push_back(nurbs::lijn(H.a.p(k.t1),H.b.p(k.s1)));
        auto rs=stukken_tussen(bijzonder_s,k.s1,k.s0);
        for (std::size_t i=1;i<rs.size();++i) lus.push_back(boog_op(H.b,rs[i-1],rs[i]));
        lus.push_back(nurbs::lijn(H.b.p(k.s0),H.a.p(k.t0)));
        // Richting: linksom gezien van buiten (van het binnenpunt af).
        auto j=st.d.lap(.5,.5);
        P uitw=j.p-binnen;
        P n=kruis(j.du,j.dv);
        st.d.z=een(n);
        st.zin=dot(n,uitw)>0;
        P opp{};
        P vorige=lus.front()(0);
        for (auto& c:lus) for (int i=1;i<=16;++i) { P q=c(i/16.); opp=opp+kruis(vorige-j.p,q-j.p); vorige=q; }
        if (dot(opp,uitw)<0) {
            std::reverse(lus.begin(),lus.end());
            for (auto& c:lus) c=nurbs::keer(c);
        }
        st.lussen.push_back(lus);
        vlakken.push_back(std::move(st));
    }
    Romp romp=naai(vlakken);
    romp.afwijking=afwijking;
    return romp;
}
}
