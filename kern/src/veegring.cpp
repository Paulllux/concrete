// Algemene tuimeling van een ring om twee assen, ook met een booleaanse
// bewerking tussen twee zulke vegen. De omhullende bestaat uit twee
// contactbladen (de punten waar n.v = 0 op de buis) en de eindkappen in de
// begin- en eindstand. De algemene begrenzing (veegtrim) snijdt ze tegen
// elkaar en houdt wat op de rand van het resultaat ligt.
//
// Een singulier contactpunt, waar de snelheid van de middencirkel geen
// normale component heeft, wordt opgeblazen: rond dat punt in (u,t) lopen
// de lappen in poolcoordinaten, de pool zelf is een boog van de buiscirkel.
#include "veegtrim.h"
#include <algorithm>
#include <array>
#include <cstdlib>
#include <iostream>
#include <memory>
#include "wis.h"

namespace wkern::lichaam {
namespace {
V3 wentel(V3 x,V3 as,double h) {
    double c=wis::cos(h);
    return c*x+wis::sin(h)*kruis(as,x)+((1-c)*dot(x,as))*as;
}

struct Ringbaan {
    V3 A,B,z,n,c,x,y;
    double R,r,v,w,a,b;
    // Snelheid D van het punt van de middencirkel in de tussenstand
    // (voor de tweede draaiing), met d = D.e en l = D.z.
    struct Stand {V3 p,e;double d,l;};
    Stand stand(double u,double t) const {
        auto h=wentel(c-A,z,v*t);
        auto e=wis::cos(u)*x+wis::sin(u)*y;
        auto p=A+h+R*e-B;
        auto D=v*kruis(z,h)+w*kruis(n,p);
        return {p,e,dot(D,e),dot(D,z)};
    }
    // Afgeleiden van (d, l) naar u en t: [[d_u, d_t], [l_u, l_t]].
    std::array<double,4> jacobi(double u,double t) const {
        auto h=wentel(c-A,z,v*t);
        auto e=wis::cos(u)*x+wis::sin(u)*y,eu=-wis::sin(u)*x+wis::cos(u)*y;
        auto p=A+h+R*e-B;
        auto D=v*kruis(z,h)+w*kruis(n,p);
        auto Du=w*kruis(n,R*eu);
        auto ht=v*kruis(z,h);
        auto Dt=v*kruis(z,ht)+w*kruis(n,ht);
        return {dot(Du,e)+dot(D,eu),dot(Dt,e),dot(Du,z),dot(Dt,z)};
    }
    // Opgeblazen stand rond een singulier punt c (d = l = 0): het punt
    // c + s w, met (d, l) vervangen door (d, l)/s, ook in s = 0 (J w).
    // Dicht bij c verliest (d,l)/s cijfers (deling van een kleine, afgeronde
    // waarde): daar is (d,l)(c + s w)/s het gemiddelde van J(c + x s w) w over
    // x in [0,1], met Gauss-Legendre in vier punten (fout van orde s^8).
    Stand opgeblazen(double cu,double ct,double wu,double wt,double s) const {
        constexpr double s1=1e-2;
        auto st=stand(cu+s*wu,ct+s*wt);
        if(s>=s1) {st.d/=s;st.l/=s;return st;}
        static const double x[4]={.5-.5*.8611363115940526,.5-.5*.3399810435848563,.5+.5*.3399810435848563,.5+.5*.8611363115940526};
        static const double g[4]={.5*.3478548451374538,.5*.6521451548625461,.5*.6521451548625461,.5*.3478548451374538};
        double d=0,l=0;
        for(int k=0;k<4;++k) {
            auto J=jacobi(cu+x[k]*s*wu,ct+x[k]*s*wt);
            d+=g[k]*(J[0]*wu+J[1]*wt);
            l+=g[k]*(J[2]*wu+J[3]*wt);
        }
        st.d=d;
        st.l=l;
        return st;
    }
    V3 wereld(V3 q,double t) const {return B+wentel(q,n,w*t);}
    V3 richting(V3 q,double t) const {return wentel(q,n,w*t);}
    // punt op de buiscirkel bij hoek psi vanaf de richting (l,-d)/m
    V3 buis(const Stand& s,double cu,double su,double t) const {
        // U=(l e - d z)/m en V=(d e + l z)/m; cu,su zijn cos en sin van psi
        double m=wis::hypot(s.d,s.l);
        V3 U=(1/m)*(s.l*s.e-s.d*z),V=(1/m)*(s.d*s.e+s.l*z);
        return wereld(s.p+r*(cu*U+su*V),t);
    }
    V3 contact(int zijde,double u,double t) const {
        auto s=stand(u,t);
        return buis(s,zijde,0,t);
    }
    V3 normaal(int zijde,double u,double t) const {return normaal(zijde,stand(u,t),t);}
    V3 normaal(int zijde,const Stand& s,double t) const {
        double m=wis::hypot(s.d,s.l);
        return richting((zijde/m)*(s.l*s.e-s.d*z),t);
    }
    double afstand(V3 p,double t) const {
        auto q=wentel(p-B,n,-w*t)+B-A-wentel(c-A,z,v*t);
        double h=dot(z,q);
        return wis::hypot(h,norm(q-h*z)-R)-r;
    }
    // kleinste afstand over de hele beweging (negatief: binnen een stand)
    double diepte(V3 p) const {
        const int N=1024;
        std::vector<double> f(N+1);
        for(int i=0;i<=N;++i) f[i]=afstand(p,a+(b-a)*i/N);
        double best=*std::min_element(f.begin(),f.end());
        // verfijn de laagste plaatselijke minima
        std::vector<std::pair<double,int>> kand;
        for(int i=0;i<=N;++i) {
            bool links=i==0 || f[i]<=f[i-1],rechts=i==N || f[i]<=f[i+1];
            if(links && rechts) kand.push_back({f[i],i});
        }
        std::stable_sort(kand.begin(),kand.end());
        for(size_t k=0;k<kand.size() && k<4;++k) {
            int i=kand[k].second;
            double l=a+(b-a)*std::max(i-1,0)/N,h=a+(b-a)*std::min(i+1,N)/N;
            for(int it=0;it<60;++it) {
                double p1=l+(h-l)*.381966011250105,p2=h-(h-l)*.381966011250105;
                if(afstand(p,p1)<afstand(p,p2)) h=p2; else l=p1;
            }
            best=std::min(best,afstand(p,.5*(l+h)));
        }
        return best;
    }
};

// Een dal: langs een kromme in (u,t) komt (d,l) dicht bij nul zonder nulpunt.
// Dat is een vouw van (u,t) -> (d,l) waarvan het beeld net naast de oorsprong
// ligt. Dwars op het dal draait het contactpunt over een strook van breedte
// eps(t) half rond de buis (een gladde bocht met straal r), wat een rooster in
// (u,t) niet oplost. De lappen krijgen daarom parameters (w,t) langs het dal:
// het dal ligt op de vaste kolomgrens w = wk (de dalkromme is een ribbe). Een
// band van twee kolommen aan elke kant wordt herverdeeld: wk gaat naar het
// midden c(t) van het dal, de randen van de band blijven op hun plaats, en
// naar het dal toe rekt een analytische functie de strook tot breedte lambda
// op: G' = a ch/(1-a+a ch), ch = cosh(s/lambda), a = eps/(eps+lambda); dichtbij
// is G = eps sinh(s/lambda) (de hoek van het contact wordt de Gudermannfunctie
// van s/lambda), verder G' -> 1.
// De afbeelding is analytisch binnen elke kolom en rij van het rooster en
// alleen continu over hun grenzen (een lap heeft niet meer nodig). Buiten de
// rijen van het dal gaat de dalgrens lineair in t naar wk bij de eindstanden;
// de rekking verdwijnt aan de randen van die rijen met een hoge macht van de
// hoogte in de rij. De kolom van een singulier punt ligt buiten de band.
struct Dal {
    double wk=0,h=0,lam=0,T0=0,T1=0,ta=0,tb=0,c0=0,c1=0,eps2min=0;
    int j0=0,j1=0;                  // rijen van het dal
    std::vector<double> grens;      // rijgrenzen van het rooster
    std::vector<double> cc,ce;      // Chebyshevreeksen van c(t) en eps(t)^2 op [T0, T1]
    static double reeks(const std::vector<double>& c,double x) {
        double b1=0,b2=0;
        for(size_t k=c.size();k-->1;) {double b=2*x*b1-b2+c[k];b2=b1;b1=b;}
        return x*b1-b2+c[0];
    }
    double x(double t) const {return (2*t-(T0+T1))/(T1-T0);}
    double midden(double t) const {return reeks(cc,x(t));}
    // atanh(sqrt(y) T)/sqrt(y), analytisch voortgezet naar y <= 0
    static double F(double y,double T) {
        if(y>1e-3) {double r=std::sqrt(y);return wis::atanh(r*T)/r;}
        if(y<-1e-3) {double r=std::sqrt(-y);return wis::atan(r*T)/r;}
        double s=0,term=T;
        for(int k=0;k<40;++k) {s+=term/(2*k+1);term*=y*T*T;}
        return s;
    }
    static double macht(double x) {double y=x*x;y*=y;return y*y;}   // x^8
    double rek(double s,double b) const {   // G(s) voor s >= 0, b = 1 - a
        if(!(b>0)) return s;
        double z=s/(2*lam),r=wis::exp(-2*z);
        return s-2*lam*b*F(2*b-1,(1-r)/(1+r));
    }
    // u bij parameter w in rij j (t binnen die rij)
    double u(double w,double t,int j) const {
        double s=std::remainder(w-wk,2*PI);
        if(!(std::abs(s)<2*h)) return w;
        double bt,mu=0;
        if(j<j0) bt=c0+(wk-c0)*((T0-t)/(T0-ta));
        else if(j>j1) bt=c1+(wk-c1)*((t-T1)/(tb-T1));
        else {
            bt=midden(t);
            double th=(t-grens[j])/(grens[j+1]-grens[j]);
            mu=1;
            if(j==j1) mu*=1-macht(th);
            if(j==j0) mu*=1-macht(1-th);
        }
        double D=bt-wk,b=0;
        if(mu>0) {
            double e=std::sqrt(std::max(reeks(ce,x(t)),eps2min));
            b=mu*(lam/(e+lam));
        }
        double G=rek(std::abs(s),b)/rek(2*h,b);
        double v=s>=0?D+(2*h-D)*G:D-(D+2*h)*G;
        return w+(v-s);
    }
};

Ringbaan lees(const Json& tool,const Json& m) {
    if(!is_soort(tool,"torus") || m.size()!=5) weiger("tuimeling vraagt ring en twee assen");
    auto ring=lees_torus(tool);
    if(norm(m[3][1].v3())==0 || norm(m[4][1].v3())==0) weiger("tuimeling: ongeldige as");
    Ringbaan b{m[3][0].v3(),m[4][0].v3(),eenheid(m[3][1].v3()),eenheid(m[4][1].v3()),ring.c,{},{},
               ring.R,ring.r,m[3][2].num(),m[4][2].num(),m[1].num()*PI/180,m[2].num()*PI/180};
    if(norm(kruis(ring.as,b.z))>1e-12 || !(b.a<b.b)) weiger("tuimeling: eerste as niet evenwijdig aan ringas");
    if(!(ring.r>0 && ring.r<ring.R)) weiger("tuimeling: ring zonder gat");
    V3 h=std::abs(b.z[0])<.9?V3{1,0,0}:V3{0,1,0};
    b.x=eenheid(h-dot(h,b.z)*b.z);
    b.y=kruis(b.z,b.x);
    return b;
}

// Midden van het dal op t: het minimum van d^2 + l^2 langs u (Gauss-Newton,
// snel omdat (d,l) daar klein is). eps = |(d,l)| / |d(d,l)/du|: de breedte van
// de strook waarover het contact rond de buis draait.
bool dalpunt(const Ringbaan& b,double t,double& u,double& eps) {
    for(int it=0;it<100;++it) {
        auto s=b.stand(u,t);
        auto J=b.jacobi(u,t);
        double k2=J[0]*J[0]+J[2]*J[2];
        if(!(k2>0)) return false;
        double du=(s.d*J[0]+s.l*J[2])/k2;
        if(!(std::abs(du)<.05)) return false;
        u-=du;
        if(std::abs(du)<1e-14) {
            s=b.stand(u,t);
            J=b.jacobi(u,t);
            eps=wis::hypot(s.d,s.l)/wis::hypot(J[0],J[2]);
            return std::isfinite(eps);
        }
    }
    return false;
}

// Volg het dal vanaf een diep roosterpunt in beide richtingen van t. De rijen
// waarin de strook smaller is dan anderhalve lambda worden de rijen van het
// dal; c(t) en eps(t)^2 komen als Chebyshevreeksen over die rijen. jsing: rij
// van het singuliere punt (of -1); het dal mag daar niet in komen.
std::shared_ptr<const Dal> maak_dal(const Ringbaan& b,double u0,double t0,double lam,
                                    const std::vector<double>& grens,int jsing,double ustart,int NU) {
    auto D=std::make_shared<Dal>();
    D->lam=lam;
    D->grens=grens;
    const int nr=int(grens.size())-1;
    auto rij=[&](double t){int j=0;while(j+1<nr && t>=grens[j+1]) ++j;return j;};
    double u=u0,eps=0;
    if(!dalpunt(b,t0,u,eps)) weiger("tuimeling: midden van een dal niet gevonden");
    const double rand=1.5*lam,h=(b.b-b.a)/800;
    struct P {double t,u;};
    std::vector<P> spoor{{t0,u}};
    int jr[2]={rij(t0),rij(t0)};
    for(int r:{1,-1}) {
        double t=t0,uu=u,vorig=u,e=eps;
        int n=0;
        bool smal=true;   // nog binnen de smalle strook
        for(;;) {
            if(smal) jr[r>0]=rij(t);
            double eind=r>0?grens[jr[1]+1]:grens[jr[0]];
            if(!smal && (r>0?!(t<eind):!(t>eind))) break;
            if(++n>8000) weiger("tuimeling: dal zonder einde");
            double gok=n>1?2*uu-vorig:uu;
            double tn=t+r*h;
            if(!smal && (r>0?tn>eind:tn<eind)) tn=eind;
            gok=uu+(gok-uu)*(tn-t)/(r*h);
            t=tn;
            double un=gok;
            if(!dalpunt(b,t,un,e) || !(std::abs(un-gok)<(n>1?.25:5.)*h+1e-9)) weiger("tuimeling: dal niet te volgen langs t");
            vorig=uu;
            uu=un;
            spoor.push_back({t,uu});
            if(e>=rand) smal=false;
        }
    }
    std::stable_sort(spoor.begin(),spoor.end(),[](const P& p,const P& q){return p.t<q.t;});
    D->j0=jr[0];
    D->j1=jr[1];
    if(jsing>=0 && D->j0<=jsing && jsing<=D->j1) weiger("tuimeling: dal in de rij van een singulier contactpunt");
    D->T0=grens[D->j0];
    D->T1=grens[D->j1+1];
    constexpr int N=33;
    std::vector<double> fc(N),fe(N);
    double emin=1e300;
    for(int j=0;j<N;++j) {
        double x=wis::cos(PI*(N-1-j+.5)/N),t=.5*(D->T0+D->T1)+.5*(D->T1-D->T0)*x;
        size_t k=1;
        while(k+1<spoor.size() && spoor[k].t<t) ++k;
        const auto &p=spoor[k-1],&q=spoor[k];
        double uu=p.u+(q.u-p.u)*(t-p.t)/(q.t-p.t),e=0;
        if(!dalpunt(b,t,uu,e)) weiger("tuimeling: midden van een dal niet gevonden");
        fc[j]=uu;
        fe[j]=e*e;
        emin=std::min(emin,e);
    }
    auto coef=[&](const std::vector<double>& f) {
        std::vector<double> c(N,0);
        for(int k=0;k<N;++k) {
            double s=0;
            for(int j=0;j<N;++j) s+=f[j]*wis::cos(PI*k*(N-1-j+.5)/N);
            c[k]=(k?2.:1.)*s/N;
        }
        return c;
    };
    D->cc=coef(fc);
    D->ce=coef(fe);
    D->eps2min=.25*emin*emin;
    D->c0=D->midden(D->T0);
    D->c1=D->midden(D->T1);
    D->ta=grens.front();
    D->tb=grens.back();
    D->h=2*PI/NU;
    // De dalkromme wordt de kolomgrens wk = ustart + k h waarvoor de dalgrens het
    // minst ver hoeft te schuiven; de band (kolommen k-2 .. k+1) laat de kolom
    // van het singuliere punt (kolom 0) vrij.
    double best=1e300;
    for(int k=0;k<NU;++k) {
        if(jsing>=0 && (k<3 || k>NU-2)) continue;
        double wk=ustart+k*D->h,m=0;
        for(int i=0;i<=16;++i) {
            double t=D->T0+(D->T1-D->T0)*i/16;
            m=std::max(m,std::abs(std::remainder(D->midden(t)-wk,2*PI)));
        }
        if(m<best) {best=m;D->wk=wk;}
    }
    if(!(best<1.5*D->h)) weiger("tuimeling: dal te scheef voor een band van kolommen");
    // c(t) als waarde dicht bij wk (zelfde omwenteling)
    double sh=D->wk+std::remainder(D->c0-D->wk,2*PI)-D->c0;
    D->cc[0]+=sh;
    D->c0+=sh;
    D->c1+=sh;
    if(std::getenv("WKERN_TRIMSPOOR"))
        std::cerr<<"dal: rijen "<<D->j0<<" .. "<<D->j1<<", t "<<D->T0<<" .. "<<D->T1<<", midden "<<D->c0<<" .. "<<D->c1
                 <<", eps min "<<emin<<", wk "<<D->wk<<", verschuiving hoogstens "<<best<<"\n";
    return D;
}

// Lappen van een geveegde ring toevoegen aan de begrenzing.
void ringlappen(std::shared_ptr<const Ringbaan> T,int deel,Begrenzing& g) {
    const auto& b=*T;
    // Singuliere contactpunten: d = l = 0 (de middencirkel schuift langs
    // zichzelf; Whitney-paraplu van het spoor van de middencirkel). Zoek ze op
    // een rooster en los ze exact op met Newton.
    const int NU=8;
    double snel=std::abs(b.v)+std::abs(b.w);
    int nt=std::max(1,int(std::ceil((b.b-b.a)*snel/.5)));
    const double ht=(b.b-b.a)/nt;
    double groot=0;
    for(int j=0;j<=16;++j) for(int i=0;i<16;++i) {
        auto s=b.stand(2*PI*i/16,b.a+(b.b-b.a)*j/16);
        groot=std::max(groot,wis::hypot(s.d,s.l));
    }
    struct Sing {double u,t;};
    std::vector<Sing> sing;
    struct Kuil {double x,u,t;};
    std::vector<Kuil> kuilen;   // diepe minima zonder nulpunt: een dal
    {
        constexpr int MU=720,MT=400;
        std::vector<double> m((MU)*(MT+1));
        for(int j=0;j<=MT;++j) for(int i=0;i<MU;++i) {
            auto s=b.stand(2*PI*i/MU,b.a+(b.b-b.a)*j/MT);
            m[j*MU+i]=wis::hypot(s.d,s.l);
        }
        for(int j=0;j<=MT;++j) for(int i=0;i<MU;++i) {
            double x=m[j*MU+i];
            if(!(x<.02*groot)) continue;
            bool minimum=true;
            for(int dj=-1;dj<=1 && minimum;++dj) for(int di=-1;di<=1;++di) {
                int jj=j+dj,ii=(i+di+MU)%MU;
                if((di||dj) && jj>=0 && jj<=MT && m[jj*MU+ii]<x) {minimum=false;break;}
            }
            if(!minimum) continue;
            double u=2*PI*i/MU,t=b.a+(b.b-b.a)*j/MT;
            bool nul=false;
            for(int it=0;it<50;++it) {
                auto s=b.stand(u,t);
                if(wis::hypot(s.d,s.l)<1e-14*groot) {nul=true;break;}
                auto J=b.jacobi(u,t);
                double det=J[0]*J[3]-J[1]*J[2];
                if(!(std::abs(det)>1e-12*groot*groot)) break;
                double du=(J[3]*s.d-J[1]*s.l)/det,dt=(-J[2]*s.d+J[0]*s.l)/det;
                u-=du;t-=dt;
            }
            if(!nul || !(t>b.a && t<b.b)) {
                // Een plaatselijk minimum zonder nulpunt in de beweging: de bladen
                // zijn daar regelmatig. Is het diep, dan ligt het in een dal waar
                // het blad scherp buigt: daar komen lappen langs het dal.
                if(!(x>1e-6*groot)) weiger("tuimeling: bijna singulier contact van de middencirkel zonder nulpunt");
                if(x<5e-3*groot) kuilen.push_back({x,2*PI*i/MU,b.a+(b.b-b.a)*j/MT});
                continue;
            }
            u=std::remainder(u,2*PI);
            bool bekend=false;
            for(auto& q:sing) if(std::abs(std::remainder(q.u-u,2*PI))+std::abs(q.t-t)<1e-9) bekend=true;
            if(!bekend) sing.push_back({u,t});
        }
    }
    if(sing.size()>1) weiger("tuimeling: meer dan een singulier contactpunt");
    // Rooster in (u, t); een singulier punt komt in het midden van een cel.
    double ustart=0;
    size_t jsing=size_t(-1);   // index van de cel rond het singuliere punt
    std::vector<double> grens{b.a};
    if(sing.empty()) {
        for(int j=1;j<=nt;++j) grens.push_back(b.a+(b.b-b.a)*j/nt);
        grens.back()=b.b;
    } else {
        const auto q=sing[0];
        ustart=q.u-PI/NU;
        double t0=q.t-ht/2,t1=q.t+ht/2;
        if(!(t0>b.a+ht/4 && t1<b.b-ht/4)) weiger("tuimeling: singulier contactpunt bij een eindstand");
        int n0=std::max(1,int(std::ceil((t0-b.a)/ht-1e-9))),n1=std::max(1,int(std::ceil((b.b-t1)/ht-1e-9)));
        for(int j=1;j<=n0;++j) grens.push_back(b.a+(t0-b.a)*j/n0);
        grens.back()=t0;
        jsing=grens.size()-1;
        grens.push_back(t1);
        for(int j=1;j<=n1;++j) grens.push_back(t1+(b.b-t1)*j/n1);
        grens.back()=b.b;
    }
    // Een dal: de lappen krijgen parameters langs het dal (zie Dal).
    std::shared_ptr<const Dal> dal;
    if(!kuilen.empty()) {
        auto diep=*std::min_element(kuilen.begin(),kuilen.end(),[](const Kuil& p,const Kuil& q){return p.x<q.x;});
        dal=maak_dal(b,diep.u,diep.t,2*PI/NU/16,grens,jsing==size_t(-1)?-1:int(jsing),ustart,NU);
        for(auto& k:kuilen)
            if(!(k.t>dal->T0 && k.t<dal->T1 && std::abs(std::remainder(k.u-dal->midden(k.t),2*PI))<.05))
                weiger("tuimeling: meer dan een dal van bijna singulier contact");
    }
    auto Uw=[dal](double w,double t,int j){return dal?dal->u(w,t,j):w;};
    using Normaal=std::function<V3(double,double)>;
    auto lap=[&](Veld f,V3 buiten,std::string naam,Veld om,Normaal nf={},Normaal nom={}) {
        constexpr double h=1e-5;
        V3 nn=kruis(f(.5+h,.5)-f(.5-h,.5),f(.5,.5+h)-f(.5,.5-h));
        if(!(norm(nn)>0)) weiger("tuimeling: stilstaand stuk van de omhullende");
        Kandidaat k;
        const bool draai=dot(nn,buiten)<0;
        k.f=draai?om:f;
        k.buiten=draai?nom:nf;
        k.deel=deel;
        k.naam=naam;
        g.lappen.push_back(std::move(k));
    };
    for(int zijde:{1,-1}) for(int i=0;i<NU;++i) for(size_t j=0;j+1<grens.size();++j) {
        double u0=ustart+2*PI*i/NU,u1=ustart+2*PI*(i+1)/NU,t0=grens[j],t1=grens[j+1];
        if(i==0 && j==jsing) {
            // De cel rond het singuliere punt: vier lappen van het midden naar elke
            // zijde, in poolcoordinaten. In s = 0 is de lap een boog van de
            // buiscirkel (de opgeblazen pool), gedeeld met het andere blad.
            const double cu=sing[0].u,ct=sing[0].t;
            const V2 hoek[4]={{u0,t0},{u1,t0},{u1,t1},{u0,t1}};
            for(int k=0;k<4;++k) {
                V2 h0=hoek[k],h1=hoek[(k+1)%4];
                auto punt=[T,zijde,cu,ct,h0,h1](double s,double q) {
                    double wu=h0[0]+q*(h1[0]-h0[0])-cu,wt=h0[1]+q*(h1[1]-h0[1])-ct;
                    auto st=T->opgeblazen(cu,ct,wu,wt,s);
                    return T->buis(st,zijde,0,ct+s*wt);
                };
                auto nrm=[T,zijde,cu,ct,h0,h1](double s,double q) {
                    double wu=h0[0]+q*(h1[0]-h0[0])-cu,wt=h0[1]+q*(h1[1]-h0[1])-ct;
                    auto st=T->opgeblazen(cu,ct,wu,wt,s);
                    return T->normaal(zijde,st,ct+s*wt);
                };
                Veld f=[punt](double s,double q){return punt(s,q);};
                Veld om=[punt](double s,double q){return punt(s,1-q);};
                Normaal nf=[nrm](double s,double q){return nrm(s,q);};
                Normaal nom=[nrm](double s,double q){return nrm(s,1-q);};
                lap(f,nrm(.5,.5),"blad "+std::to_string(zijde)+" singulier "+std::to_string(k),om,nf,nom);
            }
            continue;
        }
        const int jj=int(j);
        Veld f=[T,Uw,zijde,u0,u1,t0,t1,jj](double s,double q){double t=t0+q*(t1-t0);return T->contact(zijde,Uw(u0+s*(u1-u0),t,jj),t);};
        Veld om=[T,Uw,zijde,u0,u1,t0,t1,jj](double s,double q){double t=t0+q*(t1-t0);return T->contact(zijde,Uw(u1+s*(u0-u1),t,jj),t);};
        Normaal nf=[T,Uw,zijde,u0,u1,t0,t1,jj](double s,double q){double t=t0+q*(t1-t0);return T->normaal(zijde,Uw(u0+s*(u1-u0),t,jj),t);};
        Normaal nom=[T,Uw,zijde,u0,u1,t0,t1,jj](double s,double q){double t=t0+q*(t1-t0);return T->normaal(zijde,Uw(u1+s*(u0-u1),t,jj),t);};
        lap(f,T->normaal(zijde,Uw(.5*(u0+u1),.5*(t0+t1),jj),.5*(t0+t1)),
            "blad "+std::to_string(zijde)+" u"+std::to_string(i)+" t"+std::to_string(j),om,nf,nom);
    }
    for(int kant:{-1,1}) for(int i=0;i<NU;++i) {
        double u0=ustart+2*PI*i/NU,u1=ustart+2*PI*(i+1)/NU,t=kant>0?b.b:b.a;
        const int jj=kant>0?int(grens.size())-2:0;
        auto kap=[T,Uw,kant,t,jj](double u,double q) {
            auto s=T->stand(Uw(u,t,jj),t);
            double psi=kant*PI*q;
            return T->buis(s,wis::cos(psi),wis::sin(psi),t);
        };
        Veld f=[kap,u0,u1](double s,double q){return kap(u0+s*(u1-u0),q);};
        Veld om=[kap,u0,u1](double s,double q){return kap(u1+s*(u0-u1),q);};
        double um=.5*(u0+u1);
        auto s=T->stand(Uw(um,t,jj),t);
        double m=wis::hypot(s.d,s.l);
        V3 U=(1/m)*(s.l*s.e-s.d*b.z),V=(1/m)*(s.d*s.e+s.l*b.z);
        double psi=kant*PI*.5;
        lap(f,T->richting(wis::cos(psi)*U+wis::sin(psi)*V,t),
            (kant<0?"begin u":"eind u")+std::to_string(i),om);
    }
}

double schaal(const Ringbaan& b) {
    V3 lo{1e300,1e300,1e300},hi=-1*lo;
    for(int j=0;j<=64;++j) for(int i=0;i<32;++i) for(int k=0;k<8;++k) {
        double t=b.a+(b.b-b.a)*j/64;
        auto s=b.stand(2*PI*i/32,t);
        double psi=2*PI*k/8;
        V3 q=b.wereld(s.p+b.r*(wis::cos(psi)*s.e+wis::sin(psi)*b.z),t);
        for(int a=0;a<3;++a){lo[a]=std::min(lo[a],q[a]);hi[a]=std::max(hi[a],q[a]);}
    }
    return norm(hi-lo);
}
}

bool tuimel_lokaal(const Json& tool,const Json& m);

void ring_tuimel(Schil& s,const Json& tool,const Json& m) {
    auto T=std::make_shared<const Ringbaan>(lees(tool,m));
    Begrenzing g;
    g.schaal=schaal(*T);
    g.cel=std::min(g.schaal/120,T->r/4);
    ringlappen(T,0,g);
    const double S=g.schaal;
    g.kies=[T,S](V3 x,int) {
        double d=T->diepte(x);
        if(d>-1e-9*S) return 1;
        if(d<-1e-6*S) return -1;
        return 0;
    };
    begrens(s,g);
}

// werkstuk = ["veeg", ring, beweging]; bewerking unie, verschil of doorsnede.
void ring_tuimel_bewerking(Schil& s,const Json& o) {
    auto G=o.veld("gereedschap"),W=o.veld("werkstuk"),bw=o.veld("beweging"),op=o.veld("bewerking");
    if(!W || W->size()!=3 || !op) weiger("bewerking van twee vegen vraagt werkstuk [veeg, ring, beweging]");
    auto TG=std::make_shared<const Ringbaan>(lees(*G,*bw));
    auto TW=std::make_shared<const Ringbaan>(lees((*W)[1],(*W)[2]));
    std::string soort=op->s;
    if(soort!="unie" && soort!="verschil" && soort!="doorsnede") weiger("onbekende bewerking van twee vegen: "+soort);
    Begrenzing g;
    g.schaal=std::max(schaal(*TG),schaal(*TW));
    g.cel=std::min(g.schaal/120,std::min(TG->r,TW->r)/4);
    // deel 0: werkstuk, deel 1: gereedschap
    ringlappen(TW,0,g);
    ringlappen(TG,1,g);
    if(soort=="verschil") g.keer[1]=true;
    const double S=g.schaal;
    g.kies=[TG,TW,S,soort](V3 x,int deel) {
        auto teken=[S](double d){return d>1e-9*S?1:(d<-1e-6*S?-1:0);};
        // eerst: ligt x op de rand van zijn eigen veeg
        double eigen=(deel?TG:TW)->diepte(x);
        if(eigen<-1e-6*S) return -1;
        if(!(eigen>-1e-9*S)) return 0;
        int ander=teken((deel?TW:TG)->diepte(x));
        if(ander==0) return 0;
        bool binnen=ander<0;
        if(soort=="unie") return binnen?-1:1;
        if(soort=="doorsnede") return binnen?1:-1;
        // verschil werkstuk - gereedschap
        if(deel==0) return binnen?-1:1;
        return binnen?1:-1;
    };
    // 1-Lipschitz maat, positief waar x zeker niet op de rand ligt: binnen de eigen veeg, of
    // aan de verkeerde kant van de andere. Een lap valt dan alleen weg als dat met marge op een
    // dicht rooster geldt (proefpunten alleen missen een klein behouden stuk, zoals de eindkap
    // van de ene veeg binnen de andere bij de doorsnede). diepte() is het minimum over een
    // rooster in t met verfijning: de aftrek dekt een gemist minimum.
    g.marge=[TG,TW,S,soort](V3 x,int deel) {
        const double eigen=(deel?TG:TW)->diepte(x),ander=(deel?TW:TG)->diepte(x);
        const bool buiten_weg=soort=="doorsnede" || (soort=="verschil" && deel==1);
        return std::max(-eigen,buiten_weg?ander:-ander)-2e-3*S;
    };
    begrens(s,g);
}
}
