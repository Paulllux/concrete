// Rolbolafronding tussen een vrij dak z = h(x,y) en een staande wand, als NURBS-lap.
#include "npas.h"
#include "wis.h"

namespace wkern::nurbs {
namespace {

// Draai de parameterrechthoek zodat de te bewerken ribbe v=0 wordt.
Lap kies_rand(const Lap& l,int nr) {
    l.toets();
    eis(nr>=0 && nr<4 && l.p.size()==std::size_t(l.gu+1) && l.p[0].size()==std::size_t(l.gv+1),
        "kies een van de vier randen van een Bezier-dak");
    Lap q=l;
    if (nr%2) {
        std::swap(q.gu,q.gv);
        std::swap(q.ku,q.kv);
        q.p.assign(q.gu+1,std::vector<P>(q.gv+1));
        q.w.assign(q.gu+1,Rij(q.gv+1));
    }
    for (int i=0;i<=q.gu;++i) for (int j=0;j<=q.gv;++j) {
        int u=nr==0?i:nr==1?l.gu-j:nr==2?l.gu-i:j;
        int v=nr==0?j:nr==1?i:nr==2?l.gv-j:l.gv-i;
        eis(l.w[u][v]==1,"rolbol op een rationeel dak nog niet ondersteund");
        q.p[i][j]=l.p[u][v];
        q.w[i][j]=1;
    }
    return q;
}

P op_hoogte(P p,double z) { return {p.x,p.y,z}; }

// Een bol raakt het dak z=h(x,y) en de staande wand y=0. De gekozen
// plaatselijke x-as loopt langs de voet van die wand. De aangrenzende
// wanden knippen de omhullende af, niet het pad van de middelpunten.
struct Rolbaan {
    const Lap& l;
    double r,b,d;
    P o,ex,ey;
    Rolbaan(const Lap& dak,double vloer,double straal):l(dak),r(straal) {
        o=op_hoogte(l.p[0][0],0);
        ex=op_hoogte(l.p.back()[0],0)-o;
        ey=op_hoogte(l.p[0].back(),0)-o;
        b=norm(ex);
        d=norm(ey);
        eis(b>0 && r>0 && d>2*r,"onvoldoende ruimte voor de rolbol");
        ex=ex/b;
        ey=ey/d;
        eis(kruis(ex,ey).z>0 && instr::abs(dot(ex,ey))<1e-12,"niet-rechthoekige dakprojectie");
        double laag=l.p[0][0].z,px=0,xx=0,xy=0,yy=0;
        const int m=l.gu,n=l.gv;
        auto z=[&](int i,int j){return l.p[i][j].z;};
        for (int i=0;i<=m;++i) for (int j=0;j<=n;++j) {
            P p=l.p[i][j];
            eis(norm(op_hoogte(p,0)-o-ex*(b*i/m)-ey*(d*j/n))<1e-10,
                "de rolbol vraagt een affiene grondprojectie van het dak");
            laag=std::min(laag,p.z);
            if (i<m) px=std::max(px,m*instr::abs(z(i+1,j)-p.z)/b);
            if (i<m-1) xx=std::max(xx,m*(m-1)*instr::abs(z(i+2,j)-2*z(i+1,j)+p.z)/(b*b));
            if (j<n-1) yy=std::max(yy,n*(n-1)*instr::abs(z(i,j+2)-2*z(i,j+1)+p.z)/(d*d));
            if (i<m && j<n)
                xy=std::max(xy,m*n*instr::abs(z(i+1,j+1)-z(i,j+1)-z(i+1,j)+p.z)/(b*d));
        }
        // De som van de absolute Bernsteinfuncties van graad g is op
        // [-r/b,1+r/b] hoogstens f^g. De grootste absolute rijsom K
        // begrenst de Hessiaan, ook op de voortzetting naast de wand.
        const double f=1+2*r/b,verleng=wis::pow(f,m-1);
        const double K=verleng*(std::max(xx/f,yy*f)+xy);
        eis(laag-r*px*verleng>vloer+r,"de rolboog kan de vloer raken");
        eis(r*K<.4,"kromming te groot voor een unieke rolboog");
    }

    struct Raak { double h,p,q,L,N; }; // hoogte, gradiënt en lengtes van (1,p) en (1,p,q)

    Raak evalueer(double x,double y) const {
        // De Casteljau ook buiten [0,1]. Het laatste verschil geeft
        // de afgeleide in de overeenkomstige coördinaat.
        auto som=[](double* a,int n,double t,double lengte,double& afgeleide) {
            for (int k=n;k>1;--k)
                for (int i=0;i<k;++i) a[i]+=t*(a[i+1]-a[i]);
            afgeleide=n*(a[1]-a[0])/lengte;
            return a[0]+t*(a[1]-a[0]);
        };
        double z[16],zy[16],a[16],p,rest;
        for (int i=0;i<=l.gu;++i) {
            for (int j=0;j<=l.gv;++j) a[j]=l.p[i][j].z;
            z[i]=som(a,l.gv,y/d,d,zy[i]);
        }
        double h=som(z,l.gu,x/b,b,p),q=som(zy,l.gu,x/b,b,rest);
        return {h,p,q,instr::sqrt(1+p*p),instr::sqrt(1+p*p+q*q)};
    }

    // Het bolcentrum C=(x+rp/N,r,h-r/N) beweegt langs (1,0,p).
    // De contactboog ligt in het normaalvlak en wordt beschreven door
    // C+r(-p sin(t)/L,-cos(t),sin(t)/L). Leg de abscis X op de boog
    // vast en los het raakpunt (x,y,h) op het dak op. Beide genormeerde
    // hellingen zijn 1-Lipschitz. De iteratie is contractief met factor
    // <= 2rK binnen |x-X| <= r en 0 <= y <= 2r.
    Raak raakpunt(double X,double sinus,bool op_dak) const {
        double x=X,y=r;
        for (int i=0;i<160;++i) {
            Raak a=evalueer(x,y);
            double xn=op_dak?X:X+r*a.p*(sinus/a.L-1/a.N),yn=r*(1-a.q/a.N);
            if (instr::abs(xn-x)+instr::abs(yn-y)<=2e-14*r) return a;
            x=xn;
            y=yn;
        }
        throw NietOndersteund("raakpunt van de rolbol convergeert onvoldoende");
    }
    double grens(double u) const {
        auto a=raakpunt(u*b,0,true);
        return r*(1-a.q/a.N)/d;
    }
    double hoek(double u) const {
        auto a=raakpunt(u*b,0,true);
        return wis::atan2(a.L,a.q);
    }
    P boog(double u,double t) const {
        double s=wis::sin(t);
        auto a=raakpunt(u*b,s,false);
        return {u*b,r*(1-wis::cos(t)),a.h+r*(s/a.L-1/a.N)};
    }
    P wereld(P p) const { return op_hoogte(o+ex*p.x+ey*p.y,p.z); }
};

// Tensorinterpolatie op Lobatto-punten. Pas y en z aan, x is lineair.
// De binnenknopen staan op de grenzen van de Bezierstukken.
using namespace pasvorm;
Rij knopen(int n) {
    Rij k(graad+1,0);
    for (int i=1;i<=n;++i) k.insert(k.end(),graad,double(i)/n);
    k.push_back(1);
    return k;
}

Lap pas(const Rolbaan& r,int nu,int nv) {
    const Interpolatie fit;
    Lap l{graad,graad,knopen(nu),knopen(nv),{},{}};
    l.p.assign(graad*nu+1,std::vector<P>(graad*nv+1));
    l.w.assign(l.p.size(),Rij(l.p[0].size(),1));
    for (int a=0;a<nu;++a) for (int b=0;b<nv;++b) {
        RijPolen tussen[graad+1];
        for (int i=0;i<=graad;++i) {
            double u=(a+fit.t[i])/nu,t=r.hoek(u);
            RijPolen p;
            for (int j=0;j<=graad;++j) p[j]=r.boog(u,t*((b+fit.t[j])/nv));
            auto q=fit.pas(p);
            for (int j=0;j<=graad;++j) tussen[j][i]=q[j];
        }
        for (int j=0;j<=graad;++j) {
            auto q=fit.pas(tussen[j]);
            for (int i=0;i<=graad;++i) {
                q[i].x=r.b*(a*graad+i)/(nu*graad);
                l.p[a*graad+i][b*graad+j]=r.wereld(q[i]);
            }
        }
    }
    l.toets();
    return l;
}

Lap benader(const Rolbaan& r,double& fout) {
    const double tol=std::min(1e-9,1e-8*r.r);
    for (int vakken=1;vakken<=64;vakken*=2) {
        int n=std::min(vakken,8),m=vakken/n;
        auto l=pas(r,n,m);
        // Onafhankelijk gelijkmatig rooster, inclusief de vier ribben
        // en de binnenknopen. Meet de afstand tot de rolbolomhullende.
        double maxfout=0;
        constexpr int per_vak=2*graad+1;
        for (int i=0;i<=n*per_vak && maxfout<tol;++i) {
            double u=double(i)/(n*per_vak),t=r.hoek(u);
            for (int j=0;j<=m*per_vak;++j) {
                double v=double(j)/(m*per_vak);
                maxfout=std::max(maxfout,norm(l(u,v).p-r.wereld(r.boog(u,t*v))));
            }
        }
        if (maxfout<tol) {
            fout=std::max(fout,maxfout);
            return l;
        }
    }
    throw NietOndersteund("gemeten fout van het rolbolvlak overschrijdt de tolerantie");
}
} // namespace

void rol_dak(Lichaam& g,const Lap& dak,double vloer,int nr,double straal) {
    Lap l=kies_rand(dak,nr);
    Rolbaan r(l,vloer,straal);
    Lap boog=benader(r,g.afwijking);
    g.voeg(boog);
    // De raaklijn op het dak is een gedeelde ribbe. De andere drie
    // randen van het dak blijven exacte deelkrommen van de invoer.
    auto rechts=rand(deel(l,0,r.grens(1)),1),links=rand(deel(l,0,r.grens(0)),3);
    auto achter=rand(l,2);
    g.trim(l,{keer(rand(boog,2)),rechts,achter,links});
    Lus onder;
    for (Lus boven:{Lus{rand(boog,0)},Lus{rand(boog,1),rechts},Lus{achter},Lus{links,rand(boog,3)}}) {
        P a=boven.front().p.front(),b=boven.back().p.back();
        P p=op_hoogte(a,vloer),q=op_hoogte(b,vloer);
        onder.push_back(lijn(p,q));
        boven.push_back(lijn(b,q));
        boven.push_back(keer(onder.back()));
        boven.push_back(lijn(p,a));
        g.vlak(keer(boven));
    }
    g.vlak(keer(onder));
}
} // namespace wkern::nurbs
