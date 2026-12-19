// Rolbol langs een bicubische grafiek z = h(x,y) tegen een staand vlak.
#include "instructie.h"
#include "vrij11.h"
#include "wis.h"

namespace wkern::vrij11 {
namespace {

// Bicubische grafiek z=h(x,y). De rolbol raakt ook het vlak y=0.
// Eerst rollen op de veeltermvoortzetting en pas dan trimmen op x=0 en x=b.
struct Koepel {
    const Lap& lap;
    double b,d,r;

    void toets() const {
        const Rij knopen{0,0,0,0,1,1,1,1};
        eis(lap.gu==3 && lap.gv==3 && lap.ku==knopen && lap.kv==knopen,
            "rolbol vraagt een bicubische Bezier-lap");
        eis(b>0 && r>0 && d>2*r,"onvoldoende ruimte voor de rolbol");
        double laag=lap.p[0][0].z,px=0,xx=0,xy=0,yy=0;
        auto z=[&](int i,int j){return lap.p[i][j].z;};
        for (int i=0;i<4;++i) for (int j=0;j<4;++j) {
            P p=lap.p[i][j];
            eis(p.x==i*b/3 && p.y==j*d/3 && lap.w[i][j]==1,
                "rolbol vraagt een regelmatig rechthoekig rooster");
            laag=std::min(laag,p.z);
            if (i<3) px=std::max(px,3*instr::abs(z(i+1,j)-p.z)/b);
            if (i<2) xx=std::max(xx,6*instr::abs(z(i+2,j)-2*z(i+1,j)+p.z)/(b*b));
            if (j<2) yy=std::max(yy,6*instr::abs(z(i,j+2)-2*z(i,j+1)+p.z)/(d*d));
            if (i<3 && j<3)
                xy=std::max(xy,9*instr::abs(z(i+1,j+1)-z(i,j+1)-z(i+1,j)+p.z)/(b*d));
        }
        // Op -r <= x <= b+r is de som van de absolute Bernsteinfuncties
        // van graad n hoogstens f^n. De rijsom begrenst de Hessiaannorm K.
        const double f=1+2*r/b, k=std::max(xx*f,yy*f*f*f)+xy*f*f;
        eis(laag-r*px*f*f>r,"de rolboog kan de vloer raken");
        eis(r*k<0.4,"kromming te groot voor een unieke rolboog");
    }

    struct Raak {
        double h,p,q,l,n; // p=h_x, q=h_y, l²=1+p², n²=l²+q²
    };

    // Ook buiten de lap geldig. De drie afgeleideverschillen zijn de
    // stuurpunten van de kwadratische afgeleide, op schaal 3 na.
    Raak evalueer(double x,double y) const {
        const double u=x/b,v=y/d;
        auto kubiek=[](double t,double a,double c,double e,double g) {
            const double s=1-t;
            return s*s*(s*a+3*t*c)+t*t*(3*s*e+t*g);
        };
        auto afgeleide=[](double t,double a,double c,double e,double g) {
            const double s=1-t;
            return 3*(s*s*(c-a)+2*s*t*(e-c)+t*t*(g-e));
        };
        double z[4],zy[4];
        for (int i=0;i<4;++i) {
            const auto& a=lap.p[i];
            z[i]=kubiek(v,a[0].z,a[1].z,a[2].z,a[3].z);
            zy[i]=afgeleide(v,a[0].z,a[1].z,a[2].z,a[3].z)/d;
        }
        const double h=kubiek(u,z[0],z[1],z[2],z[3]);
        const double p=afgeleide(u,z[0],z[1],z[2],z[3])/b;
        const double q=kubiek(u,zy[0],zy[1],zy[2],zy[3]);
        return {h,p,q,instr::sqrt(1+p*p),instr::sqrt(1+p*p+q*q)};
    }

    // Raakpunt (x,y,h) bij gegeven abscis X op de omhullende. Het bolcentrum
    // C=(x+rp/n,r,h-r/n) heeft raakrichting (1,0,p). De boog in zijn
    // normaalvlak is C+r(-p sin(t)/l,-cos(t),sin(t)/l).
    // Voor het eindpunt op het dak ligt x zelf vast op X.
    Raak los_op(double X,double sinus,bool op_dak) const {
        double x=X,y=r;
        for (int i=0;i<160;++i) {
            const auto a=evalueer(x,y);
            // Beide normalisaties van de helling zijn 1-Lipschitz. Deze
            // afbeelding houdt |x-X| <= r en 0 <= y <= 2r invariant en heeft
            // contractiefactor <= 2rK < 0.8. Fout <= 5 maal het residu.
            const double xn=op_dak ? X : X+r*a.p*(sinus/a.l-1/a.n);
            const double yn=r*(1-a.q/a.n);
            if (instr::abs(xn-x)+instr::abs(yn-y)<=2e-14*r) return a;
            x=xn;
            y=yn;
        }
        throw NietOndersteund("rolbol convergeert niet nauwkeurig genoeg");
    }

    struct Grens { double y,hoek; };
    Grens grens(double X) const {
        const auto a=los_op(X,0,true);
        return {r*(1-a.q/a.n),wis::atan2(a.l,a.q)};
    }

    struct Boog { double y,z,l; };
    Boog boog(double X,double t) const {
        const double s=wis::sin(t);
        const auto a=los_op(X,s,false);
        return {r*(1-wis::cos(t)),a.h+r*(s/a.l-1/a.n),a.l};
    }

    // Elke bol blijft onder het dak. Zijn bovenhelft heeft Hessiaan
    // <= -I/r, dus het verschil h-bol is strikt convex met minimum nul
    // in het raakpunt. De boog is een grafiek (y stijgt met t), en de
    // unieke aansluiting bij vaste X ligt op de hoek van grens(X).
    M doorsnede(double X) const {
        const auto g=grens(X);
        // Op de boog is de normaalcomponent langs z gelijk aan sin(t)/l.
        // Met dy=r sin(t) dt volgt dA=r l dX dt, ook in de limiet t=0.
        M ronding=integraal(0,g.hoek,[&](double t) {
            const auto a=boog(X,t);
            return M{r*wis::sin(t)*a.z,r*a.l};
        });
        return ronding+integraal(g.y,d,[&](double y) {
            const auto a=evalueer(X,y);
            return M{a.h,a.n};
        });
    }

    void meet(Bouw& uit) const {
        uit.m+=integraal(0,b,[&](double x) {
            M m=doorsnede(x);
            m.a+=boog(x,0).z+evalueer(x,d).h;
            return m;
        });
        const M zij=doorsnede(0)+doorsnede(b);
        uit.m.a+=b*d+zij.v;
        uit.m.da+=zij.dv;
        uit.vlakken["other"]+=2;
        uit.vlakken["plane"]+=5;
    }

    void net(Bouw& uit) const {
        constexpr int nx=128*verfijning,nb=48*verfijning,ny=128*verfijning,n=nb+ny;
        struct Knoop { Id top,voet; };
        std::array<Knoop,n+1> vorig{},rij{};
        const Id midden=uit.punt({b/2,d/2,0});
        auto wand=[&](Knoop a,Knoop c) {
            uit.vierhoek(a.voet,c.voet,c.top,a.top);
            uit.driehoek(midden,c.voet,a.voet);
        };
        for (int i=0;i<=nx;++i) {
            const double x=b*i/nx;
            const auto g=grens(x);
            for (int j=0;j<=n;++j) {
                P p;
                if (j<nb) {
                    const auto a=boog(x,g.hoek*j/nb);
                    p={x,a.y,a.z};
                } else {
                    const double y=j==n ? d : g.y+(d-g.y)*(j-nb)/ny;
                    p={x,y,evalueer(x,y).h};
                }
                rij[j]={uit.punt(p),geen};
                if (!i || i==nx || !j || j==n) rij[j].voet=uit.punt({p.x,p.y,0});
                if (j && i) uit.vierhoek(vorig[j-1].top,rij[j-1].top,rij[j].top,vorig[j].top);
                if (j && !i) wand(rij[j],rij[j-1]);
                if (j && i==nx) wand(rij[j-1],rij[j]);
            }
            if (i) {
                wand(vorig[0],rij[0]);
                wand(rij[n],vorig[n]);
            }
            vorig=rij;
        }
    }
};

} // namespace

void rol(Bouw& b,const Op& o) {
    eis(o.data.size()==1,"rolstraal ontbreekt");
    Koepel k{o.lap,o.lap.p.back().front().x,o.lap.p.front().back().y,o.data[0]};
    k.toets();
    k.meet(b);
    k.net(b);
}

} // namespace wkern::vrij11
