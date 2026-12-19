// Rolbolovergang van een verticale paal naar een gekromde basis (x-cilinder of bolkap) in het lusmodel.
#include "rol9.h"
#include "wis.h"

namespace wkern::bew {
namespace {
struct Contact {
    P c,a,b,top;
};
P op(P p,int k,R x){p[k]=x;return p;}
Vec coord(P p){return {ben(p[0]),ben(p[1]),ben(p[2])};}
Contact raak(const Rol& g,P x,P n){
    auto c=x+n*(g.s+g.r);
    auto v=c-g.c;
    if(!g.bol) v[0]=0;
    v[2]=0;
    R d=g.straal+g.r;
    v[2]=wortel(d*d-dot(v,v));
    c[2]=g.c[2]+v[2];
    P b=c-n*g.r;
    return {c,c-v*(g.r/d),b,op(b,2,g.top)};
}

// De meetroute integreert over de hele boog. In de uitvoer
// verdelen we de paal in korte stukken voor de parameterkrommen.
void paal(const Rol& g,Model& m,Lus& voet){
    Lus top;
    auto strook=[&](P x,P y,P n,P u,bool recht){
        auto a=raak(g,x,n),b=raak(g,y,u);
        Vec p=coord(x),q=coord(y),z=coord(n),o=coord(g.c);
        double r=ben(g.r),s=ben(g.s),d=ben(g.straal)+r;
        bool bol=g.bol;
        auto baan=[=](double t,int j){
            double h=recht?0.:t*0.1963495408493620774;
            double vx=z[0]*wis::cos(h)-z[1]*wis::sin(h),vy=z[1]*wis::cos(h)+z[0]*wis::sin(h);
            double cx=p[0]+t*(q[0]-p[0])+(s+r)*vx,cy=p[1]+(s+r)*vy;
            double dx=bol?cx-o[0]:0.,dy=cy-o[1];
            double dz=std::sqrt(d*d-dx*dx-dy*dy);
            if(j==0) return Vec{cx,cy,o[2]+dz};
            if(j==1) return Vec{cx-r*dx/d,cy-r*dy/d,o[2]+dz-r*dz/d};
            return Vec{cx-r*vx,cy-r*vy,o[2]+dz};
        };
        Rand laag(a.a),hoog(a.b),terug(b.b);
        laag.soort=hoog.soort=terug.soort="raak";
        laag.baan=[baan](double t){return baan(t,1);};
        hoog.baan=[baan](double t){return baan(t,2);};
        terug.baan=[baan](double t){return baan(1-t,2);};
        voet.push_back(laag);
        m.stukken.push_back({"rolrand",{},{},g.r,0,{{laag,boog(b.a,b.c),terug,boog(a.b,a.c)}},
                             m.deel,[baan](double t){return baan(t,0);}});
        if(recht){
            top.push_back(a.top);
            m.vlak({hoog,b.b,b.top,a.top});
        } else {
            auto k=op(x,2,g.top);
            top.push_back(boog(a.top,k));
            m.cilinder({hoog,b.b,boog(b.top,k),a.top},x,as(2),g.s);
        }
    };
    auto richting=[](int j)->P{
        if(!(j%8)) return as(j%16?0:1)*((j==0 || j==32 || j==24)?-1:1);
        auto h=pi()*(j>24?j-40:j-8)/16;
        return {cos(h),sin(h),0};
    };
    auto lijn=[&](P x,P y,P n){
        if(g.a!=g.b) for(int j=0;j<4;++j)
            strook(x+(y-x)*j/4,x+(y-x)*(j+1)/4,n,n,true);
    };
    P l{g.a,g.y,0},b{g.b,g.y,0};
    lijn(l,b,-as(1));
    for(int j=0;j<32;++j){
        if(j==16) lijn(b,l,as(1));
        auto x=j<16?b:l;
        strook(x,x,richting(j),richting(j+1),false);
    }
    m.vlak(top);
}
void onderbouw(const Rol& g,Model& m,Lus gat){
    P a,b,n;
    R r=g.straal;
    std::array<P,4> radiaal;
    if(g.bol){
        r=g.buiten;
        n=as(2);
        a=op(g.c,2,g.voet);
        b=op(g.c,2,g.c[2]+wortel(g.straal*g.straal-r*r));
        radiaal={as(0),as(1),-as(0),-as(1)};
    } else {
        n=as(0);
        a=op(g.c,0,g.links); b=op(g.c,0,g.rechts);
        auto u=(as(1)+as(2))/wortel(2),v=(as(2)-as(1))/wortel(2);
        radiaal={u,v,-u,-v};
    }
    Lus begin,eind;
    for(int j=0;j<4;++j){
        auto x=radiaal[j]*r,y=radiaal[(j+1)%4]*r;
        begin.push_back(boog(a+x,a));
        eind.push_back(boog(b+x,b));
        Lus l{boog(a+x,a),a+y,boog(b+y,b),b+x};
        if(!g.bol && j==0)
            m.stukken.push_back({"dakcilinder",a,n,r,0,{l,gat},m.deel});
        else m.cilinder(l,a,n,r);
    }
    m.vlak(keer(begin));
    if(g.bol) m.stukken.push_back({"dakbol",g.c,as(0),g.straal,0,{eind,gat},m.deel});
    else m.vlak(eind);
}
}
bool rol9(const Ops& ops,Model& m){
    Rol g{};
    if(!rolbasis9(ops,m,g)) return false;
    rolmaat9(g,m);
    Lus voet;
    paal(g,m,voet);
    onderbouw(g,m,keer(voet));
    return true;
}
}
