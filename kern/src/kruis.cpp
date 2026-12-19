// Twee cilinders met kruisende assen: exacte B-rep, inhoud en net in de dwarskaart.
#include "kruis.h"
#include "netinstelling.h"
#include "vrij.h"
#include "paarinhoud.h"
#include "boogflux.h"
#include "snijrand.h"
#include "dwars.h"
#include <algorithm>
#include <cmath>
#include <map>
#include <tuple>
#include "wis.h"

namespace wkern::vrij {
namespace {
using namespace dwarsvlak;

// Binnen een open strook zijn de rechthoekshoeken en alle snijpunten
// affien in a=sqrt(A), b=sqrt(B). Bij de bol komt h=sqrt(A-B) erbij.
struct L {
    Q k,a,b,h;
};
L operator+(const L& x,const L& y) { return {x.k+y.k,x.a+y.a,x.b+y.b,x.h+y.h}; }
L operator-(const L& x,const L& y) { return {x.k-y.k,x.a-y.a,x.b-y.b,x.h-y.h}; }
L operator*(const L& x,const Q& y) { return {x.k*y,x.a*y,x.b*y,x.h*y}; }
struct T { L y,z; int paar=-1; unsigned masker=0; };
struct Stuk { T p,q; Id drager; int zin; bool boog=false; };
struct Snede {
    X x;
    Q w; // gemeenschappelijke wortel op het scheidingsvlak
    struct Waarde { Q k,m; }; // k + m sqrt(w)
    Waarde plaats,a,b,h;
    struct Knoop { Waarde y,z; Id index; unsigned masker=0; };
    int rang=0;
    std::array<unsigned,64> masker{};
    std::vector<Knoop> knopen;
};
using W=Snede::Waarde;
W operator+(const W& a,const W& b) { return {a.k+b.k,a.m+b.m}; }
W operator-(const W& a,const W& b) { return {a.k-b.k,a.m-b.m}; }
W operator*(const W& a,const Q& s) { return {a.k*s,a.m*s}; }
int teken(W a,const Q& w) {
    int k=a.k.teken(),m=a.m.teken();
    if (!m || m==k) return k;
    if (!k) return m;
    return k*vergelijk(kw(a.k),kw(a.m)*w);
}
W vul(const Snede& s,const L& x) { return W{x.k,0}+s.a*x.a+s.b*x.b+s.h*x.h; }
void wortel(Snede& s,W& v,const Q& w) {
    if (w.teken()<=0) return;
    if (w.rationaal()) {
        Q a=Q::wortel(w.breuk());
        if (a.rationaal()) { v.k=a; return; }
    }
    if (s.w.teken() && vergelijk(s.w,w)) throw std::logic_error("onafhankelijke grenswortels");
    s.w=w; v.m=1;
}
Snede grens(const Basis& f,Q x) {
    Snede s{};
    s.x=x.reeel(); s.plaats.k=x;
    auto A=f.A(x),B=f.B(x);
    auto breedte=[&](W& t,const Q& q) {
        if (f.haaks && q.rationaal() && q.teken()>0) t.k=Q::wortel(q.breuk());
        else wortel(s,t,q);
    };
    breedte(s.a,A); breedte(s.b,B);
    if (f.bol && B.teken()>=0) wortel(s,s.h,A-B);
    return s;
}

// Bij een kapwissel is x de reeds geïsoleerde parameter, x²=w.
// Als alle coëfficiënten lineair zijn in w kunnen de andere coördinaten
// meteen als derdegraadsveeltermen in x worden opgeslagen.
std::optional<algebra::Punt> kapknoop(const Snede& s,const V& a,const V& b) {
    std::array<std::array<algebra::Breuk,4>,3> c;
    Z d=1;
    for (int j=0;j<3;++j) {
        auto& v=c[j];
        if (!a[j].lineair(s.w,v[0],v[2]) || !b[j].lineair(s.w,v[1],v[3])) return {};
        for (auto& k:v) if (k.n.bits()>1 && vergelijk(k.n,d))
            d=(d/ggd(d,k.n))*k.n;
    }
    std::array<Poly,3> rij;
    int zin=s.plaats.m.teken();
    for (int j=0;j<3;++j) {
        std::vector<Z> v;
        for (auto& k:c[j]) v.push_back(k.teken() ? k.t*(d/k.n):Z(0));
        if (zin<0) { v[1]=-v[1]; v[3]=-v[3]; }
        rij[j]=Poly(std::move(v));
    }
    return algebra::Punt(s.x,std::move(rij),d);
}
algebra::Punt knoop(const Basis& f,const Snede& s,W y,W z) {
    V a,b;
    for (int j=0;j<3;++j) {
        auto t=W{f.o[j],0}+s.plaats*f.ex[j]+y*f.ey[j]+z*f.ez[j];
        a[j]=std::move(t.k); b[j]=std::move(t.m);
    }
    if (f.trim && s.plaats.m.teken()) if (auto p=kapknoop(s,a,b)) return *p;
    return radicaalpunt(std::move(a),std::move(b),s.w);
}
Id zet(BRep& b,const Basis& f,Snede& s,const T& a) {
    unsigned m=a.paar<0?0:s.masker[a.paar];
    if (m) for (auto& k:s.knopen) if (k.masker==m) return k.index;
    W y=vul(s,a.y),z=vul(s,a.z);
    if (!m) for (auto& k:s.knopen)
        if (!teken(y-k.y,s.w) && !teken(z-k.z,s.w)) return k.index;
    Id j=Id(b.vrij->knopen.size());
    b.vrij->knopen.push_back(knoop(f,s,y,z));
    s.knopen.push_back({y,z,j,m});
    return j;
}

struct Lijn { Q y,z; L d; Id drager; }; // y*Y+z*Z <= d
using Lijnen=std::array<Lijn,8>;
Lijnen lijnen(const Basis& f) {
    const L a{0,1},b{0,0,1};
    return {Lijn{0,-1,a,0},Lijn{0,1,a,0},Lijn{-1,-f.c,{-f.l},1},Lijn{1,f.c,{f.h},2},
            Lijn{-1,0,b,3},Lijn{1,0,b,3},Lijn{-f.c,-1,{-f.L},4},Lijn{f.c,1,{f.H},5}};
}
Q det(const Lijn& a,const Lijn& b) { return a.y*b.z-a.z*b.y; }
T snij(const Lijn& a,const Lijn& b) {
    auto w=Q(1)/det(a,b);
    return {(a.d*b.z-b.d*a.z)*w,(b.d*a.y-a.d*b.y)*w};
}
L afstand(const T& t,const Lijn& l) { return t.y*l.y+t.z*l.z-l.d; }

// Drie begrenzers u,v,j raken elkaar als
//   det(u,v)d_j + det(v,j)d_u + det(j,u)d_v = 0.
// Bij gelijke breedten is dit K+H a. Sorteer de wissels één keer
// in a. In elke strook volgt het teken daarna uit twee gehele rangen.
struct Wissels {
    struct Test {
        int begin=0, helling=0, rang=0;
        int teken(int r) const { return helling ? helling*((r>rang)-(r<rang)) : begin; }
    };
    Lijnen lijn;
    std::array<std::array<int,8>,8> richting{};
    std::array<std::array<Test,8>,64> test{};
    std::array<std::optional<T>,64> sneden;
    static int paar(int u,int v) { return 8*std::min(u,v)+std::max(u,v); }
    // Twee bits per lijn coderen + of -. Op de lijn staan beide uit.
    unsigned masker(int p,int r) const {
        unsigned m=0;
        for (int j=0;j<8;++j) {
            int s=test[p][j].teken(r);
            if (s) m|=1u<<(s>0?j:8+j);
        }
        return m;
    }
    T snijpunt(int u,int v,int r) {
        auto p=paar(u,v);
        if (!sneden[p]) sneden[p]=snij(lijn[u],lijn[v]);
        auto t=*sneden[p];
        t.paar=p;
        t.masker=masker(p,r);
        return t;
    }

    Wissels(const Basis& f,std::vector<Snede>& z) : lijn(lijnen(f)) {
        Q d[8][8];
        for (int u=0;u<8;++u) for (int v=0;v<u;++v) {
            d[u][v]=det(lijn[u],lijn[v]);
            d[v][u]=-d[u][v];
            richting[u][v]=d[u][v].teken();
            richting[v][u]=-richting[u][v];
        }
        struct Overgang { Q a; int u,v,j,helling; };
        std::vector<Overgang> rij;
        auto vul=[&](int u,int v,int j,int k,int h,int rang) {
            auto zet=[&](int a,int b,int c) {
                int s=-richting[a][b];
                test[paar(a,b)][c]={s*k,s*h,rang};
            };
            zet(u,v,j); zet(v,j,u); zet(j,u,v);
        };
        for (int u=0;u<8;++u) for (int v=0;v<u;++v) for (int j=0;j<v;++j) {
            auto k=d[u][v]*lijn[j].d.k+d[v][j]*lijn[u].d.k+d[j][u]*lijn[v].d.k;
            auto h=(j%4<2?d[u][v]:Q(0))+(u%4<2?d[v][j]:Q(0))+(v%4<2?d[j][u]:Q(0));
            int a=k.teken(),b=h.teken();
            if (!a || !b || a==b || (k+h*f.R).teken()==a) {
                vul(u,v,j,a,a?0:b,0);
            } else rij.push_back({-k/h,u,v,j,b});
        }
        std::stable_sort(rij.begin(),rij.end(),[](auto& a,auto& b){return vergelijk(a.a,b.a)<0;});
        std::vector<Q> peilen;
        for (auto& t:rij) {
            if (peilen.empty() || vergelijk(peilen.back(),t.a)) peilen.push_back(t.a);
            vul(t.u,t.v,t.j,0,t.helling,2*int(peilen.size()));
        }
        for (int j=0;j<int(peilen.size());++j) {
            int r=2*j+2;
            bool actief=false;
            for (auto& t:rij) {
                auto p=paar(t.u,t.v);
                if (richting[t.u][t.v] && test[p][t.j].rang==r && !(masker(p,r)&255)) {
                    actief=true;
                    break;
                }
            }
            if (!actief) continue;
            const auto& a=peilen[j];
            for (int zin:{-1,1}) {
                Snede s{};
                s.rang=r;
                s.a.k=s.b.k=a;
                wortel(s,s.plaats,kw(f.R)-kw(a));
                s.plaats=s.plaats*zin;
                if (s.plaats.m.teken()) {
                    auto x=vierkantswortel(s.w.reeel());
                    s.x=zin<0 ? -x:x;
                } else s.x=s.plaats.k.reeel();
                z.push_back(std::move(s));
            }
        }
        for (auto& s:z) for (int p=0;p<64;++p) s.masker[p]=masker(p,s.rang);
    }
};


// Bij loodrechte assen is de gemeenschappelijke rechthoek het
// product van twee intervallen. Een kap treedt in of uit bij |kap|=a
// of |kap|=b. Splits vóór het nemen van het teken in een open strook.
void kapwissels(const Basis& f,std::vector<Snede>& z) {
    auto voeg=[&](const Q& t,const Q& straal,const Q& as) {
        auto w=kw(straal)-kw(t);
        if (w.teken()<0) return;
        if (!w.rationaal()) throw KapSnede();
        auto x=Q::wortel(w.breuk());
        for (auto k:{as-x,as+x})
            if (f.A(k).teken()>=0 && f.B(k).teken()>=0) z.push_back(grens(f,k));
    };
    for (auto t:{f.L,f.H}) voeg(t,f.R,0);
    for (auto t:{f.l,f.h}) voeg(t,f.r,f.d);
}
// Integreer het veld (0,y,z)/2 in de dwarskaart. De gerichte
// begrenzing p -> q draagt det(p,q)/(2 sin γ) bij per eenheid x.
// Orden de coëfficiënten naar 1, a, b, ab, a², b².
using Oppervlak=std::array<Q,6>;
void tel(Oppervlak& o,const T& p,const T& q) {
    auto product=[&](const L& x,const L& y,int zin) {
        o[0]=o[0]+x.k*y.k*zin;
        o[1]=o[1]+(x.k*y.a+y.k*x.a)*zin;
        o[2]=o[2]+(x.k*y.b+y.k*x.b)*zin;
        o[3]=o[3]+(x.a*y.b+x.b*y.a)*zin;
        o[4]=o[4]+x.a*y.a*zin;
        o[5]=o[5]+x.b*y.b*zin;
    };
    product(p.y,q.z,1); product(q.y,p.z,-1);
}

void cilinders(const Basis& f,const Q& x,std::vector<Stuk>& uit,Wissels* w,int rang) {
    auto A=f.A(x),B=f.B(x);
    auto rij=lijnen(f);
    auto kant=[&](const L& l) {
        // Teken van k+a sqrt(A)+b sqrt(B), met één gecontroleerd kwadraat.
        int u=teken({l.k,l.a},A),v=l.b.teken();
        if (!v || u==v) return u;
        if (!u) return v;
        return u*teken({kw(l.k)+kw(l.a)*A-kw(l.b)*B,2*l.k*l.a},A);
    };
    for (int j=0;j<8;++j) {
        int deel=j/4;
        if ((deel ? B:A).teken()<=0) continue;
        auto& l=rij[j];
        int i0=4*deel+((j%4)^2),i1=i0^1;
        if ((w?w->richting[j][i0]:det(l,rij[i0]).teken())>0) std::swap(i0,i1);
        auto punt=[&](int i) {return w?w->snijpunt(j,i,rang):snij(l,rij[i]);};
        auto p=punt(i0),q=punt(i1);
        auto voeg=[&](T a,T b,bool binnen) {
            int k=f.kies(deel,binnen);
            if (k<0) std::swap(a,b);
            if (k) uit.push_back({a,b,l.drager,k});
        };
        if ((deel ? A:B).teken()<=0) { voeg(p,q,false); continue; }
        auto a=p,b=q;
        bool leeg=false;
        for (int k=4-4*deel;k<8-4*deel;++k) {
            auto& m=rij[k];
            auto zijde=[&](const T& t) { return w?w->test[t.paar][k].teken(rang):kant(afstand(t,m)); };
            int u=zijde(a),v=zijde(b);
            if (u>=0 && v>=0) { leeg=true; break; }
            if (u>0) a=punt(k);
            if (v>0) b=punt(k);
        }
        if (leeg) { voeg(p,q,false); continue; }
        auto anders=[&](const T& t,const T& ander) {
            return t.masker ? t.masker!=ander.masker : kant(t.y-ander.y) || kant(t.z-ander.z);
        };
        if (anders(p,a)) voeg(p,a,false);
        voeg(a,b,true);
        if (anders(b,q)) voeg(b,q,false);
    }
}


void bolstroken(const Basis& f,const Q& x,std::vector<Stuk>& uit) {
    auto A=f.A(x),B=f.B(x);
    bool doorsnede=B.teken()>0 && vergelijk(A,B)>0;
    auto voeg=[&](T p,T q,int zin,Id drager,bool binnen) {
        auto k=f.kies(drager!=0,binnen);
        if (k*zin<0) std::swap(p,q);
        if (k) uit.push_back({p,q,drager,k,drager==0});
    };
    for (int u:{-1,1}) {
        L y{0,0,u};
        if (B.teken()>0) {
            T l{y,{f.L}},h{y,{f.H}};
            if (doorsnede) {
                T a{y,{0,0,0,-1}},b{y,{0,0,0,1}};
                voeg(l,a,u,3,false); voeg(a,b,u,3,true); voeg(b,h,u,3,false);
            } else voeg(l,h,u,3,false);
            if (u>0) {
                voeg({{0,0,-1},l.z},{{0,0,1},l.z},1,4,false);
                voeg({{0,0,-1},h.z},{{0,0,1},h.z},-1,5,false);
            }
        }
        if (A.teken()>0) for (int v:{-1,1}) {
            T z{{},{0,v}},e{{0,u},{}};
            if (doorsnede) {
                T m{y,{0,0,0,v}};
                voeg(z,m,-u*v,0,true); voeg(m,e,-u*v,0,false);
            } else voeg(z,e,-u*v,0,B.teken()>0);
        }
    }
}

struct Vak {
    Stuk rand;
    Id strook;
    std::array<Id,4> eind;
    std::array<std::vector<Id>,2> dwars;
    std::array<Id,2> langs{};
};
struct Opdeling {
    Basis f;
    std::vector<Snede> z;
    std::vector<Vak> vakken;
};

W maal(W a,W b,const Q& w) { return {a.k*b.k+a.m*b.m*w,a.m*b.k+a.k*b.m}; }
// Voeg bij de geboorte of het verdwijnen van een andere strook op de hele
// beschrijvende ook diens tussenknopen in. Aan de bol zijn de kwadranten
// al op beide uitersten en aan het midden gedeeld.
std::vector<Id> dwars(const Snede& s,Id p,Id q,bool boog) {
    if (p==q) return {p};
    if (boog) return {p,q};
    auto zoek=[&](Id i)->const Snede::Knoop& {
        for (auto& k:s.knopen) if (k.index==i) return k;
        throw std::logic_error("onbekende dwarsknoop");
    };
    auto& a=zoek(p);
    auto& b=zoek(q);
    if (a.masker && b.masker) {
        // Een punt ligt op [p,q] precies als geen lijn het van beide
        // eindpunten scheidt. De steunlijn en de twee eindbegrenzers
        // zitten ook in de maskers.
        std::vector<Id> rij{p,q};
        for (auto& k:s.knopen) {
            if (k.index==p || k.index==q || (k.masker&~(a.masker|b.masker))) continue;
            auto it=rij.begin()+1;
            while (!(zoek(*it).masker&~(a.masker|k.masker))) ++it;
            rij.insert(it,k.index);
        }
        return rij;
    }
    auto y=b.y-a.y,z=b.z-a.z;
    auto projectie=[&](const Snede::Knoop& k) { return maal(y,k.y-a.y,s.w)+maal(z,k.z-a.z,s.w); };
    auto lengte=projectie(b);
    std::vector<Id> rij{p,q};
    for (auto& k:s.knopen) {
        if (k.index==p || k.index==q) continue;
        if (teken(maal(y,k.z-a.z,s.w)-maal(z,k.y-a.y,s.w),s.w)) continue;
        auto t=projectie(k);
        if (teken(t,s.w)<=0 || teken(t-lengte,s.w)>=0) continue;
        auto it=rij.begin()+1;
        while (teken(t-projectie(zoek(*it)),s.w)>0) ++it;
        rij.insert(it,k.index);
    }
    return rij;
}

bool zelfde(const T& a,const T& b,bool gelijk) {
    if (a.masker) return a.masker==b.masker;
    auto nul=[&](L x) {
        return !x.k.teken() && !x.h.teken() && (gelijk ? !(x.a+x.b).teken() : !x.a.teken() && !x.b.teken());
    };
    return nul(a.y-b.y) && nul(a.z-b.z);
}
void verbind(BRep& b,Opdeling& o) {
    auto& g=*b.vrij;
    std::map<std::pair<Id,Id>,Id> def,aantal;
    std::map<std::tuple<Id,Id,Id>,Id> dwarsrib;
    for (auto& v:o.vakken) for (Id j=0;j<2;++j) {
        auto& rij=v.dwars[j];
        rij=dwars(o.z[v.strook+j],v.eind[2*j],v.eind[2*j+1],v.rand.boog);
        if (o.f.haaks) for (Id k=1;k<rij.size();++k) ++aantal[std::minmax(rij[k-1],rij[k])];
    }
    std::vector<std::pair<T,Id>> tak;
    Id strook=geen;
    auto& h=b.halfribben;
    for (auto& v:o.vakken) {
        if (v.strook!=strook) { tak.clear(); strook=v.strook; }
        auto f=Id(b.vlakken.size()),l=Id(b.lussen.size()),start=Id(h.size());
        Drager d{-1,0}; d.definitie=v.rand.drager;
        // Beide kapdragers wijzen langs de positieve as. Aan het
        // begin van de cilinder wijst de buitenkant tegen die as in.
        const bool onder=d.definitie==1 || d.definitie==4;
        b.vlakken.push_back({d,onder?-v.rand.zin:v.rand.zin,geen,{l}});
        b.lussen.push_back({start,f});
        auto stap=[&](Id p,Id q,const T* t=nullptr) {
            Id j=Id(h.size()),r=geen;
            auto sleutel=std::make_tuple(std::min(p,q),std::max(p,q),Id(0));
            if (t) {
                for (auto& k:tak) if (zelfde(*t,k.first,o.f.gelijk)) { r=k.second; break; }
            } else {
                // Lijncontact van een vlak met een mantel. De unie
                // bewaart de twee oorspronkelijke schillen. Bij een
                // inwendige raking van een gat ligt een materiaalsector
                // aan elke zijde van de snede.
                if (o.f.haaks && aantal.at(std::minmax(p,q))==4)
                    std::get<2>(sleutel)=o.f.op==Soort::plus ? v.rand.drager/3:v.strook;
                auto i=dwarsrib.find(sleutel);
                if (i!=dwarsrib.end()) r=i->second;
            }
            if (r==geen) {
                r=Id(b.ribben.size());
                b.ribben.push_back({p,q,j,geen,Kromme{-1}});
                if (t) tak.emplace_back(*t,r);
                else dwarsrib[sleutel]=r;
            } else {
                auto& e=b.ribben[r];
                if (e.terug!=geen || e.a!=q || e.b!=p) throw std::logic_error("oriëntatie dwarsstrook");
                e.terug=j;
                h[e.heen].tegen=j;
                auto a=b.vlakken[b.lussen[h[e.heen].lus].vlak].drager.definitie;
                auto c=d.definitie;
                if (a!=c) {
                    auto key=std::minmax(a,c);
                    if (!def.count(key)) {
                        def[key]=Id(g.krommen.size());
                        g.krommen.emplace_back(g.dragers[a],g.dragers[c]);
                    }
                    e.kromme.definitie=def.at(key);
                }
            }
            h.push_back({p,j+1,b.ribben[r].heen==j ? geen:b.ribben[r].heen,l,r});
            return r;
        };
        auto& p=v.eind;
        for (Id j=0;j<2;++j) {
            auto& rij=v.dwars[j];
            if (j==0) for (Id k=1;k<rij.size();++k) stap(rij[k-1],rij[k]);
            else for (Id k=Id(rij.size()-1);k>0;--k) stap(rij[k],rij[k-1]);
            if (j==0) v.langs[1]=stap(p[1],p[3],&v.rand.q);
            else v.langs[0]=stap(p[2],p[0],&v.rand.p);
        }
        h.back().volgende=start;
    }
    for (auto& e:b.ribben) if (e.terug==geen) throw NietOndersteund("onverbonden dwarsstrook");
    for (Id j=0;j<b.vlakken.size();++j) {
        if (b.vlakken[j].schil!=geen) continue;
        auto id=Id(b.schillen.size());
        auto& s=b.schillen.emplace_back();
        std::vector<Id> rij{j};
        while (!rij.empty()) {
            auto k=rij.back(); rij.pop_back();
            auto& v=b.vlakken[k];
            if (v.schil!=geen) continue;
            v.schil=id;
            s.vlakken.push_back(k);
            Id a=b.lussen[v.lussen.front()].begin,t=a;
            do {
                rij.push_back(b.lussen[h[h[t].tegen].lus].vlak);
                t=h[t].volgende;
            } while (t!=a);
        }
    }
}

// Behoud de exacte knoop in de B-rep. Bij een puntcontact krijgen de
// afzonderlijke gesloten waaiers elk een index in het weergavenet.
std::vector<Id> waaiers(const BRep& b,Net& n) {
    auto& h=b.halfribben;
    std::vector<Id> id(h.size(),geen);
    for (Id j=0;j<h.size();++j) if (id[j]==geen) {
        auto& k=b.vrij->knopen[h[j].begin];
        M p;
        for (int i=0;i<3;++i) {
            auto w=k.grenzen(i);
            p[i]=(w[0]+w[1])/2;
        }
        Id a=Id(n.monsters.size()),t=j;
        n.monsters.push_back(p);
        do { id[t]=a; t=h[h[t].tegen].volgende; } while (t!=j);
    }
    return id;
}

struct Getallen {
    M o,ex,ey,ez;
    double R,r,d;
    M punt(double x,double y,double z) const {
        M p;
        for (int j=0;j<3;++j) p[j]=o[j]+ex[j]*x+ey[j]*y+ez[j]*z;
        return p;
    }
};
Net net(const BRep& b,const Opdeling& o) {
    Net n;
    std::array<M,4> normaal{};
    double afstand=0;
    auto opzij=[&](M p,unsigned masker) {
        for (int j=0;j<8;++j) {
            int teken=int((masker>>j)&1)-int((masker>>(j+8))&1);
            double d=teken*(j%2?1:-1)*afstand*(j<4?1:3);
            for (int h=0;h<3;++h) p[h]+=d*normaal[j/2][h];
        }
        return p;
    };
    auto knopen=waaiers(b,n);
    auto& f=o.f;
    auto benader=[](const V& v)->M { return {v[0].waarde(),v[1].waarde(),v[2].waarde()}; };
    Getallen g{benader(f.o),benader(f.ex),benader(f.ey),benader(f.ez),f.R.waarde(),f.r.waarde(),f.d.waarde()};
    auto voeg=[&](M p) { n.monsters.push_back(p); return Id(n.monsters.size()-1); };
    auto drie=[&](Id i,Id j,Id k) { n.driehoeken.push_back({i,j,k}); };
    auto verbind_rij=[&](const std::vector<Id>& l,const std::vector<Id>& r) {
        std::size_t i=0,j=0;
        while (i+1<l.size() || j+1<r.size()) {
            if (j+1==r.size() || (i+1<l.size() && (i+1)*(r.size()-1)<=(j+1)*(l.size()-1))) {
                drie(l[i],l[i+1],r[j]); ++i;
            } else {
                drie(l[i],r[j+1],r[j]); ++j;
            }
        }
    };
    const double pi=pi_d;
    const Id m=Id(std::clamp(std::ceil(pi*std::sqrt(std::max(g.R,g.r)/(6400*b.vrij->eenheid))),detail::netminimum(12.,32.),100.));
    const Id k=m/2;
    // Rond de monsters van de reeds geordende sneden monotoon af voor
    // het net. Bij een zeer kleine hoek kunnen meerdere x-waarden in
    // dezelfde double vallen. De stroken, ribben en integralen liggen
    // dan al vast en gebruiken uitsluitend algebraïsche getallen.
    std::vector<double> weergave,breedten;
    if (f.trim) {
        std::vector<double> grenzen;
        for (auto& s:o.z) {
            grenzen.push_back(dubbel(s.x));
            breedten.push_back(dubbel(s.a.k.reeel()));
        }
        double schaal=double(b.vrij->eenheid);
        for (std::size_t j=1;j<grenzen.size();++j) {
            for (Id t=0;t<m;++t) {
                double fractie=(1-wis::cos(pi*t/m))/2;
                weergave.push_back((grenzen[j-1]+(grenzen[j]-grenzen[j-1])*fractie)/schaal);
            }
        }
        weergave.push_back(grenzen.back()/schaal);
        // Een dunne strook moet na de projectie langs ex, de optelling
        // bij de oorsprong en de omzetting naar µm nog zichtbaar zijn.
        double bereik=std::max({std::abs(g.o[0]),std::abs(g.o[1]),std::abs(g.o[2])})
            +std::max(g.R,g.r)+std::max({std::abs(f.l.waarde()),std::abs(f.h.waarde()),
                                          std::abs(f.L.waarde()),std::abs(f.H.waarde())})/f.s.waarde();
        const double stap=0x1p-47*bereik/schaal;
        for (std::size_t j=1;j<weergave.size();++j)
            weergave[j]=std::max(weergave[j],weergave[j-1]+stap);
        for (auto& x:weergave) x*=schaal;
        // Een tweede smalle richting kan in de doorsnede zelf liggen.
        // Verschuif langs de uitwendige normalen volgens de tekens van
        // de acht halve vlakken. De afbeelding is monotoon omdat een
        // tekenwisseling de projectieafstand op die normaal vergroot.
        auto u=dwarsvlak::operator*(f.ey,f.s),v=dwarsvlak::operator*(f.ez,f.s);
        normaal={benader(uit(f.ex,u)),benader(u),benader(uit(v,f.ex)),benader(v)};
        afstand=stap*schaal;
        std::vector<M> eindpunten(b.vrij->knopen.size());
        for (std::size_t j=0;j<o.z.size();++j) for (auto& punt:o.z[j].knopen) {
            // In deze kaart is alleen de x-parameter een geneste wortel.
            if (punt.y.m.teken() || punt.z.m.teken()) throw std::logic_error("onbekende grenswortel");
            for (int i=0;i<3;++i) {
                auto p=f.o[i]+f.ey[i]*punt.y.k+f.ez[i]*punt.z.k;
                eindpunten[punt.index][i]=dubbel(p.reeel())+weergave[j*m]*g.ex[i];
            }
            eindpunten[punt.index]=opzij(eindpunten[punt.index],punt.masker);
        }
        for (Id j=0;j<knopen.size();++j)
            n.monsters[knopen[j]]=eindpunten[b.halfribben[j].begin];
    }
    std::vector<std::vector<Id>> langs(b.ribben.size()),bogen(b.ribben.size());
    // Twee verschillende ribben langs een raaklijn kunnen dezelfde
    // eindknopen hebben. Geef elke ribbe een eigen tussenmonster zodat
    // de twee materiaalwaaiers ook in een driehoeksnet onderscheiden zijn.
    std::map<std::pair<Id,Id>,int> multipliciteit;
    if (f.haaks) for (auto& e:b.ribben) ++multipliciteit[std::minmax(e.a,e.b)];
    auto tussen=[&](std::vector<Id>& rij,Id p,Id q,double x) {
        // Sferische interpolatie op een boog van hoogstens één kwadrant.
        auto a=n.monsters[p],e=n.monsters[q],c=g.punt(x,0,0);
        const double straal=std::sqrt(std::max(0.,(g.R-x)*(g.R+x)));
        for (Id j=1;j<k;++j) {
            M v;
            for (int i=0;i<3;++i) v[i]=(a[i]-c[i])*(k-j)+(e[i]-c[i])*j;
            const auto s=straal/wis::hypot(v[0],v[1],v[2]);
            for (int i=0;i<3;++i) v[i]=c[i]+s*v[i];
            rij.push_back(voeg(v));
        }
    };
    for (Id j=0;j<o.vakken.size();++j) {
        auto& v=o.vakken[j];
        const double l=dubbel(o.z[v.strook].x),r=dubbel(o.z[v.strook+1].x);
        auto h=b.lussen[b.vlakken[j].lussen.front()].begin;
        std::array<std::vector<Id>,2> eind;
        for (int i=0;i<2;++i) {
            auto& rij=eind[i];
            rij.push_back(knopen[h]);
            for (std::size_t t=1;t<v.dwars[i].size();++t) {
                auto& e=b.halfribben[h];
                auto q=knopen[e.volgende];
                if (v.rand.boog) {
                    auto& boog=bogen[e.ribbe];
                    if (boog.empty()) tussen(boog,rij.back(),q,i ? r:l);
                    if (h==b.ribben[e.ribbe].heen) rij.insert(rij.end(),boog.begin(),boog.end());
                    else rij.insert(rij.end(),boog.rbegin(),boog.rend());
                } else if (f.haaks) {
                    auto& r0=b.ribben[e.ribbe];
                    if (multipliciteit.at(std::minmax(r0.a,r0.b))>1) {
                        auto& rand=bogen[e.ribbe];
                        if (rand.empty()) {
                            M midden;
                            for (int j0=0;j0<3;++j0)
                                midden[j0]=(n.monsters[rij.back()][j0]+n.monsters[q][j0])/2;
                            rand.push_back(voeg(midden));
                        }
                        rij.push_back(rand.front());
                    }
                }
                rij.push_back(q);
                h=e.volgende;
            }
            h=b.halfribben[h].volgende;
            if (i) std::reverse(rij.begin(),rij.end());
        }
        auto vorige=eind[0];
        auto coef=[](L d) { return std::array<double,4>{d.k.waarde(),d.a.waarde(),d.b.waarde(),d.h.waarde()}; };
        std::array<std::array<double,4>,4> c{coef(v.rand.p.y),coef(v.rand.p.z),coef(v.rand.q.y),coef(v.rand.q.z)};
        M basispunt[2]{},helling[2]{};
        if (f.trim) for (int zijde:{0,1}) {
            auto& p=zijde ? v.rand.q : v.rand.p;
            for (int i=0;i<3;++i) {
                auto k0=f.o[i]+f.ey[i]*p.y.k+f.ez[i]*p.z.k;
                auto k1=f.ey[i]*(p.y.a+p.y.b)+f.ez[i]*(p.z.a+p.z.b);
                basispunt[zijde][i]=dubbel(k0.reeel());
                helling[zijde][i]=dubbel(k1.reeel());
            }
        }
        // Een dunne strook bij bijna-raking vraagt in binary32 juist
        // minder kolommen om de eindpunten te blijven onderscheiden.
        const Id aantal=detail::fijn_net && !f.trim && r-l<1e-4*std::min(g.R,g.r) ? 12 : m;
        for (Id t=1;t<aantal;++t) {
            auto fractie=(1-wis::cos(pi*t/aantal))/2;
            auto x=l+(r-l)*fractie;
            auto A=(g.R-x)*(g.R+x),B=(g.r-(x-g.d))*(g.r+(x-g.d));
            if (f.trim) {
                // Bewaar de eindbreedten ook als beide x-einden naar
                // dezelfde double afronden bij bijna evenwijdige assen.
                double links=breedten[v.strook];
                double rechts=breedten[v.strook+1];
                A=B=(1-fractie)*links*links+fractie*rechts*rechts+
                    fractie*(1-fractie)*(r-l)*(r-l);
            }
            auto a=std::sqrt(std::max(0.,A)),u=std::sqrt(std::max(0.,B)),w=std::sqrt(std::max(0.,A-B));
            auto getal=[&](int i) { return c[i][0]+c[i][1]*a+c[i][2]*u+c[i][3]*w; };
            auto langsrand=[&](int i) {
                auto& rij=langs[v.langs[i]];
                if (rij.size()<t) {
                    M p;
                    if (f.trim) {
                        for (int d=0;d<3;++d)
                            p[d]=basispunt[i][d]+helling[i][d]*a+g.ex[d]*weergave[v.strook*m+t];
                        p=opzij(p,i?v.rand.q.masker:v.rand.p.masker);
                    } else p=g.punt(x,getal(2*i),getal(2*i+1));
                    rij.push_back(voeg(p));
                }
                return rij[t-1];
            };
            std::vector<Id> rij{langsrand(0)};
            auto q=langsrand(1);
            if (v.rand.boog) tussen(rij,rij.front(),q,x);
            rij.push_back(q);
            verbind_rij(vorige,rij);
            vorige=std::move(rij);
        }
        verbind_rij(vorige,eind[1]);
    }
    return n;
}

G maal(const Q& t,const G& w,std::size_t bits) {
    if (t.rationaal()) return w*t.breuk().t/t.breuk().n;
    auto v=i::grenzen(t.reeel(),bits);
    Z l=v.laag*w.laag,h=l;
    for (auto a1:{v.laag,v.hoog}) for (auto a2:{w.laag,w.hoog}) {
        if (vergelijk(l,a1*a2)>0) l=a1*a2;
        if (vergelijk(h,a1*a2)<0) h=a1*a2;
    }
    return {l,h,v.noemer*w.noemer};
}
G strookflux(const Opdeling& o,const algebra::Drager& a,const algebra::Drager& b,std::size_t bits) {
    G som;
    auto d=o.f.d.reeel();
    auto nul=[](const Snede& s) {
        auto nul=[](const W& w){return !w.k.teken() && !w.m.teken();};
        return int(nul(s.b))+2*int(nul(s.a));
    };
    std::vector<Oppervlak> termen(o.z.size()-1);
    for (auto& v:o.vakken) tel(termen[v.strook],v.rand.p,v.rand.q);
    for (Id j=0;j<termen.size();++j) {
        auto& p=termen[j];
        auto& l=o.z[j]; auto& h=o.z[j+1];
        if (o.f.gelijk) {
            p[1]=p[1]+p[2]; p[4]=p[4]+p[3]+p[5];
            p[2]=p[3]=p[5]=0;
        }
        auto voeg=[&](const Q& t,const G& g){som=som+maal(t/(2*o.f.s),g,bits);};
        if (p[0].teken()) voeg(p[0],i::grenzen(h.x,bits)-i::grenzen(l.x,bits));
        if (p[1].teken() || p[4].teken()) {
            auto t=schijfintegralen(a.r,l.x,h.x,bits);
            if (p[1].teken()) voeg(p[1],t[1]);
            if (p[4].teken()) voeg(p[4],t[2]);
        }
        if (p[2].teken() || p[5].teken()) {
            auto t=schijfintegralen(b.r,l.x-d,h.x-d,bits);
            if (p[2].teken()) voeg(p[2],t[1]);
            if (p[5].teken()) voeg(p[5],t[2]);
        }
        if (p[3].teken()) voeg(p[3],productintegraal(a,b,l.x,h.x,nul(l),nul(h),bits));
    }
    return som;
}
}

namespace {
struct Kruisnet {
    std::shared_ptr<const Opdeling> o;
    Net operator()(const BRep& b) const { return net(b,*o); }
};
}

std::optional<Kruisboog> kruisboog(const BRep& b,Id ribbe) {
    auto k=b.vrij ? b.vrij->net.target<Kruisnet>() : nullptr;
    if (!k) return {};
    const auto& o=*k->o;
    const auto& f=o.f;
    for (auto& v:o.vakken) for (int j=0;j<2;++j) if (ribbe==v.langs[j]) {
        auto& t=j ? v.rand.q:v.rand.p;
        auto van=b.ribben[ribbe].a==v.eind[j] ? 0:1;
        Kruisboog e{o.z[v.strook+van].x,o.z[v.strook+1-van].x,f.R,f.r,f.d,f.o,f.ex};
        for (int i=0;i<3;++i) {
            e.p[i]=e.p[i]+f.ey[i]*t.y.k+f.ez[i]*t.z.k;
            e.a[i]=f.ey[i]*t.y.a+f.ez[i]*t.z.a;
            e.b[i]=f.ey[i]*t.y.b+f.ez[i]*t.z.b;
            e.h[i]=f.ey[i]*t.y.h+f.ez[i]*t.z.h;
        }
        return e;
    }
    return {};
}

std::optional<std::array<double,3>> kruispunt(const BRep& b,Id ribbe,double t) {
    auto k=kruisboog(b,ribbe);
    if (!k) return {};
    double x=(1-t)*dubbel(k->x0)+t*dubbel(k->x1),y=x-k->d.waarde();
    double R=k->R.waarde(),r=k->r.waarde(),A=(R-x)*(R+x),B=(r-y)*(r+y);
    double a=std::sqrt(std::max(0.,A)),v=std::sqrt(std::max(0.,B)),h=std::sqrt(std::max(0.,A-B));
    std::array<double,3> p;
    for (int i=0;i<3;++i)
        p[i]=k->p[i].waarde()+x*k->u[i].waarde()+a*k->a[i].waarde()+v*k->b[i].waarde()+h*k->h[i].waarde();
    return p;
}

std::optional<BRep> kruis(const std::vector<Bewerking>& ops) {
    if (ops.size()!=2) return {};
    bool wissel=ops[1].vorm==Vorm::bol;
    auto& a=ops[wissel?1:0];
    auto& b=ops[wissel?0:1];
    if ((a.vorm!=Vorm::cyl && a.vorm!=Vorm::bol) || b.vorm!=Vorm::cyl) return {};
    BRep uit;
    uit.vrij=std::make_shared<Geometrie>();
    auto& g=*uit.vrij;
    auto o=std::make_shared<Opdeling>();
    auto& f=o->f;
    f=basis(a,b);
    f.op=ops[1].soort; f.omgekeerd=wissel;
    for (auto v:{&a,&b}) {
        if (v->vorm==Vorm::bol) {
            auto d=algebra::bol(v->hoek,v->straal);
            g.dragers.insert(g.dragers.end(),3,d);
        } else {
            auto u=vector(v->richting);
            auto d=in(u,vector(v->hoek)).breuk().t;
            g.dragers.push_back(algebra::cilinder(v->hoek,v->richting,v->straal));
            auto t=asbegin(*v).breuk();
            if (t.teken()) g.kappen.emplace(Id(g.dragers.size()),Eindkap{v->richting,0,{},{},t});
            g.dragers.push_back(algebra::vlak(v->richting,d));
            auto lengte=norm(u);
            if (lengte.rationaal() && !t.teken()) d+=lengte.breuk().t*v->lengte;
            else g.kappen.emplace(Id(g.dragers.size()),Eindkap{v->richting,v->lengte,{},{},t});
            g.dragers.push_back(algebra::vlak(v->richting,d));
        }
    }
    auto& z=o->z;
    for (auto& x:{-f.R,f.R,f.d-f.r,f.d+f.r}) z.push_back(grens(f,x));
    if (f.bol) {
        auto x=(kw(f.R)-kw(f.r)+kw(f.d))/(2*f.d);
        if (f.A(x).teken()>0) z.push_back(grens(f,x));
    }
    std::optional<Wissels> w;
    if (f.trim) w.emplace(f,z);
    if (f.haaks) kapwissels(f,z);
    std::stable_sort(z.begin(),z.end(),[](auto& p,auto& q){return volgorde(p.x,q.x)<0;});
    z.erase(std::unique(z.begin(),z.end(),[](auto& p,auto& q){return !volgorde(p.x,q.x);}),z.end());
    for (Id j=0;j+1<z.size();++j) {
        auto& l=z[j]; auto& r=z[j+1];
        while (vergelijk(l.x.hoog(),r.x.laag())>=0) { l.x.verfijn(); r.x.verfijn(); }
        auto x=(l.x.hoog()+r.x.laag())/2;
        std::vector<Stuk> rij;
        if (f.bol) bolstroken(f,x,rij);
        else cilinders(f,x,rij,w?&*w:nullptr,std::min(l.rang,r.rang)+1);
        for (auto& v:rij) {
            Vak k{v,j,{zet(uit,f,l,v.p),zet(uit,f,l,v.q),zet(uit,f,r,v.p),zet(uit,f,r,v.q)}};
            o->vakken.push_back(std::move(k));
        }
    }
    verbind(uit,*o);
    for (auto& [drager,kap]:g.kappen) {
        auto lokaal=f;
        auto u=vector(kap.as);
        lokaal.o=f.o-u*(Q(kap.hoogte)/norm(u)+Q(kap.asparameter));
        for (auto& v:o->vakken) if (v.rand.drager==drager) {
            for (int j=0;j<2;++j) {
                auto& s=z[v.strook+j];
                for (auto p:v.dwars[j]) if (!kap.lokaal.count(p))
                    for (auto& k:s.knopen) if (k.index==p)
                        kap.lokaal.emplace(p,knoop(lokaal,s,k.y,k.z));
            }
        }
    }
    g.bereken=[o,a0=g.dragers[0],b0=g.dragers[3],a,b](std::size_t bits) {
        if (o->vakken.empty()) return G{};
        if (!o->f.bol) return strookflux(*o,a0,b0,bits);
        auto& f=o->f;
        bool kap=false;
        for (auto& v:o->vakken) if (v.rand.drager==5) kap=true;
        auto som=bolrandflux(a.straal,b.straal,f.d.reeel(),f.kies(0,true),f.kies(0,false),bits);
        // De twee gerichte cirkels van de sluitvlakken leveren samen
        // π r² (z_hoog-z_laag) zolang de kappen ongetrimd zijn.
        return kap ? som+i::cilinder(b.straal,b.lengte,bits):som;
    };
    g.net=Kruisnet{o};
    return uit;
}
} // namespace wkern::vrij
