// Alle ribben van een convex veelvlak afronden met één straal r: de opening van het lichaam met een bol.
//
// Rossignac en Requicha (Constant-radius blending in solid modelling, 1984; Offsetting operations in solid
// modelling, 1986) schrijven afronden als krimpen en daarna groeien met r: R(K) = (K - B_r) + B_r, de vereniging
// van alle bollen met straal r binnen K. Voor een convex veelvlak K = snijding van halfruimten n_i.x <= c_i is
// het gekrompen lichaam K' = K - B_r de snijding van de halfruimten n_i.x <= c_i - r |n_i| (een bol x + B_r ligt
// in K precies als hij in elke halfruimte ligt). Het afgeronde lichaam K' + B_r heeft als rand: elk zijvlak van K'
// over r langs zijn normaal verschoven (een deel van het oorspronkelijke vlak), een cilinder met straal r om elke
// ribbe van K' en een stuk bol met straal r om elk hoekpunt van K' (Steiner; de sferische veelhoek van de
// normaalkegel). Dat is de rollende bol zelf, ook waar vlakken van K verdwijnen (een bol die een vlak nergens
// raakt), ribben ontstaan die K niet heeft (de nok van een afgeknotte piramide) of meer dan drie vlakken in een
// hoekpunt samenkomen.
//
// Exact beslist: de vlakken van K' liggen vast door de drager van elk vlak (normaal en punt, doubles) en r; de
// ligging van een hoekpunt van K' (drie vlakken) tegenover een vierde vlak is het teken van een getal in
// Q(sqrt q_i, ...), q_i = |n_i|² (Radicaal, met een filter in double ervoor). Zo zijn raken (een vlak van K' door
// een hoekpunt) en vier vlakken door één punt exact.
#include "rolbal.h"
#include "exact_ligging.h"
#include "filter.h"
#include "radicaal.h"
#include "wis.h"
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <iterator>
#include <map>
#include <optional>
#include <set>
#include <string>
#include <vector>

namespace wkern::rolbal {
namespace {
using algebra::Breuk;
using algebra::filter::binair;
using vrij::Radicaal;

P een_v(P a) { double l=norm(a); eis(l>0,"afronden: nulrichting"); return a/l; }
std::string getal_v(double x) { char b[32]; std::snprintf(b,sizeof b,"%.3g",x); return b; }

// Halfruimte n.x <= c - r |n| met n de uitwendige normaal van de drager (niet per se een eenheid).
struct Half {
    P n,o;
    double d=0,dmax=0;            // c - r |n| in double, en |c| + r |n| (grootte voor de foutgrens)
    std::array<Breuk,3> N;
    Radicaal D;                   // c - r sqrt(n.n), exact
};

Breuk bdot(const std::array<Breuk,3>& a,const std::array<Breuk,3>& b) { return a[0]*b[0]+a[1]*b[1]+a[2]*b[2]; }
std::array<Breuk,3> bkruis(const std::array<Breuk,3>& a,const std::array<Breuk,3>& b) {
    return {a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]};
}
std::array<Breuk,3> bvec(P p) { return {binair(p.x),binair(p.y),binair(p.z)}; }

// Teken van n.(p - o), exact (filter in double).
int teken_dot(P n,P p,P o) {
    const double v=n.x*(p.x-o.x)+n.y*(p.y-o.y)+n.z*(p.z-o.z);
    const double g=1e-14*(std::abs(n.x)*(std::abs(p.x)+std::abs(o.x))+std::abs(n.y)*(std::abs(p.y)+std::abs(o.y))+
                          std::abs(n.z)*(std::abs(p.z)+std::abs(o.z)));
    if (v>g) return 1;
    if (v<-g) return -1;
    const auto N=bvec(n),Pp=bvec(p),O=bvec(o);
    return (N[0]*(Pp[0]-O[0])+N[1]*(Pp[1]-O[1])+N[2]*(Pp[2]-O[2])).teken();
}
// Teken van det[a, b, c], exact (filter in double).
int teken_det(P a,P b,P c) {
    const double v=dot(a,kruis(b,c));
    const double g=1e-14*(std::abs(a.x)+std::abs(a.y)+std::abs(a.z))*(std::abs(b.x)+std::abs(b.y)+std::abs(b.z))*
                   (std::abs(c.x)+std::abs(c.y)+std::abs(c.z));
    if (v>g) return 1;
    if (v<-g) return -1;
    return bdot(bvec(a),bkruis(bvec(b),bvec(c))).teken();
}

// Ligging van vlak l tegenover het hoekpunt van de vlakken i, j, k (det[n_i, n_j, n_k] niet nul): 1 als het
// hoekpunt buiten halfruimte l ligt, 0 erop, -1 erbinnen. Met a, b, c = n_i, n_j, n_k is het hoekpunt
// x = (b x c D_i + c x a D_j + a x b D_k) / det, dus n_l.x - D_l = (w_i D_i + w_j D_j + w_k D_k - det D_l) / det
// met w_i = det[n_l, b, c] enzovoort.
int ligging(const std::vector<Half>& h,int i,int j,int k,int l) {
    const P a=h[i].n,b=h[j].n,c=h[k].n,m=h[l].n;
    auto grootte=[](P x) { return std::abs(x.x)+std::abs(x.y)+std::abs(x.z); };
    const double det=dot(a,kruis(b,c)),wi=dot(m,kruis(b,c)),wj=dot(m,kruis(c,a)),wk=dot(m,kruis(a,b));
    const double v=wi*h[i].d+wj*h[j].d+wk*h[k].d-det*h[l].d;
    const double ga=grootte(a),gb=grootte(b),gc=grootte(c),gm=grootte(m);
    const double g=1e-12*(gm*gb*gc*h[i].dmax+gm*gc*ga*h[j].dmax+gm*ga*gb*h[k].dmax+ga*gb*gc*h[l].dmax);
    const int sd=teken_det(a,b,c);
    if (v>g) return sd;
    if (v<-g) return -sd;
    const auto &A=h[i].N,&B=h[j].N,&C=h[k].N,&M=h[l].N;
    const Breuk Det=bdot(A,bkruis(B,C)),Wi=bdot(M,bkruis(B,C)),Wj=bdot(M,bkruis(C,A)),Wk=bdot(M,bkruis(A,B));
    const Radicaal V=Radicaal(Wi)*h[i].D+Radicaal(Wj)*h[j].D+Radicaal(Wk)*h[k].D-Radicaal(Det)*h[l].D;
    return V.teken()*sd;
}

struct Hoek { std::vector<int> T; P x; double det=0; };
struct Ribbe { int a,b,f,g; };

// Halfruimten n.x <= c - a |n| van de vlakken (de uitwendige normaal van elke drager), exact en in double.
std::vector<Half> halven(const std::vector<Vlak>& vlakken,double a) {
    std::vector<Half> h(vlakken.size());
    for (std::size_t f=0;f<vlakken.size();++f) {
        const auto& d=vlakken[f].d;
        Half& x=h[f];
        x.n=vlakken[f].zin?d.z:d.z*-1.;
        x.o=d.o;
        const double c=dot(x.n,x.o),ln=norm(x.n);
        x.d=c-a*ln;
        x.dmax=std::abs(c)+a*ln;
        x.N=bvec(x.n);
        const auto O=bvec(x.o);
        x.D=Radicaal(bdot(x.N,O))-Radicaal(binair(a))*Radicaal::wortel(bdot(x.N,x.N));
    }
    return h;
}

// Het gekrompen veelvlak K' = de snijding van de halfruimten h: de hoekpunten (elk drietal vlakken met onafhankelijke
// normalen waarvan het snijpunt in alle andere halfruimten ligt; T = alle vlakken door dat punt, exact, zo valt elk
// hoekpunt één keer), per vlak het aantal hoekpunten erop, en de ribben (twee hoekpunten met minstens twee
// gemeenschappelijke, niet evenwijdige vlakken; hun zijvlakken zijn de twee vlakken met minstens drie hoekpunten die
// beide bevatten). false met een reden als K' leeg of plat is, of een ribbe geen twee zijvlakken heeft.
struct Gekrompen { std::vector<Half> h; std::vector<Hoek> hoeken; std::vector<int> telt; std::vector<Ribbe> ribben; };
bool krimp(Gekrompen& K,const std::string& wat,const std::string& leeg,const std::string& plat,std::string& reden) {
    const auto& h=K.h;
    const int nf=int(h.size());
    auto& hoeken=K.hoeken;
    for (int i=0;i<nf;++i) for (int j=i+1;j<nf;++j) for (int k=j+1;k<nf;++k) {
        bool bekend=false;
        for (auto& q:hoeken)
            bekend=bekend || (std::binary_search(q.T.begin(),q.T.end(),i) && std::binary_search(q.T.begin(),q.T.end(),j) &&
                              std::binary_search(q.T.begin(),q.T.end(),k));
        if (bekend || !teken_det(h[i].n,h[j].n,h[k].n)) continue;
        std::vector<int> T{i,j,k};
        bool binnen=true;
        for (int l=0;l<nf && binnen;++l) {
            if (l==i || l==j || l==k) continue;
            const int s=ligging(h,i,j,k,l);
            if (s>0) binnen=false;
            else if (s==0) T.push_back(l);
        }
        if (!binnen) continue;
        std::stable_sort(T.begin(),T.end());
        const P a=h[i].n,b=h[j].n,c=h[k].n;
        const double det=dot(a,kruis(b,c));
        hoeken.push_back({T,(kruis(b,c)*h[i].d+kruis(c,a)*h[j].d+kruis(a,b)*h[k].d)/det,det});
    }
    if (hoeken.empty()) { reden=leeg; return false; }
    const int nh=int(hoeken.size());
    K.telt.assign(nf,0);
    for (auto& q:hoeken) for (int f:q.T) ++K.telt[f];
    for (int f=0;f<nf;++f) if (nh<4 || K.telt[f]==nh) { reden=plat; return false; }
    for (int a=0;a<nh;++a) for (int b=a+1;b<nh;++b) {
        std::vector<int> S;
        std::set_intersection(hoeken[a].T.begin(),hoeken[a].T.end(),hoeken[b].T.begin(),hoeken[b].T.end(),std::back_inserter(S));
        bool rang2=false;
        for (std::size_t x=0;x<S.size() && !rang2;++x) for (std::size_t y=x+1;y<S.size() && !rang2;++y) {
            const double u[3]={h[S[x]].n.x,h[S[x]].n.y,h[S[x]].n.z},v[3]={h[S[y]].n.x,h[S[y]].n.y,h[S[y]].n.z};
            rang2=!exact::evenwijdig(u,v);
        }
        if (!rang2) continue;
        std::vector<int> F;
        for (int f:S) if (K.telt[f]>=3) F.push_back(f);
        if (F.size()!=2) {
            reden=wat+": ribbe van het gekrompen veelvlak tussen "+std::to_string(F.size())+" zijvlakken";
            return false;
        }
        K.ribben.push_back({a,b,F[0],F[1]});
    }
    return true;
}

// K' gegroeid met R >= 0 (Steiner): elk zijvlak van K' over R langs zijn normaal verschoven, een cilinder met straal R om
// elke ribbe en een stuk bol met straal R om elk hoekpunt (de sferische veelhoek van de normaalkegel); met R = 0 het
// veelvlak K' zelf. eigen: het zijvlak op de drager van zijn vlak (krimpen en groeien over dezelfde maat), anders op het
// vlak door zijn eerste hoekpunt. Met de feiten van raken door constructie: elke cilinder raakt de vlakken van zijn
// twee zijvlakken, elk bolstuk de cilinders die erin uitlopen.
std::optional<Romp> bouw(const Gekrompen& K,const std::vector<Vlak>& vlakken,double R,bool eigen,double maat,double afwijking,
                         const std::string& wat,const std::string& rs,std::string& reden) {
    const auto& h=K.h;
    const auto& hoeken=K.hoeken;
    const auto& ribben=K.ribben;
    const int nf=int(h.size()),nh=int(hoeken.size());
    double kort=1e300;
    for (auto& e:ribben) kort=std::min(kort,norm(hoeken[e.a].x-hoeken[e.b].x));
    // Een ribbe van K' korter dan het naairaster (1e-6 van de maat) is een raking die de invoer in double niet
    // beslist (een vlak dat bijna door een hoekpunt van K' gaat): weigeren met de lengte.
    if (kort<1e-6*maat) {
        reden=wat+": het met "+rs+" gekrompen veelvlak heeft een ribbe van "+getal_v(kort)+
              " mm (bijna een raakpunt, niet beslist in de invoer)";
        return std::nullopt;
    }
    // Zijvlakken van K' als kringen van hoekpunten, tegen de klok in om de uitwendige normaal.
    std::vector<P> eenh(nf);
    for (int f=0;f<nf;++f) eenh[f]=een_v(h[f].n);
    std::vector<std::vector<int>> kring(nf);
    for (int f=0;f<nf;++f) if (K.telt[f]>=3) {
        std::map<int,std::vector<int>> buren;
        for (auto& e:ribben) if (e.f==f || e.g==f) { buren[e.a].push_back(e.b); buren[e.b].push_back(e.a); }
        for (auto& [v,b]:buren) if (b.size()!=2) { reden=wat+": zijvlak van het gekrompen veelvlak is geen kring"; return std::nullopt; }
        std::vector<int> k{buren.begin()->first};
        int vorige=-1;
        while (true) {
            const auto& b=buren[k.back()];
            const int volgende=b[0]!=vorige?b[0]:b[1];
            vorige=k.back();
            if (volgende==k.front()) break;
            k.push_back(volgende);
            if (k.size()>buren.size()) { reden=wat+": zijvlak van het gekrompen veelvlak is geen enkele kring"; return std::nullopt; }
        }
        if (k.size()!=buren.size()) { reden=wat+": zijvlak van het gekrompen veelvlak is geen enkele kring"; return std::nullopt; }
        P nw{};
        for (std::size_t m=0;m<k.size();++m) nw=nw+kruis(hoeken[k[m]].x,hoeken[k[(m+1)%k.size()]].x);
        if (dot(nw,eenh[f])<0) std::reverse(k.begin(),k.end());
        kring[f]=k;
    }
    // Bouw: vlakken, cilinders en bolstukken; de bogen per ribbe één keer, het bolstuk keert ze om.
    std::vector<Stuk> uit;
    std::vector<Raak> feiten;
    std::vector<Drager> drager(nf);
    std::map<std::pair<int,int>,std::array<int,2>> richting; // (f, g), f < g -> (u, v) zoals f ze doorloopt
    for (int f=0;f<nf;++f) {
        const auto& k=kring[f];
        if (k.empty()) continue;
        nurbs::Lus lus;
        for (std::size_t m=0;m<k.size();++m) {
            const int u=k[m],v=k[(m+1)%k.size()];
            lus.push_back(nurbs::lijn(hoeken[u].x+eenh[f]*R,hoeken[v].x+eenh[f]*R));
            for (auto& e:ribben) if ((e.a==u && e.b==v) || (e.a==v && e.b==u)) {
                const int g=e.f==f?e.g:e.f;
                if (f<g) richting[{f,g}]={u,v};
            }
        }
        drager[f]=vlakken[f].d;
        if (!eigen) drager[f].o=hoeken[k[0]].x+eenh[f]*R;
        uit.push_back(Stuk{drager[f],vlakken[f].zin,{lus}});
    }
    if (R>0) {
        std::vector<std::vector<Kromme>> bogen(nh);
        std::vector<std::vector<Drager>> buizen(nh);
        for (auto& [fg,uv]:richting) {
            const int f=fg.first,g=fg.second,u=uv[0],v=uv[1];
            const P ni=eenh[f],nj=eenh[g],xu=hoeken[u].x,xv=hoeken[v].x;
            const P as=een_v(kruis(ni,nj));
            const Kromme Au=boog(xu,as,xu+ni*R,xu+nj*R),Av=boog(xv,as,xv+ni*R,xv+nj*R);
            Drager c;
            c.soort=Drager::cilinder; c.o=xu; c.z=een_v(xv-xu); c.r=R; c.x=een_v(ni+nj);
            uit.push_back(Stuk{c,true,{{nurbs::lijn(xv+ni*R,xu+ni*R),Au,nurbs::lijn(xu+nj*R,xv+nj*R),nurbs::keer(Av)}}});
            bogen[u].push_back(nurbs::keer(Au));
            bogen[v].push_back(Av);
            feiten.push_back(Raak{c,drager[f]});
            feiten.push_back(Raak{c,drager[g]});
            buizen[u].push_back(c);
            buizen[v].push_back(c);
        }
        for (int w=0;w<nh;++w) {
            auto& b=bogen[w];
            if (b.size()<3) { reden=wat+": hoekpunt van het gekrompen veelvlak met minder dan drie ribben"; return std::nullopt; }
            nurbs::Lus lus{b[0]};
            std::vector<bool> gebruikt(b.size(),false);
            gebruikt[0]=true;
            for (std::size_t n=1;n<b.size();++n) {
                bool ok=false;
                for (std::size_t j=0;j<b.size() && !ok;++j) if (!gebruikt[j] && norm(b[j].p.front()-lus.back().p.back())<=1e-12*maat) {
                    lus.push_back(b[j]); gebruikt[j]=true; ok=true;
                }
                if (!ok) { reden=wat+": bolstuk om een hoekpunt van het gekrompen veelvlak niet gesloten"; return std::nullopt; }
            }
            Drager d;
            d.soort=Drager::bol; d.o=hoeken[w].x; d.r=R;
            P m{};
            for (int f:hoeken[w].T) if (K.telt[f]>=3) m=m+eenh[f];
            d.x=een_v(m);
            const P as=std::abs(d.x.x)<=std::abs(d.x.y) && std::abs(d.x.x)<=std::abs(d.x.z)?P{1,0,0}:std::abs(d.x.y)<=std::abs(d.x.z)?P{0,1,0}:P{0,0,1};
            d.z=een_v(kruis(d.x,as));
            uit.push_back(Stuk{d,true,{lus}});
            for (auto& c:buizen[w]) feiten.push_back(Raak{d,c});
        }
    }
    Romp nieuw=naai(uit);
    nieuw.afwijking=afwijking;
    nieuw.raak=std::move(feiten);
    return nieuw;
}
}

std::optional<Romp> opening(const Romp& r,double straal,std::string& reden) {
    reden.clear();
    const int nf=int(r.vlakken.size());
    if (nf<4 || nf>48 || !(straal>0)) return std::nullopt;
    for (auto& f:r.vlakken) if (f.d.soort!=Drager::vlak || f.lussen.size()!=1) return std::nullopt;
    for (auto& e:r.randen) if (e.a==e.b) return std::nullopt;
    double maat=1;
    for (P p:r.punten) maat=std::max({maat,std::abs(p.x),std::abs(p.y),std::abs(p.z)});
    // Het veelvlak is convex als elk hoekpunt dat niet op een vlak ligt strikt aan de binnenkant van dat vlak ligt.
    std::vector<std::set<int>> op(r.punten.size());
    for (int f=0;f<nf;++f) for (int id:r.vlakken[f].lussen[0]) {
        const auto& e=r.randen[std::abs(id)-1];
        op[e.a].insert(f); op[e.b].insert(f);
    }
    Gekrompen K;
    K.h=halven(r.vlakken,straal);
    for (int f=0;f<nf;++f)
        for (std::size_t p=0;p<r.punten.size();++p)
            if (!op[p].count(f) && teken_dot(K.h[f].n,r.punten[p],K.h[f].o)>=0) return std::nullopt;
    const std::string rs=getal_v(straal);
    if (!krimp(K,"afronden","afronden: geen bol met straal "+rs+" past in het lichaam (het met de straal gekrompen veelvlak is leeg)",
               "afronden: het met straal "+rs+" gekrompen veelvlak is plat (een bol met die straal past alleen in een vlak)",reden))
        return std::nullopt;
    const auto& hoeken=K.hoeken;
    const auto& ribben=K.ribben;
    const int nh=int(hoeken.size());
    // Vergelijk met K: zelfde vlakken, ribben (per paar vlakken) en hoekpunten, en alleen hoekpunten met drie
    // ribben: dan maakt de rollende bol per ribbe dezelfde vlakken (rolbal.cpp), en die weg blijft.
    std::set<std::pair<int,int>> paren;
    {
        std::vector<int> links(r.randen.size(),-1),rechts(r.randen.size(),-1);
        for (int f=0;f<nf;++f) for (int id:r.vlakken[f].lussen[0]) (id>0?links:rechts)[std::abs(id)-1]=f;
        for (std::size_t e=0;e<r.randen.size();++e) paren.insert({std::min(links[e],rechts[e]),std::max(links[e],rechts[e])});
    }
    int vlakken=0;
    for (int f=0;f<nf;++f) if (K.telt[f]>=3) ++vlakken;
    std::vector<int> graad(nh,0);
    bool zelfde=vlakken==nf && ribben.size()==r.randen.size() && nh==int(r.punten.size());
    for (auto& e:ribben) {
        ++graad[e.a]; ++graad[e.b];
        zelfde=zelfde && paren.count({std::min(e.f,e.g),std::max(e.f,e.g)});
    }
    bool drie=true;
    for (int g:graad) drie=drie && g==3;
    if (omgeving_gezet("WKERN_ROND_SPOOR"))
        for (int f=0;f<nf;++f) if (K.telt[f]<3) std::fprintf(stderr,"opening: vlak %d verdwijnt (raakt het gekrompen veelvlak in %d hoekpunten)\n",f,K.telt[f]);
    if (zelfde && drie) return std::nullopt;
    return bouw(K,r.vlakken,straal,true,maat,r.afwijking,"afronden","straal "+rs,reden);
}

std::optional<Romp> halfruimten(const std::vector<Vlak>& vlakken,double a,double b,double maat,std::string& reden) {
    reden.clear();
    eis(a>=0 && b>=0,"halfruimten: krimp en groei niet negatief");
    // Dubbele vlakken (dezelfde drager, dezelfde uitwendige zin) één keer: exact.
    std::vector<Vlak> v;
    for (auto& f:vlakken) {
        eis(f.d.soort==Drager::vlak,"halfruimten: alleen vlakke vlakken");
        const P n=f.zin?f.d.z:f.d.z*-1.;
        bool dubbel=false;
        for (auto& g:v) {
            const P m=g.zin?g.d.z:g.d.z*-1.;
            const double nn[3]={n.x,n.y,n.z},mm[3]={m.x,m.y,m.z},go[3]={g.d.o.x,g.d.o.y,g.d.o.z},fo[3]={f.d.o.x,f.d.o.y,f.d.o.z};
            dubbel=dubbel || (exact::evenwijdig(nn,mm) && dot(n,m)>0 && exact::loodrecht(mm,go,fo));
        }
        if (!dubbel) v.push_back(f);
    }
    if (v.size()<4 || v.size()>48) { reden="offset: "+std::to_string(v.size())+" steunvlakken (rechtstreeks 4 tot 48)"; return std::nullopt; }
    Gekrompen K;
    K.h=halven(v,a);
    const std::string rs=getal_v(a);
    if (!krimp(K,"offset","offset: het lichaam krimpt helemaal weg (de snijding van de met "+rs+" verschoven steunhalfruimten is leeg)",
               "offset: het met "+rs+" gekrompen lichaam is plat",reden))
        return std::nullopt;
    return bouw(K,v,b,false,maat,0,"offset",rs,reden);
}
}
