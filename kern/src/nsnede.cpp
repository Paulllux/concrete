// Sneden van NURBS-lappen met vlakken, vloeren en platen: isolijnen, wanden en snijkrommen.
#include "nurbs.h"
#include "wis.h"

namespace wkern::nurbs {
namespace {

constexpr double eps=1e-10;
using NetPolen=std::vector<std::vector<P>>;
using Tabel=std::vector<Rij>;

// Halveer een tensorproduct volgens de Casteljau. Hetzelfde schema
// begrenst de hoogte in een schijf en de nulverzameling van een snijvlak.
template<class T> auto halveer(const T& net,bool u) {
    T a=net,b=net;
    auto cel=[&](T& t,int i,int j)->auto& { return u?t[i][j]:t[j][i]; };
    const int n=int(u?net.size():net.front().size()),m=int(u?net.front().size():net.size());
    for (int j=0;j<m;++j) for (int k=n-1;k>0;--k) {
        for (int i=0;i<k;++i) cel(b,i,j)=(cel(b,i,j)+cel(b,i+1,j))*.5;
        cel(a,n-k,j)=cel(b,0,j);
    }
    return std::make_pair(a,b);
}

bool boven_vloer(const NetPolen& p,P c,double r,int diepte=0) {
    const P a=p.front().front(),b=p.back().back();
    double dx=std::max({a.x-c.x,c.x-b.x,0.}),dy=std::max({a.y-c.y,c.y-b.y,0.});
    if (r>0 && dx*dx+dy*dy>r*r+eps) return true;
    for (auto& rij:p) for (P q:rij) if (q.z<=c.z+eps) {
        if (diepte==16) return false;
        auto [links,rechts]=halveer(p,diepte%2==0);
        return boven_vloer(links,c,r,diepte+1) && boven_vloer(rechts,c,r,diepte+1);
    }
    return true;
}

template<class F> double nulpunt(F f) {
    double a=0,b=1,x=f(a),y=f(b);
    if (std::abs(x)<1e-13) return a;
    if (std::abs(y)<1e-13) return b;
    eis(x*y<0,"snijkromme verlaat de lap");
    for (int i=0;i<55;++i) {
        double m=(a+b)*.5;
        if (x*f(m)>0) a=m;
        else b=m;
    }
    return (a+b)*.5;
}

// Restrictie op een stijgende kaart maakt ook de verticale projectie
// eenduidig wanneer dezelfde drager elders terugvouwt.
struct Grafiek {
    const Lap& l;
    explicit Grafiek(const Lap& lap):l(lap) {
        eis(l.p.size()==std::size_t(l.gu+1) && l.p.front().size()==std::size_t(l.gv+1),
            "snede vraagt een Bezier-lap zonder tussenknopen");
        for (int i=0;i<=l.gu;++i) for (int j=0;j<=l.gv;++j) {
            P p=l.p[i][j];
            eis(l.w[i][j]==1 && std::abs(p.x-l.p[i][0].x)<eps && std::abs(p.y-l.p[0][j].y)<eps &&
                (!i || p.x>l.p[i-1][j].x+eps) && (!j || p.y>l.p[i][j-1].y+eps),
                "geen veeltermgrafiek met gescheiden, stijgende assen na trim");
        }
    }
    P uv(P p) const {
        return {nulpunt([&](double u){return l(u,0).p.x-p.x;}),
                nulpunt([&](double v){return l(0,v).p.y-p.y;}),0};
    }
    // Exacte isolijn van a naar b. Eerst de variabele as vrijmaken,
    // dan de twee uiteinden met de Casteljau afknippen.
    Kromme iso(P a,P b) const {
        const bool u=a.y==b.y;
        eis(u || a.x==b.x,"trimrand is geen isolijn");
        double s=u?a.x:a.y,t=u?b.x:b.y,z=u?a.y:a.x;
        if (s>t) return keer(iso(b,a));
        eis(t>s,"lege isolijn");
        std::vector<P> p;
        for (int i=0;i<=(u?l.gu:l.gv);++i) {
            std::vector<P> rij;
            for (int j=0;j<=(u?l.gv:l.gu);++j) rij.push_back(u?l.p[i][j]:l.p[j][i]);
            for (int k=int(rij.size())-1;k>0;--k) for (int j=0;j<k;++j)
                rij[j]=rij[j]*(1-z)+rij[j+1]*z;
            p.push_back(rij.front());
        }
        for (int k=int(p.size())-1;k>0;--k) for (int j=0;j<k;++j)
            p[j]=p[j]*(1-s)+p[j+1]*s;
        double f=(t-s)/(1-s);
        for (int k=1;k<int(p.size());++k) for (int j=int(p.size())-1;j>=k;--j)
            p[j]=p[j]*f+p[j-1]*(1-f);
        return bezier(p);
    }
};

P voet(P p,double z=0) { return {p.x,p.y,z}; }

// Een naar boven gerichte lus, de vloer eronder en de gemeenschappelijke
// wand. Waar een schuin vlak op de vloer eindigt, vervalt een staande rib.
void wand(Lichaam& b,const Lus& top,const Kromme& bodem,double straal=0,P as={}) {
    Lus lus{bodem};
    auto verbind=[&](P a,P q) { if (norm(q-a)>eps) lus.push_back(lijn(a,q)); };
    verbind(bodem.p.back(),top.back().p.back());
    for (auto i=top.rbegin();i!=top.rend();++i) lus.push_back(keer(*i));
    verbind(top.front().p.front(),bodem.p.front());
    if (straal>0) b.cilinder(as,{0,0,1},straal,lus);
    else if (lus.size()>2) b.vlak(lus);
}

struct Begrenzing {
    Lus boven,onder;
    std::vector<Lus> gaten,voeten;
    void voeg(const Lus& dak,const Lus& vloer,bool gat) {
        if (gat) {
            gaten.push_back(dak);
            voeten.push_back(keer(vloer));
        } else {
            eis(boven.empty(),"verschil levert losse lichamen op");
            boven=dak;
            onder=keer(vloer);
        }
    }
    void sluit(Lichaam& b,const Lap& l) const {
        eis(!boven.empty(),"geen materiaal over na snede");
        b.trim(l,boven,gaten);
        b.vlak(onder,voeten);
    }
};

// Verschil met een rechthoek. Verzamel alleen de open zijden van de
// overblijvende parametervakken. Binnenranden vallen weg.
template<class F> void rechthoeksverschil(const Lap& l,P a,P c,F omtrek) {
    Rij u{0,1},v{0,1};
    for (P p:{a,c}) {
        if (p.x>l(0,0).p.x && p.x<l(1,1).p.x) u.push_back(nulpunt([&](double t){return l(t,0).p.x-p.x;}));
        if (p.y>l(0,0).p.y && p.y<l(1,1).p.y) v.push_back(nulpunt([&](double t){return l(0,t).p.y-p.y;}));
    }
    std::stable_sort(u.begin(),u.end());
    std::stable_sort(v.begin(),v.end());
    using Knoop=std::pair<int,int>;
    auto behouden=[&](int i,int j) {
        if (i<0 || j<0 || i+1>=int(u.size()) || j+1>=int(v.size())) return false;
        P p=l((u[i]+u[i+1])*.5,(v[j]+v[j+1])*.5).p;
        return p.x<a.x || p.x>c.x || p.y<a.y || p.y>c.y;
    };
    std::map<Knoop,Knoop> randlijn;
    for (int i=0;i+1<int(u.size());++i) for (int j=0;j+1<int(v.size());++j) if (behouden(i,j)) {
        if (!behouden(i,j-1)) randlijn[{i,j}]={i+1,j};
        if (!behouden(i+1,j)) randlijn[{i+1,j}]={i+1,j+1};
        if (!behouden(i,j+1)) randlijn[{i+1,j+1}]={i,j+1};
        if (!behouden(i-1,j)) randlijn[{i,j+1}]={i,j};
    }
    while (!randlijn.empty()) {
        Knoop start=randlijn.begin()->first,k=start;
        std::vector<P> q;
        do {
            auto volgend=randlijn.at(k);
            if (q.size()>=2) {
                P x=q[q.size()-2],y=q.back();
                if ((x.x==y.x && y.x==u[k.first]) || (x.y==y.y && y.y==v[k.second])) q.pop_back();
            }
            q.push_back({u[k.first],v[k.second],0});
            randlijn.erase(k);
            k=volgend;
        } while (k!=start);
        // Ook het laatste rechte stuk loopt eventueel door meer vakken.
        const P x=q[q.size()-2],y=q.back(),z=q.front();
        if ((x.x==y.x && y.x==z.x) || (x.y==y.y && y.y==z.y)) q.pop_back();
        double zin=0;
        for (std::size_t i=0;i<q.size();++i) zin+=kruis(q[i],q[(i+1)%q.size()]).z;
        omtrek(q,zin<0);
    }
}

void min_blok(Lichaam& b,const Grafiek& dak,P a,P c) {
    const auto& l=dak.l;
    eis(a.x<c.x && a.y<c.y && a.z<0,"ongeldig snijblok of blinde boring");
    for (auto& rij:l.p) for (P p:rij) eis(p.z<c.z,"snijblok gaat niet zeker door het dak");
    Begrenzing r;
    rechthoeksverschil(l,a,c,[&](const std::vector<P>& q,bool gat) {
        Lus boven,onder;
        for (std::size_t i=0;i<q.size();++i) {
            auto top=dak.iso(q[i],q[(i+1)%q.size()]),bodem=lijn(voet(top.p.front()),voet(top.p.back()));
            wand(b,{top},bodem);
            boven.push_back(top);
            onder.push_back(bodem);
        }
        r.voeg(boven,onder,gat);
    });
    r.sluit(b,l);
}

// Bewaar op elke drager het deel buiten de contactrechthoek, in de
// eigen parameters van die drager. De snijlijnen zijn recht in 3D,
// ook als de twee parametriseringen verschillende snelheden hebben.
void plaat(Lichaam& b,const Grafiek& g,const Lap& ander,double z,bool boven) {
    const auto& l=g.l;
    const P a=ander.p.front().front(),c=ander.p.back().back();
    for (const auto& rij:l.p) for (P p:rij)
        eis(p.z==a.z,"te verenigen lappen liggen niet in een gemeenschappelijk horizontaal vlak");
    std::vector<Lus> buiten,gaten;
    rechthoeksverschil(l,a,c,[&](const std::vector<P>& q,bool gat) {
        Lus lus;
        for (std::size_t i=0;i<q.size();++i) {
            P p=q[i],e=q[(i+1)%q.size()];
            lus.push_back(lijn(l(p.x,p.y).p,l(e.x,e.y).p));
        }
        (gat?gaten:buiten).push_back(boven?keer(lus):lus);
    });
    eis(gaten.empty() || buiten.size()==1,"onbesliste contactrand");
    for (auto& lus:buiten) b.trim(l,lus,gaten,boven);

    // Knip de rand van elke wand waar de andere plaat begint of eindigt.
    // Binnen de overlap delen de twee wanden daar rechtstreeks een rib.
    Lus sluitvlak;
    for (int i=0;i<4;++i) {
        auto k=rand(l,i);
        P p=k.p.front(),q=k.p.back();
        Rij t{0,1};
        const bool x=i%2==0;
        if (x?(a.y<=p.y && p.y<=c.y):(a.x<=p.x && p.x<=c.x)) {
            for (P r:{a,c}) {
                double f=x?(r.x-p.x)/(q.x-p.x):(r.y-p.y)/(q.y-p.y);
                if (f>0 && f<1) t.push_back(f);
            }
            std::stable_sort(t.begin(),t.end());
        }
        Lus zij;
        for (std::size_t j=1;j<t.size();++j)
            zij.push_back(lijn(p+(q-p)*t[j-1],p+(q-p)*t[j]));
        sluitvlak.push_back(lijn(voet(p,z),voet(q,z)));
        zij.push_back(lijn(q,voet(q,z)));
        zij.push_back(keer(sluitvlak.back()));
        zij.push_back(lijn(voet(p,z),p));
        b.vlak(boven?zij:keer(zij));
    }
    b.vlak(boven?sluitvlak:keer(sluitvlak));
}

// Product van twee veeltermen in Bernsteinvorm.
Rij binom(int n) {
    Rij r(n+1,1);
    for (int i=1;i<=n;++i) r[i]=r[i-1]*(n+1-i)/i;
    return r;
}
template<class T> std::vector<T> product(const std::vector<T>& a,const Rij& b) {
    const int m=int(a.size())-1,n=int(b.size())-1;
    auto x=binom(m),y=binom(n),z=binom(m+n);
    std::vector<T> r(m+n+1);
    for (int i=0;i<=m;++i) for (int j=0;j<=n;++j)
        r[i+j]=r[i+j]+a[i]*(x[i]*y[j]/z[i+j]*b[j]);
    return r;
}

// B_i^g(t) na substitutie van een (eventueel rationale) Bezierparameter.
// In homogene vorm gebruiken alle uitkomsten dezelfde noemer w^g.
Tabel basis(int g,const Rij& t,const Rij& w) {
    Rij x=t,y=t;
    for (std::size_t i=0;i<t.size();++i) {
        double h=w.empty()?1:w[i];
        x[i]=t[i]*h;
        y[i]=(1-t[i])*h;
    }
    Tabel r{{1}};
    for (int h=1;h<=g;++h) {
        r.emplace_back();
        for (int i=h;i>=0;--i) {
            if (i==h) r[i]=product(r[i-1],x);
            else {
                r[i]=product(r[i],y);
                if (i) {
                    Rij extra=product(r[i-1],x);
                    for (std::size_t j=0;j<extra.size();++j) r[i][j]+=extra[j];
                }
            }
        }
    }
    return r;
}
std::vector<P> lift(const Lap& l,const Rij& u,const Rij& v,const Rij& w={}) {
    auto a=basis(l.gu,u,w),b=basis(l.gv,v,w);
    std::vector<P> r(a[0].size()+b[0].size()-1);
    for (int i=0;i<=l.gu;++i) for (int j=0;j<=l.gv;++j) {
        Rij k=product(a[i],b[j]);
        for (std::size_t h=0;h<k.size();++h) r[h]=r[h]+l.p[i][j]*k[h];
    }
    return r;
}

// Bij een lineaire parameterrichting kan kwadratuur over de hele
// getrimde lap de kromming van de rand onderschatten. Voeg knopen
// in ter hoogte van de extrema en de as van de cirkel. De lineaire
// interpolatie verandert de drager noch zijn graad of afgeleiden.
Lap verdeel(const Lap& l,P c,double r) {
    auto knopen=[&](double x,double a,double e) {
        Rij k{0,0};
        for (double d:{-r,0.,r}) {
            double t=(x+d-a)/(e-a);
            if (t-k.back()>=1e-6 && 1-t>=1e-6) k.push_back(t);
        }
        k.insert(k.end(),2,1);
        return k;
    };
    P a=l.p.front().front(),e=l.p.back().back();
    Lap q=l;
    if (l.gu==1) {
        q.ku=knopen(c.x,a.x,e.x);
        q.p.assign(q.ku.size()-2,l.p.front());
        q.w.assign(q.p.size(),l.w.front());
        for (std::size_t i=0;i<q.p.size();++i) for (int j=0;j<=l.gv;++j) {
            double t=q.ku[i+1];
            q.p[i][j]=l.p[0][j]*(1-t)+l.p[1][j]*t;
        }
    }
    if (l.gv==1) {
        q.kv=knopen(c.y,a.y,e.y);
        for (std::size_t i=0;i<q.p.size();++i) {
            P p=q.p[i][0],z=q.p[i][1];
            q.p[i].resize(q.kv.size()-2);
            q.w[i].resize(q.kv.size()-2,1);
            for (std::size_t j=0;j<q.p[i].size();++j) {
                double t=q.kv[j+1];
                q.p[i][j]=p*(1-t)+z*t;
            }
        }
    }
    return q;
}

// Voor een affiene kaart in het grondvlak is de lift van een cirkelboog
// exact rationaal van graad 2(gu+gv).
Kromme op_dak(const Lap& l,const Kromme& boog) {
    const P a=l.p.front().front(),d=l.p.back().back()-a;
    Rij u,v,w{1};
    for (P p:boog.p) {
        u.push_back((p.x-a.x)/d.x);
        v.push_back((p.y-a.y)/d.y);
    }
    auto polen=lift(l,u,v,boog.w);
    for (int j=0;j<l.gu+l.gv;++j) w=product(w,boog.w);
    for (std::size_t j=0;j<w.size();++j) polen[j]=polen[j]/w[j];
    return bezier(polen,w);
}

// Het dak blijft de oorspronkelijke lap, ook voor een gat met een afzonderlijke binnenlus.
void snij_cilinder(Lichaam& b,const Lap& l,P c,double buiten,double binnen) {
    const double r=std::max(buiten,binnen);
    eis((buiten>0 && binnen>=0 && binnen<buiten) || (buiten==0 && binnen>0),
        "ongeldige straal voor cilindrische trim");
    eis(2*(l.gu+l.gv)<=15,"cirkel op lap overschrijdt de ondersteunde graad");
    const P a=l.p.front().front(),e=l.p.back().back(),d=e-a;
    eis(c.x-r>a.x && c.x+r<e.x && c.y-r>a.y && c.y+r<e.y,
        "cilinder raakt of kruist de buitenrand van de lap");
    for (int i=0;i<=l.gu;++i) for (int j=0;j<=l.gv;++j) {
        P p=l.p[i][j];
        eis(std::abs(p.x-a.x-d.x*i/l.gu)<eps && std::abs(p.y-a.y-d.y*j/l.gv)<eps,
            "cilindrische trim vereist een affien grondvlak");
    }
    Begrenzing grenzen;
    if (!buiten) {
        Lus boven,onder;
        for (int i=0;i<4;++i) {
            auto k=rand(l,i);
            boven.push_back(k);
            onder.push_back(lijn(voet(k.p.front(),c.z),voet(k.p.back(),c.z)));
            wand(b,{k},onder.back());
        }
        grenzen.voeg(boven,onder,false);
    }
    for (bool gat:{false,true}) {
        const double straal=gat?binnen:buiten;
        if (straal==0) continue;
        P x{straal,0,0},y{0,gat?-straal:straal,0};
        const P punt[]{x,y,x*(-1),y*(-1),x};
        Lus boven,onder;
        for (int i=0;i<4;++i) {
            auto boog=bezier({c+punt[i],c+punt[i]+punt[i+1],c+punt[i+1]},{1,std::sqrt(.5),1});
            auto top=op_dak(l,boog);
            boven.push_back(top);
            if (gat) {
                // De projectie heeft dezelfde rationale parameter. Dit
                // exacte regelvlak volgt de inwendige omloop en vermijdt
                // een omgekeerde periodieke cilinderkaart langs de naad.
                auto bodem=top;
                for (auto& p:bodem.p) p.z=c.z;
                onder.push_back(bodem);
                b.voeg(regel(bodem,top));
            } else {
                onder.push_back(boog);
                wand(b,{top},boog,straal,c);
            }
        }
        grenzen.voeg(boven,onder,gat);
    }
    grenzen.sluit(b,verdeel(l,c,r));
}

struct VlakSnede {
    double z0,zx,zy;
    double hoogte(P p) const { return z0+zx*p.x+zy*p.y; }
    double verschil(P p) const { return hoogte(p)-p.z; }
    P projectie(P p) const { return voet(p,hoogte(p)); }
};

// Bewijs met de convexe omhulling dat overal waar F = vlak - lap
// nul kan zijn, dF/dt hetzelfde strikte teken heeft. Dan kan er per
// s hoogstens één snijpunt zijn en volstaat bisectie in t.
bool een_tak(const Tabel& h,bool u,int teken,int diepte=0) {
    bool plus=true,min=true,stijgt=true;
    for (std::size_t i=0;i<h.size();++i) for (std::size_t j=0;j<h[i].size();++j) {
        plus &= h[i][j]>eps;
        min &= h[i][j]<-eps;
        if (u && j) stijgt &= teken*(h[i][j]-h[i][j-1])>eps;
        if (!u && i) stijgt &= teken*(h[i][j]-h[i-1][j])>eps;
    }
    if (plus || min || stijgt) return true;
    if (diepte==16) return false;
    auto [a,b]=halveer(h,diepte%2==0);
    return een_tak(a,u,teken,diepte+1) && een_tak(b,u,teken,diepte+1);
}

// Pas tegelijk een parameter t(s) en een ruimtekromme door de
// nulpunten op de Chebyshev-Lobatto-punten. Toets het hele interval
// met Bernsteincoëfficiënten van het verschil tussen de kromme en
// de lift van (s,t(s)). Op het vlak liggen alle polen per constructie.
constexpr int graad=10;
struct Spoor {
    const Lap& l;
    VlakSnede vlak;
    bool u;
    double s0,s1;
    Kromme k{graad,Rij(graad+1,0),{},{}};

    void pas(double a,double b,int diepte=0) {
        auto s=[&](double x){return s0+(s1-s0)*x;};
        auto punt=[&](double x,double y){return u?l(x,y).p:l(y,x).p;};
        const auto gewicht=binom(graad);
        std::vector<P> p(graad+1);
        Rij t(graad+1);
        Tabel m(graad+1,Rij(graad+1));
        for (int i=0;i<=graad;++i) {
            double q=(1-wis::cos(pi*i/graad))*.5,x=s(a+(b-a)*q);
            t[i]=nulpunt([&](double y){return vlak.verschil(punt(x,y));});
            p[i]=punt(x,t[i]);
            for (int j=0;j<=graad;++j) m[i][j]=gewicht[j]*wis::pow(q,j)*wis::pow(1-q,graad-j);
        }
        // De Bernstein-collocatiematrix is totaal positief.
        for (int i=0;i<=graad;++i) {
            double d=m[i][i];
            eis(d>1e-9,"instabiele interpolatie van snijkromme");
            for (int h=i;h<=graad;++h) m[i][h]/=d;
            p[i]=p[i]/d;
            t[i]/=d;
            for (int j=0;j<=graad;++j) if (j!=i) {
                double f=m[j][i];
                for (int h=i;h<=graad;++h) m[j][h]-=f*m[i][h];
                p[j]=p[j]-p[i]*f;
                t[j]-=t[i]*f;
            }
        }
        for (auto& q:p) q=vlak.projectie(q);
        Rij langs{s(a),s(b)};
        auto op_lap=lift(l,u?langs:t,u?t:langs);
        auto verhoogd=product(p,Rij(op_lap.size()-graad,1));
        bool goed=true;
        for (auto y:t) goed &= y>=-eps && y<=1+eps;
        for (std::size_t i=0;i<op_lap.size();++i) goed &= norm(op_lap[i]-verhoogd[i])<1e-9;
        if (!goed) {
            eis(diepte<18 && k.p.size()<8192,"onvoldoende nauwkeurige vlak-lap-snijkromme");
            pas(a,(a+b)*.5,diepte+1);
            pas((a+b)*.5,b,diepte+1);
            return;
        }
        k.k.insert(k.k.end(),graad,b);
        k.p.insert(k.p.end(),p.begin()+(a==0?0:1),p.end());
    }
};

Kromme snijspoor(const Grafiek& dak,VlakSnede vlak,P a,P b) {
    const Lap& l=dak.l;
    Tabel h;
    for (const auto& rij:l.p) {
        h.emplace_back();
        for (P p:rij) h.back().push_back(vlak.verschil(p));
    }
    P x=dak.uv(a),y=dak.uv(b);
    bool eerst=std::abs(x.x-y.x)>=std::abs(x.y-y.y);
    for (bool u:{eerst,!eerst}) {
        double s0=u?x.x:x.y,s1=u?y.x:y.y;
        if (std::abs(s1-s0)<eps || (!een_tak(h,u,1) && !een_tak(h,u,-1))) continue;
        Spoor spoor{l,vlak,u,s0,s1};
        spoor.pas(0,1);
        auto& k=spoor.k;
        k.k.push_back(1);
        k.w.resize(k.p.size(),1);
        return k;
    }
    throw NietOndersteund("snede heeft geen eenduidige tak in u of v");
}

// Vul juist de ontbrekende rib in een rondgang, ook als het eerste
// punt van de rondgang zelf een snijpunt is.
template<class F> void sluit(Lus& lus,F maak) {
    eis(!lus.empty(),"lege vlak-lap-snede");
    std::size_t i=0;
    for (;i<lus.size();++i) {
        P p=lus[i].p.back(),q=lus[(i+1)%lus.size()].p.front();
        if (norm(p-q)>eps) {
            lus.insert(lus.begin()+i+1,maak(p,q));
            return;
        }
    }
}

void snij_vlak(Lichaam& b,const Grafiek& dak,VlakSnede vlak) {
    const auto& l=dak.l;
    Lus boven,vlakdeel,onder;
    P hoeken[]={{0,0,0},{1,0,0},{1,1,0},{0,1,0},{0,0,0}};
    for (int i=0;i<4;++i) {
        auto k=rand(l,i);
        int wissels=0,teken=0;
        for (P p:k.p) {
            double h=vlak.verschil(p);
            if (std::abs(h)<eps) continue;
            int nieuw=h>0?1:-1;
            if (teken && teken!=nieuw) ++wissels;
            teken=nieuw;
        }
        // Descartes in Bernsteinvorm: hoogstens één inwendig nulpunt.
        eis(teken && wissels<2,"snijvlak raakt een laprand of kruist die mogelijk meermaals");
        Rij knik{0,1};
        if (wissels) {
            eis(std::abs(vlak.verschil(k.p.front()))>eps && std::abs(vlak.verschil(k.p.back()))>eps,
                "twee snijpunten langs dezelfde laprand");
            knik.push_back(nulpunt([&](double t){return vlak.verschil(k(t));}));
        }
        if (vlak.hoogte(k.p.front())*vlak.hoogte(k.p.back())<0)
            knik.push_back(nulpunt([&](double t){return vlak.hoogte(k(t));}));
        std::stable_sort(knik.begin(),knik.end());
        auto uv=[&](double t){return hoeken[i]*(1-t)+hoeken[i+1]*t;};
        Lus randwand;
        for (std::size_t j=1;j<knik.size();++j) {
            double s=knik[j-1],t=knik[j];
            P m=k((s+t)*.5);
            if (vlak.hoogte(m)<-eps) continue;
            bool geknipt=vlak.verschil(m)<0;
            auto top=geknipt?lijn(vlak.projectie(k(s)),vlak.projectie(k(t))):dak.iso(uv(s),uv(t));
            (geknipt?vlakdeel:boven).push_back(top);
            randwand.push_back(top);
        }
        if (!randwand.empty()) {
            onder.push_back(lijn(voet(randwand.front().p.front()),voet(randwand.back().p.back())));
            wand(b,randwand,onder.back());
        }
    }
    // Als het snijvlak de vloer kruist is daar nog één rechte zijde.
    // Voeg die voor de ruimtekromme toe aan de rand van het snijvlak.
    sluit(onder,[&](P p,P q) {
        auto k=lijn(p,q);
        auto i=std::find_if(vlakdeel.begin(),vlakdeel.end(),[&](const Kromme& r){return norm(r.p.back()-p)<eps;});
        eis(i!=vlakdeel.end(),"vloersnede los van snijvlak");
        vlakdeel.insert(i+1,k);
        return k;
    });
    bool kruist=false;
    sluit(boven,[&](P p,P q) {
        auto k=snijspoor(dak,vlak,p,q);
        sluit(vlakdeel,[&](P,P){return keer(k);});
        kruist=true;
        return k;
    });
    eis(kruist,"snijvlak kruist het dak niet van rand tot rand");
    b.trim(l,boven);
    b.vlak(vlakdeel);
    b.vlak(keer(onder));
}

} // namespace

void verenig_platen(Lichaam& b,const Lap& eerste,const Lap& tweede,double vloer,double top) {
    eerste.toets();
    tweede.toets();
    P a=eerste.p.front().front(),c=eerste.p.back().back();
    P p=tweede.p.front().front(),q=tweede.p.back().back();
    eis(vloer<a.z && a.z<top && a.x<q.x && a.y<q.y && p.x<c.x && p.y<c.y,
        "platen liggen niet boven elkaar of hebben geen contactvlak");
    plaat(b,Grafiek(eerste),tweede,vloer,false);
    plaat(b,Grafiek(tweede),eerste,top,true);
}

static Grafiek projectie(const Lap& l,P bodem={},double straal=0) {
    l.toets();
    Grafiek dak(l);
    eis(boven_vloer(l.p,bodem,straal),"dak niet zeker boven de vloer");
    return dak;
}
void snij_onder_vlak(Lichaam& b,const Lap& l,P h) {
    snij_vlak(b,projectie(l),{h.x,h.y,h.z});
}
void trek_blok_af(Lichaam& b,const Lap& l,P laag,P hoog) {
    min_blok(b,projectie(l),laag,hoog);
}
void trek_cilinder_af(Lichaam& b,const Lap& l,P basis,double straal,double top) {
    projectie(l);
    eis(basis.z<0,"cilinder gaat niet door de vloer");
    for (const auto& rij:l.p) for (P p:rij) eis(p.z<top,"cilinder gaat niet zeker door het dak");
    snij_cilinder(b,l,voet(basis),0,straal);
}
void begrens_radiaal(Lichaam& b,const Lap& l,P bodem,double straal,double gat) {
    eis(straal>0,"buitencilinder zonder positieve straal");
    projectie(l,bodem,straal);
    snij_cilinder(b,l,bodem,straal,gat);
}

void snij_radiaal_onder(Lichaam& b,const Lap& l,P c,double r,P h) {
    eis(r>0 && l.gu==1 && l.gv==1,"dubbele snede vraagt een cilinder en een bilineair dak");
    projectie(l,c,r);
    const P a=l.p.front().front(),e=l.p.back().back();
    eis(c.x-r>a.x && c.x+r<e.x && c.y-r>a.y && c.y+r<e.y,
        "cilinder raakt of kruist de buitenrand van de lap");
    const VlakSnede vlak{h.x,h.y,h.z};
    eis(vlak.hoogte(c)-r*norm({h.y,h.z,0})>c.z,"snijvlak raakt de vloer");

    // F = vlak - dak = A + Bu + Cv + Duv. In een dubbel nulpunt
    // vallen F en beide afgeleiden weg. Dan is F = D(u-u0)(v-v0)
    // en zijn de twee snijtakken de rechte isolijnen door het punt.
    const double A=vlak.verschil(a),B=vlak.verschil(l.p[1][0])-A,
                 C=vlak.verschil(l.p[0][1])-A,D=vlak.verschil(e)-A-B-C;
    eis(std::abs(D)>eps,"bilineair dak is vlak");
    double u=-C/D,v=-B/D;
    eis(u>0 && u<1 && v>0 && v<1,"stationair punt ligt buiten de lap");
    P s=l(u,v).p,d=voet(s,c.z)-c;
    eis(std::abs(vlak.verschil(s))<eps && norm(d)<r-eps,
        "vlak raakt het bilineaire dak niet binnen de cilinder");
    double x=instr::sqrt(r*r-d.y*d.y),y=instr::sqrt(r*r-d.x*d.x);
    P punten[]={{x,d.y,0},{d.x,y,0},{-x,d.y,0},{d.x,-y,0}};
    Lus vloer;
    Lap dak=verdeel(l,c,r);
    for (int i=0;i<4;++i) {
        P p=punten[i],q=punten[(i+1)%4];
        double t=1+dot(p,q)/(r*r);
        eis(t>1e-5,"snijpunten op de cilinder bijna antipodaal");
        auto boog=bezier({c+p,c+(p+q)/t,c+q},{1,instr::sqrt(t*.5),1});
        auto top=op_dak(l,boog);
        bool geknipt=vlak.verschil(top(.5))<0;
        if (geknipt) {
            top=boog;
            for (P& w:top.p) w=vlak.projectie(w);
        }
        Lus lus{lijn(s,top.p.front()),top,lijn(top.p.back(),s)};
        if (geknipt) b.vlak(lus);
        else b.trim(dak,lus);
        wand(b,{top},boog,r,c);
        vloer.push_back(boog);
    }
    b.vlak(keer(vloer));
}
} // namespace wkern::nurbs
