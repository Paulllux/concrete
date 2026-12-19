// Snijranden van een vrije bewerkingsreeks: takken, knopen, lussen, net en flux.
#include "raakorde.h"
#include "bundel.h"
#include "telprofiel.h"
#include "randintegraal.h"
#include "snijvak.h"
#include "draaiblok.h"
#include "tekenblok.h"
#include "../../frans/src/filtercontrole.h"
#include <memory_resource>
#include <cstdlib>
#include <numeric>
#include <tuple>
#include "wis.h"

namespace wkern::vrij {
namespace rand {
V operator+(V a,const V& b) { for (int j=0;j<3;++j) a[j]=a[j]+b[j]; return a; }
V operator-(V a,const V& b) { for (int j=0;j<3;++j) a[j]=a[j]-b[j]; return a; }
V operator*(V a,S b) { for (auto& x:a) x=x*b; return a; }
S in(const V& a,const V& b) { return a[0]*b[0]+a[1]*b[1]+a[2]*b[2]; }
V kruis(const V& a,const V& b) {
    return {a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]};
}
V een(V a) { return a*(1/wortel(in(a,a))); }
V as(int j) { V r{}; r[j]=1; return r; }
V dwars(const V& a) {
    int k=0;
    for (int j=1;j<3;++j) if (abs(a[j].h)<abs(a[k].h)) k=j;
    return een(kruis(a,as(k)));
}
bool nul(const V& a) { return !a[0].teken() && !a[1].teken() && !a[2].teken(); }
V vector(const Punt& p) { return {getal(p[0]),getal(p[1]),getal(p[2])}; }
Monster6 monster(const V& a) { return {a[0].h,a[1].h,a[2].h}; }
S van(const G& g) {
    auto x=algebra::Breuk(g.laag,g.noemer);
    auto a=x.waarde();
    x=x-binair(a);
    auto b=x.waarde();
    auto c=(x-binair(b)).waarde();
    return S(a,b,c,boven(abs(c)*0x1p-52+algebra::rond_af(g.hoog-g.laag,g.noemer)));
}
P dot(const VecP& a,const V& v) { return a[0]*v[0]+a[1]*v[1]+a[2]*v[2]; }
P dot(const VecP& a,const VecP& b) { return a[0]*b[0]+a[1]*b[1]+a[2]*b[2]; }
Kaart rond(V p,V x,V y,S r,V h={},S l=0) {
    Kaart a;
    a.d=P(1,0,1);
    for (int j=0;j<3;++j) {
        P e(x[j],2*y[j],-x[j]);
        a.p[j]=a.d*p[j]+e*r;
        a.v[j]=a.d*h[j]+e*l;
    }
    return a;
}
Kaart lijn(const V& c,const V& v) {
    Kaart a; a.d=P(1); a.lijn=true;
    for (int j=0;j<3;++j) a.p[j]=P(c[j],v[j],0);
    return a;
}

Model maak(const std::vector<Bewerking>& ops,bool lokaal) {
    Model m;
    double grootste=1;
    for (auto& b:ops) {
        if (b.fijn) {
            auto& q=*b.fijn;
            for (auto v:{&q.straal,&q.eindstraal,&q.lengte,&q.maten[0],&q.maten[1],&q.maten[2]})
                grootste=std::max(grootste,algebra::rond_af(*v,q.noemer));
            continue;
        }
        for (auto x:b.maten) grootste=std::max(grootste,double(x));
        grootste=std::max({grootste,double(b.straal),double(b.eindstraal),double(b.lengte)});
    }
    m.schaal=std::scalbn(1.,std::ilogb(grootste));
    for (Id j=0;j<ops.size();++j) {
        auto& b=ops[j];
        auto p=vector(b.hoek),w=vector(b.richting),maten=vector(b.maten);
        S r=getal(b.straal),e=getal(b.eindstraal),h=getal(b.lengte);
        if (b.fijn) {
            auto& q=*b.fijn;
            auto lees=[&](const Geheel& x){return van({x,x,q.noemer});};
            auto norm=std::max({absoluut(q.richting[0]).bits(),absoluut(q.richting[1]).bits(),
                                absoluut(q.richting[2]).bits()});
            for (int k=0;k<3;++k) {
                p[k]=lees(q.hoek[k]); maten[k]=lees(q.maten[k]);
                w[k]=van({q.richting[k],q.richting[k],Geheel(1).schuif(norm)});
            }
            r=lees(q.straal); e=lees(q.eindstraal); h=lees(q.lengte);
        }
        std::array<V,3> basis{as(0),as(1),as(2)};
        if (!lokaal && b.draai) {
            auto a=beweging(*b.draai,b.eenheid,200);
            V v;
            for (int k=0;k<3;++k) {
                for (int l=0;l<3;++l) basis[l][k]=van(a[4*k+l]);
                v[k]=van(a[4*k+3]);
            }
            auto draai=[&](V x){return basis[0]*x[0]+basis[1]*x[1]+basis[2]*x[2];};
            p=draai(p)+v;
            w=draai(w);
        }
        if (!j) m.oorsprong=p;
        S maat=1/m.schaal;
        p=(p-m.oorsprong)*maat;
        auto begin=Id(m.d.size());
        std::string naam=std::to_string(j)+":";
        if (b.vorm==Vorm::box) {
            for (int k=0;k<3;++k) {
                auto n=basis[k];
                m.d.push_back({Vorm::box,j,naam+"box-"+"xyz"[k],p,n*(-1)});
                m.d.push_back({Vorm::box,j,naam+"box+"+"xyz"[k],p+n*(maten[k]*maat),n});
            }
        } else if (b.vorm==Vorm::bol) {
            m.d.push_back({b.vorm,j,naam+"bol",p,{},r*maat});
        } else {
            w=een(w);
            r=r*maat; e=b.vorm==Vorm::cyl?r:e*maat; h=h*maat;
            if (!r.teken()) { p=p+w*h; w=w*(-1); std::swap(r,e); }
            naam+=b.vorm==Vorm::cyl ? "cyl:":"kegel:";
            m.d.push_back({b.vorm,j,naam+"mantel",p,w,r,h,(e-r)/h});
            m.d.push_back({Vorm::box,j,naam+"onder",p,w*(-1)});
            m.d.push_back({Vorm::box,j,naam+"boven",p+w*h,w});
        }
        // Alle bladeren in een doorsnede leveren samen één lijst van
        // ongelijkheden. De afzonderlijke dragers behouden hun bronblad.
        if (b.soort==Soort::doorsnede) m.ops.back().eind=Id(m.d.size());
        else m.ops.push_back({b.soort,begin,Id(m.d.size())});
    }
    // Een halfvlak dat in meerdere vormen voorkomt krijgt één eigenaar.
    // Alle kopieën wisselen samen bij een overgang door dat vlak.
    for (Id j=0;j<m.d.size();++j) {
        m.bron.push_back(j); m.zin.push_back(1);
        auto& a=m.d[j];
        for (Id i=0;i<j;++i) {
            auto& b=m.d[i];
            if (m.bron[i]!=i || a.vorm!=b.vorm || !nul(kruis(a.w,b.w))) continue;
            if (a.vorm==Vorm::box) {
                if (b.f(a.p).teken()) continue;
                m.zin[j]=in(a.w,b.w).teken();
                auto v=a.p-b.p;
                b.span=std::max(b.span,boven(4+v[0].norm()+v[1].norm()+v[2].norm()));
            } else if (a.vorm==Vorm::bol) {
                if ((a.r-b.r).teken() || !nul(a.p-b.p)) continue;
            } else if (a.mantel()) {
                if (!nul(kruis(a.p-b.p,a.w))) continue;
                int zin=in(a.w,b.w).teken();
                auto z=in(a.p-b.p,b.w);
                if ((a.k-b.k*zin).teken() || (a.r-b.r-z*b.k).teken()) continue;
                // De gemeenschappelijke kaart moet beide eindige
                // stukken bevatten. Elk origineel houdt zijn eigen kappen.
                auto t=z+a.h*zin;
                if (zin<0) std::swap(z,t);
                if ((t-b.h).teken()>0) b.h=t;
                if (z.teken()<0) {
                    b.p=b.p+b.w*z;
                    b.r=b.r+b.k*z;
                    b.h=b.h-z;
                }
                b.gedeeld=true;
            } else continue;
            m.bron[j]=i;
            break;
        }
    }
    return m;
}
}

}

namespace wkern::vrij::rand {
struct Paar {
    std::shared_ptr<Tak> tak;
    std::vector<Grens> grenzen;
    struct Knip { D derde; std::vector<S> wortels; };
    std::map<std::string,Knip> snijpunten;
};
using Paren=std::vector<Paar>;

namespace snel=frans::kern;
// In de generator is de invoerfout begrensd door 2^-50 maal het
// rijmaximum. De rest van iedere schijf verruimt dat maximum zo nodig.
double rest(S x) { return abs(x.m)+abs(x.l)+x.e; }
double fout(const V& x) { return boven(rest(x[0])+rest(x[1])+rest(x[2])); }
double rijmaat(S x) {
    auto e=boven(rest(x));
    return e>=0 ? std::max(abs(x.h),0x1p50*e) : INFINITY;
}
int scheid(S a,S b) {
    int s=snel::verschil(a.h,b.h,boven(rest(a)+rest(b))).teken;
    if (s!=2) WK_SCHIJF(s,(a-b).teken());
    return s;
}

// Een vlak evenwijdig aan een cilinderas wisselt op de mantel alleen
// van teken wanneer zijn asafstand strikt kleiner is dan de straal.
bool eenzijdig(const D& a,const D& b,bool ook_raken=false) {
    if (b.vorm!=Vorm::box || (a.vorm!=Vorm::bol && a.vorm!=Vorm::cyl)) return false;
    auto n=monster(b.w);
    auto fn=fout(b.w);
    if (a.vorm==Vorm::cyl) {
        int t=snel::loodrecht(n.data(),monster(a.w).data(),fn,fout(a.w)).teken;
        if (t!=2) {
            WK_SCHIJF(t,in(a.w,b.w).teken());
            return false;
        }
        if (in(a.w,b.w).teken()) return false;
    }
    int kant=snel::scheiding(monster(a.p).data(),monster(b.p).data(),n.data(),a.r.h,
                            boven(fout(a.p)+fout(b.p)+rest(a.r)),fn).teken;
    if (kant!=2) {
        WK_SCHIJF(kant,(b.f(a.p)*b.f(a.p)-a.r*a.r).teken());
        WK_TEL(paar,semi);
        return kant>0;
    }
    auto z=b.f(a.p);
    int s=(z*z-a.r*a.r).teken();
    if (s) WK_TEL(paar,interval); else WK_TEL(paar,twijfel);
    return s>(ook_raken?-1:0);
}

void voeg(Paren& r,Kaart kaart,const D* ander=nullptr) {
    auto t=std::make_shared<Tak>();
    t->kaart=std::move(kaart);
    if (ander) {
        t->f=t->kaart.beperk(*ander);
        t->lineair=t->f.a.nul();
        if (t->lineair && t->f.b.nul()) {
            // Evenwijdige beschrijvenden. De beschrijvende zelf vormt de ribbe.
            std::vector<S> wortels;
            nulpunten(t->f.c,[&](S x){
                if (x.h>=1) return;
                // Een eenvoudige wortel op een Bernstein-deelgrens kan
                // door beide kinderen zijn ingesloten. Een vaste afgeleide
                // op de omhulling bewijst dat er hoogstens één ligt.
                for (auto y:wortels) if (!(x-y).teken() &&
                    t->f.c.af(x.ruim((x-y).norm())).teken()) return;
                wortels.push_back(x);
                V v;
                for (int j=0;j<3;++j) v[j]=t->kaart.v[j](x)/t->kaart.d(x);
                voeg(r,lijn(t->punt(x,0)+v*.5,v*.5));
            });
            return;
        }
        t->hoogte=true;
        if (!t->lineair) {
            t->disc=t->f.disc();
            if (t->disc.nul()) return;
        }
    }
    auto& p=r.emplace_back();
    p.tak=t;
    p.grenzen={{-1},{1}};
    if (ander) {
        nulpunten(t->lineair?t->f.b:t->f.a,[&](S x){p.grenzen.push_back({x});});
        if (!t->lineair) nulpunten(t->disc,[&](S x){p.grenzen.push_back({x,true});});
        nulpunten(t->f.c,[&](S x){p.grenzen.push_back({x});});
        nulpunten(t->f.a+t->f.b*2+t->f.c,[&](S x){p.grenzen.push_back({x});});
    }
}
// Bij een vlak bijna door de kegeltop kan de hoek langs een complete
// beschrijvende nauwelijks variëren. Neem voor een steil vlak de
// hoogte als parameter. De tweede parameter bestrijkt een koorde in
// richting w × n. Dan is X_t × X_y een negatief veelvoud van n en
// heeft de tak dezelfde oriëntatie -teken(F_y) als in de hoekkaart.
bool koordekaart(const D& a,const D& b,Paren& r) {
    if (a.vorm!=Vorm::kegel || b.vorm!=Vorm::box || !a.k.teken()) return false;
    auto v=kruis(a.w,b.w);
    auto d=in(v,v);
    if (d.marge()<=.5 || !b.f(a.p-a.w*(a.r/a.k)).teken()) return false;
    auto u=kruis(v,a.w)*(1/d);
    auto midden=a.p+a.w*(a.h*.5);
    auto half=(a.w-u*in(a.w,b.w))*(a.h*.5);
    // De halve kaartbreedte overtreft beide eindstralen en dus iedere
    // tussenliggende straal. Alle oplossingen vallen strikt in 0<y<1.
    auto breedte=een(v)*(2*(a.r.norm()+(a.r+a.k*a.h).norm()));
    auto p=midden-u*b.f(midden)-breedte;
    Kaart kaart;
    kaart.d=P(1);
    for (int j=0;j<3;++j) {
        kaart.p[j]=P(p[j],half[j],0);
        kaart.v[j]=P(2*breedte[j]);
    }
    voeg(r,std::move(kaart),&a);
    return true;
}

Paren sneden(const D& a,const D& b) {
    Paren r;
    // Raking geeft hier geen rand tussen de twee dragers, maar kan
    // wel een rand met een derde drager in twee stukken delen.
    if (eenzijdig(a,b,true)) return r;
    if (a.mantel()) {
        auto n=kruis(a.w,b.w);
        auto u=b.mantel() && !nul(n)?een(n):dwars(a.w),v=kruis(a.w,u);
        // Door de kegeltop heeft een snijvlak (of een tweede kegel
        // met dezelfde top) volledige beschrijvenden als doorsnede.
        // Het oplossen naar de hoogte zou alleen de top terugvinden.
        if (a.vorm==Vorm::kegel && a.k.teken() &&
            (b.vorm==Vorm::box || (b.vorm==Vorm::kegel && b.k.teken()))) {
            auto top=a.p-a.w*(a.r/a.k);
            if (b.vorm==Vorm::box ? !b.f(top).teken() : nul(top-(b.p-b.w*(b.r/b.k)))) {
                std::vector<V> punten;
                for (int k:{-1,1}) {
                    auto voet=rond(a.p,u*k,v*k,a.r);
                    auto rand=voet.beperk(b).c;
                    if (rand.nul()) continue;
                    nulpunten(rand,[&](S x){
                        if (x.h>=1) return;
                        V p;
                        for (int j=0;j<3;++j) p[j]=voet.p[j](x)/voet.d(x);
                        // Een nulpunt op een Bernstein-deelgrens kan
                        // door beide kinderen worden gemeld.
                        for (auto& ander:punten) if (nul(p-ander)) return;
                        punten.push_back(p);
                        auto q=p+(top-p)*(-a.h*a.k/a.r);
                        voeg(r,lijn((p+q)*.5,(q-p)*.5));
                    });
                }
                return r;
            }
        }
        for (int k:{-1,1}) {
            if (b.vorm==Vorm::box && nul(kruis(a.w,b.w)) &&
                (!b.f(a.p).teken() || !b.f(a.p+a.w*a.h).teken())) {
                bool boven=b.f(a.p).teken()!=0;
                auto straal=boven?a.r+a.k*a.h:a.r;
                if (straal.teken()>0) voeg(r,rond(boven?a.p+a.w*a.h:a.p,u*k,v*k,straal));
            } else voeg(r,rond(a.p,u*k,v*k,a.r,a.w*a.h,a.k*a.h),&b);
        }
    } else if (a.vorm==Vorm::bol) {
        V w;
        S z;
        if (b.vorm==Vorm::bol) {
            auto diff=b.p-a.p;
            if (nul(diff)) return r;
            auto d=wortel(in(diff,diff));
            w=diff*(1/d); z=(a.r*a.r-b.r*b.r+d*d)/(2*d);
        } else { w=b.w; z=in(b.p-a.p,w); }
        auto q=a.r*a.r-z*z;
        if (q.teken()<=0) return r;
        auto u=dwars(w),v=kruis(w,u);
        for (int k:{-1,1}) voeg(r,rond(a.p+w*z,u*k,v*k,wortel(q)));
    } else {
        auto n=kruis(a.w,b.w);
        if (nul(n)) return r;
        auto c=(kruis(b.w,n)*in(a.p,a.w)+kruis(n,a.w)*in(b.p,b.w))*(1/in(n,n));
        // De reikwijdte omvat ook ver uit elkaar liggende delen
        // die op hetzelfde steunvlak liggen.
        auto w=een(n);
        voeg(r,lijn(c+w*in(a.p-c,w),w*a.span));
    }
    return r;
}

// Cache per rekendraad. De geometrie én de vaste naam horen bij een
// sleutel. Alleen ongetrimde bogen zijn onafhankelijk van de andere vormen.
bool zelfde(S a,S b) { return a.h==b.h && a.m==b.m && a.l==b.l && a.e==b.e; }
bool zelfde(const D& a,const D& b) {
    if (a.vorm!=b.vorm || a.naam!=b.naam || a.span!=b.span || !zelfde(a.r,b.r) ||
        !zelfde(a.h,b.h) || !zelfde(a.k,b.k)) return false;
    for (int j=0;j<3;++j)
        if (!zelfde(a.p[j],b.p[j]) || !zelfde(a.w[j],b.w[j])) return false;
    return true;
}
Paren& paar(const D& a,const D& b) {
    struct Vak { D a,b; Paren p; };
    thread_local std::map<std::pair<std::string,std::string>,Vak> cache;
    static const bool hergebruik=!omgeving_gezet("WKERN_GEEN_CACHE");
    if (!hergebruik || cache.size()>1024) cache.clear();
    auto& v=cache[{a.naam,b.naam}];
    if (!zelfde(a,v.a) || !zelfde(b,v.b)) v={a,b,sneden(a,b)};
    return v.p;
}
struct Opbouw {
    BRep b;
    std::shared_ptr<Snijgrens> g;
    Model& m;
    std::pmr::monotonic_buffer_resource arena;
    std::pmr::vector<Grens> z;
    std::pmr::vector<int> tekens;
    std::pmr::vector<Tekenblok> blokken;
    std::vector<std::pair<Id,int>> zijden;
    std::vector<Snijvak> vak;
    bool genest=false;
    const std::vector<Bewerking>& ops;
    bool lokaal;
    Opbouw(Model model,const std::vector<Bewerking>& bron,bool gemeenschappelijk):g(std::make_shared<Snijgrens>()),m(g->model),z(&arena),tekens(&arena),blokken(&arena),ops(bron),lokaal(gemeenschappelijk) {
        m=std::move(model);
        vak=snijvakken(m);
        genest=m.ops.size()!=ops.size();
        tekens.resize(m.d.size()); z.reserve(m.d.size()*16+32);
        b.vrij=std::make_shared<Geometrie>();
        b.vrij->snijgrens=g;
        static const bool avx=heeft_avx2();
        if (avx) {
            blokken.resize((m.d.size()+3)/4);
            for (Id j=0;j<m.d.size();++j) {
                auto& d=m.d[j];
                auto& t=blokken[j/4];
                auto zet=[&](double* rij,S x,double& maat) {
                    rij[j%4]=x.h;
                    maat=std::max(maat,rijmaat(x));
                };
                for (int k=0;k<3;++k) { zet(t.p[k],d.p[k],t.afstand); zet(t.n[k],d.w[k],t.normaal); }
                zet(t.r,d.r,t.afstand); zet(t.k,d.k,t.helling);
                if (d.vorm==Vorm::box) t.vlak|=1<<(j%4);
            }
        }
    }
    Id knoop(const V& p) {
        for (Id j=0;j<g->knopen.size();++j) {
            auto& q=g->knopen[j];
            // Meestal onderscheidt de eerste coördinaat de knopen al.
            if (scheid(q[0],p[0])==2 && nul(q-p)) return j;
        }
        auto j=Id(g->knopen.size()); g->knopen.push_back(p); return j;
    }
    bool tekens_bij(const V& p,Id a,Id c) {
        bool meer=false;
        auto x=monster(p);
        double schaal=1;
        for (auto u:p) schaal=std::max(schaal,rijmaat(u));
        for (Id i=0;i<m.d.size();i+=4) {
            unsigned masker=0;
            if (!blokken.empty()) {
                auto& t=blokken[i/4];
                double d=std::max(t.afstand,schaal),n=t.normaal,k=t.helling;
                if (std::max({d,n,k})<=snel::kaart_grens)
                    masker=tekenblok(t,x.data(),snel::vlakzijde_delta*(n*d),
                                     snel::kaart_delta*(d*d*n*n*k*k));
            }
            for (Id j=i;j<std::min(i+4,Id(m.d.size()));++j,masker>>=1) {
                if (j==a || j==c || m.bron[j]!=j) continue;
                auto& d=m.d[j];
                int s=(masker&1)?1:(masker&16)?-1:2;
                if (blokken.empty()) {
                    auto q=monster(d.p),n=monster(d.w);
                    auto e=boven(fout(p)+fout(d.p)+rest(d.r));
                    s=d.vorm==Vorm::box ? snel::vlakzijde(x.data(),q.data(),n.data(),e,fout(d.w)).teken
                      : snel::kaart(x.data(),q.data(),n.data(),d.r.h,d.k.h,e,fout(d.w),boven(rest(d.k))).teken;
                }
                if (s!=2) {
                    WK_SCHIJF(s,d.f(p).teken());
                    WK_TEL(positie,semi);
                    tekens[j]=s;
                } else {
                    tekens[j]=d.f(p).teken();
                    if (tekens[j]) WK_TEL(positie,interval); else { WK_TEL(positie,twijfel); meer=true; }
                }
            }
        }
        return meer;
    }
    void stuk(const std::shared_ptr<Tak>& t,Id a,Id c,Grens l,Grens h,int tak) {
        S x=(l.t+h.t)*.5;
        if (t->hoogte) {
            S d;
            if (!t->lineair) {
                d=t->disc(x);
                if (d.teken()<=0) return;
                d=wortel(d);
            }
            auto y=t->y(x,tak,d);
            if (y.teken()<=0 || (1-y).teken()<=0) return;
        }
        auto p=t->punt(x,tak);
        if (tekens_bij(p,a,c)) {
            if (auto rij=bundel(m,ops,lokaal,tekens,a,c,*t,x,p)) {
                for (auto sector:*rij) verbind(t,l,h,tak,sector);
                return;
            }
        }
        auto mat=[&](int i,int j){return int(m.materiaal(tekens,a,i,c,j));};
        int mm=mat(-1,-1),mp=mat(-1,1),pm=mat(1,-1),pp=mat(1,1);
        int k=mm-mp-pm+pp;
        if (!k) return;
        int za=mm-pm+mp-pp,zc=mm-mp+pm-pp;
        int ori;
        if (t->hoogte) ori=-(t->lineair ? t->f.b.teken(x):tak);
        else {
            auto& kaart=t->kaart;
            V v;
            for (int i=0;i<3;++i) v[i]=kaart.p[i].af(x)-p[i]*kaart.d.af(x);
            ori=in(v,kruis(m.d[a].normaal(p),m.d[c].normaal(p))).teken();
        }
        if (!ori) throw NietOndersteund("onbesliste oriëntatie van actieve snijboog");
        if (abs(k)==2) {
            // Twee tegenoverliggende materiaalsectoren houden ieder
            // hun eigen paar halfribben op dezelfde geometrische boog.
            for (int i:{-1,1}) {
                int j=k>0?i:-i;
                verbind(t,l,h,tak,{a,c,-i,-j,ori*i*j});
            }
        } else verbind(t,l,h,tak,{a,c,za,zc,ori*k});
    }
    void verbind(const std::shared_ptr<Tak>& t,Grens l,Grens h,int tak,Sector sector) {
        auto [a,c,za,zc,richting]=sector;
        auto i=knoop(t->punt(l.t,tak,l.keer)),j=knoop(t->punt(h.t,tak,h.keer));
        Id r=Id(g->bogen.size()),u=Id(b.halfribben.size());
        g->bogen.push_back({t,l,h,tak,a,c,richting});
        b.ribben.push_back({i,j,u,u+1,{-1}});
        b.halfribben.push_back({i,geen,u+1,geen,r});
        b.halfribben.push_back({j,geen,u,geen,r});
        zijden.emplace_back(a,za); zijden.emplace_back(c,zc);
        if (richting<0) std::swap(zijden[u],zijden[u+1]);
    }
    void knip(Paar& e,Id a,Id c) {
        auto& t=*e.tak;
        auto deel=vak[a];
        deel.snij(vak[c]);
        if (t.kaart.lijn) deel.lijn(t.kaart);
        if (deel.leeg()) return;
        z.assign(e.grenzen.begin(),e.grenzen.end());
        for (Id j=0;j<m.d.size();++j) if (j!=a && j!=c && m.bron[j]==j) {
            if (genest && (vak[j].leeg() || deel.los(vak[j]))) continue;
            if (t.hoogte && !m.d[a].gedeeld && m.d[j].op==m.d[a].op) continue;
            if (eenzijdig(m.d[a],m.d[j]) || eenzijdig(m.d[c],m.d[j]) ||
                eenzijdig(m.d[j],m.d[a]) || eenzijdig(m.d[j],m.d[c])) continue;
            if (e.snijpunten.size()>128) e.snijpunten.clear();
            auto& cache=e.snijpunten[m.d[j].naam];
            if (!zelfde(cache.derde,m.d[j])) {
                auto q=t.kaart.beperk(m.d[j]);
                auto snede=t.hoogte?t.f.snij(q):q.c;
                Paar::Knip knip{m.d[j]};
                try { nulpunten(snede,[&](S x){knip.wortels.push_back(x);}); }
                catch (const Splits&) {
                    if (vak[j].leeg() || deel.los(vak[j])) continue;
                    throw NietOndersteund("meervoudige driesnede van "+m.d[a].naam+" en "+m.d[c].naam+" met "+m.d[j].naam);
                }
                cache=std::move(knip);
            }
            for (auto x:cache.wortels) z.push_back({x});
        }
        std::stable_sort(z.begin(),z.end(),[](auto& l,auto& h){
            return std::tie(l.t.h,l.t.m,l.t.l)<std::tie(h.t.h,h.t.m,h.t.l);
        });
        Id n=0;
        for (auto v:z) {
            if (n && scheid(v.t,z[n-1].t)!=2) {
                WK_TEL(volgorde,semi);
                z[n++]=v;
            } else if (n && !(v.t-z[n-1].t).teken()) {
                WK_TEL(volgorde,twijfel);
                if (v.keer || (!z[n-1].keer && v.t.e<z[n-1].t.e)) z[n-1]=v;
            } else {
                if (n) WK_TEL(volgorde,interval);
                z[n++]=v;
            }
        }
        for (Id i=1;i<n;++i) {
            stuk(e.tak,a,c,z[i-1],z[i],1);
            if (t.hoogte && !t.lineair) stuk(e.tak,a,c,z[i-1],z[i],-1);
        }
    }
    void bogen() {
        for (Id i=0;i<m.d.size();++i) for (Id j=0;j<i;++j) {
            if (m.bron[i]!=i || m.bron[j]!=j) continue;
            if (vak[i].leeg() || vak[j].leeg() || vak[i].los(vak[j])) continue;
            Id a=i,c=j;
            // Een constante beschrijvenderichting geeft een lagere
            // graad voor de leidende coëfficiënt van de vergelijking.
            auto graad=[](const D& d){return d.vorm==Vorm::cyl?3:d.mantel()?2:d.vorm==Vorm::bol?1:0;};
            if (graad(m.d[c])>graad(m.d[a])) std::swap(a,c);
            try {
                Paren koorden;
                auto& rij=genest && koordekaart(m.d[a],m.d[c],koorden) ? koorden:paar(m.d[a],m.d[c]);
                for (auto& e:rij) knip(e,a,c);
            } catch (const Splits&) {
                throw NietOndersteund("onbesliste snijtak "+m.d[a].naam+" en "+m.d[c].naam);
            }
        }
    }
    void lussen();
    void bollen();
};


void Opbouw::lussen() {
    auto& h=b.halfribben;
    std::map<std::pair<Id,int>,Id> vlakken;
    std::multimap<std::pair<Id,Id>,Id> vertrek;
    std::vector<Id> f(h.size());
    for (Id j=0;j<h.size();++j) {
        auto [it,nieuw]=vlakken.emplace(zijden[j],Id(b.vlakken.size()));
        if (nieuw) {
            Drager d{-1,0}; d.definitie=zijden[j].first;
            b.vlakken.push_back({d,zijden[j].second,geen});
        }
        f[j]=it->second;
        vertrek.emplace(std::make_pair(f[j],h[j].begin),j);
    }
    for (Id j=0;j<h.size();++j) {
        auto sleutel=std::make_pair(f[j],h[h[j].tegen].begin);
        auto [a,c]=vertrek.equal_range(sleutel);
        if (a==c) throw NietOndersteund("open randlus op "+m.d[zijden[j].first].naam);
        // Bij een knoop met meerdere uitgangen ligt het materiaal
        // links tussen de inkomende en de eerstvolgende uitgaande tak.
        for (auto k=std::next(a);k!=c;++k)
            if (eerder(*g,zijden[j].first,zijden[j].second,sleutel.second,
                      h[j].tegen,k->second,a->second)) a=k;
        h[j].volgende=a->second;
        vertrek.erase(a);
    }
    for (Id j=0;j<h.size();++j) if (h[j].lus==geen) {
        Id l=Id(b.lussen.size());
        b.vlakken[f[j]].lussen.push_back(l);
        b.lussen.push_back({j,f[j]});
        Id k=j;
        do {
            if (h[k].lus!=geen) throw std::logic_error("dubbele snijboog");
            h[k].lus=l;
            k=h[k].volgende;
        } while (k!=j);
    }
    bollen();
    for (Id j=0;j<b.vlakken.size();++j) if (b.vlakken[j].schil==geen) {
        Id s=Id(b.schillen.size());
        auto& rij=b.schillen.emplace_back().vlakken;
        b.vlakken[j].schil=s;
        rij.push_back(j);
        for (Id k=0;k<rij.size();++k) for (Id l:b.vlakken[rij[k]].lussen) {
            Id u=b.lussen[l].begin,t=u;
            do {
                Id v=f[h[t].tegen];
                if (b.vlakken[v].schil==geen) { b.vlakken[v].schil=s; rij.push_back(v); }
                t=h[t].volgende;
            } while (t!=u);
        }
    }
}

void Opbouw::bollen() {
    g->omlopen.resize(m.d.size());
    for (Id a=0;a<m.d.size();++a) {
        auto& d=m.d[a];
        if (d.vorm!=Vorm::bol || m.bron[a]!=a) continue;
        V buiten{};
        double beste=-1,binnen=-1;
        int zin=0;
        bool rand=false;
        for (auto& f:b.vlakken) if (f.drager.definitie==a) rand=true;
        auto probeer=[&](V u) {
            auto p=d.p+u*d.r;
            tekens_bij(p,a,geen);
            double marge=1e30;
            for (Id j=0;j<m.d.size();++j) if (j!=a && m.bron[j]==j) {
                if (!tekens[j]) return;
                marge=std::min(marge,abs(m.d[j].f(p).h));
            }
            int z=int(m.materiaal(tekens,a,-1,geen,0))-int(m.materiaal(tekens,a,1,geen,0));
            if (z && marge>binnen) { binnen=marge; zin=z; }
            if (!z && marge>beste) { beste=marge; buiten=u; }
        };
        for (int j=0;j<3;++j) for (int k:{-1,1}) probeer(as(j)*k);
        for (int j=0;j<32;++j) probeer(een(V{double((j*7)%17-8),double((j*11)%23-11),double(j-15)}));
        if (rand && beste<0) {
            for (auto& e:g->bogen) if (e.a==a || e.b==a) {
                auto p=e.tak->punt((e.l.t+e.h.t)*.5,e.z);
                auto x=een(p-d.p),n=m.d[e.a==a?e.b:e.a].normaal(p);
                auto v=een(n-x*in(n,x));
                for (double t=.25;t>1e-18;t*=.125) {
                    probeer(een(x+v*t)); probeer(een(x-v*t));
                    if (beste>=0) break;
                }
                if (beste>=0) break;
            }
        }
        if (beste>=0) d.pool=buiten;
        else if (rand || !zin) throw NietOndersteund("geen vrije pool op bolkaart");
        else {
            Drager dr{-1,0}; dr.definitie=a;
            b.vlakken.push_back({dr,zin,geen});
            g->omlopen[a]=zin;
        }
    }
}

// Als twee aantoonbaar verschillende uiteinden van een rechte ribbe
// in alle drie de componenten naar hetzelfde netpunt afronden, geldt
// dit ook voor elk tussenmonster op het lijnstuk.
bool verdwijnt(const BRep& b,const Snijgrens& g) {
    auto& m=g.model;
    for (Id j=0;j<b.ribben.size();++j) if (g.bogen[j].tak->kaart.lijn) {
        auto& e=b.ribben[j];
        auto a=g.knopen[e.a],c=g.knopen[e.b];
        if (nul(a-c)) continue;
        auto p=m.oorsprong+a*m.schaal,q=m.oorsprong+c*m.schaal;
        if (een_afronding(p[0],q[0]) && een_afronding(p[1],q[1]) &&
            een_afronding(p[2],q[2])) return true;
    }
    return false;
}

Net net(const BRep& b,const Snijgrens& g,int dichtheid,bool herstel) {
    auto& m=g.model;
    Net n;
    auto zet=[&](V p){
        auto j=Id(n.monsters.size());
        n.monsters.push_back(monster(m.oorsprong+p*m.schaal));
        return j;
    };
    std::vector<Netkaart> kaarten;
    for (auto& f:b.vlakken) {
        auto& a=m.d[f.drager.definitie];
        kaarten.push_back({a.vorm,monster(m.oorsprong+a.p*m.schaal),monster(a.w),
                           (a.r*m.schaal).h,(a.h*m.schaal).h,
                           (a.r+a.k*a.h).teken()?((a.r+a.k*a.h)*m.schaal).h:0.,monster(a.pool),
                           (dichtheid==2 || dichtheid==8) && a.vorm==Vorm::cyl});
    }
    std::vector<std::vector<Id>> rijen;
    auto& h=b.halfribben;
    std::vector<Id> knopen(h.size(),geen);
    for (Id j=0;j<h.size();++j) if (knopen[j]==geen) {
        Id v=zet(g.knopen[h[j].begin]),t=j;
        do { knopen[t]=v; t=h[h[t].tegen].volgende; } while (t!=j);
    }
    for (Id j=0;j<g.bogen.size();++j) {
        auto& a=g.bogen[j];
        auto& rij=rijen.emplace_back();
        rij.push_back(knopen[2*j]);
        if (!a.tak->kaart.lijn) {
            auto monsterpunt=[&](double u) {
                auto t=(1-wis::cos(u*pi_d))*.5;
                return a.tak->punt(a.l.t+(a.h.t-a.l.t)*t,a.z);
            };
            int aantal=dichtheid*std::max(3,int(std::ceil((a.h.t-a.l.t).h*24)));
            // Een extra monster op een zeer korte boog kan na afronding
            // met een eindpunt samenvallen. Gebruik in de weergave één
            // koorde als zowel de boogparameter als de afstanden klein zijn.
            if ((a.h.t-a.l.t).norm()<1e-11 && b.ribben[j].a!=b.ribben[j].b) {
                auto p=g.knopen[b.ribben[j].a];
                auto v=g.knopen[b.ribben[j].b]-p,u=monsterpunt(.5)-p;
                if (in(v,v).norm()<1e-22 && in(u,u).norm()<1e-22) aantal=1;
            }
            for (int k=1;k<aantal;++k) rij.push_back(zet(monsterpunt(double(k)/aantal)));
        }
        rij.push_back(knopen[2*j+1]);
    }
    randnet(b,kaarten,rijen,n,herstel);
    return n;
}


// Primitieven van X/3. De translatie C draagt C.(X × dX)/6 bij.
// Kies voor een kegel de top, voor een bol de vrije projectiepool.
V centrum(const D& d) {
    return d.vorm==Vorm::kegel ? d.p-d.w*(d.r/d.k):d.p;
}
S aanvulling(const D& d,const V& x,const V& dx,S derde) {
    if (d.vorm==Vorm::bol) {
        auto u=x-d.p;
        return -d.r*d.r*in(d.pool,kruis(u,dx))/(3*(d.r-in(d.pool,u)));
    }
    if (d.vorm==Vorm::cyl) {
        auto u=x-d.p;
        return -in(d.w,u)*in(d.w,kruis(u,dx))*derde;
    }
    return {};
}
S deel(const Model& m,const Boog& e,Grens l,Grens r,bool fijn) {
    auto& a=m.d[e.a];
    auto& b=m.d[e.b];
    // De gemeenschappelijke translatie valt al voor de integratie weg.
    // Het kruisproduct is voor beide kanten van de boog hetzelfde.
    const S derde=S(1)/3;
    const V verschil=(centrum(a)-centrum(b))*(derde*.5);
    return langs([&](const V& p,const V& v) {
        return in(verschil,kruis(p,v))+aanvulling(a,p,v,derde)-aanvulling(b,p,v,derde);
    },e,l,r,fijn,e.richting);
}
G bereken(const Snijgrens& g,std::size_t bits) {
    auto& m=g.model;
    if (bits>192) throw NietOndersteund("randinterval beslist afronding niet");
    S som;
    for (auto& e:g.bogen) som=som+deel(m,e,e.l,e.h,bits>96);
    G uit=g.bogen.empty()?G{}:bereik(som*m.schaal*m.schaal*m.schaal);
    for (Id j=0;j<m.d.size();++j) if (g.omlopen[j]) {
        auto r=m.d[j].r*m.schaal;
        auto pi=van(algebra::inhoud::cilinder(1,1,160));
        uit=uit+bereik(pi*r*r*r*4*g.omlopen[j]/3);
    }
    return uit;
}
} // namespace wkern::vrij::rand

namespace wkern::vrij {
// Axiaal veld z w met z gemeten vanaf het bolmidden. De cilinderwand
// draagt niets bij. Op de twee halve bollen geeft de projectie samen
// 2 sqrt(R²-ρ²) dA. De randprimitieve is 2 (R³-z³) dφ/3, continu op
// de as na deling door ρ². De sluitboog op de evenaar telt apart mee.
algebra::inhoud::Grenzen bolrandflux(Maat R0,Maat r0,const algebra::Reeel& afstand,
                                     int binnen,int buiten,std::size_t bits) try {
    using namespace rand;
    namespace i=algebra::inhoud;
    if (bits>192) throw NietOndersteund("bolrandinterval beslist afronding niet");
    auto schaal=std::scalbn(1.,std::ilogb(double(std::max(R0,r0))));
    S R=getal(R0)/schaal,r=getal(r0)/schaal;
    S d=van(i::grenzen(afstand,192))/schaal;
    S A=R*R-(d-r)*(d-r),B=(d+r)*(d+r)-R*R;
    auto heel=[&](int zin){return zin ? i::bol(R0,bits)*zin:G{};};
    if (binnen==buiten) return heel(binnen);
    if (A.teken()<=0) return heel(d.h>r.h?buiten:binnen);
    // t=tan(θ/2) op de eerste helft en cot(θ/2) op de tweede.
    // De keerpunten hebben een kwadratische lokale parameter u.
    auto stuk=[&](bool tweede,S l,S h,bool keer) {
        if (!(h-l).teken()) return S{};
        S delta=h-l;
        auto f=[&](S u) {
            S t=l+delta*(keer?u*u:u);
            S dt=keer?2*delta*u:delta;
            S w=1/(1+t*t);
            S z;
            if (keer) z=u*wortel((t+l)*delta*(tweede?A:-B)*w);
            else if (!B.teken()) z=(tweede?t:S(1))*wortel(A*w);
            else z=wortel((tweede?A*t*t-B:A-B*t*t)*w);
            S cosinus=(tweede?t*t-1:1-t*t)*w;
            return (z+R*R/(R+z))*r*(r-d*cosinus)*2*w*dt;
        };
        return integraal(f,bits>96)*(delta.h<0?-1:1);
    };
    S randdeel;
    auto pi=van(i::cilinder(1,1,180));
    S hoek;
    if (B.teken()>0) {
        if ((A-B).teken()<=0) randdeel=stuk(false,wortel(A/B),0,true);
        else randdeel=stuk(false,0,1,false)+stuk(true,wortel(B/A),1,true);
        S x=R*R+d*d-r*r;
        S t=wortel(A*B)/(2*R*d+(x.h<0?-x:x));
        const i::Reeks nul{192,{{}}};
        auto w=atan(nul.constante(bereik(t)))*2;
        hoek=van({w.c[0].l,w.c[0].h,Geheel(1).schuif(w.bits)});
        if (x.h<0) hoek=pi-hoek;
    } else randdeel=stuk(false,0,1,false)+stuk(true,0,1,false);
    auto v=(R*R*R*(hoek*binnen+(pi-hoek)*buiten)+randdeel*(binnen-buiten))*4/3;
    return bereik(v*schaal*schaal*schaal);
} catch (const rand::Splits&) {
    throw NietOndersteund("onbesliste bolrand");
}

std::optional<BRep> snijrand(const std::vector<Bewerking>& ops,bool lokaal) {
    if (ops.empty() || ops[0].soort!=Soort::basis) return {};
    for (auto& b:ops) {
        if (b.plaats || (b.vorm!=Vorm::box && b.vorm!=Vorm::bol && b.vorm!=Vorm::cyl && b.vorm!=Vorm::kegel) ||
            (b.soort!=Soort::basis && b.soort!=Soort::min && b.soort!=Soort::snij &&
             b.soort!=Soort::plus && b.soort!=Soort::doorsnede)) return {};
    }
    try {
        rand::Opbouw o(rand::maak(ops,lokaal),ops,lokaal);
        o.bogen();
        o.lussen();
        auto& g=*o.b.vrij;
        g.eenheid=ops[0].eenheid;
        if (lokaal) g.draai=ops[0].draai;
        g.bereken=[r=o.g](std::size_t bits) { return rand::bereken(*r,bits); };
        g.net=[r=o.g](const BRep& grens) {
            // Behoud eerst alle vier de oorspronkelijke bemonsteringen.
            // Pas daarna mogen aangrenzende randmonsters samenvallen.
            for (int poging=0;;++poging) {
                try { return rand::net(grens,*r,1<<(poging%4),poging>=4); }
                catch (const std::runtime_error&) {
                    if (poging==7) {
                        if (rand::verdwijnt(grens,*r))
                            throw NietOndersteund("positieve ribbe verdwijnt op het binary64-net");
                        throw;
                    }
                }
                catch (const rand::Splits&) { throw NietOndersteund("onbesliste bemonstering"); }
            }
        };
        return std::move(o.b);
    } catch (const rand::Splits&) { throw NietOndersteund("onbesliste scheiding van snijtakken"); }
}

std::size_t randknopen(const BRep& b) { return b.vrij->snijgrens->knopen.size(); }
std::string toets_snijrand(const BRep& b) {
    auto& g=*b.vrij->snijgrens;
    auto& h=b.halfribben;
    if (h.size()!=2*g.bogen.size() || b.ribben.size()!=g.bogen.size()) return "aantal snijbogen";
    std::vector<bool> gezien(h.size()),lus(b.lussen.size()),vlak(b.vlakken.size()),punt(g.knopen.size());
    for (Id s=0;s<b.schillen.size();++s) for (Id j:b.schillen[s].vlakken) {
        if (j>=vlak.size() || vlak[j]) return "vrije schilverwijzing";
        vlak[j]=true;
        auto& v=b.vlakken[j];
        Id d=v.drager.definitie;
        if (d>=g.model.d.size() || v.schil!=s || std::abs(v.zin)!=1) return "onbekende drager";
        if (v.lussen.empty() && g.omlopen[d]!=v.zin) return "ontbrekende begrenzing";
        for (Id l:v.lussen) {
            if (l>=lus.size() || lus[l] || b.lussen[l].vlak!=j) return "onbekende lus";
            lus[l]=true;
            Id start=b.lussen[l].begin,k=start;
            do {
                if (k>=h.size() || gezien[k] || h[k].lus!=l || h[k].tegen!=(k^1) || h[k].ribbe!=k/2)
                    return "onbekende halfribbe";
                gezien[k]=true;
                auto& e=g.bogen[k/2];
                auto& r=b.ribben[k/2];
                Id p=h[k].begin,n=h[k].volgende;
                if (r.heen!=2*(k/2) || r.terug!=r.heen+1 || p>=punt.size() || p!=(k%2?r.b:r.a) ||
                    n>=h.size() || h[n].begin!=h[k^1].begin) return "open snijrand";
                if (d!=((k%2==0)==(e.richting==1)?e.a:e.b) || g.model.d[d].f(g.knopen[p]).teken())
                    return "knoop buiten snijdrager";
                punt[p]=true;
                k=n;
            } while (k!=start);
        }
    }
    for (auto r:{&gezien,&lus,&vlak,&punt}) if (std::find(r->begin(),r->end(),false)!=r->end()) return "losse snijrand";
    return {};
}

void randnamen(const BRep& b,Namen& namen) {
    auto& g=*b.vrij->snijgrens;
    auto naam=[&](Id i){return g.model.d[i].naam;};
    for (auto& v:b.vlakken) namen.vlakken.push_back(naam(v.drager.definitie));
    std::map<std::string,std::vector<Id>> delen;
    for (auto& e:g.bogen) {
        auto a=naam(e.a),c=naam(e.b);
        if (a>c) std::swap(a,c);
        delen[a+"|"+c].push_back(Id(namen.ribben.size()));
        namen.ribben.emplace_back(a+"|"+c);
    }
    for (auto& p:delen) if (p.second.size()>1) {
        auto volg=[&](Id j) {
            auto& r=b.ribben[j];
            auto a=rand::monster(g.knopen[r.a]),c=rand::monster(g.knopen[r.b]);
            if (a>c) std::swap(a,c);
            return std::make_pair(a,c);
        };
        std::stable_sort(p.second.begin(),p.second.end(),[&](Id a,Id c){return volg(a)<volg(c);});
        Id k=0;
        for (Id j:p.second) namen.ribben[j]+="#"+std::to_string(++k);
    }
}
}

