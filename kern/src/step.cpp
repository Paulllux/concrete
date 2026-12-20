// STEP-uitvoer (AP214) van een B-rep, NURBS-schil of geveegde schil, met gedeelde ribben.
#include "naam.h"
#include "step.h"
#include "nurbs.h"
#include "veeglichaam.h"
#include "uitvoer9.h"
#include <map>
#include "kruis.h"
#include "draaiblok.h"
#include "overname.h"
#include "snijkaart.h"
#include <charconv>
#include <filesystem>
#include <fstream>
#include <limits>
#include <memory>
#include <numeric>
#include <unordered_map>
#include "wis.h"

namespace wkern {
namespace {
using V=std::array<double,3>;
using S=algebra::Soort;
using Tekst=std::string;
using Lijst=std::vector<Tekst>;
constexpr double pi=pi_d;
constexpr V X{1,0,0},Z{0,0,1};

[[noreturn]] void weiger(const Tekst& s) { throw NietOndersteund("STEP: "+s); }
V operator+(V a,const V& b) { for (int j=0;j<3;++j) a[j]+=b[j]; return a; }
V operator-(V a,const V& b) { for (int j=0;j<3;++j) a[j]-=b[j]; return a; }
V operator*(V a,double b) { for (double& x:a) x*=b; return a; }
double in(V a,V b) { return a[0]*b[0]+a[1]*b[1]+a[2]*b[2]; }
V kruis(V a,V b) { return {a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]}; }
double norm(V a) { return std::sqrt(in(a,a)); }
V een(V a) {
    double l=norm(a);
    if (!(l>0)) weiger("richting onbepaald");
    return a*(1/l);
}
V dwars(V z) { return een(kruis(z,std::abs(z[2])<0.7?Z:X)); }
V projectie(V a,V z) { return a-z*in(a,z); }
V getallen(Punt a) { return {double(a[0]),double(a[1]),double(a[2])}; }
V getallen(const algebra::Punt& p) {
    auto g=p.omsluit(80);
    return {g[0][0].waarde(),g[1][0].waarde(),g[2][0].waarde()};
}

struct Basis {
    V p{},x=X,y{0,1,0},z=Z;
    double schaal=1;
    V draai(V a) const { return x*a[0]+y*a[1]+z*a[2]; }
    V punt(V a) const { return p+draai(a)*schaal; }
};
Basis wereld(const vrij::Geometrie& g) {
    Basis a;
    a.schaal=1/(1000.*g.eenheid);
    if (g.draai) {
        auto m=vrij::beweging(*g.draai,g.eenheid,192);
        V* kolom[]={&a.x,&a.y,&a.z,&a.p};
        for (int i=0;i<12;++i) (*kolom[i%4])[i/4]=algebra::rond_af(m[i].laag,m[i].noemer);
        a.p=a.p*a.schaal;
    }
    if (g.plaats) {
        V v;
        for (int k=0;k<3;++k) v[k]=algebra::rond_af(g.plaats->oorsprong[k],g.plaats->noemer);
        a.p=a.punt(v);
    }
    return a;
}
Basis lokaal(const Basis& w,Punt o,Punt as,const Geheel& maat,const algebra::Breuk& extra) {
    auto z=een(getallen(as));
    V x=as[0] || as[1]?een(kruis(Z,z)):X;
    return {w.punt(getallen(o)+z*extra.waarde()),w.draai(x),w.draai(kruis(z,x)),w.draai(z),
            w.schaal/maat.benadering()};
}

struct Oppervlak {
    S soort;
    V p{},z=Z,x=X;
    double r=0,k=0; // tangens van de halve tophoek bij kegel, grote straal bij torus
    int zin=1;
    bool mantel() const { return soort==S::cilinder || soort==S::kegel; }
    V y() const { return kruis(z,x); }
    V midden(V q) const { return p+z*in(z,q-p); }
    V radiaal(V q) const { return projectie(q-p,z); }
    double fout(V q) const {
        double h=in(z,q-p);
        if (soort==S::vlak) return std::abs(h);
        if (soort==S::bol) return std::abs(norm(q-p)-r);
        double rho=norm(radiaal(q));
        if (soort==S::torus) return std::abs(wis::hypot(rho-k,h)-r);
        return std::abs(rho-(r+k*h))/wis::hypot(1.,k);
    }
};

// Bijna samenvallende of bijna rakende bollen en evenwijdige cilinders
// kunnen bij het inlezen een hele wand verliezen. Vergelijk de speling
// met de lineaire verwarringsgrens van de getoetste STEP-lezer (mm).
// Een exacte raking of twee stukken op dezelfde drager zijn toegestaan.
void toets_speling(const Oppervlak& a,const Oppervlak& b) {
    if (a.soort!=b.soort) return;
    double afstand;
    if (a.soort==S::bol) afstand=norm(b.p-a.p);
    else if (a.soort==S::cilinder && norm(kruis(a.z,b.z))<1e-14)
        afstand=norm(a.radiaal(b.p));
    else return;
    const double speling=std::min(std::abs(afstand-std::abs(a.r-b.r)),std::abs(afstand-(a.r+b.r)));
    const double afronding=8*std::numeric_limits<double>::epsilon()*
                           std::max({a.r,b.r,norm(a.p),norm(b.p)});
    if (speling>afronding && speling<=1e-7+afronding)
        weiger("afstand tussen ronde dragers binnen de leestolerantie");
}

// Breng eerst de oorspronkelijke knopen en dragers in één wereldkaart.
// De drie bepalende vlakken van een draaiblok gaan door Cramer met de
// uitgebreide precisie van de snijkaarten, ook bij bijna parallelle assen.
struct Model {
    const BRep& b;
    Basis w;
    std::vector<V> punten;
    std::vector<Oppervlak> vlakken;
    Id vlak(Id h) const { return b.lussen[b.halfribben[h].lus].vlak; }
    template<class F> void doorloop(Id l,F f) const {
        Id begin=b.lussen[l].begin,h=begin;
        do { f(h); h=b.halfribben[h].volgende; } while (h!=begin);
    }
    V eerste(const Vlak& v) const { return punten.at(b.halfribben[b.lussen[v.lussen.front()].begin].begin); }
    void blok(const vrij::Polytoop& poly) {
        namespace r=vrij::rand;
        std::vector<r::V> n;
        std::vector<r::S> d;
        for (const auto& op:poly.ops) {
            r::V p=r::vector(op.hoek),v{};
            std::array<r::V,3> as{r::as(0),r::as(1),r::as(2)};
            if (op.draai) {
                auto m=vrij::beweging(*op.draai,op.eenheid,192);
                for (int i=0;i<3;++i) {
                    for (int j=0;j<3;++j) as[i][j]=r::van(m[4*j+i]);
                    v[i]=r::van(m[4*i+3]);
                }
                p=v+as[0]*p[0]+as[1]*p[1]+as[2]*p[2];
            }
            for (int i=0;i<3;++i) for (int j:{0,1}) {
                n.push_back(as[i]);
                d.push_back(r::in(as[i],p)+r::getal(op.maten[i])*j);
            }
        }
        for (auto [i,j,k]:poly.knopen) {
            auto a=r::kruis(n[j],n[k]);
            auto q=(a*d[i]+r::kruis(n[k],n[i])*d[j]+r::kruis(n[i],n[j])*d[k])*(1/r::in(n[i],a));
            punten.push_back(w.punt(r::monster(q)));
        }
        for (const auto& v:b.vlakken) {
            auto z=een(r::monster(n.at(v.drager.definitie)));
            vlakken.push_back({S::vlak,eerste(v),z,dwars(z),0,0,v.zin});
        }
    }
    void snij(const vrij::Snijgrens& s) {
        auto& m=s.model;
        auto punt=[&](auto q){ return w.punt(vrij::rand::monster(m.oorsprong+q*m.schaal)); };
        for (const auto& q:s.knopen) punten.push_back(punt(q));
        for (const auto& v:b.vlakken) {
            const auto& d=m.d.at(v.drager.definitie);
            S soort=d.vorm==Vorm::box ? S::vlak : d.vorm==Vorm::cyl ? S::cilinder :
                    d.vorm==Vorm::kegel ? S::kegel : S::bol;
            Oppervlak a{soort,punt(d.p)};
            a.r=(d.r*m.schaal).h*w.schaal;
            if (soort!=S::bol) a.z=een(w.draai(vrij::rand::monster(d.w)));
            if (soort==S::kegel) {
                if (d.k.h<0) a.z=a.z*(-1);
                a.k=std::abs(d.k.h);
            }
            a.zin=v.zin;
            vlakken.push_back(a);
        }
    }
    void gewoon(const vrij::Geometrie& g) {
        auto begin=lokaal(w,g.oorsprong,g.as,g.maat,g.verschuiving);
        std::vector<Basis> kaarten{begin};
        for (auto& k:g.kaarten) kaarten.push_back(lokaal(w,k.oorsprong,k.as,k.maat,k.verschuiving));
        std::size_t j=0;
        for (Id i=0;i<g.knopen.size();++i) {
            while (j<g.kaarten.size() && g.kaarten[j].knoop<=i) ++j;
            punten.push_back(kaarten[j].punt(getallen(g.knopen[i])));
        }
        for (auto& v:b.vlakken) {
            Id i=v.drager.definitie;
            j=0;
            while (j<g.kaarten.size() && g.kaarten[j].drager<=i) ++j;
            auto& m=kaarten[j];
            auto& d=g.dragers.at(i);
            V q=getallen(d.p);
            auto it=g.kappen.find(i);
            if (it!=g.kappen.end() && d.soort!=S::vlak) {
                auto& k=it->second;
                if (k.centrum) q=q+getallen(*k.centrum);
                else q=q+een(getallen(k.as))*(double(k.hoogte)+k.extra.waarde())+
                         getallen(k.as)*k.asparameter.waarde();
            }
            Oppervlak a{d.soort,m.punt(q)};
            a.zin=v.zin;
            a.r=double(d.r)*m.schaal;
            a.z=d.soort==S::bol ? m.z:een(m.draai(getallen(d.as)));
            if (d.soort==S::vlak) {
                a.p=eerste(v);
                if (g.radialen.count(i)) a.z=een(kruis(m.z,m.draai(getallen(g.radialen.at(i)))));
            }
            if (d.soort==S::torus) a.k=double(d.R)*m.schaal;
            if (d.soort==S::kegel) {
                a.k=std::sqrt(d.tan2.waarde());
                double h=in(eerste(v)-a.p,a.z);
                if (h<0) a.z=a.z*(-1);
                a.r=std::abs(h)*a.k;
                a.p=a.p+a.z*std::abs(h);
            }
            vlakken.push_back(a);
        }
    }
    // toets_speling voor elk paar ronde dragers. Bij veel ronde dragers (een patroon van boringen) alleen
    // de paren die bijna raken kunnen: een bol telt met zijn middelpunt, een cilinder met het punt van zijn
    // as het dichtst bij de oorsprong. Een speling binnen de grens vraagt een afstand tot r_a + r_b plus de
    // grens; in een rooster met cellen van 2 r_max (ruim) liggen zulke paren in naburige cellen.
    void toets_spelingen() const {
        std::vector<Id> rond;
        for (Id i=0;i<vlakken.size();++i)
            if (vlakken[i].soort==S::bol || vlakken[i].soort==S::cilinder) rond.push_back(i);
        if (rond.size()<64) {
            for (Id i:rond) for (Id j=0;j<i;++j) toets_speling(vlakken[i],vlakken[j]);
            return;
        }
        std::vector<V> q(rond.size());
        double rmax=0,M=1;
        for (std::size_t t=0;t<rond.size();++t) {
            const auto& a=vlakken[rond[t]];
            q[t]=a.soort==S::bol?a.p:a.p-a.z*in(a.z,a.p);
            rmax=std::max(rmax,a.r);
            M=std::max({M,norm(a.p),a.r});
        }
        const double h=2*rmax+1e-6+1e-9*M;
        auto cel=[&](V x) {
            return std::array<std::int64_t,3>{std::int64_t(std::floor(x[0]/h)),std::int64_t(std::floor(x[1]/h)),
                                              std::int64_t(std::floor(x[2]/h))};
        };
        struct Sleutel {
            std::size_t operator()(const std::array<std::int64_t,3>& c) const {
                return std::size_t(c[0]*73856093)^std::size_t(c[1]*19349663)^std::size_t(c[2]*83492791);
            }
        };
        std::unordered_map<std::array<std::int64_t,3>,std::vector<Id>,Sleutel> rooster;
        for (std::size_t t=0;t<rond.size();++t) {
            const auto c=cel(q[t]);
            for (int dx=-1;dx<=1;++dx) for (int dy=-1;dy<=1;++dy) for (int dz=-1;dz<=1;++dz) {
                auto it=rooster.find({c[0]+dx,c[1]+dy,c[2]+dz});
                if (it!=rooster.end()) for (Id j:it->second) toets_speling(vlakken[rond[t]],vlakken[j]);
            }
            rooster[c].push_back(rond[t]);
        }
    }
    explicit Model(const BRep& grens):b(grens),w(wereld(*b.vrij)) {
        auto& g=*b.vrij;
        if (g.polytoop) blok(*g.polytoop);
        else if (g.snijgrens) snij(*g.snijgrens);
        else gewoon(g);
        toets_spelingen();
        for (Id i=0;i<vlakken.size();++i) {
            auto& a=vlakken[i];
            a.x=dwars(a.z);
            V som{};
            for (auto l:b.vlakken[i].lussen) doorloop(l,[&](Id h) {
                V q=punten.at(b.halfribben[h].begin);
                if (a.fout(q)>1e-10*std::max({1.,a.r,norm(q),norm(a.p)}))
                    weiger("knoop buiten drager");
                som=som+(q-a.p);
            });
            // Leg meridiaan en polen buiten kleine bol- en mantelstukken.
            if (a.soort==S::bol && norm(som)>a.r*.25) {
                a.x=een(som)*(-1);
                a.z=dwars(a.x);
            } else if (a.mantel() && norm(projectie(som,a.z))>a.r*.25)
                a.x=een(projectie(som,a.z))*(-1);
        }
    }
};

using Functie=std::function<V(double)>;
struct Boog {
    enum Type { lijn,cirkel,ellips,spline } type;
    V p{},n{},x{};
    double a=0,b=0;
    Functie punt;
    double begin=0,span=1;
};

// Leg de drie radicanden in Bernsteinvorm vast. Zo verdwijnt een
// nul aan een keerpunt exact, ook bij een zeer smalle snijstrook.
Functie strook(const vrij::Kruisboog& k,const Basis& w) {
    namespace r=vrij::rand;
    auto omsluit=[](const algebra::Reeel& x) { return r::van(algebra::inhoud::grenzen(x,156)); };
    auto R=omsluit(k.R.reeel()),rad=omsluit(k.r.reeel()),d=omsluit(k.d.reeel());
    auto l=omsluit(k.x0),h=omsluit(k.x1);
    auto eind=[&](r::S x) {
        r::S a=R*R-x*x,b=rad*rad-(x-d)*(x-d);
        auto zet=[](r::S y) { return y.teken()>0 ? y.h:0.; };
        return V{zet(a),zet(b),zet(a-b)};
    };
    auto vector=[](const auto& a) { return V{a[0].waarde(),a[1].waarde(),a[2].waarde()}; };
    V p=vector(k.p),u=vector(k.u),a=vector(k.a),b=vector(k.b),c=vector(k.h);
    auto links=eind(l),rechts=eind(h);
    double dx=(h-l).h;
    return [=](double t) {
        double extra=dx*dx*t*(1-t);
        V v=links*(1-t)+rechts*t+V{extra,extra,0};
        return w.punt(p+u*(l.h+t*dx)+a*std::sqrt(v[0])+b*std::sqrt(v[1])+c*std::sqrt(v[2]));
    };
}

// De langsas van de ellips is de projectie van de omwentelingsas
// op het snijvlak. Voltooi het kwadraat in die richting.
Boog snede(const Oppervlak& d,V q,V n) {
    double c=in(d.z,n),s=norm(kruis(d.z,n)),k=d.k;
    double det=c*c-(k*s)*(k*s);
    if (det<=0) weiger("geen elliptische doorsnede");
    double h=in(q-d.p,n)/c;
    double r=d.r+k*h;
    V p=d.p+d.z*h;
    if (s<1e-12) return {Boog::cirkel,p,n,{},r,r};
    auto x=een(kruis(n,kruis(d.z,n)));
    auto a=r*std::abs(c)/det;
    return {Boog::ellips,p+x*(r*k*s/det),n,x,a,a*std::sqrt(det)};
}

struct Geometrie:Model {
    using Model::Model;
    Functie boogfunctie(Id j) const {
        auto& g=*b.vrij;
        if (g.snijgrens) {
            auto& s=*g.snijgrens;
            auto& e=s.bogen.at(j);
            if (e.tak->kaart.lijn) return {};
            return [this,&e,&s](double t) {
                auto p=e.tak->punt(e.l.t+(e.h.t-e.l.t)*t,e.z);
                return w.punt(vrij::rand::monster(s.model.oorsprong+p*s.model.schaal));
            };
        }
        if (vrij::kruispunt(b,j,.5)) return [this,j](double t) {
            return w.punt(*vrij::kruispunt(b,j,t));
        };
        return {};
    }
    Boog rand(Id j) const {
        const auto& e=b.ribben[j];
        const V p=punten.at(e.a),q=punten.at(e.b);
        auto a=vlakken[vlak(e.heen)],d=vlakken[vlak(e.terug)];
        auto f=boogfunctie(j);
        if (b.vrij->snijgrens && !f) return {Boog::lijn};
        auto midden=f ? f(.5) : (p+q)*.5;
        auto bepaal=[&]() -> Boog {
            if (d.soort==S::vlak || a.soort==S::torus) std::swap(a,d);
            if (d.soort==S::torus) {
                // In de meridiaan ligt het middelpunt op de grote cirkel.
                // Op een raakcirkel met vlak of cilinder ligt het op de as.
                V c=d.midden(p);
                if (a.soort==S::vlak && std::abs(in(a.z,d.z))<1e-12)
                    return {Boog::cirkel,d.p+een(d.radiaal(p))*d.k,a.z,{},d.r,d.r};
                double r=norm(p-c);
                return {Boog::cirkel,c,d.z,{},r,r};
            }
            if (a.soort==S::vlak) {
                if (d.soort==S::vlak) return {Boog::lijn};
                if (d.soort==S::bol) {
                    V c=d.p+a.z*in(p-d.p,a.z);
                    double r=norm(p-c);
                    return {Boog::cirkel,c,a.z,{},r,r};
                }
                if (d.soort==S::kegel && d.fout((p+q)*.5)<norm(q-p)*1e-13)
                    return {Boog::lijn};
                if (std::abs(in(d.z,a.z))<=1e-13) {
                    if (d.soort==S::cilinder) return {Boog::lijn};
                    if (f) return {Boog::spline};
                }
                if (d.soort==S::kegel && std::abs(in(a.z,d.z))*wis::hypot(1.,d.k)<=d.k)
                    return {Boog::spline};
                return snede(d,p,a.z);
            }
            if (d.soort==S::bol) std::swap(a,d);
            if (a.soort==S::bol && d.soort==S::bol) {
                V n=d.p-a.p;
                if (norm(n)<1e-12*a.r) {
                    // Naden van boloctanten en stroken tussen breedtecirkels.
                    n=f?kruis(midden-p,q-p):kruis(p-a.p,q-a.p);
                    auto l=b.halfribben[e.heen].lus;
                    V derde{};
                    bool band=true;
                    doorloop(l,[&](Id h) {
                        auto t=b.halfribben[h].tegen;
                        if (b.vlakken[vlak(t)].drager.definitie!=b.vlakken[vlak(h)].drager.definitie)
                            band=false;
                        auto r=punten[b.halfribben[h].begin];
                        if (norm(kruis(q-p,r-p))>norm(derde)) derde=kruis(q-p,r-p);
                    });
                    if (!f && band && norm(derde)>0) n=derde;
                    if (!f) for (auto& wand:vlakken) if (wand.soort==S::cilinder) {
                        auto v=wand.radiaal(a.p);
                        if (norm(v)<1e-12*a.r) continue;
                        v=een(v);
                        if (std::abs(in(v,q-p))<a.r*1e-12 && std::abs(in(v,p-a.p))>a.r*1e-12) {
                            n=v;
                            break;
                        }
                    }
                }
                n=een(n);
                V c=a.p+n*in(n,p-a.p);
                double r=norm(p-c);
                return {Boog::cirkel,c,n,{},r,r};
            }
            if (a.soort==S::bol) {
                if (norm(d.radiaal(a.p))>1e-12*std::max(a.r,d.r) &&
                    (f || std::abs(in(q-p,d.z))>a.r*1e-12)) return {Boog::spline};
                V c=d.midden(p);
                double r=norm(p-c);
                return {Boog::cirkel,c,d.z,{},r,r};
            }
            V ex=kruis(a.z,d.z);
            if (norm(ex)<1e-13) {
                if (a.soort==S::cilinder && d.soort==S::cilinder &&
                    norm(a.radiaal(q)-a.radiaal(p))<1e-11*std::max(a.r,d.r)+1e-14*norm(p))
                    return {Boog::lijn};
                auto c=a.midden(p);
                double r=norm(p-c);
                return {Boog::cirkel,c,a.z,{},r,r};
            }
            if (a.soort==S::cilinder && d.soort==S::cilinder && a.r==d.r &&
                std::abs(in(een(ex),d.p-a.p))<1e-12*a.r) {
                // Bij gelijke cilinders door één punt liggen de twee
                // ellipsen op de beide bissectricevlakken.
                V n=een(d.z+a.z),m=een(d.z-a.z);
                auto fout=[&](V t) { return std::abs(in(t,q-p))+std::abs(in(t,midden-p)); };
                if (fout(m)<fout(n)) n=m;
                return snede(a,p,n);
            }
            return {Boog::spline};
        };
        Boog k=bepaal();
        if (k.type==Boog::spline) {
            if (auto t=vrij::kruisboog(b,j)) f=strook(*t,w);
            if (!f) f=cilinders(a,d,p,q);
            // De 3D-kromme en beide pcurves vragen grotendeels dezelfde
            // parameters op. Onthoud elke berekende waarde (zuivere functie).
            auto geheugen=std::make_shared<std::unordered_map<double,V>>();
            k.punt=[f,geheugen](double t) {
                auto it=geheugen->find(t);
                if (it!=geheugen->end()) return it->second;
                V v=f(t);
                geheugen->emplace(t,v);
                return v;
            };
            return k;
        }
        if (k.type==Boog::lijn) return k;
        if (!(k.a>0 && k.b>0)) weiger("nulstraal");
        if (k.type==Boog::cirkel) k.x=een(p-k.p);
        if (in(k.n,f?kruis(midden-p,q-p):kruis(p-k.p,q-k.p))<0) k.n=k.n*(-1);
        // De langsnaad van een afgerond profiel kan twee cirkelbogen
        // van meer dan 180° begrenzen. De andere hoogten op de mantel
        // bepalen dan welke boog langs het materiaal loopt.
        if (!f && a.soort==S::vlak && d.soort==S::cilinder && k.type==Boog::cirkel) {
            bool heen=vlakken[vlak(e.heen)].soort==S::cilinder;
            auto l=b.halfribben[heen?e.heen:e.terug].lus;
            double laag=0,hoog=0;
            int aantal=0;
            doorloop(l,[&](Id h) {
                ++aantal;
                double z=in(punten[b.halfribben[h].begin]-p,d.z);
                laag=std::min(laag,z);
                hoog=std::max(hoog,z);
            });
            if (aantal==4 && hoog-laag>1e-11*d.r && std::min(hoog,-laag)<1e-11*d.r)
                k.n=d.z*(d.zin*(heen?1:-1)*(hoog>-laag?1:-1));
        }
        V x=k.x*k.a,y=kruis(k.n,k.x)*k.b;
        auto hoek=[&](V v) { return wis::atan2(in(v-k.p,y)/(k.b*k.b),in(v-k.p,x)/(k.a*k.a)); };
        double begin=hoek(p),span=hoek(q)-begin;
        // Twee verschillende knopen die binnen de rekenonzekerheid samenvallen (een snijkaart splitst
        // een cirkel soms twee keer vlak na elkaar): een korte boog, geen volle cirkel. De richting
        // uit het midden is dan ruis; neem de korte weg.
        const bool kort=e.a!=e.b && norm(q-p)<1e-9*std::max(1.,k.a);
        if (kort && wis::sin(span)<0) {
            k.n=k.n*(-1);
            y=kruis(k.n,k.x)*k.b;
            begin=hoek(p); span=hoek(q)-begin;
        }
        if (span<=0) span+=2*pi;
        if (kort && span>pi) span=std::max(0.,span-2*pi);
        k.begin=begin<-1e-12 ? begin+2*pi : std::max(0.,begin);
        k.span=span;
        k.punt=[=,c=k.p](double u) { double t=begin+span*u; return c+x*wis::cos(t)+y*wis::sin(t); };
        return k;
    }
    // Monotone tak tussen twee driesneden. Gebruik de coördinaat op de
    // gemeenschappelijke loodlijn, zoals bij de dwarsstroken van kruis.
    static Functie cilinders(Oppervlak a,Oppervlak d,V p,V q) {
        if (a.soort!=S::cilinder || d.soort!=S::cilinder) weiger("onbekende snijtak");
        auto w=een(kruis(a.z,d.z)),u=kruis(a.z,w),v=kruis(d.z,w);
        double x0=in(p-a.p,w),x1=in(q-a.p,w),z0=in(p-d.p,w),z1=in(q-d.p,w);
        double s=in(p+q-a.p*2,u)>0?1.:-1.,t=in(p+q-d.p*2,v)>0?1.:-1.;
        return [=](double h) {
            auto snede=[=](double l,double r,double straal){
                double m=(1-h)*(straal-l)+h*(straal-r),n=(1-h)*(straal+l)+h*(straal+r);
                return std::sqrt(std::max(0.,m*n));
            };
            V y=a.p+w*((1-h)*x0+h*x1)+u*(s*snede(x0,x1,a.r));
            return y+a.z*((t*snede(z0,z1,d.r)-in(y-d.p,v))/in(a.z,v));
        };
    }
    // De algemene snijkaart bewaart alle lussen van dezelfde drager
    // en normaalzin samen. STEP verlangt één samenhangend vlak per
    // buitenlus. Gebruik een vlakke kaart zonder naad om eilanden en
    // hun gaten toe te wijzen. De STEP-ribben zelf blijven ongewijzigd.
    using Groep=std::vector<Id>;
    using Groepen=std::vector<Groep>;
    Groepen delen(Id i,const std::vector<Boog>& krommen) const {
        const auto& v=b.vlakken[i];
        const auto& lussen=v.lussen;
        if (!b.vrij->snijgrens || lussen.size()<2) return {lussen};
        const auto& a=vlakken[i];
        const auto& m=b.vrij->snijgrens->model;
        const auto& d=m.d[v.drager.definitie];
        V z=a.z;
        if (a.soort==S::bol) z=een(w.draai(vrij::rand::monster(d.pool)))*(-1);
        V x=dwars(z),y=kruis(z,x);
        auto projecteer=[&](V p) {
            V r=p-a.p;
            double u=in(x,r),t=in(y,r),h=in(z,r);
            if (a.soort==S::bol) {
                double f=h>0 ? 1/(a.r+h):(a.r-h)/(u*u+t*t);
                return V{u*f,t*f,0};
            }
            if (a.soort==S::cilinder) {
                double f=2-h/((d.h*m.schaal).h*w.schaal);
                return V{u*f,t*f,0};
            }
            return V{u,a.soort==S::kegel?-t:t,0};
        };
        std::vector<std::vector<V>> randen;
        std::vector<double> maat;
        Groepen uit;
        for (auto l:lussen) {
            auto& rand=randen.emplace_back();
            doorloop(l,[&](Id h) {
                auto& t=b.halfribben[h];
                auto& k=krommen.at(t.ribbe);
                rand.push_back(projecteer(punten[t.begin]));
                if (!k.punt) return;
                for (int j=1;j<24;++j) {
                    double u=double(j)/24;
                    rand.push_back(projecteer(k.punt(h==b.ribben[t.ribbe].heen?u:1-u)));
                }
            });
            double som=0;
            for (std::size_t j=2;j<rand.size();++j)
                som+=kruis(rand[j-1]-rand.front(),rand[j]-rand.front())[2];
            maat.push_back(som*a.zin);
            if (som*a.zin>0) uit.push_back({Id(maat.size()-1)});
        }
        if (uit.size()==1) return {lussen};
        if (uit.empty()) weiger("snijkaart zonder buitenlus");
        auto omvat=[&](Id k,V p) {
            auto& r=randen[k];
            bool binnen=false;
            auto vorig=r.back();
            for (auto q:r) {
                if ((vorig[1]>p[1])!=(q[1]>p[1]) &&
                    (kruis(q-vorig,p-vorig)[2]>0)==(q[1]>vorig[1])) binnen=!binnen;
                vorig=q;
            }
            return binnen;
        };
        for (Id j=0;j<maat.size();++j) if (maat[j]<0) {
            Groep* thuis=nullptr;
            // Een lus kan haar zuster in één knoop raken. Vergelijk
            // daarom ook de grootte en gebruik een binnenpunt van de
            // ribbe in plaats van de mogelijk gedeelde knoop.
            for (auto& g:uit) if (maat[g[0]]>-maat[j] && (!thuis || maat[g[0]]<maat[thuis->front()]) &&
                omvat(g[0],randen[j][randen[j].size()/3])) thuis=&g;
            if (!thuis) weiger("afzonderlijke binnenlus op snijkaart");
            thuis->push_back(j);
        }
        for (auto& g:uit) for (auto& j:g) j=lussen[j];
        return uit;
    }
};


// Interpolatie in de Chebyshev-Lobatto-punten. Pas de inverse van de
// Bernsteinmatrix toe op lokale afwijkingen van de koorde. De afstanden
// tot de einden blijven zo ook op grote wereldcoördinaten bruikbaar.
struct Benadering {
    static constexpr int graad=9;
    using Stuk=std::array<V,graad+1>;
    struct Matrix {
        double t[graad+1]{},m[graad+1][graad+1]{};
        Matrix() {
            double b[graad+1][graad+1]{};
            for (int i=0;i<=graad;++i) {
                t[i]=.5*(1-wis::cos(pi*i/graad));
                m[i][i]=1;
                b[i][0]=1;
                for (int j=1;j<=graad;++j) {
                    for (int k=j;k>0;--k) b[i][k]=(1-t[i])*b[i][k]+t[i]*b[i][k-1];
                    b[i][0]*=1-t[i];
                }
            }
            for (int i=0;i<=graad;++i) {
                auto stap=[&](int j,double a,double r) {
                    for (int k=0;k<=graad;++k) {
                        m[j][k]=m[j][k]*a-m[i][k]*r;
                        b[j][k]=b[j][k]*a-b[i][k]*r;
                    }
                };
                stap(i,1/b[i][i],0);
                for (int j=0;j<=graad;++j) if (j!=i) stap(j,1,b[j][i]);
            }
        }
    };
    static Stuk pas(const Stuk& p) {
        static const Matrix m;
        Stuk b=p;
        auto d=p.back()-p.front();
        for (int i=1;i<graad;++i) {
            V fout{};
            for (int j=1;j<graad;++j) fout=fout+(p[j]-p.front()-d*m.t[j])*m.m[i][j];
            b[i]=p.front()+(d*(double(i)/graad)+fout);
        }
        return b;
    }
    static V waarde(Stuk b,double t) {
        for (int i=graad;i>0;--i) for (int j=0;j<i;++j) b[j]=b[j]+(b[j+1]-b[j])*t;
        return b[0];
    }
    std::vector<V> polen;
    std::vector<double> knopen;
    void deel(const Functie& f,double l,double h,V p,V q,double tol,int diepte) {
        if (diepte>20 || polen.size()>8192) weiger("snijtak te steil voor B-spline");
        static const Matrix m;
        Stuk w;
        w.front()=p; w.back()=q;
        for (int i=1;i<graad;++i) w[i]=f(l+(h-l)*m.t[i]);
        auto b=pas(w);
        for (int i=0;i<2*graad;++i) {
            double t=(i+.5)/(2*graad);
            if (norm(f(l+(h-l)*t)-waarde(b,t))>tol) {
                double c=(l+h)*.5;
                V v=f(c);
                deel(f,l,c,p,v,tol,diepte+1);
                deel(f,c,h,v,q,tol,diepte+1);
                return;
            }
        }
        polen.insert(polen.end(),b.begin(),b.end()-1);
        knopen.push_back(l);
    }
    Benadering()=default;
    Benadering(const Functie& f,V p,V q,double tol) {
        deel(f,0,1,p,q,tol,0);
        polen.push_back(q);
        knopen.push_back(1);
    }
};

Tekst lijst(const Lijst& l) {
    Tekst r="(";
    for (auto& s:l) { if (r.size()>1) r+=','; r+=s; }
    return r+")";
}
Tekst getal(double x) {
    if (!std::isfinite(x)) weiger("niet-eindige waarde");
    if (x==0) return "0.";
    char b[48];
    auto resultaat=std::to_chars(b,b+sizeof b,x,std::chars_format::general);
    Tekst s(b,resultaat.ptr);
    auto e=s.find('e');
    if (e!=Tekst::npos) s[e]='E';
    if (s.find('.')==Tekst::npos) s.insert(e==Tekst::npos?s.size():e,".");
    return s;
}
Tekst ja(bool t) { return t?".T.":".F."; }

struct Bestand {
    Tekst data;
    Tekst vertegenwoordiging="ADVANCED_BREP_SHAPE_REPRESENTATION"; // open vlakken: oppervlaktemodel
    int nummer=0;
    std::unordered_map<Tekst,Tekst> gedeeld;
    Tekst zet(const Tekst& s) {
        Tekst id="#"+std::to_string(++nummer);
        data+=id+"="+s+";\n";
        return id;
    }
    Tekst deel(const Tekst& s) {
        auto [it,nieuw]=gedeeld.emplace(s,Tekst{});
        if (nieuw) it->second=zet(s);
        return it->second;
    }
    Tekst vector(const char* type,V p,int dimensie=3) {
        return deel(Tekst(type)+"('',("+getal(p[0])+","+getal(p[1])+(dimensie==3?","+getal(p[2]):"")+"))");
    }
    Tekst punt(V p) { return vector("CARTESIAN_POINT",p); }
    Tekst richting(V z) { return vector("DIRECTION",een(z)); }
    Tekst basis(V p,V z,V x) {
        return deel("AXIS2_PLACEMENT_3D('',"+punt(p)+","+richting(z)+","+richting(x)+")");
    }
    Tekst knoop(V p) { return zet("VERTEX_POINT('',"+punt(p)+")"); }
    Tekst drager(const Oppervlak& a) {
        auto as=basis(a.p,a.z,a.x);
        switch (a.soort) {
        case S::vlak: return zet("PLANE('',"+as+")");
        case S::cilinder: return zet("CYLINDRICAL_SURFACE('',"+as+","+getal(a.r)+")");
        case S::bol: return zet("SPHERICAL_SURFACE('',"+as+","+getal(a.r)+")");
        case S::kegel: return zet("CONICAL_SURFACE('',"+as+","+getal(a.r)+","+getal(wis::atan(a.k))+")");
        case S::torus: return zet("TOROIDAL_SURFACE('',"+as+","+getal(a.k)+","+getal(a.r)+")");
        }
        weiger("onbekende drager");
    }
    Tekst cirkel(V p,V n,V x,double r) {
        return zet("CIRCLE('',"+basis(p,n,x)+","+getal(r)+")");
    }
    Tekst spline(const Benadering& b,int dimensie) {
        Lijst p,k,m;
        for (auto v:b.polen) p.push_back(vector("CARTESIAN_POINT",v,dimensie));
        for (double t:b.knopen) {
            k.push_back(getal(t));
            m.push_back(std::to_string(b.graad+(t==b.knopen.front() || t==b.knopen.back())));
        }
        return zet("B_SPLINE_CURVE_WITH_KNOTS('',"+std::to_string(b.graad)+","+lijst(p)+
                   ",.UNSPECIFIED.,.F.,.F.,"+lijst(m)+","+lijst(k)+",.UNSPECIFIED.)");
    }
    Tekst kromme(const Boog& k,V p,V q) {
        switch (k.type) {
        case Boog::lijn: {
            auto v=zet("VECTOR('',"+richting(q-p)+",1.)");
            return zet("LINE('',"+punt(p)+","+v+")");
        }
        case Boog::cirkel: return cirkel(k.p,k.n,k.x,k.a);
        case Boog::ellips: return zet("ELLIPSE('',"+basis(k.p,k.n,k.x)+","+getal(k.a)+","+getal(k.b)+")");
        case Boog::spline: {
            double tol=std::max(2e-12*norm(p-q),2e-14*std::max(norm(p),norm(q)));
            // Kwadratisch naderen heft de wortel aan een keerpunt op.
            auto f=[&](double t){ return k.punt(t*t*(3-2*t)); };
            return spline(Benadering(f,p,q,tol),3);
        }
        }
        weiger("onbekende kromme");
    }
    Tekst ribbe(const Tekst& p,const Tekst& q,const Tekst& k) {
        return zet("EDGE_CURVE('',"+p+","+q+","+k+",.T.)");
    }
    // UV van dezelfde boog op elk van beide dragers. Houd de azimut
    // doorlopend ten opzichte van het binnenpunt, dus ook over de nulnaad.
    Tekst pcurve(const Boog& k,const Oppervlak& d,const Tekst& drager,V p,V q) {
        auto punt=[&](double t) {
            if (t==0 && k.type==Boog::spline) return p;
            if (t==1 && k.type==Boog::spline) return q;
            return k.punt(k.type==Boog::spline?t*t*(3-2*t):t);
        };
        auto hoek=[&](V r) { return wis::atan2(in(r,d.y()),in(r,d.x)); };
        double midden=hoek(punt(.5)-d.p);
        if (midden<0) midden+=2*pi;
        auto uv=[&](double t) {
            auto v=punt(t)-d.p;
            double u=midden+std::remainder(hoek(v)-midden,2*pi);
            double h=in(v,d.z);
            double z=d.soort==S::bol?wis::atan2(h,norm(projectie(v,d.z))):h/d.r;
            return V{u,z,0};
        };
        double tol=std::max(5e-13,1e-14*norm(d.p)/d.r);
        auto pas=Benadering(uv,uv(0),uv(1),tol);
        if (d.soort!=S::bol) for (auto& v:pas.polen) v[1]*=d.r;
        for (auto& t:pas.knopen) t=k.begin+t*k.span;
        auto kaart=deel("(GEOMETRIC_REPRESENTATION_CONTEXT(2) PARAMETRIC_REPRESENTATION_CONTEXT() "
                        "REPRESENTATION_CONTEXT('','2D'))");
        auto def=zet("DEFINITIONAL_REPRESENTATION('',("+spline(pas,2)+"),"+kaart+")");
        return zet("PCURVE('',"+drager+","+def+")");
    }
    Tekst gericht(const Tekst& e,bool heen) { return zet("ORIENTED_EDGE('',*,*,"+e+","+ja(heen)+")"); }
    Tekst lus(const Lijst& rij,bool buiten) {
        return zet(Tekst(buiten?"FACE_OUTER_BOUND":"FACE_BOUND")+"('',"+zet("EDGE_LOOP('',"+lijst(rij)+")")+",.T.)");
    }
    Tekst volledig(const Oppervlak& a) {
        if (a.soort==S::bol) {
            auto p=knoop(a.p-a.z*a.r),q=knoop(a.p+a.z*a.r);
            auto e=ribbe(p,q,cirkel(a.p,a.y()*(-1),a.x,a.r));
            return lus({gericht(e,true),gericht(e,false)},true);
        }
        if (a.soort==S::torus) {
            auto v=knoop(a.p+a.x*(a.r+a.k));
            auto u=ribbe(v,v,cirkel(a.p,a.z,a.x,a.k+a.r));
            auto t=ribbe(v,v,cirkel(a.p+a.x*a.k,a.y()*(-1),a.x,a.r));
            Lijst l={gericht(u,true),gericht(t,a.zin>0),gericht(u,false),gericht(t,a.zin<0)};
            return lus(l,true);
        }
        weiger("open vlak zonder lussen");
    }

    // Rationaal Béziervlak in homogene vorm. De eerste parameter
    // volgt de eerste ribbe van de buitenlus.
    template<std::size_t N,std::size_t M>
    Tekst bezier(const V (&p)[N][M],const double (&w)[N][M]){
        Lijst punten,gewichten;
        for(std::size_t i=0;i<N;++i){
            Lijst rij,maten;
            for(std::size_t j=0;j<M;++j){
                if(!(w[i][j]>0)) weiger("niet-positief Béziergewicht");
                rij.push_back(punt(p[i][j]*(1/w[i][j])));
                maten.push_back(getal(w[i][j]));
            }
            punten.push_back(lijst(rij));
            gewichten.push_back(lijst(maten));
        }
        auto u=std::to_string(N),v=std::to_string(M);
        return zet("(BOUNDED_SURFACE() B_SPLINE_SURFACE("+std::to_string(N-1)+","+std::to_string(M-1)+
            ","+lijst(punten)+",.UNSPECIFIED.,.F.,.F.,.F.) B_SPLINE_SURFACE_WITH_KNOTS(("+
            u+","+u+"),("+v+","+v+"),(0.,1.),(0.,1.),.UNSPECIFIED.) GEOMETRIC_REPRESENTATION_ITEM() "
            "RATIONAL_B_SPLINE_SURFACE("+lijst(gewichten)+") REPRESENTATION_ITEM('') SURFACE())");
    }

    // Taylor tot graad 12 per 22,5 graden, daarna vermenigvuldiging
    // met de lineaire straal. De rest in de eenheidsrichting is per
    // component ten hoogste (pi/8)^13/13! vóór coëfficiëntafronding.
    static constexpr int graad=13;
    std::array<V,graad+1> spiraal(V a,V b,V c){
        V u=projectie(a-c,Z),v=projectie(b-c,Z);
        double h=wis::atan2(kruis(u,v)[2],in(u,v));
        V x=een(u),y=kruis(Z,x);
        std::array<V,graad+1> macht{},resultaat{};
        macht[0]=c+Z*(a[2]-c[2]);
        macht[1]=Z*(b[2]-a[2]);
        double f=1;
        for(int i=0;i<graad;++i){
            auto t=(i%2?y:x)*(i%4<2?f:-f);
            macht[i]=macht[i]+t*norm(u);
            macht[i+1]=macht[i+1]+t*(norm(v)-norm(u));
            f*=h/(i+1);
        }
        for(int j=0;j<=graad;++j){
            double factor=1;
            for(int i=0;i<=j;++i){
                resultaat[j]=resultaat[j]+macht[i]*factor;
                if(i<j) factor*=(j-i)/double(graad-i);
            }
        }
        resultaat.front()=a;
        resultaat.back()=b;
        return resultaat;
    }
    Tekst halve_band(const bew::Stuk& s){
        auto v=[](const bew::P& p)->V{return {ben(p[0]),ben(p[1]),ben(p[2])};};
        auto& l=s.lussen.front();
        auto a=spiraal(v(l[0].p),v(l[1].p),v(s.c));
        auto b=spiraal(v(l[3].p),v(l[2].p),v(s.c));
        if(s.type=="schroefvlak"){
            V p[graad+1][2];
            double w[graad+1][2];
            for(int i=0;i<=graad;++i){
                p[i][0]=a[i]; p[i][1]=b[i];
                w[i][0]=w[i][1]=1;
            }
            return bezier(p,w);
        }
        V p[graad+1][3];
        double w[graad+1][3];
        for(int i=0;i<=graad;++i){
            w[i][0]=w[i][2]=1; w[i][1]=std::sqrt(.5);
            p[i][0]=a[i]; p[i][2]=b[i];
            p[i][1]=V{a[i][0],a[i][1],b[i][2]}*w[i][1];
        }
        return bezier(p,w);
    }

    Tekst verloop(const bew::Stuk& s){
        auto& l=s.lussen.front();
        auto v=[](const bew::P& p)->V{return {ben(p[0]),ben(p[1]),ben(p[2])};};
        if(s.type=="bilineair"){
            V p[2][2]={{v(l[0].p),v(l[3].p)},{v(l[1].p),v(l[2].p)}};
            double w[2][2]={{1,1},{1,1}};
            return bezier(p,w);
        }
        // Een cirkelboog in homogene Bernsteinvorm. Beide bogen
        // hebben dezelfde openingshoek en dus dezelfde gewichten.
        V p[3][2]{};
        double w[3][2]{};
        for(int i:{0,1}){
            w[0][i]=w[2][i]=1;
            if(i && l.size()==3){
                p[0][1]=p[2][1]=v(l[2].p);
                w[1][1]=w[1][0];
                p[1][1]=p[0][1]*w[1][1];
            } else {
                V c=v(l[2*i].c);
                V a=p[0][i]=v(l[i?3:0].p),b=p[2][i]=v(l[i?2:1].p);
                V u=(a-c)+(b-c);
                double h=w[1][i]=norm(u)/ (2*norm(a-c));
                p[1][i]=c*h+u*(.5/h);
            }
        }
        return bezier(p,w);
    }

    Tekst rol(const bew::Vlak9& f){
        auto& s=*f.stuk;
        auto& l=s.lussen.front();
        auto v=[](const bew::P& p)->V{return {ben(p[0]),ben(p[1]),ben(p[2])};};
        V a=v(l[3].c),b=v(l[1].c);
        V e[3]={a,a+b-f.c,b};
        V u=een(v(l[0].p)-a),t=een(v(l[1].p)-b);
        V rad[3]={u,u+t,t};
        double h[3]={1.,std::sqrt(.5),1.},d=ben(s.s);
        // Langs de kwartellips zijn centrum E en radiale richting U
        // rationaal met gemeenschappelijke noemer H. Voor de normale
        // boog U -> n kiezen we gewichten 1+U.n, 1+U.n en 2. Het
        // homogene middelste punt heeft dan als straalvector d(U+n).
        // Vermenigvuldig de twee kwadratische Bernsteinvormen met H².
        double w[5][3]{},bin[5]={1,4,6,4,1};
        V p[5][3]{};
        for(int i=0;i<3;++i) for(int j=0;j<3;++j){
            int k=i+j;
            double m=h[i]*h[j]/bin[k]*(i==1?2:1)*(j==1?2:1);
            double q=1+in(rad[i],f.n);
            w[k][0]+=m*q; w[k][1]+=m*q; w[k][2]+=2*m;
            p[k][0]=p[k][0]+(e[j]+rad[j]*d)*(m*q);
            p[k][1]=p[k][1]+(e[j]*q+(rad[j]+f.n)*d)*m;
            p[k][2]=p[k][2]+(e[j]+f.n*d)*(2*m);
        }
        return bezier(p,w);
    }

    // Interpoleer langs de baan op Chebyshevpunten. Dwars op de
    // baan is de rolboog rationaal kwadratisch. Ook het gewicht
    // van het middelste controlepunt hangt van de baanparameter af.
    Tekst rolrand(const bew::Stuk& s){
        auto& l=s.lussen.front();
        static const Benadering::Matrix matrix;
        Benadering::Stuk a,b,m,g;
        for(int i=0;i<10;++i){
            auto t=matrix.t[i];
            a[i]=l[0].baan(t);
            b[i]=l[2].baan(1-t);
            auto c=s.middelpunten(t),v=(a[i]-c)+(b[i]-c);
            double w=norm(v)/(2*ben(s.r));
            g[i]={w,0,0};
            m[i]=c*w+v*(.5/w);
        }
        auto x=Benadering::pas(a),y=Benadering::pas(b),z=Benadering::pas(m),h=Benadering::pas(g);
        V p[10][3]; double w[10][3];
        for(int i=0;i<10;++i){
            p[i][0]=x[i]; p[i][1]=z[i]; p[i][2]=y[i];
            w[i][0]=w[i][2]=1; w[i][1]=h[i][0];
        }
        // Tussentoets op de drie homogene controlepunten per boog: binnen 1e-9 mm en binnen 1e-8 van de rolstraal (een
        // dunne buis meet anders relatief fout: inhoud en oppervlakte hangen van r af).
        const double grens=std::min(1e-9,1e-8*ben(s.r));
        for(int i=0;i<20;++i){
            double t=(i+.5)/20;
            V begin=l[0].baan(t),eind=l[2].baan(1-t),c=s.middelpunten(t);
            V v=(begin-c)+(eind-c);
            double k=norm(v)/(2*ben(s.r));
            const double fout=std::max({norm(Benadering::waarde(x,t)-begin),norm(Benadering::waarde(y,t)-eind),
                norm(Benadering::waarde(z,t)*(1/Benadering::waarde(h,t)[0])-(c+v*(.5/(k*k))))});
            if(fout>1e-9) weiger("rolbaan te steil voor B-spline");
            if(fout>grens) weiger("rolbaan: B-spline niet binnen 1e-8 van de rolstraal (te dunne buis voor deze benadering)");
        }
        return bezier(p,w);
    }

    static V xyz(vrij11::P p) { return {p.x,p.y,p.z}; }
    struct Knopen {
        Lijst waarden,multipliciteit;
        explicit Knopen(const vrij11::Rij& rij) {
            for (std::size_t i=0,j;i<rij.size();i=j) {
                for (j=i+1;j<rij.size() && rij[j]==rij[i];++j) {}
                waarden.push_back(getal(rij[i]));
                multipliciteit.push_back(std::to_string(j-i));
            }
        }
    };
    Tekst kromme(const nurbs::Kromme& k) {
        if (k.g==1 && k.p.size()==2)
            return kromme(Boog{Boog::lijn},xyz(k.p[0]),xyz(k.p[1]));
        Lijst polen,w;
        for (auto p:k.p) polen.push_back(punt(xyz(p)));
        for (auto x:k.w) w.push_back(getal(x));
        Knopen t(k.k);
        auto basisdeel=std::to_string(k.g)+","+lijst(polen)+",.UNSPECIFIED.,"+
                       ja(norm(xyz(k.p.front())-xyz(k.p.back()))<1e-10)+",.F.";
        auto eind=lijst(t.multipliciteit)+","+lijst(t.waarden)+",.UNSPECIFIED.)";
        if (std::all_of(k.w.begin(),k.w.end(),[](double x){return x==1;}))
            return zet("B_SPLINE_CURVE_WITH_KNOTS('',"+basisdeel+","+eind);
        return zet("(BOUNDED_CURVE() B_SPLINE_CURVE("+basisdeel+") B_SPLINE_CURVE_WITH_KNOTS("+
                   eind+" CURVE() GEOMETRIC_REPRESENTATION_ITEM() RATIONAL_B_SPLINE_CURVE("+
                   lijst(w)+") REPRESENTATION_ITEM(''))");
    }
    Tekst oppervlak(const vrij11::Lap& l) {
        Lijst polen,w;
        bool rationaal=false,u_dicht=true,v_dicht=true;
        for (std::size_t i=0;i<l.p.size();++i) {
            Lijst rij,gew;
            for (std::size_t j=0;j<l.p[i].size();++j) {
                rij.push_back(punt(xyz(l.p[i][j])));
                gew.push_back(getal(l.w[i][j]));
                rationaal|=l.w[i][j]!=1;
                if (!i && norm(xyz(l.p[i][j])-xyz(l.p.back()[j]))>1e-10) u_dicht=false;
                if (!j && norm(xyz(l.p[i][j])-xyz(l.p[i].back()))>1e-10) v_dicht=false;
            }
            polen.push_back(lijst(rij));
            w.push_back(lijst(gew));
        }
        Knopen u(l.ku),v(l.kv);
        auto basisdeel=std::to_string(l.gu)+","+std::to_string(l.gv)+","+lijst(polen)+
                       ",.UNSPECIFIED.,"+ja(u_dicht)+","+ja(v_dicht)+",.F.";
        auto eind=lijst(u.multipliciteit)+","+lijst(v.multipliciteit)+","+
                  lijst(u.waarden)+","+lijst(v.waarden)+",.UNSPECIFIED.)";
        if (!rationaal) return zet("B_SPLINE_SURFACE_WITH_KNOTS('',"+basisdeel+","+eind);
        return zet("(BOUNDED_SURFACE() B_SPLINE_SURFACE("+basisdeel+") B_SPLINE_SURFACE_WITH_KNOTS("+
                   eind+" GEOMETRIC_REPRESENTATION_ITEM() RATIONAL_B_SPLINE_SURFACE("+
                   lijst(w)+") REPRESENTATION_ITEM('') SURFACE())");
    }
    // De vlakken van een gerichte schil (ook een open vlakkenlichaam), met hun ribben en punten.
    Lijst vlakken_van(const nurbs::Lichaam& g) {
        Lijst punten,ribben,vlakken;
        for (auto p:g.punten) punten.push_back(knoop(xyz(p)));
        for (auto& e:g.ribben)
            ribben.push_back(ribbe(punten[e.a],punten[e.b],kromme(e.kromme)));
        for (auto& v:g.velden) {
            Lijst lussen;
            for (auto& l:v.lussen) {
                Lijst r;
                for (int id:l) r.push_back(gericht(ribben[std::abs(id)-1],id>0));
                lussen.push_back(lus(r,lussen.empty()));
            }
            Tekst d;
            bool zelfde=v.lap.gu || !v.om;
            if (v.analytisch) {
                const auto& a=*v.analytisch;
                const S s[]={S::vlak,S::cilinder,S::kegel,S::bol,S::torus};
                Oppervlak o{s[a.soort],xyz(a.o),xyz(a.z),xyz(a.x),a.r};
                o.k=a.k;
                d=drager(o);
                zelfde=a.zin;
            } else if (v.lap.gu && v.om) {
                // Keer de u-as mee om. De buitenlus loopt dan altijd
                // positief in de parameterkaart van de spline.
                auto l=v.lap;
                std::reverse(l.p.begin(),l.p.end());
                std::reverse(l.w.begin(),l.w.end());
                std::reverse(l.ku.begin(),l.ku.end());
                for (auto& t:l.ku) t=1-t;
                d=oppervlak(l);
            } else if (v.lap.gu) d=oppervlak(v.lap);
            else d=drager({v.straal?S::cilinder:S::vlak,xyz(v.c),xyz(v.n),dwars(xyz(v.n)),v.straal});
            vlakken.push_back(zet("ADVANCED_FACE('',"+lijst(lussen)+","+d+","+ja(zelfde)+")"));
        }
        return vlakken;
    }
    // Een open vlakkenlichaam: één open schil in een oppervlaktemodel.
    struct OpenSchil { const nurbs::Lichaam& g; };
    Lijst vorm(const OpenSchil& o) {
        vertegenwoordiging="MANIFOLD_SURFACE_SHAPE_REPRESENTATION";
        auto schil=zet("OPEN_SHELL('',"+lijst(vlakken_van(o.g))+")");
        return {zet("SHELL_BASED_SURFACE_MODEL('',("+schil+"))")};
    }
    Lijst vorm(const nurbs::Lichaam& g) {
        g.toets();
        Lijst vlakken=vlakken_van(g);
        auto schil=[&](std::size_t i,std::size_t j) {
            return zet("CLOSED_SHELL('',"+lijst(Lijst(vlakken.begin()+i,vlakken.begin()+j))+")");
        };
        if (g.delen && g.holten.empty()) {
            // Elk samenhangend deel (via gedeelde ribben) een eigen lichaam.
            std::vector<std::size_t> groep(g.velden.size()),eerste(g.ribben.size(),g.velden.size());
            for (std::size_t j=0;j<groep.size();++j) groep[j]=j;
            auto vind=[&](std::size_t i) { while (groep[i]!=i) i=groep[i]; return i; };
            for (std::size_t j=0;j<g.velden.size();++j) for (auto& l:g.velden[j].lussen) for (int id:l) {
                auto& e=eerste[std::size_t(std::abs(id)-1)];
                if (e==g.velden.size()) e=j; else groep[vind(j)]=vind(e);
            }
            Lijst uit;
            std::vector<char> gedaan(g.velden.size(),0);
            for (std::size_t j=0;j<g.velden.size();++j) {
                if (gedaan[vind(j)]) continue;
                gedaan[vind(j)]=1;
                Lijst deel;
                for (std::size_t i=j;i<g.velden.size();++i) if (vind(i)==vind(j)) deel.push_back(vlakken[i]);
                uit.push_back(zet("MANIFOLD_SOLID_BREP('',"+zet("CLOSED_SHELL('',"+lijst(deel)+")")+")"));
            }
            return uit;
        }
        if (g.holten.empty()) return {zet("MANIFOLD_SOLID_BREP('',"+schil(0,vlakken.size())+")")};
        Lijst holten;
        for (std::size_t i=0;i<g.holten.size();++i) {
            auto h=schil(g.holten[i],i+1<g.holten.size()?g.holten[i+1]:vlakken.size());
            holten.push_back(zet("ORIENTED_CLOSED_SHELL('',*,"+h+",.T.)"));
        }
        return {zet("BREP_WITH_VOIDS('',"+schil(0,g.holten.front())+","+lijst(holten)+")")};
    }
#include "veegstep.inc"

    Lijst vorm(const bew::Huid& g) {
        Lijst knopen,ribben,lichamen,holten;
        std::map<int,Lijst> delen;
        for(auto& p:g.punten) knopen.push_back(knoop(p));
        for(auto& e:g.randen){
            V p=g.punten[e.a],q=g.punten[e.b];
            if(e.baan){
                auto k=spline(Benadering(e.baan,p,q,1e-10),3);
                ribben.push_back(ribbe(knopen[e.a],knopen[e.b],k));
                continue;
            }
            if(e.soort=="spiraal"){
                Lijst polen;
                for(auto x:spiraal(p,q,e.c)) polen.push_back(punt(x));
                auto k=zet("B_SPLINE_CURVE_WITH_KNOTS('',13,"+lijst(polen)+
                    ",.UNSPECIFIED.,.F.,.F.,(14,14),(0.,1.),.UNSPECIFIED.)");
                ribben.push_back(ribbe(knopen[e.a],knopen[e.b],k));
                continue;
            }
            Boog b{Boog::lijn};
            if(!e.soort.empty()){
                V u=p-e.c,v=q-e.c;
                b.p=e.c; b.n=een(kruis(u,v));
                b.type=e.soort=="ellips"?Boog::ellips:Boog::cirkel;
                if(b.type==Boog::ellips && norm(u)<norm(v)) std::swap(u,v);
                b.x=een(u); b.a=norm(u); b.b=norm(v);
                if(e.soort=="verstek"){
                    b.type=Boog::ellips;
                    if(u[2]!=0) std::swap(u,v);
                    b.x=een(u); b.a=norm(u); b.b=b.a/std::sqrt(2.);
                }
            }
            ribben.push_back(ribbe(knopen[e.a],knopen[e.b],kromme(b,p,q)));
        }
        for(auto& f:g.vlakken){
            auto& s=*f.stuk;
            Lijst lussen;
            for(auto& l:f.lussen){
                Lijst rij;
                for(auto k:l) rij.push_back(gericht(ribben[std::abs(k)-1],k>0));
                lussen.push_back(lus(rij,lussen.empty()));
            }
            Oppervlak a{S::vlak,f.c,f.n};
            a.r=ben(s.r);
            if(s.type=="sphere"){
                a.soort=S::bol;
                // Houd beide parametrische polen buiten het bolstuk.
                V midden{};
                for(auto& r:s.lussen.front()){
                    V p{ben(r.p[0]),ben(r.p[1]),ben(r.p[2])};
                    midden=midden+(p-a.p);
                }
                a.z=dwars(een(midden));
            }
            if(s.type=="cylinder" || s.type=="dakcilinder") a.soort=S::cilinder;
            if(s.type=="dakbol") a.soort=S::bol;
            if(s.type=="cone"){a.soort=S::kegel; a.k=wis::tan(ben(s.s));}
            if(s.type=="torus"){a.soort=S::torus; a.k=a.r; a.r=ben(s.s);}
            a.x=dwars(a.z);
            if(s.type=="dakbol" || s.type=="dakcilinder") a.x=Z*(-1);
            auto vlak=s.type=="rol"?rol(f):
                s.type=="rolrand"?rolrand(s):
                s.type=="spiraal" || s.type=="schroefvlak"?halve_band(s):
                s.type=="bilineair" || s.type=="verloop"?verloop(s):drager(a);
            delen[s.deel].push_back(zet("ADVANCED_FACE('',"+lijst(lussen)+","+vlak+","+ja(f.positief)+")"));
        }
        for(auto& [deel,vlakken]:delen){
            auto schil=zet("CLOSED_SHELL('',"+lijst(vlakken)+")");
            if(deel<0) holten.push_back(zet("ORIENTED_CLOSED_SHELL('',*,"+schil+",.T.)"));
            else if(!deel && !holten.empty()) lichamen.push_back(zet("BREP_WITH_VOIDS('',"+schil+","+lijst(holten)+")"));
            else lichamen.push_back(zet("MANIFOLD_SOLID_BREP('',"+schil+")"));
        }
        return lichamen;
    }

    Lijst vorm(Geometrie g) {
        const auto& b=g.b;
        Lijst dragers,knopen,ribben,vlakken;
        std::vector<Boog> krommen;
        // Als twee opeenvolgende knopen in de decimale uitvoer op
        // afrondingsafstand liggen, laat de nulribbe aan beide kanten
        // vervallen. Een lus mag daarbij niet geheel verdwijnen.
        std::vector<Id> ids(g.punten.size());
        std::iota(ids.begin(),ids.end(),0);
        auto id=[&](Id i) { while (ids[i]!=i) i=ids[i]; return i; };
        for (Id j=0;j<b.ribben.size();++j) {
            auto& e=b.ribben[j];
            V p=g.punten[e.a],q=g.punten[e.b];
            double marge=1e-14*std::max(norm(p),norm(q));
            if (e.a!=e.b && norm(p-q)<=marge) {
                auto f=g.boogfunctie(j);
                if (f && norm(f(.5)-p)<=marge) ids[id(e.b)]=id(e.a);
            }
            if (id(e.a)==id(e.b) && e.a!=e.b) krommen.push_back({Boog::lijn});
            else krommen.push_back(g.rand(j));
        }
        for (Id i=0;i<g.vlakken.size();++i) {
            auto& d=g.vlakken[i];
            // De materiaalzin op een dwarsstrook is aan beide kappen
            // gelijk. In STEP hoort de normaal bij de gerichte lus. Het
            // teken volgt uit de koorden plus de segmenten van de kegelsneden.
            if (d.soort==S::vlak && !b.vrij->snijgrens) {
                double teken=0;
                for (auto l:b.vlakken[i].lussen) g.doorloop(l,[&](Id h) {
                    auto& t=b.halfribben[h];
                    V p=g.punten[t.begin]-d.p,q=g.punten[b.halfribben[t.tegen].begin]-d.p;
                    teken+=in(kruis(p,q),d.z);
                    auto& k=krommen.at(t.ribbe);
                    if (k.type==Boog::cirkel || k.type==Boog::ellips) {
                        auto zin=h==b.ribben[t.ribbe].heen?1:-1;
                        teken+=zin*in(k.n,d.z)*k.a*k.b*(k.span-wis::sin(k.span));
                    }
                });
                if (!teken) weiger("oriëntatie van vlakke lus onbepaald");
                d.zin=teken>0?1:-1;
            }
            if (d.soort!=S::bol) continue;
            V n{},x{};
            bool parallel=true;
            for (auto l:b.vlakken[i].lussen) g.doorloop(l,[&](Id h) {
                auto& k=krommen.at(b.halfribben[h].ribbe);
                if (k.type!=Boog::cirkel) parallel=false;
                else if (n==V{}) { n=k.n; x=k.x; }
                else if (norm(kruis(n,k.n))>1e-10) parallel=false;
            });
            if (parallel && n!=V{}) { d.z=n; d.x=x; }
            if (!parallel) {
                std::vector<V> rand;
                bool pool=false;
                for (auto l:b.vlakken[i].lussen) g.doorloop(l,[&](Id h) {
                    auto& k=krommen.at(b.halfribben[h].ribbe);
                    if (!k.punt) return;
                    if (k.type==Boog::cirkel) for (int zin:{1,-1}) {
                        auto q=d.p+d.z*(d.r*zin)-k.p;
                        double t=wis::atan2(in(q,kruis(k.n,k.x)),in(q,k.x));
                        if (t<-1e-12) t+=2*pi;
                        if (std::abs(in(q,k.n))<d.r*1e-8 && t<=k.span+1e-12) pool=true;
                    }
                    rand.push_back(een(g.punten[b.halfribben[h].begin]-d.p));
                    for (int j=1;j<12;++j) rand.push_back(een(k.punt(double(j)/12)-d.p));
                });
                auto afstand=[&](V z) {
                    double m=1;
                    for (auto& v:rand) m=std::min(m,norm(kruis(v,z)));
                    return m;
                };
                double m=afstand(d.z);
                if (pool || m<.01) for (int j=0;j<20;++j) {
                    double h=(j+.5)/20,s=std::sqrt(1-h*h),t=j*pi*(3-std::sqrt(5.));
                    V z{s*wis::cos(t),s*wis::sin(t),h};
                    if (afstand(z)>m) {
                        d.z=z;
                        d.x=dwars(z);
                        m=afstand(z);
                    }
                }
            }
        }
        for (auto& a:g.vlakken) dragers.push_back(drager(a));
        knopen.resize(g.punten.size());
        for (Id j=0;j<knopen.size();++j) if (ids[j]==j) knopen[j]=knoop(g.punten[j]);
        for (Id j=0;j<b.ribben.size();++j) {
            auto& e=b.ribben[j];
            auto& k=krommen[j];
            if (id(e.a)==id(e.b) && e.a!=e.b) { ribben.emplace_back(); continue; }
            V p=g.punten[e.a],q=g.punten[e.b];
            auto c=kromme(k,p,q);
            Lijst pc;
            if (k.type!=Boog::lijn) for (Id i:{g.vlak(e.heen),g.vlak(e.terug)}) {
                auto& d=g.vlakken[i];
                if (!d.mantel() && d.soort!=S::bol) continue;
                if (k.type==Boog::cirkel && norm(kruis(d.z,k.n))<1e-10) continue;
                pc.push_back(pcurve(k,d,dragers[i],p,q));
            }
            if (!pc.empty()) c=zet("SURFACE_CURVE('',"+c+","+lijst(pc)+",.CURVE_3D.)");
            ribben.push_back(ribbe(knopen[id(e.a)],knopen[id(e.b)],c));
        }
        std::vector<Id> eigenaar(b.lussen.size(),geen);
        std::vector<bool> holte;
        for (Id i=0;i<b.vlakken.size();++i) {
            auto& a=g.vlakken[i];
            for (auto& deel:g.delen(i,krommen)) {
                Lijst lussen;
                if (deel.empty()) lussen.push_back(volledig(a));
                for (auto l:deel) {
                    eigenaar[l]=Id(vlakken.size());
                    Lijst rij;
                    g.doorloop(l,[&](Id h) {
                        auto j=b.halfribben[h].ribbe;
                        if (ribben.at(j).empty()) return;
                        rij.push_back(gericht(ribben.at(j),h==b.ribben[j].heen));
                    });
                    if (rij.empty()) weiger("lus valt weg bij afronding");
                    lussen.push_back(lus(rij,deel.size()==1));
                }
                vlakken.push_back(zet("ADVANCED_FACE('',"+lijst(lussen)+","+dragers[i]+","+ja(a.zin>0)+")"));
                holte.push_back(b.schillen[b.vlakken[i].schil].holte || (deel.empty() && a.zin<0));
            }
        }
        // Na het scheiden van eilanden kan ook de schil uiteenvallen.
        std::vector<Id> groep(vlakken.size());
        std::iota(groep.begin(),groep.end(),0);
        auto vind=[&](Id i) { while (groep[i]!=i) i=groep[i]; return i; };
        for (auto& e:b.ribben) {
            auto k=[&](Id h) { return vind(eigenaar[b.halfribben[h].lus]); };
            Id a=k(e.heen),d=k(e.terug);
            groep[std::max(a,d)]=std::min(a,d);
        }
        std::vector<Schil> huid;
        std::vector<Id> nummering(vlakken.size(),geen);
        for (Id i=0;i<vlakken.size();++i) {
            Id v=vind(i);
            if (nummering[v]==geen) {
                nummering[v]=Id(huid.size());
                huid.push_back({{},holte[v]});
            }
            huid[nummering[v]].vlakken.push_back(i);
        }
        Lijst schillen,lichamen;
        std::vector<Lijst> holten(huid.size());
        for (Id i=0;i<huid.size();++i) {
            Lijst rij;
            auto& s=huid[i];
            for (auto v:s.vlakken) rij.push_back(vlakken.at(v));
            schillen.push_back(zet("CLOSED_SHELL('',"+lijst(rij)+")"));
            if (s.holte) {
                Id j=i;
                while (j>0 && huid[j].holte) --j;
                if (huid[j].holte) weiger("holte zonder buitenschil");
                holten[j].push_back(zet("ORIENTED_CLOSED_SHELL('',*,"+schillen.back()+",.T.)"));
            }
        }
        for (Id i=0;i<huid.size();++i) if (!huid[i].holte) {
            if (holten[i].empty()) lichamen.push_back(zet("MANIFOLD_SOLID_BREP('',"+schillen[i]+")"));
            else lichamen.push_back(zet("BREP_WITH_VOIDS('',"+schillen[i]+","+lijst(holten[i])+")"));
        }
        return lichamen;
    }
    template<class Grens> void schrijf(const Grens& g,const Tekst& pad) {
        const Tekst t=inhoud(g);
        std::ofstream uit(std::filesystem::u8path(pad),std::ios::binary);
        uit<<t;
        uit.close();
        if (!uit) throw std::runtime_error("STEP-bestand niet geschreven");
    }
    // Het hele bestand als tekst.
    template<class Grens> Tekst inhoud(const Grens& g) {
        zet("APPLICATION_CONTEXT('automotive design')");
        zet("APPLICATION_PROTOCOL_DEFINITION('international standard','automotive_design',2000,#1)");
        zet("PRODUCT_CONTEXT('',#1,'mechanical')");
        zet("PRODUCT_DEFINITION_CONTEXT('part definition',#1,'design')");
        zet("(LENGTH_UNIT() NAMED_UNIT(*) SI_UNIT(.MILLI.,.METRE.))");
        zet("(NAMED_UNIT(*) PLANE_ANGLE_UNIT() SI_UNIT($,.RADIAN.))");
        zet("(NAMED_UNIT(*) SI_UNIT($,.STERADIAN.) SOLID_ANGLE_UNIT())");
        zet("UNCERTAINTY_MEASURE_WITH_UNIT(LENGTH_MEASURE(1.E-9),#5,'distance_accuracy_value','')");
        zet("(GEOMETRIC_REPRESENTATION_CONTEXT(3) GLOBAL_UNCERTAINTY_ASSIGNED_CONTEXT((#8)) "
            "GLOBAL_UNIT_ASSIGNED_CONTEXT((#5,#6,#7)) REPRESENTATION_CONTEXT('','3D'))");
        zet("PRODUCT('" KERN_NAAM "','" KERN_NAAM "','',(#3))");
        zet("PRODUCT_DEFINITION_FORMATION('','',#10)");
        zet("PRODUCT_DEFINITION('design','',#11,#4)");
        zet("PRODUCT_DEFINITION_SHAPE('','',#12)");
        zet("PRODUCT_RELATED_PRODUCT_CATEGORY('part',$,(#10))");
        auto vormen=vorm(g);
        vormen.insert(vormen.begin(),basis({},Z,X));
        auto rep=zet(vertegenwoordiging+"('',"+lijst(vormen)+",#9)");
        zet("SHAPE_DEFINITION_REPRESENTATION(#13,"+rep+")");
        return "ISO-10303-21;\nHEADER;\nFILE_DESCRIPTION(('B-rep'),'2;1');\n"
               "FILE_NAME('" KERN_NAAM "','',(''),(''),'" KERN_NAAM "','" KERN_NAAM "','');\n"
               "FILE_SCHEMA(('AUTOMOTIVE_DESIGN'));\nENDSEC;\nDATA;\n"+data+"ENDSEC;\nEND-ISO-10303-21;\n";
    }
};
}

double schrijf_step(const lichaam::Schil& g,const std::string& pad) {
    g.controle();
    Bestand b;
    b.schrijf(g,pad);
    return b.pasfout;
}

void bew::step(const bew::Huid& g,const std::string& pad) {
    Bestand{}.schrijf(g,pad);
}
std::string bew::step_tekst(const bew::Huid& g) {
    return Bestand{}.inhoud(g);
}
void schrijf_step(const nurbs::Lichaam& grens,const std::string& pad) {
    Bestand{}.schrijf(grens,pad);
}
void schrijf_step_open(const nurbs::Lichaam& grens,const std::string& pad) {
    Bestand{}.schrijf(Bestand::OpenSchil{grens},pad);
}

void schrijf_step(const BRep& grens,const std::string& pad) {
    if (grens.vlakken.empty()) weiger("leeg lichaam");
    if (!grens.vrij) {
        BRep vrij;
        vrij.vrij=std::make_shared<vrij::Geometrie>();
        // De STEP-uitvoer leidt elke ribbe zelf af uit de dragers. De
        // algebraïsche snijkrommen zijn hier dus niet nodig.
        vrij::neem_grens_over(vrij,grens,{},false);
        return schrijf_step(vrij,pad);
    }
    try {
        Bestand{}.schrijf(Geometrie(grens),pad);
    } catch (const vrij::rand::Splits&) { weiger("onbesliste snijtak"); }
}
// Dezelfde STEP als tekst, zonder bestand (de route rond leest haar eigen uitvoer zo terug).
std::string step_tekst(const nurbs::Lichaam& grens) {
    return Bestand{}.inhoud(grens);
}
std::string step_tekst(const BRep& grens) {
    if (grens.vlakken.empty()) weiger("leeg lichaam");
    if (!grens.vrij) {
        BRep vrij;
        vrij.vrij=std::make_shared<vrij::Geometrie>();
        vrij::neem_grens_over(vrij,grens,{},false);
        return step_tekst(vrij);
    }
    try {
        return Bestand{}.inhoud(Geometrie(grens));
    } catch (const vrij::rand::Splits&) { weiger("onbesliste snijtak"); }
}
}

