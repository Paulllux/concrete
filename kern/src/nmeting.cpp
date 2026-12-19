#include "nurbs.h"
#include "wis.h"
#include <algorithm>
#include <chrono>
#include <cstdio>

namespace wkern::vrij11 {
M hoge_integraal(const std::function<M(double)>& f);
}
namespace wkern::nurbs {
Jet buiten_lap(const Lap&,double u,double v);
namespace {
P eenheid(P p) {
    eis(norm(p)>0,"nulrichting van oppervlak");
    return p/norm(p);
}
// Kleinste kwadraten in het raakvlak, ook voor een ruimtelijke trim.
P lokaal(Jet j,P d) {
    auto n=kruis(j.du,j.dv);
    eis(dot(n,n)>1e-30,"singulier raakvlak bij trim");
    return {dot(kruis(d,j.dv),n)/dot(n,n),dot(kruis(j.du,d),n)/dot(n,n),0};
}
}

Kaart::Kaart(const Veld& veld,P anker):v(veld) {
    if (v.lap.gu) return;
    if (v.straal) {
        auto d=anker-v.c;
        x=eenheid(d-v.n*dot(d,v.n));
    } else x=eenheid(kruis(v.n,std::abs(v.n.z)<.75?P{0,0,1}:P{1,0,0}));
    y=kruis(v.n,x);
}

Jet Kaart::oppervlak(double a,double b) const {
    auto binnen=[](double t){ return t>=-1e-14 && t<=1+1e-14; };
    if (v.lap.gu) return binnen(a) && binnen(b) ? v.lap(a,b) : buiten_lap(v.lap,a,b);
    if (!v.straal) return {v.c+x*a+y*b,x,y};
    P r=(x*wis::cos(a)+y*wis::sin(a))*v.straal;
    return {v.c+r+v.n*b,kruis(v.n,r),v.n};
}
P Kaart::uv(P p) const {
    if (!v.lap.gu) {
        P d=p-v.c;
        if (v.straal) return {wis::atan2(dot(y,d),dot(x,d)),dot(v.n,d),0};
        return {dot(x,d),dot(y,d),0};
    }
    // Projecteer vanaf de dichtstbijzijnde roosterplek. Houd elke
    // Newtonstap op de getrimde drager, ook tegen een rand.
    double best=1e100;
    P q;
    for (int i=0;i<=6;++i) for (int j=0;j<=6;++j) {
        P t{i/6.,j/6.,0};
        double fout=norm(v.lap(t.x,t.y).p-p);
        if (fout<best) { best=fout; q=t; }
    }
    for (int i=0;i<24;++i) {
        auto j=v.lap(q.x,q.y);
        P d=lokaal(j,p-j.p);
        q.x=std::clamp(q.x+d.x,0.,1.);
        q.y=std::clamp(q.y+d.y,0.,1.);
        if (norm(d)<1e-14) break;
    }
    if (!(norm(v.lap(q.x,q.y).p-p)<1e-7)) {
        // Tweede poging van de meting: een randpunt mag tot tol naast de lap liggen.
        if (norm(v.lap(q.x,q.y).p-p)<tol) return q;
        // Een trimrand kan tussen de monsters van de bijsnijding net buiten de lap lopen: zoek dan
        // verder op de voortgezette lap.
        P r=q;
        for (int i=0;i<24;++i) {
            auto j=oppervlak(r.x,r.y);
            P d=lokaal(j,p-j.p);
            r.x=std::clamp(r.x+d.x,-1e-3,1+1e-3);
            r.y=std::clamp(r.y+d.y,-1e-3,1+1e-3);
            if (norm(d)<1e-14) break;
        }
        if (norm(oppervlak(r.x,r.y).p-p)<1e-7) return r;
        // Een lap met veel vakken (een gekrulde contour): het rooster van 7 x 7 kan naast het goede
        // dal beginnen. Dan vanaf het dichtste punt van een rooster met vier monsters per vak.
        auto vakken=[](const Rij& k){ int n=0; for (std::size_t i=1;i<k.size();++i) n+=k[i]>k[i-1]; return n; };
        const int nu=4*vakken(v.lap.ku),nv=4*vakken(v.lap.kv);
        if (nu>6 || nv>6) {
            double beste=1e100;
            P s;
            for (int i=0;i<=nu;++i) for (int j=0;j<=nv;++j) {
                P t{double(i)/nu,double(j)/nv,0};
                double fout=norm(v.lap(t.x,t.y).p-p);
                if (fout<beste) { beste=fout; s=t; }
            }
            for (int i=0;i<24;++i) {
                auto j=oppervlak(s.x,s.y);
                P d=lokaal(j,p-j.p);
                s.x=std::clamp(s.x+d.x,-1e-3,1+1e-3);
                s.y=std::clamp(s.y+d.y,-1e-3,1+1e-3);
                if (norm(d)<1e-14) break;
            }
            if (norm(oppervlak(s.x,s.y).p-p)<1e-7) return s;
        }
    }
    eis(norm(v.lap(q.x,q.y).p-p)<tol,"projectie van trim op lap mislukt");
    return q;
}

namespace {
// Integreer op de georiënteerde grens van het lichaam. V = 1/3 ∫ p.n dA.
// De tweede component is positief volgens de uitwendige oriëntatie.
M flux(Jet j,bool om) {
    auto n=kruis(j.du,j.dv);
    return {dot(j.p,n)/3,om?-norm(n):norm(n)};
}
template<class F> M vakken(const Rij& k,const F& f) {
    M m;
    for (std::size_t i=1;i<k.size();++i)
        if (k[i]>k[i-1]) m+=integraal(k[i-1],k[i],f);
    return m;
}
M volledig(const Veld& v) {
    auto& l=v.lap;
    // Maak de absolute stopgrens onafhankelijk van de lengte-eenheid.
    // In het bijzonder kan de flux op een lap van teken wisselen.
    double schaal=0;
    for (auto& rij:l.p) for (P p:rij) schaal=std::max(schaal,norm(p));
    eis(schaal>0,"lap zonder afmetingen");
    const double a=schaal*schaal,b=a*schaal;
    auto som=[](const Rij& k,int g,const std::function<M(double)>& f) {
        if (g>=10 && k.size()==std::size_t(2*g+2)) return hoge_integraal(f);
        return vakken(k,f);
    };
    M m=som(l.ku,l.gu,[&](double u){
        return som(l.kv,l.gv,[&](double t){
            M f=flux(l(u,t),v.om);
            return M{f.v/b,f.a/a};
        });
    })*(v.om?-1:1);
    return {m.v*b,m.a*a,m.dv*b,m.da*a};
}
// Door de projectie van de rand heeft verder halveren bij afrondruis
// geen zin. Vergelijk twee onafhankelijke Gaussregels per deelinterval.
// Werk van de gewone waaier op een lap met binnenknopen: daar kan ze over de knooplijnen lang
// verfijnen voor ze opgeeft. Boven de grens geeft ze meteen op (dan de gedeelde waaier).
long long rand_werk=0,rand_grens=-1;
// ruis: een absolute ondergrens per eenheid van de parameter (alleen als tweede poging, zie begrensd).
M randintegraal(double a,double b,const std::function<M(double)>& f,int diepte=0,double ruis=0) {
    if (rand_grens>=0 && ++rand_werk>rand_grens) throw NietOndersteund("trimkwadratuur: te veel werk voor de gewone waaier");
    constexpr double x[]={.1834346424956498,.525532409916329,.7966664774136267,.9602898564975363};
    constexpr double w[]={.362683783378362,.3137066458778873,.2223810344533745,.1012285362903763};
    auto som=[&](double p,double q) {
        double h=(q-p)/2,m=(p+q)/2;
        M s;
        for (int i=0;i<4;++i) s+=(f(m-x[i]*h)+f(m+x[i]*h))*w[i];
        return s*h;
    };
    double t=(a+b)*.5;
    M grof=som(a,b),fijn=som(a,t)+som(t,b);
    double dv=std::abs(grof.v-fijn.v),da=std::abs(grof.a-fijn.a);
    if (dv+da<=1e-10*(b-a+std::abs(fijn.v)+std::abs(fijn.a))+ruis*(b-a)) {
        fijn.dv+=dv; fijn.da+=da;
        return fijn;
    }
    eis(diepte<14,"trimkwadratuur convergeert onvoldoende");
    return randintegraal(a,t,f,diepte+1,ruis)+randintegraal(t,b,f,diepte+1,ruis);
}
// Binnenknopen van een knopenrij (elk één keer).
Rij binnenknopen(const Rij& k) {
    Rij uit;
    for (double x:k) if (x>k.front() && x<k.back() && (uit.empty() || x>uit.back())) uit.push_back(x);
    return uit;
}
// Projectie op de lap vanaf het vorige punt (de rand wordt in kleine stappen doorlopen): Newton zoals
// Kaart::uv, zonder het rooster van 7 x 7; lukt het niet binnen 1e-7, dan Kaart::uv.
struct WarmeKaart {
    const Kaart& kaart;
    P q{};
    bool warm=false;
    P uv(P p) {
        if (warm) {
            P r=q;
            for (int i=0;i<24;++i) {
                auto j=kaart.v.lap(r.x,r.y);
                P d=lokaal(j,p-j.p);
                r.x=std::clamp(r.x+d.x,0.,1.);
                r.y=std::clamp(r.y+d.y,0.,1.);
                if (norm(d)<1e-14) break;
            }
            if (norm(kaart.v.lap(r.x,r.y).p-p)<1e-9) return q=r;
        }
        q=kaart.uv(p);
        warm=true;
        return q;
    }
};
// Een lap met binnenknopen is over een knooplijn maar eindig glad: de waaier wordt dan gedeeld waar
// een straal een knooplijn kruist (binnenintegraal) en waar de rand een knooplijn kruist of de straal
// door een kruispunt van knooplijnen gaat (randintegraal). Elk stuk is dan glad.
M begrensd_knopen(const Lichaam& g,const Veld& v) {
    auto kromme=[&](int i)->const Kromme& {return g.ribben[std::abs(i)-1].kromme;};
    Kaart kaart(v,kromme(v.lussen.front().front())(.5));
    WarmeKaart warm{kaart};
    const Rij ku=binnenknopen(v.lap.ku),kv=binnenknopen(v.lap.kv);
    const P o{.5,.5,0};
    M s;
    for (auto& lus:v.lussen) for (int id:lus) {
        auto& k=kromme(id);
        auto term=[&](double t) {
            auto [p,d]=k.raak(t);
            auto q=warm.uv(p),r=lokaal(kaart.oppervlak(q.x,q.y),d);
            auto u=q-o;
            double jac=kruis(u,r).z*(id>0?1:-1);
            Rij h{0,1};
            for (double x:ku) if (u.x!=0) { double a=(x-o.x)/u.x; if (a>1e-12 && a<1-1e-12) h.push_back(a); }
            for (double y:kv) if (u.y!=0) { double a=(y-o.y)/u.y; if (a>1e-12 && a<1-1e-12) h.push_back(a); }
            std::stable_sort(h.begin(),h.end());
            M m;
            for (std::size_t i=1;i<h.size();++i) if (h[i]>h[i-1])
                m+=randintegraal(h[i-1],h[i],[&](double x) {
                    P a=o+u*x;
                    return flux(kaart.oppervlak(a.x,a.y),v.om)*(x*jac);
                });
            return m;
        };
        // Tekenwissels van: rand min knooplijn, en de straal ten opzichte van elk kruispunt.
        auto waarden=[&](double t) {
            P q=warm.uv(k(t));
            Rij f;
            for (double x:ku) f.push_back(q.x-x);
            for (double y:kv) f.push_back(q.y-y);
            for (double x:ku) for (double y:kv) f.push_back((x-o.x)*(q.y-o.y)-(y-o.y)*(q.x-o.x));
            return f;
        };
        for (std::size_t j=1;j<k.k.size();++j) {
            const double a=k.k[j-1],b=k.k[j];
            if (!(a<b)) continue;
            Rij breuk{a,b};
            constexpr int n=16;
            Rij vorig=waarden(a);
            for (int i=1;i<=n;++i) {
                const double t0=a+(b-a)*(i-1)/n,t1=i==n?b:a+(b-a)*i/n;
                Rij nu=waarden(t1);
                for (std::size_t c=0;c<nu.size();++c) {
                    if (!((vorig[c]<0 && nu[c]>0) || (vorig[c]>0 && nu[c]<0))) continue;
                    double lo=t0,hi=t1;
                    const bool stijgt=nu[c]>0;
                    for (int it=0;it<50;++it) {
                        const double m=(lo+hi)/2;
                        ((waarden(m)[c]>0)==stijgt?hi:lo)=m;
                    }
                    const double w=(lo+hi)/2;
                    if (w>a+1e-12*(b-a) && w<b-1e-12*(b-a)) breuk.push_back(w);
                }
                vorig=std::move(nu);
            }
            std::stable_sort(breuk.begin(),breuk.end());
            for (std::size_t i=1;i<breuk.size();++i)
                if (breuk[i]>breuk[i-1]) s+=randintegraal(breuk[i-1],breuk[i],term);
        }
    }
    return s;
}
M begrensd(const Lichaam& g,const Veld& v) {
    auto kromme=[&](int i)->const Kromme& {return g.ribben[std::abs(i)-1].kromme;};
    Kaart kaart(v,kromme(v.lussen.front().front())(.5));
    M s;
    // Een gerichte waaier in de parameterkaart. Ook buiten de lus
    // overlappende sectoren vallen tegen elkaar weg, net als de gaten.
    P o=v.lap.gu?P{.5,.5,0}:P{};
    for (auto& lus:v.lussen) for (int id:lus) {
        auto& k=kromme(id);
        auto term=[&](double t) {
            auto [p,d]=k.raak(t);
            auto q=kaart.uv(p),r=lokaal(kaart.oppervlak(q.x,q.y),d);
            auto u=q-o;
            double jac=kruis(u,r).z*(id>0?1:-1);
            if (!v.lap.gu && !v.straal) return flux(kaart.oppervlak(q.x,q.y),v.om)*(jac*.5);
            return randintegraal(0,1,[&](double h) {
                P a=o+u*h;
                return flux(kaart.oppervlak(a.x,a.y),v.om)*(h*jac);
            });
        };
        // Tweede poging als een vak niet convergeert. De integrand is een verschil van producten
        // (u x r): waar hij nul wordt, blijft de afrondruis van die producten over. Ondergrens 1e-10
        // van hun grootte. Een vak dat niets bijdraagt is alleen ruis: een rib die in de kaart recht
        // door het middelpunt van de waaier loopt (u evenwijdig aan r), of een knopenvak waarin de rib
        // op een punt blijft (een vak van 1e-16 na het knippen), of een vak waarvan de bijdrage onder
        // 1e-12 van de maat tot de derde macht blijft (een bijna ontaard stuk van een gemarcheerde
        // snijlijn: daar is de integrand ruis op ruis). Een randpunt mag dan tot 1e-6 naast
        // de lap liggen (passingsfout van een benaderd rolbalvlak), en de straal van de waaier wordt
        // gedeeld waar hij een binnenknoop van de lap kruist (een naad met een knik in de afgeleide).
        auto term_knopen=[&](double t) {
            auto [p,d]=k.raak(t);
            auto q=kaart.uv(p),r=lokaal(kaart.oppervlak(q.x,q.y),d);
            auto u=q-o;
            double jac=kruis(u,r).z*(id>0?1:-1);
            if (!v.lap.gu && !v.straal) return flux(kaart.oppervlak(q.x,q.y),v.om)*(jac*.5);
            std::vector<double> h{0,1};
            if (v.lap.gu) for (int as=0;as<2;++as) {
                const double c=as?o.y:o.x,du=as?u.y:u.x;
                if (du!=0) for (double kn:as?v.lap.kv:v.lap.ku) {
                    const double x=(kn-c)/du;
                    if (kn>0 && kn<1 && x>0 && x<1) h.push_back(x);
                }
            }
            std::stable_sort(h.begin(),h.end());
            M som;
            for (std::size_t i=1;i<h.size();++i) if (h[i]>h[i-1])
                som+=randintegraal(h[i-1],h[i],[&](double x) {
                    P a=o+u*x;
                    return flux(kaart.oppervlak(a.x,a.y),v.om)*(x*jac);
                });
            return som;
        };
        auto tweede=[&](double a,double b) {
            kaart.tol=1e-6;
            bool radiaal=true,punt=true;
            double grootte=0,maat=1;
            const P p0=k(a);
            for (int i=0;i<=32;++i) {
                auto [p,d]=k.raak(a+(b-a)*i/32);
                auto q=kaart.uv(p),r=lokaal(kaart.oppervlak(q.x,q.y),d);
                auto u=q-o;
                const double j=std::abs(u.x*r.y)+std::abs(u.y*r.x);
                radiaal=radiaal && std::abs(kruis(u,r).z)<=1e-9*j;
                punt=punt && norm(p-p0)<=1e-12*(1+norm(p0));
                maat=std::max(maat,1+norm(p));
                for (double h:{0.,.5,1.}) {
                    M f=flux(kaart.oppervlak(o.x+u.x*h,o.y+u.y*h),v.om);
                    grootte=std::max(grootte,(std::abs(f.v)+std::abs(f.a))*j);
                }
            }
            const bool niets=radiaal || punt || (b-a)*grootte<=1e-12*maat*maat*maat;
            M m=niets?M{}:randintegraal(a,b,term_knopen,0,1e-10*grootte);
            kaart.tol=1e-7;
            return m;
        };
        for (std::size_t j=1;j<k.k.size();++j)
            if (k.k[j-1]<k.k[j]) {
                M m;
                try { m=randintegraal(k.k[j-1],k.k[j],term); }
                catch (const NietOndersteund&) { m=tweede(k.k[j-1],k.k[j]); }
                s+=m;
            }
    }
    return s;
}
}
namespace {
const Kromme& ribben_kromme(const Lichaam& g,int id) { return g.ribben[std::abs(id)-1].kromme; }
}
Bouw Lichaam::meet_en_trianguleer(bool met_net) const {
    toets();
    Bouw b;
    const bool tijd=omgeving_gezet("WKERN_KLOK");
    auto t0=std::chrono::steady_clock::now();
    auto sinds=[](auto t){ return std::chrono::duration<double>(std::chrono::steady_clock::now()-t).count(); };
    for (auto& v:velden) {
        auto tv=std::chrono::steady_clock::now();
        M m;
        try {
        if (v.volledig) m=volledig(v);
        else if (v.lap.gu && (!binnenknopen(v.lap.ku).empty() || !binnenknopen(v.lap.kv).empty())) {
            // Eerst de gewone waaier (bestaande uitkomsten blijven gelijk), dan de gedeelde.
            struct Grens { Grens() { rand_werk=0; rand_grens=20000; } ~Grens() { rand_grens=-1; } };
            bool gelukt=false;
            {
                Grens grens;
                try { m=begrensd(*this,v); gelukt=true; }
                catch (const NietOndersteund&) {}
            }
            if (!gelukt) m=begrensd_knopen(*this,v);
        } else m=begrensd(*this,v);
        } catch (const std::exception& x) {
            if (tijd) {
                std::fprintf(stderr,"meting: vlak %zu %s faalt: %s; lap %dx%d polen %zux%zu knopen %zu %zu\n",std::size_t(&v-&velden[0]),
                             v.lap.gu?"lap":v.straal?"cilinder":"vlak",x.what(),v.lap.gu,v.lap.gv,v.lap.p.size(),
                             v.lap.p.empty()?0:v.lap.p[0].size(),v.lap.ku.size(),v.lap.kv.size());
                for (auto& l:v.lussen) for (int id:l) {
                    auto& k=ribben_kromme(*this,id);
                    std::fprintf(stderr,"   ribbe %d graad %d polen %zu (%.4f,%.4f,%.4f)-(%.4f,%.4f,%.4f)\n",id,k.g,k.p.size(),
                                 k.p.front().x,k.p.front().y,k.p.front().z,k.p.back().x,k.p.back().y,k.p.back().z);
                }
            }
            throw;
        }
        eis(m.a>0,"negatief of leeg begrensd vlak");
        if (tijd && sinds(tv)>.02) {
            std::size_t vakken=0,ribben=0;
            for (auto& l:v.lussen) for (int id:l) {
                auto& k=ribben_kromme(*this,id);
                ++ribben;
                for (std::size_t j=1;j<k.k.size();++j) vakken+=k.k[j]>k.k[j-1];
            }
            std::fprintf(stderr,"meting: vlak %zu %s %.3f s opp %.3f, %zu ribben met %zu vakken\n",std::size_t(&v-&velden[0]),
                         v.lap.gu?"lap":v.straal?"cilinder":"vlak",sinds(tv),m.a,ribben,vakken);
            if (omgeving_gezet("WKERN_KLOK_RIBBEN")) for (auto& l:v.lussen) for (int id:l) {
                auto& k=ribben_kromme(*this,id);
                std::size_t n=0;
                for (std::size_t j=1;j<k.k.size();++j) n+=k.k[j]>k.k[j-1];
                std::fprintf(stderr,"   ribbe %d graad %d vakken %zu polen %zu (%.3f,%.3f,%.3f)-(%.3f,%.3f,%.3f)\n",id,k.g,n,k.p.size(),
                             k.p.front().x,k.p.front().y,k.p.front().z,k.p.back().x,k.p.back().y,k.p.back().z);
            }
        }
        b.m+=m;
        static const char* analytisch[]={"plane","cylinder","cone","sphere","torus"};
        ++b.vlakken[v.analytisch?analytisch[v.analytisch->soort]:v.lap.gu?"bspline":v.straal?"cylinder":"plane"];
    }
    eis(b.m.v>0 && std::isfinite(b.m.v+b.m.a),"schil zonder positief volume");
    if (tijd) std::fprintf(stderr,"meting: kwadratuur %.3f s\n",sinds(t0));
    if (met_net) b.net=trianguleer(*this);
    if (tijd) std::fprintf(stderr,"meting: met net %.3f s\n",sinds(t0));
    return b;
}
}
