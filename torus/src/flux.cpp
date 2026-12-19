// Flux van gerichte randen over torus- en kegelmantels, met bewezen grenzen voor oppervlakte en inhoud.
#include "flux.h"
#include "vezel.h"
#include <algorithm>
#include <stdexcept>

namespace omwenteling {
namespace {
using namespace algebra::inhoud;
using Band = Reeks::Band;
using Bit = std::size_t;
using algebra::absoluut;

Drie drie(Vector a) { return {a[0],a[1],a[2]}; }
Geheel in(const Drie& a,const Drie& b) {
    return a[0]*b[0]+a[1]*b[1]+a[2]*b[2];
}
Drie kruis(const Drie& a,const Drie& b) {
    return {a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]};
}
Geheel norm1(const Drie& a) { return absoluut(a[0])+absoluut(a[1])+absoluut(a[2]); }

// Intervallen met de binaire schaal van Reeks. Voor de impliciete
// coëfficiënten en de kwadratuur is ook rekenen per term nodig.
Band punt(const Geheel& a) { return {a,a}; }
Band operator-(const Band& a) { return {-a.h,-a.l}; }
Band operator+(const Band& a,const Band& b) { return {a.l+b.l,a.h+b.h}; }
Band operator-(const Band& a,const Band& b) { return a+(-b); }
Band operator*(const Band& a,const Geheel& n) {
    return n.teken() < 0 ? Band{a.h*n,a.l*n} : Band{a.l*n,a.h*n};
}
Band operator/(const Band& a,const Geheel& d) {
    return {a.l.deel_vloer(d),-(-a.h).deel_vloer(d)};
}
Band schaal(const Band& a,Bit p) {
    return {a.l.rechts_vloer(p),-(-a.h).rechts_vloer(p)};
}
Band product(const Band& a,const Band& b) {
    if (!vergelijk(a.l,a.h)) return b*a.l;
    if (!vergelijk(b.l,b.h)) return a*b.l;
    const auto l=a*b.l,h=a*b.h;
    return {vergelijk(l.l,h.l)<0 ? l.l:h.l,vergelijk(l.h,h.h)>0 ? l.h:h.h};
}
Geheel grootte(const Band& a) {
    return vergelijk(-a.l,a.h)>0 ? -a.l : a.h;
}
Band deel(const Band& a,const Band& b,Bit p) {
    if (b.h.teken()<0) return deel(-a,-b,p);
    if (b.l.teken()<=0) throw std::logic_error("onbesliste afgeleide");
    return {a.l.schuif(p).deel_vloer(a.l.teken()<0 ? b.l:b.h),
            -(-a.h.schuif(p)).deel_vloer(a.h.teken()<0 ? b.h:b.l)};
}
Reeks nul(Bit p,Bit n=1) { return {p,std::vector<Band>(n)}; }
Reeks kies(const Reeks& t,const Reeks& a) {
    auto b=t.constante(0);
    b.c[0]=a.c[0];
    return b;
}
Reeks projectie(const Reeks& t,const Drie& C,const Drie& u) {
    const auto n=in(u,u);
    if (!n.teken()) throw std::invalid_argument("onbruikbare kaartbasis");
    return in(C,u)/wortel(t.constante(n));
}
Grenzen interval(const Band& b,Bit p) { return {b.l,b.h,Geheel(1).schuif(p)}; }
Band bereik(const Reeel& a,Bit p) { return nul(p).constante(grenzen(a,p)).c[0]; }

// Schuif de argumenten naar het midden. Zo blijft het verdwijnen van
// de lineaire termen bij een knoop in de intervalberekening zichtbaar.
using Rij = std::vector<Band>;
void verschuif(Rij& a,const Geheel& c,Bit p) {
    for (Bit j=1;j<a.size();++j)
        for (Bit i=a.size()-1;i>=j;--i) a[i-1]=a[i-1]+schaal(a[i]*c,p);
}
Band horner(const Rij& a,const Band& x,Bit p) {
    Band y;
    for (auto k=a.size();k--;) y=a[k]+schaal(product(y,x),p);
    return y;
}
struct DeelVerder {};

Reeel kies_wortel(const TorusRand& rand,const algebra::Poly& f) {
    int rang=rand.rang;
    for (const auto& y:algebra::isoleer(f)) {
        if (vergelijk(y,Reeel(-1))>=0 && vergelijk(y,Reeel(1))<=0 && !rang--) return y;
    }
    throw std::logic_error("ongeldige takrang voor torusrand");
}

Reeks waarde(const algebra::Poly& f,const Reeks& t) {
    auto b=t.constante(f[f.graad()]);
    for (int i=f.graad()-1;i>=0;--i) b=b*t+f[i];
    return b;
}

// Graad één en twee hebben een directe parametrisatie. Trek ook de
// veeltermkwadraten uit de discriminant, zodat een doorkruising van twee
// takken geen deling door hun onderlinge afstand meer vraagt.
struct Kwadratisch {
    algebra::Poly a,b,c,d,e;
    explicit Kwadratisch(const TorusRand& rand)
        : a(rand.f.size()>2 ? rand.f[2]:0),b(rand.f[1]),c(rand.f[0]),e(1) {
        if (a.graad()<0) return;
        auto D=b*b-4*a*c;
        for (auto g=ggd(D,afgeleide(D));g.graad()>0;) {
            auto h=ggd(g,afgeleide(g));
            e=e*deel_exact(g,h);
            g=ggd(h,afgeleide(h));
        }
        d=deel_exact(D,e*e);
        const auto t=tussen(rand.t0,rand.t1);
        const auto f=detail::vul_t(rand.f,t);
        const int zin=teken(afgeleide(f),kies_wortel(rand,f))*teken(e,t);
        if (!zin) throw std::logic_error("dubbele wortel op open torusboog");
        if (zin<0) e=-e;
    }
    Reeks operator()(const Reeks& t) const {
        auto B=waarde(b,t);
        if (a.graad()<0) return -waarde(c,t)/B;
        auto A=waarde(a,t),G=waarde(e,t)*wortel(waarde(d,t));
        // Rationale vorm bij graadverlies of bijna-opheffing in de teller.
        if (B.c[0].l.teken()*G.c[0].l.teken()>0 &&
            B.c[0].h.teken()*G.c[0].h.teken()>0 &&
            B.c[0].l.teken()*B.c[0].h.teken()>0)
            return -2*waarde(c,t)/(B+G);
        return (G-B)/(2*A);
    }
};

// Lokale vergelijking in (t-m,s-c). De unieke geselecteerde wortel
// in m zit in midden. Alleen een bewezen insluiting mag door naar de reeks.
struct Impliciet {
    Bit p;
    Geheel c;
    Band midden;
    std::vector<Rij> a;
    Impliciet(const TorusRand& rand,const Geheel& m,Bit bits) : p(bits) {
        const auto f=detail::vul_t(rand.f,Breuk(m,Geheel(1).schuif(p)));
        if (f.graad()<1) throw DeelVerder{};
        auto b=bereik(kies_wortel(rand,f),p);
        c=(b.l+b.h).rechts_vloer(1);
        midden=b-punt(c);
        int graad=0;
        for (auto& g:rand.f) graad=(std::max)(graad,g.graad());
        a.resize(rand.f.size(),Rij(graad+1));
        for (Bit j=0;j<a.size();++j) {
            // De gemeenschappelijke positieve factor 2^p geeft extra
            // fractiebits voor F en F_s wanneer naburige wortels samenvallen.
            for (int i=0;i<=graad;++i) a[j][i]=punt(rand.f[j][i].schuif(2*p));
            verschuif(a[j],m,p);
        }
        for (int i=0;i<=graad;++i) {
            Rij r;
            for (const auto& kolom:a) r.push_back(kolom[i]);
            verschuif(r,c,p);
            for (Bit j=0;j<a.size();++j) a[j][i]=std::move(r[j]);
        }
    }

    // Hornercoëfficiënt j van de partiële afgeleide naar s.
    Rij afgeleiden(const std::vector<Rij>& b,const Band& y) const {
        Rij d(b.size());
        Band som=b.back()[0];
        for (Bit j=b.size()-1;j--;) {
            d[j]=som+schaal(product(d[j+1],y),p);
            som=b[j][0]+schaal(product(som,y),p);
        }
        return d;
    }
    Band omsluit(const std::vector<Rij>& b) const {
        auto d=b[1][0];
        if (d.l.teken()*d.h.teken()<=0) throw DeelVerder{};
        Geheel straal=2+grootte(midden)+grootte(deel(b[0][0],d,p))*2;
        // De wortel kan de band niet verlaten zolang |F(t,c)/F_s| < straal.
        for (int poging=0;poging<3;++poging) {
            Band y{-straal,straal};
            d=afgeleiden(b,y)[0];
            if (d.l.teken()*d.h.teken()<=0) break;
            auto q=deel(-b[0][0],d,p);
            if (vergelijk(grootte(q),straal)<0) return q;
            straal=grootte(q)*2+1;
        }
        throw DeelVerder{};
    }

    Reeks reeks(Bit n,const Geheel& h) const {
        Band x{-h,h};
        std::vector<Rij> b(a.size(),Rij(n));
        // Taylorcoëfficiënten van f_j op [-h,h].
        for (Bit j=0;j<a.size();++j) {
            auto r=a[j];
            for (Bit k=0;k<n && !r.empty();++k) {
                b[j][k]=h.teken() ? horner(r,x,p):r[0];
                for (Bit i=1;i<r.size();++i)
                    r[i-1]=(r[i]*Geheel(i))/Geheel(k+1);
                r.pop_back();
            }
        }
        auto y=nul(p,n);
        y.c[0]=h.teken() ? omsluit(b):midden;
        const auto d=afgeleiden(b,y.c[0]);
        if (d[0].l.teken()*d[0].h.teken()<=0) throw DeelVerder{};
        // In orde k is de onbekende y[k] lineair met coëfficiënt F_s.
        // Bewaar de lagere orden van de tussenproducten van Horner.
        for (Bit k=1;k<n;++k) {
            for (Bit j=b.size()-1;j--;) {
                Band w;
                for (Bit i=0;i<k;++i) w=w+product(y.c[i],b[j+1][k-i]);
                b[j][k]=b[j][k]+schaal(w,p);
            }
            y.c[k]=deel(-b[0][k],d[0],p);
            for (Bit j=1;j+1<b.size();++j)
                b[j][k]=b[j][k]+schaal(product(y.c[k],d[j]),p);
        }
        y.c[0]=y.c[0]+punt(c);
        return y;
    }
};

using Bijdrage=std::array<Band,2>;  // flux en hoekoppervlakte
using Integrand=std::array<Reeks,2>;
void tel(Bijdrage& a,const Bijdrage& b,int teken=1) {
    for (Bit i=0;i<a.size();++i) a[i]=a[i]+b[i]*teken;
}

// Integreer naar de monotone kaartcoördinaat. De afgeleide van de
// randfunctie hoeft aan de twee eindpunten niet begrensd te zijn.
template<class F> Bijdrage integraal(const Reeel& links,const Reeel& rechts,
                                     Bit doel,Bit p,const std::array<Geheel,2>& grens,
                                     const TorusRand* rand,F f) {
    const Bit N=2*((doel+11)/12);
    Bijdrage som;
    const int zin=vergelijk(rechts,links);
    if (!zin) return som;
    const Band l=bereik(zin>0 ? links:rechts,p),r=bereik(zin>0 ? rechts:links,p);
    auto dek=[&](const Geheel& lengte) {
        for (Bit i=0;i<2;++i) som[i]=som[i]+Band{-lengte,lengte}*grens[i];
    };
    std::vector<Band> vakken;
    if (vergelijk(l.h+2,r.l)>=0) dek(r.h-l.l);
    else {
        dek(l.h-l.l+r.h-r.l+2);
        vakken.push_back({l.h+1,r.l-1});
    }
    const auto een=Geheel(1).schuif(p);
    const Geheel doelband=Geheel(1).schuif(p-doel+7);
    while (!vakken.empty()) {
        auto [a,b]=std::move(vakken.back());
        vakken.pop_back();
        if (((b-a)%2).teken()) { dek(1); b-=1; }
        const Geheel h=(b-a).rechts_vloer(1),m=a+h;
        if (vergelijk(h,doelband)<=0) { dek(h*2); continue; }
        try {
            std::optional<Impliciet> kromme;
            if (rand && !rand->f.empty()) kromme.emplace(*rand,m,p);
            auto waarde=[&](const Geheel& breedte) {
                auto t=nul(p,N+1);
                t.c[0]={m-breedte,m+breedte};
                t.c[1]=punt(een);
                auto s=kromme ? kromme->reeks(N+1,breedte):nul(p,N+1);
                return f(t,s);
            };
            const auto om=waarde(h);
            const auto h2=h*h;
            Bijdrage rest;
            for (Bit i=0;i<2;++i) {
                rest[i]=om[i].c[N]/Geheel(N+1);
                auto fout=rest[i];
                for (Bit k=0;k<N;k+=2) fout=schaal(fout*h2,2*p);
                if (vergelijk(grootte(schaal(fout*h,p)),grens[i]*doelband)>0)
                    throw DeelVerder{};
            }
            const auto midden=waarde(0);
            for (Bit i=0;i<2;++i) {
                auto y=rest[i];
                for (Bit k=N;k>0;k-=2)
                    y=schaal(y*h2,2*p)+midden[i].c[k-2]/Geheel(k-1);
                som[i]=som[i]+schaal(y*h,p-1);
            }
            continue;
        } catch (const std::exception&) {
            throw;
        } catch (...) {
            // DeelVerder of de interne verfijnvraag van algebra::inhoud.
        }
        vakken.push_back({m,b});
        vakken.push_back({a,m});
    }
    if (zin<0) for (auto& x:som) x=-x;
    return som;
}

const Reeel& begin(const Gericht& g) { return g.laag ? *g.laag : g.boog->laag; }
const Reeel& eind(const Gericht& g) { return g.hoog ? *g.hoog : g.boog->hoog; }

void controle(const Gericht& g) {
    if (!g.boog || (g.richting!=1 && g.richting!=-1))
        throw std::invalid_argument("ongeldige gerichte boog");
    if ((g.laag || g.hoog) && (vergelijk(begin(g),eind(g))>=0 ||
        vergelijk(begin(g),g.boog->laag)<0 || vergelijk(eind(g),g.boog->hoog)>0))
        throw std::out_of_range("deelinterval buiten boog");
}

TorusRand torusdeel(const Gericht& g) {
    auto b=*g.boog->torusrand;
    if (!g.laag && !g.hoog) return b;
    if (!vergelijk(b.t0,b.t1)) {
        b.s0=begin(g);
        b.s1=eind(g);
        return b;
    }
    // Op de open boog is de rang constant. Op de oorspronkelijke kritieke
    // eindvezels kunnen wortels samenvallen, daar behouden we de oude s.
    auto knip=[&](Reeel& t,Reeel& s,const Reeel& grens) {
        if (!vergelijk(t,grens)) return;
        if (!b.f.empty()) s=detail::vezel(b.f,grens).at(b.rang).s;
        t=grens;
    };
    knip(b.t0,b.s0,begin(g));
    knip(b.t1,b.s1,eind(g));
    return b;
}
void controle(const Torus& a) {
    if (a.as==Vector{} || a.r.teken()<=0 || vergelijk(a.R,a.r)<=0)
        throw std::invalid_argument("ongeldige ringtorus");
}
void controle(const Kegel& a) {
    if (a.as==Vector{} || a.hoogte<=0 || a.onder<0 || a.boven<0 || (!a.onder && !a.boven))
        throw std::invalid_argument("ongeldige afgeknotte kegel");
}
bool nulflux(const Kegel& a) {
    // Als de (eventueel fictieve) top de oorsprong is, ligt X overal
    // in het raakvlak en verdwijnt X·N exact, ook bij scheve assen.
    const auto C=drie(a.p),n=drie(a.as);
    if (norm1(kruis(C,n)).teken()) return false;
    const auto A=Geheel(a.onder)*a.hoogte,B=(Geheel(a.boven)-a.onder)*in(n,C);
    return B.teken()>=0 && !vergelijk(A*A*in(n,n),B*B);
}

// Coördinaten in de twee meridiaankaarten, met een doorlopende hoek
// tussen φ(-1,voor) en φ(1,achter).
struct Hoeken {
    Reeks s,c,d;
};
struct TorusFlux {
    const Torus& doelvlak;
    Bit p;
    Drie n,C;
    Geheel N;
    Reeks nulrij,pi,R,r,W,L,start;
    std::array<Geheel,2> bovengrens;

    TorusFlux(const Torus& a,Bit bits)
        : doelvlak(a),p(bits),n(drie(a.as)),C(drie(a.p)),N(in(n,n)),nulrij(nul(p)),
          pi(4*atan(nulrij.constante(1))),R(nulrij.constante(grenzen(a.R))),
          r(nulrij.constante(grenzen(a.r))),W(projectie(nulrij,C,n)),
          L(wortel(nulrij.constante(N))),start(-2*atan(L)) {
        const auto M=a.R.t/a.R.n+1;
        // |dφ/dt| ≤ 2 |as|, 0 ≤ θ-θstart ≤ 2π, ρ < 2M.
        bovengrens={32*norm1(n)*M*M*(M+norm1(C)),16*norm1(n)};
    }

    Hoeken hoeken(const Reeks& t,bool achter) const {
        const auto D=achter ? N+t*t : 1+N*(t*t);
        const auto d=2*kies(t,L)/D;
        return {achter ? -t*d:t*d,(achter ? t*t-N : 1-N*(t*t))/D,d};
    }

    // Integralen vanaf de meridiaannaad van het θ-onafhankelijke deel
    // en van de factor bij C·e. Het derde lid is de hoek zelf.
    std::array<Reeks,3> meridiaan(const Reeel& einde,bool achter) const {
        auto t=nulrij.constante(grenzen(einde,p));
        auto phi=achter ? pi+2*atan(t/L):2*atan(t*L);
        auto h=hoeken(t,achter),o=hoeken(nulrij.constante(-1),false);
        auto ds=h.s-o.s,sc=h.s*h.c-o.s*o.c,hoek=phi-start;
        auto A=r*((R*R+r*r)*ds+R*r*(3*hoek+sc)/2+
                  W*(r*(h.s*h.s-o.s*o.s)/2-R*(h.c-o.c)))/3;
        auto B=r*(R*ds+r*(hoek+sc)/2)/3;
        return {A,B,hoek};
    }

    Bijdrage sprong(const Reeel& einde,bool achter) const {
        auto v=meridiaan(einde,achter);
        return {(2*pi*v[0]).c[0],(2*pi*v[2]).c[0]};
    }

    Bijdrage rand(const TorusRand& b,Bit doel) const {
        if (b.sector<0 || b.sector>3) throw std::invalid_argument("ongeldige azimutsector");
        if (b.bron && (b.bron->p!=doelvlak.p || b.bron->as!=doelvlak.as ||
            vergelijk(b.bron->R,doelvlak.R) || vergelijk(b.bron->r,doelvlak.r)))
            throw std::invalid_argument("gebruik de snede met de gevraagde torus als eerste drager");
        Bijdrage som;
        if (b.sector==3) {
            if (!vergelijk(b.s0,Reeel(1))) tel(som,sprong(b.t0,b.achter));
            if (!vergelijk(b.s1,Reeel(1))) tel(som,sprong(b.t1,b.achter),-1);
        }
        if (!vergelijk(b.t0,b.t1)) return som;
        if (b.f.empty() && vergelijk(b.s0,b.s1))
            throw std::invalid_argument("ontbrekende vergelijking voor torusrand");
        const auto X=projectie(nulrij,C,b.u),Y=projectie(nulrij,C,b.v);
        const auto K=wortel(nulrij.constante(in(b.v,b.v)))/wortel(nulrij.constante(in(b.u,b.u)));
        const auto oorsprong=pi*b.sector/2+atan((b.sector%2) ? 1/K:K);
        if (b.f.empty()) {
            auto u=K*nulrij.constante(grenzen(b.s0,p));
            auto theta=oorsprong+atan(u),D=(X*u-Y)/wortel(1+u*u);
            auto a=meridiaan(b.t0,b.achter),z=meridiaan(b.t1,b.achter);
            som[0]=som[0]+((z[0]-a[0])*theta+(z[1]-a[1])*D).c[0];
            som[1]=som[1]+((z[2]-a[2])*theta).c[0];
            return som;
        }
        if (b.f.size()<2) throw std::invalid_argument("geen vergelijking in s");
        std::optional<Kwadratisch> direct;
        if (b.f.size()<=3) direct.emplace(b);
        auto deelvlak=integraal(b.t0,b.t1,doel,p,bovengrens,direct ? nullptr:&b,
            [&](const Reeks& t,const Reeks& s) -> Integrand {
                auto h=hoeken(t,b.achter);
                auto u=kies(t,K)*(direct ? (*direct)(t):s);
                auto theta=kies(t,oorsprong)+atan(u);
                auto D=(kies(t,X)*u-kies(t,Y))/wortel(1+u*u);
                auto groot=kies(t,R),klein=kies(t,r),rho=groot+klein*h.c;
                auto A=klein+groot*h.c+kies(t,W)*h.s;
                return {klein*rho*(A*theta+h.c*D)*h.d/3,theta*h.d};
            });
        tel(som,deelvlak);
        return som;
    }

    std::optional<Grenzen> bereken(const Randen& randen,Bit doel,
                                  const std::optional<Geheel>& correctie) const {
        Bijdrage som;
        for (auto g:randen) {
            controle(g);
            if (!g.boog->torusrand) throw std::invalid_argument("boog zonder toruskaart");
            tel(som,rand(torusdeel(g),doel),g.richting);
        }
        const auto heel=(2*pi*pi*R*r*r).c[0];
        Geheel k;
        if (correctie) k=*correctie;
        else if (!randen.empty()) {
            const auto om=(4*pi*pi).c[0];
            // De resterende vrijheid is een geheel aantal volle torussen.
            k=-(som[1].l+som[1].h).deel_vloer(om.l+om.h);
            auto opp=som[1]+om*k;
            if (opp.l.teken()<=0 || vergelijk(opp.h,om.l)>=0) return {};
        }
        return interval(som[0]+heel*k,p);
    }
};

// Kies de primitieve nul bij een eventuele top. Een boog kan daar
// van azimut wisselen zonder een fysieke randcirkel te doorlopen.
Reeks kegelfactor(const Kegel& a,const Reeks& z) {
    const Geheel R=a.onder,H=a.hoogte,l=Geheel(a.boven)-R;
    if (!a.boven) {
        auto d=H-z;
        return -R*(d*d);
    }
    return z*(2*R*H)+z*z*l;
}

// Voor een coaxiale snede gebruikt de kegel exact dezelfde gerichte
// parallelbogen als de torus. De hoek neemt af bij tegengestelde assen.
Band parallelboog(const TorusRand& b,const Kegel& a,const Reeks& W) {
    if (!b.bron || vergelijk(b.t0,b.t1)) throw std::invalid_argument("geen parallelboog");
    const auto& bron=*b.bron;
    Drie n=drie(a.as),w=drie(bron.as),C=drie(a.p),d=drie(bron.p);
    for (Bit j=0;j<3;++j) d[j]-=C[j];
    if (norm1(kruis(n,w)).teken() || norm1(kruis(n,d)).teken())
        throw std::invalid_argument("parallelboog buiten de kegelas");
    const Geheel zin=in(n,w).teken(),R=a.onder,H=a.hoogte,l=Geheel(a.boven)-R;
    auto t=W.constante(grenzen(b.t0,W.bits));
    auto u=wortel(W.constante(in(w,w)));
    auto sinus=b.achter ? -2*u*t/(u*u+t*t):2*u*t/(1+u*u*(t*t));
    auto z=projectie(W,d,n)+sinus*zin*W.constante(grenzen(bron.r));
    auto K=wortel(W.constante(in(b.v,b.v)))/wortel(W.constante(in(b.u,b.u)));
    auto X=projectie(W,C,b.u),Y=projectie(W,C,b.v);
    auto waarde=[&](const Reeel& s) {
        auto q=K*W.constante(grenzen(s,W.bits));
        auto B=(X*q-Y)/wortel(1+q*q);
        return (R*H-W*l)*atan(q)+B*H;
    };
    auto g=(waarde(b.s0)-waarde(b.s1))*zin*kegelfactor(a,z)/(6*H*H);
    return g.c[0];
}

} // namespace

algebra::inhoud::Grenzen flux(const Torus& a,const Randen& randen,Bit bits,
                               std::optional<Geheel> correctie) {
    controle(a);
    Bit doel=(std::max)(bits,Bit(48));
    for (int poging=0;poging<3;++poging) {
        TorusFlux reken(a,doel+64+norm1(drie(a.as)).bits());
        if (auto resultaat=reken.bereken(randen,doel,correctie)) return *resultaat;
        doel*=2;
    }
    throw std::domain_error("hoekoppervlakte onbeslist, geef de gehele toruscorrectie op");
}

algebra::inhoud::Grenzen flux(const Kegel& a,const Randen& randen,Bit bits) {
    controle(a);
    if (nulflux(a)) {
        for (const auto& g:randen) controle(g);
        return {};
    }
    const Bit doel=(std::max)(bits,Bit(48)),p=doel+64;
    const Drie C=drie(a.p),n=drie(a.as);
    const Geheel R=a.onder,H=a.hoogte,l=Geheel(a.boven)-R,M=(std::max)(a.boven,a.onder);
    const auto nulrij=nul(p),W=projectie(nulrij,C,n);
    const Geheel maxflux=(R*H+norm1(C)*(absoluut(l)+H))*M;
    Bijdrage som;
    for (auto g:randen) {
        controle(g);
        const auto& b=*g.boog;
        if (b.torusrand) {
            som[0]=som[0]+parallelboog(torusdeel(g),a,W)*g.richting;
            continue;
        }
        if (!b.hoogte) continue;  // beschrijvende, dθ = 0
        auto X=projectie(nulrij,C,b.basis),Y=projectie(nulrij,C,kruis(n,b.basis));
        auto deelvlak=integraal(begin(g),eind(g),doel,p,{maxflux,0},nullptr,
            [&](const Reeks& t,const Reeks&) -> Integrand {
                auto z=b.hoogte(t),D=1+t*t;
                auto B=(kies(t,X)*(1-t*t)+kies(t,Y)*t*2)/D;
                auto G=(R*H-kies(t,W)*l+B*H)*kegelfactor(a,z)/(6*H*H);
                return {-2*G/D,t.constante(0)};
            });
        tel(som,deelvlak,g.richting);
    }
    return interval(som[0],p);
}

algebra::inhoud::Grenzen kaartflux(const Torus& a,const std::vector<Rand>& randen,
                                    Bit bits,Vector basis,bool achter) {
    controle(a);
    // Eén gelijkvormigheid maakt beide stralen én het centrum geheel.
    const Geheel d=a.R.n/ggd(a.R.n,a.r.n)*a.r.n;
    auto m=mantel(algebra::torus(a.p,a.as,2,1),basis);
    m.achter=achter;
    m.R=a.R.t*(d/a.R.n);
    m.r=a.r.t*(d/a.r.n);
    for (auto& x:m.centrum) x=x*d;
    return algebra::inhoud::flux(m,randen,bits)/(d*d*d);
}

algebra::inhoud::Grenzen kaartflux(const Kegel& a,const std::vector<Rand>& randen,
                                    Bit bits,Vector basis) {
    controle(a);
    if (nulflux(a)) return {};
    auto m=mantel(algebra::cilinder(a.p,a.as,1),basis);
    m.R=a.onder; m.r=a.boven; m.h=a.hoogte;
    return algebra::inhoud::flux(m,randen,bits);
}
} // namespace omwenteling
