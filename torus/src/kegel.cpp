// Eindige kegelmantel tegenover een partnerdrager: klassering, snijtakken en kritieke vezels.
#include "torus.h"
#include "filter.h"
#include <algorithm>
#include <optional>
#include <stdexcept>

namespace omwenteling {
namespace {
using algebra::Poly;
using algebra::vergelijk;
using algebra::teken;
using algebra::inhoud::Drie;
using algebra::inhoud::Reeks;
using algebra::Soort;

Drie drie(Vector a) { return {a[0],a[1],a[2]}; }
Geheel in(const Drie& a,const Drie& b) {
    return a[0]*b[0]+a[1]*b[1]+a[2]*b[2];
}
Drie kruis(const Drie& a,const Drie& b) {
    return {a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]};
}
Drie kort(const Drie& a) {
    auto d = ggd(a[0],ggd(a[1],a[2]));
    if (!d.teken()) throw std::invalid_argument("as nul");
    return {a[0]/d,a[1]/d,a[2]/d};
}
Drie dwars(const Drie& n) {
    auto N = in(n,n), d = N.wortel_vloer();
    if (!vergelijk(d*d,N)) {
        // Spiegeling in het vlak met normaal n +/- d e_z. Rationale basis.
        auto k = n[2]+(n[2].teken()<0 ? -d : d);
        return kort({N-n[0]*n[0]+n[2]*(k-n[2]),-n[0]*n[1],-n[0]*k});
    }
    if (!n[0].teken()) return {1,0,0};
    if (!n[1].teken()) return {0,1,0};
    if (!n[2].teken()) return {0,0,1};
    return kort({-n[1],n[0],0});
}
void controle(const Kegel& a) {
    if (a.as==Vector{} || a.hoogte<=0 || a.onder<0 || a.boven<0 || (!a.onder && !a.boven))
        throw std::invalid_argument("ongeldige kegel");
}
bool leeg(const Kegel& a,const Partner& b) {
    using namespace algebra::filter;
    using I=Interval;
    auto wortel=[](const Geheel& z) {
        I n(z);
        return I(neer(std::sqrt(n.l)),op(std::sqrt(n.h)));
    };
    auto straal=[&](const Kegel& k) {
        Geheel m=std::max(k.onder,k.boven);
        return wortel(m*m+Geheel(k.hoogte)*k.hoogte);
    };
    auto afstand=[&](Vector q) {
        return Drie{Geheel(a.p[0])-q[0],Geheel(a.p[1])-q[1],Geheel(a.p[2])-q[2]};
    };
    if (const auto* k=std::get_if<Kegel>(&b)) {
        auto d=afstand(k->p);
        return wortel(in(d,d)).l>(straal(a)+straal(*k)).h;
    }
    auto d=std::get_if<Drager>(&b);
    if (!d) return false;
    auto m=drie(d->as);
    if (d->soort==Soort::vlak) {
        auto n=drie(a.as),v=kruis(m,n);
        auto w=wortel(in(v,v));
        auto z=wortel(in(n,n))*I(in(m,drie(a.p))-d->d);
        auto y=z+I(in(m,n))*I(a.hoogte);
        auto r=w*I(a.onder),s=w*I(a.boven);
        return ((z-r).l>0 && (y-s).l>0) || ((z+r).h<0 && (y+s).h<0);
    }
    auto v=afstand(d->p);
    // Vergelijk de veilige omhullende bol met de straal van de partner.
    if (d->soort==Soort::bol)
        return wortel(in(v,v)).l>(I(d->r)+straal(a)).h ||
               (wortel(in(v,v))+straal(a)).h<I(d->r).l;
    if (d->soort==Soort::cilinder) {
        auto w=kruis(v,m);
        auto z=wortel(in(w,w)), l=wortel(in(m,m));
        return z.l>((I(d->r)+straal(a))*l).h || (z+straal(a)*l).h<(I(d->r)*l).l;
    }
    return false;
}

// Coëfficiënten in Q[t,√a,√b,√c]. Een bit kiest een positieve wortel.
// De as van de kegel, de dwarsbasis en de tweede as volstaan.
struct Vorm {
    std::array<Poly,8> c;
    Vorm() = default;
    explicit Vorm(Poly p,int i=0) { c[i]=std::move(p); }
    bool nul() const {
        for (const auto& p:c) if (p.graad()>=0) return false;
        return true;
    }
};
Vorm operator+(Vorm a,const Vorm& b) {
    for (int i=0;i<8;i++) if (b.c[i].graad()>=0) a.c[i]=a.c[i]+b.c[i];
    return a;
}
Vorm operator-(Vorm a,const Vorm& b) {
    for (int i=0;i<8;i++) if (b.c[i].graad()>=0) a.c[i]=a.c[i]-b.c[i];
    return a;
}
Vorm operator-(Vorm a) { return Vorm{}-a; }
Vorm operator*(Vorm a,const Geheel& z) {
    for (auto& p:a.c) if (p.graad()>=0) p=p*z;
    return a;
}
Vorm afgeleid(Vorm a) {
    for (auto& p:a.c) p=afgeleide(p);
    return a;
}
struct Factor { int i; Geheel d; }; // 1 / √N = √Z[i] / d
struct Veld {
    std::array<Geheel,8> Z{Geheel(1)};
    int n = 1;
    Factor wortel(const Drie& a) {
        auto N=in(a,a);
        for (int i=0;i<n;++i) {
            auto m=N*Z[i], d=m.wortel_vloer();
            if (!vergelijk(d*d,m)) return {i,d};
        }
        if (n>=8) throw std::logic_error("te veel onafhankelijke wortels");
        for (int i=0;i<n;++i) Z[n+i]=N*Z[i];
        n*=2;
        return {n/2,N};
    }
    Vorm maal(const Vorm& a,const Vorm& b) const {
        Vorm r;
        for (int i=0;i<n;++i) if (a.c[i].graad()>=0)
            for (int j=0;j<n;++j) if (b.c[j].graad()>=0)
                r.c[i^j]=r.c[i^j]+a.c[i]*b.c[j]*Z[i&j];
        return r;
    }
    Vorm kw(const Vorm& a) const { return maal(a,a); }
    static void splits(const Vorm& f,int m,Vorm& a,Vorm& b) {
        for (int i=0;i<m;++i) { a.c[i]=f.c[i]; b.c[i]=f.c[i+m]; }
    }
    Vorm norm(const Vorm& f,int m) const {
        Vorm a,b;
        splits(f,m,a,b);
        if (b.nul()) return a;
        if (a.nul()) return b;
        return kw(a)-kw(b)*Z[m];
    }
    // Horner over een uitwendig afgerond interval. Ook alle wortels van
    // de constante basisvectoren krijgen twee grenzen.
    int venster(const Vorm& f,double l,double h) const {
        using namespace algebra::filter;
        using I=Interval;
        if (!(l>=-2 && h<=2)) return 0;
        I x(l,h), r(0);
        for (int i=0;i<n;++i) {
            const auto& c=f.c[i];
            if (c.graad()<0) continue;
            I z(0);
            for (int j=c.graad();j>=0;--j) {
                if (c[j].bits()>700) return 0;
                z=z*x+I(c[j]);
            }
            if (i) {
                if (Z[i].bits()>500) return 0;
                I d(Z[i]);
                z=z*I(neer(std::sqrt(d.l)),op(std::sqrt(d.h)));
            }
            r=r+z;
        }
        return std::isfinite(r.l) && std::isfinite(r.h) ? r.teken() : 0;
    }
    bool vrij(const Vorm& f,double l,double h,int diepte) const {
        if (venster(f,l,h)) return true;
        if (!diepte) return false;
        double m=(l+h)*0.5;
        return vrij(f,l,m,diepte-1) && vrij(f,m,h,diepte-1);
    }
    int zin(const Vorm& f,const Reeel& t,int m=0) const {
        if (!m) {
            m=n;
            if (n>1) {
                auto [l,h]=t.benadering();
                if (int s=venster(f,algebra::filter::neer(l),algebra::filter::op(h))) return s;
            }
        }
        if (m==1) return teken(f.c[0],t);
        m/=2;
        Vorm a,b;
        splits(f,m,a,b);
        int x=zin(a,t,m), y=zin(b,t,m);
        if (!x || x==y) return y;
        if (!y) return x;
        return x*zin(kw(a)-kw(b)*Z[m],t,m);
    }
    Reeks reeks(const Vorm& f,const Reeks& t) const {
        auto r=t.constante(0);
        for (int i=0;i<n;++i) if (f.c[i].graad()>=0) {
            const auto& p=f.c[i];
            auto y=t.constante(p[p.graad()]);
            for (int j=p.graad()-1;j>=0;--j) y=y*t+p[j];
            r=r+(i ? y*wortelreeks(t,Z[i]) : y);
        }
        return r;
    }
    static Reeks wortelreeks(const Reeks& t,const Geheel& z) {
        return algebra::inhoud::wortel(t.constante(z));
    }
};

struct Vergelijking {
    Vorm A,B,C,D;
    bool nul() const { return A.nul() && B.nul() && C.nul(); }
    void vul(const Veld& v) { D=v.kw(B)-v.maal(A,C)*4; }
};
struct Lineair { Vorm b,c; }; // b λ + c >= 0
struct Kaart : Veld {
    Kegel k;
    Drie basis;
    Vorm H;
    std::array<Vorm,3> O,V; // X = (O + λ V)/H
    Vergelijking f;
    std::vector<Lineair> grenzen;

    Kaart(Kegel a,const Partner& partner,const Drie& u) : k(a),basis(u) {
        auto as=kort(drie(k.as)), v=kort(kruis(as,u));
        auto N=wortel(as), U=wortel(u), W=wortel(v);
        auto x=Poly::x(), h=1+x*x;
        H=Vorm(h*(N.d*U.d*W.d));
        const auto* b=std::get_if<Kegel>(&partner);
        const auto* d=std::get_if<Drager>(&partner);
        const auto p=b ? b->p : d->p;
        auto m=drie(b ? b->as : d->as);
        Vorm L,J;
        for (int i=0;i<3;i++) {
            auto e=Vorm((1-x*x)*(u[i]*N.d*W.d),U.i)+Vorm(x*(2*v[i]*N.d*U.d),W.i);
            O[i]=H*k.p[i]+e*k.onder;
            V[i]=Vorm(h*(as[i]*k.hoogte*U.d*W.d),N.i)+e*(Geheel(k.boven)-k.onder);
            auto z=O[i]-H*p[i];
            f.A=f.A+kw(V[i]);
            f.B=f.B+maal(z,V[i])*2;
            f.C=f.C+kw(z);
            L=L+z*m[i];
            J=J+V[i]*m[i];
        }
        if (b) {
            auto M=wortel(m);
            auto w=Vorm(1,M.i);
            auto c=maal(L,w), j=maal(J,w), q=H*(M.d*b->hoogte);
            grenzen={{j,c},{-j,q-c}};
            auto dr=Geheel(b->boven)-b->onder;
            auto y=c*dr+q*b->onder, z=j*dr;
            auto h2=Geheel(b->hoogte)*b->hoogte, s=M.d*M.d;
            f.A=(f.A*s-kw(j))*h2-kw(z);
            f.B=(f.B*s-maal(j,c)*2)*h2-maal(y,z)*2;
            f.C=(f.C*s-kw(c))*h2-kw(y);
        } else if (d->soort==Soort::vlak) {
            f={Vorm{},J,L-H*d->d,{}};
        } else {
            Geheel l(1),r(0);
            if (d->soort==Soort::cilinder) { l=in(m,m); r=1; }
            if (d->soort==Soort::kegel) { l=in(m,m)*d->tan2.n; r=d->tan2.t+d->tan2.n; }
            f.A=f.A*l-kw(J)*r;
            f.B=f.B*l-maal(L,J)*(2*r);
            f.C=(f.C-kw(H)*(Geheel(d->r)*d->r))*l-kw(L)*r;
        }
        f.vul(*this);
    }
    Reeks hoogte(const Reeks& t,int tak) const {
        auto b=reeks(f.B,t);
        if (f.A.nul()) return -reeks(f.C,t)*k.hoogte/b;
        auto teller=tak ? algebra::inhoud::wortel(reeks(f.D,t))*tak-b : -b;
        return teller*k.hoogte/(reeks(f.A,t)*2);
    }
    std::vector<Reeel> knippen() const {
        std::vector<Reeel> lijst{0};
        auto voeg=[&](Vorm p) {
            if (p.nul() || vrij(p,0,1,5)) return;
            auto q=p;
            for (int j=n/2;j;j/=2) q=norm(q,j);
            // De positieve kaartnoemer 1+t² kan na normering tot een
            // hoge macht voorkomen. Ook 0 en 1 zijn al kaartnaden.
            auto x=Poly::x(), g=x*(x-1)*(1+x*x);
            auto r=primitief(q.c[0]);
            for (;;) {
                auto d=ggd(r,g);
                if (d.graad()<1) break;
                r=deel_exact(r,d);
            }
            for (const auto& t:isoleer(r)) {
                if (vergelijk(t,Reeel(0))<=0 || vergelijk(t,Reeel(1))>=0) continue;
                if (n>2) t.verfijn(48);
                if (zin(p,t)) continue;
                auto i=std::lower_bound(lijst.begin(),lijst.end(),t,
                    [](const Reeel& a,const Reeel& b){ return vergelijk(a,b)<0; });
                if (i==lijst.end() || vergelijk(*i,t)) lijst.insert(i,t);
            }
        };
        voeg(f.A.nul() ? f.B : f.A);
        voeg(f.D); voeg(f.C); voeg(f.A+f.B+f.C);
        for (const auto& g:grenzen) {
            auto r=maal(f.A,kw(g.c))-maal(f.B,maal(g.b,g.c))+maal(f.C,kw(g.b));
            if (r.nul()) voeg(g.b);
            else voeg(r);
        }
        return lijst;
    }
};

// Eén straal. Een uitdrukking voor λ is (teller+tak √D)/noemer.
struct Oplossing {
    Vorm teller,noemer;
    int tak=0;
};
Oplossing getal(const Breuk& q) { return {Vorm(q.t),Vorm(q.n)}; }
struct Straal {
    const Kaart& k;
    Reeel t;
    Vergelijking f;
    int orde=0;
    std::vector<Oplossing> oplossingen;
    Straal(const Kaart& kaart,Reeel param) : k(kaart),t(std::move(param)),f(k.f) {
        // Schrap de grootste gemeenschappelijke macht van (t-t0). De rest
        // geeft alle aansluitingen op een hele beschrijvende.
        while (!zin(f.A) && !zin(f.B) && !zin(f.C)) {
            if (f.nul()) throw std::logic_error("samenvallende dragers niet afgehandeld");
            f={afgeleid(f.A),afgeleid(f.B),afgeleid(f.C),{}};
            ++orde;
        }
        if (orde) f.vul(k);
        if (!zin(f.A)) {
            if (zin(f.B)) oplossingen.push_back({-f.C,f.B,0});
        } else {
            int s=zin(f.D);
            if (s>=0) {
                oplossingen.push_back({-f.B,f.A*2,-s});
                if (s) oplossingen.push_back({-f.B,f.A*2,s});
            }
        }
    }
    int zin(const Vorm& a) const { return k.zin(a,t); }
    int tekenpaar(const Vorm& a,const Vorm& b) const {
        int x=zin(a), y=zin(b);
        if (!y) return x;
        if (!x || x==y) return y;
        return x*zin(k.kw(a)-k.maal(k.kw(b),f.D));
    }
    int cmp(const Oplossing& a,const Oplossing& b) const {
        return tekenpaar(k.maal(a.teller,b.noemer)-k.maal(b.teller,a.noemer),
                         b.noemer*a.tak-a.noemer*b.tak)*zin(a.noemer)*zin(b.noemer);
    }
    int toets(const Lineair& g,const Oplossing& a) const {
        return tekenpaar(k.maal(g.b,a.teller)+k.maal(g.c,a.noemer),g.b*a.tak)*zin(a.noemer);
    }
    bool binnen(const Oplossing& a,bool& rand,bool& top) const {
        int l=cmp(a,getal(0)), h=cmp(a,getal(1));
        if (l<0 || h>0) return false;
        rand=!l || !h;
        top=(!l && !k.k.onder) || (!h && !k.k.boven);
        for (const auto& g:k.grenzen) {
            int z=toets(g,a);
            if (z<0) return false;
            if (!z) rand=true;
        }
        return true;
    }
    int richting(const Oplossing& a) const {
        return a.tak ? a.tak : zin(f.A) ? 0 : zin(f.B);
    }
    Oplossing korter(const Oplossing& a) const {
        if (a.tak) {
            // Op een knipvlak ligt ten minste één wortel in het grondveld.
            // Gebruik de som van de wortels voor de andere.
            std::vector<Oplossing> kandidaten{getal(0),getal(1)};
            for (const auto& g:k.grenzen) if (zin(g.b)) kandidaten.push_back({-g.c,g.b});
            for (const auto& b:kandidaten) {
                if (!cmp(a,b)) return b;
                if (!cmp({a.teller,a.noemer,-a.tak},b))
                    return {-k.maal(f.B,b.noemer)-k.maal(f.A,b.teller),k.maal(f.A,b.noemer)};
            }
        }
        return a;
    }
    Punt punt(const Oplossing&,bool parameter=false) const;
    Vak bereik(const Oplossing& a,int bits) const {
        if (bits<0) throw std::invalid_argument("negatieve precisie");
        for (std::size_t p=std::size_t(bits)+48;;p*=2) {
            Reeks rij{p,std::vector<Reeks::Band>(1)};
            auto x=rij.constante(algebra::inhoud::grenzen(t,p));
            auto d=k.reeks(a.noemer,x), y=k.reeks(a.teller,x);
            if (a.tak) {
                auto w=k.reeks(f.D,x);
                if (w.c[0].l.teken()<0) continue;
                y=y+algebra::inhoud::wortel(w)*a.tak;
            }
            auto h=k.reeks(k.H,x)*d;
            if (h.c[0].l.teken()*h.c[0].h.teken()<=0) continue;
            Vak vak;
            bool goed=true;
            auto den=Geheel(1).schuif(p);
            for (int i=0;i<3;i++) {
                auto q=((k.reeks(k.O[i],x)*d+k.reeks(k.V[i],x)*y)/h).c[0];
                if (vergelijk((q.h-q.l).schuif(bits),den)>0) goed=false;
                vak[i]={Breuk(q.l,den),Breuk(q.h,den)};
            }
            if (goed) return vak;
        }
    }
};

// Exacte parameter voor de puntcoördinaten. Houd alle tellers op één
// noemer. In een kritieke t ligt √Z vaak al in het veld Q(t).
using Rij = std::vector<Poly>;
void reduceer(Rij& p,const Reeel& y) {
    const auto& g=y.polynoom();
    int n=g.graad(), m=-1;
    for (const auto& a:p) m=std::max(m,a.graad());
    for (;m>=n;--m) {
        std::vector<Geheel> c(m-n);
        c.insert(c.end(),g.termen().begin(),g.termen().end());
        Poly f(std::move(c));
        for (auto& a:p) a=a*g[n]-f*a[m];
    }
    Geheel d;
    for (const auto& a:p) for (const auto& z:a.termen()) {
        d=ggd(z,d);
        if (d.bits()==1) return;
    }
    if (d.teken()) for (auto& a:p) a=deel_exact(a,d);
}
int aantal(int i) { return (i&1)+((i>>1)&1)+((i>>2)&1); }
Rij vulin(const std::vector<Vorm>& p,const Rij& u,const Reeel& y) {
    int n=0;
    for (const auto& a:p) for (int i=0;i<8;i++)
        if (a.c[i].graad()>=0) n=std::max(n,a.c[i].graad()+aantal(i));
    Rij macht{1},d{1};
    for (int i=0;i<n;++i) {
        macht.push_back(macht.back()*u[0]);
        d.push_back(d.back()*u[1]);
    }
    Rij r;
    for (const auto& a:p) {
        Poly som;
        for (int i=0;i<8;i++) if (a.c[i].graad()>=0) {
            Poly z;
            for (int j=0;j<=a.c[i].graad();++j)
                z=z+macht[j]*d[n-j-aantal(i)]*a.c[i][j];
            for (int j=0;j<3;j++) if (i&(1<<j)) z=z*u[2+j];
            som=som+z;
        }
        r.push_back(std::move(som));
    }
    reduceer(r,y);
    return r;
}
Rij lift(const Rij& rij,const algebra::Uitbreiding& v) {
    std::vector<Vorm> p;
    for (const auto& f:rij) p.emplace_back(f);
    return vulin(p,{v.t,v.d},v.y);
}

// Als de waarde van de parameter zelf de worteltekens onderscheidt, levert
// de normreeks een rationale reconstructie. Zo blijft de graad bij een
// gewone azimut hoogstens 16, zonder de matrix van een extra uitbreiding.
std::optional<Punt> reconstrueer(const Veld& k,const Reeel& y,
                                std::vector<Vorm> p,Vorm q) {
    p.resize(4);
    p.push_back(std::move(q));
    for (int j=1;j<k.n;j*=2) {
        auto h=p.back();
        for (int m=k.n/2;m>j;m/=2) h=k.norm(h,m);
        auto w=-h.c[0],d=h.c[j];
        if (!teken(d,y)) return {};
        Rij rij;
        for (const auto& a:p) for (int i=0;i<k.n;i+=2*j)
            rij.push_back(a.c[i]*d+a.c[i+j]*w);
        reduceer(rij,y);
        auto it=rij.begin();
        for (auto& a:p) for (int i=0;i<k.n;i+=2*j) {
            a.c[i]=std::move(*it++);
            a.c[i+j]=Poly{};
        }
    }
    return Punt(y,{p[0].c[0],p[1].c[0],p[2].c[0]},p[3].c[0]);
}
Geheel invullen(const Poly& p,const Breuk& q,int graad) {
    Geheel y=p[graad],d=1;
    for (int i=graad-1;i>=0;--i) {
        d=d*q.n;
        y=y*q.t+d*p[i];
    }
    return y;
}
std::optional<Punt> via_hoogte(const Straal& s,const Oplossing& a) {
    const auto& k=s.k;
    const auto& t=s.t.laag();
    const auto& f=s.f;
    std::vector<Vorm> p(4);
    Vorm q;
    auto x=Poly::x();
    for (int i=0;i<k.n;++i) {
        q.c[i]=invullen(f.C.c[i],t,4)+x*invullen(f.B.c[i],t,4)+x*x*invullen(f.A.c[i],t,4);
        p[3].c[i]=invullen(k.H.c[i],t,2);
        for (int j=0;j<3;++j) p[j].c[i]=invullen(k.O[j].c[i],t,2)+x*invullen(k.V[j].c[i],t,2);
    }
    auto h=q;
    for (int j=k.n/2;j;j/=2) h=k.norm(h,j);
    for (const auto& y:isoleer(h.c[0])) {
        if (s.cmp(a,getal(y.laag()))>=0 && s.cmp(a,getal(y.hoog()))<=0)
            return reconstrueer(k,y,p,q);
    }
    throw std::logic_error("geen bijbehorende hoogte");
}
Punt Straal::punt(const Oplossing& a,bool parameter) const {
    if (t.exact_rationaal() && k.n>=4 && a.tak && !parameter) {
        if (auto v=via_hoogte(*this,a)) return *v;
    }
    std::vector<Vorm> p(8);
    for (int i=0;i<3;i++) {
        p[i]=k.maal(k.O[i],a.noemer)+k.maal(k.V[i],a.teller);
        p[4+i]=k.V[i]*a.tak;
    }
    p[3]=k.maal(k.H,a.noemer);
    if (parameter) {
        p[0]=a.teller; p[3]=a.noemer; p[4]=Vorm(a.tak);
        p[1]=p[2]=p[5]=p[6]=Vorm{};
    }
    if (a.tak) p[7]=f.D;
    p.emplace_back(1);
    Reeel y=t;
    Rij u{Poly::x(),1,0,0,0};
    if (t.exact_rationaal()) {
        u[0]=t.laag().t;
        u[1]=t.laag().n;
        y=0;
    }
    int nodig=0;
    for (const auto& q:p) for (int j=1;j<k.n;j++) if (q.c[j].graad()>=0) nodig|=j;
    std::vector<Vorm> relaties;
    if (nodig && !t.exact_rationaal()) {
        auto voeg=[&](const Vorm& q) {
            if (!q.nul() && !zin(q)) relaties.push_back(q);
        };
        voeg(k.f.A); voeg(k.f.B); voeg(k.f.C); voeg(k.f.A+k.f.B+k.f.C); voeg(k.f.D);
        for (const auto& g:k.grenzen) {
            voeg(g.b);
            voeg(k.maal(k.f.A,k.kw(g.c))-k.maal(k.f.B,k.maal(g.b,g.c))
                 +k.maal(k.f.C,k.kw(g.b)));
        }
        if (!a.tak)
            for (const auto& q:relaties) if (auto v=reconstrueer(k,y,p,q)) return *v;
    }
    for (int i=0;(1<<i)<k.n;++i) {
        int j=1<<i;
        if (!(nodig&j)) continue;
        bool gevonden=false;
        if (!t.exact_rationaal()) {
            for (auto q:relaties) {
                for (int m=k.n/2;m>j;m/=2) q=k.norm(q,m);
                Vorm b,c;
                Veld::splits(q,j,b,c);
                bool kan=true;
                for (int m=0;m<j;++m)
                    if ((m&~nodig) && (b.c[m].graad()>=0 || c.c[m].graad()>=0)) kan=false;
                if (!kan || !zin(c)) continue;
                auto z=vulin({b,c},u,y);
                auto w=-u[1]*z[0];
                for (auto& e:u) e=e*z[1];
                u[i+2]=w;
                gevonden=true;
                break;
            }
        }
        if (!gevonden) {
            auto v=breid_uit(y,k.Z[j]);
            y=v.y;
            u=lift(u,v);
            u[i+2]=u[1]*v.w;
            for (int m=0;m<5;++m) if (m!=i+2) u[m]=u[m]*v.d;
        }
        reduceer(u,y);
    }
    auto rij=vulin(p,u,y);
    if (a.tak) {
        auto v=breid_uit(y,rij[7]*rij[8]);
        int s=teken(rij[8],y);
        for (int i=0;i<4;i++) rij[i]=rij[i]*rij[8];
        rij.resize(7);
        reduceer(rij,y);
        y=v.y;
        rij=lift(rij,v);
        for (int i=0;i<3;i++)
            rij[i]=rij[i]*v.d+rij[i+4]*v.w*s;
        rij[3]=rij[3]*v.d;
        rij.resize(4);
        reduceer(rij,y);
    }
    return Punt(y,{rij[0],rij[1],rij[2]},rij[3]);
}

struct Overgang {
    Reeel t;
    std::shared_ptr<Kaart> kaart;
    int nummer;
    int links=1;
    std::vector<std::pair<int,std::size_t>> aansluitingen;
    std::size_t einde(int tak,bool van_links) const {
        int s=van_links ? links*tak : tak;
        for (auto [richting,id]:aansluitingen) if (!richting || richting==s) return id;
        throw std::logic_error("ontbrekend eindpunt op kegel");
    }
};

struct Bouwer {
    Snede uit;
    std::optional<std::size_t> top;
    std::vector<Overgang> kolom;

    void vul(Overgang& o) {
        auto k=o.kaart;
        Straal s(*k,o.t);
        o.links=(s.orde%2 ? -1 : 1);
        struct KnoopInfo { Oplossing a; std::size_t id; };
        std::vector<KnoopInfo> punten;
        auto invoer=[&](const Oplossing& a,bool wortel) {
            bool rand=false,apex=false;
            if (!s.binnen(a,rand,apex)) return;
            int r=s.richting(a);
            bool draai=wortel && !r && !s.f.D.nul();
            bool singulier=apex || (wortel && s.orde) || (draai && !s.zin(afgeleid(s.f.D)));
            auto it=std::lower_bound(punten.begin(),punten.end(),a,
                [&](const KnoopInfo& p,const Oplossing& b){ return s.cmp(p.a,b)<0; });
            std::size_t id;
            if (it!=punten.end() && !s.cmp(it->a,a)) id=it->id;
            else {
                if (apex && top) id=*top;
                else {
                    id=uit.knopen.size();
                    auto t=o.t;
                    Eindpunt p([k,t,a]{ Straal v(*k,t); return v.punt(v.korter(a)); },
                               [k,t,a](int bits){ return Straal(*k,t).bereik(a,bits); });
                    uit.knopen.push_back({std::move(p),singulier,draai,rand});
                    if (apex) top=id;
                }
                punten.insert(it,{a,id});
            }
            if (wortel) o.aansluitingen.push_back({r,id});
        };
        for (auto& a:s.oplossingen) invoer(a,true);
        if (!s.orde) return;
        invoer(getal(0),false);
        invoer(getal(1),false);
        for (const auto& g:k->grenzen) if (s.zin(g.b)) invoer({-g.c,g.b},false);
        for (std::size_t i=1;i<punten.size();++i) {
            auto lambda=[&](const KnoopInfo& p) {
                return coordinaat(s.punt(s.korter(p.a),true),0);
            };
            const auto t=o.t;
            auto lo=lambda(punten[i-1]), hi=lambda(punten[i]);
            auto m=tussen(lo,hi);
            int zin=s.zin(s.f.A*(m.t*m.t)+s.f.B*(m.t*m.n)+s.f.C*(m.n*m.n));
            auto monster=[k,t,lo,hi](const Breuk& q) {
                if (vergelijk(Reeel(q),lo)<=0 || vergelijk(Reeel(q),hi)>=0)
                    throw std::out_of_range("buiten beschrijvende");
                return Straal(*k,t).punt(getal(q));
            };
            uit.bogen.push_back({punten[i-1].id,punten[i].id,lo,hi,monster,
                                 o.nummer,2,zin,{},k->basis,{},s.orde>1});
        }
    }
    void voeg_bogen(const Overgang& l,const Overgang& r) {
        auto k=l.kaart;
        auto lo=l.t, hi=r.kaart==k ? r.t : Reeel(1);
        Straal s(*k,tussen(lo,hi));
        for (const auto& a:s.oplossingen) {
            bool rand=false,apex=false;
            if (!s.binnen(a,rand,apex) || apex) continue;
            int tak=s.richting(a);
            auto monster=[k,lo,hi,tak](const Breuk& q) {
                if (vergelijk(Reeel(q),lo)<=0 || vergelijk(Reeel(q),hi)>=0)
                    throw std::out_of_range("buiten kegelboog");
                Straal v(*k,q);
                for (const auto& w:v.oplossingen) if (v.richting(w)==tak) return v.punt(w);
                throw std::logic_error("tak niet teruggevonden");
            };
            auto hoogte=[k,tak](const Reeks& t) { return k->hoogte(t,tak); };
            uit.bogen.push_back({l.einde(tak,false),r.einde(tak,true),lo,hi,monster,l.nummer,
                                 tak,tak ? -tak : 1,hoogte,k->basis,{},!tak});
        }
    }
    // Samenvallende impliciete kegels. Het gemeenschappelijke hoogtebereik
    // is leeg, één parallelcirkel (of top) of een strook.
    bool samen(Kaart& k) {
        if (!k.f.nul()) return false;
        auto grenzen=k.grenzen;
        grenzen.push_back({k.H,{}});
        grenzen.push_back({-k.H,k.H});
        const Lineair* snede=nullptr;
        for (const auto& g:grenzen) {
            int d=k.zin(g.b,0);
            if (!d) continue;
            bool goed=true;
            for (const auto& h:grenzen)
                if (k.zin(k.maal(h.c,g.b)-k.maal(h.b,g.c),0)*d<0) goed=false;
            if (!goed) continue;
            if (snede && k.zin(k.maal(snede->c,g.b)-k.maal(snede->b,g.c),0)) {
                uit.type=Type::samen;
                return true;
            }
            snede=&g;
        }
        if (!snede) { uit.type=Type::leeg; return true; }
        // De dragers hebben overal dezelfde raakruimte. Houd op de
        // gemeenschappelijke eindcirkel de meervoudigheid zichtbaar.
        k.f={k.kw(snede->b),k.maal(snede->b,snede->c)*2,k.kw(snede->c),{}};
        k.f.vul(k);
        return false;
    }
    Snede bouw(const Kegel& a,const Partner& b) {
        auto n=kort(drie(a.as)), u=dwars(n);
        bool coax=true;
        for (int i=0;i<4;i++) {
            auto k=std::make_shared<Kaart>(a,b,u);
            if (samen(*k)) return uit;
            // De schaal H hangt enkel van 1+t² af. Een rotatiesymmetrische
            // snede heeft overal dezelfde oplossingen in λ.
            for (const auto* v:{&k->f.A,&k->f.B,&k->f.C}) {
                for (const auto& p:v->c) if (p.graad()>=0) {
                    auto y=1+Poly::x()*Poly::x();
                    auto proef=p[0]*(p.graad()==4 ? y*y : y);
                    if ((p-proef).graad()>=0) coax=false;
                }
            }
            for (const auto& t:k->knippen()) {
                kolom.push_back({t,k,i,1,{}});
                vul(kolom.back());
            }
            u=kort(kruis(n,u));
        }
        for (std::size_t i=0;i<kolom.size();i++) voeg_bogen(kolom[i],kolom[(i+1)%kolom.size()]);
        verbind(uit);
        if (uit.knopen.empty()) uit.type=Type::leeg;
        else if (uit.bogen.empty()) uit.type=uit.knopen.size()==1 ? Type::raakpunt : Type::raakpunten;
        else if (coax && !top) {
            if (uit.stukken.size()==1) uit.type=uit.bogen.front().tak ? Type::cirkel : Type::raakcirkel;
            if (uit.stukken.size()==2) uit.type=Type::twee_cirkels;
        }
        if (uit.type==Type::algemeen) {
            std::vector<std::size_t> graad(uit.knopen.size());
            bool raak=false;
            for (const auto& boog:uit.bogen) {
                ++graad[boog.van]; ++graad[boog.tot];
                raak|=boog.rakend;
            }
            auto knopen=std::count_if(graad.begin(),graad.end(),[](auto n0){ return n0>2; });
            if (knopen==1) uit.type=Type::knoop;
            else if (knopen==2) uit.type=Type::twee_knopen;
            else if (raak) uit.type=Type::raakgeval;
            else if (std::all_of(graad.begin(),graad.end(),[](auto n0){ return n0==2; }) &&
                     std::all_of(uit.stukken.begin(),uit.stukken.end(),[](const Stuk& s){ return s.gesloten; })) {
                if (uit.stukken.size()==1) uit.type=Type::een_lus;
                if (uit.stukken.size()==2) uit.type=Type::twee_lussen;
            }
        }
        return std::move(uit);
    }
};
} // namespace

Snede snij(const Kegel& a,const Partner& b) {
    controle(a);
    auto met_torus=[&](const Torus& t) {
        auto s=snij(t,a);
        for (auto& boog:s.bogen) if (!boog.rakend) boog.orientatie=-boog.orientatie;
        verbind(s);
        return s;
    };
    if (const auto* t=std::get_if<Torus>(&b)) return met_torus(*t);
    if (const auto* k=std::get_if<Kegel>(&b)) controle(*k);
    if (const auto* d=std::get_if<Drager>(&b); d && d->soort==Soort::torus)
        return met_torus(Torus{d->p,d->as,d->R,d->r});
    if (leeg(a,b)) return {Type::leeg,{},{},{}};
    return Bouwer{}.bouw(a,b);
}

Klasse klasse(const Kegel& a,const Partner& b) {
    controle(a);
    if (const auto* t=std::get_if<Torus>(&b)) return klasse(*t,a);
    if (const auto* k=std::get_if<Kegel>(&b)) controle(*k);
    if (const auto* d=std::get_if<Drager>(&b); d && d->soort==Soort::torus)
        return klasse(Torus{d->p,d->as,d->R,d->r},a);
    if (leeg(a,b)) return {Type::leeg,true};
    return {Bouwer{}.bouw(a,b).type,false};
}
} // namespace omwenteling
