// Snijkrommen van twee natuurlijke kwadrieken volgens de meetkundige indeling van Miller.
#include "miller.h"
#include "ruimte.h"
#include <algorithm>
#include <stdexcept>

namespace algebra {
namespace {

using Z3 = std::array<Geheel,3>;
using P3 = std::array<Poly,3>;

Z3 geheel(const Vector& v) { return {v[0],v[1],v[2]}; }
Z3 verschil(const Z3& u, const Z3& v) { return {u[0]-v[0],u[1]-v[1],u[2]-v[2]}; }
Geheel in(const Z3& u, const Z3& v) { return u[0]*v[0]+u[1]*v[1]+u[2]*v[2]; }
Z3 kruis(const Z3& u, const Z3& v) {
    return {u[1]*v[2]-u[2]*v[1],u[2]*v[0]-u[0]*v[2],u[0]*v[1]-u[1]*v[0]};
}
bool nul(const Z3& u) { return !u[0].teken() && !u[1].teken() && !u[2].teken(); }
Z3 kort(const Z3& v) {
    const auto g = ggd(v[0],ggd(v[1],v[2]));
    return {v[0]/g,v[1]/g,v[2]/g};
}
Z3 loodrecht(const Z3& n) {
    if (!n[0].teken() && !n[1].teken()) return {1,0,0};
    return kort({-n[1],n[0],0});
}

// p(t)+q(t) rho met rho²=T(t), rho positief. In een vlak is q altijd nul.
struct Vorm {
    Poly p,q;
    bool nul() const { return p.graad()<0 && q.graad()<0; }
};
Vorm operator+(const Vorm& a,const Vorm& b) { return {a.p+b.p,a.q+b.q}; }
Vorm operator-(const Vorm& a,const Vorm& b) { return {a.p-b.p,a.q-b.q}; }
Vorm operator*(const Poly& p,const Vorm& a) { return {p*a.p,p*a.q}; }
Vorm maal(const Vorm& a,const Vorm& b,const Poly& T) {
    return {a.p*b.p+T*a.q*b.q,a.p*b.q+a.q*b.p};
}
int zin(const Vorm& f,const Poly& T,const Reeel& t) {
    int a = teken(f.p,t), b = teken(f.q,t);
    if (!b || a==b) return a;
    if (!a) return b;
    return a*teken(f.p*f.p-T*f.q*f.q,t);
}
Poly norm(const Vorm& f,const Poly& T) {
    if (f.q.graad()<0) return f.p;
    if (f.p.graad()<0) return f.q;
    return f.p*f.p-T*f.q*f.q;
}

struct Kaart {
    // P(t,s)=(U(t)+s V(t))/H(t), H>0. Tweede drager geeft A s²+B s+C=0.
    std::array<Vorm,3> U,V;
    Poly H,T,projectie;
    Vorm A,B,C,D;

    void vul(const Drager& d, const Poly& factor) {
        const auto n = geheel(d.as);
        Vorm u{},v{};
        for (int i=0;i<3;++i) {
            const auto x = U[i]-Vorm{Geheel(d.p[i])*H,{}};
            u = u+n[i]*x;
            v = v+n[i]*V[i];
            A = A+maal(V[i],V[i],T);
            B = B+maal(x,V[i],T);
            C = C+maal(x,x,T);
        }
        if (d.soort==Soort::vlak) {
            A = {};
            B = v;
            C = u-Vorm{d.d*H,{}};
        } else {
            Geheel l(1),m(0);
            if (d.soort==Soort::cilinder) { l = in(n,n); m = 1; }
            if (d.soort==Soort::kegel) { l = in(n,n)*d.tan2.n; m = d.tan2.t+d.tan2.n; }
            A = l*A-m*maal(v,v,T);
            B = Poly(2)*(l*B-m*maal(u,v,T));
            C = l*C-m*maal(u,u,T)-Vorm{(l*d.r*d.r)*(H*H),{}};
            // Elke term bevat |u+t v|², ook de producten van twee rho's.
            if (factor.graad()>0) {
                for (auto k : {&A,&B,&C}) {
                    k->p = deel_exact(k->p,factor);
                    k->q = deel_exact(k->q,factor);
                }
            }
        }
        D = maal(B,B,T)-Poly(4)*maal(A,C,T);
        // Bij een cilinder heeft A factor Y, bij een kegel C. In beide
        // gevallen heeft B de vorm b Y + c rho met rho² = l Y.
        // Y is strikt positief. Na schrappen heeft de norm graad <= 4.
        if (factor.graad()>0) {
            D.p = deel_exact(D.p,factor);
            D.q = deel_exact(D.q,factor);
        }
    }

    std::vector<int> takken(const Reeel& t) const {
        if (!zin(A,T,t)) {
            if (int b = zin(B,T,t)) return {b};
            if (zin(C,T,t)) return {};
            return {2};
        }
        int d = zin(D,T,t);
        if (d>0) return {-1,1};
        if (d<0) return {};
        return {0};
    }
};

int voorkeur(Soort s) {
    if (s==Soort::cilinder) return 0;
    if (s==Soort::kegel) return 1;
    if (s==Soort::vlak) return 2;
    if (s==Soort::bol) return 3;
    throw std::invalid_argument("Miller vraagt natuurlijke kwadrieken");
}

} // namespace

struct MillerData {
    Drager a,b;
    MillerType type = MillerType::algemeen;
    std::vector<Kaart> kaarten;
    bool rond;
    std::shared_ptr<const Definitie> bron;

    MillerData(Drager x,Drager y) : a(std::move(x)), b(std::move(y)) {
        if (voorkeur(a.soort)>voorkeur(b.soort)) std::swap(a,b);
        // De kleinste straal beperkt het aantal keerpunten.
        if (b.soort==Soort::cilinder && a.r>b.r) std::swap(a,b);
        bron = std::make_shared<Definitie>(Definitie{{a,b},{}});
        rond = a.soort==Soort::cilinder || a.soort==Soort::kegel;
        if (rond) omloop();
        else vlakke_kaart();
    }

    void vlakke_kaart() {
        const auto p = geheel(a.p), q = geheel(b.p);
        auto n = geheel(a.as);
        auto d = a.d;
        if (a.soort==Soort::bol) {
            // Het verschil van de twee bollen levert het machtsvlak.
            n = verschil(q,p);
            if (nul(n)) {
                type = a.r==b.r ? MillerType::samen : MillerType::leeg;
                return;
            }
            for (auto& i:n) i = 2*i;
            d = in(q,q)-in(p,p)+Geheel(a.r)*a.r-Geheel(b.r)*b.r;
        }
        auto h = in(n,n);
        auto e = d-in(q,n);
        auto u = loodrecht(n);
        if (b.soort==Soort::vlak) {
            auto m = geheel(b.as);
            u = kruis(n,m);
            if (nul(u)) {
                type = vergelijk(d*in(n,m),b.d*h) ? MillerType::leeg : MillerType::samen;
                return;
            }
            u = kort(u);
            type = MillerType::rechte;
        } else {
            type = MillerType::cirkelvlak;
            if (vergelijk(e*e,h*b.r*b.r)>0) { type = MillerType::leeg; return; }
        }
        auto v = kort(kruis(n,u));
        Kaart k;
        k.H = h;
        for (int i=0;i<3;++i) {
            k.U[i].p = (q[i]*h+n[i]*e)+(h*u[i])*Poly::x();
            k.V[i].p = h*v[i];
        }
        k.vul(b,1);
        kaarten.push_back(std::move(k));
    }

    void omloop() {
        const bool cil = a.soort==Soort::cilinder;
        const auto p = geheel(a.p), q = geheel(b.p);
        const auto n = kort(geheel(a.as)), m = geheel(b.as);
        const auto asnormaal = kruis(n,m), verschilpunten = verschil(p,q);
        const bool parallel = nul(asnormaal);
        const bool coaxiaal = parallel && nul(kruis(n,verschilpunten));
        if (b.soort==Soort::vlak) type = MillerType::vlakke_snede;
        else if (b.soort==Soort::cilinder && parallel) {
            type = MillerType::parallelle_cilinders;
            if (coaxiaal) {
                type = a.r==b.r ? MillerType::samen : MillerType::leeg;
                return;
            }
        } else if (b.soort==Soort::cilinder && a.r==b.r && !in(verschilpunten,asnormaal).teken()) {
            type = MillerType::twee_ellipsen;
        } else if (!cil && b.soort==Soort::kegel && nul(verschilpunten)) {
            if (parallel && !vergelijk(a.tan2,b.tan2)) { type = MillerType::samen; return; }
            type = MillerType::gemeenschappelijke_top;
        } else if (coaxiaal) type = MillerType::omwenteling;

        Z3 u = loodrecht(n), v = kort(kruis(n,u));
        const Geheel l = cil ? Geheel(a.r)*a.r : in(n,n)*a.tan2.t*a.tan2.n;
        for (int j=0;j<4;++j) {
            Kaart k;
            const auto Y = Poly(in(u,u))+in(v,v)*(Poly::x()*Poly::x());
            k.T = l*Y;
            k.H = cil ? Y : a.tan2.n*Y;
            for (int i=0;i<3;++i) {
                Poly w = u[i]+v[i]*Poly::x();
                k.U[i].p = p[i]*k.H;
                k.V[i].p = n[i]*k.H;
                (cil ? k.U[i] : k.V[i]).q = w;
                if (type==MillerType::twee_ellipsen) k.projectie = k.projectie+m[i]*w;
            }
            k.vul(b,Y);
            kaarten.push_back(std::move(k));
            // Het einde van deze kaart is het begin van de volgende.
            std::swap(u,v);
            for (auto& z:v) z = -z;
        }
    }

    const Kaart& kies(int i,const Reeel& t) const {
        if (i<0 || i>=int(kaarten.size()) ||
            (rond && (vergelijk(t,Reeel(-1))<0 || vergelijk(t,Reeel(1))>0)))
            throw std::out_of_range("buiten Miller-kaart");
        return kaarten[i];
    }
};

Miller::Miller(Drager a, Drager b)
    : data_(std::make_shared<MillerData>(std::move(a),std::move(b))) {}
MillerType Miller::type() const { return data_->type; }
const Drager& Miller::eerste() const { return data_->a; }
const Drager& Miller::tweede() const { return data_->b; }
int Miller::kaarten() const { return int(data_->kaarten.size()); }

std::optional<Punt> Miller::top() const {
    if (kaarten() && eerste().soort==Soort::kegel && data_->kaarten[0].C.nul())
        return Punt(Reeel(0),{eerste().p[0],eerste().p[1],eerste().p[2]},1,data_->bron);
    return std::nullopt;
}

std::vector<int> Miller::takken(int i,const Reeel& t) const {
    if (!kaarten()) return {};
    return data_->kies(i,t).takken(t);
}

std::vector<Kritiek> Miller::kritiek() const {
    std::vector<Kritiek> uit;
    for (int i=0;i<kaarten();++i) {
        const auto& k = data_->kaarten[i];
        std::vector<Reeel> lijst;
        auto vind = [&](const Vorm& f) {
            if (f.nul()) return;
            for (const auto& t:isoleer(norm(f,k.T))) {
                if (data_->rond && (vergelijk(t,Reeel(-1))<0 || vergelijk(t,Reeel(1))>=0)) continue;
                // Na normeren kan de negatieve wortel schijnoplossingen geven.
                if (zin(f,k.T,t)) continue;
                auto it = std::lower_bound(lijst.begin(),lijst.end(),t,
                    [](const Reeel& a,const Reeel& b){ return vergelijk(a,b)<0; });
                if (it==lijst.end() || vergelijk(*it,t)) lijst.insert(it,t);
            }
        };
        if (!k.A.nul()) { vind(k.A); vind(k.D); }
        else if (!k.B.nul()) vind(k.B);
        else vind(k.C);
        for (const auto& t:lijst) {
            bool a = zin(k.A,k.T,t)!=0;
            bool lijn = !a && !zin(k.B,k.T,t) && !zin(k.C,k.T,t);
            uit.push_back({i,t,a && !zin(k.D,k.T,t),!a && (!k.A.nul() || !k.B.nul()),lijn});
        }
    }
    return uit;
}

std::vector<MillerBoog> Miller::bogen() const {
    const auto kritisch = kritiek();
    std::vector<MillerBoog> uit;
    for (int i=0;i<kaarten();++i) {
        std::optional<Reeel> links;
        if (data_->rond) links.emplace(-1);
        auto voeg_toe = [&](std::optional<Reeel> rechts) {
            Breuk midden;
            if (links && rechts) {
                if (!vergelijk(*links,*rechts)) return;
                while (vergelijk(links->hoog(),rechts->laag())>=0) {
                    links->verfijn();
                    rechts->verfijn();
                }
                midden = (links->hoog()+rechts->laag())/2;
            } else if (links) midden = links->hoog()+1;
            else if (rechts) midden = rechts->laag()-1;
            const auto& k = data_->kaarten[i];
            const Reeel t(midden);
            for (int tak:k.takken(t)) {
                // De wortel s=0 is dan voor alle t hetzelfde punt.
                if (eerste().soort==Soort::kegel && k.C.nul() && tak==zin(k.B,k.T,t)) continue;
                uit.push_back({i,tak,links,rechts});
            }
            links = std::move(rechts);
        };
        for (const auto& punt:kritisch) if (punt.kaart==i) voeg_toe(punt.t);
        voeg_toe(data_->rond ? std::optional<Reeel>(1) : std::nullopt);
    }
    return uit;
}

namespace {

Uitbreiding basis(const Kaart& k,const Reeel& t) {
    if (t.exact_rationaal()) {
        const auto& a = t.laag();
        const auto r = k.T[0]*a.n*a.n+k.T[2]*a.t*a.t;
        auto w = r.wortel_vloer();
        if (!vergelijk(w*w,r)) return {0,a.t,w,a.n};
        const auto x = Poly::x();
        return {isoleer(x*x-r).back(),a.t,x,a.n};
    }
    if (k.T.graad()<0) return {t,Poly::x(),0,1};
    // Op een kritieke parameter is rho vaak al een breuk in t.
    for (auto v:{&k.A,&k.B,&k.C,&k.D}) {
        if (teken(v->q,t) && !zin(*v,k.T,t))
            return {t,Poly::x()*v->q,-v->p,v->q};
    }
    return breid_uit(t,k.T);
}

// Op rationale monsters is y nul of de positieve wortel uit een geheel m.
// In het tweede geval volstaat voor w=√(a+b y) één expliciete kwartiek.
Uitbreiding tweede(const Reeel& y,const Poly& rad) {
    const auto& p = y.polynoom();
    const auto x = Poly::x();
    if (rad.graad()==0 && y.exact_rationaal()) {
        auto w = rad[0].wortel_vloer();
        if (!vergelijk(w*w,rad[0])) return {y,x,w,1};
        const auto& t = y.laag();
        return {isoleer(x*x-rad).back(),t.t,x*t.n,t.n};
    }
    if (p.graad()!=2 || p[1].teken() || vergelijk(p[2],1) || teken(x,y)<=0)
        return breid_uit(y,rad);
    auto m = -p[0], a = rad[0]+m*rad[2], b = rad[1];
    if (b.teken()) {
        auto z = x*x-a;
        auto lijst = isoleer(z*z-b*b*m);
        // b<0 geeft de kleinste van twee positieve wortels.
        auto& w = lijst[lijst.size()-(b.teken()<0 ? 2 : 1)];
        return {w,z,x*b,b};
    }
    if (!vergelijk(a,m)) return {y,x,x,1};
    auto w = a.wortel_vloer();
    if (!vergelijk(w*w,a)) return {y,x,w,1};
    // z=y+w is de grootste wortel. Dan is y-w=(m-a)/z.
    auto z = x*x-m-a;
    return {isoleer(z*z-Geheel(4)*m*a).back(),x*x+m-a,x*x+a-m,Poly(2)*x};
}

// Pseudoresten met dezelfde positieve schaal voor de hele rij.
void verklein(std::vector<Poly>& rij, const Poly& p) {
    int n = p.graad(), g = 0;
    for (const auto& a:rij) g = std::max(g,a.graad());
    for (;g>=n;--g) {
        std::vector<Geheel> verschoven(g-n);
        verschoven.insert(verschoven.end(),p.termen().begin(),p.termen().end());
        Poly q(std::move(verschoven));
        for (auto& f:rij) f = p[n]*f-f[g]*q;
    }
    Geheel deler;
    for (const auto& f:rij) for (const auto& c:f.termen()) {
        deler = ggd(deler,c);
        if (deler.bits()==1) return;
    }
    if (deler.teken()) for (auto& f:rij) f = deel_exact(f,deler);
}

// Vul t en rho in als rationale functies van hetzelfde algebraïsche getal.
// Een even gemeenschappelijke graad houdt ook het teken van 2As+B vast.
std::vector<Poly> invullen(const std::vector<Vorm>& vormen, const Uitbreiding& u) {
    int n = 0;
    for (const auto& z:vormen) n = std::max({n,z.p.graad(),1+z.q.graad()});
    n += n%2;
    std::vector<Poly> macht_t{1},macht_d{1};
    for (int i=0;i<n;++i) {
        macht_t.push_back(u.t*macht_t.back());
        macht_d.push_back(u.d*macht_d.back());
    }
    std::vector<Poly> rij;
    for (const auto& z:vormen) {
        Poly som;
        for (int i=0;i<=z.p.graad();++i)
            som = som+z.p[i]*macht_t[i]*macht_d[n-i];
        for (int i=0;i<=z.q.graad();++i)
            som = som+z.q[i]*macht_t[i]*macht_d[n-i-1]*u.w;
        rij.push_back(std::move(som));
    }
    verklein(rij,u.y.polynoom());
    return rij;
}

// Een hele beschrijvende kan een algebraïsche t én een onafhankelijke
// algebraïsche s hebben. Gebruik de basis y^i s^j met y de parameter
// waarin t en rho al zijn uitgedrukt. Hier is w in Uitbreiding gelijk aan s.
Uitbreiding voeg_samen(const Reeel& y,const Reeel& s) {
    const auto x = Poly::x();
    if (s.exact_rationaal()) return {y,x*s.laag().n,s.laag().t,s.laag().n};
    if (y.exact_rationaal()) return {s,y.laag().t,x*y.laag().n,y.laag().n};
    if (!vergelijk(y,s)) return {y,x,x,1};
    const auto& p = y.polynoom();
    const auto& q = s.polynoom();
    const int n = p.graad(), m = q.graad();
    detail::Ruimte r{{},detail::kgv(p[n],q[m])};
    for (auto& a:r.m) a = detail::Matrix(n*m,detail::Rij(n*m));
    for (int i=0;i<n;++i) for (int j=0;j<m;++j) {
        int k = i+n*j;
        if (i+1<n) r.m[0][k][k+1] = r.d;
        else for (int h=0;h<n;++h) r.m[0][k][h+n*j] = -p[h]*(r.d/p[n]);
        if (j+1<m) r.m[1][k][k+n] = r.d;
        else for (int h=0;h<m;++h) r.m[1][k][i+n*h] = -q[h]*(r.d/q[m]);
    }
    detail::Vorm v;
    Geheel k = 1;
    while (!detail::zet_om(r,k,v)) k += 1;
    for (const auto& z:isoleer(v.f)) {
        auto past = [&](const Poly& g,const Reeel& u) {
            return teken(g*u.laag().n-v.d*u.laag().t,z)>=0
                && teken(g*u.hoog().n-v.d*u.hoog().t,z)<=0;
        };
        if (past(v.p[0],y) && past(v.p[1],s)) return {z,v.p[0],v.p[1],v.d};
    }
    throw std::logic_error("geen gemeenschappelijke parameter op beschrijvende");
}

Punt maak_punt(const MillerData& paar,const Kaart& k,const Reeel& t,int tak,const Reeel& s) {
    auto u = basis(k,t);
    auto lijn = invullen({k.U[0],k.U[1],k.U[2],k.V[0],k.V[1],k.V[2],{k.H,{}}},u);
    if (tak==2) {
        auto v = voeg_samen(u.y,s);
        auto p = invullen({{lijn[0],lijn[3]},{lijn[1],lijn[4]},{lijn[2],lijn[5]},{lijn[6],{}}},v);
        return Punt(v.y,{p[0],p[1],p[2]},p[3],paar.bron);
    }
    Poly teller, noemer, rad;
    int teken_w = 0;
    const auto c = invullen({k.A,k.B,k.C},u);
    if (!teken(c[0],u.y)) { teller = -c[2]; noemer = c[1]; }
    else {
        teller = -c[1];
        noemer = Poly(2)*c[0];
        if (tak) {
            rad = c[1]*c[1]-Poly(4)*c[0]*c[2];
            teken_w = tak;
            // Bij gelijke cilinders wisselen de gesorteerde s-waarden
            // van ellips zodra de radiale projectie van teken verandert.
            if (paar.type==MillerType::twee_ellipsen) teken_w *= teken(k.projectie,t);
        }
    }
    std::vector<Vorm> punt;
    for (int i=0;i<3;++i)
        punt.push_back({lijn[i]*noemer+lijn[i+3]*teller,teken_w*lijn[i+3]});
    punt.push_back({lijn[6]*noemer,{}});
    auto v = teken_w ? tweede(u.y,rad) : Uitbreiding{u.y,Poly::x(),0,1};
    auto p = invullen(punt,v);
    return Punt(v.y,{p[0],p[1],p[2]},p[3],paar.bron);
}

} // namespace

MillerPunt Miller::punt(int kaart, Reeel t, int tak, Reeel s) const {
    const auto& k = data_->kies(kaart,t);
    auto waarden = k.takken(t);
    if (waarden.size()==1 && !waarden[0] && (tak==-1 || tak==1)) tak = 0;
    if (std::find(waarden.begin(),waarden.end(),tak)==waarden.end())
        throw std::invalid_argument("geen punt op de gevraagde Miller-tak");
    if (tak!=2 && teken(Poly::x(),s)) throw std::invalid_argument("s enkel bij een hele beschrijvende");
    auto p = maak_punt(*data_,k,t,tak,s);
    if (data_->rond && !vergelijk(t,Reeel(1))) {
        kaart = (kaart+1)%4;
        t = -1;
    }
    return {data_,kaart,std::move(t),tak,std::move(s),std::move(p)};
}

int vergelijk(const MillerPunt& a,const MillerPunt& b) {
    if (a.bron!=b.bron || (a.tak!=b.tak && (a.tak==2 || b.tak==2 || (a.tak && b.tak))))
        throw std::invalid_argument("verschillende Miller-takken");
    int s = a.kaart!=b.kaart ? (a.kaart<b.kaart ? -1 : 1) : volgorde(a.t,b.t);
    if (a.tak!=2) return s;
    if (s) throw std::invalid_argument("verschillende beschrijvenden");
    return volgorde(a.s,b.s);
}

} // namespace algebra
