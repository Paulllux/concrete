// Snijkrommen van een torus met een partnerdrager: kritieke vezels, takken en bogen in de azimutkaarten.
#include "flux.h"
#include "vezel.h"
#include <algorithm>
#include <stdexcept>

namespace omwenteling {
namespace {
using namespace detail;
using algebra::inhoud::Drie;
using algebra::Soort;
using algebra::teken;
using algebra::vergelijk;
using algebra::isoleer;

Drie drie(Vector a) { return {a[0],a[1],a[2]}; }
Drie om(const Drie& a) { return {-a[0],-a[1],-a[2]}; }
Geheel in(const Drie& a,const Drie& b) {
    return a[0]*b[0]+a[1]*b[1]+a[2]*b[2];
}
Drie verschil(Vector a,Vector b) {
    return {Geheel(a[0])-b[0],Geheel(a[1])-b[1],Geheel(a[2])-b[2]};
}
Drie kruis(const Drie& a,const Drie& b) {
    return {a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]};
}
Drie vereenvoudig(const Drie& a) {
    Geheel g=ggd(a[0],ggd(a[1],a[2]));
    return {a[0]/g,a[1]/g,a[2]/g};
}
Drie basis(const Drie& n) {
    if (!n[0].teken()) return {1,0,0};
    if (!n[1].teken()) return {0,1,0};
    if (!n[2].teken()) return {0,0,1};
    return vereenvoudig({-n[1],n[0],0});
}
int som(const Poly& a,const Poly& b,const Poly& y,const Reeel& x) {
    int i=teken(a,x),j=teken(b,x);
    return !i ? j : (!j || i==j) ? i : i*teken(a*a-y*b*b,x);
}
void normaliseer(std::vector<Poly>& rij,const Reeel& x) {
    // Dezelfde positieve schaal voor de hele rij. Zo blijven ook tekens behouden.
    int n=-1;
    for (auto& f:rij) n=std::max(n,f.graad());
    const auto& p=x.polynoom();
    for (;n>=p.graad();--n) {
        std::vector<Geheel> c(n-p.graad());
        c.insert(c.end(),p.termen().begin(),p.termen().end());
        Poly g(std::move(c));
        for (auto& f:rij) f=f*p[p.graad()]-g*f[n];
    }
    Geheel d;
    for (auto& f:rij) for (auto& a:f.termen()) {
        d=ggd(d,a);
        if (d.bits()==1) return;
    }
    if (d.teken()) for (auto& f:rij) f=deel_exact(f,d);
}

struct Kaart {
    Torus a;
    Drie n,u,v;
    Geheel N,U,V;
    int sector;
    bool achter;
    Poly D,Z,P; // X = p + (Z n + P (u+s v)/√Y)/D
    Biv A,B,Y,f; // oorspronkelijke toets A + B √Y, Y = U+V s²
    Biv norm_s,norm_t;
    Kaart(const Torus& ring,bool rug,int i,Drie e,Drie g)
      : a(ring),n(drie(a.as)),u(e),v(g),N(in(n,n)),U(in(u,u)),V(in(v,v)),sector(i),achter(rug) {
        const auto t=Poly::x();
        const auto d=achter ? N+t*t : 1+N*t*t;
        const auto c=achter ? t*t-N : 1-N*t*t;
        D=d*(a.R.n*a.r.n);
        Z=t*(a.r.t*a.R.n*(achter ? -2 : 2));
        P=d*(a.R.t*a.r.n)+c*(a.r.t*a.R.n);
        Y={U,0,V};
    }
    void vergelijking(const Drager& b) {
        auto m=b.soort==Soort::bol ? Drie{} : drie(b.as);
        if (b.soort==Soort::vlak) {
            A={P*in(m,u),P*in(m,v)};
            B={D*(in(m,drie(a.p))-b.d)+Z*in(m,n)};
        } else {
            auto h=verschil(a.p,b.p);
            auto K=b.soort==Soort::bol ? Geheel(1) : in(m,m);
            Poly l=D*(in(h,h)-Geheel(b.r)*b.r)*D+2*D*Z*in(h,n)+Z*Z*N+P*P;
            auto w=D*in(h,m)+Z*in(n,m);
            Biv j{in(u,m),in(v,m)};
            A=detail::min(maal(Y,{l*K-w*w}),maal(maal(j,j),{P*P}));
            B=maal({2*P},detail::min({D*in(u,h)*K,D*in(v,h)*K},maal(j,{w})));
            if (j[0].graad()<0 && j[1].graad()<0) {
                A=B;
                B={l*K-w*w};
            }
        }
        kort(A); kort(B);
        if (A.empty() || B.empty()) f=reduceer(A.empty() ? B : A);
        else {
            auto norm=detail::min(maal(A,A),maal(maal(B,B),Y));
            norm_s=ds(norm); norm_t=dt(norm);
            f=reduceer(std::move(norm));
        }
        if (f.empty()) throw std::logic_error("geen azimutvergelijking");
    }
    // Beide termen van de wortelvorm op één positieve schaal.
    std::pair<Poly,Poly> vorm(const Paar& p,const Biv& a0,const Biv& b0) const {
        int n0=0,m=std::max(int(a0.size())-1,int(b0.size()));
        for (auto l:{&a0,&b0}) for (auto& z:*l) n0=std::max(n0,z.graad());
        auto waarde=[&](const Biv& q,int graad) {
            Poly y,d=1;
            for (int j=graad;j>=0;--j) {
                y=y*p.S;
                if (j<int(q.size())) y=y+vul(q[j],p.T,p.D,n0)*d;
                d=d*p.E;
            }
            return y;
        };
        return {waarde(a0,m),waarde(b0,m-1)};
    }
    Poly rad(const Paar& p) const { return p.E*p.E*U+p.S*p.S*V; }
    bool geldig(const Paar& p) const {
        return teken_bij(f,A,p)*teken_bij(f,B,p)<=0;
    }
    int afgeleid(const Paar& p,bool langs_s) const {
        if (!A.empty() && !B.empty()) {
            int i=teken_bij(f,A,p);
            if (i) return i*teken_bij(f,langs_s ? norm_s : norm_t,p);
        }
        auto h=langs_s ? maal({2},maal(Y,ds(A))) : dt(A);
        auto j=langs_s ? detail::min(maal({2},maal(Y,ds(B))),maal({-1},maal(ds(Y),B))) : dt(B);
        int i=teken_bij(f,h,p),l=teken_bij(f,j,p);
        if (!i || !l || i==l) return i ? i : l;
        return i*teken_bij(f,detail::min(maal(h,h),maal(maal(j,j),Y)),p);
    }
    Vak bereik(const Paar& p,int bits) const {
        using namespace algebra::inhoud;
        if (bits<0) throw std::invalid_argument("negatieve precisie");
        for (size_t prec=size_t(bits)+48;;prec*=2) {
            Reeks rij{prec,{{}}};
            auto t=rij.constante(grenzen(p.t,prec)),s=rij.constante(grenzen(p.s,prec));
            auto d=achter ? N+t*t : 1+N*(t*t);
            auto c=achter ? t*t-N : 1-N*(t*t);
            auto klein=rij.constante(grenzen(a.r));
            auto z=klein*t*(achter ? -2 : 2)/d;
            auto r=(rij.constante(grenzen(a.R))+klein*c/d)/wortel(U+V*(s*s));
            Vak vak;
            auto den=Geheel(1).schuif(prec);
            bool klaar=true;
            for (int i=0;i<3;i++) {
                auto b=(a.p[i]+n[i]*z+r*(u[i]+s*v[i])).c[0];
                if (vergelijk((b.h-b.l).schuif(bits),den)>0) klaar=false;
                vak[i]={Breuk(b.l,den),Breuk(b.h,den)};
            }
            if (klaar) return vak;
        }
    }
    Punt punt(const Paar& p) const {
        auto d=vul(D,p.T,p.D,2),z=vul(Z,p.T,p.D,2),r=vul(P,p.T,p.D,2);
        std::vector<Poly> h{d,z,r*p.E,r*p.S};
        auto [aa,bb]=vorm(p,A,B);
        Reeel x=p.x;
        Poly w,g;
        if (teken(bb,x)) {
            w=-aa; g=bb;
        } else {
            auto ext=breid_uit(x,rad(p));
            int graad=0;
            for (auto& c:h) graad=std::max(graad,c.graad());
            for (auto& c:h) c=vul(c,ext.t,ext.d,graad);
            x=ext.y; w=ext.w; g=ext.d;
        }
        std::vector<Poly> xyz;
        for (int i=0;i<3;i++)
            xyz.push_back((h[0]*a.p[i]+h[1]*n[i])*w+(h[2]*u[i]+h[3]*v[i])*g);
        xyz.push_back(h[0]*w);
        normaliseer(xyz,x);
        return Punt(x,{xyz[0],xyz[1],xyz[2]},xyz[3]);
    }
    Punt expliciet(const Paar& p) const {
        // Waar beide worteltekens voldoen, geeft een lineaire term vaak
        // direct s in Q(t). Vermijd daar een uitbreiding van de veel grotere
        // eliminatieveelterm in s met alle nevenoplossingen.
        if (!p.t.exact_rationaal() && !p.s.exact_rationaal()) {
            for (auto g:{&B,&A}) if (g->size()==2) {
                int zin=teken((*g)[1],p.t);
                if (zin && !teken_bij(f,*g,p)) {
                    Paar r{p.t,p.s,p.t,Poly::x(),1,-(*g)[0]*zin,(*g)[1]*zin};
                    return punt(r);
                }
            }
        }
        return punt(verenig(f,p));
    }
    std::shared_ptr<TorusRand> rand(Reeel t0,Reeel t1,Reeel s0,Reeel s1,int rang) const {
        return std::make_shared<TorusRand>(TorusRand{u,v,sector,achter,t0,t1,s0,s1,f,rang,a});
    }
};

// Rationale scheidingen tussen de verschillende wortels op één kritieke vezel.
// Kies de proefvezel zo dichtbij dat geen wortel zo'n scheiding kan passeren.
std::vector<size_t> aansluitingen(const Biv& f,const std::vector<Paar>& rij,
                                  const Reeel& grens,const Breuk& midden,size_t aantal) {
    if (!aantal) return {};
    if (rij.empty()) throw std::logic_error("tak zonder eindpunt");
    if (rij.size()==1) return std::vector<size_t>(aantal,0);
    std::vector<Breuk> sneden;
    auto links=vergelijk(grens,Reeel(midden))<0;
    Reeel limiet(midden);
    for (size_t j=1;j<rij.size();++j) {
        auto s=tussen(rij[j-1].s,rij[j].s);
        sneden.push_back(s);
        for (auto& x:isoleer(vul_s(f,s))) {
            if (links ? vergelijk(grens,x)<0 && vergelijk(x,limiet)<0 :
                        vergelijk(x,grens)<0 && vergelijk(limiet,x)<0) limiet=x;
        }
    }
    auto q=links ? tussen(grens,limiet) : tussen(limiet,grens);
    auto proef=vezel(f,q);
    if (proef.size()!=aantal) throw std::logic_error("onvolledige projectie");
    std::vector<size_t> uit;
    size_t i=0;
    for (auto& p:proef) {
        while (i<sneden.size() && vergelijk(p.s,Reeel(sneden[i]))>0) ++i;
        uit.push_back(i);
    }
    return uit;
}

void voeg(std::vector<Reeel>& lijst,const Poly& p) {
    if (p.graad()<1) return;
    for (auto& x:isoleer(p)) {
        if (vergelijk(x,-1)<=0 || vergelijk(x,1)>=0) continue;
        auto it=std::lower_bound(lijst.begin(),lijst.end(),x,
            [](auto& a,const Reeel& b) {return vergelijk(a,b)<0;});
        if (it==lijst.end() || vergelijk(*it,x)) lijst.insert(it,x);
    }
}
std::vector<Reeel> projectie(const Biv& f) {
    std::vector<Reeel> lijst{-1,0,1};
    voeg(lijst,f.back());
    voeg(lijst,vul_s(f,-1));
    voeg(lijst,vul_s(f,1));
    auto d=resultant(f,ds(f));
    // Scheid factoren met verschillende multipliciteit. Dit beperkt de
    // graad van de eindpuntdefinities bij symmetrie en bij graadverlies.
    auto p=kwadraatvrij(d);
    while (p.graad()>0) {
        d=deel_exact(d,p);
        auto h=ggd(d,p);
        auto factor=deel_exact(p,h);
        // De wortels van de leidende coëfficiënt zijn al apart behandeld.
        voeg(lijst,deel_exact(factor,ggd(factor,f.back())));
        p=h;
    }
    return lijst;
}
struct Sleutel {
    bool achter;
    int sector;
    Reeel t,s;
};
struct Projectie {
    std::vector<Reeel> grenzen;
    std::vector<std::vector<Paar>> rijen,monsters;
    std::vector<std::vector<size_t>> links,rechts;
    explicit Projectie(const Biv& f) : grenzen(projectie(f)) {
        for (auto& t:grenzen) rijen.emplace_back(vezel(f,t));
        for (size_t i=1;i<grenzen.size();++i) {
            auto q=tussen(grenzen[i-1],grenzen[i]);
            auto& m=monsters.emplace_back(vezel(f,q));
            links.push_back(aansluitingen(f,rijen[i-1],grenzen[i-1],q,m.size()));
            rechts.push_back(aansluitingen(f,rijen[i],grenzen[i],q,m.size()));
        }
    }
};
struct Graaf {
    Snede uit;
    std::vector<Sleutel> sleutels;
    size_t punt(const std::shared_ptr<Kaart>& kaart,const Paar& p,bool singulier=false,bool keer=false,bool rand=false) {
        const auto& k=*kaart;
        Sleutel h{k.achter,k.sector,p.t,p.s};
        if (!vergelijk(h.s,1)) { h.s=-1; h.sector=(h.sector+1)%4; }
        if (!vergelijk(h.t,1)) { h.t=-1; h.achter=!h.achter; }
        for (size_t i=0;i<sleutels.size();++i) {
            const auto& q=sleutels[i];
            if (h.achter==q.achter && h.sector==q.sector &&
                !vergelijk(h.t,q.t) && !vergelijk(h.s,q.s)) {
                auto& kn=uit.knopen[i];
                kn.singulier|=singulier; kn.keerpunt|=keer; kn.rand|=rand;
                return i;
            }
        }
        sleutels.push_back(h);
        Eindpunt eind([kaart,p]{ return kaart->expliciet(p); },
                       [kaart,p](int bits){ return kaart->bereik(p,bits); });
        eind.torus=std::make_shared<TorusParameter>(TorusParameter{k.a,k.u,k.v,k.sector,k.achter,p.t,p.s});
        uit.knopen.push_back({std::move(eind),singulier,keer,rand});
        return sleutels.size()-1;
    }
    void cel(std::shared_ptr<Kaart> k,const Projectie& project) {
        const auto& grenzen=project.grenzen;
        const auto& rijen=project.rijen;
        const auto geen=size_t(-1);
        std::vector<std::vector<size_t>> ids;
        for (auto& rij:rijen) {
            auto& kolom=ids.emplace_back();
            for (auto& p:rij) {
                if (!k->geldig(p)) { kolom.push_back(geen); continue; }
                bool keer=!k->afgeleid(p,true);
                bool sing=keer && !k->afgeleid(p,false) && uit.type!=Type::raakcirkel;
                kolom.push_back(punt(k,p,sing,keer));
            }
        }
        for (size_t i=1;i<grenzen.size();++i) {
            auto lo=grenzen[i-1],hi=grenzen[i];
            auto& monster=project.monsters[i-1];
            if (monster.empty()) continue;
            auto& l=project.links[i-1];
            auto& h=project.rechts[i-1];
            for (size_t j=0;j<monster.size();++j) {
                auto& p=monster[j];
                if (!k->geldig(p) || vergelijk(p.s,1)==0) continue;
                auto a=ids[i-1][l[j]],b=ids[i][h[j]];
                if (a==geen || b==geen) throw std::logic_error("schijntak aan echt stuk");
                auto rand=k->rand(lo,hi,rijen[i-1][l[j]].s,rijen[i][h[j]].s,int(j));
                if (!vergelijk(rand->s0,rand->s1) && !vergelijk(p.s,rand->s0)) {
                    // Een vaste richting is een factor van elke coëfficiënt in t.
                    bool vast_s=true;
                    auto g=k->f;
                    while (!g.empty()) {
                        if (teken(vul_t(g,0),p.s)) { vast_s=false; break; }
                        g=dt(g);
                    }
                    if (vast_s) rand->f.clear();
                }
                auto maak=[k,j,lo,hi](const Breuk& x) {
                    if (vergelijk(Reeel(x),lo)<=0 || vergelijk(Reeel(x),hi)>=0)
                        throw std::out_of_range("buiten torusboog");
                    return k->punt(vezel(k->f,x).at(j));
                };
                int zin=k->afgeleid(p,true);
                uit.bogen.push_back({a,b,lo,hi,maak,k->sector+4*k->achter,int(j),
                                    zin ? zin : 1,{},k->u,rand,!zin});
            }
        }
    }
    void cirkel(const std::shared_ptr<Kaart>& k,const Reeel& t,int zin,bool op_rand) {
        auto a=punt(k,vast(t,-1),false,false,op_rand);
        auto b=punt(k,vast(t,1),false,false,op_rand);
        auto maak=[k,t](const Breuk& s) {
            if (vergelijk(s,-1)<=0 || vergelijk(s,1)>=0)
                throw std::out_of_range("buiten cirkelboog");
            return k->punt(vast(t,s));
        };
        uit.bogen.push_back({a,b,-1,1,maak,k->sector+4*k->achter,0,
                             zin ? zin : 1,{},k->u,k->rand(t,t,-1,1,0),!zin});
    }
};

bool coaxiaal(const Torus& a,const Partner& b) {
    auto d=std::get_if<Drager>(&b);
    if (!d) return true; // andere standen al afgewezen in klasse()
    auto n=drie(a.as);
    if (d->soort!=Soort::bol && in(kruis(n,drie(d->as)),kruis(n,drie(d->as))).teken())
        return false;
    auto h=kruis(n,verschil(a.p,d->p));
    return d->soort==Soort::vlak || !in(h,h).teken();
}
void parallellen(Graaf& g,const std::shared_ptr<Kaart>& k,const Partner& b) {
    const auto& a=k->a;
    const auto D=k->D,Z=k->Z,P=k->P;
    Poly f,j,axiaal;
    Geheel M=1,H=0;
    if (auto d=std::get_if<Drager>(&b)) {
        auto m=drie(d->as);
        if (d->soort==Soort::vlak) f=D*(in(m,drie(a.p))-d->d)+Z*in(k->n,m);
        else {
            auto h=verschil(a.p,d->p);
            f=P*P-D*D*(Geheel(d->r)*d->r);
            if (d->soort==Soort::bol) f=f+D*D*in(h,h)+2*Z*D*in(h,k->n)+Z*Z*k->N;
        }
    } else if (auto t=std::get_if<Torus>(&b)) {
        auto h=verschil(a.p,t->p);
        auto q=P*t->R.n-D*t->R.t;
        f=(q*q+(D*D*in(h,h)+2*Z*D*in(h,k->n)+Z*Z*k->N)*(t->R.n*t->R.n))*
             (t->r.n*t->r.n)-D*D*(t->r.t*t->r.t*t->R.n*t->R.n);
    } else {
        const auto& c=std::get<Kegel>(b);
        auto m=drie(c.as);
        M=in(m,m); H=c.hoogte;
        axiaal=D*in(verschil(a.p,c.p),m)+Z*in(k->n,m);
        f=-axiaal*(Geheel(c.boven)-c.onder);
        j=(P-D*c.onder)*H;
        auto w=M.wortel_vloer();
        if (!vergelijk(w*w,M)) { f=f+j*w; j=0; }
    }
    auto norm=j.graad()<0 ? f : f*f-j*j*M;
    if (norm.graad()<0) throw std::logic_error("samenvallende meridianen");
    for (auto& t:isoleer(norm)) {
        if (vergelijk(t,-1)<0 || vergelijk(t,1)>=0 || som(f,j,M,t)) continue;
        bool rand=false;
        if (H.teken()) {
            int l=teken(axiaal,t),u=som(axiaal,-D*H,M,t);
            if (l<0 || u>0) continue;
            rand=!l || !u;
        }
        int zin=-som(afgeleide(f),afgeleide(j),M,t);
        auto kaart=k;
        for (int i=0;i<4;i++) {
            g.cirkel(kaart,t,zin,rand);
            if (i<3) kaart=std::make_shared<Kaart>(a,k->achter,i+1,kaart->v,om(kaart->u));
        }
    }
}
} // namespace

Snede snij(const Torus& a,const Partner& b) {
    if (auto d=std::get_if<Drager>(&b); d && d->soort==Soort::torus)
        return snij(a,Torus{d->p,d->as,d->R,d->r});
    Graaf g;
    g.uit.type=klasse(a,b).type;
    if (g.uit.type==Type::leeg || g.uit.type==Type::samen || g.uit.type==Type::niet_ondersteund)
        return g.uit;
    auto n=drie(a.as),u=basis(n),v=vereenvoudig(kruis(n,u));
    bool coax=coaxiaal(a,b);
    for (int i=0;i<(coax?1:2);i++) {
        for (bool achter:{false,true}) {
            auto k=std::make_shared<Kaart>(a,achter,i,u,v);
            if (coax) parallellen(g,k,b);
            else {
                k->vergelijking(std::get<Drager>(b));
                if (k->f.size()<=1) continue;
                // De tegengestelde azimutkaart wisselt alleen het teken van
                // één term in de wortelvorm en heeft dezelfde projectie.
                Projectie project(k->f);
                g.cel(k,project);
                auto tegen=std::make_shared<Kaart>(a,achter,i+2,om(u),om(v));
                tegen->vergelijking(std::get<Drager>(b));
                g.cel(tegen,project);
            }
        }
        auto w=om(u); u=v; v=w;
    }
    verbind(g.uit);
    if (g.uit.knopen.empty()) throw std::logic_error("lege graaf bij niet-lege klasse");
    return std::move(g.uit);
}
} // namespace omwenteling
