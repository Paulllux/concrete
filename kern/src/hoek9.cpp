// Convexe veelvlakken uit halfruimten met afgeschuinde of afgeronde ribben en hoeken.
#include "model9.h"
#include "radicaal.h"
#include <map>
#include <numeric>
#include <set>

namespace wkern::bew {
namespace {

// Topologie met lineaire combinaties van wortels, ook na een verschuiving.
// Alleen de uitvoer en de integralen hebben een interval nodig.
using D=vrij::Radicaal;
using X=std::array<D,3>;
using Rij=std::vector<X>;
using Indices=std::vector<Id>;
using Paar=std::pair<Id,Id>;
D exact(const R& r) {
    eis(r.q.has_value(),"niet-rationale invoer voor veelvlak");
    return *r.q;
}
X exact(const P& p) { return {exact(p[0]),exact(p[1]),exact(p[2])}; }
R meetgetal(const D& d) {
    if (d.rationaal()) return R(d.breuk());
    return R(d.omsluit_som(R(0).i));
}
P meetpunt(const X& x) { return {meetgetal(x[0]),meetgetal(x[1]),meetgetal(x[2])}; }
X richting(int k) { X n{}; n[k]=1; return n; }
X operator+(const X& a,const X& b) { return {a[0]+b[0],a[1]+b[1],a[2]+b[2]}; }
X operator-(const X& a,const X& b) { return {a[0]-b[0],a[1]-b[1],a[2]-b[2]}; }
X operator*(const X& a,const D& d) { return {a[0]*d,a[1]*d,a[2]*d}; }
X operator/(const X& a,const D& d) { return {a[0]/d,a[1]/d,a[2]/d}; }
D in(const X& a,const X& b) { return a[0]*b[0]+a[1]*b[1]+a[2]*b[2]; }
X uit(const X& a,const X& b) {
    return {a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]};
}
bool nul(const X& a) { return !a[0].teken() && !a[1].teken() && !a[2].teken(); }
D lengte(const X& a) { return D::wortel(in(a,a).breuk()); }
D absd(const D& d) { return d.teken()<0 ? -d:d; }
bool nabij(const D& a,const D& b,const D& marge) { return vergelijk(absd(a-b),marge)<=0; }
D klein(const D& a,const D& b) { return vergelijk(a,b)<0?a:b; }
D groot(const D& a,const D& b) { return vergelijk(a,b)>0?a:b; }

struct Half {
    X n; D h; // n.X <= h
    D rest(const X& x) const { return in(n,x)-h; }
    Half keer() const { return {n*(-1),-h}; }
    Half schuif(D t) const { return {n,h+t*lengte(n)}; }
    Half vereenvoudig() const {
        // De wortelfactor van een gemeenschappelijke normaal verdwijnt.
        for (auto& a:n) if (a.teken()) {
            auto d=absd(a);
            return {n/d,h/d};
        }
        throw NietOndersteund("veelvlak zonder normaal");
    }
};

X snede(const Half& a,const Half& b,const Half& c) {
    auto u=uit(b.n,c.n);
    auto det=in(a.n,u);
    eis(det.teken()!=0,"geen uniek snijpunt tussen drie vlakken");
    return (u*a.h+uit(c.n,a.n)*b.h+uit(a.n,b.n)*c.h)/det;
}

struct Zijde {
    Half f;
    Indices lus;
};
struct Kant {
    Id a,b,i,j; // a -> b op i, b -> a op j
};
struct Lichaam {
    Rij p;
    std::vector<Zijde> z;
    std::vector<Kant> r;
    void sluit() {
        r.clear();
        std::map<Paar,Id> tabel;
        for (Id i=0;i<z.size();++i) {
            auto& v=z[i].lus;
            Id a=v.back();
            for (Id b:v) {
                auto k=tabel.emplace(std::minmax(a,b),Id(r.size()));
                if (k.second) r.push_back({a,b,i,geen});
                else {
                    auto& e=r[k.first->second];
                    eis(e.a==b && e.b==a && e.j==geen,"ongeldige kantvolgorde veelvlak");
                    e.j=i;
                }
                a=b;
            }
        }
        for (auto& e:r) eis(e.j!=geen,"open veelvlak");
        eis(!r.empty() && p.size()+z.size()==r.size()+2,"ontaard convex veelvlak");
    }

    // Convexe omhulling in de cyclische projectie loodrecht op as k.
    // Knopen uit verschillende drievlakssneden mogen precies samenvallen.
    void voeg(const Half& f,Indices v) {
        if (v.size()<3) return;
        int k=0;
        while (!f.n[k].teken()) ++k;
        int a=(k+1)%3,b=(k+2)%3;
        std::stable_sort(v.begin(),v.end(),[&](Id i,Id j) {
            if (int s=vergelijk(p[i][a],p[j][a])) return s<0;
            return vergelijk(p[i][b],p[j][b])<0;
        });
        Indices lus;
        auto deel=[&](std::size_t start,Id j) {
            while (lus.size()>=start+2) {
                auto& q=p[lus[lus.size()-2]];
                auto& u=p[lus.back()];
                auto& w=p[j];
                if (((u[a]-q[a])*(w[b]-q[b])-(u[b]-q[b])*(w[a]-q[a])).teken()>0) break;
                lus.pop_back();
            }
            lus.push_back(j);
        };
        for (Id j:v) deel(0,j);
        auto n=lus.size()-1;
        for (auto j=v.size()-1;j>0;--j) deel(n,v[j-1]);
        lus.pop_back();
        if (lus.size()<3) return;
        if (f.n[k].teken()<0) std::reverse(lus.begin(),lus.end());
        z.push_back({f,std::move(lus)});
    }

    // Snij uitsluitend de ribben met bewezen tegengestelde tekens.
    // Gebruik hun twee dragers, zodat de deler geen som van wortels
    // bevat, ook niet bij vier of meer vlakken door hetzelfde punt.
    void snij(const Half& f) {
        std::vector<int> s;
        bool binnen=false,buiten=false;
        for (auto& x:p) {
            int t=f.rest(x).teken();
            binnen|=t<0; buiten|=t>0;
            s.push_back(t);
        }
        if (!buiten) return;
        eis(binnen,"lege of lagere dimensie na vlakverschuiving");
        Lichaam q;
        Indices nummer(p.size(),geen);
        std::vector<Indices> nieuw(z.size()+1);
        for (Id i=0;i<p.size();++i) if (s[i]<=0) {
            nummer[i]=Id(q.p.size());
            if (!s[i]) nieuw.back().push_back(nummer[i]);
            q.p.push_back(p[i]);
        }
        for (Id i=0;i<z.size();++i)
            for (auto j:z[i].lus) if (s[j]<=0) nieuw[i].push_back(nummer[j]);
        for (auto& e:r) if (s[e.a]*s[e.b]<0) {
            Id j=Id(q.p.size());
            q.p.push_back(snede(f,z[e.i].f,z[e.j].f));
            nieuw[e.i].push_back(j); nieuw[e.j].push_back(j); nieuw.back().push_back(j);
        }
        for (Id i=0;i<z.size();++i) q.voeg(z[i].f,std::move(nieuw[i]));
        q.voeg(f,std::move(nieuw.back()));
        q.sluit();
        *this=std::move(q);
    }

    D maat() const {
        D d;
        for (int k=0;k<3;++k) {
            auto a=p.front()[k],b=a;
            for (auto& x:p) { a=klein(a,x[k]); b=groot(b,x[k]); }
            d=groot(d,b-a);
        }
        return d;
    }
    Id kies(const X& x) const {
        Id gevonden=geen;
        for (Id i=0;i<z.size();++i) {
            auto s=z[i].f.rest(x).teken();
            eis(s<=0,"vlakpunt buiten veelvlak");
            if (s) continue;
            eis(gevonden==geen,"vlakpunt op de rand");
            gevonden=i;
        }
        eis(gevonden!=geen,"vlakpunt niet op veelvlak");
        return gevonden;
    }
    Indices kies(const Op& o,const D& marge) const {
        Indices v;
        for (auto& rand:o.randen) {
            auto x=exact(rand[0]),y=exact(rand[1]);
            Id gevonden=geen;
            for (Id i=0;i<r.size();++i) {
                auto& e=r[i];
                auto& a=p[e.a]; auto& b=p[e.b];
                int k=0;
                for (;k<3;++k)
                    if (!nabij(klein(a[k],b[k]),klein(x[k],y[k]),marge) ||
                        !nabij(groot(a[k],b[k]),groot(x[k],y[k]),marge)) break;
                if (k!=3) continue;
                eis(gevonden==geen,"dubbelzinnige ribbe van veelvlak");
                gevonden=i;
            }
            eis(gevonden!=geen,"onbekende ribbe van huidig veelvlak");
            if (std::find(v.begin(),v.end(),gevonden)==v.end()) v.push_back(gevonden);
        }
        eis(!v.empty(),"lege ribbenselectie");
        return v;
    }
};

// Voor assen bij kwartslagen is de afbeelding exact een getekende permutatie.
bool kwartslag(const Op& o,int& k,int& aantal) {
    if (!o.draai) return true;
    auto a=exact(o.rotas);
    auto t=exact(o.graden).breuk()/Q(90);
    if (t.n.bits()!=1) return false;
    for (k=0;k<3;++k) if (a[k].teken()) {
        if (a[(k+1)%3].teken() || a[(k+2)%3].teken()) return false;
        aantal=(4+a[k].teken()*std::stoi((t.t%4).tekst()))%4;
        return true;
    }
    return false;
}

Lichaam grondvorm(const Op& o,int asdoos=2) {
    int k=0,m=0;
    eis(kwartslag(o,k,m),"geen asrechte draai van veelvlak");
    bool doos=o.vorm=="box";
    int w=doos ? asdoos:o.as;
    int a=(w+1)%3,b=(w+2)%3;
    if (a>b) std::swap(a,b);
    auto p=exact(o.hoek);
    auto d=exact(o.maten);
    auto h=doos ? d[w]:exact(o.lengte);
    eis(h.teken()>0,"niet-positieve hoogte veelvlak");
    Lichaam l;
    if (doos) {
        eis(d[a].teken()>0 && d[b].teken()>0,"ongeldige doos");
        auto u=richting(a)*d[a],v=richting(b)*d[b];
        l.p={p,p+u,p+u+v,p+v};
    } else {
        for (auto& uv:o.profiel) {
            p[a]=exact(uv[0]); p[b]=exact(uv[1]);
            l.p.push_back(p);
        }
        if (l.p.size()>1 && nul(l.p.back()-l.p.front())) l.p.pop_back();
    }
    Id n=Id(l.p.size());
    eis(n>=3,"onvolledig veelvlakprofiel");
    for (Id j=0;j<n;++j) l.p.push_back(l.p[j]+richting(w)*h);
    if (o.draai) for (auto& x:l.p) {
        x=x-exact(o.centrum);
        for (int i=0;i<m;++i) x=uit(richting(k),x)+richting(k)*x[k];
        x=x+exact(o.centrum)+exact(o.schuif);
    }
    auto voeg=[&](Indices v) {
        auto& x=l.p[v[0]];
        Half f{uit(l.p[v[1]]-x,l.p[v[2]]-x),{}};
        f.h=in(f.n,x);
        f=f.vereenvoudig();
        int zin=0;
        for (Id i=0;i<l.p.size();++i) {
            int t=f.rest(l.p[i]).teken();
            if (std::find(v.begin(),v.end(),i)!=v.end()) eis(!t,"krom prismavlak");
            else {
                eis(t && (!zin || t==zin),"niet strikt convex prismaprofiel");
                zin=t;
            }
        }
        if (zin>0) f=f.keer();
        l.voeg(f,std::move(v));
    };
    Indices v(n);
    std::iota(v.begin(),v.end(),Id(0)); voeg(v);
    std::iota(v.begin(),v.end(),n); voeg(v);
    for (Id j=0;j<n;++j) {
        auto t=(j+1)%n;
        voeg({j,t,t+n,j+n});
    }
    l.sluit();
    return l;
}

// Een grote gedraaide snijdoos kan een halfvlak met een afgeronde
// lichaamsdiagonaal voorstellen. Test de werkelijke rotatie van alle
// zes vlakken. Vervang alleen een actief vlak waarvan de getekende
// afstand op het hele huidige veelvlak binnen de modelmarge blijft.
void snijdoos(Lichaam& l,const Op& o,const D& marge) {
    auto u=een(o.rotas);
    auto a=o.graden*pi()/180;
    auto c=cos(a),s=sin(a);
    auto tol=meetgetal(marge);
    for (int k=0;k<3;++k) {
        eis(o.maten[k]>0,"niet-positieve snijdoos");
        auto e=as(k);
        auto v=e*c+kruis(u,e)*s+u*((1-c)*u[k]);
        for (int zin:{-1,1}) {
            auto n=v*zin;
            auto h=dot(n,o.centrum+o.schuif)+zin*(o.hoek[k]-o.centrum[k])+(zin>0?o.maten[k]:R(0));
            bool actief=false;
            for (auto& x:l.p) if (dot(n,meetpunt(x))>h) { actief=true; break; }
            if (!actief) continue;
            X diag{};
            for (int j=0;j<3;++j) {
                int t=teken(n[j]);
                eis(t!=0,"onbekende richting gedraaide snijdoos");
                diag[j]=t;
            }
            auto schaal=wortel(3);
            auto b=(h*schaal+R(Q(1,2))).i;
            auto geheel=b.c[0].l.rechts_vloer(b.bits);
            Half f{diag,geheel};
            for (auto& x:l.p) {
                auto fout=dot(n,meetpunt(x))-h-meetgetal(f.rest(x))/schaal;
                eis(-tol<=fout && fout<=tol,"gedraaide snijdoos buiten modelmarge");
            }
            l.snij(f);
        }
    }
}

Half afschuinvlak(const Half& a,const Half& b,D d1,D d2,const Op& o) {
    // De afstand op vlak a heeft projectie d1*sin(gamma) op de
    // eenheidsnormaal van b. Gamma is de buitenhoek.
    D u=lengte(a.n),v=lengte(b.n),w=lengte(uit(a.n,b.n));
    if (o.met_hoek) {
        D t;
        if (o.hoekgraden==30) t=D::wortel(Q(1,3));
        else if (o.hoekgraden==45) t=1;
        else if (o.hoekgraden==60) t=D::wortel(3);
        else throw NietOndersteund("afschuinhoek zonder kwadratische tangens");
        d2=d1*t*u*v/(w-in(a.n,b.n)*t);
    }
    eis(d1.teken()>0 && d2.teken()>0,"ongeldige afschuinafstand");
    D p=d1*v,q=d2*u;
    return Half{a.n*p+b.n*q,a.h*p+b.h*q-d1*d2*w}.vereenvoudig();
}

void afschuin(Lichaam& l,const Op& o,const Indices& keuze) {
    std::set<Id> ref;
    for (auto& p:o.punten) ref.insert(l.kies(exact(p)));
    std::vector<Half> sneden;
    // Per hoekpunt de gekozen ribben gegroepeerd naar incident zijvlak.
    std::vector<std::map<Id,Indices>> incident(l.p.size());
    std::vector<unsigned> graad(l.p.size());
    for (auto& e:l.r) { ++graad[e.a]; ++graad[e.b]; }
    for (auto j:keuze) {
        auto e=l.r[j];
        if (!ref.empty()) {
            eis(ref.count(e.i)+ref.count(e.j)==1,"geen uniek referentievlak bij afschuining");
            if (ref.count(e.j)) std::swap(e.i,e.j);
        } else eis(!o.met_hoek && o.d==o.d2,"referentievlak ontbreekt");
        auto f=afschuinvlak(l.z[e.i].f,l.z[e.j].f,exact(o.d),exact(o.d2),o);
        for (Id i=0;i<l.p.size();++i)
            if (i!=e.a && i!=e.b) eis(f.rest(l.p[i]).teken()<=0,"afschuining voorbij ander hoekpunt");
        for (auto i:{e.a,e.b})
            for (auto k:{e.i,e.j}) incident[i][k].push_back(Id(sneden.size()));
        sneden.push_back(std::move(f));
    }
    for (Id i=0;i<l.p.size();++i) {
        if (incident[i].size()!=graad[i]) continue;
        Rij ring;
        for (auto& [k,r]:incident[i]) if (r.size()==2)
            ring.push_back(snede(l.z[k].f,sneden[r[0]],sneden[r[1]]));
        // Alleen een volledig gekozen waaier in deze stap krijgt een kap.
        if (ring.size()!=graad[i]) continue;
        auto n=uit(ring[1]-ring[0],ring[2]-ring[0]);
        auto f=Half{n,in(n,ring[0])}.vereenvoudig();
        if (f.rest(l.p[i]).teken()<0) f=f.keer();
        eis(f.rest(l.p[i]).teken()>0,"ontaard afschuinhoekvlak");
        for (auto& p:ring) {
            eis(!f.rest(p).teken(),"niet-coplanaire hoekkap");
            for (auto& v:l.z) eis(v.f.rest(p).teken()<=0,"afschuinhoek voorbij het zijvlak");
        }
        for (Id j=0;j<l.p.size();++j)
            if (i!=j) eis(f.rest(l.p[j]).teken()<=0,"hoekkap voorbij ander hoekpunt");
        sneden.push_back(std::move(f));
    }
    // Strikte overlapping van twee gelijktijdige afschuiningen kan een
    // hele drager opslokken. Een raaklijn of raakpunt mag wel blijven.
    std::vector<Half> dragers;
    for (auto& z:l.z) dragers.push_back(z.f);
    for (auto& f:sneden) l.snij(f);
    dragers.insert(dragers.end(),sneden.begin(),sneden.end());
    for (auto& f:dragers)
        eis(std::any_of(l.p.begin(),l.p.end(),[&](auto& x){return !f.rest(x).teken();}),
            "overlappende afschuiningen voorbij een vlak");
}

struct Maten { R v,a; };
Maten maten(const Lichaam& l) {
    D v,a;
    for (auto& z:l.z) {
        X som{};
        auto i=z.lus.back();
        for (auto j:z.lus) { som=som+uit(l.p[i],l.p[j]); i=j; }
        a=a+in(som,z.f.n)/lengte(z.f.n);
        v=v+in(som,l.p[i]);
    }
    return {meetgetal(v/6),meetgetal(a/2)};
}
Lus contour(const Lichaam& l,const Zijde& z,const P& d={}) {
    Lus lus;
    for (auto i:z.lus) lus.emplace_back(meetpunt(l.p[i])+d);
    return lus;
}

R buitenhoek(const X& a,const X& b) {
    return atan2(meetgetal(lengte(uit(a,b))),meetgetal(in(a,b)));
}

void groei(Model& m,const Lichaam& l,const R& r) {
    auto [v,a]=maten(l);
    std::vector<P> d;
    for (auto& z:l.z) {
        d.push_back(meetpunt(z.f.n/lengte(z.f.n))*r);
        m.vlak(contour(l,z,d.back()));
    }
    if (!teken(r)) {
        m.inhoud=v; m.opp=a;
        return;
    }
    // Elke ribbe houdt het rechthoekige stuk van zijn cilinder.
    // De tweede, omgekeerde zijde van iedere eindboog ligt op de bol.
    std::vector<std::map<Id,Id>> waaier(l.p.size());
    R krom;
    for (auto& e:l.r) {
        auto x=meetpunt(l.p[e.a]),y=meetpunt(l.p[e.b]);
        auto u=d[e.i],w=d[e.j];
        m.cilinder({y+u,boog(x+u,x),x+w,boog(y+w,y)},x,een(y-x),r);
        waaier[e.a][e.j]=e.i;
        waaier[e.b][e.i]=e.j;
        krom=krom+norm(y-x)*buitenhoek(l.z[e.i].f.n,l.z[e.j].f.n)/2;
    }
    for (Id i=0;i<l.p.size();++i) {
        auto x=meetpunt(l.p[i]);
        auto& boogjes=waaier[i];
        Id j=boogjes.begin()->first;
        Lus lus;
        do {
            lus.push_back(boog(x+d[j],x));
            j=boogjes.at(j);
            eis(lus.size()<=boogjes.size(),"ongeldige bolwaaier");
        } while (j!=boogjes.begin()->first);
        eis(lus.size()==boogjes.size(),"gesplitste bolwaaier");
        m.bol(std::move(lus),x,r);
    }
    // Steiner en zijn afgeleide. De normaalwaaiers bedekken samen de bol.
    m.inhoud=v+r*(a+r*(krom+r*4*pi()/3));
    m.opp=a+r*(2*krom+r*4*pi());
}

Lichaam krimp(const Lichaam& l,const D& d,const std::set<Id>& open={}) {
    auto binnen=l;
    for (Id i=0;i<l.z.size();++i)
        if (!open.count(i)) binnen.snij(l.z[i].f.schuif(-d));
    return binnen;
}

void hol(Model& m,const Lichaam& l,const Op& o) {
    std::set<Id> open;
    for (auto& x:o.punten) open.insert(l.kies(exact(x)));
    eis(open.size()<l.z.size(),"schil zonder dragers");
    auto binnen=krimp(l,exact(o.d),open);
    auto [v,a]=maten(l);
    auto [w,b]=maten(binnen);
    m.inhoud=v-w; m.opp=a+b;
    std::set<Id> gaten;
    for (Id i=0;i<l.z.size();++i) {
        auto& z=l.z[i];
        std::vector<Lus> g;
        if (open.count(i)) for (Id j=0;j<binnen.z.size();++j) {
            auto& y=binnen.z[j];
            if (!nul(y.f.n-z.f.n) || (y.f.h-z.f.h).teken()) continue;
            // Twee aangrenzende openingen zouden een deel van de buitenlus
            // delen. Behandel hier alleen vrije, gesloten binnenlussen.
            for (auto k:y.lus) for (Id h=0;h<l.z.size();++h)
                if (h!=i) eis(z.f.rest(binnen.p[k]).teken()==0 && l.z[h].f.rest(binnen.p[k]).teken()<0,
                              "openingen delen een ribbe");
            gaten.insert(j);
            g.push_back(keer(contour(binnen,y)));
            X som{};
            Id t=y.lus.back();
            for (auto k:y.lus) { som=som+uit(binnen.p[t],binnen.p[k]); t=k; }
            m.opp=m.opp-meetgetal(in(som,z.f.n)/lengte(z.f.n));
        }
        m.vlak(contour(l,z),std::move(g));
    }
    if (gaten.empty()) m.deel=-1;
    for (Id j=0;j<binnen.z.size();++j)
        if (!gaten.count(j)) m.vlak(keer(contour(binnen,binnen.z[j])));
    m.deel=0;
}

// Ook voor een niet-eenvoudig hoekpunt kan de scherpe verschuiving een
// andere combinatie van ribben geven. Start met een homothetie die alle
// nieuwe halfvlakken omsluit, en doorsnijd die met de werkelijke vlakken.
Lichaam scherp(const Lichaam& l,const D& d) {
    X c{};
    for (auto& x:l.p) c=c+x;
    c=c/D(Maat(l.p.size()));
    D t=2;
    for (auto& z:l.z) {
        auto diepte=-z.f.rest(c);
        auto extra=d*lengte(z.f.n);
        eis(diepte.teken()>0,"geen inwendig punt van veelvlak");
        while (vergelijk((t-1)*diepte,extra)<0) t=t*2;
    }
    auto q=l;
    for (auto& x:q.p) x=c+(x-c)*t;
    for (auto& z:q.z) z.f.h=z.f.h-(t-1)*z.f.rest(c);
    for (auto& z:l.z) q.snij(z.f.schuif(d));
    return q;
}

// Een positief georiënteerde doorsnede op de bovenkap, met rechte
// stukken en tussenliggende bogen. Green voor de oppervlakte per boog.
struct Strook {
    Model& m;
    int k;
    R h;
    Lus kap;
    R dubbel,omtrek;
    void lijn(const X& x,const X& y) {
        if (nul(y-x)) return;
        auto a=meetpunt(x),b=meetpunt(y),d=h*as(k);
        kap.emplace_back(a);
        m.vlak({a-d,b-d,b,a});
        dubbel=dubbel+meetgetal(uit(x,y)[k]);
        omtrek=omtrek+norm(b-a);
    }
    void rond(const X& x,const X& y,const X& midden,const R& r,const R& hoek) {
        auto a=meetpunt(x),b=meetpunt(y),c=meetpunt(midden),d=h*as(k);
        kap.push_back(boog(a,c));
        m.cilinder({boog(a-d,c-d),b-d,boog(b,c),a},c,as(k),r);
        dubbel=dubbel+meetgetal(uit(midden,y-x)[k])+r*r*hoek;
        omtrek=omtrek+r*hoek;
    }
    void sluit() {
        m.vlak(kap);
        auto d=h*as(k);
        for (auto& r:kap) {
            r.p=r.p-d;
            if (!r.soort.empty()) r.c=r.c-d;
        }
        m.vlak(keer(std::move(kap)));
        m.inhoud=dubbel*h/2;
        m.opp=dubbel+omtrek*h;
    }
};

struct Bocht {
    Half z;
    D straal;
    X c,a,b;
};
void rond_parallel(Model& m,const Lichaam& l,const Indices& keuze,const R& r) {
    auto& e=l.r[keuze.front()];
    auto t=l.p[e.b]-l.p[e.a];
    int k=0;
    while (!t[k].teken()) ++k;
    auto w=richting(k);
    std::set<Id> gekozen;
    for (auto i:keuze) {
        auto& f=l.r[i];
        auto d=l.p[f.b]-l.p[f.a];
        eis(nul(uit(w,d)) && !vergelijk(absd(d[k]),absd(t[k])),"geen evenwijdige profielribben");
        gekozen.insert(d[k].teken()>0?f.b:f.a);
    }
    auto top=std::find_if(l.z.begin(),l.z.end(),[&](auto& z){return nul(z.f.n-w);});
    eis(top!=l.z.end() && top->lus.size()*2==l.p.size(),"geen bovenkap van prisma");
    auto& v=top->lus;
    auto h=absd(t[k]);
    std::vector<Bocht> rij;
    for (std::size_t i=0;i<v.size();++i) {
        Id j=v[i],b=v[(i+1)%v.size()];
        auto x=l.p[j]-w*h;
        eis(std::any_of(l.p.begin(),l.p.end(),[&](auto& y){return nul(y-x);}),"wisselend prismaprofiel");
        auto n=uit(l.p[b]-l.p[j],w);
        rij.push_back({{n,in(n,l.p[j])},gekozen.count(j)?exact(r):D(0),{},{},{}});
    }
    std::vector<Half> weg;
    for (;;) {
        auto n=rij.size();
        eis(n>=3,"volledig verdwenen prismaprofiel");
        for (std::size_t i=0;i<n;++i) {
            auto& b=rij[i];
            auto& f=rij[(i+n-1)%n].z;
            eis(uit(f.n,b.z.n)[k].teken()>0,"afgeronde boog bereikt een halve cirkel");
            b.c=snede(f.schuif(-b.straal),b.z.schuif(-b.straal),top->f);
            b.a=b.c+f.n*(b.straal/lengte(f.n));
            b.b=b.c+b.z.n*(b.straal/lengte(b.z.n));
        }
        auto i=std::size_t(0);
        for (;i<n;++i) {
            auto& a=rij[i]; auto& b=rij[(i+1)%n];
            if (in(b.a-a.b,uit(w,a.z.n)).teken()>=0) continue;
            eis(a.straal.teken() && b.straal.teken(),"afronding voorbij niet-gekozen hoek");
            // De twee aanliggende gelijke afrondingen verbruiken dit
            // tussenvlak. Hertest de raakcirkel tegen de verdwenen wand.
            weg.push_back(a.z);
            rij.erase(rij.begin()+i);
            break;
        }
        if (i==n) break;
    }
    Strook s{m,k,meetgetal(h),{},{},{}};
    for (std::size_t i=0;i<rij.size();++i) {
        auto& b=rij[i];
        if (b.straal.teken()) {
            auto& f=rij[(i+rij.size()-1)%rij.size()].z;
            for (auto& z:weg) if (uit(f.n,z.n)[k].teken()>0 && uit(z.n,b.z.n)[k].teken()>0)
                eis(z.schuif(-b.straal).rest(b.c).teken()<=0,"raakboog buiten verdwenen prismavlak");
            s.rond(b.a,b.b,b.c,r,buitenhoek(f.n,b.z.n));
        }
        s.lijn(b.b,rij[(i+1)%rij.size()].a);
    }
    s.sluit();
}

// Twee gekozen zijvlakken van een prisma. De vrije plaatranden lopen
// langs de normaal, alleen de plooi krijgt een verstek.
void plooi(Model& m,const Lichaam& l,const Op& o,int k,const R& h) {
    std::set<Id> vlak;
    for (auto& p:o.punten) vlak.insert(l.kies(exact(p)));
    eis(vlak.size()==2,"twee zijvlakken voor de plooi verwacht");
    auto w=richting(k);
    auto top=std::find_if(l.z.begin(),l.z.end(),[&](auto& z){return nul(z.f.n-w);});
    eis(top!=l.z.end(),"geen kap voor de plooi");
    auto f=l.z[*vlak.begin()].f,g=l.z[*vlak.rbegin()].f;
    eis(!f.n[k].teken() && !g.n[k].teken(),"plooi ligt niet langs de prisma-as");
    if (uit(f.n,g.n)[k].teken()<0) std::swap(f,g);
    auto x=snede(f,g,top->f);
    auto& v=top->lus;
    auto it=std::find_if(v.begin(),v.end(),[&](Id i){return nul(l.p[i]-x);});
    eis(it!=v.end(),"plaatvlakken grenzen niet aan elkaar");
    auto a=l.p[it==v.begin()?v.back():*(it-1)];
    auto b=l.p[it+1==v.end()?v.front():*(it+1)];
    auto verschoven=[&](D d) {
        auto p=a+f.n*(d/lengte(f.n)),q=b+g.n*(d/lengte(g.n));
        auto y=snede(f.schuif(d),g.schuif(d),top->f);
        eis(in(y-p,x-a).teken()>0 && in(q-y,b-x).teken()>0,"plooi voorbij de plaatrand");
        return Rij{p,y,q};
    };
    auto buiten=verschoven(o.zijde=="binnen"?D(0):exact(o.d));
    auto binnen=verschoven(o.zijde=="buiten"?D(0):-exact(o.d));
    buiten.insert(buiten.end(),binnen.rbegin(),binnen.rend());
    Strook s{m,k,h,{},{},{}};
    for (std::size_t i=0;i<buiten.size();++i) s.lijn(buiten[i],buiten[(i+1)%buiten.size()]);
    s.sluit();
}
bool veelvlak(const Op& o) {
    return o.vorm=="box" || o.vorm=="prism_x" || o.vorm=="prism_y" || o.vorm=="prism_z";
}
bool hol_profiel(const Op& o) {
    auto& p=o.profiel;
    int zin=0;
    for (std::size_t i=0;i<p.size();++i) {
        auto& a=p[i]; auto& b=p[(i+1)%p.size()]; auto& c=p[(i+2)%p.size()];
        int t=teken((b[0]-a[0])*(c[1]-b[1])-(b[1]-a[1])*(c[0]-b[0]));
        if (t && zin && t!=zin) return true;
        if (t) zin=t;
    }
    return false;
}
}

bool hoek9(const Ops& ops,Model& m) {
    if (ops.size()<2 || !veelvlak(ops.front()) || hol_profiel(ops.front())) return false;
    auto& laatste=ops.back();
    auto& soort=laatste.soort;
    if (soort!="offset" && soort!="schil" && soort!="afrond" && soort!="afschuin" && soort!="verdik") return false;
    if (soort=="schil" && (laatste.zijde!="binnen" || (ops.size()==2 && ops[0].vorm=="box"))) return false;
    if (soort=="verdik" && (ops.size()!=2 || ops[0].draai || ops[0].vorm=="box" || !laatste.snij)) return false;
    for (std::size_t j=1;j<ops.size();++j) {
        if (!ops[j].verloop.empty()) return false;
        if (j+1<ops.size() && ops[j].soort!="afschuin" &&
            (ops[j].soort!="snij" || !veelvlak(ops[j]))) return false;
    }
    auto l=grondvorm(ops.front());
    auto marge=l.maat()/1000000000;
    for (std::size_t j=1;j<ops.size();++j) {
        const auto& o=ops[j];
        if (o.soort=="snij") {
            int k=0,a=0;
            if (o.vorm=="box" && !kwartslag(o,k,a)) snijdoos(l,o,marge);
            else for (auto& z:grondvorm(o).z) l.snij(z.f);
        } else if (o.soort=="afschuin") {
            afschuin(l,o,l.kies(o,marge));
        } else if (o.soort=="afrond") {
            auto keuze=l.kies(o,marge);
            if (keuze.size()==l.r.size()) groei(m,krimp(l,exact(o.d)),o.d);
            else if (ops.size()==2) rond_parallel(m,l,keuze,o.d);
            else return false;
            return true;
        } else if (o.soort=="offset") {
            if (o.d<0) groei(m,krimp(l,-exact(o.d)),0);
            else if (o.snij) groei(m,scherp(l,exact(o.d)),0);
            else groei(m,l,o.d);
            return true;
        } else if (o.soort=="schil") {
            hol(m,l,o);
            return true;
        } else if (o.soort=="verdik") {
            plooi(m,l,o,ops[0].as,ops[0].lengte);
            return true;
        } else return false;
    }
    groei(m,l,0);
    return true;
}
}

