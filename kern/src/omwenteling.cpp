// Booleans van omwentelingslichamen met een gemeenschappelijke as: snijcirkels, mantels, inhoud en net.
#include "omwenteling.h"
#include "netinstelling.h"
#include "vrij.h"
#include "radicaal.h"
#include "flux.h"
#include <algorithm>
#include <charconv>
#include <cmath>
#include <numeric>
#include "wis.h"

namespace wkern::vrij {
namespace {
using Z = algebra::Geheel;
using Q = algebra::Breuk;
using X = algebra::Reeel;
using P = algebra::Poly;
using V = algebra::inhoud::Drie;
using G = algebra::inhoud::Grenzen;
using Vec = std::array<double,3>;
constexpr Punt verticaal{0,0,1};

Z dot(const Punt& a,const Punt& b) {
    return Z(a[0])*b[0]+Z(a[1])*b[1]+Z(a[2])*b[2];
}

Maat maat(const Z& z) {
    auto s=z.tekst();
    Maat m;
    if (std::from_chars(s.data(),s.data()+s.size(),m).ec!=std::errc{})
        throw NietOndersteund("lokale maat omwenteling buiten 64 bits");
    return m;
}

Punt verschil(const Punt& a,const Punt& b) {
    return {maat(Z(a[0])-b[0]),maat(Z(a[1])-b[1]),maat(Z(a[2])-b[2])};
}

double benader(const X& x) {
    x.verfijn(72);
    return x.laag().waarde();
}

// De doorsnede op p+t n is een schijf of een verzameling ringen.
// Iedere overgang in de radiale richting heeft straal² q(t)/d.
// Een omwentelingsprofiel gebruikt de even-onevenregel.
struct Deel {
    Id vorm;
    X a,b;
    P q;
    Z d;
    Q midden; // axiale parameter van het bolmiddelpunt
    int zijde=1; // 1 op de positieve en 2 op de negatieve profielhelft
};
P verschil(const Deel& a,const Deel& b) {
    return a.q*b.d-b.q*a.d;
}

struct Strook {
    Id deel;
    X laag,hoog;
    int zin;
};
struct Band {
    Id onder=geen,boven=geen;
    Id strook=geen; // geen voor vlakke sluitringen, dan van binnen naar buiten
};
struct Ring {
    Id strook;
    X t;
};

struct Opdeling {
    struct Kap { X t; Z peil; Maat hoogte; };
    Punt p{},n=verticaal;
    Z schaal=1;
    std::vector<Deel> delen;
    std::vector<Strook> stroken;
    std::vector<Ring> ringen;
    std::vector<Band> banden;
    std::vector<Kap> kappen;
};

// Kies waar mogelijk een lokaal orthonormaal assenstelsel, met een
// gemeenschappelijke schaal zodat ook de top van de dubbele kegel geheel is.
// Bij bollen op irrationale onderlinge afstanden werken we in de wereldbasis.
bool profielen(const std::vector<Bewerking>& ops,Geometrie& g,Opdeling& o) {
    Punt basis=ops.front().hoek,n{};
    bool bollen=true;
    for (const auto& b:ops) {
        if (b.vorm==Vorm::bol) continue;
        if (b.vorm!=Vorm::cyl && b.vorm!=Vorm::kegel && b.vorm!=Vorm::omw) return false;
        bollen=false;
        n=b.vorm==Vorm::omw ? verticaal : b.richting;
        break;
    }
    if (bollen) {
        for (const auto& b:ops)
            if (b.hoek!=basis) { n=verschil(b.hoek,basis); break; }
        if (n==Punt{}) n=verticaal;
    }
    const Z k=dot(n,n);
    if (!k.teken()) throw std::invalid_argument("omwentelingsas nul");
    const Z l=k.wortel_vloer();
    const bool wereld=algebra::vergelijk(l*l,k) &&
        std::any_of(ops.begin(),ops.end(),[&](const auto& b){ return b.hoek!=basis; });
    if (wereld && std::any_of(ops.begin(),ops.end(),
            [](auto& b){return b.vorm!=Vorm::bol && b.vorm!=Vorm::cyl;})) return false;
    if (wereld) { o.p=basis; o.n=n; }
    else { g.oorsprong=basis; g.as=n; }

    struct Stuk {
        Id i;
        Q a,b;
        Z r,s;
        int zijde=1;
    };
    std::vector<Stuk> stukken;
    Z schaal=1;
    bool eerste=true;
    auto geheel=[&](const Q& a) {
        if (eerste) { g.verschuiving=a; eerste=false; }
        auto d=(a-g.verschuiving).n;
        schaal=(schaal/ggd(schaal,d))*d;
    };
    for (Id i=0;i<ops.size();++i) {
        const auto& b=ops[i];
        if ((i==0 && b.soort!=Soort::basis) ||
            (i && b.soort!=Soort::min && b.soort!=Soort::plus && b.soort!=Soort::snij))
            return false;
        const auto v=verschil(b.hoek,basis);
        Z h=dot(v,n);
        if (algebra::vergelijk(h*h,k*dot(v,v))) return false;
        Q z(h,wereld?k:l);
        if (b.vorm==Vorm::bol) {
            if (b.straal<=0) throw std::invalid_argument("bolstraal");
            if (!wereld) geheel(z);
            stukken.push_back({i,z,z,b.straal,0});
            continue;
        }
        if (b.vorm!=Vorm::cyl && b.vorm!=Vorm::kegel && b.vorm!=Vorm::omw) return false;
        auto as=b.vorm==Vorm::omw ? verticaal : b.richting;
        Z langs=dot(n,as);
        if (!langs.teken() || algebra::vergelijk(langs*langs,k*dot(as,as))) return false;
        auto lijn=[&](Q a,Q eind,Z r,Z s,int zijde=1) {
            if (r.teken()<0 || s.teken()<0) throw std::invalid_argument("negatieve straal");
            if (!vergelijk(a,eind) || (!r.teken() && !s.teken())) return;
            if (vergelijk(r,s)) geheel(a+(eind-a)*Q(r,r-s));
            stukken.push_back({i,a,eind,r,s,zijde});
        };
        if (b.vorm==Vorm::omw) {
            if (b.profiel.size()<3) throw std::invalid_argument("omwentelingsprofiel");
            auto a=b.profiel.back();
            for (auto e:b.profiel) {
                const Q van=z+Q(a[1])*langs.teken(),tot=z+Q(e[1])*langs.teken();
                const Z r=a[0],s=e[0];
                // Een profiel mag over de as lopen. Vouw de twee halve
                // meridiaanvlakken pas na de pariteitstoets op elkaar.
                if (r.teken()*s.teken()<0) {
                    const Q nul=van+(tot-van)*Q(r,r-s);
                    lijn(van,nul,absoluut(r),0,r.teken()<0?2:1);
                    lijn(nul,tot,0,absoluut(s),s.teken()<0?2:1);
                } else lijn(van,tot,absoluut(r),absoluut(s),
                            r.teken()<0 || s.teken()<0 ? 2:1);
                a=e;
            }
        } else {
            if (b.lengte<=0 || (!b.straal && (b.vorm==Vorm::cyl || !b.eindstraal)))
                throw std::invalid_argument("lege cilinder of kegel");
            lijn(z,z+Q(b.lengte)*langs.teken(),b.straal,b.vorm==Vorm::cyl?b.straal:b.eindstraal);
        }
    }

    // Meerdere profielhellingen kunnen toppen met onderling ondeelbare
    // noemers hebben. Houd dan de profielpunten op hun invoerrooster en
    // plaats elke rationale kegeltop in zijn eigen axiale kaart.
    const bool lokale_toppen=schaal.bits()>1 && std::all_of(ops.begin(),ops.end(),
        [](const auto& v){return v.vorm==Vorm::omw;});
    if (lokale_toppen) { g.verschuiving=0; schaal=1; }
    o.schaal=g.maat=schaal;
    const auto t=P::x();
    for (const auto& s:stukken) {
        const auto& b=ops[s.i];
        Q a=(s.a-g.verschuiving)*schaal,e=(s.b-g.verschuiving)*schaal;
        Z r=s.r*schaal,r1=s.s*schaal;
        if (b.vorm==Vorm::bol) {
            auto c=wereld ? b.hoek : Punt{0,0,maat(a.t)};
            g.dragers.push_back(algebra::bol(c,maat(r)));
            auto u=t*a.n-a.t;
            Z d=a.n*a.n;
            P q=d*r*r-u*u*dot(o.n,o.n);
            X laag,hoog;
            if (wereld) {
                auto nul=isoleer(q);
                laag=nul.at(0); hoog=nul.at(1);
            } else {
                laag=Q(a.t-r); hoog=Q(a.t+r);
            }
            o.delen.push_back({s.i,laag,hoog,q,d,a});
        } else if (wereld) {
            // In de wereldkaart p+t n is de lengte van de beschrijvende
            // per eenheid t gelijk aan sqrt(k). Het andere eindvlak
            // ligt bij het getekende nulpunt van k(t-a)^2-lengte^2.
            auto h=b.lengte*dot(b.richting,n).teken();
            auto u=t*a.n-a.t;
            auto nul=isoleer(k*u*u-a.n*a.n*h*h);
            X begin=a,eind=nul.at(h>0 ? 1 : 0);
            o.kappen.push_back({begin,dot(b.hoek,n),0});
            o.kappen.push_back({eind,dot(b.hoek,n),h});
            if (h<0) std::swap(begin,eind);
            g.dragers.push_back(algebra::cilinder(b.hoek,b.richting,b.straal));
            o.delen.push_back({s.i,begin,eind,r*r,1,{}});
        } else {
            if (vergelijk(a,e)>0) { std::swap(a,e); std::swap(r,r1); }
            if (vergelijk(r1,r)) {
                auto top=a+(e-a)*Q(-r,r1-r);
                auto helling=Q(r1-r)/(e-a);
                auto tan2=helling*helling;
                P z=t*top.n-top.t;
                Maat oorsprong=0;
                if (lokale_toppen && (top.n.bits()>1 || top.t.bits()>63))
                    g.kappen.emplace(Id(g.dragers.size()),Eindkap{verticaal,0,{},top});
                else oorsprong=maat(top.t);
                g.dragers.push_back(algebra::kegel({0,0,oorsprong},verticaal,tan2));
                o.delen.push_back({s.i,a,e,z*z*tan2.t,tan2.n*top.n*top.n,{},s.zijde});
            } else {
                g.dragers.push_back(algebra::cilinder({},verticaal,maat(r)));
                o.delen.push_back({s.i,a,e,r*r,1,{},s.zijde});
            }
        }
    }
    return true;
}

std::vector<X> peilen(const Opdeling& o,const Geometrie& g) {
    std::vector<X> z;
    for (Id i=0;i<o.delen.size();++i) {
        const auto& a=o.delen[i];
        z.push_back(a.a); z.push_back(a.b);
        if (g.dragers[i].soort==algebra::Soort::bol) z.emplace_back(a.midden);
        for (Id j=0;j<i;++j) {
            const auto& b=o.delen[j];
            auto q=verschil(a,b);
            if (q.graad()<1) continue;
            for (const auto& t:isoleer(q))
                if (vergelijk(t,a.a)>0 && vergelijk(t,a.b)<0 &&
                    vergelijk(t,b.a)>0 && vergelijk(t,b.b)<0) z.push_back(t);
        }
    }
    std::stable_sort(z.begin(),z.end(),[](const auto& a,const auto& b){
        int k=volgorde(a,b);
        return k<0 || (!k && a.exact_rationaal() && !b.exact_rationaal());
    });
    z.erase(std::unique(z.begin(),z.end(),[](const auto& a,const auto& b){return !volgorde(a,b);}),z.end());
    return z;
}

// Van buiten naar de as. Wissel samenvallende dragers tegelijk.
std::vector<Id> doorsnede(Opdeling& o,const std::vector<Bewerking>& ops,const X& l,const X& h) {
    while (vergelijk(l.hoog(),h.laag())>=0) { l.verfijn(); h.verfijn(); }
    const X t((l.hoog()+h.laag())/2);
    std::vector<Id> rij,uit;
    for (Id i=0;i<o.delen.size();++i)
        if (volgorde(t,o.delen[i].a)>0 && volgorde(t,o.delen[i].b)<0) rij.push_back(i);
    auto cmp=[&](Id a,Id b){return teken(verschil(o.delen[a],o.delen[b]),t);};
    std::stable_sort(rij.begin(),rij.end(),[&](Id a,Id b){return cmp(a,b)>0;});
    std::vector<int> binnen(ops.size());
    bool vorige=false;
    for (Id j=0;j<rij.size();) {
        auto a=rij[j];
        do {
            const auto& d=o.delen[rij[j++]];
            binnen[d.vorm]^=d.zijde;
        } while (j<rij.size() && !cmp(a,rij[j]));
        bool nu=binnen[0]!=0;
        for (Id k=1;k<ops.size();++k) {
            if (ops[k].soort==Soort::plus) nu=nu || binnen[k];
            if (ops[k].soort==Soort::min) nu=nu && !binnen[k];
            if (ops[k].soort==Soort::snij) nu=nu && binnen[k];
        }
        if (nu!=vorige) {
            uit.push_back(Id(o.stroken.size()));
            o.stroken.push_back({a,l,h,nu?1:-1});
        }
        vorige=nu;
    }
    return uit;
}

// Richtingen van de twee kaartassen van een snijcirkel.
std::array<V,2> kaart(const Punt& n) {
    V a{1,0,0};
    if (n[0] || n[1]) a={-Z(n[1]),n[0],0};
    return {a,V{Z(n[1])*a[2]-Z(n[2])*a[1],Z(n[2])*a[0]-Z(n[0])*a[2],
                 Z(n[0])*a[1]-Z(n[1])*a[0]}};
}

struct Eind {
    Id vlak;
    bool onder; // onderste z op mantel, binnenste cirkel bij kap
    bool links; // materiaal links van de uitgaande profielboog
};

algebra::Uitbreiding radiaal(const X& t,const P& q) {
    if (!t.exact_rationaal()) return breid_uit(t,q);
    auto a=t.laag();
    Z r=q[2]*a.t*a.t+q[1]*a.t*a.n+q[0]*a.n*a.n;
    Z w=r.wortel_vloer();
    if (!vergelijk(w*w,r)) return {0,a.t,w,a.n};
    auto x=P::x();
    return {isoleer(x*x-r).back(),a.t,x,a.n};
}

// Vier kaartnaden op cilinder en kegel, of vier kwadrantgrenzen
// op de snijcirkel van twee bollen. Beide buurvlakken delen alle knopen.
void koppel(BRep& b,Opdeling& o,Id s,const X& t,Eind a,Eind e) {
    auto& g=*b.vrij;
    const auto id=Id(o.ringen.size());
    o.ringen.push_back({s,t});
    auto verbind=[&](Eind eind,Id h) {
        auto& m=o.banden[eind.vlak];
        (eind.onder ? m.onder : m.boven)=id;
        auto& f=b.vlakken[eind.vlak];
        auto l=Id(b.lussen.size());
        b.lussen.push_back({h,eind.vlak});
        if (m.strook==geen && !eind.onder) f.lussen.insert(f.lussen.begin(),l);
        else f.lussen.push_back(l);
        return l;
    };
    Id h=Id(b.halfribben.size());
    Id heen=verbind(a,h),terug=verbind(e,h+1);
    const auto ia=b.vlakken[a.vlak].drager.definitie,ib=b.vlakken[e.vlak].drager.definitie;
    auto& da=g.dragers[ia];
    auto& db=g.dragers[ib];
    const auto& d=o.delen[o.stroken[s].deel];
    Kromme kromme{-1};
    if ((g.kappen.count(ia) && da.soort==algebra::Soort::kegel) ||
        (g.kappen.count(ib) && db.soort==algebra::Soort::kegel)) {
        // De twee lokale topkaarten verschillen. Definieer de gedeelde
        // cirkel in de profielkaart met het juiste peil en straal².
        if (!t.exact_rationaal()) throw NietOndersteund("irrationele profielhoogte bij lokale kegeltop");
        const auto z=t.laag();
        const Q r2=((Q(d.q[2])*z+d.q[1])*z+d.q[0])/d.d;
        const Maat top=z.teken()?0:1;
        const auto helling2=r2/((z-top)*(z-top));
        kromme.definitie=Id(g.krommen.size());
        g.krommen.emplace_back(algebra::kegel({0,0,top},verticaal,helling2),
                               algebra::vlak({0,0,maat(z.n)},z.t));
    } else if (ia!=ib) {
        algebra::Miller m(da,db);
        if (m.type()!=algebra::MillerType::samen) {
            kromme.definitie=Id(g.krommen.size());
            g.krommen.push_back(std::move(m));
        }
    }
    auto basis=kaart(o.n);
    auto lijn=[](auto soort) {
        return soort==algebra::Soort::kegel || soort==algebra::Soort::cilinder;
    };
    if (lijn(da.soort) || lijn(db.soort)) {
        for (auto& u:basis) {
            Z factor=ggd(u[0],ggd(u[1],u[2]));
            for (auto& k:u) k=k/factor;
        }
        for (int j=0;j<3;++j) {
            Z u=basis[0][j],v=basis[1][j];
            basis[0][j]=u-v; basis[1][j]=u+v;
        }
    }
    auto eerste=Id(g.knopen.size());
    std::vector<std::pair<Id,Q>> kaarten;
    for (auto einde:{a,e}) {
        auto d0=b.vlakken[einde.vlak].drager.definitie;
        if (g.kappen.count(d0)) {
            const auto lokaal=g.dragers[d0].soort==algebra::Soort::kegel ?
                t.laag()-g.kappen.at(d0).extra : Q(g.dragers[d0].d-dot(o.p,o.n),dot(o.n,o.n));
            kaarten.emplace_back(d0,lokaal);
        }
    }
    for (int j=0;j<2;++j) {
        auto& u=basis[j];
        const Z w=d.d*(u[0]*u[0]+u[1]*u[1]+u[2]*u[2]);
        // R = sqrt(q*w)/w. Zowel t als R is een rationale functie
        // van dezelfde geïsoleerde wortel.
        auto p=radiaal(t,d.q*w);
        for (int zin:{1,-1}) {
            std::array<P,3> xyz;
            for (int k=0;k<3;++k)
                xyz[k]=(o.p[k]*p.d+o.n[k]*p.t)*w+zin*u[k]*p.w;
            Id nummer=eerste+Id(j+(zin<0 ? 2 : 0));
            g.knopen.emplace_back(p.y,std::move(xyz),p.d*w);
            for (const auto& [d0,z]:kaarten) {
                std::array<P,3> lokaal;
                for (int k=0;k<3;++k)
                    lokaal[k]=(o.p[k]*z.n+o.n[k]*z.t)*p.d*w+zin*u[k]*p.w*z.n;
                g.kappen.at(d0).lokaal.emplace(nummer,algebra::Punt(p.y,lokaal,p.d*w*z.n));
            }
        }
    }
    std::swap(g.knopen[eerste+1],g.knopen[eerste+2]);
    for (Id i=0;i<4;++i) {
        Id p=eerste+i,q=eerste+(i+1)%4,r=Id(b.ribben.size()),j=h+2*i;
        b.ribben.push_back({p,q,j,j+1,kromme});
        b.halfribben.push_back({p,h+2*((i+1)%4),j+1,heen,r});
        b.halfribben.push_back({q,h+2*((i+3)%4)+1,j,terug,r});
    }
}

Id vlak(BRep& b,Opdeling& o,Id drager,int zin,Id strook=geen) {
    Drager d{-1,0}; d.definitie=drager;
    Id i=Id(b.vlakken.size());
    b.vlakken.push_back({d,zin,geen,{}});
    o.banden.push_back({geen,geen,strook});
    return i;
}

// Vergelijk de twee open sneden op het scheidingspeil. Langs de stralen
// waar hun materiaal verschilt is er een vlakke sluitring. Bij meer dan
// twee bogen op dezelfde cirkel koppelen we per materiaalsector.
void sluit(BRep& b,Opdeling& o,const X& t,const std::vector<Id>& onder,const std::vector<Id>& boven) {
    auto deel=[&](Id s)->const Deel& {return o.delen[o.stroken[s].deel];};
    auto cmp=[&](Id a,Id e){return teken(verschil(deel(a),deel(e)),t);};
    bool laag=false,hoog=false;
    Id i=0,j=0,kap=geen,vlakid=geen;
    while (i<onder.size() || j<boven.size()) {
        Id s=j==boven.size() || (i<onder.size() && cmp(onder[i],boven[j])>0) ? onder[i] : boven[j];
        if (!teken(deel(s).q,t)) break; // aan de as krimpt de omloop tot een punt
        std::vector<Eind> kring;
        if (kap!=geen) kring.push_back({kap,true,b.vlakken[kap].zin<0});
        while (j<boven.size() && !cmp(s,boven[j])) {
            auto k=boven[j++];
            kring.push_back({k,true,o.stroken[k].zin>0});
            hoog=!hoog;
        }
        Id start=i;
        while (i<onder.size() && !cmp(s,onder[i])) {
            ++i;
            laag=!laag;
        }
        kap=geen;
        if (laag!=hoog) {
            if (vlakid==geen) {
                vlakid=Id(b.vrij->dragers.size());
                if (o.n==verticaal && t.exact_rationaal()) {
                    b.vrij->dragers.push_back(algebra::vlak({0,0,maat(t.laag().n)},t.laag().t));
                } else {
                    auto it=std::find_if(o.kappen.begin(),o.kappen.end(),
                        [&](const auto& w){return !volgorde(t,w.t);});
                    if (it==o.kappen.end()) throw std::logic_error("hoogte van eindkap ontbreekt");
                    b.vrij->dragers.push_back(algebra::vlak(o.n,it->peil));
                    if (it->hoogte)
                        b.vrij->kappen.emplace(vlakid,Eindkap{o.n,it->hoogte,{}});
                }
            }
            kap=vlak(b,o,vlakid,laag?1:-1);
            kring.push_back({kap,false,laag});
        }
        for (auto k=i;k>start;) {
            auto f=onder[--k];
            kring.push_back({f,false,o.stroken[f].zin<0});
        }
        for (Id k=0;k<kring.size();++k) {
            auto a=kring[k],d=kring[(k+1)%kring.size()];
            if (a.links==d.links) throw std::logic_error("materiaalvolgorde omwenteling");
            if (a.links) koppel(b,o,s,t,a,d);
        }
    }
}

void schillen(BRep& b,const Opdeling& o) {
    for (Id f=0;f<b.vlakken.size();++f) {
        if (b.vlakken[f].schil!=geen) continue;
        auto id=Id(b.schillen.size());
        auto& schil=b.schillen.emplace_back();
        std::vector<Id> stapel{f};
        while (!stapel.empty()) {
            auto i=stapel.back();
            stapel.pop_back();
            auto& v=b.vlakken[i];
            if (v.schil!=geen) continue;
            v.schil=id;
            schil.vlakken.push_back(i);
            for (auto l:v.lussen) {
                auto h=b.halfribben[b.lussen[l].begin].tegen;
                stapel.push_back(b.lussen[b.halfribben[h].lus].vlak);
            }
        }
        // Mantels werden per open snede van buiten naar binnen aangemaakt.
        auto eerste=*std::min_element(schil.vlakken.begin(),schil.vlakken.end());
        if (o.banden[eerste].strook==geen) throw std::logic_error("losse sluitring");
        schil.holte=b.vlakken[eerste].zin<0;
    }
}

// Eén bemonstering per gedeelde cirkel. Uitsluitend hier komen hoeken,
// de genormaliseerde basis en de punten van de stroken in binary64.
Net bemonster(const BRep& b,const Opdeling& o) {
    const auto& g=*b.vrij;
    Net net;
    auto norm=[](V v) {
        double f=std::sqrt((v[0]*v[0]+v[1]*v[1]+v[2]*v[2]).benadering());
        return Vec{v[0].benadering()/f,v[1].benadering()/f,v[2].benadering()/f};
    };
    const auto n=o.n==verticaal ? g.as : o.n;
    auto xy=kaart(n);
    const auto x=norm(xy[0]),y=norm(xy[1]),z=norm({n[0],n[1],n[2]});
    const double schaal=o.schaal.benadering(),lengte=std::sqrt(dot(o.n,o.n).benadering());
    const double pi=pi_d;
    Vec basis;
    for (int i=0;i<3;++i)
        basis[i]=double(g.oorsprong[i])+double(o.p[i])/schaal+g.verschuiving.waarde()*z[i];

    struct Rij { Id begin; double r,t; bool pool; };
    std::vector<Rij> ringen;
    double grootste=0;
    for (const auto& a:o.ringen) {
        const auto& d=o.delen[o.stroken[a.strook].deel];
        double t=benader(a.t)*lengte;
        auto w=a.t.laag();
        Q r2=((Q(d.q[2])*w+d.q[1])*w+d.q[0])/d.d;
        double r=std::sqrt(r2.waarde());
        grootste=std::max(grootste,r);
        ringen.push_back({geen,r,t,false});
    }
    const Id m=8*Id(std::clamp(std::ceil(pi*std::sqrt(grootste/(1600*schaal*g.eenheid))/8),detail::netminimum(3.,6.),32.));
    std::vector<Vec> richtingen(m);
    for (Id i=0;i<m;++i) {
        double hoek=2*pi*i/m;
        for (int k=0;k<3;++k) richtingen[i][k]=x[k]*wis::cos(hoek)+y[k]*wis::sin(hoek);
    }
    auto vul=[&](Rij a) {
        a.begin=Id(net.monsters.size());
        for (Id j=0;j<(a.pool?1:m);++j) {
            Vec p=basis;
            for (int k=0;k<3;++k) p[k]+=(a.t*z[k]+a.r*richtingen[j][k])/schaal;
            net.monsters.push_back(p);
        }
        return a;
    };
    for (auto& r:ringen) r=vul(r);
    auto brug=[&](Rij a,Rij e,int zin) {
        auto drie=[&](Id i,Id j,Id k){
            if (zin<0) std::swap(i,k);
            net.driehoeken.push_back({i,j,k});
        };
        for (Id i=0;i<m;++i) {
            Id j=(i+1)%m;
            if (!a.pool) drie(a.begin+i,a.begin+j,e.begin+(e.pool?0:j));
            if (!e.pool) drie(a.begin+(a.pool?0:i),e.begin+j,e.begin+i);
        }
    };
    for (Id i=0;i<o.banden.size();++i) {
        const auto& mnt=o.banden[i];
        if (mnt.strook==geen) {
            auto e=ringen.at(mnt.boven);
            auto a=mnt.onder==geen ? vul({geen,0,e.t,true}) : ringen[mnt.onder];
            brug(a,e,-b.vlakken[i].zin);
            continue;
        }
        const auto& s=o.stroken[mnt.strook];
        const auto& d=g.dragers[s.deel];
        auto a=mnt.onder==geen ? vul({geen,0,benader(s.laag)*lengte,true}) : ringen[mnt.onder];
        auto e=mnt.boven==geen ? vul({geen,0,benader(s.hoog)*lengte,true}) : ringen[mnt.boven];
        if (d.soort==algebra::Soort::bol) {
            double c=o.delen[s.deel].midden.waarde()*lengte;
            double l=wis::atan2(a.t-c,a.r),h=wis::atan2(e.t-c,e.r);
            // Ook een ondiepe kap moet in de STL genoeg breedtecirkels hebben.
            Id aantal=std::max(Id(detail::netminimum(2.,8.)),Id(std::ceil((h-l)*m/(2*pi))));
            double pool=0;
            if (detail::fijn_net && a.pool!=e.pool && !g.draai && !g.plaats) {
                for (int k=0;k<3;++k) if (!n[(k+1)%3] && !n[(k+2)%3]) {
                    auto top=a.pool ? a:e, rand=a.pool ? e:a;
                    const double mm=1000.*g.eenheid;
                    pool=detail::poolhoek(net.monsters[top.begin][k]/mm,net.monsters[rand.begin][k]/mm,
                                          rand.r/schaal/mm,double(d.r)/schaal/mm);
                    if (pool) aantal=2;
                }
            }
            for (Id j=1;j<aantal;++j) {
                double hoek=pool ? (a.pool ? l+pool:h-pool) : l+(h-l)*j/aantal;
                auto r=vul({geen,double(d.r)*wis::cos(hoek),c+double(d.r)*wis::sin(hoek),false});
                brug(a,r,s.zin);
                a=r;
            }
        }
        brug(a,e,s.zin);
    }
    return net;
}
// Rationale hoek in duizendsten van een graad. Met t=tan(hoek/2)
// zijn de sinussen en cosinussen rationale functies van één wortel.
// De reële nulpunten van Im((1+i t)^n) staan in volgorde van de
// veelvouden van 2π/n in het open interval (-π,π).
struct Hoek {
    X t;
    P x,y,d;
    algebra::Punt punt(Z r,Z z) const {return {t,{r*x,r*y,z*d},d};}
};

Hoek draai(Maat hoek) {
    hoek%=360000;
    if (hoek<0) hoek+=360000;
    if (hoek%90000==0) {
        constexpr int cosinus[]={1,0,-1,0},sinus[]={0,1,0,-1};
        return {0,cosinus[hoek/90000],sinus[hoek/90000],1};
    }
    const auto deler=std::gcd(hoek,Maat(360000));
    int n=int(360000/deler);
    if (n>96) throw NietOndersteund("te hoge graad voor de radiale eindvlakken");
    if (hoek>180000) hoek-=360000;
    std::vector<Z> c(n+1);
    Z bin=1;
    for (int j=1;j<=n;++j) {
        bin=bin*(n-j+1)/j;
        if (j%2) c[j]=j%4==1 ? bin : -bin;
    }
    auto t=P::x();
    return {isoleer(P(std::move(c))).at((n-1)/2+hoek/deler),1-t*t,2*t,1+t*t};
}

Net torusnet(const BRep& b,Maat R,Maat buiten,Maat binnen,Maat begin,Maat eind) {
    const auto& g=*b.vrij;
    Net net;
    const double pi=pi_d;
    const Id m=4*Id(std::clamp(std::ceil(pi*std::sqrt(double(buiten)/(1600.*g.eenheid))/4),detail::netminimum(4.,12.),48.));
    const double langs=detail::netminimum(8.,std::max(8.,std::ceil(64.*double(eind-begin)/360000.)));
    const Id n=Id(std::clamp(std::ceil(pi*std::sqrt((double(R)+double(buiten))/(1600.*g.eenheid))*
                                      double(eind-begin)/360000.),langs,384.));
    auto verbind=[&](Id a,Id e,bool om) {
        for (Id i=0;i<m;++i) {
            auto j=(i+1)%m;
            if (om) {
                net.driehoeken.push_back({a+i,e+j,e+i});
                net.driehoeken.push_back({a+i,a+j,e+j});
            } else {
                net.driehoeken.push_back({a+i,e+i,e+j});
                net.driehoeken.push_back({a+i,e+j,a+j});
            }
        }
    };
    const bool gesloten=eind-begin==360000;
    for (Maat r:{buiten,binnen}) {
        if (!r) break;
        const auto start=Id(net.monsters.size());
        for (Id j=0;j<=n;++j) {
            if (gesloten && j==n) {
                verbind(start+(n-1)*m,start,r==binnen);
                break;
            }
            double theta=(double(begin)+double(eind-begin)*j/n)*pi/180000.;
            Id a=Id(net.monsters.size());
            for (Id i=0;i<m;++i) {
                double phi=2*pi*i/m,rho=double(R)+double(r)*wis::cos(phi);
                net.monsters.push_back({double(g.oorsprong[0])+rho*wis::cos(theta),
                    double(g.oorsprong[1])+rho*wis::sin(theta),double(g.oorsprong[2])+double(r)*wis::sin(phi)});
            }
            if (j) verbind(a-m,a,r==binnen);
        }
    }
    if (gesloten) return net;
    for (Id j:{0U,n}) {
        Id a=j*m;
        if (binnen) verbind(a,a+(n+1)*m,j==0);
        else for (Id i=2;i<m;++i) {
            if (j) net.driehoeken.push_back({a,a+i,a+i-1});
            else net.driehoeken.push_back({a,a+i-1,a+i});
        }
    }
    return net;
}

// Ringtorus met twee radiale sluitvlakken en eventueel een concentrische
// doorlopende boring. De hoekgrenzen blijven exact tot de bemonstering.
std::optional<BRep> sector(const std::vector<Bewerking>& ops) {
    const auto& a=ops.front();
    const auto R=a.straal;
    Maat buiten=a.eindstraal,binnen=0;
    auto begin=a.hoeken[0],eind=a.hoeken[1];
    if (R<=buiten || buiten<=0 || begin>=eind || vergelijk(Z(eind)-begin,360000)>0) return std::nullopt;
    const bool gesloten=eind-begin==360000;
    for (Id i=1;i<ops.size();++i) {
        const auto& q=ops[i];
        if (q.vorm!=Vorm::torus || q.hoek!=a.hoek || q.straal!=R ||
            q.hoeken[0]>begin || q.hoeken[1]<eind || vergelijk(Z(q.hoeken[1])-q.hoeken[0],360000)>0 ||
            q.eindstraal<=0 || q.eindstraal>=R) return std::nullopt;
        if (q.soort==Soort::min) binnen=std::max(binnen,q.eindstraal);
        else if (q.soort==Soort::snij) buiten=std::min(buiten,q.eindstraal);
        else return std::nullopt;
    }
    BRep b;
    b.vrij=std::make_shared<Geometrie>();
    auto& g=*b.vrij;
    g.oorsprong=a.hoek;
    if (binnen>=buiten) {
        g.bereken=[](std::size_t){return G{};};
        return b;
    }
    b.schillen.emplace_back();
    auto zijde=[&](algebra::Drager drager,int zin) {
        Id f=Id(b.vlakken.size());
        Drager d{-1,0}; d.definitie=f;
        g.dragers.push_back(std::move(drager));
        b.vlakken.push_back({d,zin,0,{}});
        b.schillen[0].vlakken.push_back(f);
        return f;
    };
    auto buitenvlak=zijde(algebra::torus({},verticaal,R,buiten),1);
    auto binnenvlak=binnen ? zijde(algebra::torus({},verticaal,R,binnen),-1) : geen;
    if (gesloten && binnen) {
        b.schillen[0].vlakken.pop_back();
        b.schillen.push_back({{binnenvlak},true});
        b.vlakken[binnenvlak].schil=1;
    }
    for (auto hoek:{begin,eind}) {
        if (gesloten) break;
        auto w=draai(hoek);
        Id kap=zijde(algebra::vlak({0,1,0},0),hoek==begin ? -1 : 1);
        g.radialen.emplace(kap,w.punt(1,0));
        for (auto r:{buiten,binnen}) {
            if (!r) break;
            auto zij=r==buiten ? buitenvlak : binnenvlak;
            Id h=Id(b.halfribben.size()),p=Id(g.knopen.size()),l=Id(b.lussen.size());
            Id f=kap,d=zij;
            if ((hoek==begin)==(r==binnen)) std::swap(f,d);
            b.lussen.push_back({h,f});
            b.lussen.push_back({h+1,d});
            b.vlakken[f].lussen.push_back(l);
            b.vlakken[d].lussen.push_back(l+1);
            g.knopen.push_back(w.punt(Z(R)+r,0));
            g.knopen.push_back(w.punt(R,r));
            g.knopen.push_back(w.punt(Z(R)-r,0));
            g.knopen.push_back(w.punt(R,-r));
            for (Id i=0;i<4;++i) {
                auto k=Id(b.ribben.size()),j=h+2*i,u=p+i,v=p+(i+1)%4;
                b.ribben.push_back({u,v,j,j+1,{-1}});
                b.halfribben.push_back({u,h+2*((i+1)%4),j+1,l,k});
                b.halfribben.push_back({v,h+2*((i+3)%4)+1,j,l+1,k});
            }
        }
    }
    g.bereken=[=](std::size_t bits) {
        // De oorsprong ligt op de as en in beide radiale sluitvlakken.
        // Hun flux is nul en de mantelflux per azimut is constant.
        auto omloop=[&](Maat r) {
            return ::omwenteling::flux({{},verticaal,R,r},{},bits,1);
        };
        auto som=omloop(buiten);
        if (binnen) som=som-omloop(binnen);
        return som*(eind-begin)/360000;
    };
    g.net=[=](const BRep& grens){return torusnet(grens,R,buiten,binnen,begin,eind);};
    return b;
}

// Binnen de oorspronkelijke bol is een bak een hoogtestrook als de
// vier zijwanden de grootste schijf van de strook volledig omvatten.
// Alleen min en snij houden het resultaat binnen die oorspronkelijke bol.
std::optional<BRep> bolzones(const std::vector<Bewerking>& ops) {
    if (ops.size()<2) return std::nullopt;
    auto rij=ops;
    if (rij[0].vorm==Vorm::box && rij[1].vorm==Vorm::bol && rij[1].soort==Soort::snij) {
        std::swap(rij[0],rij[1]);
        std::swap(rij[0].soort,rij[1].soort);
    }
    const auto& bol=rij[0];
    if (bol.vorm!=Vorm::bol) return std::nullopt;
    for (auto k:{0,1,2}) {
        auto uit=rij;
        bool past=true;
        for (Id i=1;i<uit.size();++i) {
            auto& b=uit[i];
            if (b.vorm!=Vorm::box || (b.soort!=Soort::min && b.soort!=Soort::snij))
                return std::nullopt;
            Z l=Z(b.hoek[k])-bol.hoek[k],h=l+b.maten[k];
            Z afstand=l.teken()>0 ? l : h.teken()<0 ? -h : Z(0);
            Z r2=Z(bol.straal)*bol.straal-afstand*afstand;
            if (r2.teken()>0) {
                for (int j=0;j<3;++j) if (k!=j) {
                    Z a=Z(bol.hoek[j])-b.hoek[j],e=b.maten[j]-a;
                    if (a.teken()<0 || e.teken()<0 || vergelijk(a*a,r2)<0 || vergelijk(e*e,r2)<0)
                        past=false;
                }
            }
            auto peil=b.hoek[k];
            b.vorm=Vorm::cyl;
            b.hoek=bol.hoek;
            b.hoek[k]=peil;
            b.richting={};
            b.richting[k]=1;
            b.straal=b.eindstraal=bol.straal;
            b.lengte=b.maten[k];
        }
        if (past) return omwenteling(uit);
    }
    return std::nullopt;
}
} // namespace

int bolgebied(const Bewerking& b,Punt p,Maat r) {
    if (r<=0 || (b.vorm!=Vorm::torus && b.vorm!=Vorm::omw)) return 0;
    const Z x=Z(p[0])-b.hoek[0],y=Z(p[1])-b.hoek[1],z=Z(p[2])-b.hoek[2];
    const Z r2=Z(r)*r;
    const auto rho=Radicaal::wortel(x*x+y*y);
    if (b.vorm==Vorm::torus) {
        // De afstand tot de middenlijn van de volledige ring verandert
        // over de bol maximaal met r. Beperk daarna de hoek met de twee
        // gerichte randvlakken. Boven 180° nemen we de unie van de halfruimten.
        const auto breedte=Z(b.hoeken[1])-b.hoeken[0];
        if (b.straal<=b.eindstraal || b.eindstraal<=0 || breedte.teken()<=0 ||
            vergelijk(breedte,360000)>0) return 0;
        const auto dr=rho-b.straal;
        const auto afstand2=dr*dr+z*z;
        const Z buiten=Z(b.eindstraal)+r,binnen=Z(b.eindstraal)-r;
        if (vergelijk(afstand2,buiten*buiten)>0) return 1;
        bool past=binnen.teken()>0 && vergelijk(afstand2,binnen*binnen)<0;
        if (!vergelijk(breedte,360000)) return past ? -1 : 0;
        auto kant=[&](Maat hoek,int zin) {
            if (360000/std::gcd(hoek%360000,Maat(360000))>96) return 0;
            auto w=draai(hoek);
            auto f=(w.x*y-w.y*x)*zin;
            if (teken(f-w.d*r,w.t)>0) return -1;
            if (teken(f+w.d*r,w.t)<0) return 1;
            return 0;
        };
        auto l=kant(b.hoeken[0],1),h=kant(b.hoeken[1],-1);
        auto hoekgebied=vergelijk(breedte,180000)>0 ? std::min(l,h) : std::max(l,h);
        return hoekgebied>0 ? 1 : past ? hoekgebied : 0;
    }

    // De kortste afstand tot een omgewenteld lijnstuk wordt in hetzelfde
    // meridiaanvlak bereikt. Beoordeel eerst de loodrechte projectie of
    // het dichtstbijzijnde eindpunt, dan de pariteit op de positieve straal.
    if (b.profiel.size()<3) return 0;
    auto a=b.profiel.back();
    bool binnen=false;
    for (auto e:b.profiel) {
        if (a[0]<0 || e[0]<0) return 0;
        Z u=Z(e[0])-a[0],v=Z(e[1])-a[1],n=u*u+v*v;
        if (n.teken() && (a[0] || e[0])) {
            auto s=rho-a[0];
            Z t=z-a[1];
            auto h=s*u+t*v,det=u*Radicaal(t)-s*v;
            if (h.teken()<=0) {
                if (vergelijk(s*s+t*t,r2)<=0) return 0;
            } else if (vergelijk(h,n)>=0) {
                auto sx=s-u;
                if (vergelijk(sx*sx+(t-v)*(t-v),r2)<=0) return 0;
            } else if (vergelijk(det*det,r2*n)<=0) return 0;
            if ((t.teken()<0)!=(vergelijk(t,v)<0) && det.teken()==v.teken())
                binnen=!binnen;
        }
        a=e;
    }
    return binnen ? -1 : 1;
}

bool op_radiaal(const Geometrie& g,Id drager,Id knoop) {
    const auto& a=g.radialen.at(drager);
    const auto& p=g.knopen.at(knoop);
    auto vlakX=algebra::vlak({1,0,0},0),vlakY=algebra::vlak({0,1,0},0);
    if (!teken(vlakX,a)) return !teken(vlakX,p);
    if (!teken(vlakY,a)) return !teken(vlakY,p);
    // Op een torus liggen de vier knopen van de radiale eindcirkel
    // op de twee straalextremen en de twee hoogte-extremen. Gebruik
    // dezelfde hoekparameter, zodat geen onafhankelijke resultanten
    // voor de producten van een coördinaat en een normaal nodig zijn.
    auto t=P::x();
    Hoek w{a.parameter(),1-t*t,2*t,1+t*t};
    for (const auto& d:g.dragers) if (d.soort==algebra::Soort::torus)
        for (auto r:{d.r,-d.r})
            if (gelijk(p,w.punt(Z(d.R)+r,0)) || gelijk(p,w.punt(d.R,r))) return true;
    return false;
}

std::optional<BRep> omwenteling(const std::vector<Bewerking>& ops) {
    if (ops.empty()) return std::nullopt;
    if (ops.front().vorm==Vorm::torus) return sector(ops);
    if (ops.front().vorm==Vorm::box || (ops.size()>1 && ops[1].vorm==Vorm::box)) return bolzones(ops);
    BRep b;
    b.vrij=std::make_shared<Geometrie>();
    auto& g=*b.vrij;
    auto o=std::make_shared<Opdeling>();
    if (!profielen(ops,g,*o)) return std::nullopt;
    auto z=peilen(*o,g);
    std::vector<std::vector<Id>> sneden(z.size()+1);
    for (Id i=1;i<z.size();++i) sneden[i]=doorsnede(*o,ops,z[i-1],z[i]);
    for (Id i=0;i<o->stroken.size();++i) {
        auto& s=o->stroken[i];
        vlak(b,*o,s.deel,s.zin,i);
    }
    for (Id i=0;i<z.size();++i) sluit(b,*o,z[i],sneden[i],sneden[i+1]);
    schillen(b,*o);
    g.bereken=[o](std::size_t bits) {
        // Divergentie van de halve radiale vector is 1. De vlakke
        // sluitringen dragen niets bij. Op een mantel met straal²=q(t)/d
        // is de flux per azimut q(t)|n|/(2d) dt. De gerichte boven- en
        // onderrand evalueren dus dezelfde derdegraads primitieve.
        using namespace algebra::inhoud;
        const Reeks nul{bits+32,{{}}};
        auto som=nul;
        for (const auto& s:o->stroken) {
            const auto& d=o->delen[s.deel];
            const auto& q=d.q;
            auto primitieve=[&](const X& rand) {
                auto t=nul.constante(grenzen(rand,nul.bits));
                return t*(6*q[0]+t*(3*q[1]+t*(2*q[2])));
            };
            som=som+(primitieve(s.hoog)-primitieve(s.laag))*s.zin/d.d;
        }
        const auto pi=nul.constante(cilinder(1,1,nul.bits));
        const auto v=(som*wortel(nul.constante(dot(o->n,o->n)))*pi).c[0];
        return G{v.l,v.h,(6*o->schaal*o->schaal*o->schaal).schuif(nul.bits)};
    };
    g.net=[o](const BRep& grens){return bemonster(grens,*o);};
    return b;
}

} // namespace wkern::vrij
