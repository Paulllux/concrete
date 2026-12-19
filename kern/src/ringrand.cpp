// Aangeduide ronde randen afronden of afschuinen op de cirkelranden van coaxiale lichamen.
#include "ringrand.h"
#include "mal.h"
#include "vrij.h"
#include "overname.h"
#include "flux.h"

#include <algorithm>
#include <cmath>
#include <map>
#include <set>
#include "wis.h"

namespace wkern::vrij {
namespace {
namespace t=::omwenteling;
namespace i=algebra::inhoud;
using Z=Geheel;
using Rij=std::vector<Id>;
constexpr Maat limiet=1000000000; // lokale mal in µm

struct Keuzering {
    Id op,index;
    int k;
    Cirkel c;
    Maat h,d;
};

// Een gesloten ribbe wordt aangeduid met de beide hoeken van de
// omhullende. Alle getallen van de geometrie staan op het µm-rooster.
std::optional<Keuzering> keuze(const Bewerking& b,Id op,Id index) {
    auto [a,e]=b.randen[index];
    if (b.schaal!=1 && b.schaal!=1000) throw std::invalid_argument("schaal randkeuze");
    for (int j=0;j<3;++j) {
        if (a[j]>e[j]) std::swap(a[j],e[j]);
        if (a[j]<-limiet*b.schaal || e[j]>limiet*b.schaal || a[j]%b.schaal || e[j]%b.schaal)
            return {};
        a[j]/=b.schaal;
        e[j]/=b.schaal;
    }
    for (int k=0;k<3;++k) if (a[k]==e[k]) {
        const int u=(k+1)%3,v=(k+2)%3;
        const Maat w=e[u]-a[u];
        if (w!=e[v]-a[v] || !w || w%2) continue;
        return Keuzering{op,index,k,{a[u]+w/2,a[v]+w/2,w/2},a[k],b.straal};
    }
    return {};
}

Punt eenheid(int k) { Punt n{}; n[k]=1; return n; }

struct Ring {
    Keuzering keuze;
    Id vlaklus,mantellus;
    int richting,zin;
    Maat R;
    Punt midden;
    Id vlakpunt=geen,mantelpunt=geen;
    t::Snede vlakrand,mantelrand;

    t::Torus torus() const { return {midden,eenheid(keuze.k),R,keuze.d}; }
};

std::optional<Ring> zoek(const BRep& b,const Keuzering& a) {
    const auto& hh=b.halfribben;
    for (Id l=0;l<b.lussen.size();++l) {
        const auto& vlak=b.vlakken[b.lussen[l].vlak];
        if (vlak.drager.as!=4 || vlak.drager.normaal!=eenheid(a.k) || vlak.drager.peil!=a.h)
            continue;
        const Id start=b.lussen[l].begin;
        const Id tegen=hh[hh[start].tegen].lus;
        const auto& mantel=b.vlakken[b.lussen[tegen].vlak];
        if (mantel.drager.as!=5+a.k || !(mantel.drager.cirkel==a.c)) continue;
        int p=0;
        Id h=start;
        do {
            const auto& r=b.ribben[hh[h].ribbe];
            const int s=(r.heen==h ? 1:-1)*r.kromme.zin;
            if (r.kromme.as!=5+a.k || !(r.kromme.cirkel==a.c) || (p && s!=p) ||
                hh[hh[hh[h].volgende].tegen].volgende!=hh[h].tegen) break;
            p=s;
            h=hh[h].volgende;
        } while (h!=start);
        if (!p || h!=start) continue;
        // De boog op het vlak loopt in zin p rond de positieve as.
        // Bij een bolle hoek trekken we naar binnen langs beide normalen.
        const auto zin=vlak.zin*mantel.zin*p;
        const Maat R=a.c.r-zin*mantel.zin*a.d;
        Punt m{};
        m[a.k]=a.h-zin*vlak.zin*a.d;
        m[(a.k+1)%3]=a.c.x;
        m[(a.k+2)%3]=a.c.z;
        if (R<=a.d) throw NietOndersteund("afronding vereist een ringtorus");
        return Ring{a,l,tegen,p,zin,R,m};
    }
    return {};
}

Z kw(Maat n) { return Z(n)*n; }

// In het meridiaanvlak ligt de afronding volledig in het vierkant
// tussen de oude hoek en het middelpunt van de rolcirkel.
mal::Doos vak(const Ring& a) {
    const int k=a.keuze.k;
    const auto r=std::max(a.R,a.keuze.c.r);
    mal::Doos b{a.midden,a.midden};
    for (int j=0;j<3;++j) {
        if (j==k) {
            b.a[j]=std::min(b.a[j],a.keuze.h);
            b.b[j]=std::max(b.b[j],a.keuze.h);
        } else {
            b.a[j]-=r;
            b.b[j]+=r;
        }
    }
    return b;
}

bool gescheiden(const Ring& a,const Cirkel& b,Maat straal) {
    const auto [l,h]=std::minmax(a.R,a.keuze.c.r);
    const auto [u,v]=std::minmax(straal,b.r);
    const auto d2=kw(a.keuze.c.x-b.x)+kw(a.keuze.c.z-b.z);
    return vergelijk(d2,kw(h+v))>0 || (l>v && vergelijk(d2,kw(l-v))<0) ||
           (u>h && vergelijk(d2,kw(u-h))<0);
}

void controleer(const mal::Model& m,const Ring& a,const std::vector<Ring>& vorige) {
    const int k=a.keuze.k;
    for (const auto& s:m.dragers) {
        const auto& d=s.d;
        auto deel=vak(a);
        if (!deel.snij(s.doos)) continue;
        if (d.as==4 && d.normaal==eenheid(k) && d.peil==a.keuze.h) continue;
        if (d.as==5+k && (d.cirkel==a.keuze.c || gescheiden(a,d.cirkel,d.cirkel.r))) continue;
        Z binnen,buiten;
        for (int j=0;j<3;++j) if (j!=k) {
            auto l=deel.a[j]-a.midden[j],h=deel.b[j]-a.midden[j];
            binnen+=kw(l>0?l:h<0?h:0);
            buiten+=kw(std::max(-l,h));
        }
        if (vergelijk(binnen,kw(std::max(a.R,a.keuze.c.r)))>0 ||
            vergelijk(buiten,kw(std::min(a.R,a.keuze.c.r)))<0) continue;
        throw NietOndersteund("onvoldoende vrije ruimte voor de ronde rand");
    }
    for (const auto& b:vorige) {
        if (!vak(a).snij(vak(b))) continue;
        if (b.keuze.k==k && gescheiden(a,b.keuze.c,b.R)) continue;
        throw NietOndersteund("overlappende afrondingen");
    }
}

// De oude lussen lopen over dezelfde cirkel, in tegengestelde zin.
// Verschuif de ene radiaal en de andere axiaal. Hun tegenribben worden
// de twee gesloten raaklussen op de torus.
void splits(BRep& b,Ring& a,Id nummer) {
    auto& h=b.halfribben;
    const int k=a.keuze.k;
    const Id vorige=b.lussen[a.mantellus].vlak;
    const Id f=Id(b.vlakken.size()),l=Id(b.lussen.size()),s=b.vlakken[vorige].schil;
    Drager d{-1,0};
    d.definitie=nummer;
    b.vlakken.push_back({d,a.zin,s,{a.mantellus,l}});
    b.schillen[s].vlakken.push_back(f);
    const Id begin=b.lussen[a.vlaklus].begin;
    b.lussen[a.mantellus].vlak=f;
    auto& rij=b.vlakken[vorige].lussen;
    std::replace(rij.begin(),rij.end(),a.mantellus,l+1);
    const auto start=Id(h.size());
    b.lussen.push_back({start,f});
    b.lussen.push_back({start+1,vorige});
    a.vlakpunt=h[begin].begin;
    a.mantelpunt=Id(b.exact.size());
    Id j=begin;
    do {
        const auto p=h[j].begin;
        auto q=b.exact[p];
        q[k]=a.midden[k];
        b.exact.push_back(q);
        for (int u=0;u<3;++u) if (u!=k) {
            auto& x=b.exact[p][u];
            const Maat r=a.keuze.c.r;
            x=Wortel(x.a*a.R+x.d*a.midden[u]*(r-a.R),x.b*a.R,x.c,x.d*r);
        }
        j=h[j].volgende;
    } while (j!=begin);
    const auto aantal=Id(b.exact.size())-a.mantelpunt;
    for (Id i0=0;i0<aantal;++i0) {
        const Id p=a.mantelpunt+i0,q=a.mantelpunt+(i0+1)%aantal;
        auto& boog=b.ribben[h[j].ribbe].kromme;
        auto kopie=boog;
        boog.cirkel.r=a.R;
        kopie.zin=a.richting;
        kopie.vlak.peil=a.midden[k];
        const Id e=Id(b.ribben.size()),u=Id(h.size());
        b.ribben.push_back({p,q,u,u+1,kopie});
        h.push_back({p,start+2*((i0+1)%aantal),u+1,l,e});
        h.push_back({q,start+2*((i0+aantal-1)%aantal)+1,u,l+1,e});
        j=h[j].volgende;
    }
    const auto torus=a.torus();
    a.vlakrand=t::snij(torus,algebra::vlak(torus.as,a.keuze.h));
    a.mantelrand=t::snij(torus,algebra::cilinder(a.midden,torus.as,a.keuze.c.r));
    for (auto r:{&a.vlakrand,&a.mantelrand})
        if (r->type!=t::Type::raakcirkel || r->stukken.size()!=1 || !r->stukken.front().gesloten)
            throw std::logic_error("onvolledige raakcirkel op torus");
}

i::Grenzen som(const BRep& b,const std::vector<Ring>& ringen,std::size_t bits) {
    const auto [l,h]=detail::malgrenzen(b,bits);
    i::Grenzen uit{l.teller,h.teller,l.noemer/1000000000};
    Z factor;
    for (const auto& a:ringen) {
        t::Randen rand;
        const int p=a.richting*a.zin;
        for (auto& boog:a.mantelrand.bogen) rand.push_back({&boog,p});
        for (auto& boog:a.vlakrand.bogen) rand.push_back({&boog,-p});
        uit=uit+t::flux(a.torus(),rand,bits)*a.zin;
        // De vlakprimitieve van malgrenzen telt per cirkel meteen
        // 2πr²z/3 mee voor de aansluitende cilinder. Verplaats enkel
        // die term naar de werkelijke raakcirkel van de getrimde mantel.
        factor+=(kw(a.keuze.c.r)*a.midden[a.keuze.k]-kw(a.R)*a.keuze.h)*a.richting;
    }
    return uit+i::cilinder(1,1,bits)*(2*factor)/3;
}

// Een open trimlus is na de triangulatie van vlak en cilinder herkenbaar
// aan de ontbrekende tegenkant. Gebruik zijn bestaande indices, ook bij
// ongelijke hoekstappen op de twee cirkels.
Net net(const BRep& grens,const std::vector<Ring>& ringen) {
    auto b=grens;
    for (auto& f:b.vlakken) if (f.drager.as<0) f.lussen.clear();
    auto n=malnet(b);
    std::set<std::pair<Id,Id>> open;
    for (const auto& d:n.driehoeken) for (int j=0;j<3;++j) {
        const Id a=d[j],e=d[(j+1)%3];
        if (!open.erase({e,a}) && !open.emplace(a,e).second)
            throw std::logic_error("dubbele kant bij afgeronde rand");
    }
    std::map<Id,Id> volgende;
    for (auto [a,e]:open)
        if (!volgende.emplace(a,e).second) throw std::logic_error("vertakte raakcirkel");
    auto lus=[&](Id p) {
        Rij rij;
        Id j=p;
        do {
            rij.push_back(j);
            const Id q=volgende.at(j);
            volgende.erase(j);
            j=q;
        } while (j!=p);
        return rij;
    };
    const double pi=pi_d;
    for (const auto& a:ringen) {
        const int k=a.keuze.k,u=(k+1)%3,v=(k+2)%3;
        const double x=double(a.midden[u]),y=double(a.midden[v]);
        const auto vlak=lus(a.vlakpunt);
        auto mantel=lus(a.mantelpunt);
        std::reverse(mantel.begin()+1,mantel.end());
        auto hoek=[&](Id j) {
            const auto& p=n.monsters[j];
            return a.richting*wis::atan2(p[v]-y,p[u]-x);
        };
        const double nul=hoek(vlak.front());
        auto grenshoek=[&](const Rij& rij,std::size_t j) {
            if (j>rij.size()) return 3*pi;
            if (j==rij.size()) return 2*pi;
            const auto w=hoek(rij[j])-nul;
            return w<0?w+2*pi:w;
        };
        auto verbind=[&](const Rij& van,const Rij& tot) {
            for (std::size_t i0=0,j=0;i0<van.size() || j<tot.size();) {
                Id p=van[i0%van.size()],q=tot[j%tot.size()];
                if (grenshoek(van,i0+1)<=grenshoek(tot,j+1))
                    n.driehoeken.push_back({p,van[(++i0)%van.size()],q});
                else n.driehoeken.push_back({p,tot[(++j)%tot.size()],q});
            }
        };
        const Rij& basis=vlak.size()>mantel.size()?vlak:mantel;
        const Id aantal=std::max(Id(4),Id(std::ceil(pi*std::sqrt(double(a.keuze.d))/160)));
        auto vorige=mantel;
        for (Id j=1;j<aantal;++j) {
            const double w=j*pi/(2*aantal);
            const double r=double(a.R)+double(a.keuze.c.r-a.R)*wis::cos(w);
            const double z=double(a.midden[k])+double(a.keuze.h-a.midden[k])*wis::sin(w);
            Rij nu;
            nu.reserve(basis.size());
            for (Id i0:basis) {
                const double t0=hoek(i0)*a.richting;
                nu.push_back(Id(n.monsters.size()));
                auto& p=n.monsters.emplace_back();
                p[k]=z; p[u]=x+r*wis::cos(t0); p[v]=y+r*wis::sin(t0);
            }
            verbind(vorige,nu);
            vorige=std::move(nu);
        }
        verbind(vorige,vlak);
    }
    if (!volgende.empty()) throw std::logic_error("onverwerkte rand in torusnet");
    return n;
}
} // namespace

std::optional<BRep> ringrand(const std::vector<Bewerking>& ops,Namen* namen) {
    if (ops.empty() || ops[0].soort!=Soort::basis) return {};
    if (auto b=rolrand(ops,namen)) return b;
    auto begin=Id(ops.size());
    while (begin && ops[begin-1].soort==Soort::afrond && ops[begin-1].keuze==Keuze::randen)
        --begin;
    if (!begin || begin==ops.size()) return {};
    std::vector<Keuzering> gekozen;
    for (Id i0=begin;i0<ops.size();++i0) {
        for (Id j=0;j<ops[i0].randen.size();++j)
            if (auto q=keuze(ops[i0],i0,j)) gekozen.push_back(*q);
    }
    if (gekozen.empty()) return {};

    auto lokaal=ops;
    bool cilinder=false;
    for (auto& op:lokaal) {
        if (op.draai || op.plaats || op.eenheid!=1 || op.soort==Soort::snij ||
            op.soort==Soort::afrond_alles) return {};
        op.algemeen=false;
        if (op.soort==Soort::afrond || op.soort==Soort::afschuin) continue;
        if (op.vorm==Vorm::box && !op.straal) continue;
        if (op.vorm!=Vorm::cyl && op.vorm!=Vorm::box) return {};
        cilinder=true;
        if (op.richting==Punt{}) continue;
        int k=0;
        while (k<3 && !op.richting[k]) ++k;
        if (k==3 || op.richting[(k+1)%3] || op.richting[(k+2)%3]) return {};
        if (op.lengte<=0 || op.lengte>limiet || op.hoek[k]<-limiet || op.hoek[k]>limiet)
            throw NietOndersteund("cilinder buiten lokaal bereik");
        op.as=k;
        op.maten[k]=op.lengte;
        if (op.richting[k]<0) op.hoek[k]-=op.lengte;
    }
    if (!cilinder) return {};

    // Behoud de oorspronkelijke index ook bij een gemengde selectie van
    // rechte en ronde randen. Bevries alle lussen vóór het afknippen.
    std::vector<Rij> posities(lokaal.size()-begin);
    for (Id i0=begin;i0<lokaal.size();++i0) {
        auto& b=lokaal[i0];
        auto& pos=posities[i0-begin];
        for (Id j=0;j<b.randen.size();++j) if (!keuze(b,i0,j)) {
            b.randen[pos.size()]=b.randen[j];
            pos.push_back(j);
        }
        b.randen.resize(pos.size());
    }
    std::vector<Genegeerd> gemist;
    Rij bronnen;
    const auto model=mal::model_van(lokaal,bronnen,gemist,namen!=nullptr);
    for (auto& g:gemist)
        if (g.bewerking>=begin) g.index=posities[g.bewerking-begin].at(g.index);
    mal::Makers makers;
    auto b=mal::verbind(model,mal::sneden(model,namen?&makers:nullptr));
    std::vector<Ring> ringen;
    for (const auto& q:gekozen) {
        if (q.d<=0 || q.d>limiet) throw std::invalid_argument("ongeldige straal afronding");
        auto a=zoek(b,q);
        if (!a) {
            gemist.push_back({q.op,q.index,"geen volledige ronde hoekribbe"});
            continue;
        }
        auto it=std::find_if(ringen.begin(),ringen.end(),[&](const auto& r){return r.vlaklus==a->vlaklus;});
        if (it!=ringen.end()) {
            if (it->keuze.op!=q.op) gemist.push_back({q.op,q.index,"rand al afgerond"});
            continue;
        }
        if (b.plaats) throw NietOndersteund("contact op grens vóór afronding");
        controleer(model,*a,ringen);
        ringen.push_back(std::move(*a));
    }
    if (ringen.empty()) return {};
    if (namen) mal::benoem(model,lokaal,bronnen,b,*namen,&makers);
    b.genegeerd=std::move(gemist);
    std::vector<algebra::Drager> dragers;
    for (auto& a:ringen) {
        splits(b,a,Id(dragers.size()));
        dragers.push_back(algebra::torus(a.midden,eenheid(a.keuze.k),a.R,a.keuze.d));
        if (namen) namen->vlakken.push_back(std::to_string(a.keuze.op)+":afrond:torus");
    }
    if (namen) mal::benoem_ribben(b,b.exact,*namen);
    BRep uit;
    uit.vrij=std::make_shared<Geometrie>();
    neem_grens_over(uit,b,dragers);
    const auto bron=std::make_shared<const BRep>(std::move(b));
    const auto rij=std::make_shared<const std::vector<Ring>>(std::move(ringen));
    uit.vrij->bereken=[bron,rij](std::size_t bits) { return som(*bron,*rij,bits); };
    uit.vrij->net=[bron,rij](const BRep&) { return net(*bron,*rij); };
    return uit;
}
} // namespace wkern::vrij
