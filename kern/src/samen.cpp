// Losse of geneste schillen samenvoegen nadat bewezen is dat ze elkaar niet raken.
#include "telprofiel.h"
#include "samen.h"
#include "klassefilter.h"
#include "vrij.h"
#include "omwenteling.h"
#include "mal.h"
#include "dwars.h"
#include <algorithm>
#include <charconv>

namespace wkern::vrij {
namespace {
using namespace dwarsvlak;
bool rond(const Bewerking& b) { return b.vorm==Vorm::kegel || b.vorm==Vorm::cyl; }
Q eind(const Bewerking& b) { return b.vorm==Vorm::cyl ? b.straal:b.eindstraal; }
Q grootste(Q a,Q b) { return vergelijk(a,b)>0 ? a:b; }
Q kleinste(Q a,Q b) { return vergelijk(a,b)<0 ? a:b; }

// Bol en eindige omwentelingskegel. In het meridiaanvlak door het
// bolcentrum ligt het dichtstbijzijnde punt op een van drie lijnstukken.
// De as zelf behoort niet tot de grens.
enum class Ligging { onbekend, los, eerste_binnen, tweede_binnen };
Ligging bol_as(const Bewerking& bol,const Bewerking& as) {
    auto u=vector(bol.hoek)-vector(as.hoek),v=vector(as.richting);
    auto h=in(u,v)/norm(v),rho=Q::wortel((in(u,u)-h*h).breuk());
    Q a=as.straal,b=eind(as),H=as.lengte,r2=kw(bol.straal);
    if (vergelijk(kw(h)+kw(rho+a),r2)<=0 && vergelijk(kw(h-H)+kw(rho+b),r2)<=0)
        return Ligging::tweede_binnen;
    auto l=kw(h)+kw(grootste(0,rho-a)),t=kw(h-H)+kw(grootste(0,rho-b));
    auto k=kleinste(1,grootste(0,(h*H+(rho-a)*(b-a))/(H*H+kw(b-a))));
    auto m=kw(h-k*H)+kw(rho-a-k*(b-a));
    if (vergelijk(kleinste(kleinste(l,t),m),r2)<0) return Ligging::onbekend;
    return h.teken()>0 && vergelijk(h,H)<0 && vergelijk((rho-a)*H,(b-a)*h)<0 ?
        Ligging::eerste_binnen : Ligging::los;
}

// Steunwaarde van een blok of van de convexe omhulling van de twee
// eindschijven. De projectie van een schijf is een gesloten interval.
Q steun(const Bewerking& b,const V& n) {
    auto d=in(vector(b.hoek),n);
    if (b.vorm==Vorm::box) {
        for (int j=0;j<3;++j) if (n[j].teken()>0) d=d+n[j]*b.maten[j];
        return d;
    }
    auto v=vector(b.richting);
    auto h=in(v,n)/norm(v),s=Q::wortel((in(n,n)-h*h).breuk());
    return d+grootste(s*b.straal,s*eind(b)+h*b.lengte);
}
bool bevat(const Bewerking& a,const Bewerking& b) {
    if (a.vorm==Vorm::box) {
        for (int j=0;j<3;++j) {
            V n{}; n[j]=1;
            if (vergelijk(steun(b,n),Q(a.hoek[j])+a.maten[j])>=0 ||
                vergelijk(-steun(b,n*(-1)),a.hoek[j])<=0) return false;
        }
        return true;
    }
    auto u=vector(a.richting);
    u=u*(Q(1)/norm(u));
    auto past=[&](V p,Q r,Q uitslag) {
        auto d=p-vector(a.hoek);
        auto h=in(u,d);
        Q H=a.lengte;
        if (vergelijk(h,uitslag)<=0 || vergelijk(h+uitslag,H)>=0) return false;
        auto k=(eind(a)-a.straal)/H;
        auto ruimte=a.straal+h*k-absq(k)*uitslag-r;
        return ruimte.teken()>0 && vergelijk(in(d,d)-h*h,kw(ruimte))<0;
    };
    if (b.vorm==Vorm::box) {
        for (int j=0;j<8;++j) {
            auto p=vector(b.hoek);
            for (int k=0;k<3;++k) if (j&(1<<k)) p[k]=p[k]+b.maten[k];
            if (!past(p,0,0)) return false;
        }
        return true;
    }
    auto p=vector(b.hoek),v=vector(b.richting);
    v=v*(Q(1)/norm(v));
    auto s=Q::wortel((1-kw(in(u,v))).breuk());
    return past(p,b.straal,s*b.straal) && past(p-v*(-Q(b.lengte)),eind(b),s*eind(b));
}
Ligging paar(const Bewerking& a,const Bewerking& b) {
    if (a.vorm==Vorm::bol && rond(b)) return bol_as(a,b);
    if (b.vorm==Vorm::bol && rond(a)) {
        auto x=bol_as(b,a);
        if (x==Ligging::eerste_binnen) return Ligging::tweede_binnen;
        if (x==Ligging::tweede_binnen) return Ligging::eerste_binnen;
        return x;
    }
    if ((a.vorm!=Vorm::box && !rond(a)) || (b.vorm!=Vorm::box && !rond(b))) return Ligging::onbekend;
    std::vector<V> richtingen{{1,0,0},{0,1,0},{0,0,1}};
    if (rond(a)) richtingen.push_back(vector(a.richting));
    if (rond(b)) richtingen.push_back(vector(b.richting));
    if (rond(a) && rond(b)) richtingen.push_back(uit(vector(a.richting),vector(b.richting)));
    for (auto& n:richtingen) for (int j:{-1,1})
        if ((steun(a,n*j)+steun(b,n*(-j))).teken()<0) return Ligging::los;
    if (bevat(a,b)) return Ligging::tweede_binnen;
    if (bevat(b,a)) return Ligging::eerste_binnen;
    return Ligging::onbekend;
}
// -1 geheel in materiaal, +1 geheel erbuiten, 0 onbeslist.
int klasse_exact(const Bewerking& b,Punt p,Maat r) {
    auto u=vector(p)-vector(b.hoek);
    if (b.vorm==Vorm::box) {
        bool binnen=true;
        Q d2;
        for (int j=0;j<3;++j) {
            Q laag=u[j],hoog=Q(b.maten[j])-u[j];
            if (vergelijk(laag,r)<=0 || vergelijk(hoog,r)<=0) binnen=false;
            if (laag.teken()<0) d2=d2+kw(laag);
            if (hoog.teken()<0) d2=d2+kw(hoog);
        }
        return binnen ? -1:vergelijk(d2,kw(r))>0 ? 1:0;
    }
    if (b.vorm==Vorm::bol) {
        auto d2=in(u,u);
        if (vergelijk(d2,kw(Q(b.straal)+r))>0) return 1;
        return b.straal>r && vergelijk(d2,kw(Q(b.straal)-r))<0 ? -1:0;
    }
    if (b.vorm==Vorm::cyl || b.vorm==Vorm::kegel) {
        auto a=vector(b.richting);
        Q h=in(a,u)/norm(a),d2=in(u,u)-h*h;
        if (vergelijk(h,-Q(r))<0 || vergelijk(h,Q(b.lengte)+r)>0) return 1;
        if (vergelijk(d2,kw(Q(std::max(b.straal,b.eindstraal))+r))>0) return 1;
        Q klein=b.vorm==Vorm::cyl ? b.straal:std::min(b.straal,b.eindstraal);
        if (vergelijk(h,r)>0 && vergelijk(h,Q(b.lengte)-r)<0 &&
            vergelijk(klein,r)>0 && vergelijk(d2,kw(klein-r))<0) return -1;
        return 0;
    }
    return bolgebied(b,p,r);
}

int klasse(const Bewerking& b,Punt p,Maat r) {
    if (b.vorm==Vorm::bol || rond(b)) {
        auto snel=bolklasse(b,p,r);
        if (snel.teken!=2) {
            WK_EXACT(snel.teken,klasse_exact(b,p,r));
            if (snel.geheel) WK_TEL(paar,geheeldouble); else WK_TEL(paar,semi);
            return snel.teken;
        }
        WK_TEL(paar,geheel);
    }
    return klasse_exact(b,p,r);
}

int malgebied(std::vector<Bewerking> ops,Punt p,Maat r) {
    for (auto& b:ops) {
        b.algemeen=false;
        if (b.eenheid!=1 || b.soort==Soort::snij || b.soort==Soort::afrond_alles ||
            b.vorm==Vorm::bol || b.vorm==Vorm::kegel || b.vorm==Vorm::torus || b.vorm==Vorm::omw)
            return 0;
        if (b.vorm==Vorm::cyl && b.maten[b.as]!=b.lengte) return 0;
    }
    std::vector<Id> bron;
    std::vector<Genegeerd> genegeerd;
    auto model=mal::model_van(ops,bron,genegeerd,false);
    std::vector<int> kant;
    for (auto& steun:model.dragers) {
        auto& d=steun.d;
        int teken=0;
        if (d.as==4) {
            auto n=vector(d.normaal);
            auto t=in(n,vector(p))-d.peil;
            if (vergelijk(t*t,in(n,n)*r*r)>0) teken=t.teken();
        } else if (d.as>=5 && d.as<=7) {
            auto a=d.as-5;
            auto t=kw(Q(p[(a+1)%3])-d.cirkel.x)+kw(Q(p[(a+2)%3])-d.cirkel.z);
            if (vergelijk(t,kw(Q(d.cirkel.r)+r))>0) teken=1;
            if (d.cirkel.r>r && vergelijk(t,kw(Q(d.cirkel.r)-r))<0) teken=-1;
        }
        kant.push_back(teken);
    }
    for (auto it=model.delen.rbegin();it!=model.delen.rend();++it) {
        bool buiten=false,onbekend=false;
        for (auto e:it->eisen) {
            buiten|=kant[e.i]==-e.teken;
            onbekend|=!kant[e.i];
        }
        if (!buiten) return onbekend ? 0:it->vult ? -1:1;
    }
    return 1;
}

int materiaal(const std::vector<Bewerking>& ops,Punt p,Maat r) {
    for (auto& b:ops)
        if (b.soort==Soort::afrond || b.soort==Soort::afschuin || b.vorm==Vorm::prisma)
            return malgebied(ops,p,r);
    int m=1;
    for (auto& b:ops) {
        if (b.soort==Soort::afrond_alles) return 0;
        auto t=klasse(b,p,r);
        if (b.soort==Soort::min) m=std::max(m,-t);
        else if (b.soort==Soort::snij) m=std::max(m,t);
        else m=std::min(m,t);
    }
    return m;
}

}

// Deel geen veranderlijke schilgegevens tussen het origineel en de som.
// Behoud de twee exacte lokale kaarten, ook als beide een eigen
// algebraïsche asnorm en een andere schaal hebben.
BRep voeg_schillen(BRep a,BRep b,bool holte) {
    auto ga=a.vrij,gb=b.vrij;
    if (ga->snijgrens || gb->snijgrens) throw NietOndersteund("samengestelde snijgrens");
    if (ga->meridiaan || gb->meridiaan || ga->torushelften!=Punt{} || gb->torushelften!=Punt{} ||
        ga->bocht!=Punt{} || gb->bocht!=Punt{} || ga->ringsnede || gb->ringsnede)
        throw NietOndersteund("samengestelde toruskaart");
    auto g=std::make_shared<Geometrie>(*ga);
    g->bereken=[ga,gb,holte](std::size_t p) {
        auto x=ga->bereken(p),y=gb->bereken(p);
        return holte ? x-y:x+y;
    };
    g->net=[a,b,holte](const BRep&) {
        Net x,y;
        if (!a.vlakken.empty()) x=a.vrij->net(a);
        if (!b.vlakken.empty()) y=b.vrij->net(b);
        auto n=Id(x.monsters.size());
        x.monsters.insert(x.monsters.end(),y.monsters.begin(),y.monsters.end());
        for (auto t:y.driehoeken) {
            for (auto& i:t) i+=n;
            if (holte) std::swap(t[1],t[2]);
            x.driehoeken.push_back(t);
        }
        return x;
    };
    a.vrij=g;
    Id d=Id(g->dragers.size()),c=Id(g->krommen.size()),p=Id(g->knopen.size());
    Id v=Id(a.vlakken.size()),s=Id(a.schillen.size()),r=Id(a.ribben.size());
    Id h=Id(a.halfribben.size()),l=Id(a.lussen.size());
    g->kaarten.push_back({d,p,gb->oorsprong,gb->as,gb->maat,gb->verschuiving});
    for (auto k:gb->kaarten) {
        k.drager+=d; k.knoop+=p; g->kaarten.push_back(k);
    }
    g->dragers.insert(g->dragers.end(),gb->dragers.begin(),gb->dragers.end());
    g->krommen.insert(g->krommen.end(),gb->krommen.begin(),gb->krommen.end());
    g->knopen.insert(g->knopen.end(),gb->knopen.begin(),gb->knopen.end());
    for (auto& [i,k]:gb->radialen) g->radialen.emplace(i+d,k);
    for (auto& [i,k]:gb->kappen) {
        Eindkap e{k.as,k.hoogte,{},k.extra,k.asparameter,k.centrum};
        for (auto& [j,q]:k.lokaal) e.lokaal.emplace(j+p,q);
        g->kappen.emplace(i+d,std::move(e));
    }
    for (auto e:b.ribben) {
        e.a+=p; e.b+=p; e.heen+=h; e.terug+=h;
        if (e.kromme.definitie!=geen) e.kromme.definitie+=c;
        a.ribben.push_back(e);
    }
    auto& rij=b.halfribben;
    a.halfribben.resize(h+rij.size());
    for (Id j=0;j<rij.size();++j) {
        auto& e=rij[j];
        if (!holte) a.halfribben[h+j]={e.begin+p,e.volgende+h,e.tegen+h,e.lus+l,e.ribbe+r};
        else {
            auto k=rij[e.volgende].tegen;
            a.halfribben[h+k]={rij[k].begin+p,e.tegen+h,e.volgende+h,e.lus+l,rij[k].ribbe+r};
        }
    }
    for (auto t:b.lussen)
        a.lussen.push_back({h+(holte ? rij[t.begin].tegen:t.begin),t.vlak+v});
    for (auto t:b.vlakken) {
        for (auto& i:t.lussen) i+=l;
        if (holte) t.zin=-t.zin;
        t.schil+=s; t.drager.definitie+=d;
        a.vlakken.push_back(t);
    }
    for (auto t:b.schillen) {
        for (auto& i:t.vlakken) i+=v;
        t.holte^=holte;
        a.schillen.push_back(t);
    }
    return a;
}

std::optional<BRep> samen(const std::vector<Bewerking>& ops) {
    if (ops.size()<2) return {};
    auto b=ops.back();
    if (b.soort!=Soort::snij && b.soort!=Soort::min && b.soort!=Soort::plus) return {};
    if (ops.size()==2) {
        auto ligging=paar(ops.front(),b);
        if (ligging!=Ligging::onbekend) {
            auto op=b.soort;
            b.soort=Soort::basis;
            auto eerste=[&] { return vrij::bouw({ops.front()}); };
            auto tweede=[&] { return vrij::bouw({b}); };
            if (ligging==Ligging::los) {
                if (op==Soort::plus) return voeg_schillen(eerste(),tweede(),false);
                if (op==Soort::min) return eerste();
            } else if (ligging==Ligging::eerste_binnen) {
                if (op!=Soort::min) return op==Soort::snij ? eerste():tweede();
            } else {
                if (op==Soort::min) return voeg_schillen(eerste(),tweede(),true);
                return op==Soort::snij ? tweede():eerste();
            }
            BRep leeg;
            leeg.vrij=std::make_shared<Geometrie>();
            leeg.vrij->bereken=[](std::size_t){return G{};};
            return leeg;
        }
    }
    Maat r=b.straal;
    if (b.vorm==Vorm::kegel || b.vorm==Vorm::cyl) {
        // Een omhullende bol volstaat om volledige insluiting of
        // scheiding te bewijzen, ook met schuine assen.
        Z t=std::max(b.straal,b.eindstraal);
        Z a=t*t+Z(b.lengte)*b.lengte;
        auto n=a.wortel_vloer();
        if (vergelijk(n*n,a)) n+=1;
        auto tekst=n.tekst();
        if (std::from_chars(tekst.data(),tekst.data()+tekst.size(),r).ec!=std::errc{}) return {};
    } else if (b.vorm!=Vorm::bol) return {};
    std::vector<Bewerking> deel(ops.begin(),ops.end()-1);
    auto m=materiaal(deel,b.hoek,r);
    if (!m) return {};
    const auto op=b.soort;
    b.soort=Soort::basis;
    if (op==Soort::snij) {
        if (m<0) return vrij::bouw({b});
        BRep leeg;
        leeg.vrij=std::make_shared<Geometrie>();
        leeg.vrij->bereken=[](std::size_t){return G{};};
        return leeg;
    }
    auto a=vrij::bouw(deel);
    if ((op==Soort::min)==(m>0)) return a;
    return voeg_schillen(std::move(a),vrij::bouw({b}),m<0);
}
}
