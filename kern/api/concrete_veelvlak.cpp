// Allplan-pariteit: overgang tussen een net (Polyhedron3D) en de exacte B-rep (BRep3D).
//   veelvlak:     het net van de weergave met gedeelde hoekpunten; een vlak vlak zonder gaten blijft één veelhoek.
//   uit_veelvlak: vlakke buren in hetzelfde vlak worden één vlak; de grens tussen twee vlakken is één
//                 ribbe per recht stuk (doorlopende knikloze punten vallen weg); het lichaam is exact
//                 het veelvlak (geen benadering).
#include "concrete_pariteit.h"
#include <algorithm>
#include <cmath>
#include <map>
#include <set>

namespace concrete {
using namespace pariteit;

Veelvlak veelvlak(const Lichaam& l) {
    eis(!l.leeg(),"veelvlak: leeg lichaam");
    eis(!is_open(l),"veelvlak: open vlakkenlichaam");
    const auto& g=vorm(l,"veelvlak");
    // Het gesloten net van de kern (zoals voor STL en de meting): gedeelde randmonsters, waterdicht.
    const wkern::Net net=vang("veelvlak",[&]{ return nurbs::trianguleer(g); });
    Veelvlak v;
    std::map<std::array<double,3>,int> nummer;
    std::vector<int> naar(net.monsters.size());
    for (std::size_t i=0;i<naar.size();++i) {
        auto [it,nieuw]=nummer.try_emplace(net.monsters[i],int(v.punten.size()));
        if (nieuw) v.punten.push_back({net.monsters[i][0]*1e-3,net.monsters[i][1]*1e-3,net.monsters[i][2]*1e-3}); // net in µm
        naar[i]=it->second;
    }
    std::vector<std::array<int,3>> drie;
    for (auto& d:net.driehoeken) {
        const std::array<int,3> x{naar[d[0]],naar[d[1]],naar[d[2]]};
        if (x[0]!=x[1] && x[1]!=x[2] && x[2]!=x[0]) drie.push_back(x);
    }
    // Driehoeken in hetzelfde vlak, aan elkaar grenzend, worden één veelhoek (als hun rand één lus is).
    double schaal=0;
    for (auto& p:v.punten) schaal=std::max(schaal,lengte(min(p,v.punten.front())));
    const double tol=1e-12*std::max(1.,schaal);
    const std::size_t nd=drie.size();
    std::vector<P> n(nd);
    std::vector<double> h(nd);
    std::map<std::pair<int,int>,std::size_t> zijde;
    for (std::size_t t=0;t<nd;++t) {
        const P a=v.punten[std::size_t(drie[t][0])],b=v.punten[std::size_t(drie[t][1])],c=v.punten[std::size_t(drie[t][2])];
        const P x=uitp(min(b,a),min(c,a));
        const double lx=lengte(x);
        n[t]=lx>0?maal(x,1/lx):x;
        h[t]=inp(n[t],a);
        for (int k=0;k<3;++k) zijde[{drie[t][std::size_t(k)],drie[t][std::size_t((k+1)%3)]}]=t;
    }
    for (auto& [e,t]:zijde) eis(zijde.count({e.second,e.first})==1,"veelvlak: net niet gesloten");
    std::vector<std::size_t> gb(nd);
    for (std::size_t t=0;t<nd;++t) gb[t]=t;
    auto vind=[&](std::size_t i){ while (gb[i]!=i) i=gb[i]=gb[gb[i]]; return i; };
    for (auto& [e,t]:zijde) {
        const std::size_t u=zijde.at({e.second,e.first});
        if (lengte(min(n[t],n[u]))<=1e-12 && std::abs(h[t]-h[u])<=tol) {
            const auto a=vind(t),b=vind(u);
            if (a!=b) gb[std::max(a,b)]=std::min(a,b);
        }
    }
    std::map<std::size_t,std::vector<std::size_t>> gebied;
    for (std::size_t t=0;t<nd;++t) gebied[vind(t)].push_back(t);
    for (auto& [w,ts]:gebied) {
        std::map<int,int> volgende;
        bool ok=true;
        for (auto t:ts) for (int k=0;k<3;++k) {
            const int a=drie[t][std::size_t(k)],b=drie[t][std::size_t((k+1)%3)];
            if (vind(zijde.at({b,a}))==w) continue;
            if (volgende.count(a)) ok=false;
            volgende[a]=b;
        }
        if (ok && ts.size()>1) {
            std::vector<int> lus{volgende.begin()->first};
            while (lus.size()<=volgende.size()) {
                const int x=volgende[lus.back()];
                if (x==lus.front()) break;
                lus.push_back(x);
            }
            if (lus.size()==volgende.size()) { v.vlakken.push_back(lus); continue; }
        }
        for (auto t:ts) v.vlakken.push_back({drie[t][0],drie[t][1],drie[t][2]});
    }
    return v;
}

Lichaam uit_veelvlak(const Veelvlak& v) {
    eis(v.punten.size()>=4 && v.vlakken.size()>=4,"uit veelvlak: te weinig punten of vlakken");
    return vang("uit veelvlak",[&]{
        const int np_=int(v.punten.size());
        double schaal=0;
        for (auto& p:v.punten) for (auto& q:{v.punten.front()}) schaal=std::max(schaal,lengte(min(p,q)));
        eis(schaal>0,"uit veelvlak: alle punten gelijk");
        const double tol=1e-9*schaal;
        // Normaal (Newell) en vlakheid per veelhoek.
        const std::size_t nf=v.vlakken.size();
        std::vector<P> n(nf);
        std::vector<double> h(nf);
        std::map<std::pair<int,int>,std::size_t> rand; // gerichte ribbe -> vlak
        for (std::size_t f=0;f<nf;++f) {
            const auto& r=v.vlakken[f];
            eis(r.size()>=3,"uit veelvlak: vlak met minder dan drie punten");
            P s{};
            for (std::size_t i=0;i<r.size();++i) {
                eis(r[i]>=0 && r[i]<np_,"uit veelvlak: onbekend punt");
                const P a=v.punten[std::size_t(r[i])],b=v.punten[std::size_t(r[(i+1)%r.size()])];
                s=plus(s,uitp(a,b));
                eis(rand.emplace(std::pair<int,int>{r[i],r[(i+1)%r.size()]},f).second,"uit veelvlak: ribbe twee keer in dezelfde zin (niet gericht of niet variëteit)");
            }
            n[f]=eenheid(s,"uit veelvlak (vlak zonder oppervlak)");
            h[f]=inp(n[f],v.punten[std::size_t(r[0])]);
            for (int i:r) eis(std::abs(inp(n[f],v.punten[std::size_t(i)])-h[f])<=tol,"uit veelvlak: vlak niet vlak");
        }
        for (auto& [e,f]:rand) eis(rand.count({e.second,e.first})==1,"uit veelvlak: net niet gesloten");
        // Gebieden: buren in hetzelfde vlak.
        std::vector<std::size_t> gb(nf);
        for (std::size_t f=0;f<nf;++f) gb[f]=f;
        auto vind=[&](std::size_t i){ while (gb[i]!=i) i=gb[i]=gb[gb[i]]; return i; };
        for (auto& [e,f]:rand) {
            const std::size_t g=rand.at({e.second,e.first});
            if (lengte(min(n[f],n[g]))<=1e-12 && std::abs(h[f]-h[g])<=tol) {
                const auto a=vind(f),b=vind(g);
                if (a!=b) gb[std::max(a,b)]=std::min(a,b);
            }
        }
        // Grensribben (tussen twee gebieden) en de gebieden rond elk punt.
        std::map<int,std::set<std::size_t>> rond;
        std::map<int,std::vector<std::pair<int,int>>> uit; // punt -> uitgaande grensribben
        std::vector<std::pair<int,int>> grens;
        for (auto& [e,f]:rand) {
            rond[e.first].insert(vind(f));
            if (vind(f)!=vind(rand.at({e.second,e.first}))) { grens.push_back(e); uit[e.first].push_back(e); }
        }
        auto knik=[&](int p) { return rond[p].size()!=2 || uit[p].size()!=2; };
        // Ketens: grensribben tussen knikpunten met hetzelfde paar gebieden; rechte stukken samen.
        auto paar=[&](std::pair<int,int> e){ return std::pair<std::size_t,std::size_t>{vind(rand.at(e)),vind(rand.at({e.second,e.first}))}; };
        std::map<std::pair<int,int>,std::vector<int>> keten; // eerste gerichte ribbe -> punten
        std::set<std::pair<int,int>> gedaan;
        auto volg=[&](std::pair<int,int> e) {
            std::vector<int> pt{e.first};
            const auto pr=paar(e);
            while (true) {
                gedaan.insert(e);
                pt.push_back(e.second);
                if (knik(e.second) || e.second==pt.front()) break;
                std::pair<int,int> nx{-1,-1};
                for (auto& x:uit[e.second]) if (paar(x)==pr) nx=x;
                eis(nx.first>=0,"uit veelvlak: grens zonder vervolg");
                e=nx;
            }
            return pt;
        };
        for (auto& e:grens) if (!gedaan.count(e) && knik(e.first)) keten[e]=volg(e);
        // Gesloten zonder knik: begin in de hoek met het kleinste nummer (in beide zinnen dezelfde).
        for (auto& e:grens) if (!gedaan.count(e)) {
            auto pt=volg(e);
            pt.pop_back();
            const std::size_t m=pt.size();
            std::size_t s=m;
            for (std::size_t i=0;i<m;++i) {
                const P a=v.punten[std::size_t(pt[(i+m-1)%m])],b=v.punten[std::size_t(pt[i])],c=v.punten[std::size_t(pt[(i+1)%m])];
                const bool hoek=lengte(uitp(min(b,a),min(c,b)))>1e-12*lengte(min(b,a))*lengte(min(c,b));
                if (hoek && (s==m || pt[i]<pt[s])) s=i;
            }
            eis(s<m,"uit veelvlak: gesloten grens zonder hoek");
            std::rotate(pt.begin(),pt.begin()+std::ptrdiff_t(s),pt.end());
            pt.push_back(pt.front());
            keten[{pt[0],pt[1]}]=pt;
        }
        // Rechte stukken: alleen de punten waar de richting verandert (zelfde keuze voor beide zinnen).
        auto recht=[&](const std::vector<int>& pt) {
            std::vector<int> r{pt.front()};
            for (std::size_t i=1;i+1<pt.size();++i) {
                const P a=v.punten[std::size_t(r.back())],b=v.punten[std::size_t(pt[i])],c=v.punten[std::size_t(pt[i+1])];
                const P x=uitp(min(b,a),min(c,b));
                if (lengte(x)>1e-12*lengte(min(b,a))*lengte(min(c,b))) r.push_back(pt[i]);
            }
            r.push_back(pt.back());
            return r;
        };
        std::map<std::pair<int,int>,std::vector<int>> stukken;
        for (auto& [e,pt]:keten) {
            const std::pair<int,int> terug{pt[pt.size()-1],pt[pt.size()-2]};
            auto it=stukken.find(terug);
            if (it!=stukken.end()) { auto r=it->second; std::reverse(r.begin(),r.end()); stukken[e]=r; }
            else stukken[e]=recht(pt);
        }
        // Per gebied de lussen van ketens.
        std::map<std::size_t,std::vector<std::pair<int,int>>> per_gebied;
        for (auto& [e,pt]:keten) per_gebied[paar(e).first].push_back(e);
        nurbs::Lichaam g;
        for (auto& [gebied,ketens]:per_gebied) {
            std::multimap<int,std::pair<int,int>> begin;
            for (auto& e:ketens) begin.emplace(e.first,e);
            std::set<std::pair<int,int>> klaar;
            std::vector<nurbs::Lus> lussen;
            std::vector<double> opp;
            for (auto& e0:ketens) if (!klaar.count(e0)) {
                nurbs::Lus lus;
                std::vector<P> poly;
                auto e=e0;
                while (true) {
                    klaar.insert(e);
                    const auto& pt=stukken.at(e);
                    for (std::size_t i=0;i+1<pt.size();++i) {
                        lus.push_back(nurbs::lijn(np(v.punten[std::size_t(pt[i])]),np(v.punten[std::size_t(pt[i+1])])));
                        poly.push_back(v.punten[std::size_t(pt[i])]);
                    }
                    const int eind=keten.at(e).back();
                    if (eind==e0.first) break;
                    auto [a,b]=begin.equal_range(eind);
                    eis(std::distance(a,b)==1,"uit veelvlak: gebied raakt zichzelf in een punt");
                    e=a->second;
                    eis(!klaar.count(e),"uit veelvlak: lus sluit niet");
                }
                P s{};
                for (std::size_t i=0;i<poly.size();++i) s=plus(s,uitp(poly[i],poly[(i+1)%poly.size()]));
                opp.push_back(inp(s,n[gebied]));
                lussen.push_back(std::move(lus));
            }
            std::size_t buiten=0;
            for (std::size_t i=0;i<lussen.size();++i) if (opp[i]>opp[buiten]) buiten=i;
            eis(opp[buiten]>0,"uit veelvlak: gebied zonder buitenrand");
            std::vector<nurbs::Lus> gaten;
            for (std::size_t i=0;i<lussen.size();++i) if (i!=buiten) {
                eis(opp[i]<0,"uit veelvlak: gebied met twee buitenranden");
                gaten.push_back(lussen[i]);
            }
            g.vlak(lussen[buiten],gaten);
        }
        eis(gerichte_inhoud(g)>0,"uit veelvlak: vlakken naar binnen gericht");
        return vrij_lichaam(std::move(g));
    });
}

} // namespace concrete
