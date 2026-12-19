// Net van de mal: vlakken en cirkelmantels trianguleren met gedeelde randmonsters.
#include "kern.h"
#include "netinstelling.h"

#include <algorithm>
#include <cmath>
#include <map>
#include <utility>
#include "wis.h"

namespace wkern {
namespace {

using Monster = std::array<double,3>;
using Rij = std::vector<Id>;
using Tak = std::array<Maat,4>;
struct Kruising : std::logic_error { using std::logic_error::logic_error; };

// Exacte terugval op de binaire netcoördinaten.
int draai(double ax, double ay, double bx, double by, double cx, double cy) {
    if ((ax == bx && ax == cx) || (ay == by && ay == cy)) return 0;
    const double l = (bx-ax)*(cy-ay), r = (by-ay)*(cx-ax);
    if (std::abs(l-r) > (std::abs(l)+std::abs(r))*0x1p-49) return l > r ? 1 : -1;
    const double getal[]{ax,ay,bx,by,cx,cy};
    int exp[6], kleinste = 0;
    Maat mantisse[6];
    for (int i = 0; i < 6; ++i) {
        mantisse[i] = Maat(std::ldexp(std::frexp(getal[i],exp+i),53));
        kleinste = std::min(kleinste,exp[i]);
    }
    auto g = [&](int i) { return Geheel(mantisse[i]).schuif(exp[i]-kleinste); };
    auto x = g(0), y = g(1);
    return ((g(2)-x)*(g(5)-y) - (g(3)-y)*(g(4)-x)).teken();
}

// Tussen twee actieve randen blijft een keten van nog te vullen driehoeken.
class Vlaknet {
    struct Kant { Id a, b; bool heen; };
    struct Strook { Kant laag, hoog; Rij keten; };
    Net& net;
    const std::vector<Monster>& p;
    int u, v;
    std::vector<Kant> gebeurtenissen;
    std::vector<Strook> actief;

    bool voor(Id a, Id b) const {
        return p[a][u] != p[b][u] ? p[a][u] < p[b][u] : p[a][v] < p[b][v];
    }
    bool gelijk(Id a, Id b) const { return p[a][u] == p[b][u] && p[a][v] == p[b][v]; }
    int zijde(Id a, Id b, Id c) const {
        return draai(p[a][u],p[a][v],p[b][u],p[b][v],p[c][u],p[c][v]);
    }

    void onder(Rij& rij, Id punt) {
        std::size_t i = 0;
        while (i+1 < rij.size() && zijde(rij[i],punt,rij[i+1]) > 0) {
            net.driehoeken.push_back({rij[i],punt,rij[i+1]});
            ++i;
        }
        if (!i) rij.insert(rij.begin(),punt);
        else {
            rij.erase(rij.begin(),rij.begin() + (i-1));
            rij.front() = punt;
        }
    }

    void boven(Rij& rij, Id punt) {
        while (rij.size() > 1 && zijde(rij[rij.size()-2],punt,rij.back()) > 0) {
            net.driehoeken.push_back({rij[rij.size()-2],punt,rij.back()});
            rij.pop_back();
        }
        rij.push_back(punt);
    }

    // Behandel alle randen op één plaats samen, ook bij een rakend gat.
    void stap(Id punt, const Kant* start, std::size_t aantal) {
        std::size_t laag = 0, hoog = 0;
        int vorige = 1;
        for (const auto& s : actief) {
            for (const Kant& k : {s.laag,s.hoog}) {
                const int t = gelijk(punt,k.b) ? 0 : zijde(k.a,k.b,punt);
                if (t > vorige || (!t && !gelijk(punt,k.b)))
                    throw Kruising("snijdende koorden op een vlak");
                vorige = t;
                laag += t > 0;
                hoog += t >= 0;
            }
        }
        const auto i = laag/2, eind = (hoog+1)/2;
        const bool l = laag%2 != 0, h = hoog%2 != 0;
        for (std::size_t k = 0; k < aantal; ++k)
            if (start[k].heen != ((laag+k)%2 == 0))
                throw Kruising("onjuiste randzin in netstrook");
        if ((hoog+laag+aantal)%2) throw Kruising("oneven aantal randen op vlak");
        Strook links{}, rechts{};
        if (l && laag == hoog) {
            // Verbind het nieuwe gat met de meest rechtse eerdere knoop.
            links = std::move(actief[i]);
            auto& rij = links.keten;
            auto k = std::max_element(rij.begin(),rij.end(),[&](Id a, Id b){ return voor(a,b); });
            rechts.hoog = links.hoog;
            rechts.keten.assign(k,rij.end());
            rij.erase(k+1,rij.end());
            boven(rij,start->a);
            onder(rechts.keten,start[aantal-1].a);
        } else {
            for (auto k = i+l; k < hoog/2; ++k) {
                auto& s = actief[k];
                onder(s.keten,s.laag.b);
                if (s.keten.size() != 2 || s.laag.b != s.hoog.b)
                    throw Kruising("open einde van netstrook");
            }
            if (l) {
                links = std::move(actief[i]);
                boven(links.keten,links.hoog.b);
            }
            if (h) {
                rechts = std::move(actief[hoog/2]);
                onder(rechts.keten,rechts.laag.b);
            }
        }
        const auto nieuw = (l+h+aantal)/2;
        if (eind-i > nieuw) actief.erase(actief.begin()+(i+nieuw),actief.begin()+eind);
        if (eind-i < nieuw) actief.insert(actief.begin()+eind,nieuw-(eind-i),Strook{});
        if (l && h && !aantal) {
            if (links.keten.back() != rechts.keten.front()) throw Kruising("onderbroken vlakstrook");
            links.keten.insert(links.keten.end(),rechts.keten.begin()+1,rechts.keten.end());
            links.hoog = rechts.hoog;
            actief[i] = std::move(links);
            return;
        }
        auto k = i;
        if (l) {
            if (start->a != links.keten.back()) throw Kruising("onderbroken bovenrand");
            links.hoog = *start;
            actief[k++] = std::move(links);
        }
        for (std::size_t j = l; j+1 < aantal; j += 2) {
            if (start[j].a != start[j+1].a) throw Kruising("open begin van netstrook");
            actief[k++] = {start[j],start[j+1],{start[j].a}};
        }
        if (h) {
            if (start[aantal-1].a != rechts.keten.front()) throw Kruising("onderbroken onderrand");
            rechts.laag = start[aantal-1];
            actief[k] = std::move(rechts);
        }
    }

public:
    Vlaknet(Net& n, const Vlak& vlak) : net(n), p(n.monsters) {
        const auto& normaal = vlak.drager.normaal;
        int as = 0;
        for (int i = 1; i < 3; ++i)
            if (std::abs(double(normaal[i])) > std::abs(double(normaal[as]))) as = i;
        u = (as+1)%3;
        v = (as+2)%3;
        if ((normaal[as] < 0) != (vlak.zin < 0)) std::swap(u,v);
    }
    void kant(Id a, Id b) {
        if (gelijk(a,b)) throw Kruising("verdwenen netkant");
        const bool heen = voor(a,b);
        if (!heen) std::swap(a,b);
        gebeurtenissen.push_back({a,b,heen});
        gebeurtenissen.push_back({b,geen,false});
    }
    void bedek() {
        auto& rij = gebeurtenissen;
        std::stable_sort(rij.begin(),rij.end(),[&](const Kant& a, const Kant& b) {
            if (!gelijk(a.a,b.a)) return voor(a.a,b.a);
            if (a.b == geen || b.b == geen) return a.b < b.b;
            if (const int t = zijde(a.a,a.b,b.b)) return t > 0;
            // Op een raakribbe sluit eerst de onderste strook.
            return a.heen < b.heen;
        });
        for (std::size_t i = 0, j; i < rij.size(); i = j) {
            j = i;
            while (j < rij.size() && gelijk(rij[i].a,rij[j].a)) ++j;
            auto k = j;
            while (k > i && rij[k-1].b == geen) --k;
            stap(rij[i].a,&rij[i],k-i);
        }
        if (!actief.empty()) throw Kruising("onafgewerkt vlaknet");
    }
};

struct Cirkelnet;
struct Spoor {
    Rij punten;
    Id kolom = geen; // Bogen steeds met toenemende hoek.
    const Cirkelnet* tweede = nullptr;
    bool keer = false;
};

struct Cirkelnet {
    struct Kolom { double hoek, x, z; int wissel = 0; };
    std::vector<Kolom> sneden;
    int as, u, v;
    Cirkel c;
    double rek = 1;
    int over_naad = 0;
    bool gekoppeld = false;

    Cirkelnet(int a, Cirkel cirkel) : as(a), u((a+1)%3), v((a+2)%3), c(cirkel) {}

    double hoek(const Monster& p) const {
        return wis::atan2(p[v]-double(c.z),p[u]-double(c.x));
    }

    void voeg_toe(const Monster& p, int wissel = 0) {
        sneden.push_back({hoek(p),p[u],p[v],wissel});
    }

    void boog(const Monster& a, const Monster& b, const Punt& n) {
        voeg_toe(a,1);
        voeg_toe(b,-1);
        over_naad += hoek(a) > hoek(b);
        // Grootste rek bij projectie langs de as naar het snijvlak.
        if (!n[as]) throw std::logic_error("boog zonder dwarsvlak");
        rek = std::max(rek,wis::hypot(double(n[u]),double(n[v]),double(n[as]))/std::abs(double(n[as])));
    }

    void verdeel(unsigned verfijning) {
        std::stable_sort(sneden.begin(),sneden.end(),[](auto& a, auto& b){ return a.hoek < b.hoek; });
        std::vector<Kolom> rij;
        const double r = double(c.r);
        int aantal = over_naad;
        for (std::size_t i = 0; i < sneden.size(); ++i) {
            rij.push_back(sneden[i]);
            aantal += sneden[i].wissel;
            while (i+1 < sneden.size() && sneden[i+1].x == sneden[i].x && sneden[i+1].z == sneden[i].z)
                aantal += sneden[++i].wissel;
            if (!aantal) continue;
            const auto begin = sneden[i].hoek;
            const auto einde = i+1 < sneden.size() ? sneden[i+1].hoek : sneden[0].hoek + 6.283185307179586;
            if (!(begin < einde)) throw std::logic_error("samenvallende hoeken in net");
            const auto stap = einde-begin;
            // r · rek · stap² / 8 ≤ 800 µm. Minstens twee koorden per lens.
            const double n = std::max(detail::netminimum(2.,std::max(2.,std::ceil(10*stap))),
                                      std::ceil(stap*std::sqrt(r*rek)/80))*verfijning;
            if (n >= geen) throw std::overflow_error("te veel hoekkolommen");
            for (Id j = 1; j < Id(n); ++j) {
                const double a = begin + stap*j/n;
                rij.push_back({a,double(c.x)+r*wis::cos(a),double(c.z)+r*wis::sin(a)});
            }
        }
        sneden.swap(rij);
    }

    Id kolom(const Monster& p) const {
        const auto i = std::lower_bound(sneden.begin(),sneden.end(),hoek(p),
            [](const Kolom& k, double a){ return k.hoek < a; });
        if (i == sneden.end() || i->x != p[u] || i->z != p[v])
            throw std::logic_error("onbekende profielknoop in net");
        return Id(i-sneden.begin());
    }
    Id volgende(Id i) const { return i+1 < sneden.size() ? i+1 : 0; }
    Id vorige(Id i) const { return i ? i-1 : Id(sneden.size()-1); }

    void bemonster(Spoor& spoor, const Ribbe& ribbe, Net& net) const {
        Id a = ribbe.a, b = ribbe.b;
        if (ribbe.kromme.zin < 0) std::swap(a,b);
        auto& rij = spoor.punten;
        const auto& d = ribbe.kromme.vlak;
        spoor.kolom = kolom(net.monsters[a]);
        const Id eind = kolom(net.monsters[b]);
        if (eind == spoor.kolom) throw std::logic_error("boog verdwijnt in het net");
        const auto* t = spoor.tweede;
        Id j = t ? t->kolom(net.monsters[a]) : geen;
        rij.push_back(a);
        for (Id i = volgende(spoor.kolom); i != eind; i = volgende(i)) {
            Monster p;
            p[u] = sneden[i].x;
            p[v] = sneden[i].z;
            if (t) {
                j = spoor.keer ? t->vorige(j) : t->volgende(j);
                const auto& s = t->sneden[j];
                const int k = 3-as-t->as;
                if (p[k] != (t->u == k ? s.x : s.z)) throw std::logic_error("verschillende naadpeilen");
                p[as] = t->u == as ? s.x : s.z;
            } else {
                p[as] = (double(d.peil)-double(d.normaal[u])*p[u]-double(d.normaal[v])*p[v])/double(d.normaal[as]);
            }
            rij.push_back(Id(net.monsters.size()));
            net.monsters.push_back(p);
        }
        rij.push_back(b);
        const double e = 1000/rek, r = double(c.r);
        for (std::size_t i = 1; i < rij.size(); ++i) {
            const auto& x = net.monsters[rij[i-1]];
            const auto& y = net.monsters[rij[i]];
            const double du = x[u]-y[u], dv = x[v]-y[v];
            if (r > e && du*du+dv*dv > 4*e*(2*r-e))
                throw Kruising("koordefout groter dan 1 mm");
        }
    }
};

// Een naad verwisselt twee coördinaten, eventueel met een tekenwisseling.
// Spiegel alle knoophoeken uit het eerste octant. Zo delen ook drie rollen
// dezelfde kolommen, inclusief de driesnede op 45 graden.
void hoekrollen(const std::vector<Cirkelnet*>& rollen, unsigned verfijning) {
    const double r = double(rollen.front()->c.r), diagonaal = r/std::sqrt(2.);
    double rek = 1;
    // Alleen in het double-net kunnen aftrekkingen van verschillende
    // middelpunten enkele laatste bits verschillen. Behoud elke invoerknoop.
    const double stap = 0.000001;
    auto sleutel = [&](double h){ return std::llround(h/stap); };
    std::map<Maat,double> peilen{{0,0},{sleutel(diagonaal),diagonaal}};
    for (auto t : rollen) {
        rek = std::max(rek,t->rek);
        for (const auto& k : t->sneden) {
            double h = std::min(std::abs(k.x-double(t->c.x)),std::abs(k.z-double(t->c.z)));
            peilen.emplace(sleutel(h),h);
        }
    }
    std::vector<std::pair<double,double>> rij;
    double vorige = 0;
    for (auto [nr,h] : peilen) {
        const double a = wis::asin(h/r);
        if (!rij.empty()) {
            const double n = std::max(detail::netminimum(2.,std::max(2.,std::ceil(10*(a-vorige)))),
                                      std::ceil((a-vorige)*std::sqrt(r*rek)/80))*verfijning;
            if (n >= geen) throw std::overflow_error("te veel hoekkolommen");
            for (Id i = 1; i < Id(n); ++i) {
                const double b = vorige+(a-vorige)*i/n;
                rij.push_back({r*wis::sin(b),r*wis::cos(b)});
            }
        }
        rij.push_back({h,h == diagonaal ? h : std::sqrt((r-h)*(r+h))});
        vorige = a;
    }
    for (auto t : rollen) {
        const double x = double(t->c.x), z = double(t->c.z);
        std::map<std::pair<Maat,Maat>,Cirkelnet::Kolom> vast;
        for (const auto& k : t->sneden)
            vast[{sleutel(k.x-x),sleutel(k.z-z)}] = k;
        t->sneden.clear();
        for (auto [h,l] : rij) for (int s : {-1,1}) for (int j : {-1,1}) {
            if (!h && s < 0) continue;
            for (int wissel = 0; wissel <= int(h != l); ++wissel) {
                const double u = wissel ? j*l : s*h, v = wissel ? s*h : j*l;
                const auto it = vast.find({sleutel(u),sleutel(v)});
                if (it != vast.end()) t->sneden.push_back(it->second);
                else {
                    Monster p{};
                    p[t->u] = x+u; p[t->v] = z+v;
                    t->voeg_toe(p);
                }
            }
        }
        std::stable_sort(t->sneden.begin(),t->sneden.end(),[](auto& a, auto& b){ return a.hoek < b.hoek; });
    }
}

// Vul de mantel tussen opeenvolgende hoekkolommen.
class Mantelnet {
    struct Rand { Id a, b; int zin; };
    struct Knoop { Id punt; int zin; };
    struct Kolom { std::vector<Rand> randen; std::vector<Knoop> knopen; };
    Net& net;
    const Cirkelnet& cirkel;
    std::vector<Kolom> kolommen;
    Rij links, rechts;

    double hoogte(Id a) const { return net.monsters[a][cirkel.as]; }
    void tussen(Rij& rij, const Kolom& k, Id a, Id b, int zin) const {
        rij.clear();
        rij.push_back(a);
        if (a == b) return;
        if (!(hoogte(a) < hoogte(b))) throw Kruising("gekruiste mantelranden");
        for (auto i = k.knopen.begin(); i != k.knopen.end();) {
            const double z = hoogte(i->punt);
            Id punt = i->punt;
            do {
                if (i->zin == zin) punt = i->punt;
                ++i;
            } while (i != k.knopen.end() && hoogte(i->punt) == z);
            if (z > hoogte(a) && z < hoogte(b)) rij.push_back(punt);
        }
        rij.push_back(b);
    }

    void vul(Id k, Rand l, Rand h) {
        if (l.zin == h.zin) throw Kruising("gelijke richting op mantelstrook");
        tussen(links,kolommen[k],l.a,h.a,-l.zin);
        tussen(rechts,kolommen[cirkel.volgende(k)],l.b,h.b,l.zin);
        std::size_t i = 0, j = 0;
        while (i+1 < links.size() || j+1 < rechts.size()) {
            Id a = links[i], b = rechts[j];
            const bool naar_links = j+1 == rechts.size() ||
                (i+1 < links.size() && std::abs(hoogte(links[i+1])-hoogte(b)) <
                                      std::abs(hoogte(rechts[j+1])-hoogte(a)));
            Id c = naar_links ? links[++i] : rechts[++j];
            if (l.zin < 0) std::swap(a,b);
            net.driehoeken.push_back({a,b,c});
        }
    }
public:
    Mantelnet(Net& n, const Cirkelnet& c) : net(n), cirkel(c), kolommen(c.sneden.size()) {}

    void voeg_toe(const Spoor& spoor, Id begin) {
        const auto& rij = spoor.punten;
        Id k = spoor.kolom;
        const bool tweede = spoor.tweede == &cirkel;
        const bool keer = tweede && spoor.keer;
        auto punt = [&](std::size_t i){ return rij[keer ? rij.size()-1-i : i]; };
        const int zin = begin == punt(0) ? 1 : -1;
        if (k == geen) {
            auto& knopen = kolommen[cirkel.kolom(net.monsters[begin])].knopen;
            int richting = hoogte(rij.front()) < hoogte(rij.back()) ? zin : -zin;
            for (Id i : rij) knopen.push_back({i,richting});
        } else {
            if (tweede) k = cirkel.kolom(net.monsters[punt(0)]);
            kolommen[k].knopen.push_back({punt(0),0});
            for (std::size_t j = 1; j < rij.size(); ++j) {
                kolommen[k].randen.push_back({punt(j-1),punt(j),zin});
                k = cirkel.volgende(k);
                kolommen[k].knopen.push_back({punt(j),0});
            }
        }
    }
    void bedek() {
        for (auto& k : kolommen)
            std::stable_sort(k.knopen.begin(),k.knopen.end(),[&](Knoop a, Knoop b){
                return hoogte(a.punt) < hoogte(b.punt);
            });
        for (Id i = 0; i < kolommen.size(); ++i) {
            auto& rij = kolommen[i].randen;
            std::stable_sort(rij.begin(),rij.end(),[&](Rand a, Rand b) {
                return hoogte(a.a) != hoogte(b.a) ? hoogte(a.a) < hoogte(b.a) : hoogte(a.b) < hoogte(b.b);
            });
            if (rij.size()%2) throw Kruising("oneven aantal mantelranden");
            for (std::size_t j = 0; j < rij.size(); j += 2) vul(i,rij[j],rij[j+1]);
        }
    }
};

Tak sleutel(int as, Cirkel c) { return {as,c.x,c.z,c.r}; }

template<class F>
void langs(const BRep& grens, const Vlak& vlak, F f) {
    for (Id l : vlak.lussen) {
        const Id start = grens.lussen[l].begin;
        Id i = start;
        do {
            const auto& h = grens.halfribben[i];
            f(h);
            i = h.volgende;
        } while (i != start);
    }
}

Net bouw_net(const BRep& grens, unsigned verfijning, std::vector<std::size_t>* einden, Maat eenheid) {
    Net net;
    net.monsters.reserve(grens.exact.size());
    for (auto& p : grens.exact)
        net.monsters.push_back({p[0].waarde(),p[1].waarde(),p[2].waarde()});
    std::map<Tak,Cirkelnet> cirkels;
    std::vector<Spoor> sporen(grens.ribben.size());
    for (Id nr = 0; nr < grens.ribben.size(); ++nr) {
        const auto& r = grens.ribben[nr];
        const auto& k = r.kromme;
        if (k.as < 5) continue;
        auto i = cirkels.try_emplace(sleutel(k.as,k.cirkel),k.as-5,k.cirkel).first;
        const auto a = k.zin > 0 ? r.a : r.b, b = k.zin > 0 ? r.b : r.a;
        i->second.boog(net.monsters[a],net.monsters[b],k.vlak.normaal);
        for (Id h : {r.heen,r.terug}) {
            const auto l = grens.halfribben[h].lus;
            const auto& d = grens.vlakken[grens.lussen[l].vlak].drager;
            if (d.as < 5 || d.as == k.as) continue;
            if (d.cirkel.r != k.cirkel.r)
                throw NietOndersteund("ongelijke hoekrollen");
            const auto tegen = malboog(k,d);
            auto& t = cirkels.try_emplace(sleutel(d.as,d.cirkel),d.as-5,d.cirkel).first->second;
            t.gekoppeld = i->second.gekoppeld = true;
            sporen[nr].tweede = &t;
            sporen[nr].keer = k.zin != tegen.zin;
            t.boog(net.monsters[tegen.zin > 0 ? r.a : r.b],net.monsters[tegen.zin > 0 ? r.b : r.a],k.vlak.normaal);
        }
    }
    for (const auto& vlak : grens.vlakken) {
        const auto& d = vlak.drager;
        if (d.as < 5) continue;
        auto& c = cirkels.at(sleutel(d.as,d.cirkel));
        langs(grens,vlak,[&](const Halfribbe& h) {
            if (grens.ribben[h.ribbe].kromme.as < 5) c.voeg_toe(net.monsters[h.begin]);
        });
    }
    std::map<Maat,std::vector<Cirkelnet*>> rollen;
    for (auto& item : cirkels) {
        auto& t = item.second;
        // Projectierek in µm per lokale roosterstap, voor de koordefout.
        if (eenheid != 1) t.rek /= double(eenheid);
        if (!t.gekoppeld) t.verdeel(verfijning);
        else rollen[t.c.r].push_back(&t);
    }
    for (const auto& item : rollen) hoekrollen(item.second,verfijning);
    for (Id i = 0; i < grens.ribben.size(); ++i) {
        const auto& r = grens.ribben[i];
        const auto& k = r.kromme;
        if (k.as >= 5) {
            cirkels.at(sleutel(k.as,k.cirkel)).bemonster(sporen[i],r,net);
        } else {
            auto& rij = sporen[i].punten;
            rij.push_back(r.a);
            if (grens.plaats) {
                // Onderscheid dubbele ribben bij een contact.
                Monster p;
                for (int j = 0; j < 3; ++j) p[j] = (net.monsters[r.a][j]+net.monsters[r.b][j])/2;
                rij.push_back(Id(net.monsters.size()));
                net.monsters.push_back(p);
            }
            rij.push_back(r.b);
        }
    }
    net.driehoeken.reserve(2*net.monsters.size());
    if (einden) einden->clear();
    for (const auto& vlak : grens.vlakken) {
        const auto& d = vlak.drager;
        if (d.as >= 5) {
            Mantelnet stroken(net,cirkels.at(sleutel(d.as,d.cirkel)));
            langs(grens,vlak,[&](const Halfribbe& h){ stroken.voeg_toe(sporen[h.ribbe],h.begin); });
            stroken.bedek();
        } else {
            Vlaknet bedekking(net,vlak);
            langs(grens,vlak,[&](const Halfribbe& h) {
                const auto& rij = sporen[h.ribbe].punten;
                for (std::size_t j = 1; j < rij.size(); ++j) {
                    if (rij.front() == h.begin) bedekking.kant(rij[j-1],rij[j]);
                    else bedekking.kant(rij[j],rij[j-1]);
                }
            });
            bedekking.bedek();
        }
        if (einden) einden->push_back(net.driehoeken.size());
    }
    return net;
}

Net probeer_net(const BRep& grens, std::vector<std::size_t>* einden, Maat eenheid) {
    for (unsigned n = 1;; n *= 2) {
        try {
            return bouw_net(grens,n,einden,eenheid);
        } catch (const Kruising&) {
            // Bij nauwe spleten kunnen grove koorden elkaar nog snijden.
            if (n >= 16) throw;
        }
    }
}
} // namespace

namespace detail {
// Ook vrije dragers leveren een gericht veelhoekstelsel in een lokale kaart.
// Gebruik dezelfde sweep met exacte tekens op de geprojecteerde doubles.
void kaartnet(Net& kaart, const std::vector<std::array<Id,2>>& kanten) {
    Vlak vlak{};
    vlak.drager.normaal[2] = vlak.zin = 1;
    Vlaknet bedekking(kaart,vlak);
    try {
        for (auto k : kanten) bedekking.kant(k[0], k[1]);
        bedekking.bedek();
    } catch (const Kruising& e) {
        throw std::runtime_error(e.what());
    }
}

Net volg_malnet(const BRep& grens, std::vector<std::size_t>* einden) {
    return probeer_net(grens,einden,1);
}
} // namespace detail

Net malnet(const BRep& grens) {
    return detail::volg_malnet(grens,nullptr);
}

Net malnet(const BRep& grens, Maat eenheid) {
    if (eenheid <= 0) throw std::invalid_argument("ongeldige neteenheid");
    return probeer_net(grens,nullptr,eenheid);
}

} // namespace wkern
