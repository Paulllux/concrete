// Bouw van ronde profielen (lijnen en cirkelbogen) tot een B-rep met cirkelranden.
#include "rond.h"
#include "dieptes.h"
#include <algorithm>
#include <limits>
#include <set>
#include <stdexcept>

namespace wkern {
namespace {

using detail::vergelijk;
using detail::RondeHuid;

struct Vorm {
    Punt laag, hoog;
    bool vult;
    Id cirkel;
};

struct Lijn {
    Drager drager;
    std::vector<Id> punten;
};

struct Rand {
    Id a, b;
    Drager drager;
    int zin; // Normaal rechts van de voorwaartse richting.
};

struct Helft {
    Id volgende = geen, cel = geen, rang = geen;
};

struct Cel {
    Id begin;
    std::vector<unsigned char> binnen;
    std::vector<Maat> wissels;
};

struct Knoop {
    Knooppunt p;
    std::vector<Id> uit;
    std::vector<Maat> sneden;
    Id eerste = 0;

    Id op(Maat y) const {
        return eerste + Id(std::lower_bound(sneden.begin(), sneden.end(), y) - sneden.begin());
    }
};

template<class T>
void uniek(std::vector<T>& rij) {
    std::stable_sort(rij.begin(), rij.end());
    rij.erase(std::unique(rij.begin(), rij.end()), rij.end());
}

Maat einde(Maat p, Maat d) {
    if (d <= 0) throw std::invalid_argument("niet-positieve maat");
    if (p > (std::numeric_limits<Maat>::max)()-d)
        throw std::overflow_error("vormgrens buiten int64");
    return p + d;
}

class Aanzicht {
    std::vector<Vorm> vormen;
    std::vector<Lijn> lijnen, cirkels;
    std::vector<Knoop> knopen;
    std::vector<Rand> randen;
    std::vector<Helft> helften;
    std::vector<Cel> cellen;
    Id buiten = geen;

    struct Volgorde {
        const std::vector<Knoop>& rij;
        bool operator()(Id i, Id j) const { return rij[i].p < rij[j].p; }
    };
    std::set<Id,Volgorde> bekend{Volgorde{knopen}};

    void punt(Lijn& lijn, Wortel x, Wortel z, Lijn* tweede = nullptr) {
        const Id i = Id(knopen.size());
        knopen.push_back({{std::move(x),0,std::move(z)},{},{}});
        const auto [it, nieuw] = bekend.insert(i);
        if (!nieuw) knopen.pop_back();
        lijn.punten.push_back(*it);
        if (tweede) tweede->punten.push_back(*it);
    }

    void raam(const std::vector<Bewerking>& ops) {
        if (ops.empty() || ops[0].soort != Soort::basis)
            throw std::invalid_argument("recept zonder basis");
        std::vector<Maat> xs,zs;
        Maat xmin = (std::numeric_limits<Maat>::max)(), zmin = xmin;
        Maat xmax = (std::numeric_limits<Maat>::min)(), zmax = xmax;
        for (const auto& op : ops) {
            if (op.soort == Soort::basis) vormen.clear();
            const auto& p = op.hoek;
            Vorm v{p,p,op.soort != Soort::min,geen};
            v.hoog[1] = einde(p[1],op.maten[1]);
            if (op.straal) {
                const Cirkel c{p[0],p[2],op.straal};
                for (int k : {0,2}) {
                    v.hoog[k] = einde(p[k],c.r);
                    if (p[k] < (std::numeric_limits<Maat>::min)()+c.r)
                        throw std::overflow_error("cirkelgrens buiten int64");
                    v.laag[k] -= c.r;
                }
                Id i = 0;
                while (i < cirkels.size() && !(cirkels[i].drager.cirkel == c)) ++i;
                if (i == cirkels.size()) cirkels.push_back({{3,0,c},{}});
                v.cirkel = i;
                xs.push_back(c.x); // Verbind ook een vrijliggende cirkel met het raam.
            } else {
                v.hoog[0] = einde(p[0], op.maten[0]);
                v.hoog[2] = einde(p[2], op.maten[2]);
                xs.insert(xs.end(), {p[0],v.hoog[0]});
                zs.insert(zs.end(), {p[2],v.hoog[2]});
            }
            xmin = std::min(xmin,v.laag[0]); xmax = std::max(xmax,v.hoog[0]);
            zmin = std::min(zmin,v.laag[2]); zmax = std::max(zmax,v.hoog[2]);
            vormen.push_back(v);
        }
        xs.insert(xs.end(), {xmin,xmax});
        zs.insert(zs.end(), {zmin,zmax});
        uniek(xs);
        uniek(zs);
        for (Maat z : zs) lijnen.push_back({{2,z},{}});
        for (Maat x : xs) lijnen.push_back({{0,x},{}});
        knopen.reserve(xs.size()*zs.size() + 8*cirkels.size());
        for (Id i = 0; i < zs.size(); ++i)
            for (Id j = 0; j < xs.size(); ++j)
                punt(lijnen[i],xs[j],zs[i],&lijnen[zs.size()+j]);
    }

    void snij(Lijn& lijn, Lijn& boog) {
        const auto& c = boog.drager.cirkel;
        const bool vast = lijn.drager.as == 0;
        const Maat a = vast ? c.x : c.z, b = vast ? c.z : c.x;
        const Maat t = lijn.drager.peil;
        // Teken van r² - (t-a)², ook bij dubbelwortels.
        if (t < a-c.r || t > a+c.r) return;
        const auto k = t-a;
        const auto d = Geheel(c.r)*c.r - Geheel(k)*k;
        for (int s : {-1,1}) {
            Wortel u(b,s,d,1);
            if (vast) punt(lijn,t,u,&boog);
            else punt(lijn,u,t,&boog);
            if (!d.teken()) break;
        }
    }

    void kruis(Lijn& eerste, Lijn& tweede) {
        const auto& a = eerste.drager.cirkel;
        const auto& b = tweede.drager.cirkel;
        if (a.x == b.x && a.z == b.z) return;
        if (detail::afstand(a,b,1) > 0 || detail::afstand(a,b,-1) < 0) return;
        const auto dx = Geheel(b.x)-a.x, dz = Geheel(b.z)-a.z;
        const auto rr = Geheel(a.r)*a.r, l = dx*dx + dz*dz;
        const auto d = 2*l, t = l + rr - Geheel(b.r)*b.r, w = 4*l*rr - t*t;
        for (int s : {-1,1}) {
            punt(eerste, {a.x*d + t*dx,-s*dz,w,d}, {a.z*d + t*dz,s*dx,w,d}, &tweede);
            if (!w.teken()) break;
        }
    }

    static int kwadrant(const Knooppunt& p, Cirkel c) {
        int x = vergelijk(p.x,c.x), z = vergelijk(p.z,c.z);
        if (!z) return x > 0 ? 0 : 2;
        return z > 0 ? int(x <= 0) : 2 + int(x >= 0);
    }

    void splits(Lijn& lijn) {
        const auto& d = lijn.drager;
        auto& rij = lijn.punten;
        std::stable_sort(rij.begin(), rij.end(), [&](Id i, Id j) {
            const auto& p = knopen[i].p;
            const auto& q = knopen[j].p;
            if (d.as == 0) return vergelijk(p.z,q.z) < 0;
            if (d.as == 2) return vergelijk(p.x,q.x) < 0;
            int k = kwadrant(p,d.cirkel), m = kwadrant(q,d.cirkel);
            if (k != m) return k < m;
            return k < 2 ? vergelijk(p.x,q.x) > 0 : vergelijk(p.x,q.x) < 0;
        });
        rij.erase(std::unique(rij.begin(),rij.end()), rij.end());
        if (d.as == 3) rij.push_back(rij.front());
        for (Id i = 1; i < rij.size(); ++i) {
            const Id a = rij[i-1], b = rij[i], h = 2*Id(randen.size());
            randen.push_back({a,b,d,d.as == 2 ? -1 : 1});
            knopen[a].uit.push_back(h);
            knopen[b].uit.push_back(h+1);
        }
    }

    Id begin(Id h) const { const auto& r = randen[h/2]; return h%2 ? r.b : r.a; }

    detail::Richting richting(Id h) const {
        const auto& d = randen[h/2].drager;
        return {d.as == 3 ? 3 : 2-d.as, h%2 ? -1 : 1, d.cirkel};
    }

    template<class F>
    void langs(const Cel& cel, F f) const {
        Id h = cel.begin;
        do {
            f(h);
            h = helften[h].volgende;
        } while (h != cel.begin);
    }

    void verdeel() {
        for (Id i = 0; i < cirkels.size(); ++i) {
            auto& boog = cirkels[i];
            const auto& c = boog.drager.cirkel;
            punt(boog,c.x-c.r,c.z);
            punt(boog,c.x+c.r,c.z);
            punt(boog,c.x,c.z-c.r);
            punt(boog,c.x,c.z+c.r);
            for (auto& lijn : lijnen) snij(lijn,boog);
            for (Id j = 0; j < i; ++j) kruis(boog,cirkels[j]);
        }
        for (auto& lijn : lijnen) splits(lijn);
        for (auto& boog : cirkels) splits(boog);
        helften.resize(2*randen.size());
        for (auto& k : knopen) {
            auto& rij = k.uit;
            std::stable_sort(rij.begin(), rij.end(), [&](Id a, Id b) {
                return detail::eerder(k.p,richting(a),richting(b));
            });
            Id vorig = rij.back(), rang = 0;
            for (Id h : rij) {
                helften[h].rang = rang++;
                helften[h^1].volgende = vorig;
                vorig = h;
            }
        }
        for (Id h = 0; h < helften.size(); ++h) {
            if (helften[h].cel != geen) continue;
            const Id cel = Id(cellen.size());
            cellen.push_back({h,{},{}});
            langs(cellen.back(), [&](Id i) { helften[i].cel = cel; });
        }
        buiten = helften[1].cel; // Onder het eerste horizontale lijnstuk.
    }

    bool wisselt(const Vorm& v, const Rand& r) const {
        const auto& d = r.drager;
        if (v.cirkel != geen)
            return d.as == 3 && cirkels[v.cirkel].drager.cirkel == d.cirkel;
        if (d.as == 3 || (v.laag[d.as] != d.peil && v.hoog[d.as] != d.peil)) return false;
        const auto& a = knopen[r.a].p;
        const auto& b = knopen[r.b].p;
        return d.as == 0 ? vergelijk(a.z,v.laag[2]) >= 0 && vergelijk(b.z,v.hoog[2]) <= 0
                         : vergelijk(a.x,v.laag[0]) >= 0 && vergelijk(b.x,v.hoog[0]) <= 0;
    }

    void vul() {
        detail::Dieptes<Maat> dieptes(vormen.size());
        cellen[buiten].binnen.resize(vormen.size());
        std::vector<Id> rij{buiten};
        for (Id i = 0; i < rij.size(); ++i) {
            auto& c = cellen[rij[i]];
            for (Id j = 0; j < vormen.size(); ++j) {
                const auto& v = vormen[j];
                if (c.binnen[j]) dieptes.voeg_toe(j,v.laag[1],v.hoog[1],v.vult);
            }
            c.wissels = dieptes.wissels();
            langs(c, [&](Id h) {
                auto& sneden = knopen[begin(h)].sneden;
                sneden.insert(sneden.end(), c.wissels.begin(),c.wissels.end());
                const Id buur = helften[h^1].cel;
                auto& binnen = cellen[buur].binnen;
                if (!binnen.empty()) return;
                binnen = c.binnen;
                for (Id j = 0; j < vormen.size(); ++j)
                    if (wisselt(vormen[j], randen[h/2])) binnen[j] ^= 1;
                rij.push_back(buur);
            });
        }
        if (rij.size() != cellen.size()) throw std::logic_error("losse profielcel");
    }

    void stap(RondeHuid& huid, Id p, Id h, bool langs_y = false) const {
        huid.stappen.push_back({p, Id(huid.stappen.size())+1, Id(huid.stukken.size())});
        if (langs_y) huid.sporen.push_back({geen,helften[h].rang,{1}});
        else {
            const auto t = richting(h);
            huid.sporen.push_back({h/2,geen,{t.as,t.cirkel,t.as == 3 ? t.zin : 0}});
        }
    }

    void kappen(RondeHuid& huid) const {
        std::vector<Id> rij;
        for (const auto& cel : cellen) {
            if (cel.wissels.empty()) continue;
            rij.clear();
            langs(cel, [&](Id h) { rij.push_back(h); });
            int zin = -1;
            for (Maat y : cel.wissels) {
                const Id start = Id(huid.stappen.size());
                for (Id i = 0; i < rij.size(); ++i) {
                    const Id h = zin < 0 ? rij[i] : rij[rij.size()-1-i]^1;
                    stap(huid,knopen[begin(h)].op(y),h);
                }
                huid.stappen.back().volgende = start;
                huid.stukken.push_back({{1,y},zin});
                zin = -zin;
            }
        }
    }

    void mantel(RondeHuid& huid, Id h) const {
        const auto& r = randen[h/2];
        const auto& links = cellen[helften[h].cel].wissels;
        const auto& rechts = cellen[helften[h^1].cel].wissels;
        Id i = 0, j = 0;
        Maat onder = 0;
        while (i < links.size() || j < rechts.size()) {
            const Maat y = j == rechts.size() || (i < links.size() && links[i] < rechts[j])
                         ? links[i] : rechts[j];
            if ((i^j)&1) {
                const Id heen = i%2 ? h : h^1;
                const auto& a = knopen[begin(heen)];
                const auto& b = knopen[begin(heen^1)];
                const Id start = Id(huid.stappen.size()), tot = a.op(y), laag = b.op(onder);
                for (Id n = a.op(onder); n < tot; ++n) stap(huid,n,heen,true);
                stap(huid,tot,heen);
                for (Id n = b.op(y); n > laag; --n) stap(huid,n,heen^1,true);
                stap(huid,laag,heen^1);
                huid.stappen.back().volgende = start;
                huid.stukken.push_back({r.drager,i%2 ? r.zin : -r.zin});
            }
            if (i < links.size() && links[i] == y) ++i;
            if (j < rechts.size() && rechts[j] == y) ++j;
            onder = y;
        }
    }

public:
    BRep maak(const std::vector<Bewerking>& ops) {
        raam(ops);
        verdeel();
        vul();
        RondeHuid huid;
        huid.punten.reserve(2*knopen.size());
        for (auto& k : knopen) {
            uniek(k.sneden);
            k.eerste = Id(huid.punten.size());
            for (Maat y : k.sneden) huid.punten.push_back({k.p.x,y,k.p.z});
        }
        kappen(huid);
        for (Id i = 0; i < helften.size(); i += 2) mantel(huid,i);
        return detail::verbind(huid);
    }
};

} // namespace

BRep bouw_rond(const std::vector<Bewerking>& ops) {
    return Aanzicht().maak(ops);
}

} // namespace wkern
