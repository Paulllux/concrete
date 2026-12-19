// Lussen van de mal splitsen in samenhangende vlakken, met exacte binnenpunten.
#include "mal.h"
#include <algorithm>
#include <numeric>

namespace wkern::mal {
namespace {

struct Snede {
    Wortel x;
    Id lus;
    bool begin;
};
struct Strook {
    Id h, a, b;
    bool begin;
};

// Zoek een dyadisch binnenpunt. Alleen de exacte vergelijking beslist.
Wortel tussen(const Wortel& a, const Wortel& b) {
    auto t = Maat((a.hoog+b.laag)/2);
    if (detail::vergelijk(a,t) < 0 && detail::vergelijk(b,t) > 0) return t;
    Geheel l = -1000000001, h = 1000000001, d = 1;
    for (;;) {
        auto m = l+h;
        d = d+d;
        Wortel x(m,0,0,d);
        l = l+l; h = h+h;
        if (vergelijk(x,a) <= 0) l = m;
        else if (vergelijk(x,b) >= 0) h = m;
        else return x;
    }
}

class Lussen {
    BRep& b;
    const Vlak& vlak;
    const Drager& d;
    const std::vector<Halfribbe>& rij;
    std::vector<Id>& groep;
    int k, u, v;
    std::vector<Strook> kanten;
    std::vector<Id> peilen;
    std::vector<Id> volgorde;

    const Wortel& p(Id i, int j) const { return b.exact[i][j]; }

    Id wortel(Id i) {
        while (groep[i] != i) { groep[i] = groep[groep[i]]; i = groep[i]; }
        return i;
    }

    // x op de lijn of ellips bij v=t. De vlaknormaal bevat ten minste één nul.
    Wortel positie(const Strook& s, const Wortel& t, int helft) const {
        const auto& rand = b.ribben[rij[s.h].ribbe];
        const auto& c = rand.kromme;
        const auto& n = d.normaal;
        const auto& a = t.a;
        const auto& q = t.d;
        if (c.as == 4) {
            if (!vergelijk(p(s.a,u),p(s.b,u))) return p(s.a,u);
            const auto& buur = b.vlakken[b.lussen[rij[rij[s.h].tegen].lus].vlak].drager;
            const auto& m = buur.normaal;
            auto deler = Geheel(n[k])*m[u]-Geheel(n[u])*m[k];
            const auto teller = (q*buur.peil-a*m[v])*n[k]-(q*d.peil-a*n[v])*m[k];
            if (!deler.teken()) throw std::logic_error("onbepaalde lijnsnede");
            int f = deler.teken();
            return {f*teller,0,0,f*deler*q};
        }
        const int as = helft ? k : c.as-5;
        const int j = as == k ? u : k;
        const auto& cir = helft ? d.cirkel : c.cirkel;
        const auto cv = v == (as+1)%3 ? cir.x : cir.z;
        const auto cj = j == (as+1)%3 ? cir.x : cir.z;
        int tak = detail::vergelijk(p(s.a,j),cj);
        if (!tak) tak = detail::vergelijk(p(s.b,j),cj);
        const auto z = a-cv*q, w = q*q*cir.r*cir.r-z*z;
        if (helft) {
            const auto& g = c.vlak;
            const auto& m = g.normaal;
            int f = m[k] > 0 ? 1 : -1;
            return {f*(q*g.peil-q*cj*m[u]-a*m[v]),-f*tak*m[u],w,f*m[k]*q};
        }
        if (as == k) return {q*cj,tak,w,q};
        const int f = n[u] > 0 ? 1 : -1;
        return {f*(q*d.peil-q*cj*n[k]),-f*tak*n[k],w,f*n[u]*q};
    }

    void stroken(int helft) {
        kanten.clear();
        peilen.clear();
        for (auto l : vlak.lussen) {
            auto h = b.lussen[l].begin;
            do {
                Id a = rij[h].begin, e = rij[rij[h].tegen].begin;
                int s = vergelijk(p(a,v),p(e,v));
                if (s && helft) {
                    const auto& c = d.cirkel;
                    auto tak = detail::vergelijk(p(a,u),c.x);
                    if (!tak) tak = detail::vergelijk(p(e,u),c.x);
                    if (tak != helft) s = 0;
                }
                if (s) {
                    if (s > 0) std::swap(a,e);
                    peilen.insert(peilen.end(),{a,e});
                    const int zin = helft ? -helft : ((u == (k+1)%3) == (d.normaal[k]>0) ? 1 : -1);
                    kanten.push_back({h,a,e,s*zin*vlak.zin > 0});
                }
                h = rij[h].volgende;
            } while (h != b.lussen[l].begin);
        }
        std::stable_sort(peilen.begin(),peilen.end(),[&](Id a, Id e) { return vergelijk(p(a,v),p(e,v)) < 0; });
        std::vector<Snede> rijtje;
        for (std::size_t i = 1; i < peilen.size(); ++i) {
            const auto& a = p(peilen[i-1],v); const auto& e = p(peilen[i],v);
            if (!vergelijk(a,e)) continue;
            const auto t = tussen(a,e);
            rijtje.clear();
            for (const auto& s : kanten)
                if (vergelijk(p(s.a,v),t) < 0 && vergelijk(p(s.b,v),t) > 0)
                    rijtje.push_back({positie(s,t,helft),rij[s.h].lus,s.begin});
            std::stable_sort(rijtje.begin(),rijtje.end(),[](const Snede& x,const Snede& y) {
                if (int w = vergelijk(x.x,y.x)) return w < 0;
                return x.begin < y.begin;
            });
            if (rijtje.size()%2) throw std::logic_error("oneven aantal lussneden");
            for (std::size_t j = 0; j < rijtje.size(); j += 2) {
                const auto& x = rijtje[j]; const auto& y = rijtje[j+1];
                if (!x.begin || y.begin) throw std::logic_error("tegengestelde luszin");
                if (std::find(volgorde.begin(),volgorde.end(),x.lus) == volgorde.end())
                    volgorde.push_back(x.lus);
                groep[wortel(y.lus)] = wortel(x.lus);
            }
        }
    }

public:
    Lussen(BRep& grens, Id i, std::vector<Id>& delen)
        : b(grens), vlak(b.vlakken[i]), d(vlak.drager), rij(b.halfribben), groep(delen) {}

    std::vector<std::vector<Id>> verdeel() {
        if (d.as == 4) {
            const auto& n = d.normaal;
            k = n[0] ? 0 : n[1] ? 1 : 2;
            u = (k+1)%3; v = (k+2)%3;
            if (n[v]) std::swap(u,v);
            stroken(0);
        } else {
            k = d.as-5; u = (k+1)%3; v = (k+2)%3;
            stroken(1); stroken(-1);
        }
        std::vector<std::vector<Id>> uit;
        for (auto l : vlak.lussen) {
            auto i = std::find_if(uit.begin(),uit.end(),[&](const auto& deel) {
                return wortel(l) == wortel(deel.front());
            });
            if (i == uit.end()) uit.push_back({l});
            else i->push_back(l);
        }
        for (auto& deel : uit) {
            for (auto l : volgorde) if (wortel(l) == wortel(deel.front())) {
                std::iter_swap(deel.begin(),std::find(deel.begin(),deel.end(),l));
                break;
            }
        }
        return uit;
    }
};
} // namespace

void splits_lussen(BRep& b) {
    const Id n = Id(b.vlakken.size());
    std::vector<Id> groep(b.lussen.size());
    std::iota(groep.begin(),groep.end(),Id{});
    for (Id i = 0; i < n; ++i) {
        if (b.vlakken[i].lussen.size() == 1) continue;
        auto delen = Lussen(b,i,groep).verdeel();
        b.vlakken[i].lussen = std::move(delen.front());
        for (std::size_t j = 1; j < delen.size(); ++j) {
            for (auto l : delen[j]) b.lussen[l].vlak = Id(b.vlakken.size());
            b.vlakken.push_back({b.vlakken[i].drager,b.vlakken[i].zin,geen,std::move(delen[j])});
        }
    }
}
} // namespace wkern::mal
