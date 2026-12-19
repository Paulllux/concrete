// Grens van de mal: snijtakken verbinden tot een B-rep, en de toets daarop.
#include "mal.h"
#include <algorithm>

namespace wkern::mal {
namespace {

struct Getal {
    Geheel a,b;
    int teken(const Geheel& w) const {
        int s = a.teken(), t = b.teken()*w.teken();
        if (!t || t == s) return s;
        if (!s) return t;
        return s*(a*a-b*b*w).teken();
    }
    Getal maal(Maat t) const { return {a*t,b*t}; }
    Getal min(const Getal& x) const { return {a-x.a,b-x.b}; }
    Getal maal(const Getal& x, const Geheel& w) const { return {a*x.a+b*x.b*w,a*x.b+b*x.a}; }
};

struct Tak {
    Id h;
    Getal x,y;
    int kromming = 0;
    Maat r = 1;
    bool voor(const Tak& t, const Geheel& w) const {
        auto helft = [&](const Tak& a) {
            int s = a.y.teken(w);
            return s ? s < 0 : a.x.teken(w) < 0;
        };
        if (helft(*this) != helft(t)) return helft(*this) < helft(t);
        const auto det = x.maal(t.y,w).min(y.maal(t.x,w));
        if (int s = det.teken(w)) return s > 0;
        if (kromming != t.kromming) return kromming < t.kromming;
        return kromming > 0 ? r > t.r : r < t.r;
    }
};

int teken(Maat x) { return (x>0)-(x<0); }

class Verbinder {
    const Model& m;
    Grens& g;
    BRep b;
    std::vector<Id> vlak;
    std::vector<std::vector<Id>> uit;

    const Drager& dr(Id h) const { return b.vlakken[vlak[h]].drager; }

    Tak tak(Id i, Id h, Id v) const {
        const auto& p = g.punten[i];
        const auto& d = b.vlakken[v].drager;
        const auto& rand = g.kanten[h/2];
        const auto& c = rand.kromme.as >= 5 && d.as >= 5 ?
            malboog(rand.kromme,d) : rand.kromme;
        const int s = (rand.a == i ? 1 : -1)*(c.as == 4 ? 1 : c.zin);
        const int zin = b.vlakken[v].zin;
        std::array<Getal,3> t{};
        if (c.as == 4) {
            const auto& a = dr(h);
            const auto& q = dr(h^1);
            if (a.as == 4 && q.as == 4) {
                Punt n;
                for (int k = 0; k < 3; ++k) {
                    const int u = (k+1)%3, w = (k+2)%3;
                    n[k] = a.normaal[u]*q.normaal[w]-a.normaal[w]*q.normaal[u];
                }
                const int f = s*teken(n[0] ? n[0] : n[1] ? n[1] : n[2]);
                for (int k = 0; k < 3; ++k) t[k].a = f*n[k];
            } else {
                if (d.as != 4) return {h,{},{zin*s,0}};
                t[std::max(a.as,q.as)-5].a = s;
            }
        } else {
            const int k = c.as-5, u = (k+1)%3, w = (k+2)%3;
            const auto& n = c.vlak.normaal;
            const int j = s*teken(n[k]);
            Getal x{p[u].a-c.cirkel.x*p[0].d,p[u].b}, y{p[w].a-c.cirkel.z*p[0].d,p[w].b};
            t[u] = y.maal(-j*n[k]); t[w] = x.maal(j*n[k]);
            t[k] = y.maal(j*n[u]).min(x.maal(j*n[w]));
            if (d.as != 4) {
                const auto krom = x.maal(n[u]).min(y.maal(-n[w])).teken(p[0].c);
                return {h,{p[0].d*(j*n[k]),0},t[k].maal(zin),zin*j*krom,1};
            }
        }
        const int k = d.normaal[0] ? 0 : d.normaal[1] ? 1 : 2;
        const int buiging = c.as == 4 ? 0 : s*zin*teken(d.normaal[c.as-5]);
        return {h,t[(k+1)%3],t[(k+2)%3].maal(zin),buiging,c.cirkel.r};
    }

    // Kies vanaf de inkomende tak de eerste uitgaande met de klok mee.
    void koppel(Id p, Id v) {
        auto& rij = uit[p];
        std::vector<Tak> takken;
        for (auto i : rij) {
            if (vlak[i] == v) takken.push_back(tak(p,i,v));
            if (vlak[i^1] == v) takken.push_back(tak(p,i^1,v));
        }
        std::stable_sort(takken.begin(),takken.end(),[&](const Tak& a,const Tak& t) {
            const auto& w = g.punten[p][0].c;
            if (a.voor(t,w)) return true;
            if (t.voor(a,w)) return false;
            return b.halfribben[a.h].begin != p && b.halfribben[t.h].begin == p;
        });
        Id vorig = takken.back().h;
        for (auto& t : takken) {
            if (b.halfribben[t.h].begin != p) {
                if (b.halfribben[vorig].begin != p) throw std::logic_error("onregelmatige vlakknoop");
                b.halfribben[t.h].volgende = vorig;
            }
            vorig = t.h;
        }
    }

    void verbind() {
        std::vector<Id> index(m.dragers.size()*2,geen);
        auto helft = [&](Id p, Zijde s) {
            const Id h = Id(vlak.size());
            auto& v = index[s.steun*2+(s.zin>0)];
            if (v == geen) {
                v = Id(b.vlakken.size());
                b.vlakken.push_back({m.dragers[s.steun].d,s.zin,geen,{}});
            }
            vlak.push_back(v);
            uit[p].push_back(h);
            b.halfribben.push_back({p,geen,h^1,geen,h/2});
        };
        for (const auto& k : g.kanten) {
            helft(k.a,k.heen);
            helft(k.b,k.terug);
        }
        auto& rij = b.halfribben;
        for (Id h = 0; h < rij.size(); ++h) {
            if (rij[h].volgende != geen) continue;
            const Id p = rij[h^1].begin;
            Id naar = geen;
            for (auto i : uit[p]) if (vlak[i] == vlak[h]) {
                if (naar != geen) { koppel(p,vlak[h]); break; }
                naar = i;
            }
            if (naar == geen) throw std::logic_error("ontbrekende halfribbe op vlak " + std::to_string(vlak[h]));
            if (rij[h].volgende == geen) rij[h].volgende = naar;
        }
    }

    void waaiers() {
        auto& rij = b.halfribben;
        std::vector<Id> nieuw(rij.size(),geen);
        for (Id p = 0; p < uit.size(); ++p) {
            bool gezien = false;
            for (Id start : uit[p]) if (nieuw[start] == geen) {
                if (gezien && g.contact == geen) g.contact = p;
                gezien = true;
                const Id n = Id(b.exact.size());
                b.exact.push_back(g.punten[p]);
                Id i = start;
                do {
                    if (rij[i].begin != p || nieuw[i] != geen) throw std::logic_error("gebroken waaier");
                    nieuw[i] = n;
                    i = rij[i^1].volgende;
                } while (i != start);
            }
        }
        if (g.contact != geen) b.plaats = g.punten[g.contact];
        for (Id i = 0; i < rij.size(); ++i) rij[i].begin = nieuw[i];
        for (Id i = 0; i < rij.size(); i += 2)
            b.ribben.push_back({nieuw[i],nieuw[i+1],i,i+1,g.kanten[i/2].kromme});
    }

    void lussen() {
        auto& rij = b.halfribben;
        for (Id i = 0; i < rij.size(); ++i) {
            if (rij[i].lus != geen) continue;
            const Id l = Id(b.lussen.size());
            b.lussen.push_back({i,vlak[i]});
            b.vlakken[vlak[i]].lussen.push_back(l);
            Id h = i;
            do {
                rij[h].lus = l;
                h = rij[h].volgende;
            } while (h != i);
        }
    }

    void schillen() {
        splits_lussen(b);
        for (Id i = 0; i < b.vlakken.size(); ++i) {
            if (b.vlakken[i].schil != geen) continue;
            const Id s = Id(b.schillen.size());
            b.schillen.push_back({{i}});
            auto& schil = b.schillen.back();
            b.vlakken[i].schil = s;
            for (std::size_t j = 0; j < schil.vlakken.size(); ++j) {
                for (Id l : b.vlakken[schil.vlakken[j]].lussen) {
                    const Id h = b.lussen[l].begin;
                    Id k = h;
                    do {
                        const Id v = b.lussen[b.halfribben[k^1].lus].vlak;
                        if (b.vlakken[v].schil == geen) {
                            b.vlakken[v].schil = s;
                            schil.vlakken.push_back(v);
                        }
                        k = b.halfribben[k].volgende;
                    } while (k != h);
                }
            }
        }
    }

public:
    Verbinder(const Model& model, Grens& grens) : m(model), g(grens), uit(grens.punten.size()) {}
    BRep maak() {
        const auto n = g.kanten.size();
        vlak.reserve(2*n);
        b.halfribben.reserve(2*n);
        b.ribben.reserve(n);
        b.exact.reserve(g.punten.size());
        b.vlakken.reserve(m.dragers.size());
        verbind();
        waaiers();
        lussen();
        schillen();
        if (b.schillen.size() > 1)
            for (Id i = 0; i < b.schillen.size(); ++i)
                b.schillen[i].holte = detail::malholte(b,i);
        return std::move(b);
    }
};
} // namespace

BRep verbind(const Model& m, Grens g) { return Verbinder(m,g).maak(); }
} // namespace wkern::mal

namespace wkern {
std::string maltoets(const BRep& b) {
    if (b.plaats) return "niet-variëteit";
    if (b.schillen.empty()) return "lege grens";
    const auto& rij = b.halfribben;
    if (rij.size() != 2*b.ribben.size()) return "aantal halfribben";
    std::vector<Id> aantal(b.exact.size());
    for (Id i = 0; i < rij.size(); ++i) {
        const auto& h = rij[i];
        if (h.begin >= aantal.size() || h.tegen >= rij.size() || h.volgende >= rij.size() ||
            h.lus >= b.lussen.size() || h.ribbe >= b.ribben.size()) return "verwijzing buiten bereik";
        if (rij[h.tegen].tegen != i || rij[h.tegen].ribbe != h.ribbe ||
            rij[h.tegen].begin != rij[h.volgende].begin || rij[h.volgende].lus != h.lus ||
            h.begin == rij[h.tegen].begin) return "onjuiste halfribbe";
        ++aantal[h.begin];
    }
    for (Id i = 0; i < b.ribben.size(); ++i) {
        const auto& r = b.ribben[i];
        if (r.heen >= rij.size() || r.terug >= rij.size() || rij[r.heen].tegen != r.terug ||
            rij[r.heen].ribbe != i || rij[r.heen].begin != r.a || rij[r.terug].begin != r.b)
            return "verkeerde ribbeverwijzing";
        const auto& c = r.kromme;
        if (c.as == 4) continue;
        if (c.as < 5 || c.as > 7 || !c.vlak.normaal[c.as-5] || std::abs(c.zin) != 1)
            return "ongeldige snijboog";
        for (auto p : {r.a,r.b})
            if (!mal::ligt_op(b.exact[p],c.vlak) ||
                !mal::ligt_op(b.exact[p],{c.as,0,c.cirkel})) return "punt buiten snijboog";
    }
    std::vector<Id> schil(b.exact.size(),geen);
    std::vector<bool> bezocht(rij.size());
    std::size_t nv = 0, nl = 0, nh = 0;
    for (Id i = 0; i < b.schillen.size(); ++i) {
        Maat euler = 0;
        for (auto f : b.schillen[i].vlakken) {
            if (f >= b.vlakken.size() || b.vlakken[f].schil != i) return "verkeerde schilverwijzing";
            ++nv;
            const auto& v = b.vlakken[f];
            if (v.lussen.empty() || (v.zin != -1 && v.zin != 1)) return "ongeldig vlak";
            euler += 2-Maat(v.lussen.size());
            for (auto l : v.lussen) {
                if (l >= b.lussen.size() || b.lussen[l].vlak != f) return "verkeerde lusverwijzing";
                ++nl;
                Id h = b.lussen[l].begin;
                do {
                    if (h >= rij.size() || rij[h].lus != l || bezocht[h]) return "gebroken lus";
                    bezocht[h] = true;
                    ++nh;
                    const Id a = rij[h].begin, t = rij[rij[h].tegen].begin;
                    if (!mal::ligt_op(b.exact[a],v.drager)) return "punt buiten drager";
                    if (schil[a] == geen) { schil[a] = i; ++euler; }
                    if (schil[a] != i) return "gedeelde schilknoop";
                    if (a < t) --euler;
                    if (v.drager.as > 4 && b.ribben[rij[h].ribbe].kromme.as == 4) {
                        for (int k = 0; k < 3; ++k)
                            if (k != v.drager.as-5 && vergelijk(b.exact[a][k],b.exact[t][k]))
                                return "scheve beschrijvende";
                    }
                    h = rij[h].volgende;
                } while (h != b.lussen[l].begin);
            }
        }
        if (euler > 2 || euler%2) return "Eulergetal van schil";
    }
    if (nv != b.vlakken.size() || nl != b.lussen.size() || nh != rij.size() ||
        std::find(schil.begin(),schil.end(),geen) != schil.end()) return "los grensstuk";
    for (Id i = 0; i < rij.size(); ++i) {
        auto& n = aantal[rij[i].begin];
        if (!n) continue;
        Id h = i;
        do {
            if (!n) return "open waaier";
            --n;
            h = rij[rij[h].tegen].volgende;
        } while (h != i);
        if (n) return "dubbele waaier";
    }
    return {};
}
} // namespace wkern
