// Snijlijnen in de mal: vlakken, mantels en driesneden met exacte punten.
#include "mal.h"
#include <algorithm>
#include <set>
#include <unordered_map>
#include "wis.h"

namespace wkern {
Kromme malboog(const Kromme& k, const Drager& mantel) {
    if (mantel.as == k.as) return k;
    const auto& n = k.vlak.normaal;
    const int s = (n[mantel.as-5] < 0) == (n[k.as-5] < 0) ? 1 : -1;
    return {mantel.as,mantel.cirkel,s*k.zin,k.vlak};
}
}

namespace wkern::mal {
namespace {

int teken(Maat a) { return (a>0)-(a<0); }

int teken(const Geheel& a, const Geheel& b, const Geheel& c) {
    const int s = a.teken(), t = b.teken()*c.teken();
    if (!t || s == t) return s;
    if (!s) return t;
    return s*(a*a-b*b*c).teken();
}

Punt kruis(const Punt& a, const Punt& b) {
    return {a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]};
}

int lineair(const Punt3& p, int u, int v, const Geheel& l, const Geheel& m,
            const Geheel& h) {
    return teken(l*p[u].a+m*p[v].a-h*p[0].d, l*p[u].b+m*p[v].b, p[0].c);
}

int vlakzijde(const Punt3& p, const Drager& d) {
    const auto& n = d.normaal;
    const int k = n[0] ? 0 : n[1] ? 1 : 2;
    if (!n[(k+1)%3] && !n[(k+2)%3]) return detail::vergelijk(p[k],d.peil);
    Geheel a = -d.peil*p[0].d, b;
    for (int j = 0; j < 3; ++j) if (n[j]) {
        a += n[j]*p[j].a;
        b += n[j]*p[j].b;
    }
    return teken(a,b,p[0].c);
}

// De twee doorsnedecoördinaten hebben dezelfde wortel en noemer.
int cirkelzijde(const Punt3& p, int k, Cirkel c) {
    const int u = (k+1)%3, v = (k+2)%3;
    for (auto [i,t] : {std::pair{u,c.x},std::pair{v,c.z}})
        if (p[i].laag > double(t+c.r) || p[i].hoog < double(t-c.r)) return 1;
    const auto& d = p[0].d;
    const auto& w = p[0].c;
    const auto x = p[u].a-c.x*d, z = p[v].a-c.z*d, r = c.r*d;
    const auto& y = p[u].b;
    const auto& t = p[v].b;
    return teken(x*x+z*z-r*r+(y*y+t*t)*w,2*(x*y+z*t),w);
}

int normaalteken(const Punt3& p, int k, const Drager& a, int j) {
    if (a.as == 4) return teken(a.normaal[j]);
    return detail::vergelijk(p[j], j == (k+1)%3 ? a.cirkel.x : a.cirkel.z);
}
} // namespace

bool ligt_op(const Punt3& p, const Drager& d) {
    if (d.as == 4) return d.normaal != Punt{} && !vlakzijde(p,d);
    return d.as >= 5 && d.as <= 7 && d.cirkel.r > 0 && !cirkelzijde(p,d.as-5,d.cirkel);
}

int draai(const Punt3& p, int k, const Drager& a, const Drager& b) {
    if (a.as == 4 && b.as == 4) return teken(kruis(a.normaal,b.normaal)[k]);
    if (b.as == 4) return -draai(p,k,b,a);
    const int u = (k+1)%3, v = (k+2)%3;
    const auto& c = b.cirkel;
    const Maat x = a.as == 4 ? a.normaal[u] : c.x-a.cirkel.x;
    const Maat z = a.as == 4 ? a.normaal[v] : c.z-a.cirkel.z;
    return lineair(p,u,v,-z,x,Geheel(x)*c.z-Geheel(z)*c.x);
}

namespace {
struct Snijlijn {
    Id i, j;
    int k; // Langs k, of om k bij bogen.
    Punt richting;
    Kromme vorm;
    std::vector<Id> knopen;
};
struct Straal {
    Id i;
    int s;
};

Maat midden(const Drager& d, int k) {
    return k == (d.as-5+1)%3 ? d.cirkel.x : d.cirkel.z;
}

// Bij gelijke hoekrollen valt het verschil van de kwadraten uiteen in twee vlakken.
Drager deellijn(const Drager& a, const Drager& b, int s) {
    const int i = a.as-5, j = b.as-5;
    Punt n{};
    n[i] = 1; n[j] = s;
    return {4,midden(b,i)+s*midden(a,j),{},n};
}

bool hoekrollen(const Drager& a, const Drager& b) {
    const int k = 3-(a.as-5)-(b.as-5);
    return midden(a,k) == midden(b,k) && a.cirkel.r == b.cirkel.r;
}

// Gemeenschappelijke asdoorsnede van twee begrensde, haakse mantels.
bool raken(const Drager& a, const Drager& b, Doos vak) {
    const int k = 3-(a.as-5)-(b.as-5);
    auto bereik = [&](const Drager& d) {
        const auto& c = d.cirkel;
        const int as = d.as-5, j = 3-k-as;
        const Maat t = j == (as+1)%3 ? c.x : c.z;
        const Maat h = j == (as+1)%3 ? c.z : c.x;
        Maat l = vak.a[j]-t, r = vak.b[j]-t;
        Maat min = std::max({Maat(0),l,-r}), max = std::max(-l,r);
        const auto laag = Geheel(c.r)*c.r-Geheel(max)*max;
        const auto hoog = Geheel(c.r)*c.r-Geheel(min)*min;
        return std::array<Wortel,4>{Wortel(h,-1,hoog,1),Wortel(h,-1,laag,1),
                                     Wortel(h,1,laag,1),Wortel(h,1,hoog,1)};
    };
    const auto x = bereik(a), y = bereik(b);
    for (int i : {0,2}) for (int j : {0,2}) {
        if (vergelijk(x[i],y[j+1]) > 0 || vergelijk(y[j],x[i+1]) > 0) continue;
        if (detail::vergelijk(x[i],vak.b[k]) > 0 || detail::vergelijk(x[i+1],vak.a[k]) < 0 ||
            detail::vergelijk(y[j],vak.b[k]) > 0 || detail::vergelijk(y[j+1],vak.a[k]) < 0) continue;
        return true;
    }
    return false;
}

// Teken op het open stukje direct na p. Een raaklijn vraagt de tweede afgeleide.
int zijde(const Punt3& p, const Snijlijn& lijn, const Drager& d) {
    const auto& t = lijn.richting;
    const auto& boog = lijn.vorm;
    if (d.as == 4) {
        if (int s = vlakzijde(p,d)) return s;
        const auto& n = d.normaal;
        if (boog.as == 4) {
            if (n[0] == 1 && !n[1] && !n[2]) return teken(t[0]);
            if (n[1] == 1 && !n[0] && !n[2]) return teken(t[1]);
            if (n[2] == 1 && !n[0] && !n[1]) return teken(t[2]);
            return (Geheel(n[0])*t[0]+Geheel(n[1])*t[1]+Geheel(n[2])*t[2]).teken();
        }
        const int k = lijn.k, u = (k+1)%3, v = (k+2)%3;
        const auto& m = boog.vlak.normaal;
        const Geheel l = Geheel(n[u])*m[k]-Geheel(n[k])*m[u];
        const Geheel h = Geheel(n[v])*m[k]-Geheel(n[k])*m[v];
        const auto& c = boog.cirkel;
        int s = lineair(p,u,v,h,-l,h*c.x-l*c.z);
        if (!s) s = -lineair(p,u,v,l,h,l*c.x+h*c.z);
        return teken(m[k])*s;
    }
    const int k = d.as-5, u = (k+1)%3, v = (k+2)%3;
    const auto& c = d.cirkel;
    if (int s = cirkelzijde(p,k,c)) return s;
    if (boog.as == 4) {
        if (!t[u] && !t[v]) return 0;
        int s = lineair(p,u,v,t[u],t[v],Geheel(t[u])*c.x+Geheel(t[v])*c.z);
        return s ? s : 1;
    }
    if (k != lijn.k) {
        Drager a{boog.as,0,boog.cirkel};
        if (!hoekrollen(a,d)) return 1;
        const int s = zijde(p,lijn,deellijn(a,d,1))*zijde(p,lijn,deellijn(a,d,-1));
        return s;
    }
    const auto& a = boog.cirkel;
    const Geheel l = a.x-c.x, m = a.z-c.z;
    if (int s = lineair(p,u,v,m,-l,m*a.x-l*a.z)) return s;
    return -lineair(p,u,v,l,m,l*a.x+m*a.z);
}

class Snijder {
    const Model& m;
    Grens g;
    struct Volgorde {
        const std::vector<Punt3>& punten;
        bool operator()(Id a, Id b) const {
            for (int k = 0; k < 3; ++k)
                if (int s = vergelijk(punten[a][k],punten[b][k])) return s < 0;
            return false;
        }
    };
    std::set<Id,Volgorde> bekend{Volgorde{g.punten}};
    std::vector<Snijlijn> lijnen;
    std::vector<int> tekens;
    std::vector<Straal> stralen, grens;
    std::vector<Id> actief;
    struct Naad { Id a,b,vlak; };
    const std::vector<Naad>& naden;
    Makers* makers;

    const Drager& dr(Id i) const { return m.dragers[i].d; }

    Id punt(Punt3 p) {
        const auto n = Id(g.punten.size());
        g.punten.push_back(std::move(p));
        auto [it, nieuw] = bekend.insert(n);
        if (!nieuw) g.punten.pop_back();
        return *it;
    }

    // Til (x+y√w, z+t√w)/d op tot het vlak.
    static Punt3 til(const Drager& vlak, int k, const Geheel& x, const Geheel& y,
                     const Geheel& z, const Geheel& t, const Geheel& w, const Geheel& d) {
        const int u = (k+1)%3, v = (k+2)%3;
        const auto& n = vlak.normaal;
        const Maat s = teken(n[k]), f = s*n[k];
        const auto q = f*d;
        Punt3 p;
        p[u] = {x*f,y*f,w,q}; p[v] = {z*f,t*f,w,q};
        p[k] = {s*(vlak.peil*d-n[u]*x-n[v]*z), -s*(n[u]*y+n[v]*t),w,q};
        return p;
    }

    void extremen(Snijlijn& lijn) {
        const auto& boog = lijn.vorm;
        const auto& c = boog.cirkel;
        for (int s : {-1,1}) {
            lijn.knopen.push_back(punt(til(boog.vlak,lijn.k,c.x+s*c.r,0,c.z,0,0,1)));
            lijn.knopen.push_back(punt(til(boog.vlak,lijn.k,c.x,0,c.z+s*c.r,0,0,1)));
        }
    }

    template<class F>
    void drie_vlakken(const Drager& a, const Drager& b, const Drager& c, F voeg) {
        const auto& n = a.normaal;
        const auto x = kruis(b.normaal,c.normaal), y = kruis(c.normaal,n), z = kruis(n,b.normaal);
        if (x == Punt{} || y == Punt{} || z == Punt{}) return;
        bool klein = true;
        for (auto p : {n,b.normaal,c.normaal})
            for (Maat t : p) if (t < -1 || t > 1) klein = false;
        if (klein) {
            const Maat d = n[0]*x[0]+n[1]*x[1]+n[2]*x[2];
            if (!d) return;
            Punt3 p;
            for (int k = 0; k < 3; ++k) {
                Maat h = a.peil*x[k]+b.peil*y[k]+c.peil*z[k];
                if (h%d) { klein = false; break; }
                p[k] = Wortel(h/d);
            }
            if (klein) { voeg(std::move(p)); return; }
        }
        const auto d = Geheel(n[0])*x[0]+Geheel(n[1])*x[1]+Geheel(n[2])*x[2];
        const int s = d.teken();
        if (!s) return;
        Punt3 p;
        for (int k = 0; k < 3; ++k)
            p[k] = {s*(Geheel(a.peil)*x[k]+Geheel(b.peil)*y[k]+Geheel(c.peil)*z[k]),0,0,s*d};
        voeg(std::move(p));
    }

    template<class F>
    void drie(const Drager& a, const Drager& b, const Drager& c, F voeg) {
        if (a.as > b.as) { drie(b,a,c,voeg); return; }
        if (b.as > c.as) { drie(a,c,b,voeg); return; }
        if (c.as == 4) { drie_vlakken(a,b,c,voeg); return; }
        if (a.as != 4) return;
        const int k = c.as-5, u = (k+1)%3, v = (k+2)%3;
        const auto& cir = c.cirkel;
        const auto& n = a.normaal;
        if (!n[k]) {
            if (!b.normaal[k]) return;
            drie(b,a,c,voeg);
            return;
        }
        Geheel l, h, w;
        if (b.as == 4) {
            const auto& t = b.normaal;
            l = Geheel(t[u])*n[k]-Geheel(n[u])*t[k];
            h = Geheel(t[v])*n[k]-Geheel(n[v])*t[k];
            w = Geheel(b.peil)*n[k]-Geheel(a.peil)*t[k]-l*cir.x-h*cir.z;
        } else {
            if (b.as != c.as) return;
            Geheel dx = b.cirkel.x-cir.x, dz = b.cirkel.z-cir.z;
            l = 2*dx; h = 2*dz;
            w = dx*dx+dz*dz+Geheel(cir.r)*cir.r-Geheel(b.cirkel.r)*b.cirkel.r;
        }
        const auto d = l*l+h*h;
        if (!d.teken()) return;
        const auto rad = d*cir.r*cir.r-w*w;
        if (rad.teken() < 0) return;
        for (int s : {1,-1}) {
            voeg(til(a,k,d*cir.x+l*w,-s*h,d*cir.z+h*w,s*l,rad,d));
            if (!rad.teken()) break;
        }
    }

    std::vector<std::pair<Id,Id>> overlap() const { return overlappend(m); }
    // Alle paren i < j van dragers met overlappende (gesloten) dozen, oplopend als in een dubbele lus.
    static std::vector<std::pair<Id,Id>> overlappend(const Model& m) {
        const Id n = Id(m.dragers.size());
        std::vector<Id> orde(n);
        for (Id i = 0; i < n; ++i) orde[i] = i;
        std::stable_sort(orde.begin(),orde.end(),[&](Id a, Id b) {
            return m.dragers[a].doos.a[0] < m.dragers[b].doos.a[0];
        });
        std::vector<std::pair<Id,Id>> uit;
        for (std::size_t p = 0; p < orde.size(); ++p) {
            const auto& a = m.dragers[orde[p]].doos;
            for (std::size_t q = p+1; q < orde.size(); ++q) {
                const auto& b = m.dragers[orde[q]].doos;
                if (b.a[0] > a.b[0]) break;
                bool raak = true;
                for (int k = 1; k < 3; ++k) raak = raak && b.a[k] <= a.b[k] && a.a[k] <= b.b[k];
                if (raak) uit.push_back({std::min(orde[p],orde[q]),std::max(orde[p],orde[q])});
            }
        }
        std::stable_sort(uit.begin(),uit.end());
        return uit;
    }

    // Ruimtelijke indeling van de delen: per deel een gesloten doos uit zijn eisen (asvlakken en
    // mantels; de rest begrenst niet), in een rooster van cellen. Een punt buiten de doos van een
    // deel ligt buiten dat deel, dus stuk() mag dat deel overslaan; de volgorde blijft aflopend.
    struct Deelindex {
        bool aan = false;
        std::array<double,3> o{}, h{};
        std::array<int,3> n{};
        std::vector<std::vector<Id>> cellen;
    } index;
    std::vector<Id> kandidaten;

    void indeel() {
        const Id aantal = Id(m.delen.size());
        if (aantal < 64) return;
        const double oneindig = 1e300;
        std::vector<std::array<double,6>> vak(aantal);
        std::array<double,3> lo{oneindig,oneindig,oneindig}, hi{-oneindig,-oneindig,-oneindig};
        for (Id i = 0; i < aantal; ++i) {
            auto& v = vak[i];
            for (int k = 0; k < 3; ++k) { v[k] = -oneindig; v[k+3] = oneindig; }
            for (auto e : m.delen[i].eisen) {
                const auto& d = dr(e.i);
                if (d.as == 4) {
                    const auto& nr = d.normaal;
                    for (int k = 0; k < 3; ++k)
                        if (nr[k] == 1 && !nr[(k+1)%3] && !nr[(k+2)%3]) {
                            if (e.teken > 0) v[k] = std::max(v[k],double(d.peil));
                            else v[k+3] = std::min(v[k+3],double(d.peil));
                        }
                } else if (d.as >= 5 && d.as <= 7 && e.teken < 0) {
                    const int k = d.as-5, u = (k+1)%3, w = (k+2)%3;
                    const auto& c = d.cirkel;
                    v[u] = std::max(v[u],double(c.x)-double(c.r)); v[u+3] = std::min(v[u+3],double(c.x)+double(c.r));
                    v[w] = std::max(v[w],double(c.z)-double(c.r)); v[w+3] = std::min(v[w+3],double(c.z)+double(c.r));
                }
            }
            for (int k = 0; k < 3; ++k) {
                // Ruim naar buiten: de grenzen zijn gehele maten, de omzetting naar double niet altijd exact.
                if (v[k] > -oneindig) { v[k] -= 2+1e-9*std::abs(v[k]); lo[k] = std::min(lo[k],v[k]); hi[k] = std::max(hi[k],v[k]); }
                if (v[k+3] < oneindig) { v[k+3] += 2+1e-9*std::abs(v[k+3]); lo[k] = std::min(lo[k],v[k+3]); hi[k] = std::max(hi[k],v[k+3]); }
            }
        }
        double volume = 1;
        for (int k = 0; k < 3; ++k) {
            if (!(lo[k] <= hi[k])) { lo[k] = 0; hi[k] = 1; }
            if (hi[k]-lo[k] < 1) hi[k] = lo[k]+1;
            volume *= hi[k]-lo[k];
        }
        // Ongeveer één cel per deel, hoogstens 256 per as.
        const double zijde = wis::cbrt(volume/aantal);
        std::size_t totaal = 1;
        for (int k = 0; k < 3; ++k) {
            index.n[k] = int(std::clamp((hi[k]-lo[k])/zijde,1.,256.));
            index.o[k] = lo[k];
            index.h[k] = (hi[k]-lo[k])/index.n[k];
            totaal *= std::size_t(index.n[k]);
        }
        index.cellen.assign(totaal,{});
        for (Id i = 0; i < aantal; ++i) {
            std::array<int,3> a{}, b{};
            for (int k = 0; k < 3; ++k) { a[k] = cel(vak[i][k],k); b[k] = cel(vak[i][k+3],k); }
            for (int x = a[0]; x <= b[0]; ++x) for (int y = a[1]; y <= b[1]; ++y) for (int z = a[2]; z <= b[2]; ++z)
                index.cellen[(std::size_t(x)*index.n[1]+y)*index.n[2]+z].push_back(i);
        }
        index.aan = true;
    }
    int cel(double x, int k) const {
        const double t = (x-index.o[k])/index.h[k];
        if (!(t > 0)) return 0;
        if (t >= index.n[k]) return index.n[k]-1;
        return int(t);
    }
    // De delen die p kunnen bevatten, aflopend.
    void kies(const Punt3& p) {
        kandidaten.clear();
        if (!index.aan) {
            for (Id i = Id(m.delen.size()); i-- > 0;) kandidaten.push_back(i);
            return;
        }
        std::array<int,3> a{}, b{};
        for (int k = 0; k < 3; ++k) { a[k] = cel(p[k].laag,k); b[k] = cel(p[k].hoog,k); }
        for (int x = a[0]; x <= b[0]; ++x) for (int y = a[1]; y <= b[1]; ++y) for (int z = a[2]; z <= b[2]; ++z) {
            const auto& c = index.cellen[(std::size_t(x)*index.n[1]+y)*index.n[2]+z];
            kandidaten.insert(kandidaten.end(),c.begin(),c.end());
        }
        std::stable_sort(kandidaten.begin(),kandidaten.end(),std::greater<Id>());
        kandidaten.erase(std::unique(kandidaten.begin(),kandidaten.end()),kandidaten.end());
    }

    // Elke geïsoleerde driesnede levert een knoop op de drie snijlijnen.
    void rooster() {
        const Id n = Id(m.dragers.size());
        // Paren met overlappende dozen uit een veeg langs x, in de volgorde (i, j) van de dubbele
        // lus; per drager de hogere buren met een snijlijn (oplopend) en een tabel van paren.
        std::vector<std::vector<std::pair<Id,Id>>> boven(n);
        std::unordered_map<std::uint64_t,Id> paren;
        auto paar = [&](Id i, Id k) {
            auto it = paren.find(std::uint64_t(i)*n+k);
            return it == paren.end() ? geen : it->second;
        };
        for (auto [i, j] : overlap()) {
            auto vak = m.dragers[i].doos;
            if (!vak.snij(m.dragers[j].doos)) continue;
            const auto& a = dr(i); const auto& b = dr(j);
            Snijlijn lijn{i,j,0,{},{4},{}};
            if (a.as == 4 && b.as == 4) {
                auto t = kruis(a.normaal,b.normaal);
                if (t == Punt{}) continue;
                lijn.k = t[0] ? 0 : t[1] ? 1 : 2;
                if (t[lijn.k] < 0) for (auto& x : t) x = -x;
                lijn.richting = t;
            } else {
                const auto& cil = a.as == 4 ? b : a;
                const auto& vlak = a.as == 4 ? a : b;
                lijn.k = cil.as-5;
                if (vlak.as != 4) {
                    if (vlak.as != cil.as) continue;
                    if (detail::afstand(vlak.cirkel,cil.cirkel,1) > 0 ||
                        detail::afstand(vlak.cirkel,cil.cirkel,-1) < 0) continue;
                }
                if (vlak.normaal[lijn.k]) {
                    lijn.vorm = {cil.as,cil.cirkel,1,vlak};
                    extremen(lijn);
                } else lijn.richting[lijn.k] = 1;
            }
            const Id id = Id(lijnen.size());
            paren.emplace(std::uint64_t(i)*n+j,id);
            boven[i].push_back({j,id});
            lijnen.push_back(std::move(lijn));
        }
        for (auto& lijn : lijnen) {
            auto vak = m.dragers[lijn.i].doos;
            vak.snij(m.dragers[lijn.j].doos);
            // De derde drager j > lijn.j heeft een snijlijn met beide: loop over de kortste buurlijst.
            const auto& bi = boven[lijn.i];
            const auto& bj = boven[lijn.j];
            auto vanaf = std::upper_bound(bi.begin(),bi.end(),std::pair<Id,Id>{lijn.j,geen},
                [](const auto& a, const auto& b) { return a.first < b.first; });
            const bool via_i = std::size_t(bi.end()-vanaf) < bj.size();
            const std::size_t aantal = via_i ? std::size_t(bi.end()-vanaf) : bj.size();
            for (std::size_t q = 0; q < aantal; ++q) {
                const Id j = via_i ? vanaf[q].first : bj[q].first;
                Id x = via_i ? vanaf[q].second : paar(lijn.i,j);
                Id y = via_i ? paar(lijn.j,j) : bj[q].second;
                if (x == geen || y == geen) continue;
                auto deel = vak;
                if (!deel.snij(m.dragers[j].doos)) continue;
                drie(dr(lijn.i),dr(lijn.j),dr(j),[&](Punt3 p) {
                    if (!deel.bevat(p)) return;
                    Id i = punt(std::move(p));
                    lijn.knopen.push_back(i);
                    lijnen[x].knopen.push_back(i);
                    lijnen[y].knopen.push_back(i);
                });
            }
        }
    }

    bool vol() const {
        for (auto i : actief) {
            const auto& d = m.delen[i];
            bool binnen = true;
            for (auto e : d.eisen)
                if (tekens[e.i] != e.teken) { binnen = false; break; }
            if (binnen) return d.vult;
        }
        return false;
    }

    // Speel alleen voor naamgeving de twee buursectormaskers in receptvolgorde
    // af. Een latere redundante bewerking neemt een bestaand vlak niet over.
    Id maker(Straal grensstraal) const {
        auto zijden = tekens;
        for (auto t : stralen) {
            if (t.i == grensstraal.i && t.s == grensstraal.s) break;
            zijden[t.i] = -t.s;
        }
        bool links = false, rechts = false;
        Id bron = geen;
        for (auto it = actief.rbegin(); it != actief.rend(); ++it) {
            const auto& d = m.delen[*it];
            bool a = true, b = true;
            for (auto e : d.eisen) {
                a &= zijden[e.i] == e.teken;
                b &= (e.i == grensstraal.i ? -grensstraal.s : zijden[e.i]) == e.teken;
            }
            if (a) links = d.vult;
            if (b) rechts = d.vult;
            if (links == rechts) bron = geen;
            else if (bron == geen) bron = *it;
        }
        if (bron == geen) throw std::logic_error("grens zonder bewerking");
        return bron;
    }

    // Orden de normalen in een dwarssnede, bij gelijkheid op getekende kromming.
    void orden(const Punt3& p, int k) {
        const int u = (k+1)%3, v = (k+2)%3;
        auto half = [&](Straal a) {
            int y = normaalteken(p,k,dr(a.i),v)*a.s;
            return y ? y < 0 : normaalteken(p,k,dr(a.i),u)*a.s < 0;
        };
        std::stable_sort(stralen.begin(),stralen.end(),[&](Straal a, Straal b) {
            if (half(a) != half(b)) return half(a) < half(b);
            const auto& x = dr(a.i); const auto& y = dr(b.i);
            if (int s = draai(p,k,x,y)) return a.s*b.s*s > 0;
            const int l = x.as == 4 ? 0 : a.s, r = y.as == 4 ? 0 : b.s;
            if (l != r) return l < r;
            return l > 0 ? x.cirkel.r > y.cirkel.r : x.cirkel.r < y.cirkel.r;
        });
    }

    // De laatste actieve bewerking beslist in elke sector om de snijlijn.
    void stuk(const Snijlijn& lijn, Id a, Id b) {
        const auto& p = g.punten[a];
        std::fill(tekens.begin(),tekens.end(),2);
        tekens[lijn.i] = tekens[lijn.j] = 0;
        actief.clear();
        bool eerste = false, tweede = false;
        stralen.clear();
        kies(p);
        for (Id i : kandidaten) {
            const auto& d = m.delen[i];
            bool binnen = true, rand = false;
            for (auto e : d.eisen) {
                auto& s = tekens[e.i];
                if (s == 2) s = zijde(p,lijn,dr(e.i));
                if (!s) rand = true;
                else if (s != e.teken) { binnen = false; break; }
            }
            if (!binnen) continue;
            actief.push_back(i);
            if (!rand) break;
            for (auto e : d.eisen) if (!tekens[e.i]) {
                if (e.i == lijn.i) eerste = true;
                else if (e.i == lijn.j) tweede = true;
                else if (std::none_of(stralen.begin(),stralen.end(),[&](Straal t) { return e.i == t.i; })) {
                    stralen.push_back({e.i,1}); stralen.push_back({e.i,-1});
                }
            }
        }
        if (!eerste || !tweede) return;
        const auto& x = dr(lijn.i);
        const auto& y = dr(lijn.j);
        const int k = lijn.k;
        int s = 0;
        if (lijn.vorm.as != 4) {
            if (x.as != 4 && y.as != 4) {
                Drager dwars{4,midden(y,k)};
                dwars.normaal[k] = 1;
                s = -zijde(p,lijn,dwars);
            } else s = x.as == 4 ? teken(x.normaal[k]) : -teken(y.normaal[k]);
        } else if (stralen.empty()) s = draai(p,k,x,y);
        if (s) {
            stralen = {{lijn.i,1},{lijn.j,s},{lijn.i,-1},{lijn.j,-s}};
        } else {
            for (Id i : {lijn.i,lijn.j}) {
                stralen.push_back({i,1});
                stralen.push_back({i,-1});
            }
            orden(p,k);
        }
        // Na een hele omloop staan de tekens weer vóór de eerste straal.
        for (auto t : stralen) tekens[t.i] = -t.s;
        bool beton = vol();
        const bool begin = beton;
        grens.clear();
        for (auto t : stralen) {
            tekens[t.i] = -t.s;
            const bool nu = vol();
            if (beton != nu) grens.push_back(t);
            beton = nu;
        }
        if (grens.empty()) return;
        if (grens.size() > 2 && g.contact == geen) g.contact = a;
        for (std::size_t i = begin; i < grens.size(); i += 2) {
            auto van = grens[i], tot = grens[(i+1)%grens.size()];
            if (van.i == tot.i) continue; // Doorlopende drager.
            if ((van.i != lijn.i || tot.i != lijn.j) && (van.i != lijn.j || tot.i != lijn.i)) continue;
            g.kanten.push_back({a,b,{tot.i,-tot.s},{van.i,van.s},lijn.vorm});
            if (makers) makers->push_back({maker(tot),maker(van)});
        }
    }

    void splits(Snijlijn& lijn) {
        auto& rij = lijn.knopen;
        const int k = lijn.k, u = (k+1)%3, v = (k+2)%3;
        const auto& c = lijn.vorm.cirkel;
        const bool boog = lijn.vorm.as != 4;
        const bool recht = dr(lijn.i).as == 4 && dr(lijn.j).as == 4;
        auto kwart = [&](const Punt3& p) {
            int x = detail::vergelijk(p[u],c.x), z = detail::vergelijk(p[v],c.z);
            if (!z) return x > 0 ? 0 : 2;
            return z > 0 ? int(x <= 0) : 2+int(x >= 0);
        };
        auto tak = [&](const Punt3& p, const Punt3& q) {
            if (!recht) {
                if (int s = vergelijk(p[u],q[u])) return s;
                return vergelijk(p[v],q[v]);
            }
            return 0;
        };
        std::stable_sort(rij.begin(),rij.end(),[&](Id a, Id b) {
            const auto& p = g.punten[a]; const auto& q = g.punten[b];
            if (boog) {
                const int i = kwart(p), j = kwart(q);
                if (i != j) return i < j;
                return i < 2 ? vergelijk(p[u],q[u]) > 0 : vergelijk(p[u],q[u]) < 0;
            }
            if (int s = tak(p,q)) return s < 0;
            return vergelijk(p[k],q[k]) < 0;
        });
        rij.erase(std::unique(rij.begin(),rij.end()), rij.end());
        if (boog) rij.push_back(rij.front());
        for (std::size_t j = 1; j < rij.size(); ++j) {
            const Id a = rij[j-1], b = rij[j];
            if (boog || !tak(g.punten[a],g.punten[b])) stuk(lijn,a,b);
        }
    }

public:
    static Grens bouw(const Model& m, Makers* makers) {
        std::vector<Naad> naden;
        Model kopie;
        for (auto [i, j] : overlappend(m)) {
            const auto& a = m.dragers[i];
            if (a.d.as == 4) continue;
            {
                const auto& b = m.dragers[j];
                if (b.d.as == 4 || a.d.as == b.d.as) continue;
                auto vak = a.doos;
                if (!vak.snij(b.doos) || !raken(a.d,b.d,vak)) continue;
                if (!hoekrollen(a.d,b.d)) throw KruisendeMantels{};
                if (naden.empty()) kopie = m;
                for (int s : {-1,1}) {
                    Id k = Id(kopie.dragers.size());
                    kopie.dragers.push_back({deellijn(a.d,b.d,s),vak});
                    naden.push_back({i,j,k});
                }
            }
        }
        return Snijder(naden.empty() ? m : kopie,naden,makers).maak();
    }
    Snijder(const Model& model, const std::vector<Naad>& n, Makers* herkomst)
        : m(model), tekens(m.dragers.size()), naden(n), makers(herkomst) {}
    Grens maak() {
        // De exacte punten bevatten elk drie wortels. Vermijd het telkens
        // verplaatsen van de hele rij bij het invoegen van een nieuwe knoop.
        const auto aantal = m.dragers.size();
        g.punten.reserve(4*aantal);
        g.kanten.reserve(3*aantal);
        lijnen.reserve(4*aantal);
        indeel();
        rooster();
        for (auto& lijn : lijnen) if (lijn.knopen.size() > 1) {
            if (!naden.empty() && lijn.j >= naden.front().vlak) {
                const auto& n = naden[lijn.j-naden.front().vlak];
                if (lijn.i != n.a) continue;
                lijn.j = n.b;
            }
            splits(lijn);
        }
        return std::move(g);
    }
};
} // namespace

Grens sneden(const Model& m, Makers* makers) { return Snijder::bouw(m,makers); }
} // namespace wkern::mal
