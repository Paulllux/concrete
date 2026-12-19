// Mal: een bewerkingsreeks als model van delen, steunen en voorwaarden, voor de exacte grens.
#include "mal.h"
#include <algorithm>
#include <numeric>

namespace wkern {
bool fase4(const std::vector<Bewerking>& ops) {
    for (const auto& op : ops)
        if (op.soort == Soort::afschuin || op.soort == Soort::afrond ||
            !op.profiel.empty() || (op.straal && op.as != 1)) return true;
    return false;
}

namespace mal {
namespace {
using Paar = std::array<Maat,2>;

void bereik(Maat x) {
    // Dan passen normaal, inproduct en 2D-determinant in int64.
    if (x < -1000000000 || x > 1000000000) throw NietOndersteund("buiten lokaal bereik van 1 km");
}

Punt eenheid(int k) {
    Punt n{};
    n[k] = 1;
    return n;
}

Maat draaiing(Paar a, Paar b, Paar c) {
    return (b[0]-a[0])*(c[1]-a[1]) - (b[1]-a[1])*(c[0]-a[0]);
}

void laag(Model& m, Deel& deel, Doos b, int k) {
    if (b.a[k] >= b.b[k]) throw std::invalid_argument("niet-positieve lengte");
    deel.eisen.push_back(m.vlak(eenheid(k), b.a, 1, b));
    deel.eisen.push_back(m.vlak(eenheid(k), b.b, -1, b));
}
}

bool Doos::snij(const Doos& t) {
    for (int k = 0; k < 3; ++k) {
        a[k] = std::max(a[k], t.a[k]);
        b[k] = std::min(b[k], t.b[k]);
        if (a[k] > b[k]) return false;
    }
    return true;
}

bool Doos::bevat(const Punt3& p) const {
    for (int k = 0; k < 3; ++k)
        if (detail::vergelijk(p[k],a[k]) < 0 || detail::vergelijk(p[k],b[k]) > 0) return false;
    return true;
}

static std::uint64_t sleutel(const Drager& d) {
    std::uint64_t h = std::uint64_t(d.as)*0x9E3779B97F4A7C15ull;
    for (Maat x : {d.peil,d.cirkel.x,d.cirkel.z,d.cirkel.r,d.normaal[0],d.normaal[1],d.normaal[2]})
        h = (h^std::uint64_t(x))*0x100000001B3ull+(h>>29);
    return h;
}

static Voorwaarde voeg(Model& m, Drager d, int s, const Doos& b) {
    // Dezelfde eerste gelijke drager als een lineaire zoektocht, via de zoektabel.
    for (; m.geteld < m.dragers.size(); ++m.geteld)
        m.gezien[sleutel(m.dragers[m.geteld].d)].push_back(Id(m.geteld));
    auto it = m.gezien.find(sleutel(d));
    if (it != m.gezien.end()) for (Id i : it->second) {
        auto& v = m.dragers[i];
        if (v.d.as != d.as || v.d.peil != d.peil || v.d.normaal != d.normaal ||
            !(v.d.cirkel == d.cirkel)) continue;
        for (int k = 0; k < 3; ++k) {
            v.doos.a[k] = std::min(v.doos.a[k], b.a[k]);
            v.doos.b[k] = std::max(v.doos.b[k], b.b[k]);
        }
        return {i,s};
    }
    m.dragers.push_back({d,b});
    return {Id(m.dragers.size()-1),s};
}

Voorwaarde Model::vlak(Punt n, Punt p, int s, Doos b) {
    const auto g = std::gcd(n[0],std::gcd(n[1],n[2]));
    if (!g) throw std::invalid_argument("lege normaal");
    int k = n[0] ? 0 : n[1] ? 1 : 2;
    const auto f = n[k] < 0 ? -g : g;
    for (auto& x : n) x /= f;
    if (n == eenheid(k)) b.a[k] = b.b[k] = p[k];
    const auto h = n[0]*p[0] + n[1]*p[1] + n[2]*p[2];
    return voeg(*this, {4,h,{},n}, f < 0 ? -s : s, b);
}

Voorwaarde Model::rond(int as, Punt p, Maat r, int s, Doos b) {
    return voeg(*this, {5+as,0,{p[(as+1)%3],p[(as+2)%3],r}}, s, b);
}

void Model::doos(Doos b, bool vult) {
    Deel deel{vult,{}};
    for (int k = 0; k < 3; ++k) laag(*this,deel,b,k);
    delen.push_back(std::move(deel));
}

// Profielassen in oplopende volgorde. Splits alleen holle veelhoeken.
void Model::prisma(int as, const std::vector<Paar>& profiel, Maat a, Maat b, bool vult) {
    const int u = as == 0 ? 1 : 0, v = as == 2 ? 1 : 2;
    auto p = profiel;
    for (auto q : p) { bereik(q[0]); bereik(q[1]); }
    p.erase(std::unique(p.begin(),p.end()),p.end());
    if (!p.empty() && p.front() == p.back()) p.pop_back();
    auto stuk = [&](const std::vector<Paar>& rij) {
        Doos vak{};
        vak.a[as] = a; vak.b[as] = b;
        vak.a[u] = vak.b[u] = rij.front()[0];
        vak.a[v] = vak.b[v] = rij.front()[1];
        for (auto q : rij) {
            vak.a[u] = std::min(vak.a[u],q[0]); vak.a[v] = std::min(vak.a[v],q[1]);
            vak.b[u] = std::max(vak.b[u],q[0]); vak.b[v] = std::max(vak.b[v],q[1]);
        }
        Deel deel{vult,{}};
        laag(*this,deel,vak,as);
        auto q = rij.back();
        for (auto t : rij) {
            Punt n{}, x{};
            n[u] = q[1]-t[1]; n[v] = t[0]-q[0];
            x[u] = q[0]; x[v] = q[1];
            auto rand = vak;
            rand.a[u] = std::min(q[0],t[0]); rand.b[u] = std::max(q[0],t[0]);
            rand.a[v] = std::min(q[1],t[1]); rand.b[v] = std::max(q[1],t[1]);
            deel.eisen.push_back(vlak(n,x,1,rand));
            q = t;
        }
        delen.push_back(std::move(deel));
    };
    Geheel opp;
    if (!p.empty()) for (std::size_t i = 1; i+1 < p.size(); ++i)
        opp += draaiing(p[0],p[i],p[i+1]);
    if (!opp.teken()) throw std::invalid_argument("leeg prismaprofiel");
    if (opp.teken() < 0) std::reverse(p.begin(),p.end());
    for (;;) {
        const auto n = p.size();
        bool bol = true;
        for (std::size_t i = 0; i < n; ++i)
            if (draaiing(p[(i+n-1)%n],p[i],p[(i+1)%n]) < 0) bol = false;
        if (bol) { stuk(p); return; }
        std::size_t i = 0;
        for (; i < n; ++i) {
            const auto x = p[(i+n-1)%n], y = p[i], z = p[(i+1)%n];
            if (draaiing(x,y,z) <= 0) continue;
            bool leeg = true;
            for (auto q : p)
                if (q != x && q != y && q != z && draaiing(x,y,q) >= 0 &&
                    draaiing(y,z,q) >= 0 && draaiing(z,x,q) >= 0) leeg = false;
            if (leeg) {
                stuk({x,y,z});
                p.erase(p.begin()+i);
                break;
            }
        }
        if (i == n) throw std::invalid_argument("geen eenvoudige veelhoek");
    }
}

namespace {
void hoekstuk(Model& m, int as, Maat a, Maat b, Maat p, Maat q, int sx, int sz,
              Maat d, bool rond, bool vul) {
    if (a >= b) return;
    const Maat x = p+sx*d, z = q+sz*d;
    bereik(x); bereik(z);
    if (!rond) {
        m.prisma(as,{{p,q},{x,q},{p,z}},a,b,false);
        return;
    }
    const int u = as == 0 ? 1 : 0;
    Punt c{};
    c[u] = x; c[2] = z;
    Doos vak{};
    vak.a[as] = a; vak.b[as] = b;
    vak.a[u] = std::min(p,x); vak.b[u] = std::max(p,x);
    vak.a[2] = std::min(q,z); vak.b[2] = std::max(q,z);
    m.doos(vak,vul);
    m.delen.back().eisen.push_back(m.rond(as,c,d,1,vak));
}

// Een opening onderbreekt de mal niet. Een nok kan de rand verlengen of onderbreken.
Model positief(const Model& m) {
    Model uit;
    std::vector<Id> index(m.dragers.size(),geen);
    for (auto deel : m.delen) if (deel.vult) {
        for (auto& e : deel.eisen) {
            auto& i = index[e.i];
            if (i == geen) {
                i = Id(uit.dragers.size());
                uit.dragers.push_back(m.dragers[e.i]);
            }
            e.i = i;
        }
        uit.delen.push_back(std::move(deel));
    }
    return uit;
}

Maat geheel(const Wortel& x) {
    const auto t = Maat(x.waarde());
    if (detail::vergelijk(x,t)) throw NietOndersteund("lat eindigt buiten het maatrooster");
    return t;
}

struct Lat {
    std::array<Maat,6> hoek;
    Id a,b;
};

void latten(Model& m, const Bewerking& op) {
    const auto d = op.straal;
    const bool rond = op.soort == Soort::afrond;
    if (d <= 0) throw std::invalid_argument("niet-positieve latmaat");
    for (auto p : op.profiel) { bereik(p[0]); bereik(p[1]); }
    const auto basis = op.boven ? positief(m) : Model{};
    const auto& bron = op.boven ? basis : m;
    const auto grens = sneden(bron);
    std::vector<Lat> lat;
    for (const auto& rand : grens.kanten) {
        const auto& l = bron.dragers[rand.heen.steun].d;
        const auto& r = bron.dragers[rand.terug.steun].d;
        bool links = l.normaal == eenheid(2);
        const auto& dwars = links ? r : l;
        const auto& top = links ? l : r;
        if (top.normaal != eenheid(2)) continue;
        int u = dwars.normaal[0] ? 0 : 1, k = 1-u;
        if (dwars.normaal != eenheid(u) || (!op.boven && k != 1)) continue;
        const Maat x = dwars.peil, z = top.peil;
        const int sx = links ? rand.terug.zin : rand.heen.zin;
        const int sz = links ? rand.heen.zin : rand.terug.zin;
        const bool hol = (links ? 1 : -1)*(k ? 1 : -1)*sx*sz < 0;
        if (op.boven) {
            if (hol || sz != 1 || std::abs(z-op.hoek[2]) >= 500 ||
                std::abs(x-op.hoek[u]-(sx > 0 ? op.maten[u] : 0)) >= 500) continue;
        } else if (std::none_of(op.profiel.begin(),op.profiel.end(),[&](Paar q) {
            return std::abs(x-q[0]) < 500 && std::abs(z-q[1]) < 500;
        })) continue;
        if (!rond && hol) continue;
        const int t = hol ? 1 : -1;
        lat.push_back({{k,x,z,t*sx,t*sz,hol},rand.a,rand.b});
    }
    // Voeg tussensneden samen vóór de lengtekeuze.
    std::stable_sort(lat.begin(),lat.end(),[&](const Lat& a, const Lat& b) {
        if (a.hoek != b.hoek) return a.hoek < b.hoek;
        auto k = a.hoek[0];
        return vergelijk(grens.punten[a.a][k],grens.punten[b.a][k]) < 0;
    });
    for (std::size_t i = 0; i < lat.size();) {
        auto stuk = lat[i++];
        while (i < lat.size() && lat[i].hoek == stuk.hoek && lat[i].a == stuk.b)
            stuk.b = lat[i++].b;
        auto [k,x,z,sx,sz,hol] = stuk.hoek;
        const auto a = geheel(grens.punten[stuk.a][k]), b = geheel(grens.punten[stuk.b][k]);
        if (op.boven || b-a > op.maten[1])
            hoekstuk(m,int(k),a,b,x,z,int(sx),int(sz),d,rond,hol != 0);
    }
}
}

void Model::voeg_toe(const Bewerking& op) {
    if (op.soort == Soort::basis) { delen.clear(); dragers.clear(); gezien.clear(); geteld = 0; }
    const auto& p = op.hoek;
    for (int k = 0; k < 3; ++k) {
        bereik(p[k]); bereik(op.maten[k]); bereik(p[k]+op.maten[k]);
    }
    bereik(op.straal);
    if (op.soort == Soort::afschuin || op.soort == Soort::afrond) { latten(*this,op); return; }
    const bool vult = op.soort != Soort::min;
    if (!op.profiel.empty()) { prisma(1,op.profiel,p[1],p[1]+op.maten[1],vult); return; }
    Doos vak{p,p};
    for (int i = 0; i < 3; ++i) vak.b[i] += op.maten[i];
    if (!op.straal) { doos(vak,vult); return; }
    if (op.as < 0 || op.as > 2 || op.straal < 0) throw std::invalid_argument("ongeldige cilinder");
    for (int k = 0; k < 3; ++k) if (k != op.as) {
        vak.a[k] = p[k]-op.straal; vak.b[k] = p[k]+op.straal;
        bereik(vak.a[k]); bereik(vak.b[k]);
    }
    Deel deel{vult,{}};
    laag(*this,deel,vak,op.as);
    deel.eisen.push_back(rond(op.as,p,op.straal,-1,vak));
    delen.push_back(std::move(deel));
}
} // namespace mal

mal::Model mal::model_van(const std::vector<Bewerking>& ops,std::vector<Id>& bron,
                         std::vector<Genegeerd>& genegeerd,bool met_namen) {
    if (ops.empty() || ops[0].soort != Soort::basis) throw std::invalid_argument("recept zonder basis");
    mal::Model m;
    m.dragers.reserve(6*ops.size());
    m.delen.reserve(ops.size()+4);
    const bool volg = met_namen || std::any_of(ops.begin(),ops.end(),[](const auto& op) {
        return op.keuze == Keuze::namen;
    });
    bool malroute = false;
    for (Id i = 0; i < ops.size(); ++i) {
        const auto& op = ops[i];
        if (op.soort == Soort::basis) bron.clear();
        if (op.keuze == Keuze::standaard) m.voeg_toe(op);
        else {
            // Dezelfde grens en volgnummering als bij uitvoer van het deelrecept.
            mal::Makers makers;
            auto* eerder = malroute && op.keuze == Keuze::namen ? &makers : nullptr;
            const auto b = malroute ? mal::verbind(m,mal::sneden(m,eerder)) :
                bouw(std::vector<Bewerking>(ops.begin(),ops.begin()+i));
            Namen tussen;
            if (op.keuze == Keuze::namen) mal::benoem(m,ops,bron,b,tussen,eerder);
            mal::kies(m,op,i,b,tussen,genegeerd);
        }
        if (volg) bron.resize(m.delen.size(),i);
        malroute |= op.soort == Soort::afschuin || op.soort == Soort::afrond ||
                    !op.profiel.empty() || (op.straal && op.as != 1);
    }
    return m;
}

BRep bouw_mal(const std::vector<Bewerking>& ops, Namen* namen) {
    std::vector<Id> bron;
    std::vector<Genegeerd> genegeerd;
    auto m=mal::model_van(ops,bron,genegeerd,namen!=nullptr);
    mal::Makers makers;
    auto b = mal::verbind(m,mal::sneden(m,namen ? &makers : nullptr));
    b.genegeerd = std::move(genegeerd);
    if (namen) mal::benoem(m,ops,bron,b,*namen,&makers);
    return b;
}
} // namespace wkern
