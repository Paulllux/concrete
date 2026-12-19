// Namen van ribben naar de bewerking en de drager die ze maakten, voor rand- en vlakkeuzes.
#include "mal.h"
#include <algorithm>
#include <map>

namespace wkern::mal {
Punt3 punt(const BRep& b, Id i) {
    if (!b.exact.empty()) return b.exact[i];
    if (!b.rond.empty()) {
        const auto& p = b.rond[i];
        return {p.x,p.y,p.z};
    }
    const auto& p = b.punten[i];
    return {p[0],p[1],p[2]};
}

// Eén notatie voor de drie bouwroutes. Bij een y-cilinder wordt (x,z) hier (z,x).
Drager drager(Drager d) {
    if (d.as < 3) {
        d.normaal[d.as] = 1;
        d.as = 4;
    } else if (d.as == 3) {
        std::swap(d.cirkel.x,d.cirkel.z);
        d.as = 6;
    }
    return d;
}

Id vlak(const BRep& b, Id h) { return b.lussen[b.halfribben[h].lus].vlak; }

namespace {
int orde(const Punt3& p, const Punt3& q) {
    for (int k = 0; k < 3; ++k)
        if (int s = vergelijk(p[k],q[k])) return s;
    return 0;
}

bool zelfde(const Drager& a, const Drager& b) {
    return a.as == b.as && a.normaal == b.normaal && a.peil == b.peil && a.cirkel == b.cirkel;
}

std::string rol(const Bewerking& op, const Drager& d, int zin) {
    const bool lat = op.soort == Soort::afschuin || op.soort == Soort::afrond;
    if (d.as >= 5) {
        if (op.soort == Soort::afschuin) return "lat:eindmantel";
        return lat ? "afrond:mantel" : "cyl:mantel";
    }
    const auto& n = d.normaal;
    const int k = n[0] ? 0 : n[1] ? 1 : 2;
    const std::string zijde = std::string(zin < 0 ? "-" : "+") + "xyz"[k];
    if (lat) {
        if (n[(k+1)%3] || n[(k+2)%3]) return "lat:schuin";
        return (op.soort == Soort::afschuin ? "lat:eind" : "afrond:eind") + zijde;
    }
    if (op.profiel.empty()) return (op.straal ? "cyl" : "box") + zijde;
    if (k == 1) return "prism_y" + zijde;
    const auto& p = op.profiel;
    for (std::size_t i = 0; i < p.size(); ++i) {
        const auto a = p[i], b = p[(i+1)%p.size()];
        auto op_lijn = [&](const auto& q) { return n[0]*q[0]+n[2]*q[1] == d.peil; };
        if (a != b && op_lijn(a) && op_lijn(b)) return "prism_y:zijde" + std::to_string(i);
    }
    throw std::logic_error("onbekende profielzijde");
}

} // namespace

// Hetzelfde paar kan door een uitsparing meermaals voorkomen. Orden op de
// twee exacte uiteinden, onafhankelijk van luszin, nummer of aanmaakvolgorde.
void benoem_ribben(const BRep& b, const std::vector<Punt3>& p, Namen& namen) {
    std::map<std::string,std::vector<Id>> groepen;
    for (Id i = 0; i < b.ribben.size(); ++i) {
        const auto& r = b.ribben[i];
        auto a = namen.vlakken[vlak(b,r.heen)], t = namen.vlakken[vlak(b,r.terug)];
        if (t < a) a.swap(t);
        groepen[a+"|"+t].push_back(i);
    }
    namen.ribben.resize(b.ribben.size());
    auto einden = [&](Id i) {
        const auto& r = b.ribben[i];
        return orde(p[r.a],p[r.b]) < 0 ? std::pair{r.a,r.b} : std::pair{r.b,r.a};
    };
    for (auto& [naam,rij] : groepen) {
        std::stable_sort(rij.begin(),rij.end(),[&](Id i,Id j) {
            const auto [a,c] = einden(i);
            const auto [x,y] = einden(j);
            if (int s = orde(p[a],p[x])) return s < 0;
            if (int s = orde(p[c],p[y])) return s < 0;
            // Twee sectoren van een contact kunnen dezelfde lijn innemen.
            auto sector = [&](Id nr,Id begin) {
                const auto& r = b.ribben[nr];
                const auto h = r.a == begin ? r.heen : r.terug;
                const auto f = vlak(b,h);
                return std::pair{namen.vlakken[f],b.vlakken[f].zin};
            };
            return sector(i,a) < sector(j,x);
        });
        for (std::size_t i = 0; i < rij.size(); ++i)
            namen.ribben[rij[i]] = rij.size() == 1 ? naam : naam+"#"+std::to_string(i+1);
    }
}
void benoem(const Model& m, const std::vector<Bewerking>& ops, const std::vector<Id>& bron,
            const BRep& b, Namen& namen, const Makers* bekend) {
    Makers nieuw;
    const auto g = bekend ? Grens{} : sneden(m,&nieuw);
    const auto& makers = bekend ? *bekend : nieuw;
    std::vector<Punt3> p;
    for (Id i = 0; i < b.rond.size()+b.punten.size()+b.exact.size(); ++i) p.push_back(punt(b,i));
    std::vector<Id> herkomst(b.vlakken.size(),geen);
    // De bak- en y-routes hebben overbodige tussenknopen al verwijderd.
    // Zoek het begin van de gerichte rand met dezelfde twee dragers.
    for (Id h = 0; h < b.halfribben.size(); ++h) {
        const auto f = vlak(b,h);
        auto& i = herkomst[f];
        if (!b.exact.empty()) {
            i = std::min(i,bron[makers[h/2][h%2]]);
            continue;
        }
        const auto& v = b.vlakken[f];
        const auto& t = b.vlakken[vlak(b,b.halfribben[h].tegen)];
        const auto a = drager(v.drager), c = drager(t.drager);
        const auto& begin = p[b.halfribben[h].begin];
        for (Id j = 0; j < g.kanten.size(); ++j) {
            const auto& r = g.kanten[j];
            for (int terug = 0; terug < 2; ++terug) {
                const auto l = terug ? r.terug : r.heen, z = terug ? r.heen : r.terug;
                if (l.zin == v.zin && z.zin == t.zin && zelfde(a,m.dragers[l.steun].d) &&
                    zelfde(c,m.dragers[z.steun].d) && !orde(begin,g.punten[terug ? r.b : r.a]))
                    i = std::min(i,bron[makers[j][terug]]);
            }
        }
    }
    namen.vlakken.resize(b.vlakken.size());
    for (Id f = 0; f < b.vlakken.size(); ++f) {
        const auto i = herkomst[f];
        if (i == geen) throw std::logic_error("vlak zonder herkomst");
        const auto& v = b.vlakken[f];
        const int zin = ops[i].soort == Soort::min ? -v.zin : v.zin;
        namen.vlakken[f] = std::to_string(i)+":"+rol(ops[i],drager(v.drager),zin);
    }
    benoem_ribben(b,p,namen);
}
} // namespace wkern::mal

namespace wkern {
void benoem(const std::vector<Bewerking>& ops, const BRep& b, Namen& namen) {
    mal::Model m;
    std::vector<Id> bron;
    for (Id i = 0; i < ops.size(); ++i) {
        if (ops[i].soort == Soort::basis) bron.clear();
        m.voeg_toe(ops[i]);
        bron.resize(m.delen.size(),i);
    }
    mal::benoem(m,ops,bron,b,namen);
}
} // namespace wkern
