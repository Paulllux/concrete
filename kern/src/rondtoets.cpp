// Toets op de B-rep van ronde routes: ribben, dragers en luszin.
#include "rond.h"

namespace wkern::detail {

namespace {
int orde(const Knooppunt& a, const Knooppunt& b, int as) {
    if (as == 0) return vergelijk(a.x,b.x);
    if (as == 2) return vergelijk(a.z,b.z);
    return int(a.y > b.y) - int(a.y < b.y);
}

Richting richting(const BRep& b, Id i) {
    const auto& h = b.halfribben[i];
    const auto& r = b.ribben[h.ribbe];
    const auto& k = r.kromme;
    int zin = k.as == 3 ? k.zin : orde(b.rond[r.b],b.rond[r.a],k.as);
    return {k.as, i == r.heen ? zin : -zin, k.cirkel};
}
}

bool juiste_ribbe(const BRep& b, const Ribbe& r) {
    const auto& p = b.rond[r.a];
    const auto& q = b.rond[r.b];
    const auto& k = r.kromme;
    if (k.as != 3) {
        for (int i = 0; i < 3; ++i)
            if ((orde(p,q,i) != 0) != (i == k.as)) return false;
        return k.as >= 0 && k.as <= 2;
    }
    const auto& c = k.cirkel;
    if (c.r <= 0 || p.y != q.y || !op_cirkel(p,c) || !op_cirkel(q,c)) return false;
    int x0 = vergelijk(p.x,c.x), x1 = vergelijk(q.x,c.x);
    int z0 = vergelijk(p.z,c.z), z1 = vergelijk(q.z,c.z);
    if (x0*x1 < 0 || z0*z1 < 0) return false;
    const int dx = vergelijk(q.x,p.x), dz = vergelijk(q.z,p.z);
    return (k.zin == 1 || k.zin == -1) && dx == -k.zin * (z0 ? z0 : z1)
        && dz == k.zin * (x0 ? x0 : x1);
}

bool juiste_drager(const BRep& b, const Vlak& v, Id i) {
    const auto& h = b.halfribben[i];
    const auto& p = b.rond[h.begin];
    const auto& k = b.ribben[h.ribbe].kromme;
    const auto& d = v.drager;
    if (d.as == 1) return k.as != 1 && p.y == d.peil;
    if (d.as == 0) return k.as != 3 && !vergelijk(p.x,d.peil);
    if (d.as == 2) return k.as != 3 && !vergelijk(p.z,d.peil);
    if (k.as == 1) return op_cirkel(p,d.cirkel);
    return k.as == 3 && k.cirkel == d.cirkel;
}

// Draairichting op het grootste (u,v), ook bij een verticale raaklijn.
int luszin(const BRep& b, Id l) {
    const auto& lus = b.lussen[l];
    const auto& h = b.halfribben;
    const int as = b.vlakken[lus.vlak].drager.as;
    const int u = as == 1 ? 0 : (as+1)%3, v = as == 1 ? 2 : (as+2)%3;
    Id i = lus.begin, voor = i, uit = h[i].volgende;
    do {
        const Id j = h[i].volgende;
        const auto& p = b.rond[h[j].begin];
        const auto& q = b.rond[h[uit].begin];
        const int cmp = orde(p,q,u);
        if (cmp > 0 || (!cmp && orde(p,q,v) > 0)) { voor = i; uit = j; }
        i = j;
    } while (i != lus.begin);
    const auto& p = b.rond[h[uit].begin];
    if (as == 1) return eerder(p,richting(b,uit),richting(b,h[voor].tegen)) ? -1 : 1;
    return orde(p,b.rond[h[h[uit].volgende].begin],u) > 0 ? 1 : -1;
}

} // namespace wkern::detail
