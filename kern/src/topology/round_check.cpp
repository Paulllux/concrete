// Check of the B-rep of round routes: edges, surfaces and loop sense.
#include "topology/round.h"

namespace wkern::detail {

namespace {
int ordering(const SurdPoint& a, const SurdPoint& b, int axis) {
    if (axis == 0) return compare(a.x,b.x);
    if (axis == 2) return compare(a.z,b.z);
    return int(a.y > b.y) - int(a.y < b.y);
}

Direction direction(const BRep& b, Id i) {
    const auto& h = b.half_edges[i];
    const auto& r = b.edges[h.edge];
    const auto& k = r.curve;
    int sense = k.axis == 3 ? k.sense : ordering(b.round[r.b],b.round[r.a],k.axis);
    return {k.axis, i == r.forward ? sense : -sense, k.circle};
}
}

bool correct_edge(const BRep& b, const Edge& r) {
    const auto& p = b.round[r.a];
    const auto& q = b.round[r.b];
    const auto& k = r.curve;
    if (k.axis != 3) {
        for (int i = 0; i < 3; ++i)
            if ((ordering(p,q,i) != 0) != (i == k.axis)) return false;
        return k.axis >= 0 && k.axis <= 2;
    }
    const auto& c = k.circle;
    if (c.r <= 0 || p.y != q.y || !on_circle(p,c) || !on_circle(q,c)) return false;
    int x0 = compare(p.x,c.x), x1 = compare(q.x,c.x);
    int z0 = compare(p.z,c.z), z1 = compare(q.z,c.z);
    if (x0*x1 < 0 || z0*z1 < 0) return false;
    const int dx = compare(q.x,p.x), dz = compare(q.z,p.z);
    return (k.sense == 1 || k.sense == -1) && dx == -k.sense * (z0 ? z0 : z1)
        && dz == k.sense * (x0 ? x0 : x1);
}

bool correct_surface(const BRep& b, const Face& v, Id i) {
    const auto& h = b.half_edges[i];
    const auto& p = b.round[h.begin];
    const auto& k = b.edges[h.edge].curve;
    const auto& d = v.surface;
    if (d.axis == 1) return k.axis != 1 && p.y == d.level;
    if (d.axis == 0) return k.axis != 3 && !compare(p.x,d.level);
    if (d.axis == 2) return k.axis != 3 && !compare(p.z,d.level);
    if (k.axis == 1) return on_circle(p,d.circle);
    return k.axis == 3 && k.circle == d.circle;
}

// Orientation at the largest (u,v), also with a vertical tangent.
int loop_sense(const BRep& b, Id l) {
    const auto& loop = b.loops[l];
    const auto& h = b.half_edges;
    const int axis = b.faces[loop.face].surface.axis;
    const int u = axis == 1 ? 0 : (axis+1)%3, v = axis == 1 ? 2 : (axis+2)%3;
    Id i = loop.begin, before = i, out = h[i].next;
    do {
        const Id j = h[i].next;
        const auto& p = b.round[h[j].begin];
        const auto& q = b.round[h[out].begin];
        const int cmp = ordering(p,q,u);
        if (cmp > 0 || (!cmp && ordering(p,q,v) > 0)) { before = i; out = j; }
        i = j;
    } while (i != loop.begin);
    const auto& p = b.round[h[out].begin];
    if (axis == 1) return earlier(p,direction(b,out),direction(b,h[before].opposite)) ? -1 : 1;
    return ordering(p,b.round[h[h[out].next].begin],u) > 0 ? 1 : -1;
}

} // namespace wkern::detail
