// Split the loops of the mold into connected faces, with exact interior points.
#include "csg/csg.h"
#include <algorithm>
#include <numeric>

namespace wkern::mold {
namespace {

struct Slice {
    Surd x;
    Id loop;
    bool begin;
};
struct Strip {
    Id h, a, b;
    bool begin;
};

// Find a dyadic interior point. Only the exact comparison decides.
Surd between(const Surd& a, const Surd& b) {
    auto t = Coord((a.high+b.low)/2);
    if (detail::compare(a,t) < 0 && detail::compare(b,t) > 0) return t;
    BigInt l = -1000000001, h = 1000000001, d = 1;
    for (;;) {
        auto m = l+h;
        d = d+d;
        Surd x(m,0,0,d);
        l = l+l; h = h+h;
        if (compare(x,a) <= 0) l = m;
        else if (compare(x,b) >= 0) h = m;
        else return x;
    }
}

class Loops {
    BRep& b;
    const Face& face;
    const Surface& d;
    const std::vector<HalfEdge>& row;
    std::vector<Id>& group;
    int k, u, v;
    std::vector<Strip> flanks;
    std::vector<Id> levels;
    std::vector<Id> order;

    const Surd& p(Id i, int j) const { return b.exact[i][j]; }

    Id root(Id i) {
        while (group[i] != i) { group[i] = group[group[i]]; i = group[i]; }
        return i;
    }

    // x on the line or ellipse at v=t. The face normal has at least one zero.
    Surd position(const Strip& s, const Surd& t, int half) const {
        const auto& edge = b.edges[row[s.h].edge];
        const auto& c = edge.curve;
        const auto& n = d.normal;
        const auto& a = t.a;
        const auto& q = t.d;
        if (c.axis == 4) {
            if (!compare(p(s.a,u),p(s.b,u))) return p(s.a,u);
            const auto& neighbor = b.faces[b.loops[row[row[s.h].opposite].loop].face].surface;
            const auto& m = neighbor.normal;
            auto divisor = BigInt(n[k])*m[u]-BigInt(n[u])*m[k];
            const auto numerator = (q*neighbor.level-a*m[v])*n[k]-(q*d.level-a*n[v])*m[k];
            if (!divisor.sign()) throw std::logic_error("undetermined line intersection");
            int f = divisor.sign();
            return {f*numerator,0,0,f*divisor*q};
        }
        const int axis = half ? k : c.axis-5;
        const int j = axis == k ? u : k;
        const auto& cir = half ? d.circle : c.circle;
        const auto cv = v == (axis+1)%3 ? cir.x : cir.z;
        const auto cj = j == (axis+1)%3 ? cir.x : cir.z;
        int branch = detail::compare(p(s.a,j),cj);
        if (!branch) branch = detail::compare(p(s.b,j),cj);
        const auto z = a-cv*q, w = q*q*cir.r*cir.r-z*z;
        if (half) {
            const auto& g = c.face;
            const auto& m = g.normal;
            int f = m[k] > 0 ? 1 : -1;
            return {f*(q*g.level-q*cj*m[u]-a*m[v]),-f*branch*m[u],w,f*m[k]*q};
        }
        if (axis == k) return {q*cj,branch,w,q};
        const int f = n[u] > 0 ? 1 : -1;
        return {f*(q*d.level-q*cj*n[k]),-f*branch*n[k],w,f*n[u]*q};
    }

    void strips(int half) {
        flanks.clear();
        levels.clear();
        for (auto l : face.loops) {
            auto h = b.loops[l].begin;
            do {
                Id a = row[h].begin, e = row[row[h].opposite].begin;
                int s = compare(p(a,v),p(e,v));
                if (s && half) {
                    const auto& c = d.circle;
                    auto branch = detail::compare(p(a,u),c.x);
                    if (!branch) branch = detail::compare(p(e,u),c.x);
                    if (branch != half) s = 0;
                }
                if (s) {
                    if (s > 0) std::swap(a,e);
                    levels.insert(levels.end(),{a,e});
                    const int sense = half ? -half : ((u == (k+1)%3) == (d.normal[k]>0) ? 1 : -1);
                    flanks.push_back({h,a,e,s*sense*face.sense > 0});
                }
                h = row[h].next;
            } while (h != b.loops[l].begin);
        }
        std::stable_sort(levels.begin(),levels.end(),[&](Id a, Id e) { return compare(p(a,v),p(e,v)) < 0; });
        std::vector<Slice> row_items;
        for (std::size_t i = 1; i < levels.size(); ++i) {
            const auto& a = p(levels[i-1],v); const auto& e = p(levels[i],v);
            if (!compare(a,e)) continue;
            const auto t = between(a,e);
            row_items.clear();
            for (const auto& s : flanks)
                if (compare(p(s.a,v),t) < 0 && compare(p(s.b,v),t) > 0)
                    row_items.push_back({position(s,t,half),row[s.h].loop,s.begin});
            std::stable_sort(row_items.begin(),row_items.end(),[](const Slice& x,const Slice& y) {
                if (int w = compare(x.x,y.x)) return w < 0;
                return x.begin < y.begin;
            });
            if (row_items.size()%2) throw std::logic_error("odd number of loop intersections");
            for (std::size_t j = 0; j < row_items.size(); j += 2) {
                const auto& x = row_items[j]; const auto& y = row_items[j+1];
                if (!x.begin || y.begin) throw std::logic_error("opposite loop sense");
                if (std::find(order.begin(),order.end(),x.loop) == order.end())
                    order.push_back(x.loop);
                group[root(y.loop)] = root(x.loop);
            }
        }
    }

public:
    Loops(BRep& bound, Id i, std::vector<Id>& parts)
        : b(bound), face(b.faces[i]), d(face.surface), row(b.half_edges), group(parts) {}

    std::vector<std::vector<Id>> divide() {
        if (d.axis == 4) {
            const auto& n = d.normal;
            k = n[0] ? 0 : n[1] ? 1 : 2;
            u = (k+1)%3; v = (k+2)%3;
            if (n[v]) std::swap(u,v);
            strips(0);
        } else {
            k = d.axis-5; u = (k+1)%3; v = (k+2)%3;
            strips(1); strips(-1);
        }
        std::vector<std::vector<Id>> out;
        for (auto l : face.loops) {
            auto i = std::find_if(out.begin(),out.end(),[&](const auto& part) {
                return root(l) == root(part.front());
            });
            if (i == out.end()) out.push_back({l});
            else i->push_back(l);
        }
        for (auto& part : out) {
            for (auto l : order) if (root(l) == root(part.front())) {
                std::iter_swap(part.begin(),std::find(part.begin(),part.end(),l));
                break;
            }
        }
        return out;
    }
};
} // namespace

void split_loops(BRep& b) {
    const Id n = Id(b.faces.size());
    std::vector<Id> group(b.loops.size());
    std::iota(group.begin(),group.end(),Id{});
    for (Id i = 0; i < n; ++i) {
        if (b.faces[i].loops.size() == 1) continue;
        auto parts = Loops(b,i,group).divide();
        b.faces[i].loops = std::move(parts.front());
        for (std::size_t j = 1; j < parts.size(); ++j) {
            for (auto l : parts[j]) b.loops[l].face = Id(b.faces.size());
            b.faces.push_back({b.faces[i].surface,b.faces[i].sense,none,std::move(parts[j])});
        }
    }
}
} // namespace wkern::mold
