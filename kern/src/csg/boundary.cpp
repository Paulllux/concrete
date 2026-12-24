// Boundary of the mold: join intersection branches into a B-rep, and its check.
#include "csg/csg.h"
#include <algorithm>
#include <cstdlib>

namespace wkern::mold {
namespace {

struct Number {
    BigInt a,b;
    int sign(const BigInt& w) const {
        int s = a.sign(), t = b.sign()*w.sign();
        if (!t || t == s) return s;
        if (!s) return t;
        return s*(a*a-b*b*w).sign();
    }
    Number mul(Coord t) const { return {a*t,b*t}; }
    Number min(const Number& x) const { return {a-x.a,b-x.b}; }
    Number mul(const Number& x, const BigInt& w) const { return {a*x.a+b*x.b*w,a*x.b+b*x.a}; }
};

struct Branch {
    Id h;
    Number x,y;
    int curvature = 0;
    Coord r = 1;
    bool before(const Branch& t, const BigInt& w) const {
        auto half = [&](const Branch& a) {
            int s = a.y.sign(w);
            return s ? s < 0 : a.x.sign(w) < 0;
        };
        if (half(*this) != half(t)) return half(*this) < half(t);
        const auto det = x.mul(t.y,w).min(y.mul(t.x,w));
        if (int s = det.sign(w)) return s > 0;
        if (curvature != t.curvature) return curvature < t.curvature;
        return curvature > 0 ? r > t.r : r < t.r;
    }
};

int sign(Coord x) { return (x>0)-(x<0); }

class Connector {
    const Model& m;
    Bound& g;
    BRep b;
    std::vector<Id> face;
    std::vector<std::vector<Id>> out;

    const Surface& dr(Id h) const { return b.faces[face[h]].surface; }

    Branch branch(Id i, Id h, Id v) const {
        const auto& p = g.points[i];
        const auto& d = b.faces[v].surface;
        const auto& edge = g.flanks[h/2];
        const auto& c = edge.curve.axis >= 5 && d.axis >= 5 ?
            mold_arc(edge.curve,d) : edge.curve;
        const int s = (edge.a == i ? 1 : -1)*(c.axis == 4 ? 1 : c.sense);
        const int sense = b.faces[v].sense;
        std::array<Number,3> t{};
        if (c.axis == 4) {
            const auto& a = dr(h);
            const auto& q = dr(h^1);
            if (a.axis == 4 && q.axis == 4) {
                Point n;
                for (int k = 0; k < 3; ++k) {
                    const int u = (k+1)%3, w = (k+2)%3;
                    n[k] = a.normal[u]*q.normal[w]-a.normal[w]*q.normal[u];
                }
                const int f = s*sign(n[0] ? n[0] : n[1] ? n[1] : n[2]);
                for (int k = 0; k < 3; ++k) t[k].a = f*n[k];
            } else {
                if (d.axis != 4) return {h,{},{sense*s,0}};
                t[std::max(a.axis,q.axis)-5].a = s;
            }
        } else {
            const int k = c.axis-5, u = (k+1)%3, w = (k+2)%3;
            const auto& n = c.face.normal;
            const int j = s*sign(n[k]);
            Number x{p[u].a-c.circle.x*p[0].d,p[u].b}, y{p[w].a-c.circle.z*p[0].d,p[w].b};
            t[u] = y.mul(-j*n[k]); t[w] = x.mul(j*n[k]);
            t[k] = y.mul(j*n[u]).min(x.mul(j*n[w]));
            if (d.axis != 4) {
                const auto curved = x.mul(n[u]).min(y.mul(-n[w])).sign(p[0].c);
                return {h,{p[0].d*(j*n[k]),0},t[k].mul(sense),sense*j*curved,1};
            }
        }
        const int k = d.normal[0] ? 0 : d.normal[1] ? 1 : 2;
        const int bending = c.axis == 4 ? 0 : s*sense*sign(d.normal[c.axis-5]);
        return {h,t[(k+1)%3],t[(k+2)%3].mul(sense),bending,c.circle.r};
    }

    // From the incoming branch pick the first outgoing one clockwise.
    void couple(Id p, Id v) {
        auto& row = out[p];
        std::vector<Branch> branches;
        for (auto i : row) {
            if (face[i] == v) branches.push_back(branch(p,i,v));
            if (face[i^1] == v) branches.push_back(branch(p,i^1,v));
        }
        std::stable_sort(branches.begin(),branches.end(),[&](const Branch& a,const Branch& t) {
            const auto& w = g.points[p][0].c;
            if (a.before(t,w)) return true;
            if (t.before(a,w)) return false;
            return b.half_edges[a.h].begin != p && b.half_edges[t.h].begin == p;
        });
        Id prior = branches.back().h;
        for (auto& t : branches) {
            if (b.half_edges[t.h].begin != p) {
                if (b.half_edges[prior].begin != p) throw std::logic_error("irregular face vertex");
                b.half_edges[t.h].next = prior;
            }
            prior = t.h;
        }
    }

    void connect() {
        std::vector<Id> index(m.surfaces.size()*2,none);
        auto half = [&](Id p, Side s) {
            const Id h = Id(face.size());
            auto& v = index[s.support*2+(s.sense>0)];
            if (v == none) {
                v = Id(b.faces.size());
                b.faces.push_back({m.surfaces[s.support].d,s.sense,none,{}});
            }
            face.push_back(v);
            out[p].push_back(h);
            b.half_edges.push_back({p,none,h^1,none,h/2});
        };
        for (const auto& k : g.flanks) {
            half(k.a,k.forward);
            half(k.b,k.back);
        }
        auto& row = b.half_edges;
        for (Id h = 0; h < row.size(); ++h) {
            if (row[h].next != none) continue;
            const Id p = row[h^1].begin;
            Id to = none;
            for (auto i : out[p]) if (face[i] == face[h]) {
                if (to != none) { couple(p,face[h]); break; }
                to = i;
            }
            if (to == none) throw std::logic_error("missing half-edge on face " + std::to_string(face[h]));
            if (row[h].next == none) row[h].next = to;
        }
    }

    void fans() {
        auto& row = b.half_edges;
        std::vector<Id> created(row.size(),none);
        for (Id p = 0; p < out.size(); ++p) {
            bool seen = false;
            for (Id start : out[p]) if (created[start] == none) {
                if (seen && g.contact == none) g.contact = p;
                seen = true;
                const Id n = Id(b.exact.size());
                b.exact.push_back(g.points[p]);
                Id i = start;
                do {
                    if (row[i].begin != p || created[i] != none) throw std::logic_error("broken fan");
                    created[i] = n;
                    i = row[i^1].next;
                } while (i != start);
            }
        }
        if (g.contact != none) b.place = g.points[g.contact];
        for (Id i = 0; i < row.size(); ++i) row[i].begin = created[i];
        for (Id i = 0; i < row.size(); i += 2)
            b.edges.push_back({created[i],created[i+1],i,i+1,g.flanks[i/2].curve});
    }

    void loops() {
        auto& row = b.half_edges;
        for (Id i = 0; i < row.size(); ++i) {
            if (row[i].loop != none) continue;
            const Id l = Id(b.loops.size());
            b.loops.push_back({i,face[i]});
            b.faces[face[i]].loops.push_back(l);
            Id h = i;
            do {
                row[h].loop = l;
                h = row[h].next;
            } while (h != i);
        }
    }

    void shells() {
        split_loops(b);
        for (Id i = 0; i < b.faces.size(); ++i) {
            if (b.faces[i].shell != none) continue;
            const Id s = Id(b.shells.size());
            b.shells.push_back({{i}});
            auto& shell = b.shells.back();
            b.faces[i].shell = s;
            for (std::size_t j = 0; j < shell.faces.size(); ++j) {
                for (Id l : b.faces[shell.faces[j]].loops) {
                    const Id h = b.loops[l].begin;
                    Id k = h;
                    do {
                        const Id v = b.loops[b.half_edges[k^1].loop].face;
                        if (b.faces[v].shell == none) {
                            b.faces[v].shell = s;
                            shell.faces.push_back(v);
                        }
                        k = b.half_edges[k].next;
                    } while (k != h);
                }
            }
        }
    }

public:
    Connector(const Model& model, Bound& bound) : m(model), g(bound), out(bound.points.size()) {}
    BRep make() {
        const auto n = g.flanks.size();
        face.reserve(2*n);
        b.half_edges.reserve(2*n);
        b.edges.reserve(n);
        b.exact.reserve(g.points.size());
        b.faces.reserve(m.surfaces.size());
        connect();
        fans();
        loops();
        shells();
        if (b.shells.size() > 1)
            for (Id i = 0; i < b.shells.size(); ++i)
                b.shells[i].cavity = detail::mold_cavity(b,i);
        return std::move(b);
    }
};
} // namespace

BRep connect(const Model& m, Bound g) { return Connector(m,g).make(); }
} // namespace wkern::mold

namespace wkern {
std::string mold_check(const BRep& b) {
    if (b.place) return "non-manifold";
    if (b.shells.empty()) return "no boundary";
    const auto& row = b.half_edges;
    if (row.size() != 2*b.edges.size()) return "number of half-edges";
    std::vector<Id> count(b.exact.size());
    for (Id i = 0; i < row.size(); ++i) {
        const auto& h = row[i];
        if (h.begin >= count.size() || h.opposite >= row.size() || h.next >= row.size() ||
            h.loop >= b.loops.size() || h.edge >= b.edges.size()) return "reference out of range";
        if (row[h.opposite].opposite != i || row[h.opposite].edge != h.edge ||
            row[h.opposite].begin != row[h.next].begin || row[h.next].loop != h.loop ||
            h.begin == row[h.opposite].begin) return "invalid half-edge";
        ++count[h.begin];
    }
    for (Id i = 0; i < b.edges.size(); ++i) {
        const auto& r = b.edges[i];
        if (r.forward >= row.size() || r.back >= row.size() || row[r.forward].opposite != r.back ||
            row[r.forward].edge != i || row[r.forward].begin != r.a || row[r.back].begin != r.b)
            return "wrong edge reference";
        const auto& c = r.curve;
        if (c.axis == 4) continue;
        if (c.axis < 5 || c.axis > 7 || !c.face.normal[c.axis-5] || std::abs(c.sense) != 1)
            return "invalid intersection arc";
        for (auto p : {r.a,r.b})
            if (!mold::lies_on(b.exact[p],c.face) ||
                !mold::lies_on(b.exact[p],{c.axis,0,c.circle})) return "point off intersection arc";
    }
    std::vector<Id> shell(b.exact.size(),none);
    std::vector<bool> visited(row.size());
    std::size_t nv = 0, nl = 0, nh = 0;
    for (Id i = 0; i < b.shells.size(); ++i) {
        Coord euler = 0;
        for (auto f : b.shells[i].faces) {
            if (f >= b.faces.size() || b.faces[f].shell != i) return "wrong shell reference";
            ++nv;
            const auto& v = b.faces[f];
            if (v.loops.empty() || (v.sense != -1 && v.sense != 1)) return "invalid face";
            euler += 2-Coord(v.loops.size());
            for (auto l : v.loops) {
                if (l >= b.loops.size() || b.loops[l].face != f) return "wrong loop reference";
                ++nl;
                Id h = b.loops[l].begin;
                do {
                    if (h >= row.size() || row[h].loop != l || visited[h]) return "broken loop";
                    visited[h] = true;
                    ++nh;
                    const Id a = row[h].begin, t = row[row[h].opposite].begin;
                    if (!mold::lies_on(b.exact[a],v.surface)) return "point off surface";
                    if (shell[a] == none) { shell[a] = i; ++euler; }
                    if (shell[a] != i) return "shell vertex shared";
                    if (a < t) --euler;
                    if (v.surface.axis > 4 && b.edges[row[h].edge].curve.axis == 4) {
                        for (int k = 0; k < 3; ++k)
                            if (k != v.surface.axis-5 && compare(b.exact[a][k],b.exact[t][k]))
                                return "skew generator";
                    }
                    h = row[h].next;
                } while (h != b.loops[l].begin);
            }
        }
        if (euler > 2 || euler%2) return "Euler characteristic of shell";
    }
    if (nv != b.faces.size() || nl != b.loops.size() || nh != row.size() ||
        std::find(shell.begin(),shell.end(),none) != shell.end()) return "loose boundary piece";
    for (Id i = 0; i < row.size(); ++i) {
        auto& n = count[row[i].begin];
        if (!n) continue;
        Id h = i;
        do {
            if (!n) return "open fan";
            --n;
            h = row[row[h].opposite].next;
        } while (h != i);
        if (n) return "double fan";
    }
    return {};
}
} // namespace wkern
