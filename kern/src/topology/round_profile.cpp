// Builds round profiles (lines and circular arcs) into a B-rep with circular edges.
#include "topology/round.h"
#include "topology/depths.h"
#include <algorithm>
#include <limits>
#include <set>
#include <stdexcept>

namespace wkern {
namespace {

using detail::compare;
using detail::RoundedSkin;

struct Shape {
    Point low, high;
    bool fills;
    Id circle;
};

struct Line {
    Surface surface;
    std::vector<Id> points;
};

struct LocalEdge {
    Id a, b;
    Surface surface;
    int sense; // Normal to the right of the forward direction.
};

struct Half {
    Id next = none, grid_cell = none, rank = none;
};

struct GridCell {
    Id begin;
    std::vector<unsigned char> inner;
    std::vector<Coord> swaps;
};

struct Node {
    SurdPoint p;
    std::vector<Id> out;
    std::vector<Coord> slices;
    Id first = 0;

    Id op(Coord y) const {
        return first + Id(std::lower_bound(slices.begin(), slices.end(), y) - slices.begin());
    }
};

template<class T>
void distinct(std::vector<T>& row) {
    std::stable_sort(row.begin(), row.end());
    row.erase(std::unique(row.begin(), row.end()), row.end());
}

Coord ending(Coord p, Coord d) {
    if (d <= 0) throw std::invalid_argument("non-positive size");
    if (p > (std::numeric_limits<Coord>::max)()-d)
        throw std::overflow_error("shape bound outside int64");
    return p + d;
}

class View {
    std::vector<Shape> shapes;
    std::vector<Line> lines, circles;
    std::vector<Node> knots;
    std::vector<LocalEdge> edges;
    std::vector<Half> halves;
    std::vector<GridCell> cells;
    Id outer = none;

    struct Order {
        const std::vector<Node>& row;
        bool operator()(Id i, Id j) const { return row[i].p < row[j].p; }
    };
    std::set<Id,Order> known{Order{knots}};

    void point(Line& line, Surd x, Surd z, Line* second = nullptr) {
        const Id i = Id(knots.size());
        knots.push_back({{std::move(x),0,std::move(z)},{},{}});
        const auto [it, created] = known.insert(i);
        if (!created) knots.pop_back();
        line.points.push_back(*it);
        if (second) second->points.push_back(*it);
    }

    void frame(const std::vector<Operation>& ops) {
        if (ops.empty() || ops[0].kind != OpKind::base)
            throw std::invalid_argument("recipe without basis");
        std::vector<Coord> xs,zs;
        Coord xmin = (std::numeric_limits<Coord>::max)(), zmin = xmin;
        Coord xmax = (std::numeric_limits<Coord>::min)(), zmax = xmax;
        for (const auto& op : ops) {
            if (op.kind == OpKind::base) shapes.clear();
            const auto& p = op.corner;
            Shape v{p,p,op.kind != OpKind::min,none};
            v.high[1] = ending(p[1],op.sizes[1]);
            if (op.radius) {
                const Circle c{p[0],p[2],op.radius};
                for (int k : {0,2}) {
                    v.high[k] = ending(p[k],c.r);
                    if (p[k] < (std::numeric_limits<Coord>::min)()+c.r)
                        throw std::overflow_error("circle bound outside int64");
                    v.low[k] -= c.r;
                }
                Id i = 0;
                while (i < circles.size() && !(circles[i].surface.circle == c)) ++i;
                if (i == circles.size()) circles.push_back({{3,0,c},{}});
                v.circle = i;
                xs.push_back(c.x); // Connect a detached circle to the frame as well.
            } else {
                v.high[0] = ending(p[0], op.sizes[0]);
                v.high[2] = ending(p[2], op.sizes[2]);
                xs.insert(xs.end(), {p[0],v.high[0]});
                zs.insert(zs.end(), {p[2],v.high[2]});
            }
            xmin = std::min(xmin,v.low[0]); xmax = std::max(xmax,v.high[0]);
            zmin = std::min(zmin,v.low[2]); zmax = std::max(zmax,v.high[2]);
            shapes.push_back(v);
        }
        xs.insert(xs.end(), {xmin,xmax});
        zs.insert(zs.end(), {zmin,zmax});
        distinct(xs);
        distinct(zs);
        for (Coord z : zs) lines.push_back({{2,z},{}});
        for (Coord x : xs) lines.push_back({{0,x},{}});
        knots.reserve(xs.size()*zs.size() + 8*circles.size());
        for (Id i = 0; i < zs.size(); ++i)
            for (Id j = 0; j < xs.size(); ++j)
                point(lines[i],xs[j],zs[i],&lines[zs.size()+j]);
    }

    void cut(Line& line, Line& arc) {
        const auto& c = arc.surface.circle;
        const bool fixed = line.surface.axis == 0;
        const Coord a = fixed ? c.x : c.z, b = fixed ? c.z : c.x;
        const Coord t = line.surface.level;
        // Sign of r² - (t-a)², also at double roots.
        if (t < a-c.r || t > a+c.r) return;
        const auto k = t-a;
        const auto d = BigInt(c.r)*c.r - BigInt(k)*k;
        for (int s : {-1,1}) {
            Surd u(b,s,d,1);
            if (fixed) point(line,t,u,&arc);
            else point(line,u,t,&arc);
            if (!d.sign()) break;
        }
    }

    void cross(Line& first, Line& second) {
        const auto& a = first.surface.circle;
        const auto& b = second.surface.circle;
        if (a.x == b.x && a.z == b.z) return;
        if (detail::distance(a,b,1) > 0 || detail::distance(a,b,-1) < 0) return;
        const auto dx = BigInt(b.x)-a.x, dz = BigInt(b.z)-a.z;
        const auto rr = BigInt(a.r)*a.r, l = dx*dx + dz*dz;
        const auto d = 2*l, t = l + rr - BigInt(b.r)*b.r, w = 4*l*rr - t*t;
        for (int s : {-1,1}) {
            point(first, {a.x*d + t*dx,-s*dz,w,d}, {a.z*d + t*dz,s*dx,w,d}, &second);
            if (!w.sign()) break;
        }
    }

    static int quadrant(const SurdPoint& p, Circle c) {
        int x = compare(p.x,c.x), z = compare(p.z,c.z);
        if (!z) return x > 0 ? 0 : 2;
        return z > 0 ? int(x <= 0) : 2 + int(x >= 0);
    }

    void split(Line& line) {
        const auto& d = line.surface;
        auto& row = line.points;
        std::stable_sort(row.begin(), row.end(), [&](Id i, Id j) {
            const auto& p = knots[i].p;
            const auto& q = knots[j].p;
            if (d.axis == 0) return compare(p.z,q.z) < 0;
            if (d.axis == 2) return compare(p.x,q.x) < 0;
            int k = quadrant(p,d.circle), m = quadrant(q,d.circle);
            if (k != m) return k < m;
            return k < 2 ? compare(p.x,q.x) > 0 : compare(p.x,q.x) < 0;
        });
        row.erase(std::unique(row.begin(),row.end()), row.end());
        if (d.axis == 3) row.push_back(row.front());
        for (Id i = 1; i < row.size(); ++i) {
            const Id a = row[i-1], b = row[i], h = 2*Id(edges.size());
            edges.push_back({a,b,d,d.axis == 2 ? -1 : 1});
            knots[a].out.push_back(h);
            knots[b].out.push_back(h+1);
        }
    }

    Id begin(Id h) const { const auto& r = edges[h/2]; return h%2 ? r.b : r.a; }

    detail::Direction direction(Id h) const {
        const auto& d = edges[h/2].surface;
        return {d.axis == 3 ? 3 : 2-d.axis, h%2 ? -1 : 1, d.circle};
    }

    template<class F>
    void along(const GridCell& grid_cell, F f) const {
        Id h = grid_cell.begin;
        do {
            f(h);
            h = halves[h].next;
        } while (h != grid_cell.begin);
    }

    void divide() {
        for (Id i = 0; i < circles.size(); ++i) {
            auto& arc = circles[i];
            const auto& c = arc.surface.circle;
            point(arc,c.x-c.r,c.z);
            point(arc,c.x+c.r,c.z);
            point(arc,c.x,c.z-c.r);
            point(arc,c.x,c.z+c.r);
            for (auto& line : lines) cut(line,arc);
            for (Id j = 0; j < i; ++j) cross(arc,circles[j]);
        }
        for (auto& line : lines) split(line);
        for (auto& arc : circles) split(arc);
        halves.resize(2*edges.size());
        for (auto& k : knots) {
            auto& row = k.out;
            std::stable_sort(row.begin(), row.end(), [&](Id a, Id b) {
                return detail::earlier(k.p,direction(a),direction(b));
            });
            Id prior = row.back(), rank = 0;
            for (Id h : row) {
                halves[h].rank = rank++;
                halves[h^1].next = prior;
                prior = h;
            }
        }
        for (Id h = 0; h < halves.size(); ++h) {
            if (halves[h].grid_cell != none) continue;
            const Id grid_cell = Id(cells.size());
            cells.push_back({h,{},{}});
            along(cells.back(), [&](Id i) { halves[i].grid_cell = grid_cell; });
        }
        outer = halves[1].grid_cell; // Below the first horizontal segment.
    }

    bool switches(const Shape& v, const LocalEdge& r) const {
        const auto& d = r.surface;
        if (v.circle != none)
            return d.axis == 3 && circles[v.circle].surface.circle == d.circle;
        if (d.axis == 3 || (v.low[d.axis] != d.level && v.high[d.axis] != d.level)) return false;
        const auto& a = knots[r.a].p;
        const auto& b = knots[r.b].p;
        return d.axis == 0 ? compare(a.z,v.low[2]) >= 0 && compare(b.z,v.high[2]) <= 0
                         : compare(a.x,v.low[0]) >= 0 && compare(b.x,v.high[0]) <= 0;
    }

    void fill() {
        detail::Depths<Coord> depths(shapes.size());
        cells[outer].inner.resize(shapes.size());
        std::vector<Id> row{outer};
        for (Id i = 0; i < row.size(); ++i) {
            auto& c = cells[row[i]];
            for (Id j = 0; j < shapes.size(); ++j) {
                const auto& v = shapes[j];
                if (c.inner[j]) depths.add(j,v.low[1],v.high[1],v.fills);
            }
            c.swaps = depths.swaps();
            along(c, [&](Id h) {
                auto& slices = knots[begin(h)].slices;
                slices.insert(slices.end(), c.swaps.begin(),c.swaps.end());
                const Id neighbor = halves[h^1].grid_cell;
                auto& inner = cells[neighbor].inner;
                if (!inner.empty()) return;
                inner = c.inner;
                for (Id j = 0; j < shapes.size(); ++j)
                    if (switches(shapes[j], edges[h/2])) inner[j] ^= 1;
                row.push_back(neighbor);
            });
        }
        if (row.size() != cells.size()) throw std::logic_error("isolated profile cell");
    }

    void step(RoundedSkin& skin, Id p, Id h, bool along_y = false) const {
        skin.steps.push_back({p, Id(skin.steps.size())+1, Id(skin.pieces.size())});
        if (along_y) skin.traces.push_back({none,halves[h].rank,{1}});
        else {
            const auto t = direction(h);
            skin.traces.push_back({h/2,none,{t.axis,t.circle,t.axis == 3 ? t.sense : 0}});
        }
    }

    void caps(RoundedSkin& skin) const {
        std::vector<Id> row;
        for (const auto& grid_cell : cells) {
            if (grid_cell.swaps.empty()) continue;
            row.clear();
            along(grid_cell, [&](Id h) { row.push_back(h); });
            int sense = -1;
            for (Coord y : grid_cell.swaps) {
                const Id start = Id(skin.steps.size());
                for (Id i = 0; i < row.size(); ++i) {
                    const Id h = sense < 0 ? row[i] : row[row.size()-1-i]^1;
                    step(skin,knots[begin(h)].op(y),h);
                }
                skin.steps.back().next = start;
                skin.pieces.push_back({{1,y},sense});
                sense = -sense;
            }
        }
    }

    void lateral(RoundedSkin& skin, Id h) const {
        const auto& r = edges[h/2];
        const auto& left = cells[halves[h].grid_cell].swaps;
        const auto& right = cells[halves[h^1].grid_cell].swaps;
        Id i = 0, j = 0;
        Coord lower = 0;
        while (i < left.size() || j < right.size()) {
            const Coord y = j == right.size() || (i < left.size() && left[i] < right[j])
                         ? left[i] : right[j];
            if ((i^j)&1) {
                const Id forward = i%2 ? h : h^1;
                const auto& a = knots[begin(forward)];
                const auto& b = knots[begin(forward^1)];
                const Id start = Id(skin.steps.size()), until = a.op(y), low = b.op(lower);
                for (Id n = a.op(lower); n < until; ++n) step(skin,n,forward,true);
                step(skin,until,forward);
                for (Id n = b.op(y); n > low; --n) step(skin,n,forward^1,true);
                step(skin,low,forward^1);
                skin.steps.back().next = start;
                skin.pieces.push_back({r.surface,i%2 ? r.sense : -r.sense});
            }
            if (i < left.size() && left[i] == y) ++i;
            if (j < right.size() && right[j] == y) ++j;
            lower = y;
        }
    }

public:
    BRep make(const std::vector<Operation>& ops) {
        frame(ops);
        divide();
        fill();
        RoundedSkin skin;
        skin.points.reserve(2*knots.size());
        for (auto& k : knots) {
            distinct(k.slices);
            k.first = Id(skin.points.size());
            for (Coord y : k.slices) skin.points.push_back({k.p.x,y,k.p.z});
        }
        caps(skin);
        for (Id i = 0; i < halves.size(); i += 2) lateral(skin,i);
        return detail::connect(skin);
    }
};

} // namespace

BRep build_round(const std::vector<Operation>& ops) {
    return View().make(ops);
}

} // namespace wkern
