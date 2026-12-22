// Builds the block profile: boxes and cylinders as an exact profile in xz, into a B-rep.
#include "topology/depths.h"
#include "csg/csg.h"
#include "topology/round.h"
#include "solids/ring_edge.h"
#include "solids/cut_edges.h"
#include "solids/rotated_blocks.h"
#include <algorithm>
#include <limits>
#include <stdexcept>

namespace wkern {
namespace {

struct Tray { Point low, high; bool fills; };
struct Node {
    Coord x, z;
    std::vector<Coord> slices;
    Id first = 0;

    Id op(Coord y) const {
        return first + Id(std::lower_bound(slices.begin(), slices.end(), y) - slices.begin());
    }
};

struct GridCell {
    std::vector<Id> perimeter; // Counterclockwise, seen in xz.
    std::vector<Coord> swaps; // Alternating start and end of material.
};
struct LocalEdge {
    Id a, b, left, right;
    detail::Piece wall; // Normal to the right.
};

struct Profile {
    std::vector<Node> knots;
    std::vector<GridCell> cells;
    std::vector<LocalEdge> edges;
};

void orders(std::vector<Coord>& row) {
    std::stable_sort(row.begin(), row.end());
    row.erase(std::unique(row.begin(), row.end()), row.end());
}

std::vector<Tray> trays(const std::vector<Operation>& ops) {
    if (ops.empty() || ops.front().kind != OpKind::base)
        throw std::invalid_argument("recipe without basis");
    std::vector<Tray> list;
    for (const auto& op : ops) {
        if (op.kind == OpKind::base) list.clear();
        Point high;
        for (int a = 0; a != 3; ++a) {
            if (op.sizes[a] <= 0) throw std::invalid_argument("non-positive stock box size");
            if (op.corner[a] > (std::numeric_limits<Coord>::max)() - op.sizes[a])
                throw std::overflow_error("stock box bound outside int64");
            high[a] = op.corner[a] + op.sizes[a];
        }
        list.push_back({op.corner, high, op.kind != OpKind::min});
    }
    return list;
}

Profile divide(const std::vector<Tray>& list) {
    std::vector<Coord> xs, zs;
    for (const auto& b : list) {
        xs.insert(xs.end(), {b.low[0], b.high[0]});
        zs.insert(zs.end(), {b.low[2], b.high[2]});
    }
    orders(xs);
    orders(zs);
    if (xs.size() > none / zs.size()) throw std::length_error("too many profile points");
    const Id nx = Id(xs.size()), nz = Id(zs.size());
    Profile p;
    p.knots.reserve(nx * nz);
    p.cells.reserve((nx - 1) * (nz - 1));
    detail::Depths<Coord> depths(list.size());
    for (Id j = 0; j < nz; ++j) {
        for (Id i = 0; i < nx; ++i) {
            const Id a = j * nx + i, c = j * (nx - 1) + i;
            p.knots.push_back({xs[i], zs[j], {}});
            if (i + 1 < nx && j + 1 < nz) {
                for (Id n = 0; n < list.size(); ++n) {
                    const auto& b = list[n];
                    if (xs[i] >= b.low[0] && xs[i] < b.high[0] &&
                        zs[j] >= b.low[2] && zs[j] < b.high[2])
                        depths.add(n, b.low[1], b.high[1], b.fills);
                }
                p.cells.push_back({{a, a + 1, a + nx + 1, a + nx}, depths.swaps()});
            }
            if (i + 1 < nx)
                p.edges.push_back({a, a + 1, j + 1 < nz ? c : none,
                                    j ? c - (nx - 1) : none, {{2, zs[j]}, -1}});
            if (j + 1 < nz)
                p.edges.push_back({a, a + nx, i ? c - 1 : none,
                                    i + 1 < nx ? c : none, {{0, xs[i]}, 1}});
        }
    }
    return p;
}

void nodes(Profile& p, detail::Skin& skin) {
    for (const auto& grid_cell : p.cells) {
        for (Id n : grid_cell.perimeter) {
            auto& row = p.knots[n].slices;
            row.insert(row.end(), grid_cell.swaps.begin(), grid_cell.swaps.end());
        }
    }
    for (auto& k : p.knots) {
        orders(k.slices);
        k.first = Id(skin.points.size());
        for (Coord y : k.slices) skin.points.push_back({k.x, y, k.z});
    }
}

// Symmetric difference along one profile edge.
void sides(const Profile& p, const LocalEdge& edge, detail::Skin& skin, std::vector<Id>& loop) {
    const auto& a = p.knots[edge.a];
    const auto& b = p.knots[edge.b];
    const std::vector<Coord> air;
    const auto& left = edge.left == none ? air : p.cells[edge.left].swaps;
    const auto& right = edge.right == none ? air : p.cells[edge.right].swaps;
    auto l = left.begin(), r = right.begin();
    bool full_l = false, full_r = false;
    Coord begin = 0;
    while (l != left.end() || r != right.end()) {
        const Coord y = r == right.end() || (l != left.end() && *l < *r) ? *l : *r;
        if (full_l != full_r) {
            loop.clear();
            const auto& from = full_l ? a : b;
            const auto& until = full_l ? b : a;
            const Id high = from.op(y), low = until.op(begin);
            for (Id i = from.op(begin); i <= high; ++i) loop.push_back(i);
            for (Id i = until.op(y); i > low; --i) loop.push_back(i);
            loop.push_back(low);
            skin.add(edge.wall.surface, full_l ? edge.wall.sense : -edge.wall.sense, loop);
        }
        if (l != left.end() && *l == y) { full_l = !full_l; ++l; }
        if (r != right.end() && *r == y) { full_r = !full_r; ++r; }
        begin = y;
    }
}

detail::Skin limit(Profile& p) {
    detail::Skin skin;
    nodes(p, skin);
    std::vector<Id> loop;
    for (const auto& grid_cell : p.cells) {
        int sense = -1;
        for (Coord y : grid_cell.swaps) {
            loop.clear();
            for (Id k : grid_cell.perimeter) loop.push_back(p.knots[k].op(y));
            if (sense > 0) std::reverse(loop.begin(), loop.end());
            skin.add({1, y}, sense, loop);
            sense = -sense;
        }
    }
    for (const auto& edge : p.edges) sides(p, edge, skin, loop);
    return skin;
}

} // namespace

BRep build(const std::vector<Operation>& ops, Names* names) {
    if (!ops.empty() && ops.back().kind==OpKind::fillet && ops.back().choice==Choice::edges)
        if (auto b=freeform::ring_edge(ops,names)) return std::move(*b);
    if (!ops.empty() && ops.front().general) {
        auto b=freeform::build(ops);
        if (names && b.freeform->cut_bound) freeform::edge_names(b,*names);
        if (names && b.freeform->polytope) freeform::polytope_names(b,*names);
        return b;
    }
    if (phase4(ops)) {
        try { return build_mold(ops,names); }
        catch (const mold::CrossingLaterals&) {
            // The mold has already decided exactly that the laterals meet outside the case with two planar
            // dividing lines. For a bored block the local and the free input describe the same cylinders if
            // axis and length agree.
            const auto& block=ops.front();
            if (block.shape!=Shape::box || block.radius || !block.profile.empty()) throw;
            for (auto i=ops.begin()+1;i!=ops.end();++i) {
                if (i->kind!=OpKind::min || i->shape!=Shape::cyl || i->axis<0 || i->axis>2 ||
                    i->unit!=block.unit || i->sizes[i->axis]!=i->length) throw;
                Point axis{};
                axis[i->axis]=1;
                if (i->direction!=axis) throw;
            }
            auto b=freeform::cut_edge(ops,true);
            if (!b) throw;
            if (names) freeform::edge_names(*b,*names);
            return std::move(*b);
        }
    }
    if (names) {
        auto b = build(ops);
        label(ops,b,*names);

    }
    for (const auto& op : ops) if (op.radius) return build_round(ops);
    auto p = divide(trays(ops));
    return detail::connect(limit(p));
}

} // namespace wkern
