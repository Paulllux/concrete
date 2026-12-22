// Topology check of a B-rep: half-edges, loops and one fan per node.
#include "topology/round.h"

#include <algorithm>

namespace wkern {

std::string check(const BRep& b) {
    if (b.freeform) return freeform::check(b);
    if (!b.exact.empty()) return mold_check(b);
    if (b.contact || b.round_contact) return "non-manifold";
    const bool round = !b.round.empty();
    const auto& p = b.points;
    const auto count = round ? b.round.size() : p.size();
    const auto& h = b.half_edges;
    const auto& v = b.faces;
    if (b.shells.empty()) return "boundary without shells";
    if (std::max({count, b.edges.size(), h.size(), b.loops.size(), v.size(),
                  b.shells.size()}) > none) return "too many elements";

    // Every edge refers to two unique, opposite half-edges.
    if (h.size() != 2 * b.edges.size()) return "number of half-edges";
    for (Id i = 0; i < b.edges.size(); ++i) {
        const auto& e = b.edges[i];
        if (e.a >= count || e.b >= count || e.forward >= h.size() || e.back >= h.size())
            return "invalid edge reference";
        const auto& a = h[e.forward];
        const auto& d = h[e.back];
        if (a.edge != i || d.edge != i || a.opposite != e.back || d.opposite != e.forward ||
            a.begin != e.a || d.begin != e.b) return "wrong half-edges";
        if (round) {
            if (!detail::correct_edge(b,e)) return "invalid line or arc";
            continue;
        }
        if (e.curve.axis < 0 || e.curve.axis > 2) return "invalid edge axis";
        for (int k = 0; k < 3; ++k)
            if ((p[e.a][k] != p[e.b][k]) != (e.curve.axis == k)) return "invalid line edge";
    }

    std::vector<Id> first(count, none);
    std::vector<bool> visited(h.size());
    std::size_t nv = 0, nl = 0, nh = 0;
    for (Id s = 0; s < b.shells.size(); ++s) {
        const auto& shell = b.shells[s];
        std::int64_t euler = 0;
        Id right = none;
        for (Id f : shell.faces) {
            if (f >= v.size() || v[f].shell != s) return "wrong shell reference";
            ++nv;
            const auto& face = v[f];
            const int axis = face.surface.axis;
            if (axis < 0 || axis > (round ? 3 : 2) || (face.sense != 1 && face.sense != -1)) return "invalid surface";
            if (face.loops.empty()) return "face without outer loop";
            if (axis == (round ? 1 : 0) && (right == none || face.surface.level > v[right].surface.level))
                right = f;
            int u = (axis + 1) % 3, w = (axis + 2) % 3;
            euler += 2 - std::int64_t(face.loops.size());
            BigInt surface_area;
            for (Id l : face.loops) {
                if (l >= b.loops.size() || b.loops[l].face != f) return "wrong loop reference";
                ++nl;
                Id start = b.loops[l].begin, i = start;
                BigInt part;
                do {
                    if (i >= h.size() || visited[i] || h[i].loop != l) return "broken loop";
                    visited[i] = true;
                    ++nh;
                    Id a = h[i].begin, d = h[h[i].opposite].begin, j = h[i].next;
                    if (j >= h.size() || h[j].begin != d) return "open loop";
                    if (round ? !detail::correct_surface(b,face,i) : p[a][axis] != face.surface.level)
                        return "point off the surface";
                    if (first[a] == none) {
                        first[a] = i;
                        ++euler;
                    }
                    if (a < d) --euler;
                    if (!round && p[a][w] != p[d][w]) part += BigInt(p[a][u]) * (BigInt(p[d][w]) - p[a][w]);
                    i = j;
                } while (i != start);
                if (axis == 3) continue;
                if ((round ? detail::loop_sense(b,l) : part.sign()) != (l == face.loops.front() ? face.sense : -face.sense))
                    return "wrong loop orientation";
                surface_area += part;
            }
            if (!round && surface_area.sign() != face.sense) return "invalid face area";
        }
        if (right == none || v[right].sense != (shell.cavity ? -1 : 1)) return "wrong shell orientation";
        if (euler > 2 || euler % 2) return "Euler number of shell";
    }
    if (nv != v.size() || nl != b.loops.size() || nh != h.size()) return "isolated boundary piece";

    // Opposite and next are now permutations. One cycle per point.
    for (Id start : first) {
        if (start == none) return "isolated point";
        Id i = start;
        do {
            --nh;
            i = h[h[i].opposite].next;
        } while (i != start);
    }
    if (nh) return "several fans at a point";
    auto is_double = [](auto distinct) {
        std::stable_sort(distinct.begin(), distinct.end());
        return std::adjacent_find(distinct.begin(), distinct.end()) != distinct.end();
    };
    if (round ? is_double(b.round) : is_double(p)) return "duplicate point";

    std::vector<bool> reached(v.size());
    std::vector<Id> stack;
    for (const auto& shell : b.shells) {
        stack.push_back(shell.faces.front());
        reached[stack.back()] = true;
        std::size_t visited_in_shell = 0;
        while (!stack.empty()) {
            Id f = stack.back();
            stack.pop_back();
            ++visited_in_shell;
            Id lower = none, upper = none;
            auto level = [&](Id i) { return b.round[h[i].begin].y; };
            for (Id l : v[f].loops) {
                Id i = b.loops[l].begin;
                do {
                    Id neighbor = b.loops[h[h[i].opposite].loop].face;
                    if (v[neighbor].shell != v[f].shell) return "edge between shells";
                    const auto& d = v[f].surface;
                    if (v[neighbor].surface.axis == d.axis && (d.axis != 3 || d.circle == v[neighbor].surface.circle))
                        return "internal seam";
                    if (d.axis == 3) {
                        const auto& r = b.edges[h[i].edge];
                        if (r.curve.axis == 3) {
                            if (v[neighbor].surface.axis != 1) return "arc without cap";
                            if (lower == none || level(i) < level(lower)) lower = i;
                            if (upper == none || level(i) > level(upper)) upper = i;
                        }
                    }
                    if (!reached[neighbor]) {
                        reached[neighbor] = true;
                        stack.push_back(neighbor);
                    }
                    i = h[i].next;
                } while (i != b.loops[l].begin);
            }
            if (v[f].surface.axis == 3) {
                auto sense = [&](Id i) {
                    const auto& r = b.edges[h[i].edge];
                    return (r.forward == i ? 1 : -1)*r.curve.sense;
                };
                if (lower == none || sense(lower) != -v[f].sense || sense(upper) != v[f].sense)
                    return "wrong lateral orientation";
            }
        }
        if (visited_in_shell != shell.faces.size()) return "disconnected shell";
    }
    return {};
}

}
