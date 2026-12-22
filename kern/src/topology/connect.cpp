// Connects skin pieces (straight and round) into a B-rep with shared edges.
#include "topology/round.h"
#include <algorithm>
#include <numeric>
#include <stdexcept>
#include <utility>
#include <type_traits>

namespace wkern::detail {
namespace {

class Groups {
    std::vector<Id> parent;
public:
    explicit Groups(std::size_t n) : parent(n) {
        std::iota(parent.begin(), parent.end(), Id(0));
    }
    Id group(Id a) {
        while (a != parent[a]) {
            parent[a] = parent[parent[a]];
            a = parent[a];
        }
        return a;
    }
    void merge(Id a, Id b) { parent[group(a)] = group(b); }
};

struct Segment { std::uint64_t key; Id step; };

template<class H> class Connector {
    static constexpr bool round = std::is_same_v<H, RoundedSkin>;
    const H& skin;
    const std::vector<Step>& step;
    BRep b;
    Groups parts;
    std::vector<Id> opposite, face, half;

    const Piece& piece(Id h) const { return skin.pieces[step[h].piece]; }
    Id end(Id h) const { return step[step[h].next].begin; }
    Id face_of(Id h) const { return face[step[h].piece]; }
    bool seam(Id h) const { return face_of(h) == face_of(opposite[h]); }

    auto& contact() {
        if constexpr (round) return b.round_contact;
        else return b.contact;
    }
    auto& points() {
        if constexpr (round) return b.round;
        else return b.points;
    }
    Id trace(Id h) const {
        if constexpr (round) return skin.traces[h].edge;
        else return 0;
    }

    void connect_edges() {
        std::vector<Segment> list;
        list.reserve(step.size());
        for (Id h = 0; h < step.size(); ++h) {
            auto [a, d] = std::minmax({step[h].begin, end(h)});
            list.push_back({(std::uint64_t(a) << 32) | d, h});
        }
        std::stable_sort(list.begin(), list.end(), [&](const Segment& a, const Segment& d) {
            if constexpr (round) {
                if (a.key == d.key) {
                    if (trace(a.step) != trace(d.step)) return trace(a.step) < trace(d.step);
                    return skin.traces[a.step].rank < skin.traces[d.step].rank;
                }
            }
            return a.key < d.key;
        });
        for (std::size_t i = 0, j; i < list.size(); i = j) {
            j = i + 1;
            while (j < list.size() && list[j].key == list[i].key
                   && trace(list[j].step) == trace(list[i].step)) ++j;
            const bool touch = j - i > 2 && !((j - i) % 2);
            if (touch) {
                const Id h = list[i].step;
                const auto& p = std::min(skin.points[step[h].begin], skin.points[end(h)]);
                if (!contact() || p < *contact()) contact() = p;
            } else if (j - i != 2) throw std::logic_error("incomplete profile edge");

            for (auto k = i; k < j; ++k) {
                const Id h = list[k].step;
                if (opposite[h] != none) continue;
                for (auto m = k + 1; m < j; ++m) {
                    const Id t = list[m].step;
                    if (opposite[t] != none || step[t].begin != end(h)) continue;
                    if (touch) {
                        if constexpr (round) {
                            if (trace(h) == none) {
                                // Around the y axis the full sector follows on the rising side.
                                bool rises = skin.points[end(h)].y > skin.points[step[h].begin].y;
                                if (rises ? m != k+1 : k != i || m != j-1) continue;
                            } else if (!skin.same_sector(h,t)) continue;
                        } else if (!skin.same_sector(h,t)) continue;
                    }
                    opposite[h] = t;
                    opposite[t] = h;
                    if (piece(h).attach(piece(t)))
                        parts.merge(step[h].piece, step[t].piece);
                    break;
                }
                if (opposite[h] == none) throw std::logic_error("unpaired profile edge");
            }
        }
        for (Id i = 0; i < skin.pieces.size(); ++i) {
            const Id root = parts.group(i);
            if (face[root] == none) {
                const auto& part = skin.pieces[root];
                face[root] = Id(b.faces.size());
                b.faces.push_back({part.surface, part.sense, none, {}});
            }
            face[i] = face[root];
        }
    }

    void fans() {
        std::vector<unsigned char> visited(step.size()), known(skin.points.size());
        std::vector<Id> total;
        if constexpr (round) {
            total.resize(skin.points.size());
            for (const auto& s : step) ++total[s.begin];
        }
        for (Id start = 0; start < step.size(); ++start) {
            if (visited[start]) continue;
            const Id point = step[start].begin;
            if (known[point] && !contact()) contact() = skin.points[point];
            known[point] = 1;
            Id h = start;
            int degree = 0;
            Id count = 0;
            bool kept = false;
            do {
                ++count;
                visited[h] = 1;
                if (!seam(h)) {
                    ++degree;
                    if constexpr (round) kept |= skin.keep(h);
                }
                h = step[opposite[h]].next;
            } while (h != start);
            // Keep an isolated touch point on both contours.
            if constexpr (round) kept |= count != total[point];
            if (degree == 0 || (degree == 2 && !kept)) continue;
            const Id v = Id(points().size());
            points().push_back(skin.points[point]);
            do {
                if (!seam(h)) {
                    half[h] = Id(b.half_edges.size());
                    b.half_edges.push_back({v, none, none, none, none});
                }
                h = step[opposite[h]].next;
            } while (h != start);
        }
    }

    void edges() {
        auto& row = b.half_edges;
        for (Id begin = 0; begin < step.size(); ++begin) {
            if (half[begin] == none) continue;
            Id h = begin, last;
            do {
                last = h;
                h = step[h].next;
                while (seam(h)) h = step[opposite[h]].next;
            } while (half[h] == none);
            auto& half_forward = row[half[begin]];
            half_forward.next = half[h];
            half_forward.opposite = half[opposite[last]];
            if (half_forward.opposite == none) throw std::logic_error("interrupted edge");
            if (half_forward.edge == none) {
                auto& back = row[half_forward.opposite];
                half_forward.edge = back.edge = Id(b.edges.size());
                b.edges.push_back({half_forward.begin, back.begin, half[begin], half_forward.opposite,
                                    skin.curve(begin)});
            }
        }
    }

    void loops() {
        for (Id i = 0; i < step.size(); ++i) {
            const Id start = half[i];
            if (start == none || b.half_edges[start].loop != none) continue;
            const Id f = face_of(i), l = Id(b.loops.size());
            b.loops.push_back({start, f});
            Id h = start;
            do {
                b.half_edges[h].loop = l;
                h = b.half_edges[h].next;
            } while (h != start);
            auto& v = b.faces[f];
            v.loops.push_back(l);
            if (v.loops.size() > 1 && outer_loop(b, l))
                std::swap(v.loops.front(), v.loops.back());
        }
    }

    void shells() {
        Groups groups(b.faces.size());
        for (const auto& edge : b.edges) {
            const auto left = b.half_edges[edge.forward].loop;
            const auto right = b.half_edges[edge.back].loop;
            groups.merge(b.loops[left].face, b.loops[right].face);
        }
        for (Id i = 0; i < b.faces.size(); ++i) {
            auto& s = b.faces[groups.group(i)].shell;
            if (s == none) {
                s = Id(b.shells.size());
                b.shells.emplace_back();
            }
            b.faces[i].shell = s;
            b.shells[s].faces.push_back(i);
        }
        for (auto& shell : b.shells) shell.cavity = cavity(b, shell);
    }

public:
    explicit Connector(const H& h) : skin(h), step(h.steps), parts(h.pieces.size()),
        opposite(step.size(), none), face(h.pieces.size(), none), half(step.size(), none) {}

    BRep make() {
        connect_edges();
        points().reserve(std::min(skin.points.size(),3*b.faces.size()));
        b.half_edges.reserve(6*b.faces.size());
        fans();
        b.edges.reserve(b.half_edges.size()/2);
        edges();
        loops();
        shells();
        return std::move(b);
    }
};

} // namespace

BRep connect(const Skin& skin) {
    return Connector<Skin>(skin).make();
}

BRep connect(const RoundedSkin& skin) {
    return Connector<RoundedSkin>(skin).make();
}

bool RoundedSkin::keep(Id h) const {
    const auto& k = traces[h].curve;
    if (k.axis != 3) return false;
    const auto& p = points[steps[h].begin];
    return !compare(p.x,k.circle.x) || !compare(p.z,k.circle.z);
}

bool RoundedSkin::same_sector(Id i, Id j) const {
    if (pieces[steps[i].piece].surface.axis != 1) std::swap(i,j);
    auto& cap = pieces[steps[i].piece];
    if (cap.surface.axis != 1 || pieces[steps[j].piece].surface.axis == 1) return false;
    const Id after = steps[steps[j].next].next;
    return (points[steps[after].begin].y > cap.surface.level) == (cap.sense < 0);
}

} // namespace wkern::detail
