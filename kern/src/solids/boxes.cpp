// Booleans of axis-aligned boxes, reduced to the integer block profile.
#include "solids/boxes.h"
#include "solids/free.h"
#include <algorithm>
#include <limits>

namespace wkern::freeform {
namespace {
struct Tray {
    Point low, high;

    explicit Tray(const Operation& b) : low(b.corner) {
        for (int k = 0; k < 3; ++k) {
            if (b.sizes[k] <= 0) throw std::invalid_argument("non-positive block size");
            if (low[k] > (std::numeric_limits<Coord>::max)()-b.sizes[k])
                throw Unsupported("block bound outside 64 bits");
            high[k] = low[k]+b.sizes[k];
        }
    }

    bool cut(const Tray& b) {
        for (int k = 0; k < 3; ++k) {
            low[k] = std::max(low[k],b.low[k]);
            high[k] = std::min(high[k],b.high[k]);
            if (high[k] <= low[k]) return false;
        }
        return true;
    }
};

// (A op B) intersected with C is (A intersected with C) op (B intersected with C), for both union and
// difference. Run backward to apply all later intersections per term in one step, also after an empty sum.
std::vector<Operation> clip(const std::vector<Operation>& ops) {
    std::optional<Tray> bound;
    std::vector<Operation> was_cut;
    for (auto it = ops.rbegin(); it != ops.rend(); ++it) {
        Tray tray(*it);
        const bool stays = !bound || tray.cut(*bound);
        if (it->kind == OpKind::cut) {
            if (!stays) break;
            bound = tray;
        } else if (stays) {
            // Plain input for the existing integer block profile.
            auto& term = was_cut.emplace_back();
            term.kind = it->kind;
            term.corner = tray.low;
            for (int k = 0; k < 3; ++k) term.sizes[k] = tray.high[k]-tray.low[k];
        }
    }
    while (!was_cut.empty() && was_cut.back().kind == OpKind::min) was_cut.pop_back();
    if (!was_cut.empty()) was_cut.back().kind = OpKind::base;
    std::reverse(was_cut.begin(),was_cut.end());
    return was_cut;
}
}

std::optional<BRep> boxes(const std::vector<Operation>& ops) {
    if (ops.empty() || ops[0].kind != OpKind::base) return std::nullopt;
    for (const auto& b : ops)
        if (b.shape != Shape::box || b.radius || !b.profile.empty() ||
            (b.kind != OpKind::base && b.kind != OpKind::plus &&
             b.kind != OpKind::min && b.kind != OpKind::cut)) return std::nullopt;
    const auto terms = clip(ops);
    BRep b = terms.empty() ? BRep{} : wkern::build(terms);
    // The flux of the integer profile is the numerator in local units³. Round only after applying the decimal
    // input scale in freeform::volume.
    auto volume = wkern::volume(b).numerator;
    auto g = std::make_shared<Geometry>();
    g->compute = [volume](std::size_t) { return algebra::volume::Bounds{volume,volume}; };
    if (!b.faces.empty()) {
        // The connector of wkern::build has already split touch points per material fan. Keep its exact profile
        // for the sampling, including the contact mark that tells coincident edges apart.
        g->mesh = [profile = b](const BRep&) {
            Mesh output = wkern::triangulate(profile);
            output.samples.reserve(output.points.size());
            for (auto p : output.points)
                output.samples.push_back({double(p[0]),double(p[1]),double(p[2])});
            output.points.clear();
            return output;
        };
        b.contact.reset();
        for (auto p : b.points) g->knots.emplace_back(p);
        b.points.clear();
        for (auto& f : b.faces) {
            auto& d = f.surface;
            Point normal{};
            normal[d.axis] = 1;
            d.definition = Id(g->surfaces.size());
            g->surfaces.push_back(algebra::face(normal,d.level));
            d.axis = -1;
        }
        auto surface = [&](Id h) -> const algebra::Surface& {
            const auto v = b.loops[b.half_edges[h].loop].face;
            return g->surfaces[b.faces[v].surface.definition];
        };
        for (auto& r : b.edges) {
            r.curve.axis = -1;
            r.curve.definition = Id(g->curves.size());
            g->curves.emplace_back(surface(r.forward),surface(r.back));
        }
    }
    b.freeform = std::move(g);
    return b;
}
}
