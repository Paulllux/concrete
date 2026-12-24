// Names of edges after the operation and the surface that made them, for edge and face choices.
#include "csg/csg.h"
#include <algorithm>
#include <map>

namespace wkern::mold {
Point3 point(const BRep& b, Id i) {
    if (!b.exact.empty()) return b.exact[i];
    if (!b.round.empty()) {
        const auto& p = b.round[i];
        return {p.x,p.y,p.z};
    }
    const auto& p = b.points[i];
    return {p[0],p[1],p[2]};
}

// One notation for the three build routes. For a y-cylinder (x,z) becomes (z,x) here.
Surface surface(Surface d) {
    if (d.axis < 3) {
        d.normal[d.axis] = 1;
        d.axis = 4;
    } else if (d.axis == 3) {
        std::swap(d.circle.x,d.circle.z);
        d.axis = 6;
    }
    return d;
}

Id face(const BRep& b, Id h) { return b.loops[b.half_edges[h].loop].face; }

namespace {
int ordering(const Point3& p, const Point3& q) {
    for (int k = 0; k < 3; ++k)
        if (int s = compare(p[k],q[k])) return s;
    return 0;
}

bool same(const Surface& a, const Surface& b) {
    return a.axis == b.axis && a.normal == b.normal && a.level == b.level && a.circle == b.circle;
}

std::string roll(const Operation& op, const Surface& d, int sense) {
    const bool lat = op.kind == OpKind::chamfer || op.kind == OpKind::fillet;
    if (d.axis >= 5) {
        if (op.kind == OpKind::chamfer) return "slat:end_lateral";
        return lat ? "fillet:lateral" : "cyl:lateral";
    }
    const auto& n = d.normal;
    const int k = n[0] ? 0 : n[1] ? 1 : 2;
    const std::string side = std::string(sense < 0 ? "-" : "+") + "xyz"[k];
    if (lat) {
        if (n[(k+1)%3] || n[(k+2)%3]) return "slat:bevel";
        return (op.kind == OpKind::chamfer ? "slat:end" : "fillet:end") + side;
    }
    if (op.profile.empty()) return (op.radius ? "cyl" : "box") + side;
    const std::string prism = std::string("prism_") + "xyz"[op.axis];
    if (k == op.axis) return prism + side;
    const auto& p = op.profile;
    const int u = op.axis == 0 ? 1 : 0, v = op.axis == 2 ? 1 : 2;
    for (std::size_t i = 0; i < p.size(); ++i) {
        const auto a = p[i], b = p[(i+1)%p.size()];
        auto on_line = [&](const auto& q) { return n[u]*q[0]+n[v]*q[1] == d.level; };
        if (a != b && on_line(a) && on_line(b)) return prism + ":side" + std::to_string(i);
    }
    throw std::logic_error("unknown profile side");
}

} // namespace

// The same pair can occur several times because of a recess. Order on the two exact ends, independent of loop
// sense, number or creation order.
void label_edges(const BRep& b, const std::vector<Point3>& p, Names& names) {
    std::map<std::string,std::vector<Id>> groups;
    for (Id i = 0; i < b.edges.size(); ++i) {
        const auto& r = b.edges[i];
        auto a = names.faces[face(b,r.forward)], t = names.faces[face(b,r.back)];
        if (t < a) a.swap(t);
        groups[a+"|"+t].push_back(i);
    }
    names.edges.resize(b.edges.size());
    auto ends = [&](Id i) {
        const auto& r = b.edges[i];
        return ordering(p[r.a],p[r.b]) < 0 ? std::pair{r.a,r.b} : std::pair{r.b,r.a};
    };
    for (auto& [name,row] : groups) {
        std::stable_sort(row.begin(),row.end(),[&](Id i,Id j) {
            const auto [a,c] = ends(i);
            const auto [x,y] = ends(j);
            if (int s = ordering(p[a],p[x])) return s < 0;
            if (int s = ordering(p[c],p[y])) return s < 0;
            // Two sectors of a contact can occupy the same line.
            auto sector = [&](Id nr,Id begin) {
                const auto& r = b.edges[nr];
                const auto h = r.a == begin ? r.forward : r.back;
                const auto f = face(b,h);
                return std::pair{names.faces[f],b.faces[f].sense};
            };
            return sector(i,a) < sector(j,x);
        });
        for (std::size_t i = 0; i < row.size(); ++i)
            names.edges[row[i]] = row.size() == 1 ? name : name+"#"+std::to_string(i+1);
    }
}
void label(const Model& m, const std::vector<Operation>& ops, const std::vector<Id>& source,
            const BRep& b, Names& names, const Makers* known) {
    Makers created;
    const auto g = known ? Bound{} : slices(m,&created);
    const auto& makers = known ? *known : created;
    std::vector<Point3> p;
    for (Id i = 0; i < b.round.size()+b.points.size()+b.exact.size(); ++i) p.push_back(point(b,i));
    std::vector<Id> provenance(b.faces.size(),none);
    // The tray and y routes have already removed redundant intermediate vertices. Find the start of the
    // directed edge with the same two surfaces.
    for (Id h = 0; h < b.half_edges.size(); ++h) {
        const auto f = face(b,h);
        auto& i = provenance[f];
        if (!b.exact.empty()) {
            i = std::min(i,source[makers[h/2][h%2]]);
            continue;
        }
        const auto& v = b.faces[f];
        const auto& t = b.faces[face(b,b.half_edges[h].opposite)];
        const auto a = surface(v.surface), c = surface(t.surface);
        const auto& begin = p[b.half_edges[h].begin];
        for (Id j = 0; j < g.flanks.size(); ++j) {
            const auto& r = g.flanks[j];
            for (int back = 0; back < 2; ++back) {
                const auto l = back ? r.back : r.forward, z = back ? r.forward : r.back;
                if (l.sense == v.sense && z.sense == t.sense && same(a,m.surfaces[l.support].d) &&
                    same(c,m.surfaces[z.support].d) && !ordering(begin,g.points[back ? r.b : r.a]))
                    i = std::min(i,source[makers[j][back]]);
            }
        }
    }
    names.faces.resize(b.faces.size());
    for (Id f = 0; f < b.faces.size(); ++f) {
        const auto i = provenance[f];
        if (i == none) throw std::logic_error("face without origin");
        const auto& v = b.faces[f];
        const int sense = ops[i].kind == OpKind::min ? -v.sense : v.sense;
        names.faces[f] = std::to_string(i)+":"+roll(ops[i],surface(v.surface),sense);
    }
    label_edges(b,p,names);
}
} // namespace wkern::mold

namespace wkern {
void label(const std::vector<Operation>& ops, const BRep& b, Names& names) {
    mold::Model m;
    std::vector<Id> source;
    for (Id i = 0; i < ops.size(); ++i) {
        if (ops[i].kind == OpKind::base) source.clear();
        m.add(ops[i]);
        source.resize(m.parts.size(),i);
    }
    mold::label(m,ops,source,b,names);
}
} // namespace wkern
