// Takeover: convert a boundary from another route to the free representation (surfaces, volume, mesh).
#include "solids/takeover.h"
#include "solids/radical.h"
#include "csg/csg.h"
#include <algorithm>
#include <limits>

namespace wkern::freeform {
namespace {
using G = algebra::volume::Bounds;
using Q = algebra::Fraction;

bool make_local(Operation& b) {
    b.general = false;
    b.rotation.reset();
    if (b.kind == OpKind::chamfer || b.kind == OpKind::fillet) return true;
    if (b.kind != OpKind::base && b.kind != OpKind::plus && b.kind != OpKind::min) return false;
    if (b.shape == Shape::prism) return !b.profile.empty();
    if (b.shape == Shape::box && !b.radius) return true;
    if ((b.shape != Shape::cyl && b.shape != Shape::box) || b.radius <= 0) return false;
    if (b.direction == Point{}) return b.axis >= 0 && b.axis < 3 && b.sizes[b.axis] > 0;
    int axis = -1;
    for (int k = 0; k < 3; ++k) if (b.direction[k]) {
        if (axis != -1) return false;
        axis = k;
    }
    if (b.length <= 0) return false;
    if (b.direction[axis] < 0) {
        if (b.corner[axis] < (std::numeric_limits<Coord>::min)()+b.length)
            throw Unsupported("cylinder bound outside 64 bits");
        b.corner[axis] -= b.length;
    }
    b.axis = axis;
    b.sizes = {};
    b.sizes[axis] = b.length;
    b.direction[axis] = 1;
    return true;
}

// A rectangle in the meridian plane gives two caps, an outer lateral and optionally the oppositely directed
// inner lateral. The four sides must alternate horizontal and vertical. Then the two opposite vertices suffice
// for all sizes.
bool rectangle(Operation& b,Coord& inner) {
    auto& p=b.profile;
    if (p.size()!=4 && !(p.size()==5 && p.front()==p.back())) return false;
    for (int j=0;j<4;++j) {
        int k=(j%2)^(p[0][0]==p[1][0] ? 0:1);
        auto& a=p[j]; auto& c=p[(j+1)%4];
        if (a[k]!=c[k] || a[1-k]==c[1-k]) return false;
    }
    inner=std::min(p[0][0],p[2][0]);
    b.radius=std::max(p[0][0],p[2][0]);
    auto low=std::min(p[0][1],p[2][1]),high=std::max(p[0][1],p[2][1]);
    constexpr Coord limit=1000000000;
    if (inner<0 || b.radius>limit || b.corner[2]<-limit || b.corner[2]>limit ||
        low< -limit-b.corner[2] || high>limit-b.corner[2]) return false;
    b.corner[2]+=low;
    b.length=high-low;
    b.shape=Shape::cyl;
    b.direction={0,0,1};
    p.clear();
    return true;
}

// One common layout of all plane and circle surfaces. Each outer term gets the joint conditions of its leaves.
// A later intersect C limits all previous positive terms to C. For negative terms this follows from (A \ B) ∩ C = (A
// ∩ C) \ B.
std::optional<BRep> cut_mold(std::vector<Operation>& ops) {
    mold::Model m;
    for (std::size_t j=0;j<ops.size();) {
        const auto kind=ops[j].kind;
        if (kind!=OpKind::base && kind!=OpKind::plus && kind!=OpKind::min && kind!=OpKind::cut)
            return {};
        mold::Part part{kind!=OpKind::min,{}};
        do {
            auto& op=ops[j++];
            if (op.unit!=ops.front().unit || op.axis_placement || op.fine) return {};
            Coord inner=0;
            if (op.shape==Shape::rev && !rectangle(op,inner)) return {};
            if (op.shape!=Shape::box && op.shape!=Shape::cyl) return {};
            op.kind=OpKind::plus;
            if (!op.profile.empty() || !make_local(op)) return {};
            m.add(op);
            auto& requirements=m.parts.back().requirements;
            part.requirements.insert(part.requirements.end(),requirements.begin(),requirements.end());
            m.parts.pop_back();
            if (inner) {
                mold::Box cell{op.corner,op.corner};
                cell.b[2]+=op.length;
                for (int k:{0,1}) { cell.a[k]-=inner; cell.b[k]+=inner; }
                part.requirements.push_back(m.round(2,op.corner,inner,1,cell));
            }
        } while (j<ops.size() && ops[j].kind==OpKind::section);
        if (kind==OpKind::cut) {
            for (auto& d:m.parts) if (d.fills)
                d.requirements.insert(d.requirements.end(),part.requirements.begin(),part.requirements.end());
        } else m.parts.push_back(std::move(part));
    }
    return mold::connect(m,mold::slices(m));
}

Radical rad(const Surd& w) {
    Radical x(Q(w.a,w.d));
    if (w.b.sign()) x = x + Radical(Q(w.b,w.d))*Radical::root(w.c);
    return x;
}

algebra::Surface surface(const Surface& d) {
    if (d.axis == 4) return algebra::face(d.normal,d.level);
    Point n{}, c{};
    if (d.axis >= 0 && d.axis < 3) {
        n[d.axis] = 1;
        return algebra::face(n,d.level);
    }
    if (d.axis == 3) {
        // The y profiles (axis 3) run in xz, the mold uses cyclic axes.
        n[1] = 1;
        c = {d.circle.x,0,d.circle.z};
    } else if (d.axis >= 5 && d.axis <= 7) {
        const int axis = d.axis-5;
        n[axis] = 1;
        c[(axis+1)%3] = d.circle.x;
        c[(axis+2)%3] = d.circle.z;
    } else throw std::logic_error("unknown local surface");
    return algebra::cylinder(c,n,d.circle.r);
}

G bounds(const BRep& b, std::size_t bits) {
    if (b.round.empty() && b.exact.empty()) {
        const auto v = wkern::volume(b).numerator;
        return {v,v};
    }
    auto [l,h] = b.exact.empty() ? detail::volume_bounds(b,bits) : detail::mold_bounds(b,bits);
    // The flux of volume bounds and mold bounds already has 10^9 in the common denominator. Return grid steps³.
    // The decimal scale applies only to the total sum.
    return {std::move(l.numerator),std::move(h.numerator),l.denominator/1000000000};
}

// A very short quarter arc can fall in one x column in the mesh, with different z values. Then switch the whole
// mesh to the angle chart. All edges, nodes, half-edges and their orientations are kept.
Mesh angle_chart(BRep b, Coord unit) {
    for (const auto& p : b.round) b.exact.push_back({p.x,p.y,p.z});
    if (b.round_contact) {
        const auto& p = *b.round_contact;
        b.place = mold::Point3{p.x,p.y,p.z};
    }
    for (auto& f : b.faces) f.surface = mold::surface(f.surface);
    for (auto& r : b.edges) {
        auto& k = r.curve;
        if (k.axis != 3) continue;
        k.axis = 6;
        std::swap(k.circle.x,k.circle.z);
        k.sense = -k.sense;
        k.face = {4,b.round[r.a].y,{},{0,1,0}};
    }
    return mold_mesh(b,unit);
}

Mesh sample_mesh(const BRep& b, Coord unit) {
    if (!b.round.empty()) {
        for (const auto& r : b.edges)
            if (r.curve.axis == 3 && b.round[r.a].x.value() == b.round[r.b].x.value())
                return angle_chart(b,unit);
        return round_mesh(b,unit);
    }
    if (!b.exact.empty()) return mold_mesh(b,unit);
    Mesh n = wkern::triangulate(b);
    if (!n.points.empty()) {
        n.samples.reserve(n.points.size());
        for (auto p : n.points)
            n.samples.push_back({double(p[0]),double(p[1]),double(p[2])});
        n.points.clear();
    }
    return n;
}
}

std::optional<BRep> takeover(const std::vector<Operation>& ops) {
    if (ops.empty() || ops[0].kind != OpKind::base) return {};
    const Coord unit = ops[0].unit;
    auto local = ops;
    // Keep the same local boundary for volume and mesh, including the contact mark for duplicate edges at split
    // material fans.
    BRep bound;
    const bool compound=std::any_of(ops.begin(),ops.end(),[](auto& b) {
        return b.kind==OpKind::section || b.shape==Shape::rev;
    });
    if (compound) {
        auto g=cut_mold(local);
        if (!g) return {};
        bound=std::move(*g);
    } else {
        for (auto& b : local)
            if (b.unit != unit || !make_local(b)) return {};
        bound=wkern::build(local);
    }
    if (bound.freeform) {
        // A selected round edge already has the free representation.
        bound.freeform->unit=unit;
        bound.freeform->rotation=ops.front().rotation;
        return bound;
    }
    const auto source = std::make_shared<const BRep>(std::move(bound));
    BRep b;
    b.freeform = std::make_shared<Geometry>();
    auto& g = *b.freeform;
    if (compound) b.place=source->place;
    g.unit = unit;
    g.rotation = ops[0].rotation;
    g.compute = [source](std::size_t bits) { return bounds(*source,bits); };
    g.mesh = [source,unit](const BRep&) { return sample_mesh(*source,unit); };
    adopt_bound(b,*source);
    return b;
}

void adopt_bound(BRep& b,const BRep& source,const std::vector<algebra::Surface>& supplementary,bool curves) {
    auto& g=*b.freeform;
    b.ignored = source.ignored;
    b.shells = source.shells;
    b.faces = source.faces;
    b.loops = source.loops;
    b.edges = source.edges;
    b.half_edges = source.half_edges;
    g.knots.reserve(num_vertices(source));
    for (auto p : source.points) g.knots.emplace_back(p);
    for (const auto& p : source.round)
        g.knots.push_back(radical_point({rad(p.x),p.y,rad(p.z)}, {}, Radical{}));
    for (const auto& p : source.exact)
        g.knots.push_back(radical_point({rad(p[0]),rad(p[1]),rad(p[2])}, {}, Radical{}));
    g.surfaces.reserve(b.faces.size());
    for (auto& f : b.faces) {
        auto& d = f.surface;
        if (d.axis<0) g.surfaces.push_back(supplementary.at(d.definition));
        else g.surfaces.push_back(surface(d));
        d.definition = Id(g.surfaces.size()-1);
        d.axis = -1;
    }
    auto neighbor = [&](Id h) -> const algebra::Surface& {
        const auto f = b.loops[b.half_edges[h].loop].face;
        return g.surfaces[b.faces[f].surface.definition];
    };
    if (!curves) {
        for (auto& r : b.edges) { r.curve.definition = none; r.curve.axis = -1; }
        return;
    }
    g.curves.reserve(b.edges.size());
    for (auto& r : b.edges) {
        auto& k=r.curve;
        k.definition = Id(g.curves.size());
        const auto& a=neighbor(r.forward);
        const auto& t=neighbor(r.back);
        // The touch circle on a torus has the same definition as the transversal intersection of its auxiliary
        // cylinder and the height plane.
        if (a.kind==algebra::Kind::torus || t.kind==algebra::Kind::torus)
            g.curves.emplace_back(surface({k.axis,0,k.circle}),surface(k.face));
        else g.curves.emplace_back(a,t);
        k.axis = -1;
    }
}
}
