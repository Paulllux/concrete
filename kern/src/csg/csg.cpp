// Mold: an operation sequence as a model of parts, supports and conditions, for the exact boundary.
#include "csg/csg.h"
#include <algorithm>
#include <cstdlib>
#include <numeric>

namespace wkern {
bool phase4(const std::vector<Operation>& ops) {
    for (const auto& op : ops)
        if (op.kind == OpKind::chamfer || op.kind == OpKind::fillet ||
            !op.profile.empty() || (op.radius && op.axis != 1)) return true;
    return false;
}

namespace mold {
namespace {
using Pair = std::array<Coord,2>;

void range(Coord x) {
    // Then normal, dot product and 2D determinant fit in int64.
    if (x < -1000000000 || x > 1000000000) throw Unsupported("outside the local range of 1 km");
}

Point unit(int k) {
    Point n{};
    n[k] = 1;
    return n;
}

Coord rotation(Pair a, Pair b, Pair c) {
    return (b[0]-a[0])*(c[1]-a[1]) - (b[1]-a[1])*(c[0]-a[0]);
}

void low(Model& m, Part& part, Box b, int k) {
    if (b.a[k] >= b.b[k]) throw std::invalid_argument("non-positive length");
    part.requirements.push_back(m.face(unit(k), b.a, 1, b));
    part.requirements.push_back(m.face(unit(k), b.b, -1, b));
}
}

bool Box::cut(const Box& t) {
    for (int k = 0; k < 3; ++k) {
        a[k] = std::max(a[k], t.a[k]);
        b[k] = std::min(b[k], t.b[k]);
        if (a[k] > b[k]) return false;
    }
    return true;
}

bool Box::contains(const Point3& p) const {
    for (int k = 0; k < 3; ++k)
        if (detail::compare(p[k],a[k]) < 0 || detail::compare(p[k],b[k]) > 0) return false;
    return true;
}

static std::uint64_t key(const Surface& d) {
    std::uint64_t h = std::uint64_t(d.axis)*0x9E3779B97F4A7C15ull;
    for (Coord x : {d.level,d.circle.x,d.circle.z,d.circle.r,d.normal[0],d.normal[1],d.normal[2]})
        h = (h^std::uint64_t(x))*0x100000001B3ull+(h>>29);
    return h;
}

static Condition append(Model& m, Surface d, int s, const Box& b) {
    // The same first equal surface as a linear search, through the lookup table.
    for (; m.counted < m.surfaces.size(); ++m.counted)
        m.seen[key(m.surfaces[m.counted].d)].push_back(Id(m.counted));
    auto it = m.seen.find(key(d));
    if (it != m.seen.end()) for (Id i : it->second) {
        auto& v = m.surfaces[i];
        if (v.d.axis != d.axis || v.d.level != d.level || v.d.normal != d.normal ||
            !(v.d.circle == d.circle)) continue;
        for (int k = 0; k < 3; ++k) {
            v.box.a[k] = std::min(v.box.a[k], b.a[k]);
            v.box.b[k] = std::max(v.box.b[k], b.b[k]);
        }
        return {i,s};
    }
    m.surfaces.push_back({d,b});
    return {Id(m.surfaces.size()-1),s};
}

Condition Model::face(Point n, Point p, int s, Box b) {
    const auto g = std::gcd(n[0],std::gcd(n[1],n[2]));
    if (!g) throw std::invalid_argument("zero normal");
    int k = n[0] ? 0 : n[1] ? 1 : 2;
    const auto f = n[k] < 0 ? -g : g;
    for (auto& x : n) x /= f;
    if (n == unit(k)) b.a[k] = b.b[k] = p[k];
    const auto h = n[0]*p[0] + n[1]*p[1] + n[2]*p[2];
    return append(*this, {4,h,{},n}, f < 0 ? -s : s, b);
}

Condition Model::round(int axis, Point p, Coord r, int s, Box b) {
    return append(*this, {5+axis,0,{p[(axis+1)%3],p[(axis+2)%3],r}}, s, b);
}

void Model::box(Box b, bool fills) {
    Part part{fills,{}};
    for (int k = 0; k < 3; ++k) low(*this,part,b,k);
    parts.push_back(std::move(part));
}

// Profile axes in ascending order. Split only concave polygons.
void Model::prism(int axis, const std::vector<Pair>& profile, Coord a, Coord b, bool fills) {
    const int u = axis == 0 ? 1 : 0, v = axis == 2 ? 1 : 2;
    auto p = profile;
    for (auto q : p) { range(q[0]); range(q[1]); }
    p.erase(std::unique(p.begin(),p.end()),p.end());
    if (!p.empty() && p.front() == p.back()) p.pop_back();
    auto piece = [&](const std::vector<Pair>& row) {
        Box cell{};
        cell.a[axis] = a; cell.b[axis] = b;
        cell.a[u] = cell.b[u] = row.front()[0];
        cell.a[v] = cell.b[v] = row.front()[1];
        for (auto q : row) {
            cell.a[u] = std::min(cell.a[u],q[0]); cell.a[v] = std::min(cell.a[v],q[1]);
            cell.b[u] = std::max(cell.b[u],q[0]); cell.b[v] = std::max(cell.b[v],q[1]);
        }
        Part part{fills,{}};
        low(*this,part,cell,axis);
        auto q = row.back();
        for (auto t : row) {
            Point n{}, x{};
            n[u] = q[1]-t[1]; n[v] = t[0]-q[0];
            x[u] = q[0]; x[v] = q[1];
            auto edge = cell;
            edge.a[u] = std::min(q[0],t[0]); edge.b[u] = std::max(q[0],t[0]);
            edge.a[v] = std::min(q[1],t[1]); edge.b[v] = std::max(q[1],t[1]);
            part.requirements.push_back(face(n,x,1,edge));
            q = t;
        }
        parts.push_back(std::move(part));
    };
    BigInt area;
    if (!p.empty()) for (std::size_t i = 1; i+1 < p.size(); ++i)
        area += rotation(p[0],p[i],p[i+1]);
    if (!area.sign()) throw std::invalid_argument("empty prism profile");
    if (area.sign() < 0) std::reverse(p.begin(),p.end());
    for (;;) {
        const auto n = p.size();
        bool sphere = true;
        for (std::size_t i = 0; i < n; ++i)
            if (rotation(p[(i+n-1)%n],p[i],p[(i+1)%n]) < 0) sphere = false;
        if (sphere) { piece(p); return; }
        std::size_t i = 0;
        for (; i < n; ++i) {
            const auto x = p[(i+n-1)%n], y = p[i], z = p[(i+1)%n];
            if (rotation(x,y,z) <= 0) continue;
            bool empty = true;
            for (auto q : p)
                if (q != x && q != y && q != z && rotation(x,y,q) >= 0 &&
                    rotation(y,z,q) >= 0 && rotation(z,x,q) >= 0) empty = false;
            if (empty) {
                piece({x,y,z});
                p.erase(p.begin()+i);
                break;
            }
        }
        if (i == n) throw std::invalid_argument("not a simple polygon");
    }
}

namespace {
void corner_piece(Model& m, int axis, Coord a, Coord b, Coord p, Coord q, int sx, int sz,
              Coord d, bool round, bool fill) {
    if (a >= b) return;
    const Coord x = p+sx*d, z = q+sz*d;
    range(x); range(z);
    if (!round) {
        m.prism(axis,{{p,q},{x,q},{p,z}},a,b,false);
        return;
    }
    const int u = axis == 0 ? 1 : 0;
    Point c{};
    c[u] = x; c[2] = z;
    Box cell{};
    cell.a[axis] = a; cell.b[axis] = b;
    cell.a[u] = std::min(p,x); cell.b[u] = std::max(p,x);
    cell.a[2] = std::min(q,z); cell.b[2] = std::max(q,z);
    m.box(cell,fill);
    m.parts.back().requirements.push_back(m.round(axis,c,d,1,cell));
}

// An opening does not interrupt the mold. A boss can extend or interrupt the edge.
Model positive(const Model& m) {
    Model out;
    std::vector<Id> index(m.surfaces.size(),none);
    for (auto part : m.parts) if (part.fills) {
        for (auto& e : part.requirements) {
            auto& i = index[e.i];
            if (i == none) {
                i = Id(out.surfaces.size());
                out.surfaces.push_back(m.surfaces[e.i]);
            }
            e.i = i;
        }
        out.parts.push_back(std::move(part));
    }
    return out;
}

Coord integer(const Surd& x) {
    const auto t = Coord(x.value());
    if (detail::compare(x,t)) throw Unsupported("slat ends off the dimension grid");
    return t;
}

struct Lat {
    std::array<Coord,6> angle;
    Id a,b;
};

void slats(Model& m, const Operation& op) {
    const auto d = op.radius;
    const bool round = op.kind == OpKind::fillet;
    if (d <= 0) throw std::invalid_argument("non-positive slat size");
    for (auto p : op.profile) { range(p[0]); range(p[1]); }
    const auto base = op.upper ? positive(m) : Model{};
    const auto& source = op.upper ? base : m;
    const auto bound = slices(source);
    std::vector<Lat> lat;
    for (const auto& edge : bound.flanks) {
        const auto& l = source.surfaces[edge.forward.support].d;
        const auto& r = source.surfaces[edge.back.support].d;
        bool left = l.normal == unit(2);
        const auto& transverse = left ? r : l;
        const auto& top = left ? l : r;
        if (top.normal != unit(2)) continue;
        int u = transverse.normal[0] ? 0 : 1, k = 1-u;
        if (transverse.normal != unit(u) || (!op.upper && k != 1)) continue;
        const Coord x = transverse.level, z = top.level;
        const int sx = left ? edge.back.sense : edge.forward.sense;
        const int sz = left ? edge.forward.sense : edge.back.sense;
        const bool hollow = (left ? 1 : -1)*(k ? 1 : -1)*sx*sz < 0;
        if (op.upper) {
            if (hollow || sz != 1 || std::abs(z-op.corner[2]) >= 500 ||
                std::abs(x-op.corner[u]-(sx > 0 ? op.sizes[u] : 0)) >= 500) continue;
        } else if (std::none_of(op.profile.begin(),op.profile.end(),[&](Pair q) {
            return std::abs(x-q[0]) < 500 && std::abs(z-q[1]) < 500;
        })) continue;
        if (!round && hollow) continue;
        const int t = hollow ? 1 : -1;
        lat.push_back({{k,x,z,t*sx,t*sz,hollow},edge.a,edge.b});
    }
    // Merge intermediate slices before choosing the length.
    std::stable_sort(lat.begin(),lat.end(),[&](const Lat& a, const Lat& b) {
        if (a.angle != b.angle) return a.angle < b.angle;
        auto k = a.angle[0];
        return compare(bound.points[a.a][k],bound.points[b.a][k]) < 0;
    });
    for (std::size_t i = 0; i < lat.size();) {
        auto piece = lat[i++];
        while (i < lat.size() && lat[i].angle == piece.angle && lat[i].a == piece.b)
            piece.b = lat[i++].b;
        auto [k,x,z,sx,sz,hollow] = piece.angle;
        const auto a = integer(bound.points[piece.a][k]), b = integer(bound.points[piece.b][k]);
        if (op.upper || b-a > op.sizes[1])
            corner_piece(m,int(k),a,b,x,z,int(sx),int(sz),d,round,hollow != 0);
    }
}
}

void Model::add(const Operation& op) {
    if (op.kind == OpKind::base) { parts.clear(); surfaces.clear(); seen.clear(); counted = 0; }
    const auto& p = op.corner;
    for (int k = 0; k < 3; ++k) {
        range(p[k]); range(op.sizes[k]); range(p[k]+op.sizes[k]);
    }
    range(op.radius);
    if (op.kind == OpKind::chamfer || op.kind == OpKind::fillet) { slats(*this,op); return; }
    const bool fills = op.kind != OpKind::min;
    if (!op.profile.empty()) { prism(op.axis,op.profile,p[op.axis],p[op.axis]+op.sizes[op.axis],fills); return; }
    Box cell{p,p};
    for (int i = 0; i < 3; ++i) cell.b[i] += op.sizes[i];
    if (!op.radius) { box(cell,fills); return; }
    if (op.axis < 0 || op.axis > 2 || op.radius < 0) throw std::invalid_argument("invalid cylinder");
    for (int k = 0; k < 3; ++k) if (k != op.axis) {
        cell.a[k] = p[k]-op.radius; cell.b[k] = p[k]+op.radius;
        range(cell.a[k]); range(cell.b[k]);
    }
    Part part{fills,{}};
    low(*this,part,cell,op.axis);
    part.requirements.push_back(round(op.axis,p,op.radius,-1,cell));
    parts.push_back(std::move(part));
}
} // namespace mold

mold::Model mold::model_of(const std::vector<Operation>& ops,std::vector<Id>& source,
                         std::vector<Ignored>& ignored,bool with_names) {
    if (ops.empty() || ops[0].kind != OpKind::base) throw std::invalid_argument("recipe without a base");
    mold::Model m;
    m.surfaces.reserve(6*ops.size());
    m.parts.reserve(ops.size()+4);
    const bool follow = with_names || std::any_of(ops.begin(),ops.end(),[](const auto& op) {
        return op.choice == Choice::names;
    });
    bool mold_route = false;
    for (Id i = 0; i < ops.size(); ++i) {
        const auto& op = ops[i];
        if (op.kind == OpKind::base) source.clear();
        if (op.choice == Choice::standard) m.add(op);
        else {
            // The same boundary and numbering as when the sub-recipe is output.
            mold::Makers makers;
            auto* earlier = mold_route && op.choice == Choice::names ? &makers : nullptr;
            const auto b = mold_route ? mold::connect(m,mold::slices(m,earlier)) :
                build(std::vector<Operation>(ops.begin(),ops.begin()+i));
            Names between;
            if (op.choice == Choice::names) mold::label(m,ops,source,b,between,earlier);
            mold::choose(m,op,i,b,between,ignored);
        }
        if (follow) source.resize(m.parts.size(),i);
        mold_route |= op.kind == OpKind::chamfer || op.kind == OpKind::fillet ||
                    !op.profile.empty() || (op.radius && op.axis != 1);
    }
    return m;
}

BRep build_mold(const std::vector<Operation>& ops, Names* names) {
    std::vector<Id> source;
    std::vector<Ignored> ignored;
    auto m=mold::model_of(ops,source,ignored,names!=nullptr);
    mold::Makers makers;
    auto b = mold::connect(m,mold::slices(m,names ? &makers : nullptr));
    b.ignored = std::move(ignored);
    if (names) mold::label(m,ops,source,b,*names,&makers);
    return b;
}
} // namespace wkern
