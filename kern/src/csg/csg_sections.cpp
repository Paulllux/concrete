// Intersection lines in the mold: faces, laterals and triple intersections with exact points.
#include "csg/csg.h"
#include <algorithm>
#include <cstdlib>
#include <set>
#include <unordered_map>
#include "core/libm.h"

namespace wkern {
Curve mold_arc(const Curve& k, const Surface& lateral) {
    if (lateral.axis == k.axis) return k;
    const auto& n = k.face.normal;
    const int s = (n[lateral.axis-5] < 0) == (n[k.axis-5] < 0) ? 1 : -1;
    return {lateral.axis,lateral.circle,s*k.sense,k.face};
}
}

namespace wkern::mold {
namespace {

int sign(Coord a) { return (a>0)-(a<0); }

int sign(const BigInt& a, const BigInt& b, const BigInt& c) {
    const int s = a.sign(), t = b.sign()*c.sign();
    if (!t || s == t) return s;
    if (!s) return t;
    return s*(a*a-b*b*c).sign();
}

Point cross(const Point& a, const Point& b) {
    return {a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]};
}

int linear(const Point3& p, int u, int v, const BigInt& l, const BigInt& m,
            const BigInt& h) {
    return sign(l*p[u].a+m*p[v].a-h*p[0].d, l*p[u].b+m*p[v].b, p[0].c);
}

int face_side(const Point3& p, const Surface& d) {
    const auto& n = d.normal;
    const int k = n[0] ? 0 : n[1] ? 1 : 2;
    if (!n[(k+1)%3] && !n[(k+2)%3]) return detail::compare(p[k],d.level);
    BigInt a = -d.level*p[0].d, b;
    for (int j = 0; j < 3; ++j) if (n[j]) {
        a += n[j]*p[j].a;
        b += n[j]*p[j].b;
    }
    return sign(a,b,p[0].c);
}

// The two section coordinates have the same root and denominator.
int circle_side(const Point3& p, int k, Circle c) {
    const int u = (k+1)%3, v = (k+2)%3;
    for (auto [i,t] : {std::pair{u,c.x},std::pair{v,c.z}})
        if (p[i].low > double(t+c.r) || p[i].high < double(t-c.r)) return 1;
    const auto& d = p[0].d;
    const auto& w = p[0].c;
    const auto x = p[u].a-c.x*d, z = p[v].a-c.z*d, r = c.r*d;
    const auto& y = p[u].b;
    const auto& t = p[v].b;
    return sign(x*x+z*z-r*r+(y*y+t*t)*w,2*(x*y+z*t),w);
}

int normal_sign(const Point3& p, int k, const Surface& a, int j) {
    if (a.axis == 4) return sign(a.normal[j]);
    return detail::compare(p[j], j == (k+1)%3 ? a.circle.x : a.circle.z);
}
} // namespace

bool lies_on(const Point3& p, const Surface& d) {
    if (d.axis == 4) return d.normal != Point{} && !face_side(p,d);
    return d.axis >= 5 && d.axis <= 7 && d.circle.r > 0 && !circle_side(p,d.axis-5,d.circle);
}

int rotate(const Point3& p, int k, const Surface& a, const Surface& b) {
    if (a.axis == 4 && b.axis == 4) return sign(cross(a.normal,b.normal)[k]);
    if (b.axis == 4) return -rotate(p,k,b,a);
    const int u = (k+1)%3, v = (k+2)%3;
    const auto& c = b.circle;
    const Coord x = a.axis == 4 ? a.normal[u] : c.x-a.circle.x;
    const Coord z = a.axis == 4 ? a.normal[v] : c.z-a.circle.z;
    return linear(p,u,v,-z,x,BigInt(x)*c.z-BigInt(z)*c.x);
}

namespace {
struct IntersectionLine {
    Id i, j;
    int k; // Along k, or around k for arcs.
    Point direction;
    Curve shape;
    std::vector<Id> knots;
};
struct Radius {
    Id i;
    int s;
};

Coord middle(const Surface& d, int k) {
    return k == (d.axis-5+1)%3 ? d.circle.x : d.circle.z;
}

// With equal corner rolls the difference of the squares splits into two planes.
Surface part_line(const Surface& a, const Surface& b, int s) {
    const int i = a.axis-5, j = b.axis-5;
    Point n{};
    n[i] = 1; n[j] = s;
    return {4,middle(b,i)+s*middle(a,j),{},n};
}

bool corner_rolls(const Surface& a, const Surface& b) {
    const int k = 3-(a.axis-5)-(b.axis-5);
    return middle(a,k) == middle(b,k) && a.circle.r == b.circle.r;
}

// Common axial section of two bounded, perpendicular laterals.
bool touching(const Surface& a, const Surface& b, Box cell) {
    const int k = 3-(a.axis-5)-(b.axis-5);
    auto range = [&](const Surface& d) {
        const auto& c = d.circle;
        const int axis = d.axis-5, j = 3-k-axis;
        const Coord t = j == (axis+1)%3 ? c.x : c.z;
        const Coord h = j == (axis+1)%3 ? c.z : c.x;
        Coord l = cell.a[j]-t, r = cell.b[j]-t;
        Coord min = std::max({Coord(0),l,-r}), max = std::max(-l,r);
        const auto low = BigInt(c.r)*c.r-BigInt(max)*max;
        const auto high = BigInt(c.r)*c.r-BigInt(min)*min;
        return std::array<Surd,4>{Surd(h,-1,high,1),Surd(h,-1,low,1),
                                     Surd(h,1,low,1),Surd(h,1,high,1)};
    };
    const auto x = range(a), y = range(b);
    for (int i : {0,2}) for (int j : {0,2}) {
        if (compare(x[i],y[j+1]) > 0 || compare(y[j],x[i+1]) > 0) continue;
        if (detail::compare(x[i],cell.b[k]) > 0 || detail::compare(x[i+1],cell.a[k]) < 0 ||
            detail::compare(y[j],cell.b[k]) > 0 || detail::compare(y[j+1],cell.a[k]) < 0) continue;
        return true;
    }
    return false;
}

// Sign on the open piece just after p. A tangent line needs the second derivative.
int side(const Point3& p, const IntersectionLine& line, const Surface& d) {
    const auto& t = line.direction;
    const auto& arc = line.shape;
    if (d.axis == 4) {
        if (int s = face_side(p,d)) return s;
        const auto& n = d.normal;
        if (arc.axis == 4) {
            if (n[0] == 1 && !n[1] && !n[2]) return sign(t[0]);
            if (n[1] == 1 && !n[0] && !n[2]) return sign(t[1]);
            if (n[2] == 1 && !n[0] && !n[1]) return sign(t[2]);
            return (BigInt(n[0])*t[0]+BigInt(n[1])*t[1]+BigInt(n[2])*t[2]).sign();
        }
        const int k = line.k, u = (k+1)%3, v = (k+2)%3;
        const auto& m = arc.face.normal;
        const BigInt l = BigInt(n[u])*m[k]-BigInt(n[k])*m[u];
        const BigInt h = BigInt(n[v])*m[k]-BigInt(n[k])*m[v];
        const auto& c = arc.circle;
        int s = linear(p,u,v,h,-l,h*c.x-l*c.z);
        if (!s) s = -linear(p,u,v,l,h,l*c.x+h*c.z);
        return sign(m[k])*s;
    }
    const int k = d.axis-5, u = (k+1)%3, v = (k+2)%3;
    const auto& c = d.circle;
    if (int s = circle_side(p,k,c)) return s;
    if (arc.axis == 4) {
        if (!t[u] && !t[v]) return 0;
        int s = linear(p,u,v,t[u],t[v],BigInt(t[u])*c.x+BigInt(t[v])*c.z);
        return s ? s : 1;
    }
    if (k != line.k) {
        Surface a{arc.axis,0,arc.circle};
        if (!corner_rolls(a,d)) return 1;
        const int s = side(p,line,part_line(a,d,1))*side(p,line,part_line(a,d,-1));
        return s;
    }
    const auto& a = arc.circle;
    const BigInt l = a.x-c.x, m = a.z-c.z;
    if (int s = linear(p,u,v,m,-l,m*a.x-l*a.z)) return s;
    return -linear(p,u,v,l,m,l*a.x+m*a.z);
}

class Cutter {
    const Model& m;
    Bound g;
    struct Order {
        const std::vector<Point3>& points;
        bool operator()(Id a, Id b) const {
            for (int k = 0; k < 3; ++k)
                if (int s = compare(points[a][k],points[b][k])) return s < 0;
            return false;
        }
    };
    std::set<Id,Order> known{Order{g.points}};
    std::vector<IntersectionLine> lines;
    std::vector<int> signs;
    std::vector<Radius> radii, bound;
    std::vector<Id> active;
    struct Seam { Id a,b,face; };
    const std::vector<Seam>& seams;
    Makers* makers;

    const Surface& dr(Id i) const { return m.surfaces[i].d; }

    Id point(Point3 p) {
        const auto n = Id(g.points.size());
        g.points.push_back(std::move(p));
        auto [it, created] = known.insert(n);
        if (!created) g.points.pop_back();
        return *it;
    }

    // Lift (x+y√w, z+t√w)/d onto the face.
    static Point3 lift(const Surface& face, int k, const BigInt& x, const BigInt& y,
                     const BigInt& z, const BigInt& t, const BigInt& w, const BigInt& d) {
        const int u = (k+1)%3, v = (k+2)%3;
        const auto& n = face.normal;
        const Coord s = sign(n[k]), f = s*n[k];
        const auto q = f*d;
        Point3 p;
        p[u] = {x*f,y*f,w,q}; p[v] = {z*f,t*f,w,q};
        p[k] = {s*(face.level*d-n[u]*x-n[v]*z), -s*(n[u]*y+n[v]*t),w,q};
        return p;
    }

    void extremes(IntersectionLine& line) {
        const auto& arc = line.shape;
        const auto& c = arc.circle;
        for (int s : {-1,1}) {
            line.knots.push_back(point(lift(arc.face,line.k,c.x+s*c.r,0,c.z,0,0,1)));
            line.knots.push_back(point(lift(arc.face,line.k,c.x,0,c.z+s*c.r,0,0,1)));
        }
    }

    template<class F>
    void three_faces(const Surface& a, const Surface& b, const Surface& c, F append) {
        const auto& n = a.normal;
        const auto x = cross(b.normal,c.normal), y = cross(c.normal,n), z = cross(n,b.normal);
        if (x == Point{} || y == Point{} || z == Point{}) return;
        bool small = true;
        for (auto p : {n,b.normal,c.normal})
            for (Coord t : p) if (t < -1 || t > 1) small = false;
        if (small) {
            const Coord d = n[0]*x[0]+n[1]*x[1]+n[2]*x[2];
            if (!d) return;
            Point3 p;
            for (int k = 0; k < 3; ++k) {
                Coord h = a.level*x[k]+b.level*y[k]+c.level*z[k];
                if (h%d) { small = false; break; }
                p[k] = Surd(h/d);
            }
            if (small) { append(std::move(p)); return; }
        }
        const auto d = BigInt(n[0])*x[0]+BigInt(n[1])*x[1]+BigInt(n[2])*x[2];
        const int s = d.sign();
        if (!s) return;
        Point3 p;
        for (int k = 0; k < 3; ++k)
            p[k] = {s*(BigInt(a.level)*x[k]+BigInt(b.level)*y[k]+BigInt(c.level)*z[k]),0,0,s*d};
        append(std::move(p));
    }

    template<class F>
    void three(const Surface& a, const Surface& b, const Surface& c, F append) {
        if (a.axis > b.axis) { three(b,a,c,append); return; }
        if (b.axis > c.axis) { three(a,c,b,append); return; }
        if (c.axis == 4) { three_faces(a,b,c,append); return; }
        if (a.axis != 4) return;
        const int k = c.axis-5, u = (k+1)%3, v = (k+2)%3;
        const auto& cir = c.circle;
        const auto& n = a.normal;
        if (!n[k]) {
            if (!b.normal[k]) return;
            three(b,a,c,append);
            return;
        }
        BigInt l, h, w;
        if (b.axis == 4) {
            const auto& t = b.normal;
            l = BigInt(t[u])*n[k]-BigInt(n[u])*t[k];
            h = BigInt(t[v])*n[k]-BigInt(n[v])*t[k];
            w = BigInt(b.level)*n[k]-BigInt(a.level)*t[k]-l*cir.x-h*cir.z;
        } else {
            if (b.axis != c.axis) return;
            BigInt dx = b.circle.x-cir.x, dz = b.circle.z-cir.z;
            l = 2*dx; h = 2*dz;
            w = dx*dx+dz*dz+BigInt(cir.r)*cir.r-BigInt(b.circle.r)*b.circle.r;
        }
        const auto d = l*l+h*h;
        if (!d.sign()) return;
        const auto rad = d*cir.r*cir.r-w*w;
        if (rad.sign() < 0) return;
        for (int s : {1,-1}) {
            append(lift(a,k,d*cir.x+l*w,-s*h,d*cir.z+h*w,s*l,rad,d));
            if (!rad.sign()) break;
        }
    }

    std::vector<std::pair<Id,Id>> overlap() const { return overlapping(m); }
    // All pairs i < j of surfaces with overlapping (closed) boxes, ascending as in a double loop.
    static std::vector<std::pair<Id,Id>> overlapping(const Model& m) {
        const Id n = Id(m.surfaces.size());
        std::vector<Id> ordering(n);
        for (Id i = 0; i < n; ++i) ordering[i] = i;
        std::stable_sort(ordering.begin(),ordering.end(),[&](Id a, Id b) {
            return m.surfaces[a].box.a[0] < m.surfaces[b].box.a[0];
        });
        std::vector<std::pair<Id,Id>> out;
        for (std::size_t p = 0; p < ordering.size(); ++p) {
            const auto& a = m.surfaces[ordering[p]].box;
            for (std::size_t q = p+1; q < ordering.size(); ++q) {
                const auto& b = m.surfaces[ordering[q]].box;
                if (b.a[0] > a.b[0]) break;
                bool touch = true;
                for (int k = 1; k < 3; ++k) touch = touch && b.a[k] <= a.b[k] && a.a[k] <= b.b[k];
                if (touch) out.push_back({std::min(ordering[p],ordering[q]),std::max(ordering[p],ordering[q])});
            }
        }
        std::stable_sort(out.begin(),out.end());
        return out;
    }

    // Spatial index of the parts: per part a closed box from its requirements (axis planes and laterals; the
    // rest does not bound), in a grid of cells. A point outside the box of a part lies outside that part, so
    // piece() may skip that part; the order stays descending.
    struct PartIndex {
        bool on = false;
        std::array<double,3> o{}, h{};
        std::array<int,3> n{};
        std::vector<std::vector<Id>> cells;
    } index;
    std::vector<Id> candidates;

    void classify() {
        const Id count = Id(m.parts.size());
        if (count < 64) return;
        const double infinite = 1e300;
        std::vector<std::array<double,6>> cell(count);
        std::array<double,3> lo{infinite,infinite,infinite}, hi{-infinite,-infinite,-infinite};
        for (Id i = 0; i < count; ++i) {
            auto& v = cell[i];
            for (int k = 0; k < 3; ++k) { v[k] = -infinite; v[k+3] = infinite; }
            for (auto e : m.parts[i].requirements) {
                const auto& d = dr(e.i);
                if (d.axis == 4) {
                    const auto& nr = d.normal;
                    for (int k = 0; k < 3; ++k)
                        if (nr[k] == 1 && !nr[(k+1)%3] && !nr[(k+2)%3]) {
                            if (e.sign > 0) v[k] = std::max(v[k],double(d.level));
                            else v[k+3] = std::min(v[k+3],double(d.level));
                        }
                } else if (d.axis >= 5 && d.axis <= 7 && e.sign < 0) {
                    const int k = d.axis-5, u = (k+1)%3, w = (k+2)%3;
                    const auto& c = d.circle;
                    v[u] = std::max(v[u],double(c.x)-double(c.r)); v[u+3] = std::min(v[u+3],double(c.x)+double(c.r));
                    v[w] = std::max(v[w],double(c.z)-double(c.r)); v[w+3] = std::min(v[w+3],double(c.z)+double(c.r));
                }
            }
            for (int k = 0; k < 3; ++k) {
                // Widen outward: the bounds are integer sizes, the conversion to double is not always exact.
                if (v[k] > -infinite) { v[k] -= 2+1e-9*std::abs(v[k]); lo[k] = std::min(lo[k],v[k]); hi[k] = std::max(hi[k],v[k]); }
                if (v[k+3] < infinite) { v[k+3] += 2+1e-9*std::abs(v[k+3]); lo[k] = std::min(lo[k],v[k+3]); hi[k] = std::max(hi[k],v[k+3]); }
            }
        }
        double volume = 1;
        for (int k = 0; k < 3; ++k) {
            if (!(lo[k] <= hi[k])) { lo[k] = 0; hi[k] = 1; }
            if (hi[k]-lo[k] < 1) hi[k] = lo[k]+1;
            volume *= hi[k]-lo[k];
        }
        // About one cell per part, at most 256 per axis.
        const double side = dmath::cbrt(volume/count);
        std::size_t total = 1;
        for (int k = 0; k < 3; ++k) {
            index.n[k] = int(std::clamp((hi[k]-lo[k])/side,1.,256.));
            index.o[k] = lo[k];
            index.h[k] = (hi[k]-lo[k])/index.n[k];
            total *= std::size_t(index.n[k]);
        }
        index.cells.assign(total,{});
        for (Id i = 0; i < count; ++i) {
            std::array<int,3> a{}, b{};
            for (int k = 0; k < 3; ++k) { a[k] = cell_index(cell[i][k],k); b[k] = cell_index(cell[i][k+3],k); }
            for (int x = a[0]; x <= b[0]; ++x) for (int y = a[1]; y <= b[1]; ++y) for (int z = a[2]; z <= b[2]; ++z)
                index.cells[(std::size_t(x)*index.n[1]+y)*index.n[2]+z].push_back(i);
        }
        index.on = true;
    }
    int cell_index(double x, int k) const {
        const double t = (x-index.o[k])/index.h[k];
        if (!(t > 0)) return 0;
        if (t >= index.n[k]) return index.n[k]-1;
        return int(t);
    }
    // The parts that can contain p, descending.
    void choose(const Point3& p) {
        candidates.clear();
        if (!index.on) {
            for (Id i = Id(m.parts.size()); i-- > 0;) candidates.push_back(i);
            return;
        }
        std::array<int,3> a{}, b{};
        for (int k = 0; k < 3; ++k) { a[k] = cell_index(p[k].low,k); b[k] = cell_index(p[k].high,k); }
        for (int x = a[0]; x <= b[0]; ++x) for (int y = a[1]; y <= b[1]; ++y) for (int z = a[2]; z <= b[2]; ++z) {
            const auto& c = index.cells[(std::size_t(x)*index.n[1]+y)*index.n[2]+z];
            candidates.insert(candidates.end(),c.begin(),c.end());
        }
        std::stable_sort(candidates.begin(),candidates.end(),std::greater<Id>());
        candidates.erase(std::unique(candidates.begin(),candidates.end()),candidates.end());
    }

    // Every isolated triple intersection gives a vertex on the three intersection lines.
    void grid() {
        const Id n = Id(m.surfaces.size());
        // Pairs with overlapping boxes from a sweep along x, in the order (i, j) of the double loop; per
        // surface the higher neighbors with an intersection line (ascending) and a table of pairs.
        std::vector<std::vector<std::pair<Id,Id>>> upper(n);
        std::unordered_map<std::uint64_t,Id> pairs;
        auto pairing = [&](Id i, Id k) {
            auto it = pairs.find(std::uint64_t(i)*n+k);
            return it == pairs.end() ? none : it->second;
        };
        for (auto [i, j] : overlap()) {
            auto cell = m.surfaces[i].box;
            if (!cell.cut(m.surfaces[j].box)) continue;
            const auto& a = dr(i); const auto& b = dr(j);
            IntersectionLine line{i,j,0,{},{4},{}};
            if (a.axis == 4 && b.axis == 4) {
                auto t = cross(a.normal,b.normal);
                if (t == Point{}) continue;
                line.k = t[0] ? 0 : t[1] ? 1 : 2;
                if (t[line.k] < 0) for (auto& x : t) x = -x;
                line.direction = t;
            } else {
                const auto& cyl = a.axis == 4 ? b : a;
                const auto& face = a.axis == 4 ? a : b;
                line.k = cyl.axis-5;
                if (face.axis != 4) {
                    if (face.axis != cyl.axis) continue;
                    if (detail::distance(face.circle,cyl.circle,1) > 0 ||
                        detail::distance(face.circle,cyl.circle,-1) < 0) continue;
                }
                if (face.normal[line.k]) {
                    line.shape = {cyl.axis,cyl.circle,1,face};
                    extremes(line);
                } else line.direction[line.k] = 1;
            }
            const Id id = Id(lines.size());
            pairs.emplace(std::uint64_t(i)*n+j,id);
            upper[i].push_back({j,id});
            lines.push_back(std::move(line));
        }
        for (auto& line : lines) {
            auto cell = m.surfaces[line.i].box;
            cell.cut(m.surfaces[line.j].box);
            // The third surface j > line.j has an intersection line with both: loop over the shorter neighbor
            // list.
            const auto& bi = upper[line.i];
            const auto& bj = upper[line.j];
            auto start = std::upper_bound(bi.begin(),bi.end(),std::pair<Id,Id>{line.j,none},
                [](const auto& a, const auto& b) { return a.first < b.first; });
            const bool via_i = std::size_t(bi.end()-start) < bj.size();
            const std::size_t count = via_i ? std::size_t(bi.end()-start) : bj.size();
            for (std::size_t q = 0; q < count; ++q) {
                const Id j = via_i ? start[q].first : bj[q].first;
                Id x = via_i ? start[q].second : pairing(line.i,j);
                Id y = via_i ? pairing(line.j,j) : bj[q].second;
                if (x == none || y == none) continue;
                auto part = cell;
                if (!part.cut(m.surfaces[j].box)) continue;
                three(dr(line.i),dr(line.j),dr(j),[&](Point3 p) {
                    if (!part.contains(p)) return;
                    Id i = point(std::move(p));
                    line.knots.push_back(i);
                    lines[x].knots.push_back(i);
                    lines[y].knots.push_back(i);
                });
            }
        }
    }

    bool full() const {
        for (auto i : active) {
            const auto& d = m.parts[i];
            bool inner = true;
            for (auto e : d.requirements)
                if (signs[e.i] != e.sign) { inner = false; break; }
            if (inner) return d.fills;
        }
        return false;
    }

    // Replay the two neighboring sector masks in recipe order, only for naming. A later redundant operation
    // does not take over an existing face.
    Id maker(Radius bound_radius) const {
        auto sides = signs;
        for (auto t : radii) {
            if (t.i == bound_radius.i && t.s == bound_radius.s) break;
            sides[t.i] = -t.s;
        }
        bool left = false, right = false;
        Id source = none;
        for (auto it = active.rbegin(); it != active.rend(); ++it) {
            const auto& d = m.parts[*it];
            bool a = true, b = true;
            for (auto e : d.requirements) {
                a &= sides[e.i] == e.sign;
                b &= (e.i == bound_radius.i ? -bound_radius.s : sides[e.i]) == e.sign;
            }
            if (a) left = d.fills;
            if (b) right = d.fills;
            if (left == right) source = none;
            else if (source == none) source = *it;
        }
        if (source == none) throw std::logic_error("boundary without an operation");
        return source;
    }

    // Order the normals in a cross-section, on equality by signed curvature.
    void orders(const Point3& p, int k) {
        const int u = (k+1)%3, v = (k+2)%3;
        auto half = [&](Radius a) {
            int y = normal_sign(p,k,dr(a.i),v)*a.s;
            return y ? y < 0 : normal_sign(p,k,dr(a.i),u)*a.s < 0;
        };
        std::stable_sort(radii.begin(),radii.end(),[&](Radius a, Radius b) {
            if (half(a) != half(b)) return half(a) < half(b);
            const auto& x = dr(a.i); const auto& y = dr(b.i);
            if (int s = rotate(p,k,x,y)) return a.s*b.s*s > 0;
            const int l = x.axis == 4 ? 0 : a.s, r = y.axis == 4 ? 0 : b.s;
            if (l != r) return l < r;
            return l > 0 ? x.circle.r > y.circle.r : x.circle.r < y.circle.r;
        });
    }

    // The last active operation decides in each sector around the intersection line.
    void piece(const IntersectionLine& line, Id a, Id b) {
        const auto& p = g.points[a];
        std::fill(signs.begin(),signs.end(),2);
        signs[line.i] = signs[line.j] = 0;
        active.clear();
        bool first = false, second = false;
        radii.clear();
        choose(p);
        for (Id i : candidates) {
            const auto& d = m.parts[i];
            bool inner = true, edge = false;
            for (auto e : d.requirements) {
                auto& s = signs[e.i];
                if (s == 2) s = side(p,line,dr(e.i));
                if (!s) edge = true;
                else if (s != e.sign) { inner = false; break; }
            }
            if (!inner) continue;
            active.push_back(i);
            if (!edge) break;
            for (auto e : d.requirements) if (!signs[e.i]) {
                if (e.i == line.i) first = true;
                else if (e.i == line.j) second = true;
                else if (std::none_of(radii.begin(),radii.end(),[&](Radius t) { return e.i == t.i; })) {
                    radii.push_back({e.i,1}); radii.push_back({e.i,-1});
                }
            }
        }
        if (!first || !second) return;
        const auto& x = dr(line.i);
        const auto& y = dr(line.j);
        const int k = line.k;
        int s = 0;
        if (line.shape.axis != 4) {
            if (x.axis != 4 && y.axis != 4) {
                Surface transverse{4,middle(y,k)};
                transverse.normal[k] = 1;
                s = -side(p,line,transverse);
            } else s = x.axis == 4 ? sign(x.normal[k]) : -sign(y.normal[k]);
        } else if (radii.empty()) s = rotate(p,k,x,y);
        if (s) {
            radii = {{line.i,1},{line.j,s},{line.i,-1},{line.j,-s}};
        } else {
            for (Id i : {line.i,line.j}) {
                radii.push_back({i,1});
                radii.push_back({i,-1});
            }
            orders(p,k);
        }
        // After a full turn the signs are back before the first ray.
        for (auto t : radii) signs[t.i] = -t.s;
        bool concrete = full();
        const bool begin = concrete;
        bound.clear();
        for (auto t : radii) {
            signs[t.i] = -t.s;
            const bool t_now = full();
            if (concrete != t_now) bound.push_back(t);
            concrete = t_now;
        }
        if (bound.empty()) return;
        if (bound.size() > 2 && g.contact == none) g.contact = a;
        for (std::size_t i = begin; i < bound.size(); i += 2) {
            auto from = bound[i], until = bound[(i+1)%bound.size()];
            if (from.i == until.i) continue; // Continuing surface.
            if ((from.i != line.i || until.i != line.j) && (from.i != line.j || until.i != line.i)) continue;
            g.flanks.push_back({a,b,{until.i,-until.s},{from.i,from.s},line.shape});
            if (makers) makers->push_back({maker(until),maker(from)});
        }
    }

    void split(IntersectionLine& line) {
        auto& row = line.knots;
        const int k = line.k, u = (k+1)%3, v = (k+2)%3;
        const auto& c = line.shape.circle;
        const bool arc = line.shape.axis != 4;
        const bool straight = dr(line.i).axis == 4 && dr(line.j).axis == 4;
        auto quarter = [&](const Point3& p) {
            int x = detail::compare(p[u],c.x), z = detail::compare(p[v],c.z);
            if (!z) return x > 0 ? 0 : 2;
            return z > 0 ? int(x <= 0) : 2+int(x >= 0);
        };
        auto branch = [&](const Point3& p, const Point3& q) {
            if (!straight) {
                if (int s = compare(p[u],q[u])) return s;
                return compare(p[v],q[v]);
            }
            return 0;
        };
        std::stable_sort(row.begin(),row.end(),[&](Id a, Id b) {
            const auto& p = g.points[a]; const auto& q = g.points[b];
            if (arc) {
                const int i = quarter(p), j = quarter(q);
                if (i != j) return i < j;
                return i < 2 ? compare(p[u],q[u]) > 0 : compare(p[u],q[u]) < 0;
            }
            if (int s = branch(p,q)) return s < 0;
            return compare(p[k],q[k]) < 0;
        });
        row.erase(std::unique(row.begin(),row.end()), row.end());
        if (arc) row.push_back(row.front());
        for (std::size_t j = 1; j < row.size(); ++j) {
            const Id a = row[j-1], b = row[j];
            if (arc || !branch(g.points[a],g.points[b])) piece(line,a,b);
        }
    }

public:
    static Bound build(const Model& m, Makers* makers) {
        std::vector<Seam> seams;
        Model copy;
        for (auto [i, j] : overlapping(m)) {
            const auto& a = m.surfaces[i];
            if (a.d.axis == 4) continue;
            {
                const auto& b = m.surfaces[j];
                if (b.d.axis == 4 || a.d.axis == b.d.axis) continue;
                auto cell = a.box;
                if (!cell.cut(b.box) || !touching(a.d,b.d,cell)) continue;
                if (!corner_rolls(a.d,b.d)) throw CrossingLaterals{};
                if (seams.empty()) copy = m;
                for (int s : {-1,1}) {
                    Id k = Id(copy.surfaces.size());
                    copy.surfaces.push_back({part_line(a.d,b.d,s),cell});
                    seams.push_back({i,j,k});
                }
            }
        }
        return Cutter(seams.empty() ? m : copy,seams,makers).make();
    }
    Cutter(const Model& model, const std::vector<Seam>& n, Makers* provenance)
        : m(model), signs(m.surfaces.size()), seams(n), makers(provenance) {}
    Bound make() {
        // The exact points each hold three roots. Avoid moving the whole row each time a new vertex is
        // inserted.
        const auto count = m.surfaces.size();
        g.points.reserve(4*count);
        g.flanks.reserve(3*count);
        lines.reserve(4*count);
        classify();
        grid();
        for (auto& line : lines) if (line.knots.size() > 1) {
            if (!seams.empty() && line.j >= seams.front().face) {
                const auto& n = seams[line.j-seams.front().face];
                if (line.i != n.a) continue;
                line.j = n.b;
            }
            split(line);
        }
        return std::move(g);
    }
};
} // namespace

Bound slices(const Model& m, Makers* makers) { return Cutter::build(m,makers); }
} // namespace wkern::mold
