// Edge and face choice in the mold: chamfer or fillet chosen edges with a slat.
#include <map>
#include "csg/csg.h"
#include <algorithm>
#include <cmath>
#include <numeric>

namespace wkern::mold {
namespace {
// Before a fillet the OCCT envelope widens every end outward by 0.1 nm. Only the selection uses the print cell.
// Ordering, slicing and joining of adjacent pieces always use the exact vertex.
bool end_point(const Surd& x, Coord n, int to) {
    if (x.low == x.high) return n%1000 == 0 && !detail::compare(x,n/1000);
    return compare(x,Surd(10*n-(to < 0 ? 6 : 5),0,0,10000)) >= 0 &&
           compare(x,Surd(10*n+(to > 0 ? 6 : 5),0,0,10000)) <= 0;
}

int axis(const Surface& d) {
    if (d.axis != 4) return -1;
    for (int k = 0; k < 3; ++k)
        if (d.normal[k] == 1 && !d.normal[(k+1)%3] && !d.normal[(k+2)%3]) return k;
    return -1;
}

struct Piece {
    std::array<Coord,6> angle; // axis, two levels, two directions towards the slat, concave
    Surd a, b;
    Id begin, end;
};

std::vector<Piece> edges(const BRep& b, const std::vector<Point3>& p) {
    std::vector<Piece> row;
    for (const auto& r : b.edges) {
        const auto& l = b.faces[face(b,r.forward)];
        const auto& t = b.faces[face(b,r.back)];
        const auto left = surface(l.surface), right = surface(t.surface);
        const int i = axis(left), j = axis(right);
        if (i < 0 || j < 0 || i == j) continue;
        const int k = 3-i-j;
        const bool rises = compare(p[r.a][k],p[r.b][k]) < 0;
        const bool hollow = ((i+1)%3 == j ? 1 : -1)*(rises ? 1 : -1)*l.sense*t.sense < 0;
        const int s = hollow ? 1 : -1;
        const auto& x = i < j ? left : right;
        const auto& z = i < j ? right : left;
        const Id a = rises ? r.a : r.b, c = rises ? r.b : r.a;
        row.push_back({{k,x.level,z.level,s*(i < j ? l.sense : t.sense),s*(i < j ? t.sense : l.sense),hollow},
                       p[a][k],p[c][k],a,c});
    }
    return row;
}

bool same_line(const Piece& s, const Point& a, const Point& b) {
    const int k = int(s.angle[0]), u = k == 0 ? 1 : 0, v = k == 2 ? 1 : 2;
    return a[u] == b[u] && a[v] == b[v] &&
           a[u] == s.angle[1]*1000 && a[v] == s.angle[2]*1000;
}

void orders(std::vector<Piece>& row) {
    std::stable_sort(row.begin(),row.end(),[](const Piece& a, const Piece& b) {
        if (a.angle != b.angle) return a.angle < b.angle;
        return compare(a.a,b.a) < 0;
    });
    std::size_t n = 0;
    for (const auto& s : row) {
        if (n && row[n-1].angle == s.angle && compare(row[n-1].b,s.a) >= 0) {
            if (compare(row[n-1].b,s.b) < 0) {
                row[n-1].b = s.b;
                row[n-1].end = s.end;
            }
        } else row[n++] = s;
    }
    row.resize(n);
}

struct Bounding { Surface d; int sign; };

// A prism profile can also give straight edges that do not lie along two coordinate planes. Keep the loop sense
// of the first half-edge.
struct ProfileEdge { Id edge; Point a, b; };

Point difference(Point a, const Point& b) {
    for (int j = 0; j < 3; ++j) a[j] -= b[j];
    return a;
}

Point cross(const Point& a, const Point& b) {
    Point n{};
    for (int k = 0; k < 3; ++k) {
        const int u = (k+1)%3, v = (k+2)%3;
        n[k] = a[u]*b[v]-a[v]*b[u];
    }
    return n;
}

Point step(Point n, Coord d) {
    const auto g = std::gcd(n[0],std::gcd(n[1],n[2]));
    if (!g) throw Unsupported("degenerate profile corner");
    BigInt square;
    for (auto& x : n) { x /= g; square += BigInt(x)*x; }
    const auto length = square.root_floor();
    const auto f = BigInt(d).part_floor(length);
    if ((length*length-square).sign() || (f*length-d).sign())
        throw Unsupported("end of slanted slat leg off the µm grid");
    for (auto& x : n) x *= Coord(f.approximation());
    return n;
}

void profile_piece(Model& m, const Operation& op, const BRep& b, const ProfileEdge& s) {
    const auto& r = b.edges[s.edge];
    auto normal = [&](Id h) {
        const auto& v = b.faces[face(b,h)];
        Point n = surface(v.surface).normal;
        for (auto& x : n) x *= v.sense;
        return n;
    };
    const auto l = normal(r.forward), t = normal(r.back);
    const auto direction = difference(s.b,s.a);
    const auto u = step(cross(l,direction),op.radius), v = step(cross(direction,t),op.radius);
    BigInt sign, orthogonal;
    int axis = -1;
    for (int j = 0; j < 3; ++j) {
        sign += BigInt(u[j])*t[j];
        orthogonal += BigInt(l[j])*t[j];
        if (direction[j]) axis = axis == -1 ? j : -2;
    }
    const bool round = op.kind == OpKind::fillet;
    if (round && (axis < 0 || orthogonal.sign()))
        throw Unsupported("a fillet requires a right angle along a coordinate axis");
    const bool hollow = sign.sign() > 0;
    Box cell{s.a,s.a};
    Point c{};
    for (auto p : {s.a,s.b}) for (int j = 0; j < 3; ++j) {
        c[j] = p[j]+u[j]+v[j];
        cell.a[j] = std::min({cell.a[j],p[j],p[j]+u[j],p[j]+v[j],round ? c[j] : p[j]});
        cell.b[j] = std::max({cell.b[j],p[j],p[j]+u[j],p[j]+v[j],round ? c[j] : p[j]});
        if (cell.a[j] < -1000000000 || cell.b[j] > 1000000000)
            throw Unsupported("slat outside the local range of 1 km");
    }
    const int sense = hollow ? 1 : -1;
    Part part{hollow,{}};
    part.requirements = {m.face(direction,s.a,1,cell),m.face(direction,s.b,-1,cell),
                  m.face(l,s.a,sense,cell),m.face(t,s.a,sense,cell)};
    if (round) {
        part.requirements.push_back(m.face(l,c,-sense,cell));
        part.requirements.push_back(m.face(t,c,-sense,cell));
        part.requirements.push_back(m.round(axis,c,op.radius,1,cell));
    } else {
        const auto n = cross(direction,difference(v,u));
        const auto g = std::gcd(n[0],std::gcd(n[1],n[2]));
        if (!g || std::any_of(n.begin(),n.end(),[&](Coord x){ return std::abs(x/g) > 2000000000; }))
            throw Unsupported("normal on slanted slat face too large");
        Point angle = s.a;
        BigInt side;
        for (int j = 0; j < 3; ++j) {
            angle[j] += u[j];
            side += BigInt(n[j])*u[j];
        }
        part.requirements.push_back(m.face(n,angle,-side.sign(),cell));
    }
    m.parts.push_back(std::move(part));
}

bool profile_choice(const BRep& b, const std::vector<Point3>& p, Id i,
                  const std::array<Point,2>* edge, std::vector<ProfileEdge>& list) {
    const auto& r = b.edges[i];
    const auto l = surface(b.faces[face(b,r.forward)].surface);
    const auto t = surface(b.faces[face(b,r.back)].surface);
    if (l.axis != 4 || t.axis != 4 || (axis(l) >= 0 && axis(t) >= 0)) return false;
    int k = 0;
    while (k < 3 && !compare(p[r.a][k],p[r.b][k])) ++k;
    if (k == 3) return false;
    std::array<Point,2> ends{};
    if (edge) {
        for (int j = 0; j < 2; ++j) {
            Point3 q;
            for (int h = 0; h < 3; ++h) q[h] = Surd((*edge)[j][h],0,0,1000);
            if (!lies_on(q,l) || !lies_on(q,t) ||
                compare(q[k],p[r.a][k])*compare(q[k],p[r.b][k]) > 0) return false;
        }
        if ((*edge)[0][k] == (*edge)[1][k]) return false;
        ends = *edge;
        if ((ends[0][k] < ends[1][k]) != (compare(p[r.a][k],p[r.b][k]) < 0))
            std::swap(ends[0],ends[1]);
        for (auto& q : ends) for (auto& x : q) {
            if (x%1000) throw Unsupported("end face off the µm grid");
            x /= 1000;
        }
    } else {
        for (int j = 0; j < 2; ++j) for (int h = 0; h < 3; ++h) {
            const auto& x = p[j ? r.b : r.a][h];
            const auto size = Coord(std::llround(x.value()));
            if (detail::compare(x,size)) throw Unsupported("end face off the µm grid");
            ends[j][h] = size;
        }
    }
    list.push_back({i,ends[0],ends[1]});
    return true;
}

// If the side face runs up to a bore, follow that lateral over the full slat width. The center line separates
// the two branches outside the circle.
Coord ending(const BRep& b, Id i, const Surd& x,
           int k, int to, std::vector<Bounding>& bounds, std::vector<Surface>& slanted) {
    if (i != none) for (const auto& h : b.half_edges) {
        if (h.begin != i) continue;
        const auto d = surface(b.faces[b.loops[h.loop].face].surface);
        // An end face that is slanted to the edge (e.g. an earlier chamfer) needs a slat that runs on until it
        // cuts that face (make() extends it over the whole slat section).
        if (d.axis == 4 && d.normal[k] != 0 &&
            (d.normal[(k+1)%3] != 0 || d.normal[(k+2)%3] != 0)) {
            if (std::find_if(slanted.begin(),slanted.end(),[&](const Surface& e) {
                    return e.normal == d.normal && e.level == d.level; }) == slanted.end())
                slanted.push_back(d);
            continue;
        }
        if (d.axis < 5 || d.axis-5 == k) continue;
        const auto& c = d.circle;
        const Coord center = k == (d.axis-5+1)%3 ? c.x : c.z;
        const int side = detail::compare(x,center);
        if (!side) continue;
        const bool inner = side != to;
        bounds.push_back({d,inner ? -1 : 1});
        return inner ? center-to*c.r : center;
    }
    const auto size = Coord(std::llround(x.value()));
    if (detail::compare(x,size))
        throw Unsupported("end face off the µm grid");
    return size;
}

// A boss can start just below the edge. The slat stops at the bound of the visible side face. Project the
// operations on the far side onto the slat volume, in the same order as in the intermediate result. A surface
// perpendicular to the projection stays in place.
void covering(Model& m, std::size_t count, const Box& cell, int k, Coord level,
               int to, bool hollow, std::vector<Part>& pieces) {
    std::vector<Part> layers;
    for (std::size_t i = 0; i < count; ++i) {
        const auto& part = m.parts[i];
        if (layers.empty() && !part.fills) continue;
        Part low{part.fills,{}};
        bool touches = true;
        for (auto e : part.requirements) {
            const auto& support = m.surfaces[e.i];
            const auto& d = support.d;
            const int j = axis(d);
            if (j == k) {
                if (e.sign*(level-d.level) < 0 || (level == d.level && e.sign == to)) {
                    touches = false; break;
                }
            } else if (j >= 0) {
                if (e.sign > 0 ? cell.b[j] <= d.level : cell.a[j] >= d.level) {
                    touches = false; break;
                }
                if (cell.a[j] < d.level && d.level < cell.b[j]) low.requirements.push_back(e);
            } else if (d.axis == 5+k) {
                const int u = (k+1)%3, v = (k+2)%3;
                const auto& c = d.circle;
                if (cell.b[u] <= c.x-c.r || cell.a[u] >= c.x+c.r ||
                    cell.b[v] <= c.z-c.r || cell.a[v] >= c.z+c.r) {
                    if (e.sign < 0) { touches = false; break; }
                } else low.requirements.push_back(e);
            } else {
                // No perpendicular extrusion. The original surface already bounds the slat in the spatial
                // section.
                touches = false; break;
            }
        }
        if (!touches) continue;
        if (low.requirements.empty()) layers.clear();
        if (!layers.empty() || low.fills) layers.push_back(std::move(low));
    }
    if (layers.empty() || (hollow && layers.size() == 1 && layers.front().requirements.empty())) return;
    std::vector<Part> freeform;
    // Per condition cut off the outer strip. There the previous layer decides; in the remaining inner piece
    // this layer decides.
    for (auto i = layers.rbegin(); i != layers.rend() && !pieces.empty(); ++i) {
        std::vector<Part> rest;
        for (auto& piece : pieces) {
            // A following boss usually touches only one of the strips. Do not split empty strips further.
            Box free_cell = cell;
            auto limit = [&](Condition e) {
                const auto& d = m.surfaces[e.i].d;
                const int j = axis(d);
                if (j < 0) return true;
                if (e.sign > 0) free_cell.a[j] = std::max(free_cell.a[j],d.level);
                else free_cell.b[j] = std::min(free_cell.b[j],d.level);
                return free_cell.a[j] < free_cell.b[j];
            };
            if (!std::all_of(piece.requirements.begin(),piece.requirements.end(),limit)) continue;
            const auto perimeter = free_cell;
            if (!std::all_of(i->requirements.begin(),i->requirements.end(),limit)) {
                rest.push_back(std::move(piece));
                continue;
            }
            free_cell = perimeter;
            for (auto e : i->requirements) {
                const auto before = free_cell;
                limit(e);
                if (axis(m.surfaces[e.i].d) >= 0 && free_cell.a == before.a && free_cell.b == before.b) continue;
                auto& box = m.surfaces[e.i].box;
                box.a[k] = std::min(box.a[k],cell.a[k]);
                box.b[k] = std::max(box.b[k],cell.b[k]);
                rest.push_back(piece);
                rest.back().requirements.push_back({e.i,-e.sign});
                piece.requirements.push_back(e);
            }
            if (i->fills == hollow) freeform.push_back(std::move(piece));
        }
        pieces.swap(rest);
    }
    if (!hollow) for (auto& piece : pieces) freeform.push_back(std::move(piece));
    pieces.swap(freeform);
}

void make(Model& m, std::size_t count, const Operation& op, const Piece& s, const BRep& b) {
    const auto [direction,x,z,sx,sz,hollow] = s.angle;
    const int k = int(direction), u = k == 0 ? 1 : 0, v = k == 2 ? 1 : 2;
    std::vector<Bounding> bounds;
    std::vector<Surface> slanted_a, slanted_t;
    Coord a = ending(b,s.begin,s.a,k,1,bounds,slanted_a);
    Coord t = ending(b,s.end,s.b,k,-1,bounds,slanted_t);
    const Coord h = x+sx*op.radius, y = z+sz*op.radius;
    // If the edge ends on a slanted face (an earlier chamfer), the slat runs on until it is past that face over
    // its whole section: the fillet (or chamfer) is extended and cut off by the slanted face, as OCCT and
    // Parasolid finish a fillet at a slanted end face. The point of the face above a corner (cu, cv) of the
    // section: n_k q_k = level - n_u cu - n_v cv, exact, rounded outward to the µm grid.
    auto extend = [&](const std::vector<Surface>& faces, Coord bound, int to) {
        for (const auto& d : faces) for (Coord cu : {x,h}) for (Coord cv : {z,y}) {
            const BigInt numerator = BigInt(d.level)-BigInt(d.normal[u])*BigInt(cu)-BigInt(d.normal[v])*BigInt(cv);
            BigInt denominator(d.normal[k]), upper = numerator;
            if (denominator.sign() < 0) { denominator = -denominator; upper = -upper; }
            // to = 1: begin (lower), floor; to = -1: end (higher), ceiling.
            const BigInt q = to > 0 ? upper.part_floor(denominator) : -((-upper).part_floor(denominator));
            const Coord m = Coord(q.approximation());
            bound = to > 0 ? std::min(bound,m) : std::max(bound,m);
        }
        return bound;
    };
    a = extend(slanted_a,a,1);
    t = extend(slanted_t,t,-1);
    if (std::abs(h) > 1000000000 || std::abs(y) > 1000000000)
        throw Unsupported("slat outside the local range of 1 km");
    Box cell{};
    cell.a[k] = a; cell.b[k] = t;
    cell.a[u] = std::min(x,h); cell.b[u] = std::max(x,h);
    cell.a[v] = std::min(z,y); cell.b[v] = std::max(z,y);
    if (op.kind == OpKind::chamfer) {
        m.prism(k,{{x,z},{h,z},{x,y}},a,t,hollow != 0);
    } else {
        Point c{};
        c[u] = h; c[v] = y;
        m.box(cell,hollow != 0);
        m.parts.back().requirements.push_back(m.round(k,c,op.radius,1,cell));
    }
    for (const auto& g : bounds) {
        const int axis = g.d.axis-5;
        Point c{};
        c[(axis+1)%3] = g.d.circle.x; c[(axis+2)%3] = g.d.circle.z;
        m.parts.back().requirements.push_back(m.round(axis,c,g.d.circle.r,g.sign,cell));
    }
    std::vector<Part> pieces;
    pieces.push_back(std::move(m.parts.back()));
    m.parts.pop_back();
    covering(m,count,cell,u,x,int(sx),hollow != 0,pieces);
    covering(m,count,cell,v,z,int(sz),hollow != 0,pieces);
    for (auto& part : pieces) m.parts.push_back(std::move(part));
}
} // namespace

void choose(Model& m, const Operation& op, Id index, const BRep& b, const Names& names,
          std::vector<Ignored>& ignored) {
    if (op.radius <= 0 || op.radius > 1000000000 || (op.scale != 1 && op.scale != 1000))
        throw std::invalid_argument("invalid slat size or scale");
    std::vector<Point3> p;
    for (Id i = 0; i < b.points.size()+b.round.size()+b.exact.size(); ++i) p.push_back(point(b,i));
    auto flanks = edges(b,p);
    std::vector<Piece> chosen;
    std::vector<ProfileEdge> profile;
    if (op.choice == Choice::names) {
        for (Id i = 0; i < op.names.size(); ++i) {
            auto it = std::find(names.edges.begin(),names.edges.end(),op.names[i]);
            if (it == names.edges.end()) {
                ignored.push_back({index,i,"unknown edge name"});
                continue;
            }
            const Id nr = Id(it-names.edges.begin());
            const auto& r = b.edges[nr];
            auto j = std::find_if(flanks.begin(),flanks.end(),[&](const auto& s) {
                return (s.begin == r.a && s.end == r.b) || (s.begin == r.b && s.end == r.a);
            });
            if (j != flanks.end()) chosen.push_back(*j);
            else if (!profile_choice(b,p,nr,nullptr,profile))
                ignored.push_back({index,i,"not a straight corner edge"});
        }
    } else {
        orders(flanks); // Intermediate slices are not end faces.
        for (Id i = 0; i < op.edges.size(); ++i) {
            auto edge = op.edges[i];
            for (auto& q : edge) for (auto& x : q) {
                if (x < -1000000000*op.scale || x > 1000000000*op.scale)
                    throw Unsupported("choice point outside the local range of 1 km");
                x *= 1000/op.scale;
            }
            bool found = false;
            for (auto s : flanks) if (same_line(s,edge[0],edge[1])) {
                const auto k = s.angle[0];
                const auto [a,t] = std::minmax(edge[0][k],edge[1][k]);
                if (a == t) continue;
                if (!end_point(s.a,a,1)) {
                    Surd x(a,0,0,1000);
                    if (compare(x,s.a) < 0) continue;
                    s.a = std::move(x); s.begin = none;
                }
                if (!end_point(s.b,t,-1)) {
                    Surd x(t,0,0,1000);
                    if (compare(x,s.b) > 0) continue;
                    s.b = std::move(x); s.end = none;
                }
                if (compare(s.a,s.b) >= 0) continue;
                chosen.push_back(s);
                found = true;
            }
            if (!found && !b.exact.empty())
                for (Id j = 0; j < b.edges.size(); ++j)
                    if (profile_choice(b,p,j,&edge,profile)) { found = true; break; }
            if (!found) ignored.push_back({index,i,"not a straight corner edge"});
        }
    }
    orders(chosen);
    // Where three chosen edges meet in one vertex, the slat construction gives a miter. A CAD chamfer (OCCT,
    // Parasolid) makes a corner face there through the three intersection points of the chamfer lines on the
    // faces: e·(x − V) = 2d, with e the direction from the vertex into the corner cube. A spherical corner goes
    // through build_operation. A slat cannot represent it.
    struct Node { int n = 0; Point e{}, v{}; bool hollow = false, mixed = false; };
    std::map<Id,Node> knots;
    for (const auto& s : chosen) {
        const int k = int(s.angle[0]), u = k == 0 ? 1 : 0, w = k == 2 ? 1 : 2;
        for (int z = 0; z < 2; ++z) {
            const Id nr = z ? s.end : s.begin;
            if (nr == none) continue;
            auto& h = knots[nr];
            const bool hollow = s.angle[5] != 0;
            if (h.n && h.hollow != hollow) h.mixed = true;
            h.hollow = hollow;
            auto set = [&](int axis, Coord r) {
                if (h.e[axis] && h.e[axis] != r) h.mixed = true;
                h.e[axis] = r;
            };
            set(u,s.angle[3]);
            set(w,s.angle[4]);
            set(k,z ? -1 : 1);   // the edge runs from the vertex into the corner cube
            h.v[u] = s.angle[1];
            h.v[w] = s.angle[2];
            ++h.n;
        }
    }
    std::vector<std::pair<Id,Node>> angles;
    for (auto& [nr,h] : knots) {
        if (h.n < 3) continue;
        if (op.kind != OpKind::chamfer) throw Unsupported("three chosen edges in one corner");
        if (h.n != 3 || h.mixed) throw Unsupported("mixed corner of three chosen edges");
        Id degree = 0;
        for (const auto& r : b.edges) degree += (r.a == nr) + (r.b == nr);
        if (degree != 3) throw Unsupported("corner with more than three edges");
        // The level along each axis follows from the vertex itself.
        for (int k = 0; k < 3; ++k) {
            const auto& x = p[nr][k];
            const Coord m0 = Coord(std::llround(x.low));
            if (compare(x,m0)) throw Unsupported("corner off the µm grid");
            h.v[k] = m0;
        }
        angles.emplace_back(nr,h);
    }
    const auto count = m.parts.size();
    for (const auto& s : chosen) make(m,count,op,s,b);
    for (const auto& s : profile) profile_piece(m,op,b,s);
    for (const auto& [nr,h] : angles) {
        Box cube{};
        for (int k = 0; k < 3; ++k) {
            const Coord a = h.v[k], t = h.v[k]+h.e[k]*op.radius;
            cube.a[k] = std::min(a,t);
            cube.b[k] = std::max(a,t);
        }
        m.box(cube,h.hollow);
        Point q = h.v;
        q[0] += 2*op.radius*h.e[0];
        m.parts.back().requirements.push_back(m.face(h.e,q,-1,cube));
    }
}
} // namespace wkern::mold
