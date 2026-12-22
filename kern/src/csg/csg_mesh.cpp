// Mesh of the mold: triangulate faces and circular laterals with shared edge samples.
#include "core/types.h"
#include "core/mesh_settings.h"

#include <algorithm>
#include <cmath>
#include <map>
#include <utility>
#include "core/libm.h"

namespace wkern {
namespace {

using Sample = std::array<double,3>;
using Row = std::vector<Id>;
using Branch = std::array<Coord,4>;
struct Crossing : std::logic_error { using std::logic_error::logic_error; };

// Exact fallback on the binary mesh coordinates.
int rotate(double ax, double ay, double bx, double by, double cx, double cy) {
    if ((ax == bx && ax == cx) || (ay == by && ay == cy)) return 0;
    const double l = (bx-ax)*(cy-ay), r = (by-ay)*(cx-ax);
    if (std::abs(l-r) > (std::abs(l)+std::abs(r))*0x1p-49) return l > r ? 1 : -1;
    const double number[]{ax,ay,bx,by,cx,cy};
    int exp[6], smallest = 0;
    Coord mantissa[6];
    for (int i = 0; i < 6; ++i) {
        mantissa[i] = Coord(std::ldexp(std::frexp(number[i],exp+i),53));
        smallest = std::min(smallest,exp[i]);
    }
    auto g = [&](int i) { return BigInt(mantissa[i]).shift(exp[i]-smallest); };
    auto x = g(0), y = g(1);
    return ((g(2)-x)*(g(5)-y) - (g(3)-y)*(g(4)-x)).sign();
}

// Between two active edges a chain of triangles still to be filled remains.
class FaceMesh {
    struct Flank { Id a, b; bool forward; };
    struct Strip { Flank low, high; Row chain; };
    Mesh& mesh;
    const std::vector<Sample>& p;
    int u, v;
    std::vector<Flank> events;
    std::vector<Strip> active;

    bool before(Id a, Id b) const {
        return p[a][u] != p[b][u] ? p[a][u] < p[b][u] : p[a][v] < p[b][v];
    }
    bool equal(Id a, Id b) const { return p[a][u] == p[b][u] && p[a][v] == p[b][v]; }
    int side(Id a, Id b, Id c) const {
        return rotate(p[a][u],p[a][v],p[b][u],p[b][v],p[c][u],p[c][v]);
    }

    void lower(Row& row, Id point) {
        std::size_t i = 0;
        while (i+1 < row.size() && side(row[i],point,row[i+1]) > 0) {
            mesh.triangles.push_back({row[i],point,row[i+1]});
            ++i;
        }
        if (!i) row.insert(row.begin(),point);
        else {
            row.erase(row.begin(),row.begin() + (i-1));
            row.front() = point;
        }
    }

    void upper(Row& row, Id point) {
        while (row.size() > 1 && side(row[row.size()-2],point,row.back()) > 0) {
            mesh.triangles.push_back({row[row.size()-2],point,row.back()});
            row.pop_back();
        }
        row.push_back(point);
    }

    // Handle all edges at one place together, also at a touching hole.
    void step(Id point, const Flank* start, std::size_t count) {
        std::size_t low = 0, high = 0;
        int previous = 1;
        for (const auto& s : active) {
            for (const Flank& k : {s.low,s.high}) {
                const int t = equal(point,k.b) ? 0 : side(k.a,k.b,point);
                if (t > previous || (!t && !equal(point,k.b)))
                    throw Crossing("crossing chords on a face");
                previous = t;
                low += t > 0;
                high += t >= 0;
            }
        }
        const auto i = low/2, end = (high+1)/2;
        const bool l = low%2 != 0, h = high%2 != 0;
        for (std::size_t k = 0; k < count; ++k)
            if (start[k].forward != ((low+k)%2 == 0))
                throw Crossing("wrong edge sense in mesh strip");
        if ((high+low+count)%2) throw Crossing("odd number of edges on face");
        Strip left{}, right{};
        if (l && low == high) {
            // Connect the new hole to the rightmost earlier vertex.
            left = std::move(active[i]);
            auto& row = left.chain;
            auto k = std::max_element(row.begin(),row.end(),[&](Id a, Id b){ return before(a,b); });
            right.high = left.high;
            right.chain.assign(k,row.end());
            row.erase(k+1,row.end());
            upper(row,start->a);
            lower(right.chain,start[count-1].a);
        } else {
            for (auto k = i+l; k < high/2; ++k) {
                auto& s = active[k];
                lower(s.chain,s.low.b);
                if (s.chain.size() != 2 || s.low.b != s.high.b)
                    throw Crossing("open end of mesh strip");
            }
            if (l) {
                left = std::move(active[i]);
                upper(left.chain,left.high.b);
            }
            if (h) {
                right = std::move(active[high/2]);
                lower(right.chain,right.low.b);
            }
        }
        const auto created = (l+h+count)/2;
        if (end-i > created) active.erase(active.begin()+(i+created),active.begin()+end);
        if (end-i < created) active.insert(active.begin()+end,created-(end-i),Strip{});
        if (l && h && !count) {
            if (left.chain.back() != right.chain.front()) throw Crossing("interrupted face strip");
            left.chain.insert(left.chain.end(),right.chain.begin()+1,right.chain.end());
            left.high = right.high;
            active[i] = std::move(left);
            return;
        }
        auto k = i;
        if (l) {
            if (start->a != left.chain.back()) throw Crossing("interrupted upper edge");
            left.high = *start;
            active[k++] = std::move(left);
        }
        for (std::size_t j = l; j+1 < count; j += 2) {
            if (start[j].a != start[j+1].a) throw Crossing("open start of mesh strip");
            active[k++] = {start[j],start[j+1],{start[j].a}};
        }
        if (h) {
            if (start[count-1].a != right.chain.front()) throw Crossing("interrupted lower edge");
            right.low = start[count-1];
            active[k] = std::move(right);
        }
    }

public:
    FaceMesh(Mesh& n, const Face& face) : mesh(n), p(n.samples) {
        const auto& normal = face.surface.normal;
        int axis = 0;
        for (int i = 1; i < 3; ++i)
            if (std::abs(double(normal[i])) > std::abs(double(normal[axis]))) axis = i;
        u = (axis+1)%3;
        v = (axis+2)%3;
        if ((normal[axis] < 0) != (face.sense < 0)) std::swap(u,v);
    }
    void flank(Id a, Id b) {
        if (equal(a,b)) throw Crossing("vanished mesh edge");
        const bool forward = before(a,b);
        if (!forward) std::swap(a,b);
        events.push_back({a,b,forward});
        events.push_back({b,none,false});
    }
    void cover() {
        auto& row = events;
        std::stable_sort(row.begin(),row.end(),[&](const Flank& a, const Flank& b) {
            if (!equal(a.a,b.a)) return before(a.a,b.a);
            if (a.b == none || b.b == none) return a.b < b.b;
            if (const int t = side(a.a,a.b,b.b)) return t > 0;
            // On a tangent edge the lowest strip closes first.
            return a.forward < b.forward;
        });
        for (std::size_t i = 0, j; i < row.size(); i = j) {
            j = i;
            while (j < row.size() && equal(row[i].a,row[j].a)) ++j;
            auto k = j;
            while (k > i && row[k-1].b == none) --k;
            step(row[i].a,&row[i],k-i);
        }
        if (!active.empty()) throw Crossing("unfinished face mesh");
    }
};

struct CircleMesh;
struct Trace {
    Row points;
    Id column = none; // Arcs always with increasing angle.
    const CircleMesh* second = nullptr;
    bool times = false;
};

struct CircleMesh {
    struct Column { double angle, x, z; int swap_ends = 0; };
    std::vector<Column> slices;
    int axis, u, v;
    Circle c;
    double stretch = 1;
    int over_seam = 0;
    bool coupled = false;

    CircleMesh(int a, Circle circle) : axis(a), u((a+1)%3), v((a+2)%3), c(circle) {}

    double angle(const Sample& p) const {
        return dmath::atan2(p[v]-double(c.z),p[u]-double(c.x));
    }

    void add(const Sample& p, int swap_ends = 0) {
        slices.push_back({angle(p),p[u],p[v],swap_ends});
    }

    void arc(const Sample& a, const Sample& b, const Point& n) {
        add(a,1);
        add(b,-1);
        over_seam += angle(a) > angle(b);
        // Largest stretch when projecting along the axis onto the section plane.
        if (!n[axis]) throw std::logic_error("arc without a transverse plane");
        stretch = std::max(stretch,dmath::hypot(double(n[u]),double(n[v]),double(n[axis]))/std::abs(double(n[axis])));
    }

    void divide(unsigned refinement) {
        std::stable_sort(slices.begin(),slices.end(),[](auto& a, auto& b){ return a.angle < b.angle; });
        std::vector<Column> row;
        const double r = double(c.r);
        int count = over_seam;
        for (std::size_t i = 0; i < slices.size(); ++i) {
            row.push_back(slices[i]);
            count += slices[i].swap_ends;
            while (i+1 < slices.size() && slices[i+1].x == slices[i].x && slices[i+1].z == slices[i].z)
                count += slices[++i].swap_ends;
            if (!count) continue;
            const auto begin = slices[i].angle;
            const auto ending = i+1 < slices.size() ? slices[i+1].angle : slices[0].angle + 6.283185307179586;
            if (!(begin < ending)) throw std::logic_error("coinciding angles in mesh");
            const auto step = ending-begin;
            // r · stretch · step² / 8 ≤ 800 µm. At least two chords per lens.
            const double n = std::max(detail::mesh_minimum(2.,std::max(2.,std::ceil(10*step))),
                                      std::ceil(step*std::sqrt(r*stretch)/80))*refinement;
            if (n >= none) throw std::overflow_error("too many angle columns");
            for (Id j = 1; j < Id(n); ++j) {
                const double a = begin + step*j/n;
                row.push_back({a,double(c.x)+r*dmath::cos(a),double(c.z)+r*dmath::sin(a)});
            }
        }
        slices.swap(row);
    }

    Id column(const Sample& p) const {
        const auto i = std::lower_bound(slices.begin(),slices.end(),angle(p),
            [](const Column& k, double a){ return k.angle < a; });
        if (i == slices.end() || i->x != p[u] || i->z != p[v])
            throw std::logic_error("unknown profile vertex in mesh");
        return Id(i-slices.begin());
    }
    Id next(Id i) const { return i+1 < slices.size() ? i+1 : 0; }
    Id previous(Id i) const { return i ? i-1 : Id(slices.size()-1); }

    void sample_mesh(Trace& trace, const Edge& edge, Mesh& mesh) const {
        Id a = edge.a, b = edge.b;
        if (edge.curve.sense < 0) std::swap(a,b);
        auto& row = trace.points;
        const auto& d = edge.curve.face;
        trace.column = column(mesh.samples[a]);
        const Id end = column(mesh.samples[b]);
        if (end == trace.column) throw std::logic_error("arc vanishes in the mesh");
        const auto* t = trace.second;
        Id j = t ? t->column(mesh.samples[a]) : none;
        row.push_back(a);
        for (Id i = next(trace.column); i != end; i = next(i)) {
            Sample p;
            p[u] = slices[i].x;
            p[v] = slices[i].z;
            if (t) {
                j = trace.times ? t->previous(j) : t->next(j);
                const auto& s = t->slices[j];
                const int k = 3-axis-t->axis;
                if (p[k] != (t->u == k ? s.x : s.z)) throw std::logic_error("different seam levels");
                p[axis] = t->u == axis ? s.x : s.z;
            } else {
                p[axis] = (double(d.level)-double(d.normal[u])*p[u]-double(d.normal[v])*p[v])/double(d.normal[axis]);
            }
            row.push_back(Id(mesh.samples.size()));
            mesh.samples.push_back(p);
        }
        row.push_back(b);
        const double e = 1000/stretch, r = double(c.r);
        for (std::size_t i = 1; i < row.size(); ++i) {
            const auto& x = mesh.samples[row[i-1]];
            const auto& y = mesh.samples[row[i]];
            const double du = x[u]-y[u], dv = x[v]-y[v];
            if (r > e && du*du+dv*dv > 4*e*(2*r-e))
                throw Crossing("chord error larger than 1 mm");
        }
    }
};

// A seam swaps two coordinates, possibly with a sign change. Mirror all vertex angles from the first octant, so
// that three rolls also share the same columns, including the triple intersection at 45 degrees.
void corner_rolls(const std::vector<CircleMesh*>& roll, unsigned refinement) {
    const double r = double(roll.front()->c.r), diagonal = r/std::sqrt(2.);
    double stretch = 1;
    // Only in the double mesh can subtractions of different centers differ in a few last bits. Keep every input
    // vertex.
    const double step = 0.000001;
    auto key = [&](double h){ return std::llround(h/step); };
    std::map<Coord,double> levels{{0,0},{key(diagonal),diagonal}};
    for (auto t : roll) {
        stretch = std::max(stretch,t->stretch);
        for (const auto& k : t->slices) {
            double h = std::min(std::abs(k.x-double(t->c.x)),std::abs(k.z-double(t->c.z)));
            levels.emplace(key(h),h);
        }
    }
    std::vector<std::pair<double,double>> row;
    double previous = 0;
    for (auto [nr,h] : levels) {
        const double a = dmath::asin(h/r);
        if (!row.empty()) {
            const double n = std::max(detail::mesh_minimum(2.,std::max(2.,std::ceil(10*(a-previous)))),
                                      std::ceil((a-previous)*std::sqrt(r*stretch)/80))*refinement;
            if (n >= none) throw std::overflow_error("too many angle columns");
            for (Id i = 1; i < Id(n); ++i) {
                const double b = previous+(a-previous)*i/n;
                row.push_back({r*dmath::sin(b),r*dmath::cos(b)});
            }
        }
        row.push_back({h,h == diagonal ? h : std::sqrt((r-h)*(r+h))});
        previous = a;
    }
    for (auto t : roll) {
        const double x = double(t->c.x), z = double(t->c.z);
        std::map<std::pair<Coord,Coord>,CircleMesh::Column> fixed;
        for (const auto& k : t->slices)
            fixed[{key(k.x-x),key(k.z-z)}] = k;
        t->slices.clear();
        for (auto [h,l] : row) for (int s : {-1,1}) for (int j : {-1,1}) {
            if (!h && s < 0) continue;
            for (int swap_ends = 0; swap_ends <= int(h != l); ++swap_ends) {
                const double u = swap_ends ? j*l : s*h, v = swap_ends ? s*h : j*l;
                const auto it = fixed.find({key(u),key(v)});
                if (it != fixed.end()) t->slices.push_back(it->second);
                else {
                    Sample p{};
                    p[t->u] = x+u; p[t->v] = z+v;
                    t->add(p);
                }
            }
        }
        std::stable_sort(t->slices.begin(),t->slices.end(),[](auto& a, auto& b){ return a.angle < b.angle; });
    }
}

// Fill the lateral between consecutive angle columns.
class LateralMesh {
    struct LocalEdge { Id a, b; int sense; };
    struct Node { Id point; int sense; };
    struct Column { std::vector<LocalEdge> edges; std::vector<Node> knots; };
    Mesh& mesh;
    const CircleMesh& circle;
    std::vector<Column> columns;
    Row left, right;

    double height(Id a) const { return mesh.samples[a][circle.axis]; }
    void between(Row& row, const Column& k, Id a, Id b, int sense) const {
        row.clear();
        row.push_back(a);
        if (a == b) return;
        if (!(height(a) < height(b))) throw Crossing("crossed lateral edges");
        for (auto i = k.knots.begin(); i != k.knots.end();) {
            const double z = height(i->point);
            Id point = i->point;
            do {
                if (i->sense == sense) point = i->point;
                ++i;
            } while (i != k.knots.end() && height(i->point) == z);
            if (z > height(a) && z < height(b)) row.push_back(point);
        }
        row.push_back(b);
    }

    void fill(Id k, LocalEdge l, LocalEdge h) {
        if (l.sense == h.sense) throw Crossing("same direction on lateral strip");
        between(left,columns[k],l.a,h.a,-l.sense);
        between(right,columns[circle.next(k)],l.b,h.b,l.sense);
        std::size_t i = 0, j = 0;
        while (i+1 < left.size() || j+1 < right.size()) {
            Id a = left[i], b = right[j];
            const bool to_left = j+1 == right.size() ||
                (i+1 < left.size() && std::abs(height(left[i+1])-height(b)) <
                                      std::abs(height(right[j+1])-height(a)));
            Id c = to_left ? left[++i] : right[++j];
            if (l.sense < 0) std::swap(a,b);
            mesh.triangles.push_back({a,b,c});
        }
    }
public:
    LateralMesh(Mesh& n, const CircleMesh& c) : mesh(n), circle(c), columns(c.slices.size()) {}

    void add(const Trace& trace, Id begin) {
        const auto& row = trace.points;
        Id k = trace.column;
        const bool second = trace.second == &circle;
        const bool times = second && trace.times;
        auto point = [&](std::size_t i){ return row[times ? row.size()-1-i : i]; };
        const int sense = begin == point(0) ? 1 : -1;
        if (k == none) {
            auto& knots = columns[circle.column(mesh.samples[begin])].knots;
            int direction = height(row.front()) < height(row.back()) ? sense : -sense;
            for (Id i : row) knots.push_back({i,direction});
        } else {
            if (second) k = circle.column(mesh.samples[point(0)]);
            columns[k].knots.push_back({point(0),0});
            for (std::size_t j = 1; j < row.size(); ++j) {
                columns[k].edges.push_back({point(j-1),point(j),sense});
                k = circle.next(k);
                columns[k].knots.push_back({point(j),0});
            }
        }
    }
    void cover() {
        for (auto& k : columns)
            std::stable_sort(k.knots.begin(),k.knots.end(),[&](Node a, Node b){
                return height(a.point) < height(b.point);
            });
        for (Id i = 0; i < columns.size(); ++i) {
            auto& row = columns[i].edges;
            std::stable_sort(row.begin(),row.end(),[&](LocalEdge a, LocalEdge b) {
                return height(a.a) != height(b.a) ? height(a.a) < height(b.a) : height(a.b) < height(b.b);
            });
            if (row.size()%2) throw Crossing("odd number of lateral edges");
            for (std::size_t j = 0; j < row.size(); j += 2) fill(i,row[j],row[j+1]);
        }
    }
};

Branch key(int axis, Circle c) { return {axis,c.x,c.z,c.r}; }

template<class F>
void along(const BRep& bound, const Face& face, F f) {
    for (Id l : face.loops) {
        const Id start = bound.loops[l].begin;
        Id i = start;
        do {
            const auto& h = bound.half_edges[i];
            f(h);
            i = h.next;
        } while (i != start);
    }
}

Mesh build_mesh(const BRep& bound, unsigned refinement, std::vector<std::size_t>* ends, Coord unit) {
    Mesh mesh;
    mesh.samples.reserve(bound.exact.size());
    for (auto& p : bound.exact)
        mesh.samples.push_back({p[0].value(),p[1].value(),p[2].value()});
    std::map<Branch,CircleMesh> circles;
    std::vector<Trace> traces(bound.edges.size());
    for (Id nr = 0; nr < bound.edges.size(); ++nr) {
        const auto& r = bound.edges[nr];
        const auto& k = r.curve;
        if (k.axis < 5) continue;
        auto i = circles.try_emplace(key(k.axis,k.circle),k.axis-5,k.circle).first;
        const auto a = k.sense > 0 ? r.a : r.b, b = k.sense > 0 ? r.b : r.a;
        i->second.arc(mesh.samples[a],mesh.samples[b],k.face.normal);
        for (Id h : {r.forward,r.back}) {
            const auto l = bound.half_edges[h].loop;
            const auto& d = bound.faces[bound.loops[l].face].surface;
            if (d.axis < 5 || d.axis == k.axis) continue;
            if (d.circle.r != k.circle.r)
                throw Unsupported("unequal corner rolls");
            const auto opposite = mold_arc(k,d);
            auto& t = circles.try_emplace(key(d.axis,d.circle),d.axis-5,d.circle).first->second;
            t.coupled = i->second.coupled = true;
            traces[nr].second = &t;
            traces[nr].times = k.sense != opposite.sense;
            t.arc(mesh.samples[opposite.sense > 0 ? r.a : r.b],mesh.samples[opposite.sense > 0 ? r.b : r.a],k.face.normal);
        }
    }
    for (const auto& face : bound.faces) {
        const auto& d = face.surface;
        if (d.axis < 5) continue;
        auto& c = circles.at(key(d.axis,d.circle));
        along(bound,face,[&](const HalfEdge& h) {
            if (bound.edges[h.edge].curve.axis < 5) c.add(mesh.samples[h.begin]);
        });
    }
    std::map<Coord,std::vector<CircleMesh*>> roll;
    for (auto& item : circles) {
        auto& t = item.second;
        // Projection stretch in µm per local grid step, for the chord error.
        if (unit != 1) t.stretch /= double(unit);
        if (!t.coupled) t.divide(refinement);
        else roll[t.c.r].push_back(&t);
    }
    for (const auto& item : roll) corner_rolls(item.second,refinement);
    for (Id i = 0; i < bound.edges.size(); ++i) {
        const auto& r = bound.edges[i];
        const auto& k = r.curve;
        if (k.axis >= 5) {
            circles.at(key(k.axis,k.circle)).sample_mesh(traces[i],r,mesh);
        } else {
            auto& row = traces[i].points;
            row.push_back(r.a);
            if (bound.place) {
                // Tell double edges apart at a contact.
                Sample p;
                for (int j = 0; j < 3; ++j) p[j] = (mesh.samples[r.a][j]+mesh.samples[r.b][j])/2;
                row.push_back(Id(mesh.samples.size()));
                mesh.samples.push_back(p);
            }
            row.push_back(r.b);
        }
    }
    mesh.triangles.reserve(2*mesh.samples.size());
    if (ends) ends->clear();
    for (const auto& face : bound.faces) {
        const auto& d = face.surface;
        if (d.axis >= 5) {
            LateralMesh strips(mesh,circles.at(key(d.axis,d.circle)));
            along(bound,face,[&](const HalfEdge& h){ strips.add(traces[h.edge],h.begin); });
            strips.cover();
        } else {
            FaceMesh covering(mesh,face);
            along(bound,face,[&](const HalfEdge& h) {
                const auto& row = traces[h.edge].points;
                for (std::size_t j = 1; j < row.size(); ++j) {
                    if (row.front() == h.begin) covering.flank(row[j-1],row[j]);
                    else covering.flank(row[j],row[j-1]);
                }
            });
            covering.cover();
        }
        if (ends) ends->push_back(mesh.triangles.size());
    }
    return mesh;
}

Mesh attempt_mesh(const BRep& bound, std::vector<std::size_t>* ends, Coord unit) {
    for (unsigned n = 1;; n *= 2) {
        try {
            return build_mesh(bound,n,ends,unit);
        } catch (const Crossing&) {
            // At narrow gaps coarse chords can still intersect each other.
            if (n >= 16) throw;
        }
    }
}
} // namespace

namespace detail {
// Free surfaces also give an oriented polygon set in a local chart. Use the same sweep with exact signs on the
// projected doubles.
void chart_mesh(Mesh& chart, const std::vector<std::array<Id,2>>& flanks) {
    Face face{};
    face.surface.normal[2] = face.sense = 1;
    FaceMesh covering(chart,face);
    try {
        for (auto k : flanks) covering.flank(k[0], k[1]);
        covering.cover();
    } catch (const Crossing& e) {
        throw std::runtime_error(e.what());
    }
}

Mesh follow_mold_mesh(const BRep& bound, std::vector<std::size_t>* ends) {
    return attempt_mesh(bound,ends,1);
}
} // namespace detail

Mesh mold_mesh(const BRep& bound) {
    return detail::follow_mold_mesh(bound,nullptr);
}

Mesh mold_mesh(const BRep& bound, Coord unit) {
    if (unit <= 0) throw std::invalid_argument("invalid mesh unit");
    return attempt_mesh(bound,nullptr,unit);
}

} // namespace wkern
