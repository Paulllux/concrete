// STL: round the mesh to binary32, repair degenerate triangles, check and write binary.
#include "core/name.h"
#include "topology/stl.h"
#include "core/mesh_settings.h"
#include <algorithm>
#include <charconv>
#include <cmath>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <limits>
#include <iterator>
#include <numeric>
#include <set>
#include "core/libm.h"

namespace wkern {
namespace {

using Vec = std::array<double,3>;

Vec difference(Vec a, Vec b) {
    return {a[0]-b[0], a[1]-b[1], a[2]-b[2]};
}

Vec normal(Vec a, Vec b, Vec c) {
    b = difference(b,a);
    c = difference(c,a);
    return {b[1]*c[2]-b[2]*c[1], b[2]*c[0]-b[0]*c[2], b[0]*c[1]-b[1]*c[0]};
}

double dot(Vec a, Vec b) {
    return a[0]*b[0] + a[1]*b[1] + a[2]*b[2];
}

std::uint32_t bits(float f) {
    static_assert(sizeof(float) == 4 && std::numeric_limits<float>::is_iec559);
    std::uint32_t u;
    std::memcpy(&u, &f, sizeof u);
    return u;
}

void word(char* s, std::uint32_t x) {
    for (int i = 0; i < 4; ++i) s[i] = char((x >> (8*i)) & 255);
}

void vector3(char* s, Vec p) {
    for (int i = 0; i < 3; ++i) word(s+4*i,bits(float(p[i])));
}

// The mesh is sound, but parts of it are thinner than rounding to binary32 keeps apart. Flipped: a triangle turned over by it.
struct Precision : Unsupported { using Unsupported::Unsupported; };
struct Flipped : Precision { using Precision::Precision; };

// If the source is otherwise closed, remove only triangles of which a complete side has length zero after
// rounding. A node may merge only with a directly connected, exactly equal neighbor.
std::vector<Id> zero_sides(Mesh& stl) {
    auto& p = stl.samples;
    std::vector<Id> group(p.size());
    std::iota(group.begin(),group.end(),Id(0));
    auto find = [&](Id a) {
        while (group[a] != a) a = group[a];
        return a;
    };
    for (auto t : stl.triangles) for (int j = 0; j < 3; ++j) {
        Id a = t[j], b = t[(j+1)%3];
        if (p[a] == p[b]) {
            a = find(a); b = find(b);
            group[std::max(a,b)] = std::min(a,b);
        }
    }
    Id count = 0;
    for (Id j = 0; j < p.size(); ++j) {
        if (group[j] != j) group[j] = group[group[j]];
        else {
            p[count] = p[j];
            group[j] = count++;
        }
    }
    p.resize(count);
    auto& d = stl.triangles;
    std::vector<Id> source;
    for (Id j = 0; j < d.size(); ++j) {
        auto t = d[j];
        for (auto& i : t) i = group[i];
        if (t[0] == t[1] || t[1] == t[2] || t[2] == t[0]) continue;
        d[source.size()] = t;
        source.push_back(j);
    }
    d.resize(source.size());
    return source;
}

// A needle (a point almost on the opposite side, such as between two touch points) that falls on a straight
// line or flips at STL precision: flip its long side with the neighboring triangle across it. Only when
// zero_sides does not suffice; the new triangles take the source of the neighbor (a real normal).
template<class F> void flip_needles(Mesh& stl, std::vector<Id>& source, const F& source_normal) {
    const auto& p = stl.samples;
    auto& d = stl.triangles;
    if (source.empty()) {
        source.resize(d.size());
        std::iota(source.begin(), source.end(), Id(0));
    }
    for (Id j = 0; j < d.size(); ++j) {
        const auto t = d[j];
        if (dot(normal(p[t[0]],p[t[1]],p[t[2]]),source_normal(source[j])) > 0) continue;
        int m = 0;
        double long_len = -1;
        for (int k = 0; k < 3; ++k) {
            const auto e = difference(p[t[(k+1)%3]],p[t[k]]);
            const double l = dot(e,e);
            if (l > long_len) { long_len = l; m = k; }
        }
        const Id z = t[m], x = t[(m+1)%3], y = t[(m+2)%3];
        for (Id i = 0; i < d.size(); ++i) {
            const auto u = d[i];
            int k = 0;
            while (k < 3 && !(u[k] == x && u[(k+1)%3] == z)) ++k;
            if (i == j || k == 3) continue;
            const Id w = u[(k+2)%3];
            d[j] = {x, y, w};
            d[i] = {y, z, w};
            source[j] = source[i];
            break;
        }
    }
}

// A point contact can have two independent fans. They are checked separately with closed(). After merging
// identical STL points no directed side may occur twice.
void check_contacts(const Mesh& stl) {
    const auto& p = stl.samples;
    // The hash only chooses the first bucket. On a collision compare the three rounded coordinates, with the
    // same key for ±0.
    std::size_t n=1;
    while (n<2*p.size()) n*=2;
    std::vector<Id> table(n,none);
    std::vector<Id> name;
    for (Id b=0; b<p.size(); ++b) {
        std::uint64_t h=0;
        for (double x:p[b]) h=(h^(x==0 ? 0u:bits(float(x))))*0x9e3779b97f4a7c15ULL;
        std::size_t j=(h^(h>>32))&(n-1);
        while (table[j]!=none && p[table[j]]!=p[b]) j=(j+1)&(n-1);
        if (table[j]==none) {
            table[j]=b;
            continue;
        }
        if (name.empty()) {
            name.resize(p.size());
            std::iota(name.begin(), name.end(), Id(0));
        }
        name[b] = table[j];
    }
    if (name.empty()) return;
    std::vector<std::uint64_t> flanks;
    flanks.reserve(stl.triangles.size()*3);
    for (const auto& t : stl.triangles)
        for (int j = 0; j < 3; ++j)
            flanks.push_back((std::uint64_t(name[t[j]]) << 32) | name[t[(j+1)%3]]);
    std::stable_sort(flanks.begin(),flanks.end());
    if (std::adjacent_find(flanks.begin(),flanks.end()) != flanks.end())
        throw Precision("coincident sides at STL precision");
}


// A triangle that flips only after rounding to binary32 lies in a strip narrower than the rounding (the tip of
// a spike, two edge samples close together). Then collapse a side in the source mesh (its two nodes to their
// middle), provided the mesh stays a closed manifold (the two nodes have exactly the two opposite nodes as
// common neighbors).
struct Contraction {
    Mesh& mesh;
    std::vector<std::vector<Id>> at;  // the live triangles per node
    std::vector<char> away;
    bool ever = false;
    explicit Contraction(Mesh& n) : mesh(n), at(n.samples.size()), away(n.triangles.size(), 0) {
        for (Id j = 0; j < n.triangles.size(); ++j) for (Id i : n.triangles[j]) at[i].push_back(j);
    }
    std::vector<Id> neighbors(Id a) const {
        std::vector<Id> b;
        for (Id j : at[a]) for (Id i : mesh.triangles[j]) if (i != a) b.push_back(i);
        std::stable_sort(b.begin(), b.end());
        b.erase(std::unique(b.begin(), b.end()), b.end());
        return b;
    }
    bool may(Id a, Id b) const {
        const auto ba = neighbors(a), bb = neighbors(b);
        std::vector<Id> together;
        std::set_intersection(ba.begin(), ba.end(), bb.begin(), bb.end(), std::back_inserter(together));
        int shared = 0;
        for (Id j : at[a]) {
            const auto& t = mesh.triangles[j];
            if (t[0] == b || t[1] == b || t[2] == b) ++shared;
        }
        return together.size() == 2 && shared == 2;
    }
    // b merges into a, both to their middle; the two triangles with side ab disappear.
    void pull(Id a, Id b) {
        auto& p = mesh.samples;
        for (int i = 0; i < 3; ++i) p[a][i] = (p[a][i] + p[b][i]) / 2;
        auto fetch = [&](Id v, Id j) { auto& l = at[v]; l.erase(std::find(l.begin(), l.end(), j)); };
        for (Id j : std::vector<Id>(at[b])) {
            auto& t = mesh.triangles[j];
            if (t[0] == a || t[1] == a || t[2] == a) {
                away[j] = 1;
                for (Id i : t) fetch(i, j);
            } else {
                for (auto& i : t) if (i == b) i = a;
                fetch(b, j);
                at[a].push_back(j);
            }
        }
        ever = true;
    }
    // Remove dropped triangles and unused nodes (the order stays).
    void close() {
        auto& p = mesh.samples;
        auto& d = mesh.triangles;
        std::vector<std::array<Id,3>> stays;
        for (Id j = 0; j < d.size(); ++j) if (!away[j]) stays.push_back(d[j]);
        d.swap(stays);
        std::vector<Id> created(p.size(), none);
        Id count = 0;
        for (const auto& t : d) for (Id i : t) if (created[i] == none) created[i] = 0;
        for (Id i = 0; i < p.size(); ++i) if (created[i] != none) { created[i] = count; p[count++] = p[i]; }
        p.resize(count);
        for (auto& t : d) for (auto& i : t) i = created[i];
    }
};
struct Flank {
    double l; Id a, b;
    bool operator<(const Flank& y) const { return l < y.l || (l == y.l && (a < y.a || (a == y.a && b < y.b))); }
};
double length(Vec a, Vec b) { const auto e = difference(a, b); return std::sqrt(dot(e, e)); }

// Every side shorter than eight float steps, the shortest first (then by nodes). After each collapse the list
// of short sides is updated only around the two nodes: rebuilding it for the whole mesh is quadratic in the
// number of collapses. The choices are the same.
bool together_short(const Mesh& source, Mesh& out) {
    if (source.samples.empty()) return false;
    out = source;
    auto& p = out.samples;
    auto& d = out.triangles;
    double largest = 0;
    for (const auto& q : p) for (double x : q) largest = std::max(largest, std::abs(x));
    const double eps = 8 * std::ldexp(1.0, -24) * largest;
    Contraction s(out);
    std::set<Flank> short_len;
    auto add_flanks = [&](Id j) {
        const auto& t = d[j];
        for (int k = 0; k < 3; ++k) {
            const Id a = t[k], b = t[(k+1)%3];
            if (a >= b) continue;
            const double l = length(p[a], p[b]);
            if (l < eps) short_len.insert({l, a, b});
        }
    };
    for (Id j = 0; j < d.size(); ++j) add_flanks(j);
    for (bool further = true; further;) {
        further = false;
        for (const auto& k : short_len) {
            if (!s.may(k.a, k.b)) continue;
            const Id a = k.a, b = k.b;
            for (auto it = short_len.begin(); it != short_len.end();)
                it = it->a == a || it->b == a || it->a == b || it->b == b ? short_len.erase(it) : std::next(it);
            s.pull(a, b);
            for (Id j : s.at[a]) add_flanks(j);
            further = true;
            break;
        }
    }
    if (!s.ever) return false;
    s.close();
    return true;
}

// What still flips after that: a needle whose height is below the rounding but without a side below eight float
// steps (a fan of dozens of narrow triangles around one node). Then collapse the shortest side of such a
// triangle, the shortest first, until nothing flips any more or nothing is allowed any more.
bool together_flipped(const Mesh& source, Mesh& out) {
    if (source.samples.empty()) return false;
    out = source;
    auto& p = out.samples;
    auto& d = out.triangles;
    Contraction s(out);
    auto round = [&](Id i) { Vec q = p[i]; for (auto& x : q) x = double(float(x / 1000)); return q; };
    for (;;) {
        std::set<Flank> flips;
        for (Id j = 0; j < d.size(); ++j) {
            if (s.away[j]) continue;
            const auto& t = d[j];
            if (dot(normal(round(t[0]),round(t[1]),round(t[2])),normal(p[t[0]],p[t[1]],p[t[2]])) > 0) continue;
            Flank best{0, none, none};
            for (int k = 0; k < 3; ++k) {
                const Id a = std::min(t[k], t[(k+1)%3]), b = std::max(t[k], t[(k+1)%3]);
                const Flank x{length(p[a], p[b]), a, b};
                if (best.a == none || x < best) best = x;
            }
            flips.insert(best);
        }
        bool handled = false;
        for (const auto& k : flips) if (s.may(k.a, k.b)) { s.pull(k.a, k.b); handled = true; break; }
        if (!handled) break;
    }
    if (!s.ever) return false;
    s.close();
    return true;
}

// The last remedy: every node a place of its own, its rounded one or, if another node has that, the nearest free one a float step further. Nothing
// merges, so the mesh stays closed as it is, and no side can fall on another.
void own_places(std::vector<Vec>& p) {
    auto taken = p;
    std::stable_sort(taken.begin(),taken.end());
    std::set<Vec> met, given;
    for (auto& q : p) {
        const auto [low,high] = std::equal_range(taken.begin(),taken.end(),q);
        if (high-low == 1 || met.insert(q).second) continue;
        double largest = 0;
        for (double x : q) largest = std::max(largest,std::abs(x));
        const double step = std::ldexp(1.0,std::ilogb(largest)-23);
        for (int far = 1;; ++far) {
            Vec best{};
            double least = std::numeric_limits<double>::max();
            for (int i = -far; i <= far; ++i) for (int j = -far; j <= far; ++j) for (int k = -far; k <= far; ++k) {
                const Vec r{double(float(q[0]+i*step)),double(float(q[1]+j*step)),double(float(q[2]+k*step))};
                const double l = length(r,q);
                if (l < least && !std::binary_search(taken.begin(),taken.end(),r) && !given.count(r)) { best = r; least = l; }
            }
            if (least == std::numeric_limits<double>::max()) continue;
            given.insert(best);
            q = best;
            break;
        }
    }
}
// Can moving its corners by at most `moved` turn a triangle over? Only if that takes a corner past the side opposite it.
bool thin(Vec a, Vec b, Vec c, double moved) {
    const auto n = normal(a,b,c);
    return std::sqrt(dot(n,n)) <= 2*moved*std::max({length(a,b),length(b,c),length(c,a)});
}
} // namespace

Mesh triangulate_stl(const BRep& bound) {
    struct Repair {
        bool prior = detail::fine_mesh;
        ~Repair() { detail::fine_mesh = prior; }
    } repair;
    detail::fine_mesh = true;
    return triangulate(bound);
}

// Writes an STL file in blocks: binary with binary32 coordinates, or text with the doubles themselves.
class StlFile {
    static constexpr std::size_t block = 1 << 16;
    std::ofstream out;
    bool text;
    std::string bytes = KERNEL_NAME " (mm)";
    void write() {
        out.write(bytes.data(), std::streamsize(bytes.size()));
        bytes.clear();
    }
public:
    StlFile(const std::string& path, bool text, Id count)
        : out(std::filesystem::u8path(path), std::ios::binary), text(text) {
        if (text) bytes = "solid " KERNEL_NAME "\n";
        else {
            bytes.resize(84);
            word(bytes.data()+80, std::uint32_t(count));
        }
    }
    void triangle(const std::array<Vec,4>& row) {
        if (bytes.size() >= block) write();
        if (!text) {
            char s[50]{};
            for (int i = 0; i < 4; ++i) vector3(s+12*i,row[i]);
            bytes.append(s,sizeof s);
            return;
        }
        const char* before[] = {"facet normal","outer loop\nvertex","vertex","vertex"};
        for (int i = 0; i < 4; ++i) {
            bytes += before[i];
            for (double x : row[i]) {
                char s[32];
                bytes += ' ';
                bytes.append(s,std::to_chars(s,s+sizeof s,x).ptr);
            }
            bytes += '\n';
        }
        bytes += "endloop\nendfacet\n";
    }
    void close() {
        if (text) bytes += "endsolid " KERNEL_NAME "\n";
        write();
        out.close();
        if (!out) throw std::runtime_error("cannot write STL");
    }
};

enum class Form { binary, text, places };             // places: binary, with own_places

static void write_stl_mesh(const Mesh& mesh, const std::string& path, std::optional<double> volume, Form form = Form::binary) {
    const bool text = form == Form::text;
    const auto triangles = mesh.triangles.size();
    // closed() uses one Id per directed side.
    if (!triangles || triangles > none/3 || mesh.empty_solid)
        throw Unsupported("empty or too large STL mesh");
    const auto n = mesh.samples.empty() ? mesh.points.size() : mesh.samples.size();
    if (n >= none) throw Unsupported("too many STL nodes");
    auto point = [&](std::size_t i) -> Vec {
        if (!mesh.samples.empty()) return mesh.samples[i];
        auto p = mesh.points[i];
        return {double(p[0]), double(p[1]), double(p[2])};
    };

    // STL keeps no indices. So check the actual binary32 points for coincidence, closedness and one fan per
    // node before the first byte.
    Mesh stl;
    stl.triangles = mesh.triangles;
    auto& p = stl.samples;
    p.reserve(n);
    for (std::size_t i = 0; i < n; ++i) {
        auto q = point(i);
        for (auto& x : q) {
            x /= 1000;
            if (!(std::abs(x) <= std::numeric_limits<float>::max()))
                throw Unsupported("STL coordinate out of range");
            if (!text) x = float(x);
        }
        p.push_back(q);
    }
    std::vector<Id> source;
    if (form == Form::places) {
        if (!closed(mesh)) throw Unsupported("invalid source mesh for STL");
        own_places(p);
    } else if (!closed(stl)) {
        if (!closed(mesh)) throw Unsupported("invalid source mesh for STL");
        source = zero_sides(stl);
        if (!closed(stl)) flip_needles(stl, source, [&](Id j) {
            const auto [a,b,c] = mesh.triangles[j];
            return normal(point(a),point(b),point(c));
        });
        if (!closed(stl)) throw Precision("open, degenerate or inconsistently oriented STL mesh");
    }
    check_contacts(stl);

    // Is triangle abc so thin that its own shift to pqr turns it over? Rounding can do nothing else.
    auto rounding = [&](Vec p, Vec q, Vec r, Id a, Id b, Id c) {
        auto exact = [&](Id i) { auto x = point(i); for (auto& y : x) y /= 1000; return x; };
        const Vec x = exact(a), y = exact(b), z = exact(c);
        return thin(x,y,z,std::max({length(p,x),length(q,y),length(r,z)}));
    };
    const auto count = stl.triangles.size();
    double sum = 0, rest = 0;
    for (Id nr = 0; nr < count; ++nr) {
        auto [i,j,k] = stl.triangles[nr];
        auto [a,b,c] = mesh.triangles[source.empty() ? nr : source[nr]];
        const auto v = normal(p[i],p[j],p[k]);
        if (!(dot(v,normal(point(a),point(b),point(c))) > 0) && !(form == Form::places && rounding(p[i],p[j],p[k],a,b,c)))
            throw Flipped("reversed STL triangle after rounding");
        const double term = dot(difference(p[i],p.front()),v) - rest;
        const double created = sum + term;
        rest = (created - sum) - term;
        sum = created;
    }
    if (!(sum > 0)) throw Unsupported("STL mesh inside out or without volume");
    if (volume && !(*volume > 0 && std::abs(sum/6 / *volume - 1) <= 0.02))
        throw Unsupported("STL volume deviates more than 2% from the B-rep");

    // Only now, after every check: a refusal leaves an existing file as it was.
    StlFile file(path, text, Id(count));
    for (const auto& [i,j,k] : stl.triangles) {
        const auto v = normal(p[i],p[j],p[k]);
        const double h = dmath::hypot(v[0],v[1],v[2]), l = h > 0 ? h : 1;     // no direction left: 0 0 0
        file.triangle({{{v[0]/l,v[1]/l,v[2]/l},p[i],p[j],p[k]}});
    }
    file.close();
}

void write_stl(const Mesh& mesh, const std::string& path, std::optional<double> volume) {
    try {
        write_stl_mesh(mesh, path, volume);
    } catch (const Flipped&) {
        Mesh short_len;
        const bool k = together_short(mesh, short_len);
        if (k) {
            try { write_stl_mesh(short_len, path, volume); return; }
            catch (const Flipped&) {}
        }
        Mesh flat;
        if (!together_flipped(k ? short_len : mesh, flat)) throw;
        write_stl_mesh(flat, path, volume);
    }
}

void write_thin_stl(const Mesh& mesh, const std::string& path, std::optional<double> volume) {
    try { write_stl(mesh, path, volume); }
    catch (const Precision&) { write_stl_mesh(mesh, path, volume, Form::places); }
}

void write_stl_or_text(const Mesh& mesh, const std::string& path, std::optional<double> volume) {
    try { write_stl(mesh, path, volume); }
    catch (const Unsupported&) {
        try { write_stl_mesh(mesh, path, volume, Form::text); return; }
        catch (const Unsupported&) {}
        throw;
    }
}

} // namespace wkern
