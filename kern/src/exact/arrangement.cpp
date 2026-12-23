// The arrangement of exact pieces of the plane: cutting, classifying, chaining, and the level lines of a distance.
#include "exact/arrangement.h"
#include "core/libm.h"
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <limits>
#include <map>
#include <optional>
#include <stdexcept>
#include <tuple>
#include <utility>

namespace wkern::face_exact {

// =========================================================================== pieces
bool same(const Pt& a, const Pt& b) { return a.r.k == b.r.k && a.t.k == b.t.k; }
bool equal(const Pt& a, const Pt& b) { return same(a,b) || (!vgl(a.r,b.r) && !vgl(a.t,b.t)); }
int sense(const Piece& s) { return s.ccw ? 1 : -1; }

Piece line(const Pt& p, const Pt& q, const Pt& v) { Piece s; s.p = p; s.q = q; s.v = v; return s; }
Piece line(const Pt& p, const Pt& q) { return line(p,q,q-p); }
Piece arc(const Pt& c, const Ex& R, const Pt& p, const Pt& q, bool ccw) {
    Piece s; s.arc = true; s.c = c; s.R = R; s.p = p; s.q = q; s.ccw = ccw; return s;
}
Piece reversed(const Piece& s) {
    Piece x = s;
    std::swap(x.p,x.q);
    if (s.arc) x.ccw = !s.ccw; else x.v = neg(s.v);
    return x;
}

namespace {
// Half of the direction u, measured from a in turning sense z: 0 = [0, pi), 1 = [pi, 2 pi).
int half(const Pt& a, const Pt& u, int z) {
    const int k = z*sign(cross(a,u));
    if (k > 0) return 0;
    if (k < 0) return 1;
    return sign(inw(a,u)) > 0 ? 0 : 1;
}
}
int vgl_angle(const Pt& a, const Pt& u1, const Pt& u2, int z) {
    const int h1 = half(a,u1,z), h2 = half(a,u2,z);
    if (h1 != h2) return h1 < h2 ? -1 : 1;
    return -z*sign(cross(u1,u2));
}
// Tangent at the start and end point (not normalized).
Pt touch_p(const Piece& s) {
    if (!s.arc) return s.v;
    const Pt u = left(s.p - s.c);
    return s.ccw ? u : neg(u);
}
Pt touch_q(const Piece& s) {
    if (!s.arc) return s.v;
    const Pt u = left(s.q - s.c);
    return s.ccw ? u : neg(u);
}
// x on the surface of s: does x lie on the closed piece?
bool on_piece(const Piece& s, const Pt& x) {
    if (same(x,s.p) || same(x,s.q)) return true;
    if (!s.arc) {
        const Ex k = inw(x - s.p,s.v);
        return sign(k) >= 0 && vgl(k,inw(s.q - s.p,s.v)) <= 0;
    }
    return vgl_angle(s.p - s.c,x - s.c,s.q - s.c,sense(s)) <= 0;
}
int order(const Piece& s, const Pt& x, const Pt& y) {
    if (!s.arc) return vgl(inw(x - s.p,s.v),inw(y - s.p,s.v));
    return vgl_angle(s.p - s.c,x - s.c,y - s.c,sense(s));
}
Pt sample_point(const Piece& s, const Pt& a, const Pt& b) {
    if (!s.arc) return {(a.r+b.r)/Ex(2),(a.t+b.t)/Ex(2)};
    const Pt u = a - s.c, w = b - s.c;
    const int z = sense(s), k = z*sign(cross(u,w));
    Pt m;
    if (k > 0) m = u + w;
    else if (k < 0) m = neg(u + w);
    else m = z > 0 ? left(u) : neg(left(u));
    return s.c + m*(s.R/root(inw(m,m)));
}
bool same_surface(const Piece& a, const Piece& b) {
    if (a.arc != b.arc) return false;
    if (a.arc) return equal(a.c,b.c) && !vgl(a.R,b.R);
    return !sign(cross(a.v,b.v)) && !sign(cross(b.p - a.p,a.v));
}

// Intersection points of the full surfaces (line or circle) of a and b.
std::vector<Pt> cut_surfaces(const Piece& a, const Piece& b) {
    std::vector<Pt> out;
    if (!a.arc && !b.arc) {
        const Ex den = cross(a.v,b.v);
        if (!sign(den)) return out;
        out.push_back(a.p + a.v*(cross(b.p - a.p,b.v)/den));
        return out;
    }
    if (a.arc && b.arc) {
        const Pt w = b.c - a.c;
        const Ex dd = inw(w,w);
        if (!sign(dd)) return out;
        const Ex al = (a.R*a.R - b.R*b.R + dd)/(Ex(2)*dd);
        const Ex h2 = a.R*a.R/dd - al*al;
        const int sh = sign(h2);
        if (sh < 0) return out;
        const Pt m = a.c + w*al;
        if (!sh) { out.push_back(m); return out; }
        const Pt l = left(w)*root(h2);
        out.push_back(m + l); out.push_back(m - l);
        return out;
    }
    const Piece& l = a.arc ? b : a;
    const Piece& c = a.arc ? a : b;
    const Pt f = l.p - c.c;
    const Ex A = inw(l.v,l.v), B = inw(l.v,f), C = inw(f,f) - c.R*c.R;
    const Ex D = B*B - A*C;
    const int sd = sign(D);
    if (sd < 0) return out;
    if (!sd) { out.push_back(l.p + l.v*(-B/A)); return out; }
    const Ex w = root(D);
    out.push_back(l.p + l.v*((-B - w)/A)); out.push_back(l.p + l.v*((-B + w)/A));
    return out;
}
std::optional<Pt> other_common_point(const Piece& a, const Piece& b, const Pt& x) {
    if (!a.arc && !b.arc) return std::nullopt;
    if (a.arc && b.arc) {
        const Pt w = b.c - a.c, u = x - a.c;
        if (!sign(cross(u,w))) return std::nullopt;
        return a.c + w*(Ex(2)*inw(u,w)/inw(w,w)) - u;
    }
    const Piece& l = a.arc ? b : a;
    const Piece& c = a.arc ? a : b;
    const Ex k = inw(c.c - x,l.v);
    if (!sign(k)) return std::nullopt;
    return x + l.v*(Ex(2)*k/inw(l.v,l.v));
}
// End points of both, the same expression: the common points of the surfaces follow from them, without a second expression for the
// same point that has to be proven equal. Nothing when there are none.
std::vector<Pt> from_shared_ends(const Piece& a, const Piece& b) {
    std::vector<Pt> out;
    for (const Pt* p : {&a.p,&a.q}) if (same(*p,b.p) || same(*p,b.q)) out.push_back(*p);
    if (out.size() == 2 && same(out[0],out[1])) out.pop_back();
    if (out.size() == 1) if (auto x = other_common_point(a,b,out.front())) out.push_back(std::move(*x));
    return out;
}
void cut(const Piece& a, const Piece& b, std::vector<Pt>& out) {
    auto common = from_shared_ends(a,b);
    if (common.empty()) common = cut_surfaces(a,b);
    for (const auto& x : common) if (on_piece(a,x) && on_piece(b,x)) out.push_back(x);
}

// x lies past the end q of a (a line may not go back; a circle always runs on).
bool past(const Piece& a, const Pt& x) { return a.arc || sign(inw(x - a.q,a.v)) >= 0; }
// Order of x and y from the end q of a, forward.
int after(const Piece& a, const Pt& x, const Pt& y) {
    if (!a.arc) return vgl(inw(x - a.q,a.v),inw(y - a.q,a.v));
    return vgl_angle(a.q - a.c,x - a.c,y - a.c,sense(a));
}
std::pair<Pt,Pt> normals(const Piece& s) {
    if (!s.arc) {
        const Pt n = left(s.v)/root(inw(s.v,s.v));
        return {n,n};
    }
    const Pt a = (s.p - s.c)/s.R, b = (s.q - s.c)/s.R;
    return s.ccw ? std::pair<Pt,Pt>{neg(a),neg(b)} : std::pair<Pt,Pt>{a,b};
}

namespace {
template<class F> auto fast(F f) -> std::optional<decltype(f())> {
    Without z;
    try { return f(); } catch (Speculative&) { return std::nullopt; }
}
// The sign of "c() ? yes() : no()". If the case choice c can only be decided exactly and yes and no (each
// exact) give the same sign, that is the answer, whatever c is; otherwise c is decided exactly after all. This
// pays off where both formulas give the same value on the boundary of c: an equality in c then needs no proof.
template<class C, class J, class N> int case_(C c, J yes, N no) {
    if (auto b = fast(c)) return *b ? yes() : no();
    const int a = yes(), n = no();
    if (a == n) return a;
    return c() ? a : n;
}

// sign(distance(x, s) - d) for the closed piece s. 'known' is an end point of s whose distance to x is exactly
// d (not checked again).
int distance_sign(const Pt& x, const Piece& s, const Ex& d, const Pt* known) {
    const Ex d2 = d*d;
    auto end = [&](const Pt& e) { return known && same(*known,e) ? 0 : vgl(inw(x - e,x - e),d2); };
    // On the boundary between two cases both formulas give the same distance: if the foot of x falls exactly on
    // an end point of the segment, or x lies on the ray through an end point of the arc, the distance to the
    // surface is the distance to that end point. So case_() may skip the case choice when both give the same
    // sign.
    if (!s.arc) {
        const Pt w = x - s.p;
        const Ex k = inw(w,s.v);
        const auto perpendicular = [&] { const Ex kr = cross(s.v,w); return vgl(kr*kr,d2*inw(s.v,s.v)); };
        return case_([&] { return sign(k) <= 0; }, [&] { return end(s.p); }, [&] {
            return case_([&] { return vgl(k,inw(s.q - s.p,s.v)) >= 0; }, [&] { return end(s.q); }, perpendicular);
        });
    }
    const Pt u = x - s.c;
    const Ex uu = inw(u,u);
    if (!sign(uu)) return vgl(s.R,d);
    const auto radial = [&] {
        const Ex b = s.R + d;
        const int s1 = vgl(uu,b*b);
        if (s1 >= 0) return s1;
        const Ex o = s.R - d;
        if (sign(o) <= 0) return -1;
        return vgl(o*o,uu);
    };
    return case_([&] { return vgl_angle(s.p - s.c,u,s.q - s.c,sense(s)) <= 0; }, radial,
                 [&] { return std::min(end(s.p),end(s.q)); });
}

// Ray from x in direction +r: does it cross the piece (half-open rule in t)?
int crossings(const Piece& s, const Pt& x) {
    auto segment = [&](const Pt& p, const Pt& q) {
        const bool a = sign(p.t - x.t) > 0, b = sign(q.t - x.t) > 0;
        if (a == b) return 0;
        const int n = sign(cross(q - p,x - p));
        if (!n) throw std::logic_error("sample on an edge");
        return n*(b ? 1 : -1) > 0 ? 1 : 0;
    };
    if (!s.arc) return segment(s.p,s.q);
    // into pieces that are monotone in t
    std::vector<Pt> clip{s.p};
    std::vector<Pt> utmost;
    for (int k : {1,-1}) {
        const Pt e{s.c.r,s.c.t + s.R*Ex(k)};
        if (!equal(e,s.p) && !equal(e,s.q) && on_piece(s,e)) utmost.push_back(e);
    }
    if (utmost.size() == 2 && order(s,utmost[1],utmost[0]) < 0) std::swap(utmost[0],utmost[1]);
    for (auto& e : utmost) clip.push_back(e);
    clip.push_back(s.q);
    int n = 0;
    for (std::size_t i = 0; i+1 < clip.size(); ++i) {
        const Pt &a = clip[i], &b = clip[i+1];
        const bool ba = sign(a.t - x.t) > 0, bb = sign(b.t - x.t) > 0;
        if (ba == bb) continue;
        int flank = sign(a.r - s.c.r);
        if (!flank) flank = sign(b.r - s.c.r);
        if (!flank) flank = (sign(a.t - b.t) > 0) == s.ccw ? -1 : 1;
        const Ex D = s.R*s.R - (x.t - s.c.t)*(x.t - s.c.t);
        const Ex w = x.r - s.c.r;
        bool right;
        if (flank > 0) right = sign(w) < 0 || vgl(D,w*w) > 0;
        else right = sign(w) < 0 && vgl(D,w*w) < 0;
        if (right) ++n;
    }
    return n;
}

// =========================================================================== filters in doubles
// Every number of a filter is the double nearest an exact one (relative error 1e-13, dbl()), and every formula below adds a few
// roundings; the slack is a hundred times that. A filter only skips an exact query whose answer it knows.
struct Box { double r0, r1, t0, t1; };
bool apart(const Box& a, const Box& b, double by) {
    return a.r1 < b.r0 - by || b.r1 < a.r0 - by || a.t1 < b.t0 - by || b.t1 < a.t0 - by;
}
struct Spot { double r, t; };
Spot spot(const Pt& p) { return {dbl(p.r),dbl(p.t)}; }
double length(double r, double t) { return std::sqrt(r*r + t*t); }

struct Flat {
    bool arc, large = false;     // large: an arc of half a circle or more
    Spot p, q, c{0,0};           // an arc runs counterclockwise from p to q here
    double R = 0;
    Spot u{0,0};                 // line: unit direction
    Box box;
    double slack;
    explicit Flat(const Piece& s) : arc(s.arc), p(spot(s.p)), q(spot(s.q)) {
        box = {std::min(p.r,q.r),std::max(p.r,q.r),std::min(p.t,q.t),std::max(p.t,q.t)};
        const double size = std::max({std::abs(box.r0),std::abs(box.r1),std::abs(box.t0),std::abs(box.t1)});
        if (!arc) {
            const Spot v = spot(s.v);
            const double m = std::max(std::abs(v.r),std::abs(v.t)), l = m*length(v.r/m,v.t/m);
            u = {v.r/l,v.t/l};
            slack = 1e-11*size;
            return;
        }
        c = spot(s.c); R = dbl(s.R);
        slack = 1e-11*(size + R);
        if (!s.ccw) std::swap(p,q);
        const Pt a = s.p - s.c, b = s.q - s.c;
        const int turn = sense(s)*sign(cross(a,b));
        large = turn < 0 || (!turn && sign(inw(a,b)) < 0);
        // The outermost points of the circle that lie on the arc, or within a rounding of its ends.
        for (int k = 0; k < 4; ++k) {
            const double er = k == 0 ? 1 : k == 2 ? -1 : 0, et = k == 1 ? 1 : k == 3 ? -1 : 0;
            if (!within(c.r + R*er,c.t + R*et,1e-9)) continue;
            box.r0 = std::min(box.r0,c.r + R*er); box.r1 = std::max(box.r1,c.r + R*er);
            box.t0 = std::min(box.t0,c.t + R*et); box.t1 = std::max(box.t1,c.t + R*et);
        }
    }
    // Is the direction from the center to (r, t) one of the arc, up to an angle?
    bool within(double r, double t, double margin) const {
        const double ur = r - c.r, ut = t - c.t, m = margin*R*length(ur,ut);
        const bool after_p = (p.r - c.r)*ut - (p.t - c.t)*ur > -m, before_q = ur*(q.t - c.t) - ut*(q.r - c.r) > -m;
        if (large) return after_p || before_q;
        return after_p && before_q && ur*(p.r + q.r - 2*c.r) + ut*(p.t + q.t - 2*c.t) > -m;
    }
    double distance(const Spot& x) const {
        const double ends = std::min(length(x.r - p.r,x.t - p.t),length(x.r - q.r,x.t - q.t));
        if (arc) return within(x.r,x.t,0) ? std::abs(length(x.r - c.r,x.t - c.t) - R) : ends;
        const double k = (x.r - p.r)*u.r + (x.t - p.t)*u.t;
        if (k <= 0 || k >= (q.r - p.r)*u.r + (q.t - p.t)*u.t) return ends;
        return std::abs(u.r*(x.t - p.t) - u.t*(x.r - p.r));
    }
};
bool same_surface(const Flat& a, const Flat& b, double tol) { // false: certainly not
    if (a.arc != b.arc) return false;
    tol += a.slack + b.slack;
    if (a.arc) return std::abs(a.R - b.R) <= tol && std::abs(a.c.r - b.c.r) <= tol && std::abs(a.c.t - b.c.t) <= tol;
    return std::abs(a.u.r*b.u.t - a.u.t*b.u.r) <= 1e-9 && std::abs(a.u.r*(b.p.t - a.p.t) - a.u.t*(b.p.r - a.p.r)) <= tol;
}
std::vector<Flat> flat(const std::vector<Piece>& pieces) { return {pieces.begin(),pieces.end()}; }

// A region with the boxes of its pieces.
struct Inside {
    const Region& g;
    std::vector<std::vector<Flat>> f;
    explicit Inside(const Region& region) : g(region) { for (const auto& c : g) f.push_back(flat(c)); }
    bool operator()(const Pt& x, const Spot& at) const {
        int n = 0;
        for (std::size_t c = 0; c < g.size(); ++c) for (std::size_t i = 0; i < g[c].size(); ++i) {
            const Flat& s = f[c][i];
            const double m = s.slack + 1e-11*(std::abs(at.r) + std::abs(at.t));
            if (s.box.t0 > at.t + m || s.box.t1 < at.t - m || s.box.r1 < at.r - m) continue; // the ray passes it by
            n += crossings(g[c][i],x);
        }
        return n % 2;
    }
};

// Vertices by their place, so that a point meets only the few that can be equal to it.
class Vertices {
public:
    explicit Vertices(double tolerance) : tol(tolerance) {}
    int operator()(const Pt& x) {
        const Spot s = spot(x);
        const std::int64_t r = cell(s.r), t = cell(s.t);
        for (std::int64_t i = r - 1; i <= r + 1; ++i) for (std::int64_t j = t - 1; j <= t + 1; ++j) {
            const auto found = grid.find({i,j});
            if (found != grid.end()) for (int k : found->second) if (equal(point[std::size_t(k)],x)) return k;
        }
        grid[{r,t}].push_back(int(point.size()));
        point.push_back(x);
        return int(point.size()) - 1;
    }
    std::vector<Pt> point;
private:
    std::int64_t cell(double v) const { return std::int64_t(std::floor(v/tol)); }
    double tol;
    std::map<std::pair<std::int64_t,std::int64_t>,std::vector<int>> grid;
};

// The axis as candidate of a right-hand predicate, past everything else.
Piece axis_beyond(const std::vector<Cand>& cand) {
    double tmin = 0, tmax = 0;
    bool first = true;
    for (const auto& k : cand) {
        const double R = k.s.arc ? dbl(k.s.R) : 0;
        const double a = dbl(k.s.arc ? k.s.c.t : k.s.p.t), b = dbl(k.s.arc ? k.s.c.t : k.s.q.t);
        const double t0 = std::min(a,b) - R, t1 = std::max(a,b) + R;
        if (first) { tmin = t0; tmax = t1; first = false; }
        tmin = std::min(tmin,t0); tmax = std::max(tmax,t1);
    }
    return line({Ex(),Ex((long long)std::ceil(tmax)+1)},{Ex(),Ex((long long)std::floor(tmin)-1)},{Ex(),Ex(-1)});
}

// How a piece bends to the left at any of its points.
Ex curvature(const Piece& s) { return s.arc ? Ex(sense(s))/s.R : Ex(); }

// The edge at which the shape to the left of `in` goes on: the first met when turning clockwise from the way back. Where several
// leave in one direction, the one that bends most to the left comes first; one that leaves along the way back itself comes first
// or last, depending on the side of `in` to which it bends.
bool leaves_before(const Piece& in, const Piece& a, const Piece& b) {
    const Pt back = neg(touch_q(in));
    const Ex home = -curvature(in);
    auto last = [&](const Piece& s) {
        return !sign(cross(back,touch_p(s))) && sign(inw(back,touch_p(s))) > 0 && vgl(curvature(s),home) > 0;
    };
    const bool la = last(a), lb = last(b);
    if (la != lb) return lb;
    const int h = vgl_angle(back,touch_p(a),touch_p(b),-1);
    return h ? h < 0 : vgl(curvature(a),curvature(b)) > 0;
}
} // namespace

// =========================================================================== arranging
std::vector<Edge> arrange(const std::vector<Pred>& preds, std::vector<Cand> cand, const Shape& f, bool first_fills) {
    const std::size_t given = cand.size();
    for (int i = 0; i < int(preds.size()); ++i)
        if (preds[std::size_t(i)].kind == Pred::right) {
            Cand k;
            k.s = axis_beyond({cand.begin(),cand.begin() + std::ptrdiff_t(given)});
            k.pred = i;
            cand.push_back(k);
        }
    const int n = int(cand.size());
    std::vector<Flat> fc;
    double scale = 1;
    for (const auto& k : cand) {
        fc.emplace_back(k.s);
        const Box& b = fc.back().box;
        scale = std::max({scale,std::abs(b.r0),std::abs(b.r1),std::abs(b.t0),std::abs(b.t1)});
    }
    const double tol = 1e-9*scale;

    // surfaces
    std::vector<int> surface(n);
    std::vector<int> surface_rep;
    for (int i = 0; i < n; ++i) {
        surface[i] = cand[i].along < 0 ? -1 : surface[cand[i].along];
        if (surface[i] < 0) for (int j : surface_rep) if (same_surface(fc[i],fc[j],tol) && same_surface(cand[i].s,cand[j].s)) { surface[i] = surface[j]; break; }
        if (surface[i] < 0) { surface[i] = int(surface_rep.size()); surface_rep.push_back(i); }
    }
    // vertices
    Vertices vertex(tol);
    const auto& hp = vertex.point;
    std::vector<std::vector<int>> op(n);
    for (int i = 0; i < n; ++i)
        for (Pt* p : {&cand[i].s.p,&cand[i].s.q}) {
            op[i].push_back(vertex(*p));
            *p = hp[op[i].back()]; // equal end points are one expression from here on
        }
    const auto known_touch = [&](int i, int j) { // in a shared end point
        return std::find(cand[i].skip.begin(),cand[i].skip.end(),j) != cand[i].skip.end() ||
               std::find(cand[j].skip.begin(),cand[j].skip.end(),i) != cand[j].skip.end();
    };
    // The common points of two surfaces, computed once for all pieces on them.
    std::map<std::pair<int,int>,std::vector<Pt>> common;
    const auto pair_of = [&](int i, int j) { return std::minmax(surface[i],surface[j]); };
    for (int i = 0; i < n; ++i) for (int j = i+1; j < n; ++j) if (surface[i] != surface[j] && !known_touch(i,j))
        if (auto x = from_shared_ends(cand[i].s,cand[j].s); !x.empty()) common.emplace(pair_of(i,j),std::move(x));
    for (int i = 0; i < n; ++i)
        for (int j = i+1; j < n; ++j) {
            const Cand &a = cand[i], &b = cand[j];
            if (apart(fc[i].box,fc[j].box,tol + fc[i].slack + fc[j].slack)) continue;
            if (a.pred == b.pred && preds[a.pred].kind != Pred::distance) continue;
            if (known_touch(i,j)) continue;
            if (surface[i] == surface[j]) {
                for (const Pt* x : {&b.s.p,&b.s.q}) if (on_piece(a.s,*x)) op[i].push_back(vertex(*x));
                for (const Pt* x : {&a.s.p,&a.s.q}) if (on_piece(b.s,*x)) op[j].push_back(vertex(*x));
                continue;
            }
            auto known = common.find(pair_of(i,j));
            if (known == common.end()) known = common.emplace(pair_of(i,j),cut_surfaces(a.s,b.s)).first;
            for (const auto& p : known->second) {
                if (!on_piece(a.s,p) || !on_piece(b.s,p)) continue;
                const int h = vertex(p);
                op[i].push_back(h); op[j].push_back(h);
            }
        }
    // parts
    struct Part { int cand, a, b; Pt mon; };
    std::vector<Part> parts;
    for (int i = 0; i < n; ++i) {
        auto& v = op[i];
        const Piece& s = cand[i].s;
        // The own end points are the extremes of the piece, and for the rest use their own expressions s.p and
        // s.q: the representative of the vertex can be another expression of the same point, and then every
        // comparison needs an exact proof of an equality.
        const int ip = v[0], iq = v[1];
        const auto pt = [&](int h) -> const Pt& { return h == ip ? s.p : h == iq ? s.q : hp[h]; };
        std::stable_sort(v.begin(),v.end());
        v.erase(std::unique(v.begin(),v.end()),v.end());
        std::stable_sort(v.begin(),v.end(),[&](int a, int b) {
            if (a == b) return false;
            if (ip != iq) {
                if (a == ip || b == iq) return true;
                if (b == ip || a == iq) return false;
            }
            return order(s,pt(a),pt(b)) < 0;
        });
        for (std::size_t k = 0; k+1 < v.size(); ++k)
            parts.push_back({i,v[k],v[k+1],sample_point(s,pt(v[k]),pt(v[k+1]))});
    }
    // groups of coincident parts
    std::map<std::tuple<int,int,int>,std::vector<std::vector<int>>> groups;
    for (int i = 0; i < int(parts.size()); ++i) {
        const auto& d = parts[i];
        auto& list = groups[{surface[d.cand],std::min(d.a,d.b),std::max(d.a,d.b)}];
        bool placed = false;
        for (auto& g : list) {
            const Part& r = parts[g[0]];
            const Piece& rs = cand[r.cand].s;
            if (rs.arc) {
                Piece x = arc(rs.c,rs.R,hp[r.a],hp[r.b],rs.ccw);
                if (!on_piece(x,d.mon)) continue;
            }
            g.push_back(i); placed = true; break;
        }
        if (!placed) list.push_back({i});
    }
    // classify
    std::vector<std::vector<Flat>> generators;
    std::vector<double> reach;
    std::vector<Inside> regions;
    for (const auto& P : preds) {
        generators.push_back(flat(P.opw));
        reach.push_back(P.kind == Pred::distance ? dbl(P.d) : 0);
        regions.emplace_back(P.g);
    }
    std::vector<Edge> edges;
    std::vector<bool> L(preds.size()), R(preds.size());
    for (const auto& [key,list] : groups)
        for (const auto& g : list) {
            const Part& r = parts[g[0]];
            const Spot at = spot(r.mon);
            // The sign of the distance from the sample to generator e, less d.
            auto nearness = [&](int p, int e) {
                const Flat& s = generators[std::size_t(p)][std::size_t(e)];
                const double gap = s.distance(at) - reach[std::size_t(p)], m = s.slack + 1e-11*(std::abs(at.r) + std::abs(at.t) + reach[std::size_t(p)]);
                if (gap > m) return 1;
                if (gap < -m) return -1;
                return distance_sign(r.mon,preds[std::size_t(p)].opw[std::size_t(e)],preds[std::size_t(p)].d,nullptr);
            };
            for (int p = 0; p < int(preds.size()); ++p) {
                if (p && first_fills && L[0] && R[0]) break;
                std::vector<int> members;
                for (int i : g) if (cand[parts[i].cand].pred == p) members.push_back(i);
                if (members.empty()) {
                    bool m = false;
                    const Pred& P = preds[p];
                    if (P.kind == Pred::region) m = regions[std::size_t(p)](r.mon,at);
                    else if (P.kind == Pred::right) m = sign(r.mon.r) >= 0;
                    else for (int e = 0; e < int(P.opw.size()); ++e) if (nearness(p,e) <= 0) { m = true; break; }
                    L[p] = R[p] = m;
                    continue;
                }
                bool inside = false;
                if (preds[p].kind == Pred::distance) {
                    const Pred& P = preds[p];
                    std::vector<int> own;
                    for (int i : members) {
                        const Cand& k = cand[parts[i].cand];
                        for (int e : k.own) {
                            own.push_back(e);
                            if (k.sector && !inside && distance_sign(r.mon,P.opw[e],P.d,&k.mid) < 0) inside = true;
                        }
                    }
                    for (int e = 0; e < int(P.opw.size()) && !inside; ++e)
                        if (std::find(own.begin(),own.end(),e) == own.end() && nearness(p,e) < 0) inside = true;
                }
                if (inside) { L[p] = R[p] = true; continue; }
                bool plus = false, min = false;
                for (int i : members) (parts[i].a == r.a ? plus : min) = true;
                if (plus && min) { L[p] = R[p] = true; continue; }
                L[p] = plus; R[p] = min;
            }
            if (first_fills && L[0] && R[0]) continue;
            const bool l = f(L), rr = f(R);
            if (l == rr) continue;
            const Piece& ks = cand[r.cand].s;
            Piece s;
            if (ks.arc) s = arc(ks.c,ks.R,hp[r.a],hp[r.b],ks.ccw);
            else s = line(hp[r.a],hp[r.b],ks.v);
            std::vector<int> members;
            for (int i : g) members.push_back(parts[i].cand);
            if (l) edges.push_back({s,r.a,r.b,surface[r.cand],std::move(members)});
            else edges.push_back({reversed(s),r.b,r.a,surface[r.cand],std::move(members)});
        }
    return edges;
}

std::vector<std::vector<Edge>> loops(const std::vector<Edge>& edges, const std::function<bool(const Edge&,const Edge&)>& one, bool touching) {
    std::map<int,std::vector<int>> from; // the edges that leave a vertex
    for (int j = 0; j < int(edges.size()); ++j) from[edges[j].a].push_back(j);
    std::vector<std::vector<Edge>> out;
    std::vector<bool> used(edges.size());
    for (std::size_t s0 = 0; s0 < edges.size(); ++s0) {
        if (used[s0]) continue;
        std::vector<int> c;
        int k = int(s0);
        for (;;) {
            used[k] = true;
            c.push_back(k);
            std::vector<int> further;
            for (int j : from[edges[k].b]) if (j == int(s0) || !used[j]) further.push_back(j);
            if (further.empty()) throw std::runtime_error("open edge");
            int next = further[0];
            if (further.size() > 1) {
                const Pt back = neg(touch_q(edges[k].s));
                for (std::size_t j = 1; j < further.size(); ++j) {
                    if (touching) {
                        if (leaves_before(edges[k].s,edges[further[j]].s,edges[next].s)) next = further[j];
                        continue;
                    }
                    const int h = vgl_angle(back,touch_p(edges[further[j]].s),touch_p(edges[next].s),-1);
                    if (!h) throw std::runtime_error("touch point in the edge");
                    if (h < 0) next = further[j];
                }
            }
            if (next == int(s0)) break;
            k = next;
        }
        std::vector<Edge> z;
        for (int i : c) {
            const Edge& x = edges[i];
            if (!z.empty() && z.back().surface == x.surface && z.back().a != x.b && one(z.back(),x) &&
                (!x.s.arc || z.back().s.ccw == x.s.ccw)) {
                z.back().s.q = x.s.q; z.back().b = x.b;
            } else z.push_back(x);
        }
        while (z.size() > 1 && z.back().surface == z.front().surface && z.back().a != z.front().b && one(z.back(),z.front()) &&
               (!z.front().s.arc || z.back().s.ccw == z.front().s.ccw) && !(z.size() == 2 && z.front().s.arc)) {
            z.back().s.q = z.front().s.q; z.back().b = z.front().b;
            z.erase(z.begin());
        }
        out.push_back(std::move(z));
    }
    return out;
}

Region compose(const std::vector<Pred>& preds, std::vector<Cand> cand, const Shape& f) {
    Region out;
    for (auto& loop : loops(arrange(preds,std::move(cand),f),[](const Edge&, const Edge&) { return true; },false)) {
        Cycle cy;
        for (auto& x : loop) cy.push_back(x.s);
        out.push_back(std::move(cy));
    }
    return out;
}
void add_region(const Region& g, int pred, std::vector<Cand>& cand) {
    for (const auto& c : g) for (const auto& s : c) { Cand k; k.s = s; k.pred = pred; cand.push_back(k); }
}

std::optional<Pt> meets(const Region& loops) {
    struct Place { const Piece* s; std::size_t loop, i, n; };
    std::vector<Place> all;
    std::vector<Flat> f;
    for (std::size_t k = 0; k < loops.size(); ++k) for (std::size_t i = 0; i < loops[k].size(); ++i) {
        all.push_back({&loops[k][i],k,i,loops[k].size()});
        f.emplace_back(loops[k][i]);
    }
    for (std::size_t i = 0; i < all.size(); ++i) for (std::size_t j = i+1; j < all.size(); ++j) {
        if (apart(f[i].box,f[j].box,f[i].slack + f[j].slack)) continue;
        const Piece &a = *all[i].s, &b = *all[j].s;
        const bool together = all[i].loop == all[j].loop;
        const bool next = together && all[j].i == all[i].i+1, previous = together && all[i].i == 0 && all[j].i+1 == all[j].n;
        auto shared = [&](const Pt& x) { return (next && equal(x,b.p)) || (previous && equal(x,b.q)); };
        std::vector<Pt> x;
        if (same_surface(f[i],f[j],0) && same_surface(a,b)) {
            for (const Pt* e : {&b.p,&b.q}) if (on_piece(a,*e)) x.push_back(*e);
            for (const Pt* e : {&a.p,&a.q}) if (on_piece(b,*e)) x.push_back(*e);
            if (next && previous) if (const Pt m = sample_point(b,b.p,b.q); on_piece(a,m)) x.push_back(m); // there and back
        } else cut(a,b,x);
        for (const auto& p : x) if (!shared(p)) return p;
    }
    return std::nullopt;
}
std::optional<Pt> meets_itself(const Cycle& loop) { return meets({loop}); }
bool surrounds(const Cycle& loop, const Pt& x) {
    int n = 0;
    for (const auto& s : loop) n += crossings(s,x);
    return n % 2;
}

// =========================================================================== level lines

void level_lines(const Pred& P, const std::vector<Chain>& chains, int z, int pred, std::vector<Cand>& cand) {
    const auto& opw = P.opw;
    const Ex& d = P.d;
    const Ex zd = Ex(z)*d;
    const int m = int(opw.size());
    std::vector<Pt> offp(m), offq(m), np(m), nq(m);
    std::vector<int> off(m,-1);
    for (int g = 0; g < m; ++g) {
        std::tie(np[g],nq[g]) = normals(opw[g]);
        offp[g] = opw[g].p + np[g]*zd;
        offq[g] = opw[g].q + nq[g]*zd;
    }
    // An arc that the shift shrinks to its center (R = d toward the center): the shifted neighbors meet exactly
    // in that center. Give them that point itself, so the equality needs no proof (the expressions differ, with
    // nested roots).
    std::vector<char> degenerate(m,0);
    for (int g = 0; g < m; ++g) {
        const Piece& e = opw[g];
        if (e.arc && ((z == 1) == e.ccw) && !sign(e.R - d)) degenerate[g] = 1;
    }
    // corners: convex corner on side z = sector; smooth transition = the same shifted point
    struct Angle { int e1, e2; bool sector; };
    std::vector<Angle> angles;
    for (const auto& kt : chains) {
        const auto& s = kt.pieces;
        const int ns = int(s.size());
        for (int i = 0; i + (kt.is_closed ? 0 : 1) < ns; ++i) {
            const int e1 = s[i], e2 = s[(i+1) % ns];
            const Pt t1 = touch_q(opw[e1]), t2 = touch_p(opw[e2]);
            const int kk = sign(cross(t1,t2)), ip = sign(inw(t1,t2));
            // Back along the way it came: the corner is on the side to which e2 bends away from e1.
            if (z*kk < 0 || (!kk && ip < 0 && z*vgl(curvature(opw[e2]),-curvature(opw[e1])) >= 0)) angles.push_back({e1,e2,true});
            else if (!kk && ip > 0) {
                if (degenerate[e2]) offq[e1] = offp[e2] = opw[e2].c;
                else if (degenerate[e1]) offp[e2] = opw[e1].c;
                else offp[e2] = offq[e1];
                angles.push_back({e1,e2,false});
            }
        }
    }
    for (int g = 0; g < m; ++g) {
        const Piece& e = opw[g];
        Cand k;
        k.pred = pred; k.own = {g};
        if (!e.arc) {
            k.s = line(offp[g],offq[g],e.v);
            if (z > 0) k.s = reversed(k.s);
        } else {
            const bool to_middle = (z == 1) == e.ccw;
            const Ex R = to_middle ? e.R - d : e.R + d;
            if (to_middle && sign(R) <= 0) continue;
            k.s = arc(e.c,R,offp[g],offq[g],e.ccw);
            if (e.ccw == to_middle) k.s = reversed(k.s);
        }
        off[g] = int(cand.size());
        cand.push_back(k);
    }
    auto sector = [&](const Pt& v, const Pt& n1, const Pt& n2, std::vector<int> own) {
        Cand k;
        k.pred = pred; k.own = own; k.sector = true; k.mid = v;
        k.s = z < 0 ? arc(v,d,n1,n2,true) : arc(v,d,n2,n1,true);
        const int i = int(cand.size());
        for (int g : own) if (off[g] >= 0) { k.skip.push_back(off[g]); cand[off[g]].skip.push_back(i); }
        cand.push_back(k);
    };
    for (const auto& h : angles) {
        if (h.sector) sector(opw[h.e1].q,offq[h.e1],offp[h.e2],{h.e1,h.e2});
        else if (off[h.e1] >= 0 && off[h.e2] >= 0) {
            cand[off[h.e1]].skip.push_back(off[h.e2]);
            cand[off[h.e2]].skip.push_back(off[h.e1]);
        }
    }
    for (const auto& kt : chains) {
        const auto& s = kt.pieces;
        const int ns = int(s.size());
        for (int i = 0; i < ns; ++i) {
            if (!degenerate[s[i]] || (!kt.is_closed && (i == 0 || i == ns - 1))) continue;
            const int a = s[(i + ns - 1) % ns], b = s[(i + 1) % ns];
            if (opw[a].arc || opw[b].arc || off[a] < 0 || off[b] < 0) continue;
            cand[off[a]].skip.push_back(off[b]);
            cand[off[b]].skip.push_back(off[a]);
        }
    }
    for (const auto& kt : chains) {
        const auto& s = kt.pieces;
        if (!kt.is_closed) {
            const int a = s.front(), b = s.back();
            sector(opw[a].p,opw[a].p - np[a]*zd,offp[a],{a});
            sector(opw[b].q,offq[b],opw[b].q - nq[b]*zd,{b});
        }
    }
}

} // namespace wkern::face_exact
