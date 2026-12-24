// Checks on the input and on narrow gaps, and the construction of a solid for export.
#include "route/input_check.h"
#include "solids/cut_cell.h"
#include "core/read_double.h"
#include <algorithm>
#include <cmath>

namespace wkern {
namespace {

using Point2 = std::array<Coord, 2>;

int side(const Point2& a, const Point2& b, const Point2& c) {
    // The difference of two input coordinates can already need more than 64 bits.
    return ((BigInt(b[0])-a[0])*(BigInt(c[1])-a[1])
          - (BigInt(b[1])-a[1])*(BigInt(c[0])-a[0])).sign();
}

bool cutting(const Point2& a, const Point2& b, const Point2& c, const Point2& d) {
    for (int k = 0; k < 2; ++k)
        if (std::max(a[k],b[k]) < std::min(c[k],d[k]) ||
            std::max(c[k],d[k]) < std::min(a[k],b[k])) return false;
    // For collinear sides the overlap test above suffices.
    return side(a,b,c)*side(a,b,d) <= 0 && side(c,d,a)*side(c,d,b) <= 0;
}

void profile(const std::vector<Point2>& p, bool revolution) {
    auto n = p.size();
    if (n && p.front() == p.back()) --n; // explicitly closed input
    if (n < 3) throw Unsupported("too few profile points");
    for (std::size_t i = 0; i < n; ++i) {
        const auto& a = p[(i+n-1)%n];
        const auto& b = p[i];
        const auto& c = p[(i+1)%n];
        if (revolution && b[0] < 0)
            throw Unsupported("negative radius in a revolved profile");
        if (b == c) throw Unsupported("profile side without length");
        if (revolution && !b[0] && a[0] > 0 && c[0] > 0)
            throw Unsupported("isolated touch point of the profile on the axis of revolution");
        // The neighboring side may share only the common end point.
        if (!side(a,b,c) && (b < std::min(a,c) || b > std::max(a,c)))
            throw Unsupported("profile side runs back");
        for (std::size_t j = i+2; j < n; ++j) {
            if (!i && j == n-1) continue;
            if (cutting(b,c,p[j],p[(j+1)%n]))
                throw Unsupported("self-intersecting or self-touching profile");
        }
    }
}

void placement(const Placement& rotate) {
    bool axis = false;
    for (std::size_t j = 0; j < rotate.numbers.size(); ++j) {
        const auto& s = rotate.numbers[j];
        const auto end = s.data()+s.size();
        double x;
        auto r = read_double(s.data(),end,x);
        if (r.ec != std::errc{} || r.ptr != end || !std::isfinite(x))
            throw Unsupported("invalid placement");
        if (j < 3 && x != 0) axis = true;
    }
    if (!axis) throw Unsupported("zero rotation axis");
    if (rotate.inner) placement(*rotate.inner);
}

int sign(Coord x) { return (x > 0) - (x < 0); }

// A subdivision with one short extra edge can still read back well. Look for a positive gap or strip on a face
// with opposite edges that round to the same export points over a stretch of their length.
void check_slits(const BRep& b,const std::vector<Operation>& ops) {
    using namespace freeform::boundary;
    if (!b.freeform || !b.freeform->cut_bound || b.freeform->rotation) return;
    const auto& g=*b.freeform->cut_bound;
    const auto& m=g.model;
    const auto one=1/(number(b.freeform->unit)*1000);
    const auto scale=m.scale*one;
    const auto middle=m.origin*one;
    const auto step=CutCell::range(scale);
    const auto translation=std::array{CutCell::range(middle[0]),
        CutCell::range(middle[1]),CutCell::range(middle[2])};
    const auto& h=b.half_edges;
    struct StraightLine { Id begin,end; CutCell cell; };
    std::vector<StraightLine> lines;
    for (auto& f:b.faces) {
        const auto& d=m.d[f.surface.definition];
        if (d.shape!=Shape::box) continue;
        const auto n=d.w*f.sense;
        // On an axis plane the normal coordinate of both points is exactly equal, even when the interval bounds
        // lie just around zero.
        const bool axis_plane=ops[d.op].shape==Shape::box && !ops[d.op].rotation;
        lines.clear();
        for (auto l:f.loops) {
            const auto start=b.loops[l].begin;
            auto i=start;
            do {
                if (g.arcs[h[i].edge].branch->chart.line) {
                    // The interval over the two end points contains the whole straight line and all coordinates
                    // rounded to binary64.
                    StraightLine edge{h[i].begin,h[h[i].opposite].begin,{}};
                    for (int k=0;k<3;++k) {
                        auto a=CutCell::range(g.knots[edge.begin][k]);
                        auto e=CutCell::range(g.knots[edge.end][k]);
                        auto x=translation[k]+CutCell::I(std::min(a.l,e.l),std::max(a.h,e.h))*step;
                        edge.cell.low[k]=x.l; edge.cell.high[k]=x.h;
                    }
                    lines.push_back(edge);
                }
                i=h[i].next;
            } while (i!=start);
        }
        for (auto& [a,e,first]:lines) {
            const auto& p=g.knots[a];
            const auto u=g.knots[e]-p;
            for (auto& [c,r,second]:lines) {
                if (c==a || c==e || r==a || r==e || first.loose(second)) continue;
                const auto& q=g.knots[c];
                const auto v=g.knots[r]-q;
                if (in(u,v).sign()!=-1) continue;
                auto vv=in(v,v);
                if (vv.sign()!=1) continue;
                V prior{};
                int flank=0;
                bool proof=true;
                for (double t:{.25,.5}) {
                    auto x=p+u*t;
                    auto s=in(x-q,v)/vv;
                    if (s.sign()!=1 || (1-s).sign()!=1) { proof=false; break; }
                    auto y=q+v*s;
                    // The material lies to the left of both oriented sides. The same strict sign at both ends
                    // also shows that the strip between them closes nowhere.
                    int z=in(n,cross(u,y-x)).sign();
                    if (!z || (flank && flank!=z) || in(n,cross(v,x-y)).sign()!=z) {
                        proof=false;
                        break;
                    }
                    flank=z;
                    bool other=false;
                    for (int k=0;k<3;++k) {
                        if (axis_plane && n[k].sign()) continue;
                        auto l=middle[k]+x[k]*scale;
                        auto h0=middle[k]+y[k]*scale;
                        if (!one_blend(l,h0)) { proof=false; break; }
                        other|=prior[k].h!=l.h;
                        prior[k]=l;
                    }
                    if (!proof || (t==.5 && !other)) { proof=false; break; }
                }
                if (proof) throw Unsupported(flank>0
                    ? "positive strip width is lost when rounding in mm to binary64"
                    : "positive gap width is lost when rounding in mm to binary64");
            }
        }
    }
}

} // namespace

void check_input(const std::vector<Operation>& ops) {
    if (ops.empty() || ops.front().kind != OpKind::base)
        throw Unsupported("base missing");
    for (const auto& b : ops) {
        if (&b != &ops.front() && b.kind == OpKind::base)
            throw Unsupported("second base in the recipe");
        if (b.rotation) placement(*b.rotation);
        if (b.kind == OpKind::chamfer || b.kind == OpKind::fillet || b.kind == OpKind::fillet_all) {
            // The profile points of an edge selection form no polygon.
            if (b.radius <= 0) throw Unsupported("non-positive edge size");
            continue;
        }
        const auto* f = b.fine.get();
        if (b.unit <= 0 || (f && f->denominator.sign() <= 0))
            throw Unsupported("invalid unit");
        const int radius = f ? f->radius.sign() : sign(b.radius);
        switch (b.shape) {
        case Shape::rev:
            profile(b.profile, true);
            break;
        case Shape::prism:
            profile(b.profile, false);
            if (b.sizes[b.axis] <= 0) throw Unsupported("non-positive prism length");
            break;
        case Shape::box:
            for (int j = 0; j < 3; ++j)
                if ((f ? f->sizes[j].sign() : sign(b.sizes[j])) <= 0)
                    throw Unsupported("non-positive block size");
            break;
        case Shape::sphere:
            if (radius <= 0) throw Unsupported("non-positive sphere radius");
            break;
        case Shape::cyl:
        case Shape::cone: {
            const int end = f ? f->end_radius.sign() : sign(b.end_radius);
            const bool zero = f ? std::all_of(f->direction.begin(),f->direction.end(),
                [](const BigInt& x){ return !x.sign(); }) : b.direction == Point{};
            if ((f ? f->length.sign() : sign(b.length)) <= 0 || zero)
                throw Unsupported("invalid length or axis of a cylinder or cone");
            if (radius < 0 || end < 0 || (!radius && (b.shape == Shape::cyl || !end)))
                throw Unsupported("invalid radius of a cylinder or cone");
            break;
        }
        case Shape::torus:
            if (b.end_radius <= 0 || b.radius <= 0 ||
                b.angles[0] >= b.angles[1] || compare(BigInt(b.angles[1])-b.angles[0],360000) > 0)
                throw Unsupported("invalid torus or angle bounds");
            break;
        }
    }
}

// The STEP output declares an uncertainty of 1e-9. If a loop, after contracting its edges shorter than that
// uncertainty, falls back to two straight edges between the same points (or fewer), the face has no width: a
// tangency the kernel did not decide, e.g. with an approximated tangent plane. Refuse then instead of writing
// an invalid solid.
void check_resolution(const BRep& b) {
    using namespace freeform::boundary;
    if (!b.freeform || !b.freeform->cut_bound) return;
    const auto& g=*b.freeform->cut_bound;
    const S scale=g.model.scale*(1/(number(b.freeform->unit)*1000));
    const S bound2(1e-18);
    const auto& h=b.half_edges;
    for (auto& l:b.loops) {
        std::size_t n=0,long_len=0;
        bool straight=true;
        Id i=l.begin;
        do {
            const auto d=g.knots[h[h[i].next].begin]-g.knots[h[i].begin];
            ++n;
            if ((in(d,d)*scale*scale-bound2).sign()==1) {
                ++long_len;
                straight=straight && g.arcs[h[i].edge].branch->chart.line;
            }
            i=h[i].next;
        } while (i!=l.begin && n<=h.size());
        if (long_len<n && long_len<=2 && straight)
            throw Unsupported("face narrower than the STEP uncertainty (1e-9): undecided tangency");
    }
}

BRep build_for_export(const std::vector<Operation>& ops) {
    check_input(ops);
    BRep b;
    try { b=build(ops); }
    catch (const Unsupported&) {
        // The ordinary reader also keeps series with several drill axes on the build() route. For an unresolved
        // lateral intersection the free intersection chart can process the same surfaces after all.
        if (ops.front().general) throw;
        auto bound=freeform::cut_edge(ops,true);
        if (!bound) throw;
        b=std::move(*bound);
    }
    if (b.faces.empty()) throw Unsupported("empty solid");
    auto error=check(b);
    if (!error.empty()) throw Unsupported(error);
    if (b.freeform && b.freeform->ring_section)
        throw Unsupported("oblique torus section needs two loops of a quartic in STEP");
    check_slits(b,ops);
    check_resolution(b);
    return b;
}

} // namespace wkern
