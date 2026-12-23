// Offset of paths in a plane (see concrete.h): what a path is, made exact once, for the exact offset of segments and arcs
// (src/exact/path_offset.h), and its result as curves again.
#include "concrete_parity.h"
#include "../src/core/libm.h"
#include "../src/exact/arc_spline.h"
#include "../src/exact/arrangement.h"
#include "../src/exact/path_offset.h"
#include "filter.h"
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <optional>
#include <utility>
#include <vector>

namespace concrete {
using namespace parity;

namespace {
namespace fx=wkern::face_exact;
using wkern::free11::cross;
using wkern::free11::dot;
using wkern::free11::norm;
constexpr double resolution=nurbs::Solid::resolution;

double coordinate(NP p,int k) { return k==0?p.x:k==1?p.y:p.z; }
NP axis(int k,double v=1) { return {k==0?v:0,k==1?v:0,k==2?v:0}; }

// ---------------------------------------------------------------- the plane
// The plane through o with the axes x and y, perpendicular and counterclockwise about n.
struct Frame {
    NP o,x,y,n;
    double size=0; // the largest distance between two points of the path, about
    P in(double r,double t) const { return cp(o+x*r+y*t); }
};
std::vector<NP> samples(const std::vector<nurbs::Loop>& loops) {
    std::vector<NP> q;
    for (auto& loop:loops) for (auto& c:loop) for (int i=0;i<=16;++i) q.push_back(c(i/16.));
    return q;
}
NP farthest(const std::vector<NP>& q,NP from) {
    return *std::max_element(q.begin(),q.end(),[&](NP a,NP b) { return norm(a-from)<norm(b-from); });
}
// The normal of an open path, on the side of the given one. A straight path lies in the plane perpendicular to the given normal.
NP normal_of(const std::vector<NP>& q,P given,bool sides) {
    const NP a=q.front(),b=farthest(q,a);
    require(norm(b-a)>resolution,"offset: a path without length");
    const NP u=(b-a)/norm(b-a),g=np(unit(given,"offset"));
    NP w{};
    for (auto& x:q) if (const NP k=cross(u,x-a);norm(k)>norm(w)) w=k;
    if (norm(w)<=1e-9*norm(b-a)) {
        NP n=g-u*dot(g,u);
        require(!sides || norm(n)>=1-1e-9,"offset: the normal is not perpendicular to the path");
        for (int k=0;k<3 && norm(n)<.5;++k) n=cross(u,axis(k));
        return n/norm(n);
    }
    const NP n=w/norm(w);
    require(!sides || std::abs(dot(n,g))>1e-9,"offset: the normal lies in the plane of the path, so left and right have no meaning");
    return dot(n,g)<0?n*-1.:n;
}
// In a plane parallel to two axes of space the coordinates are those of space, without rounding.
Frame frame(const std::vector<nurbs::Loop>& loops,NP n) {
    const auto q=samples(loops);
    Frame f;
    f.o=q.front(); f.n=n;
    const NP far=farthest(q,f.o);
    f.size=norm(farthest(q,far)-far);
    const double noise=1e-13*std::max(1.,f.size);
    for (int k=0;k<3;++k) {
        const double v=coordinate(f.o,k);
        if (std::abs(coordinate(n,k))<.9 || !std::all_of(q.begin(),q.end(),[&](NP p) { return std::abs(coordinate(p,k)-v)<=noise; })) continue;
        const bool up=coordinate(n,k)>0;
        f.o=axis(k,v); f.n=axis(k,up?1:-1);
        f.x=axis((k+(up?1:2))%3); f.y=axis((k+(up?2:1))%3);
        return f;
    }
    f.x=(far-f.o)/norm(far-f.o);
    f.y=cross(n,f.x);
    for (auto& p:q) require(std::abs(dot(p-f.o,n))<=1e-9*std::max(1.,f.size),"offset: the path does not lie in one plane");
    return f;
}

// A refusal at a point of the plane names the point in space.
template<class F> auto in_space(const Frame& f,F run) -> decltype(run()) {
    try { return run(); }
    catch (const fx::RefusedAt& e) {
        const P p=f.in(e.r,e.t);
        char at[96];
        std::snprintf(at,sizeof at,"(%.9g, %.9g, %.9g)",p.x,p.y,p.z);
        throw Error("offset: "+e.before+at+e.after);
    }
}

// ---------------------------------------------------------------- the path made exact
// A coordinate that lies on the micrometre grid up to a rounding is that point of the grid, any other the double itself. After
// this nothing is rounded any more.
fx::Ex exact(double x,double noise) {
    const double grid=std::round(x*1e6);
    if (std::abs(x-grid/1e6)<=noise) return fx::Ex(fx::Q(algebra::BigInt(std::int64_t(grid)),algebra::BigInt(1000000)));
    return fx::Ex(algebra::filter::binary(x));
}
struct Exact {
    const Frame& f;
    double noise=1e-13*std::max(1.,f.size);
    fx::Pt operator()(NP p) const { return {exact(dot(p-f.o,f.x),noise),exact(dot(p-f.o,f.y),noise)}; }
};
// The arc from p to q about the point nearest to m that has the same distance to both. That moves the center along the chord, and the
// arc by no more than its part in the direction of the chord: for less than a half circle at most the sine of half the angle.
fx::Piece exact_arc(const fx::Pt& p,const fx::Pt& q,fx::Pt m,bool ccw) {
    if (fx::vgl(fx::inw(p-m,p-m),fx::inw(q-m,q-m))) {
        const fx::Pt mid=(p+q)/fx::Ex(2),l=fx::left(q-p);
        const fx::Pt on=mid+l*(fx::inw(m-mid,l)/fx::inw(l,l));
        const double chord=std::sqrt(fx::dbl(fx::inw(l,l))),moved=std::sqrt(fx::dbl(fx::inw(on-m,on-m)));
        const bool half=(fx::sign(fx::inw(on-mid,l))>=0)!=ccw; // or more
        const double sine=half?1:std::min(1.,chord/2/std::sqrt(fx::dbl(fx::inw(p-on,p-on))));
        require(moved*sine<=resolution,"offset: the ends of an arc lie at different distances from its center");
        m=on;
    }
    return fx::arc(m,fx::root(fx::inw(p-m,p-m)),p,q,ccw);
}

// A part of a path without creases; origin: the curve it comes from, counted over all paths.
struct Part {
    Arc a; int origin;
    bool free() const { return !a.m && !(a.c.g==1 && a.c.p.size()==2); }
};
bool smooth_join(const Part& a,const Part& b) {
    const NP u=a.a.c.touch(1.).second,v=b.a.c.touch(0.).second;
    return dot(u,v)>0 && norm(cross(u,v))<=1e-9*norm(u)*norm(v);
}
fx::Bezier flat_span(const nurbs::Curve& c,const Frame& f) {
    fx::Bezier b;
    for (auto& p:c.p) b.p.push_back({dot(p-f.o,f.x),dot(p-f.o,f.y)});
    b.w=c.w;
    return b;
}
struct Given {
    fx::Paths paths;
    std::vector<int> spline; // per piece, all paths in a row: the smooth free curve that it is an arc of, or -1
    double deviation=0;      // of those arcs
    int origins=0,splines=0;
};

std::vector<Part> parts_of(const nurbs::Loop& curves,double size,int& origin) {
    std::vector<Part> parts;
    for (auto& c:curves) {
        const bool point=c.g==1 && norm(c.p.back()-c.p.front())<=resolution;
        if (!point) for (auto& a:smooth_pieces(c,size)) parts.push_back({std::move(a),origin});
        ++origin;
    }
    require(!parts.empty(),"offset: a path without length");
    return parts;
}
// The ends of the parts, one more than there are parts; a closed path ends in the very numbers with which it begins.
std::vector<fx::Pt> nodes_of(const std::vector<Part>& parts,bool is_closed,const Exact& exactly) {
    std::vector<fx::Pt> node;
    for (auto& p:parts) node.push_back(exactly(p.a.c.p.front()));
    // The second half of a full circle starts opposite to the first.
    for (std::size_t i=1;i<parts.size();++i) {
        const auto &a=parts[i-1],&b=parts[i];
        if (a.origin==b.origin && a.a.m && b.a.m && norm(b.a.c.p.back()-a.a.c.p.front())<=resolution)
            node[i]=exactly(*a.a.m)*fx::Ex(2)-node[i-1];
    }
    node.push_back(is_closed?node.front():exactly(parts.back().a.c.p.back()));
    return node;
}
// The pieces of one path.
void add(const nurbs::Loop& curves,bool is_closed,const Frame& f,double tolerance,Given& out) {
    const Exact exactly{f};
    const auto parts=parts_of(curves,f.size,out.origins);
    const auto node=nodes_of(parts,is_closed,exactly);
    auto& pieces=out.paths.pieces.emplace_back();
    auto& from=out.paths.origin.emplace_back();
    auto put=[&](fx::Piece s,int curve,int spline) { pieces.push_back(std::move(s)); from.push_back(curve); out.spline.push_back(spline); };
    for (std::size_t i=0,e;i<parts.size();i=e) { // the parts from i to e are one line, one arc or one smooth free curve
        e=i+1;
        const Arc& a=parts[i].a;
        const int curve=parts[i].origin;
        if (parts[i].free()) {
            while (e<parts.size() && parts[e].free() && parts[e].origin==curve && smooth_join(parts[e-1],parts[e])) ++e;
            std::vector<fx::Bezier> smooth;
            for (std::size_t k=i;k<e;++k) for (auto& s:spans(parts[k].a.c)) smooth.push_back(flat_span(s,f));
            const auto arcs=fx::arc_spline(smooth,node[i],node[e],tolerance);
            for (auto& s:arcs.pieces) put(s,curve,out.splines);
            out.deviation=std::max(out.deviation,arcs.deviation);
            ++out.splines;
        } else if (!fx::equal(node[i],node[e])) {
            const bool ccw=a.m && dot(cross(a.c.p.front()-*a.m,a.c.touch(0.).second),f.n)>0;
            put(a.m?exact_arc(node[i],node[e],exactly(*a.m),ccw):fx::line(node[i],node[e]),curve,-1);
        }
    }
    require(!pieces.empty(),"offset: a path without length");
}

// ---------------------------------------------------------------- the result as curves
struct Flat {
    bool arc,ccw;
    double pr,pt,qr,qt,cr=0,ct=0,radius=0,angle=0,length=0;
    int origin=-1,index=0,spline=-1;
    bool joined=false; // smooth with the piece before it: arcs of one free curve, that follow each other there too
};
Flat flat(const fx::OffsetPiece& o,const Given& given) {
    const fx::Piece& s=o.s;
    Flat f{s.arc,s.ccw,fx::dbl(s.p.r),fx::dbl(s.p.t),fx::dbl(s.q.r),fx::dbl(s.q.t)};
    f.index=o.index;
    if (!o.corner) { f.origin=o.origin; f.spline=given.spline[std::size_t(o.index)]; }
    if (!s.arc) { f.length=wkern::dmath::hypot(f.qr-f.pr,f.qt-f.pt); return f; }
    const fx::Pt a=s.p-s.c,b=s.q-s.c;
    f.cr=fx::dbl(s.c.r); f.ct=fx::dbl(s.c.t); f.radius=fx::dbl(s.R);
    f.angle=wkern::dmath::atan2(fx::sense(s)*fx::dbl(fx::cross(a,b)),fx::dbl(fx::inw(a,b)));
    if (f.angle<0) f.angle+=2*wkern::pi_d;
    f.length=f.radius*f.angle;
    return f;
}
// What the pieces enclose, to the left positive.
double area(const std::vector<Flat>& pieces) {
    double a=0;
    const double r0=pieces.front().pr,t0=pieces.front().pt;
    for (auto& f:pieces) {
        a+=((f.pr-r0)*(f.qt-t0)-(f.pt-t0)*(f.qr-r0))/2;
        if (f.arc) a+=(f.ccw?1:-1)*f.radius*f.radius*(f.angle-wkern::dmath::sin(f.angle))/2;
    }
    return a;
}
nurbs::Curve curve(const Flat& s,const Frame& f) {
    const NP a=np(f.in(s.pr,s.pt)),b=np(f.in(s.qr,s.qt));
    // An arc of a nanoradian deviates less from its chord than a double can tell.
    if (!s.arc || s.angle<1e-9) return nurbs::line(a,b);
    return wkern::rolling_ball::sketch_arc(np(f.in(s.cr,s.ct)),f.n*(s.ccw?1.:-1.),a,b);
}
// Points within the resolution of a solid are one point: a piece shorter than that is left out, and so is a path that encloses less
// than a strip of that width. Decided on the finished result only.
std::optional<Path> curves(const fx::OffsetPath& path,const Given& given,const Frame& f) {
    std::vector<Flat> all,kept;
    for (auto& p:path.pieces) all.push_back(flat(p,given));
    auto follows=[](const Flat& a,const Flat& b) { return a.spline>=0 && a.spline==b.spline && std::abs(a.index-b.index)==1; };
    if (path.closed) {
        std::size_t i=0; // begin where no free curve runs on
        while (i<all.size() && follows(all[(i+all.size()-1)%all.size()],all[i])) ++i;
        std::rotate(all.begin(),all.begin()+std::ptrdiff_t(i%all.size()),all.end());
    }
    double length=0;
    bool runs_on=false; // since the last piece that was kept
    for (std::size_t i=0;i<all.size();++i) {
        const Flat& s=all[i];
        length+=s.length;
        runs_on=runs_on && follows(all[i-1],s);
        if (s.length>resolution) { kept.push_back(s); kept.back().joined=runs_on; runs_on=true; }
        else if (!kept.empty()) { kept.back().qr=s.qr; kept.back().qt=s.qt; }
    }
    if (kept.empty() || (path.closed && std::abs(area(all))<=resolution*length)) return std::nullopt;
    if (path.closed) { kept.back().qr=kept.front().pr; kept.back().qt=kept.front().pt; }
    const bool circle=path.closed && kept.size()==2 && kept[0].arc && kept[1].arc && kept[0].origin==kept[1].origin && kept[0].origin>=0 &&
        kept[0].spline<0;
    if (circle) { kept[0].qr=kept[0].pr; kept[0].qt=kept[0].pt; kept.pop_back(); }
    Path out;
    for (std::size_t i=0;i<kept.size();) {
        std::size_t e=i+1;
        while (e<kept.size() && kept[e].joined) ++e;
        if (e==i+1) out.push_back(api(curve(kept[i],f)));
        else {
            nurbs::Loop arcs;
            for (;i<e;++i) for (auto& s:spans(curve(kept[i],f))) arcs.push_back(s.g==1?nurbs::bezier({s.p[0],(s.p[0]+s.p[1])*.5,s.p[1]}):s);
            out.push_back(api(nurbs::chain(arcs)));
        }
        i=e;
    }
    return out;
}

// With a free curve the exact result lies between those at a distance `deviation` smaller and larger.
OffsetPaths result(const Given& given,const Frame& f,double distance,int side,Kind kind) {
    auto at=[&](double d) {
        std::vector<Path> out;
        for (auto& p:fx::offset_paths(given.paths,exact(d,1e-13*std::max(1.,f.size)),side,kind==Kind::intersection))
            if (auto c=curves(p,given,f)) out.push_back(std::move(*c));
        return out;
    };
    const double d=std::abs(distance),e=given.deviation;
    OffsetPaths out{at(d),e};
    if (e>0) {
        require(d>e,"offset: the tolerance is larger than the distance");
        require(at(d-e).size()==out.paths.size() && at(d+e).size()==out.paths.size(),
                "offset: within the tolerance the number of paths changes; a smaller tolerance decides");
    }
    return out;
}
void check(double distance,double tolerance) {
    require(std::isfinite(distance),"offset: the distance is not a number");
    require(tolerance>=1e-9 && std::isfinite(tolerance),"offset: a tolerance below 1e-9");
}
} // namespace

OffsetPaths offset_2d(const Path& path,double distance,Kind kind,Side side,P normal,double tolerance) {
    check(distance,tolerance);
    require(!path.empty(),"offset: no path");
    if (closed(path)) {
        require(side==Side::both,"offset: a closed path has an inside and an outside, chosen by the sign of the distance");
        return offset_2d(std::vector<Path>{path},distance,kind,tolerance);
    }
    if (distance==0) return {{path},0};
    return capture("offset",[&] {
        const std::vector<nurbs::Loop> loops{kernel(path)};
        const Frame f=frame(loops,normal_of(samples(loops),normal,side!=Side::both));
        const int z=side==Side::both?0:side==Side::left?1:-1;
        return in_space(f,[&] {
            Given g;
            g.paths.closed=false;
            add(loops.front(),false,f,tolerance,g);
            return result(g,f,distance,distance<0?-z:z,kind);
        });
    });
}
OffsetPaths offset_2d(const std::vector<Path>& region,double distance,Kind kind,double tolerance) {
    check(distance,tolerance);
    if (distance==0) return {region,0};
    return capture("offset",[&] {
        const auto loops=planar_loops(region,"offset");
        const Frame f=frame(loops.loops,loops.n);
        return in_space(f,[&] {
            Given g;
            for (auto& l:loops.loops) add(l,true,f,tolerance,g);
            return result(g,f,distance,distance>0?-1:1,kind);
        });
    });
}

double length(const Path& path) {
    // Gauss-Legendre with 8 points, halved until the halves agree.
    static constexpr std::array<std::array<double,2>,4> rule{{{0.1834346424956498,0.3626837833783620},{0.5255324099163290,0.3137066458778873},
                                                              {0.7966664774136267,0.2223810344533745},{0.9602898564975363,0.1012285362903763}}};
    struct Integral {
        const nurbs::Curve& c;
        double over(double a,double b) const {
            double s=0;
            for (auto& [x,w]:rule) for (int k:{-1,1}) s+=w*norm(c.touch((a+b)/2+k*x*(b-a)/2).second);
            return s*(b-a)/2;
        }
        double operator()(double a,double b,double whole,int depth) const {
            const double m=(a+b)/2,l=over(a,m),r=over(m,b);
            if (depth>=40 || std::abs(l+r-whole)<=1e-14*(l+r)) return l+r;
            return (*this)(a,m,l,depth+1)+(*this)(m,b,r,depth+1);
        }
    };
    double sum=0;
    const auto all=kernel(path);
    double size=0;
    for (auto& c:all) for (auto& p:c.p) size=std::max(size,norm(p-all.front().p.front()));
    for (auto& c:all) for (auto& a:smooth_pieces(c,size)) {
        std::vector<double> at{0};
        for (double t:a.c.k) if (t>at.back()) at.push_back(t);
        for (std::size_t i=0;i+1<at.size();++i) {
            const Integral f{a.c};
            sum+=f(at[i],at[i+1],f.over(at[i],at[i+1]),0);
        }
    }
    return sum;
}
}
