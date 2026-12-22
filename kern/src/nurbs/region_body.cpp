// Bodies from a plane region bounded by polynomial curves (exact/plane_region.h): extruded, twisted or revolved about z.
//
//   ["nurbs"], ["region", LOOPS], [["add" | "subtract" | "intersect", LOOPS] ...], [["subtract", DISK] ...], and one of
//     ["extrude_z", height]            the region in the plane z = 0
//     ["twist_z", height, degrees]     as well, at every height turned about z in proportion to it
//     ["revolve_z", 360]               the region in the plane of r = x and z = y
//
//   LOOPS   [outer boundary, hole, ...], in either direction. A boundary is a list of points [x, y] and curves {"x": [c0, c1,
//           ...], "y": [...]}: x = c0 + c1 t + c2 t^2 + ... for 0 <= t <= 1, or for "from" <= t <= "to"; straight lines join
//           each to the next.
//   DISK    {"center": [x, y], "radius": r}, inside what the region is by then; not to be revolved
//   A number is a JSON number, taken as the decimal it is, or a fraction in a text ("-12/7").
//
// Every decision about the region is exact. The twist is a homeomorphism of the slab 0 <= z <= height (it turns every plane
// into itself), so a twisted region never meets itself.
#include "nurbs/region_body.h"
#include "filter.h"
#include <algorithm>
#include <cmath>
#include <functional>
#include <string>
#include <utility>
#include <vector>

namespace wkern::nurbs {
namespace {
using exact::PlaneCurve;
using exact::Q;
using parameters::W;

struct Disk { Q x,y,r; };

exact::Point2 point2(const W& w) {
    require(w.kind=='[' && w.a.size()==2,"region: a point [x, y] or a curve expected");
    return {fraction(w.a[0]),fraction(w.a[1])};
}
exact::Loop2 read_loop(const W& w) {
    exact::Loop2 out;
    std::vector<std::pair<exact::Point2,exact::Point2>> ends; // of every item
    std::vector<int> curves;
    for (auto& item:w.a) {
        if (item.kind!='{') { const auto p=point2(item); ends.push_back({p,p}); curves.push_back(-1); continue; }
        const auto k=plane_curve(item);
        ends.push_back({k.at(Q()),k.at(Q(1))}); curves.push_back(int(out.size()));
        out.push_back(k);
    }
    exact::Loop2 loop;
    for (std::size_t i=0;i<ends.size();++i) {
        if (curves[i]>=0) loop.push_back(out[std::size_t(curves[i])]);
        const auto &a=ends[i].second,&b=ends[(i+1)%ends.size()].first;
        if (compare(a[0],b[0]) || compare(a[1],b[1])) loop.push_back(exact::segment(a,b));
    }
    return loop;
}
exact::Region2 read_region(const W& w) {
    exact::Region2 r;
    for (auto& l:w.a) r.push_back(read_loop(l));
    return r;
}

// One connected piece of the region: a counterclockwise boundary, clockwise holes, and disks taken out.
using Boundary=std::vector<exact::Side>;
struct Part { Boundary outer; std::vector<Boundary> holes; std::vector<Disk> disks; };

exact::Loop2 exactly(const Boundary& b) {
    exact::Loop2 l;
    for (auto& s:b) {
        std::vector<exact::Point2> p;
        for (auto& q:s) p.push_back({algebra::filter::binary(q[0]),algebra::filter::binary(q[1])});
        l.push_back(exact::bezier(p));
    }
    return l;
}
bool counterclockwise(const Boundary& b) { return exact::orientation(exactly(b))>0; }
std::vector<Part> connected(const std::vector<Boundary>& loops,const std::vector<Disk>& disks) {
    std::vector<Part> out;
    for (auto& l:loops) if (counterclockwise(l)) out.push_back({l,{},{}});
    // The innermost outer boundary around a point of a hole holds it.
    auto owner=[&](const exact::Point2& p) {
        Part* in=nullptr;
        for (auto& q:out) if (exact::contains({exactly(q.outer)},p))
            if (!in || exact::contains({exactly(in->outer)},exactly(q.outer)[0].at(Q(1,2)))) in=&q;
        require(in,"region: a hole outside its boundary");
        return in;
    };
    for (auto& l:loops) if (!counterclockwise(l)) owner(exactly(l)[0].at(Q(3,7)))->holes.push_back(l);
    for (std::size_t i=0;i<disks.size();++i) {
        const auto& d=disks[i];
        require(d.r.sign()>0,"region: disk without radius");
        for (std::size_t j=0;j<i;++j) {
            const Q x=d.x-disks[j].x,y=d.y-disks[j].y,r=d.r+disks[j].r;
            require(compare(x*x+y*y,r*r)>0,"region: two disks touch or overlap");
        }
        for (auto& l:loops) for (auto& c:exactly(l)) require(exact::farther(c,{d.x,d.y},d.r),"region: a disk reaches the boundary");
        Part* in=owner({d.x,d.y});
        for (auto& h:in->holes) require(!exact::contains({exactly(h)},{d.x,d.y}),"region: a disk in a hole");
        in->disks.push_back(d);
    }
    return out;
}

Curve curve(const exact::Side& s,bool upright=false) {
    std::vector<P> p;
    for (auto& q:s) p.push_back(upright?P{q[0],0,q[1]}:P{q[0],q[1],0});
    return bezier(p);
}
Curve circle(const Disk& d,bool forward) {
    const P m{d.x.value(),d.y.value(),0},x{d.r.value(),0,0},y{0,d.r.value(),0};
    Loop l;
    for (auto& [a,b]:{std::pair{x,y},{y,x*-1.},{x*-1.,y*-1.},{y*-1.,x}}) l.push_back(bezier({m+a,m+a+b,m+b},{1,std::sqrt(.5),1}));
    return forward?chain(l):times(chain(l));
}

// Every pole of a curve of the region goes along its own guide; all guides have the same knots and no weights.
Patch carried(const Curve& k,const std::function<Curve(P)>& guide) {
    Patch l;
    l.gv=k.g; l.kv=k.k;
    std::vector<Curve> g;
    for (std::size_t i=k.p.size();i-->0;) g.push_back(guide(k.p[i])); // backwards: outward is u x v with u going up
    for (auto& t:l.kv) t=1-t;
    std::reverse(l.kv.begin(),l.kv.end());
    l.gu=g[0].g; l.ku=g[0].k;
    for (std::size_t i=0;i<g[0].p.size();++i) {
        l.p.emplace_back(); l.w.emplace_back();
        for (std::size_t j=0;j<g.size();++j) { l.p.back().push_back(g[j].p[i]); l.w.back().push_back(k.w[k.w.size()-1-j]); }
    }
    return l;
}
void pull(Solid& g,const Part& part,const Q& height,const Q& degrees) {
    require(height.sign()>0,"region: positive height expected");
    const bool straight=!degrees.sign();
    // A guide spline has a limited number of knots: walls of at most one and a half turns above each other.
    const double angle=degrees.value()*pi/180;
    const int stages=std::max(1,int(std::ceil(std::abs(angle)/(3*pi))));
    const P up{0,0,height.value()/stages};
    std::vector<Loop> low,high; // seen from above, the region on the left
    auto side=[&](Curve k,bool turns) {
        low.back().push_back(k);
        for (int i=0;i<(turns?stages:1);++i) {
            const auto l=carried(k,[&](P p) { return !turns?line(p,p+P{0,0,height.value()}):straight?line(p,p+up):spiral(p,p+up,angle/stages); });
            if (straight && k.g==1) g.face({edge(l,0),edge(l,1),edge(l,2),edge(l,3)});
            else g.append(l);
            k=times(edge(l,1));
        }
        high.back().push_back(k);
    };
    auto loop=[&](const Boundary& b) {
        low.emplace_back(); high.emplace_back();
        for (auto& s:b) side(curve(s),true);
    };
    loop(part.outer);
    for (auto& b:part.holes) loop(b);
    for (auto& d:part.disks) {
        low.emplace_back(); high.emplace_back();
        side(circle(d,false),d.x.sign() || d.y.sign());
    }
    auto rest=[](const std::vector<Loop>& l) { return std::vector<Loop>(l.begin()+1,l.end()); };
    g.face(high[0],rest(high));
    for (auto& l:low) l=times(l);
    g.face(low[0],rest(low));
}

}

void turn_face(Solid& g,const Curve& k) {
    const auto l=rotate(k,0,2*pi);
    const P from=k.p.front(),to=k.p.back();
    if (k.g!=1 || from.z!=to.z) { g.append(l); return; }
    // A plane ring or disk.
    Loop at_from{edge(l,0)},at_to{times(edge(l,2))}; // counterclockwise from above
    const bool below=to.x>from.x; // the region above it
    Loop outer=below?times(at_to):at_from,inner=below?at_from:times(at_to);
    const bool ring=(below?from:to).x!=0;
    g.face(outer,ring?std::vector<Loop>{inner}:std::vector<Loop>{});
}

namespace {
void revolve(Solid& g,const Part& part) {
    require(part.disks.empty(),"region: a disk is not revolved");
    auto loop=[&](const Boundary& b) {
        const std::size_t n=b.size();
        auto axis=[&](const exact::Side& s) { return std::all_of(s.begin(),s.end(),[](auto& p) { return p[0]==0; }); };
        const auto exact_loop=exactly(b);
        for (std::size_t i=0;i<n;++i) {
            const auto& s=b[i];
            if (axis(s)) continue;
            // Off the axis but for an end that meets a piece of the axis.
            const bool from=s.front()[0]==0,to=s.back()[0]==0;
            require((!from || axis(b[(i+n-1)%n])) && (!to || axis(b[(i+1)%n])),"region: revolved it touches the axis in a point");
            require(exact::positive_between(exact_loop[i].c[0]),"region: revolved it crosses or touches the axis");
            turn_face(g,curve(s,true));
        }
    };
    loop(part.outer);
    require(part.holes.empty() || !g.parts,"region: several revolved parts, one with a hole");
    for (auto& h:part.holes) { g.cavities.push_back(Id(g.fields.size())); loop(h); }
}
}

algebra::Fraction fraction(const W& w) {
    require(w.kind=='#' || w.kind=='"',"number expected");
    try {
        const auto bar=w.s.find('/');
        if (w.kind=='#' || bar==std::string::npos) return parameters::fraction_from_text(w.s);
        return parameters::fraction_from_text(w.s.substr(0,bar))/parameters::fraction_from_text(w.s.substr(bar+1));
    } catch (const std::exception&) { throw Unsupported("not a number: "+w.s); }
}
exact::PlaneCurve plane_curve(const W& w) {
    PlaneCurve k;
    const char* names[]={"x","y"};
    for (int i=0;i<2;++i) {
        const W* c=w.field(names[i]);
        require(c && c->kind=='[' && !c->a.empty() && c->a.size()<=16,"curve: 1 to 16 coefficients of x and of y expected");
        for (auto& q:c->a) k.c[i].push_back(fraction(q));
    }
    const W *a=w.field("from"),*b=w.field("to");
    return k.part(a?fraction(*a):Q(),b?fraction(*b):Q(1));
}

bool region_body(Solid& g,const W& recipe) {
    const auto& ops=recipe.a;
    if (ops.size()<3 || ops[1].a.size()!=2 || ops[1].a[0].s!="region") return false;
    std::vector<exact::Region2> regions{read_region(ops[1].a[1])};
    std::vector<char> how;
    std::vector<Disk> disks;
    for (std::size_t i=2;i+1<ops.size();++i) {
        const auto& op=ops[i];
        require(op.a.size()==2,"region: operation with one operand expected");
        const auto& name=op.a[0].s;
        if (const W* r=op.a[1].field("radius")) {
            const W* c=op.a[1].field("center");
            require(name=="subtract" && c,"region: a disk can only be subtracted");
            const auto m=point2(*c);
            disks.push_back({m[0],m[1],fraction(*r)});
            continue;
        }
        require(disks.empty(),"region: disks come last");
        require(name=="add" || name=="subtract" || name=="intersect","region: add, subtract or intersect expected");
        how.push_back(name=="add"?'+':name=="subtract"?'-':'*');
        regions.push_back(read_region(op.a[1]));
    }
    const auto parts=connected(exact::boundary(regions,how),disks);
    g.parts=parts.size()>1;
    const auto& last=ops.back().a;
    for (auto& p:parts) {
        if (last.size()==2 && last[0].s=="extrude_z") pull(g,p,fraction(last[1]),{});
        else if (last.size()==3 && last[0].s=="twist_z") pull(g,p,fraction(last[1]),fraction(last[2]));
        else if (last.size()==2 && last[0].s=="revolve_z" && !compare(fraction(last[1]),Q(360))) revolve(g,p);
        else throw Unsupported("region: extrude_z, twist_z or a full revolve_z expected");
    }
    return true;
}
}
