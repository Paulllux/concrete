// See contact_patches.h.
#include "sweep/contact_patches.h"
#include "sweep/plane_curve.h"
#include "core/lanes.h"
#include "core/libm.h"
#include "core/threads.h"
#include <algorithm>
#include <map>
#include <tuple>
#include "core/instr.h"

namespace wkern::body_sweep {
namespace {
using lanes::Three;
using lanes::Two;
// Clenshaw over the rows, from the last one down to 0: v is the value of a row at b, w half its derivative.
struct AcrossRows {
    const Two onceA,twiceA,two=2.;
    P& x;
    P *xa,*xb;
    Three f1,f2,e1,e2,g1,g2;                           // value, derivative in a, derivative in b
    AcrossRows(double a,P& place,P* da,P* db):onceA(2*a-1),twiceA(2*(2*a-1)),x(place),xa(da),xb(db) {}
    void operator()(int i,const Three& v,const Three& w) {
        if (i>0) {
            if (xa) { const Three e=e1*twiceA-e2+f1*two; e2=e1; e1=e; }
            const Three t=f1*twiceA-f2+v; f2=f1; f1=t;
            if (xb) { const Three t2=g1*twiceA-g2+w; g2=g1; g1=t2; }
        } else {
            x=(f1*onceA-f2+v).point<P>();
            if (xa) *xa=((f1+e1*onceA-e2)*two).point<P>();
            if (xb) *xb=((g1*onceA-g2+w)*two).point<P>();
        }
    }
};
}
// Clenshaw in b per row. The rows do not wait for each other: two at a time, one per lane.
template<class F> void ContactPatch::rows(const std::vector<P>& c,double b,bool slopes,const F& row) const {
    const double zb=2*b-1;
    const Two once=zb,twice=2*zb,two=2.;
    struct Rows { Two x,y,z; };                        // of both rows; the last one alone stands in both lanes
    for (int i=na;i>=0;i-=2) {
        const P *q=&c[std::size_t(i*(nb+1))],*r=i>0?q-(nb+1):q;
        Rows b1,b2,s1,s2,v,w;
        const auto at=[&](int j) { return Rows{Two::load(&q[j].x,&r[j].x),Two::load(&q[j].y,&r[j].y),Two::load(&q[j].z,&r[j].z)}; };
        const auto step=[&](const Rows& p1,const Rows& p2,const Rows& plus,Two z) { return Rows{z*p1.x-p2.x+plus.x,z*p1.y-p2.y+plus.y,z*p1.z-p2.z+plus.z}; };
        for (int j=nb;j>0;--j) {
            if (slopes) { const Rows s=step(s1,s2,{two*b1.x,two*b1.y,two*b1.z},twice); s2=s1; s1=s; }
            const Rows t=step(b1,b2,at(j),twice); b2=b1; b1=t;
        }
        v=step(b1,b2,at(0),once);
        if (slopes) w={b1.x+once*s1.x-s2.x,b1.y+once*s1.y-s2.y,b1.z+once*s1.z-s2.z};
        row(i,{{v.x.low(),v.y.low()},v.z.low()},{{w.x.low(),w.y.low()},w.z.low()});
        if (i>0) row(i-1,{{v.x.high(),v.y.high()},v.z.high()},{{w.x.high(),w.y.high()},w.z.high()});
    }
}
void ContactPatch::series(const std::vector<P>& c,double a,double b,P& x,P* xa,P* xb) const {
    AcrossRows sum(a,x,xa,xb);
    rows(c,b,xb!=nullptr,[&](int i,const Three& v,const Three& w) { sum(i,v,w); });
}
ContactPatch::Line::Line(const ContactPatch& q,double b,bool slopes):value(std::size_t(q.na)+1),slope(slopes?value.size():0) {
    q.rows(q.c,b,slopes,[&](int i,const Three& v,const Three& w) {
        value[std::size_t(i)]=v;
        if (slopes) slope[std::size_t(i)]=w;
    });
}
void ContactPatch::Line::at(double a,P& x,P* xa,P* xb) const {
    AcrossRows sum(a,x,xa,xb);
    const Three none;
    for (int i=int(value.size())-1;i>=0;--i) sum(i,value[std::size_t(i)],xb?slope[std::size_t(i)]:none);
}

namespace {
constexpr double degree=3.14159265358979323846/180;
// One region: its curves, its plane of work, its pieces.
class Maker {
public:
    Maker(const ContactComplex& complex,const ContactRegion& it,std::size_t number,const PatchOptions& options)
        :C(complex),R(it),o(options),region(int(number)),first(((long long)number+1)<<24) {
        sheet=R.kind==ContactRegion::sheet;
        strip=R.kind==ContactRegion::strip;
        t0=C.levels[std::size_t(R.level)];
        if (!strip) span=panel().span;
        if (!sheet && !strip) moment=C.moments[std::size_t(R.level)];
        // Unit of every coordinate: the extent of the region in it, so that a region of 0.6 by 6 mm that lasts long looks square.
        P lo{1e300,1e300,1e300},hi{-1e300,-1e300,-1e300};
        for (std::size_t i=0;i<R.loop.size();++i) for (int j=0;j<=8;++j) {
            const P q=at(int(i),R.loop[i].s0+(R.loop[i].s1-R.loop[i].s0)*j/8);
            lo={std::min(lo.x,q.x),std::min(lo.y,q.y),std::min(lo.z,q.z)};
            hi={std::max(hi.x,q.x),std::max(hi.y,q.y),std::max(hi.z,q.z)};
        }
        const P e=hi-lo;
        const double wide=std::max(e.x,strip?0:e.y);
        unit={std::max(e.x,1e-2*wide),std::max(e.y,strip?1e-300:1e-2*wide),sheet?e.z:1};
    }
    std::vector<ContactPatch> run() {
        if (o.visible && strip && !convex_somewhere()) return {};
        Polygon p;
        for (std::size_t i=0;i<R.loop.size();++i) p.push_back({int(i),R.loop[i].s0,R.loop[i].s1});
        try { for (const Polygon& q:few_sides(p)) in_patches(q); }
        catch (const Bent&) {
            cuts.clear(); inner.clear(); made.clear();
            pieces=0;
            straight=true;
            for (Polygon& s:along_bends(std::move(p))) {
                span=beside_bends(s);
                for (const Polygon& q:few_sides(std::move(s))) in_patches(q);
            }
        }
        return std::move(made);
    }
private:
    // A patch that does not converge, on a face with knots where its shape bends too little for a cut through the whole face. An edge of
    // regression shows even that: such a region is cut there.
    struct Bent : Unsupported { using Unsupported::Unsupported; };
    bool straight=false;                               // it has been cut
    Span span{};                                       // the cells of the face in which the piece at hand lies
    const ContactComplex& C;
    const ContactRegion& R;
    const PatchOptions& o;
    int region;
    long long first;                                   // numbers of the curves inside this region
    bool sheet=false,strip=false;
    double t0=0;
    P unit{1,1,1};
    BodyMotion::Moment moment;                         // of a cap
    // The plane of work: the piece at hand runs counterclockwise around ez; the gradient of g has the sign side_of_plane along ez.
    P ex,ey,ez;
    double side_of_plane=1;
    // Curves: 0 .. loop size - 1 the links of the region, then cuts.
    struct Cut { Series<3> q; std::array<P,2> off; };
    std::vector<Cut> cuts;
    std::map<std::tuple<int,int,double>,long long> inner; // lines inside a four-sided piece: (piece, direction, place)
    int pieces=0;
    std::vector<ContactPatch> made;
    struct Piece { int curve; double s0,s1; };
    using Polygon=std::vector<Piece>;
    std::vector<Polygon> whole;                        // the four-sided pieces
    // Every cut is the best one by its own weight, which now and then leads into a dead end. Then the region is divided again, each time with
    // another choice in one place (limited discrepancy search, Harvey and Ginsberg 1995).
    struct Way {
        bool careful=false;                            // a bent cut looks for the flat vertex across from it and keeps off the sides
        bool unbent=false;                             // sides that turn far are split first
        int node=-1,rank=0;                            // at that cut the one of this rank
    } way;
    int node=0;
    static const std::vector<Way>& ways() {
        static const std::vector<Way> all=[] {
            std::vector<Way> r{{},{true,false},{true,true}};
            for (int rank=1;rank<6;++rank) for (int k=0;k<6;++k) for (bool unbent:{false,true}) r.push_back({true,unbent,k,rank});
            return r;
        }();
        return all;
    }

    // Seen along the edge with its first face on the left, the second face turns down on a convex edge.
    bool convex_somewhere() const {
        for (const ContactLink& l:R.loop) for (int j=0;j<=4;++j) {
            const ContactArc& a=C.arcs[std::size_t(l.arc)];
            const double s=l.s0+(l.s1-l.s0)*j/4,x=a.kind==ContactArc::belt?a.q(s)[0]:a.kind==ContactArc::path?l.place:s;
            std::array<double,3> p,d;
            rim().p(x,p,d);
            if (dot(cross(rim().normal(0,x),rim().normal(1,x)),P{d[0],d[1],d[2]})>0) return true;
        }
        return false;
    }
    const Panel& panel() const { return C.body.panels[std::size_t(R.panel)]; }
    const Rim& rim() const { return C.body.rims[std::size_t(R.rim)]; }
    Uv uv_of(const ContactLink& l,double s) const {
        const ContactArc& a=C.arcs[std::size_t(l.arc)];
        if (a.kind==ContactArc::across) return a.q(s);
        const HalfRim& h=panel().loop[std::size_t(l.place)];
        return C.body.rims[std::size_t(h.rim)].side[h.side].uv(a.kind==ContactArc::belt?a.q(s)[0]:s);
    }
    // A point of a curve in the coordinates of the region (sheet: u, v, t; strip: parameter of the edge, t; cap: u, v), each in its unit.
    P at(int curve,double s) const {
        if (curve>=int(R.loop.size())) { const auto v=cuts[std::size_t(curve)-R.loop.size()].q(s); return {v[0],v[1],v[2]}; }
        const ContactLink& l=R.loop[std::size_t(curve)];
        const ContactArc& a=C.arcs[std::size_t(l.arc)];
        const double t=a.kind==ContactArc::belt?a.q(s)[1]:a.kind==ContactArc::pole?a.t:a.kind==ContactArc::path?C.levels[std::size_t(a.level)]+s*(C.levels[std::size_t(a.level)+1]-C.levels[std::size_t(a.level)]):C.levels[std::size_t(a.level)];
        if (strip) return {(a.kind==ContactArc::belt?a.q(s)[0]:a.kind==ContactArc::path?l.place:s)/unit.x,(t-t0)/unit.y,0};
        const Uv q=uv_of(l,s);
        return {q[0]/unit.x,q[1]/unit.y,sheet?(t-t0)/unit.z:0};
    }
    // The same point on the body, as exact as its owner knows it.
    P on_body(int curve,double s) const {
        if (curve>=int(R.loop.size())) {
            const P q=at(curve,s);
            const auto& off=cuts[std::size_t(curve)-R.loop.size()].off;
            return place(q)+off[0]*(1-s)+off[1]*s;
        }
        const ContactLink& l=R.loop[std::size_t(curve)];
        const ContactArc& a=C.arcs[std::size_t(l.arc)];
        if (a.kind==ContactArc::path) return C.body.vertices[std::size_t(a.vertex)];
        if (a.kind==ContactArc::across) return C.body.faces[std::size_t(panel().face)].place(a.q(s))+a.off[0]*(1-s)+a.off[1]*s;
        return C.body.rims[std::size_t(a.rim)].place(a.kind==ContactArc::belt?a.q(s)[0]:s);
    }
    Uv uv(P q) const { return {q.x*unit.x,q.y*unit.y}; }
    P place(P q) const { return strip?rim().place(q.x*unit.x):C.body.faces[std::size_t(panel().face)].place(uv(q)); }
    double time(P q) const { return t0+(strip?q.y*unit.y:q.z*unit.z); }
    BodyMotion::Moment when(P q) const { return sheet || strip?C.motion(time(q)):moment; }
    BodyMotion::Moment where(P q) const { return sheet || strip?C.motion.place(time(q)):moment; }   // for the position only
    long long number(int curve) const {
        if (curve>=int(R.loop.size())) return first+curve;
        const auto& l=R.loop[std::size_t(curve)];
        return C.arcs[std::size_t(l.arc)].kind==ContactArc::pole?-1:l.arc;
    }
    // Gradient of g in the coordinates of a sheet.
    P gradient(P q,double* value=nullptr) const {
        const auto x=C.on_face(panel().face,span,uv(q),C.motion(time(q)));
        if (value) *value=x.g;
        return {x.gu*unit.x,x.gv*unit.y,x.gt*unit.z};
    }
    // To the sheet, across the plane of work: a piece is a graph over its plane, so what holds in the plane holds on the sheet.
    P settle(P q) const {
        double g;
        const P start=q;
        double w=0;
        for (int i=0;i<40;++i) {
            const P slope=gradient(q,&g);
            const double k=dot(slope,ez);
            require(k*side_of_plane>.02*norm(slope),"envelope: sheet turns too far within one piece");
            const double dw=-g/k;
            w+=dw;
            q=start+ez*w;
            if (instr::abs(dw)<1e-13*(1+instr::abs(w))) return q;
        }
        return q;
    }
    // The plane in which a piece is looked at: across the axis of the narrowest cone around the gradients along its outline. That axis is
    // the center of the smallest ball around their directions (Badoiu and Clarkson 2003: step to the farthest point, by 1/(i+1)).
    void set_plane(const Polygon& p) {
        if (sheet) {
            std::vector<P> way;
            P z;
            for (const Piece& s:p) for (int j=0;j<=8;++j) {
                const P g=gradient(at(s.curve,s.s0+(s.s1-s.s0)*(j+.02)/8.04));
                way.push_back(g/norm(g));
                z=z+way.back();
            }
            z=z/double(way.size());
            for (int i=1;i<=100;++i) {
                const P far=*std::max_element(way.begin(),way.end(),[&](const P& a,const P& b) { return norm(a-z)<norm(b-z); });
                z=z+(far-z)/(i+1.);
            }
            side_of_plane=-C.body.faces[std::size_t(panel().face)].flip;
            z=z*(side_of_plane/norm(z));
            ez=z;
            const P a=instr::abs(z.x)<.6?P{1,0,0}:P{0,1,0};
            ex=a-z*dot(a,z);
            ex=ex/norm(ex);
            ey=cross(z,ex);
            return;
        }
        ex={1,0,0}; ey={0,1,0};
        double area=0;
        P last=at(p.back().curve,p.back().s1);
        for (const Piece& s:p) for (int j=1;j<=16;++j) {
            const P q=at(s.curve,s.s0+(s.s1-s.s0)*j/16);
            area+=last.x*q.y-last.y*q.x;
            last=q;
        }
        if (area<0) ey.y=-1;
    }
    Xy flat(P q) const { return {dot(q,ex),dot(q,ey)}; }
    Xy flat(int curve,double s) const { return flat(at(curve,s)); }

    // ---------------------------------------------------------------- division into four-sided pieces
    // Whether a shape will do is a matter of its affine class: a long thin triangle is as good as a round one. So the outline is seen
    // after the affine map that makes it equally wide in all directions.
    struct Outline {
        double xx=1,xy=0,yy=1;                         // that map, symmetric
        Xy map(Xy q) const { return {xx*q[0]+xy*q[1],xy*q[0]+yy*q[1]}; }
        std::vector<std::vector<Xy>> line;             // per side, from its start to its end
        std::vector<double> angle;                     // inside, at the start of every side
        std::vector<Xy> out;                           // directions at the start of the sides
        double size=0;
    };
    static constexpr int fine=12;
    Outline outline(const Polygon& p) const {
        Outline r;
        Xy m{0,0};
        double xx=0,xy=0,yy=0,k=0;
        for (const Piece& s:p) {
            r.line.emplace_back();
            for (int j=0;j<=fine;++j) {
                const Xy q=flat(s.curve,s.s0+(s.s1-s.s0)*j/fine);
                r.line.back().push_back(q);
                m[0]+=q[0]; m[1]+=q[1]; ++k;
            }
        }
        m[0]/=k; m[1]/=k;
        for (const auto& l:r.line) for (const Xy& q:l) { const double x=q[0]-m[0],y=q[1]-m[1]; xx+=x*x/k; xy+=x*y/k; yy+=y*y/k; }
        // The inverse root of a symmetric matrix M: (M + sqrt(det) I) / sqrt(trace + 2 sqrt(det)) is its root.
        const double det=instr::sqrt(std::max(xx*yy-xy*xy,1e-24*(xx+yy)*(xx+yy))),w=instr::sqrt(xx+yy+2*det);
        r.xx=(yy+det)/(w*det); r.xy=-xy/(w*det); r.yy=(xx+det)/(w*det);
        Xy lo{1e300,1e300},hi{-1e300,-1e300};
        for (auto& l:r.line) {
            for (Xy& q:l) {
                q=r.map(q);
                for (std::size_t d=0;d<2;++d) { lo[d]=std::min(lo[d],q[d]); hi[d]=std::max(hi[d],q[d]); }
            }
        }
        r.size=dmath::hypot(hi[0]-lo[0],hi[1]-lo[1]);
        for (std::size_t i=0;i<p.size();++i) {
            const Piece &s=p[i],&q=p[(i+p.size()-1)%p.size()];
            const double d=1e-3;
            const Xy a=r.line[i][0],b=r.map(flat(s.curve,s.s0+(s.s1-s.s0)*d)),e=r.map(flat(q.curve,q.s1-(q.s1-q.s0)*d));
            const Xy out{b[0]-a[0],b[1]-a[1]},in{a[0]-e[0],a[1]-e[1]};
            r.out.push_back(out);
            const double turn=dmath::atan2(in[0]*out[1]-in[1]*out[0],in[0]*out[0]+in[1]*out[1]);
            r.angle.push_back(180*degree-turn);
        }
        return r;
    }
    // A side that turns by more than 120 degrees is no side of a four-sided piece: it becomes parts that turn by at most 100 degrees.
    struct End { std::size_t side; double x; };        // x = 0: the vertex at the start of the side, otherwise a point on the side
    // One piece, each time with another way to cut it until one succeeds.
    void in_patches(const Polygon& p) {
        const auto cuts0=std::ptrdiff_t(cuts.size()),made0=std::ptrdiff_t(made.size());
        const auto inner0=inner;
        const int pieces0=pieces;
        std::string why;
        for (const Way& w:ways()) {
            way=w;
            whole.clear();
            try {
                node=0;
                divide(way.unbent?without_bows(p):p,0);
                for (const Polygon& q:whole) { set_plane(q); patch(q); }
                return;
            } catch (const Bent&) { throw; }
            catch (const Unsupported& e) { if (why.empty()) why=e.what(); }
            cuts.erase(cuts.begin()+cuts0,cuts.end());
            made.erase(made.begin()+made0,made.end());
            inner=inner0;
            pieces=pieces0;
        }
        // Many short sides in a bent strip lead every one of those choices astray; short cuts across it do not.
        constexpr std::size_t least=5;
        if (p.size()<=least) throw Unsupported(why);
        for (const Polygon& q:few_sides(p,least,least)) in_patches(q);
    }
    const std::vector<double>& bends(std::size_t d) const { return C.body.faces[std::size_t(panel().face)].bends[d]; }
    // A sheet cut along the knot lines of its face where that bends. On such a line one parameter stands still, so the cut is a contact curve
    // in the plane of the other one and time.
    std::vector<Polygon> along_bends(Polygon p) {
        std::vector<Polygon> ready,todo{std::move(p)};
        while (!todo.empty()) {
            const Polygon q=std::move(todo.back());
            todo.pop_back();
            bool whole_now=true;
            for (std::size_t d=0;d<2 && whole_now;++d) for (double at:bends(d)) {
                const auto cross=crossings(q,d,at/(d?unit.y:unit.x));
                if (cross.empty()) continue;
                for (Polygon& part:cut_at(q,d,at/(d?unit.y:unit.x),cross)) todo.push_back(std::move(part));
                whole_now=false;
                break;
            }
            if (whole_now) ready.push_back(q);
        }
        return ready;
    }
    // The cells of the panel on the same side of all those lines as the piece. On such a line itself a place would go with either one.
    Span beside_bends(const Polygon& p) const {
        Span r=panel().span;
        for (std::size_t d=0;d<2;++d) {
            double sum=0;
            int n=0;
            for (const Piece& s:p) for (int j=0;j<8;++j,++n) sum+=uv(at(s.curve,s.s0+(s.s1-s.s0)*j/8))[d];
            const auto& knots=C.body.faces[std::size_t(panel().face)].knots[d];
            for (double x:bends(d)) {
                const int k=int(std::lower_bound(knots.begin(),knots.end(),x)-knots.begin());
                if (sum>x*n) r[2*d]=std::max(r[2*d],k); else r[2*d+1]=std::min(r[2*d+1],k-1);
            }
        }
        return r;
    }
    // Where the outline passes from one side of the line to the other.
    std::vector<End> crossings(const Polygon& p,std::size_t d,double line) const {
        constexpr int n=64;
        constexpr double on=1e-9;
        auto height=[&](std::size_t i,double x) { const P q=at(p[i].curve,value(p[i],x)); return (d?q.y:q.x)-line; };
        struct Place { std::size_t side; int j; double h; };
        std::vector<Place> off;                        // the places that do not lie on it
        for (std::size_t i=0;i<p.size();++i) for (int j=0;j<=n;++j) if (const double h=height(i,double(j)/n); instr::abs(h)>on) off.push_back({i,j,h});
        std::vector<End> r;
        for (std::size_t k=0;k<off.size();++k) {
            const Place &a=off[k?k-1:off.size()-1],&b=off[k];
            if ((a.h<0)==(b.h<0)) continue;
            if (a.side!=b.side) {
                require((a.side+1)%p.size()==b.side,"envelope: contact sheet with a side along a knot line");
                r.push_back({b.side,0});
                continue;
            }
            double lo=double(a.j)/n,hi=double(b.j)/n;
            for (int i=0;i<60;++i) { const double m=.5*(lo+hi); ((height(a.side,m)<0)==(a.h<0)?lo:hi)=m; }
            r.push_back({a.side,.5*(lo+hi)});
        }
        return r;
    }
    std::array<Polygon,2> cut_at(const Polygon& p,std::size_t d,double line,const std::vector<End>& cross) {
        auto lift=[&](double w,double z) { return d?P{w,line,z}:P{line,w,z}; };
        const PlaneFunction f=[&](double w,double z) {
            double g;
            const P s=gradient(lift(w,z),&g);
            return std::array<double,3>{g,d?s.x:s.y,s.z};
        };
        std::vector<Xy> node;
        for (const End& e:cross) { const P q=at(p[e.side].curve,value(p[e.side],e.x)); node.push_back({d?q.x:q.y,q.z}); }
        // Into the piece: to the left of its outline.
        set_plane(p);
        const End& e=cross.front();
        const Piece &out=p[e.side],&in=e.x==0?p[(e.side+p.size()-1)%p.size()]:out;
        const double s=value(p[e.side],e.x),so=s+1e-4*(out.s1-out.s0),si=(e.x==0?in.s1:s)-1e-4*(in.s1-in.s0);
        const Xy m=flat(out.curve,s),a=flat(out.curve,so),b=flat(in.curve,si);
        const auto g=f(node[0][0],node[0][1]);
        Xy way{-g[2],g[1]};
        const P up=lift(way[0],way[1])-lift(0,0);
        const Xy l=flat(up);
        auto turn=[&](Xy v) {                          // counterclockwise from the outgoing side
            const Xy o{a[0]-m[0],a[1]-m[1]};
            const double w=dmath::atan2(o[0]*v[1]-o[1]*v[0],o[0]*v[0]+o[1]*v[1]);
            return w<0?w+360*degree:w;
        };
        if (turn(l)>turn({b[0]-m[0],b[1]-m[1]})) way={-way[0],-way[1]};
        std::size_t to=0;
        const auto arc=smooth_arc(f,trace(f,node,0,way,1./24,to),{1,1},{0,0});
        Cut k;
        k.q=Series<3>::fit([&](double x) { const auto v=arc(x); const P q=lift(v[0],v[1]); return std::array<double,3>{q.x,q.y,q.z}; },arc.cut,2e-12,1e-6,"envelope: cut along a knot line too rough for its interpolant");
        const End ends[2]={e,cross[to]};
        for (std::size_t i=0;i<2;++i) { const Piece& c=p[ends[i].side]; const double x=value(c,ends[i].x); k.off[i]=on_body(c.curve,x)-place(at(c.curve,x)); }
        cuts.push_back(std::move(k));
        return parts(p,ends[0],ends[1],int(R.loop.size()+cuts.size())-1);
    }
    // A region with very many sides, such as a face around engraved letters, first in pieces of few: by short cuts from a vertex to another one
    // or to the nearest point of a side, that leave about as much on either side. divide() weighs every pair of ends against all sides and
    // goes no deeper than a piece of some tens of sides.
    // Only if it has more than `many` sides, and then down to `few`.
    std::vector<Polygon> few_sides(Polygon p,std::size_t many=16,std::size_t few=8) {
        std::vector<Polygon> ready;
        if (p.size()<=many) { ready.push_back(std::move(p)); return ready; }
        std::vector<Polygon> todo{std::move(p)};
        while (!todo.empty()) {
            const Polygon q=std::move(todo.back());
            todo.pop_back();
            if (q.size()<=few) { ready.push_back(q); continue; }
            set_plane(q);
            const Outline L=outline(q);
            const auto [a,b]=short_cut(q,L);
            for (Polygon& part:split(q,a,b)) todo.push_back(std::move(part));
        }
        return ready;
    }
    std::pair<End,End> short_cut(const Polygon& p,const Outline& L) const {
        const std::size_t n=p.size();
        struct Try { double rank; End a,b; };
        std::vector<Try> all;
        auto offer=[&](std::size_t i,End e,Xy at) {
            const double l=dmath::hypot(at[0]-L.line[i][0][0],at[1]-L.line[i][0][1]);
            const std::size_t between=(e.side+n-i)%n+(e.x!=0?1:0);
            const double off=instr::abs(2*double(between)/double(n)-1);
            if (std::min(between,n-between)>=2) all.push_back({l/L.size+.5*off*off,{i,0},e});
        };
        for (std::size_t i=0;i<n;++i) for (std::size_t j=0;j<n;++j) {
            if (j==i || (j+1)%n==i) continue;
            if (i<j) offer(i,{j,0},L.line[j][0]);
            int at=0;
            double least=1e300;
            for (int k=0;k<=fine;++k) {
                const double d=dmath::hypot(L.line[j][std::size_t(k)][0]-L.line[i][0][0],L.line[j][std::size_t(k)][1]-L.line[i][0][1]);
                if (d<least) { least=d; at=k; }
            }
            if (at>0 && at<fine) offer(i,{j,double(at)/fine},L.line[j][std::size_t(at)]);
        }
        std::stable_sort(all.begin(),all.end(),[](const Try& a,const Try& b) { return a.rank<b.rank; });
        // The best of the first few that are possible at all.
        const Try* best=nullptr;
        double least=1e300;
        int found=0;
        for (const Try& t:all) {
            const double w=weigh(p,L,t.a,t.b);
            if (!(w<1e300)) continue;
            if (w+4*t.rank<least) { least=w+4*t.rank; best=&t; }
            if (++found==12) break;
        }
        require(best,"envelope: region without a cut");
        return {best->a,best->b};
    }
    Polygon without_bows(const Polygon& p) {
        set_plane(p);
        const Outline L=outline(p);
        Polygon r;
        for (std::size_t i=0;i<p.size();++i) {
            const auto& l=L.line[i];
            std::array<double,fine> turned{};              // up to the middle of every stretch
            for (std::size_t j=1;j<fine;++j) {
                const Xy a{l[j][0]-l[j-1][0],l[j][1]-l[j-1][1]},b{l[j+1][0]-l[j][0],l[j+1][1]-l[j][1]};
                turned[j]=turned[j-1]+instr::abs(dmath::atan2(a[0]*b[1]-a[1]*b[0],a[0]*b[0]+a[1]*b[1]));
            }
            const int parts=turned.back()>120*degree?int(turned.back()/(100*degree))+1:1;
            double from=p[i].s0;
            for (int k=1;k<parts;++k) {
                const auto j=std::lower_bound(turned.begin(),turned.end(),turned.back()*k/parts)-turned.begin();
                const double to=value(p[i],double(j)/fine);
                r.push_back({p[i].curve,from,to});
                from=to;
            }
            r.push_back({p[i].curve,from,p[i].s1});
        }
        return r;
    }
    static bool is_flat(double angle) { return angle>160*degree; }
    // Expected number of four-sided pieces: by the number of real corners, and every flat one asks for a cut of its own.
    static double cost(int sides,int flats) {
        const int corners=sides-flats;
        return (corners<=1?8:corners==2?6:corners==3?3:corners==4?1:(corners-1)/2)+flats;
    }
    void divide(const Polygon& p,int depth) {
        set_plane(p);
        const Outline L=outline(p);
        if (depth>=24) {
            std::string w="envelope: region cannot be divided into four-sided pieces; angles";
            for (double a:L.angle) w+=" "+std::to_string(int(a/degree));
            throw Unsupported(w);
        }
        const std::size_t n=p.size();
        int flats=0;
        for (double a:L.angle) flats+=is_flat(a);
        if (n==4 && !flats && valid(p,L)) { whole.push_back(p); return; }
        if (n==3 && !flats && star(p,L)) return;
        if (int(n)-flats==4 && flats && opposite(p,L,depth)) return;
        double best=1e300;
        End ba{},bb{};
        std::vector<End> ends;
        for (std::size_t i=0;i<n;++i) for (double x:{0.,.5,.3,.7}) ends.push_back({i,x});
        // From every vertex also the nearest point of every side that is not next to it.
        for (std::size_t i=0;i<n;++i) for (std::size_t j=0;j<n;++j) {
            if (j==i || (j+1)%n==i) continue;
            int at=0;
            double least=1e300;
            for (int k=0;k<=4*fine;++k) {
                const Xy q=place_of(p,L,{j,double(k)/(4*fine)});
                const double d=dmath::hypot(q[0]-L.line[i][0][0],q[1]-L.line[i][0][1]);
                if (d<least) { least=d; at=k; }
            }
            if (at>0 && at<4*fine) ends.push_back({j,double(at)/(4*fine)});
        }
        const bool other=way.node==node++;
        std::map<std::array<std::size_t,4>,std::tuple<double,End,End>> kind;   // the best cut between every two vertices or sides
        for (std::size_t i=0;i<ends.size();++i) for (std::size_t j=i+1;j<ends.size();++j) {
            const double w=weigh(p,L,ends[i],ends[j]);
            if (w<best) { best=w; ba=ends[i]; bb=ends[j]; }
            if (!other || !(w<1e300)) continue;
            const auto [it,fresh]=kind.try_emplace({ends[i].side,ends[i].x==0,ends[j].side,ends[j].x==0},w,ends[i],ends[j]);
            if (!fresh && w<std::get<0>(it->second)) it->second={w,ends[i],ends[j]};
        }
        if (other && !kind.empty()) {
            std::vector<std::tuple<double,End,End>> list;
            for (const auto& [k,c]:kind) list.push_back(c);
            std::stable_sort(list.begin(),list.end(),[](const auto& a,const auto& b) { return std::get<0>(a)<std::get<0>(b); });
            std::tie(best,ba,bb)=list[std::min(std::size_t(way.rank),list.size()-1)];
        }
        require(best<1e300,"envelope: region without a cut");
        cut(p,ba,bb,depth);
    }
    // Four real corners and flat ones in between: the region as one four-sided piece whose sides are chains. From a flat vertex the cut goes to
    // the point at the same share of the opposite chain, in the shape that the two other chains have.
    struct Chain { std::vector<std::size_t> side; std::vector<double> length; double whole=0; };
    // The place at a share of the length of a chain.
    End on_chain(const Chain& c,double share) const {
        double l=share*c.whole;
        for (std::size_t i=0;i<c.side.size();++i) {
            if (l<=c.length[i] || i+1==c.side.size()) return {c.side[i],std::min(std::max(l/c.length[i],0.),1.)};
            l-=c.length[i];
        }
        return {c.side[0],0};
    }
    // Does a bent cut leave one of its ends almost along the side there, or on the wrong side of it?
    bool grazes(const Polygon& p,const Outline& L,End a,End b,const std::array<P,2>& bump) const {
        const P d=spot(p,b)-spot(p,a);
        for (int end=0;end<2;++end) {
            const End e=end?b:a;
            // Derivative of the cut away from that end; see new_cut for its shape.
            const Xy v=L.map(flat(end?d*-1+bump[1]*9-bump[0]*4.5:d+bump[0]*9-bump[1]*4.5));
            const auto [one,two]=beside(p,L,e,v);
            if (std::min(one,two)<=5*degree) return true;
        }
        return false;
    }
    // Angles in e from the outgoing side to the direction v and from there to the incoming side, both counterclockwise.
    std::pair<double,double> beside(const Polygon& p,const Outline& L,End e,Xy v) const {
        Xy out;
        if (e.x==0) out=L.out[e.side];
        else {
            const Piece& s=p[e.side];
            const Xy q=L.map(flat(s.curve,s.s0+(s.s1-s.s0)*(e.x-1e-3))),r=L.map(flat(s.curve,s.s0+(s.s1-s.s0)*(e.x+1e-3)));
            out={r[0]-q[0],r[1]-q[1]};
        }
        const double one=dmath::atan2(out[0]*v[1]-out[1]*v[0],out[0]*v[0]+out[1]*v[1]);
        return {one,(e.x==0?L.angle[e.side]:180*degree)-one};
    }
    P spot(const Polygon& p,End e) const { return at(p[e.side].curve,value(p[e.side],e.x)); }
    bool opposite(const Polygon& p,const Outline& L,int depth) {
        const std::size_t n=p.size();
        std::vector<Chain> c;
        std::size_t start=0;
        while (is_flat(L.angle[start])) ++start;
        for (std::size_t k=0;k<n;++k) {
            const std::size_t i=(start+k)%n;
            if (!is_flat(L.angle[i])) c.emplace_back();
            double l=0;
            P last=at(p[i].curve,p[i].s0);
            for (int j=1;j<=fine;++j) { const P q=at(p[i].curve,value(p[i],double(j)/fine)); l+=norm(q-last); last=q; }
            c.back().side.push_back(i);
            c.back().length.push_back(l);
            c.back().whole+=l;
        }
        constexpr int m=10;
        auto point=[&](std::size_t k,double share) { return spot(p,on_chain(c[k],share)); };
        std::array<P,4> corner;
        for (std::size_t k=0;k<4;++k) corner[k]=point(k,0);
        std::vector<Xy> g;
        for (int i=0;i<=m;++i) for (int j=0;j<=m;++j) {
            const double a=double(i)/m,b=double(j)/m;
            g.push_back(flat(blend(corner,point(0,a),point(2,1-a),point(3,1-b),point(1,b),a,b)));
        }
        for (int i=0;i<m;++i) for (int j=0;j<m;++j) {
            const Xy &q=g[std::size_t(i*(m+1)+j)],&r=g[std::size_t((i+1)*(m+1)+j+1)],&s=g[std::size_t((i+1)*(m+1)+j)],&t=g[std::size_t(i*(m+1)+j+1)];
            if ((r[0]-q[0])*(t[1]-s[1])-(r[1]-q[1])*(t[0]-s[0])<=0) return false;
        }
        for (std::size_t k=0;k<4;++k) if (c[k].side.size()>1) {
            // The flat vertex closest to the middle of its chain.
            const Chain &here=c[k],&there=c[(k+2)%4];
            double l=0,share=0;
            std::size_t side=0;
            for (std::size_t i=1;i<here.side.size();++i) {
                l+=here.length[i-1];
                if (instr::abs(l/here.whole-.5)<instr::abs(share-.5) || i==1) { share=l/here.whole; side=here.side[i]; }
            }
            // A flat vertex over there close to the same share will do as well: close for the length of the cut, or it would run askew.
            End to=on_chain(there,1-share);
            double y=0,close=.3*norm(spot(p,to)-spot(p,{side,0}))/there.whole;
            for (std::size_t i=1;i<there.side.size();++i) {
                y+=there.length[i-1];
                const double off=instr::abs(y/there.whole-(1-share));
                if (off<close) { close=off; to={there.side[i],0}; }
            }
            if (way.careful) {                         // hardly farther than that point: a band bends on both its sides at once
                const P from=spot(p,{side,0});
                double far=1.2*norm(spot(p,to)-from);
                for (std::size_t i=1;i<there.side.size();++i) {
                    const double l2=norm(spot(p,{there.side[i],0})-from);
                    if (l2<far) { far=l2; to={there.side[i],0}; }
                }
            }
            const std::size_t r=(k+1)%4,q=(k+3)%4;
            // Deviation of the side chains from their chords at one and two thirds.
            std::array<P,2> bump;
            for (int third=1;third<3;++third) {
                const double b=third/3.;
                const P on_right=point(r,b)-(point(r,0)*(1-b)+point(r,1)*b),on_left=point(q,1-b)-(point(q,1)*(1-b)+point(q,0)*b);
                bump[std::size_t(third)-1]=on_left*(1-share)+on_right*share;
            }
            if (way.careful && grazes(p,L,{side,0},to,bump)) return false;
            cut(p,{side,0},to,depth,&bump);
            return true;
        }
        return false;
    }
    Xy place_of(const Polygon& p,const Outline& L,End e) const { return e.x==0?L.line[e.side][0]:L.map(flat(p[e.side].curve,p[e.side].s0+(p[e.side].s1-p[e.side].s0)*e.x)); }
    double weigh(const Polygon& p,const Outline& L,End a,End b) const {
        const std::size_t n=p.size();
        // Both ends on one side, or an end of the side on which the other lies: no cut.
        if (a.side==b.side) return 1e300;
        if (a.x==0 && b.x==0 && ((a.side+1)%n==b.side || (b.side+1)%n==a.side)) return 1e300;
        if (a.x==0 && b.x!=0 && (b.side+1)%n==a.side) return 1e300;
        if (b.x==0 && a.x!=0 && (a.side+1)%n==b.side) return 1e300;
        const Xy A=place_of(p,L,a),B=place_of(p,L,b),d{B[0]-A[0],B[1]-A[1]};
        const double l=dmath::hypot(d[0],d[1]);
        if (!(l>0)) return 1e300;
        double w=0;
        int flats[2]={},sides[2];
        // The part from a to b along the loop has the sides after a up to b; the other part the rest.
        const std::size_t between=(b.side+n-a.side)%n;
        sides[0]=int(between)+(b.x!=0?1:0)+1;
        sides[1]=int(n-between)+(a.x!=0?1:0)+1;
        for (std::size_t i=0;i<n;++i) if (is_flat(L.angle[i])) {
            if ((a.x==0 && i==a.side) || (b.x==0 && i==b.side)) continue;
            ++flats[(i+n-a.side)%n<between+(b.x!=0?1:0) && i!=a.side?0:1];
        }
        for (int end=0;end<2;++end) {
            const End e=end?b:a;
            const Xy v=end?Xy{-d[0],-d[1]}:d;
            const auto [one,two]=beside(p,L,e,v);
            if (one<=2*degree || two<=2*degree) return 1e300;
            for (int k=0;k<2;++k) {
                const double y=k?two:one;
                const bool ahead=(end==0)==(k==0);     // the part from a to b lies between the outgoing side of a and the cut
                if (is_flat(y)) ++flats[ahead?0:1];
                if (y<40*degree) w+=(40*degree-y)/(12*degree);
            }
        }
        // Inside: the segment crosses no side and keeps away from the vertices. A piece of a side that contains an end of the cut has to
        // lie on its own side of it: the loop from a to b on the right, the rest on the left.
        for (std::size_t i=0;i<n;++i) for (int j=0;j<fine;++j) {
            const Xy q=L.line[i][std::size_t(j)],r=L.line[i][std::size_t(j)+1];
            auto side=[&](Xy s) { return (d[0]*(s[1]-A[1])-d[1]*(s[0]-A[0]))/l; };
            const double u=side(q),v=side(r);
            const auto along=[&](Xy s) { return (d[0]*(s[0]-A[0])+d[1]*(s[1]-A[1]))/(l*l); };
            const double xq=along(q),xr=along(r);
            bool touches=false;
            for (int end=0;end<2;++end) {
                const End e=end?b:a;
                const double at=e.x*fine;
                const bool after=i==e.side && j<=at && at<=j+1 && at<fine;     // the end lies on this piece, or it starts there
                const bool before=e.x==0?(i+1)%n==e.side && j==fine-1:after && at>j;
                if (!after && !before) continue;
                touches=true;
                const double sense=end?-1:1;
                auto wrong=[&](double off,double x,double way) { return x>0 && x<1 && way*sense*off<.02*l*std::min(x,1-x); };
                if (after && wrong(v,xr,-1)) return 1e300;
                if (before && wrong(u,xq,1)) return 1e300;
            }
            if (!touches && (u<0)!=(v<0)) {
                const double x=xq+(xr-xq)*u/(u-v);
                if (x>0 && x<1) return 1e300;
            }
            if (j==0 && xq>.05 && xq<.95 && instr::abs(u)<.08*l) w+=1.5;
        }
        for (int k=0;k<2;++k) w+=cost(sides[k],flats[k]);
        return w+.05*l/L.size;
    }
    // The curve of a cut between two known points.
    int new_cut(int ca,double sa,int cb,double sb,const std::array<P,2>* bump=nullptr) {
        const P a=at(ca,sa),b=at(cb,sb);
        Cut k;
        P da,db;
        if (sheet) { da=a-settle(a); db=b-settle(b); }
        k.q=Series<3>::fit([&](double s) {
            P q=a*(1-s)+b*s;
            // The cubic that vanishes at the ends and has the given values at one and two thirds.
            if (bump) q=q+(*bump)[0]*(13.5*s*(1-s)*(2./3-s))+(*bump)[1]*(13.5*s*(1-s)*(s-1./3));
            const P r=!sheet?q:s==0?a:s==1?b:settle(q)+da*(1-s)+db*s;
            return std::array<double,3>{r.x,r.y,r.z};
        },{0,1},2e-12,1e-6,"envelope: cut through a sheet too rough for its interpolant");
        k.off={on_body(ca,sa)-place(a),on_body(cb,sb)-place(b)};
        if (strip) k.off={};
        cuts.push_back(std::move(k));
        return int(R.loop.size()+cuts.size())-1;
    }
    static double value(const Piece& s,double x) { return x==0?s.s0:x==1?s.s1:s.s0+(s.s1-s.s0)*x; }
    void cut(const Polygon& p,End a,End b,int depth,const std::array<P,2>* bump=nullptr) {
        for (const Polygon& q:split(p,a,b,bump)) divide(q,depth+1);
    }
    std::array<Polygon,2> split(const Polygon& p,End a,End b,const std::array<P,2>* bump=nullptr) {
        return parts(p,a,b,new_cut(p[a.side].curve,value(p[a.side],a.x),p[b.side].curve,value(p[b.side],b.x),bump));
    }
    // On both sides of curve k, which runs from a to b.
    static std::array<Polygon,2> parts(const Polygon& p,End a,End b,int k) {
        std::array<Polygon,2> r;
        for (int part=0;part<2;++part) {
            const End f=part?b:a,t=part?a:b;
            Polygon& q=r[std::size_t(part)];
            for (std::size_t i=f.side;;i=(i+1)%p.size()) {
                if (i==t.side && !(i==f.side && q.empty() && f.x>t.x)) {
                    if (t.x!=0) q.push_back({p[i].curve,i==f.side && f.x<t.x?value(p[i],f.x):p[i].s0,value(p[i],t.x)});
                    break;
                }
                q.push_back({p[i].curve,i==f.side?value(p[i],f.x):p[i].s0,p[i].s1});
            }
            q.push_back(part?Piece{k,0,1}:Piece{k,1,0});
        }
        return r;
    }
    // Three sides: from a point in the middle to the middle of every side.
    bool star(const Polygon& p,const Outline& L) {
        Xy c{0,0};
        for (std::size_t i=0;i<3;++i) for (std::size_t d=0;d<2;++d) c[d]+=(2*L.line[i][fine/2][d]+L.line[i][0][d])/9;
        for (std::size_t i=0;i<3;++i) {                // the middle must see the whole outline
            for (int j=0;j<fine;++j) {
                const Xy q=L.line[i][std::size_t(j)],r=L.line[i][std::size_t(j)+1];
                if ((q[0]-c[0])*(r[1]-c[1])-(q[1]-c[1])*(r[0]-c[0])<=0) return false;
            }
        }
        P m;
        for (std::size_t i=0;i<3;++i) m=m+(at(p[i].curve,value(p[i],.5))*2+at(p[i].curve,p[i].s0))/9;
        if (sheet) m=settle(m);
        // A cut from the middle of side 0 to the point, then two more from the point.
        Cut k;
        const P a=at(p[0].curve,value(p[0],.5));
        const P da=sheet?a-settle(a):P{};
        k.q=Series<3>::fit([&](double s) {
            const P q=a*(1-s)+m*s,r=!sheet?q:s==0?a:s==1?m:settle(q)+da*(1-s);
            return std::array<double,3>{r.x,r.y,r.z};
        },{0,1},2e-12,1e-6,"envelope: cut through a sheet too rough for its interpolant");
        k.off={strip?P{}:on_body(p[0].curve,value(p[0],.5))-place(a),P{}};
        cuts.push_back(std::move(k));
        int line[3]={int(R.loop.size()+cuts.size())-1,0,0};
        for (int i=1;i<3;++i) line[i]=new_cut(p[std::size_t(i)].curve,value(p[std::size_t(i)],.5),line[0],1);
        for (std::size_t i=0;i<3;++i) {
            const std::size_t j=(i+1)%3;
            const Polygon q{{p[i].curve,value(p[i],.5),p[i].s1},{p[j].curve,p[j].s0,value(p[j],.5)},{line[j],0,1},{line[i],1,0}};
            divide(q,20);
        }
        return true;
    }

    // ---------------------------------------------------------------- one four-sided piece
    // Sides 0 and 2 run with a and against it, 1 and 3 with b and against it.
    static double walk(const Piece& s,double x,bool back) { return value(s,back?1-x:x); }
    struct Border { std::vector<P> q,off; };
    P blend(const std::array<P,4>& corner,P low,P high,P left,P right,double a,double b) const {
        return low*(1-b)+high*b+left*(1-a)+right*a-(corner[0]*((1-a)*(1-b))+corner[1]*(a*(1-b))+corner[2]*(a*b)+corner[3]*((1-a)*b));
    }
    // Whether the map from the square onto the piece turns the same way everywhere, at every corner of the cells of a grid: along the border
    // it can fold over in a strip narrower than a cell. And the cells may not differ too much in size. An angle has no lower bound: where a
    // fold touches a side of its region the corner is a cusp, and stays one however the region is divided.
    bool valid(const Polygon& p,const Outline& L) const {
        constexpr int n=16;
        std::array<std::array<Xy,n+1>,n+1> g;
        std::array<P,4> c;
        for (std::size_t i=0;i<4;++i) c[i]=at(p[i].curve,p[i].s0);
        std::array<P,n+1> low,high,left,right;
        for (std::size_t i=0;i<=n;++i) {
            const double x=double(i)/n;
            low[i]=at(p[0].curve,walk(p[0],x,false)); right[i]=at(p[1].curve,walk(p[1],x,false));
            high[i]=at(p[2].curve,walk(p[2],x,true)); left[i]=at(p[3].curve,walk(p[3],x,true));
        }
        for (std::size_t i=0;i<=n;++i) for (std::size_t j=0;j<=n;++j) g[i][j]=L.map(flat(blend(c,low[i],high[i],left[j],right[j],double(i)/n,double(j)/n)));
        double least=1e300,most=0;
        auto turn=[](const Xy& o,const Xy& a,const Xy& b,const Xy& d) { return (a[0]-o[0])*(d[1]-b[1])-(a[1]-o[1])*(d[0]-b[0]); };
        for (std::size_t i=0;i<n;++i) for (std::size_t j=0;j<n;++j) {
            const std::array<Xy,4> q{g[i][j],g[i+1][j],g[i+1][j+1],g[i][j+1]};
            for (std::size_t k=0;k<4;++k) if (!(turn(q[k],q[(k+1)%4],q[k],q[(k+3)%4])>0)) return false;
            const double k=turn(q[0],q[2],q[1],q[3]);
            least=std::min(least,k); most=std::max(most,k);
        }
        return least>.02*most;
    }
    void patch(const Polygon& p) { const int number=pieces++; leaf(p,number,{0,1,0,1},0); }

    struct Sampler {
        const Maker& m;
        const Polygon& p;
        std::array<P,4> corner,shift;
        Sampler(const Maker& maker,const Polygon& polygon):m(maker),p(polygon) {
            for (std::size_t i=0;i<4;++i) { corner[i]=m.at(p[i].curve,p[i].s0); shift[i]=offset(p[i].curve,p[i].s0); }
        }
        P world(P q) const { const P r=m.sheet?m.settle(q):q; return m.where(r).world(m.place(r)); }
        P exact(int curve,double s) const { return m.where(m.at(curve,s)).world(m.on_body(curve,s)); }
        P offset(int curve,double s) const { return exact(curve,s)-world(m.at(curve,s)); }
        P place(std::size_t side,double x) const { return m.at(p[side].curve,walk(p[side],x,side>=2)); }
        struct Line { P q,x,off; };                    // a point of a side: region coordinates, exact place, exact minus calculated
        Line on(std::size_t side,double x) const {
            const double s=walk(p[side],x,side>=2);
            const P q=m.at(p[side].curve,s),e=exact(p[side].curve,s);
            return {q,e,e-world(q)};
        }
        P region(double a,double b) const {
            const P q=m.blend(corner,on(0,a).q,on(2,a).q,on(3,b).q,on(1,b).q,a,b);
            return m.sheet?m.settle(q):q;
        }
        P inside(double a,double b,const Line& low,const Line& high,const Line& left,const Line& right,double* h) const {
            P q=m.blend(corner,low.q,high.q,left.q,right.q,a,b);
            if (m.sheet) q=m.settle(q);
            const auto t=h?m.when(q):m.where(q);
            if (h) *h=m.fold(q,t);
            return t.world(m.place(q))+m.blend(shift,low.off,high.off,left.off,right.off,a,b);
        }
    };
    // h = g_t - a g_u - b g_v with V = a S_u + b S_v: minus the second derivative of the distance of the
    // point to the moving body at the moment of contact, so h > 0 means inside just before and just after.
    double fold(P q,const BodyMotion::Moment& t) const {
        const auto x=C.body.faces[std::size_t(panel().face)](uv(q),span);
        const P V=t.speed(x.p),n=cross(x.u,x.v);
        const double k=dot(n,n);
        if (!(k>0)) return 0;
        const double a=dot(cross(V,x.v),n)/k,b=dot(cross(x.u,V),n)/k;
        const double gu=dot(x.nu,V)+dot(x.n,cross(t.w,x.u)),gv=dot(x.nv,V)+dot(x.n,cross(t.w,x.v)),gt=dot(x.n,t.change(x.p));
        return gt-a*gu-b*gv;
    }
    // The way through a sheet along which the point in space stands still, where h = 0: the contact point slides back over the face as fast
    // as the body carries it on.
    P standing(P q,const BodyMotion::Moment& t) const {
        const auto x=C.body.faces[std::size_t(panel().face)](uv(q),span);
        const P V=t.speed(x.p),n=cross(x.u,x.v);
        const double k=dot(n,n);
        if (!(k>0)) return {};
        const P way{-dot(cross(V,x.v),n)/k/unit.x,-dot(cross(x.u,V),n)/k/unit.y,1/unit.z};
        return way/norm(way);
    }
    // The tips of swallowtails in the stretch of a sheet over the box: h = 0 there, and it does not change along that way.
    std::vector<Xy> tips(const Sampler& S,const std::array<double,4>& box) const {
        auto f=[&](const Xy& z) {
            constexpr double step=1e-4;
            const P q=S.region(box[0]+(box[1]-box[0])*z[0],box[2]+(box[3]-box[2])*z[1]);
            const auto t=when(q);
            const P way=standing(q,t),low=q-way*step,high=q+way*step;
            return Xy{fold(q,t),(fold(high,when(high))-fold(low,when(low)))/(2*step)};
        };
        constexpr int n=4;
        std::array<std::array<Xy,n+1>,n+1> g;
        for (int i=0;i<=n;++i) for (int j=0;j<=n;++j) g[std::size_t(i)][std::size_t(j)]=f({double(i)/n,double(j)/n});
        auto changes=[&](std::size_t i,std::size_t j,std::size_t d) {
            const auto [least,most]=std::minmax({g[i][j][d],g[i+1][j][d],g[i][j+1][d],g[i+1][j+1][d]});
            return least<=0 && most>=0;
        };
        std::vector<Xy> found;
        for (std::size_t i=0;i<n;++i) for (std::size_t j=0;j<n;++j) if (changes(i,j,0) && changes(i,j,1)) {
            Xy z{(double(i)+.5)/n,(double(j)+.5)/n};
            for (int k=0;k<12;++k) {
                constexpr double step=1e-3;
                const Xy c=f(z),a1=f({z[0]+step,z[1]}),a0=f({z[0]-step,z[1]}),b1=f({z[0],z[1]+step}),b0=f({z[0],z[1]-step});
                const double aa=a1[0]-a0[0],ab=b1[0]-b0[0],ba=a1[1]-a0[1],bb=b1[1]-b0[1],det=aa*bb-ab*ba;
                if (!(instr::abs(det)>0)) break;
                const double da=-2*step*(c[0]*bb-c[1]*ab)/det,db=-2*step*(aa*c[1]-ba*c[0])/det;
                z={std::clamp(z[0]+da,.01,.99),std::clamp(z[1]+db,.01,.99)};
                if (instr::abs(da)+instr::abs(db)<1e-3) { found.push_back(z); break; }
            }
        }
        return found;
    }
    // Where to split a stretch with tips at these places. Around a tip the surface hardly moves, so a side that passes it closely cuts
    // the tongue into edges of almost no length: the middle holds only if no tip is near.
    static double split_place(const std::vector<Xy>& tips,std::size_t direction) {
        double best=.5,most=-1;
        for (double x:{.5,.4,.6,.3,.7}) {
            double least=1;
            for (const Xy& z:tips) least=std::min(least,instr::abs(z[direction]-x));
            if (least>=.1) return x;
            if (least>most) { most=least; best=x; }
        }
        return best;
    }
    void leaf(const Polygon& p,int number,std::array<double,4> box,int depth) {
        const Sampler S(*this,p);
        const auto [a0,a1,b0,b1]=box;
        auto A=[&,a0=a0,a1=a1](double x) { return x==0?a0:x==1?a1:a0+(a1-a0)*x; };
        auto B=[&,b0=b0,b1=b1](double x) { return x==0?b0:x==1?b1:b0+(b1-b0)*x; };
        auto point=[&](double x,double y,double* h=nullptr) {
            const double a=A(x),b=B(y);
            const auto low=S.on(0,a),high=S.on(2,a),left=S.on(3,b),right=S.on(1,b);
            if (h) *h=0;
            if (b==0 && !h) return low.x;
            if (b==1 && !h) return high.x;
            if (a==0 && !h) return left.x;
            if (a==1 && !h) return right.x;
            return S.inside(a,b,low,high,left,right,h);
        };
        if (o.visible && sheet) {
            constexpr int n=4;
            double least=1e300,most=-1e300;
            for (int i=0;i<=n;++i) for (int j=0;j<=n;++j) {
                double h=0;
                point(double(i)/n,double(j)/n,&h);
                least=std::min(least,h); most=std::max(most,h);
            }
            if (least>.1*(most-least)) return;
        }
        if (o.skip && o.skip([&](double x,double y) { return point(x,y); })) return;
        ContactPatch r;
        r.region=region;
        // Deviation between the nodes. Across the surface it counts in full. Along the surface it only shifts the parameters: where g hardly
        // changes over a face, the tiny steps in the normal of that face move the contact point along the face, and the envelope by the
        // square of that only.
        auto measure=[&] {
            r.error=0;
            double shift=0;
            for (double x:{.13,.37,.62,.91}) for (double y:{.09,.38,.66,.87}) {
                P q,u,v;
                r.at(x,y,q,&u,&v);
                const P e=point(x,y)-q,n=cross(u,v);
                const double l=norm(n),off=l>1e-9*norm(u)*norm(v)?instr::abs(dot(e,n))/l:norm(e);
                r.error=std::max(r.error,off);
                shift=std::max(shift,norm(e));
            }
            return shift;
        };
        // The same on the sides, across them.
        auto on_sides=[&] {
            double most=0;
            for (int s=0;s<4;++s) for (double z:{.07,.23,.41,.59,.77,.93}) {
                const double x=s%2==0?z:s==1?1:0,y=s%2==1?z:s==2?1:0;
                P q,u,v;
                r.at(x,y,q,&u,&v);
                const P e=point(x,y)-q,&d=s%2==0?u:v;
                const double l=norm(d);
                most=std::max(most,l>0?norm(cross(e,d))/l:norm(e));
            }
            return most;
        };
        static constexpr int sizes[]={6,10,14,18};
        int ia=0,ib=0;
        bool split_a=false,split_b=false;
        for (;;) {
            r.na=sizes[ia]; r.nb=sizes[ib];
            sample(S,r,A,B);
            // Size of the last coefficients in either direction.
            double ta=0,tb=0;
            for (int j=0;j<=r.nb;++j) ta=std::max({ta,norm(r.c[std::size_t(r.na*(r.nb+1)+j)]),norm(r.c[std::size_t((r.na-1)*(r.nb+1)+j)])});
            for (int i=0;i<=r.na;++i) tb=std::max({tb,norm(r.c[std::size_t(i*(r.nb+1)+r.nb)]),norm(r.c[std::size_t(i*(r.nb+1)+r.nb-1)])});
            const bool creased=!r.normal.empty();
            const double loose=creased?std::min(o.crease,o.loose):o.loose;
            if (std::max(ta,tb)<=loose && measure()<=loose && r.error<=o.tol && on_sides()<=std::min(o.side,loose)) break;
            // Raise the degree, or in the end halve, where the coefficients are still large.
            const bool a=ta>=.1*tb,b=tb>=.1*ta;
            if ((a && ia<3) || (b && ib<3)) { ia+=a && ia<3; ib+=b && ib<3; continue; }
            split_a=a; split_b=b;
            break;
        }
        if (split_a || split_b) {
            if (depth>=12) {
                const double shift=measure();
                const auto why="envelope: patch too rough for its interpolant, off by "+std::to_string(r.error*1e6)+"e-6 mm across and "+std::to_string(shift*1e6)+"e-6 mm along";
                if (sheet && !straight && !(bends(0).empty() && bends(1).empty())) throw Bent(why);
                throw Unsupported(why);
            }
            const auto near=r.normal.empty()?std::vector<Xy>{}:tips(S,box);
            const double ma=a0+split_place(near,0)*(a1-a0),mb=b0+split_place(near,1)*(b1-b0);
            for (int i=0;i<(split_a?2:1);++i) for (int j=0;j<(split_b?2:1);++j)
                leaf(p,number,{split_a && i?ma:a0,split_a && !i?ma:a1,split_b && j?mb:b0,split_b && !j?mb:b1},depth+1);
            return;
        }
        if (r.normal.empty()) one_sided(S,r,A,B);
        for (std::size_t s=0;s<4;++s) {
            const bool along_a=s%2==0;
            const double x=s==0?b0:s==1?a1:s==2?b1:a0,from=s==0?a0:s==1?b0:s==2?a1:b1,to=s==0?a1:s==1?b1:s==2?a0:b0;
            if (x==0 || x==1) r.side[s]={this->number(p[s].curve),walk(p[s],from,s>=2),walk(p[s],to,s>=2)};
            else {
                const auto [it,fresh]=inner.emplace(std::tuple{number,int(along_a),x},first+(1<<20)+(long long)inner.size());
                (void)fresh;
                r.side[s]={it->second,from,to};
            }
        }
        r.domain={{0,0},{1,0},{1,1},{0,1}};
        made.push_back(std::move(r));
    }
    // Direction from the body outward at q: the normal of its face, on an edge the middle of the normals of both faces.
    P outward(P q) const {
        const auto t=when(q);
        if (!strip) return t.A*C.body.faces[std::size_t(panel().face)](uv(q),span).n;
        const double s=q.x*unit.x;
        const P a=rim().normal(0,s),b=rim().normal(1,s);
        return t.A*(a/norm(a)+b/norm(b));
    }
    // Away from an edge of regression a patch does not fold: against the body's normal it turns one way everywhere, sides included. Which
    // way depends on the sheet. Where its two directions run together the sign is certain only beyond the error of the derivatives: at most
    // 2 n^2 times that of the patch itself (Markov's inequality on an interval of length one).
    template<class FA,class FB> void one_sided(const Sampler& S,const ContactPatch& r,const FA& A,const FB& B) const {
        constexpr int n=16;
        const double eu=2*o.loose*r.na*r.na,ev=2*o.loose*r.nb*r.nb;
        bool with=false,against=false;
        std::array<P,n+1> low,high,left,right;
        for (std::size_t i=0;i<=n;++i) {
            const double x=double(i)/n,a=A(x),b=B(x);
            low[i]=S.place(0,a); high[i]=S.place(2,a); left[i]=S.place(3,b); right[i]=S.place(1,b);
        }
        for (std::size_t i=0;i<=n;++i) for (std::size_t j=0;j<=n;++j) {
            const double x=double(i)/n,y=double(j)/n;
            P p,u,v;
            r.at(x,y,p,&u,&v);
            const P m=outward(blend(S.corner,low[i],high[i],left[j],right[j],A(x),B(y)));
            const double k=dot(cross(u,v),m),noise=(eu*norm(v)+ev*norm(u)+eu*ev)*norm(m);
            with=with || k>noise;
            against=against || k<-noise;
        }
        require(!with || !against,"envelope: a patch folds over");
    }
    template<class FA,class FB> void sample(const Sampler& S,ContactPatch& r,const FA& A,const FB& B) const {
        const auto &CA=Chebyshev::of(r.na),&CB=Chebyshev::of(r.nb);
        const std::size_t na=std::size_t(r.na)+1,nb=std::size_t(r.nb)+1;
        std::vector<typename Sampler::Line> low(na),high(na),left(nb),right(nb);
        for (std::size_t i=0;i<na;++i) { const double a=A(CA.x[i]); low[i]=S.on(0,a); high[i]=S.on(2,a); }
        for (std::size_t j=0;j<nb;++j) { const double b=B(CB.x[j]); left[j]=S.on(3,b); right[j]=S.on(1,b); }
        std::vector<P> v(na*nb),n(sheet?na*nb:0);
        r.fold_low=1e300; r.fold_high=-1e300;
        for (std::size_t i=0;i<na;++i) for (std::size_t j=0;j<nb;++j) {
            const double a=A(CA.x[i]),b=B(CB.x[j]);
            double h=0;
            P x=b==0?low[i].x:b==1?high[i].x:a==0?left[j].x:a==1?right[j].x:S.inside(a,b,low[i],high[i],left[j],right[j],sheet?&h:nullptr);
            if (sheet) {
                const bool side=b==0 || b==1 || a==0 || a==1;
                const P q=side?settle(b==0?low[i].q:b==1?high[i].q:a==0?left[j].q:right[j].q):settle(blend(S.corner,low[i].q,high[i].q,left[j].q,right[j].q,a,b));
                const auto t=when(q);
                if (side) h=fold(q,t);
                n[i*nb+j]=t.A*C.body.faces[std::size_t(panel().face)](uv(q),span).n;
            }
            r.fold_low=std::min(r.fold_low,h); r.fold_high=std::max(r.fold_high,h);
            v[i*nb+j]=x;
        }
        // Coefficients: first along b, then along a.
        auto coefficients=[&](const std::vector<P>& v) {
            std::vector<P> w(na*nb),c(na*nb);
            for (std::size_t i=0;i<na;++i) for (std::size_t k=0;k<nb;++k) { P s; for (std::size_t j=0;j<nb;++j) s=s+v[i*nb+j]*CB.m[k*nb+j]; w[i*nb+k]=s; }
            for (std::size_t k=0;k<na;++k) for (std::size_t j=0;j<nb;++j) { P s; for (std::size_t i=0;i<na;++i) s=s+w[i*nb+j]*CA.m[k*na+i]; c[k*nb+j]=s; }
            return c;
        };
        r.c=coefficients(v);
        r.normal=r.fold_low<0 && r.fold_high>0?coefficients(n):std::vector<P>{};
    }
};
}

namespace {
// Along a side a patch may shift its parameters by what the fit allows. Two neighbors may do so in opposite directions, and then a vertex halfway
// along the side of one, a corner of the other, would lie too far from itself. Beyond that distance the vertex goes to its foot on the side.
void meet_corners(ContactPatch& p,const std::vector<ContactPatch>& all,double apart) {
    auto corner=[](const Xy& d) { return (d[0]==0 || d[0]==1) && (d[1]==0 || d[1]==1); };
    for (std::size_t s=0;s<p.domain.size();++s) {
        const auto [n,z]=p.across[s];
        Xy& d=p.domain[s];
        if (n<0 || corner(d)) continue;
        const auto& N=all[std::size_t(n)];
        const Xy& e=N.domain[(std::size_t(z)+1)%N.domain.size()];
        if (!corner(e)) continue;
        const P vertex=N(e[0],e[1]);
        if (norm(p(d[0],d[1])-vertex)<=apart) continue;
        const std::size_t along=d[1]==0 || d[1]==1?0:1;
        for (int k=0;k<3;++k) {
            P x,u,v;
            p.at(d[0],d[1],x,&u,&v);
            const P& t=along==0?u:v;
            d[along]+=dot(vertex-x,t)/dot(t,t);
        }
    }
}
}

std::vector<ContactPatch> make_patches(const ContactComplex& c,const std::vector<ContactRegion>& regions,const PatchOptions& o) {
    std::vector<std::vector<ContactPatch>> per(regions.size());
    threads::for_all(per.size(),[&](std::size_t i) {
        try { per[i]=Maker(c,regions[i],i,o).run(); }
        catch (const Unsupported& e) {
            const auto& r=regions[i];
            throw Unsupported(e.what()+(" (region "+std::to_string(i)+", kind "+std::to_string(r.kind)+", face "+std::to_string(r.panel<0?-1:c.body.panels[std::size_t(r.panel)].face)+", rim "+std::to_string(r.rim)+", slab "+std::to_string(r.level)+", "+std::to_string(r.loop.size())+" sides)"));
        }
    });
    std::vector<ContactPatch> r;
    for (auto& l:per) for (auto& p:l) r.push_back(std::move(p));
    // Where a neighbor ends halfway along a side, the side gets a vertex.
    std::map<long long,std::vector<double>> ends;
    for (const auto& p:r) for (const auto& s:p.side) if (s.curve>=0) { ends[s.curve].push_back(s.s0); ends[s.curve].push_back(s.s1); }
    // Two neighbors may have solved the same place each for itself; then the numbers differ in the last digits.
    static constexpr double same=1e-9;
    for (auto& [k,v]:ends) { std::stable_sort(v.begin(),v.end()); v.erase(std::unique(v.begin(),v.end(),[](double a,double b) { return b-a<same; }),v.end()); }
    auto place=[](const std::vector<double>& v,double s) {
        auto it=std::lower_bound(v.begin(),v.end(),s-same);
        return it==v.end()?it-1:it;
    };
    struct Use { int patch,side; };
    std::map<std::tuple<long long,double,double>,std::vector<Use>> stretch;
    for (auto& p:r) {
        std::vector<Xy> d;
        const int number=int(&p-r.data());
        for (std::size_t s=0;s<4;++s) {
            const Xy a=p.domain[s],b=p.domain[(s+1)%4];
            d.push_back(a);
            if (p.side[s].curve<0) continue;
            const auto& v=ends[p.side[s].curve];
            const double s0=p.side[s].s0,s1=p.side[s].s1;
            const auto from=place(v,std::min(s0,s1)),to=place(v,std::max(s0,s1));
            require(from<to,"envelope: side of a patch without length");
            std::vector<double> x(from,to+1);
            if (s1<s0) std::reverse(x.begin(),x.end());
            for (std::size_t i=0;i+1<x.size();++i) {
                const double y=(x[i]-s0)/(s1-s0);
                if (i) d.push_back({a[0]+(b[0]-a[0])*y,a[1]+(b[1]-a[1])*y});
                stretch[{p.side[s].curve,std::min(x[i],x[i+1]),std::max(x[i],x[i+1])}].push_back({number,int(d.size())-1});
            }
        }
        p.domain=std::move(d);
        p.across.assign(p.domain.size(),{-1,-1});
    }
    for (const auto& [k,u]:stretch) if (u.size()==2) {
        r[std::size_t(u[0].patch)].across[std::size_t(u[0].side)]={u[1].patch,u[1].side};
        r[std::size_t(u[1].patch)].across[std::size_t(u[1].side)]={u[0].patch,u[0].side};
    } else require(u.size()==1,"envelope: three patches along one side");
    for (auto& p:r) meet_corners(p,r,.5*o.loose);
    return r;
}
}
