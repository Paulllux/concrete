// The space inside a set of solids or between a set of surfaces, cut into pieces that do not overlap (see concrete.h).
#include "concrete_parity.h"
#include "../src/boolean/cells.h"
#include "../src/core/libm.h"
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <map>
#include <string>
#include <utility>
#include <vector>

namespace concrete {
using namespace parity;

namespace {
// A boolean that may leave nothing: an empty solid where the kernel found nothing but could not prove it (the volumes decide then).
template<class F> Solid attempt(F f) {
    try { return f(); }
    catch (const Error& e) { if (mentions(e.what(),{"not proven empty"})) return Solid(); throw; }
}
// The booleans of the API for the pieces of space (src/boolean/cells.h).
struct Api {
    // A filter only: solids whose boxes are not known go to the boolean.
    static bool apart(const Solid& x,const Solid& y) {
        try {
            const Box a=bounds(x),b=bounds(y);
            return a.low.x>=b.high.x || b.low.x>=a.high.x || a.low.y>=b.high.y || b.low.y>=a.high.y || a.low.z>=b.high.z || b.low.z>=a.high.z;
        } catch (const Error&) { return false; }
    }
    static Solid both(const Solid& a,const Solid& b) { return attempt([&]{ return a*b; }); }
    static Solid without(const Solid& a,const Solid& b) { return attempt([&]{ return a-b; }); }
    static bool empty(const Solid& s) { return s.empty(); }
    static std::pair<double,double> volume(const Solid& s) { const Mass m=mass_quadrature(s); return {m.volume,m.volume_error}; }
};
}

std::vector<Cell> cells(const std::vector<Solid>& solids) {
    for (auto& s:solids) require(!s.empty() && !is_open(s),"cells: a closed solid expected");
    return capture("cells",[&]{ return wkern::pieces::of<Cell>(solids,Api()); });
}

Solid joined(const std::vector<Solid>& solids,const std::vector<Cell>& all,const std::vector<int>& chosen) {
    require(!chosen.empty(),"joined: no pieces");
    require(all.size()<=64,"joined: more than 64 pieces");
    using Set=std::uint64_t; // of pieces
    Set wanted=0;
    for (int i:chosen) {
        require(i>=0 && std::size_t(i)<all.size(),"joined: no piece "+std::to_string(i));
        wanted|=Set(1)<<i;
    }
    std::vector<Set> of(solids.size(),0);
    for (std::size_t i=0;i<all.size();++i) {
        require(all[i].inside.size()==solids.size(),"joined: pieces of other solids");
        for (std::size_t j=0;j<solids.size();++j) if (all[i].inside[j]) of[j]|=Set(1)<<i;
    }
    // The shortest chain of unions, differences and intersections with the solids themselves that gives these pieces: then no
    // two operands share a boundary that they did not share before. Breadth first over the sets that such chains reach.
    struct Step { Set from; char sign; std::size_t with; };
    std::map<Set,Step> reached;
    std::vector<Set> row;
    auto visit=[&](Set s,Step step) { if (s && reached.emplace(s,step).second) row.push_back(s); };
    for (std::size_t j=0;j<of.size();++j) visit(of[j],{0,' ',j});
    constexpr std::size_t most=200000;
    for (std::size_t k=0;k<row.size() && row.size()<most && !reached.count(wanted);++k) for (std::size_t j=0;j<of.size();++j) {
        const Set s=row[k];
        visit(s|of[j],{s,'+',j}); visit(s&~of[j],{s,'-',j}); visit(s&of[j],{s,'*',j});
    }
    if (!reached.count(wanted)) { // no chain: the pieces themselves
        std::vector<Solid> rest;
        for (std::size_t i=1;i<chosen.size();++i) rest.push_back(all[std::size_t(chosen[i])].solid);
        const Solid& first=all[std::size_t(chosen.front())].solid;
        return rest.empty()?first:fuse(first,rest);
    }
    std::vector<Step> chain;
    for (Set s=wanted;s;s=chain.back().from) chain.push_back(reached.at(s));
    Solid out=solids[chain.back().with];
    for (auto step=chain.rbegin()+1;step!=chain.rend();++step) {
        const Solid& x=solids[step->with];
        out=step->sign=='+'?out+x:step->sign=='-'?out-x:out*x;
    }
    return out;
}

namespace {
// How far from a point the pieces closed off by the surfaces can reach. The extreme of such a piece in some direction is a vertex (a
// point of three surfaces), or lies on a curve of two surfaces where that curve turns back, or on a sphere or torus. Curves that are
// bounded count as a whole. Everything beyond `most` counts as `most`.
class Reach {
public:
    Reach(const std::vector<SurfaceShape>& s,P middle,double most):c_(middle),most_(most) {
        for (std::size_t i=0;i<s.size();++i) {
            alone(s[i]);
            for (std::size_t j=0;j<i;++j) { pair(s[i],s[j]); for (std::size_t k=0;k<j;++k) triple(s[i],s[j],s[k]); }
        }
    }
    double value() const { return far_; }
private:
    P c_;
    double most_,far_=0;
    static constexpr double parallel=1e-12;
    static bool plane(const SurfaceShape& s) { return s.kind==FaceKind::plane; }
    static bool cylinder(const SurfaceShape& s) { return s.kind==FaceKind::cylinder; }
    static bool cone(const SurfaceShape& s) { return s.kind==FaceKind::cone; }
    static double angle(const SurfaceShape& s) { return std::abs(s.half_angle)*wkern::pi_d/180; }
    static P apex(const SurfaceShape& s) {
        return plus(s.o,mul(unit(s.axis,"enclosed"),-s.radius/wkern::dmath::tan(s.half_angle*wkern::pi_d/180)));
    }
    void ball(P q,double r) { const double d=length(min(q,c_))+r; far_=std::max(far_,d<most_?d:most_); }
    void vertex(P q) { if (const double d=length(min(q,c_));d<most_) far_=std::max(far_,d); } // a piece out there is not looked for
    void unknown() { far_=most_; }

    void alone(const SurfaceShape& s) {
        if (s.kind==FaceKind::sphere) ball(s.o,s.radius);
        else if (s.kind==FaceKind::torus) ball(s.o,s.radius+s.major_radius);
        else if (cone(s)) ball(apex(s),0);
    }
    void pair(const SurfaceShape& a,const SurfaceShape& b) {
        if (plane(b) && !plane(a)) return pair(b,a);
        const P u=unit(a.axis,"enclosed"),v=unit(b.axis,"enclosed");
        if (plane(a) && cylinder(b)) {
            const double s=std::abs(inp(u,v));
            if (s>parallel) ball(plus(b.o,mul(v,inp(min(a.o,b.o),u)/inp(u,v))),b.radius/s); // an ellipse
        } else if (plane(a) && cone(b)) conic(a.o,u,b);
        else if (cylinder(a) && cylinder(b)) {
            const P w=uitp(u,v);
            const double s=length(w);
            if (s<=parallel) return;
            // The point of axis a nearest to axis b; along a the curve stays within (ra + rb) / s of it.
            const double t=inp(uitp(min(b.o,a.o),v),w)/(s*s);
            ball(plus(a.o,mul(u,t)),(a.radius+b.radius)/s+a.radius);
        } else if (cone(a) || cone(b)) {
            const bool curved=(cone(a) || cylinder(a)) && (cone(b) || cylinder(b));
            if (!curved) return; // a sphere or torus holds the curve
            const P d=min(b.o,a.o);
            if (length(uitp(u,v))>parallel || length(uitp(d,u))>1e-9*(1+length(d))) return unknown();
            coaxial(cone(a)?a:b,cone(a)?b:a);
        }
    }
    // A plane through o with normal n and a cone: where the conic turns back along each of the axes.
    void conic(P o,P n,const SurfaceShape& s) {
        const P v=apex(s),z=mul(unit(s.axis,"enclosed"),s.half_angle<0?-1.:1.);
        const double a=angle(s),ca=wkern::dmath::cos(a),sa=wkern::dmath::sin(a),h=inp(min(o,v),n);
        const P e=unit(std::abs(z.x)<.7?uitp(z,{1,0,0}):uitp(z,{0,1,0}),"enclosed"),f=uitp(z,e);
        for (P d:{P{1,0,0},P{0,1,0},P{0,0,1}}) {
            // The tangent is square to d where the normal of the cone, cos a (e cos x + f sin x) - sin a z, is square to n x d.
            const P w=uitp(n,d);
            const double A=ca*inp(e,w),B=ca*inp(f,w),C=sa*inp(z,w),m=wkern::dmath::hypot(A,B);
            if (m<=parallel || std::abs(C)>m) continue;
            const double x0=wkern::dmath::atan2(B,A),dx=wkern::dmath::atan2(std::sqrt((m-C)*(m+C)),C);
            for (double x:{x0-dx,x0+dx}) {
                const P g=plus(mul(z,ca),plus(mul(e,sa*wkern::dmath::cos(x)),mul(f,sa*wkern::dmath::sin(x))));
                if (const double q=inp(g,n);std::abs(q)>parallel) vertex(plus(v,mul(g,h/q)));
            }
        }
    }
    // A cone and a cylinder or cone about the same axis: circles.
    void coaxial(const SurfaceShape& a,const SurfaceShape& b) {
        const P v=apex(a),z=unit(a.axis,"enclosed");
        const double k=wkern::dmath::tan(angle(a));
        if (cylinder(b)) return ball(v,b.radius/wkern::dmath::sin(angle(a)));
        const double l=wkern::dmath::tan(angle(b)),d=inp(min(apex(b),v),z);
        for (double s:{1.,-1.}) if (std::abs(k-s*l)>parallel) { // |t| k = |t - d| l
            const double t=-s*l*d/(k-s*l);
            ball(plus(v,mul(z,t)),std::abs(t)*k);
        }
    }
    void triple(const SurfaceShape& a,const SurfaceShape& b,const SurfaceShape& c) {
        if (!plane(a)) { if (plane(b) && plane(c)) triple(b,c,a); return; }
        if (!plane(b)) { if (plane(c)) triple(a,c,b); return; }
        // The line of two planes with the third surface. Of the other triples two surfaces share a bounded curve or none.
        const P u=unit(a.axis,"enclosed"),v=unit(b.axis,"enclosed"),d=uitp(u,v);
        const double dd=inp(d,d);
        if (dd<=parallel*parallel) return;
        const P q=plus(c.o,mul(plus(mul(uitp(v,d),inp(min(a.o,c.o),u)),mul(uitp(d,u),inp(min(b.o,c.o),v))),1/dd));
        const P z=unit(c.axis,"enclosed");
        if (plane(c)) {
            if (const double s=inp(d,z);std::abs(s)>parallel*std::sqrt(dd)) vertex(plus(q,mul(d,inp(min(c.o,q),z)/s)));
            return;
        }
        if (!cylinder(c) && !cone(c)) return;
        // |r|^2 - (r z)^2 (1 + k^2) = R^2, with r from the center of the cylinder (k = 0) or the apex of the cone (R = 0).
        const double k=cone(c)?wkern::dmath::tan(angle(c)):0,R=cone(c)?0:c.radius,w=1+k*k;
        const P r=min(q,cone(c)?apex(c):c.o);
        const double dz=inp(d,z),rz=inp(r,z),A=dd-w*dz*dz,B=inp(d,r)-w*dz*rz,C=inp(r,r)-w*rz*rz-R*R;
        if (std::abs(A)<=parallel*dd) { if (std::abs(B)>0) vertex(plus(q,mul(d,-C/(2*B)))); return; }
        if (const double D=B*B-A*C;D>=0) for (double s:{1.,-1.}) vertex(plus(q,mul(d,(-B+s*std::sqrt(D))/A)));
    }
};
}

std::vector<Solid> enclosed(const std::vector<SurfaceShape>& surfaces) {
    require(!surfaces.empty(),"enclosed: no surfaces");
    // The workspace: a cube around everything the surfaces can close off, at most this far. The poles of a cut cylinder or cone lie
    // further out than the cube, and the kernel takes coordinates to 1e5.
    constexpr double most=2e4;
    P middle{};
    for (auto& s:surfaces) middle=plus(middle,mul(s.o,1./double(surfaces.size())));
    const double half=1.1*Reach(surfaces,middle,most).value();
    if (half==0) return {};
    const P d{half,half,half},low=min(middle,d),high=plus(middle,d);
    std::vector<Solid> all{Solid::block(low,mul(d,2))};
    for (auto& s:surfaces) {
        std::vector<Solid> next;
        auto keep=[&](const Solid& x) { if (!x.empty()) next.push_back(x); };
        if (s.kind==FaceKind::plane) for (auto& x:all) {
            const auto [front,behind]=cut_with_plane(x,s.o,s.axis);
            keep(front); keep(behind);
        } else {
            const Solid body=inside(s,1.01*(length(min(s.o,middle))+std::sqrt(3.)*half));
            for (auto& x:all) { const auto h=capture("enclosed",[&]{ return wkern::pieces::halves(x,body,Api()); }); keep(h.first); keep(h.second); }
        }
        all=std::move(next);
    }
    // A piece with a face in a wall of the cube is not closed off by the surfaces.
    const double near=1e-9*half;
    auto clear=[&](const Solid& x) {
        const auto& g=shape(x,"enclosed");
        auto in_wall=[&](const nurbs::Field& f,int axis,double wall) {
            for (int id:f.loops.front()) for (double t:{0.,.5}) {
                const NP q=g.edges[std::size_t(std::abs(id)-1)].curve(t);
                if (std::abs((axis==0?q.x:axis==1?q.y:q.z)-wall)>near) return false;
            }
            return true;
        };
        for (auto& f:g.fields) if (!f.patch.gu) for (int k=0;k<3;++k)
            for (P c:{low,high}) if (in_wall(f,k,k==0?c.x:k==1?c.y:c.z)) return false;
        return true;
    };
    // Surfaces meant to pass through one curve do so up to rounding: what is left between them is thinner than points are told apart.
    auto thin=[](const Solid& x) {
        try { const Mass m=x.mass(); return 2*m.volume<=nurbs::Solid::resolution*m.area; }
        catch (const Error&) { return false; } // not measured: it stays
    };
    std::vector<Solid> out;
    for (auto& x:all) {
        if (thin(x)) continue;
        if (clear(x)) out.push_back(x);
        else for (auto& p:parts(x)) if (clear(p)) out.push_back(p);
    }
    return out;
}
}
