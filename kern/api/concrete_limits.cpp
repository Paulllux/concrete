// Sweeps between limits: up to a face, from face to face, past a solid (see concrete.h).
#include "concrete_parity.h"
#include "../src/core/libm.h"
#include <algorithm>
#include <cmath>
#include <functional>
#include <optional>
#include <string>
#include <utility>

namespace concrete {
using namespace parity;

namespace {
P at(P o,P d,double t) { return plus(o,mul(d,t)); }

// The amount at which the whole profile meets a plane at once, and after how much more it meets it again (0: once only).
struct Meeting { double amount=0,again=0; };
// A motion of the profile: the place of a point at amount t, the solid swept between two amounts, and the meeting with the plane
// through a point with a normal (nothing: the profile does not meet it at one amount).
struct Motion {
    std::function<P(P,double)> place;
    std::function<Solid(double,double)> sweep;
    std::function<std::optional<Meeting>(P,P)> together;
    std::function<std::vector<P>(const Solid&,double)> cap; // points of the boundary of the swept solid at an amount
    std::vector<double> reach; // rising: how far to look for a surface
    double least=0;            // amounts this close are the same
};

// Points of the boundary, enough to tell on which side of a surface that does not cross the profile it lies.
std::vector<P> samples(const std::vector<Path>& profile) {
    std::vector<P> q;
    for (auto& path:profile) for (auto& k:kernel(path)) for (int i=0;i<8;++i) q.push_back(cp(k(i/8.)));
    return q;
}
double spread(const std::vector<P>& q) {
    double s=1;
    for (P p:q) s=std::max({s,length(min(p,q.front())),length(p)});
    return s;
}

}
Solid parity::inside(const SurfaceShape& s,double size) {
    const P z=unit(s.axis,"limit");
    switch (s.kind) {
        case FaceKind::cylinder: return Solid::cylinder(at(s.o,z,-size),z,s.radius,2*size);
        case FaceKind::sphere: return Solid::sphere(s.o,s.radius);
        case FaceKind::torus: return Solid::torus(s.o,z,s.major_radius,s.radius);
        case FaceKind::cone: {
            const double k=wkern::dmath::tan(s.half_angle*wkern::pi_d/180);
            require(k!=0,"limit: a cone without an angle");
            const double h=1.01*size+std::abs(s.radius/k);
            return Solid::cone(at(s.o,z,-s.radius/k),k>0?z:mul(z,-1),0,h*std::abs(k),h);
        }
        default: throw Error("limit: a free-form face has no extension beyond its edges");
    }
}
namespace {

// The part of the sweep over [begin, end] that the surface closes off, seen from the begin. Nothing: the surface does not close it.
std::optional<Solid> closed_off(const Motion& m,const Limit& l,const std::vector<P>& profile,double begin,double end) {
    const SurfaceShape& s=l.shape;
    const Solid whole=m.sweep(std::min(begin,end),std::max(begin,end));
    const double near=1e-9*spread(profile);
    const auto first=m.cap(whole,begin),last=m.cap(whole,end);
    auto touching=[&](const Solid& x,const std::vector<P>& cap) {
        return std::size_t(std::count_if(cap.begin(),cap.end(),[&](P p) { return closest_point(x,p).distance<=near; }));
    };
    std::vector<Solid> pieces;
    if (s.kind==FaceKind::plane) {
        const auto [front,behind]=cut_with_plane(whole,s.o,s.axis);
        for (auto* x:{&front,&behind}) if (!x->empty()) for (auto& y:parts(*x)) pieces.push_back(y);
    } else {
        std::vector<P> all=profile;
        for (P p:profile) all.push_back(m.place(p,end));
        double size=1;
        for (P p:all) size=std::max(size,2*length(min(p,s.o)));
        const Solid body=inside(s,size),outside=whole-body;
        if (!outside.empty()) pieces=parts(outside);
        const auto front=std::stable_partition(pieces.begin(),pieces.end(),[&](const Solid& x) { return touching(x,first)==0; });
        if (l.leaving && front!=pieces.end()) {
            // Begun in front of the body: without the other pieces outside it the sweep ends where it leaves the body.
            Solid rest=whole;
            for (auto y=pieces.begin();y!=front;++y) rest=rest-*y;
            pieces=parts(rest);
        } else if (const Solid within=whole*body;!within.empty()) for (auto& y:parts(within)) pieces.push_back(y);
    }
    for (auto& x:pieces) {
        const auto at_begin=touching(x,first);
        if (at_begin==0) continue;
        require(at_begin==first.size(),"limit: the surface crosses the begin of the sweep");
        const auto at_end=touching(x,last);
        if (at_end==0) return x;
        require(at_end==last.size(),"limit: the surface does not close off the whole profile");
        return std::nullopt;
    }
    return std::nullopt;
}

Solid between(const Motion& m,const std::vector<P>& profile,Limit from,Limit until) {
    for (auto* l:{&from,&until}) if (l->kind==Limit::surface && l->shape.kind==FaceKind::plane)
        if (const auto t=m.together(l->shape.o,l->shape.axis)) {
            *l=Limit::at(t->amount);
            // The first time at or past the profile, and the end past the begin.
            const double least=l==&from?-m.least:from.kind==Limit::amount?from.value+m.least:m.least;
            if (t->again>0) l->value-=t->again*std::floor((l->value-least)/t->again);
        }
    if (from.kind==Limit::past) from=Limit::at(-m.reach.back());
    if (until.kind==Limit::past) until=Limit::at(m.reach.back());
    if (from.kind==Limit::surface) {
        require(until.kind==Limit::amount,"limit: a sweep between two faces of which neither is parallel to the profile");
        std::swap(from,until);
    }
    if (until.kind==Limit::amount) {
        const double a=std::min(from.value,until.value),b=std::max(from.value,until.value);
        require(b-a>m.least,"limit: the sweep begins and ends in the same place");
        return m.sweep(a,b);
    }
    for (double side:{1.,-1.}) for (double r:m.reach)
        if (const auto s=closed_off(m,until,profile,from.value,from.value+side*r)) return *s;
    throw Error("limit: the sweep does not reach the surface");
}

// The profile itself, moved: the cap of a sweep that keeps its size.
std::vector<P> carried(const std::vector<P>& profile,const Motion& m,double t) {
    std::vector<P> q;
    for (P p:profile) q.push_back(m.place(p,t));
    return q;
}
// A straight sweep along the normal n of its profile through c, its side faces turned about the plane of the profile.
Solid tapered(const Solid& body,P c,P n,double degrees) {
    const auto h=hull(shape(body,"extrude with a taper"));
    std::vector<Draft> sides;
    for (std::size_t i=0;i<h.faces.size();++i) {
        const auto& d=h.faces[i].d;
        if (d.kind!=wkern::rolling_ball::Surface::plane || length(uitp(cp(d.z),n))>1e-9) sides.push_back({int(i),degrees,c,n});
    }
    return body.drafted(sides,n);
}
// Points of the edges of a solid in the plane through c with normal n.
std::vector<P> edges_in_plane(const Solid& s,P c,P n,double near) {
    std::vector<P> q;
    for (auto& e:shape(s,"extrude").edges) {
        if (std::abs(inp(min(cp(e.curve(.5)),c),n))>near) continue;
        for (int i=0;i<8;++i) if (const P p=cp(e.curve(i/8.));std::abs(inp(min(p,c),n))<=near) q.push_back(p);
    }
    return q;
}

std::vector<Path> moved(const std::vector<Path>& profile,const std::function<P(P)>& place) {
    auto out=profile;
    for (auto& path:out) for (auto& k:path) for (auto& q:k.poles) q=place(q);
    return out;
}
}

SurfaceShape surface_of(const Solid& s,int face) {
    const auto h=hull(shape(s,"surface of a face"));
    require(face>=0 && std::size_t(face)<h.faces.size(),"surface of a face: no face "+std::to_string(face));
    using S=wkern::rolling_ball::Surface;
    const auto& d=h.faces[std::size_t(face)].d;
    SurfaceShape out;
    out.o=cp(d.o); out.axis=cp(d.z); out.x=cp(d.x); out.radius=d.r;
    switch (d.kind) {
        case S::plane: {
            // The mean of points of its boundary: it lies on the same side of a line in the plane as the whole face does.
            const auto& b=shape(s,"surface of a face");
            P sum{};
            double n=0;
            for (auto& loop:b.fields[std::size_t(face)].loops) for (int id:loop) for (int i=0;i<8;++i) {
                sum=plus(sum,cp(b.edges[std::size_t(std::abs(id)-1)].curve(i/8.)));
                ++n;
            }
            out.kind=FaceKind::plane;
            if (n>0) out.o=mul(sum,1/n);
            break;
        }
        case S::cylinder: out.kind=FaceKind::cylinder; break;
        case S::cone: out.kind=FaceKind::cone; out.half_angle=d.angle*180/wkern::pi_d; break;
        case S::sphere: out.kind=FaceKind::sphere; break;
        case S::torus: out.kind=FaceKind::torus; out.major_radius=d.R; break;
        default: throw Error("surface of a face: a free-form face");
    }
    return out;
}

Solid extrusion(const std::vector<Path>& profile,P direction,const Limit& from,const Limit& until,const Solid& target,double taper) {
    const P d=unit(direction,"extrusion between limits");
    return capture("extrusion between limits",[&]{
        const auto f=planar_loops(profile,"extrude");
        const P n=cp(f.n),c=cp(f.c);
        const double along=inp(d,n);
        require(std::abs(along)>1e-9,"extrude: the direction lies in the plane of the profile");
        require(taper==0 || length(uitp(d,n))<=1e-12,"extrude: a taper needs a direction square to the profile");
        const auto q=samples(profile);
        // Far enough to have the cap of the sweep past the target and past the surfaces.
        double far=0;
        auto cover=[&](P p) { far=std::max(far,std::abs(inp(min(p,c),n)/along)); };
        if (!target.empty()) {
            const Box b=bounds(target);
            for (int i=0;i<8;++i) cover({i&1?b.high.x:b.low.x,i&2?b.high.y:b.low.y,i&4?b.high.z:b.low.z});
        }
        for (auto* l:{&from,&until}) {
            if (l->kind==Limit::amount) far=std::max(far,std::abs(l->value));
            if (l->kind!=Limit::surface) continue;
            const auto& s=l->shape;
            if (s.kind==FaceKind::plane) {
                const double u=inp(d,s.axis)/length(s.axis);
                require(std::abs(u)>1e-9,"limit: the face is parallel to the direction of the sweep");
                for (P p:q) far=std::max(far,std::abs(inp(min(s.o,p),s.axis)/length(s.axis)/u));
            } else for (double side:{1.,-1.}) cover(at(s.o,n,side*(s.radius+s.major_radius)));
        }
        far=1.1*far+f.size;
        Motion m;
        m.place=[d](P p,double t) { return at(p,d,t); };
        m.sweep=[&,d](double a,double b) {
            const Solid s=extrusion(a==0?profile:moved(profile,[&](P p) { return at(p,d,a); }),mul(d,b-a));
            return taper==0?s:tapered(s,c,d,taper);
        };
        m.cap=[&,d](const Solid& s,double t) { return taper==0?carried(q,m,t):edges_in_plane(s,at(c,d,t),d,m.least); };
        m.together=[&](P o,P axis)->std::optional<Meeting> {
            const P z=unit(axis,"limit");
            if (length(uitp(z,n))>1e-12) return std::nullopt;
            return Meeting{inp(min(o,c),n)/along,0};
        };
        m.reach={far};
        m.least=1e-9*f.size;
        return between(m,q,from,until);
    });
}

Solid revolution(const std::vector<Path>& profile,P o,P axis,const Limit& from,const Limit& until) {
    const P z=unit(axis,"revolution between limits");
    return capture("revolution between limits",[&]{
        const auto q=samples(profile);
        P x{}; // from the axis to the profile
        for (P p:q) {
            const P r=min(p,o),w=min(r,mul(z,inp(r,z)));
            if (length(w)>length(x)) x=w;
        }
        const double size=length(x);
        x=unit(x,"revolve (profile on the axis)");
        const P y=uitp(z,x);
        Motion m;
        m.place=[=](P p,double t) {
            const double w=t*wkern::pi_d/180,c=wkern::dmath::cos(w),s=wkern::dmath::sin(w);
            const P r=min(p,o);
            const double a=inp(r,x),b=inp(r,y);
            return plus(at(o,z,inp(r,z)),plus(mul(x,a*c-b*s),mul(y,a*s+b*c)));
        };
        m.cap=[&](const Solid&,double t) { return carried(q,m,t); };
        m.sweep=[&](double a,double b) {
            return revolution(a==0?profile:moved(profile,[&](P p) { return m.place(p,a); }),o,z,std::min(b-a,360.));
        };
        m.together=[&](P p,P normal)->std::optional<Meeting> {
            // A plane through the axis: the half plane of the profile turns into the half of it on the side of p once a turn. With
            // p on the axis both halves count, half a turn from each other.
            const P w=unit(normal,"limit"),r=min(p,o);
            if (std::abs(inp(w,z))>1e-12 || std::abs(inp(r,w))>1e-9*size) return std::nullopt;
            const double a=inp(r,x),b=inp(r,y);
            if (wkern::dmath::hypot(a,b)<=1e-9*size) return Meeting{wkern::dmath::atan2(-inp(w,x),inp(w,y))*180/wkern::pi_d,180};
            const P half=uitp(w,z); // the direction of the plane square to the axis
            const double c=inp(half,x),d=inp(half,y),side=a*c+b*d>0?1:-1;
            return Meeting{wkern::dmath::atan2(side*d,side*c)*180/wkern::pi_d,360};
        };
        m.reach={180,270,350};
        m.least=1e-9;
        auto whole=[](const Limit& l) { return l.kind==Limit::past; };
        if (whole(from) || whole(until)) return m.sweep(0,360);
        return between(m,q,from,until);
    });
}
}
