// Revolution of a planar sketch about an axis over an angle (route "round", tool):
//
//   ["revolution", {"o": point on the axis, "axis": direction, "x": direction of the start half-plane,
//                    "sketch": [node, ...], "angle": degrees}]
//
// The sketch lies in the half-plane through the axis with x: a node [a, rho] is the point o + a axis + rho x (rho >=
// 0). Nodes as for the chamber: [a, rho] line to the next, [a, rho, r] arc to the next (r > 0 counter-clockwise around
// axis x x), [a, rho, r, "large"] arc larger than a half circle. The sketch is closed. The solid is the sketch rotated
// from 0 to the angle (0 < angle < 360) about the axis, clockwise seen along the axis.
//
// Every element gives an exact surface: a line along the axis a cylinder, perpendicular to the axis a plane, oblique a
// cone; an arc with its center on the axis a sphere, otherwise a torus about the axis with major radius the distance
// from the center to the axis. If that center lies on the far side of the axis (an arc that bulges away from the axis
// with a center beyond the axis), the torus is a spindle torus and the face part of its inside (a lemon): major radius
// negative in the surface. An element on the axis itself sweeps nothing and is the edge between the two cap faces (the
// sketch in the start and end half-plane).
#include "blend/rolling_ball.h"
#include "core/types.h"
#include "core/recipe_json.h"
#include <algorithm>
#include <cmath>
#include "core/libm.h"
#include "core/instr.h"

namespace wkern::rolling_ball {
namespace {
constexpr double pi=3.14159265358979323846;
P one(P a) { double l=norm(a); require(l>0,"revolve: zero direction"); return a/l; }
double number(const parameters::W& w) { require(w.kind=='#',"revolve: number expected"); return std::stod(w.s); }
P point(const parameters::W* w) {
    require(w && w->kind=='[' && w->a.size()==3,"revolve: point with three numbers expected");
    return {number(w->a[0]),number(w->a[1]),number(w->a[2])};
}
struct El {
    double a0,r0,a1,r1;   // begin and end in (a, rho)
    bool arc=false,ccw=true;
    double ac=0,rc=0,R=0; // center and radius of an arc
};
}

Hull revolution(const parameters::W& w) {
    require(w.kind=='{',"revolve: fields expected");
    const P o=point(w.field("o"));
    const P z=one(point(w.field("axis")));
    P x=point(w.field("x"));
    x=one(x-z*dot(x,z));
    const P y=cross(z,x);
    const auto* h=w.field("angle");
    require(h,"revolve: angle missing");
    const double angle=number(*h)*pi/180;
    require(angle>0 && angle<2*pi-1e-12,"revolve: angle between 0 and 360 degrees (a full revolution not supported yet)");
    const auto* sch=w.field("sketch");
    require(sch && sch->kind=='[' && sch->a.size()>=2,"revolve: sketch with nodes expected");
    struct Node { double a,r,radius=0; bool large=false; };
    std::vector<Node> kn;
    double size=1;
    for (auto& q:sch->a) {
        require(q.kind=='[' && q.a.size()>=2 && q.a.size()<=4,"revolve: node as [a, rho] or [a, rho, r]");
        Node k{number(q.a[0]),number(q.a[1])};
        require(k.r>=0,"revolve: sketch on the other side of the axis");
        if (q.a.size()>=3) k.radius=number(q.a[2]);
        if (q.a.size()==4) { require(q.a[3].s=="large","revolve: the fourth field of a node is \"large\""); k.large=true; }
        size=std::max({size,instr::abs(k.a),k.r,instr::abs(k.radius)});
        kn.push_back(k);
    }
    size+=norm(o);
    const double tol=1e-12*size;
    std::vector<El> els;
    for (std::size_t i=0;i<kn.size();++i) {
        const auto& p=kn[i];
        const auto& q=kn[(i+1)%kn.size()];
        El e{p.a,p.r,q.a,q.r};
        const double L=dmath::hypot(q.a-p.a,q.r-p.r);
        require(L>tol,"revolve: two equal nodes in the sketch");
        if (p.radius!=0) {
            const double R=instr::abs(p.radius);
            require(R>L/2*(1-1e-12),"revolve: arc radius smaller than half the chord");
            const double hh=instr::sqrt(std::max(0.,R*R-L*L/4));
            const double ta=(q.a-p.a)/L,tr=(q.r-p.r)/L;
            e.arc=true; e.ccw=p.radius>0; e.R=R;
            const double s=(e.ccw!=p.large)?1:-1;
            e.ac=(p.a+q.a)/2-tr*s*hh; e.rc=(p.r+q.r)/2+ta*s*hh;
        }
        els.push_back(e);
    }
    // Counter-clockwise in (a, rho): the inside left of the direction of travel.
    {
        double area=0;
        for (auto& e:els) for (int j=0;j<32;++j) {
            auto pt=[&](double t) {
                if (!e.arc) return std::array<double,2>{e.a0+(e.a1-e.a0)*t,e.r0+(e.r1-e.r0)*t};
                double f0=dmath::atan2(e.r0-e.rc,e.a0-e.ac),f1=dmath::atan2(e.r1-e.rc,e.a1-e.ac);
                double d=f1-f0;
                if (e.ccw) { while (d<=0) d+=2*pi; } else { while (d>=0) d-=2*pi; }
                double f=f0+d*t;
                return std::array<double,2>{e.ac+e.R*dmath::cos(f),e.rc+e.R*dmath::sin(f)};
            };
            auto p=pt(j/32.),q=pt((j+1)/32.);
            area+=p[0]*q[1]-p[1]*q[0];
        }
        require(instr::abs(area)>1e-12*size*size,"revolve: sketch without area");
        if (area<0) {
            std::reverse(els.begin(),els.end());
            for (auto& e:els) { std::swap(e.a0,e.a1); std::swap(e.r0,e.r1); e.ccw=!e.ccw; }
        }
    }
    auto in3=[&](double a,double r,double f) { return o+z*a+(x*dmath::cos(f)+y*dmath::sin(f))*r; };
    auto curve=[&](const El& e,double f) {
        P a=in3(e.a0,e.r0,f),b=in3(e.a1,e.r1,f);
        if (!e.arc) return nurbs::line(a,b);
        P n=cross(z,x*dmath::cos(f)+y*dmath::sin(f)); // normal of the half-plane: a x rho
        return arc(in3(e.ac,e.rc,f),e.ccw?n:n*-1.,a,b);
    };
    auto on_axis=[&](double r) { return r<=tol; };
    // Make a loop counter-clockwise around the outward normal n (seen from outside).
    auto aim=[](nurbs::Loop& loop,P n) {
        P sum{},c{};
        int m=0;
        for (auto& k:loop) for (int j=0;j<16;++j) { c=c+k(j/16.); ++m; }
        c=c/double(m);
        P previous=loop.front()(0);
        for (auto& k:loop) for (int j=1;j<=16;++j) { P q=k(j/16.); sum=sum+cross(previous-c,q-c); previous=q; }
        if (dot(sum,n)<0) {
            std::reverse(loop.begin(),loop.end());
            for (auto& k:loop) k=nurbs::times(k);
        }
    };
    std::vector<Piece> out;
    const double mid=angle/2;
    for (auto& e:els) {
        if (!e.arc && on_axis(e.r0) && on_axis(e.r1)) continue; // on the axis: the edge between the caps
        Surface d;
        d.o=o; d.z=z; d.x=x;
        if (!e.arc) {
            if (instr::abs(e.r1-e.r0)<=tol) { d.kind=Surface::cylinder; d.r=e.r0; }
            else if (instr::abs(e.a1-e.a0)<=tol) { d.kind=Surface::plane; d.o=o+z*e.a0; }
            else {
                d.kind=Surface::cone; d.o=o+z*e.a0; d.r=e.r0;
                d.angle=dmath::atan2(e.r1-e.r0,e.a1-e.a0);
                if (d.angle>pi/2) d.angle-=pi;
                if (d.angle<-pi/2) d.angle+=pi;
            }
        } else if (instr::abs(e.rc)<=tol) { d.kind=Surface::sphere; d.o=o+z*e.ac; d.r=e.R; }
        else {
            require(instr::abs(instr::abs(e.rc)-e.R)>tol,"revolve: horn torus not supported yet");
            d.kind=Surface::torus; d.o=o+z*e.ac; d.R=e.rc; d.r=e.R;
        }
        // Outward normal in the middle of the element, halfway along the angle.
        Curve k=curve(e,mid);
        auto [pm,tm]=k.touch(.5);
        P n=cross(z,x*dmath::cos(mid)+y*dmath::sin(mid));
        P outer=one(cross(tm,n));
        P nn;
        d.foot(pm,nn,pm);
        Piece s{d,dot(nn,outer)>0,{}};
        auto swept=[&](double a,double r) { return arc(o+z*a,z,in3(a,r,0),in3(a,r,angle)); };
        nurbs::Loop loop;
        loop.push_back(curve(e,0));
        if (!on_axis(e.r1)) loop.push_back(swept(e.a1,e.r1));
        loop.push_back(nurbs::times(curve(e,angle)));
        if (!on_axis(e.r0)) loop.push_back(nurbs::times(swept(e.a0,e.r0)));
        aim(loop,outer);
        s.loops.push_back(loop);
        out.push_back(std::move(s));
    }
    // Cap faces: the sketch in the start and end half-plane.
    for (double f:{0.,angle}) {
        Surface d;
        d.kind=Surface::plane; d.o=o;
        P n=cross(z,x*dmath::cos(f)+y*dmath::sin(f));
        d.z=f==0?n*-1.:n; // outward: against the direction of rotation at the start
        d.x=x;
        Piece s{d,true,{}};
        nurbs::Loop loop;
        for (auto& e:els) loop.push_back(curve(e,f));
        aim(loop,d.z);
        s.loops.push_back(loop);
        out.push_back(std::move(s));
    }
    return sew(out);
}
}
