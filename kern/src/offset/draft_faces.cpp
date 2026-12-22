// Draft of chosen faces of any body (see offset/offset.h): the topology stays, the chosen faces turn, and every point and edge at
// a face that turned is computed again as the intersection of the surfaces around it.
//
// A plane turns about its intersection line with the neutral plane until its outward normal n has n . pull = sin(angle). A
// cylinder or cone along the pull direction becomes the cone with that angle through its circle in the neutral plane. Both keep
// their section with the neutral plane. A face that is tangent to a drafted one along an edge takes the same draft: a plane and a
// cylinder tangent along a generator stay tangent, because their sections with the neutral plane stay tangent and the angle is
// the same.
//
// A sharp edge is the intersection of its two faces. Along a smooth edge that intersection is undetermined (the normals
// coincide), so there the second surface is the normal surface of the old edge: the plane, cylinder or cone that contains the
// edge and the normals along it. The draft moves a point of such an edge within that surface, and the result is accepted only if it
// also lies on both faces.
//
// An edge between two faces on one surface (a cylinder in two halves) means nothing for the shape, and the new edges may well cross
// it: such faces are first joined into one.
//
// The angle grows from the present one to the asked one in steps, and every point is followed (Newton on the distances to its
// surfaces). An edge that shrinks to nothing or turns round on the way changes the topology: that is a refusal.
#include "offset/offset.h"
#include "offset/openings.h"
#include "core/types.h"
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <functional>
#include <optional>
#include <string>
#include <utility>
#include <vector>
#include "core/libm.h"

namespace wkern::noffset {
namespace {
using rolling_ball::Hull;
using rolling_ball::Surface;
using nurbs::Curve;
using free11::P;
using free11::dot;
using free11::cross;
using free11::norm;
constexpr double pi=3.14159265358979323846;
constexpr int steps=8;       // of the angle
constexpr double smooth=1e-6; // sine of the angle between the normals along a smooth edge

[[noreturn]] void refuse(const std::string& what,P at) {
    char b[96];
    std::snprintf(b,sizeof b," at (%.6g, %.6g, %.6g)",at.x,at.y,at.z);
    throw Unsupported(what+b);
}
P unit_of(P a) { const double l=norm(a); require(l>0,"zero direction"); return a/l; }
P turned(P v,P axis,double angle) { // Rodrigues
    const double c=dmath::cos(angle),s=dmath::sin(angle);
    return v*c+cross(axis,v)*s+axis*(dot(axis,v)*(1-c));
}
Surface plane_through(P o,P z) {
    Surface d;
    d.o=o; d.z=unit_of(z);
    d.x=unit_of(cross(d.z,std::abs(d.z.z)<.75?P{0,0,1}:P{1,0,0}));
    return d;
}
// Signed distance to an unbounded surface, and its normal there.
double distance(const Surface& d,P q,P& n) { const P f=d.foot(q,n,q); return dot(q-f,n); }

// A face that turns: a plane about axis over angle, or a cone (cylinder) with radius r at o whose angle goes from one to the other.
struct Turning {
    Surface old;
    P o,axis;
    double r=0,from=0,to=0;
    Surface at(double s) const {
        Surface d=old;
        d.o=o;
        if (old.kind==Surface::plane) {
            d.z=turned(old.z,axis,to*s);
            d.x=turned(old.x,axis,to*s);
            return d;
        }
        d.r=r;
        d.angle=s<1?from+(to-from)*s:to;
        d.kind=d.angle==0?Surface::cylinder:Surface::cone;
        if (d.angle<0) { d.z=d.z*-1.; d.angle=-d.angle; } // the same cone, along an axis on which it widens
        return d;
    }
};
const char* name_of(Surface::Kind k) {
    switch (k) {
    case Surface::plane: return "a plane";
    case Surface::cylinder: return "a cylinder";
    case Surface::cone: return "a cone";
    case Surface::sphere: return "a sphere";
    case Surface::torus: return "a torus";
    default: return "a free-form face";
    }
}

Turning turning(const rolling_ball::Face& v,const FaceDraft& w,P pull,P where,bool chosen) {
    Turning t;
    t.old=v.d;
    const double target=w.degrees*pi/180,out=v.sense?1:-1;
    const P m=unit_of(w.normal),z=unit_of(v.d.z);
    t.old.z=z;
    if (v.d.kind==Surface::plane) {
        const P n=z*out,line=cross(n,m);
        if (!(norm(line)>1e-9)) refuse("the face is parallel to its neutral plane, so there is no line to turn it about",where);
        t.axis=unit_of(line);
        // n turned over an angle a: n . pull cos a + (axis x n) . pull sin a = sin(target); of the two solutions the nearest.
        const double c=dot(n,pull),s=dot(cross(t.axis,n),pull),h=dmath::hypot(c,s),k=dmath::sin(target);
        if (!(h>std::abs(k))) refuse("the pull direction runs along the neutral line, so turning the face about it cannot give this angle",where);
        const double middle=dmath::atan2(s,c),half=dmath::acos(k/h);
        auto wrapped=[](double a) { return a>pi?a-2*pi:a<-pi?a+2*pi:a; };
        const double a=wrapped(middle+half),b=wrapped(middle-half);
        t.to=std::abs(a)<std::abs(b)?a:b;
        // A point of the neutral line: from the carrier point, within the face plane, to the neutral plane.
        const P down=cross(t.axis,n);
        t.o=v.d.o+down*(dot(w.point-v.d.o,m)/dot(down,m));
        return t;
    }
    if (v.d.kind!=Surface::cylinder && v.d.kind!=Surface::cone)
        refuse(std::string(chosen?"the face is ":"the draft runs on over a smooth edge into ")+name_of(v.d.kind)+", which has no drafted form",where);
    if (norm(cross(z,pull))>1e-9) refuse("the axis of a cylinder or cone does not run along the pull direction, so it has no drafted form",where);
    if (norm(cross(z,m))>1e-9) refuse("the neutral plane is not perpendicular to the axis of a cylinder or cone",where);
    const double height=dot(w.point-v.d.o,z);
    t.from=v.d.kind==Surface::cone?v.d.angle:0;
    t.to=-target*out*(dot(z,pull)>0?1:-1);
    t.o=v.d.o+z*height;
    t.r=v.d.r+(t.from!=0?height*dmath::tan(t.from):0);
    if (!(t.r>0)) refuse("the neutral plane passes the apex of the cone",where);
    return t;
}

// The point nearest to x (by Newton steps) that lies on all the surfaces. False when they do not determine a point there.
bool meet(const std::vector<Surface>& d,P& x,double size) {
    for (int it=0;it<60;++it) {
        double a[3][3]={},b[3]={};
        for (auto& s:d) {
            P n;
            const double h=distance(s,x,n),v[3]={n.x,n.y,n.z};
            for (int i=0;i<3;++i) { b[i]-=h*v[i]; for (int j=0;j<3;++j) a[i][j]+=v[i]*v[j]; }
        }
        const P r0{a[0][0],a[0][1],a[0][2]},r1{a[1][0],a[1][1],a[1][2]},r2{a[2][0],a[2][1],a[2][2]};
        const double det=dot(r0,cross(r1,r2));
        if (!(det>1e-16)) return false;
        const P step=(cross(r1,r2)*b[0]+cross(r2,r0)*b[1]+cross(r0,r1)*b[2])/det;
        x=x+step;
        if (!std::isfinite(norm(x))) return false;
        if (norm(step)<=1e-15*size) break;
    }
    for (auto& s:d) { P n; if (!(std::abs(distance(s,x,n))<=1e-9*size)) return false; }
    return true;
}

class Drafting {
public:
    Drafting(const Hull& r,const std::vector<FaceDraft>& faces,P pull):r_(r),pull_(unit_of(pull)),size_(std::max(1.,r.size())),
        at_(r.edges.size(),{-1,-1}),smooth_(r.edges.size()),turning_(r.faces.size()),edges_at_(r.points.size()),path_(r.points.size()) {
        for (std::size_t f=0;f<r.faces.size();++f) for (auto& l:r.faces[f].loops) for (int id:l) at_[index(id)][id>0?0:1]=int(f);
        for (std::size_t e=0;e<r.edges.size();++e) {
            require(at_[e][0]>=0 && at_[e][1]>=0,"an edge without a second face");
            smooth_[e]=is_smooth(int(e));
            edges_at_[std::size_t(r.edges[e].a)].push_back(int(e));
            if (r.edges[e].b!=r.edges[e].a) edges_at_[std::size_t(r.edges[e].b)].push_back(int(e));
        }
        for (auto& w:faces) choose(w);
    }
    Hull result() {
        for (std::size_t v=0;v<r_.points.size();++v) if (moves(int(v))) follow(int(v));
        Hull out=r_;
        for (std::size_t v=0;v<path_.size();++v) if (!path_[v].empty()) out.points[v]=path_[v].back();
        for (std::size_t e=0;e<r_.edges.size();++e) if (changed(int(e))) out.edges[e].k=edge(int(e),out.deviation);
        for (std::size_t f=0;f<r_.faces.size();++f) if (turning_[f]) out.faces[f].d=turning_[f]->at(1);
        for (std::size_t e=0;e<r_.edges.size();++e) {
            const auto [a,b]=at_[e];
            if (smooth_[e] && a!=b && (turning_[std::size_t(a)] || turning_[std::size_t(b)]))
                out.touch.push_back({out.faces[std::size_t(a)].d,out.faces[std::size_t(b)].d});
        }
        return out;
    }

private:
    static std::size_t index(int id) { return std::size_t(std::abs(id)-1); }
    P normal(int f,P q) const { P n; r_.faces[std::size_t(f)].d.foot(q,n,q); return r_.faces[std::size_t(f)].sense?n:n*-1.; }
    Surface carrier(int f,int j) const { auto& t=turning_[std::size_t(f)]; return t?t->at(double(j)/steps):r_.faces[std::size_t(f)].d; }
    bool is_smooth(int e) const {
        const auto [a,b]=at_[std::size_t(e)];
        if (a==b) return true; // the seam of a face with itself
        for (double t:{.25,.5,.75}) {
            const P q=r_.edges[std::size_t(e)].k(t),n=normal(a,q),m=normal(b,q);
            if (!(norm(cross(n,m))<=smooth && dot(n,m)>0)) return false;
        }
        return true;
    }
    void choose(const FaceDraft& w) {
        std::vector<int> open{w.face};
        while (!open.empty()) {
            const int f=open.back();
            open.pop_back();
            auto& v=turning_[std::size_t(f)];
            const P where=r_.edges[index(r_.faces[std::size_t(f)].loops.front().front())].k(.5);
            auto t=turning(r_.faces[std::size_t(f)],w,pull_,where,f==w.face);
            if (v) {
                const bool same=std::abs(v->to-t.to)<=1e-12 && std::abs(v->r-t.r)<=1e-9*size_ &&
                                norm(cross(v->axis,t.axis))<=1e-9 && std::abs(dot(t.o-v->o,cross(v->axis,v->old.z)))<=1e-9*size_;
                if (!same) refuse("two different drafts meet in one face, or in faces that are tangent",where);
                continue;
            }
            v=std::move(t);
            for (auto& l:r_.faces[std::size_t(f)].loops) for (int id:l) if (smooth_[index(id)])
                for (int g:at_[index(id)]) if (g!=f && !turning_[std::size_t(g)]) open.push_back(g);
        }
    }
    bool turns(int e) const { for (int f:at_[std::size_t(e)]) if (turning_[std::size_t(f)]) return true; return false; }
    bool changed(int e) const {
        const auto& x=r_.edges[std::size_t(e)];
        return turns(e) || !path_[std::size_t(x.a)].empty() || !path_[std::size_t(x.b)].empty();
    }
    // The surface that contains a smooth edge and the normals of its faces along it.
    Surface normal_surface(int e) const {
        const Curve& k=r_.edges[std::size_t(e)].k;
        std::vector<P> m;
        for (int i=0;i<=16;++i) m.push_back(k(i/16.));
        const auto shape=rolling_ball::recognize(m,1e-9*size_);
        const P n=normal(at_[std::size_t(e)][0],m[8]);
        Surface d;
        if (shape.kind==1) d=plane_through(m[8],cross(m[16]-m[0],n));
        else if (shape.kind==2) {
            const P e1=unit_of(m[8]-shape.c);
            const double up=dot(n,shape.n),along=dot(n,e1);
            if (std::abs(up)<=1e-9) d=plane_through(shape.c,shape.n);
            else {
                d=plane_through(shape.c,shape.n*(up>0?1.:-1.));
                d.r=shape.R;
                d.angle=std::abs(along)<=1e-9?0:dmath::atan2(along,std::abs(up));
                d.kind=d.angle==0?Surface::cylinder:Surface::cone;
            }
        } else refuse("a smooth edge that is neither a line nor a circle ends at a face that moves",m[8]);
        for (int i=1;i<16;++i) { // the normals must lie in it all along the edge (at an end may be the apex of a cone)
            P q;
            const double h=distance(d,m[std::size_t(i)],q);
            if (!(std::abs(h)<=1e-8*size_ && std::abs(dot(q,normal(at_[std::size_t(e)][0],m[std::size_t(i)])))<=smooth))
                refuse("the normals along a smooth edge do not lie in one plane, cylinder or cone",m[std::size_t(i)]);
        }
        return d;
    }
    // The two surfaces an edge lies on at step j.
    std::vector<Surface> surfaces(int e,int j) const {
        const auto [a,b]=at_[std::size_t(e)];
        if (smooth_[std::size_t(e)]) return {carrier(a,j),normal_surface(e)};
        return {carrier(a,j),carrier(b,j)};
    }
    bool moves(int v) const {
        return std::any_of(edges_at_[std::size_t(v)].begin(),edges_at_[std::size_t(v)].end(),[&](int e) { return turns(e); });
    }
    // The way of vertex v on its faces and in the normal surfaces of its smooth edges.
    void follow(int v) {
        const auto& edges=edges_at_[std::size_t(v)];
        std::vector<int> faces;
        std::vector<Surface> fixed;
        for (int e:edges) {
            for (int f:at_[std::size_t(e)]) if (std::find(faces.begin(),faces.end(),f)==faces.end()) faces.push_back(f);
            if (smooth_[std::size_t(e)]) fixed.push_back(normal_surface(e));
        }
        P x=r_.points[std::size_t(v)];
        auto surfaces_at=[&](int j) { auto d=fixed; for (int f:faces) d.push_back(carrier(f,j)); return d; };
        if (P q=x;!meet(surfaces_at(0),q,size_)) { // a point within an edge between two faces: it stays in the plane across the edge
            const auto& k=r_.edges[std::size_t(edges.front())];
            fixed.push_back(plane_through(x,k.k.touch(k.a==v?0.:1.).second));
        }
        auto& row=path_[std::size_t(v)];
        row.push_back(x);
        for (int j=1;j<=steps;++j) {
            if (!meet(surfaces_at(j),x,size_)) refuse("the faces around a vertex no longer meet in one point",r_.points[std::size_t(v)]);
            row.push_back(x);
        }
    }
    P point(int v,int j) const { auto& row=path_[std::size_t(v)]; return row.empty()?r_.points[std::size_t(v)]:row[std::size_t(j)]; }

    // A family of planes that cuts the edge once each at every step, for a parameter that depends on the shape and not on the old
    // curve (whose speed may vanish): planes across the chord, or through the axis of one of the faces.
    struct Fan {
        P o,axis,x,y;            // through the axis; the angle from x to y
        bool turns=false;        // otherwise across the chord
        std::vector<P> a,b;      // the ends of the edge per step
        std::vector<double> from,to; // their angles per step
        std::vector<double> key; // rising from 0 to 1, per point of the old edge
        std::vector<P> on;
        double angle(P q) const { return dmath::atan2(dot(q-o,y),dot(q-o,x)); }
        Surface plane(double u,int step) const {
            const std::size_t j=std::size_t(step);
            if (!turns) return plane_through(a[j]*(1-u)+b[j]*u,b[j]-a[j]);
            const double v=from[j]+(to[j]-from[j])*u;
            return plane_through(o,x*-dmath::sin(v)+y*dmath::cos(v));
        }
        P start(double u) const {
            const std::size_t i=std::size_t(std::clamp<std::ptrdiff_t>(std::upper_bound(key.begin(),key.end(),u)-key.begin(),1,
                                                                       std::ptrdiff_t(key.size())-1));
            const double w=std::clamp((u-key[i-1])/(key[i]-key[i-1]),0.,1.);
            return on[i-1]*(1-w)+on[i]*w;
        }
    };
    std::optional<Fan> fan_of(int e) const {
        const auto& old=r_.edges[std::size_t(e)];
        Fan base;
        for (int j=0;j<=steps;++j) { base.a.push_back(point(old.a,j)); base.b.push_back(point(old.b,j)); }
        for (int i=0;i<=256;++i)
            if (const P q=old.k(i/256.);base.on.empty() || norm(q-base.on.back())>1e-6*size_) base.on.push_back(q);
        const auto& m=base.on;
        if (m.size()<2) return std::nullopt;
        // The keys must rise along the old edge by at least a fifth of the length travelled.
        auto accept=[&](Fan& fan,const std::function<double(P,P)>& travel) {
            fan.key={0};
            for (std::size_t i=1;i<m.size();++i) {
                const double step=travel(m[i-1],m[i]),arm=fan.turns?norm(cross(m[i]-fan.o,fan.axis)):1;
                if (!(step*arm>.2*norm(m[i]-m[i-1]))) return false;
                fan.key.push_back(fan.key.back()+step);
            }
            const double whole=fan.key.back();
            for (double& k:fan.key) k/=whole;
            if (!fan.turns) return true;
            double from=fan.angle(m.front()),to=from+whole; // each step near the one before
            auto near_to=[](double v,double k) { return v+2*pi*std::round((k-v)/(2*pi)); };
            for (int j=0;j<=steps;++j) {
                fan.from.push_back(from=near_to(fan.angle(fan.a[std::size_t(j)]),from));
                fan.to.push_back(to=near_to(fan.angle(fan.b[std::size_t(j)]),to));
                if (!(to>from)) return false;
            }
            return true;
        };
        if (old.a!=old.b) {
            Fan fan=base;
            const P x=unit_of(m.back()-m.front());
            if (accept(fan,[&](P p,P q) { return dot(q-p,x); })) return fan;
        }
        for (int f:at_[std::size_t(e)]) {
            const Surface s=carrier(f,steps);
            if (s.kind==Surface::plane || s.kind==Surface::spline) continue;
            for (double sense:{1.,-1.}) {
                Fan fan=base;
                fan.turns=true; fan.o=s.o; fan.axis=s.z*sense; fan.x=plane_through(s.o,s.z).x; fan.y=cross(fan.axis,fan.x);
                if (accept(fan,[&](P p,P q) {
                        const double t=fan.angle(q)-fan.angle(p);
                        return t>pi?t-2*pi:t<-pi?t+2*pi:t;
                    })) return fan;
            }
        }
        return std::nullopt;
    }

    Curve edge(int e,double& deviation) const {
        const auto& old=r_.edges[std::size_t(e)];
        for (int j=1;j<=steps && old.a!=old.b;++j) {
            const P now=point(old.b,j)-point(old.a,j),before=point(old.b,j-1)-point(old.a,j-1);
            if (!(dot(now,before)>0 && norm(now)>1e-9*size_)) refuse("an edge shrinks to nothing, so the faces beside it would have to disappear",old.k(.5));
        }
        std::array<std::vector<Surface>,steps+1> d;
        for (int j=1;j<=steps;++j) d[std::size_t(j)]=surfaces(e,j);
        const auto fan=fan_of(e);
        // The point of the new edge at u in [0, 1], followed from the old edge: in the planes of the fan, or else along with the end
        // points in the plane across the old edge at its parameter u.
        auto f=[&](double u) {
            auto [x,t]=old.k.touch(u);
            if (fan) x=fan->start(u);
            for (int j=1;j<=steps;++j) {
                x=x+(point(old.a,j)-point(old.a,j-1))*(1-u)+(point(old.b,j)-point(old.b,j-1))*u;
                auto on=d[std::size_t(j)];
                on.push_back(fan?fan->plane(u,j):plane_through(x,t));
                if (!meet(on,x,size_)) refuse("the faces along an edge no longer meet",old.k(u));
            }
            return x;
        };
        const auto faces=at_[std::size_t(e)];
        const Surface left=carrier(faces[0],steps),right=carrier(faces[1],steps);
        auto off=[&](P q) { P n; return std::max(std::abs(distance(left,q,n)),std::abs(distance(right,q,n))); };
        double error=0;
        const Curve k=curve(f,fan?nullptr:&old.k,point(old.a,steps),point(old.b,steps),off,error);
        for (int i=0;i<=16;++i) {
            const P q=k(i/16.);
            if (!(off(q)<=1e-8*size_)) refuse("two faces that were tangent no longer are",q);
            for (auto& s:{left,right}) if (s.kind==Surface::cone && !(s.r+dot(q-s.o,s.z)*dmath::tan(s.angle)>-1e-9*size_))
                refuse("the edge passes the apex of a cone",q);
        }
        deviation=std::max(deviation,error);
        return k;
    }
    // f over [0, 1]: exact as one line, arc or conic, or as two conics (half an ellipse and more), otherwise fitted.
    // old: the curve whose parameter f follows, f is smooth between its knots only.
    Curve curve(const std::function<P(double)>& f,const Curve* old,P a,P b,const std::function<double(P)>& off,double& error) const {
        const double tol=1e-10*size_,ok=1e-9*size_;
        Curve k;
        if (rolling_ball::planar_slice(f,a,b,off,tol,ok,k,error)) return k;
        const P m=f(.5);
        std::array<Curve,2> half;
        double e0=0,e1=0;
        if (rolling_ball::planar_slice([&](double u) { return f(u/2); },a,m,off,tol,ok,half[0],e0) &&
            rolling_ball::planar_slice([&](double u) { return f(.5+u/2); },m,b,off,tol,ok,half[1],e1) &&
            half[0].g==2 && half[1].g==2 && half[0].p.size()==3 && half[1].p.size()==3) {
            error=std::max(e0,e1);
            return nurbs::chain({half[0],half[1]});
        }
        std::vector<double> breaks;
        if (old) for (double t:old->k) if (breaks.empty() || t>breaks.back()) breaks.push_back(t);
        return rolling_ball::fit_curve(f,1e-11*size_,a,b,error,breaks);
    }

    const Hull& r_;
    P pull_;
    double size_;
    std::vector<std::array<int,2>> at_;   // the faces to the left and right of every edge
    std::vector<char> smooth_;            // per edge
    std::vector<std::optional<Turning>> turning_; // per face
    std::vector<std::vector<int>> edges_at_;      // per point
    std::vector<std::vector<P>> path_;            // per point: its place at every step, empty when it does not move
};
}

Hull draft_faces(const Hull& r,const std::vector<FaceDraft>& faces,P pull,Join join) {
    require(!faces.empty(),"no faces chosen");
    for (auto& w:faces) require(std::abs(w.degrees)<90,"an angle between -90 and 90 degrees expected");
    std::vector<int> number;
    const Hull whole=rolling_ball::simplify(joined(r,join,number),1e-9*std::max(1.,r.size()),true);
    auto chosen=faces;
    for (auto& w:chosen) {
        require(w.face>=0 && std::size_t(w.face)<number.size(),"unknown face");
        w.face=number[std::size_t(w.face)];
    }
    return Drafting(whole,chosen,pull).result();
}
}
