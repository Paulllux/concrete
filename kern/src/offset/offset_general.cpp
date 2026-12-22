// General offset (growing by d > 0) of a solid that is neither convex nor 2.5D (a rounded box with a blind bore): the
// set of all points within d of the solid S, exact as a union of simple pieces.
//
// A point p outside S at distance at most d has a closest point q on the boundary of S. If q lies inside a face, then
// p lies on the normal of that face at q, at most d outward; if q lies on an edge, inside the tube of radius d around
// that edge (only for a sharp convex edge: at a concave or tangent edge the closest point is a point of a face); if q
// is a vertex, inside the ball of radius d (only where sharp convex edges meet or end). So
//
//     S + B(d) = S u (normal sweeps of the faces) u (tubes around the sharp convex edges) u (balls in the corners).
//
// The normal sweep of a face is {q + t n(q), q in the face, 0 <= t <= d}: bounded by the face itself, the shifted face
// and per boundary edge the strip between the edge and its shifted image. For a plane, a cylinder and a sphere q -> q
// + d n(q) is a linear map on the surface (translation, scaling about the axis, scaling about the center): the shifted
// face, the shifted edges and the strips (ruled surfaces between an edge and its image) are then exact. A concave
// curved face with a radius up to d (the sweep passes the axis) and other surfaces refuse with the reason.
//
// The union goes through the general boolean operation (patches::boolean): coincident faces and strips (a sweep and
// its neighbor along a tangent edge share their strip exactly) and exactly tangent surfaces are decided there.
#include "offset/offset.h"
#include "exact/orientation.h"
#include "core/types.h"
#include "boolean/patches.h"
#include "io/step.h"
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <iterator>
#include <map>
#include <optional>
#include <string>
#include <vector>
#include "core/libm.h"

namespace wkern::noffset {
namespace {
using nurbs::Curve;
using nurbs::Solid;
using nurbs::Field;
using nurbs::Analytic;
using free11::Patch;
using free11::P;
using free11::norm;
using free11::dot;
using free11::cross;

// q -> A q + b, or (radial) q -> q + d w / r with w = q - o perpendicular to the axis z (for a sphere z = 0: w = q -
// o): the normal map of a cylinder or sphere of radius r over d, the same linear map (scaling by (r + d) / r about the
// axis or the center), but computed so that a coordinate of w equal to r shifts by exactly d: the image of a point on
// a tangent line then coincides exactly with its image under the translation of the tangent plane.
struct Afb {
    double A[3][3]={{1,0,0},{0,1,0},{0,0,1}};
    P b{};
    bool radial=false;
    P o{},z{};
    double r=1,d=0;
    P operator()(P q) const {
        if (radial) {
            P w=q-o;
            w=w-z*dot(w,z);
            return q+P{w.x/r*d,w.y/r*d,w.z/r*d};
        }
        return P{A[0][0]*q.x+A[0][1]*q.y+A[0][2]*q.z,A[1][0]*q.x+A[1][1]*q.y+A[1][2]*q.z,
                 A[2][0]*q.x+A[2][1]*q.y+A[2][2]*q.z}+b;
    }
};
Curve image(Curve k,const Afb& m) { for (auto& p:k.p) p=m(p); return k; }
Patch image(Patch l,const Afb& m) { for (auto& row:l.p) for (auto& p:row) p=m(p); return l; }

// q -> q + d n(q) on the surface of v (n the outward normal), with the label of the shifted surface.
struct Normal { Afb m; std::shared_ptr<Analytic> label; };
Normal normal_map(const Field& v,double d) {
    Normal u;
    const Analytic* a=v.analytic.get();
    if (!v.patch.gu) {
        P n=v.n;
        if (a && a->kind==0) n=a->z*(a->sense?1.:-1.);
        n=n/norm(n);
        u.m.b=n*d;
        if (a) { u.label=std::make_shared<Analytic>(*a); u.label->o=a->o+n*d; }
        return u;
    }
    require(a && (a->kind==1 || a->kind==3),"offset: general offset only with planar, cylindrical and spherical faces");
    const double s=a->sense?1.:-1.;  // the outward normal is the natural one (away from axis or center) or opposite to it
    const double r2=a->r+s*d;      // the radius of the parallel surface (Rossignac and Requicha 1986, 2.6: same kind)
    require(r2>0,"offset: a curved face with a radius up to the distance (the normal sweep passes the axis or the center)");
    // Scaling by (r + s d) / r about the center (sphere) or perpendicular to the axis (cylinder), computed radially.
    u.m.radial=true;
    u.m.o=a->o;
    u.m.z=a->kind==3?P{}:a->z/norm(a->z);
    u.m.r=a->r;
    u.m.d=s*d;
    u.label=std::make_shared<Analytic>(*a);
    u.label->r=r2;
    return u;
}

// The oriented curves of a loop of v.
std::vector<Curve> loop(const Solid& g,const std::vector<int>& l) {
    std::vector<Curve> out;
    for (int id:l) {
        const Curve& k=g.edges[std::size_t(std::abs(id)-1)].curve;
        out.push_back(id>0?k:nurbs::times(k));
    }
    return out;
}

// Three points on the surface of a planar face (point, point plus x, point plus z x x).
bool three(const Field& v,std::array<std::array<double,3>,3>& p) {
    if (v.analytic && v.analytic->kind==0) {
        const auto& a=*v.analytic;
        const P b=a.o+a.x,c=a.o+cross(a.z,a.x);
        p={{{a.o.x,a.o.y,a.o.z},{b.x,b.y,b.z},{c.x,c.y,c.z}}};
        return true;
    }
    return false;
}

// A piece of the normal sweep of face f of g as a closed solid: between two images of the face under the maps M0
// (lower) and M1 (upper) of its surface, with the strips between the images of its edges. An image that collapses onto
// the axis of a cylinder (lower or upper false) has no face. The usual case: M0 the identity, M1 the normal map over
// the distance. flip: the piece lies on the other side of its images than the normal map says (past the axis of a
// concave cylindrical face): upper face and strips reversed. inner: the piece lies on the material side of the face
// (shrinking): the whole piece reversed, the face itself as in g.
Solid sweep_between(const Solid& g,std::size_t f,const Afb& M0,const Afb& M1,bool lower,bool upper,
                    const std::shared_ptr<Analytic>& label_upper,bool times,bool inner=false,
                    const std::shared_ptr<Analytic>& label_lower=nullptr) {
    const Field& v=g.fields[f];
    require(!times || v.patch.gu,"offset: reversed sweep only of a curved face");
    // The other face at an edge of f.
    auto neighbor=[&](int id)->const Field* {
        for (std::size_t h=0;h<g.fields.size();++h) if (h!=f)
            for (auto& l:g.fields[h].loops) for (int j:l) if (std::abs(j)==std::abs(id)) return &g.fields[h];
        return nullptr;
    };
    Solid s;
    std::vector<std::vector<Curve>> loops;
    for (auto& l:v.loops) loops.push_back(loop(g,l));
    // Lower side: the face itself (or its image under M0), reversed.
    if (lower) {
        std::vector<nurbs::Loop> lo;
        for (auto& l:loops) { lo.emplace_back(); for (auto& k:l) lo.back().push_back(image(k,M0)); }
        std::vector<nurbs::Loop> holes;
        for (std::size_t i=1;i<lo.size();++i) holes.push_back(inner?lo[i]:nurbs::times(lo[i]));
        const nurbs::Loop outer=inner?lo[0]:nurbs::times(lo[0]);
        if (!v.patch.gu) s.face(outer,holes);
        else s.trim(image(v.patch,M0),outer,holes,v.around==inner);
        const Analytic* ao=label_lower?label_lower.get():v.analytic.get();
        if (ao) { auto a=std::make_shared<Analytic>(*ao); a->sense=a->sense==inner; s.fields.back().analytic=a; }
    }
    // Upper side: the shifted face.
    if (upper) {
        std::vector<nurbs::Loop> lb;
        for (auto& l:loops) { lb.emplace_back(); for (auto& k:l) lb.back().push_back(times?nurbs::times(image(k,M1)):image(k,M1)); }
        if (times) for (auto& l:lb) std::reverse(l.begin(),l.end());
        if (inner) for (auto& l:lb) l=nurbs::times(l);
        std::vector<nurbs::Loop> holes(lb.begin()+1,lb.end());
        if (!v.patch.gu) s.face(lb[0],holes);
        else s.trim(image(v.patch,M1),lb[0],holes,(v.around!=times)!=inner);
        if (label_upper) {
            if (!inner) s.fields.back().analytic=label_upper;
            else { auto a=std::make_shared<Analytic>(*label_upper); a->sense=!a->sense; s.fields.back().analytic=a; }
        }
    }
    // Strips: the ruled surfaces between every boundary edge and its image (the normals along the edge), always made
    // in the sense of the edge itself (and reversed where needed): two faces along a tangent edge then have exactly
    // the same strip, which the union recognizes as coincident. A planar strip (all poles exactly in one plane: a
    // segment on a plane or a cylinder lateral, a circle perpendicular to the axis) becomes a planar face: that is how
    // the union recognizes that it coincides with a planar face (the floor of a bore).
    for (auto& l:v.loops) for (int id:l) {
        const Curve& k=g.edges[std::size_t(std::abs(id)-1)].curve;
        const Patch patch=nurbs::ruled(image(k,M0),image(k,M1));
        const bool around=((id<0)!=times)!=inner;
        std::vector<std::array<double,3>> q;
        for (auto& row:patch.p) for (P x:row) q.push_back({x.x,x.y,x.z});
        std::size_t i1=0,i2=0;
        double l1=0,l2=0;
        for (std::size_t j=1;j<q.size();++j) {
            const double dx=q[j][0]-q[0][0],dy=q[j][1]-q[0][1],dz=q[j][2]-q[0][2],ll=dx*dx+dy*dy+dz*dz;
            if (ll>l1) { l1=ll; i1=j; }
        }
        const P a{q[0][0],q[0][1],q[0][2]},b{q[i1][0],q[i1][1],q[i1][2]};
        for (std::size_t j=1;j<q.size();++j) {
            const double ll=norm(cross(b-a,P{q[j][0],q[j][1],q[j][2]}-a));
            if (ll>l2) { l2=ll; i2=j; }
        }
        bool flat=l2>0;
        for (auto& x:q) flat=flat && exact::orient3d(q[0].data(),q[i1].data(),q[i2].data(),x.data())==0;
        // The strip lies on the surface of the neighbor along the edge if that neighbor contains the normals of this
        // face: a cylinder with its axis parallel to the normal of a planar face (the hole in a face, shifted along
        // its normal), or a planar face that holds all poles of the strip exactly. The strip then gets the label of
        // that neighbor: the union recognizes the coincidence exactly (same surface) instead of looking for an
        // intersection line between two pieces of the same surface.
        const Field* bv=neighbor(id);
        const Analytic* ba=bv?bv->analytic.get():nullptr;
        if (!flat) {
            s.append(patch,around);
            if (ba && ba->kind==1 && !v.patch.gu && v.analytic && v.analytic->kind==0) {
                const double za[3]={ba->z.x,ba->z.y,ba->z.z},zn[3]={v.analytic->z.x,v.analytic->z.y,v.analytic->z.z};
                if (exact::parallel(za,zn)) {
                    auto e=std::make_shared<Analytic>(*ba);
                    const auto j=patch(.5,.5);
                    P nl=cross(j.du,j.dv);
                    if (around) nl=nl*-1.;
                    const P zz=ba->z/norm(ba->z);
                    P rad=j.p-ba->o;
                    rad=rad-zz*dot(rad,zz);
                    e->sense=dot(nl,rad)>0;
                    s.fields.back().analytic=e;
                }
            }
            continue;
        }
        nurbs::Loop edge{nurbs::edge(patch,0),nurbs::edge(patch,1),nurbs::edge(patch,2),nurbs::edge(patch,3)};
        s.face(around?nurbs::times(edge):edge);
        std::array<std::array<double,3>,3> pb;
        if (ba && ba->kind==0 && three(*bv,pb)) {
            bool in=true;
            for (auto& x:q) in=in && exact::orient3d(pb[0].data(),pb[1].data(),pb[2].data(),x.data())==0;
            if (in) {
                auto e=std::make_shared<Analytic>(*ba);
                e->sense=dot(s.fields.back().n,ba->z)>0;
                s.fields.back().analytic=e;
            }
        }
    }
    s.check();
    return s;
}
// The normal sweep of face f over the distance d.
Solid sweep(const Solid& g,std::size_t f,double d) {
    const Normal N=normal_map(g.fields[f],d);
    return sweep_between(g,f,Afb{},N.m,true,true,N.label,false);
}
// Shrinking: the sweep of face f from e outward to t inward, {q + s n(q), -t <= s <= e}. The outward part may be
// included: a point p at distance s <= e above the face that still lies in S has a boundary point of S on the segment
// to its foot point, so its distance to the boundary is below s <= t and it belongs to what is taken off S. This way
// no face of the piece coincides with a face of S (the faces of S lie inside the piece); only the strips of neighbors
// coincide (planes through the shared edge). to_axis: the inner side falls on the axis or the center (a convex face
// with a radius up to t).
Solid sweep_shrink(const Solid& g,std::size_t f,double e,double t,const Afb* to_axis) {
    const Normal N0=normal_map(g.fields[f],e);
    if (to_axis) return sweep_between(g,f,N0.m,*to_axis,true,false,nullptr,false,true,N0.label);
    const Normal N1=normal_map(g.fields[f],-t);
    return sweep_between(g,f,N0.m,N1.m,true,true,N1.label,false,true,N0.label);
}
// q -> o + z h + k (q - o - z h): scaling by k perpendicular to the axis (o, z) of a cylinder, nothing along the axis.
Afb scaling_around_axis(const Analytic& a,double k) {
    Afb m;
    const P z=a.z/norm(a.z);
    const double zz[3]={z.x,z.y,z.z};
    for (int i=0;i<3;++i) for (int j=0;j<3;++j) m.A[i][j]=(i==j?k:0)+(1-k)*zz[i]*zz[j];
    m.b=a.o-m(a.o);
    return m;
}
// q -> o: everything onto the center of a sphere (the sweep of a spherical face to its center).
Afb on_center_point(const Analytic& a) {
    Afb m;
    for (auto& row:m.A) for (auto& x:row) x=0;
    m.b=a.o;
    return m;
}

// Ball about c of radius d, and a tube (cylinder) of radius d around the segment a b, as closed solids.
P perpendicular_to(P z) {
    const P h=std::abs(z.x)<.9?P{1,0,0}:P{0,1,0};
    const P x=cross(z,h);
    return x/norm(x);
}
Solid revolution(const std::vector<Curve>& profile,P o,P z,P x) {
    // Profile in (rho, 0, h) about the z axis, full revolution in two half patches; the segments perpendicular to the
    // axis as planar faces.
    const P y=cross(z,x);
    auto back=[&](P q){ return o+x*q.x+y*q.y+z*q.z; };
    Solid g;
    for (auto& c:profile) {
        bool on_axis=true;
        for (auto& q:c.p) on_axis=on_axis && q.x==0;
        if (on_axis) continue;
        std::array<Patch,2> l{nurbs::rotate_quarters(c,0,2),nurbs::rotate_quarters(c,2,2)};
        for (auto& patch:l) for (auto& row:patch.p) for (auto& q:row) q=back(q);
        if (c.g==1 && c.p.size()==2 && c.p.front().z==c.p.back().z) {
            const nurbs::Loop k0{nurbs::edge(l[0],0),nurbs::edge(l[1],0)},k2{nurbs::edge(l[1],2),nurbs::edge(l[0],2)};
            const bool inner0=c.p.front().x<c.p.back().x;
            const P r0=c.p.front(),r1=c.p.back();
            std::vector<nurbs::Loop> holes;
            if ((inner0?r0.x:r1.x)>0) holes.push_back(inner0?k0:k2);
            g.face(inner0?k2:k0,holes);
            continue;
        }
        for (auto& patch:l) g.append(patch);
    }
    g.check();
    return g;
}
Solid sphere(P c,double d) {
    const double h=std::sqrt(.5);
    const Curve arc=nurbs::chain({nurbs::bezier({P{0,0,-d},P{d,0,-d},P{d,0,0}},{1,h,1}),
                                    nurbs::bezier({P{d,0,0},P{d,0,d},P{0,0,d}},{1,h,1})});
    Solid g=revolution({arc,nurbs::line(P{0,0,d},P{0,0,-d})},c,P{0,0,1},P{1,0,0});
    for (auto& v:g.fields) {
        auto a=std::make_shared<Analytic>();
        a->kind=3; a->o=c; a->z=P{0,0,1}; a->x=P{1,0,0}; a->r=d; a->sense=true;
        v.analytic=a;
    }
    return g;
}
Solid tube(P a,P b,double d) {
    const double L=norm(b-a);
    require(L>0,"offset: edge of length zero");
    const P z=(b-a)/L,x=perpendicular_to(z);
    Solid g=revolution({nurbs::line(P{0,0,0},P{d,0,0}),nurbs::line(P{d,0,0},P{d,0,L}),nurbs::line(P{d,0,L},P{0,0,L}),
                           nurbs::line(P{0,0,L},P{0,0,0})},a,z,x);
    for (auto& v:g.fields) if (v.patch.gu) {
        auto e=std::make_shared<Analytic>();
        e->kind=1; e->o=a; e->z=z; e->x=x; e->r=d; e->sense=true;
        v.analytic=e;
    }
    return g;
}
// A tube around a circular arc (center c, axis z, radius rho) from a to b: a torus sector with planar caps. m: a point
// of the arc between a and b (the sense about z: the arc runs counter-clockwise about z from a to b, otherwise about
// -z).
Solid torus_tube(P c,P z,double rho,P a,P b,P m_arc,double d) {
    require(d<rho,"offset: tube around a circular edge with a radius up to the distance (spindle torus)");
    const P x=(a-c)/norm(a-c);
    auto counterclockwise=[&](P zz,P q) { const P yy=cross(zz,x); const double t=dmath::atan2(dot(q-c,yy),dot(q-c,x)); return t>1e-12?t:t+2*wkern::pi_d; };
    if (counterclockwise(z,m_arc)>counterclockwise(z,b)) z=z*-1.;
    const P y=cross(z,x);
    const double h=counterclockwise(z,b);
    const double w=std::sqrt(.5);
    // Section: a circle of radius d around (rho, 0, 0) in the xz plane (four quarters).
    const P m{rho,0,0};
    std::vector<Curve> kw;
    const P q[4]={m+P{d,0,0},m+P{0,0,d},m-P{d,0,0},m-P{0,0,d}};
    for (int i=0;i<4;++i) {
        const P p0=q[i],p1=q[(i+1)%4];
        kw.push_back(nurbs::bezier({p0,p0+(p1-m)*1.,p1},{1,w,1}));
    }
    auto back=[&](P p){ return c+x*p.x+y*p.y+z*p.z; };
    Solid g;
    nurbs::Loop begin,end;
    for (auto& k:kw) {
        Patch l=nurbs::rotate(k,0,h);
        for (auto& row:l.p) for (auto& p:row) p=back(p);
        Curve b0=k;
        for (auto& p:b0.p) p=back(p);
        b0.p=l.p.front();
        Curve b1=k;
        b1.p=l.p.back();
        b1.w.clear();
        for (std::size_t j=0;j<k.p.size();++j) b1.w.push_back(l.w.back()[j]);
        begin.push_back(b0); end.push_back(b1);
        g.append(l);
        auto e=std::make_shared<Analytic>();
        e->kind=4; e->o=c; e->z=z; e->x=x; e->k=rho; e->r=d; e->sense=true;
        g.fields.back().analytic=e;
    }
    if (h<2*wkern::pi_d-1e-12) { g.face(begin); g.face(nurbs::times(end)); }
    g.check();
    return g;
}

// A full torus around the circle (center c, axis z, radius rho) with tube radius d: two half revolutions of the four
// quarters of the section (cos and sin exact on the quarters), in a frame with x perpendicular to z (itself a
// coordinate axis when the axis is along one): no caps and no seam at a rounded angle.
Solid full_torus(P c,P z,double rho,double d) {
    require(d<rho,"offset: tube around a circular edge with a radius up to the distance (spindle torus)");
    const P x=perpendicular_to(z),y=cross(z,x);
    const double w=std::sqrt(.5);
    const P m{rho,0,0};
    const P q[4]={m+P{d,0,0},m+P{0,0,d},m-P{d,0,0},m-P{0,0,d}};
    auto back=[&](P p){ return c+x*p.x+y*p.y+z*p.z; };
    Solid g;
    for (int i=0;i<4;++i) {
        const P p0=q[i],p1=q[(i+1)%4];
        const Curve k=nurbs::bezier({p0,p0+(p1-m),p1},{1,w,1});
        for (int h=0;h<2;++h) {
            Patch l=nurbs::rotate_quarters(k,2*h,2);
            for (auto& row:l.p) for (auto& p:row) p=back(p);
            g.append(l);
            auto e=std::make_shared<Analytic>();
            e->kind=4; e->o=c; e->z=z; e->x=x; e->k=rho; e->r=d; e->sense=true;
            g.fields.back().analytic=e;
        }
    }
    g.check();
    return g;
}

// The part of the full torus around a closed sharp convex circular edge, between a planar face perpendicular to the
// axis and a cylinder about that axis, that does not already lie in the normal sweeps of both faces: the revolution of
// the quarter of the section between their outward normals (sz along the axis, sr away from the axis). Its two flat
// sides are exactly the strips of both sweeps along the edge (a ring in the plane, a cylinder with the radius of the
// edge), and the edges of the torus face exactly the shifted edges of both faces: the union sees coincident faces and
// edges, no edge that lies only on another surface (the shifted edge of one face lies on the full torus).
Solid torus_wedge(P c,P z,double rho,double d,int sr,int sz) {
    // Towards the axis (sr < 0) with d >= rho the quarter passes the axis: only the part with rho >= 0 (what lies past
    // it is closer to the edge on the opposite side and is in the part of that side). The ring then becomes a disk and
    // the arc ends on the axis in (0, sz a), a = sqrt(d^2 - rho^2): a piece of a spindle torus with its apex on the
    // axis.
    const bool over_axis=sr<0 && d>=rho;
    const P x=perpendicular_to(z),y=cross(z,x);
    const P m{rho,0,0};
    // The arc about m from p0 to p1 (counter-clockwise, at most a quarter): middle pole the intersection of the
    // tangents.
    auto arc_around_m=[&](P p0,P p1) {
        const P a=p0-m,b=p1-m;
        const double aa=dot(a,a),ab=dot(a,b);
        return nurbs::bezier({p0,m+(a+b)*(aa/(aa+ab)),p1},{1,std::sqrt((1+ab/aa)/2),1});
    };
    std::vector<Curve> profile;
    if (!over_axis) {
        const P A{rho+sr*d,0,0},B{rho,0,sz*d};
        // The quarter from A to B about m, counter-clockwise in (rho, h): otherwise from B to A.
        const bool opposite=sr*sz>0;
        const P from=opposite?A:B,to=opposite?B:A;
        profile={arc_around_m(from,to),nurbs::line(to,m),nurbs::line(m,from)};
    } else {
        const double a=std::sqrt(d*d-rho*rho);
        const P O{0,0,0},T{rho,0,sz*d},X{0,0,sz*a};
        if (sz>0) profile={nurbs::line(m,T),arc_around_m(T,X),nurbs::line(X,O),nurbs::line(O,m)};
        else profile={nurbs::line(m,O),nurbs::line(O,X),arc_around_m(X,T),nurbs::line(T,m)};
    }
    auto back=[&](P q){ return c+x*q.x+y*q.y+z*q.z; };
    Solid g;
    for (const Curve& k:profile) {
        bool on_axis=true;
        for (auto& q:k.p) on_axis=on_axis && q.x==0;
        if (on_axis) continue;
        // Four quarter turns: every face stays within 170 degrees about the axis (one rational piece after reading
        // back).
        std::array<Patch,4> l{nurbs::rotate_quarters(k,0,1),nurbs::rotate_quarters(k,1,1),nurbs::rotate_quarters(k,2,1),
                            nurbs::rotate_quarters(k,3,1)};
        for (auto& patch:l) for (auto& row:patch.p) for (auto& q:row) q=back(q);
        if (k.g==1 && k.p.front().z==k.p.back().z) {
            // The ring (or disk) in the plane.
            const nurbs::Loop k0{nurbs::edge(l[0],0),nurbs::edge(l[1],0),nurbs::edge(l[2],0),nurbs::edge(l[3],0)},
                             k2{nurbs::edge(l[3],2),nurbs::edge(l[2],2),nurbs::edge(l[1],2),nurbs::edge(l[0],2)};
            const bool inner0=k.p.front().x<k.p.back().x;
            std::vector<nurbs::Loop> holes;
            if ((inner0?k.p.front().x:k.p.back().x)>0) holes.push_back(inner0?k0:k2);
            g.face(inner0?k2:k0,holes);
            auto e=std::make_shared<Analytic>();
            e->kind=0; e->o=c; e->x=x; e->z=dot(g.fields.back().n,z)>0?z:z*-1.; e->sense=true;
            g.fields.back().analytic=e;
            continue;
        }
        const bool arc=k.g==2;
        for (auto& patch:l) {
            g.append(patch);
            auto e=std::make_shared<Analytic>();
            e->o=c; e->z=z; e->x=x;
            if (arc) { e->kind=4; e->k=rho; e->r=d; e->sense=true; }
            else { e->kind=1; e->r=rho; e->sense=sr<0; }
            g.fields.back().analytic=e;
        }
    }
    g.check();
    return g;
}

// Outward normal of face v in q (on the surface).
P normal_in(const Field& v,P q) {
    if (!v.patch.gu) return v.n;
    if (!v.analytic) {
        // A patch without an analytic surface: the normal of the patch at the foot point of q.
        const nurbs::Chart k(v,q);
        const P uv=k.uv(q);
        const auto j=k.surface_area(uv.x,uv.y);
        P n=cross(j.du,j.dv);
        n=n/norm(n);
        return v.around?n*-1.:n;
    }
    const Analytic& a=*v.analytic;
    P n;
    if (a.kind==3) n=q-a.o;
    else { const P z=a.z/norm(a.z); n=q-a.o; n=n-z*dot(n,z); }
    n=n/norm(n);
    return a.sense?n:n*-1.;
}
}

// A curved face that moves towards its axis or center (a convex one when shrinking, a concave one when growing) keeps a
// parallel face of radius r - t (Rossignac and Requicha 1986, 2.6). The booleans take two points closer than 1e-9 x the
// largest coordinate as one: refuse when two different vertices of the face land that close, with that cause instead of the
// inconsistent edges it would give further on.
static void refuse_close_images(const Solid& S,bool shrink,double t) {
    double size=1;
    for (auto& p:S.points) size=std::max({size,std::abs(p.x),std::abs(p.y),std::abs(p.z)});
    for (std::size_t f=0;f<S.fields.size();++f) {
        const Field& v=S.fields[f];
        const Analytic* a=v.analytic.get();
        if (!v.patch.gu || !a || (a->kind!=1 && a->kind!=3) || a->sense!=shrink || !(a->r>t)) continue;
        const Afb m=normal_map(v,shrink?-t:t).m;
        std::vector<Id> hp;
        for (auto& l:v.loops) for (int id:l) {
            const auto& e=S.edges[std::size_t(std::abs(id)-1)];
            for (Id q:{e.a,e.b}) if (std::find(hp.begin(),hp.end(),q)==hp.end()) hp.push_back(q);
        }
        double smallest=1e300;
        for (std::size_t i=0;i<hp.size();++i) for (std::size_t j=i+1;j<hp.size();++j)
            smallest=std::min(smallest,norm(m(S.points[std::size_t(hp[i])])-m(S.points[std::size_t(hp[j])])));
        if (smallest<=1e-9*size) {
            char u[360];
            std::snprintf(u,sizeof u,"offset: %s by %.17g gives face %zu (radius %.17g) a parallel face of radius %.3g mm whose "
                          "vertices lie %.3g mm apart, within the hull resolution (%.3g mm): the hull cannot hold it",
                          shrink?"shrinking":"growing",t,f,a->r,a->r-t,smallest,1e-9*size);
            throw Unsupported(u);
        }
    }
}
// Shrinking a convex solid (every edge convex or exactly tangent). For a convex solid K, K |* t is the intersection
// over all unit directions n of the half-spaces n.x <= h_K(n) - t, h_K the support function (Rossignac and Requicha
// 1986, 2.4: (A n* B) |* t = (A |* t) n* (B |* t), with K the intersection of its supporting half-spaces). Per face:
// - a planar face: its half-space, shifted inward by t (the intersection with a prism beyond that plane taken off);
// - a convex cylindrical or spherical face with radius r > t: its directions give the parallel face of radius r - t
//   inside the wedge of its normals; its sweep from t outward to t inward is taken off;
// - such a face with r <= t: every normal n of it is a non-negative combination a n1 + b n2 (a + b >= |a n1 + b n2|)
//   of the normals of the planar faces that touch it along its straight edges; with n.(x - c) <= r - t <= 0 the
//   requirement then follows from those of n1 and n2: no piece of its own, the rounding vanishes and the planes next
//   to it intersect sharply. Likewise for a spherical face between such cylindrical faces (a corner sphere). Otherwise
//   a refusal.
// A sharp convex edge gives nothing: its directions too are combinations of those of its two faces. Planes (point,
// normal) whose sharp edges do not prevent the opening. open: the body does not shrink from that face; what is left
// ends on it (the cavity of a shell under the face it opens in).
struct FreePlane { P o,n; bool open=false; };
using Free=std::vector<FreePlane>;
// Whether a boolean refused because nothing is left.
static bool nothing_left(const std::string& reason) {
    for (const char* t:{"empty solid","empty bounded face"}) if (reason.find(t)!=std::string::npos) return true;
    return false;
}

static rolling_ball::Hull offset_intern(const rolling_ball::Hull& r,double d,const Free& freeform);
static rolling_ball::Hull sphere_shrink(const rolling_ball::Hull& r,const Solid& S,const std::vector<char>& kind,const std::vector<int>& forward,
                         const std::vector<int>& back,double t,const Free& freeform) {
    double low[3]={1e300,1e300,1e300},high[3]={-1e300,-1e300,-1e300};
    for (auto& p:S.points) {
        const double c[3]={p.x,p.y,p.z};
        for (int j=0;j<3;++j) { low[j]=std::min(low[j],c[j]); high[j]=std::max(high[j],c[j]); }
    }
    const P middle{(low[0]+high[0])/2,(low[1]+high[1])/2,(low[2]+high[2])/2};
    const double diag=norm(P{high[0]-low[0],high[1]-low[1],high[2]-low[2]})+1;
    auto neighbor=[&](std::size_t f,int id)->int {
        const std::size_t e=std::size_t(std::abs(id)-1);
        return forward[e]==int(f)?back[e]:forward[e];
    };
    // A planar face: without a patch, or a patch without an analytic surface with all its poles exactly in one plane.
    auto flat=[&](const Field& v) {
        if (!v.patch.gu) return true;
        if (v.analytic) return v.analytic->kind==0;
        std::vector<std::array<double,3>> q;
        for (auto& row:v.patch.p) for (P x:row) q.push_back({x.x,x.y,x.z});
        std::size_t i1=0,i2=0;
        for (std::size_t j=1;j<q.size() && !i1;++j) if (q[j]!=q[0]) i1=j;
        if (!i1) return false;
        for (std::size_t j=1;j<q.size() && !i2;++j) {
            const P a{q[i1][0]-q[0][0],q[i1][1]-q[0][1],q[i1][2]-q[0][2]},b{q[j][0]-q[0][0],q[j][1]-q[0][1],q[j][2]-q[0][2]};
            if (norm(cross(a,b))>0) i2=j;
        }
        if (!i2) return false;
        for (auto& x:q) if (exact::orient3d(q[0].data(),q[i1].data(),q[i2].data(),x.data())!=0) return false;
        return true;
    };
    auto face_face=[&](int f) { return f>=0 && flat(S.fields[std::size_t(f)]); };
    // A cylindrical face with r <= t without a piece of its own: every straight edge (along the axis) touches a planar
    // face.
    auto cylinder_redundant=[&](std::size_t f) {
        int lines=0;
        for (auto& l:S.fields[f].loops) for (int id:l) {
            const std::size_t e=std::size_t(std::abs(id)-1);
            const Curve& k=S.edges[e].curve;
            if (!(k.g==1 && k.p.size()==2)) continue;
            if (kind[e]!='r' || !face_face(neighbor(f,id))) return false;
            ++lines;
        }
        return lines>=2;
    };
    // A corner sphere without a piece of its own: every neighbor a tangent cylindrical face of the same radius that
    // gets no piece itself.
    auto sphere_redundant=[&](std::size_t f) {
        const Analytic& a=*S.fields[f].analytic;
        bool ok=true;
        for (auto& l:S.fields[f].loops) for (int id:l) {
            const int g=neighbor(f,id);
            const std::size_t e=std::size_t(std::abs(id)-1);
            ok=ok && kind[e]=='r' && g>=0 && S.fields[std::size_t(g)].analytic && S.fields[std::size_t(g)].analytic->kind==1 &&
               S.fields[std::size_t(g)].analytic->r==a.r && cylinder_redundant(std::size_t(g));
        }
        return ok;
    };
    std::vector<Solid> pieces;
    std::vector<std::string> what;
    std::vector<std::size_t> spheres,cylinders;
    // Shrinking less than the smallest radius: K = X + B(rho) with X = K |* rho (a convex solid with a smooth
    // boundary, every face planar or convex with radius of curvature >= rho: a ball of radius rho rolls freely inside
    // K, Blaschke), and then K |* t = X + B(rho - t) (support functions: h = h_X + rho - t; Rossignac and Requicha
    // 1986, 2.5: rounding is shrinking and then growing). So first shrink to rho (all roundings of radius rho vanish)
    // and then grow by rho - t: no parallel rounding to be joined to a shifted plane. Edges in a free face (the top of
    // an extended shell) may be sharp: the result deviates there, only above that face minus 2 rho - t.
    {
        double rho=1e300;
        for (std::size_t f=0;f<S.fields.size();++f) {
            const Field& v=S.fields[f];
            if (v.patch.gu && v.analytic && (v.analytic->kind==1 || v.analytic->kind==3) && v.analytic->sense)
                rho=std::min(rho,v.analytic->r);
        }
        auto in_free=[&](const Field& v) {
            if (v.patch.gu || !flat(v)) return false;
            for (auto& [o,n,open]:freeform) {
                if (open && v.c==o && v.n==n) return true;
                bool op=!open && std::abs(dot(n,v.n))==1;
                for (auto& l:v.loops) for (int id:l) for (P x:S.edges[std::size_t(std::abs(id)-1)].curve.p)
                    op=op && dot(x-o,n)==0;
                if (op) return true;
            }
            return false;
        };
        bool smooth=rho<1e300 && t<rho;
        for (std::size_t e=0;smooth && e<kind.size();++e)
            if (kind[e]!='r') smooth=in_free(S.fields[std::size_t(forward[e])]) || in_free(S.fields[std::size_t(back[e])]);
        // Direct. If every curved face vanishes when shrinking by its radius (a convex cylindrical face that touches
        // planar faces along its straight edges, a corner sphere between such cylindrical faces of the same radius),
        // then K |* s for s from the largest radius R on is the intersection of the supporting half-spaces of the
        // planar faces, each shifted by s (support function, offset.md 2), and with all radii equal to R and a smooth
        // boundary K |* t = (K |* R) grown by (R - t) (Blaschke; Rossignac and Requicha 1986, 2.5). That intersection
        // and that growth directly, with the exact decisions of the opening (rolling_ball::half_spaces): the topology
        // follows from the planes, every vertex is computed once (Sugihara and Iri: topology first). The boolean route
        // below cuts K with prisms exactly along the axes and tangent lines of the roundings (coincident edges), which
        // comes out exact in doubles only by chance. If the intersection refuses, that route follows.
        {
            double R=0;
            bool all=true,bent=false;
            for (std::size_t f=0;f<S.fields.size() && all;++f) {
                const Field& v=S.fields[f];
                if (flat(v)) continue;
                bent=true;
                const Analytic* a=v.analytic.get();
                all=a && a->sense && ((a->kind==1 && cylinder_redundant(f)) || (a->kind==3 && sphere_redundant(f)));
                if (all) R=std::max(R,a->r);
            }
            const bool opens=std::any_of(freeform.begin(),freeform.end(),[](auto& x) { return x.open; });
            std::string reason="not every rounding goes back to the planes next to it with one radius";
            auto is_open=[&](const Field& v) {
                return std::any_of(freeform.begin(),freeform.end(),[&](auto& x) { return x.open && v.c==x.o && v.n==x.n; });
            };
            // The body goes on beyond an opened face as the prism over it only if every face next to it is perpendicular to it
            // (exact: a plane, or a cylinder along the normal). Then body and prism together are convex, no plane but the
            // opened one changes, and the opened face is the whole section there, so the cavity ends inside it.
            for (std::size_t f=0;f<S.fields.size() && all;++f) if (is_open(S.fields[f]))
                for (auto& l:S.fields[f].loops) for (int id:l) {
                    const int g=neighbor(f,id);
                    const auto a=S.fields[f].analytic,b=g<0?nullptr:S.fields[std::size_t(g)].analytic;
                    bool upright=a && b && a->kind==0;
                    if (upright) {
                        const double n[3]={a->z.x,a->z.y,a->z.z},z[3]={b->z.x,b->z.y,b->z.z},zero[3]={0,0,0};
                        upright=b->kind==0?exact::perpendicular(n,zero,z):b->kind==1 && exact::parallel(n,z);
                    }
                    if (!upright) { all=false; reason="a face next to an opened face is not perpendicular to it"; }
                }
            if (all && (bent || opens) && (t>=R || (smooth && rho==R))) {
                double size=1;
                for (auto& p:S.points) size=std::max({size,std::abs(p.x),std::abs(p.y),std::abs(p.z)});
                std::vector<rolling_ball::Face> vl;
                std::vector<char> open;
                for (std::size_t f=0;f<S.fields.size();++f) {
                    const Field& v=S.fields[f];
                    if (!flat(v)) continue;
                    rolling_ball::Face w;
                    w.d.kind=rolling_ball::Surface::plane;
                    if (v.analytic && v.analytic->kind==0) {
                        w.d.o=v.analytic->o; w.d.z=v.analytic->z; w.d.x=v.analytic->x; w.sense=v.analytic->sense;
                    } else {
                        const P q=S.points[S.edges[std::size_t(std::abs(v.loops[0][0])-1)].a];
                        const P n=v.patch.gu?normal_in(v,q):v.n;
                        w.d.o=q; w.d.z=n/norm(n); w.d.x=perpendicular_to(w.d.z); w.sense=true;
                    }
                    vl.push_back(w);
                    open.push_back(is_open(v));
                }
                auto out=t>=R?rolling_ball::half_spaces(vl,t,0,size,reason,open):rolling_ball::half_spaces(vl,R,R-t,size,reason,open);
                if (out) {
                    out->deviation=std::max(out->deviation,r.deviation);
                    return *out;
                }
                if (environment_set("WKERN_ROND_SPOOR")) std::fprintf(stderr,"ball shrink direct: %s\n",reason.c_str());
            }
            if (opens) throw Unsupported("cavity as shifted half-spaces: "+reason);
        }
        refuse_close_images(S,true,t);
        if (smooth) {
            rolling_ball::Hull X=offset_intern(r,-rho,freeform);
            return offset(X,rho-t);
        }
        // Shrinking past the smallest radius: first by that radius (the roundings of that radius vanish exactly, the
        // shifted planes pass through their tangent lines), then the rest: (K |* a) |* b = K |* (a + b) (Rossignac and
        // Requicha 1986, 2.5). This way no shifted plane next to a tangent line cuts off a strip t - rho wide.
        if (rho<1e300 && t>rho) {
            rolling_ball::Hull X=offset_intern(r,-rho,freeform);
            return offset(X,rho-t);
        }
    }
    for (std::size_t f=0;f<S.fields.size();++f) {
        const Field& v=S.fields[f];
        if (flat(v)) continue;
        const Analytic* a=v.analytic.get();
        require(a && (a->kind==1 || a->kind==3) && a->sense,
            "offset: shrinking a convex solid only with planar and convex cylindrical and spherical faces");
        (a->kind==3?spheres:cylinders).push_back(f);
    }
    for (std::size_t f:spheres) {
        const Analytic& a=*S.fields[f].analytic;
        if (a.r>t) { pieces.push_back(sweep_shrink(S,f,t,t,nullptr)); what.push_back("sweep of spherical face "+std::to_string(f)); continue; }
        // A corner sphere: every neighbor a cylindrical face of the same radius that gets no piece itself.
        bool ok=true;
        for (auto& l:S.fields[f].loops) for (int id:l) {
            const int g=neighbor(f,id);
            const std::size_t e=std::size_t(std::abs(id)-1);
            ok=ok && kind[e]=='r' && g>=0 && S.fields[std::size_t(g)].analytic && S.fields[std::size_t(g)].analytic->kind==1 &&
               S.fields[std::size_t(g)].analytic->r==a.r && cylinder_redundant(std::size_t(g));
        }
        require(ok,"offset: shrinking past the radius of a spherical face that does not lie between roundings along planar faces");
    }
    for (std::size_t f:cylinders) {
        const Analytic& a=*S.fields[f].analytic;
        if (a.r>t) { pieces.push_back(sweep_shrink(S,f,t,t,nullptr)); what.push_back("sweep of cylindrical face "+std::to_string(f)); continue; }
        require(cylinder_redundant(f),"offset: shrinking past the radius of a cylindrical face that is not tangent along planar faces");
    }
    // The half-spaces of the planar faces: a prism beyond the shifted plane, amply across the solid.
    for (std::size_t f=0;f<S.fields.size();++f) {
        const Field& v=S.fields[f];
        if (!flat(v)) continue;
        const P q=S.points[S.edges[std::size_t(std::abs(v.loops[0][0])-1)].a];
        P n=v.patch.gu?normal_in(v,q):v.n;
        if (v.analytic && v.analytic->kind==0) n=v.analytic->z*(v.analytic->sense?1.:-1.);
        n=n/norm(n);
        const double h=dot(n,q)-t;
        P c0=middle-n*(dot(n,middle)-h);
        const double nn[3]={n.x,n.y,n.z};
        double* cc[3]={&c0.x,&c0.y,&c0.z};
        for (int j=0;j<3;++j) if (std::abs(nn[j])==1) *cc[j]=nn[j]*h;
        const P u=perpendicular_to(n),w=cross(n,u);
        const P b[4]={c0-u*diag-w*diag,c0+u*diag-w*diag,c0+u*diag+w*diag,c0-u*diag+w*diag};
        P o[4];
        for (int i=0;i<4;++i) o[i]=b[i]+n*(2*diag);
        Solid g;
        auto side=[&](P p0,P p1,P p2,P p3) {
            g.face({nurbs::line(p0,p1),nurbs::line(p1,p2),nurbs::line(p2,p3),nurbs::line(p3,p0)});
        };
        side(b[0],b[3],b[2],b[1]); // the lower side on the shifted plane, facing -n
        side(o[0],o[1],o[2],o[3]);
        for (int i=0;i<4;++i) side(b[i],b[(i+1)%4],o[(i+1)%4],o[i]);
        g.check();
        pieces.push_back(std::move(g));
        what.push_back("half-space of face "+std::to_string(f));
    }
    patches::Options o;
    const bool trace=environment_set("WKERN_ROND_SPOOR");
    Solid U=S;
    for (std::size_t i=0;i<pieces.size();++i) {
        if (trace) std::fprintf(stderr,"ball shrink: subtraction %zu of %zu, %s\n",i+1,pieces.size(),what[i].c_str());
        try { U=patches::boolean(U,pieces[i],'-',o); }
        catch (const std::exception& e) {
            const std::string w=e.what();
            if (nothing_left(w)) throw Unsupported("offset: the solid shrinks away entirely ("+w+")");
            throw Unsupported(w+" (at the "+what[i]+")");
        }
    }
    require(!U.fields.empty(),"offset: the solid shrinks away entirely");
    rolling_ball::Hull out=rolling_ball::read_step_text(step_text(U));
    out.deviation=std::max(out.deviation,r.deviation);
    return out;
}

rolling_ball::Hull general_offset(const rolling_ball::Hull& r,double d) { return offset_intern(r,d,{}); }
static rolling_ball::Hull offset_intern(const rolling_ball::Hull& r,double d,const Free& freeform) {
    require(d!=0,"offset: distance zero");
    // Shrinking is growing the complement (Rossignac and Requicha 1986, 2.1: S |* t = c*((c*S) |* t)): all points
    // within t of the boundary are taken off S. A point p of S closer than t to the boundary has a closest boundary
    // point q (2.6): inside a face (p on the inward normal), on an edge that is convex for the complement (a concave
    // edge of S: p in the tube), or at a vertex of such edges (p in the ball). So
    //     S |* t = S - (inward sweeps) - (tubes around the concave edges) - (balls in their corners),
    // the same pieces as for growing with convex and concave swapped. Faces that vanish follow from the subtraction.
    const bool shrink=d<0;
    const double t=std::abs(d);
    const Solid S=rolling_ball::solid(r);
    double size=1;
    for (auto& p:S.points) size=std::max({size,std::abs(p.x),std::abs(p.y),std::abs(p.z)});
    // Per edge the two faces (forward, back) and whether it is sharp and convex.
    const std::size_t nr=S.edges.size();
    std::vector<int> forward(nr,-1),back(nr,-1);
    for (std::size_t f=0;f<S.fields.size();++f) for (auto& l:S.fields[f].loops) for (int id:l)
        (id>0?forward:back)[std::size_t(std::abs(id)-1)]=int(f);
    // Tangent (exact): plane and cylinder, two surfaces that are the same, cylinder and sphere of the same radius with
    // the center on the axis.
    auto tangential=[&](const Field& a,const Field& b)->bool {
        const Analytic* x=a.analytic.get();
        const Analytic* y=b.analytic.get();
        if (!x || !y) return false;
        if (x->kind>y->kind) std::swap(x,y);
        const double zo[3]={y->o.x,y->o.y,y->o.z},zz[3]={y->z.x,y->z.y,y->z.z};
        // Two pieces of one plane with the same outward side (a union that left a wall and its extension side by side).
        if (x->kind==0 && y->kind==0) {
            const double xo[3]={x->o.x,x->o.y,x->o.z},xz[3]={x->z.x,x->z.y,x->z.z};
            return (dot(x->z,y->z)>0)==(x->sense==y->sense) && exact::parallel(xz,zz) && exact::perpendicular(xz,xo,zo);
        }
        if (x->kind==0 && y->kind==1) {
            std::array<std::array<double,3>,3> p;
            if (!three(x==a.analytic.get()?a:b,p)) return false;
            return exact::cylinder_touches_face(p[0].data(),p[1].data(),p[2].data(),zo,zz,y->r)!=0;
        }
        if (x->kind==1 && y->kind==3) {
            const double xo[3]={x->o.x,x->o.y,x->o.z},xz[3]={x->z.x,x->z.y,x->z.z};
            return x->r==y->r && exact::sphere_touches_cylinder(zo,0,xo,xz,0);
        }
        if (x->kind==y->kind && (x->kind==1 || x->kind==3)) {
            const double xo[3]={x->o.x,x->o.y,x->o.z},xz[3]={x->z.x,x->z.y,x->z.z};
            if (x->kind==3) return x->o==y->o && x->r==y->r;
            // The same cylinder: equal radius, parallel axes, the point of one on the axis of the other.
            return x->r==y->r && exact::parallel(xz,zz) && exact::sphere_touches_cylinder(zo,0,xo,xz,0);
        }
        return false;
    };
    std::vector<char> kind(nr,'h'); // 'r' tangent, 'b' sharp convex, 'h' sharp concave
    for (std::size_t e=0;e<nr;++e) {
        require(forward[e]>=0 && back[e]>=0,"offset: edge without two faces");
        const Field& v1=S.fields[std::size_t(forward[e])];
        const Field& v2=S.fields[std::size_t(back[e])];
        // Tangent: exactly on the surfaces, or by construction (Hull::touch: a rounding touches the faces its ball
        // rolled on, even where that does not come out exact in doubles).
        if (tangential(v1,v2) || (v1.analytic && v2.analytic && rolling_ball::touch_through_construction(r,*v1.analytic,*v2.analytic))) {
            kind[e]='r';
            continue;
        }
        const Curve& k=S.edges[e].curve;
        auto [q,t]=k.touch(.5);
        const P n1=normal_in(v1,q),n2=normal_in(v2,q);
        const P c=cross(n1,n2);
        const double s=dot(c,t)/std::max(1e-300,norm(t));
        require(std::abs(s)>1e-9,"offset: edge between almost tangent faces (not exactly tangent)");
        kind[e]=s>0?'b':'h';
    }
    // The edges with a tube: the sharp convex ones when growing, the sharp concave ones when shrinking.
    const char tube_edge=shrink?'h':'b';
    if (shrink && std::find(kind.begin(),kind.end(),'h')==kind.end()) return sphere_shrink(r,S,kind,forward,back,t,freeform);
    for (auto& x:freeform) if (x.open) throw Unsupported("cavity as shifted half-spaces: the body is not convex");
    refuse_close_images(S,shrink,t);
    // The pieces: every normal sweep, every tube around a sharp convex edge, every ball in a corner.
    std::vector<Solid> pieces,until_axis,over_axis;
    std::vector<std::string> what,what_until_axis,what_over_axis;
    for (std::size_t f=0;f<S.fields.size();++f) {
        const Field& v=S.fields[f];
        const Analytic* a=v.analytic.get();
        if (shrink && v.patch.gu && a && (a->kind==1 || a->kind==3) && a->sense && a->r<=t) {
            // A convex curved face with a radius up to the shrink distance: the inward normals pass the axis or the
            // center (the negative normal offset of a sphere over its radius is its center, Rossignac and Requicha
            // 1986, 2.6). Only the sector up to the axis or the center: a point past the axis lies on the normal of
            // the furthest point of its section circle, not of the closest one, so its closest boundary point lies
            // elsewhere and the piece of that point contains it (the global trim past the focal set, vegen.md 1).
            const Afb axis=a->kind==1?scaling_around_axis(*a,0):on_center_point(*a);
            until_axis.push_back(sweep_shrink(S,f,t,t,&axis));
            what_until_axis.push_back("sweep of face "+std::to_string(f)+" inward to "+(a->kind==1?"the axis":"the center"));
            continue;
        }
        if (!shrink && v.patch.gu && a && a->kind==1 && !a->sense && a->r<=d) {
            // A concave cylindrical face with a radius up to the distance: the normals pass the axis. Up to the axis
            // the sweep is the sector from the face to the axis (the image collapses onto the axis); past the axis the
            // sector to the image with k = (r - d) / r < 0, the face rotated half a turn about the axis with radius d
            // - r. The two pieces touch only along the axis: first all sectors up to the axis (before the other
            // pieces: together they fill the concave face up to the axis, and the sweeps of the neighbors then lie in
            // the filled part instead of with their edges on the concave face), the ones past it last.
            const std::string name="normal sweep of face "+std::to_string(f)+" (concave, through the axis)";
            until_axis.push_back(sweep_between(S,f,Afb{},scaling_around_axis(*a,0),true,false,nullptr,false));
            what_until_axis.push_back(name+", up to the axis");
            if (a->r<d) {
                auto e=std::make_shared<Analytic>(*a);
                e->r=d-a->r;
                e->sense=true;
                over_axis.push_back(sweep_between(S,f,scaling_around_axis(*a,0),scaling_around_axis(*a,(a->r-d)/a->r),false,true,e,true));
                what_over_axis.push_back(name+", past the axis");
            }
            continue;
        }
        if (shrink) {
            // Outward at most t, and for a concave curved face not up to its axis.
            const double e=v.patch.gu && a && !a->sense?std::min(t,a->r/2):t;
            pieces.push_back(sweep_shrink(S,f,e,t,nullptr));
        } else pieces.push_back(sweep(S,f,d));
        what.push_back("normal sweep of face "+std::to_string(f)+(v.patch.gu?" (patch)":" (planar)"));
    }
    if (shrink) {
        // First the sectors up to a center, then those up to an axis, then the rest: a point of S where a sphere
        // piece, the roundings around it and the planes meet then loses first the piece around the vertex, then the
        // pieces along the edges; in the other order the remaining pieces meanwhile touch each other only along an
        // edge (non-manifold).
        std::vector<std::size_t> order(until_axis.size());
        for (std::size_t i=0;i<order.size();++i) order[i]=i;
        std::stable_sort(order.begin(),order.end(),[&](std::size_t i,std::size_t j) {
            return (what_until_axis[i].find("center")!=std::string::npos)>(what_until_axis[j].find("center")!=std::string::npos);
        });
        std::vector<Solid> l;
        std::vector<std::string> w;
        for (std::size_t i:order) { l.push_back(std::move(until_axis[i])); w.push_back(what_until_axis[i]); }
        until_axis=std::move(l);
        what_until_axis=std::move(w);
    }
    pieces.insert(pieces.begin(),std::make_move_iterator(until_axis.begin()),std::make_move_iterator(until_axis.end()));
    what.insert(what.begin(),what_until_axis.begin(),what_until_axis.end());
    // Per sharp convex edge its surface curve: a segment, or a circle (center, axis, radius) on a cylinder
    // perpendicular to the axis or on a sphere, in a planar face. sr, sz: the outward normal of the cylinder away from
    // the axis (1) or towards it (-1), and that of the plane along z.
    struct TubeSurface { bool line=false; P cm,z; double rho=0; bool on_sphere=false; int sr=0,sz=0; };
    std::map<std::size_t,TubeSurface> tube_surface;
    std::map<Id,std::vector<std::size_t>> at_point;
    for (std::size_t e=0;e<nr;++e) if (kind[e]==tube_edge) {
        const Curve& k=S.edges[e].curve;
        at_point[S.edges[e].a].push_back(e);
        at_point[S.edges[e].b].push_back(e);
        TubeSurface bd;
        if (k.g==1 && k.p.size()==2) { bd.line=true; tube_surface[e]=bd; continue; }
        // A circular edge: on a cylindrical or spherical face and in a planar face (for a cylinder perpendicular to
        // the axis).
        const Field& v1=S.fields[std::size_t(forward[e])];
        const Field& v2=S.fields[std::size_t(back[e])];
        const Field* c=v1.analytic && v1.analytic->kind==1?&v1:v2.analytic && v2.analytic->kind==1?&v2:nullptr;
        const Field* p=!v1.patch.gu?&v1:!v2.patch.gu?&v2:nullptr;
        const Field* b=v1.analytic && v1.analytic->kind==3?&v1:v2.analytic && v2.analytic->kind==3?&v2:nullptr;
        if (!c && b && p && p->analytic && p->analytic->kind==0) {
            // On a sphere: the intersection circle of plane and sphere, about the perpendicular from the center to the
            // plane.
            const Analytic& a=*b->analytic;
            bd.z=p->analytic->z/norm(p->analytic->z);
            bd.cm=a.o+bd.z*dot(k.p.front()-a.o,bd.z);
            bd.rho=norm(k.p.front()-bd.cm);
            bd.on_sphere=true;
            tube_surface[e]=bd;
            continue;
        }
        require(c && p,"offset: sharp convex edge that is not a segment or a circle on a cylinder or sphere in a plane");
        const Analytic& a=*c->analytic;
        bd.z=a.z/norm(a.z);
        const double zz[3]={bd.z.x,bd.z.y,bd.z.z};
        std::array<std::array<double,3>,3> pp;
        require(three(*p,pp) && exact::perpendicular(zz,pp[0].data(),pp[1].data()) && exact::perpendicular(zz,pp[0].data(),pp[2].data()),
            "offset: circular edge not in a plane perpendicular to the axis");
        bd.cm=a.o+bd.z*dot(k.p.front()-a.o,bd.z);
        bd.rho=a.r;
        // The wedge lies between the normals on the side of the offset: outward when growing, inward when shrinking.
        bd.sr=(a.sense?1:-1)*(shrink?-1:1);
        bd.sz=(dot(normal_in(*p,k.p.front()),bd.z)>0?1:-1)*(shrink?-1:1);
        tube_surface[e]=bd;
    }
    // Does a sharp convex edge at point pi continue tangentially in exactly one other (no corner)? The direction of
    // edge e from its start or its end, away from the point.
    auto direction=[&](std::size_t e,bool begin) {
        auto [q,t]=S.edges[e].curve.touch(begin?0.:1.);
        return (begin?t:t*-1.)/norm(t);
    };
    auto is_angle=[&](Id pi) {
        const auto& rib=at_point.at(pi);
        if (rib.size()!=2) return true;
        // A closed edge (start and end at pi) or two edges.
        const P r0=direction(rib[0],rib[0]==rib[1] || S.edges[rib[0]].a==pi);
        const P r1=direction(rib[1],rib[0]!=rib[1] && S.edges[rib[1]].a==pi);
        return dot(r0,r1)>-1+1e-12;
    };
    // One tube per chain of edges on the same surface curve that continue without a corner (a circle cut into pieces
    // by the seams of its faces): no caps in those seams. A closed circle becomes a full torus.
    auto same_surface=[&](std::size_t e,std::size_t f) {
        const auto& a=tube_surface.at(e);
        const auto& b=tube_surface.at(f);
        if (a.line || b.line) return a.line && b.line;
        const double za[3]={a.z.x,a.z.y,a.z.z},zb[3]={b.z.x,b.z.y,b.z.z};
        return a.cm==b.cm && a.rho==b.rho && exact::parallel(za,zb);
    };
    std::vector<char> in_chain(nr,0);
    for (auto& [e0,bd0]:tube_surface) {
        if (in_chain[e0]) continue;
        // Back to the start of the chain (or around, if it is closed).
        std::size_t e=e0;
        Id v=S.edges[e].a;
        bool closed=false;
        for (std::size_t step=0;step<=nr;++step) {
            if (is_angle(v)) break;
            const auto& rib=at_point.at(v);
            const std::size_t f=rib[0]==e?rib[1]:rib[0];
            if (!same_surface(e,f)) break;
            const Id w=S.edges[f].a==v?S.edges[f].b:S.edges[f].a;
            e=f; v=w;
            if (e==e0) { closed=true; break; }
        }
        // Forward from (e, v): the edges in order and the points.
        std::vector<std::size_t> chain;
        std::vector<Id> points{v};
        for (std::size_t step=0;step<=nr;++step) {
            chain.push_back(e);
            in_chain[e]=1;
            const Id w=S.edges[e].a==v?S.edges[e].b:S.edges[e].a;
            points.push_back(w);
            v=w;
            if (is_angle(v)) break;
            const auto& rib=at_point.at(v);
            const std::size_t f=rib[0]==e?rib[1]:rib[0];
            if (!same_surface(e,f) || in_chain[f]) break;
            e=f;
        }
        const P a=S.points[points.front()],b=S.points[points.back()];
        if (bd0.line) {
            pieces.push_back(tube(a,b,t));
            what.push_back(chain.size()>1?"tube around "+std::to_string(chain.size())+" segments":"tube around a segment");
            continue;
        }
        const auto& bd=tube_surface.at(chain.front());
        if (closed && !bd.on_sphere) {
            pieces.push_back(torus_wedge(bd.cm,bd.z,bd.rho,t,bd.sr,bd.sz));
            what.push_back("torus around a closed circular edge");
            continue;
        }
        if (closed) {
            pieces.push_back(full_torus(bd.cm,bd.z,bd.rho,t));
            what.push_back("full torus around a circle");
            continue;
        }
        // A point of the chain between a and b: the middle of the middle edge.
        const std::size_t m=chain[chain.size()/2];
        pieces.push_back(torus_tube(bd.cm,bd.z,bd.rho,a,b,S.edges[m].curve(.5),t));
        what.push_back(bd.on_sphere?"tube around a circular edge on a sphere":"tube around a circular edge");
    }
    // A corner: a point where sharp convex edges end or do not continue tangentially.
    for (auto& [pi,rib]:at_point) if (is_angle(pi)) { pieces.push_back(sphere(S.points[pi],t)); what.push_back("ball in a corner"); }
    for (std::size_t i=0;i<over_axis.size();++i) { pieces.push_back(std::move(over_axis[i])); what.push_back(what_over_axis[i]); }
    patches::Options o;
    const bool trace=environment_set("WKERN_ROND_SPOOR");
    Solid U=S;
    for (std::size_t i=0;i<pieces.size();++i) {
        if (trace) std::fprintf(stderr,"general offset: %s %zu of %zu, %s\n",shrink?"subtraction":"union",i+1,pieces.size(),
                                what[i].c_str());
        try { U=patches::boolean(U,pieces[i],shrink?'-':'+',o); }
        catch (const std::exception& e) {
            const std::string w=e.what();
            if (shrink && nothing_left(w)) throw Unsupported("offset: the solid shrinks away entirely ("+w+")");
            throw Unsupported(w+" (at the "+what[i]+")");
        }
    }
    require(!U.fields.empty(),"offset: the solid shrinks away entirely");
    rolling_ball::Hull out=rolling_ball::read_step_text(step_text(U));
    out.deviation=std::max(out.deviation,r.deviation);
    return out;
}

// The body minus its cavity, the cavity as the body extended over the opened faces and then shrunk by t.
static rolling_ball::Hull shell_by_subtraction(const rolling_ball::Hull& r,const Solid& S,const std::vector<std::size_t>& chosen,double t) {
    // The extended solid: S plus the prism over every open face (its normal sweep over 2t). Extended by 2 t + 2 rho
    // (rho the largest radius of a curved face): if the extended solid shrinks through the opening (sphere_shrink),
    // the cavity deviates only above the open face plus 3 t, outside the solid.
    double rho=0;
    for (auto& v:S.fields) if (v.patch.gu && v.analytic) rho=std::max(rho,v.analytic->r);
    const double h=2*t+2*rho;
    patches::Options o;
    Solid V=S;
    Free freeform;
    for (std::size_t f:chosen) {
        try { V=patches::boolean(V,sweep(S,f,h),'+',o); }
        catch (const std::exception& e) { throw Unsupported(std::string("shell: extending over an open face: ")+e.what()); }
        const P n=S.fields[f].n/norm(S.fields[f].n);
        freeform.push_back({S.fields[f].c+n*h,n,false});
    }
    rolling_ball::Hull extended=rolling_ball::read_step_text(step_text(V));
    rolling_ball::inherit_touch(extended,r);
    rolling_ball::Hull cavity=offset_intern(extended,-t,freeform);
    Solid U;
    try { U=patches::boolean(S,rolling_ball::solid(cavity),'-',o); }
    catch (const std::exception& e) { throw Unsupported(std::string("shell: the solid minus the cavity: ")+e.what()); }
    rolling_ball::Hull out=rolling_ball::read_step_text(step_text(U));
    out.deviation=std::max({out.deviation,r.deviation,cavity.deviation});
    return out;
}

rolling_ball::Hull general_shell(const rolling_ball::Hull& r,const std::vector<P>& open,double t) {
    require(t>0,"shell: thickness must be positive");
    const Solid S=rolling_ball::solid(r);
    // The open faces: each a planar face through a chosen point.
    std::vector<std::size_t> chosen;
    for (P p:open) {
        int best=-1;
        for (std::size_t f=0;f<S.fields.size() && best<0;++f) {
            const Field& v=S.fields[f];
            if (v.patch.gu) continue;
            if (std::abs(dot(v.n,p-v.c))>1e-9*std::max(1.,norm(p))) continue;
            // p inside the outer loop: the projection onto the plane, the loop as a polygon of samples.
            const P x=perpendicular_to(v.n),y=cross(v.n,x);
            std::vector<std::array<double,2>> many;
            for (int id:v.loops[0]) {
                const Curve& k=S.edges[std::size_t(std::abs(id)-1)].curve;
                for (int i=0;i<16;++i) { const P q=k(id>0?i/16.:1-i/16.); many.push_back({dot(q-v.c,x),dot(q-v.c,y)}); }
            }
            const double px=dot(p-v.c,x),py=dot(p-v.c,y);
            bool in=false;
            for (std::size_t i=0,j=many.size()-1;i<many.size();j=i++)
                if ((many[i][1]>py)!=(many[j][1]>py) &&
                    px<(many[j][0]-many[i][0])*(py-many[i][1])/(many[j][1]-many[i][1])+many[i][0]) in=!in;
            if (in) best=int(f);
        }
        require(best>=0,"shell: no planar face through a chosen point");
        chosen.push_back(std::size_t(best));
    }
    require(!chosen.empty(),"shell: no open face");
    try { return shell_by_subtraction(r,S,chosen,t); }
    catch (const std::exception&) {
        // The cavity below its opening is the body shrunk from every face but the opened ones. For a convex body whose
        // roundings all go back to its planes that is an intersection of shifted half-spaces grown by r - t
        // (sphere_shrink), ending on the opened planes where the faces around them stand perpendicular to them. It
        // touches the boundary of the body only inside those planes, so there is no intersection to compute
        // (rolling_ball::open_cavity). After the subtraction, not before it: where that works its result stays what it
        // was.
        Free opened;
        for (std::size_t f:chosen) opened.push_back({S.fields[f].c,S.fields[f].n,true});
        std::optional<rolling_ball::Hull> cavity;
        try { cavity=offset_intern(r,-t,opened); }
        catch (const std::exception&) {} // no such body: the subtraction's own reason stands
        if (!cavity) throw;
        return rolling_ball::open_cavity(r,*cavity);
    }
}
}
