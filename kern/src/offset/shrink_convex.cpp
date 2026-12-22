// Shrinking a convex body with planar, cylindrical, conical, spherical and torus faces by t, on its own faces and edges.
//
// For a convex body K the shrunk body K' = K - B_t is the intersection of the supporting half-spaces of K, each moved
// inward by t (Schneider, Convex Bodies; Rossignac and Requicha 1986, 2.4): n.x <= h(n) - t for every normal n. A
// face carries the half-spaces of its own normals, and moving them all gives the face moved parallel: a plane moves along
// its normal, a cylinder, sphere or torus tube gets radius r - t, a cone keeps axis and angle (radius r - t / cos a in the
// plane of its origin). The normals of a sharp edge or corner are sums a n1 + b n2 (+ c n3) with a + b (+ c) >= 1 of those
// of its faces, so their half-spaces follow from those of the faces.
//
// A rounding of radius r <= t has no face left, for the same reason: with C the (common) center of the section, a normal
// n = a n1 + b n2 of the rounding has n.(x - C) <= (a + b)(r - t) <= r - t. The faces it touched meet in a sharp edge
// instead. The rounding of a drafted corner is a cone and shrinks to nothing at one height: the moved cone has its apex A
// on the edge of the two moved planes it touches (all three contain A). Below A (towards the smaller radius) its
// half-spaces follow from those two planes, n.(x - A) = a n1.(x - A) + b n2.(x - A) + (a + b - 1) sin(angle) z.(x - A)
// with z the axis towards the larger radius, above A it is a face of K'.
//
// So the faces and edges of K' are those of K, less the roundings that vanish. That is a claim about K, and it is decided
// here, not assumed: every edge of K' must still run in the direction n1 x n2 that its two faces give it, every radius on
// it must be positive. Then the faces found close up to a surface that is convex along every edge and at every corner, and
// a closed locally convex surface bounds a convex body (Tietze, Nakajima; van Heijenoort, On locally convex manifolds,
// 1952): the intersection of the half-spaces of its faces, which is K'. If an edge turns round, a face of K has vanished
// and K' has other edges than these: refused with that edge. Sources: proeven/kern/literatuur/offset.md, 7.
//
// Decisions: tangent faces touch by construction or exactly on their numbers (rolling_ball::tangent), never within a
// tolerance. The length of an edge and the radius at the end of a rounding are computed in double with a bound on their
// error: a value within its bound of zero is not decided and refused with its size.
//
// Open faces (the cavity of a shell): the ball may stick out through an opened face o. Where no neighbor of o leans over it
// (m.n <= 0, m the normal of o), no face of the convex K has m.n > 0, so the foot of a center x on the plane of a face, x +
// t n, lies below o whenever x does: the part of the ball below o lies in K exactly if the ball keeps to all other
// half-spaces. The cavity is then K' without moving o. Where a neighbor leans over o the cavity is not that body: refused.
#include "offset/parallel_faces.h"
#include "core/types.h"
#include "core/libm.h"
#include "exact/orientation.h"
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <map>
#include <numeric>
#include <optional>
#include <set>
#include <string>
#include <vector>

namespace wkern::noffset {
namespace {
using free11::P;
using free11::cross;
using free11::dot;
using free11::norm;
using nurbs::Curve;
using rolling_ball::Hull;
using rolling_ball::Surface;
constexpr double ulp=0x1p-53;

std::string text(double x) { char b[32]; std::snprintf(b,sizeof b,"%.3g",x); return b; }
[[noreturn]] void refuse(const std::string& why) { throw Unsupported("shrinking a convex body: "+why); }
P unit(P a) { const double l=norm(a); if (!(l>0)) refuse("zero direction"); return a/l; }

struct Shrink : ParallelFaces {
    const double t;
    const std::vector<char> open;
    double scale;                    // largest coordinate or size in the computation
    // An edge between the faces f (on its left) and g, from the vertex a to b: smooth or sharp convex, a line or a circle.
    struct Side { int a,b,f,g; bool smooth,line,dropped; };
    std::vector<Side> edges;         // those of r first, with the same numbers
    std::vector<std::vector<std::vector<int>>> loops; // per face of r, as there; none left: the face vanishes
    std::vector<int> same;           // per vertex: merged into
    std::vector<Surface> moved;
    std::map<int,P> apex;            // vertex -> apex of a moved cone
    std::vector<int> tips;           // planes beyond the apex of a full cone

    Shrink(const Hull& hull,double thickness,std::vector<char> opened)
        :ParallelFaces(hull,-thickness),t(thickness),open(std::move(opened)),scale(size+t),same(r.points.size()) {
        for (auto& f:r.faces) { scale=std::max({scale,norm(f.d.o),f.d.r+f.d.R}); loops.push_back(f.loops); }
        std::iota(same.begin(),same.end(),0);
    }
    int root(int v) const { while (same[std::size_t(v)]!=v) v=same[std::size_t(v)]; return v; }
    void merge(int a,int b) { same[std::size_t(root(a))]=root(b); }
    const Surface& surface(int f) const { return r.faces[std::size_t(f)].d; }
    bool is(int f,Surface::Kind k) const { return surface(f).kind==k; }
    bool plane(int f) const { return is(f,Surface::plane); }
    bool opened(int f) const { return !open.empty() && open[std::size_t(f)]; }
    P outward(int f) const { return unit(surface(f).z)*(r.faces[std::size_t(f)].sense?1.:-1.); } // of a plane
    Side& edge(int id) { return edges[std::size_t(std::abs(id)-1)]; }
    static int other(const Side& e,int f) { return e.f==f?e.g:e.f; }
    std::string name(int f) const {
        static const char* kinds[]={"plane","cylinder","cone","sphere","torus","patch"};
        const auto& d=surface(f);
        return std::string(kinds[d.kind])+(plane(f)?"":" of radius "+text(d.r))+" at ("+text(d.o.x)+", "+text(d.o.y)+", "+text(d.o.z)+")";
    }
    // The plane p lies exactly across the axis of the cylinder or cone f.
    bool across(int p,int f) const {
        const P m=surface(p).z,z=surface(f).z;
        const double a[3]={m.x,m.y,m.z},b[3]={z.x,z.y,z.z};
        return plane(p) && (is(f,Surface::cylinder) || is(f,Surface::cone)) && exact::parallel(a,b);
    }
    // Direction of the sharp edge e: with f on its left it runs along n_f x n_g (its length: the sine of the angle).
    P turn(const Side& e,P q) const { return cross(normal(e.f,q,q),normal(e.g,q,q)); }

    void outer_half(int f,P q) const;
    void classify();
    void opened_faces() const;
    void drop(int id);
    void close_strip(int f,int id1,int id2);
    void constant_radius(int f);
    void move_faces();
    void cone(int f);
    double height(int f,int p) const { return dot(unit(moved[std::size_t(f)].z),moved[std::size_t(p)].o-moved[std::size_t(f)].o); }
    static double slope(const Surface& d) { return d.kind==Surface::cone?dmath::tan(d.angle):0; }
    double radius_at(int f,int p,double& error) const;
    static P tip(const Surface& d) { return d.o-unit(d.z)*(d.r/slope(d)); } // the apex of a cone
    P vertex(int v,double& error) const;
    std::optional<Hull> polyhedron() const;
    Hull make();
};

// The outer half of a torus is convex, the inner half is a saddle; q is the middle of an edge. A plane touches a torus along
// its top circle, exactly between the two. Any other edge runs round the axis at one distance, or along the tube between two
// such edges: of the two arcs that join them there the one in the outer half has its middle there, the other has it not.
void Shrink::outer_half(int f,P q) const {
    const Surface& d=surface(f);
    const P w=q-d.o,z=unit(d.z);
    const double past=norm(w-z*dot(w,z))-d.R,error=64*ulp*scale;
    if (past<-error) refuse("the body is not convex");
    if (past<=error) refuse("the "+name(f)+" ends "+text(past)+" past its top circle (not decided in the input)");
}

// Every edge smooth or sharp and convex, every face convex: otherwise this is not about r.
void Shrink::classify() {
    if (r.parts) refuse("the body has separate parts");
    for (auto& f:r.faces) {
        if (f.d.kind==Surface::spline || f.loops.empty()) refuse("a face that is not a plane, cylinder, cone, sphere or torus");
        if (f.d.kind==Surface::plane?f.loops.size()!=1:!f.sense || (f.d.kind==Surface::torus && !(f.d.R>0)) || (f.d.kind==Surface::cone && !(f.d.angle>0)))
            refuse("the body is not convex");
    }
    for (std::size_t i=0;i<r.edges.size();++i) {
        const auto& e=r.edges[i];
        const auto &F=r.faces[std::size_t(faces_of[i][0])],&G=r.faces[std::size_t(faces_of[i][1])];
        Side s{e.a,e.b,faces_of[i][0],faces_of[i][1],true,e.k.g==1,false};
        const auto [q,v]=e.k.touch(.5);
        if (!rolling_ball::tangent(r,rolling_ball::analytic(F.d,F.sense),rolling_ball::analytic(G.d,G.sense))) {
            // The angle is the same all along an edge of two planes or of a plane across an axis; curve() refuses others.
            const double sine=dot(turn(s,q),v)/norm(v);
            if (!(std::abs(sine)>64*ulp)) refuse("edge between almost tangent faces (not exactly tangent)");
            if (sine<0) refuse("the body is not convex");
            s.smooth=false;
        } else if (!(dot(normal(s.f,q,q),normal(s.g,q,q))>0)) refuse("the body is not convex");
        for (int f:{s.f,s.g}) if (is(f,Surface::torus) && !(s.smooth && plane(other(s,f)))) outer_half(f,q);
        edges.push_back(s);
    }
}

void Shrink::opened_faces() const {
    for (auto& e:edges) for (int o:{e.f,e.g}) {
        if (!opened(o)) continue;
        const int g=other(e,o);
        if (opened(g)) refuse("two opened faces next to each other");
        if (e.smooth) refuse("the opened face goes on smoothly into its neighbor, the "+name(g));
        if (!plane(g) && !across(o,g)) refuse("the opened face cuts the "+name(g)+" obliquely");
        // The normals of a cone lean back from its larger radius, to which its axis points; those of a cylinder do not lean.
        const P m=surface(o).z,n=surface(g).z*(is(g,Surface::cone)?-1.:is(g,Surface::cylinder)?0.:1.);
        const double a[3]={m.x,m.y,m.z},b[3]={n.x,n.y,n.z};
        if (exact::dot_sign(a,b)*(r.faces[std::size_t(o)].sense==r.faces[std::size_t(g)].sense?1:-1)>0) refuse("the "+name(g)+" leans over the opened face");
    }
}

// An edge vanishes in a point: its ends become one vertex.
void Shrink::drop(int id) {
    Side& e=edge(id);
    e.dropped=true;
    merge(e.a,e.b);
    for (int f:{e.f,e.g}) {
        auto& ls=loops[std::size_t(f)];
        for (auto& l:ls) l.erase(std::remove_if(l.begin(),l.end(),[&](int j) { return std::abs(j)==std::abs(id); }),l.end());
        ls.erase(std::remove_if(ls.begin(),ls.end(),[](auto& l) { return l.empty(); }),ls.end());
    }
}

// A rounding f vanishes over its whole length: the faces across its long sides id1 and id2 (as f runs along them) meet in
// one sharp edge, which takes the place of both.
void Shrink::close_strip(int f,int id1,int id2) {
    Side &a=edge(id1),b=edge(id2);
    const int x=other(a,f),y=other(b,f);
    if (!a.smooth || !b.smooth || loops[std::size_t(x)].empty() || loops[std::size_t(y)].empty() || x==y || x==f || y==f)
        refuse("the "+name(f)+" shrinks away and is not a rounding between two other faces");
    const bool turned=(id1>0)==(id2>0); // f runs along the two in opposite directions, so they point the same way otherwise
    merge(a.a,turned?b.b:b.a);
    merge(a.b,turned?b.a:b.b);
    for (auto& l:loops[std::size_t(y)]) for (int& j:l) if (std::abs(j)==std::abs(id2)) j=(j>0)!=turned?std::abs(id1):-std::abs(id1);
    (a.f==f?a.f:a.g)=y;
    a.smooth=false;
    loops[std::size_t(f)].clear();
    const auto [q,v]=r.edges[std::size_t(std::abs(id1)-1)].k.touch(.5);
    if (!(dot(turn(a,q),v)>64*ulp*norm(v))) refuse("the body is not thicker than twice the distance at the "+name(f));
}

// A rounding of one radius over its length (cylinder, tube of a torus, sphere) with r <= t vanishes.
void Shrink::constant_radius(int f) {
    const auto& d=surface(f);
    if (d.r!=t && std::abs(d.r-t)<=4*ulp*t) refuse("the distance and the radius of the "+name(f)+" differ by "+text(d.r-t)+" (not decided in the input)");
    if (d.r>t) return;
    std::vector<int> along,ends;
    for (auto& l:loops[std::size_t(f)]) for (int id:l) {
        const auto [q,v]=r.edges[std::size_t(std::abs(id)-1)].k.touch(.5);
        // The long sides of a cylinder run along its axis, those of a tube round it.
        const P length=d.kind==Surface::cylinder?d.z:cross(d.z,q-d.o);
        (d.kind!=Surface::sphere && std::abs(dot(unit(v),unit(length)))>.5?along:ends).push_back(id);
    }
    if (along.size()!=(d.kind==Surface::sphere?0u:2u)) refuse("the "+name(f)+" shrinks away and is not a rounding between two other faces");
    for (int id:ends) {
        if (d.kind!=Surface::cylinder && !edge(id).smooth) refuse("the "+name(f)+" shrinks away next to a face it does not touch smoothly");
        drop(id);
    }
    if (d.kind==Surface::sphere) loops[std::size_t(f)].clear();
    else close_strip(f,along[0],along[1]);
}

void Shrink::move_faces() {
    for (int f=0;f<int(r.faces.size());++f) {
        moved.push_back(surface(f));
        if (opened(f) || loops[std::size_t(f)].empty()) continue;
        Surface& d=moved.back();
        d=parallel(r.faces[std::size_t(f)]);
        if (d.kind!=Surface::cone || d.r>0) continue;
        // The apex passed the origin: a new origin at the large end of the face (a surface has a radius > 0 there).
        double h=0;
        for (auto& l:r.faces[std::size_t(f)].loops) for (int id:l) h=std::max(h,dot(unit(d.z),r.points[std::size_t(r.edges[std::size_t(std::abs(id)-1)].a)]-d.o));
        d.o=d.o+unit(d.z)*h;
        d.r+=h*slope(d);
    }
}

// Radius of the moved cylinder or cone f in the moved plane p across its axis, with a bound on its error: the height of the
// plane is a sum of products (at most 16 u scale), the shift t / cos(angle) and the slope add their own rounding.
double Shrink::radius_at(int f,int p,double& error) const {
    const auto& d=moved[std::size_t(f)];
    const double c=d.kind==Surface::cone?dmath::cos(d.angle):1;
    error=64*ulp*scale/(c*c);
    return d.r+slope(d)*height(f,p);
}

// A cone vanishes where its moved radius is negative: at neither, at one or at both ends of its face.
void Shrink::cone(int f) {
    const Surface& d=moved[std::size_t(f)];
    std::vector<int> along,dead;
    std::size_t ends=0;
    for (auto& l:loops[std::size_t(f)]) for (int id:l) {
        const Side& e=edge(id);
        if (e.line) { along.push_back(id); continue; }
        ++ends;
        if (e.smooth) continue; // moves with the tube it touches
        const int p=other(e,f);
        if (!across(p,f)) refuse("the "+name(p)+" cuts the "+name(f)+" obliquely");
        double error;
        const double rho=radius_at(f,p,error);
        if (std::abs(rho)<=error) refuse("the "+name(f)+" shrinks to a radius of "+text(rho)+" at one end (not decided in the input)");
        if (rho<0) dead.push_back(id);
        else if (rho<nurbs::Solid::resolution) refuse("the "+name(f)+" shrinks to a radius of "+text(rho)+" at one end, below the resolution of the kernel");
    }
    if (dead.empty()) return;
    const auto own=rolling_ball::analytic(surface(f),true);
    if (std::all_of(along.begin(),along.end(),[&](int id) { return rolling_ball::same_surface(own,surface(other(edge(id),f))); })) {
        // A full cone (whole, or in pieces along its generators) ends in its apex, before the plane at that end.
        if (dead.size()==ends) refuse("the body shrinks away at the "+name(f));
        for (int id:dead) {
            tips.push_back(other(edge(id),f));
            drop(id);
            apex[root(edge(id).a)]=tip(d);
        }
        return;
    }
    const std::string what="the "+name(f)+" shrinks away and is not a rounding between two planes";
    if (along.size()!=2 || ends>2) refuse(what);
    for (int id:along) if (!edge(id).smooth || !plane(other(edge(id),f))) refuse(what);
    for (int id:dead) drop(id);
    if (dead.size()==ends) {
        close_strip(f,along[0],along[1]);
        // A cone that already ended in its apex inside the body: the planes met in a sharp edge from there on, now one edge.
        const Side joined=edge(along[0]);
        for (std::size_t i=0;i<edges.size();++i) {
            const Side& e=edges[i];
            if (!e.dropped && !e.smooth && int(i)!=std::abs(along[0])-1 && ((e.f==joined.f && e.g==joined.g) || (e.f==joined.g && e.g==joined.f))) drop(int(i)+1);
        }
        return;
    }
    // Between the corner w where the rounding ended and the apex the two planes meet in a sharp edge.
    const int w=root(edge(dead[0]).a),top=int(same.size()),s=int(edges.size())+1;
    same.push_back(top);
    apex[top]=tip(d);
    Side sharp{w,top,-1,-1,false,true,false};
    for (int id:along) {
        Side& e=edge(id);
        const int p=other(e,f);
        const bool starts=root(e.a)==w;
        (starts?e.a:e.b)=top;
        for (auto& l:loops[std::size_t(p)]) if (auto at=std::find(l.begin(),l.end(),-id); at!=l.end()) {
            const bool first=(*at>0)==starts; // p comes from w: the sharp edge, then the generator
            l.insert(first?at:at+1,first?s:-s);
            (first?sharp.f:sharp.g)=p;
        }
    }
    if (sharp.f<0 || sharp.g<0) refuse(what);
    edges.push_back(sharp);
}

// The moved vertex v, with a bound on its error: every plane in the computation is off by at most 16 u scale (the rounding of
// its normal, its point and the shift), and a point on three of them by the sum of that over the sine between them.
P Shrink::vertex(int v,double& error) const {
    double least=1; // an apex moves by the error of the radius over the slope: that of the flattest cone
    for (auto& d:moved) if (d.kind==Surface::cone) least=std::min(least,dmath::sin(d.angle)*dmath::cos(d.angle));
    error=64*ulp*scale/least;
    if (auto a=apex.find(v); a!=apex.end()) return a->second;
    // The faces at v in groups that go on smoothly into each other, and a generator that ends here.
    std::vector<std::pair<int,int>> group; // face, group
    const Side* line=nullptr;
    std::map<int,int> generators;          // per cone the generators that end here: two of them meet in its apex
    auto place=[&](int f) {
        for (auto& [g,k]:group) if (g==f) return k;
        group.push_back({f,f});
        return f;
    };
    for (auto& e:edges) if (!e.dropped && !loops[std::size_t(e.f)].empty() && !loops[std::size_t(e.g)].empty() && (root(e.a)==v || root(e.b)==v)) {
        const int a=place(e.f),b=place(e.g);
        if (e.line) for (int f:{e.f,e.g}) if (is(f,Surface::cone) && ++generators[f]==2) return tip(moved[std::size_t(f)]);
        if (!e.smooth) continue;
        for (auto& [f,k]:group) if (k==b) k=a;
        if (e.line) line=&e;
    }
    std::vector<int> single; // the faces that are a group of their own
    std::set<int> groups;
    for (auto& x:group) {
        groups.insert(x.second);
        if (std::count_if(group.begin(),group.end(),[&](auto& y) { return y.second==x.second; })==1) single.push_back(x.first);
    }
    const P q=r.points[std::size_t(v)];
    error=64*ulp*scale;
    if (groups.size()==1) {
        for (auto& [f,k]:group) if (plane(f)) return q-outward(f)*t;
        return translate(group.front().first,q,q);
    }
    const auto cap=std::find_if(single.begin(),single.end(),[&](int f) { return plane(f); });
    if (groups.size()==2 && cap!=single.end() && group.size()==(line?3u:2u)) {
        // On the line of a cylinder or cone where that touches its neighbor, or on the circle in which the plane cuts it.
        const int p=*cap,x=line?(plane(line->f)?line->g:line->f):group.front().first==p?group.back().first:group.front().first;
        const Surface& d=moved[std::size_t(x)];
        if (is(x,Surface::cylinder) || is(x,Surface::cone)) {
            const P z=unit(d.z);
            P e=q-d.o;
            if (line) {
                const int y=other(*line,x);
                e=plane(y)?outward(y):r.edges[std::size_t(line-edges.data())].k(.5)-d.o;
            }
            e=unit(e-z*dot(e,z));
            const P way=z+e*slope(d),n=outward(p),from=d.o+e*d.r;
            error/=std::abs(dot(n,way))/norm(way);
            return from+way*(dot(n,moved[std::size_t(p)].o-from)/dot(n,way));
        }
    }
    if (groups.size()==3 && single.size()==3 && plane(single[0]) && plane(single[1]) && plane(single[2])) {
        const P a=outward(single[0]),b=outward(single[1]),c=outward(single[2]),o=moved[std::size_t(single[0])].o;
        const double det=dot(a,cross(b,c));
        error/=std::abs(det);
        return o+(cross(c,a)*dot(b,moved[std::size_t(single[1])].o-o)+cross(a,b)*dot(c,moved[std::size_t(single[2])].o-o))/det;
    }
    refuse("the corner at ("+text(q.x)+", "+text(q.y)+", "+text(q.z)+") is neither one of three planes nor of a plane across a rounding");
}

// No rounding left: K' is the intersection of the moved half-spaces of the planes alone, decided exactly by half_spaces, also
// where planes vanish or meet in new edges (a wedge above the bottom that no longer fits).
std::optional<Hull> Shrink::polyhedron() const {
    std::vector<rolling_ball::Face> planes;
    std::vector<char> stays;
    for (int f=0;f<int(r.faces.size());++f) if (!loops[std::size_t(f)].empty()) {
        if (!plane(f)) return std::nullopt;
        planes.push_back(r.faces[std::size_t(f)]);
        stays.push_back(opened(f));
    }
    std::string reason;
    auto body=rolling_ball::half_spaces(planes,t,0,scale,reason,stays);
    if (!body) refuse(reason);
    return body;
}

Hull Shrink::make() {
    for (auto k:{Surface::sphere,Surface::torus,Surface::cylinder})
        for (int f=0;f<int(r.faces.size());++f) if (is(f,k)) constant_radius(f);
    move_faces();
    for (int f=0;f<int(r.faces.size());++f) if (is(f,Surface::cone) && !loops[std::size_t(f)].empty()) cone(f);
    for (int p:tips) if (!loops[std::size_t(p)].empty()) refuse("the "+name(p)+" lies partly beyond the apex of a cone");
    if (auto body=polyhedron()) return *body;

    std::map<int,std::pair<P,double>> points;
    auto point=[&](int v) {
        auto [it,created]=points.insert({v,{}});
        if (created) {
            it->second.first=vertex(v,it->second.second);
            if (!(it->second.second<1e-10*scale)) refuse("three faces that hardly meet in one point (almost parallel, or one of them shrinks away there)");
        }
        return it->second;
    };
    std::vector<Curve> curves(edges.size());
    std::vector<rolling_ball::Touch> touch;
    auto curve=[&](int id)->Curve {
        Curve& k=curves[std::size_t(std::abs(id)-1)];
        if (k.p.empty()) {
            const Side& e=edge(id);
            const auto &F=moved[std::size_t(e.f)],&G=moved[std::size_t(e.g)];
            const int a=root(e.a),b=root(e.b);
            const auto [A,ea]=point(a);
            const auto [B,eb]=point(b);
            const std::string between="the edge between the "+name(e.f)+" and the "+name(e.g);
            const Curve* old=std::size_t(std::abs(id))<=r.edges.size()?&r.edges[std::size_t(std::abs(id)-1)].k:nullptr;
            if (e.smooth) touch.push_back({F,G});
            if (e.line) {
                P way;
                if (!e.smooth && plane(e.f) && plane(e.g)) way=cross(outward(e.f),outward(e.g));
                else if (e.smooth && !(plane(e.f) && plane(e.g))) way=(*old)(1)-(*old)(0);
                else refuse(between+" is not one this route moves");
                const double length=dot(B-A,unit(way));
                if (length<=ea+eb) refuse(between+(length<-(ea+eb)?" turns round (length "+text(length)+"): a face next to it shrinks away"
                                                                  :" shrinks to a length of "+text(length)+" (not decided in the input)"));
                k=nurbs::line(A,B);
            } else if (e.smooth) {
                k=translate_curve(e.f,*old);
                k.p.front()=A; k.p.back()=B;
            } else {
                const int p=plane(e.f)?e.f:e.g,x=other(e,p);
                if (!across(p,x)) refuse(between+" is not a circle across the axis");
                double error;
                const double rho=radius_at(x,p,error);
                if (!(rho>error)) refuse(between+" shrinks to a radius of "+text(rho));
                const Surface& d=moved[std::size_t(x)];
                k=rolling_ball::arc(d.o+unit(d.z)*height(x,p),outward(p)*(p==e.f?1.:-1.),A,B);
            }
            k.a=a+1; k.b=b+1; k.id=std::abs(id);
        }
        return id>0?k:nurbs::times(k);
    };
    std::vector<rolling_ball::Piece> pieces;
    for (std::size_t f=0;f<r.faces.size();++f) {
        if (loops[f].empty()) continue;
        rolling_ball::Piece s{moved[f],r.faces[f].sense,{}};
        for (auto& l:loops[f]) {
            nurbs::Loop loop;
            for (int id:l) loop.push_back(curve(id));
            if (l.size()<2 && loop[0].a!=loop[0].b) refuse("the "+name(int(f))+" shrinks away");
            s.loops.push_back(std::move(loop));
        }
        pieces.push_back(std::move(s));
    }
    Hull created=rolling_ball::sew(pieces);
    created.deviation=std::max(r.deviation,deviation);
    created.touch=std::move(touch);
    return created;
}
}

Hull shrink_convex(const Hull& r,double t,const std::vector<char>& open,bool& convex) {
    convex=false;
    Shrink s(r,t,open);
    s.classify();
    convex=true;
    s.opened_faces();
    return s.make();
}
}
