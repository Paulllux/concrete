// A solid sewn from separate faces, each a rectangle in the parameters of a surface of revolution:
//
//   ["round", {"faces": [{"surface": "torus", "o": center, "axis": direction, "x": direction of u = 0, "R": R, "r": r,
//                         "u": [from, to], "v": [from, to]}, ...]}]
//
// u is the angle about the axis (degrees, counter-clockwise from x). v: on a torus the angle about the tube from the outside to
// the axis (degrees), on a sphere (r) the latitude (degrees), on a cylinder (r) or cone (r, "angle": half the opening angle, r
// growing along the axis) the height above o, in a plane the distance from o. A range of 360 degrees closes: a ring in a plane,
// a tube, a band.
//
// The edges of two faces that meet may be divided differently: an edge is cut where a vertex of another face lies on it. Then
// every edge has to be there twice; the faces are turned so that they run through it in opposite senses, and the volume decides
// which side is the outside. Points nearer than 1e-9 of the size are one point, as everywhere in sewing by distance (the faces
// are given in doubles). Sources: proeven/kern/literatuur/sewing.md.
#include "blend/rolling_ball.h"
#include "core/recipe_json.h"
#include "core/types.h"
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <cstdlib>
#include <string>
#include <vector>
#include "core/libm.h"

namespace wkern::rolling_ball {
namespace {
constexpr double pi=3.14159265358979323846;
P unit_of(P a) { const double l=norm(a); require(l>0,"sewing: zero direction"); return a/l; }

struct Reader {
    const parameters::W& w;
    const parameters::W& field(const char* name) const {
        const auto* f=w.field(name);
        require(f,(std::string("sewing: missing field: ")+name).c_str());
        return *f;
    }
    static double number(const parameters::W& v) { require(v.kind=='#',"sewing: number expected"); return std::stod(v.s); }
    double number(const char* name) const { return number(field(name)); }
    P point(const char* name) const {
        const auto& v=field(name);
        require(v.kind=='[' && v.a.size()==3,"sewing: point with three numbers expected");
        return {number(v.a[0]),number(v.a[1]),number(v.a[2])};
    }
    std::array<double,2> range(const char* name) const {
        const auto& v=field(name);
        require(v.kind=='[' && v.a.size()==2,"sewing: range as [from, to]");
        const std::array<double,2> r{number(v.a[0]),number(v.a[1])};
        require(r[1]>r[0],"sewing: range that does not rise");
        return r;
    }
};

void rectangle(const parameters::W& w,std::vector<Piece>& pieces) {
    require(w.kind=='{',"sewing: face with fields expected");
    const Reader in{w};
    const std::string kind=in.field("surface").s;
    Surface d;
    d.o=in.point("o"); d.z=unit_of(in.point("axis"));
    P x=in.point("x");
    d.x=x=unit_of(x-d.z*dot(x,d.z));
    const P y=cross(d.z,x);
    const bool angular=kind=="torus" || kind=="sphere"; // is v an angle?
    if (kind=="plane") d.kind=Surface::plane;
    else if (kind=="cylinder") d.kind=Surface::cylinder;
    else if (kind=="cone") { d.kind=Surface::cone; d.angle=in.number("angle")*pi/180; require(std::abs(d.angle)<pi/2 && d.angle!=0,"sewing: cone angle between 0 and 90 degrees"); }
    else if (kind=="sphere") d.kind=Surface::sphere;
    else if (kind=="torus") { d.kind=Surface::torus; d.R=in.number("R"); }
    else throw Unsupported("sewing: unknown surface "+kind);
    if (d.kind!=Surface::plane) { d.r=in.number("r"); require(d.r>0 || (d.kind==Surface::cone && d.r==0),"sewing: radius not positive"); }
    require(d.kind!=Surface::torus || d.R>d.r,"sewing: a torus that meets its axis");
    auto u=in.range("u"),v=in.range("v");
    require(u[1]-u[0]<=360 && (!angular || v[1]-v[0]<=360),"sewing: more than a full turn");
    const bool round=u[1]-u[0]==360;
    require(d.kind!=Surface::sphere || (v[0]>=-90 && v[1]<=90),"sewing: latitude beyond the pole");
    require(d.kind!=Surface::plane || v[0]>=0,"sewing: negative distance in a plane");
    for (double& a:u) a*=pi/180;
    if (angular) for (double& a:v) a*=pi/180;
    // The point as distance from the axis and height.
    auto meridian=[&](double t)->std::array<double,2> {
        switch (d.kind) {
        case Surface::plane: return {t,0};
        case Surface::cylinder: return {d.r,t};
        case Surface::cone: return {d.r+t*dmath::tan(d.angle),t};
        case Surface::sphere: return {std::abs(t)==pi/2?0.:d.r*dmath::cos(t),d.r*dmath::sin(t)};
        default: return {d.R+d.r*dmath::cos(t),d.r*dmath::sin(t)};
        }
    };
    auto out=[&](double a) { return x*dmath::cos(a)+y*dmath::sin(a); };
    const std::array<P,2> e{out(u[0]),round?out(u[0]):out(u[1])};
    auto strip=[&](double from,double to) {
        const std::array<double,2> low=meridian(from),high=meridian(to);
        require(low[0]>=0 && high[0]>=0,"sewing: cone beyond its apex");
        require(low[0]>0 || high[0]>0,"sewing: a whole sphere has no edge to sew");
        auto at=[&](const std::array<double,2>& m,int side) { return d.o+e[std::size_t(side)]*m[0]+d.z*m[1]; };
        auto parallel=[&](const std::array<double,2>& m) { return arc(d.o+d.z*m[1],d.z,at(m,0),at(m,1)); };
        auto rise=[&](int side) {
            const P a=at(low,side),b=at(high,side);
            if (!angular) return nurbs::line(a,b);
            const P r=e[std::size_t(side)];
            return arc(d.o+r*(d.kind==Surface::torus?d.R:0),cross(r,d.z),a,b);
        };
        // Counter-clockwise in (u, v), seen from the natural normal; in a plane that is seen from below.
        Piece s{d,d.kind!=Surface::plane,{}};
        if (round) {
            if (low[0]>0) s.loops.push_back({parallel(low)});
            if (high[0]>0) s.loops.push_back({nurbs::times(parallel(high))});
        } else {
            nurbs::Loop l;
            if (low[0]>0) l.push_back(parallel(low));
            l.push_back(rise(1));
            if (high[0]>0) l.push_back(nurbs::times(parallel(high)));
            l.push_back(nurbs::times(rise(0)));
            s.loops.push_back(std::move(l));
        }
        pieces.push_back(std::move(s));
    };
    // A face wide around the tube of a torus goes in strips: a patch that wide has no safe projection (a free choice; the
    // shape is the same).
    const int strips=d.kind==Surface::torus?std::max(1,int(std::ceil((v[1]-v[0])/(17*pi/18)-1e-12))):1;
    for (int i=0;i<strips;++i) strip(v[0]+(v[1]-v[0])*i/strips,i+1==strips?v[1]:v[0]+(v[1]-v[0])*(i+1)/strips);
}

void turn(Face& f) {
    f.sense=!f.sense;
    for (auto& l:f.loops) { std::reverse(l.begin(),l.end()); for (int& id:l) id=-id; }
}
}

Hull sewn_faces(const parameters::W& faces) {
    require(faces.kind=='[' && !faces.a.empty(),"sewing: list of faces expected");
    std::vector<Piece> all;
    for (auto& w:faces.a) rectangle(w,all);
    clip_shared(all);
    Hull r=sew(all);
    require(r.faces.size()==all.size(),"sewing: a face without an edge");
    std::vector<std::vector<std::pair<std::size_t,bool>>> at(r.edges.size()); // the faces along an edge, and in its own sense?
    for (std::size_t f=0;f<r.faces.size();++f) for (auto& l:r.faces[f].loops) for (int id:l) at[std::size_t(std::abs(id)-1)].push_back({f,id>0});
    for (std::size_t i=0;i<at.size();++i) if (at[i].size()!=2) {
        const P m=r.edges[i].k(.5);
        char t[200];
        std::snprintf(t,sizeof t,"sewing: the edge through (%.6g, %.6g, %.6g) belongs to %zu face%s",m.x,m.y,m.z,at[i].size(),at[i].size()==1?"":"s");
        throw Unsupported(t);
    }
    // Neighbours run through their common edge in opposite senses.
    std::vector<int> turned(r.faces.size(),-1);
    std::vector<std::size_t> row{0};
    turned[0]=0;
    for (std::size_t q=0;q<row.size();++q) for (auto& l:r.faces[row[q]].loops) for (int id:l) {
        const auto& e=at[std::size_t(std::abs(id)-1)];
        const int same=e[0].second==e[1].second;
        for (auto& x:e) {
            if (x.first==row[q]) { require(e[0].first!=e[1].first || !same,"sewing: a face that meets itself the wrong way round"); continue; }
            const int t=turned[row[q]]^same;
            if (turned[x.first]<0) { turned[x.first]=t; row.push_back(x.first); }
            else require(turned[x.first]==t,"sewing: the faces have no common outside");
        }
    }
    require(row.size()==r.faces.size(),"sewing: the faces do not hang together");
    for (std::size_t f=0;f<r.faces.size();++f) if (turned[f]) turn(r.faces[f]);
    if (solid(r).measure_and_triangulate(false,true).m.v<0) for (Face& f:r.faces) turn(f);
    return r;
}
}
