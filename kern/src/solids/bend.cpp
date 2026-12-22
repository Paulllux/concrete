// Pipe bend with two equal straight legs and a quarter turn: recognition, exact B-rep and mesh.
#include "solids/bend.h"
#include "solids/rotated_blocks.h"
#include "core/mesh_settings.h"
#include "solids/free.h"
#include <algorithm>
#include <charconv>
#include "core/libm.h"

namespace wkern::freeform {
namespace {
using G=algebra::volume::Bounds;

// Use the placement only after a proof that the required coordinates lie exactly on the grid. A cylinder axis
// may be unnormalized.
struct Place {
    std::array<G,12> m;
    explicit Place(const Operation& b) {
        if (b.rotation) m=motion(*b.rotation,b.unit,160);
        else for (int j=0;j<3;++j) m[5*j]={1,1,1};
    }
    G component(Point p,int k,bool direction) const {
        G x=direction?G{}:m[4*k+3];
        for (int j=0;j<3;++j) if (p[j]) x=x+m[4*k+j]*p[j];
        return x;
    }
    int axis(Point v) const {
        int out=0;
        for (int j=0;j<3;++j) {
            auto d=component(v,j,true);
            if (compare(d.low,d.high)) return 0;
            if (!d.low.sign()) continue;
            if (out) return 0;
            out=d.low.sign()*(j+1);
        }
        return out;
    }
};

bool quarter(const Operation& t,Point& o) {
    if (t.radius<=0 || t.radius>=t.end_radius || t.end_radius>INT64_MAX-t.radius ||
        t.angles[0]%90000 || compare(BigInt(t.angles[1])-t.angles[0],90000)) return false;
    const Place p(t);
    constexpr Point v[]={{1,0,0},{0,1,0},{-1,0,0},{0,-1,0}};
    int j=int(t.angles[0]/90000%4+4)%4;
    int a=p.axis(v[j]),b=p.axis(v[(j+1)%4]);
    if (!((a==1 && b==3) || (a==3 && b==1))) return false;
    for (int k=0;k<3;++k) {
        auto x=p.component(t.corner,k,false);
        if (compare(x.low,x.high) || (x.low%x.denominator).sign()) return false;
        auto s=(x.low/x.denominator).text();
        if (std::from_chars(s.data(),s.data()+s.size(),o[k]).ec!=std::errc{}) return false;
    }
    return true;
}

int leg(const Operation& b,Point o,Coord R,Coord r,Coord L) {
    if (b.shape!=Shape::cyl || b.radius!=r || b.length!=L) return 0;
    const Place p(b);
    int axis=p.axis(b.direction);
    if (abs(axis)!=1 && abs(axis)!=3) return 0;
    int k=abs(axis)-1;
    for (int j=0;j<3;++j) {
        auto x=p.component(b.corner,j,false);
        BigInt q=BigInt(o[j])+(j==2-k?R:j==k && axis>0?-L:0);
        if (compare(x.low,x.high) || compare(x.low,q*x.denominator)) return 0;
    }
    return abs(axis);
}

// At fixed y and s=sqrt(r²-y²) the section of each leg is a rectangle of width 2s. If s>R they overlap on
// [R-s,0]². Both visible inner walls then end at x=z=R-s.
Mesh bend_mesh(const Geometry& g) {
    Mesh n;
    const auto [large,small,length]=g.bend;
    const double R=double(large),r=double(small),L=double(length);
    const double h=std::sqrt(double(small-large)*double(small+large));
    const double pi=pi_d,beta=dmath::atan2(h,R);
    auto quarters=[&](double radius) {
        return Id(std::clamp(std::ceil(pi*std::sqrt(radius/(1600.*g.unit))/4),
                             detail::mesh_minimum(5.,24.),96.));
    };
    const Id m=quarters(r),k=quarters(r+R);
    auto point=[&](double x,double y,double z) {
        Id i=Id(n.samples.size());
        n.samples.push_back({x+double(g.origin[0]),y+double(g.origin[1]),z+double(g.origin[2])});
        return i;
    };
    auto three=[&](Id a,Id b,Id c) {
        if (a!=b && b!=c && a!=c) n.triangles.push_back({a,b,c});
    };
    auto four=[&](Id a,Id b,Id c,Id d) { three(a,b,c); three(a,c,d); };
    const Id kapx=point(-L,0,R),kapz=point(R,0,-L);
    struct Row { Id ex,ez; std::vector<Id> wall; };
    auto row=[&](double y,double rho,bool arc) {
        Row t{point(-L,y,rho),point(rho,y,-L)};
        if (arc) {
            t.wall.push_back(point(rho,y,0));
            for (Id j=1;j<k;++j) {
                double a=(.5*pi*j)/k;
                t.wall.push_back(point(rho*dmath::cos(a),y,rho*dmath::sin(a)));
            }
            t.wall.push_back(point(0,y,rho));
        } else t.wall.assign(k+1,point(rho,y,rho));
        return t;
    };
    auto connect=[&](const Row& a,const Row& b) {
        three(kapx,a.ex,b.ex);
        three(kapz,b.ez,a.ez);
        four(a.ex,a.wall.back(),b.wall.back(),b.ex);
        four(a.ez,b.ez,b.wall.front(),a.wall.front());
        for (Id j=0;j<k;++j) four(a.wall[j],b.wall[j],b.wall[j+1],a.wall[j+1]);
    };
    auto begin=row(-h,0,false),previous=begin;
    auto append=[&](Row t) { connect(previous,t); previous=std::move(t); };
    // The angle around the tube runs from the bottom to the top pole and back via the ellipse on the bisector
    // plane. Use differences of cosines in product form close to the pole.
    auto inner=[&](double u,int sense,bool arc) {
        double rho=2*r*dmath::sin((u+beta)/2)*dmath::sin((u-beta)/2);
        append(row(sense*r*dmath::sin(u),rho,arc));
    };
    for (Id i=1;i<m;++i) inner(beta+(.5*pi-beta)*i/m,-1,true);
    append(row(-r,R,true));
    for (Id i=1;i<2*m;++i) {
        double u=.5*pi*(double(i)-m)/m;
        append(row(r*dmath::sin(u),R+r*dmath::cos(u),true));
    }
    append(row(r,R,true));
    for (Id i=m-1;i>0;--i) inner(beta+(.5*pi-beta)*i/m,1,true);
    append(row(h,0,false));
    for (Id i=m-1;i>0;--i) inner(beta*i/m,1,false);
    append(row(0,double(large-small),false));
    for (Id i=1;i<m;++i) inner(beta*i/m,-1,false);
    connect(previous,begin);
    return n;
}

BRep bound(Point o,Point sizes,Coord unit) {
    BRep b;
    b.freeform=std::make_shared<Geometry>();
    auto& g=*b.freeform;
    g.origin=o;
    g.unit=unit;
    g.bend=sizes;
    g.compute=[sizes](std::size_t bits){return bend_volume(sizes,bits);};
    g.mesh=[](const BRep& bound){return bend_mesh(*bound.freeform);};
    const auto [R,r,L]=sizes;
    g.surfaces={algebra::torus({},{0,1,0},R,r),
               algebra::cylinder({0,0,R},{1,0,0},r),algebra::cylinder({R,0,0},{0,0,1},r),
               algebra::face({-1,0,0},L),algebra::face({0,0,-1},L)};
    // The two poles and the innermost point split the meridians and the common ellipse into arcs smaller than
    // half a turn.
    auto y=algebra::Poly::x();
    for (auto h:algebra::isolate(y*y-algebra::Poly(BigInt(r)*r-BigInt(R)*R)))
        g.knots.emplace_back(h,std::array<algebra::Poly,3>{0,y,0});
    for (Point p:{Point{R+r,0,0},Point{0,0,R+r},Point{R-r,0,R-r},
                 Point{-L,0,R+r},Point{-L,r,R},Point{-L,0,R-r},Point{-L,-r,R},
                 Point{R+r,0,-L},Point{R,r,-L},Point{R-r,0,-L},Point{R,-r,-L}})
        g.knots.emplace_back(p);
    auto& shell=b.shells.emplace_back();
    for (Id i=0;i<5;++i) {
        Surface d{-1,0};
        d.definition=i;
        b.faces.push_back({d,1,0});
        shell.faces.push_back(i);
    }
    auto loop=[&](Id f,std::array<Id,4> row) {
        Id l=Id(b.loops.size()),start=Id(b.half_edges.size());
        b.faces[f].loops.push_back(l);
        b.loops.push_back({start,f});
        for (Id j=0;j<4;++j)
            b.half_edges.push_back({row[j],start+(j+1)%4,none,l,none});
    };
    // Poles 0 and 1, outer points 2 and 3, inner point 4.
    loop(0,{0,2,1,3});
    loop(1,{0,3,1,4}); loop(1,{5,8,7,6});
    loop(2,{1,2,0,4}); loop(2,{9,10,11,12});
    loop(3,{5,6,7,8}); loop(4,{9,12,11,10});
    auto& h=b.half_edges;
    for (Id j=0;j<h.size();++j) if (h[j].opposite==none) {
        Id a=h[j].begin,v=h[h[j].next].begin,k=j+1;
        while (k<h.size() && (h[k].begin!=v || h[h[k].next].begin!=a)) ++k;
        if (k==h.size() || h[k].opposite!=none) throw std::logic_error("incomplete circuit of the bend");
        h[j].opposite=k; h[k].opposite=j;
        h[j].edge=h[k].edge=Id(b.edges.size());
        b.edges.push_back({a,v,j,k,{-1}});
    }
    return b;
}
}

std::optional<BRep> bend(const std::vector<Operation>& ops) {
    if (ops.size()!=3 || ops[0].kind!=OpKind::base ||
        ops[1].kind!=OpKind::plus || ops[2].kind!=OpKind::plus) return {};
    for (const auto& b:ops) if (b.axis_placement || b.fine || b.unit!=ops[0].unit) return {};
    int j=0;
    while (j<3 && ops[j].shape!=Shape::torus) ++j;
    if (j==3) return {};
    const auto& t=ops[j];
    Point o;
    if (!quarter(t,o)) return {};
    auto R=t.radius,r=t.end_radius,L=ops[(j+1)%3].length;
    if (L<=r-R) return {};
    int a=leg(ops[(j+1)%3],o,R,r,L),b=leg(ops[(j+2)%3],o,R,r,L);
    if (!a || !b || a==b) return {};
    return bound(o,{R,r,L},t.unit);
}
}
