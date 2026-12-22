// Ring tori with radial cuts and provably separate rings: exact B-rep and mesh.
#include "solids/torus_group.h"
#include "solids/rotated_blocks.h"
#include "core/mesh_settings.h"
#include "solids/coaxial.h"
#include "solids/merge_shells.h"
#include "solids/free.h"
#include <algorithm>
#include <charconv>
#include "core/libm.h"

namespace wkern::freeform {
namespace {
bool ring(const Operation& b) {
    return b.shape==Shape::torus && b.radius>b.end_radius && b.end_radius>0 &&
           !compare(BigInt(b.angles[1])-b.angles[0],360000);
}

BRep empty() {
    BRep b;
    b.freeform=std::make_shared<Geometry>();
    b.freeform->compute=[](std::size_t){ return algebra::volume::Bounds{}; };
    return b;
}

// The four open quadrants in order of the azimuth. Only box sides through the axis may cut the lateral. The
// other sides must cover the full range or exclude the whole torus.
std::optional<BRep> clip(Operation t,const Operation& tray,bool subtract) {
    if (!ring(t) || tray.shape!=Shape::box) return {};
    unsigned mask=15;
    for (int j=0;j<3;++j) {
        BigInt m=t.end_radius;
        if (j<2) m+=t.radius;
        auto l=BigInt(tray.corner[j])-t.corner[j],h=l+tray.sizes[j];
        if (compare(l,m)>=0 || compare(h,-m)<=0) { mask=0; break; }
        if (compare(l,-m)>0) {
            if (j==2 || l.sign()) return {};
            mask&=j==0 ? 9:3;
        }
        if (compare(h,m)<0) {
            if (j==2 || h.sign()) return {};
            mask&=j==0 ? 6:12;
        }
    }
    if (subtract) mask^=15;
    if (!mask) return empty();
    if (mask!=15) {
        int begin=0;
        while (!(mask&(1u<<begin)) || (mask&(1u<<((begin+3)%4)))) ++begin;
        int end=begin+1;
        while (mask&(1u<<(end%4))) ++end;
        t.angles={begin*90000,end*90000};
    }
    t.kind=OpKind::base;
    return revolution({t});
}

struct CircleAxis {
    Point p;
    int axis;
    Coord R,r;
};

// A full ring depends only on center and axis line. Take over a placement only when the interval bounds
// coincide exactly.
std::optional<CircleAxis> location(const Operation& b,bool local) {
    CircleAxis c{b.corner,2,b.radius,b.end_radius};
    if (local || !b.rotation) return c;
    const auto m=motion(*b.rotation,b.unit,128);
    c.axis=-1;
    for (int j=0;j<3;++j) {
        const auto& z=m[4*j+2];
        if (compare(z.low,z.high)) return {};
        if (z.low.sign()) {
            if (c.axis>=0 || compare(absolute(z.low),z.denominator)) return {};
            c.axis=j;
        }
        auto t=m[4*j+3];
        for (int k=0;k<3;++k) if (b.corner[k]) t=t+m[4*j+k]*b.corner[k];
        if (compare(t.low,t.high) || (t.low%t.denominator).sign()) return {};
        auto s=(t.low/t.denominator).text();
        if (std::from_chars(s.data(),s.data()+s.size(),c.p[j]).ec!=std::errc{}) return {};
    }
    if (c.axis<0) return {};
    return c;
}

bool loose(const CircleAxis& a,const CircleAxis& b) {
    std::array<BigInt,3> d;
    for (int j=0;j<3;++j) d[j]=BigInt(b.p[j])-a.p[j];
    auto tube=BigInt(a.r)+b.r;
    if (a.axis!=b.axis) {
        if (d[a.axis].sign() || d[b.axis].sign()) return false;
        // The centers lie on the common intersection line of the circle planes. For projections u,v on it the
        // distance² (u-v-d)² + R1²-u² + R2²-v² is bilinear. So the minimum lies in a corner of [-R1,R1] ×
        // [-R2,R2].
        for (auto u:{a.R,-a.R}) for (auto v:{b.R,-b.R})
            if (compare(absolute(BigInt(u)-v-d[3-a.axis-b.axis]),tube)<=0) return false;
        return true;
    }
    // Parallel circle planes. Add the axial distance² to the distance² between the projected circles. Square
    // only if the left-hand side is positive.
    auto rest=tube*tube-d[a.axis]*d[a.axis];
    if (rest.sign()<0) return true;
    BigInt q;
    for (int j=0;j<3;++j) if (j!=a.axis) q+=d[j]*d[j];
    auto R=BigInt(a.R)+b.R;
    if (compare(q,R*R)<=0) {
        R=BigInt(a.R)-b.R;
        if (compare(q,R*R)>=0) return false;
    }
    auto t=q+R*R-rest;
    return t.sign()>0 && compare(t*t,4*q*R*R)>0;
}

BRep place(Operation b,CircleAxis c) {
    b.corner={};
    b.rotation.reset();
    b.kind=OpKind::base;
    auto part=revolution({b});
    if (!part) throw std::logic_error("no full torus");
    auto& g=*part->freeform;
    g.unit=b.unit;
    Point axis{};
    axis[c.axis]=1;
    g.surfaces.at(0)=algebra::torus(c.p,axis,c.R,c.r);
    // The usual sampling uses local z. A cyclic permutation brings it to the chosen axis, keeping the
    // orientation.
    g.mesh=[make=g.mesh,c](const BRep& bound) {
        auto n=make(bound);
        for (auto& p:n.samples) {
            const auto local=p;
            for (int j=0;j<3;++j) {
                int k=(c.axis+1+j)%3;
                p[k]=double(c.p[k])+local[j];
            }
        }
        return n;
    };
    return std::move(*part);
}

// Recognize exactly one cutting plane through the center. All other faces lie on or outside the bounding box of
// the ring.
bool halve(const Operation& t,const Operation& tray,Point& signs) {
    if (tray.shape!=Shape::box) return false;
    int axis=-1;
    for (int j=0;j<3;++j) {
        BigInt m=t.end_radius;
        if (j<2) m+=t.radius;
        auto l=BigInt(tray.corner[j])-t.corner[j],h=l+tray.sizes[j];
        if (compare(l,-m)<=0 && compare(h,m)>=0) continue;
        if (axis>=0 || signs[j]) return false;
        axis=j;
        if (!l.sign() && compare(h,m)>=0) signs[j]=1;
        else if (!h.sign() && compare(l,-m)<=0) signs[j]=-1;
        else return false;
    }
    return axis>=0;
}

// Right-handed axes with the chosen radial and axial direction.
template<class T> std::array<T,3> aim(Point h,T x,T y,T z) {
    return {x*int(h[0])-y*int(h[1]*h[2]),
            x*int(h[1])+y*int(h[0]*h[2]),z*int(h[2])};
}

Mesh sub_mesh(const Geometry& g,Coord large,Coord small) {
    Mesh mesh;
    const double R=double(large),r=double(small),pi=pi_d;
    auto count=[&](double size,double minimum,Id maximum) {
        auto k=std::ceil(pi*std::sqrt(size/(1600.*g.unit))/4);
        return 2*Id(std::clamp(k,minimum,double(maximum)));
    };
    const Id n=count(R+r,detail::mesh_minimum(4.,16.),96);
    const Id m=count(r,detail::mesh_minimum(4.,12.),48);
    std::vector<Id> grid(4*m*n,none);
    auto id=[&](Id j,Id i)->Id& { return grid[(j%(2*n))*2*m+i%(2*m)]; };
    for (Id j=0;j<2*n;++j) {
        double x=j==0 || j==n ? 0 : dmath::sin(pi*j/n),y=-dmath::cos(pi*j/n);
        for (Id i=0;i<=(j<=n?2*m-1:m);++i) {
            double rho=R+r*dmath::cos(pi*i/m),z=i==m ? 0:r*dmath::sin(pi*i/m);
            auto p=aim(g.torus_halves,rho*x,rho*y,z);
            for (int k=0;k<3;++k) p[k]+=double(g.origin[k]);
            id(j,i)=Id(mesh.samples.size());
            mesh.samples.push_back(p);
        }
    }
    auto four=[&](Id a,Id b,Id c,Id d) {
        mesh.triangles.push_back({a,b,c});
        mesh.triangles.push_back({a,c,d});
    };
    for (Id j=0;j<2*n;++j) {
        for (Id i=0;i<(j<n?2*m:m);++i)
            four(id(j,i),id(j+1,i),id(j+1,i+1),id(j,i+1));
        if (j>=n) four(id(j+1,0),id(j,0),id(j,m),id(j+1,m));
    }
    for (Id i=m+1;i<2*m;++i) {
        mesh.triangles.push_back({id(0,m),id(0,i),id(0,i+1)});
        mesh.triangles.push_back({id(n,m),id(n,i+1),id(n,i)});
    }
    return mesh;
}

// The union holds the whole ring in one axial half and a half ring in the other. Their common equator is a
// chart seam.
std::optional<BRep> halves(const std::vector<Operation>& ops) {
    if (ops[1].kind!=OpKind::section || ops[2].kind!=OpKind::plus ||
        ops[3].kind!=OpKind::section) return {};
    int i=ops[0].shape==Shape::torus?0:1,j=ops[2].shape==Shape::torus?2:3;
    const auto& a=ops[i];
    const auto& b=ops[j];
    if (!ring(a) || !ring(b) || a.corner!=b.corner ||
        a.radius!=b.radius || a.end_radius!=b.end_radius) return {};
    Point h{};
    if (!halve(a,ops[1-i],h) || !halve(b,ops[5-j],h) || !h[2]) return {};
    auto R=a.radius,r=a.end_radius;
    if (R>INT64_MAX-r) return {};
    BRep out;
    out.freeform=std::make_shared<Geometry>();
    auto& g=*out.freeform;
    g.torus_halves=h;
    g.origin=a.corner;
    g.compute=[=](std::size_t bits) { return algebra::volume::torus(R,r,bits)*3/4; };
    g.mesh=[=](const BRep& bound){return sub_mesh(*bound.freeform,R,r);};
    g.surfaces={algebra::torus({},{0,0,1},R,r),algebra::face({0,0,h[2]},0),
               algebra::face({h[0],h[1],0},0)};
    auto point=[&](Coord x,Coord y,Coord z){g.knots.emplace_back(aim(h,x,y,z));};
    for (auto s:{R+r,R-r}) {
        point(0,-s,0); point(s,0,0); point(0,s,0); point(-s,0,0);
    }
    point(0,-R,-r); point(0,R,-r);
    auto& shell=out.shells.emplace_back();
    auto face=[&](Id d,int sense) {
        shell.faces.push_back(Id(out.faces.size()));
        Surface surface{-1,0};
        surface.definition=d;
        out.faces.push_back({surface,sense,0,{}});
    };
    std::map<std::pair<Id,Id>,Id> open;
    auto& row=out.half_edges;
    auto loop=[&](std::initializer_list<Id> knots) {
        const auto l=Id(out.loops.size()),start=Id(row.size()),n=Id(knots.size());
        out.faces.back().loops.push_back(l);
        out.loops.push_back({start,Id(out.faces.size()-1)});
        for (Id k=0;k<n;++k) {
            auto p=knots.begin()[k],q=knots.begin()[(k+1)%n],w=start+k;
            row.push_back({p,start+(k+1)%n,none,l,none});
            auto t=open.find({q,p});
            if (t==open.end()) open.emplace(std::make_pair(p,q),w);
            else {
                Id v=t->second;
                row[v].opposite=w;
                row[w].opposite=v;
                row[v].edge=row[w].edge=Id(out.edges.size());
                out.edges.push_back({q,p,v,w,{-1}});
                open.erase(t);
            }
        }
    };
    // From the negative y axis in steps of 90° around the z axis. Outside 0..3, inside 4..7, the two lowest
    // points 8 and 9.
    face(0,1); loop({0,1,2,3}); loop({4,7,6,5});
    face(0,1); loop({4,5,6,9,2,1,0,8});
    face(1,-1); loop({0,3,2,6,7,4});
    face(2,-1); loop({4,8,0});
    face(2,-1); loop({2,9,6});
    if (!open.empty()) throw std::logic_error("incomplete circuit of half tori");
    return out;
}
}

std::optional<BRep> torus_group(const std::vector<Operation>& ops,bool local) {
    if (ops.size()<2) return {};
    const auto& a=ops[0];
    const auto& b=ops[1];
    if (a.shape!=Shape::torus && b.shape!=Shape::torus) return {};
    std::optional<BRep> out;
    if (local && ops.size()==4 && b.kind==OpKind::section) {
        out=halves(ops);
    } else if (local && ops.size()==2 && (a.shape==Shape::box || b.shape==Shape::box)) {
        if (b.kind==OpKind::cut || b.kind==OpKind::section)
            out=a.shape==Shape::box ? clip(b,a,false):clip(a,b,false);
        else if (b.kind==OpKind::min) out=clip(a,b,true);
    } else {
        std::vector<CircleAxis> circles;
        for (auto& op:ops) {
            if (!ring(op) || (&op!=&a && op.kind!=OpKind::plus)) return {};
            auto c=location(op,local);
            if (!c) return {};
            for (auto& other:circles) if (!loose(*c,other)) return {};
            circles.push_back(*c);
        }
        out=place(a,circles.front());
        for (std::size_t j=1;j<ops.size();++j)
            out=add_shells(std::move(*out),place(ops[j],circles[j]),false);
    }
    if (out) {
        out->freeform->unit=a.unit;
        if (local) out->freeform->rotation=a.rotation;
    }
    return out;
}
}
