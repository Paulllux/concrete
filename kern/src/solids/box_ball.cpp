// Boolean of a box and a sphere (add, subtract or intersect): exact B-rep, volume and mesh.
#include "solids/box_ball.h"
#include "core/mesh_settings.h"
#include "solids/free.h"

#include <algorithm>
#include <cmath>
#include <map>
#include "core/libm.h"

namespace wkern::freeform {
namespace {

namespace i = algebra::volume;
using Z = algebra::BigInt;
using V = i::Three;
using X = algebra::Real;
using Vec = std::array<double,3>;
using Four = std::array<Id,4>;
Z kw(const Z& x) { return x*x; }
Z small(const Z& x,const Z& y) { return compare(x,y)<0 ? x:y; }
Z large(const Z& x,const Z& y) { return compare(x,y)>0 ? x:y; }
Point normal(int k) { Point u{}; u[k]=1; return u; }
Id bit(int k) { return Id(1)<<k; }

struct CircleEdge {
    Z z; // measured from the sphere center
    int disk=0; // outward normal of the end disk, if any
};
struct Zone { Z low,high; int sense; Id lower,upper; };
struct ShapeParts {
    Point center;
    Z r;
    int axis=2, block=0;
    V lo,hi;
    std::array<Id,6> holes{none,none,none,none,none,none};
    std::vector<CircleEdge> rings;
    std::vector<Zone> zones;

    i::Bounds volume(std::size_t bits) const {
        Z v=(hi[0]-lo[0])*(hi[1]-lo[1])*(hi[2]-lo[2])*block;
        i::Bounds sum{v,v};
        for (const auto& z:zones) sum=sum+i::sphere_zone(r,z.low,z.high,bits)*z.sense;
        return sum;
    }

    // Down and up along k. Only the largest possible disk in this strip must fit strictly between the four side
    // walls.
    bool past(int k) const {
        Z a=lo[k]-center[k], b=hi[k]-center[k];
        Z d=large(0,large(a,-b)), w=kw(r)-kw(d);
        if (w.sign()<=0) return false;
        for (int j=0;j<3;++j) if (j!=k) {
            Z l=center[j]-lo[j], h=hi[j]-center[j];
            if (l.sign()<=0 || h.sign()<=0 ||
                compare(kw(l),w)<=0 || compare(kw(h),w)<=0) return false;
        }
        return true;
    }
};

struct Builder {
    BRep b;
    ShapeParts& o;
    Geometry& g;
    Coord radius=0;
    std::array<Id,6> sides{};
    std::map<std::pair<Id,Id>,Id> edges;

    explicit Builder(ShapeParts& parts) : o(parts), g(*(b.freeform=std::make_shared<Geometry>())) {}
    Id shell(bool hollow=false) {
        Id s=Id(b.shells.size());
        b.shells.push_back({{},hollow});
        return s;
    }
    Id face(Id s,Id surface,int sense) {
        Id f=Id(b.faces.size());
        Surface d{-1,0};
        d.definition=surface;
        b.faces.push_back({d,sense,s,{}});
        b.shells[s].faces.push_back(f);
        return f;
    }
    void loop(Id f,Four row,int sense,Id curve=none) {
        if (sense<0) std::swap(row[1],row[3]);
        Id l=Id(b.loops.size()), start=Id(b.half_edges.size());
        b.faces[f].loops.push_back(l);
        b.loops.push_back({start,f});
        for (Id j=0;j<4;++j) {
            auto a=row[j], e=row[(j+1)%4];
            auto [it,created]=edges.emplace(std::minmax(a,e),Id(b.edges.size()));
            Id h=start+j, opposite=none;
            if (created) {
                Curve k{-1};
                k.definition=curve;
                b.edges.push_back({a,e,h,none,k});
            } else {
                auto& r=b.edges[it->second];
                if (r.a!=e || r.b!=a || r.back!=none) throw std::logic_error("loop sense sphere and block");
                opposite=r.forward;
                r.back=h;
                auto& t=b.half_edges[opposite];
                t.opposite=h;
                if (r.curve.definition==none) {
                    Id neighbor=b.loops[t.loop].face;
                    r.curve.definition=Id(g.curves.size());
                    g.curves.emplace_back(g.surfaces[b.faces[neighbor].surface.definition],
                                           g.surfaces[b.faces[f].surface.definition]);
                }
            }
            b.half_edges.push_back({a,start+(j+1)%4,opposite,l,it->second});
        }
    }
    void block(int sense) {
        o.block=sense;
        Id s=shell(sense<0);
        for (Id q=0;q<8;++q) {
            std::array<algebra::Poly,3> p;
            for (int k=0;k<3;++k) p[k]=(q&bit(k) ? o.hi:o.lo)[k];
            g.knots.emplace_back(X(0),std::move(p));
        }
        for (int k=0;k<3;++k) for (int upper=0;upper<2;++upper) {
            Id a=bit((k+1)%3),e=bit((k+2)%3),p=upper ? bit(k):0;
            int direction=upper ? sense:-sense;
            Id f=face(s,Id(g.surfaces.size()),direction);
            sides[2*k+upper]=f;
            g.surfaces.push_back(algebra::face(normal(k),(upper ? o.hi:o.lo)[k]));
            loop(f,{p,p+a,p+a+e,p+e},direction);
        }
    }
    Id ring(const Z& z,Id f,int sense,bool hole) {
        if (!compare(absolute(z),o.r)) return none;
        int k=o.axis,x=(k+1)%3,y=(k+2)%3;
        auto s=b.faces[f].shell;
        Id r=Id(o.rings.size()), begin=Id(g.knots.size()), bound;
        if (hole) {
            int j=2*k+int(!compare(z,o.hi[k]-o.center[k]));
            bound=sides[j];
            o.holes[j]=r;
        } else {
            bound=face(s,Id(g.surfaces.size()),-sense);
            g.surfaces.push_back(algebra::face(normal(k),z+o.center[k]));
        }
        o.rings.push_back({z,hole ? 0:-sense});
        auto d=b.faces[f].surface.definition;
        Id m=Id(g.curves.size());
        g.curves.emplace_back(g.surfaces[d],g.surfaces[b.faces[bound].surface.definition]);
        const auto w=algebra::square_root(X(algebra::Fraction(kw(o.r)-kw(z))));
        for (int j=0;j<4;++j) {
            std::array<algebra::Poly,3> p{o.center[0],o.center[1],o.center[2]};
            int u=j%2 ? y:x;
            p[u]=p[u]+(j<2 ? 1:-1)*algebra::Poly::x();
            p[k]=z+o.center[k];
            g.knots.emplace_back(w,std::move(p));
        }
        Four row{begin,begin+1,begin+2,begin+3};
        loop(f,row,sense,m);
        loop(bound,row,-sense,m);
        return r;
    }
    void zone(Z a,Z e,int sense,bool hole=false) {
        if (compare(a,e)>=0) return;
        Id s=hole ? 0:shell(sense<0);
        Id f=face(s,Id(g.surfaces.size()),sense);
        g.surfaces.push_back(algebra::sphere(o.center,radius));
        Id l=ring(a,f,sense,hole), h=ring(e,f,-sense,hole);
        o.zones.push_back({a,e,sense,l,h});
    }
    bool make(const Operation& tray,const Operation& sphere,OpKind op,bool sphere_first) {
        o.center=sphere.corner;
        radius=sphere.radius;
        o.r=radius;
        if (radius<=0) throw std::invalid_argument("sphere radius");
        Z near,far;
        bool enclosed=true;
        for (int k=0;k<3;++k) {
            if (tray.sizes[k]<=0) throw std::invalid_argument("block size");
            o.lo[k]=tray.corner[k]; o.hi[k]=o.lo[k]+tray.sizes[k];
            auto a=o.lo[k]-o.center[k], e=o.hi[k]-o.center[k];
            near+=kw(large(0,large(a,-e)));
            far+=large(kw(a),kw(e));
            if (compare(a,-o.r)>0 || compare(e,o.r)<0) enclosed=false;
        }
        bool plus=op==OpKind::plus, cut=op==OpKind::cut;
        bool sphere_min=op==OpKind::min && sphere_first, block_min=op==OpKind::min && !sphere_first;
        if (compare(near,kw(o.r))>=0) {
            // The two shells stay separate, also with outer point contact.
            if (plus || block_min) block(1);
            if (plus || sphere_min) zone(-o.r,o.r,1);
        } else if (compare(far,kw(o.r))<=0) {
            if (cut || sphere_min) block(cut ? 1:-1);
            if (plus || sphere_min) zone(-o.r,o.r,1);
        } else if (enclosed) {
            if (plus || block_min) block(1);
            if (cut || block_min) zone(-o.r,o.r,cut ? 1:-1);
        } else {
            int k=0;
            while (k<3 && !o.past(k)) ++k;
            if (k==3) return false;
            o.axis=k;
            auto l=large(-o.r,o.lo[k]-o.center[k]),h=small(o.r,o.hi[k]-o.center[k]);
            if (plus || block_min) block(1);
            if (cut || block_min) zone(l,h,cut ? 1:-1,block_min);
            if (plus || sphere_min) {
                zone(-o.r,l,1,plus);
                zone(h,o.r,1,plus);
            }
        }
        return true;
    }
};

Mesh sample_mesh(const BRep& b,const ShapeParts& o) {
    Mesh n;
    const int k=o.axis,x=(k+1)%3,y=(k+2)%3;
    const double r=o.r.approximation(), pi=pi_d;
    const Id m=4*Id(std::clamp(std::ceil(pi*std::sqrt(r/(1600.*double(b.freeform->unit)))/4),detail::mesh_minimum(6.,16.),64.));
    auto point=[&](Vec p) {
        n.samples.push_back(p);
        return Id(n.samples.size()-1);
    };
    auto three=[&](Id a,Id e,Id c,int sense) {
        if (sense<0) std::swap(e,c);
        n.triangles.push_back({a,e,c});
    };
    if (o.block) for (Id j=0;j<8;++j) {
        Vec p;
        for (int u=0;u<3;++u) p[u]=(j&bit(u) ? o.hi:o.lo)[u].approximation();
        point(p);
    }
    struct Row { Id a; bool pole; };
    auto ring=[&](double z,double rho,bool pole) {
        auto begin=Id(n.samples.size());
        for (Id j=0;j<(pole ? 1:m);++j) {
            Vec p{};
            p[k]=double(o.center[k])+z;
            p[x]=double(o.center[x])+rho*dmath::cos(2*pi*j/m);
            p[y]=double(o.center[y])+rho*dmath::sin(2*pi*j/m);
            point(p);
        }
        return Row{begin,pole};
    };
    auto radius=[&](const Z& z) { return std::sqrt((kw(o.r)-kw(z)).approximation()); };
    std::vector<Row> rows;
    for (const auto& a:o.rings) {
        auto t=ring(a.z.approximation(),radius(a.z),false);
        rows.push_back(t);
        if (a.disk) {
            Vec p{double(o.center[0]),double(o.center[1]),double(o.center[2])};
            p[k]+=a.z.approximation();
            Id c=point(p);
            for (Id j=0;j<m;++j) three(c,t.a+j,t.a+(j+1)%m,a.disk);
        }
    }
    if (o.block) for (int u=0;u<3;++u) for (int upper=0;upper<2;++upper) {
        auto a=bit((u+1)%3), e=bit((u+2)%3), p=upper ? bit(u):0;
        int sense=upper ? o.block:-o.block;
        auto hole=o.holes[2*u+upper];
        if (hole==none) {
            three(p,p+a,p+a+e,sense);
            three(p,p+a+e,p+e,sense);
        } else {
            // Every quadrant arc sees the corresponding corner of the rectangle.
            Four angle{p+a+e,p+e,p,p+a};
            Id begin=rows[hole].a;
            for (Id j=0;j<m;++j) {
                auto q=j/(m/4);
                three(begin+j,angle[q],begin+(j+1)%m,sense);
                if (j%(m/4)==0) three(begin+j,angle[(q+3)%4],angle[q],sense);
            }
        }
    }
    auto bridge=[&](Row a,Row e,int sense) {
        for (Id j=0;j<m;++j) {
            Id v=(j+1)%m;
            if (!a.pole) three(a.a+j,a.a+v,e.a+(e.pole ? 0:v),sense);
            if (!e.pole) three(a.a+(a.pole ? 0:j),e.a+v,e.a+j,sense);
        }
    };
    for (const auto& z:o.zones) {
        auto a=z.lower==none ? ring(-r,0,true):rows[z.lower];
        auto e=z.upper==none ? ring(r,0,true):rows[z.upper];
        double l=dmath::atan2(z.low.approximation(),radius(z.low));
        double h=dmath::atan2(z.high.approximation(),radius(z.high));
        Id count=std::max(Id(detail::mesh_minimum(2.,8.)),Id(std::ceil((h-l)*m/(2*pi))));
        double pole=0;
        if (detail::fine_mesh && a.pole!=e.pole && !b.freeform->rotation && !b.freeform->axis_placement) {
            const double mm=1000.*b.freeform->unit;
            pole=detail::pole_angle(n.samples[a.pole ? a.a:e.a][k]/mm,n.samples[a.pole ? e.a:a.a][k]/mm,
                                  radius(a.pole ? z.high:z.low)/mm,r/mm);
            if (pole) count=2;
        }
        for (Id j=1;j<count;++j) {
            double angle=pole ? (a.pole ? l+pole:h-pole) : l+(h-l)*j/count;
            auto t=ring(r*dmath::sin(angle),r*dmath::cos(angle),false);
            bridge(a,t,z.sense);
            a=t;
        }
        bridge(a,e,z.sense);
    }
    return n;
}

} // namespace

std::optional<BRep> sphere_hole(const std::vector<Operation>& ops) {
    if (ops.size()!=2 || ops[0].kind!=OpKind::base ||
        (ops[1].kind!=OpKind::plus && ops[1].kind!=OpKind::min && ops[1].kind!=OpKind::cut))
        return std::nullopt;
    bool first=ops[0].shape==Shape::sphere;
    const auto& sphere=ops[first ? 0:1];
    const auto& tray=ops[first ? 1:0];
    if (sphere.shape!=Shape::sphere || tray.shape!=Shape::box || tray.radius || !tray.profile.empty())
        return std::nullopt;
    auto o=std::make_shared<ShapeParts>();
    Builder builder(*o);
    if (!builder.make(tray,sphere,ops[1].kind,first)) return std::nullopt;
    builder.g.compute=[o](std::size_t bits){return o->volume(bits);};
    builder.g.mesh=[o](const BRep& b){return sample_mesh(b,*o);};
    return std::move(builder.b);
}
} // namespace wkern::freeform
