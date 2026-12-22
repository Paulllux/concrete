// Two cylinders of which the narrow one passes slantwise through the wide one: exact B-rep, volume and mesh.
#include "solids/pass_through.h"
#include "solids/cross_chart.h"
#include <algorithm>
#include <cmath>
#include "core/libm.h"

namespace wkern::freeform {
namespace {
using namespace cross_face;

struct Perimeter {
    V middle,x,y;
    V node(int j) const {
        return middle-(j%2 ? y : x)*Q(j<2?-1:1);
    }
};

struct Feedthrough {
    // The order of the two ends is that along the axis of the outer wall.
    Perimeter outer[2],ellipse[2],ending[2];
    Q secant;
    bool around,disk,ring,protrude;
};

std::optional<Feedthrough> investigate(const Operation& a,const Operation& b,
                                 OpKind op,bool swap_ends) {
    if (a.radius<=b.radius) return {};
    // Without R |cos(gamma)| > r not even a centered ellipse can lie strictly inside the circle.
    Z n,m,h;
    for (int j=0;j<3;++j) {
        n+=Z(a.direction[j])*a.direction[j];
        m+=Z(b.direction[j])*b.direction[j];
        h+=Z(a.direction[j])*b.direction[j];
    }
    if (compare(h*h*a.radius*a.radius,n*m*b.radius*b.radius)<=0) return {};
    auto u=vector(a.direction),v=vector(b.direction);
    u=u*(Q(1)/norm(u));
    v=v*(Q(1)/norm(v));
    const auto c=in(u,v);
    if (!c.sign()) return {};
    auto w=out(u,v);
    if (!in(w,w).sign()) return {};
    const auto sine=norm(w),secant=Q(1)/absq(c);
    auto x=w*(Q(1)/sine),y=out(u,x),z=out(v,x)*Q(c.sign());
    const Q R=a.radius,r=b.radius;
    const auto flat_pattern=r*secant*sine,space=R-r*secant;
    if (space.sign()<=0) return {};
    Feedthrough d{};
    d.secant=secant;
    d.around=c.sign()<0;
    d.disk=op==OpKind::cut;
    d.ring=op==OpKind::plus || (op==OpKind::min && !swap_ends);
    d.protrude=op==OpKind::plus || (op==OpKind::min && swap_ends);
    auto p=start_point(a),q=start_point(b);
    for (int k:{0,1}) {
        auto cap=p-u*Q(k ? -a.length : 0);
        auto t=in(u,cap-q)/c;
        // The extreme rulings on the slanted cap are t ± r tan(gamma).
        if (compare(t,flat_pattern)<=0 || compare(t+flat_pattern,b.length)>=0) return {};
        auto middle=q-v*(-t);
        auto delta=middle-cap;
        // The semi-major axis of the projected circle is r/|c|. Between both caps the containment follows from
        // convexity.
        if (compare(in(delta,delta),kw(space))>=0) return {};
        d.outer[k]={cap,x*R,y*R};
        d.ellipse[k]={middle,x*r,y*(r*secant)};
        d.ending[k]={q-v*Q((bool(k)!=d.around) ? -b.length : 0),x*r,z*r};
    }
    return d;
}

Id face(BRep& b,Id surface,int sense,Id shell) {
    Id index=Id(b.faces.size());
    Surface d{-1,0}; d.definition=surface;
    b.faces.push_back({d,sense,shell,{}});
    b.shells[shell].faces.push_back(index);
    return index;
}

Id cap(BRep& b,const Operation& a,int ending,int sense,Id shell) {
    auto& g=*b.freeform;
    Id surface=Id(g.surfaces.size());
    Z d,n;
    for (int k=0;k<3;++k) {
        d+=Z(a.direction[k])*a.corner[k];
        n+=Z(a.direction[k])*a.direction[k];
    }
    auto start=axis_start(a);
    if (start.sign()) {
        g.caps.emplace(surface,EndCap{a.direction,ending ? a.length : 0,{},{},start.fraction()});
    } else if (ending) {
        auto l=n.root_floor();
        if (!compare(l*l,n)) d+=l*a.length;
        else g.caps.emplace(surface,EndCap{a.direction,a.length,{},{}});
    }
    g.surfaces.push_back(algebra::face(a.direction,d));
    return face(b,surface,sense,shell);
}

void circuit(BRep& b,const Perimeter& ring,Id plan,Id wall,bool ahead,const V& translation) {
    auto& g=*b.freeform;
    Id p=Id(g.knots.size()),h=Id(b.half_edges.size());
    auto cap_id=b.faces[plan].surface.definition;
    auto chart=g.caps.find(cap_id);
    Curve c{-1};
    c.definition=Id(g.curves.size());
    g.curves.emplace_back(g.surfaces[cap_id],g.surfaces[b.faces[wall].surface.definition]);
    auto loop=[&](Id f,Id j) {
        Id l=Id(b.loops.size());
        b.faces[f].loops.push_back(l);
        b.loops.push_back({j,f});
        return l;
    };
    auto l=loop(ahead ? plan : wall,h),r=loop(ahead ? wall : plan,h+1);
    for (Id j=0;j<4;++j) {
        auto q=ring.node(j);
        g.knots.push_back(radical_point(q,{},Q(0)));
        if (chart!=g.caps.end())
            chart->second.local.emplace(p+j,radical_point(q-translation,{},Q(0)));
        Id a=p+j,e=p+(j+1)%4,v=Id(b.edges.size()),i=h+2*j;
        b.edges.push_back({a,e,i,i+1,c});
        b.half_edges.push_back({a,h+2*((j+1)%4),i+1,l,v});
        b.half_edges.push_back({e,h+2*((j+3)%4)+1,i,r,v});
    }
}

BRep make(const Feedthrough& d,const Operation& a,const Operation& b) {
    BRep out;
    out.freeform=std::make_shared<Geometry>();
    auto& g=*out.freeform;
    g.surfaces.push_back(algebra::cylinder(a.corner,a.direction,a.radius));
    g.surfaces.push_back(algebra::cylinder(b.corner,b.direction,b.radius));
    bool loose=!d.disk && !d.ring;
    out.shells.resize(loose ? 2 : 1);
    Id outer=d.ring ? face(out,0,1,0) : none;
    Id inner=d.protrude ? none : face(out,1,d.disk?1:-1,0);
    for (int k:{0,1}) {
        Id shell=loose ? Id(k) : 0;
        int sense=k ? 1 : -1;
        Id plan=cap(out,a,k,loose ? -sense : sense,shell);
        auto translation=d.outer[k].middle-vector(a.corner);
        if (d.ring) circuit(out,d.outer[k],plan,outer,k!=0,translation);
        Id wall=inner;
        if (d.protrude) {
            wall=face(out,1,1,shell);
            int j=int(bool(k)!=d.around);
            Id face_id=cap(out,b,j,j?1:-1,shell);
            circuit(out,d.ending[k],face_id,wall,k!=0,d.ending[k].middle-vector(b.corner));
        }
        circuit(out,d.ellipse[k],plan,wall,d.disk==bool(k),translation);
    }
    return out;
}

Mesh sample_mesh(const Feedthrough& d,const Geometry& g) {
    Mesh n;
    // The same angle on the circle and the ellipse denotes the same ruling of the narrow cylinder.
    const Id count=4*Id(std::clamp(std::ceil(std::sqrt(double(g.surfaces[0].r)/double(g.unit))/48),12.,96.));
    // In each cap plane lay an auxiliary circle concentrically around the ellipse. For room s=R-r/|c| and
    // center distance d, (s²-d²)/(4s) lies strictly between zero and s-d. So the auxiliary circle also fits in
    // the outer ring.
    const double pi=pi_d;
    Perimeter helper[2];
    std::vector<double> seams{0.,pi/2,pi,3*pi/2,2*pi};
    if (d.ring) for (int k:{0,1}) {
        Q R=g.surfaces[0].r,r=g.surfaces[1].r*d.secant,s=R-r;
        auto delta=d.ellipse[k].middle-d.outer[k].middle;
        auto d2=in(delta,delta);
        auto f=(r+(kw(s)-d2)/(4*s))/R;
        helper[k]={d.ellipse[k].middle,d.outer[k].x*f,d.outer[k].y*f};
        // With much eccentricity include the shift direction. Then the inscribed polygon fits too. Otherwise
        // the apothem suffices, because cos(π/n) > 1-5/n².
        if (compare(d2,kw(R*(1-f)*(1-Q(5)/Q(count*count))))>=0) {
            double angle=dmath::atan2(in(delta,d.outer[k].y).value(),in(delta,d.outer[k].x).value());
            seams.push_back(angle<0 ? angle+2*pi : angle);
        }
    }
    std::stable_sort(seams.begin(),seams.end());
    std::vector<double> angles;
    for (Id j=1;j<seams.size();++j) {
        const auto width=seams[j]-seams[j-1];
        Id steps=Id(std::ceil(count*width/(2*pi)));
        for (Id i=0;i<steps;++i) angles.push_back(seams[j-1]+width*i/steps);
    }
    const Id m=Id(angles.size());
    auto append=[&](const V& v) {
        auto j=Id(n.samples.size());
        n.samples.push_back({v[0].value(),v[1].value(),v[2].value()});
        return j;
    };
    auto ring=[&](const Perimeter& o) {
        Id i=Id(n.samples.size());
        M p,x,y;
        for (int k=0;k<3;++k) {
            p[k]=o.middle[k].value();
            x[k]=o.x[k].value();
            y[k]=o.y[k].value();
        }
        for (double t:angles) {
            auto& v=n.samples.emplace_back();
            for (int k=0;k<3;++k) v[k]=p[k]+x[k]*dmath::cos(t)+y[k]*dmath::sin(t);
        }
        return i;
    };
    auto three=[&](Id a,Id b,Id c,bool around) {
        if (around) std::swap(a,b);
        n.triangles.push_back({a,b,c});
    };
    auto bridge=[&](Id a,Id b,bool around) {
        for (Id j=0;j<m;++j) {
            Id t=(j+1)%m;
            three(a+j,a+t,b+t,around);
            three(a+j,b+t,b+j,around);
        }
    };
    auto disk=[&](Id a,const V& middle,bool around) {
        Id p=append(middle);
        for (Id j=0;j<m;++j) three(p,a+j,a+(j+1)%m,around);
    };
    Id outer[2]{},ellipse[2];
    for (int k:{0,1}) {
        ellipse[k]=ring(d.ellipse[k]);
        if (d.ring) {
            outer[k]=ring(d.outer[k]);
            Id between=ring(helper[k]);
            bridge(outer[k],between,!k);
            bridge(between,ellipse[k],!k);
        } else disk(ellipse[k],d.ellipse[k].middle,d.disk!=bool(k));
        if (d.protrude) {
            Id ending=ring(d.ending[k]);
            bridge(ending,ellipse[k],k!=0);
            disk(ending,d.ending[k].middle,!k);
        }
    }
    if (d.ring) bridge(outer[0],outer[1],false);
    if (!d.protrude) bridge(ellipse[0],ellipse[1],!d.disk);
    return n;
}
} // namespace

std::optional<BRep> feedthrough(const std::vector<Operation>& ops) {
    using namespace cross_face;
    if (ops.size()!=2 || ops[0].shape!=Shape::cyl || ops[1].shape!=Shape::cyl) return {};
    auto op=ops[1].kind;
    if (op!=OpKind::cut && op!=OpKind::min && op!=OpKind::plus) return {};
    bool swap_ends=ops[0].radius<ops[1].radius;
    const auto& a=ops[swap_ends];
    const auto& b=ops[!swap_ends];
    auto d=investigate(a,b,op,swap_ends);
    if (!d) return {};
    BRep bound=make(*d,a,b);
    auto& g=*bound.freeform;
    g.mesh=[v=*d](const BRep& out){return sample_mesh(v,*out.freeform);};
    g.compute=[secant=d->secant,op,swap_ends,R=a.radius,H=a.length,r=b.radius,h=b.length](std::size_t bits) {
        auto factor=i::bounds(secant.real(),bits);
        auto base=i::cylinder(r,H,bits);
        G slice{base.low*factor.low,base.high*factor.high,base.denominator*factor.denominator};
        if (op==OpKind::cut) return slice;
        auto v=(swap_ends ? i::cylinder(r,h,bits) : i::cylinder(R,H,bits))-slice;
        if (op==OpKind::plus) v=v+(swap_ends ? i::cylinder(R,H,bits) : i::cylinder(r,h,bits));
        return v;
    };
    return bound;
}
} // namespace wkern::freeform
