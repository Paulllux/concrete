// Cyclic order of half-edges at a branching, decided with the germs of the arcs.
#include "solids/tangent_order.h"
#include <optional>

namespace wkern::freeform::boundary {
namespace {
struct Radius {
    const Arc& e;
    const D& other;
    V v;
    int half=0;
};

struct Order {
    const CutBound& g;
    Id face;
    const V& p;
    V n;

    // With two parallel normals their cross product vanishes. On a regular lateral the angle-height chart
    // itself stays usable. Every half branch is a graph on one side of the node. On the right the clock runs
    // from high to low, on the left from low to high.
    std::optional<bool> lateral_order(Id back,Id a,Id b) const {
        const auto& e=g.arcs[back/2];
        const auto& d=g.model.d[e.a];
        const auto& q=g.model.d[e.b];
        if (!d.lateral() || q.shape==Shape::box) return {};
        if ((d.r+d.k*in(p-d.p,d.w)).sign()!=1) return {};
        // The projection along the lateral normal is locally invertible on the second surface once the normals
        // are not perpendicular.
        int sense=in(n,d.normal(p)).sign();
        if (!sense) return {};
        auto rank=[&](Id h) {
            const auto& r=g.arcs[h/2];
            const auto& t=*r.branch;
            if (r.a!=e.a || r.b!=e.b || !t.height || t.linear) return -1;
            // y=(-b+z sqrt(disc))/a. The chart is also clipped at a=0.
            int high=r.z*t.f.a.sign((r.l.t+r.h.t)*.5);
            if (!high) return -1;
            return h%2 ? (high<0?2:3) : (high>0?0:1);
        };
        int x=rank(back),y=rank(a),z=rank(b);
        if (x<0 || y<0 || z<0 || x==y || x==z || y==z) return {};
        return (4+sense*(y-x))%4 < (4+sense*(z-x))%4;
    }

    Radius out(Id h) const {
        const auto& e=g.arcs[h/2];
        const auto& t=*e.branch;
        const auto& k=t.chart;
        const auto& d=g.model.d;
        S x=h%2 ? e.h.t:e.l.t;
        V v;
        if (!t.height) {
            // Derivative of P(t)/D(t), up to the positive factor D.
            S off=k.d.off(x);
            for (int j=0;j<3;++j) v[j]=k.p[j].off(x)-p[j]*off;
        } else {
            // At a turning point in the chart dy/dt can become infinite. The intersection direction from the
            // two normal vectors stays regular there. The branch determines the sense, as in the construction.
            int branch=t.linear ? t.f.b.sign((e.l.t+e.h.t)*.5):e.z;
            v=cross(d[e.a].normal(p),d[e.b].normal(p))*(-branch);
        }
        if (h%2) v=v*(-1);
        if (in(v,v).sign()!=1)
            throw Unsupported("singular direction at "+d[e.a].name+" and "+d[e.b].name);
        return {e,d[e.a==face?e.b:e.a],v};
    }

    int rotate(const V& a,const V& b) const { return in(cross(a,n),b).sign(); }

    // On the surface the curve of a is locally the graph y=f(x) with x along the tangent and y along v×n. The
    // enclosed derivative in y determines which side is positive. On an open intersection arc the sign of every
    // other surface is constant, because the chart is clipped at all triple intersections. This also decides
    // contact of higher order without a truncated Taylor series or a chosen distance.
    int side(const Radius& a,const Radius& b) const {
        int sense=in(a.other.normal(p),cross(a.v,n)).sign();
        if (!sense) return 0;
        auto& e=b.e;
        auto sample_point=e.branch->point((e.l.t+e.h.t)*.5,e.z);
        return sense*a.other.f(sample_point).sign();
    }

    bool before(const Radius& a,const Radius& b) const {
        if (a.half!=b.half) return a.half>0;
        if (int z=rotate(a.v,b.v)) return z>0;
        if (in(a.v,b.v).sign()>0) {
            if (int z=side(a,b)) return z>0;
            if (int z=side(b,a)) return z<0;
        }
        throw Unsupported("undecided tangent order at "+a.other.name+" and "+b.other.name);
    }
};
}

bool earlier(const CutBound& g,Id face,int sense,Id node,Id back,Id a,Id b) try {
    const auto& p=g.knots[node];
    Order o{g,face,p,g.model.d[face].normal(p)*sense};
    if (auto z=o.lateral_order(back,a,b)) return *z;
    auto x=o.out(back),v=o.out(a),w=o.out(b);
    // Choose a reference off all three tangents. The projections of two coordinate axes form a basis once the
    // third normal component is nonzero. Every ray excludes one slope.
    for (int k=0;k<3;++k) if (o.n[k].sign()) {
        for (int j=0;j<=3;++j) {
            auto r=axis((k+1)%3)+axis((k+2)%3)*j;
            x.half=o.rotate(r,x.v); v.half=o.rotate(r,v.v); w.half=o.rotate(r,w.v);
            if (!x.half || !v.half || !w.half) continue;
            bool first=o.before(x,v),second=o.before(x,w);
            return first!=second ? first:o.before(v,w);
        }
    }
    throw Unsupported("undecided tangent direction on "+g.model.d[face].name);
} catch (const Split&) {
    throw Unsupported("undecided place on intersection arc");
}
}
