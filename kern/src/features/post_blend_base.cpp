// Recognition and sizes of base and post for the rolling ball transition.
#include "features/post_blend.h"
#include "solids/boundary_integral.h"

namespace wkern::feat {
namespace {

namespace ri=freeform::boundary;
using ri::S;
R kw(const R& x) { return x*x; }

// Only the z extremes of the designation are rounded roots. Check the analytic hull of the original
// intersection edge.
bool chosen(const Op& o,P p,P q) {
    R margin2=dot(q-p,q-p)/kw(1000000000);
    int count=0;
    for (const auto& pairing:o.edges) {
        bool past=true;
        for (int j=0;j<3;++j) {
            R a=std::min(pairing[0][j],pairing[1][j]);
            R b=std::max(pairing[0][j],pairing[1][j]);
            if (j<2 ? a!=p[j] || b!=q[j] : kw(a-p[j])>margin2 || kw(b-q[j])>margin2) past=false;
        }
        if (past) ++count;
    }
    return count==1;
}

bool tee(const Ops& ops,Roll& g) {
    const auto& x=ops[0];
    const auto& y=ops[1];
    if (x.axis!=0 || y.kind!="plus" || y.shape!="cyl" || y.axis!=2 ||
        ops.back().edges.size()!=1) return false;
    g.sphere=false;
    g.c=x.angle; g.radius=x.radius;
    g.left=x.angle[0]; g.right=g.left+x.length;
    g.a=g.b=y.angle[0]; g.y=y.angle[1]; g.s=y.radius; g.top=y.angle[2]+y.length;
    const R d=g.s+g.r;
    if (g.y!=g.c[1] || g.a-d<=g.left || g.b+d>=g.right ||
        g.s>=g.radius || 2*kw(d)>=kw(g.radius+g.r)) return false;
    R h=root(kw(g.radius)-kw(g.s));
    if (kw(y.angle[2]-g.c[2])>=kw(h)) return false;
    return chosen(ops.back(),{g.a-g.s,g.y-g.s,g.c[2]+h},{g.b+g.s,g.y+g.s,g.c[2]+g.radius});
}

S disk(const R& x) {
    const auto& b=x.i.c.front();
    return ri::from({b.l,b.h,Z(1).shift(x.i.bits)});
}
R interval(S s) { return R(R(0).i.constant(ri::range(s))); }
struct Sizes {
    S volume,area;
    double norm() const { return std::max(volume.norm(),area.norm()); }
    Sizes ample(double d) const { return {volume.ample(d),area.ample(d)}; }
    Sizes operator+(Sizes t) const { return {volume+t.volume,area+t.area}; }
    Sizes operator*(S s) const { return {volume*s,area*s}; }
};

// The projection of the touch trace on the base bounds the cap to remove. Green gives both integrals directly
// on that edge. On the sphere a radial function f has the primitive ∫₀^ρ u f(u) du / ρ² with (x dy − y dx). On
// the x cylinder x f(y) with dy is enough.
void touch_trace(const Roll& g,Model& m) {
    const S r=disk(g.radius),s=disk(g.s),d=disk(g.s+g.r),D=disk(g.radius+g.r);
    const S z=disk(g.c[2]),top=disk(g.top),k=r/D;
    const S a=disk(g.sphere?g.a-g.c[0]:R(0)),b=disk(g.sphere?g.b-g.c[0]:R(0));
    const R surface_area=kw(g.b-g.a+2*(g.s+g.r));
    const R volume=surface_area*g.radius;
    const S fs=1/disk(surface_area),fv=1/disk(volume);
    auto measure=[&](S x,S y,S dx,S dy,S ds) {
        S h=ri::root(D*D-y*y-(g.sphere?x*x:S(0)));
        S w=k*h,flux,skin;
        if (g.sphere) {
            S cross=k*k*(x*dy-y*dx);
            flux=cross*(z/2+(r*r+r*w+w*w)/(3*(r+w)));
            skin=cross*r/(r+w);
        } else {
            flux=x*k*dy*(z+w);
            skin=x*k*dy*r/w;
        }
        // The vertical post wall between the tangent line and the flat top gives area but no contribution to
        // the vertical flux.
        return Sizes{-flux*fv,((top-z-h)*ds-skin)*fs};
    };
    Sizes sum;
    for (int sense:{1,-1}) {
        // t = tan(angle/2) on the right upper quadrant. On the left the direction is mirrored and the parameter
        // runs from 1 to 0.
        auto arc=[&](S t) {
            S k0=1/(1+t*t),u=sense*(1-t*t)*k0,v=2*t*k0;
            return measure((sense>0?b:a)+d*u,d*v,-d*v,d*u,s)*(2*k0);
        };
        sum=sum+ri::integral(arc,true);
    }
    if (g.sphere) {
        auto line=[&](S t){return measure(b+(a-b)*t,d,a-b,0,b-a);};
        sum=sum+ri::integral(line,true);
    }
    m.volume=m.volume+2*volume*interval(sum.volume);
    m.area=m.area+2*surface_area*interval(sum.area);
}
}

bool roll_base9(const Ops& ops,Model& m,Roll& g) {
    if (ops.size()!=3 || ops[0].shape!="cyl" ||
        ops.back().kind!="afrond" || !ops.back().course.empty()) return false;
    for (auto& o:ops) if (o.rotate) return false;
    g.r=ops.back().d;
    if (!tee(ops,g)) return false;
    if (g.top<=g.c[2]+g.radius+g.r) return false;
    // The smallest norm of a convex mixture of both normals is at least sqrt((1-u)/2), u bounds their negative
    // inner product. So no second rolling ball touches the same point of the strip.
    const R u=g.sphere?(g.b-g.c[0]+g.s+g.r)/(g.radius+g.r):R(0);
    if (2*kw(g.r)>=(1-u)*kw(std::min(g.radius,g.s)+g.r)) return false;
    if (g.sphere) {
        R t=root(kw(g.radius)-kw(g.outer)),h=g.radius-t;
        R height=g.c[2]+t-g.foot;
        m.volume=pi()*(kw(g.outer)*height+kw(h)*(g.radius-h/3));
        m.area=pi()*(kw(g.outer)+2*g.outer*height+2*g.radius*h);
    } else {
        m.volume=pi()*kw(g.radius)*(g.right-g.left);
        m.area=2*pi()*g.radius*(g.radius+g.right-g.left);
    }
    R lid=2*(g.b-g.a)*g.s+pi()*kw(g.s);
    m.volume=m.volume+g.top*lid;
    m.area=m.area+lid;
    touch_trace(g,m);
    return true;
}
}
