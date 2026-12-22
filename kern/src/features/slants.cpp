// Slanted cuts and half cylinders with fillet or chamfer: sizes with elliptic integrals.
#include "features/feature_model.h"

namespace wkern::feat {
namespace {

// E(k) is decreasing on [0,1). So the existing AGM enclosure for rational moduli is enough for the sine of the
// true cutting angle too.
R elliptic_e(const R& k) {
    auto b=k.i.bits;
    auto& t=k.i.c[0];
    auto s=Z(1).shift(b);
    if (t.l.sign()<=0 || compare(t.h,s)>=0)
        throw Unsupported("undecided modulus of slanted ellipse");
    auto low=algebra::volume::elliptic(t.h,s,b).E;
    auto high=algebra::volume::elliptic(t.l,s,b).E;
    return R(k.i.constant(algebra::volume::Bounds{
        low.low*high.denominator,high.high*low.denominator,low.denominator*high.denominator}));
}
}

bool slant9(const Ops& ops,Model& m) {
    if (ops.size()!=3 || ops[0].shape!="cyl" || ops[1].kind!="intersect" || ops[1].shape!="box" ||
        !ops[1].rotate || ops[2].kind!="offset" || ops[2].cut || ops[2].d<=0) return false;
    auto& cyl=ops[0];
    if (cyl.rotate || cyl.axis<0) return false;
    auto& box=ops[1];
    auto o=cyl.angle,z=axis(cyl.axis);
    auto r=cyl.radius,d=ops[2].d;
    auto u=one(box.rot_axis);
    auto angle=box.degrees*pi()/180;
    auto cs=cos(angle),sn=sin(angle);
    P n{},x{};
    R h,s,c;
    bool found=false;
    for (int k=0;k<3;++k) {
        auto e=axis(k);
        auto w=e*cs+cross(u,e)*sn+u*(u[k]*(1-cs));
        for (int side:{-1,1}) {
            auto a=w*side;
            auto p=dot(a,box.center+box.shift-o)+side*(box.angle[k]-box.center[k])
                +(side>0 ? box.sizes[k]:R(0));
            auto transverse=a;
            transverse[cyl.axis]=0;
            auto length=norm(transverse);
            auto runout=r*length;
            auto upper=cyl.length*a[cyl.axis];
            // The maxima of a.X on both end disks exclude all other cutting planes. The active cut runs
            // strictly between the two caps of the input cylinder everywhere.
            if (runout<=p && runout+upper<=p) continue;
            if (found || length<=0 || p<=runout || p+runout>=upper) return false;
            n=a; s=length; c=a[cyl.axis];
            h=p/c;
            x=-transverse/s;
            found=true;
        }
    }
    if (!found) return false;

    // Opposite rulings have equal arc speed on the ellipse and supplementary outer angles. The contribution to
    // the total mean curvature is pi/4 times the length of the ellipse.
    auto p=pi();
    auto v=p*r*r*h;
    auto a=p*r*(2*h+r+r/c);
    auto curved=p*(h+p*r/2+r*elliptic_e(s)/c);
    m.volume=v+d*(a+d*(curved+4*p*d/3));
    m.area=a+d*(2*curved+4*p*d);

    auto y=cross(z,x);
    auto center=o+z*h,top=center+n*d,floor=o-z*d;
    std::array<P,4> radial{x,y,-x,-y};
    std::array<P,4> low,outer,edge,high,cap,foot;
    for (int i=0;i<4;++i) {
        auto& b=radial[i];
        low[i]=floor+b*r;
        foot[i]=o+b*r;
        outer[i]=o+b*(r+d);
        edge[i]=center+b*r+z*(r*s/c*(i==0?1:i==2?-1:0));
        high[i]=edge[i]+b*d;
        cap[i]=edge[i]+n*d;
    }
    Loop lower,upper;
    for (int i=0;i<4;++i) {
        auto j=(i+1)%4;
        lower.push_back(arc(low[i],floor));
        upper.push_back(ellipse(cap[i],top));
        m.torus({arc(low[i],floor),arc(low[j],foot[j]),arc(outer[j],o),
                 arc(outer[i],foot[i])},o,z,r,d);
        m.cylinder({arc(outer[i],o),outer[j],ellipse(high[j],center),high[i]},o,z,r+d);
        m.roll({ellipse(high[i],center),arc(high[j],edge[j]),ellipse(cap[j],top),
               arc(cap[i],edge[i])},center,n,r,d);
    }
    m.face(times(std::move(lower)));
    m.face(std::move(upper));
    return true;
}

namespace {
// T(j,n) = integral (1-cos q)^j (1-sin q)^n dq for 0..pi/2. Integration by parts gives j T(j,0) =
// (2j-1)T(j-1,0) - 1. Backward this computes stably, from the certain upper bound 2. T(j,1) = T(j,0) - 1/(j+1).
// For n>=2 the reduction follows from (1-sin q)^2 = 2(1-sin q) - cos² q.
using Row=std::vector<I>;
Row moments(int m) {
    Row a(m+1);
    auto v=R(0).i.constant(algebra::volume::Bounds{0,2,1});
    for (int j=m+192;j>=1;--j) {
        v=(v*Z(j)+Z(1))/Z(2*j-1);
        if (j<=m+1) a[j-1]=v;
    }
    return a;
}

R strip_area(R r,R d1,R d2,bool round) {
    auto k=(d2-d1)/(pi()*r);
    if (2*std::max(d1,d2)>r || k*k>R(Q(1,64)))
        throw Unsupported("too steep or too wide variable transition on circular edge");
    // d changes linearly over pi. In a meridian x=1-cos q for a fillet and x in [0,1] for a chamfer. The
    // surface element divided by d*r (and for a chamfer also by sqrt(2)) is sqrt((1-x*d/r)^2+k^2*f), with f =
    // (1-sin q-cos q)^2 = 2*x*(1-sin q), resp. f = 1/2.
    constexpr int N=18,J=96;
    Row m;
    auto a=(d1/r).i,b=(d2/r).i,s=R(1).i,p=s;
    for (int j=0;j<J;++j) {
        p=p*b; s=s*a+p;
        m.push_back(r.i*s/Z(j+2)); // mean of d*(d/r)^j
    }
    I one=R(1).i;
    auto sum=round ? m[0]*(pi().i/2)-m[1]*(pi().i/2-1) : m[0]-m[1]/2;
    Row prior,current;
    if (round) {
        prior=moments(J+2*N);
        for (int j=0;j<=J+2*N;++j) current.push_back(prior[j]-one/Z(j+1));
    }
    auto factor=one;
    auto kw=k.i*k.i;
    if (!round) kw=kw/2;
    for (int n=1;n<=N;++n) {
        if (round && n>1) {
            Row created;
            for (int j=0;j<=J+2*N-n;++j)
                created.push_back((current[j]+prior[j+1])*2-prior[j]-prior[j+2]);
            prior.swap(current); current.swap(created);
        }
        factor=factor*kw*Z(3-2*n)/Z(2*n);
        I part=R(0).i;
        Z binom=1;
        for (int j=0;j<J;++j) {
            auto t=round ? current[j+n]*Z(1).shift(n) : one/Z(j+1);
            part=part+m[j]*t*binom;
            binom=(binom*(j+2*n-1))/(j+1);
        }
        sum=sum+factor*part;
    }
    // For the alternating root series the argument is <= 1/16, so the tail is <= 2^-76. In (1-x*d/r)^(1-2n) the
    // term ratio from j=96 is smaller than 3/4. Over all n together 4 * sum_{n=1..18} binom(94+2n,96) *
    // 2^(-96-6n) < 2^-82. Both bounds are per unit d, before integration over q or x.
    auto error=one.constant(algebra::volume::Bounds{-1,1,Z(1).shift(75)});
    return pi()*r*(round?R(1):root(2))*(R(sum)+R(error)*2*std::max(d1,d2));
}
}

bool half9(const Ops& ops,Model& m) {
    if (ops.size()!=3 || ops[0].shape!="cyl" || ops[0].rotate || ops[0].axis!=2 ||
        ops[1].kind!="intersect" || ops[1].shape!="box" || ops[1].rotate) return false;
    auto& o=ops[2];
    bool round=o.kind=="fillet";
    if ((!round && o.kind!="chamfer") || o.edges.size()!=1 || o.course.size()!=2) return false;
    auto r=ops[0].radius,h=ops[0].length;
    auto p=ops[0].angle;
    auto a=ops[1].angle-p,b=a+ops[1].sizes;
    if (a[0]!=0 || b[0]<r || a[1]>-r || b[1]<r || a[2]>0 || b[2]<h) return false;
    auto x=p+P{0,-r,h},y=p+P{0,r,h};
    auto& e=o.edges.front();
    for (int j=0;j<3;++j) if (std::min(e[0][j],e[1][j])!=x[j] ||
        std::max(e[0][j],e[1][j])!=(j==0?p[0]+r:y[j])) return false;
    auto i=o.course[0],j=o.course[1];
    if (i.p==y) std::swap(i,j);
    if (i.p!=x || j.p!=y || i.d1!=i.d2 || j.d1!=j.d2 || !o.points.empty()) return false;
    auto u=i.d1,v=j.d1;
    if (std::min(u,v)<=0 || std::max(u,v)>=h || u==v) return false;
    auto p2=(u*u+u*v+v*v)/3,p3=(u+v)*(u*u+v*v)/4;
    auto face=round ? 1-pi()/4 : R(Q(1,2));
    auto moment=round ? R(Q(5,6))-pi()/4 : R(Q(1,6));
    m.volume=pi()*(r*r*h/2-r*face*p2+moment*p3);
    m.area=pi()*(r*r+r*h-r*(u+v)+p2/2)+2*r*h-face*(u*u+v*v)
          +strip_area(r,u,v,round);
    half_skin(m,p,r,h,u,v,round);
    return true;
}
}
