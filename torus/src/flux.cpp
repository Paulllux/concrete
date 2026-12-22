// Flux of oriented edges over torus and cone laterals, with proven bounds for area and volume.
#include "flux.h"
#include "vezel.h"
#include <algorithm>
#include <stdexcept>

namespace revolution {
namespace {
using namespace algebra::volume;
using Band = Series::Band;
using Bit = std::size_t;
using algebra::absolute;

Three three(Vector a) { return {a[0],a[1],a[2]}; }
BigInt in(const Three& a,const Three& b) {
    return a[0]*b[0]+a[1]*b[1]+a[2]*b[2];
}
Three cross(const Three& a,const Three& b) {
    return {a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]};
}
BigInt norm1(const Three& a) { return absolute(a[0])+absolute(a[1])+absolute(a[2]); }

// Intervals with the binary scale of Series. The implicit coefficients and the quadrature need term-by-term
// arithmetic too.
Band point(const BigInt& a) { return {a,a}; }
Band operator-(const Band& a) { return {-a.h,-a.l}; }
Band operator+(const Band& a,const Band& b) { return {a.l+b.l,a.h+b.h}; }
Band operator-(const Band& a,const Band& b) { return a+(-b); }
Band operator*(const Band& a,const BigInt& n) {
    return n.sign() < 0 ? Band{a.h*n,a.l*n} : Band{a.l*n,a.h*n};
}
Band operator/(const Band& a,const BigInt& d) {
    return {a.l.part_floor(d),-(-a.h).part_floor(d)};
}
Band scale(const Band& a,Bit p) {
    return {a.l.right_floor(p),-(-a.h).right_floor(p)};
}
Band product(const Band& a,const Band& b) {
    if (!compare(a.l,a.h)) return b*a.l;
    if (!compare(b.l,b.h)) return a*b.l;
    const auto l=a*b.l,h=a*b.h;
    return {compare(l.l,h.l)<0 ? l.l:h.l,compare(l.h,h.h)>0 ? l.h:h.h};
}
BigInt magnitude(const Band& a) {
    return compare(-a.l,a.h)>0 ? -a.l : a.h;
}
Band part(const Band& a,const Band& b,Bit p) {
    if (b.h.sign()<0) return part(-a,-b,p);
    if (b.l.sign()<=0) throw std::logic_error("undecided derivative");
    return {a.l.shift(p).part_floor(a.l.sign()<0 ? b.l:b.h),
            -(-a.h.shift(p)).part_floor(a.h.sign()<0 ? b.h:b.l)};
}
Series zero(Bit p,Bit n=1) { return {p,std::vector<Band>(n)}; }
Series choose(const Series& t,const Series& a) {
    auto b=t.constant(0);
    b.c[0]=a.c[0];
    return b;
}
Series projection(const Series& t,const Three& C,const Three& u) {
    const auto n=in(u,u);
    if (!n.sign()) throw std::invalid_argument("unusable chart basis");
    return in(C,u)/root(t.constant(n));
}
Bounds interval(const Band& b,Bit p) { return {b.l,b.h,BigInt(1).shift(p)}; }
Band range(const Real& a,Bit p) { return zero(p).constant(bounds(a,p)).c[0]; }

// Shift the arguments to the midpoint, so the vanishing of the linear terms at a node stays visible in the
// interval arithmetic.
using Row = std::vector<Band>;
void translate(Row& a,const BigInt& c,Bit p) {
    for (Bit j=1;j<a.size();++j)
        for (Bit i=a.size()-1;i>=j;--i) a[i-1]=a[i-1]+scale(a[i]*c,p);
}
Band horner(const Row& a,const Band& x,Bit p) {
    Band y;
    for (auto k=a.size();k--;) y=a[k]+scale(product(y,x),p);
    return y;
}
struct Subdivide {};

Real choose_root(const TorusEdge& edge,const algebra::Poly& f) {
    int rank=edge.rank;
    for (const auto& y:algebra::isolate(f)) {
        if (compare(y,Real(-1))>=0 && compare(y,Real(1))<=0 && !rank--) return y;
    }
    throw std::logic_error("invalid branch rank for the torus edge");
}

Series value(const algebra::Poly& f,const Series& t) {
    auto b=t.constant(f[f.degree()]);
    for (int i=f.degree()-1;i>=0;--i) b=b*t+f[i];
    return b;
}

// Degrees one and two have a direct parametrization. Extract the polynomial squares from the discriminant too,
// so that a crossing of two branches no longer needs a division by their mutual distance.
struct Quadratic {
    algebra::Poly a,b,c,d,e;
    explicit Quadratic(const TorusEdge& edge)
        : a(edge.f.size()>2 ? edge.f[2]:0),b(edge.f[1]),c(edge.f[0]),e(1) {
        if (a.degree()<0) return;
        auto D=b*b-4*a*c;
        for (auto g=gcd(D,derivative(D));g.degree()>0;) {
            auto h=gcd(g,derivative(g));
            e=e*part_exact(g,h);
            g=gcd(h,derivative(h));
        }
        d=part_exact(D,e*e);
        const auto t=between(edge.t0,edge.t1);
        const auto f=detail::fill_t(edge.f,t);
        const int sense=sign(derivative(f),choose_root(edge,f))*sign(e,t);
        if (!sense) throw std::logic_error("double root on an open torus arc");
        if (sense<0) e=-e;
    }
    Series operator()(const Series& t) const {
        auto B=value(b,t);
        if (a.degree()<0) return -value(c,t)/B;
        auto A=value(a,t),G=value(e,t)*root(value(d,t));
        // Rational form on degree loss or near-cancellation in the numerator.
        if (B.c[0].l.sign()*G.c[0].l.sign()>0 &&
            B.c[0].h.sign()*G.c[0].h.sign()>0 &&
            B.c[0].l.sign()*B.c[0].h.sign()>0)
            return -2*value(c,t)/(B+G);
        return (G-B)/(2*A);
    }
};

// Local equation in (t-m,s-c). The unique selected root at m lies in the midpoint. Only a proven enclosure may
// go on to the series.
struct Implicit {
    Bit p;
    BigInt c;
    Band middle;
    std::vector<Row> a;
    Implicit(const TorusEdge& edge,const BigInt& m,Bit bits) : p(bits) {
        const auto f=detail::fill_t(edge.f,Fraction(m,BigInt(1).shift(p)));
        if (f.degree()<1) throw Subdivide{};
        auto b=range(choose_root(edge,f),p);
        c=(b.l+b.h).right_floor(1);
        middle=b-point(c);
        int degree=0;
        for (auto& g:edge.f) degree=(std::max)(degree,g.degree());
        a.resize(edge.f.size(),Row(degree+1));
        for (Bit j=0;j<a.size();++j) {
            // The common positive factor 2^p gives extra fraction bits for F and F_s when neighboring roots
            // coincide.
            for (int i=0;i<=degree;++i) a[j][i]=point(edge.f[j][i].shift(2*p));
            translate(a[j],m,p);
        }
        for (int i=0;i<=degree;++i) {
            Row r;
            for (const auto& column:a) r.push_back(column[i]);
            translate(r,c,p);
            for (Bit j=0;j<a.size();++j) a[j][i]=std::move(r[j]);
        }
    }

    // Horner coefficient j of the partial derivative in s.
    Row derivatives(const std::vector<Row>& b,const Band& y) const {
        Row d(b.size());
        Band sum=b.back()[0];
        for (Bit j=b.size()-1;j--;) {
            d[j]=sum+scale(product(d[j+1],y),p);
            sum=b[j][0]+scale(product(sum,y),p);
        }
        return d;
    }
    Band enclose(const std::vector<Row>& b) const {
        auto d=b[1][0];
        if (d.l.sign()*d.h.sign()<=0) throw Subdivide{};
        BigInt radius=2+magnitude(middle)+magnitude(part(b[0][0],d,p))*2;
        // The root cannot leave the band as long as |F(t,c)/F_s| < radius.
        for (int trial=0;trial<3;++trial) {
            Band y{-radius,radius};
            d=derivatives(b,y)[0];
            if (d.l.sign()*d.h.sign()<=0) break;
            auto q=part(-b[0][0],d,p);
            if (compare(magnitude(q),radius)<0) return q;
            radius=magnitude(q)*2+1;
        }
        throw Subdivide{};
    }

    Series series(Bit n,const BigInt& h) const {
        Band x{-h,h};
        std::vector<Row> b(a.size(),Row(n));
        // Taylor coefficients of f_j on [-h,h].
        for (Bit j=0;j<a.size();++j) {
            auto r=a[j];
            for (Bit k=0;k<n && !r.empty();++k) {
                b[j][k]=h.sign() ? horner(r,x,p):r[0];
                for (Bit i=1;i<r.size();++i)
                    r[i-1]=(r[i]*BigInt(i))/BigInt(k+1);
                r.pop_back();
            }
        }
        auto y=zero(p,n);
        y.c[0]=h.sign() ? enclose(b):middle;
        const auto d=derivatives(b,y.c[0]);
        if (d[0].l.sign()*d[0].h.sign()<=0) throw Subdivide{};
        // In order k the unknown y[k] is linear with coefficient F_s. Keep the lower orders of Horner's
        // intermediate products.
        for (Bit k=1;k<n;++k) {
            for (Bit j=b.size()-1;j--;) {
                Band w;
                for (Bit i=0;i<k;++i) w=w+product(y.c[i],b[j+1][k-i]);
                b[j][k]=b[j][k]+scale(w,p);
            }
            y.c[k]=part(-b[0][k],d[0],p);
            for (Bit j=1;j+1<b.size();++j)
                b[j][k]=b[j][k]+scale(product(y.c[k],d[j]),p);
        }
        y.c[0]=y.c[0]+point(c);
        return y;
    }
};

using Contribution=std::array<Band,2>;  // flux and angular area
using Integrand=std::array<Series,2>;
void tally(Contribution& a,const Contribution& b,int sign=1) {
    for (Bit i=0;i<a.size();++i) a[i]=a[i]+b[i]*sign;
}

// Integrate in the monotone chart coordinate. The derivative of the edge function need not be bounded at the
// two end points.
template<class F> Contribution integral(const Real& left,const Real& right,
                                     Bit target,Bit p,const std::array<BigInt,2>& bound,
                                     const TorusEdge* edge,F f) {
    const Bit N=2*((target+11)/12);
    Contribution sum;
    const int sense=compare(right,left);
    if (!sense) return sum;
    const Band l=range(sense>0 ? left:right,p),r=range(sense>0 ? right:left,p);
    auto cover=[&](const BigInt& length) {
        for (Bit i=0;i<2;++i) sum[i]=sum[i]+Band{-length,length}*bound[i];
    };
    std::vector<Band> cells;
    if (compare(l.h+2,r.l)>=0) cover(r.h-l.l);
    else {
        cover(l.h-l.l+r.h-r.l+2);
        cells.push_back({l.h+1,r.l-1});
    }
    const auto one=BigInt(1).shift(p);
    const BigInt target_band=BigInt(1).shift(p-target+7);
    while (!cells.empty()) {
        auto [a,b]=std::move(cells.back());
        cells.pop_back();
        if (((b-a)%2).sign()) { cover(1); b-=1; }
        const BigInt h=(b-a).right_floor(1),m=a+h;
        if (compare(h,target_band)<=0) { cover(h*2); continue; }
        try {
            std::optional<Implicit> curve;
            if (edge && !edge->f.empty()) curve.emplace(*edge,m,p);
            auto value=[&](const BigInt& width) {
                auto t=zero(p,N+1);
                t.c[0]={m-width,m+width};
                t.c[1]=point(one);
                auto s=curve ? curve->series(N+1,width):zero(p,N+1);
                return f(t,s);
            };
            const auto around=value(h);
            const auto h2=h*h;
            Contribution rest;
            for (Bit i=0;i<2;++i) {
                rest[i]=around[i].c[N]/BigInt(N+1);
                auto error=rest[i];
                for (Bit k=0;k<N;k+=2) error=scale(error*h2,2*p);
                if (compare(magnitude(scale(error*h,p)),bound[i]*target_band)>0)
                    throw Subdivide{};
            }
            const auto middle=value(0);
            for (Bit i=0;i<2;++i) {
                auto y=rest[i];
                for (Bit k=N;k>0;k-=2)
                    y=scale(y*h2,2*p)+middle[i].c[k-2]/BigInt(k-1);
                sum[i]=sum[i]+scale(y*h,p-1);
            }
            continue;
        } catch (const std::exception&) {
            throw;
        } catch (...) {
            // Subdivide or the internal refinement request of algebra::volume.
        }
        cells.push_back({m,b});
        cells.push_back({a,m});
    }
    if (sense<0) for (auto& x:sum) x=-x;
    return sum;
}

const Real& begin(const Directed& g) { return g.low ? *g.low : g.arc->low; }
const Real& end(const Directed& g) { return g.high ? *g.high : g.arc->high; }

void validation(const Directed& g) {
    if (!g.arc || (g.direction!=1 && g.direction!=-1))
        throw std::invalid_argument("invalid oriented arc");
    if ((g.low || g.high) && (compare(begin(g),end(g))>=0 ||
        compare(begin(g),g.arc->low)<0 || compare(end(g),g.arc->high)>0))
        throw std::out_of_range("subinterval outside the arc");
}

TorusEdge torus_part(const Directed& g) {
    auto b=*g.arc->torus_edge;
    if (!g.low && !g.high) return b;
    if (!compare(b.t0,b.t1)) {
        b.s0=begin(g);
        b.s1=end(g);
        return b;
    }
    // On the open arc the rank is constant. On the original critical end fibers roots can coincide; there we
    // keep the old s.
    auto clip=[&](Real& t,Real& s,const Real& bound) {
        if (!compare(t,bound)) return;
        if (!b.f.empty()) s=detail::fiber(b.f,bound).at(b.rank).s;
        t=bound;
    };
    clip(b.t0,b.s0,begin(g));
    clip(b.t1,b.s1,end(g));
    return b;
}
void validation(const Torus& a) {
    if (a.axis==Vector{} || a.r.sign()<=0 || compare(a.R,a.r)<=0)
        throw std::invalid_argument("invalid ring torus");
}
void validation(const Cone& a) {
    if (a.axis==Vector{} || a.height<=0 || a.lower<0 || a.upper<0 || (!a.lower && !a.upper))
        throw std::invalid_argument("invalid truncated cone");
}
bool zero_flux(const Cone& a) {
    // If the (possibly fictitious) apex is the origin, X lies everywhere in the tangent plane and X·N vanishes
    // exactly, also for skew axes.
    const auto C=three(a.p),n=three(a.axis);
    if (norm1(cross(C,n)).sign()) return false;
    const auto A=BigInt(a.lower)*a.height,B=(BigInt(a.upper)-a.lower)*in(n,C);
    return B.sign()>=0 && !compare(A*A*in(n,n),B*B);
}

// Coordinates in the two meridian charts, with a continuous angle between φ(-1,front) and φ(1,back).
struct Angles {
    Series s,c,d;
};
struct TorusFlux {
    const Torus& target_face;
    Bit p;
    Three n,C;
    BigInt N;
    Series zero_row,pi,R,r,W,L,start;
    std::array<BigInt,2> upper_bound;

    TorusFlux(const Torus& a,Bit bits)
        : target_face(a),p(bits),n(three(a.axis)),C(three(a.p)),N(in(n,n)),zero_row(zero(p)),
          pi(4*atan(zero_row.constant(1))),R(zero_row.constant(bounds(a.R))),
          r(zero_row.constant(bounds(a.r))),W(projection(zero_row,C,n)),
          L(root(zero_row.constant(N))),start(-2*atan(L)) {
        const auto M=a.R.t/a.R.n+1;
        // |dφ/dt| ≤ 2 |as|, 0 ≤ θ-θstart ≤ 2π, ρ < 2M.
        upper_bound={32*norm1(n)*M*M*(M+norm1(C)),16*norm1(n)};
    }

    Angles angles(const Series& t,bool behind) const {
        const auto D=behind ? N+t*t : 1+N*(t*t);
        const auto d=2*choose(t,L)/D;
        return {behind ? -t*d:t*d,(behind ? t*t-N : 1-N*(t*t))/D,d};
    }

    // Integrals from the meridian seam of the θ-independent part and of the factor of C·e. The third member is
    // the angle itself.
    std::array<Series,3> meridian(const Real& ending,bool behind) const {
        auto t=zero_row.constant(bounds(ending,p));
        auto phi=behind ? pi+2*atan(t/L):2*atan(t*L);
        auto h=angles(t,behind),o=angles(zero_row.constant(-1),false);
        auto ds=h.s-o.s,sc=h.s*h.c-o.s*o.c,angle=phi-start;
        auto A=r*((R*R+r*r)*ds+R*r*(3*angle+sc)/2+
                  W*(r*(h.s*h.s-o.s*o.s)/2-R*(h.c-o.c)))/3;
        auto B=r*(R*ds+r*(angle+sc)/2)/3;
        return {A,B,angle};
    }

    Contribution jump(const Real& ending,bool behind) const {
        auto v=meridian(ending,behind);
        return {(2*pi*v[0]).c[0],(2*pi*v[2]).c[0]};
    }

    Contribution edge(const TorusEdge& b,Bit target) const {
        if (b.sector<0 || b.sector>3) throw std::invalid_argument("invalid azimuth sector");
        if (b.source && (b.source->p!=target_face.p || b.source->axis!=target_face.axis ||
            compare(b.source->R,target_face.R) || compare(b.source->r,target_face.r)))
            throw std::invalid_argument("use the section with the requested torus as the first surface");
        Contribution sum;
        if (b.sector==3) {
            if (!compare(b.s0,Real(1))) tally(sum,jump(b.t0,b.behind));
            if (!compare(b.s1,Real(1))) tally(sum,jump(b.t1,b.behind),-1);
        }
        if (!compare(b.t0,b.t1)) return sum;
        if (b.f.empty() && compare(b.s0,b.s1))
            throw std::invalid_argument("missing equation for the torus edge");
        const auto X=projection(zero_row,C,b.u),Y=projection(zero_row,C,b.v);
        const auto K=root(zero_row.constant(in(b.v,b.v)))/root(zero_row.constant(in(b.u,b.u)));
        const auto origin=pi*b.sector/2+atan((b.sector%2) ? 1/K:K);
        if (b.f.empty()) {
            auto u=K*zero_row.constant(bounds(b.s0,p));
            auto theta=origin+atan(u),D=(X*u-Y)/root(1+u*u);
            auto a=meridian(b.t0,b.behind),z=meridian(b.t1,b.behind);
            sum[0]=sum[0]+((z[0]-a[0])*theta+(z[1]-a[1])*D).c[0];
            sum[1]=sum[1]+((z[2]-a[2])*theta).c[0];
            return sum;
        }
        if (b.f.size()<2) throw std::invalid_argument("no equation in s");
        std::optional<Quadratic> direct;
        if (b.f.size()<=3) direct.emplace(b);
        auto subface=integral(b.t0,b.t1,target,p,upper_bound,direct ? nullptr:&b,
            [&](const Series& t,const Series& s) -> Integrand {
                auto h=angles(t,b.behind);
                auto u=choose(t,K)*(direct ? (*direct)(t):s);
                auto theta=choose(t,origin)+atan(u);
                auto D=(choose(t,X)*u-choose(t,Y))/root(1+u*u);
                auto large=choose(t,R),small=choose(t,r),rho=large+small*h.c;
                auto A=small+large*h.c+choose(t,W)*h.s;
                return {small*rho*(A*theta+h.c*D)*h.d/3,theta*h.d};
            });
        tally(sum,subface);
        return sum;
    }

    std::optional<Bounds> compute(const Edges& edges,Bit target,
                                  const std::optional<BigInt>& correction) const {
        Contribution sum;
        for (auto g:edges) {
            validation(g);
            if (!g.arc->torus_edge) throw std::invalid_argument("arc without a torus chart");
            tally(sum,edge(torus_part(g),target),g.direction);
        }
        const auto whole=(2*pi*pi*R*r*r).c[0];
        BigInt k;
        if (correction) k=*correction;
        else if (!edges.empty()) {
            const auto around=(4*pi*pi).c[0];
            // The remaining freedom is an integer number of full tori.
            k=-(sum[1].l+sum[1].h).part_floor(around.l+around.h);
            auto area=sum[1]+around*k;
            if (area.l.sign()<=0 || compare(area.h,around.l)>=0) return {};
        }
        return interval(sum[0]+whole*k,p);
    }
};

// Choose the antiderivative zero at a possible apex. An arc can change azimuth there without traversing a
// physical boundary circle.
Series cone_factor(const Cone& a,const Series& z) {
    const BigInt R=a.lower,H=a.height,l=BigInt(a.upper)-R;
    if (!a.upper) {
        auto d=H-z;
        return -R*(d*d);
    }
    return z*(2*R*H)+z*z*l;
}

// For a coaxial section the cone uses exactly the same oriented parallel arcs as the torus. The angle decreases
// for opposite axes.
Band parallel_arc(const TorusEdge& b,const Cone& a,const Series& W) {
    if (!b.source || compare(b.t0,b.t1)) throw std::invalid_argument("no parallel arc");
    const auto& source=*b.source;
    Three n=three(a.axis),w=three(source.axis),C=three(a.p),d=three(source.p);
    for (Bit j=0;j<3;++j) d[j]-=C[j];
    if (norm1(cross(n,w)).sign() || norm1(cross(n,d)).sign())
        throw std::invalid_argument("parallel arc outside the cone axis");
    const BigInt sense=in(n,w).sign(),R=a.lower,H=a.height,l=BigInt(a.upper)-R;
    auto t=W.constant(bounds(b.t0,W.bits));
    auto u=root(W.constant(in(w,w)));
    auto sine=b.behind ? -2*u*t/(u*u+t*t):2*u*t/(1+u*u*(t*t));
    auto z=projection(W,d,n)+sine*sense*W.constant(bounds(source.r));
    auto K=root(W.constant(in(b.v,b.v)))/root(W.constant(in(b.u,b.u)));
    auto X=projection(W,C,b.u),Y=projection(W,C,b.v);
    auto value=[&](const Real& s) {
        auto q=K*W.constant(bounds(s,W.bits));
        auto B=(X*q-Y)/root(1+q*q);
        return (R*H-W*l)*atan(q)+B*H;
    };
    auto g=(value(b.s0)-value(b.s1))*sense*cone_factor(a,z)/(6*H*H);
    return g.c[0];
}

} // namespace

algebra::volume::Bounds flux(const Torus& a,const Edges& edges,Bit bits,
                               std::optional<BigInt> correction) {
    validation(a);
    Bit target=(std::max)(bits,Bit(48));
    for (int trial=0;trial<3;++trial) {
        TorusFlux calc(a,target+64+norm1(three(a.axis)).bits());
        if (auto result=calc.compute(edges,target,correction)) return *result;
        target*=2;
    }
    throw std::domain_error("angular area undecided, give the integer torus correction");
}

algebra::volume::Bounds flux(const Cone& a,const Edges& edges,Bit bits) {
    validation(a);
    if (zero_flux(a)) {
        for (const auto& g:edges) validation(g);
        return {};
    }
    const Bit target=(std::max)(bits,Bit(48)),p=target+64;
    const Three C=three(a.p),n=three(a.axis);
    const BigInt R=a.lower,H=a.height,l=BigInt(a.upper)-R,M=(std::max)(a.upper,a.lower);
    const auto zero_row=zero(p),W=projection(zero_row,C,n);
    const BigInt maxflux=(R*H+norm1(C)*(absolute(l)+H))*M;
    Contribution sum;
    for (auto g:edges) {
        validation(g);
        const auto& b=*g.arc;
        if (b.torus_edge) {
            sum[0]=sum[0]+parallel_arc(torus_part(g),a,W)*g.direction;
            continue;
        }
        if (!b.height) continue;  // ruling, dθ = 0
        auto X=projection(zero_row,C,b.base),Y=projection(zero_row,C,cross(n,b.base));
        auto subface=integral(begin(g),end(g),target,p,{maxflux,0},nullptr,
            [&](const Series& t,const Series&) -> Integrand {
                auto z=b.height(t),D=1+t*t;
                auto B=(choose(t,X)*(1-t*t)+choose(t,Y)*t*2)/D;
                auto G=(R*H-choose(t,W)*l+B*H)*cone_factor(a,z)/(6*H*H);
                return {-2*G/D,t.constant(0)};
            });
        tally(sum,subface,g.direction);
    }
    return interval(sum[0],p);
}

algebra::volume::Bounds chart_flux(const Torus& a,const std::vector<BoundaryFn>& edges,
                                    Bit bits,Vector base,bool behind) {
    validation(a);
    // One similarity makes both radii and the center integer.
    const BigInt d=a.R.n/gcd(a.R.n,a.r.n)*a.r.n;
    auto m=lateral(algebra::torus(a.p,a.axis,2,1),base);
    m.behind=behind;
    m.R=a.R.t*(d/a.R.n);
    m.r=a.r.t*(d/a.r.n);
    for (auto& x:m.center) x=x*d;
    return algebra::volume::flux(m,edges,bits)/(d*d*d);
}

algebra::volume::Bounds chart_flux(const Cone& a,const std::vector<BoundaryFn>& edges,
                                    Bit bits,Vector base) {
    validation(a);
    if (zero_flux(a)) return {};
    auto m=lateral(algebra::cylinder(a.p,a.axis,1),base);
    m.R=a.lower; m.r=a.upper; m.h=a.height;
    return algebra::volume::flux(m,edges,bits);
}
} // namespace revolution
