// Finite cone lateral against a partner surface: classification, intersection branches and critical fibers.
#include "torus.h"
#include "filter.h"
#include <algorithm>
#include <optional>
#include <stdexcept>

namespace revolution {
namespace {
using algebra::Poly;
using algebra::compare;
using algebra::sign;
using algebra::volume::Three;
using algebra::volume::Series;
using algebra::Kind;

Three three(Vector a) { return {a[0],a[1],a[2]}; }
BigInt in(const Three& a,const Three& b) {
    return a[0]*b[0]+a[1]*b[1]+a[2]*b[2];
}
Three cross(const Three& a,const Three& b) {
    return {a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]};
}
Three short_len(const Three& a) {
    auto d = gcd(a[0],gcd(a[1],a[2]));
    if (!d.sign()) throw std::invalid_argument("zero axis");
    return {a[0]/d,a[1]/d,a[2]/d};
}
Three transverse(const Three& n) {
    auto N = in(n,n), d = N.root_floor();
    if (!compare(d*d,N)) {
        // Reflection in the plane with normal n +/- d e_z. Rational basis.
        auto k = n[2]+(n[2].sign()<0 ? -d : d);
        return short_len({N-n[0]*n[0]+n[2]*(k-n[2]),-n[0]*n[1],-n[0]*k});
    }
    if (!n[0].sign()) return {1,0,0};
    if (!n[1].sign()) return {0,1,0};
    if (!n[2].sign()) return {0,0,1};
    return short_len({-n[1],n[0],0});
}
void validation(const Cone& a) {
    if (a.axis==Vector{} || a.height<=0 || a.lower<0 || a.upper<0 || (!a.lower && !a.upper))
        throw std::invalid_argument("invalid cone");
}
bool empty(const Cone& a,const Partner& b) {
    using namespace algebra::filter;
    using I=Interval;
    auto root=[](const BigInt& z) {
        I n(z);
        return I(down(std::sqrt(n.l)),op(std::sqrt(n.h)));
    };
    auto radius=[&](const Cone& k) {
        BigInt m=std::max(k.lower,k.upper);
        return root(m*m+BigInt(k.height)*k.height);
    };
    auto distance=[&](Vector q) {
        return Three{BigInt(a.p[0])-q[0],BigInt(a.p[1])-q[1],BigInt(a.p[2])-q[2]};
    };
    if (const auto* k=std::get_if<Cone>(&b)) {
        auto d=distance(k->p);
        return root(in(d,d)).l>(radius(a)+radius(*k)).h;
    }
    auto d=std::get_if<Surface>(&b);
    if (!d) return false;
    auto m=three(d->axis);
    if (d->kind==Kind::plane) {
        auto n=three(a.axis),v=cross(m,n);
        auto w=root(in(v,v));
        auto z=root(in(n,n))*I(in(m,three(a.p))-d->d);
        auto y=z+I(in(m,n))*I(a.height);
        auto r=w*I(a.lower),s=w*I(a.upper);
        return ((z-r).l>0 && (y-s).l>0) || ((z+r).h<0 && (y+s).h<0);
    }
    auto v=distance(d->p);
    // Compare the safe enclosing sphere with the radius of the partner.
    if (d->kind==Kind::sphere)
        return root(in(v,v)).l>(I(d->r)+radius(a)).h ||
               (root(in(v,v))+radius(a)).h<I(d->r).l;
    if (d->kind==Kind::cylinder) {
        auto w=cross(v,m);
        auto z=root(in(w,w)), l=root(in(m,m));
        return z.l>((I(d->r)+radius(a))*l).h || (z+radius(a)*l).h<(I(d->r)*l).l;
    }
    return false;
}

// Coefficients in Q[t,√a,√b,√c]. One bit picks a positive root. The cone axis, the transverse basis and the
// second axis suffice.
struct Shape {
    std::array<Poly,8> c;
    Shape() = default;
    explicit Shape(Poly p,int i=0) { c[i]=std::move(p); }
    bool zero() const {
        for (const auto& p:c) if (p.degree()>=0) return false;
        return true;
    }
};
Shape operator+(Shape a,const Shape& b) {
    for (int i=0;i<8;i++) if (b.c[i].degree()>=0) a.c[i]=a.c[i]+b.c[i];
    return a;
}
Shape operator-(Shape a,const Shape& b) {
    for (int i=0;i<8;i++) if (b.c[i].degree()>=0) a.c[i]=a.c[i]-b.c[i];
    return a;
}
Shape operator-(Shape a) { return Shape{}-a; }
Shape operator*(Shape a,const BigInt& z) {
    for (auto& p:a.c) if (p.degree()>=0) p=p*z;
    return a;
}
Shape derived(Shape a) {
    for (auto& p:a.c) p=derivative(p);
    return a;
}
struct Factor { int i; BigInt d; }; // 1 / √N = √Z[i] / d
struct Field {
    std::array<BigInt,8> Z{BigInt(1)};
    int n = 1;
    Factor root(const Three& a) {
        auto N=in(a,a);
        for (int i=0;i<n;++i) {
            auto m=N*Z[i], d=m.root_floor();
            if (!compare(d*d,m)) return {i,d};
        }
        if (n>=8) throw std::logic_error("too many independent roots");
        for (int i=0;i<n;++i) Z[n+i]=N*Z[i];
        n*=2;
        return {n/2,N};
    }
    Shape mul(const Shape& a,const Shape& b) const {
        Shape r;
        for (int i=0;i<n;++i) if (a.c[i].degree()>=0)
            for (int j=0;j<n;++j) if (b.c[j].degree()>=0)
                r.c[i^j]=r.c[i^j]+a.c[i]*b.c[j]*Z[i&j];
        return r;
    }
    Shape kw(const Shape& a) const { return mul(a,a); }
    static void split(const Shape& f,int m,Shape& a,Shape& b) {
        for (int i=0;i<m;++i) { a.c[i]=f.c[i]; b.c[i]=f.c[i+m]; }
    }
    Shape norm(const Shape& f,int m) const {
        Shape a,b;
        split(f,m,a,b);
        if (b.zero()) return a;
        if (a.zero()) return b;
        return kw(a)-kw(b)*Z[m];
    }
    // Horner over an outward-rounded interval. All roots of the constant basis vectors get two bounds too.
    int window(const Shape& f,double l,double h) const {
        using namespace algebra::filter;
        using I=Interval;
        if (!(l>=-2 && h<=2)) return 0;
        I x(l,h), r(0);
        for (int i=0;i<n;++i) {
            const auto& c=f.c[i];
            if (c.degree()<0) continue;
            I z(0);
            for (int j=c.degree();j>=0;--j) {
                if (c[j].bits()>700) return 0;
                z=z*x+I(c[j]);
            }
            if (i) {
                if (Z[i].bits()>500) return 0;
                I d(Z[i]);
                z=z*I(down(std::sqrt(d.l)),op(std::sqrt(d.h)));
            }
            r=r+z;
        }
        return std::isfinite(r.l) && std::isfinite(r.h) ? r.sign() : 0;
    }
    bool freeform(const Shape& f,double l,double h,int depth) const {
        if (window(f,l,h)) return true;
        if (!depth) return false;
        double m=(l+h)*0.5;
        return freeform(f,l,m,depth-1) && freeform(f,m,h,depth-1);
    }
    int sense(const Shape& f,const Real& t,int m=0) const {
        if (!m) {
            m=n;
            if (n>1) {
                auto [l,h]=t.approximation();
                if (int s=window(f,algebra::filter::down(l),algebra::filter::op(h))) return s;
            }
        }
        if (m==1) return sign(f.c[0],t);
        m/=2;
        Shape a,b;
        split(f,m,a,b);
        int x=sense(a,t,m), y=sense(b,t,m);
        if (!x || x==y) return y;
        if (!y) return x;
        return x*sense(kw(a)-kw(b)*Z[m],t,m);
    }
    Series series(const Shape& f,const Series& t) const {
        auto r=t.constant(0);
        for (int i=0;i<n;++i) if (f.c[i].degree()>=0) {
            const auto& p=f.c[i];
            auto y=t.constant(p[p.degree()]);
            for (int j=p.degree()-1;j>=0;--j) y=y*t+p[j];
            r=r+(i ? y*root_series(t,Z[i]) : y);
        }
        return r;
    }
    static Series root_series(const Series& t,const BigInt& z) {
        return algebra::volume::root(t.constant(z));
    }
};

struct Equation {
    Shape A,B,C,D;
    bool zero() const { return A.zero() && B.zero() && C.zero(); }
    void fill(const Field& v) { D=v.kw(B)-v.mul(A,C)*4; }
};
struct Linear { Shape b,c; }; // b λ + c >= 0
struct Chart : Field {
    Cone k;
    Three base;
    Shape H;
    std::array<Shape,3> O,V; // X = (O + λ V)/H
    Equation f;
    std::vector<Linear> bounds;

    Chart(Cone a,const Partner& partner,const Three& u) : k(a),base(u) {
        auto axis=short_len(three(k.axis)), v=short_len(cross(axis,u));
        auto N=root(axis), U=root(u), W=root(v);
        auto x=Poly::x(), h=1+x*x;
        H=Shape(h*(N.d*U.d*W.d));
        const auto* b=std::get_if<Cone>(&partner);
        const auto* d=std::get_if<Surface>(&partner);
        const auto p=b ? b->p : d->p;
        auto m=three(b ? b->axis : d->axis);
        Shape L,J;
        for (int i=0;i<3;i++) {
            auto e=Shape((1-x*x)*(u[i]*N.d*W.d),U.i)+Shape(x*(2*v[i]*N.d*U.d),W.i);
            O[i]=H*k.p[i]+e*k.lower;
            V[i]=Shape(h*(axis[i]*k.height*U.d*W.d),N.i)+e*(BigInt(k.upper)-k.lower);
            auto z=O[i]-H*p[i];
            f.A=f.A+kw(V[i]);
            f.B=f.B+mul(z,V[i])*2;
            f.C=f.C+kw(z);
            L=L+z*m[i];
            J=J+V[i]*m[i];
        }
        if (b) {
            auto M=root(m);
            auto w=Shape(1,M.i);
            auto c=mul(L,w), j=mul(J,w), q=H*(M.d*b->height);
            bounds={{j,c},{-j,q-c}};
            auto dr=BigInt(b->upper)-b->lower;
            auto y=c*dr+q*b->lower, z=j*dr;
            auto h2=BigInt(b->height)*b->height, s=M.d*M.d;
            f.A=(f.A*s-kw(j))*h2-kw(z);
            f.B=(f.B*s-mul(j,c)*2)*h2-mul(y,z)*2;
            f.C=(f.C*s-kw(c))*h2-kw(y);
        } else if (d->kind==Kind::plane) {
            f={Shape{},J,L-H*d->d,{}};
        } else {
            BigInt l(1),r(0);
            if (d->kind==Kind::cylinder) { l=in(m,m); r=1; }
            if (d->kind==Kind::cone) { l=in(m,m)*d->tan2.n; r=d->tan2.t+d->tan2.n; }
            f.A=f.A*l-kw(J)*r;
            f.B=f.B*l-mul(L,J)*(2*r);
            f.C=(f.C-kw(H)*(BigInt(d->r)*d->r))*l-kw(L)*r;
        }
        f.fill(*this);
    }
    Series height(const Series& t,int branch) const {
        auto b=series(f.B,t);
        if (f.A.zero()) return -series(f.C,t)*k.height/b;
        auto numerator=branch ? algebra::volume::root(series(f.D,t))*branch-b : -b;
        return numerator*k.height/(series(f.A,t)*2);
    }
    std::vector<Real> clip() const {
        std::vector<Real> list{0};
        auto append=[&](Shape p) {
            if (p.zero() || freeform(p,0,1,5)) return;
            auto q=p;
            for (int j=n/2;j;j/=2) q=norm(q,j);
            // After normalization the positive chart denominator 1+t² can occur to a high power. 0 and 1 are
            // already chart seams.
            auto x=Poly::x(), g=x*(x-1)*(1+x*x);
            auto r=prim(q.c[0]);
            for (;;) {
                auto d=gcd(r,g);
                if (d.degree()<1) break;
                r=part_exact(r,d);
            }
            for (const auto& t:isolate(r)) {
                if (compare(t,Real(0))<=0 || compare(t,Real(1))>=0) continue;
                if (n>2) t.refine(48);
                if (sense(p,t)) continue;
                auto i=std::lower_bound(list.begin(),list.end(),t,
                    [](const Real& a,const Real& b){ return compare(a,b)<0; });
                if (i==list.end() || compare(*i,t)) list.insert(i,t);
            }
        };
        append(f.A.zero() ? f.B : f.A);
        append(f.D); append(f.C); append(f.A+f.B+f.C);
        for (const auto& g:bounds) {
            auto r=mul(f.A,kw(g.c))-mul(f.B,mul(g.b,g.c))+mul(f.C,kw(g.b));
            if (r.zero()) append(g.b);
            else append(r);
        }
        return list;
    }
};

// One ray. An expression for λ is (numerator+branch √D)/denominator.
struct Solution {
    Shape numerator,denominator;
    int branch=0;
};
Solution number(const Fraction& q) { return {Shape(q.t),Shape(q.n)}; }
struct Radius {
    const Chart& k;
    Real t;
    Equation f;
    int ordering=0;
    std::vector<Solution> solutions;
    Radius(const Chart& chart,Real param) : k(chart),t(std::move(param)),f(k.f) {
        // Cancel the largest common power of (t-t0). The rest gives all connections to a whole ruling.
        while (!sense(f.A) && !sense(f.B) && !sense(f.C)) {
            if (f.zero()) throw std::logic_error("coincident surfaces not handled");
            f={derived(f.A),derived(f.B),derived(f.C),{}};
            ++ordering;
        }
        if (ordering) f.fill(k);
        if (!sense(f.A)) {
            if (sense(f.B)) solutions.push_back({-f.C,f.B,0});
        } else {
            int s=sense(f.D);
            if (s>=0) {
                solutions.push_back({-f.B,f.A*2,-s});
                if (s) solutions.push_back({-f.B,f.A*2,s});
            }
        }
    }
    int sense(const Shape& a) const { return k.sense(a,t); }
    int sign_pair(const Shape& a,const Shape& b) const {
        int x=sense(a), y=sense(b);
        if (!y) return x;
        if (!x || x==y) return y;
        return x*sense(k.kw(a)-k.mul(k.kw(b),f.D));
    }
    int cmp(const Solution& a,const Solution& b) const {
        return sign_pair(k.mul(a.numerator,b.denominator)-k.mul(b.numerator,a.denominator),
                         b.denominator*a.branch-a.denominator*b.branch)*sense(a.denominator)*sense(b.denominator);
    }
    int check(const Linear& g,const Solution& a) const {
        return sign_pair(k.mul(g.b,a.numerator)+k.mul(g.c,a.denominator),g.b*a.branch)*sense(a.denominator);
    }
    bool inner(const Solution& a,bool& edge,bool& top) const {
        int l=cmp(a,number(0)), h=cmp(a,number(1));
        if (l<0 || h>0) return false;
        edge=!l || !h;
        top=(!l && !k.k.lower) || (!h && !k.k.upper);
        for (const auto& g:k.bounds) {
            int z=check(g,a);
            if (z<0) return false;
            if (!z) edge=true;
        }
        return true;
    }
    int direction(const Solution& a) const {
        return a.branch ? a.branch : sense(f.A) ? 0 : sense(f.B);
    }
    Solution shorter(const Solution& a) const {
        if (a.branch) {
            // On a clipping plane at least one root lies in the base field. Use the sum of the roots for the
            // other one.
            std::vector<Solution> candidates{number(0),number(1)};
            for (const auto& g:k.bounds) if (sense(g.b)) candidates.push_back({-g.c,g.b});
            for (const auto& b:candidates) {
                if (!cmp(a,b)) return b;
                if (!cmp({a.numerator,a.denominator,-a.branch},b))
                    return {-k.mul(f.B,b.denominator)-k.mul(f.A,b.numerator),k.mul(f.A,b.denominator)};
            }
        }
        return a;
    }
    Point point(const Solution&,bool parameter=false) const;
    Cell range(const Solution& a,int bits) const {
        if (bits<0) throw std::invalid_argument("negative precision");
        for (std::size_t p=std::size_t(bits)+48;;p*=2) {
            Series row{p,std::vector<Series::Band>(1)};
            auto x=row.constant(algebra::volume::bounds(t,p));
            auto d=k.series(a.denominator,x), y=k.series(a.numerator,x);
            if (a.branch) {
                auto w=k.series(f.D,x);
                if (w.c[0].l.sign()<0) continue;
                y=y+algebra::volume::root(w)*a.branch;
            }
            auto h=k.series(k.H,x)*d;
            if (h.c[0].l.sign()*h.c[0].h.sign()<=0) continue;
            Cell cell;
            bool good=true;
            auto den=BigInt(1).shift(p);
            for (int i=0;i<3;i++) {
                auto q=((k.series(k.O[i],x)*d+k.series(k.V[i],x)*y)/h).c[0];
                if (compare((q.h-q.l).shift(bits),den)>0) good=false;
                cell[i]={Fraction(q.l,den),Fraction(q.h,den)};
            }
            if (good) return cell;
        }
    }
};

// Exact parameter for the point coordinates. Keep all numerators over one denominator. At a critical t, √Z
// often already lies in the field Q(t).
using Row = std::vector<Poly>;
void reduce(Row& p,const Real& y) {
    const auto& g=y.poly();
    int n=g.degree(), m=-1;
    for (const auto& a:p) m=std::max(m,a.degree());
    for (;m>=n;--m) {
        std::vector<BigInt> c(m-n);
        c.insert(c.end(),g.terms().begin(),g.terms().end());
        Poly f(std::move(c));
        for (auto& a:p) a=a*g[n]-f*a[m];
    }
    BigInt d;
    for (const auto& a:p) for (const auto& z:a.terms()) {
        d=gcd(z,d);
        if (d.bits()==1) return;
    }
    if (d.sign()) for (auto& a:p) a=part_exact(a,d);
}
int count(int i) { return (i&1)+((i>>1)&1)+((i>>2)&1); }
Row fill_in(const std::vector<Shape>& p,const Row& u,const Real& y) {
    int n=0;
    for (const auto& a:p) for (int i=0;i<8;i++)
        if (a.c[i].degree()>=0) n=std::max(n,a.c[i].degree()+count(i));
    Row power{1},d{1};
    for (int i=0;i<n;++i) {
        power.push_back(power.back()*u[0]);
        d.push_back(d.back()*u[1]);
    }
    Row r;
    for (const auto& a:p) {
        Poly sum;
        for (int i=0;i<8;i++) if (a.c[i].degree()>=0) {
            Poly z;
            for (int j=0;j<=a.c[i].degree();++j)
                z=z+power[j]*d[n-j-count(i)]*a.c[i][j];
            for (int j=0;j<3;j++) if (i&(1<<j)) z=z*u[2+j];
            sum=sum+z;
        }
        r.push_back(std::move(sum));
    }
    reduce(r,y);
    return r;
}
Row lift(const Row& row,const algebra::Extension& v) {
    std::vector<Shape> p;
    for (const auto& f:row) p.emplace_back(f);
    return fill_in(p,{v.t,v.d},v.y);
}

// If the value of the parameter itself separates the root signs, the norm sequence gives a rational
// reconstruction. The degree at an ordinary azimuth then stays at most 16, without the matrix of an extra
// extension.
std::optional<Point> reconstruct(const Field& k,const Real& y,
                                std::vector<Shape> p,Shape q) {
    p.resize(4);
    p.push_back(std::move(q));
    for (int j=1;j<k.n;j*=2) {
        auto h=p.back();
        for (int m=k.n/2;m>j;m/=2) h=k.norm(h,m);
        auto w=-h.c[0],d=h.c[j];
        if (!sign(d,y)) return {};
        Row row;
        for (const auto& a:p) for (int i=0;i<k.n;i+=2*j)
            row.push_back(a.c[i]*d+a.c[i+j]*w);
        reduce(row,y);
        auto it=row.begin();
        for (auto& a:p) for (int i=0;i<k.n;i+=2*j) {
            a.c[i]=std::move(*it++);
            a.c[i+j]=Poly{};
        }
    }
    return Point(y,{p[0].c[0],p[1].c[0],p[2].c[0]},p[3].c[0]);
}
BigInt substitute(const Poly& p,const Fraction& q,int degree) {
    BigInt y=p[degree],d=1;
    for (int i=degree-1;i>=0;--i) {
        d=d*q.n;
        y=y*q.t+d*p[i];
    }
    return y;
}
std::optional<Point> via_height(const Radius& s,const Solution& a) {
    const auto& k=s.k;
    const auto& t=s.t.low();
    const auto& f=s.f;
    std::vector<Shape> p(4);
    Shape q;
    auto x=Poly::x();
    for (int i=0;i<k.n;++i) {
        q.c[i]=substitute(f.C.c[i],t,4)+x*substitute(f.B.c[i],t,4)+x*x*substitute(f.A.c[i],t,4);
        p[3].c[i]=substitute(k.H.c[i],t,2);
        for (int j=0;j<3;++j) p[j].c[i]=substitute(k.O[j].c[i],t,2)+x*substitute(k.V[j].c[i],t,2);
    }
    auto h=q;
    for (int j=k.n/2;j;j/=2) h=k.norm(h,j);
    for (const auto& y:isolate(h.c[0])) {
        if (s.cmp(a,number(y.low()))>=0 && s.cmp(a,number(y.high()))<=0)
            return reconstruct(k,y,p,q);
    }
    throw std::logic_error("no matching height");
}
Point Radius::point(const Solution& a,bool parameter) const {
    if (t.exact_rational() && k.n>=4 && a.branch && !parameter) {
        if (auto v=via_height(*this,a)) return *v;
    }
    std::vector<Shape> p(8);
    for (int i=0;i<3;i++) {
        p[i]=k.mul(k.O[i],a.denominator)+k.mul(k.V[i],a.numerator);
        p[4+i]=k.V[i]*a.branch;
    }
    p[3]=k.mul(k.H,a.denominator);
    if (parameter) {
        p[0]=a.numerator; p[3]=a.denominator; p[4]=Shape(a.branch);
        p[1]=p[2]=p[5]=p[6]=Shape{};
    }
    if (a.branch) p[7]=f.D;
    p.emplace_back(1);
    Real y=t;
    Row u{Poly::x(),1,0,0,0};
    if (t.exact_rational()) {
        u[0]=t.low().t;
        u[1]=t.low().n;
        y=0;
    }
    int needed=0;
    for (const auto& q:p) for (int j=1;j<k.n;j++) if (q.c[j].degree()>=0) needed|=j;
    std::vector<Shape> relations;
    if (needed && !t.exact_rational()) {
        auto append=[&](const Shape& q) {
            if (!q.zero() && !sense(q)) relations.push_back(q);
        };
        append(k.f.A); append(k.f.B); append(k.f.C); append(k.f.A+k.f.B+k.f.C); append(k.f.D);
        for (const auto& g:k.bounds) {
            append(g.b);
            append(k.mul(k.f.A,k.kw(g.c))-k.mul(k.f.B,k.mul(g.b,g.c))
                 +k.mul(k.f.C,k.kw(g.b)));
        }
        if (!a.branch)
            for (const auto& q:relations) if (auto v=reconstruct(k,y,p,q)) return *v;
    }
    for (int i=0;(1<<i)<k.n;++i) {
        int j=1<<i;
        if (!(needed&j)) continue;
        bool found=false;
        if (!t.exact_rational()) {
            for (auto q:relations) {
                for (int m=k.n/2;m>j;m/=2) q=k.norm(q,m);
                Shape b,c;
                Field::split(q,j,b,c);
                bool can=true;
                for (int m=0;m<j;++m)
                    if ((m&~needed) && (b.c[m].degree()>=0 || c.c[m].degree()>=0)) can=false;
                if (!can || !sense(c)) continue;
                auto z=fill_in({b,c},u,y);
                auto w=-u[1]*z[0];
                for (auto& e:u) e=e*z[1];
                u[i+2]=w;
                found=true;
                break;
            }
        }
        if (!found) {
            auto v=extend(y,k.Z[j]);
            y=v.y;
            u=lift(u,v);
            u[i+2]=u[1]*v.w;
            for (int m=0;m<5;++m) if (m!=i+2) u[m]=u[m]*v.d;
        }
        reduce(u,y);
    }
    auto row=fill_in(p,u,y);
    if (a.branch) {
        auto v=extend(y,row[7]*row[8]);
        int s=sign(row[8],y);
        for (int i=0;i<4;i++) row[i]=row[i]*row[8];
        row.resize(7);
        reduce(row,y);
        y=v.y;
        row=lift(row,v);
        for (int i=0;i<3;i++)
            row[i]=row[i]*v.d+row[i+4]*v.w*s;
        row[3]=row[3]*v.d;
        row.resize(4);
        reduce(row,y);
    }
    return Point(y,{row[0],row[1],row[2]},row[3]);
}

struct Transition {
    Real t;
    std::shared_ptr<Chart> chart;
    int ordinal;
    int left=1;
    std::vector<std::pair<int,std::size_t>> connections;
    std::size_t ending(int branch,bool from_left) const {
        int s=from_left ? left*branch : branch;
        for (auto [direction,id]:connections) if (!direction || direction==s) return id;
        throw std::logic_error("missing end point on the cone");
    }
};

struct Builder {
    Slice out;
    std::optional<std::size_t> top;
    std::vector<Transition> column;

    void fill(Transition& o) {
        auto k=o.chart;
        Radius s(*k,o.t);
        o.left=(s.ordering%2 ? -1 : 1);
        struct NodeInfo { Solution a; std::size_t id; };
        std::vector<NodeInfo> points;
        auto input=[&](const Solution& a,bool root) {
            bool edge=false,apex=false;
            if (!s.inner(a,edge,apex)) return;
            int r=s.direction(a);
            bool rotate=root && !r && !s.f.D.zero();
            bool singular=apex || (root && s.ordering) || (rotate && !s.sense(derived(s.f.D)));
            auto it=std::lower_bound(points.begin(),points.end(),a,
                [&](const NodeInfo& p,const Solution& b){ return s.cmp(p.a,b)<0; });
            std::size_t id;
            if (it!=points.end() && !s.cmp(it->a,a)) id=it->id;
            else {
                if (apex && top) id=*top;
                else {
                    id=out.knots.size();
                    auto t=o.t;
                    EndPoint p([k,t,a]{ Radius v(*k,t); return v.point(v.shorter(a)); },
                               [k,t,a](int bits){ return Radius(*k,t).range(a,bits); });
                    out.knots.push_back({std::move(p),singular,rotate,edge});
                    if (apex) top=id;
                }
                points.insert(it,{a,id});
            }
            if (root) o.connections.push_back({r,id});
        };
        for (auto& a:s.solutions) input(a,true);
        if (!s.ordering) return;
        input(number(0),false);
        input(number(1),false);
        for (const auto& g:k->bounds) if (s.sense(g.b)) input({-g.c,g.b},false);
        for (std::size_t i=1;i<points.size();++i) {
            auto lambda=[&](const NodeInfo& p) {
                return coordinate(s.point(s.shorter(p.a),true),0);
            };
            const auto t=o.t;
            auto lo=lambda(points[i-1]), hi=lambda(points[i]);
            auto m=between(lo,hi);
            int sense=s.sense(s.f.A*(m.t*m.t)+s.f.B*(m.t*m.n)+s.f.C*(m.n*m.n));
            auto sample_point=[k,t,lo,hi](const Fraction& q) {
                if (compare(Real(q),lo)<=0 || compare(Real(q),hi)>=0)
                    throw std::out_of_range("outside the ruling");
                return Radius(*k,t).point(number(q));
            };
            out.arcs.push_back({points[i-1].id,points[i].id,lo,hi,sample_point,
                                 o.ordinal,2,sense,{},k->base,{},s.ordering>1});
        }
    }
    void add_arcs(const Transition& l,const Transition& r) {
        auto k=l.chart;
        auto lo=l.t, hi=r.chart==k ? r.t : Real(1);
        Radius s(*k,between(lo,hi));
        for (const auto& a:s.solutions) {
            bool edge=false,apex=false;
            if (!s.inner(a,edge,apex) || apex) continue;
            int branch=s.direction(a);
            auto sample_point=[k,lo,hi,branch](const Fraction& q) {
                if (compare(Real(q),lo)<=0 || compare(Real(q),hi)>=0)
                    throw std::out_of_range("outside the cone arc");
                Radius v(*k,q);
                for (const auto& w:v.solutions) if (v.direction(w)==branch) return v.point(w);
                throw std::logic_error("branch not found again");
            };
            auto height=[k,branch](const Series& t) { return k->height(t,branch); };
            out.arcs.push_back({l.ending(branch,false),r.ending(branch,true),lo,hi,sample_point,l.ordinal,
                                 branch,branch ? -branch : 1,height,k->base,{},!branch});
        }
    }
    // Coincident implicit cones. The common height range is empty, one parallel circle (or apex) or a strip.
    bool together(Chart& k) {
        if (!k.f.zero()) return false;
        auto bounds=k.bounds;
        bounds.push_back({k.H,{}});
        bounds.push_back({-k.H,k.H});
        const Linear* slice=nullptr;
        for (const auto& g:bounds) {
            int d=k.sense(g.b,0);
            if (!d) continue;
            bool good=true;
            for (const auto& h:bounds)
                if (k.sense(k.mul(h.c,g.b)-k.mul(h.b,g.c),0)*d<0) good=false;
            if (!good) continue;
            if (slice && k.sense(k.mul(slice->c,g.b)-k.mul(slice->b,g.c),0)) {
                out.type=Type::together;
                return true;
            }
            slice=&g;
        }
        if (!slice) { out.type=Type::empty; return true; }
        // The surfaces have the same tangent space everywhere. Keep the multiplicity visible on the common end
        // circle.
        k.f={k.kw(slice->b),k.mul(slice->b,slice->c)*2,k.kw(slice->c),{}};
        k.f.fill(k);
        return false;
    }
    Slice build(const Cone& a,const Partner& b) {
        auto n=short_len(three(a.axis)), u=transverse(n);
        bool coax=true;
        for (int i=0;i<4;i++) {
            auto k=std::make_shared<Chart>(a,b,u);
            if (together(*k)) return out;
            // The scale H depends only on 1+t². A rotationally symmetric section has the same solutions in λ
            // everywhere.
            for (const auto* v:{&k->f.A,&k->f.B,&k->f.C}) {
                for (const auto& p:v->c) if (p.degree()>=0) {
                    auto y=1+Poly::x()*Poly::x();
                    auto test=p[0]*(p.degree()==4 ? y*y : y);
                    if ((p-test).degree()>=0) coax=false;
                }
            }
            for (const auto& t:k->clip()) {
                column.push_back({t,k,i,1,{}});
                fill(column.back());
            }
            u=short_len(cross(n,u));
        }
        for (std::size_t i=0;i<column.size();i++) add_arcs(column[i],column[(i+1)%column.size()]);
        connect(out);
        if (out.knots.empty()) out.type=Type::empty;
        else if (out.arcs.empty()) out.type=out.knots.size()==1 ? Type::touch_point : Type::touch_points;
        else if (coax && !top) {
            if (out.pieces.size()==1) out.type=out.arcs.front().branch ? Type::circle : Type::tangent_circle;
            if (out.pieces.size()==2) out.type=Type::two_circles;
        }
        if (out.type==Type::general) {
            std::vector<std::size_t> degree(out.knots.size());
            bool touch=false;
            for (const auto& arc:out.arcs) {
                ++degree[arc.from]; ++degree[arc.until];
                touch|=arc.tangential;
            }
            auto knots=std::count_if(degree.begin(),degree.end(),[](auto n0){ return n0>2; });
            if (knots==1) out.type=Type::node;
            else if (knots==2) out.type=Type::two_knots;
            else if (touch) out.type=Type::touch_case;
            else if (std::all_of(degree.begin(),degree.end(),[](auto n0){ return n0==2; }) &&
                     std::all_of(out.pieces.begin(),out.pieces.end(),[](const Piece& s){ return s.closed; })) {
                if (out.pieces.size()==1) out.type=Type::one_loop;
                if (out.pieces.size()==2) out.type=Type::two_loops;
            }
        }
        return std::move(out);
    }
};
} // namespace

Slice cut(const Cone& a,const Partner& b) {
    validation(a);
    auto with_torus=[&](const Torus& t) {
        auto s=cut(t,a);
        for (auto& arc:s.arcs) if (!arc.tangential) arc.orientation=-arc.orientation;
        connect(s);
        return s;
    };
    if (const auto* t=std::get_if<Torus>(&b)) return with_torus(*t);
    if (const auto* k=std::get_if<Cone>(&b)) validation(*k);
    if (const auto* d=std::get_if<Surface>(&b); d && d->kind==Kind::torus)
        return with_torus(Torus{d->p,d->axis,d->R,d->r});
    if (empty(a,b)) return {Type::empty,{},{},{}};
    return Builder{}.build(a,b);
}

Category category(const Cone& a,const Partner& b) {
    validation(a);
    if (const auto* t=std::get_if<Torus>(&b)) return category(*t,a);
    if (const auto* k=std::get_if<Cone>(&b)) validation(*k);
    if (const auto* d=std::get_if<Surface>(&b); d && d->kind==Kind::torus)
        return category(Torus{d->p,d->axis,d->R,d->r},a);
    if (empty(a,b)) return {Type::empty,true};
    return {Builder{}.build(a,b).type,false};
}
} // namespace revolution
