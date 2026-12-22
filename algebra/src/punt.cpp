// Exact algebraic points: coordinates as rational functions of an isolated root, and their signs.
#include "telprofiel.h"
#include "punt.h"
#include "../../frans/src/filtercontrole.h"
#include "filter.h"
#include <optional>

namespace algebra {
namespace {
using namespace filter;
thread_local Step step;
struct Bound { Fraction l,h; };
struct Cell { BigInt l,h,n; };
using Trio = std::array<Bound,3>;

// Horner with a common denominator at both ends.
Cell evaluate(const Poly& f,const Cell& t) {
    Cell a{f[f.degree()],f[f.degree()],1};
    for (int j=f.degree()-1;j>=0;--j) {
        auto lo=a.l*t.l, hi=lo;
        for (auto& v:{a.h*t.l,a.l*t.h,a.h*t.h}) {
            if (compare(v,lo)<0) lo=v;
            if (compare(v,hi)>0) hi=v;
        }
        a.n=a.n*t.n;
        auto extra=f[j]*a.n;
        a.l=lo+extra;
        a.h=hi+extra;
    }
    return a;
}
Bound quotient(Cell a, Cell b) {
    if (b.l.sign()<0) {
        b={-b.h,-b.l,b.n};
        a={-a.h,-a.l,a.n};
    }
    return {{a.l*b.n,a.n*(a.l.sign()<0? b.l:b.h)},
            {a.h*b.n,a.n*(a.h.sign()<0? b.h:b.l)}};
}
Interval window(const Fraction& l,const Fraction& h) {
    return {down(l.value()),op(h.value())};
}
Interval estimate(const Poly& f,Interval t) {
    Interval y(f[f.degree()]);
    for (int j=f.degree()-1;j>=0;--j) y=y*t+Interval(f[j]);
    return y;
}
}

struct PointData {
    Real t;
    std::array<Poly,3> xyz;
    Poly d;
    std::shared_ptr<const Definition> source;
    mutable std::optional<std::array<Interval,3>> fast;
    mutable std::optional<std::array<DD,3>> fine;
    mutable std::array<std::optional<Real>,3> exact;

    Trio bounds(int bits) const {
        for (;;) {
            t.refine(bits);
            const auto& l=t.low();
            const auto& h=t.high();
            Cell v{l.t*h.n,h.t*l.n,l.n*h.n};
            if (!compare(l.n,h.n)) v={l.t,h.t,l.n};
            auto b=evaluate(d,v);
            if (b.l.sign()*b.h.sign()>0)
                return {quotient(evaluate(xyz[0],v),b),quotient(evaluate(xyz[1],v),b),
                        quotient(evaluate(xyz[2],v),b)};
            bits*=2;
        }
    }
    const std::array<Interval,3>& is_double() const {
        if (!fast) {
            t.refine(64);
            auto b=t.approximation();
            Interval ven(down(b.first),op(b.second));
            auto divisor=estimate(d,ven);
            if (divisor.sign()) {
                Interval inv(down(1/divisor.h),op(1/divisor.l));
                std::array<Interval,3> a{estimate(xyz[0],ven)*inv,
                                         estimate(xyz[1],ven)*inv,estimate(xyz[2],ven)*inv};
                bool narrow=true;
                for (auto v:a) {
                    if (!(v.h-v.l <= 1e-12*(1+std::abs(v.l))) || !std::isfinite(v.l)) narrow=false;
                }
                // The width only steers the choice of computation path.
                // No sign decision uses this bound.
                if (narrow) { fast=a; return *fast; }
            }
            auto a=bounds(64);
            fast=std::array<Interval,3>{window(a[0].l,a[0].h),window(a[1].l,a[1].h),
                                        window(a[2].l,a[2].h)};
        }
        return *fast;
    }
    const std::array<DD,3>& dd() const {
        if (!fine) {
            auto a=bounds(128);
            fine=std::array<DD,3>{DD(a[0].l,a[0].h),DD(a[1].l,a[1].h),DD(a[2].l,a[2].h)};
        }
        return *fine;
    }
    const Real& axis(int i) const {
        auto& number=exact.at(i);
        if (!number) {
            const auto& p=xyz.at(i);
            if (t.exact_rational() || (p.degree()<=0 && d.degree()==0)) {
                number=Real(bounds(0)[i].l);
            } else if (p.degree()==1 && !p[0].sign() && d.degree()==0 && !compare(p[1],d[0])) {
                number=t;
            } else {
                // Eliminate t from f(t)=0 and p(t)-X*d(t)=0.
                auto f=part_exact(t.poly(),gcd(t.poly(),d));
                std::vector<Poly> a,b;
                for (auto& c:f.terms()) a.emplace_back(c);
                for (int j=0;j<=(std::max)(d.degree(),p.degree());++j)
                    b.push_back(Poly(p[j])-Poly::x()*d[j]);
                const int s=sign(d,t);
                auto rel=[&](const Fraction& q) { return s*sign(p*q.n-d*q.t,t); };
                for (auto& y:isolate(resultant(a,b))) {
                    if (rel(y.low())>=0 && rel(y.high())<=0) {
                        number=y;
                        break;
                    }
                }
                if (!number) throw std::logic_error("missing coordinate");
            }
        }
        return *number;
    }
};

Point::Point(Real t,std::array<Poly,3> xyz,Poly d,std::shared_ptr<const Definition> source) {
    if (!sign(d,t)) throw std::invalid_argument("point at infinity");
    g_=std::make_shared<PointData>(PointData{std::move(t),std::move(xyz),std::move(d),
                                                   std::move(source),{},{},{}});
}
Point::Point(Vector p):Point(0,{p[0],p[1],p[2]}) {
    g_->fast=std::array<Interval,3>{Interval(p[0]),Interval(p[1]),Interval(p[2])};
}
const Real& Point::parameter() const { return g_->t; }
const Definition* Point::definition() const { return g_->source.get(); }
std::array<double,2> Point::bounds(int i) const {
    const auto& a=g_->is_double().at(i);
    return {a.l,a.h};
}
Real coordinate(const Point& p,int i) { return p.g_->axis(i); }
std::array<std::array<Fraction,2>,3> Point::enclose(int bits) const {
    if (bits<0) throw std::invalid_argument("negative precision");
    const Fraction size(1,BigInt(1).shift(bits));
    for (int n=bits+8;; n*=2) {
        auto b=g_->bounds(n);
        std::array<std::array<Fraction,2>,3> out;
        bool good=true;
        for (int i=0;i<3;++i) {
            if (compare(b[i].h-b[i].l,size)>0) good=false;
            out[i]={b[i].l,b[i].h};
        }
        if (good) return out;
    }
}
Step last_step() noexcept { return step; }

int sign_exact(const Surface& d,const Point& p) {
    step=Step::exact;
    auto& a=*p.g_;
    auto f=implicit(d,a.xyz,a.d);
    return sign(f,a.t)*(d.kind==Kind::plane ? sign(a.d,a.t):1);
}
namespace {
frans::kernel::Decision side(const Surface& d,const std::array<Interval,3>& point) {
    double x[3],p[3],n[3],error=0;
    bool grid=true;
    for (int j=0;j<3;++j) {
        const auto& a=point[j];
        if (!(a.l<=a.h)) return {2,false};
        x[j]=a.l;
        p[j]=double(d.p[j]);
        n[j]=double(d.axis[j]);
        if (a.l!=a.h) error=(std::max)(error,op(a.h-a.l));
        grid &= a.l==a.h && a.l==std::trunc(a.l);
    }
    namespace k=frans::kernel;
    switch (d.kind) {
        case Kind::plane: return k::plane(x,1,n,d.d.approximation(),error,grid,0);
        case Kind::sphere: return k::sphere(x,p,double(d.r),error,grid);
        case Kind::cylinder: return k::cylinder(x,p,n,double(d.r),error,grid);
        case Kind::cone: return k::cone(x,p,n,d.tan2.t.approximation(),d.tan2.n.approximation(),error,grid);
        default: return {2,false};
    }
}
int query(const Surface& d,const Point& p,const PointData& a,bool only_zero) {
    step=Step::is_double;
    const auto& x=a.is_double();
    auto fast=side(d,x);
    if (fast.sign!=2) {
        WK_EXACT(fast.sign,sign_exact(d,p));
        step=Step::is_double;
        if (fast.integer) WK_COUNT(surface,integer_double); else WK_COUNT(surface,semi);
        return fast.sign;
    }
    if (int s=implicit(d,x,Interval(1)).sign()) { WK_COUNT(surface,is_double); return s; }
    if (only_zero) {
        // In the edge test the node usually lies exactly on the surface.
        // DD proves no zero. The constructor proved d(t) != 0, so for a
        // plane too the zero test on the numerator suffices.
        step=Step::exact;
        WK_COUNT(surface,integer);
        return sign(implicit(d,a.xyz,a.d),a.t);
    }
    step=Step::double_double;
    if (int s=implicit(d,a.dd(),DD(1)).sign()) { WK_COUNT(surface,interval); return s; }
    WK_COUNT(surface,integer);
    return sign_exact(d,p);
}
}
int sign(const Surface& d,const Point& p) { return query(d,p,*p.g_,false); }
bool on_surface(const Surface& d,const Point& p) { return !query(d,p,*p.g_,true); }
bool equal(const Point& a,const Point& b) {
    step=Step::is_double;
    for (int i=0;i<3;++i)
        if ((a.g_->is_double()[i]-b.g_->is_double()[i]).sign()) return false;
    step=Step::double_double;
    for (int i=0;i<3;++i)
        if ((a.g_->dd()[i]-b.g_->dd()[i]).sign()) return false;
    step=Step::exact;
    if (a.g_==b.g_) return true;
    if (!compare(a.g_->t,b.g_->t)) {
        for (int i=0;i<3;++i)
            if (sign(a.g_->xyz[i]*b.g_->d-b.g_->xyz[i]*a.g_->d,a.g_->t)) return false;
        return true;
    }
    for (int i=0;i<3;++i) if (compare(a.g_->axis(i),b.g_->axis(i))) return false;
    return true;
}
int along(const Point& a,const Point& b,int i) {
    step=Step::is_double;
    if (int s=(a.g_->is_double().at(i)-b.g_->is_double().at(i)).sign()) return s;
    step=Step::double_double;
    if (int s=(a.g_->dd()[i]-b.g_->dd()[i]).sign()) return s;
    step=Step::exact;
    if (a.g_==b.g_) return 0;
    if (!compare(a.g_->t,b.g_->t))
        return sign(a.g_->xyz[i]*b.g_->d-b.g_->xyz[i]*a.g_->d,a.g_->t)
             * sign(a.g_->d,a.g_->t)*sign(b.g_->d,b.g_->t);
    return compare(a.g_->axis(i),b.g_->axis(i));
}
int order(const Real& a,const Real& b) {
    step=Step::is_double;
    auto l=a.approximation(), r=b.approximation();
    if (op(l.second)<down(r.first)) return -1;
    if (op(r.second)<down(l.first)) return 1;
    step=Step::double_double;
    a.refine(110);
    b.refine(110);
    if (int s=(DD(a.low(),a.high())-DD(b.low(),b.high())).sign()) return s;
    step=Step::exact;
    return compare(a,b);
}
} // namespace algebra
