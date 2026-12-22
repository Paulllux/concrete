// Intersection curves of two natural quadrics, following Miller's geometric classification.
#include "miller.h"
#include "ruimte.h"
#include <algorithm>
#include <stdexcept>

namespace algebra {
namespace {

using Z3 = std::array<BigInt,3>;
using P3 = std::array<Poly,3>;

Z3 integer(const Vector& v) { return {v[0],v[1],v[2]}; }
Z3 difference(const Z3& u, const Z3& v) { return {u[0]-v[0],u[1]-v[1],u[2]-v[2]}; }
BigInt in(const Z3& u, const Z3& v) { return u[0]*v[0]+u[1]*v[1]+u[2]*v[2]; }
Z3 cross(const Z3& u, const Z3& v) {
    return {u[1]*v[2]-u[2]*v[1],u[2]*v[0]-u[0]*v[2],u[0]*v[1]-u[1]*v[0]};
}
bool zero(const Z3& u) { return !u[0].sign() && !u[1].sign() && !u[2].sign(); }
Z3 short_len(const Z3& v) {
    const auto g = gcd(v[0],gcd(v[1],v[2]));
    return {v[0]/g,v[1]/g,v[2]/g};
}
Z3 perpendicular(const Z3& n) {
    if (!n[0].sign() && !n[1].sign()) return {1,0,0};
    return short_len({-n[1],n[0],0});
}

// p(t)+q(t) rho with rho²=T(t), rho positive. In a plane q is always zero.
struct Shape {
    Poly p,q;
    bool zero() const { return p.degree()<0 && q.degree()<0; }
};
Shape operator+(const Shape& a,const Shape& b) { return {a.p+b.p,a.q+b.q}; }
Shape operator-(const Shape& a,const Shape& b) { return {a.p-b.p,a.q-b.q}; }
Shape operator*(const Poly& p,const Shape& a) { return {p*a.p,p*a.q}; }
Shape mul(const Shape& a,const Shape& b,const Poly& T) {
    return {a.p*b.p+T*a.q*b.q,a.p*b.q+a.q*b.p};
}
int sense(const Shape& f,const Poly& T,const Real& t) {
    int a = sign(f.p,t), b = sign(f.q,t);
    if (!b || a==b) return a;
    if (!a) return b;
    return a*sign(f.p*f.p-T*f.q*f.q,t);
}
Poly norm(const Shape& f,const Poly& T) {
    if (f.q.degree()<0) return f.p;
    if (f.p.degree()<0) return f.q;
    return f.p*f.p-T*f.q*f.q;
}

struct Chart {
    // P(t,s)=(U(t)+s V(t))/H(t), H>0. The second surface gives A s²+B s+C=0.
    std::array<Shape,3> U,V;
    Poly H,T,projection;
    Shape A,B,C,D;

    void fill(const Surface& d, const Poly& factor) {
        const auto n = integer(d.axis);
        Shape u{},v{};
        for (int i=0;i<3;++i) {
            const auto x = U[i]-Shape{BigInt(d.p[i])*H,{}};
            u = u+n[i]*x;
            v = v+n[i]*V[i];
            A = A+mul(V[i],V[i],T);
            B = B+mul(x,V[i],T);
            C = C+mul(x,x,T);
        }
        if (d.kind==Kind::plane) {
            A = {};
            B = v;
            C = u-Shape{d.d*H,{}};
        } else {
            BigInt l(1),m(0);
            if (d.kind==Kind::cylinder) { l = in(n,n); m = 1; }
            if (d.kind==Kind::cone) { l = in(n,n)*d.tan2.n; m = d.tan2.t+d.tan2.n; }
            A = l*A-m*mul(v,v,T);
            B = Poly(2)*(l*B-m*mul(u,v,T));
            C = l*C-m*mul(u,u,T)-Shape{(l*d.r*d.r)*(H*H),{}};
            // Every term contains |u+t v|², also the products of two rhos.
            if (factor.degree()>0) {
                for (auto k : {&A,&B,&C}) {
                    k->p = part_exact(k->p,factor);
                    k->q = part_exact(k->q,factor);
                }
            }
        }
        D = mul(B,B,T)-Poly(4)*mul(A,C,T);
        // For a cylinder A has the factor Y, for a cone C. In both cases B has the form b Y + c rho with rho² =
        // l Y. Y is strictly positive. After cancelling, the norm has degree <= 4.
        if (factor.degree()>0) {
            D.p = part_exact(D.p,factor);
            D.q = part_exact(D.q,factor);
        }
    }

    std::vector<int> branches(const Real& t) const {
        if (!sense(A,T,t)) {
            if (int b = sense(B,T,t)) return {b};
            if (sense(C,T,t)) return {};
            return {2};
        }
        int d = sense(D,T,t);
        if (d>0) return {-1,1};
        if (d<0) return {};
        return {0};
    }
};

int preference(Kind s) {
    if (s==Kind::cylinder) return 0;
    if (s==Kind::cone) return 1;
    if (s==Kind::plane) return 2;
    if (s==Kind::sphere) return 3;
    throw std::invalid_argument("Miller needs natural quadrics");
}

} // namespace

struct MillerData {
    Surface a,b;
    MillerType type = MillerType::general;
    std::vector<Chart> charts;
    bool round;
    std::shared_ptr<const Definition> source;

    MillerData(Surface x,Surface y) : a(std::move(x)), b(std::move(y)) {
        if (preference(a.kind)>preference(b.kind)) std::swap(a,b);
        // The smallest radius limits the number of turning points.
        if (b.kind==Kind::cylinder && a.r>b.r) std::swap(a,b);
        source = std::make_shared<Definition>(Definition{{a,b},{}});
        round = a.kind==Kind::cylinder || a.kind==Kind::cone;
        if (round) circuit();
        else planar_chart();
    }

    void planar_chart() {
        const auto p = integer(a.p), q = integer(b.p);
        auto n = integer(a.axis);
        auto d = a.d;
        if (a.kind==Kind::sphere) {
            // The difference of the two spheres gives the radical plane.
            n = difference(q,p);
            if (zero(n)) {
                type = a.r==b.r ? MillerType::together : MillerType::empty;
                return;
            }
            for (auto& i:n) i = 2*i;
            d = in(q,q)-in(p,p)+BigInt(a.r)*a.r-BigInt(b.r)*b.r;
        }
        auto h = in(n,n);
        auto e = d-in(q,n);
        auto u = perpendicular(n);
        if (b.kind==Kind::plane) {
            auto m = integer(b.axis);
            u = cross(n,m);
            if (zero(u)) {
                type = compare(d*in(n,m),b.d*h) ? MillerType::empty : MillerType::together;
                return;
            }
            u = short_len(u);
            type = MillerType::straight_line;
        } else {
            type = MillerType::circle_face;
            if (compare(e*e,h*b.r*b.r)>0) { type = MillerType::empty; return; }
        }
        auto v = short_len(cross(n,u));
        Chart k;
        k.H = h;
        for (int i=0;i<3;++i) {
            k.U[i].p = (q[i]*h+n[i]*e)+(h*u[i])*Poly::x();
            k.V[i].p = h*v[i];
        }
        k.fill(b,1);
        charts.push_back(std::move(k));
    }

    void circuit() {
        const bool cyl = a.kind==Kind::cylinder;
        const auto p = integer(a.p), q = integer(b.p);
        const auto n = short_len(integer(a.axis)), m = integer(b.axis);
        const auto axis_normal = cross(n,m), difference_points = difference(p,q);
        const bool parallel = zero(axis_normal);
        const bool coaxial = parallel && zero(cross(n,difference_points));
        if (b.kind==Kind::plane) type = MillerType::planar_slice;
        else if (b.kind==Kind::cylinder && parallel) {
            type = MillerType::parallel_cylinders;
            if (coaxial) {
                type = a.r==b.r ? MillerType::together : MillerType::empty;
                return;
            }
        } else if (b.kind==Kind::cylinder && a.r==b.r && !in(difference_points,axis_normal).sign()) {
            type = MillerType::two_ellipses;
        } else if (!cyl && b.kind==Kind::cone && zero(difference_points)) {
            if (parallel && !compare(a.tan2,b.tan2)) { type = MillerType::together; return; }
            type = MillerType::common_top;
        } else if (coaxial) type = MillerType::revolution;

        Z3 u = perpendicular(n), v = short_len(cross(n,u));
        const BigInt l = cyl ? BigInt(a.r)*a.r : in(n,n)*a.tan2.t*a.tan2.n;
        for (int j=0;j<4;++j) {
            Chart k;
            const auto Y = Poly(in(u,u))+in(v,v)*(Poly::x()*Poly::x());
            k.T = l*Y;
            k.H = cyl ? Y : a.tan2.n*Y;
            for (int i=0;i<3;++i) {
                Poly w = u[i]+v[i]*Poly::x();
                k.U[i].p = p[i]*k.H;
                k.V[i].p = n[i]*k.H;
                (cyl ? k.U[i] : k.V[i]).q = w;
                if (type==MillerType::two_ellipses) k.projection = k.projection+m[i]*w;
            }
            k.fill(b,Y);
            charts.push_back(std::move(k));
            // The end of this chart is the start of the next.
            std::swap(u,v);
            for (auto& z:v) z = -z;
        }
    }

    const Chart& choose(int i,const Real& t) const {
        if (i<0 || i>=int(charts.size()) ||
            (round && (compare(t,Real(-1))<0 || compare(t,Real(1))>0)))
            throw std::out_of_range("outside the Miller chart");
        return charts[i];
    }
};

Miller::Miller(Surface a, Surface b)
    : data_(std::make_shared<MillerData>(std::move(a),std::move(b))) {}
MillerType Miller::type() const { return data_->type; }
const Surface& Miller::first() const { return data_->a; }
const Surface& Miller::second() const { return data_->b; }
int Miller::charts() const { return int(data_->charts.size()); }

std::optional<Point> Miller::top() const {
    if (charts() && first().kind==Kind::cone && data_->charts[0].C.zero())
        return Point(Real(0),{first().p[0],first().p[1],first().p[2]},1,data_->source);
    return std::nullopt;
}

std::vector<int> Miller::branches(int i,const Real& t) const {
    if (!charts()) return {};
    return data_->choose(i,t).branches(t);
}

std::vector<Critical> Miller::critical() const {
    std::vector<Critical> out;
    for (int i=0;i<charts();++i) {
        const auto& k = data_->charts[i];
        std::vector<Real> list;
        auto locate = [&](const Shape& f) {
            if (f.zero()) return;
            for (const auto& t:isolate(norm(f,k.T))) {
                if (data_->round && (compare(t,Real(-1))<0 || compare(t,Real(1))>=0)) continue;
                // After normalizing, the negative root can give spurious solutions.
                if (sense(f,k.T,t)) continue;
                auto it = std::lower_bound(list.begin(),list.end(),t,
                    [](const Real& a,const Real& b){ return compare(a,b)<0; });
                if (it==list.end() || compare(*it,t)) list.insert(it,t);
            }
        };
        if (!k.A.zero()) { locate(k.A); locate(k.D); }
        else if (!k.B.zero()) locate(k.B);
        else locate(k.C);
        for (const auto& t:list) {
            bool a = sense(k.A,k.T,t)!=0;
            bool line = !a && !sense(k.B,k.T,t) && !sense(k.C,k.T,t);
            out.push_back({i,t,a && !sense(k.D,k.T,t),!a && (!k.A.zero() || !k.B.zero()),line});
        }
    }
    return out;
}

std::vector<MillerArc> Miller::arcs() const {
    const auto is_critical = critical();
    std::vector<MillerArc> out;
    for (int i=0;i<charts();++i) {
        std::optional<Real> left;
        if (data_->round) left.emplace(-1);
        auto add = [&](std::optional<Real> right) {
            Fraction middle;
            if (left && right) {
                if (!compare(*left,*right)) return;
                while (compare(left->high(),right->low())>=0) {
                    left->refine();
                    right->refine();
                }
                middle = (left->high()+right->low())/2;
            } else if (left) middle = left->high()+1;
            else if (right) middle = right->low()-1;
            const auto& k = data_->charts[i];
            const Real t(middle);
            for (int branch:k.branches(t)) {
                // The root s=0 is then the same point for every t.
                if (first().kind==Kind::cone && k.C.zero() && branch==sense(k.B,k.T,t)) continue;
                out.push_back({i,branch,left,right});
            }
            left = std::move(right);
        };
        for (const auto& point:is_critical) if (point.chart==i) add(point.t);
        add(data_->round ? std::optional<Real>(1) : std::nullopt);
    }
    return out;
}

namespace {

Extension base(const Chart& k,const Real& t) {
    if (t.exact_rational()) {
        const auto& a = t.low();
        const auto r = k.T[0]*a.n*a.n+k.T[2]*a.t*a.t;
        auto w = r.root_floor();
        if (!compare(w*w,r)) return {0,a.t,w,a.n};
        const auto x = Poly::x();
        return {isolate(x*x-r).back(),a.t,x,a.n};
    }
    if (k.T.degree()<0) return {t,Poly::x(),0,1};
    // At a critical parameter rho is often already a fraction in t.
    for (auto v:{&k.A,&k.B,&k.C,&k.D}) {
        if (sign(v->q,t) && !sense(*v,k.T,t))
            return {t,Poly::x()*v->q,-v->p,v->q};
    }
    return extend(t,k.T);
}

// At rational samples y is zero or the positive root of an integer m. In the second case one explicit quartic
// suffices for w=√(a+b y).
Extension second(const Real& y,const Poly& rad) {
    const auto& p = y.poly();
    const auto x = Poly::x();
    if (rad.degree()==0 && y.exact_rational()) {
        auto w = rad[0].root_floor();
        if (!compare(w*w,rad[0])) return {y,x,w,1};
        const auto& t = y.low();
        return {isolate(x*x-rad).back(),t.t,x*t.n,t.n};
    }
    if (p.degree()!=2 || p[1].sign() || compare(p[2],1) || sign(x,y)<=0)
        return extend(y,rad);
    auto m = -p[0], a = rad[0]+m*rad[2], b = rad[1];
    if (b.sign()) {
        auto z = x*x-a;
        auto list = isolate(z*z-b*b*m);
        // b<0 gives the smaller of two positive roots.
        auto& w = list[list.size()-(b.sign()<0 ? 2 : 1)];
        return {w,z,x*b,b};
    }
    if (!compare(a,m)) return {y,x,x,1};
    auto w = a.root_floor();
    if (!compare(w*w,a)) return {y,x,w,1};
    // z=y+w is the largest root. Then y-w=(m-a)/z.
    auto z = x*x-m-a;
    return {isolate(z*z-BigInt(4)*m*a).back(),x*x+m-a,x*x+a-m,Poly(2)*x};
}

// Pseudo-remainders with the same positive scale for the whole row.
void shrink(std::vector<Poly>& row, const Poly& p) {
    int n = p.degree(), g = 0;
    for (const auto& a:row) g = std::max(g,a.degree());
    for (;g>=n;--g) {
        std::vector<BigInt> shifted(g-n);
        shifted.insert(shifted.end(),p.terms().begin(),p.terms().end());
        Poly q(std::move(shifted));
        for (auto& f:row) f = p[n]*f-f[g]*q;
    }
    BigInt divisor;
    for (const auto& f:row) for (const auto& c:f.terms()) {
        divisor = gcd(divisor,c);
        if (divisor.bits()==1) return;
    }
    if (divisor.sign()) for (auto& f:row) f = part_exact(f,divisor);
}

// Substitute t and rho as rational functions of the same algebraic number. An even common degree also preserves
// the sign of 2As+B.
std::vector<Poly> substitute(const std::vector<Shape>& shapes, const Extension& u) {
    int n = 0;
    for (const auto& z:shapes) n = std::max({n,z.p.degree(),1+z.q.degree()});
    n += n%2;
    std::vector<Poly> power_t{1},power_d{1};
    for (int i=0;i<n;++i) {
        power_t.push_back(u.t*power_t.back());
        power_d.push_back(u.d*power_d.back());
    }
    std::vector<Poly> row;
    for (const auto& z:shapes) {
        Poly sum;
        for (int i=0;i<=z.p.degree();++i)
            sum = sum+z.p[i]*power_t[i]*power_d[n-i];
        for (int i=0;i<=z.q.degree();++i)
            sum = sum+z.q[i]*power_t[i]*power_d[n-i-1]*u.w;
        row.push_back(std::move(sum));
    }
    shrink(row,u.y.poly());
    return row;
}

// A whole ruling can have an algebraic t and an independent algebraic s. Use the basis y^i s^j with y the
// parameter in which t and rho are already expressed. Here w in the extension equals s.
Extension merge(const Real& y,const Real& s) {
    const auto x = Poly::x();
    if (s.exact_rational()) return {y,x*s.low().n,s.low().t,s.low().n};
    if (y.exact_rational()) return {s,y.low().t,x*y.low().n,y.low().n};
    if (!compare(y,s)) return {y,x,x,1};
    const auto& p = y.poly();
    const auto& q = s.poly();
    const int n = p.degree(), m = q.degree();
    detail::Space r{{},detail::lcm(p[n],q[m])};
    for (auto& a:r.m) a = detail::Matrix(n*m,detail::Row(n*m));
    for (int i=0;i<n;++i) for (int j=0;j<m;++j) {
        int k = i+n*j;
        if (i+1<n) r.m[0][k][k+1] = r.d;
        else for (int h=0;h<n;++h) r.m[0][k][h+n*j] = -p[h]*(r.d/p[n]);
        if (j+1<m) r.m[1][k][k+n] = r.d;
        else for (int h=0;h<m;++h) r.m[1][k][i+n*h] = -q[h]*(r.d/q[m]);
    }
    detail::Shape v;
    BigInt k = 1;
    while (!detail::convert(r,k,v)) k += 1;
    for (const auto& z:isolate(v.f)) {
        auto past = [&](const Poly& g,const Real& u) {
            return sign(g*u.low().n-v.d*u.low().t,z)>=0
                && sign(g*u.high().n-v.d*u.high().t,z)<=0;
        };
        if (past(v.p[0],y) && past(v.p[1],s)) return {z,v.p[0],v.p[1],v.d};
    }
    throw std::logic_error("no common parameter on the ruling");
}

Point make_point(const MillerData& pairing,const Chart& k,const Real& t,int branch,const Real& s) {
    auto u = base(k,t);
    auto line = substitute({k.U[0],k.U[1],k.U[2],k.V[0],k.V[1],k.V[2],{k.H,{}}},u);
    if (branch==2) {
        auto v = merge(u.y,s);
        auto p = substitute({{line[0],line[3]},{line[1],line[4]},{line[2],line[5]},{line[6],{}}},v);
        return Point(v.y,{p[0],p[1],p[2]},p[3],pairing.source);
    }
    Poly numerator, denominator, rad;
    int sign_w = 0;
    const auto c = substitute({k.A,k.B,k.C},u);
    if (!sign(c[0],u.y)) { numerator = -c[2]; denominator = c[1]; }
    else {
        numerator = -c[1];
        denominator = Poly(2)*c[0];
        if (branch) {
            rad = c[1]*c[1]-Poly(4)*c[0]*c[2];
            sign_w = branch;
            // For equal cylinders the sorted s values switch ellipse as soon as the radial projection changes
            // sign.
            if (pairing.type==MillerType::two_ellipses) sign_w *= sign(k.projection,t);
        }
    }
    std::vector<Shape> point;
    for (int i=0;i<3;++i)
        point.push_back({line[i]*denominator+line[i+3]*numerator,sign_w*line[i+3]});
    point.push_back({line[6]*denominator,{}});
    auto v = sign_w ? second(u.y,rad) : Extension{u.y,Poly::x(),0,1};
    auto p = substitute(point,v);
    return Point(v.y,{p[0],p[1],p[2]},p[3],pairing.source);
}

} // namespace

MillerPoint Miller::point(int chart, Real t, int branch, Real s) const {
    const auto& k = data_->choose(chart,t);
    auto values = k.branches(t);
    if (values.size()==1 && !values[0] && (branch==-1 || branch==1)) branch = 0;
    if (std::find(values.begin(),values.end(),branch)==values.end())
        throw std::invalid_argument("no point on the requested Miller branch");
    if (branch!=2 && sign(Poly::x(),s)) throw std::invalid_argument("s only on a whole ruling");
    auto p = make_point(*data_,k,t,branch,s);
    if (data_->round && !compare(t,Real(1))) {
        chart = (chart+1)%4;
        t = -1;
    }
    return {data_,chart,std::move(t),branch,std::move(s),std::move(p)};
}

int compare(const MillerPoint& a,const MillerPoint& b) {
    if (a.source!=b.source || (a.branch!=b.branch && (a.branch==2 || b.branch==2 || (a.branch && b.branch))))
        throw std::invalid_argument("different Miller branches");
    int s = a.chart!=b.chart ? (a.chart<b.chart ? -1 : 1) : order(a.t,b.t);
    if (a.branch!=2) return s;
    if (s) throw std::invalid_argument("different rulings");
    return order(a.s,b.s);
}

} // namespace algebra
