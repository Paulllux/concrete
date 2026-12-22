// Bodies that carry a section along the normals of a curve given by formulas:
//
//   ["nurbs"], ["tube", CURVE, r]                                     all points at most r from the curve in its normal planes
//   ["nurbs"], ["plate", ["revolve_z", CURVE]], ["thicken", [a, b]]   a surface of revolution, from a to b along its normals
//
//   CURVE   {"x": text, "y": text, "z": text, "from": a, "to": b}: the expressions of exact/formula.h in t (or the name in
//           "variable"), and in the names of "with": {name: number}. from and to are numbers or expressions. "closed": true
//           says that the curve ends where it begins, in the same direction and at the same pace. A meridian has y = 0 and
//           x > 0. The normal of the surface of revolution is on the right going along the meridian, z up (outward going up).
//   ["thicken", d] is ["thicken", [0, d]] or [d, 0].
//
// Nothing meets itself: decided with intervals for every pair s, t of the curve C (derivatives C', C''). The normal planes
// of s and t cut the sections in s and t only in a common point if (C(t) - C(s)).T(t) lies within the reach of the section of s in
// the direction T(t): r |T(s) x T(t)| for a disk, [a, b] n(s).T(t) for a segment. Near each other both sides are divided by t - s,
// with (C(t) - C(s)) / (t - s) and (C'(t) - C'(s)) / (t - s) enclosed by C' and C'' (mean value theorem per coordinate); on the
// diagonal that says that the section ends before the center of curvature. For a tube that covers the flat ends as well. Around a
// closed curve there are none, and less will do: disks that grow meet first at a center of curvature or halfway a chord that
// is perpendicular to the curve at both ends (R. A. Litherland, J. Simon, O. Durumeric, E. Rawdon 1999, Thickness of knots,
// Topology and its Applications 91(3)).
//
// The faces are splines of degree 10 through Lobatto points of the curve and of its normals. How far the curve is off is bounded
// with Hermite's formula for the error of an interpolation (P. J. Davis 1963, Interpolation and Approximation, section 3.6): the
// curve is analytic on a disk around the piece, and rectangles that cover it bound it there. The normals need not be any
// function in particular: that they have length 1 and stand on the spline of the curve are identities of polynomials, bounded by
// their Bernstein coefficients. So every point of a face is as far from the curve as it should, up to that bound.
//
// The frames of a tube turn as little as possible (W. Wang, B. Juettler, D. Zheng, Y. Liu 2008, Computation of rotation minimizing
// frames, ACM Trans. Graphics 27(1): double reflection); what is left over around a closed curve is spread along it. Only a smooth
// field is taken from that, and made normal to the curve in every point.
#include "exact/formula.h"
#include "nurbs/lobatto_fit.h"
#include "nurbs/region_body.h"
#include <algorithm>
#include <array>
#include <cmath>
#include <functional>
#include <optional>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>
#include "core/libm.h"

namespace wkern::nurbs {
namespace {
using exact::Interval;
using exact::Series;
using exact::hull;
using exact::root;
using exact::operator/;
using fitting::degree;
using parameters::W;

struct Course {
    exact::Formula f;
    Interval from,to;
    double a,b; // the same as doubles
    bool closed;
    template<class T> std::vector<Series<T>> operator()(T t,int n) const { return f(t,n); }
    std::pair<P,P> operator()(double t) const { // the point and the derivative
        const auto r=f(t,1);
        return {{r[0].c[0],r[1].c[0],r[2].c[0]},{r[0].c[1],r[1].c[1],r[2].c[1]}};
    }
};
Course course(const W& w,bool meridian) {
    require(w.kind=='{',"curve: {\"x\": ..., \"from\": ..., \"to\": ...} expected");
    exact::Formula::Names names;
    if (const W* c=w.field("with")) for (auto& [name,v]:c->o) names[name]=fraction(v);
    auto text=[&](const char* name,bool needed) {
        const W* v=w.field(name);
        if (!v && needed) throw Unsupported(std::string("curve: no ")+name);
        require(!v || v->kind=='"' || v->kind=='#',"curve: an expression expected");
        return v?v->s:std::string("0");
    };
    const W* v=w.field("variable");
    const W* c=w.field("closed");
    try {
        const Interval a=exact::Formula::constant(text("from",true),names),b=exact::Formula::constant(text("to",true),names);
        require(!meridian || !w.field("y"),"curve: a meridian has x and z only");
        Course k{exact::Formula({text("x",true),text("y",false),text("z",true)},v?v->s:"t",names),a,b,a.l+(a.h-a.l)/2,b.l+(b.h-b.l)/2,c && c->s=="true"};
        require(a.h<b.l,"curve: from < to expected");
        return k;
    } catch (const Unsupported&) { throw; }
    catch (const std::runtime_error& e) { throw Unsupported(e.what()); }
}

// The curve and its first two derivatives over pieces of its domain, halved again and again.
class Pieces {
public:
    struct Cell { std::array<Interval,3> c,d,e; };
    explicit Pieces(const Course& k):curve(k) {
        if (!k.closed) return;
        const auto p=k(k.from,1),q=k(k.to,1);
        for (int o=0;o<2;++o) for (std::size_t i=0;i<3;++i) {
            const Interval d=q[i].c[std::size_t(o)]-p[i].c[std::size_t(o)];
            require(d.l<=0 && d.h>=0 && d.h-d.l<1e-9,o?"curve: it does not close smoothly":"curve: it does not close");
        }
    }
    const Cell& operator()(int level,int i) {
        auto& row=cells[std::size_t(level)];
        if (row.empty()) row.resize(std::size_t(1)<<level);
        auto& out=row[std::size_t(i)];
        if (out) return *out;
        const double n=double(1<<level);
        auto border=[&](int j) { return curve.a+(curve.b-curve.a)*(j/n); };
        const Interval t{i?border(i):curve.from.l,i+1<(1<<level)?border(i+1):curve.to.h};
        const double m=t.l+(t.h-t.l)/2;
        const Interval step=t-Interval(m,m);
        const auto whole=curve(t,2),middle=curve(Interval(m,m),1);
        out.emplace();
        for (std::size_t k=0;k<3;++k) { // the mean value forms are off by the square of the step only
            out->e[k]=Interval(2)*whole[k].c[2];
            out->d[k]=both(whole[k].c[1],middle[k].c[1]+out->e[k]*step);
            out->c[k]=both(whole[k].c[0],middle[k].c[0]+out->d[k]*step);
        }
        return *out;
    }
    static constexpr int deepest=16;
private:
    static Interval both(Interval a,Interval b) { return {std::max(a.l,b.l),std::min(a.h,b.h)}; } // two enclosures of one value
    const Course& curve;
    std::array<std::vector<std::optional<Cell>>,deepest+1> cells;
};
using Box=std::array<Interval,3>;
Interval inner(const Box& a,const Box& b) { return a[0]*b[0]+a[1]*b[1]+a[2]*b[2]; }
Interval length(const Box& a) { return root(exact::square(a[0])+exact::square(a[1])+exact::square(a[2])); }
Box difference(const Box& a,const Box& b) { return {a[0]-b[0],a[1]-b[1],a[2]-b[2]}; }

// The section in the normal plane: a disk, or a segment along the normal of a meridian.
struct Section {
    double low,high; // for a disk -r and r
    bool disk;
    double most() const { return std::max(std::abs(low),std::abs(high)); }
    // |D| times the reach of the section with tangent D in the direction x.
    Interval reach(const Box& d,const Box& x) const {
        if (!disk) return Interval(low,high)*(d[2]*x[0]-d[0]*x[2]);
        const Box c{d[1]*x[2]-d[2]*x[1],d[2]*x[0]-d[0]*x[2],d[0]*x[1]-d[1]*x[0]};
        return Interval(low,high)*length(c);
    }
};
bool nonzero(Interval a) { return a.l>0 || a.h<0; }

void free_of_itself(const Course& k,const Section& s) {
    Pieces piece(k);
    struct Pair { int level,i,j; };
    std::vector<Pair> todo;
    constexpr int first=4,near=3;
    for (int i=0;i<(1<<first);++i) for (int j=i;j<(1<<first);++j) todo.push_back({first,i,j});
    const Interval far=exact::square(Interval(2)*Interval(s.most(),s.most()));
    const bool chords=k.closed; // only chords perpendicular at both ends count
    auto apart=[&](const Pair& p) {
        const int n=1<<p.level,gap=p.j-p.i;
        // One after the other along the curve, at most a few pieces apart.
        auto along=[&](int from,int count) {
            Pieces::Cell h=piece(p.level,from%n);
            for (int i=1;i<=count;++i) {
                const auto& c=piece(p.level,(from+i)%n);
                for (std::size_t x=0;x<3;++x) { h.d[x]=hull(h.d[x],c.d[x]); h.e[x]=hull(h.e[x],c.e[x]); }
            }
            const Interval turn=inner(h.d,h.d);
            return nonzero(chords && gap?turn:turn*length(h.d)-s.reach(h.d,h.e));
        };
        if (gap<=near && along(p.i,gap)) return true;
        if (k.closed && n-gap<=near && along(p.j,n-gap)) return true;
        if (!gap) return false;
        const auto &a=piece(p.level,p.i),&b=piece(p.level,p.j);
        const Box d=difference(b.c,a.c);
        if (inner(d,d).l>far.h) return true;
        if (chords) return nonzero(inner(d,b.d)) || nonzero(inner(d,a.d));
        return nonzero(inner(d,b.d)*length(a.d)-s.reach(a.d,b.d)) || nonzero(inner(d,a.d)*length(b.d)+s.reach(b.d,a.d));
    };
    for (long long work=0;!todo.empty();++work) {
        const Pair p=todo.back();
        todo.pop_back();
        if (apart(p)) continue;
        if (p.level==Pieces::deepest || work==(1<<20)) {
            for (int i:{p.i,p.j}) for (auto& x:piece(p.level,i).e)
                require(std::isfinite(x.l) && std::isfinite(x.h),"curve: not defined or not smooth somewhere between from and to");
            throw Unsupported("the sections along the curve meet, or come too close to tell");
        }
        const int l=p.level+1,i=2*p.i,j=2*p.j;
        todo.push_back({l,i,j}); todo.push_back({l,i,j+1}); todo.push_back({l,i+1,j+1});
        if (p.i!=p.j) todo.push_back({l,i+1,j});
    }
    // A segment turned about z stays off the axis.
    if (s.disk) return;
    for (std::vector<std::pair<int,int>> cells{{0,0}};!cells.empty();) {
        const auto [level,i]=cells.back();
        cells.pop_back();
        const auto& c=piece(level,i);
        if ((c.c[0]+Interval(s.low,s.high)*(c.d[2]/length(c.d))).l>0) continue;
        require(level<Pieces::deepest-4,"the thickened surface reaches the axis");
        cells.push_back({level+1,2*i}); cells.push_back({level+1,2*i+1});
    }
}

// The error of the interpolation of the curve on m - a ... m + a. With w(z) the product of the distances to the 11 points it is
//   f(x) - p(x) = 1 / (2 pi i) times the integral of w(x) / w(z) f(z) / (z - x) dz
// around a circle |z - m| = X a on and in which f is analytic. |w(x)| <= a^11 / 2^9, |w(z)| >= w(m + X a) = a^11 / 2^9 (X^2 - 1) U9(X)
// as the points lie symmetrically about m, and |z - x| >= (X - 1) a. A constant is interpolated exactly, so f(z) - f(m) counts.
// The function is real: half of the disk will do.
double interpolation_error(const Course& k,double m,double a,double X) {
    double u0=1,u1=2*X;
    for (int i=2;i<degree;++i) { const double u=2*X*u1-u0; u0=u1; u1=u; }
    const double factor=1.0001*X/(X-1)/((X*X-1)*u1);
    const auto center=k(exact::Rectangle(Interval(m,m)),0);
    constexpr int n=4;
    const double step=X*a/n;
    double worst=0;
    for (int i=-n;i<n;++i) for (int j=0;j<n;++j) {
        const int x=i<0?-i-1:i;
        if (x*x+j*j>=n*n) continue; // outside the disk
        const auto s=k(exact::Rectangle({m+i*step,m+(i+1)*step},{j*step,(j+1)*step}),0);
        double q=0;
        for (std::size_t c=0;c<3;++c) q+=exact::square(largest(s[c].c[0]-center[c].c[0]));
        worst=std::max(worst,std::sqrt(q)*factor);
    }
    return worst;
}

// The scalar product of two polynomials: Bernstein coefficients.
Row product(const std::vector<P>& a,const std::vector<P>& b) {
    auto binomial=[](std::size_t n,std::size_t k) { double x=1; for (std::size_t i=0;i<k;++i) x=x*double(n-i)/double(i+1); return x; };
    const std::size_t n=a.size()-1,m=b.size()-1;
    Row c(n+m+1,0);
    for (std::size_t i=0;i<=n;++i) for (std::size_t j=0;j<=m;++j) c[i+j]+=dot(a[i],b[j])*(binomial(n,i)*binomial(m,j)/binomial(n+m,i+j));
    return c;
}
double off(const Row& c,double value) { double x=0; for (double q:c) x=std::max(x,std::abs(q-value)); return x; }

// The curve and N fields of normals as splines with the same knots, each over 0 to 1, one after the other: a patch has a limited
// number of rows. f(t, cell) gives the normals, smooth on every cell; reach is the largest distance along them.
template<std::size_t N> using Splines=std::array<Curve,N+1>;
template<std::size_t N,class F> std::vector<Splines<N>> fit(Solid& g,const Course& k,const F& f,const std::vector<double>& cells,double reach,double tolerance) {
    const fitting::Interpolation nodes;
    struct Piece { double from,to; std::array<std::vector<P>,N+1> poles; };
    std::vector<Piece> pieces;
    std::function<void(double,double,int,int)> add=[&](double u,double v,int cell,int depth) {
        double error=exact::unbounded;
        std::array<std::vector<P>,N+1> p;
        for (double X:{8.,13.,22.}) if (!(error<=tolerance)) error=interpolation_error(k,u+(v-u)/2,(v-u)/2*(1+1e-9),X);
        bool close=error<=tolerance;
        if (close) {
            std::array<fitting::RowPoles,N+1> at;
            for (std::size_t i=0;i<=degree;++i) {
                const double t=i==degree?v:u+(v-u)*nodes.t[i];
                at[0][i]=k(t).first;
                const auto n=f(t,cell);
                for (std::size_t j=0;j<N;++j) at[j+1][i]=n[j];
            }
            for (std::size_t j=0;j<=N;++j) { const auto q=nodes.fit(at[j]); p[j].assign(q.begin(),q.end()); }
            std::vector<P> d;
            for (std::size_t i=0;i<degree;++i) d.push_back((p[0][i+1]-p[0][i])*degree);
            const auto speed=product(d,d);
            const double least=std::sqrt(std::max(0.,*std::min_element(speed.begin(),speed.end())));
            double normal=0,unit=0;
            for (std::size_t j=1;j<=N;++j) {
                normal+=off(product(p[j],d),0)/least;
                unit=std::max(unit,off(product(p[j],p[j]),1));
            }
            if (N==2) unit+=off(product(p[1],p[N]),0);
            error=2*error+reach*(normal+unit);
            close=error<=3*tolerance;
        }
        if (!close) {
            require(depth<16,"curve: not smooth enough to follow with a spline");
            add(u,(u+v)/2,cell,depth+1);
            add((u+v)/2,v,cell,depth+1);
            return;
        }
        g.deviation=std::max(g.deviation,error);
        pieces.push_back({u,v,std::move(p)});
        require(pieces.size()<=4096,"curve: too many pieces");
    };
    for (std::size_t i=0;i+1<cells.size();++i) add(cells[i],cells[i+1],int(i),0);
    if (k.closed) for (std::size_t j=0;j<=N;++j) pieces.back().poles[j].back()=pieces.front().poles[j].front();
    std::vector<Splines<N>> out;
    const std::size_t n=pieces.size(),count=(n+99)/100;
    for (std::size_t c=0;c<count;++c) {
        const std::size_t first=c*n/count,last=(c+1)*n/count;
        const double a=pieces[first].from,b=pieces[last-1].to;
        Row knots(degree+1,0.);
        for (std::size_t i=first;i<last;++i) knots.insert(knots.end(),degree,i+1==last?1:(pieces[i].to-a)/(b-a));
        knots.push_back(1);
        auto& s=out.emplace_back();
        for (std::size_t j=0;j<=N;++j) {
            std::vector<P> p{pieces[first].poles[j].front()};
            for (std::size_t i=first;i<last;++i) p.insert(p.end(),pieces[i].poles[j].begin()+1,pieces[i].poles[j].end());
            s[j]={degree,knots,p,Row(p.size(),1)};
        }
    }
    return out;
}

// A smooth field along a curve, never along its tangent: cubic between unit normals that turn as little as possible.
struct Field3 { std::vector<double> t; std::vector<P> value,slope; };
Field3 normals(const Course& k) {
    struct At { P c,d,e; double speed; P tangent; };
    auto at=[&](double t) {
        const auto s=k(t,2);
        const P c{s[0].c[0],s[1].c[0],s[2].c[0]},d{s[0].c[1],s[1].c[1],s[2].c[1]},e=P{s[0].c[2],s[1].c[2],s[2].c[2]}*2;
        return At{c,d,e,norm(d),d/norm(d)};
    };
    std::vector<At> p;
    Field3 f;
    for (int n=8;;n*=2) {
        require(n<=256,"curve: it turns too fast for its length");
        p.clear(); f.t.clear();
        for (int i=0;i<=n;++i) { f.t.push_back(i==n?k.b:k.a+(k.b-k.a)*i/n); p.push_back(at(f.t.back())); }
        bool gentle=true;
        for (int i=0;i<n && gentle;++i) {
            const P m=at((f.t[std::size_t(i)]+f.t[std::size_t(i)+1])/2).tangent;
            gentle=dot(p[std::size_t(i)].tangent,m)>.93 && dot(m,p[std::size_t(i)+1].tangent)>.93;
        }
        if (gentle) break;
    }
    const P t0=p[0].tangent;
    const P off=std::abs(t0.x)<=std::abs(t0.y) && std::abs(t0.x)<=std::abs(t0.z)?P{1,0,0}:std::abs(t0.y)<=std::abs(t0.z)?P{0,1,0}:P{0,0,1};
    P u=cross(t0,off);
    f.value.push_back(u/norm(u));
    for (std::size_t i=0;i+1<p.size();++i) {
        const P r=f.value.back(),v=p[i+1].c-p[i].c;
        const P mirrored=r-v*(2*dot(v,r)/dot(v,v)),tangent=p[i].tangent-v*(2*dot(v,p[i].tangent)/dot(v,v)),w=p[i+1].tangent-tangent;
        f.value.push_back(mirrored-w*(2*dot(w,mirrored)/dot(w,w)));
    }
    double turn=0; // to spread, per unit of t
    if (k.closed) {
        const P e=f.value.back();
        turn=-dmath::atan2(dot(e,cross(t0,f.value[0])),dot(e,f.value[0]))/(k.b-k.a);
    }
    for (std::size_t i=0;i<p.size();++i) {
        const double angle=turn*(f.t[i]-k.a);
        const P v=cross(p[i].tangent,f.value[i]);
        P& n=f.value[i];
        n=k.closed && i+1==p.size()?f.value[0]:n*dmath::cos(angle)+v*dmath::sin(angle);
        const P bend=(p[i].e-p[i].tangent*dot(p[i].e,p[i].tangent))/p[i].speed; // the derivative of the tangent
        f.slope.push_back(p[i].tangent*-dot(n,bend)+cross(p[i].tangent,n)*turn);
    }
    return f;
}

void tube(Solid& g,const Course& k,double r) {
    require(r>0,"tube: positive radius expected");
    free_of_itself(k,{-r,r,true});
    const auto w=normals(k);
    auto frame=[&](double t,int cell) {
        const std::size_t i=std::size_t(cell);
        const P d=k(t).second,tangent=d/norm(d);
        // Newton's form of the cubic with the values and slopes at both ends.
        const double h=w.t[i+1]-w.t[i],x=t-w.t[i],y=t-w.t[i+1];
        const P m=(w.value[i+1]-w.value[i])/h,a=(m-w.slope[i])/h,b=(w.slope[i+1]-m*2+w.slope[i])/(h*h);
        const P field=w.value[i]+(w.slope[i]+(a+b*y)*x)*x,across=field-tangent*dot(field,tangent),n=across/norm(across);
        return std::array<P,2>{n,cross(tangent,n)};
    };
    // Around the section the circle in four quarters, as in rotate().
    const int x[]={1,1,0,-1,-1,-1,0,1,1},y[]={0,1,1,1,0,-1,-1,-1,0};
    std::vector<Patch> faces;
    for (auto& [c,u,v]:fit<2>(g,k,frame,w.t,r,1e-10*std::min(1.,r))) {
        auto& l=faces.emplace_back(Patch{2,degree,{0,0,0,.25,.25,.5,.5,.75,.75,1,1,1},c.k,{},{}});
        for (int i=0;i<9;++i) {
            auto& row=l.p.emplace_back();
            for (std::size_t j=0;j<c.p.size();++j) row.push_back(c.p[j]+u.p[j]*(r*x[i])+v.p[j]*(r*y[i]));
            l.w.emplace_back(row.size(),i%2?std::sqrt(.5):1);
        }
    }
    for (auto& l:faces) g.append(l);
    if (!k.closed) { g.face({times(edge(faces.front(),0))}); g.face({times(edge(faces.back(),2))}); }
}

void thick_revolution(Solid& g,const Course& k,double low,double high) {
    require(!k.closed,"thicken: a meridian that is not closed expected");
    require(low<high,"thicken: two different distances expected");
    const Section s{low,high,false};
    free_of_itself(k,s);
    auto normal=[&](double t,int) {
        const P d=k(t).second;
        return std::array<P,1>{P{d.z,0,-d.x}/norm(d)};
    };
    const auto f=fit<1>(g,k,normal,{k.a,k.b},s.most(),1e-10*std::min(1.,high-low));
    auto skin=[&](std::size_t i,double d) {
        Curve c=f[i][0];
        for (std::size_t j=0;j<c.p.size();++j) c.p[j]=c.p[j]+f[i][1].p[j]*d;
        return c;
    };
    // Around the meridian of the body with the body on the left.
    Loop loop;
    for (std::size_t i=0;i<f.size();++i) loop.push_back(skin(i,high));
    for (std::size_t i=f.size();i-->0;) loop.push_back(times(skin(i,low)));
    const P end=loop[f.size()-1].p.back(),begin=loop.back().p.back();
    turn_face(g,line(end,loop[f.size()].p.front()));
    turn_face(g,line(begin,loop.front().p.front()));
    for (const Curve& c:loop) turn_face(g,c);
}
}

bool formula_body(Solid& g,const W& recipe) {
    const auto& ops=recipe.a;
    auto named=[](const W& op,const char* name,std::size_t n) { return op.a.size()==n && op.a[0].s==name; };
    if (ops.size()==2 && named(ops[1],"tube",3)) {
        tube(g,course(ops[1].a[1],false),fraction(ops[1].a[2]).value());
        return true;
    }
    if (ops.size()!=3 || !named(ops[1],"plate",2) || !named(ops[1].a[1],"revolve_z",2)) return false;
    require(named(ops[2],"thicken",2),"plate: thicken expected");
    const W& d=ops[2].a[1];
    require(d.kind!='[' || d.a.size()==2,"thicken: a distance or two expected");
    const double p=d.kind=='['?fraction(d.a[0]).value():0,q=fraction(d.kind=='['?d.a[1]:d).value();
    thick_revolution(g,course(ops[1].a[1].a[1],true),std::min(p,q),std::max(p,q));
    return true;
}
}
