// See body_motion.h.
#include "sweep/body_motion.h"
#include "core/instr.h"
#include "core/lanes.h"
#include "core/libm.h"
#include <algorithm>

namespace wkern::body_sweep {
namespace {
using swept10::Json;
double number(const Json& j) {
    require(j.kind==Json::number,"motion of a body: number expected");
    return j.num();
}
P point(const Json& j) {
    require(j.size()==3,"motion of a body: point expected");
    return {number(j[0]),number(j[1]),number(j[2])};
}
// v x p as a matrix.
Matrix spin(P v) { return {{0,v.z,-v.y},{-v.z,0,v.x},{v.y,-v.x,0}}; }
// The same operations as those of Matrix, in lanes.
using lanes::Three;
struct Wide {
    Three x,y,z;                        // columns
    Wide(const Three& a,const Three& b,const Three& c):x(a),y(b),z(c) {}
    explicit Wide(const Matrix& m):x(m.x),y(m.y),z(m.z) {}
    Three operator*(const Three& p) const { return x*p.x()+y*p.y()+z*p.z.low(); }
    Wide operator*(const Wide& b) const { return {*this*b.x,*this*b.y,*this*b.z}; }
    Wide operator+(const Wide& b) const { return {x+b.x,y+b.y,z+b.z}; }
    Wide operator*(double k) const { return {x*k,y*k,z*k}; }
    P back(const Three& p) const { return {dot(x,p),dot(y,p),dot(z,p)}; }   // transpose times p
    // The vector of the antisymmetric part of the transpose times m.
    P spin(const Wide& m) const { return {.5*(dot(z,m.y)-dot(y,m.z)),.5*(dot(x,m.z)-dot(z,m.x)),.5*(dot(y,m.x)-dot(x,m.y))}; }
    Matrix matrix() const { return {x.point<P>(),y.point<P>(),z.point<P>()}; }
};
}

BodyMotion BodyMotion::read(const Json& j) {
    require(j.size()>=4 && j[0].s=="rotations","motion of a body: rotations expected");
    BodyMotion m;
    m.from=number(j[1]);
    m.until=number(j[2]);
    require(m.until>m.from,"motion of a body: empty time interval");
    for (std::size_t i=3;i<j.size();++i) {
        const auto& g=j[i];
        require(m.path.empty(),"motion of a body: the path comes last");
        if (g.size()==2 && g[0].s=="bezier") {
            for (std::size_t k=0;k<g[1].size();++k) m.path.push_back(point(g[1][k]));
            require(m.path.size()>=2,"motion of a body: path with fewer than two poles");
            continue;
        }
        require(g.size()==3,"motion of a body: point, axis and speed expected");
        const P a=point(g[1]);
        require(norm(a)>0,"motion of a body: zero axis");
        const Matrix K=spin(a/norm(a));
        m.turns.push_back({point(g[0]),number(g[2])*free11::pi/180,K,K*K});
    }
    return m;
}

BodyMotion::Moment BodyMotion::operator()(double t) const { return at<2>(t); }
BodyMotion::Moment BodyMotion::velocity(double t) const { return at<1>(t); }
BodyMotion::Moment BodyMotion::place(double t) const { return at<0>(t); }
template<int order> BodyMotion::Moment BodyMotion::at(double t) const {
    // x = A p + b with first and second derivatives; every turn multiplies from the left (Leibniz).
    const Wide one{Matrix{}};
    Wide A=one,d{{},{},{}},dd{{},{},{}};
    Three b,db,ddb;
    for (const Turn& g:turns) {
        const auto h=dmath::sincos(g.rate*t);
        const Wide K{g.K},K2{g.K2};
        const Three c{g.c};
        const Wide R=one+K*h.s+K2*(1-h.c);
        const Three q=b-c;
        if constexpr (order==0) {
            b=c+R*q;
            A=&g==turns.data()?R:R*A;
            continue;
        }
        const Wide r=(K*h.c+K2*h.s)*g.rate;
        if (&g==turns.data()) {                            // nothing has turned yet: A is one, and the derivatives are zero
            if constexpr (order==2) {
                dd=(K*-h.s+K2*h.c)*(g.rate*g.rate);
                ddb=dd*q;
            }
            db=r*q;
            b=c+R*q;
            d=r;
            A=R;
            continue;
        }
        if constexpr (order==2) {
            const Wide rr=(K*-h.s+K2*h.c)*(g.rate*g.rate);
            ddb=rr*q+(r*db)*2+R*ddb;
            dd=rr*A+(r*d)*2+R*dd;
        }
        db=r*q+R*db;
        b=c+R*q;
        d=r*A+R*d;
        A=R*A;
    }
    if (!path.empty()) {
        // De Casteljau; the last three rows give value, slope and curvature.
        const double k=1/(until-from),s=(t-from)*k;
        const std::size_t n=path.size()-1;
        std::array<Three,8> few;                           // no memory from the heap for a path of the usual degree
        std::vector<Three> many;
        if (path.size()>few.size()) many.resize(path.size());
        Three* const q=many.empty()?few.data():many.data();
        for (std::size_t i=0;i<=n;++i) q[i]=Three(path[i]);
        const Three start=q[0];
        Three slope,bend;
        for (std::size_t l=n;l>0;--l) {
            if (l==2) bend=(q[2]-q[1]*2+q[0])*(double(n*(n-1))*k*k);
            if (l==1) slope=(q[1]-q[0])*(double(n)*k);
            for (std::size_t i=0;i<l;++i) q[i]=q[i]*(1-s)+q[i+1]*s;
        }
        b=b+q[0]-start;
        db=db+slope;
        ddb=ddb+bend;
    }
    // In the body: A^T (dA p + db) = w x p + v. The derivative of A^T dA has the symmetric part dA^T dA, which the vector leaves out.
    if constexpr (order==0) return {t,A.matrix(),b.point<P>(),{},{},{},{}};
    else if constexpr (order==1) return {t,A.matrix(),b.point<P>(),A.spin(d),A.back(db),{},{}};
    else return {t,A.matrix(),b.point<P>(),A.spin(d),A.back(db),A.spin(dd),d.back(db)+A.back(ddb)};
}
}
