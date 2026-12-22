#pragma once
// Local cut chart: vectors with disk numbers and the parametrization of intersection branches.
#include "solids/cut_edges.h"
#include "solids/chart_mesh.h"
#include "exact/angle_poly.h"
#include <memory_resource>

namespace wkern::freeform {
namespace boundary {
using V=std::array<S,3>;
using G=algebra::volume::Bounds;
V operator+(V,const V&);
V operator-(V,const V&);
V operator*(V,S);
S in(const V&,const V&);
V cross(const V&,const V&);
V one(V);
V axis(int);
V transverse(const V&);
bool zero(const V&);
V vector(const Point&);
Sample6 sample_point(const V&);
S from(const G&);
struct D {
    Shape shape;
    Id op;
    std::string name;
    V p,w;
    S r,h,k;
    V pole{};
    double span=4;
    bool shared=false;
    // A sphere whose edges are all circles: the signed area of its faces in closed form (circle_area).
    bool circles=false;
    S area{};
    bool lateral() const { return shape==Shape::cyl || shape==Shape::cone; }
    S f(const V& x) const {
        auto u=x-p;
        auto z=in(w,u);
        if (shape==Shape::box) return z;
        if (shape==Shape::sphere) return in(u,u)-r*r;
        auto rho=r+k*z;
        return in(u,u)-z*z-rho*rho;
    }
    V normal(const V& x) const {
        if (shape==Shape::box) return w;
        auto u=x-p;
        if (shape==Shape::sphere) return u;
        auto z=in(u,w);
        return u-w*(z+k*(r+k*z));
    }
};

struct Quadratic {
    P a,b,c; // a y² + 2 b y + c = 0
    P disc() const { return b*b-a*c; }
    P cut(const Quadratic& q) const {
        if (q.a.zero() && q.b.zero()) return q.c;
        auto t=b*q.c-c*q.b;
        if (a.zero() && q.a.zero()) return t;
        if (q.a.zero()) return a*q.c*q.c-q.b*t*4;
        if (a.zero()) return q.a*c*c+b*t*4;
        auto u=a*q.c-c*q.a;
        auto v=a*q.b-b*q.a;
        if (v.zero()) return u;
        return u*u-v*t*4;
    }
};
using VecP=std::array<P,3>;
P dot(const VecP&,const V&);
P dot(const VecP&,const VecP&);
struct Chart {
    VecP p,v;
    P d;
    bool line=false;
    // X=(p(t)+y v(t))/d(t). For a line or circle y=0.
    Quadratic restrict(const D& a) const {
        VecP x;
        for (int j=0;j<3;++j) x[j]=p[j]-d*a.p[j];
        auto z=dot(x,a.w),w=dot(v,a.w);
        if (a.shape==Shape::box) return {P{},w*.5,z};
        auto r=d*a.r+z*a.k,u=w*a.k;
        if (a.shape==Shape::sphere) return {dot(v,v),dot(x,v),dot(x,x)-r*r};
        return {dot(v,v)-w*w-u*u,dot(x,v)-z*w-r*u,dot(x,x)-z*z-r*r};
    }
};
struct Branch {
    Chart chart;
    Quadratic f;
    P disc;
    bool height=false, linear=false;
    // A second form for the bounded branch at a=0 avoids loss of digits and an artificial pole in the integral.
    S y(S t,int z,S w) const {
        S b=f.b(t);
        if (linear) return -f.c(t)/(2*b);
        S a=f.a(t),d=b+w*z;
        if (d.margin()>0 && (b.h*z>=0 || !a.sign())) return -f.c(t)/d;
        return (w*z-b)/a;
    }
    V point(S t,int z,bool times=false) const {
        S u;
        if (height) u=y(t,z,times || linear ? S{} : root(disc(t)));
        V p;
        auto d=1/chart.d(t);
        for (int j=0;j<3;++j) p[j]=(chart.p[j](t)+u*chart.v[j](t))*d;
        return p;
    }
};
struct Bound {
    S t;
    bool times=false;
};
struct Arc {
    std::shared_ptr<const Branch> branch;
    Bound l,h;
    int z;
    Id a,b;
    int direction;
};
struct ShapePart {
    OpKind kind;
    Id begin,end;
};
struct Model {
    std::vector<D> d;
    std::vector<ShapePart> ops;
    std::vector<Id> source;
    std::vector<int> sense;
    S scale;
    V origin;
    bool material(const std::pmr::vector<int>& sign,Id a,int x,Id b,int y) const {
        bool m=false;
        for (auto& o:ops) {
            bool inner=true;
            for (Id j=o.begin;j<o.end;++j) {
                Id i=source[j];
                if ((i==a ? x : i==b ? y : sign[i])*sense[j]>0) { inner=false; break; }
            }
            if (o.kind==OpKind::min) m=m&&!inner;
            else if (o.kind==OpKind::cut) m=m&&inner;
            else m=m||inner;
        }
        return m;
    }
};

}
struct CutBound {
    boundary::Model model;
    std::vector<boundary::Arc> arcs;
    std::vector<boundary::V> knots;
    std::vector<int> circuits;
};
namespace boundary {
// Area of a face on a sphere bounded by circle arcs, times its sense (Gauss-Bonnet).
S circle_area(const BRep& b,const CutBound& g,const Face& f);
}
}

