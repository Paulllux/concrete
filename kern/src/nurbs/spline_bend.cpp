// Injectivity check for a sweep along a cubic Bézier, with outward rounded intervals.
#include "core/instr.h"
#include "nurbs/spline.h"
#include <limits>

namespace wkern::spline11 {
namespace {

// Outward rounded intervals for the global injectivity check. Only sum, difference and product. The diagonal
// u=v needs no division.
constexpr double infinite=std::numeric_limits<double>::infinity();
struct I {
    double l,h;
    I(double a,double b) : l(a),h(b) {}
    I(double a) : l(a),h(a) {}
};
I around(double a,double b) { return {std::nextafter(a,-infinite),std::nextafter(b,infinite)}; }
I operator+(I a,I b) { return around(a.l+b.l,a.h+b.h); }
I operator-(I a,I b) { return around(a.l-b.h,a.h-b.l); }
I operator*(I a,I b) {
    auto k=std::minmax({a.l*b.l,a.l*b.h,a.h*b.l,a.h*b.h});
    return around(k.first,k.second);
}
I kw(I a) {
    I b=a*a;
    if (b.l<0) b.l=0;
    return b;
}
struct Cell {
    I x,y,z;
    Cell(I a,I b,I c):x(a),y(b),z(c) {}
    explicit Cell(V p):x(p.x),y(p.y),z(p.z) {}
};
Cell operator+(Cell a,Cell b) { return {a.x+b.x,a.y+b.y,a.z+b.z}; }
Cell operator-(Cell a,Cell b) { return {a.x-b.x,a.y-b.y,a.z-b.z}; }
Cell operator*(Cell a,I b) { return {a.x*b,a.y*b,a.z*b}; }
I inner_product(Cell a,Cell b) { return a.x*b.x+a.y*b.y+a.z*b.z; }
I cross_kw(Cell a,Cell b) {
    return kw(a.x*b.y-a.y*b.x)+kw(a.x*b.z-a.z*b.x)+kw(a.z*b.y-a.y*b.z);
}

struct Path {
    Cell A,B,C; // D(t) = c'(t) = A + Bt + Ct²
    I r2;
    int budget=100000;

    // Q is the divided difference of c on u,v. A point of the section at u can only lie in the normal plane at
    // v if |Q.D(v)| |D(u)| <= r |D(u) x (B+C(u+v))|. In the planar case the vertical component of the square
    // contributes nothing. The strict reversed inequality on the diagonal gives r*k < 1.
    bool separated(I u,I v,int depth) {
        if (--budget<0) return false;
        const Cell U=A+(B+C*u)*u,W=A+(B+C*v)*v;
        const Cell Q=(U+W)*0.5-C*(kw(v-u)*around(1./6,1./6));
        const I along=inner_product(Q,W),face=kw(U.x)+kw(U.y);
        if (face.l>0 && along.l>0 &&
            (kw(along)*(face+kw(U.z))).l>(r2*cross_kw(U,B+C*(u+v))).h) return true;
        if (depth==0) return false;
        if (u.h-u.l>=v.h-v.l) {
            double m=(u.l+u.h)/2;
            return separated({u.l,m},v,depth-1) && separated({m,u.h},v,depth-1);
        }
        double m=(v.l+v.h)/2;
        return separated(u,{v.l,m},depth-1) && separated(u,{m,v.h},depth-1);
    }
};
}

void check_normal_path(const std::vector<V>& p,double radius) {
    require(p.size()==4 && radius>0,"expected cubic normal path and positive radius");
    Cell d0=(Cell(p[1])-Cell(p[0]))*3,d1=(Cell(p[2])-Cell(p[1]))*3,d2=(Cell(p[3])-Cell(p[2]))*3;
    Path path{d0,(d1-d0)*2,d2-d1*2+d0,kw(radius)};
    require(path.separated({0,1},{0,1},28),"regularity and separation of normal sections not proven");
}

} // namespace wkern::spline11
