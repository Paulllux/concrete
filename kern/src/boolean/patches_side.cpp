// On which side of a cylinder, cone or sphere does an edge lie (see patches.h)?
//
// With the surface as the quadratic form Q(X, X) = 0 and the edge as rational Bézier pieces X(t) = sum B_i(t) X_i in homogeneous
// coordinates, Q(X(t), X(t)) is a polynomial of twice the degree whose Bernstein coefficients are sums of the Q(X_i, X_j). If they
// all have one sign, so has the polynomial (convex hull property); otherwise halve the piece (de Casteljau).
#include "boolean/patches.h"
#include <algorithm>
#include <cstddef>
#include <vector>

namespace wkern::patches {
using nurbs::Analytic;
using nurbs::Curve;
using nurbs::P;
using nurbs::dot;
using nurbs::norm;
namespace {
double choose(int n,int k) { double c=1; for (int i=1;i<=k;++i) c=c*(n-k+i)/i; return c; }

// The sign of the polynomial on the open interval, 0 if not decided. At a touching end the first coefficient does not count.
int sign_of(const std::vector<double>& c,bool from,bool to,double band,int depth) {
    const auto [lo,hi]=std::minmax_element(c.begin()+(from?1:0),c.end()-(to?1:0));
    if (*lo>band) return 1;
    if (*hi<-band) return -1;
    if (!depth || (*lo<-band && *hi>band && c.size()<=2)) return 0;
    std::vector<double> a=c,b=c;
    for (std::size_t k=1;k<c.size();++k) {
        for (std::size_t i=0;i+k<c.size();++i) b[i]=(b[i]+b[i+1])/2;
        a[k]=b[0];
    }
    const int s=sign_of(a,from,false,band,depth-1);
    return s && sign_of(b,false,to,band,depth-1)==s?s:0;
}
}

int side_of_surface(const Analytic& f,const Curve& k,bool from,bool to,double tol) {
    if (f.kind<1 || f.kind>3) return 0;
    for (double w:k.w) if (!(w>0)) return 0;
    const P z=f.z/norm(f.z);
    auto form=[&](P a,P b) {
        const double h=dot(a,z),l=dot(b,z);
        if (f.kind==3) return dot(a,b)-f.r*f.r;
        if (f.kind==1) return dot(a,b)-h*l-f.r*f.r;
        return dot(a,b)-h*l-(f.r+f.k*h)*(f.r+f.k*l);
    };
    std::vector<Curve> pieces;
    for (Curve rest=k;;) {
        const auto inner=std::find_if(rest.k.begin(),rest.k.end(),[](double t) { return t>0; });
        if (inner==rest.k.end() || *inner>=1) { pieces.push_back(std::move(rest)); break; }
        auto [a,b]=clip(rest,*inner);
        pieces.push_back(std::move(a)); rest=std::move(b);
    }
    int side=0;
    for (std::size_t s=0;s<pieces.size();++s) {
        const Curve& c=pieces[s];
        const int g=c.g;
        double size=f.r;
        for (P p:c.p) size=std::max(size,norm(p-f.o));
        std::vector<double> q(std::size_t(2*g)+1,0.);
        for (int i=0;i<=g;++i) for (int j=0;j<=g;++j)
            q[std::size_t(i+j)]+=choose(g,i)*choose(g,j)/choose(2*g,i+j)*c.w[std::size_t(i)]*c.w[std::size_t(j)]*
                                 form(c.p[std::size_t(i)]-f.o,c.p[std::size_t(j)]-f.o);
        const int here=sign_of(q,from && !s,to && s+1==pieces.size(),2*size*tol,24);
        if (!here || (side && here!=side)) return 0;
        side=here;
    }
    return side;
}
}
