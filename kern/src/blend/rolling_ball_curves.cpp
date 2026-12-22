// Curves from sampled points: a line, a circular arc or a conic when the points lie on one, otherwise a fitted B-spline (see
// blend/rolling_ball.h). Used by the fillets and chamfers and by the draft of faces.
#include "blend/rolling_ball.h"
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <functional>
#include <string>
#include <utility>
#include <vector>
#include "core/libm.h"

namespace wkern::rolling_ball {
namespace {
constexpr double pi=3.14159265358979323846;
P one(P a) { double l=norm(a); require(l>0,"fillet: zero direction"); return a/l; }
std::string number(double x) { char b[32]; std::snprintf(b,sizeof b,"%.6g",x); return b; }
// Determinant of an n x n matrix (n <= 6) with partial pivoting.
double det_n(double (*m)[6],int n) {
    double a[6][6];
    for (int i=0;i<n;++i) for (int j=0;j<n;++j) a[i][j]=m[i][j];
    double d=1;
    for (int k=0;k<n;++k) {
        int sp=k;
        for (int i=k+1;i<n;++i) if (std::abs(a[i][k])>std::abs(a[sp][k])) sp=i;
        if (!(std::abs(a[sp][k])>0)) return 0;
        if (sp!=k) { for (int j=0;j<n;++j) std::swap(a[k][j],a[sp][j]); d=-d; }
        d*=a[k][k];
        for (int i=k+1;i<n;++i) {
            const double f=a[i][k]/a[k][k];
            for (int j=k;j<n;++j) a[i][j]-=f*a[k][j];
        }
    }
    return d;
}
}

Shape recognize(const std::vector<P>& m,double tol) {
    Shape v;
    bool point=true;
    for (P p:m) point=point && norm(p-m.front())<=tol;
    if (point) { v.kind=0; v.c=m.front(); return v; }
    P a=m.front(),b=m.back();
    if (norm(b-a)>tol) {
        P u=one(b-a);
        bool line=true;
        for (P p:m) line=line && norm(cross(p-a,u))<=tol;
        if (line) { v.kind=1; return v; }
    }
    P p=m.front(),q=m[m.size()/3],s=m[2*m.size()/3];
    P n=cross(q-p,s-p);
    if (norm(n)<1e-300) return v;
    n=one(n);
    P u=q-p,w=s-p;
    double uu=dot(u,u),ww=dot(w,w),uw=dot(u,w),det=uu*ww-uw*uw;
    if (std::abs(det)<1e-300) return v;
    double al=(ww*uu-uw*ww)/(2*det),be=(uu*ww-uw*uu)/(2*det);
    P c=p+u*al+w*be;
    double R=norm(p-c);
    for (P x:m) if (std::abs(norm(x-c)-R)>tol || std::abs(dot(x-c,n))>tol) return v;
    v.kind=2; v.c=c; v.n=n; v.R=R;
    return v;
}
// Line or circular arc from a to b, the sense of rotation from an intermediate point.
Curve make(const Shape& v,P a,P b,P mid) {
    if (v.kind==1) return nurbs::line(a,b);
    P n=v.n;
    P ex=one(a-v.c),ey=cross(n,ex);
    double hm=dmath::atan2(dot(mid-v.c,ey),dot(mid-v.c,ex));
    double hb=dmath::atan2(dot(b-v.c,ey),dot(b-v.c,ex));
    if (hm<0) hm+=2*pi;
    if (hb<=1e-14) hb+=2*pi;
    if (hm>hb) n=n*-1.;
    return arc(v.c,n,a,b);
}

// Curve through a parametrized row of points, refined until the measured error is within tol.
Curve fit_curve(const std::function<P(double)>& f,double tol,P begin,P end,double& error,const std::vector<double>& breaks) {
    auto row=[&](double u) { P p=f(u); return std::vector<double>{p.x,p.y,p.z}; };
    auto apart=[](const std::vector<double>& a,const std::vector<double>& b) { return norm(P{a[0]-b[0],a[1]-b[1],a[2]-b[2]}); };
    auto pv=breaks.size()>2?fit_pieces(row,apart,tol,7,breaks):fit_degree(row,apart,tol,7,2,512);
    if (!(pv.error<=tol)) {
        if (environment_set("WKERN_ROUND_TRACE")) {
            std::fprintf(stderr,"intersection line (%g,%g,%g)-(%g,%g,%g) error %g:\n",begin.x,begin.y,begin.z,end.x,end.y,end.z,pv.error);
            for (int i=0;i<=16;++i) { P q=f(i/16.); std::fprintf(stderr,"   u %g (%.12g,%.12g,%.12g)\n",i/16.,q.x,q.y,q.z); }
        }
        throw Unsupported("fillet: intersection line not approximated within the bound ("+number(pv.error)+" mm)");
    }
    error=pv.error;
    Curve k;
    k.g=pv.g; k.k=pv.knots;
    for (auto& v:pv.poles) k.p.push_back({v[0],v[1],v[2]});
    k.w.assign(k.p.size(),1.);
    k.p.front()=begin; k.p.back()=end;
    return k;
}

// An intersection curve that lies in one plane, exact: a line or circular arc (recognize), otherwise a conic as one
// rational quadratic piece. A planar section of a quadric (plane, cylinder, cone) is a conic: in the coordinates of
// the plane one equation of degree two remains. The conic goes through five points of the curve (the null vector of
// the 5 x 6 system, from the minors); the tangents at the end points come from its gradient, the middle pole is the
// intersection of those tangents, and the weight follows from the barycentric coordinates (b0, b1, b2) of a point of
// the curve in the triangle of the poles: w² = b1² / (4 b0 b2) (the implicit form of the rational quadratic Bézier,
// Farin). f(u) gives points of the curve (u in [0, 1], p0 and p1 the end points), res(x) the distance of x to the
// surfaces. Accepted if every sample of the curve is within ok of the piece and every point of the piece within ok of
// the surfaces; error is the largest measured distance.
bool planar_slice(const std::function<P(double)>& f,P p0,P p1,const std::function<double(P)>& res,double tol,double ok,
                  Curve& out,double& error) {
    const int N=32;
    std::vector<P> m;
    for (int j=0;j<=N;++j) m.push_back(j==0?p0:j==N?p1:f(double(j)/N));
    auto check=[&](const Curve& k) {
        double g=0;
        for (int j=1;j<N;++j) {
            const double x=std::abs(res(k(double(j)/N)));
            if (!(x<=ok)) return false;
            g=std::max(g,x);
        }
        for (int j=1;j<N;++j) {
            const double x=norm(k(closest(k,m[j]))-m[j]);
            if (!(x<=ok)) return false;
            g=std::max(g,x);
        }
        error=g;
        return true;
    };
    const Shape v=recognize(m,tol);
    if (v.kind==0) return false;
    if (v.kind==1 || v.kind==2) {
        const Curve k=make(v,p0,p1,m[N/2]);
        if (!check(k)) return false;
        out=k;
        return true;
    }
    const double lu=norm(p1-p0);
    if (!(lu>tol)) return false;
    const P e1=(p1-p0)/lu;
    int jv=-1;
    double far=0;
    for (int j=1;j<N;++j) { const double d=norm(cross(m[j]-p0,e1)); if (d>far) { far=d; jv=j; } }
    if (jv<0 || !(far>tol)) return false;
    const P nv=one(cross(e1,m[jv]-p0)),e2=cross(nv,e1);
    for (P q:m) if (std::abs(dot(q-p0,nv))>tol) return false;
    // Coordinates in the plane, scaled to the chord.
    auto xy=[&](P q) { return std::array<double,2>{dot(q-p0,e1)/lu,dot(q-p0,e2)/lu}; };
    const int sel[5]={0,N/4,N/2,3*N/4,N};
    double row[5][6];
    for (int r=0;r<5;++r) {
        const auto c=xy(m[sel[r]]);
        const double w[6]={c[0]*c[0],c[0]*c[1],c[1]*c[1],c[0],c[1],1};
        for (int j=0;j<6;++j) row[r][j]=w[j];
    }
    double k6[6];
    for (int col=0;col<6;++col) {
        double sub[6][6];
        for (int r=0;r<5;++r) for (int j=0,jj=0;j<6;++j) if (j!=col) sub[r][jj++]=row[r][j];
        k6[col]=((col%2)?-1.:1.)*det_n(sub,5);
    }
    // G(x, y) = A x² + B x y + C y² + D x + E y + F; tangent (-G_y, G_x).
    auto touch=[&](std::array<double,2> c) {
        const double gx=2*k6[0]*c[0]+k6[1]*c[1]+k6[3],gy=k6[1]*c[0]+2*k6[2]*c[1]+k6[4];
        return std::array<double,2>{-gy,gx};
    };
    const auto a0=xy(p0),a2=xy(p1),t0=touch(a0),t2=touch(a2);
    const double dn=t0[0]*t2[1]-t0[1]*t2[0];
    if (!(std::abs(dn)>1e-12*dmath::hypot(t0[0],t0[1])*dmath::hypot(t2[0],t2[1]))) return false;
    const double sp=((a2[0]-a0[0])*t2[1]-(a2[1]-a0[1])*t2[0])/dn;
    const std::array<double,2> a1{a0[0]+sp*t0[0],a0[1]+sp*t0[1]};
    // The middle of the curve, barycentric in the triangle a0, a1, a2.
    const auto mc=xy(m[N/2]);
    auto area=[](std::array<double,2> x,std::array<double,2> y,std::array<double,2> z) {
        return (y[0]-x[0])*(z[1]-x[1])-(y[1]-x[1])*(z[0]-x[0]);
    };
    const double T=area(a0,a1,a2);
    if (!(std::abs(T)>0)) return false;
    const double b0=area(mc,a1,a2)/T,b1=area(a0,mc,a2)/T,b2=area(a0,a1,mc)/T;
    if (!(b0>0 && b1>0 && b2>0)) return false;
    const double w=b1/(2*std::sqrt(b0*b2));
    if (!(w>1e-3 && w<1e3)) return false;
    const P P1=p0+e1*(a1[0]*lu)+e2*(a1[1]*lu);
    const Curve k=nurbs::bezier({p0,P1,p1},{1,w,1});
    if (!check(k)) return false;
    out=k;
    return true;
}
}
