// Closed intersection loops without an edge point. The marching of the general booleans starts only in edge
// points (an edge of one face on the other). An intersection loop entirely inside both faces (a sphere sticking
// through a side face of a block, a groove in the middle of a lateral) has none and would drop silently: a
// wrong answer.
//
// Guaranteed finding: the surface of one face implicit, f(X) = 0 (plane: linear; cylinder, cone, sphere: a
// quadratic form in homogeneous coordinates), composed with the rational patch of the other face: in
// homogeneous coordinates a polynomial, per knot cell in Bernstein form (degree p x q, or 2p x 2q for a
// quadric). The domain is subdivided until every piece either has one sign (all coefficients, convex hull: no
// intersection point) or is monotone in u or in v (all coefficients of the derivative one sign: every branch of
// f = 0 in that piece is a graph and cannot close in it). A closed loop then runs through a bound of an active
// piece; those crossings (zeros of a polynomial in one variable, also in Bernstein form) are the start points.
// If the subdivision does not succeed within the limit (a touching: a critical point of f on f = 0), refuse
// with the reason. Sederberg and Meyers (1988), Sinha, Klassen and Wang (1985): a closed loop requires a
// critical point.
#include "boolean/patches.h"
#include <algorithm>
#include <cmath>
#include <vector>

namespace wkern::patches {
using free11::Patch;
using free11::P;
namespace {
using H=std::array<double,4>; // homogeneous point (w x, w y, w z, w)

// Bernstein patch of degree (p, q) with its region in the parameters of the patch.
struct PolyPatch { int p=0,q=0; std::vector<double> c; double u0=0,u1=1,v0=0,v1=1;
    double& at(int i,int j) { return c[std::size_t(i*(q+1)+j)]; }
    double at(int i,int j) const { return c[std::size_t(i*(q+1)+j)]; }
};

double binom(int n,int k) { double r=1; for (int i=1;i<=k;++i) r=r*(n-k+i)/i; return r; }

// Knot insertion (Boehm) in a row of homogeneous points.
void insert(int g,std::vector<double>& k,std::vector<H>& p,double t) {
    int s=g;
    const int n=int(p.size());
    while (s<n-1 && k[std::size_t(s+1)]<=t) ++s;
    std::vector<H> r;
    for (int i=0;i<=n;++i) {
        if (i<=s-g) r.push_back(p[std::size_t(i)]);
        else if (i<=s) {
            const double a=(t-k[std::size_t(i)])/(k[std::size_t(i+g)]-k[std::size_t(i)]);
            H h;
            for (int d=0;d<4;++d) h[std::size_t(d)]=(1-a)*p[std::size_t(i-1)][std::size_t(d)]+a*p[std::size_t(i)][std::size_t(d)];
            r.push_back(h);
        } else r.push_back(p[std::size_t(i-1)]);
    }
    k.insert(k.begin()+s+1,t);
    p=std::move(r);
}

// The patch in Bézier pieces: every inner knot to multiplicity equal to the degree. Per piece the homogeneous
// poles.
struct Piece { double u0,u1,v0,v1; std::vector<std::vector<H>> h; };
std::vector<Piece> bezier_pieces(const Patch& l) {
    std::vector<std::vector<H>> mesh(l.p.size());
    for (std::size_t i=0;i<l.p.size();++i) for (std::size_t j=0;j<l.p[i].size();++j) {
        const double w=l.w[i][j];
        mesh[i].push_back({l.p[i][j].x*w,l.p[i][j].y*w,l.p[i][j].z*w,w});
    }
    auto full=[](int g,const std::vector<double>& k) {
        std::vector<double> out;
        for (std::size_t i=std::size_t(g)+1;i+std::size_t(g)+1<k.size();) {
            const double t=k[i];
            int m=0;
            while (i+std::size_t(m)<k.size() && k[i+std::size_t(m)]==t) ++m;
            for (int r=m;r<g;++r) out.push_back(t);
            i+=std::size_t(m);
        }
        return out;
    };
    std::vector<double> ku=l.ku,kv=l.kv;
    const auto tu=full(l.gu,l.ku),tv=full(l.gv,l.kv);
    // in u: per column
    if (!tu.empty()) {
        std::vector<std::vector<H>> out;
        for (std::size_t j=0;j<mesh[0].size();++j) {
            std::vector<H> col;
            for (auto& row:mesh) col.push_back(row[j]);
            std::vector<double> k=l.ku;
            for (double t:tu) insert(l.gu,k,col,t);
            if (out.empty()) { out.resize(col.size()); ku=k; }
            for (std::size_t i=0;i<col.size();++i) out[i].push_back(col[i]);
        }
        mesh=std::move(out);
    }
    if (!tv.empty()) for (std::size_t i=0;i<mesh.size();++i) {
        std::vector<double> k=l.kv;
        for (double t:tv) insert(l.gv,k,mesh[i],t);
        if (i+1==mesh.size()) kv=k;
    }
    std::vector<Piece> out;
    const std::size_t t_now=(mesh.size()-1)/std::size_t(l.gu),nv=(mesh[0].size()-1)/std::size_t(l.gv);
    for (std::size_t a=0;a<t_now;++a) for (std::size_t b=0;b<nv;++b) {
        Piece s;
        s.u0=ku[a*std::size_t(l.gu)+std::size_t(l.gu)]; s.u1=ku[(a+1)*std::size_t(l.gu)+std::size_t(l.gu)];
        s.v0=kv[b*std::size_t(l.gv)+std::size_t(l.gv)]; s.v1=kv[(b+1)*std::size_t(l.gv)+std::size_t(l.gv)];
        if (!(s.u1>s.u0) || !(s.v1>s.v0)) continue;
        for (int i=0;i<=l.gu;++i) {
            auto& row=s.h.emplace_back();
            for (int j=0;j<=l.gv;++j) row.push_back(mesh[a*std::size_t(l.gu)+std::size_t(i)][b*std::size_t(l.gv)+std::size_t(j)]);
        }
        out.push_back(std::move(s));
    }
    return out;
}

double qshape(const double Q[4][4],const H& a,const H& b) {
    double s=0;
    for (int i=0;i<4;++i) for (int j=0;j<4;++j) s+=a[std::size_t(i)]*Q[i][j]*b[std::size_t(j)];
    return s;
}

// f composed with a Bézier piece, in Bernstein form.
PolyPatch assemble(const Piece& s,const Implicit& f) {
    const int p=int(s.h.size())-1,q=int(s.h[0].size())-1;
    PolyPatch r;
    r.u0=s.u0; r.u1=s.u1; r.v0=s.v0; r.v1=s.v1;
    if (f.linear) {
        r.p=p; r.q=q; r.c.assign(std::size_t((p+1)*(q+1)),0.);
        for (int i=0;i<=p;++i) for (int j=0;j<=q;++j) {
            const H& h=s.h[std::size_t(i)][std::size_t(j)];
            r.at(i,j)=f.n[0]*h[0]+f.n[1]*h[1]+f.n[2]*h[2]+f.n[3]*h[3];
        }
        return r;
    }
    r.p=2*p; r.q=2*q; r.c.assign(std::size_t((2*p+1)*(2*q+1)),0.);
    for (int i=0;i<=p;++i) for (int i2=0;i2<=p;++i2) for (int j=0;j<=q;++j) for (int j2=0;j2<=q;++j2) {
        const double a=binom(p,i)*binom(p,i2)/binom(2*p,i+i2)*binom(q,j)*binom(q,j2)/binom(2*q,j+j2);
        r.at(i+i2,j+j2)+=a*qshape(f.Q,s.h[std::size_t(i)][std::size_t(j)],s.h[std::size_t(i2)][std::size_t(j2)]);
    }
    return r;
}

// De Casteljau: a patch in two halves along u (axis 0) or v (axis 1).
std::pair<PolyPatch,PolyPatch> part(const PolyPatch& a,int axis) {
    PolyPatch l=a,r=a;
    if (axis==0) {
        const double m=(a.u0+a.u1)/2;
        l.u1=m; r.u0=m;
        for (int j=0;j<=a.q;++j) {
            std::vector<double> b(std::size_t(a.p+1));
            for (int i=0;i<=a.p;++i) b[std::size_t(i)]=a.at(i,j);
            for (int k=0;k<=a.p;++k) {
                l.at(k,j)=b[0]; r.at(a.p-k,j)=b[std::size_t(a.p-k)];
                for (int i=0;i<a.p-k;++i) b[std::size_t(i)]=(b[std::size_t(i)]+b[std::size_t(i+1)])/2;
            }
        }
    } else {
        const double m=(a.v0+a.v1)/2;
        l.v1=m; r.v0=m;
        for (int i=0;i<=a.p;++i) {
            std::vector<double> b(std::size_t(a.q+1));
            for (int j=0;j<=a.q;++j) b[std::size_t(j)]=a.at(i,j);
            for (int k=0;k<=a.q;++k) {
                l.at(i,k)=b[0]; r.at(i,a.q-k)=b[std::size_t(a.q-k)];
                for (int j=0;j<a.q-k;++j) b[std::size_t(j)]=(b[std::size_t(j)]+b[std::size_t(j+1)])/2;
            }
        }
    }
    return {l,r};
}

// Zeros of a polynomial in one variable in Bernstein form on [t0, t1]: sign changes, subdivided to one change
// with a monotone polynomial (then bisection to the last bit). A piece that up to the bound eps can be both
// positive and negative without a change (a double zero: the loop touches the bound) counts as a point.
void zeros(std::vector<double> b,double t0,double t1,double eps,int depth,std::vector<double>& out,int& work) {
    if (--work<0) return;
    double lo=1e300,hi=-1e300;
    for (double x:b) { lo=std::min(lo,x); hi=std::max(hi,x); }
    if (lo>eps || hi<-eps) return;
    // The whole piece lies within the bound at zero (the edge lies on f = 0, like a plane parallel to a
    // cylinder axis along a ruling): one point is enough as start point.
    if (lo>=-eps && hi<=eps) { out.push_back((t0+t1)/2); return; }
    const int n=int(b.size())-1;
    auto value=[&](double s) { // de Casteljau on [0,1]
        std::vector<double> c=b;
        for (int k=1;k<=n;++k) for (int i=0;i<=n-k;++i) c[std::size_t(i)]=(1-s)*c[std::size_t(i)]+s*c[std::size_t(i+1)];
        return c[0];
    };
    bool pos=n>0,neg=n>0;
    for (int i=0;i<n;++i) { const double d=b[std::size_t(i+1)]-b[std::size_t(i)]; pos=pos && d>eps; neg=neg && d<-eps; }
    const bool monotone=pos || neg;
    if (monotone && (b[0]>0)!=(b[std::size_t(n)]>0)) {
        double a=0,c=1;
        for (int it=0;it<200;++it) {
            const double m=(a+c)/2;
            if (!(m>a && m<c)) break;
            ((value(m)>0)==(b[0]>0)?a:c)=m;
        }
        out.push_back(t0+(t1-t0)*(a+c)/2);
        return;
    }
    if (depth>=48 || t1-t0<1e-15) { out.push_back((t0+t1)/2); return; }
    std::vector<double> l(b.size()),r(b.size()),c=b;
    for (int k=0;k<=n;++k) {
        l[std::size_t(k)]=c[0]; r[std::size_t(n-k)]=c[std::size_t(n-k)];
        for (int i=0;i<n-k;++i) c[std::size_t(i)]=(c[std::size_t(i)]+c[std::size_t(i+1)])/2;
    }
    const double m=(t0+t1)/2;
    zeros(l,t0,m,eps,depth+1,out,work);
    zeros(r,m,t1,eps,depth+1,out,work);
}
}

Implicit implicit_face(P c,P n) {
    Implicit f;
    f.linear=true;
    f.n[0]=n.x; f.n[1]=n.y; f.n[2]=n.z; f.n[3]=-(n.x*c.x+n.y*c.y+n.z*c.z);
    return f;
}

std::optional<Implicit> implicit(const nurbs::Analytic& a) {
    if (a.kind<1 || a.kind>3) return std::nullopt;
    Implicit f;
    const P z=a.z/norm(a.z);
    const double zz[3]={z.x,z.y,z.z};
    P o=a.o;
    double A[3][3];
    double r2=a.r*a.r;
    if (a.kind==3) { for (int i=0;i<3;++i) for (int j=0;j<3;++j) A[i][j]=i==j; }
    else if (a.kind==1) { for (int i=0;i<3;++i) for (int j=0;j<3;++j) A[i][j]=(i==j)-zz[i]*zz[j]; }
    else {
        if (!(std::abs(a.k)>0)) return std::nullopt;
        o=a.o-z*(a.r/a.k); // the apex
        r2=0;
        for (int i=0;i<3;++i) for (int j=0;j<3;++j) A[i][j]=(i==j)-(1+a.k*a.k)*zz[i]*zz[j];
    }
    const double oo[3]={o.x,o.y,o.z};
    double Ao[3]={0,0,0},oAo=0;
    for (int i=0;i<3;++i) for (int j=0;j<3;++j) Ao[i]+=A[i][j]*oo[j];
    for (int i=0;i<3;++i) oAo+=oo[i]*Ao[i];
    for (int i=0;i<3;++i) { for (int j=0;j<3;++j) f.Q[i][j]=A[i][j]; f.Q[i][3]=f.Q[3][i]=-Ao[i]; }
    f.Q[3][3]=oAo-r2;
    return f;
}

LoopOutcome loop_points(const Patch& patch,const Implicit& f,double u0,double u1,double v0,double v1) {
    LoopOutcome out;
    std::vector<PolyPatch> work;
    double large=0;
    for (auto& s:bezier_pieces(patch)) {
        if (s.u1<u0 || s.u0>u1 || s.v1<v0 || s.v0>v1) continue;
        work.push_back(assemble(s,f));
        for (double x:work.back().c) large=std::max(large,std::abs(x));
    }
    if (work.empty() || !(large>0)) return out;
    // Rounding: every coefficient is a sum of products of the size of large; 1e-12 of that is well above the
    // rounding error (a filter, no tolerance: what falls within it counts as undecided and is subdivided
    // further).
    const double eps=1e-12*large;
    int budget=20000;
    std::vector<PolyPatch> sheet;
    while (!work.empty()) {
        PolyPatch a=std::move(work.back());
        work.pop_back();
        if (a.u1<u0 || a.u0>u1 || a.v1<v0 || a.v0>v1) continue;
        double lo=1e300,hi=-1e300;
        for (double x:a.c) { lo=std::min(lo,x); hi=std::max(hi,x); }
        if (lo>eps || hi<-eps) continue;
        auto monotone=[&](int axis) {
            bool pos=true,neg=true;
            const int pi=axis==0?a.p:a.p+1,qj=axis==0?a.q+1:a.q;
            if ((axis==0?a.p:a.q)==0) return false;
            for (int i=0;i<pi;++i) for (int j=0;j<qj;++j) {
                const double d=axis==0?a.at(i+1,j)-a.at(i,j):a.at(i,j+1)-a.at(i,j);
                pos=pos && d>eps; neg=neg && d<-eps;
            }
            return pos || neg;
        };
        if (monotone(0) || monotone(1)) { sheet.push_back(std::move(a)); continue; }
        if (--budget<0 || (a.u1-a.u0)<1e-9 || (a.v1-a.v0)<1e-9) {
            out.decided=false;
            out.reason="closed intersection loop cannot be excluded (a touching: critical point on the intersection curve)";
            return out;
        }
        auto [l,r]=part(a,(a.u1-a.u0)>=(a.v1-a.v0)?0:1);
        work.push_back(std::move(l));
        work.push_back(std::move(r));
    }
    // Crossings of f = 0 with the edges of the active leaves.
    int nwork=200000;
    for (auto& a:sheet) {
        for (int z=0;z<4;++z) {
            std::vector<double> b;
            const bool along_u=z<2;               // edge v = fixed (row j), along u
            const int fixed=z%2?(along_u?a.q:a.p):0;
            if (along_u) for (int i=0;i<=a.p;++i) b.push_back(a.at(i,fixed));
            else for (int j=0;j<=a.q;++j) b.push_back(a.at(fixed,j));
            std::vector<double> ts;
            if (along_u) zeros(b,a.u0,a.u1,eps,0,ts,nwork);
            else zeros(b,a.v0,a.v1,eps,0,ts,nwork);
            for (double t:ts) {
                const std::array<double,2> q=along_u?std::array<double,2>{t,fixed?a.v1:a.v0}:std::array<double,2>{fixed?a.u1:a.u0,t};
                if (q[0]<u0 || q[0]>u1 || q[1]<v0 || q[1]>v1) continue;
                bool al=false;
                for (auto& x:out.points) al=al || (std::abs(x[0]-q[0])<=1e-12 && std::abs(x[1]-q[1])<=1e-12);
                if (!al) out.points.push_back(q);
            }
        }
    }
    if (nwork<0) { out.decided=false; out.reason="closed intersection loop: too many crossings with the subdivision"; }
    return out;
}
}
