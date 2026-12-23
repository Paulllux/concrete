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
// critical point. Two patches without an implicit form: loop_lines, on their normals.
#include "boolean/patches.h"
#include "core/libm.h"
#include "nurbs/box_tree.h"
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <limits>
#include <memory>
#include <vector>

namespace wkern::patches {
using free11::Patch;
using free11::P;
using free11::pi;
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

// ---- two patches, neither with an implicit form
// The tangent of an intersection curve is na x nb. If the normals na of one piece and nb of the other stay within cones of half-angles
// a and b whose axes make an angle g with a + b < g < pi - (a + b), then na x nb has a positive component along the cross product d of
// the axes everywhere: projected on the plane of the axes a vector turns no further from its axis than its cone allows. The curve only
// goes forward along d and cannot close. (Sederberg and Meyers 1988 for the cones; the direction d makes the argument hold for one
// curve on its own, without a condition on the normals within one patch.)
struct Cone { P axis; double angle=pi; };
double angle_between(P a,P b) { return dmath::atan2(norm(cross(a,b)),dot(a,b)); }
// A cone around directions; their combinations with positive coefficients lie in it as well (half-angle below a right angle).
Cone cone_around(const std::vector<P>& d) {
    double most=0;
    for (P x:d) most=std::max(most,norm(x));
    Cone c;
    if (!(most>0)) return c;
    P sum;
    for (P x:d) if (const double n=norm(x); n>1e-13*most) sum=sum+x/n;
    if (!(norm(sum)>0)) return c;
    c.axis=sum/norm(sum);
    double angle=0;
    for (P x:d) if (norm(x)>1e-13*most) angle=std::max(angle,angle_between(c.axis,x));
    if (angle<pi/2) c.angle=angle;
    return c;
}
// W^2 times the derivative along u of a rational piece is a combination with positive coefficients of w1 w2 (P2 - P1), with the row of
// P2 after that of P1; two pairs with their columns exchanged have the same coefficient, so they count as one vector.
Cone tangents(const std::vector<std::vector<H>>& h,int axis) {
    const std::size_t m=axis==0?h.size():h[0].size(),n=axis==0?h[0].size():h.size();
    auto at=[&](std::size_t i,std::size_t j)->const H& { return axis==0?h[i][j]:h[j][i]; };
    auto from_to=[](const H& a,const H& b) { return P{a[3]*b[0]-b[3]*a[0],a[3]*b[1]-b[3]*a[1],a[3]*b[2]-b[3]*a[2]}; };
    std::vector<P> d;
    for (std::size_t i=0;i<m;++i) for (std::size_t i2=i+1;i2<m;++i2) for (std::size_t j=0;j<n;++j) for (std::size_t j2=j;j2<n;++j2)
        d.push_back(j==j2?from_to(at(i,j),at(i2,j)):from_to(at(i,j),at(i2,j2))+from_to(at(i,j2),at(i2,j)));
    return cone_around(d);
}
// The normals of a piece: unit vectors within r1 and r2 of the axes t1 and t2 have a cross product within r1 + r2 + r1 r2 of t1 x t2.
Cone normals(const std::vector<std::vector<H>>& h) {
    const Cone u=tangents(h,0),v=tangents(h,1);
    Cone c;
    if (u.angle>=pi/2 || v.angle>=pi/2) return c;
    const double r1=2*dmath::sin(u.angle/2),r2=2*dmath::sin(v.angle/2),off=r1+r2+r1*r2;
    const P x=cross(u.axis,v.axis);
    const double s=norm(x);
    if (!(off<s)) return c;
    c.axis=x/s;
    c.angle=dmath::asin(off/s);
    return c;
}
// De Casteljau: a piece before and after parameter t along u (axis 0) or v (axis 1).
std::pair<Piece,Piece> divided(const Piece& s,int axis,double t) {
    Piece l=s,r=s;
    const std::size_t m=s.h.size(),k=s.h[0].size(),last=(axis==0?m:k)-1;
    const double x=axis==0?(t-s.u0)/(s.u1-s.u0):(t-s.v0)/(s.v1-s.v0);
    auto row=[&](auto& p,std::size_t i,std::size_t j)->auto& { return axis==0?p.h[i][j]:p.h[j][i]; };
    for (std::size_t j=0;j<(axis==0?k:m);++j) {
        std::vector<H> b;
        for (std::size_t i=0;i<=last;++i) b.push_back(row(s,i,j));
        for (std::size_t c=0;c<=last;++c) {
            row(l,c,j)=b[0]; row(r,last-c,j)=b[last-c];
            for (std::size_t i=0;i+c<last;++i) for (std::size_t d=0;d<4;++d) b[i][d]=(1-x)*b[i][d]+x*b[i+1][d];
        }
    }
    if (axis==0) l.u1=r.u0=t; else l.v1=r.v0=t;
    return {std::move(l),std::move(r)};
}
// A piece of a patch with its box, its normals and, when asked for, its halves.
struct Node {
    Piece s;
    box_tree::Box box;
    Cone n;
    double size=0;
    int longest=0; // the parameter along which it is halved
    std::unique_ptr<Node> half[2];
    explicit Node(Piece piece):s(std::move(piece)) {
        const std::size_t m=s.h.size(),k=s.h[0].size();
        auto at=[&](std::size_t i,std::size_t j) { const H& q=s.h[i][j]; return P{q[0]/q[3],q[1]/q[3],q[2]/q[3]}; };
        double along[2]={0,0},bend[2]={0,0};
        for (std::size_t i=0;i<m;++i) for (std::size_t j=0;j<k;++j) {
            box.take(at(i,j));
            if (i) along[0]=std::max(along[0],norm(at(i,j)-at(i-1,j)));
            if (j) along[1]=std::max(along[1],norm(at(i,j)-at(i,j-1)));
            if (i>1) bend[0]=std::max(bend[0],norm(at(i,j)-at(i-1,j)*2+at(i-2,j)));
            if (j>1) bend[1]=std::max(bend[1],norm(at(i,j)-at(i,j-1)*2+at(i,j-2)));
        }
        size=norm(box.hi-box.lo);
        n=normals(s.h);
        // As long as the normals spread, across the bend; after that across the length.
        const double* by=n.angle>.3 && std::max(bend[0],bend[1])>1e-9*size?bend:along;
        longest=by[0]*double(m-1)>=by[1]*double(k-1)?0:1;
    }
    Node& part(int side) {
        if (!half[0]) {
            auto [l,r]=divided(s,longest,longest==0?(s.u0+s.u1)/2:(s.v0+s.v1)/2);
            half[0]=std::make_unique<Node>(std::move(l));
            half[1]=std::make_unique<Node>(std::move(r));
        }
        return *half[side];
    }
    // How far the piece can stray from a plane, at least a twentieth of its size: the piece that strays most is halved first.
    double stray() const { return size*std::max(n.angle,.05); }
    bool small() const { return s.u1-s.u0<1e-9 || s.v1-s.v0<1e-9; }
};
// The two pieces lie on either side of a plane across n.
bool apart_along(const Node& a,const Node& b,P n) {
    double lo[2]={1e300,1e300},hi[2]={-1e300,-1e300};
    for (int z=0;z<2;++z) for (auto& row:(z?b:a).s.h) for (auto& q:row) {
        const double d=(q[0]*n.x+q[1]*n.y+q[2]*n.z)/q[3];
        lo[z]=std::min(lo[z],d); hi[z]=std::max(hi[z],d);
    }
    const double noise=1e-14*(std::max(std::abs(hi[0]),std::abs(lo[0]))+std::max(std::abs(hi[1]),std::abs(lo[1])));
    return lo[0]>hi[1]+noise || lo[1]>hi[0]+noise;
}
// The side of a piece where the parameter `axis` is fixed at its start or end, as a curve.
LoopLine side_of(const Piece& s,int axis,bool end) {
    LoopLine r;
    r.axis=axis;
    r.fixed=axis==0?(end?s.u1:s.u0):(end?s.v1:s.v0);
    r.t0=axis==0?s.v0:s.u0; r.t1=axis==0?s.v1:s.u1;
    const std::size_t n=axis==0?s.h[0].size():s.h.size(),fixed=!end?0:axis==0?s.h.size()-1:s.h[0].size()-1;
    r.k.g=int(n)-1;
    r.k.k.assign(2*n,0.);
    std::fill(r.k.k.begin()+std::ptrdiff_t(n),r.k.k.end(),1.);
    for (std::size_t j=0;j<n;++j) {
        const H& q=axis==0?s.h[fixed][j]:s.h[j][fixed];
        r.k.p.push_back({q[0]/q[3],q[1]/q[3],q[2]/q[3]});
        r.k.w.push_back(q[3]);
    }
    return r;
}
// How far the two pieces reach into each other across n.
double overlap_along(const Node& a,const Node& b,P n) {
    double lo[2]={1e300,1e300},hi[2]={-1e300,-1e300};
    for (int z=0;z<2;++z) for (auto& row:(z?b:a).s.h) for (auto& q:row) {
        const double d=(q[0]*n.x+q[1]*n.y+q[2]*n.z)/q[3];
        lo[z]=std::min(lo[z],d); hi[z]=std::max(hi[z],d);
    }
    return std::min(hi[0],hi[1])-std::max(lo[0],lo[1]);
}
struct LoopSearch {
    // A piece of a with the pieces b it meets, and a spot of such pieces: how far they overlap, the largest angle between their normals and
    // how fast the normals turn.
    struct Spot {
        box_tree::Box box;
        double size=0,overlap=0,between=0,spread=0;
        void take(const Spot& t) {
            box.take(t.box);
            size=std::max(size,t.size); overlap=std::max(overlap,t.overlap); between=std::max(between,t.between); spread=std::max(spread,t.spread);
        }
        double width() const { return norm(box.hi-box.lo); }
        // How deep the surfaces can reach into each other inside a loop in here. On the loop they meet, and from there they part no faster
        // than their normals differ.
        double depth() const { const double w=width(); return overlap+w*(between+w*spread); }
    };
    double rounding=0; // of a control point, amply: pieces that overlap no more than this cannot be told apart by dividing further
    static constexpr unsigned crossing=1,touching=2;
    LoopLines out;
    std::vector<Spot> touches,crossings;
    int budget=40000;
    void undecided() { out.decided=false; out.reason="closed intersection loop cannot be excluded (the surfaces touch, or nearly)"; }
    static Spot spot(const Node& a,const std::vector<Node*>& near) {
        Spot t;
        t.box=a.box;
        t.size=a.size;
        for (const Node* q:near) {
            const double g=angle_between(a.n.axis,q->n.axis);
            t.take({q->box,q->size,overlap_along(a,*q,a.n.axis),std::min(g,pi-g),(a.n.angle+q->n.angle)/std::min(a.size,q->size)});
        }
        return t;
    }
    // The pieces of b that a may meet.
    static std::vector<Node*> meeting(const Node& a,const std::vector<Node*>& b) {
        std::vector<Node*> near;
        for (Node* q:b) {
            if (!box_tree::touches(a.box,q->box,0)) continue;
            if ((a.n.angle<pi/2 && apart_along(a,*q,a.n.axis)) || (q->n.angle<pi/2 && apart_along(a,*q,q->n.axis))) continue;
            near.push_back(q);
        }
        return near;
    }
    // The pieces that stray furthest from a plane in halves, the others as they are.
    static std::vector<Node*> halved(const std::vector<Node*>& near,double most) {
        std::vector<Node*> b;
        for (Node* q:near)
            if (q->stray()>=.5*most) { b.push_back(&q->part(0)); b.push_back(&q->part(1)); }
            else b.push_back(q);
        return b;
    }
    static double most_stray(const std::vector<Node*>& near) {
        double most=0;
        for (const Node* q:near) most=std::max(most,q->stray());
        return most;
    }
    // Do they still meet after a few more halvings? Beside a touch point pieces of every size turn away from each other without meeting.
    static bool meets(Node& a,const std::vector<Node*>& b,int levels) {
        const auto near=meeting(a,b);
        if (near.empty() || !levels) return !near.empty();
        const double most=most_stray(near);
        if (a.stray()>=most) return meets(a.part(0),near,levels-1) || meets(a.part(1),near,levels-1);
        return meets(a,halved(near,most),levels-1);
    }
    // Does the intersection with the pieces b run through a (crossing), do they touch in it, or neither? The dividing lines that a closed
    // loop has to cross are then in out. Not those between two pieces that only touch: see settle.
    unsigned active(Node& a,std::vector<Node*> b) {
        while (out.decided) {
            const auto near=meeting(a,b);
            if (near.empty()) return 0;
            // One cone around the normals of all pieces b.
            Cone c;
            P sum;
            double widest=0;
            const double most=most_stray(near);
            for (Node* q:near) { widest=std::max(widest,q->n.angle); sum=sum+q->n.axis; }
            const bool cones=a.n.angle<pi/2 && widest<pi/2 && norm(sum)>0;
            if (cones) {
                c.axis=sum/norm(sum);
                c.angle=0;
                for (Node* q:near) c.angle=std::max(c.angle,angle_between(c.axis,q->n.axis)+q->n.angle);
                const double g=angle_between(a.n.axis,c.axis),both=a.n.angle+c.angle+1e-9;
                if (c.angle<pi/2 && both<g && g<pi-both) {
                    if (!meets(a,near,8)) return 0;
                    crossings.push_back(spot(a,near));
                    return crossing;
                }
            }
            budget-=int(near.size());
            if (cones) if (const Spot t=spot(a,near); t.overlap<=rounding && t.depth()<=.01*nurbs::Solid::resolution) {
                touches.push_back(t);
                return touching;
            }
            if (budget<0 || a.small() || std::any_of(near.begin(),near.end(),[](Node* q) { return q->small(); })) {
                if (environment_set("WKERN_ROUND_TRACE")) {
                    std::fprintf(stderr,"loops: undecided, budget %d, piece (%g..%g, %g..%g) size %g cone %g against %zu pieces\n",budget,a.s.u0,a.s.u1,a.s.v0,a.s.v1,a.size,a.n.angle,near.size());
                    for (std::size_t i=0;i<near.size() && i<4;++i)
                        std::fprintf(stderr,"   piece (%g..%g, %g..%g) size %g cone %g, normals %g apart\n",near[i]->s.u0,near[i]->s.u1,near[i]->s.v0,near[i]->s.v1,near[i]->size,
                                     near[i]->n.angle,angle_between(a.n.axis,near[i]->n.axis));
                }
                undecided();
                return 0;
            }
            if (a.stray()>=most) {
                const unsigned l=active(a.part(0),near),r=active(a.part(1),near);
                if (l && r && ((l|r)&crossing)) out.lines.push_back(side_of(a.part(0).s,a.longest,true));
                return l|r;
            }
            b=halved(near,most);
        }
        return 0;
    }
    // A loop that crosses none of the lines lies inside one connected spot of touching pieces. If its depth is within the resolution of the
    // solid, that is a point where the surfaces touch, and a touch point is no curve. Pieces of nearly that size beside it, in which the
    // normals did decide, belong to the spot; if the intersection goes on from there, it is no touch point.
    void settle() {
        if (!touches.empty()) settle_touches();
        for (auto& t:crossings) out.pieces.push_back(t.box);
    }
    void settle_touches() {
        std::vector<Spot> spots;
        auto merge=[&](Spot t) {
            for (std::size_t i=0;i<spots.size();)
                if (box_tree::touches(t.box,spots[i].box,1e-12)) {
                    t.take(spots[i]);
                    spots.erase(spots.begin()+std::ptrdiff_t(i));
                    i=0;
                } else ++i;
            spots.push_back(t);
        };
        auto beside=[&](const Spot& t) { return std::any_of(spots.begin(),spots.end(),[&](const Spot& x) { return box_tree::touches(t.box,x.box,1e-12); }); };
        double largest=0;
        for (auto& t:touches) { largest=std::max(largest,t.size); merge(t); }
        for (bool more=true;more;) {
            more=false;
            for (std::size_t i=0;i<crossings.size();)
                if (crossings[i].size<=16*largest && beside(crossings[i])) {
                    merge(crossings[i]);
                    crossings.erase(crossings.begin()+std::ptrdiff_t(i));
                    more=true;
                } else ++i;
        }
        for (auto& t:crossings) if (beside(t)) undecided();
        for (auto& t:spots) {
            if (environment_set("WKERN_ROUND_TRACE")) std::fprintf(stderr,"loops: a spot %g mm wide, no deeper than %g mm\n",t.width(),t.depth());
            if (!(t.depth()<=nurbs::Solid::resolution)) undecided();
        }
    }
};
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

LoopLines loop_lines(const Patch& a,const Region& ra,const Patch& b,const Region& rb) {
    auto nodes=[](const Patch& l,const Region& r) {
        std::vector<std::unique_ptr<Node>> out;
        for (auto& s:bezier_pieces(l)) {
            if (s.u1<=r.u0 || s.u0>=r.u1 || s.v1<=r.v0 || s.v0>=r.v1) continue;
            if (s.u0<r.u0) s=divided(s,0,r.u0).second;
            if (s.u1>r.u1) s=divided(s,0,r.u1).first;
            if (s.v0<r.v0) s=divided(s,1,r.v0).second;
            if (s.v1>r.v1) s=divided(s,1,r.v1).first;
            out.push_back(std::make_unique<Node>(std::move(s)));
        }
        return out;
    };
    const auto na=nodes(a,ra),nb=nodes(b,rb);
    std::vector<Node*> all;
    for (auto& q:nb) all.push_back(q.get());
    LoopSearch search;
    double furthest=0;
    for (auto* n:{&na,&nb}) for (auto& q:*n) for (P p:{q->box.lo,q->box.hi}) furthest=std::max({furthest,std::abs(p.x),std::abs(p.y),std::abs(p.z)});
    search.rounding=64*std::numeric_limits<double>::epsilon()*furthest;
    std::vector<std::pair<const Piece*,unsigned>> through;
    for (auto& q:na) if (const unsigned z=search.active(*q,all)) through.push_back({&q->s,z});
    search.settle();
    // The knot lines between two pieces that the intersection runs through.
    for (auto& [p,zp]:through) for (auto& [q,zq]:through) {
        if (!((zp|zq)&LoopSearch::crossing)) continue;
        const Piece &s=*p,&t=*q;
        if (s.u1==t.u0 && s.v0==t.v0) search.out.lines.push_back(side_of(s,0,true));
        if (s.v1==t.v0 && s.u0==t.u0) search.out.lines.push_back(side_of(s,1,true));
    }
    return std::move(search.out);
}
}
