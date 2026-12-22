// Rolling ball fillet between a free roof z = h(x,y) and an upright wall, as a NURBS patch.
#include "nurbs/lobatto_fit.h"
#include "core/libm.h"

namespace wkern::nurbs {
namespace {

// Rotate the parameter rectangle so that the edge to process becomes v=0.
Patch choose_edge(const Patch& l,int nr) {
    l.check();
    require(nr>=0 && nr<4 && l.p.size()==std::size_t(l.gu+1) && l.p[0].size()==std::size_t(l.gv+1),
        "choose one of the four edges of a Bezier roof");
    Patch q=l;
    if (nr%2) {
        std::swap(q.gu,q.gv);
        std::swap(q.ku,q.kv);
        q.p.assign(q.gu+1,std::vector<P>(q.gv+1));
        q.w.assign(q.gu+1,Row(q.gv+1));
    }
    for (int i=0;i<=q.gu;++i) for (int j=0;j<=q.gv;++j) {
        int u=nr==0?i:nr==1?l.gu-j:nr==2?l.gu-i:j;
        int v=nr==0?j:nr==1?i:nr==2?l.gv-j:l.gv-i;
        require(l.w[u][v]==1,"rolling ball on a rational roof not yet supported");
        q.p[i][j]=l.p[u][v];
        q.w[i][j]=1;
    }
    return q;
}

P on_height(P p,double z) { return {p.x,p.y,z}; }

// A ball touches the roof z=h(x,y) and the upright wall y=0. The chosen local x axis runs along the foot of
// that wall. The adjacent walls clip the envelope, not the path of the centers.
struct RollingTrack {
    const Patch& l;
    double r,b,d;
    P o,ex,ey;
    RollingTrack(const Patch& roof,double floor_slab,double radius):l(roof),r(radius) {
        o=on_height(l.p[0][0],0);
        ex=on_height(l.p.back()[0],0)-o;
        ey=on_height(l.p[0].back(),0)-o;
        b=norm(ex);
        d=norm(ey);
        require(b>0 && r>0 && d>2*r,"not enough room for the rolling ball");
        ex=ex/b;
        ey=ey/d;
        require(cross(ex,ey).z>0 && instr::abs(dot(ex,ey))<1e-12,"non-rectangular roof projection");
        double low=l.p[0][0].z,px=0,xx=0,xy=0,yy=0;
        const int m=l.gu,n=l.gv;
        auto z=[&](int i,int j){return l.p[i][j].z;};
        for (int i=0;i<=m;++i) for (int j=0;j<=n;++j) {
            P p=l.p[i][j];
            require(norm(on_height(p,0)-o-ex*(b*i/m)-ey*(d*j/n))<1e-10,
                "the rolling ball needs an affine ground projection of the roof");
            low=std::min(low,p.z);
            if (i<m) px=std::max(px,m*instr::abs(z(i+1,j)-p.z)/b);
            if (i<m-1) xx=std::max(xx,m*(m-1)*instr::abs(z(i+2,j)-2*z(i+1,j)+p.z)/(b*b));
            if (j<n-1) yy=std::max(yy,n*(n-1)*instr::abs(z(i,j+2)-2*z(i,j+1)+p.z)/(d*d));
            if (i<m && j<n)
                xy=std::max(xy,m*n*instr::abs(z(i+1,j+1)-z(i,j+1)-z(i+1,j)+p.z)/(b*d));
        }
        // The sum of the absolute Bernstein functions of degree g on [-r/b,1+r/b] is at most f^g. The largest
        // absolute row sum K bounds the Hessian, also on the continuation beside the wall.
        const double f=1+2*r/b,extend=dmath::pow(f,m-1);
        const double K=extend*(std::max(xx/f,yy*f)+xy);
        require(low-r*px*extend>floor_slab+r,"the rolling arc can touch the floor");
        require(r*K<.4,"curvature too large for a unique rolling arc");
    }

    struct Touch { double h,p,q,L,N; }; // height, gradient and lengths of (1,p) and (1,p,q)

    Touch evaluate(double x,double y) const {
        // De Casteljau also outside [0,1]. The last difference gives the derivative in the corresponding
        // coordinate.
        auto sum=[](double* a,int n,double t,double length,double& derivative) {
            for (int k=n;k>1;--k)
                for (int i=0;i<k;++i) a[i]+=t*(a[i+1]-a[i]);
            derivative=n*(a[1]-a[0])/length;
            return a[0]+t*(a[1]-a[0]);
        };
        double z[16],zy[16],a[16],p,rest;
        for (int i=0;i<=l.gu;++i) {
            for (int j=0;j<=l.gv;++j) a[j]=l.p[i][j].z;
            z[i]=sum(a,l.gv,y/d,d,zy[i]);
        }
        double h=sum(z,l.gu,x/b,b,p),q=sum(zy,l.gu,x/b,b,rest);
        return {h,p,q,instr::sqrt(1+p*p),instr::sqrt(1+p*p+q*q)};
    }

    // The ball center C=(x+rp/N,r,h-r/N) moves along (1,0,p). The contact arc lies in the normal plane and is
    // described by C+r(-p sin(t)/L,-cos(t),sin(t)/L). Fix the abscissa X on the arc and solve for the touch
    // point (x,y,h) on the roof. Both normalized slopes are 1-Lipschitz. The iteration is contractive with
    // factor <= 2rK within |x-X| <= r and 0 <= y <= 2r.
    Touch touch_point(double X,double sine,bool on_roof) const {
        double x=X,y=r;
        for (int i=0;i<160;++i) {
            Touch a=evaluate(x,y);
            double xn=on_roof?X:X+r*a.p*(sine/a.L-1/a.N),yn=r*(1-a.q/a.N);
            if (instr::abs(xn-x)+instr::abs(yn-y)<=2e-14*r) return a;
            x=xn;
            y=yn;
        }
        throw Unsupported("touch point of the rolling ball does not converge sufficiently");
    }
    double bound(double u) const {
        auto a=touch_point(u*b,0,true);
        return r*(1-a.q/a.N)/d;
    }
    double angle(double u) const {
        auto a=touch_point(u*b,0,true);
        return dmath::atan2(a.L,a.q);
    }
    P arc(double u,double t) const {
        double s=dmath::sin(t);
        auto a=touch_point(u*b,s,false);
        return {u*b,r*(1-dmath::cos(t)),a.h+r*(s/a.L-1/a.N)};
    }
    P world(P p) const { return on_height(o+ex*p.x+ey*p.y,p.z); }
};

// Tensor interpolation on Lobatto points. Fit y and z, x is linear. The inner knots lie on the bounds of the
// Bézier pieces.
using namespace fitting;
Row knots(int n) {
    Row k(degree+1,0);
    for (int i=1;i<=n;++i) k.insert(k.end(),degree,double(i)/n);
    k.push_back(1);
    return k;
}

Patch fit(const RollingTrack& r,int t_now,int nv) {
    const Interpolation fit;
    Patch l{degree,degree,knots(t_now),knots(nv),{},{}};
    l.p.assign(degree*t_now+1,std::vector<P>(degree*nv+1));
    l.w.assign(l.p.size(),Row(l.p[0].size(),1));
    for (int a=0;a<t_now;++a) for (int b=0;b<nv;++b) {
        RowPoles between[degree+1];
        for (int i=0;i<=degree;++i) {
            double u=(a+fit.t[i])/t_now,t=r.angle(u);
            RowPoles p;
            for (int j=0;j<=degree;++j) p[j]=r.arc(u,t*((b+fit.t[j])/nv));
            auto q=fit.fit(p);
            for (int j=0;j<=degree;++j) between[j][i]=q[j];
        }
        for (int j=0;j<=degree;++j) {
            auto q=fit.fit(between[j]);
            for (int i=0;i<=degree;++i) {
                q[i].x=r.b*(a*degree+i)/(t_now*degree);
                l.p[a*degree+i][b*degree+j]=r.world(q[i]);
            }
        }
    }
    l.check();
    return l;
}

Patch approximate(const RollingTrack& r,double& error) {
    const double tol=std::min(1e-9,1e-8*r.r);
    for (int cells=1;cells<=64;cells*=2) {
        int n=std::min(cells,8),m=cells/n;
        auto l=fit(r,n,m);
        // Independent uniform grid, including the four edges and the inner knots. Measure the distance to the
        // rolling ball envelope.
        double max_error=0;
        constexpr int per_cell=2*degree+1;
        for (int i=0;i<=n*per_cell && max_error<tol;++i) {
            double u=double(i)/(n*per_cell),t=r.angle(u);
            for (int j=0;j<=m*per_cell;++j) {
                double v=double(j)/(m*per_cell);
                max_error=std::max(max_error,norm(l(u,v).p-r.world(r.arc(u,t*v))));
            }
        }
        if (max_error<tol) {
            error=std::max(error,max_error);
            return l;
        }
    }
    throw Unsupported("measured error of the rolling ball face exceeds the tolerance");
}
} // namespace

void roll_roof(Solid& g,const Patch& roof,double floor_slab,int nr,double radius) {
    Patch l=choose_edge(roof,nr);
    RollingTrack r(l,floor_slab,radius);
    Patch arc=approximate(r,g.deviation);
    g.append(arc);
    // The tangent curve on the roof is a shared edge. The other three edges of the roof stay exact partial
    // curves of the input.
    auto right=edge(part(l,0,r.bound(1)),1),left=edge(part(l,0,r.bound(0)),3);
    auto behind=edge(l,2);
    g.trim(l,{times(edge(arc,2)),right,behind,left});
    Loop lower;
    for (Loop upper:{Loop{edge(arc,0)},Loop{edge(arc,1),right},Loop{behind},Loop{left,edge(arc,3)}}) {
        P a=upper.front().p.front(),b=upper.back().p.back();
        P p=on_height(a,floor_slab),q=on_height(b,floor_slab);
        lower.push_back(line(p,q));
        upper.push_back(line(b,q));
        upper.push_back(times(lower.back()));
        upper.push_back(line(p,a));
        g.face(times(upper));
    }
    g.face(times(lower));
}
} // namespace wkern::nurbs
