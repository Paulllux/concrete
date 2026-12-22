// Recognizing quadrics on rational patches, and the common part of round patches.
#include "nurbs/nurbs.h"
#include "core/libm.h"

namespace wkern::nurbs {
namespace {
// Recognize a quadric on a rational patch. After multiplying by the square of the denominator every Bernstein
// coefficient of |P-C|²-r² must vanish. For a cylinder the z term drops out.
double binom(int n,int k) {
    double b=1;
    for (int i=1;i<=k;++i) b=b*(n+1-i)/i;
    return b;
}
void check_round(const Patch& l,P c,double r,bool sphere) {
    const int m=l.gu,n=l.gv;
    require(r>0 && m<=6 && n<=6,"invalid radius or degree too high for quadric recognition");
    std::vector<Row> sum(2*m+1,Row(2*n+1)),weight=sum;
    auto d=[&](int i,int j) {
        auto p=l.p[i][j]-c;
        if (!sphere) p.z=0;
        return p;
    };
    for (int i=0;i<=m;++i) for (int j=0;j<=n;++j)
        for (int a=0;a<=m;++a) for (int b=0;b<=n;++b) {
            double w=l.w[i][j]*l.w[a][b]*binom(m,i)*binom(m,a)*binom(n,j)*binom(n,b);
            sum[i+a][j+b]+=w*(dot(d(i,j),d(a,b))-r*r);
            weight[i+a][j+b]+=w;
        }
    for (int i=0;i<=2*m;++i) for (int j=0;j<=2*n;++j)
        require(std::abs(sum[i][j])<=1e-10*r*weight[i][j],"NURBS deviates from the round surface");
}

// Isolate a Bézier cell on both sides of fully inserted knots. Reparametrizing to [0,1] does not change the
// poles and weights.
Patch cell(const Patch& l,int u,int v) {
    auto knots=[](const Row& k,int i,int g) {
        require(k.at(i+1)==k.at(i+g) && k.at(i+g+1)==k.at(i+2*g) && k[i+g]<k[i+g+1],
            "incompletely inserted knot between round cells");
        Row r(g+1,0); r.resize(2*g+2,1); return r;
    };
    Patch s{l.gu,l.gv,knots(l.ku,u,l.gu),knots(l.kv,v,l.gv),{},{}};
    for (int i=u;i<=u+l.gu;++i) {
        s.p.emplace_back(l.p[i].begin()+v,l.p[i].begin()+v+l.gv+1);
        s.w.emplace_back(l.w[i].begin()+v,l.w[i].begin()+v+l.gv+1);
    }
    return s;
}
Curve arc(P c,P a,P b) {
    const P x=a-c,y=b-c;
    const double w=norm(x+y)/(2*norm(x));
    require(w>1e-6 && std::abs(norm(x)-norm(y))<1e-9,"invalid short circular arc");
    return bezier({a,c+(x+y)/ (2*w*w),b},{1,w,1});
}
void check_cells(const Patch& l) {
    l.check();
    require((l.p.size()-1)%l.gu==0 && (l.p.front().size()-1)%l.gv==0,
        "full circuit needs Bezier cells");
}
}

// Common part of two congruent patches that close around. The shift follows an equatorial axis of the pole net.
// The perpendicular bisector in the meridian gives the plane of the intersection circle. Both surfaces stay
// parts of the input splines.
void cut_rounded_patches(Solid& g,const Patch& l,P d) {
    check_cells(l);
    const auto& row=l.p.front();
    const P c=(row.front()+row.back())/2;
    const double r=norm(row.back()-c),h=norm(d)/2;
    require(h>0 && h<r && d.z==0,"no transverse intersection circle of shifted round patches");
    const P x=d/(2*h),z{0,0,1},y=cross(z,x);
    const double rho=std::sqrt((r-h)*(r+h));
    const P middle=c+d/2;
    for (int i=0;i<int(l.p.size())-1;i+=l.gu)
        for (int j=0;j<int(row.size())-1;j+=l.gv) {
            auto s=cell(l,i,j);
            check_round(s,c,r,true);
            P p=s(.5,.5).p-c;
            int sx=dot(p,x)>0?1:-1,sy=dot(p,y)>0?1:-1,sz=dot(p,z)>0?1:-1;
            // One quadrant of the equator and one of the meridian per cell. The three vertices together
            // determine the octant.
            auto angle=[&](P target) {
                for (int a:{0,s.gu}) for (int b:{0,s.gv})
                    if (norm(s.p[a][b]-target)<1e-9) return true;
                return false;
            };
            require(angle(c+x*(sx*r)) && angle(c+y*(sy*r)) && angle(c+z*(sz*r)),
                "displacement does not lie along a quadrant boundary of the closed face");
            const P axis=sx>0?c:c+d;
            if (sx<0) for (auto& pole_row:s.p) for (auto& q:pole_row) q=q+d;
            const P a=axis+x*(sx*r),b=middle+y*(sy*rho),e=middle+z*(sz*rho);
            Loop bound{arc(axis,a,b),arc(middle,b,e),arc(axis,e,a)};
            if (sx*sy*sz<0) bound=times(bound);
            auto jet=s(.5,.5);
            g.trim(s,bound,{},dot(cross(jet.du,jet.dv),jet.p-axis)<0);
        }
}

namespace {
Loop circle(P c,double r) {
    P x{r,0,0},y{0,r,0};
    Loop l;
    for (int i=0;i<4;++i) {
        l.push_back(arc(c,c+x,c+y));
        P p=x;
        x=y; y=p*(-1);
    }
    return l;
}
// Outer lateral of one height interval, including the transition from the previous radius. A jump gives a
// planar ring.
void band(Solid& g,P c,double r,double end,double prior) {
    auto lower=circle(c,r),upper=circle({c.x,c.y,end},r);
    if (!prior) g.face(times(lower));
    else if (prior<r) g.face(times(lower),{circle(c,prior)});
    else if (prior>r) g.face(circle(c,prior),{times(lower)});
    for (std::size_t i=0;i<lower.size();++i) {
        auto& a=lower[i]; auto& b=upper[i];
        g.cylinder(c,{0,0,1},r,{a,line(a.p.back(),b.p.back()),times(b),line(b.p.front(),a.p.front())});
    }
}
}

// Union of a cylinder with a coaxial ring volume. Check the surface as well as the full circuit and the whole
// height interval of the inner lateral before leaving out the shared boundary part.
void unite_coaxial(Solid& g,P base,double r,double top,const Patch& inner,
                       P outer,double R,double end) {
    check_cells(inner);
    require(base.x==outer.x && base.y==outer.y && base.z<=outer.z &&
        outer.z<end && end<=top && R>r && inner.gv==1 && inner.p.front().size()==2,
        "the ring must be coaxial and within the height of the cylinder");
    double rotation_angle=0;
    for (int i=0;i<int(inner.p.size())-1;i+=inner.gu) {
        auto s=cell(inner,i,0);
        check_round(s,base,r,false);
        for (int j=0;j<=s.gu;++j) {
            auto p=s.p[j][0],q=s.p[j][1];
            require(p.z==outer.z && q.z==end && p.x==q.x && p.y==q.y &&
                s.w[j][0]==s.w[j][1],"inner lateral has no matching rulings");
            if (j) {
                P a=s.p[j-1][0]-outer,b=p-outer;
                double angle=dmath::atan2(cross(a,b).z,dot(a,b));
                require(angle>0 && angle<pi,"no increasing circuit of the inner lateral");
                rotation_angle+=angle;
            }
        }
    }
    require(std::abs(rotation_angle-2*pi)<1e-12 && norm(inner.p.front()[0]-inner.p.back()[0])<1e-10,
        "inner lateral must close around exactly once");
    if (base.z<outer.z) band(g,base,r,outer.z,0);
    band(g,outer,R,end,base.z<outer.z?r:0);
    if (end<top) band(g,{base.x,base.y,end},r,top,R);
    g.face(circle({base.x,base.y,top},end<top?r:R));
}
}
