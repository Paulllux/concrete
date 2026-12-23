// See plane_curve.h.
#include "sweep/plane_curve.h"
#include "core/libm.h"
#include "core/instr.h"

namespace wkern::body_sweep {
namespace {
constexpr double end_tolerance=1e-3;             // mm along the surface; its square counts
double length(Xy a) { return dmath::hypot(a[0],a[1]); }
Xy operator-(Xy a,Xy b) { return {a[0]-b[0],a[1]-b[1]}; }
Xy operator+(Xy a,Xy b) { return {a[0]+b[0],a[1]+b[1]}; }
Xy operator*(double k,Xy a) { return {k*a[0],k*a[1]}; }
double dot(Xy a,Xy b) { return a[0]*b[0]+a[1]*b[1]; }
double cross(Xy a,Xy b) { return a[0]*b[1]-a[1]*b[0]; }
Xy tangent(const std::array<double,3>& g,double sense) {
    const double l=dmath::hypot(g[1],g[2]);
    require(l>0,"envelope: contact curve with a singular point");
    return {-sense*g[2]/l,sense*g[1]/l};
}
// To the curve along the gradient. False if that does not settle within `reach`.
bool settle(const PlaneFunction& f,Xy& q,double reach) {
    const Xy start=q;
    double last=1e300;
    for (int i=0;i<12;++i) {
        const auto g=f(q[0],q[1]);
        const double n=g[1]*g[1]+g[2]*g[2];
        if (!(n>0)) return false;
        const Xy d{-g[0]*g[1]/n,-g[0]*g[2]/n};
        q=q+d;
        if (length(q-start)>reach) return false;
        // Quadratic, so once it no longer gets better it is as good as it gets. Beyond a turn of the curve there may be nothing to find.
        const double l=length(d);
        if (l<1e-13*(1+length(q)) || (l>=.5*last && l<1e-6*reach)) return true;
        last=l;
    }
    return false;
}
}

std::vector<Xy> trace(const PlaneFunction& f,const std::vector<Xy>& nodes,std::size_t from,Xy inward,double step,std::size_t& to) {
    std::vector<Xy> r{nodes[from]};
    Xy q=r[0];
    auto g=f(q[0],q[1]);
    const double sense=dot(tangent(g,1),inward)>=0?1:-1;
    Xy d=tangent(g,sense);
    double h=.25*step;
    for (int n=0;n<20000;++n) {
        double nearest=1e300;
        for (std::size_t i=0;i<nodes.size();++i) if (i!=from) {
            const Xy e=nodes[i]-q;
            const double l=length(e);
            nearest=std::min(nearest,l);
            if (l>1.5*step || dot(e,d)<=0 || instr::abs(cross(d,e))>.08*l) continue;
            const Xy t=tangent(f(nodes[i][0],nodes[i][1]),sense);
            Xy m=.5*(q+nodes[i]);
            const Xy chord=m;
            if (dot(t,d)<.98 || !settle(f,m,.05*l) || length(m-chord)>.05*l) continue;
            r.push_back(nodes[i]);
            to=i;
            return r;
        }
        h=std::min({h,step,std::max(.7*nearest,1e-8)});
        for (;;) {
            if (!(h>1e-13*step)) throw Unsupported("envelope: contact curve cannot be followed from ("+std::to_string(nodes[from][0])+", "+std::to_string(nodes[from][1])+") past ("+std::to_string(q[0])+", "+std::to_string(q[1])+"), gradient "+std::to_string(g[1])+" "+std::to_string(g[2]));
            Xy p=q+h*d;
            if (settle(f,p,.3*h)) {
                const auto gp=f(p[0],p[1]);
                const Xy t=tangent(gp,sense);
                const double turn=instr::abs(cross(d,t));
                if (dot(d,t)>.9 && turn<.25) {
                    q=p; d=t;
                    r.push_back(q);
                    if (turn<.06) h*=1.6;
                    break;
                }
            }
            h*=.5;
        }
    }
    throw Unsupported("envelope: contact curve ends nowhere");
}

// By arc length, which belongs to the curve alone: between two traced points the curve is a graph over their chord, and there its
// length is an integral.
//
// The end points come from a neighbor (the edge of a face, a vertex), which knows them to the accuracy of the solid. Where g hardly
// changes along the surface that is a visible distance along the surface, though it moves the envelope by its square only. The arc
// runs from node to node: the curve itself plus a shift that is linear in the parameter.
Series<2> smooth_arc(const PlaneFunction& f,const std::vector<Xy>& traced,Xy scale,Xy shift) {
    const std::size_t n=traced.size();
    auto points=traced;
    std::array<Xy,2> off;
    for (std::size_t e=0;e<2;++e) {
        Xy& q=e?points.back():points.front();
        const Xy node=q;
        require(settle(f,q,end_tolerance),"envelope: end of a contact curve does not lie on it");
        off[e]=node-q;
    }
    // The point of piece i over the share x of its chord, and the length of the curve per unit of x there.
    auto over=[&](std::size_t i,double x,double* speed) {
        const Xy c=points[i+1]-points[i];
        const double l=length(c);
        const Xy m{-c[1]/l,c[0]/l};
        Xy q=points[i]+x*c;
        for (int k=0;k<20;++k) {
            const auto g=f(q[0],q[1]);
            const double across=g[1]*m[0]+g[2]*m[1],w=-g[0]/across;
            require(instr::abs(w)<=.5*l,"envelope: contact curve leaves its chord");
            q=q+w*m;
            if (speed) *speed=l*dmath::hypot(g[1],g[2])/instr::abs(across);
            if (instr::abs(w)<1e-11*l || instr::abs(w)<1e-15*(1+length(q))) break;
        }
        return q;
    };
    auto stretch=[&](std::size_t i,double x) {                 // Gauss-Legendre with 6 points: a piece turns by a quarter radian at most
        constexpr double z[3]={.2386191860831969,.6612093864662645,.9324695142031521},w[3]={.4679139345726910,.3607615730481386,.1713244923791704};
        double r=0,v=0;
        for (int k=0;k<3;++k) for (int side:{-1,1}) { over(i,.5*x*(1+side*z[k]),&v); r+=w[k]*v; }
        return .5*x*r;
    };
    std::vector<double> at{0};
    for (std::size_t i=0;i+1<n;++i) at.push_back(at.back()+stretch(i,1));
    const double whole=at.back();
    auto r=Series<2>::fit([&](double s) {
        if (s==0) return traced.front();
        if (s==1) return traced.back();
        const double l=s*whole;
        const auto i=std::min(std::max<std::size_t>(std::size_t(std::upper_bound(at.begin(),at.end(),l)-at.begin()),1),n-1)-1;
        double x=(l-at[i])/(at[i+1]-at[i]),v=1;
        for (int k=0;k<12;++k) {
            over(i,x,&v);
            const double d=(l-at[i]-stretch(i,x))/v;
            x+=d;
            if (instr::abs(d)*v<1e-13*(1+whole)) break;
        }
        return over(i,x,nullptr)+(1-s)*off[0]+s*off[1];
    },{0,1},2e-12,1e-6,"envelope: contact curve too rough for its interpolant");
    for (std::size_t j=0;j<2;++j) r.scale(j,scale[j],shift[j]);
    return r;
}
}
