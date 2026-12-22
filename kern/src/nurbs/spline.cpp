// Spline route: mesh, quadrature and checks for shapes with cubic splines.
#include "core/instr.h"
#include "nurbs/spline.h"

namespace wkern::spline11 {

Id point(Mesh& mesh,V p) {
    Id i=Id(mesh.samples.size());
    mesh.samples.push_back({1000*p.x,1000*p.y,1000*p.z});
    return i;
}

void triangle(Mesh& mesh,Id a,Id b,Id c) {
    if (a!=b && b!=c && c!=a) mesh.triangles.push_back({a,b,c});
}

void quad(Mesh& mesh,Id a,Id b,Id c,Id d) {
    triangle(mesh,a,b,c);
    triangle(mesh,a,c,d);
}

void connect(Mesh& mesh,const Ring& lower,const Ring& upper) {
    require(lower.size()==upper.size() && lower.size()>=3,"unequal rings");
    for (std::size_t i=0;i<lower.size();++i) {
        auto j=(i+1)%lower.size();
        quad(mesh,lower[i],lower[j],upper[j],upper[i]);
    }
}

void fan(Mesh& mesh,const Ring& edge,Id middle,bool times) {
    for (std::size_t i=0;i<edge.size();++i) {
        Id a=edge[i],b=edge[(i+1)%edge.size()];
        if (times) std::swap(a,b);
        triangle(mesh,middle,a,b);
    }
}

namespace {
V casteljau(V* q,int n,double t) {
    while (--n>0) for (int i=0;i<n;++i) q[i]=(1-t)*q[i]+t*q[i+1];
    return q[0];
}

struct Node { double x,w; };
constexpr Node gl8[]={
    {0.18343464249564980,0.36268378337836198},{0.52553240991632899,0.31370664587788729},
    {0.79666647741362674,0.22238103445337447},{0.96028985649753623,0.10122853629037626}
};
constexpr Node gl16[]={
    {0.09501250983763744,0.18945061045506850},{0.28160355077925891,0.18260341504492359},
    {0.45801677765722739,0.16915651939500254},{0.61787624440264375,0.14959598881657673},
    {0.75540440835500303,0.12462897125553387},{0.86563120238783174,0.09515851168249278},
    {0.94457502307323258,0.06225352393864789},{0.98940093499164993,0.02715245941175409}
};

// Every call concerns one smooth piece. The caller splits beforehand at knots, changes of surface and vertical
// tangents. On halving, half of the absolute tolerance goes to each child.
double sum(const std::function<double(double)>& f,double a,double b,double tol,int depth) {
    const double m=(a+b)/2,h=(b-a)/2;
    auto gauss=[&](const auto& rule) {
        double s=0;
        for (auto k:rule) s+=k.w*(f(m-h*k.x)+f(m+h*k.x));
        return s*h;
    };
    const double low=gauss(gl8),high=gauss(gl16);
    require(std::isfinite(low) && std::isfinite(high),"invalid integrand");
    if (instr::abs(low-high)<=tol+1e-13*instr::abs(high)) return high;
    require(depth>0 && m!=a && m!=b,"quadrature does not converge sufficiently");
    return sum(f,a,m,tol/2,depth-1)+sum(f,m,b,tol/2,depth-1);
}
}

double integral(const std::function<double(double)>& f,double a,double b,double tol) {
    return a==b ? 0 : sum(f,a,b,tol,20);
}

V bezier(const std::vector<V>& p,double t) {
    require(!p.empty() && p.size()<=5,"unknown Bézier degree");
    V q[5];
    std::copy(p.begin(),p.end(),q);
    return casteljau(q,int(p.size()),t);
}

V derivative(const std::vector<V>& p,double t) {
    require(p.size()>=2 && p.size()<=5,"unknown Bézier degree");
    V q[4];
    int n=int(p.size())-1;
    for (int i=0;i<n;++i) q[i]=n*(p[i+1]-p[i]);
    return casteljau(q,n,t);
}

Result build(const Command& o) {
    const auto& r=o.sizes;
    Result m;
    try {
        if (o.kind=="prism") m=prism(r);
        else if (o.kind=="thicken_y" || o.kind=="g2_y") m=along_y(r,o.kind=="g2_y");
        else throw Unsupported("unknown spline operation");
    } catch (const std::out_of_range&) {
        throw Unsupported("no sizes in spline command");
    }
    // Margin on the relative stop threshold for the quadrature, the evaluation of the integrand and the
    // assembly of the pieces.
    if (m.error==0) m.error=2e-12*m.total_area;
    require(m.volume>0 && m.total_area>0 && std::isfinite(m.volume) &&
        std::isfinite(m.total_area) && m.error>=0 && m.error<=1e-8*m.total_area,
        "invalid measurement of free form");
    return m;
}

} // namespace wkern::spline11
