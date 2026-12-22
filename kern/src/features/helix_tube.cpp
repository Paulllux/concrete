// Tube along a helix with half spheres at the ends: mesh, sizes and STEP.
#include "features/profile_sweep.h"
#include "core/libm.h"

namespace wkern::sweep {
using namespace feat;
namespace {

// u is radial, v = u × tangent. The order (path, profile angle) thus gives an outward normal. Only the output
// works in double.
struct Screw {
    Vec base;
    double angle0, radius, pitch, windings, tube, horizontal, vertical;

    auto slice(double t, double along=0) const {
        const double a=angle0+6.2831853071795864769*std::remainder(t,1.);
        const double x=dmath::cos(a), y=dmath::sin(a), z=base[2]+pitch*t+along*vertical;
        return [=](double u, double v) -> Vec {
            const double transverse=along*horizontal-v*vertical;
            return {base[0]+(radius+u)*x-transverse*y,
                    base[1]+(radius+u)*y+transverse*x,
                    z+v*horizontal};
        };
    }

    Vec point(double t, double u, double v, double along=0) const {
        return slice(t,along)(u,v);
    }
};

void tube_mesh(const Screw& b, bool sphere, Mesh& mesh) {
    const int n=std::max(1,int(std::ceil(120*b.windings)));
    constexpr Id count=24;
    constexpr double angle=6.2831853071795864769/count;
    // Every cross section as a regular polygon of equal area: count × radius² × sin(angle) / 2 = pi × tube².
    // With 24 sides the circumradius stays below 1.006 times the tube radius, within the 1% clearance in the
    // check for double covering.
    const double radius=b.tube*std::sqrt(angle/dmath::sin(angle));
    double x[count], y[count];
    for (Id j=0;j<count;++j) {
        x[j]=dmath::cos(j*angle);
        y[j]=dmath::sin(j*angle);
    }
    const int cap=sphere ? count/2 : 1;
    const Id knots=(n+2*cap-1)*count;
    mesh.samples.reserve(knots+2);
    mesh.triangles.reserve(2*knots);
    // On the half spheres the parallel shifts along the end tangent.
    for (int i=1-cap;i<n+cap;++i) {
        const int k=std::clamp(i,0,n);
        const double h=angle*(i-k)/2, r=radius*dmath::cos(h), d=b.tube*dmath::sin(h);
        const auto point=b.slice(b.windings*k/n,d);
        const Id row=Id(mesh.samples.size());
        for (Id j=0;j<count;++j) {
            mesh.samples.push_back(point(r*x[j],r*y[j]));
            if (!row) continue;
            const Id a=row+j, z=row+(j+1)%count;
            mesh.triangles.push_back({a-count,a,z});
            mesh.triangles.push_back({a-count,z,z-count});
        }
    }
    const double d=sphere ? b.tube : 0.;
    mesh.samples.push_back(b.point(0,0,0,-d));
    mesh.samples.push_back(b.point(b.windings,0,0,d));
    for (Id j=0;j<count;++j) {
        const Id k=(j+1)%count, last=knots-count;
        mesh.triangles.push_back({j,k,knots});
        mesh.triangles.push_back({last+k,last+j,knots+1});
    }
    for (auto& p:mesh.samples) for (double& coord:p) coord*=1000;
}

// Does no point lie in two normal disks (radius r) of the helix g(t) = (R cos t, R sin t, h t), 0 <= t <= T? With L
// = |g'|, |g''| = R, the radius of curvature rho = L^2 / R and the chord k(d) = |g(t + d) - g(t)|^2 = 2 R^2 (1 - cos d)
// + h^2 d^2 two proofs, each for r < rho:
// - Near and far. If the disks at t and s = t + d meet in x, then f(tau) = |x - g(tau)|^2 / 2 has a critical point in t
//   and in s. f'' = L^2 - (x - g).g'' >= L^2 - R |x - g(tau)| and |x - g(tau)| <= r + L d / 2 between t and s: for
//   r + L d / 2 < rho f is strictly convex and that is impossible. So d >= d0 = 2 (rho - r) / L, and also k(d) <= 4 r^2,
//   so d <= 2r / h. Prove that k(d) > 4 r^2 on [d0, min(T, 2r/h)]. This holds for half spheres at the ends too (there
//   f'(t) >= 0 >= f'(s)).
// - The whole helix (disks only: flat ends). Let the radius grow until disks of the infinite helix first meet, at r*; the
//   screw motion maps the helix to itself, so there is a first pair. Below rho the disks fill space without folding, so x
//   lies on both rims (inside one of them they would have met before) and the tube surface touches itself in x: the
//   normals are opposite, and the chord 2 r* is perpendicular to the helix at both ends, k'(d) = 0. So the tube is free if
//   k(d) > 4 r^2 wherever k'(d) / 2 = R^2 sin d + h^2 d vanishes; that needs sin d < 0, so d > pi. (Litherland, Simon,
//   Durumeric and Rawdon 1999, Thickness of knots; Gonzalez and Maddocks 1999, Global curvature.)
// By halving, with a lower bound of k per subinterval (1 - cos is there at least 1 - the largest cos of the interval,
// h^2 d^2 at least that at the start) and k'(d) / 2 within L^2 (b - a) / 2 of its value in the middle. Doubles with a
// margin of 1e-9 (far above the rounding error of these expressions); if it does not succeed within 2^20 subintervals,
// unproven.
bool disks_free(double R, double h, double r, double T, bool flat) {
    if (!(R>0 && h>0 && r>0 && T>0)) return false;
    const double L2=R*R+h*h, L=dmath::hypot(R,h), rho=L2/R;
    if (!(r<rho*(1-1e-9))) return false;
    const double bound=4*r*r*(1+1e-9);
    const double two_pi=6.283185307179586;
    auto proven=[&](double d0,double d1,bool whole) {
        if (d0>=d1) return true;
        std::vector<std::pair<double,double>> stack{{d0,d1}};
        long long work=0;
        while (!stack.empty()) {
            auto [a,b]=stack.back();
            stack.pop_back();
            if (++work>(1<<20)) return false;
            // the largest cos on [a, b]: 1 if a multiple of 2 pi lies in it
            const double k=std::ceil(a/two_pi);
            const double maxcos=k*two_pi<=b?1.:std::max(dmath::cos(a),dmath::cos(b));
            if (2*R*R*(1-maxcos)+h*h*a*a>bound) continue;
            const double m=(a+b)/2;
            if (whole && std::abs(R*R*dmath::sin(m)+h*h*m)>L2*((b-a)/2+1e-9*b)) continue;
            if (!(b-a>1e-12*d1)) return false;
            stack.push_back({m,b});
            stack.push_back({a,m});
        }
        return true;
    };
    const double far=2*r/h;
    return proven(2*(rho-r)/L,std::min(T,far),false) || (flat && proven(two_pi/2,far,true));
}

struct Slice {
    P c, tangent;
    std::array<P,4> edge;
};

void tube_step(const Screw& b, const Recipe& o, const P& base, const P& begin,
              const R& radius, const R& r, const R& length, Model& m) {
    // The three control points of the rational quarter circle turn along. Their weights are constant, z is
    // linear. On [-1,1] the monic knot polynomial of the 10 Lobatto points is (x²-1) U8 / 256, at most 1/256 in
    // absolute value. The tenth derivative in x has norm at most (radius + sqrt(2) r) (pi/12)^10 for steps <=
    // 30°.
    const int n=std::max(1,int(std::ceil(12*b.windings)));
    const R a=pi()/12, a2=a*a, a4=a2*a2;
    if (12*o.windings>n || (radius+2*r)*a4*a4*a2*100000000000LL>256*3628800)
        throw Unsupported("interpolation error of the helix in STEP not bounded to 1e-11 mm");
    const P transverse=cross(axis(2),begin);
    auto slice=[&](int i) {
        const R t=o.windings*i/n;
        const R angle=2*pi()*(t-int(ben(t)+.5));
        const P u=cos(angle)*begin+sin(angle)*transverse;
        const P c=base+radius*u+(o.pitch*t)*axis(2);
        const P tangent=(2*pi()*radius*cross(axis(2),u)+o.pitch*axis(2))/length;
        const P v=cross(u,tangent);
        return Slice{c,tangent,{c+r*u,c+r*v,c-r*u,c-r*v}};
    };
    auto cap=[&](const Slice& s,int sense) {
        feat::Loop edge;
        for (auto& p:s.edge) edge.push_back(arc(p,s.c));
        if (sense>0) edge=times(edge);
        if (o.ending=="flat") m.face(std::move(edge));
        else {
            const auto pole=arc(s.c+sense*r*s.tangent,s.c);
            for (int j=0;j<4;++j)
                m.sphere({edge[j],edge[(j+1)%4],pole},s.c,r);
        }
    };
    // One face around the whole tube: along the seam, around the end, back along the seam, around the begin.
    const auto left=slice(0),right=slice(n);
    auto point=[b](double t,double u,double v){return b.point(b.windings*t,b.tube*u,b.tube*v);};
    LoopEdge seam(left.edge[0]),back(right.edge[0]);
    seam.kind=back.kind="screw";
    seam.stretches=back.stretches=n;
    seam.track=[point](double t){return point(t,1,0);};
    back.track=[point](double t){return point(1-t,1,0);};
    feat::Loop around{seam};
    for (auto& p:right.edge) around.push_back(arc(p,right.c));
    around.push_back(back);
    for (int j=4;j>0;--j) around.push_back(arc(left.edge[j%4],left.c));
    cap(left,-1);
    m.pieces.push_back({"tube",{},{},r,0,{std::move(around)},m.part,{},point});
    cap(right,1);
}
} // namespace

void helix(const Recipe& o, Model& m, Mesh& mesh, bool with_step) {
    if (o.path.size()!=2 || o.path[1]!=axis(2) || o.orientation!="perpendicular" || o.addition ||
        o.profile.size()!=1 || o.profile[0].points.size()!=1 || !o.end_profile.empty() ||
        (o.ending!="flat" && o.ending!="sphere"))
        throw Unsupported("helix needs one perpendicular disk about a vertical axis");
    const P start=o.profile[0].points[0], base{o.path[0][0],o.path[0][1],start[2]};
    const R r=o.profile[0].radius, radius=norm(start-base);
    if (r<=0 || o.windings<=0 || o.windings>80)
        throw Unsupported("invalid tube radius or number of turns outside (0,80]");
    // For double covering of x at t<s, f=|x-c|²/2 has f'(t)>=0 and f'(s)<=0, also on the outer half spheres.
    // The pitch excludes s-t>=pi. For s-t<pi x (relative to the axis) projects positively onto both radial
    // directions and so also onto all in between. Then f''=h²+radius*(x.u)>0, h=pitch/2pi. Also leave room for
    // the circumradius of the STL polygon. Otherwise the general proof for the normal disks (disks_free), with
    // 1% room for the STL polygon.
    if ((100*radius<=101*r || 100*abs(o.pitch)<=404*r) &&
        !disks_free(ben(radius),std::abs(ben(o.pitch))/6.283185307179586,1.01*ben(r),6.283185307179586*ben(o.windings),o.ending=="flat"))
        throw Unsupported("free turns of the helix not proven");
    const R perimeter=2*pi()*radius, length=root(perimeter*perimeter+o.pitch*o.pitch);
    const R path_length=o.windings*length, disk=pi()*r*r;
    // The radius of curvature is at least the path radius. The factor 1+kappa*u is positive and the linear term
    // vanishes on disk and circle.
    const bool sphere=o.ending=="sphere";
    m.volume=disk*path_length+(sphere ? 4*r*disk/3 : R(0));
    m.area=2*pi()*r*path_length+(sphere ? 4 : 2)*disk;
    const P u=(start-base)/radius;
    const Screw b{{ben(base[0]),ben(base[1]),ben(base[2])},
                    dmath::atan2(ben(u[1]),ben(u[0])),ben(radius),ben(o.pitch),ben(o.windings),
                    ben(r),ben(perimeter/length),ben(o.pitch/length)};
    if (with_step) tube_step(b,o,base,u,radius,r,length,m);
    else tube_mesh(b,sphere,mesh);
}
} // namespace wkern::sweep
