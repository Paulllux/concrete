#include "blend/rolling_ball.h"
#include "boolean/patches.h"
#include "core/recipe_json.h"
#include <algorithm>
#include <cmath>
#include <functional>
#include <string>
#include <vector>
#include "core/libm.h"

// Thickening a region of a face along its normal: a relief or lug on a free face (route round).
//
//   ["thicken", {"regions": [{"face": point, "o": point, "axis": direction, "radius": r}, ...], "distance": d}]
//
// Per region "face" chooses the face of the solid (the face closest to that point; a B-spline face). The region is the
// piece of that face inside the cylinder r about the axis through o: the circle r about o perpendicular to the axis,
// projected along the axis onto the face (the intersection of face and cylinder). The tool is the solid between the
// offsets of that piece of face over -d/2 and d along the outward normal:
//   - upper face: the offset over d, a B-spline in the parameters of the face, fitted with C0 seams on the knot lines
//     of the face (the offset is only finitely smooth there) until the measured error is within the bound; the
//     boundary curve in the parameters is the same as on the face itself;
//   - side wall: the ruled surface along the normal over the boundary curve (its rulings are perpendicular to the
//     face);
//   - lower side: the offset over -d/2, inside the solid.
// The route unites it with the solid; the side wall meets the face in the boundary curve. With d < 0 the region is
// recessed: the tool lies between d and |d|/2 and is subtracted.
namespace wkern::rolling_ball {
namespace {
using free11::Jet;
constexpr double pi=3.14159265358979323846;
P unit(P a) { double l=norm(a); require(l>0,"thicken: zero direction"); return a/l; }
double det3(P a,P b,P c) { return dot(a,cross(b,c)); }
double number(const parameters::W& w) {
    require(w.kind=='#',"thicken: number expected");
    return std::stod(w.s);
}
P point(const parameters::W& w) {
    require(w.kind=='[' && w.a.size()==3,"thicken: point with three numbers expected");
    return {number(w.a[0]),number(w.a[1]),number(w.a[2])};
}

// The face of the hull closest to q: distance to the surface plus distance to the bounding box.
int choose_face(const Hull& r,P q) {
    int best=-1;
    double bd=1e300;
    for (std::size_t f=0;f<r.faces.size();++f) {
        const auto& v=r.faces[f];
        double d;
        try { P n; d=norm(v.d.foot(q,n,q)-q); } catch (const std::exception&) { continue; }
        P lo{1e300,1e300,1e300},hi{-1e300,-1e300,-1e300};
        for (auto& l:v.loops) for (int id:l) {
            const auto& e=r.edges[std::size_t(std::abs(id)-1)];
            for (int i=0;i<=8;++i) {
                P x=e.k(i/8.);
                lo={std::min(lo.x,x.x),std::min(lo.y,x.y),std::min(lo.z,x.z)};
                hi={std::max(hi.x,x.x),std::max(hi.y,x.y),std::max(hi.z,x.z)};
            }
        }
        P outer{std::max({0.,lo.x-q.x,q.x-hi.x}),std::max({0.,lo.y-q.y,q.y-hi.y}),std::max({0.,lo.z-q.z,q.z-hi.z})};
        d+=norm(outer);
        if (d<bd) { bd=d; best=int(f); }
    }
    return best;
}

struct Region {
    const Patch* L=nullptr;
    double sign=1;       // outward normal = sign * natural normal of the patch
    P o,a,e1,e2;          // circle about o in the plane (e1, e2), e1 x e2 = a along the outward normal
    double r=0;
    double uc=0,vc=0,hc=0; // projection of o along a onto the patch
    double u0=0,u1=1,v0=0,v1=1; // region of the patch
    double bound=0;       // allowed residual of the projection
};

// Newton for L(u, v) = q + h a (point of the patch seen along a).
bool project(const Region& g,P q,double& u,double& v,double& h) {
    for (int i=0;i<80;++i) {
        Jet j=(*g.L)(u,v);
        P f=q+g.a*h-j.p;
        if (norm(f)<=g.bound) return true;
        P c=g.a*-1.;
        double D=det3(j.du,j.dv,c);
        if (!(std::abs(D)>0)) return false;
        u=std::clamp(u+det3(f,j.dv,c)/D,g.u0,g.u1);
        v=std::clamp(v+det3(j.du,f,c)/D,g.v0,g.v1);
        h+=det3(j.du,j.dv,f)/D;
    }
    Jet j=(*g.L)(u,v);
    return norm(g.a*h+q-j.p)<=g.bound*100;
}

// Parameters on the patch of the point t (in [0, 1]) of the boundary curve; from the projection of o outward in four
// steps (without memory: the same t always gives the same point).
std::pair<double,double> edge_uv(const Region& g,double t) {
    const double th=t>=1?0:2*pi*t;
    P e=g.e1*dmath::cos(th)+g.e2*dmath::sin(th);
    double u=g.uc,v=g.vc,h=g.hc;
    for (int k=1;k<=4;++k)
        require(project(g,g.o+e*(g.r*k/4),u,v,h),"thicken: the boundary curve falls outside the chosen face");
    return {u,v};
}
P normal(const Region& g,const Jet& j) { return unit(cross(j.du,j.dv))*g.sign; }

// Interior knots of a knot vector strictly between a and b.
std::vector<double> inner_knots(const Row& k,double a,double b) {
    std::vector<double> out;
    for (double x:k) if (x>a && x<b && (out.empty() || x>out.back())) out.push_back(x);
    return out;
}

// Tensor product interpolation of degree p on [0, 1]^2, n cells per piece between the breaks (C0 seams), in both
// directions; n doubled until the measured error (at 3 x 3 points per cell) is within tol.
Patch fit_patch(const std::function<P(double,double)>& F,const std::vector<double>& bu,const std::vector<double>& bv,
            int p,double tol,double& error) {
    auto distance3=[](const std::vector<double>& x,const std::vector<double>& y) {
        return dmath::hypot(dmath::hypot(x[0]-y[0],x[1]-y[1]),x[2]-y[2]);
    };
    // Piecewise interpolation with fixed n: like fit_pieces, but the same knots everywhere.
    auto pieces=[&](const std::function<std::vector<double>(double)>& f,const std::vector<double>& br,int n,
                     const std::function<double(const std::vector<double>&,const std::vector<double>&)>& dist) {
        Fitting out;
        for (std::size_t i=0;i+1<br.size();++i) {
            const double a=br[i],b=br[i+1];
            auto d=fit_degree([&](double s) { return f(s<=0?a:s>=1?b:a+(b-a)*s); },dist,0.,p,n,n);
            if (i==0) {
                for (int j=0;j<=p;++j) out.knots.push_back(a);
                out.poles=d.poles;
            } else {
                for (int j=0;j<p;++j) out.knots.push_back(a);
                out.poles.insert(out.poles.end(),d.poles.begin()+1,d.poles.end());
            }
            for (std::size_t j=std::size_t(p)+1;j+std::size_t(p)+1<d.knots.size();++j) out.knots.push_back(a+(b-a)*d.knots[j]);
        }
        for (int j=0;j<=p;++j) out.knots.push_back(1.);
        return out;
    };
    std::vector<double> BU{0.},BV{0.};
    BU.insert(BU.end(),bu.begin(),bu.end()); BU.push_back(1.);
    BV.insert(BV.end(),bv.begin(),bv.end()); BV.push_back(1.);
    Patch l;
    for (int n=1;;n*=2) {
        Row ku;
        auto row=[&](double y) {
            auto pv=pieces([&](double x) { P q=F(x,y); return std::vector<double>{q.x,q.y,q.z}; },BU,n,distance3);
            ku=pv.knots;
            std::vector<double> flat;
            for (auto& q:pv.poles) flat.insert(flat.end(),q.begin(),q.end());
            return flat;
        };
        auto pole_distance=[](const std::vector<double>& x,const std::vector<double>& y) {
            double m=0;
            for (std::size_t i=0;i+2<x.size();i+=3)
                m=std::max(m,dmath::hypot(dmath::hypot(x[i]-y[i],x[i+1]-y[i+1]),x[i+2]-y[i+2]));
            return m;
        };
        auto col=pieces(row,BV,n,pole_distance);
        const std::size_t mu=col.poles.front().size()/3,mv=col.poles.size();
        l=Patch{p,p,ku,col.knots,{},{}};
        l.p.assign(mu,std::vector<P>(mv));
        l.w.assign(mu,Row(mv,1.));
        for (std::size_t j=0;j<mv;++j) for (std::size_t i=0;i<mu;++i)
            l.p[i][j]={col.poles[j][3*i],col.poles[j][3*i+1],col.poles[j][3*i+2]};
        l.check();
        // The error between the interpolation points.
        auto cells=[&](const Row& k) {
            std::vector<double> x;
            for (std::size_t i=0;i+1<k.size();++i) if (k[i+1]>k[i])
                for (double w:{.17,.5,.83}) x.push_back(k[i]+(k[i+1]-k[i])*w);
            return x;
        };
        error=0;
        for (double x:cells(ku)) for (double y:cells(col.knots)) error=std::max(error,norm(l(x,y).p-F(x,y)));
        if (error<=tol || n>=32) return l;
    }
}

Curve curve(const Fitting& pv,int from) {
    Curve k{pv.g,pv.knots,{},Row(pv.poles.size(),1.)};
    for (auto& q:pv.poles) k.p.push_back({q[std::size_t(from)],q[std::size_t(from)+1],q[std::size_t(from)+2]});
    return k;
}

// The tool of one region: upper face, two half side walls and lower side as a closed shell.
void relief(nurbs::Solid& g,const Region& G,double lo,double hi,double tol,double& deviation) {
    const Patch& L=*G.L;
    // Breaks of a half boundary curve: where it crosses a knot line of the patch.
    const auto ku=inner_knots(L.ku,G.u0,G.u1),kv=inner_knots(L.kv,G.v0,G.v1);
    double umin=1e300,umax=-1e300,vmin=1e300,vmax=-1e300;
    std::vector<Curve> lower,upper;
    std::vector<Patch> walls;
    for (int half=0;half<2;++half) {
        const double t0=.5*half,t1=t0+.5;
        auto time=[&](double s) { return s<=0?t0:s>=1?t1:t0+(t1-t0)*s; };
        const int N=64;
        std::vector<std::pair<double,double>> uv;
        for (int i=0;i<=N;++i) {
            uv.push_back(edge_uv(G,time(double(i)/N)));
            umin=std::min(umin,uv.back().first); umax=std::max(umax,uv.back().first);
            vmin=std::min(vmin,uv.back().second); vmax=std::max(vmax,uv.back().second);
        }
        std::vector<double> fractions{0.};
        for (int i=0;i<N;++i) for (int axis=0;axis<2;++axis) for (double k:axis?kv:ku) {
            auto c=[&](const std::pair<double,double>& q) { return (axis?q.second:q.first)-k; };
            if (!(c(uv[std::size_t(i)])*c(uv[std::size_t(i)+1])<0)) continue;
            double a=double(i)/N,b=double(i+1)/N,ca=c(uv[std::size_t(i)]);
            for (int it=0;it<60;++it) {
                double m=.5*(a+b),cm=c(edge_uv(G,time(m)));
                if ((cm<0)==(ca<0)) { a=m; ca=cm; } else b=m;
            }
            fractions.push_back(.5*(a+b));
        }
        std::stable_sort(fractions.begin(),fractions.end());
        std::vector<double> br{0.};
        for (double x:fractions) if (x>br.back()+1e-9 && x<1-1e-9) br.push_back(x);
        br.push_back(1.);
        auto f=[&](double s) {
            auto [u,v]=edge_uv(G,time(s));
            Jet j=L(u,v);
            P n=normal(G,j),a=j.p+n*lo,b=j.p+n*hi;
            return std::vector<double>{a.x,a.y,a.z,b.x,b.y,b.z};
        };
        auto distance=[](const std::vector<double>& x,const std::vector<double>& y) {
            return std::max(dmath::hypot(dmath::hypot(x[0]-y[0],x[1]-y[1]),x[2]-y[2]),
                            dmath::hypot(dmath::hypot(x[3]-y[3],x[4]-y[4]),x[5]-y[5]));
        };
        auto pv=fit_pieces(f,distance,tol,7,br);
        deviation=std::max(deviation,pv.error);
        require(pv.error<=100*tol,"thicken: the boundary curve cannot be fitted");
        lower.push_back(curve(pv,0));
        upper.push_back(curve(pv,3));
        walls.push_back(nurbs::ruled(lower.back(),upper.back()));
    }
    // Upper and lower side: the offset of the patch over the parameter region of the boundary curve (with margin).
    const double mu=.1*(umax-umin)+1e-9,mv=.1*(vmax-vmin)+1e-9;
    const double a0=std::max(G.u0,umin-mu),a1=std::min(G.u1,umax+mu),b0=std::max(G.v0,vmin-mv),b1=std::min(G.v1,vmax+mv);
    std::vector<double> bu,bv;
    for (double k:inner_knots(L.ku,a0,a1)) bu.push_back((k-a0)/(a1-a0));
    for (double k:inner_knots(L.kv,b0,b1)) bv.push_back((k-b0)/(b1-b0));
    auto offset=[&](double s) {
        return [&,s](double x,double y) {
            Jet j=L(x>=1?a1:a0+(a1-a0)*x,y>=1?b1:b0+(b1-b0)*y);
            return j.p+normal(G,j)*s;
        };
    };
    double fb=0,fo=0;
    Patch top=fit_patch(offset(hi),bu,bv,7,tol,fb),floor=fit_patch(offset(lo),bu,bv,7,tol,fo);
    deviation=std::max({deviation,fb,fo});
    require(fb<=100*tol && fo<=100*tol,"thicken: the offset cannot be fitted");
    // Direction: the natural normal of the fit follows that of the patch; the walls point outward if the boundary
    // curve runs counter-clockwise about the outward normal.
    const bool around=G.sign<0;
    for (auto& w:walls) {
        Jet j=w(.5,.5);
        P n=cross(j.du,j.dv),q=j.p-G.o;
        require(dot(n,q-G.a*dot(q,G.a))>0,"thicken: side wall facing inward");
        g.append(w);
    }
    g.trim(top,{upper[0],upper[1]},{},around);
    g.trim(floor,nurbs::times(nurbs::Loop{lower[0],lower[1]}),{},!around);
}
}

nurbs::Solid thickening(const Hull& hull,const parameters::W& w,char& kind) {
    require(w.kind=='{',"thicken: fields expected");
    const auto* gb=w.field("regions");
    const auto* off=w.field("distance");
    require(gb && gb->kind=='[' && !gb->a.empty() && off,"thicken: regions and distance expected");
    const double d=number(*off);
    require(d!=0,"thicken: distance zero");
    kind=d>0?'+':'-';
    const double lo=d>0?-d/2:d,hi=d>0?d:-d/2;
    const double size=std::max(1.,hull.size()),tol=1e-10*size;
    std::vector<nurbs::Solid> parts;
    for (auto& x:gb->a) {
        auto field=[&](const char* name)->const parameters::W& {
            const auto* v=x.field(name);
            require(v,(std::string("thicken: field missing: ")+name).c_str());
            return *v;
        };
        Region G;
        const int f=choose_face(hull,point(field("face")));
        require(f>=0 && hull.faces[std::size_t(f)].d.kind==Surface::spline,"thicken: the chosen face is not a B-spline face");
        const auto& vl=hull.faces[std::size_t(f)];
        G.L=&vl.d.patch;
        G.sign=vl.sense?1:-1;
        G.u0=G.L->ku.front(); G.u1=G.L->ku.back(); G.v0=G.L->kv.front(); G.v1=G.L->kv.back();
        G.o=point(field("o"));
        G.a=unit(point(field("axis")));
        G.r=number(field("radius"));
        require(G.r>0,"thicken: radius must be positive");
        G.bound=1e-13*size;
        // Projection of o: from the foot point of the chosen point.
        P n;
        P q=vl.d.foot(point(field("face")),n,point(field("face")));
        {
            double best=1e300;
            for (int i=0;i<=16;++i) for (int j=0;j<=16;++j) {
                double u=G.u0+(G.u1-G.u0)*i/16,v=G.v0+(G.v1-G.v0)*j/16;
                double e=norm((*G.L)(u,v).p-q);
                if (e<best) { best=e; G.uc=u; G.vc=v; }
            }
        }
        G.hc=dot(q-G.o,G.a);
        require(project(G,G.o,G.uc,G.vc,G.hc),"thicken: the axis does not hit the chosen face");
        Jet j=(*G.L)(G.uc,G.vc);
        P N=normal(G,j);
        require(std::abs(dot(N,G.a))>.1,"thicken: the axis lies almost in the face");
        if (dot(N,G.a)<0) { G.a=G.a*-1.; G.hc=-G.hc; }
        P h=std::abs(G.a.x)<.9?P{1,0,0}:P{0,1,0};
        G.e1=unit(cross(h,G.a));
        G.e2=cross(G.a,G.e1);
        nurbs::Solid g;
        relief(g,G,lo,hi,tol,g.deviation);
        g.check();
        parts.push_back(std::move(g));
    }
    if (parts.size()==1) return parts.front();
    double dev=0;
    for (auto& g:parts) dev=std::max(dev,g.deviation);
    auto g=patches::together(parts);
    g.deviation=std::max(g.deviation,dev);
    return g;
}
}
