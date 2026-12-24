// STEP output (AP214) of a B-rep, a NURBS shell or a swept shell, with shared edges.
#include "core/name.h"
#include "core/threads.h"
#include "io/step.h"
#include "nurbs/nurbs.h"
#include "sweep/sweep_body.h"
#include "features/output.h"
#include <map>
#include "solids/crossing_cylinders.h"
#include "solids/rotated_blocks.h"
#include "solids/takeover.h"
#include "solids/cut_chart.h"
#include <charconv>
#include <filesystem>
#include <fstream>
#include <limits>
#include <memory>
#include <numeric>
#include <unordered_map>
#include "core/libm.h"

namespace wkern {
namespace {
using V=std::array<double,3>;
using S=algebra::Kind;
using Text=std::string;
using List=std::vector<Text>;
constexpr double pi=pi_d;
constexpr V X{1,0,0},Z{0,0,1};

[[noreturn]] void refuse(const Text& s) { throw Unsupported("STEP: "+s); }
V operator+(V a,const V& b) { for (int j=0;j<3;++j) a[j]+=b[j]; return a; }
V operator-(V a,const V& b) { for (int j=0;j<3;++j) a[j]-=b[j]; return a; }
V operator*(V a,double b) { for (double& x:a) x*=b; return a; }
double in(V a,V b) { return a[0]*b[0]+a[1]*b[1]+a[2]*b[2]; }
V cross(V a,V b) { return {a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]}; }
double norm(V a) { return std::sqrt(in(a,a)); }
V one(V a) {
    double l=norm(a);
    if (!(l>0)) refuse("direction undetermined");
    return a*(1/l);
}
V transverse(V z) { return one(cross(z,std::abs(z[2])<0.7?Z:X)); }
V projection(V a,V z) { return a-z*in(a,z); }
V numbers(Point a) { return {double(a[0]),double(a[1]),double(a[2])}; }
V numbers(const algebra::Point& p) {
    auto g=p.enclose(80);
    return {g[0][0].value(),g[1][0].value(),g[2][0].value()};
}

struct Base {
    V p{},x=X,y{0,1,0},z=Z;
    double scale=1;
    V rotate(V a) const { return x*a[0]+y*a[1]+z*a[2]; }
    V point(V a) const { return p+rotate(a)*scale; }
};
Base world(const freeform::Geometry& g) {
    Base a;
    a.scale=1/(1000.*g.unit);
    if (g.rotation) {
        auto m=freeform::motion(*g.rotation,g.unit,192);
        V* column[]={&a.x,&a.y,&a.z,&a.p};
        for (int i=0;i<12;++i) (*column[i%4])[i/4]=algebra::round_off(m[i].low,m[i].denominator);
        a.p=a.p*a.scale;
    }
    if (g.axis_placement) {
        V v;
        for (int k=0;k<3;++k) v[k]=algebra::round_off(g.axis_placement->origin[k],g.axis_placement->denominator);
        a.p=a.point(v);
    }
    return a;
}
Base local(const Base& w,Point o,Point axis,const BigInt& size,const algebra::Fraction& extra) {
    auto z=one(numbers(axis));
    V x=axis[0] || axis[1]?one(cross(Z,z)):X;
    return {w.point(numbers(o)+z*extra.value()),w.rotate(x),w.rotate(cross(z,x)),w.rotate(z),
            w.scale/size.approximation()};
}

struct StepSurface {
    S kind;
    V p{},z=Z,x=X;
    double r=0,k=0; // tangent of the half apex angle for a cone, major radius for a torus
    int sense=1;
    bool lateral() const { return kind==S::cylinder || kind==S::cone; }
    V y() const { return cross(z,x); }
    V middle(V q) const { return p+z*in(z,q-p); }
    V radial(V q) const { return projection(q-p,z); }
    double error(V q) const {
        double h=in(z,q-p);
        if (kind==S::plane) return std::abs(h);
        if (kind==S::sphere) return std::abs(norm(q-p)-r);
        double rho=norm(radial(q));
        if (kind==S::torus) return std::abs(dmath::hypot(rho-k,h)-r);
        return std::abs(rho-(r+k*h))/dmath::hypot(1.,k);
    }
};

// Nearly coincident or nearly touching spheres and parallel cylinders can lose a whole wall when the file is
// read. Compare the clearance with the linear confusion limit of the tested STEP reader (mm). An exact contact
// or two pieces on the same surface are allowed.
void check_clearance(const StepSurface& a,const StepSurface& b) {
    if (a.kind!=b.kind) return;
    double distance;
    if (a.kind==S::sphere) distance=norm(b.p-a.p);
    else if (a.kind==S::cylinder && norm(cross(a.z,b.z))<1e-14)
        distance=norm(a.radial(b.p));
    else return;
    const double clearance=std::min(std::abs(distance-std::abs(a.r-b.r)),std::abs(distance-(a.r+b.r)));
    const double blend=8*std::numeric_limits<double>::epsilon()*
                           std::max({a.r,b.r,norm(a.p),norm(b.p)});
    if (clearance>blend && clearance<=1e-7+blend)
        refuse("distance between round surfaces within the reading tolerance");
}

// First bring the original vertices and surfaces into one world chart. The three defining planes of a rotated
// block go through Cramer in the extended precision of the cut charts, also for nearly parallel axes.
struct Model {
    const BRep& b;
    Base w;
    std::vector<V> points;
    std::vector<StepSurface> faces;
    Id face(Id h) const { return b.loops[b.half_edges[h].loop].face; }
    template<class F> void traverse(Id l,F f) const {
        Id begin=b.loops[l].begin,h=begin;
        do { f(h); h=b.half_edges[h].next; } while (h!=begin);
    }
    V first(const Face& v) const { return points.at(b.half_edges[b.loops[v.loops.front()].begin].begin); }
    void block(const freeform::Polytope& poly) {
        namespace r=freeform::boundary;
        std::vector<r::V> n;
        std::vector<r::S> d;
        for (const auto& op:poly.ops) {
            r::V p=r::vector(op.corner),v{};
            std::array<r::V,3> axis{r::axis(0),r::axis(1),r::axis(2)};
            if (op.rotation) {
                auto m=freeform::motion(*op.rotation,op.unit,192);
                for (int i=0;i<3;++i) {
                    for (int j=0;j<3;++j) axis[i][j]=r::from(m[4*j+i]);
                    v[i]=r::from(m[4*i+3]);
                }
                p=v+axis[0]*p[0]+axis[1]*p[1]+axis[2]*p[2];
            }
            for (int i=0;i<3;++i) for (int j:{0,1}) {
                n.push_back(axis[i]);
                d.push_back(r::in(axis[i],p)+r::number(op.sizes[i])*j);
            }
        }
        for (auto [i,j,k]:poly.knots) {
            auto a=r::cross(n[j],n[k]);
            auto q=(a*d[i]+r::cross(n[k],n[i])*d[j]+r::cross(n[i],n[j])*d[k])*(1/r::in(n[i],a));
            points.push_back(w.point(r::sample_point(q)));
        }
        for (const auto& v:b.faces) {
            auto z=one(r::sample_point(n.at(v.surface.definition)));
            faces.push_back({S::plane,first(v),z,transverse(z),0,0,v.sense});
        }
    }
    void cut(const freeform::CutBound& s) {
        auto& m=s.model;
        auto point=[&](auto q){ return w.point(freeform::boundary::sample_point(m.origin+q*m.scale)); };
        for (const auto& q:s.knots) points.push_back(point(q));
        for (const auto& v:b.faces) {
            const auto& d=m.d.at(v.surface.definition);
            S kind=d.shape==Shape::box ? S::plane : d.shape==Shape::cyl ? S::cylinder :
                    d.shape==Shape::cone ? S::cone : S::sphere;
            StepSurface a{kind,point(d.p)};
            a.r=(d.r*m.scale).h*w.scale;
            if (kind!=S::sphere) a.z=one(w.rotate(freeform::boundary::sample_point(d.w)));
            if (kind==S::cone) {
                if (d.k.h<0) a.z=a.z*(-1);
                a.k=std::abs(d.k.h);
            }
            a.sense=v.sense;
            faces.push_back(a);
        }
    }
    void plain(const freeform::Geometry& g) {
        auto begin=local(w,g.origin,g.axis,g.size,g.translation);
        std::vector<Base> charts{begin};
        for (auto& k:g.charts) charts.push_back(local(w,k.origin,k.axis,k.size,k.translation));
        std::size_t j=0;
        for (Id i=0;i<g.knots.size();++i) {
            while (j<g.charts.size() && g.charts[j].node<=i) ++j;
            points.push_back(charts[j].point(numbers(g.knots[i])));
        }
        for (auto& v:b.faces) {
            Id i=v.surface.definition;
            j=0;
            while (j<g.charts.size() && g.charts[j].surface<=i) ++j;
            auto& m=charts[j];
            auto& d=g.surfaces.at(i);
            V q=numbers(d.p);
            auto it=g.caps.find(i);
            if (it!=g.caps.end() && d.kind!=S::plane) {
                auto& k=it->second;
                if (k.center) q=q+numbers(*k.center);
                else q=q+one(numbers(k.axis))*(double(k.height)+k.extra.value())+
                         numbers(k.axis)*k.axis_parameter.value();
            }
            StepSurface a{d.kind,m.point(q)};
            a.sense=v.sense;
            a.r=double(d.r)*m.scale;
            a.z=d.kind==S::sphere ? m.z:one(m.rotate(numbers(d.axis)));
            if (d.kind==S::plane) {
                a.p=first(v);
                if (g.radians.count(i)) a.z=one(cross(m.z,m.rotate(numbers(g.radians.at(i)))));
            }
            if (d.kind==S::torus) a.k=double(d.R)*m.scale;
            if (d.kind==S::cone) {
                a.k=std::sqrt(d.tan2.value());
                double h=in(first(v)-a.p,a.z);
                if (h<0) a.z=a.z*(-1);
                a.r=std::abs(h)*a.k;
                a.p=a.p+a.z*std::abs(h);
            }
            faces.push_back(a);
        }
    }
    // The clearance check for each pair of round surfaces. With many round surfaces (a pattern of bores) only
    // the pairs that can nearly touch: a sphere counts with its center, a cylinder with the point of its axis
    // closest to the origin. A clearance within the limit asks for a distance up to r_a + r_b plus the limit;
    // in a grid with cells of 2 r_max (ample) such pairs lie in neighboring cells.
    void check_clearances() const {
        std::vector<Id> round;
        for (Id i=0;i<faces.size();++i)
            if (faces[i].kind==S::sphere || faces[i].kind==S::cylinder) round.push_back(i);
        if (round.size()<64) {
            for (Id i:round) for (Id j=0;j<i;++j) check_clearance(faces[i],faces[j]);
            return;
        }
        std::vector<V> q(round.size());
        double rmax=0,M=1;
        for (std::size_t t=0;t<round.size();++t) {
            const auto& a=faces[round[t]];
            q[t]=a.kind==S::sphere?a.p:a.p-a.z*in(a.z,a.p);
            rmax=std::max(rmax,a.r);
            M=std::max({M,norm(a.p),a.r});
        }
        const double h=2*rmax+1e-6+1e-9*M;
        auto grid_cell=[&](V x) {
            return std::array<std::int64_t,3>{std::int64_t(std::floor(x[0]/h)),std::int64_t(std::floor(x[1]/h)),
                                              std::int64_t(std::floor(x[2]/h))};
        };
        struct Key {
            std::size_t operator()(const std::array<std::int64_t,3>& c) const {
                return std::size_t(c[0]*73856093)^std::size_t(c[1]*19349663)^std::size_t(c[2]*83492791);
            }
        };
        std::unordered_map<std::array<std::int64_t,3>,std::vector<Id>,Key> grid;
        for (std::size_t t=0;t<round.size();++t) {
            const auto c=grid_cell(q[t]);
            for (int dx=-1;dx<=1;++dx) for (int dy=-1;dy<=1;++dy) for (int dz=-1;dz<=1;++dz) {
                auto it=grid.find({c[0]+dx,c[1]+dy,c[2]+dz});
                if (it!=grid.end()) for (Id j:it->second) check_clearance(faces[round[t]],faces[j]);
            }
            grid[c].push_back(round[t]);
        }
    }
    explicit Model(const BRep& bound):b(bound),w(world(*b.freeform)) {
        auto& g=*b.freeform;
        if (g.polytope) block(*g.polytope);
        else if (g.cut_bound) cut(*g.cut_bound);
        else plain(g);
        check_clearances();
        for (Id i=0;i<faces.size();++i) {
            auto& a=faces[i];
            a.x=transverse(a.z);
            V sum{};
            for (auto l:b.faces[i].loops) traverse(l,[&](Id h) {
                V q=points.at(b.half_edges[h].begin);
                if (a.error(q)>1e-10*std::max({1.,a.r,norm(q),norm(a.p)}))
                    refuse("vertex off its surface");
                sum=sum+(q-a.p);
            });
            // Place the meridian and the poles outside small pieces of a sphere or a lateral.
            if (a.kind==S::sphere && norm(sum)>a.r*.25) {
                a.x=one(sum)*(-1);
                a.z=transverse(a.x);
            } else if (a.lateral() && norm(projection(sum,a.z))>a.r*.25)
                a.x=one(projection(sum,a.z))*(-1);
        }
    }
};

using Function=std::function<V(double)>;
struct Arc {
    enum Type { line,circle,ellipse,spline } type;
    V p{},n{},x{};
    double a=0,b=0;
    Function point;
    double begin=0,span=1;
};

// Fix the three radicands in Bernstein form. A zero at a turning point then vanishes exactly, also in a very
// narrow cut strip.
Function strip(const freeform::IntersectArc& k,const Base& w) {
    namespace r=freeform::boundary;
    auto enclose=[](const algebra::Real& x) { return r::from(algebra::volume::bounds(x,156)); };
    auto R=enclose(k.R.real()),rad=enclose(k.r.real()),d=enclose(k.d.real());
    auto l=enclose(k.x0),h=enclose(k.x1);
    auto end=[&](r::S x) {
        r::S a=R*R-x*x,b=rad*rad-(x-d)*(x-d);
        auto set=[](r::S y) { return y.sign()>0 ? y.h:0.; };
        return V{set(a),set(b),set(a-b)};
    };
    auto vector=[](const auto& a) { return V{a[0].value(),a[1].value(),a[2].value()}; };
    V p=vector(k.p),u=vector(k.u),a=vector(k.a),b=vector(k.b),c=vector(k.h);
    auto left=end(l),right=end(h);
    double dx=(h-l).h;
    return [=](double t) {
        double extra=dx*dx*t*(1-t);
        V v=left*(1-t)+right*t+V{extra,extra,0};
        return w.point(p+u*(l.h+t*dx)+a*std::sqrt(v[0])+b*std::sqrt(v[1])+c*std::sqrt(v[2]));
    };
}

// The major axis of the ellipse is the projection of the axis of revolution onto the cutting plane. Complete
// the square in that direction.
Arc slice(const StepSurface& d,V q,V n) {
    double c=in(d.z,n),s=norm(cross(d.z,n)),k=d.k;
    double det=c*c-(k*s)*(k*s);
    if (det<=0) refuse("no elliptical section");
    double h=in(q-d.p,n)/c;
    double r=d.r+k*h;
    V p=d.p+d.z*h;
    if (s<1e-12) return {Arc::circle,p,n,{},r,r};
    auto x=one(cross(n,cross(d.z,n)));
    auto a=r*std::abs(c)/det;
    return {Arc::ellipse,p+x*(r*k*s/det),n,x,a,a*std::sqrt(det)};
}

struct Geometry:Model {
    using Model::Model;
    Function arc_function(Id j) const {
        auto& g=*b.freeform;
        if (g.cut_bound) {
            auto& s=*g.cut_bound;
            auto& e=s.arcs.at(j);
            if (e.branch->chart.line) return {};
            return [this,&e,&s](double t) {
                auto p=e.branch->point(e.l.t+(e.h.t-e.l.t)*t,e.z);
                return w.point(freeform::boundary::sample_point(s.model.origin+p*s.model.scale));
            };
        }
        if (freeform::cross_point(b,j,.5)) return [this,j](double t) {
            return w.point(*freeform::cross_point(b,j,t));
        };
        return {};
    }
    Arc edge_arc(Id j) const {
        const auto& e=b.edges[j];
        const V p=points.at(e.a),q=points.at(e.b);
        auto a=faces[face(e.forward)],d=faces[face(e.back)];
        auto f=arc_function(j);
        if (b.freeform->cut_bound && !f) return {Arc::line};
        auto middle=f ? f(.5) : (p+q)*.5;
        auto determine=[&]() -> Arc {
            if (d.kind==S::plane || a.kind==S::torus) std::swap(a,d);
            if (d.kind==S::torus) {
                // In the meridian the center lies on the major circle. On a touch circle with a plane or
                // cylinder it lies on the axis.
                V c=d.middle(p);
                if (a.kind==S::plane && std::abs(in(a.z,d.z))<1e-12)
                    return {Arc::circle,d.p+one(d.radial(p))*d.k,a.z,{},d.r,d.r};
                double r=norm(p-c);
                return {Arc::circle,c,d.z,{},r,r};
            }
            if (a.kind==S::plane) {
                if (d.kind==S::plane) return {Arc::line};
                if (d.kind==S::sphere) {
                    V c=d.p+a.z*in(p-d.p,a.z);
                    double r=norm(p-c);
                    return {Arc::circle,c,a.z,{},r,r};
                }
                if (d.kind==S::cone && d.error((p+q)*.5)<norm(q-p)*1e-13)
                    return {Arc::line};
                if (std::abs(in(d.z,a.z))<=1e-13) {
                    if (d.kind==S::cylinder) return {Arc::line};
                    if (f) return {Arc::spline};
                }
                if (d.kind==S::cone && std::abs(in(a.z,d.z))*dmath::hypot(1.,d.k)<=d.k)
                    return {Arc::spline};
                return slice(d,p,a.z);
            }
            if (d.kind==S::sphere) std::swap(a,d);
            if (a.kind==S::sphere && d.kind==S::sphere) {
                V n=d.p-a.p;
                if (norm(n)<1e-12*a.r) {
                    // Seams of sphere octants and of strips between circles of latitude.
                    n=f?cross(middle-p,q-p):cross(p-a.p,q-a.p);
                    auto l=b.half_edges[e.forward].loop;
                    V third{};
                    bool band=true;
                    traverse(l,[&](Id h) {
                        auto t=b.half_edges[h].opposite;
                        if (b.faces[face(t)].surface.definition!=b.faces[face(h)].surface.definition)
                            band=false;
                        auto r=points[b.half_edges[h].begin];
                        if (norm(cross(q-p,r-p))>norm(third)) third=cross(q-p,r-p);
                    });
                    if (!f && band && norm(third)>0) n=third;
                    if (!f) for (auto& wall:faces) if (wall.kind==S::cylinder) {
                        auto v=wall.radial(a.p);
                        if (norm(v)<1e-12*a.r) continue;
                        v=one(v);
                        if (std::abs(in(v,q-p))<a.r*1e-12 && std::abs(in(v,p-a.p))>a.r*1e-12) {
                            n=v;
                            break;
                        }
                    }
                }
                n=one(n);
                V c=a.p+n*in(n,p-a.p);
                double r=norm(p-c);
                return {Arc::circle,c,n,{},r,r};
            }
            if (a.kind==S::sphere) {
                if (norm(d.radial(a.p))>1e-12*std::max(a.r,d.r) &&
                    (f || std::abs(in(q-p,d.z))>a.r*1e-12)) return {Arc::spline};
                V c=d.middle(p);
                double r=norm(p-c);
                return {Arc::circle,c,d.z,{},r,r};
            }
            V ex=cross(a.z,d.z);
            if (norm(ex)<1e-13) {
                if (a.kind==S::cylinder && d.kind==S::cylinder &&
                    norm(a.radial(q)-a.radial(p))<1e-11*std::max(a.r,d.r)+1e-14*norm(p))
                    return {Arc::line};
                auto c=a.middle(p);
                double r=norm(p-c);
                return {Arc::circle,c,a.z,{},r,r};
            }
            if (a.kind==S::cylinder && d.kind==S::cylinder && a.r==d.r &&
                std::abs(in(one(ex),d.p-a.p))<1e-12*a.r) {
                // For equal cylinders through one point the two ellipses lie in the two bisector planes.
                V n=one(d.z+a.z),m=one(d.z-a.z);
                auto error=[&](V t) { return std::abs(in(t,q-p))+std::abs(in(t,middle-p)); };
                if (error(m)<error(n)) n=m;
                return slice(a,p,n);
            }
            return {Arc::spline};
        };
        Arc k=determine();
        if (k.type==Arc::spline) {
            if (auto t=freeform::intersect_arc(b,j)) f=strip(*t,w);
            if (!f) f=cylinders(a,d,p,q);
            // The 3D curve and both pcurves mostly ask for the same parameters. Remember every computed value
            // (a pure function).
            auto memory=std::make_shared<std::unordered_map<double,V>>();
            k.point=[f,memory](double t) {
                auto it=memory->find(t);
                if (it!=memory->end()) return it->second;
                V v=f(t);
                memory->emplace(t,v);
                return v;
            };
            return k;
        }
        if (k.type==Arc::line) return k;
        if (!(k.a>0 && k.b>0)) refuse("zero ray");
        if (k.type==Arc::circle) k.x=one(p-k.p);
        if (in(k.n,f?cross(middle-p,q-p):cross(p-k.p,q-k.p))<0) k.n=k.n*(-1);
        // The longitudinal seam of a rounded profile can bound two circular arcs of more than 180°. The other
        // heights on the lateral then decide which arc runs along the material.
        if (!f && a.kind==S::plane && d.kind==S::cylinder && k.type==Arc::circle) {
            bool forward=faces[face(e.forward)].kind==S::cylinder;
            auto l=b.half_edges[forward?e.forward:e.back].loop;
            double low=0,high=0;
            int count=0;
            traverse(l,[&](Id h) {
                ++count;
                double z=in(points[b.half_edges[h].begin]-p,d.z);
                low=std::min(low,z);
                high=std::max(high,z);
            });
            if (count==4 && high-low>1e-11*d.r && std::min(high,-low)<1e-11*d.r)
                k.n=d.z*(d.sense*(forward?1:-1)*(high>-low?1:-1));
        }
        V x=k.x*k.a,y=cross(k.n,k.x)*k.b;
        auto angle=[&](V v) { return dmath::atan2(in(v-k.p,y)/(k.b*k.b),in(v-k.p,x)/(k.a*k.a)); };
        double begin=angle(p),span=angle(q)-begin;
        // Two different vertices that coincide within the uncertainty of the computation (a cut chart sometimes
        // splits a circle twice in close succession): a short arc, not a full circle. The direction from the
        // center is noise then; take the short way.
        const bool short_len=e.a!=e.b && norm(q-p)<1e-9*std::max(1.,k.a);
        if (short_len && dmath::sin(span)<0) {
            k.n=k.n*(-1);
            y=cross(k.n,k.x)*k.b;
            begin=angle(p); span=angle(q)-begin;
        }
        if (span<=0) span+=2*pi;
        if (short_len && span>pi) span=std::max(0.,span-2*pi);
        k.begin=begin<-1e-12 ? begin+2*pi : std::max(0.,begin);
        k.span=span;
        k.point=[=,c=k.p](double u) { double t=begin+span*u; return c+x*dmath::cos(t)+y*dmath::sin(t); };
        return k;
    }
    // Monotone branch between two triple cuts. Use the coordinate on the common perpendicular, as in the cross
    // strips of the crossing.
    static Function cylinders(StepSurface a,StepSurface d,V p,V q) {
        if (a.kind!=S::cylinder || d.kind!=S::cylinder) refuse("unknown cut branch");
        auto w=one(cross(a.z,d.z)),u=cross(a.z,w),v=cross(d.z,w);
        double x0=in(p-a.p,w),x1=in(q-a.p,w),z0=in(p-d.p,w),z1=in(q-d.p,w);
        double s=in(p+q-a.p*2,u)>0?1.:-1.,t=in(p+q-d.p*2,v)>0?1.:-1.;
        return [=](double h) {
            auto slice=[=](double l,double r,double radius){
                double m=(1-h)*(radius-l)+h*(radius-r),n=(1-h)*(radius+l)+h*(radius+r);
                return std::sqrt(std::max(0.,m*n));
            };
            V y=a.p+w*((1-h)*x0+h*x1)+u*(s*slice(x0,x1,a.r));
            return y+a.z*((t*slice(z0,z1,d.r)-in(y-d.p,v))/in(a.z,v));
        };
    }
    // The general cut chart keeps all loops of the same surface and normal sense together. STEP asks for one
    // connected face per outer loop. Use a planar chart without a seam to assign islands and their holes. The
    // STEP edges themselves stay unchanged.
    using Group=std::vector<Id>;
    using Groups=std::vector<Group>;
    Groups parts(Id i,const std::vector<Arc>& curves) const {
        const auto& v=b.faces[i];
        const auto& loops=v.loops;
        if (!b.freeform->cut_bound || loops.size()<2) return {loops};
        const auto& a=faces[i];
        const auto& m=b.freeform->cut_bound->model;
        const auto& d=m.d[v.surface.definition];
        V z=a.z;
        if (a.kind==S::sphere) z=one(w.rotate(freeform::boundary::sample_point(d.pole)))*(-1);
        V x=transverse(z),y=cross(z,x);
        auto project=[&](V p) {
            V r=p-a.p;
            double u=in(x,r),t=in(y,r),h=in(z,r);
            if (a.kind==S::sphere) {
                double f=h>0 ? 1/(a.r+h):(a.r-h)/(u*u+t*t);
                return V{u*f,t*f,0};
            }
            if (a.kind==S::cylinder) {
                double f=2-h/((d.h*m.scale).h*w.scale);
                return V{u*f,t*f,0};
            }
            return V{u,a.kind==S::cone?-t:t,0};
        };
        std::vector<std::vector<V>> edges;
        std::vector<double> size;
        Groups out;
        for (auto l:loops) {
            auto& edge_arc=edges.emplace_back();
            traverse(l,[&](Id h) {
                auto& t=b.half_edges[h];
                auto& k=curves.at(t.edge);
                edge_arc.push_back(project(points[t.begin]));
                if (!k.point) return;
                for (int j=1;j<24;++j) {
                    double u=double(j)/24;
                    edge_arc.push_back(project(k.point(h==b.edges[t.edge].forward?u:1-u)));
                }
            });
            double sum=0;
            for (std::size_t j=2;j<edge_arc.size();++j)
                sum+=cross(edge_arc[j-1]-edge_arc.front(),edge_arc[j]-edge_arc.front())[2];
            size.push_back(sum*a.sense);
            if (sum*a.sense>0) out.push_back({Id(size.size()-1)});
        }
        if (out.size()==1) return {loops};
        if (out.empty()) refuse("cut chart without an outer loop");
        auto comprises=[&](Id k,V p) {
            auto& r=edges[k];
            bool inner=false;
            auto prior=r.back();
            for (auto q:r) {
                if ((prior[1]>p[1])!=(q[1]>p[1]) &&
                    (cross(q-prior,p-prior)[2]>0)==(q[1]>prior[1])) inner=!inner;
                prior=q;
            }
            return inner;
        };
        for (Id j=0;j<size.size();++j) if (size[j]<0) {
            Group* home=nullptr;
            // A loop can touch its sister in one vertex. So compare the size too, and use an inner point of the
            // edge instead of the possibly shared vertex.
            for (auto& g:out) if (size[g[0]]>-size[j] && (!home || size[g[0]]<size[home->front()]) &&
                comprises(g[0],edges[j][edges[j].size()/3])) home=&g;
            if (!home) refuse("separate inner loop on a cut chart");
            home->push_back(j);
        }
        for (auto& g:out) for (auto& j:g) j=loops[j];
        return out;
    }
};


// Interpolation in the Chebyshev-Lobatto points. Apply the inverse of the Bernstein matrix to local deviations
// from the chord. The distances to the ends then stay usable at large world coordinates too.
struct Approximation {
    static constexpr int degree=9;
    using Piece=std::array<V,degree+1>;
    struct Matrix {
        double t[degree+1]{},m[degree+1][degree+1]{};
        Matrix() {
            double b[degree+1][degree+1]{};
            for (int i=0;i<=degree;++i) {
                t[i]=.5*(1-dmath::cos(pi*i/degree));
                m[i][i]=1;
                b[i][0]=1;
                for (int j=1;j<=degree;++j) {
                    for (int k=j;k>0;--k) b[i][k]=(1-t[i])*b[i][k]+t[i]*b[i][k-1];
                    b[i][0]*=1-t[i];
                }
            }
            for (int i=0;i<=degree;++i) {
                auto pivot_step=[&](int j,double a,double r) {
                    for (int k=0;k<=degree;++k) {
                        m[j][k]=m[j][k]*a-m[i][k]*r;
                        b[j][k]=b[j][k]*a-b[i][k]*r;
                    }
                };
                pivot_step(i,1/b[i][i],0);
                for (int j=0;j<=degree;++j) if (j!=i) pivot_step(j,1,b[j][i]);
            }
        }
    };
    static Piece fit(const Piece& p) {
        static const Matrix m;
        Piece b=p;
        auto d=p.back()-p.front();
        for (int i=1;i<degree;++i) {
            V error{};
            for (int j=1;j<degree;++j) error=error+(p[j]-p.front()-d*m.t[j])*m.m[i][j];
            b[i]=p.front()+(d*(double(i)/degree)+error);
        }
        return b;
    }
    static V value(Piece b,double t) {
        for (int i=degree;i>0;--i) for (int j=0;j<i;++j) b[j]=b[j]+(b[j+1]-b[j])*t;
        return b[0];
    }
    std::vector<V> poles;
    std::vector<double> knots;
    void part(const Function& f,double l,double h,V p,V q,double tol,int depth) {
        if (depth>20 || poles.size()>8192) refuse("cut branch too steep for a B-spline");
        static const Matrix m;
        Piece w;
        w.front()=p; w.back()=q;
        for (int i=1;i<degree;++i) w[i]=f(l+(h-l)*m.t[i]);
        auto b=fit(w);
        for (int i=0;i<2*degree;++i) {
            double t=(i+.5)/(2*degree);
            if (norm(f(l+(h-l)*t)-value(b,t))>tol) {
                double c=(l+h)*.5;
                V v=f(c);
                part(f,l,c,p,v,tol,depth+1);
                part(f,c,h,v,q,tol,depth+1);
                return;
            }
        }
        poles.insert(poles.end(),b.begin(),b.end()-1);
        knots.push_back(l);
    }
    Approximation()=default;
    // kinks: places between 0 and 1, ascending, that get a knot of their own.
    Approximation(const Function& f,V p,V q,double tol,const std::vector<double>& kinks={}) {
        double from=0;
        V start=p;
        for (double t:kinks) if (t>from && t<1) {
            const V v=f(t);
            part(f,from,t,start,v,tol,0);
            from=t; start=v;
        }
        part(f,from,1,start,q,tol,0);
        poles.push_back(q);
        knots.push_back(1);
    }
    // Equal stretches: curves with the same number of them share their knots.
    Approximation(const Function& f,int stretches) {
        static const Matrix m;
        for (int i=0;i<stretches;++i) {
            Piece w;
            for (int j=0;j<=degree;++j) w[j]=f((i+m.t[j])/stretches);
            w=fit(w);
            poles.insert(poles.end(),w.begin()+(i>0),w.end());
            knots.push_back(double(i)/stretches);
        }
        knots.push_back(1);
    }
};

Text list(const List& l) {
    Text r="(";
    for (auto& s:l) { if (r.size()>1) r+=','; r+=s; }
    return r+")";
}
Text number(double x) {
    if (!std::isfinite(x)) refuse("non-finite value");
    if (x==0) return "0.";
    char b[48];
    auto result=std::to_chars(b,b+sizeof b,x,std::chars_format::general);
    Text s(b,result.ptr);
    auto e=s.find('e');
    if (e!=Text::npos) s[e]='E';
    if (s.find('.')==Text::npos) s.insert(e==Text::npos?s.size():e,".");
    return s;
}
Text yes(bool t) { return t?".T.":".F."; }

// The entities of the file that may be used more than once, found by their text. The text is kept only once, in the file
// itself: a slot holds the entity number and its hash, and the text is compared there.
class SharedEntities {
    struct Slot { std::uint32_t number=0,hash=0; std::size_t begin=0; }; // number 0: free
    std::vector<Slot> slots=std::vector<Slot>(64);
    std::size_t used=0;
    Slot& place(std::uint32_t hash,const Text& s,const Text& data) {
        const std::size_t mask=slots.size()-1;
        std::size_t i=hash&mask;
        // No entity text contains a semicolon, so the semicolon behind it ends the comparison.
        while (slots[i].number && !(slots[i].hash==hash && data.compare(slots[i].begin,s.size(),s)==0
                                    && data[slots[i].begin+s.size()]==';')) i=(i+1)&mask;
        return slots[i];
    }
public:
    // The number of the entity with text s. A new one gets its number and place from add().
    template<class Add> std::uint32_t number(const Text& s,const Text& data,Add add) {
        if (2*(used+1)>slots.size()) {
            std::vector<Slot> old(2*slots.size());
            old.swap(slots);
            const std::size_t mask=slots.size()-1;
            for (const Slot& v:old) if (v.number) {
                std::size_t i=v.hash&mask;
                while (slots[i].number) i=(i+1)&mask;
                slots[i]=v;
            }
        }
        const auto hash=std::uint32_t(std::hash<Text>{}(s));
        Slot& v=place(hash,s,data);
        if (!v.number) {
            const auto [number,begin]=add();
            v={number,hash,begin};
            ++used;
        }
        return v.number;
    }
};

struct File {
    Text data="ISO-10303-21;\nHEADER;\nFILE_DESCRIPTION(('B-rep'),'2;1');\n"
              "FILE_NAME('" KERNEL_NAME "','',(''),(''),'" KERNEL_NAME "','" KERNEL_NAME "','');\n"
              "FILE_SCHEMA(('AUTOMOTIVE_DESIGN'));\nENDSEC;\nDATA;\n";
    Text representation="ADVANCED_BREP_SHAPE_REPRESENTATION"; // open faces: a surface model
    std::uint32_t ordinal=0;
    SharedEntities shared;
    Text set(const Text& s) {
        Text id="#"+std::to_string(++ordinal);
        data.append(id).append("=").append(s).append(";\n");
        return id;
    }
    Text part(const Text& s) {
        return "#"+std::to_string(shared.number(s,data,[&] {
            set(s);
            return std::pair{ordinal,data.size()-s.size()-2};
        }));
    }
    static Text vector_text(const char* type,V p,int dimension=3) {
        return Text(type)+"('',("+number(p[0])+","+number(p[1])+(dimension==3?","+number(p[2]):"")+"))";
    }
    Text vector(const char* type,V p,int dimension=3) { return part(vector_text(type,p,dimension)); }
    Text point(V p) { return vector("CARTESIAN_POINT",p); }
    Text direction(V z) { return vector("DIRECTION",one(z)); }
    Text base(V p,V z,V x) {
        return part("AXIS2_PLACEMENT_3D('',"+point(p)+","+direction(z)+","+direction(x)+")");
    }
    Text node(V p) { return set("VERTEX_POINT('',"+point(p)+")"); }
    Text surface(const StepSurface& a) {
        auto axis=base(a.p,a.z,a.x);
        switch (a.kind) {
        case S::plane: return set("PLANE('',"+axis+")");
        case S::cylinder: return set("CYLINDRICAL_SURFACE('',"+axis+","+number(a.r)+")");
        case S::sphere: return set("SPHERICAL_SURFACE('',"+axis+","+number(a.r)+")");
        case S::cone: return set("CONICAL_SURFACE('',"+axis+","+number(a.r)+","+number(dmath::atan(a.k))+")");
        case S::torus: return set("TOROIDAL_SURFACE('',"+axis+","+number(a.k)+","+number(a.r)+")");
        }
        refuse("unknown surface");
    }
    Text circle(V p,V n,V x,double r) {
        return set("CIRCLE('',"+base(p,n,x)+","+number(r)+")");
    }
    // text: that of its control points, if it has been made already.
    Text spline(const Approximation& b,int dimension,const List& text={}) {
        List p,k,m;
        if (text.empty()) for (auto v:b.poles) p.push_back(vector("CARTESIAN_POINT",v,dimension));
        else for (const Text& t:text) p.push_back(part(t));
        for (double t:b.knots) {
            k.push_back(number(t));
            m.push_back(std::to_string(b.degree+(t==b.knots.front() || t==b.knots.back())));
        }
        return set("B_SPLINE_CURVE_WITH_KNOTS('',"+std::to_string(b.degree)+","+list(p)+
                   ",.UNSPECIFIED.,.F.,.F.,"+list(m)+","+list(k)+",.UNSPECIFIED.)");
    }
    Text curve(const Arc& k,V p,V q) {
        switch (k.type) {
        case Arc::line: {
            auto v=set("VECTOR('',"+direction(q-p)+",1.)");
            return set("LINE('',"+point(p)+","+v+")");
        }
        case Arc::circle: return circle(k.p,k.n,k.x,k.a);
        case Arc::ellipse: return set("ELLIPSE('',"+base(k.p,k.n,k.x)+","+number(k.a)+","+number(k.b)+")");
        case Arc::spline: {
            double tol=std::max(2e-12*norm(p-q),2e-14*std::max(norm(p),norm(q)));
            // A quadratic approach removes the root at a turning point.
            auto f=[&](double t){ return k.point(t*t*(3-2*t)); };
            return spline(Approximation(f,p,q,tol),3);
        }
        }
        refuse("unknown curve");
    }
    Text edge(const Text& p,const Text& q,const Text& k) {
        return set("EDGE_CURVE('',"+p+","+q+","+k+",.T.)");
    }
    // UV of the same arc on each of both surfaces. Keep the azimuth continuous relative to the inner point, so
    // also across the zero seam.
    Text pcurve(const Arc& k,const StepSurface& d,const Text& surface,V p,V q) {
        auto point=[&](double t) {
            if (t==0 && k.type==Arc::spline) return p;
            if (t==1 && k.type==Arc::spline) return q;
            return k.point(k.type==Arc::spline?t*t*(3-2*t):t);
        };
        auto angle=[&](V r) { return dmath::atan2(in(r,d.y()),in(r,d.x)); };
        double middle=angle(point(.5)-d.p);
        if (middle<0) middle+=2*pi;
        auto uv=[&](double t) {
            auto v=point(t)-d.p;
            double u=middle+std::remainder(angle(v)-middle,2*pi);
            double h=in(v,d.z);
            double z=d.kind==S::sphere?dmath::atan2(h,norm(projection(v,d.z))):h/d.r;
            return V{u,z,0};
        };
        double tol=std::max(5e-13,1e-14*norm(d.p)/d.r);
        auto fit=Approximation(uv,uv(0),uv(1),tol);
        if (d.kind!=S::sphere) for (auto& v:fit.poles) v[1]*=d.r;
        for (auto& t:fit.knots) t=k.begin+t*k.span;
        auto chart=part("(GEOMETRIC_REPRESENTATION_CONTEXT(2) PARAMETRIC_REPRESENTATION_CONTEXT() "
                        "REPRESENTATION_CONTEXT('','2D'))");
        auto def=set("DEFINITIONAL_REPRESENTATION('',("+spline(fit,2)+"),"+chart+")");
        return set("PCURVE('',"+surface+","+def+")");
    }
    Text directed(const Text& e,bool forward) { return set("ORIENTED_EDGE('',*,*,"+e+","+yes(forward)+")"); }
    Text loop(const List& row,bool outer) {
        return set(Text(outer?"FACE_OUTER_BOUND":"FACE_BOUND")+"('',"+set("EDGE_LOOP('',"+list(row)+")")+",.T.)");
    }
    Text complete(const StepSurface& a) {
        if (a.kind==S::sphere) {
            auto p=node(a.p-a.z*a.r),q=node(a.p+a.z*a.r);
            auto e=edge(p,q,circle(a.p,a.y()*(-1),a.x,a.r));
            return loop({directed(e,true),directed(e,false)},true);
        }
        if (a.kind==S::torus) {
            auto v=node(a.p+a.x*(a.r+a.k));
            auto u=edge(v,v,circle(a.p,a.z,a.x,a.k+a.r));
            auto t=edge(v,v,circle(a.p+a.x*a.k,a.y()*(-1),a.x,a.r));
            List l={directed(u,true),directed(t,a.sense>0),directed(u,false),directed(t,a.sense<0)};
            return loop(l,true);
        }
        refuse("open face without loops");
    }

    // Rational Bézier surface in homogeneous form. The first parameter follows the first edge of the outer
    // loop.
    template<std::size_t N,std::size_t M>
    Text bezier(const V (&p)[N][M],const double (&w)[N][M]){
        List points,weights;
        for(std::size_t i=0;i<N;++i){
            List row,sizes;
            for(std::size_t j=0;j<M;++j){
                if(!(w[i][j]>0)) refuse("non-positive Bézier weight");
                row.push_back(point(p[i][j]*(1/w[i][j])));
                sizes.push_back(number(w[i][j]));
            }
            points.push_back(list(row));
            weights.push_back(list(sizes));
        }
        auto u=std::to_string(N),v=std::to_string(M);
        return set("(BOUNDED_SURFACE() B_SPLINE_SURFACE("+std::to_string(N-1)+","+std::to_string(M-1)+
            ","+list(points)+",.UNSPECIFIED.,.F.,.F.,.F.) B_SPLINE_SURFACE_WITH_KNOTS(("+
            u+","+u+"),("+v+","+v+"),(0.,1.),(0.,1.),.UNSPECIFIED.) GEOMETRIC_REPRESENTATION_ITEM() "
            "RATIONAL_B_SPLINE_SURFACE("+list(weights)+") REPRESENTATION_ITEM('') SURFACE())");
    }

    // Taylor up to degree 12 per 22.5 degrees, then multiplication by the linear radius. The remainder in the
    // unit direction is per component at most (pi/8)^13/13! before the rounding of the coefficients.
    static constexpr int degree=13;
    std::array<V,degree+1> spiral(V a,V b,V c){
        V u=projection(a-c,Z),v=projection(b-c,Z);
        double h=dmath::atan2(cross(u,v)[2],in(u,v));
        V x=one(u),y=cross(Z,x);
        std::array<V,degree+1> power{},result{};
        power[0]=c+Z*(a[2]-c[2]);
        power[1]=Z*(b[2]-a[2]);
        double f=1;
        for(int i=0;i<degree;++i){
            auto t=(i%2?y:x)*(i%4<2?f:-f);
            power[i]=power[i]+t*norm(u);
            power[i+1]=power[i+1]+t*(norm(v)-norm(u));
            f*=h/(i+1);
        }
        for(int j=0;j<=degree;++j){
            double factor=1;
            for(int i=0;i<=j;++i){
                result[j]=result[j]+power[i]*factor;
                if(i<j) factor*=(j-i)/double(degree-i);
            }
        }
        result.front()=a;
        result.back()=b;
        return result;
    }
    Text half_band(const feat::Piece& s){
        auto v=[](const feat::P& p)->V{return {ben(p[0]),ben(p[1]),ben(p[2])};};
        auto& l=s.loops.front();
        auto a=spiral(v(l[0].p),v(l[1].p),v(s.c));
        auto b=spiral(v(l[3].p),v(l[2].p),v(s.c));
        if(s.type=="helicoid"){
            V p[degree+1][2];
            double w[degree+1][2];
            for(int i=0;i<=degree;++i){
                p[i][0]=a[i]; p[i][1]=b[i];
                w[i][0]=w[i][1]=1;
            }
            return bezier(p,w);
        }
        V p[degree+1][3];
        double w[degree+1][3];
        for(int i=0;i<=degree;++i){
            w[i][0]=w[i][2]=1; w[i][1]=std::sqrt(.5);
            p[i][0]=a[i]; p[i][2]=b[i];
            p[i][1]=V{a[i][0],a[i][1],b[i][2]}*w[i][1];
        }
        return bezier(p,w);
    }

    Text course(const feat::Piece& s){
        auto& l=s.loops.front();
        auto v=[](const feat::P& p)->V{return {ben(p[0]),ben(p[1]),ben(p[2])};};
        if(s.type=="bilinear"){
            V p[2][2]={{v(l[0].p),v(l[3].p)},{v(l[1].p),v(l[2].p)}};
            double w[2][2]={{1,1},{1,1}};
            return bezier(p,w);
        }
        // A circular arc in homogeneous Bernstein form. Both arcs have the same opening angle and so the same
        // weights.
        V p[3][2]{};
        double w[3][2]{};
        for(int i:{0,1}){
            w[0][i]=w[2][i]=1;
            if(i && l.size()==3){
                p[0][1]=p[2][1]=v(l[2].p);
                w[1][1]=w[1][0];
                p[1][1]=p[0][1]*w[1][1];
            } else {
                V c=v(l[2*i].c);
                V a=p[0][i]=v(l[i?3:0].p),b=p[2][i]=v(l[i?2:1].p);
                V u=(a-c)+(b-c);
                double h=w[1][i]=norm(u)/ (2*norm(a-c));
                p[1][i]=c*h+u*(.5/h);
            }
        }
        return bezier(p,w);
    }

    Text roll(const feat::Face9& f){
        auto& s=*f.piece;
        auto& l=s.loops.front();
        auto v=[](const feat::P& p)->V{return {ben(p[0]),ben(p[1]),ben(p[2])};};
        V a=v(l[3].c),b=v(l[1].c);
        V e[3]={a,a+b-f.c,b};
        V u=one(v(l[0].p)-a),t=one(v(l[1].p)-b);
        V rad[3]={u,u+t,t};
        double h[3]={1.,std::sqrt(.5),1.},d=ben(s.s);
        // Along the quarter ellipse its center E and radial direction U are rational with a common denominator
        // H. For the normal arc U -> n we choose the weights 1+U.n, 1+U.n and 2. The homogeneous middle point
        // then has d(U+n) as its radius vector. Multiply the two quadratic Bernstein forms by H².
        double w[5][3]{},bin[5]={1,4,6,4,1};
        V p[5][3]{};
        for(int i=0;i<3;++i) for(int j=0;j<3;++j){
            int k=i+j;
            double m=h[i]*h[j]/bin[k]*(i==1?2:1)*(j==1?2:1);
            double q=1+in(rad[i],f.n);
            w[k][0]+=m*q; w[k][1]+=m*q; w[k][2]+=2*m;
            p[k][0]=p[k][0]+(e[j]+rad[j]*d)*(m*q);
            p[k][1]=p[k][1]+(e[j]*q+(rad[j]+f.n)*d)*m;
            p[k][2]=p[k][2]+(e[j]+f.n*d)*(2*m);
        }
        return bezier(p,w);
    }

    // Interpolate along the path in Chebyshev points. Across the path the rolling arc is rational quadratic.
    // The weight of the middle control point depends on the path parameter too.
    Text roll_edge(const feat::Piece& s){
        auto& l=s.loops.front();
        static const Approximation::Matrix matrix;
        Approximation::Piece a,b,m,g;
        for(int i=0;i<10;++i){
            auto t=matrix.t[i];
            a[i]=l[0].track(t);
            b[i]=l[2].track(1-t);
            auto c=s.center_points(t),v=(a[i]-c)+(b[i]-c);
            double w=norm(v)/(2*ben(s.r));
            g[i]={w,0,0};
            m[i]=c*w+v*(.5/w);
        }
        auto x=Approximation::fit(a),y=Approximation::fit(b),z=Approximation::fit(m),h=Approximation::fit(g);
        V p[10][3]; double w[10][3];
        for(int i=0;i<10;++i){
            p[i][0]=x[i]; p[i][1]=z[i]; p[i][2]=y[i];
            w[i][0]=w[i][2]=1; w[i][1]=h[i][0];
        }
        // Intermediate check on the three homogeneous control points per arc: within 1e-9 mm and within 1e-8 of
        // the rolling radius (a thin tube otherwise measures relatively wrong: volume and area depend on r).
        const double bound=std::min(1e-9,1e-8*ben(s.r));
        for(int i=0;i<20;++i){
            double t=(i+.5)/20;
            V begin=l[0].track(t),end=l[2].track(1-t),c=s.center_points(t);
            V v=(begin-c)+(end-c);
            double k=norm(v)/(2*ben(s.r));
            const double error=std::max({norm(Approximation::value(x,t)-begin),norm(Approximation::value(y,t)-end),
                norm(Approximation::value(z,t)*(1/Approximation::value(h,t)[0])-(c+v*(.5/(k*k))))});
            if(error>1e-9) refuse("rolling path too steep for a B-spline");
            if(error>bound) refuse("rolling path: B-spline not within 1e-8 of the rolling radius (tube too thin for this approximation)");
        }
        return bezier(p,w);
    }

    static V xyz(free11::P p) { return {p.x,p.y,p.z}; }
    struct Knots {
        List values,multiplicity;
        explicit Knots(const free11::Row& row) {
            for (std::size_t i=0,j;i<row.size();i=j) {
                for (j=i+1;j<row.size() && row[j]==row[i];++j) {}
                values.push_back(number(row[i]));
                multiplicity.push_back(std::to_string(j-i));
            }
        }
    };
    Text curve(const nurbs::Curve& k) {
        if (k.g==1 && k.p.size()==2)
            return curve(Arc{Arc::line},xyz(k.p[0]),xyz(k.p[1]));
        List poles,w;
        for (auto p:k.p) poles.push_back(point(xyz(p)));
        for (auto x:k.w) w.push_back(number(x));
        Knots t(k.k);
        auto base_part=std::to_string(k.g)+","+list(poles)+",.UNSPECIFIED.,"+
                       yes(norm(xyz(k.p.front())-xyz(k.p.back()))<1e-10)+",.F.";
        auto end=list(t.multiplicity)+","+list(t.values)+",.UNSPECIFIED.)";
        if (std::all_of(k.w.begin(),k.w.end(),[](double x){return x==1;}))
            return set("B_SPLINE_CURVE_WITH_KNOTS('',"+base_part+","+end);
        return set("(BOUNDED_CURVE() B_SPLINE_CURVE("+base_part+") B_SPLINE_CURVE_WITH_KNOTS("+
                   end+" CURVE() GEOMETRIC_REPRESENTATION_ITEM() RATIONAL_B_SPLINE_CURVE("+
                   list(w)+") REPRESENTATION_ITEM(''))");
    }
    Text surface_area(const free11::Patch& l) {
        List poles,w;
        bool rational=false,u_closed=true,v_closed=true;
        for (std::size_t i=0;i<l.p.size();++i) {
            List row,gew;
            for (std::size_t j=0;j<l.p[i].size();++j) {
                row.push_back(point(xyz(l.p[i][j])));
                gew.push_back(number(l.w[i][j]));
                rational|=l.w[i][j]!=1;
                if (!i && norm(xyz(l.p[i][j])-xyz(l.p.back()[j]))>1e-10) u_closed=false;
                if (!j && norm(xyz(l.p[i][j])-xyz(l.p[i].back()))>1e-10) v_closed=false;
            }
            poles.push_back(list(row));
            w.push_back(list(gew));
        }
        Knots u(l.ku),v(l.kv);
        auto base_part=std::to_string(l.gu)+","+std::to_string(l.gv)+","+list(poles)+
                       ",.UNSPECIFIED.,"+yes(u_closed)+","+yes(v_closed)+",.F.";
        auto end=list(u.multiplicity)+","+list(v.multiplicity)+","+
                  list(u.values)+","+list(v.values)+",.UNSPECIFIED.)";
        if (!rational) return set("B_SPLINE_SURFACE_WITH_KNOTS('',"+base_part+","+end);
        return set("(BOUNDED_SURFACE() B_SPLINE_SURFACE("+base_part+") B_SPLINE_SURFACE_WITH_KNOTS("+
                   end+" GEOMETRIC_REPRESENTATION_ITEM() RATIONAL_B_SPLINE_SURFACE("+
                   list(w)+") REPRESENTATION_ITEM('') SURFACE())");
    }
    // A round tube as one surface, closed around the section: the circle as a rational quadratic with nine control
    // points. The first and last column are the spline of the seam itself, so both sides of the seam cancel exactly.
    Text tube(const feat::Piece& s){
        const double u[]={1,1,0,-1,-1,-1,0,1,1},v[]={0,1,1,1,0,-1,-1,-1,0};
        free11::Patch l;
        l.gu=Approximation::degree;
        l.gv=2;
        l.kv={0,0,0,.25,.25,.5,.5,.75,.75,1,1,1};
        for (int j=0;j<9;++j) {
            const Approximation a([&](double t)->V{return s.tube(t,u[j],v[j]);},s.loops.front().front().stretches);
            l.p.resize(a.poles.size());
            l.w.resize(a.poles.size());
            for (std::size_t i=0;i<a.poles.size();++i) {
                const V& p=a.poles[i];
                l.p[i].push_back({p[0],p[1],p[2]});
                l.w[i].push_back(j%2?std::sqrt(.5):1);
            }
            if (j) continue;
            for (double t:a.knots) l.ku.insert(l.ku.end(),l.gu+(t==0 || t==1),t);
        }
        return surface_area(l);
    }
    // The faces of an oriented shell (also of an open sheet body), with their edges and points.
    List faces_of(const nurbs::Solid& g) {
        List points,edges,faces;
        for (auto p:g.points) points.push_back(node(xyz(p)));
        for (auto& e:g.edges)
            edges.push_back(edge(points[e.a],points[e.b],curve(e.curve)));
        for (auto& v:g.fields) {
            List loops;
            for (auto& l:v.loops) {
                List r;
                for (int id:l) r.push_back(directed(edges[std::abs(id)-1],id>0));
                loops.push_back(loop(r,loops.empty()));
            }
            Text d;
            bool same=v.patch.gu || !v.around;
            if (v.analytic) {
                const auto& a=*v.analytic;
                const S s[]={S::plane,S::cylinder,S::cone,S::sphere,S::torus};
                StepSurface o{s[a.kind],xyz(a.o),xyz(a.z),xyz(a.x),a.r};
                o.k=a.k;
                d=surface(o);
                same=a.sense;
            } else if (v.turned) {
                const auto axis=set("AXIS1_PLACEMENT('',"+point(xyz(*v.turned))+","+direction(V{0,0,1})+")");
                d=set("SURFACE_OF_REVOLUTION('',"+curve(nurbs::times(nurbs::edge(v.patch,3)))+","+axis+")");
                same=!v.around;
            } else if (v.patch.gu && v.around) {
                // Reverse the u axis too. The outer loop then always runs positively in the parameter chart of
                // the spline.
                auto l=v.patch;
                std::reverse(l.p.begin(),l.p.end());
                std::reverse(l.w.begin(),l.w.end());
                std::reverse(l.ku.begin(),l.ku.end());
                for (auto& t:l.ku) t=1-t;
                d=surface_area(l);
            } else if (v.patch.gu) d=surface_area(v.patch);
            else d=surface({v.radius?S::cylinder:S::plane,xyz(v.c),xyz(v.n),transverse(xyz(v.n)),v.radius});
            faces.push_back(set("ADVANCED_FACE('',"+list(loops)+","+d+","+yes(same)+")"));
        }
        return faces;
    }
    // An open sheet body: one open shell in a surface model.
    struct OpenShell { const nurbs::Solid& g; };
    List shape(const OpenShell& o) {
        representation="MANIFOLD_SURFACE_SHAPE_REPRESENTATION";
        auto shell=set("OPEN_SHELL('',"+list(faces_of(o.g))+")");
        return {set("SHELL_BASED_SURFACE_MODEL('',("+shell+"))")};
    }
    List shape(const nurbs::Solid& g) {
        g.check();
        List faces=faces_of(g);
        auto shell=[&](std::size_t i,std::size_t j) {
            return set("CLOSED_SHELL('',"+list(List(faces.begin()+i,faces.begin()+j))+")");
        };
        if (g.parts && g.cavities.empty()) {
            // Every connected part (through shared edges) is a solid of its own.
            std::vector<std::size_t> group(g.fields.size()),first(g.edges.size(),g.fields.size());
            for (std::size_t j=0;j<group.size();++j) group[j]=j;
            auto locate=[&](std::size_t i) { while (group[i]!=i) i=group[i]; return i; };
            for (std::size_t j=0;j<g.fields.size();++j) for (auto& l:g.fields[j].loops) for (int id:l) {
                auto& e=first[std::size_t(std::abs(id)-1)];
                if (e==g.fields.size()) e=j; else group[locate(j)]=locate(e);
            }
            List out;
            std::vector<char> handled(g.fields.size(),0);
            for (std::size_t j=0;j<g.fields.size();++j) {
                if (handled[locate(j)]) continue;
                handled[locate(j)]=1;
                List part;
                for (std::size_t i=j;i<g.fields.size();++i) if (locate(i)==locate(j)) part.push_back(faces[i]);
                out.push_back(set("MANIFOLD_SOLID_BREP('',"+set("CLOSED_SHELL('',"+list(part)+")")+")"));
            }
            return out;
        }
        if (g.cavities.empty()) return {set("MANIFOLD_SOLID_BREP('',"+shell(0,faces.size())+")")};
        List cavities;
        for (std::size_t i=0;i<g.cavities.size();++i) {
            auto h=shell(g.cavities[i],i+1<g.cavities.size()?g.cavities[i+1]:faces.size());
            cavities.push_back(set("ORIENTED_CLOSED_SHELL('',*,"+h+",.T.)"));
        }
        return {set("BREP_WITH_VOIDS('',"+shell(0,g.cavities.front())+","+list(cavities)+")")};
    }
#include "io/step_sweep.inc"

    List shape(const feat::Skin& g) {
        List knots,edges,solids,cavities;
        std::map<int,List> parts;
        for(auto& p:g.points) knots.push_back(node(p));
        for(auto& e:g.edges){
            V p=g.points[e.a],q=g.points[e.b];
            if(e.track){
                auto k=spline(e.stretches?Approximation(e.track,e.stretches):Approximation(e.track,p,q,1e-10),3);
                edges.push_back(edge(knots[e.a],knots[e.b],k));
                continue;
            }
            if(e.kind=="spiral"){
                List poles;
                for(auto x:spiral(p,q,e.c)) poles.push_back(point(x));
                auto k=set("B_SPLINE_CURVE_WITH_KNOTS('',13,"+list(poles)+
                    ",.UNSPECIFIED.,.F.,.F.,(14,14),(0.,1.),.UNSPECIFIED.)");
                edges.push_back(edge(knots[e.a],knots[e.b],k));
                continue;
            }
            Arc b{Arc::line};
            if(!e.kind.empty()){
                V u=p-e.c,v=q-e.c;
                b.p=e.c; b.n=one(cross(u,v));
                b.type=e.kind=="ellipse"?Arc::ellipse:Arc::circle;
                if(b.type==Arc::ellipse && norm(u)<norm(v)) std::swap(u,v);
                b.x=one(u); b.a=norm(u); b.b=norm(v);
                if(e.kind=="miter"){
                    b.type=Arc::ellipse;
                    if(u[2]!=0) std::swap(u,v);
                    b.x=one(u); b.a=norm(u); b.b=b.a/std::sqrt(2.);
                }
            }
            edges.push_back(edge(knots[e.a],knots[e.b],curve(b,p,q)));
        }
        for(auto& f:g.faces){
            auto& s=*f.piece;
            List loops;
            for(auto& l:f.loops){
                List row;
                for(auto k:l) row.push_back(directed(edges[std::abs(k)-1],k>0));
                loops.push_back(loop(row,loops.empty()));
            }
            StepSurface a{S::plane,f.c,f.n};
            a.r=ben(s.r);
            if(s.type=="sphere"){
                a.kind=S::sphere;
                // Keep both parametric poles outside the piece of sphere.
                V middle{};
                for(auto& r:s.loops.front()){
                    V p{ben(r.p[0]),ben(r.p[1]),ben(r.p[2])};
                    middle=middle+(p-a.p);
                }
                a.z=transverse(one(middle));
            }
            if(s.type=="cylinder" || s.type=="roof_cylinder") a.kind=S::cylinder;
            if(s.type=="roof_sphere") a.kind=S::sphere;
            if(s.type=="cone"){a.kind=S::cone; a.k=dmath::tan(ben(s.s));}
            if(s.type=="torus"){a.kind=S::torus; a.k=a.r; a.r=ben(s.s);}
            a.x=transverse(a.z);
            if(s.type=="roof_sphere" || s.type=="roof_cylinder") a.x=Z*(-1);
            auto face=s.type=="roll"?roll(f):
                s.type=="roll_edge"?roll_edge(s):
                s.type=="tube"?tube(s):
                s.type=="spiral" || s.type=="helicoid"?half_band(s):
                s.type=="bilinear" || s.type=="variation"?course(s):surface(a);
            parts[s.part].push_back(set("ADVANCED_FACE('',"+list(loops)+","+face+","+yes(f.positive)+")"));
        }
        for(auto& [part,faces]:parts){
            auto shell=set("CLOSED_SHELL('',"+list(faces)+")");
            if(part<0) cavities.push_back(set("ORIENTED_CLOSED_SHELL('',*,"+shell+",.T.)"));
            else if(!part && !cavities.empty()) solids.push_back(set("BREP_WITH_VOIDS('',"+shell+","+list(cavities)+")"));
            else solids.push_back(set("MANIFOLD_SOLID_BREP('',"+shell+")"));
        }
        return solids;
    }

    List shape(Geometry g) {
        const auto& b=g.b;
        List surfaces,knots,edges,faces;
        std::vector<Arc> curves;
        // When two consecutive vertices lie within rounding distance in the decimal output, drop the zero edge
        // on both sides. A loop may not vanish entirely.
        std::vector<Id> ids(g.points.size());
        std::iota(ids.begin(),ids.end(),0);
        auto id=[&](Id i) { while (ids[i]!=i) i=ids[i]; return i; };
        for (Id j=0;j<b.edges.size();++j) {
            auto& e=b.edges[j];
            V p=g.points[e.a],q=g.points[e.b];
            double margin=1e-14*std::max(norm(p),norm(q));
            if (e.a!=e.b && norm(p-q)<=margin) {
                auto f=g.arc_function(j);
                if (f && norm(f(.5)-p)<=margin) ids[id(e.b)]=id(e.a);
            }
            if (id(e.a)==id(e.b) && e.a!=e.b) curves.push_back({Arc::line});
            else curves.push_back(g.edge_arc(j));
        }
        for (Id i=0;i<g.faces.size();++i) {
            auto& d=g.faces[i];
            // The material sense on a cross strip is the same at both caps. In STEP the normal belongs to the
            // oriented loop. The sign follows from the chords plus the segments of the conics.
            if (d.kind==S::plane && !b.freeform->cut_bound) {
                double sign=0;
                for (auto l:b.faces[i].loops) g.traverse(l,[&](Id h) {
                    auto& t=b.half_edges[h];
                    V p=g.points[t.begin]-d.p,q=g.points[b.half_edges[t.opposite].begin]-d.p;
                    sign+=in(cross(p,q),d.z);
                    auto& k=curves.at(t.edge);
                    if (k.type==Arc::circle || k.type==Arc::ellipse) {
                        auto sense=h==b.edges[t.edge].forward?1:-1;
                        sign+=sense*in(k.n,d.z)*k.a*k.b*(k.span-dmath::sin(k.span));
                    }
                });
                if (!sign) refuse("orientation of a planar loop undetermined");
                d.sense=sign>0?1:-1;
            }
            if (d.kind!=S::sphere) continue;
            V n{},x{};
            bool parallel=true;
            for (auto l:b.faces[i].loops) g.traverse(l,[&](Id h) {
                auto& k=curves.at(b.half_edges[h].edge);
                if (k.type!=Arc::circle) parallel=false;
                else if (n==V{}) { n=k.n; x=k.x; }
                else if (norm(cross(n,k.n))>1e-10) parallel=false;
            });
            if (parallel && n!=V{}) { d.z=n; d.x=x; }
            if (!parallel) {
                std::vector<V> edge_arc;
                bool pole=false;
                for (auto l:b.faces[i].loops) g.traverse(l,[&](Id h) {
                    auto& k=curves.at(b.half_edges[h].edge);
                    if (!k.point) return;
                    if (k.type==Arc::circle) for (int sense:{1,-1}) {
                        auto q=d.p+d.z*(d.r*sense)-k.p;
                        double t=dmath::atan2(in(q,cross(k.n,k.x)),in(q,k.x));
                        if (t<-1e-12) t+=2*pi;
                        if (std::abs(in(q,k.n))<d.r*1e-8 && t<=k.span+1e-12) pole=true;
                    }
                    edge_arc.push_back(one(g.points[b.half_edges[h].begin]-d.p));
                    for (int j=1;j<12;++j) edge_arc.push_back(one(k.point(double(j)/12)-d.p));
                });
                auto distance=[&](V z) {
                    double m=1;
                    for (auto& v:edge_arc) m=std::min(m,norm(cross(v,z)));
                    return m;
                };
                double m=distance(d.z);
                if (pole || m<.01) for (int j=0;j<20;++j) {
                    double h=(j+.5)/20,s=std::sqrt(1-h*h),t=j*pi*(3-std::sqrt(5.));
                    V z{s*dmath::cos(t),s*dmath::sin(t),h};
                    if (distance(z)>m) {
                        d.z=z;
                        d.x=transverse(z);
                        m=distance(z);
                    }
                }
            }
        }
        for (auto& a:g.faces) surfaces.push_back(surface(a));
        knots.resize(g.points.size());
        for (Id j=0;j<knots.size();++j) if (ids[j]==j) knots[j]=node(g.points[j]);
        for (Id j=0;j<b.edges.size();++j) {
            auto& e=b.edges[j];
            auto& k=curves[j];
            if (id(e.a)==id(e.b) && e.a!=e.b) { edges.emplace_back(); continue; }
            V p=g.points[e.a],q=g.points[e.b];
            auto c=curve(k,p,q);
            List pc;
            if (k.type!=Arc::line) for (Id i:{g.face(e.forward),g.face(e.back)}) {
                auto& d=g.faces[i];
                if (!d.lateral() && d.kind!=S::sphere) continue;
                if (k.type==Arc::circle && norm(cross(d.z,k.n))<1e-10) continue;
                pc.push_back(pcurve(k,d,surfaces[i],p,q));
            }
            if (!pc.empty()) c=set("SURFACE_CURVE('',"+c+","+list(pc)+",.CURVE_3D.)");
            edges.push_back(edge(knots[id(e.a)],knots[id(e.b)],c));
        }
        std::vector<Id> owner(b.loops.size(),none);
        std::vector<bool> cavity;
        for (Id i=0;i<b.faces.size();++i) {
            auto& a=g.faces[i];
            for (auto& part:g.parts(i,curves)) {
                List loops;
                if (part.empty()) loops.push_back(complete(a));
                for (auto l:part) {
                    owner[l]=Id(faces.size());
                    List row;
                    g.traverse(l,[&](Id h) {
                        auto j=b.half_edges[h].edge;
                        if (edges.at(j).empty()) return;
                        row.push_back(directed(edges.at(j),h==b.edges[j].forward));
                    });
                    if (row.empty()) refuse("loop vanishes in the rounding");
                    loops.push_back(loop(row,part.size()==1));
                }
                faces.push_back(set("ADVANCED_FACE('',"+list(loops)+","+surfaces[i]+","+yes(a.sense>0)+")"));
                cavity.push_back(b.shells[b.faces[i].shell].cavity || (part.empty() && a.sense<0));
            }
        }
        // After separating the islands the shell can fall apart too.
        std::vector<Id> group(faces.size());
        std::iota(group.begin(),group.end(),0);
        auto locate=[&](Id i) { while (group[i]!=i) i=group[i]; return i; };
        for (auto& e:b.edges) {
            auto k=[&](Id h) { return locate(owner[b.half_edges[h].loop]); };
            Id a=k(e.forward),d=k(e.back);
            group[std::max(a,d)]=std::min(a,d);
        }
        std::vector<Shell> skin;
        std::vector<Id> numbering(faces.size(),none);
        for (Id i=0;i<faces.size();++i) {
            Id v=locate(i);
            if (numbering[v]==none) {
                numbering[v]=Id(skin.size());
                skin.push_back({{},cavity[v]});
            }
            skin[numbering[v]].faces.push_back(i);
        }
        List shells,solids;
        std::vector<List> cavities(skin.size());
        for (Id i=0;i<skin.size();++i) {
            List row;
            auto& s=skin[i];
            for (auto v:s.faces) row.push_back(faces.at(v));
            shells.push_back(set("CLOSED_SHELL('',"+list(row)+")"));
            if (s.cavity) {
                Id j=i;
                while (j>0 && skin[j].cavity) --j;
                if (skin[j].cavity) refuse("cavity without an outer shell");
                cavities[j].push_back(set("ORIENTED_CLOSED_SHELL('',*,"+shells.back()+",.T.)"));
            }
        }
        for (Id i=0;i<skin.size();++i) if (!skin[i].cavity) {
            if (cavities[i].empty()) solids.push_back(set("MANIFOLD_SOLID_BREP('',"+shells[i]+")"));
            else solids.push_back(set("BREP_WITH_VOIDS('',"+shells[i]+","+list(cavities[i])+")"));
        }
        return solids;
    }
    template<class Bound> void write(const Bound& g,const Text& path) { save(volume(g),path); }
    static void save(const Text& t,const Text& path) {
        std::ofstream out(std::filesystem::u8path(path),std::ios::binary);
        out<<t;
        out.close();
        if (!out) throw std::runtime_error("STEP file not written");
    }
    // What every file begins with: #1 to #9.
    void opening() {
        set("APPLICATION_CONTEXT('automotive design')");
        set("APPLICATION_PROTOCOL_DEFINITION('international standard','automotive_design',2000,#1)");
        set("PRODUCT_CONTEXT('',#1,'mechanical')");
        set("PRODUCT_DEFINITION_CONTEXT('part definition',#1,'design')");
        set("(LENGTH_UNIT() NAMED_UNIT(*) SI_UNIT(.MILLI.,.METRE.))");
        set("(NAMED_UNIT(*) PLANE_ANGLE_UNIT() SI_UNIT($,.RADIAN.))");
        set("(NAMED_UNIT(*) SI_UNIT($,.STERADIAN.) SOLID_ANGLE_UNIT())");
        set("UNCERTAINTY_MEASURE_WITH_UNIT(LENGTH_MEASURE(1.E-9),#5,'distance_accuracy_value','')");
        set("(GEOMETRIC_REPRESENTATION_CONTEXT(3) GLOBAL_UNCERTAINTY_ASSIGNED_CONTEXT((#8)) "
            "GLOBAL_UNIT_ASSIGNED_CONTEXT((#5,#6,#7)) REPRESENTATION_CONTEXT('','3D'))");
    }
    struct Product { Text definition,shape,representation; };
    Product product(const Text& name) {
        Product p;
        const auto id=set("PRODUCT('"+name+"','"+name+"','',(#3))");
        p.definition=set("PRODUCT_DEFINITION('design','',"+set("PRODUCT_DEFINITION_FORMATION('','',"+id+")")+",#4)");
        p.shape=set("PRODUCT_DEFINITION_SHAPE('','',"+p.definition+")");
        set("PRODUCT_RELATED_PRODUCT_CATEGORY('part',$,("+id+"))");
        return p;
    }
    void represent(Product& p,const Text& kind,const List& shapes) {
        p.representation=set(kind+"('',"+list(shapes)+",#9)");
        set("SHAPE_DEFINITION_REPRESENTATION("+p.shape+","+p.representation+")");
    }
    template<class Bound> Product solid(const Bound& g,const Text& name) {
        auto p=product(name);
        auto shapes=shape(g);
        shapes.insert(shapes.begin(),base({},Z,X));
        represent(p,representation,shapes);
        return p;
    }
    Text closing() {
        data+="ENDSEC;\nEND-ISO-10303-21;\n";
        return std::move(data);
    }
    // The whole file as text.
    template<class Bound> Text volume(const Bound& g) {
        opening();
        solid(g,KERNEL_NAME);
        return closing();
    }
};
}

// ---------------------------------------------------------------- several solids
namespace {
// Text in a file of ISO 10303-21: quotes and backslashes doubled, everything beyond ASCII as \X2\ with four hex digits per UTF-16 unit.
Text step_name(const std::string& utf8) {
    Text t;
    for (std::size_t i=0;i<utf8.size();) {
        const auto c=static_cast<unsigned char>(utf8[i++]);
        if (c<0x80) {
            if (c=='\'' || c=='\\') t+=char(c);
            t+=c<0x20?' ':char(c);
            continue;
        }
        int more=c>=0xf0?3:c>=0xe0?2:1;
        std::uint32_t x=c&(0x3f>>more);
        for (;more>0 && i<utf8.size();--more) x=x<<6|(static_cast<unsigned char>(utf8[i++])&0x3f);
        auto unit=[&](std::uint32_t u) { for (int k=12;k>=0;k-=4) t+="0123456789ABCDEF"[u>>k&15]; };
        t+="\\X2\\";
        if (x>=0x10000) { unit(0xd800+((x-0x10000)>>10)); unit(0xdc00+((x-0x10000)&0x3ff)); } else unit(x);
        t+="\\X0\\";
    }
    return t;
}
// The bound with its NURBS geometry, as the output of one solid has it.
template<class F> auto with_geometry(const BRep& bound,F&& f) {
    if (bound.faces.empty()) refuse("empty solid");
    BRep own;
    if (!bound.freeform) {
        own.freeform=std::make_shared<freeform::Geometry>();
        // The STEP output derives every edge itself from the surfaces, so it does not need the algebraic
        // intersection curves.
        freeform::adopt_bound(own,bound,{},false);
    }
    try { return f(Geometry(bound.freeform?bound:own)); }
    catch (const freeform::boundary::Split&) { refuse("undecided cut branch"); }
}
}
struct StepAssembly::Inner {
    File file;
    std::string name;
    std::vector<File::Product> parts;
    struct Use { std::size_t part; Text name; V o,z,x; };
    std::vector<Use> uses;
    template<class Bound> std::size_t add(const std::string& n,const Bound& g) {
        parts.push_back(file.solid(g,step_name(n)));
        return parts.size()-1;
    }
};
StepAssembly::StepAssembly(const std::string& name):b_(std::make_unique<Inner>()) {
    b_->name=name;
    b_->file.opening();
}
StepAssembly::~StepAssembly()=default;
std::size_t StepAssembly::part(const std::string& name,const nurbs::Solid& g) { return b_->add(name,g); }
std::size_t StepAssembly::part(const std::string& name,const feat::Skin& g) { return b_->add(name,g); }
std::size_t StepAssembly::part(const std::string& name,const BRep& g) {
    return with_geometry(g,[&](const Geometry& x) { return b_->add(name,x); });
}
void StepAssembly::use(std::size_t part,const std::string& name,V o,V z,V x) {
    require(part<b_->parts.size(),"STEP: unknown part");
    b_->uses.push_back({part,step_name(name),o,z,x});
}
void StepAssembly::write(const std::string& path) {
    auto& f=b_->file;
    auto root=f.product(step_name(b_->name));
    const auto origin=f.base({},Z,X);
    List places{origin};
    for (auto& u:b_->uses) places.push_back(f.base(u.o,u.z,u.x));
    f.represent(root,"SHAPE_REPRESENTATION",places);
    for (std::size_t i=0;i<b_->uses.size();++i) {
        const auto& u=b_->uses[i];
        const auto& p=b_->parts[u.part];
        const auto use=f.set("NEXT_ASSEMBLY_USAGE_OCCURRENCE('"+std::to_string(i+1)+"','"+u.name+"','',"+root.definition+","+p.definition+",$)");
        const auto shape=f.set("PRODUCT_DEFINITION_SHAPE('','',"+use+")");
        const auto motion=f.set("ITEM_DEFINED_TRANSFORMATION('','',"+origin+","+places[i+1]+")");
        const auto relation=f.set("(REPRESENTATION_RELATIONSHIP('','',"+p.representation+","+root.representation+
                                  ") REPRESENTATION_RELATIONSHIP_WITH_TRANSFORMATION("+motion+") SHAPE_REPRESENTATION_RELATIONSHIP())");
        f.set("CONTEXT_DEPENDENT_SHAPE_REPRESENTATION("+relation+","+shape+")");
    }
    File::save(f.closing(),path);
}

double write_step(const body_sweep::Shell& g,const std::string& path) {
    g.validation();
    File b;
    b.write(g,path);
    return b.fit_error;
}

void feat::step(const feat::Skin& g,const std::string& path) {
    File{}.write(g,path);
}
std::string feat::step_text(const feat::Skin& g) {
    return File{}.volume(g);
}
void write_step(const nurbs::Solid& bound,const std::string& path) {
    File{}.write(bound,path);
}
void write_step_open(const nurbs::Solid& bound,const std::string& path) {
    File{}.write(File::OpenShell{bound},path);
}

void write_step(const BRep& bound,const std::string& path) {
    with_geometry(bound,[&](const Geometry& g) { File{}.write(g,path); });
}
// The same STEP as text, without a file (the route rond reads its own output back this way).
std::string step_text(const nurbs::Solid& bound) {
    return File{}.volume(bound);
}
std::string step_text(const BRep& bound) {
    return with_geometry(bound,[](const Geometry& g) { return File{}.volume(g); });
}
}

