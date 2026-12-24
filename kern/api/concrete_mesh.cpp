// Mesh for the viewport: triangles per face with a fixed id per face and per edge, normals outward, and the
// edges as polylines. Same structure as nurbs::triangulate (nurbs/nurbs_mesh.cpp): shared edge samples, a
// planar chart per face (N::Chart), a constrained triangulation (chart_mesh) and interior points
// (refine_chart). Sampled here on a chord in mm instead of a fixed number per edge.
#include "concrete_internal.h"
#include "../src/core/threads.h"
#include "../src/solids/chart_mesh.h"
#include <algorithm>
#include <cmath>
#include <map>
#include <set>
#include <utility>

namespace wkern::detail { void chart_mesh(Mesh&,const std::vector<std::array<Id,2>>&); }

namespace concrete {
namespace {
namespace N=wkern::nurbs;
using NP=wkern::free11::P;
using wkern::free11::norm;
using wkern::Id;
using wkern::Mesh;

double distance_until_line(NP p,NP a,NP b) {
    const NP ab=b-a;
    const double l=dot(ab,ab);
    if (!(l>0)) return norm(p-a);
    return norm(p-(a+ab*(dot(p-a,ab)/l)));
}
bool straight(const N::Curve& k) {
    if (k.p.size()<=2) return true;
    const NP a=k.p.front(),b=k.p.back();
    const double l=norm(b-a);
    if (!(l>0)) return false;
    for (auto& q:k.p) if (distance_until_line(q,a,b)>1e-9*l) return false;
    return true;
}
void part(const N::Curve& k,double t0,NP p0,double t1,NP p1,double tol,int depth,int min_depth,std::vector<NP>& out,std::vector<double>* at) {
    const double tm=(t0+t1)/2;
    const NP pm=k(tm);
    if (depth<min_depth || (depth<14 && norm(pm-(p0+p1)/2)>tol)) {
        part(k,t0,p0,tm,pm,tol,depth+1,min_depth,out,at);
        out.push_back(pm);
        if (at) at->push_back(tm);
        part(k,tm,pm,t1,p1,tol,depth+1,min_depth,out,at);
    }
}
FaceKind kind(const N::Field& v) {
    if (v.analytic) {
        static const FaceKind s[]={FaceKind::plane,FaceKind::cylinder,FaceKind::cone,FaceKind::sphere,FaceKind::torus};
        const int i=v.analytic->kind;
        return i>=0 && i<5?s[i]:FaceKind::bspline;
    }
    if (v.patch.gu) return FaceKind::bspline;
    return v.radius?FaceKind::cylinder:FaceKind::plane;
}
NP unit(NP p) { const double l=norm(p); return l>0?p/l:NP{}; }
// A side of a patch that is one point (the apex of a cone, the pole of a sphere): there the parameter along the side is
// undetermined, and a loop through the point runs along the whole side in the chart.
struct Pole { bool fixed_u; double w; NP point; };
std::vector<Pole> poles(const N::Patch& l) {
    std::vector<Pole> r;
    if (l.p.empty()) return r;
    const std::size_t n=l.p.size(),m=l.p.front().size();
    double size=1;
    for (auto& row:l.p) for (NP q:row) size=std::max(size,norm(q));
    auto check=[&](bool fixed_u,std::size_t side,double w) {
        auto pole=[&](std::size_t i) { return fixed_u?l.p[side][i]:l.p[i][side]; };
        for (std::size_t i=1;i<(fixed_u?m:n);++i) if (norm(pole(i)-pole(0))>1e-12*size) return;
        r.push_back({fixed_u,w,pole(0)});
    };
    check(true,0,0); check(true,n-1,1); check(false,0,0); check(false,m-1,1);
    return r;
}
}

std::vector<NP> sample_mesh(const N::Curve& k,double tol,std::vector<double>* at) {
    std::vector<NP> out{k.p.front()};
    if (at) *at={0};
    if (!straight(k)) {
        std::vector<double> fraction{0};
        for (double t:k.k) if (t>fraction.back() && t<1) fraction.push_back(t);
        fraction.push_back(1);
        for (std::size_t i=1;i<fraction.size();++i) {
            const double a=fraction[i-1],b=fraction[i];
            const NP pa=i==1?k.p.front():k(a),pb=i+1==fraction.size()?k.p.back():k(b);
            part(k,a,pa,b,pb,tol,0,k.g>1?1:0,out,at);
            if (i+1<fraction.size()) { out.push_back(pb); if (at) at->push_back(b); }
        }
    }
    out.push_back(k.p.back());
    if (at) at->push_back(1);
    return out;
}

namespace {
// The mesh of a face in its chart: a sample is (u su, sense v sv). The first `edge` samples lie on the edges of the face.
struct Scaled { Mesh mesh; double su=1,sv=1; std::size_t edge=0; };
// Points halfway the edges inside the chart that leave the surface by more than the chord: a triangle that is well shaped in the
// chart can still span a wide angle of a face that is straight in one direction. flanks: the sides on the edges of the face, whose
// chord is that of the edge. at: the point in space of a place in the chart, space: of the samples on the edges.
template<class At> std::vector<wkern::freeform::Sample6> beyond_chord(const Scaled& c,const std::vector<std::array<Id,2>>& flanks,
                                                                     const std::vector<NP>& space,double chord,At at) {
    std::vector<wkern::freeform::Sample6> extra;
    std::set<std::pair<Id,Id>> seen;
    for (auto& f:flanks) seen.insert(std::minmax(f[0],f[1]));
    auto place=[&](Id i) { return i<c.edge?space[i]:at(c.mesh.samples[i][0],c.mesh.samples[i][1]); };
    for (auto& t:c.mesh.triangles) for (int i=0;i<3;++i) {
        const Id a=t[std::size_t(i)],b=t[std::size_t((i+1)%3)];
        if (!seen.insert(std::minmax(a,b)).second) continue;
        const auto &p=c.mesh.samples[a],&q=c.mesh.samples[b],&r=c.mesh.samples[t[std::size_t((i+2)%3)]];
        if (!(norm(at((p[0]+q[0])/2,(p[1]+q[1])/2)-(place(a)+place(b))/2)>chord)) continue;
        // Just inside the triangle: refine_chart skips a point on an edge.
        extra.push_back({.48*(p[0]+q[0])+.04*r[0],.48*(p[1]+q[1])+.04*r[1],0});
    }
    return extra;
}
} // namespace

Display remesh(const N::Solid& g,double chord) {
    Display w;
    // Shared samples: first the vertices, then per edge the intermediate points.
    std::vector<NP> all(g.points);
    std::vector<std::vector<Id>> rows(g.edges.size());
    for (std::size_t i=0;i<g.edges.size();++i) {
        const auto& e=g.edges[i];
        auto p=sample_mesh(e.curve,chord);
        auto& r=rows[i];
        r.push_back(e.a);
        for (std::size_t j=1;j+1<p.size();++j) { r.push_back(Id(all.size())); all.push_back(p[j]); }
        r.push_back(e.b);
    }
    std::vector<std::array<int,2>> neighbors(g.edges.size(),{-1,-1});
    for (std::size_t f=0;f<g.fields.size();++f)
        for (auto& loop:g.fields[f].loops) for (int e:loop) {
            auto& b=neighbors[std::abs(e)-1];
            (e>0?b[0]:b[1])=int(f);
        }
    for (std::size_t i=0;i<g.edges.size();++i) {
        Display::Edge r{int(i),neighbors[i][0],neighbors[i][1],{}};
        for (Id j:rows[i]) { const NP& p=all[j]; r.points.insert(r.points.end(),{float(p.x),float(p.y),float(p.z)}); }
        w.edges.push_back(std::move(r));
    }

    // Every face by itself, on the samples that it shares with its neighbors; then all of them after each other.
    struct Part { std::vector<NP> space,normal; std::vector<std::array<Id,3>> three; NP inner{}; };
    std::vector<Part> parts(g.fields.size());
    wkern::threads::for_all(parts.size(),[&](std::size_t f) {
        const N::Field& v=g.fields[f];
        auto& [space,normal,three,inner]=parts[f];
        if (v.complete) {
            // Full patch (also with poles): a grid on [0,1]², fine enough for the chord.
            auto n_along=[&](int axis) {
                double dev=0;
                const int N=8;
                for (int i=1;i<N;++i) for (int j=0;j<=N;++j) {
                    const double a=double(i)/N,b=double(j)/N,s=1./N;
                    auto pt=[&](double x){ return axis?v.patch(b,x).p:v.patch(x,b).p; };
                    dev=std::max(dev,norm(pt(a-s)+pt(a+s)-pt(a)*2)/2);
                }
                return std::clamp(int(std::ceil(N*std::sqrt(dev/chord))),4,400);
            };
            const int t_now=n_along(0),nv=n_along(1);
            for (int j=0;j<=nv;++j) for (int i=0;i<=t_now;++i) {
                const auto jet=v.patch(double(i)/t_now,double(j)/nv);
                space.push_back(jet.p);
                normal.push_back(unit(cross(jet.du,jet.dv)));
            }
            auto id=[&](int i,int j){ return Id(j*(t_now+1)+i); };
            for (int j=0;j<nv;++j) for (int i=0;i<t_now;++i) {
                Id a=id(i,j),b=id(i+1,j),c=id(i+1,j+1),d=id(i,j+1);
                auto append=[&](Id x,Id y,Id z) {
                    if (v.around) std::swap(y,z);
                    if (norm(cross(space[y]-space[x],space[z]-space[x]))>0) three.push_back({x,y,z});
                };
                append(a,b,c); append(a,c,d);
            }
            inner=v.patch(.5,.5).p;
        } else {
            const int first=std::abs(v.loops.front().front());
            N::Chart k(v,g.edges[first-1].curve(.5));
            const double sense=v.around?-1:1;
            std::vector<std::array<Id,2>> flanks;
            std::map<Id,Id> local;
            std::vector<NP> uv;
            auto place=[&](Id j) {
                auto [it,created]=local.emplace(j,Id(uv.size()));
                if (created) {
                    const NP p=all[j];
                    NP q;
                    try { q=k.uv(p); }
                    catch (const wkern::Unsupported&) { k.tol=1e-6; q=k.uv(p); k.tol=1e-7; }
                    uv.push_back(q);
                    space.push_back(p);
                }
                return it->second;
            };
            // An edge arrives in a pole with the parameter of its nearest sample; between two edges the loop follows the pole.
            const auto degenerate=poles(v.patch);
            auto place_end=[&](Id j,Id nearest) {
                for (auto& z:degenerate) if (norm(all[j]-z.point)<=1e-7) {
                    const NP near_uv=uv[place(nearest)],q=z.fixed_u?NP{z.w,near_uv.y,0}:NP{near_uv.x,z.w,0};
                    uv.push_back(q);
                    space.push_back(all[j]);
                    return Id(uv.size()-1);
                }
                return place(j);
            };
            for (auto& loop:v.loops) {
                std::vector<Id> ring;
                for (int e:loop) {
                    auto r=rows[std::abs(e)-1];
                    if (e<0) std::reverse(r.begin(),r.end());
                    const std::size_t n=r.size();
                    for (std::size_t i=0;i<n;++i) {
                        const Id q=i==0?place_end(r[0],r[1]):i+1==n?place_end(r[i],r[i-1]):place(r[i]);
                        if (ring.empty() || ring.back()!=q) ring.push_back(q);
                    }
                }
                if (ring.size()>1 && ring.front()==ring.back()) ring.pop_back();
                for (std::size_t i=0;i<ring.size();++i) {
                    const Id a=ring[i],b=ring[(i+1)%ring.size()];
                    if (norm(uv[a]-uv[b])>0) flanks.push_back({a,b});
                }
            }
            // The number of steps in both directions for which the chord stays within the bound, from second differences on a coarse
            // grid.
            double u0=1e300,u1=-1e300,v0=1e300,v1=-1e300;
            int t_now=1,nv=1;
            const bool curved=v.patch.gu || v.radius;
            if (curved) {
                for (auto& q:uv) { u0=std::min(u0,q.x); u1=std::max(u1,q.x); v0=std::min(v0,q.y); v1=std::max(v1,q.y); }
                const int N=8;
                double du=0,dv=0;
                for (int i=0;i<=N;++i) for (int j=0;j<=N;++j) {
                    auto pt=[&](int a,int b){ return k.surface_area(u0+(u1-u0)*a/N,v0+(v1-v0)*b/N).p; };
                    if (i>0 && i<N) du=std::max(du,norm(pt(i-1,j)+pt(i+1,j)-pt(i,j)*2)/2);
                    if (j>0 && j<N) dv=std::max(dv,norm(pt(i,j-1)+pt(i,j+1)-pt(i,j)*2)/2);
                }
                t_now=std::clamp(int(std::ceil(N/2.*std::sqrt(du/chord))),1,300);
                nv=std::clamp(int(std::ceil(N/2.*std::sqrt(dv/chord))),1,300);
            }
            auto mesh_scaled=[&](double su,double sv) {
                Scaled c{{},su,sv,uv.size()};
                Mesh& chart=c.mesh;
                for (auto& q:uv) chart.samples.push_back({q.x*su,sense*q.y*sv,0});
                try { wkern::detail::chart_mesh(chart,flanks); }
                catch (const std::runtime_error& e) {
                    if (wkern::environment_set("WKERN_MESH_TRACE")) {
                        std::fprintf(stderr,"mesh: %s on face %zu (patch %d radius %g about %d), %zu loops\n",e.what(),f,
                                     v.patch.gu,v.radius,int(v.around),v.loops.size());
                        for (auto& loop:v.loops) for (int e2:loop) {
                            auto r=rows[std::abs(e2)-1];
                            if (e2<0) std::reverse(r.begin(),r.end());
                            std::fprintf(stderr,"  edge %d g %d knots",e2,g.edges[std::abs(e2)-1].curve.g);
                            for (double t:g.edges[std::abs(e2)-1].curve.k) std::fprintf(stderr," %.17g",t);
                            std::fprintf(stderr,"\n  poles");
                            for (auto& q:g.edges[std::abs(e2)-1].curve.p) std::fprintf(stderr," (%.17g,%.17g,%.17g)",q.x,q.y,q.z);
                            std::fprintf(stderr,"\n");
                            for (Id j:r) { const NP p=all[j]; const NP q=uv[local.at(j)];
                                std::fprintf(stderr," (%.9g,%.9g,%.9g|%.12g,%.12g)",p.x,p.y,p.z,q.x,q.y); }
                            std::fprintf(stderr,"\n");
                        }
                    }
                    throw;
                }
                if (curved && t_now*nv>1) { // interior points where the face is curved
                    std::vector<wkern::freeform::Sample6> extra;
                    for (int i=0;i<t_now;++i) for (int j=0;j<nv;++j) {
                        const double a=u0+(u1-u0)*(i+.47)/t_now,b=v0+(v1-v0)*(j+.53)/nv;
                        extra.push_back({a*su,sense*b*sv,0});
                    }
                    wkern::freeform::refine_chart(chart,extra);
                }
                return c;
            };
            // The chart in roughly mm in both directions, for well-shaped triangles.
            double su=1,sv=1;
            if (v.patch.gu) {
                double lu=0,lv=0;
                for (int i=0;i<=4;++i) for (int j=0;j<=4;++j) {
                    const auto jet=v.patch(i/4.,j/4.);
                    lu+=norm(jet.du); lv+=norm(jet.dv);
                }
                su=std::max(lu/25,1e-9); sv=std::max(lv/25,1e-9);
            } else if (v.radius) su=v.radius;
            Scaled scaled=mesh_scaled(su,sv);
            if (curved) {
                // One percent of play: the step counts are estimates from a coarse grid, and an edge half a percent beyond the
                // chord is no reason to mesh the face again. Display only: no decision about the solid depends on it.
                auto beyond=[&] {
                    return beyond_chord(scaled,flanks,space,1.01*chord,
                                        [&](double x,double y) { return k.surface_area(x/scaled.su,sense*y/scaled.sv).p; });
                };
                auto extra=beyond();
                if (!extra.empty()) {
                    // One unit per step instead: a triangle that is well shaped in that chart is long where the face is straight.
                    scaled=mesh_scaled(u1>u0?t_now/(u1-u0):1,v1>v0?nv/(v1-v0):1);
                    for (int round=0;round<12 && scaled.mesh.triangles.size()<200000 && !(extra=beyond()).empty();++round)
                        wkern::freeform::refine_chart(scaled.mesh,extra);
                }
            }
            const Mesh& chart=scaled.mesh;
            for (std::size_t i=scaled.edge;i<chart.samples.size();++i) {
                const auto& m=chart.samples[i];
                const NP q{m[0]/scaled.su,sense*m[1]/scaled.sv,0};
                uv.push_back(q);
                space.push_back(k.surface_area(q.x,q.y).p);
            }
            for (auto& q:uv) {
                const auto jet=k.surface_area(q.x,q.y);
                normal.push_back(unit(cross(jet.du,jet.dv)));
            }
            double largest=-1;
            auto same_point=[&](Id a,Id b) { return norm(space[a]-space[b])==0; };
            for (auto& t:chart.triangles) {
                if (!degenerate.empty() && (same_point(t[0],t[1]) || same_point(t[1],t[2]) || same_point(t[2],t[0]))) continue;
                three.push_back(t);
                const auto &a=chart.samples[t[0]],&b=chart.samples[t[1]],&c=chart.samples[t[2]];
                const double area=(b[0]-a[0])*(c[1]-a[1])-(b[1]-a[1])*(c[0]-a[0]);
                if (std::abs(area)>largest) {
                    largest=std::abs(area);
                    const NP z=(uv[t[0]]+uv[t[1]]+uv[t[2]])/3;
                    inner=k.surface_area(z.x,z.y).p;
                }
            }
        }
        // Normals in the sense of the triangles (outward); degenerate (pole): that of the triangles.
        std::vector<NP> sum(space.size());
        double once=0;
        for (auto& t:three) {
            const NP n=cross(space[t[1]]-space[t[0]],space[t[2]]-space[t[0]]);
            for (Id i:t) { sum[i]=sum[i]+n; once+=dot(n,normal[i]); }
        }
        const double sign=once<0?-1:1;
        for (std::size_t i=0;i<normal.size();++i)
            normal[i]=norm(normal[i])>0?normal[i]*sign:unit(sum[i]);
    });
    std::size_t points=0,triangles=0;
    for (auto& x:parts) { points+=x.space.size(); triangles+=x.three.size(); }
    w.points.reserve(3*points); w.normals.reserve(3*points); w.triangles.reserve(3*triangles);
    for (std::size_t f=0;f<parts.size();++f) {
        auto& [space,normal,three,inner]=parts[f];
        Display::Face vl{int(f),kind(g.fields[f]),std::uint32_t(w.triangles.size()/3),std::uint32_t(three.size()),
                          {inner.x,inner.y,inner.z}};
        const auto base=std::uint32_t(w.points.size()/3);
        for (std::size_t i=0;i<space.size();++i) {
            w.points.insert(w.points.end(),{float(space[i].x),float(space[i].y),float(space[i].z)});
            w.normals.insert(w.normals.end(),{float(normal[i].x),float(normal[i].y),float(normal[i].z)});
        }
        for (auto& t:three) for (Id i:t) w.triangles.push_back(base+i);
        w.faces.push_back(vl);
        parts[f]={};
    }
    return w;
}

} // namespace concrete
