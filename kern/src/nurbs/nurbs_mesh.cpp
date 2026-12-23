#include "nurbs/nurbs.h"
#include "solids/chart_mesh.h"
#include "core/libm.h"
#include <unordered_map>
#include <cstdio>
#include <stdexcept>

namespace wkern::detail { void chart_mesh(Mesh&,const std::vector<std::array<Id,2>>&); }

namespace wkern::nurbs {
namespace {
using Series=std::vector<Id>;
using Sample=freeform::Sample6;

// Does every triangle stay a real triangle with the same direction when the points (mm) are in the STL as
// binary32? As in write_stl: the mesh points in µm (times 1000 below), divided by 1000 in the STL and rounded.
// Two equal points are no error: write_stl merges them.
template<class F> bool keeps_binary32(const std::vector<std::array<Id,3>>& triangles,const F& point) {
    auto um=[](const Sample& p) { return Sample{p[0]*1000,p[1]*1000,p[2]*1000}; };
    auto round=[](const Sample& p) {
        Sample q;
        for (int i=0;i<3;++i) q[i]=double(float(p[i]/1000));
        return q;
    };
    auto normal=[](const Sample& a,const Sample& b,const Sample& c) {
        const P u{b[0]-a[0],b[1]-a[1],b[2]-a[2]},w{c[0]-a[0],c[1]-a[1],c[2]-a[2]};
        return cross(u,w);
    };
    for (auto& t:triangles) {
        const Sample a=um(point(t[0])),b=um(point(t[1])),c=um(point(t[2]));
        const Sample x=round(a),y=round(b),z=round(c);
        if (x==y || y==z || z==x) continue;
        bool straight=true;
        for (int i=0;i<3 && straight;++i) {
            const int j=(i+1)%3;
            straight=(y[i]-x[i])*(z[j]-x[j])==(z[i]-x[i])*(y[j]-x[j]);
        }
        if (straight || !(dot(normal(x,y,z),normal(a,b,c))>0)) return false;
    }
    return true;
}

int count(int degree,const Row& knots) {
    int n=0;
    for (std::size_t i=1;i<knots.size();++i) if (knots[i]>knots[i-1]) ++n;
    return degree==1 && n==1 ? 1 : std::clamp(48*n,64,256);
}
// A mesh of more than MESH_BUDGET points (an STL of over a million triangles, e.g. from thousands of small
// faces with finely fitted edges) becomes more economical: small edges not sampled denser than FINE mm and an
// inner grid not finer than GRID mm. A smaller mesh keeps its sampling.
constexpr std::size_t MESH_BUDGET=std::size_t(1)<<19;
constexpr double FINE=0.005,GRID=0.05;
int count(const Curve& k,bool economical) {
    const int n=count(k.g,k.k);
    if (!economical || n<=8) return n;
    double l=0;
    P a=k(0);
    for (int i=1;i<=16;++i) { const P b=k(i/16.); l+=norm(b-a); a=b; }
    return l>=n*FINE ? n : std::max(8,int(std::ceil(l/FINE)));
}

// A triangle that falls on a straight line or flips in binary32 (a spike of three edge samples on a nearly
// straight edge): flip its side with a neighbor if both new triangles hold in binary32 and have the same sense
// in the chart. Only for a face that would otherwise make the STL refuse.
template<class F> void repair_binary32(Mesh& chart,const F& point) {
    auto& d=chart.triangles;
    const auto& q=chart.samples;
    auto keeps=[&](const std::array<Id,3>& t) { return keeps_binary32(std::vector<std::array<Id,3>>{t},point); };
    auto sense=[&](Id a,Id b,Id c) {
        const double z=(q[b][0]-q[a][0])*(q[c][1]-q[a][1])-(q[b][1]-q[a][1])*(q[c][0]-q[a][0]);
        return z>0?1:z<0?-1:0;
    };
    for (int trial=0;trial<1000;++trial) {
        std::unordered_map<std::uint64_t,std::size_t> flank;
        for (std::size_t j=0;j<d.size();++j) for (int k=0;k<3;++k)
            flank[std::uint64_t(d[j][k])<<32|d[j][(k+1)%3]]=j;
        bool done=true,rotated=false;
        for (std::size_t j=0;j<d.size() && !rotated;++j) {
            if (keeps(d[j])) continue;
            done=false;
            for (int k=0;k<3 && !rotated;++k) {
                const Id a=d[j][k],b=d[j][(k+1)%3],c=d[j][(k+2)%3];
                const auto t=flank.find(std::uint64_t(b)<<32|a);
                if (t==flank.end()) continue;
                auto& n=d[t->second];
                const Id x=n[0]!=a && n[0]!=b ? n[0] : n[1]!=a && n[1]!=b ? n[1] : n[2];
                const std::array<Id,3> t1{a,x,c},t2{x,b,c};
                const int s=sense(a,b,c);
                if (!s || sense(a,x,c)!=s || sense(x,b,c)!=s || !keeps(t1) || !keeps(t2)) continue;
                d[j]=t1;
                n=t2;
                rotated=true;
            }
        }
        if (done || !rotated) return;
    }
}
}

Mesh triangulate(const Solid& g) {
    Mesh mesh;
    auto append=[&](P p) {
        mesh.samples.push_back({p.x,p.y,p.z});
        return Id(mesh.samples.size()-1);
    };
    for (P p:g.points) append(p);
    // One row per shared edge. Divide opposite sides of a tensor product equally fine, also across the seam of
    // closed patches.
    std::vector<int> n;
    auto steps=[&](const Field& v,int axis) {
        const auto& l=v.patch;
        const int patch=axis ? count(l.gv,l.kv) : count(l.gu,l.ku);
        return std::max({16,patch,n[std::abs(v.side[axis])],n[std::abs(v.side[axis+2])]});
    };
    auto sample_mesh=[&](bool economical) {
        n.assign(1,0);
        for (const auto& e:g.edges) n.push_back(count(e.curve,economical));
        bool modify=true;
        while (modify) {
            modify=false;
            for (auto& v:g.fields) if (v.complete) for (int axis:{0,1}) {
                const int m=steps(v,axis);
                for (int i:{axis,axis+2}) if (auto id=std::abs(v.side[i]))
                    if (n[id]<m) {n[id]=m; modify=true;}
            }
        }
    };
    sample_mesh(false);
    // Size of the mesh: the edge samples, the grids of the full patches and the inner grids.
    std::size_t points=0;
    for (int x:n) points+=std::size_t(x);
    for (auto& v:g.fields)
        points+=v.complete ? std::size_t(steps(v,0))*std::size_t(steps(v,1)) : v.radius>0 || !v.patch.p.empty() ? 36*36 : 0;
    const bool economical=points>MESH_BUDGET;
    if (economical) sample_mesh(true);
    std::vector<Series> rows(1);
    for (const auto& e:g.edges) {
        const int m=n[rows.size()];
        auto& r=rows.emplace_back();
        r.push_back(e.a);
        for (int i=1;i<m;++i) r.push_back(append(e.curve(double(i)/m)));
        r.push_back(e.b);
    }
    auto edge_row=[&](int id) {
        auto r=rows[std::abs(id)];
        if (id<0) std::reverse(r.begin(),r.end());
        return r;
    };
    for (auto& v:g.fields) if (v.complete) {
        const int t_now=steps(v,0),nv=steps(v,1);
        std::array<Series,4> side;
        for (int i=0;i<4;++i) side[i]=edge_row(v.side[i]);
        for (int i=0;i<4;++i) if (side[i].empty()) {
            int j=(i+1)%4;
            while (side[j].empty()) j=(j+1)%4;
            side[i].assign(1+(i%2?nv:t_now),side[j].front());
        }
        auto three=[&](Id a,Id b,Id c) {
            if (v.around) std::swap(b,c);
            if (a!=b && b!=c && a!=c) mesh.triangles.push_back({a,b,c});
        };
        Series previous=side[0],r(t_now+1);
        for (int j=1;j<=nv;++j) {
            r[0]=side[3][nv-j];
            r[t_now]=side[1][j];
            for (int i=1;i<t_now;++i) r[i]=j==nv ? side[2][t_now-i] :
                append(v.patch(double(i)/t_now,double(j)/nv).p);
            for (int i=1;i<=t_now;++i) {
                Id a=previous[i-1],b=previous[i],c=r[i],d=r[i-1];
                // The even step counts put the diagonal from the corner to the inner grid in all four corners.
                // A chord between two edge samples could also lie in the adjacent cap, especially at a touch
                // point.
                if ((i+j)%2==0) {three(a,b,c); three(a,c,d);}
                else {three(a,b,d); three(b,c,d);}
            }
            r.swap(previous);
        }
    } else {
        const int id=std::abs(v.loops.front().front());
        Chart k(v,g.edges[id-1].curve(.5));
        const int sense=v.around?-1:1;
        // The chart numbers only the edge samples of this face, ascending in the same order as in the mesh (the
        // cover depends only on that order), then the inner points: no chart the size of the whole mesh per
        // face.
        std::vector<Id> edge;
        for (auto& loop:v.loops) for (int e:loop) { auto r=edge_row(e); edge.insert(edge.end(),r.begin(),r.end()); }
        std::stable_sort(edge.begin(),edge.end());
        edge.erase(std::unique(edge.begin(),edge.end()),edge.end());
        const std::size_t own=edge.size();
        Id m0=Id(own);
        auto local=[&](Id j) { return Id(std::lower_bound(edge.begin(),edge.begin()+std::ptrdiff_t(own),j)-edge.begin()); };
        // In the chart a pole (the apex of a cone) is a side of the patch, not a point. With sides: an edge that ends there gets an end of
        // its own on that side, where it arrives. The same point of the mesh, so the triangle between two of them has no area.
        auto beside_pole=[&](P& q,int e,bool end) {
            const auto j=k.surface_area(q.x,q.y);
            const double du=norm(j.du),dv=norm(j.dv);
            if (std::min(du,dv)>1e-12*std::max(du,dv)) return false;
            const P near=k.uv(g.edges[std::size_t(std::abs(e)-1)].curve((e>0)==end?1-1e-5:1e-5));
            (du<dv?q.x:q.y)=du<dv?near.x:near.y;
            return true;
        };
        auto cover=[&](bool grid,const std::vector<Sample>& away,bool sides) {
            Mesh chart;
            edge.resize(own);
            m0=Id(own);
            chart.samples.resize(own);
            std::vector<std::array<Id,2>> flanks;
            for (auto& loop:v.loops) {
                std::array<Id,2> pole{none,none}; // the last edge arrived there, the first one left from there
                for (int e:loop) {
                auto r=edge_row(e);
                for (Id& j:r) {
                    auto p=mesh.samples[j];
                    P q;
                    // As in measuring: an edge point up to 1e-6 off the patch (fitting error of an approximated
                    // rolling ball face) only as a second attempt.
                    try { q=k.uv({p[0],p[1],p[2]}); }
                    catch (const Unsupported&) { k.tol=1e-6; q=k.uv({p[0],p[1],p[2]}); k.tol=1e-7; }
                    const bool end=&j==&r.back();
                    if (sides && (end || &j==&r.front()) && beside_pole(q,e,end)) {
                        edge.push_back(j);
                        chart.samples.push_back({q.x,sense*q.y,0});
                        j=m0++;
                    } else {
                        j=local(j);
                        chart.samples[j]={q.x,sense*q.y,0};
                    }
                }
                for (std::size_t i=1;i<r.size();++i) flanks.push_back({r[i-1],r[i]});
                if (e==loop.front()) pole[1]=r.front();
                else if (pole[0]!=r.front()) flanks.push_back({pole[0],r.front()});
                pole[0]=r.back();
                }
                if (pole[0]!=pole[1]) flanks.push_back(pole);
            }
            try { detail::chart_mesh(chart,flanks); }
            catch (const std::runtime_error& e) {
                // Trace: which face has an edge that intersects itself or runs the wrong way.
                if (environment_set("WKERN_ROUND_TRACE")) {
                    Sample lo=mesh.samples[edge.front()],hi=lo;
                    for (Id j:edge) for (int c=0;c<3;++c) { lo[c]=std::min(lo[c],mesh.samples[j][c]); hi[c]=std::max(hi[c],mesh.samples[j][c]); }
                    std::fprintf(stderr,"mesh: %s on a face with %zu loops, %zu edge samples, box (%g,%g,%g)-(%g,%g,%g)\n",e.what(),
                                 v.loops.size(),edge.size(),lo[0],lo[1],lo[2],hi[0],hi[1],hi[2]);
                    for (auto& loop:v.loops) {
                        std::fprintf(stderr,"   loop with %zu edges:",loop.size());
                        for (int e2:loop) {
                            auto r2=edge_row(e2);
                            const auto& a=mesh.samples[r2.front()];
                            const auto& m=mesh.samples[r2[r2.size()/2]];
                            std::fprintf(stderr," [%d: %zu, (%.6g,%.6g,%.6g) (%.6g,%.6g,%.6g)]",e2,r2.size(),a[0],a[1],a[2],m[0],m[1],m[2]);
                        }
                        std::fprintf(stderr,"\n");
                    }
                }
                throw;
            }
            std::vector<Sample> inner;
            if (grid) {
                auto a=chart.samples[flanks.front()[0]],z=a;
                for (auto e:flanks) for (int i:{0,1}) {
                    a[i]=std::min(a[i],chart.samples[e[0]][i]);
                    z[i]=std::max(z[i],chart.samples[e[0]][i]);
                }
                // The grid at the size of the face (the bounding box of its edge samples).
                auto lo=mesh.samples[edge[flanks.front()[0]]],hi=lo;
                for (auto e:flanks) for (int i:{0,1,2}) {
                    lo[i]=std::min(lo[i],mesh.samples[edge[e[0]]][i]);
                    hi[i]=std::max(hi[i],mesh.samples[edge[e[0]]][i]);
                }
                const double size=dmath::hypot(hi[0]-lo[0],hi[1]-lo[1],hi[2]-lo[2]);
                const int m=!economical || size>=36*GRID ? 36 : std::max(4,int(std::ceil(size/GRID)));
                for (int i=0;i<m;++i) for (int j=0;j<m;++j) {
                    const Sample q{a[0]+(z[0]-a[0])*(i+.47)/m,a[1]+(z[1]-a[1])*(j+.53)/m,0};
                    if (std::find(away.begin(),away.end(),q)==away.end()) inner.push_back(q);
                }
            }
            freeform::refine_chart(chart,inner);
            return chart;
        };
        auto space=[&](const Mesh& chart,Id i)->Sample {
            if (i<m0) return mesh.samples[edge[i]];
            auto q=chart.samples[i];
            P p=k.surface_area(q[0],sense*q[1]).p;
            return {p.x,p.y,p.z};
        };
        const bool grid=v.radius>0 || !v.patch.p.empty();
        bool sides=false;
        Mesh chart;
        try { chart=cover(grid,{},sides); }
        catch (const std::runtime_error&) { // an opening beside the straight line from an edge to a pole taken as a point
            sides=true;
            chart=cover(grid,{},sides);
        }
        // A face with only edge samples can give long narrow fans that fall on a straight line or flip in
        // binary32 (STL). Then do the face again, with a grid of inner points.
        if (!grid && !keeps_binary32(chart.triangles,[&](Id i){return space(chart,i);}))
            chart=cover(true,{},sides);
        std::vector<Sample> inner;
        auto spatial=[&] {
            inner.clear();
            for (std::size_t i=m0;i<chart.samples.size();++i) inner.push_back(space(chart,Id(i)));
        };
        auto point=[&](Id i) { return i<m0 ? mesh.samples[edge[i]] : inner[i-m0]; };
        spatial();
        // If a triangle still falls on a straight line or flips in binary32, a grid point lies close to the
        // edge (or there is a spike of three edge samples): remove those grid points and try again; if a spike
        // of edge samples remains, flip a side.
        if (!keeps_binary32(chart.triangles,point)) {
            std::vector<Sample> away;
            for (int trial=0;trial<4;++trial) {
                std::size_t before=away.size();
                for (auto& t:chart.triangles)
                    if (!keeps_binary32(std::vector<std::array<Id,3>>{t},point))
                        for (Id i:t) if (i>=m0) away.push_back(chart.samples[i]);
                if (away.size()==before) break;
                chart=cover(true,away,sides);
                spatial();
                if (keeps_binary32(chart.triangles,point)) break;
            }
            if (!keeps_binary32(chart.triangles,point)) repair_binary32(chart,point);
        }
        const Id n0=Id(mesh.samples.size());
        for (auto& m:inner) append({m[0],m[1],m[2]});
        for (auto t:chart.triangles) {
            for (Id& i:t) i=i<m0 ? edge[i] : n0+(i-m0);
            if (t[0]==t[1] || t[1]==t[2] || t[2]==t[0]) continue; // along a pole
            mesh.triangles.push_back(t);
        }
    }
    for (auto& p:mesh.samples) for (double& x:p) x*=1000;
    if (!closed(mesh)) freeform::separate_fans(mesh);
    return mesh;
}
}
