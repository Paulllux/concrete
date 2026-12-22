// Measurement and mesh of a swept shell: quadrature per face and triangles on the edges.
#include "sweep/sweep_body.h"
#include <chrono>
#include <cstdlib>
#include <iostream>
#include <algorithm>
#include <numeric>
#include <limits>
#include "core/libm.h"
#include "core/instr.h"

namespace wkern::body_sweep {
Coord uv_size(const Face&,int,V3);
Coord uv_size(const Face&,int,V3,int);
void uv_size_forget();
bool uv_size_adaptive(const Face&,V3,double,Coord&);
void uv_mesh(const Face&,const std::vector<std::vector<Id>>&,Gauze&);
namespace {
template<class F> V3 derivative(F f,double t) {
    // The Gauss nodes lie in the interior of the interval.
    double h=std::min({.0001,t/3,(1-t)/3});
    return (1/(12*h))*(8*(f(t+h)-f(t-h))-(f(t+2*h)-f(t-2*h)));
}

Coord integral(const Shell& s,const Face& v,int n,V3 origin) {
    if(v.f && !v.uv.empty()) return uv_size(v,n,origin);
    if(!v.f) {
        if(v.d.type=="cone") return cone_size(s,v,n,origin);
        if(v.d.type=="sphere" || v.d.type=="cylinder" || v.d.type=="torus") return trim_size(s,v,n,origin);
        if(v.d.type!="plane") refuse("measurement of a trimmed non-planar surface");
        double a=0;
        for(auto& l:v.loops) for(int id:l) {
            auto& e=s.edges[instr::abs(id)-1];
            a+=(id>0?.5:-.5)*gl([&](double t) {
                return dot(cross(e.f(t)-v.d.c,derivative(e.f,t)),v.d.axis);
            },0,1,n);
        }
        return {dot(v.d.c-origin,v.d.axis)*a/3,v.positive?a:-a};
    }
    // Split the domain if the usual order doubling reaches its maximum at a difficult end of a face.
    auto sum=[&](const std::function<double(double)>& f) {
        if(n<=192) return gl(f,0,1,n);
        return gl(f,0,.5,n/2)+gl(f,.5,1,n/2);
    };
    auto fit=[&](bool area) {
        return sum([&](double u) {
            return sum([&](double t) {
                auto p=derivative([&](double x){return v.f(x,t);},u);
                auto q=derivative([&](double y){return v.f(u,y);},t);
                V3 nrm=cross(p,q);
                return area?norm(nrm):dot(v.f(u,t)-origin,nrm)/3;
            });
        });
    };
    return {fit(false),fit(true)};
}

bool straight(const Curve& f) {
    V3 p=f(0),d=f(1)-p;
    double tol=1e-10*norm(d);
    for(int i=1;i<12;++i) if(norm(cross(d,f(i/12.)-p))>tol) return false;
    return true;
}

using Series=std::vector<Id>;
using Rows=std::vector<Series>;

// Keep intermediate points on a straight edge out of the ear choice. Afterwards divide the adjacent ear at all nodes
// of that same edge.
void flat_mesh(const Face& v,const Rows& r,Gauze& g) {
    V3 x,y;
    base_perpendicular(v.d.axis,x,y);
    std::vector<std::vector<std::pair<V2,Id>>> loops;
    Rows deferred;
    for(const auto& l:v.loops) {
        auto& row=loops.emplace_back();
        for(int k:l) {
            auto ids=r[instr::abs(k)-1];
            if(k<0) std::reverse(ids.begin(),ids.end());
            V3 p=g.p[ids.front()],d=g.p[ids.back()]-p;
            bool segment=ids.size()>2 && std::all_of(ids.begin(),ids.end(),[&](Id i) {
                return norm(cross(d,g.p[i]-p))<=1e-4*dot(d,d);
            });
            if(segment) deferred.push_back(ids);
            for(size_t j=0;j+1<ids.size();++j) {
                auto q=g.p[ids[j]]-v.d.c;
                row.push_back({{dot(q,x),dot(q,y)},ids[j]});
                if(segment) break;
            }
        }
    }
    auto t=triangulate(loops);
    for(auto& ids:deferred) {
        bool ok=false;
        for(size_t i=0;i<t.size() && !ok;++i) for(int j=0;j<3;++j) {
            if(t[i][j]!=ids.front() || t[i][(j+1)%3]!=ids.back()) continue;
            Id top=t[i][(j+2)%3];
            t[i]={ids[0],ids[1],top};
            for(size_t k=1;k+1<ids.size();++k) t.push_back({ids[k],ids[k+1],top});
            ok=true;
            break;
        }
        if(!ok) refuse("intermediate points of a planar edge not found again");
    }
    // An almost straight ear can flip when rounded to STL coordinates. Then replace the diagonal of the adjacent pair
    // by the other one, provided the quadrilateral stays convex after rounding too.
    auto valid=[&](Id a,Id b,Id c) {
        auto left=[&](V3 p,V3 q,V3 h){return dot(cross(q-p,h-p),v.d.axis)>0;};
        auto stl=[&](Id i) {
            V3 p=g.p[i];
            for(double& h:p) h=float(h*1000/1000);
            return p;
        };
        return left(g.p[a],g.p[b],g.p[c]) && left(stl(a),stl(b),stl(c));
    };
    for(auto& d:t) if(!valid(d[0],d[1],d[2])) {
        bool ok=false;
        for(int i=0;i<3 && !ok;++i) {
            auto a=d[i],b=d[(i+1)%3],c=d[(i+2)%3];
            for(auto& e:t) if(!ok) for(int j=0;j<3;++j) {
                if(e[j]!=b || e[(j+1)%3]!=a) continue;
                auto h=e[(j+2)%3];
                if(valid(c,a,h) && valid(h,b,c)) {
                    d={c,a,h};
                    e={h,b,c};
                    ok=true;
                    break;
                }
            }
        }
        if(!ok) refuse("no stable STL diagonal on a planar section");
    }
    g.t.insert(g.t.end(),t.begin(),t.end());
}
}

Coord measure(const Shell& s) {
    Coord m;
    // The flux through a closed shell does not change under a shift of the origin. Keep the terms small for a distant
    // placement.
    V3 origin{};
    if(s.points.empty()) refuse("shell without vertices");
    for(auto p:s.points) origin=origin+p;
    origin=(1./s.points.size())*origin;
    // Length unit of the shell: the largest distance of a vertex to the origin.
    double L=0;
    for(auto p:s.points) L=std::max(L,norm(p-origin));
    const bool clock=std::getenv("WKERN_MEASURE_TRACE")!=nullptr;
    uv_size_forget();
    for(auto& v:s.faces) {
        const auto t0=std::chrono::steady_clock::now();
        int end=0;
        // Trimmed free face: grid and boundary separately and adaptively; if that fails, the order ladder.
        if(Coord b;v.f && !v.uv.empty() && uv_size_adaptive(v,origin,L,b)) {
            m.volume+=b.volume;
            m.area+=b.area;
            if(clock) std::cerr<<"measure face "<<(&v-&s.faces[0])<<" n 0 "<<std::chrono::duration<double>(std::chrono::steady_clock::now()-t0).count()<<" s\n";
            continue;
        }
        auto a=integral(s,v,12,origin);
        for(int n:{24,48,96,192,384}) {
            auto b=integral(s,v,n,origin);
            if(!(b.area>0 && std::isfinite(b.area+b.volume))) refuse("invalid surface integral");
            bool equal=instr::abs(a.volume-b.volume)<1e-9*(1+instr::abs(b.volume)) &&
                        instr::abs(a.area-b.area)<1e-9*(1+b.area);
            // At the last order: the same bound relative to the size of the shell, so that an enlarged solid gets the
            // same relative accuracy as the original.
            bool last=n==384 || (n==192 && !v.f);
            if(!equal && last)
                equal=instr::abs(a.volume-b.volume)<1e-9*(L*L*L+instr::abs(b.volume)) &&
                       instr::abs(a.area-b.area)<1e-9*(L*L+b.area);
            a=b;
            end=n;
            if(equal) break;
            if(last && v.f && !v.uv.empty()) {
                // Edges that are only C1 (piecewise computed intersection curves) converge slowly in four panels per
                // edge: take more.
                auto c=uv_size(v,384,origin,64),d=uv_size(v,384,origin,128);
                if(instr::abs(c.volume-d.volume)<1e-9*(L*L*L+instr::abs(d.volume)) &&
                   instr::abs(c.area-d.area)<1e-9*(L*L+d.area) && d.area>0 && std::isfinite(d.area+d.volume)) {a=d;break;}
                // A short piece at the end of an edge (the tail of an intersection curve to a degenerate end): panels
                // refined towards the ends.
                c=uv_size(v,384,origin,-8);
                d=uv_size(v,384,origin,-16);
                if(instr::abs(c.volume-d.volume)<1e-9*(L*L*L+instr::abs(d.volume)) &&
                   instr::abs(c.area-d.area)<1e-9*(L*L+d.area) && d.area>0 && std::isfinite(d.area+d.volume)) {a=d;break;}
            }
            if(last) refuse("surface integral does not converge");
        }
        m.volume+=a.volume;
        m.area+=a.area;
        if(clock) std::cerr<<"measure face "<<(&v-&s.faces[0])<<" n "<<end<<" "<<std::chrono::duration<double>(std::chrono::steady_clock::now()-t0).count()<<" s\n";
    }
    uv_size_forget();
    if(!(m.volume>0)) refuse("non-positive volume of the shell");
    return m;
}

Mesh mesh(const Shell& s) {
    Gauze g;
    g.p=s.points;
    Rows r(s.edges.size());
    std::vector<int> n(r.size()+1,1);
    // Divide a curved edge once for both neighbors. Opposite sides of a parameter region get the same number of
    // intervals.
    for(size_t i=0;i<r.size();++i) {
        auto& f=s.edges[i].f;
        if(straight(f)) continue;
        double angle=0;
        V3 prior=f(1./32)-f(0);
        for(int j=2;j<=32;++j) {
            V3 d=f(j/32.)-f((j-1)/32.);
            angle+=dmath::atan2(norm(cross(prior,d)),dot(prior,d));
            prior=d;
        }
        n[i+1]=std::clamp(int(angle*16)+1,12,256);
    }
    // Edges of trimmed free faces get, even when straight, a sample distance of at most a fortieth of the shell: the
    // inner mesh halves only inner edges.
    {
        V3 lo=s.points.front(),hi=lo;
        for(auto p:s.points) for(int k=0;k<3;++k) {lo[k]=std::min(lo[k],p[k]);hi[k]=std::max(hi[k],p[k]);}
        double h=norm(hi-lo)/40;
        for(auto& v:s.faces) if(v.f && !v.uv.empty()) for(auto& l:v.loops) for(int k:l) {
            int i=instr::abs(k)-1;
            auto& f=s.edges[i].f;
            double length=0;
            for(int j=0;j<8;++j) length+=norm(f((j+1)/8.)-f(j/8.));
            if(h>0) n[i+1]=std::max(n[i+1],std::min(256,int(std::ceil(length/h))));
        }
    }
    // A very short edge can zigzag after rounding. Make two consecutive samples lie several float steps apart, even if
    // the opposite edge is much longer.
    auto limit=n;
    for(size_t i=0;i<r.size();++i) {
        const auto& f=s.edges[i].f;
        double step=8*std::numeric_limits<float>::epsilon()*std::max(norm(f(0)),norm(f(1)));
        double length=norm(f(.5)-f(0))+norm(f(1)-f(.5));
        limit[i+1]=step>0?int(std::clamp(length/step,2.,256.)):256;
    }
    bool modify=true;
    while(modify) {
        modify=false;
        for(auto& v:s.faces) if(v.f) for(int i:{0,1}) {
            int a=instr::abs(v.sides[i]),b=instr::abs(v.sides[i+2]);
            if(a && b && limit[a]!=limit[b]) {
                limit[a]=limit[b]=std::min(limit[a],limit[b]);
                modify=true;
            }
            int m=std::max(n[a],n[b]);
            if(a && n[a]<m) {n[a]=m;modify=true;}
            if(b && n[b]<m) {n[b]=m;modify=true;}
        }
    }
    for(size_t i=1;i<n.size();++i) n[i]=std::min(n[i],limit[i]);
    for(size_t i=0;i<r.size();++i) {
        auto& e=s.edges[i];
        r[i].push_back(Id(e.a));
        for(int j=1;j<n[i+1];++j) r[i].push_back(g.point(e.f(double(j)/n[i+1])));
        r[i].push_back(Id(e.b));
    }
    // A narrow cell at a pole or seam can flip after rounding of a vertex. Choose a diagonal that keeps the
    // orientation.
    auto stable=[&](Id a,Id b,Id c) {
        if(a==b || b==c || c==a) return true;
        V3 x=g.p[a],y=g.p[b],z=g.p[c];
        auto stl=[](V3 p){for(auto& t:p) t=float(t*1000/1000);return p;};
        return dot(cross(y-x,z-x),cross(stl(y)-stl(x),stl(z)-stl(x)))>0;
    };
    auto three=[&](Id a,Id b,Id c){if(a!=b && b!=c && a!=c) g.three(a,b,c);};
    const bool clock=std::getenv("WKERN_MEASURE_TRACE")!=nullptr;
    for(auto& v:s.faces) {
        if(v.f && !v.uv.empty()) {
            const auto t0=std::chrono::steady_clock::now();
            const size_t was=g.t.size();
            uv_mesh(v,r,g);
            if(clock) std::cerr<<"mesh face "<<(&v-&s.faces[0])<<" triangles "<<g.t.size()-was<<" "
                <<std::chrono::duration<double>(std::chrono::steady_clock::now()-t0).count()<<" s\n";
            continue;
        }
        if(!v.f && (v.d.type=="sphere" || v.d.type=="cylinder" || v.d.type=="torus")) {
            trim_mesh(s,v,r,g);
            continue;
        }
        if(!v.f) {
            auto q=v;
            if(v.d.type=="cone" && v.positive==(v.d.s>0)) q.d.axis=-1*q.d.axis;
            flat_mesh(q,r,g);
            continue;
        }
        auto& z=v.sides;
        int t_now=std::max(n[instr::abs(z[0])],n[instr::abs(z[2])]);
        int nv=std::max(n[instr::abs(z[1])],n[instr::abs(z[3])]);
        if(!z[0] && !z[2]) t_now=24;
        if(!z[1] && !z[3]) nv=24;
        auto edge=[&](int i,int j)->Id {
            int id=z[i];
            if(!id) {id=z[(i+1)%4];j=0;}
            if(!id) refuse("two adjacent poles");
            return r[instr::abs(id)-1][id<0?n[-id]-j:j];
        };
        Series a(t_now+1),b(t_now+1);
        for(int j=0;j<=nv;++j) {
            for(int i=0;i<=t_now;++i) {
                if(j==0) b[i]=edge(0,i);
                else if(j==nv) b[i]=edge(2,t_now-i);
                else if(i==0) b[i]=edge(3,nv-j);
                else if(i==t_now) b[i]=edge(1,j);
                else b[i]=g.point(v.f(double(i)/t_now,double(j)/nv));
                if(i && j) {
                    Id p=a[i-1],q=a[i],h=b[i],k=b[i-1];
                    if((!stable(p,q,h) || !stable(p,h,k)) && stable(p,q,k) && stable(q,h,k)) {
                        three(p,q,k);
                        three(q,h,k);
                    } else {
                        three(p,q,h);
                        three(p,h,k);
                    }
                }
            }
            a.swap(b);
        }
    }
    return g.mesh();
}
}
