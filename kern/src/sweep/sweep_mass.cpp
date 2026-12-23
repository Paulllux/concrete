// Measurement and mesh of a swept shell: quadrature per face and triangles on the edges.
#include "sweep/sweep_body.h"
#include <chrono>
#include <cstdlib>
#include <iostream>
#include <string>
#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <numeric>
#include <limits>
#include "core/libm.h"
#include "core/threads.h"
#include "core/instr.h"

namespace wkern::body_sweep {
Coord uv_size(const Face&,int,V3);
Coord uv_size(const Face&,int,V3,int);
void uv_size_forget();
bool uv_size_adaptive(const Face&,V3,double,Coord&);
void uv_mesh(const Face&,const std::vector<std::vector<Id>>&,Gauze&,bool rough);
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
// of that same edge. False if a triangle would flip in the STL. high: first give every triangle the largest height that flips can reach. An ear
// over a very short edge, or over the corner between two edges that run on in one line, has almost none, and then rounding turns it over.
bool flat_mesh(const Face& v,const Rows& r,Gauze& g,bool high) {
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
    // Triangle d and its neighbor over one side get the other diagonal, if better(a,b,c,h) wants it: d is abc, the neighbor bah.
    auto flip=[&](std::array<Id,3>& d,auto better) {
        for(int i=0;i<3;++i) {
            const Id a=d[i],b=d[(i+1)%3],c=d[(i+2)%3];
            for(auto& e:t) for(int j=0;j<3;++j) {
                if(e[j]!=b || e[(j+1)%3]!=a) continue;
                const Id h=e[(j+2)%3];
                if(!better(a,b,c,h)) continue;
                d={c,a,h};
                e={h,b,c};
                return true;
            }
        }
        return false;
    };
    auto height=[&](Id a,Id b,Id c) {
        const V3 p=g.p[b]-g.p[a],q=g.p[c]-g.p[a];
        return dot(cross(p,q),v.d.axis)/std::max({norm(p),norm(q),norm(q-p)});
    };
    // Every flip makes the lowest of two heights larger, so this ends.
    auto higher=[&](Id a,Id b,Id c,Id h) {
        const double now=std::min(height(a,b,c),height(b,a,h)),then=std::min(height(c,a,h),height(h,b,c));
        return then>0 && then>now*(1+1e-6);
    };
    for(bool changed=high;changed;) {
        changed=false;
        for(auto& d:t) changed|=flip(d,higher);
    }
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
    for(auto& d:t) if(!valid(d[0],d[1],d[2]) &&
        !flip(d,[&](Id a,Id b,Id c,Id h) { return valid(c,a,h) && valid(h,b,c); })) return false;
    g.t.insert(g.t.end(),t.begin(),t.end());
    return true;
}
void flat_mesh(const Face& v,const Rows& r,Gauze& g) {
    if(!flat_mesh(v,r,g,false) && !flat_mesh(v,r,g,true)) refuse("no stable STL diagonal on a planar section");
}
}

namespace {
// Volume and area of one face, as its share of the flux through the shell. L: the length unit of the shell.
Coord face_size(const Shell& s,const Face& v,V3 origin,double L,int& end) {
    // Trimmed free face: grid and boundary separately and adaptively; if that fails, the order ladder.
    if(Coord b;v.f && !v.uv.empty() && uv_size_adaptive(v,origin,L,b)) return b;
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
        // An edge of a flat face can bend sharply somewhere: pieces that adapt to it.
        if(Coord d;last && !v.f && v.d.type=="plane" && uv_size_adaptive(charted(s,v),origin,L,d)) return d;
        if(last) refuse("surface integral does not converge");
    }
    return a;
}
}
Face charted(const Shell& s,const Face& v) {
    V3 x,y;
    base_perpendicular((v.positive?1.:-1.)*v.d.axis,x,y);
    double lo[2]={1e300,1e300},hi[2]={-1e300,-1e300};
    for(const auto& l:v.loops) for(int k:l) for(int i=0;i<=32;++i) {
        const V3 p=s.edges[instr::abs(k)-1].f(i/32.)-v.d.c;
        const double at[2]={dot(p,x),dot(p,y)};
        for(int c=0;c<2;++c) {lo[c]=std::min(lo[c],at[c]);hi[c]=std::max(hi[c],at[c]);}
    }
    double size[2];
    for(int c=0;c<2;++c) {const double m=.1*(hi[c]-lo[c]);lo[c]-=m;size[c]=hi[c]+m-lo[c];}
    const V3 o=v.d.c+lo[0]*x+lo[1]*y,p=size[0]*x,q=size[1]*y;
    Face w=v;
    w.f=[=](double a,double b) {return o+a*p+b*q;};
    w.jet=[=](double a,double b,V3& at,V3& du,V3& dv) {at=o+a*p+b*q;du=p;dv=q;};
    for(const auto& l:v.loops) {
        auto& row=w.uv.emplace_back();
        auto& place=w.uv_edge.emplace_back();
        for(int k:l) {
            place.push_back(int(place.size()));
            row.push_back([f=s.edges[instr::abs(k)-1].f,back=k<0,o,x,y,wide=size[0],high=size[1]](double t) {
                const V3 h=f(back?1-t:t)-o;
                return V2{dot(h,x)/wide,dot(h,y)/high};
            });
        }
    }
    return w;
}

Coord measure(const Shell& s) {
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
    // Every face on its own, the sum in the order of the faces: the same bits for any number of threads.
    std::vector<Coord> share(s.faces.size());
    threads::for_all(share.size(),[&](size_t i) {
        const auto t0=std::chrono::steady_clock::now();
        int end=0;
        uv_size_forget();
        share[i]=face_size(s,s.faces[i],origin,L,end);
        uv_size_forget();
        if(clock) std::cerr<<"measure face "+std::to_string(i)+" area "+std::to_string(share[i].area)+" n "+std::to_string(end)+" "+std::to_string(std::chrono::duration<double>(std::chrono::steady_clock::now()-t0).count())+" s\n";
    });
    Coord m;
    for(const Coord& c:share) {m.volume+=c.volume;m.area+=c.area;}
    if(!(m.volume>0)) refuse("non-positive volume of the shell");
    return m;
}

// A chord between two nodes of an edge can lie in the faces on both sides of it, and then that side occurs twice in the mesh. In all but one of
// those faces it gets a node of its own in its middle: not a point of the surface moves, and every side is there once each way again.
void own_sides(Gauze& g) {
    struct Side { std::uint64_t key; std::size_t triangle; };
    for(bool again=true;again;) {
        again=false;
        std::vector<Side> side;
        side.reserve(3*g.t.size());
        for(size_t i=0;i<g.t.size();++i) for(int j=0;j<3;++j)
            side.push_back({(std::uint64_t(g.t[i][j])<<32)|g.t[i][(j+1)%3],i});
        std::stable_sort(side.begin(),side.end(),[](const Side& a,const Side& b) { return a.key<b.key; });
        std::vector<char> changed(g.t.size(),0);
        for(size_t i=1;i<side.size();++i) if(side[i].key==side[i-1].key) {
            const Id a=Id(side[i].key>>32),b=Id(side[i].key);
            if(a>b) continue;
            size_t first=i-1;
            while(first && side[first-1].key==side[i].key) --first;
            const auto back=std::lower_bound(side.begin(),side.end(),(std::uint64_t(b)<<32)|a,[](const Side& s,std::uint64_t k) { return s.key<k; });
            const auto other=back+std::ptrdiff_t(i-first);
            if(back==side.end() || other>=side.end() || other->key!=back->key) refuse("mesh: a side without a neighbor");
            const size_t one=side[i].triangle,two=other->triangle;
            again=true;
            if(changed[one] || changed[two]) continue;
            changed[one]=changed[two]=1;
            const Id m=g.point(.5*(g.p[a]+g.p[b]));
            for(size_t t:{one,two}) {
                auto d=g.t[t];
                while((d[0]!=a || d[1]!=b) && (d[0]!=b || d[1]!=a)) std::rotate(d.begin(),d.begin()+1,d.end());
                g.t[t]={d[0],m,d[2]};
                g.three(m,d[1],d[2]);
            }
        }
    }
}

namespace {
// The mesh of one trimmed face: first the points of its edges, in the order they have in the whole, then its own.
struct Part {
    std::vector<Id> shared;                            // of the first points: their numbers in the whole
    Gauze g;
    double seconds=0;
};
// Can a rough mesh of a trimmed face not pass over one of the places? Its points and those of the face lie in their common box, well within
// that box and its own diagonal around it.
bool clear_of(const Face& v,const std::vector<V3>& edges,const std::vector<V3>& places) {
    V3 lo=edges.front(),hi=lo;
    const auto take=[&](const V3& p) { for(size_t k=0;k<3;++k) {lo[k]=std::min(lo[k],p[k]);hi[k]=std::max(hi[k],p[k]);} };
    for(const V3& p:edges) take(p);
    V2 from=v.uv[0][0](0),to=from;
    for(auto& l:v.uv) for(auto& k:l) for(double t:{0.,.5}) {
        const V2 q=k(t);
        for(size_t d=0;d<2;++d) {from[d]=std::min(from[d],q[d]);to[d]=std::max(to[d],q[d]);}
    }
    constexpr int n=4;
    for(int i=0;i<=n;++i) for(int j=0;j<=n;++j) take(v.f(from[0]+(to[0]-from[0])*i/n,from[1]+(to[1]-from[1])*j/n));
    const double around=norm(hi-lo);
    return std::none_of(places.begin(),places.end(),[&](const V3& p) {
        for(size_t k=0;k<3;++k) if(p[k]<lo[k]-around || p[k]>hi[k]+around) return false;
        return true;
    });
}
// All trimmed faces, each on its own. Added to the whole one by one they give the same numbers for any number of threads. places: optional,
// where the mesh has to be fine.
std::vector<Part> trimmed_parts(const Shell& s,const Rows& r,const Gauze& whole,const std::vector<V3>* places) {
    constexpr size_t block=32;                         // of faces that share one list of rows
    std::vector<Part> part(s.faces.size());
    threads::for_all((part.size()+block-1)/block,[&](size_t b) {
        Rows row(r.size());
        for(size_t i=b*block;i<std::min(part.size(),(b+1)*block);++i) {
            const Face& v=s.faces[i];
            if(!v.f || v.uv.empty()) continue;
            const auto t0=std::chrono::steady_clock::now();
            auto& [shared,g,seconds]=part[i];
            for(auto& l:v.loops) for(int k:l) {
                const auto& ids=r[instr::abs(k)-1];
                shared.insert(shared.end(),ids.begin(),ids.end());
            }
            std::stable_sort(shared.begin(),shared.end());
            shared.erase(std::unique(shared.begin(),shared.end()),shared.end());
            for(Id id:shared) g.point(whole.p[id]);
            for(auto& l:v.loops) for(int k:l) {
                auto& ids=row[instr::abs(k)-1]=r[instr::abs(k)-1];
                for(Id& id:ids) id=Id(std::lower_bound(shared.begin(),shared.end(),id)-shared.begin());
            }
            uv_mesh(v,row,g,places && clear_of(v,g.p,*places));
            seconds=std::chrono::duration<double>(std::chrono::steady_clock::now()-t0).count();
        }
    });
    return part;
}
void add(Part& part,Gauze& g) {
    const size_t shared=part.shared.size(),own=g.p.size();
    g.p.insert(g.p.end(),part.g.p.begin()+std::ptrdiff_t(shared),part.g.p.end());
    const auto number=[&](Id i) { return i<shared?part.shared[i]:Id(own+i-shared); };
    for(const auto& t:part.g.t) g.three(number(t[0]),number(t[1]),number(t[2]));
    part={};
}
// The samples of every edge, once for both its faces, added to g. n: into how many parts edge i - 1 is divided.
Rows edge_rows(const Shell& s,Gauze& g,std::vector<int>& n) {
    Rows r(s.edges.size());
    n.assign(r.size()+1,1);
    // Divide a curved edge once for both neighbors. Opposite sides of a parameter region get the same number of
    // intervals.
    threads::for_all(r.size(),[&](size_t i) {
        auto& f=s.edges[i].f;
        if(straight(f)) return;
        double angle=0;
        V3 prior=f(1./32)-f(0);
        for(int j=2;j<=32;++j) {
            V3 d=f(j/32.)-f((j-1)/32.);
            angle+=dmath::atan2(norm(cross(prior,d)),dot(prior,d));
            prior=d;
        }
        n[i+1]=std::clamp(int(angle*16)+1,12,256);
    });
    // Edges of trimmed free faces get, even when straight, a sample distance of at most a fortieth of the shell: the
    // inner mesh halves only inner edges.
    {
        V3 lo=s.points.front(),hi=lo;
        for(auto p:s.points) for(int k=0;k<3;++k) {lo[k]=std::min(lo[k],p[k]);hi[k]=std::max(hi[k],p[k]);}
        double h=norm(hi-lo)/40;
        std::vector<char> trimmed(r.size(),0);
        for(auto& v:s.faces) if(v.f && !v.uv.empty()) for(auto& l:v.loops) for(int k:l) trimmed[size_t(instr::abs(k)-1)]=1;
        if(h>0) threads::for_all(r.size(),[&](size_t i) {
            if(!trimmed[i]) return;
            auto& f=s.edges[i].f;
            double length=0;
            for(int j=0;j<8;++j) length+=norm(f((j+1)/8.)-f(j/8.));
            n[i+1]=std::max(n[i+1],std::min(256,int(std::ceil(length/h))));
        });
    }
    // A very short edge can zigzag after rounding. Make two consecutive samples lie several float steps apart, even if
    // the opposite edge is much longer.
    auto limit=n;
    threads::for_all(r.size(),[&](size_t i) {
        const auto& f=s.edges[i].f;
        double step=8*std::numeric_limits<float>::epsilon()*std::max(norm(f(0)),norm(f(1)));
        double length=norm(f(.5)-f(0))+norm(f(1)-f(.5));
        limit[i+1]=step>0?int(std::clamp(length/step,2.,256.)):256;
    });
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
    std::vector<std::vector<V3>> inner(r.size());
    threads::for_all(r.size(),[&](size_t i) { for(int j=1;j<n[i+1];++j) inner[i].push_back(s.edges[i].f(double(j)/n[i+1])); });
    for(size_t i=0;i<r.size();++i) {
        r[i].push_back(Id(s.edges[i].a));
        for(const V3& p:inner[i]) r[i].push_back(g.point(p));
        r[i].push_back(Id(s.edges[i].b));
    }
    return r;
}
Gauze gauze(const Shell& s,const std::vector<V3>* places) {
    Gauze g;
    g.p=s.points;
    std::vector<int> n;
    const Rows r=edge_rows(s,g,n);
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
    auto part=trimmed_parts(s,r,g,places);
    for(auto& v:s.faces) {
        if(v.f && !v.uv.empty()) {
            const size_t i=size_t(&v-&s.faces[0]);
            if(clock) std::cerr<<"mesh face "<<i<<" triangles "<<part[i].g.t.size()<<" "<<part[i].seconds<<" s\n";
            add(part[i],g);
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
    return g;
}
}

Mesh mesh(const Shell& s) {
    Gauze g=gauze(s,nullptr);
    own_sides(g);
    return g.mesh();
}
Mesh rough_mesh(const Shell& s,const std::vector<V3>& places) { return gauze(s,&places).mesh(); }
}
