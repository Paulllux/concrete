// Measurement and mesh of a trimmed face on a sphere, cylinder or torus.
//
// The face is a region D in the parameter plane (u, v) of its surface S, bounded by the edges. With Green's theorem
// every surface integral over D becomes a line integral over the boundary:
//     ∫∫_D g du dv = ∮ G(u, v) dv,   G(u, v) = ∫_0^u g(s, v) ds.
// Area: g = |S_u x S_v|. Flux for the volume: g = (S - o)·(S_u x S_v). The seam (u = ±π) goes in the largest gap of
// the angular coverage of the boundary. A face that runs around the axis (or contains a pole) has no gap and is
// refused.
#include "sweep/sweep_body.h"
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <map>
#include "core/libm.h"
#include "core/instr.h"

namespace wkern::body_sweep {
namespace {

struct Chart {
    int kind=0;  // 0 cylinder, 1 sphere, 2 torus
    V3 c{},x{},y{},z{};
    double R=0,r=0;
    double u0=0;  // angle of the seam against x (in the original basis)
    double r0=0;  // torus: second seam
    V3 J(double u,double v) const {
        const auto [su,cu]=dmath::sincos(u);
        V3 e=cu*x+su*y,f=(-su)*x+cu*y;
        if(kind==0) return cross(R*f,z);
        const auto [sv,cv]=dmath::sincos(v);
        if(kind==1) return cross((R*sv)*f,(R*cv)*e-(R*sv)*z);
        return cross((R+r*cv)*f,(-r*sv)*e+(r*cv)*z);
    }
    // Inner integrals in closed form over u from 0 to w, at fixed v:
    //   A = ∫ |S_u x S_v| du,  B = ∫ (S - o)·(S_u x S_v) du.
    // With e(u) = cos u x + sin u y, ∫ e du = sin w x + (1 - cos w) y; J is a combination of e and z.
    void inner(double w,double v,V3 o,double& A,double& B) const {
        const auto t=dmath::sincos(w);
        const V3 co=c-o,ie=t.s*x+(1-t.c)*y;
        const double cz=dot(co,z),ce=dot(co,ie);
        if(kind==0) {A=w*R;B=R*(ce+R*w);return;}
        const auto [sv,cv]=dmath::sincos(v);
        if(kind==1) {
            // J = R² sin v (-cos v z - sin v e)
            A=w*R*R*instr::abs(sv);
            B=R*R*sv*(-w*(cz*cv+R)-sv*ce);
            return;
        }
        // torus: J = r ρ (sin v z + cos v e), ρ = R + r cos v
        const double rho=R+r*cv;
        A=w*r*instr::abs(rho);
        B=rho*r*(w*(cz*sv+rho*cv+r*sv*sv)+cv*ce);
    }
    // Raw angles in the basis (x, y, z).
    double angle(V3 p) const {V3 q=p-c; return dmath::atan2(dot(q,y),dot(q,x));}
    double tube(V3 p) const {
        V3 q=p-c;
        double h=dmath::hypot(dot(q,x),dot(q,y));
        return dmath::atan2(dot(q,z),h-R);
    }
    V2 uv(V3 p) const {
        V3 q=p-c;
        double u=dmath::atan2(dot(q,y),dot(q,x));
        if(kind==0) return {u,dot(q,z)};
        double h=dmath::hypot(dot(q,x),dot(q,y));
        if(kind==1) return {u,dmath::atan2(h,dot(q,z))};
        return {u,dmath::atan2(dot(q,z),h-R)};
    }
};

V3 surface_normal(const Surface& d,V3 p) {
    V3 q=p-d.c;
    if(d.type=="sphere") return unit(q);
    V3 v=q-dot(q,d.axis)*d.axis;
    if(d.type=="cylinder") return unit(v);
    return unit(q-d.r*unit(v)); // torus
}

std::vector<V3> edge_points(const Shell& s,const Face& v,int n=16) {
    std::vector<V3> p;
    for(auto& l:v.loops) for(int id:l) {
        auto& e=s.edges[instr::abs(id)-1];
        for(int i=0;i<n;++i) p.push_back(e.f((i+.5)/n));
        p.push_back(s.points[e.a]);
    }
    return p;
}

// Seam in the middle of the largest gap of the angles.
double seam(std::vector<double> h,const char* what) {
    std::stable_sort(h.begin(),h.end());
    double best=-1,spot=0;
    for(size_t i=0;i<h.size();++i) {
        double a=h[i],b=i+1<h.size()?h[i+1]:h[0]+2*PI;
        if(b-a>best) {best=b-a;spot=(a+b)/2;}
    }
    if(!(best>1e-3)) refuse(std::string("trimmed face around ")+what);
    return spot;
}

Chart chart(const Shell& s,const Face& v) {
    Chart k;
    auto& d=v.d;
    k.kind=d.type=="cylinder"?0:d.type=="sphere"?1:2;
    k.c=d.c;
    k.z=unit(d.axis);
    base_perpendicular(k.z,k.x,k.y);
    k.R=d.r;
    k.r=d.s;
    auto p=edge_points(s,v);
    std::vector<double> h;
    for(auto q:p) h.push_back(k.angle(q));
    // Rotate the basis so that the seam (u = ±π) lies in the gap.
    double a=seam(h,"the axis")+PI;
    V3 x=on_circle(a,k.x,k.y),y=cross(k.z,x);
    k.x=x;k.y=y;
    if(k.kind==2) {
        std::vector<double> b;
        for(auto q:p) b.push_back(k.tube(q));
        k.r0=seam(b,"the tube")+PI;
    }
    return k;
}

template<class F> double derivative(F f,double t) {
    double h=std::min({1e-3,t/3,(1-t)/3});
    return (1/(12*h))*(8*(f(t+h)-f(t-h))-(f(t+2*h)-f(t-2*h)));
}

double norm_angle(double a,double middle) {
    while(a-middle>PI) a-=2*PI;
    while(a-middle<-PI) a+=2*PI;
    return a;
}
}

Coord trim_size(const Shell& s,const Face& v,int n,V3 origin) {
    Chart k=chart(s,v);
    // Parameters without a jump: u around 0, torus v around k.r0.
    auto uv=[&](V3 p) {
        V2 w=k.uv(p);
        if(k.kind==2) w[1]=norm_angle(w[1],k.r0);
        return w;
    };
    auto sum=[&](const std::function<double(double)>& f) {
        if(n<=192) return gl(f,0,1,n);
        return gl(f,0,.5,n/2)+gl(f,.5,1,n/2);
    };
    double area=0,flux=0;
    for(auto& l:v.loops) for(int id:l) {
        auto& e=s.edges[instr::abs(id)-1];
        auto f=[&](double t){return e.f(id>0?t:1-t);};
        // Both integrands at the same nodes: keep the second with the first.
        std::vector<std::pair<double,double>> second;
        area+=sum([&](double t) {
            V2 w=uv(f(t));
            double dv=derivative([&](double x){return uv(f(x))[1];},t);
            double A,B;
            k.inner(w[0],w[1],origin,A,B);
            second.push_back({t,B*dv});
            return A*dv;
        });
        flux+=sum([&](double t) {
            for(auto& [x,y]:second) if(x==t) return y;
            refuse("nodes of the boundary integral differ");
        });
    }
    // Direction of the loops in the parameter plane.
    auto& e=s.edges[instr::abs(v.loops.front().front())-1];
    V3 p=e.f(.5);
    V2 w=uv(p);
    double sigma=dot(k.J(w[0],w[1]),surface_normal(v.d,p))*(v.positive?1:-1)>0?1:-1;
    return {flux/3,sigma*area};
}

namespace {
// The triangle of every directed edge (a, b): open addressing with linear probing. A flip takes out two edges and puts
// in two, so the size is fixed.
class EdgeTable {
    struct Slot {std::uint64_t edge=0;int triangle=-1;};
    std::vector<Slot> slot;
    int bits=4;
    size_t home(std::uint64_t e) const {return size_t(e*0x9E3779B97F4A7C15ULL>>(64-bits));}
    size_t next(size_t i) const {return (i+1)&(slot.size()-1);}
    static std::uint64_t edge(int a,int b) {return std::uint64_t(a)<<32|std::uint64_t(b);}
    size_t place(std::uint64_t e) const {   // of e, or the empty slot where it belongs
        size_t i=home(e);
        while(slot[i].triangle>=0 && slot[i].edge!=e) i=next(i);
        return i;
    }
public:
    explicit EdgeTable(size_t edges) {
        while((size_t(1)<<bits)<2*edges) ++bits;
        slot.resize(size_t(1)<<bits);
    }
    int find(int a,int b) const {return slot[place(edge(a,b))].triangle;}   // -1: none
    void set(int a,int b,int triangle) {const auto e=edge(a,b);slot[place(e)]={e,triangle};}
    void erase(int a,int b) {
        size_t i=place(edge(a,b));
        // move later entries back over the gap where their probe passes it
        for(size_t j=next(i);slot[i].triangle>=0 && slot[j].triangle>=0;j=next(j)) {
            const size_t m=slot.size()-1;
            if(((j-home(slot[j].edge))&m)<((j-i)&m)) continue;
            slot[i]=slot[j];
            i=j;
        }
        slot[i].triangle=-1;
    }
};

// Lawson: flip interior edges until the triangulation (with the boundary as constraint) is Delaunay in the plane.
void delaunay(std::vector<std::array<int,3>>& t,const std::vector<V2>& p) {
    auto o2=[](V2 a,V2 b,V2 c){return (b[0]-a[0])*(c[1]-a[1])-(b[1]-a[1])*(c[0]-a[0]);};
    auto incircle=[&](V2 a,V2 b,V2 c,V2 d) {
        double ax=a[0]-d[0],ay=a[1]-d[1],bx=b[0]-d[0],by=b[1]-d[1],cx=c[0]-d[0],cy=c[1]-d[1];
        return (ax*ax+ay*ay)*(bx*cy-cx*by)-(bx*bx+by*by)*(ax*cy-cx*ay)+(cx*cx+cy*cy)*(ax*by-bx*ay);
    };
    auto opposite=[&](int i,int a,int b) {
        const auto& d=t[size_t(i)];
        for(size_t j=0;j<3;++j) if(d[j]==a && d[(j+1)%3]==b) return d[(j+2)%3];
        refuse("trimmed face: edge without its triangle");
    };
    // With a stack of edges to check and an edge index updated per flip.
    EdgeTable rib(3*t.size());
    std::vector<std::array<int,2>> stack;
    auto edges=[&](int i) {
        const auto& d=t[size_t(i)];
        for(size_t j=0;j<3;++j) rib.set(d[j],d[(j+1)%3],i);
    };
    for(size_t i=0;i<t.size();++i) {
        edges(int(i));
        for(size_t j=0;j<3;++j) stack.push_back({t[i][j],t[i][(j+1)%3]});
    }
    size_t bound=200*t.size()+1000;
    while(!stack.empty() && bound-->0) {
        const auto [a,b]=stack.back();
        stack.pop_back();
        const int i=rib.find(a,b),k=rib.find(b,a);
        if(i<0 || k<0) continue;
        // (a,b,c) counter-clockwise; d opposite ab.
        const int c=opposite(i,a,b),d=opposite(k,b,a);
        const V2 A=p[size_t(a)],B=p[size_t(b)],C=p[size_t(c)],D=p[size_t(d)];
        if(!(incircle(A,B,C,D)>0)) continue;
        if(!(o2(C,A,D)>0 && o2(D,B,C)>0)) continue;
        rib.erase(a,b);rib.erase(b,a);
        t[size_t(i)]={c,a,d};
        t[size_t(k)]={d,b,c};
        edges(i);edges(k);
        stack.push_back({c,a});stack.push_back({a,d});stack.push_back({d,b});stack.push_back({b,c});
    }
}
}

void trim_mesh(const Shell& s,const Face& v,const std::vector<std::vector<Id>>& r,Gauze& g) {
    Chart k=chart(s,v);
    double sch=k.kind==2?k.r:k.R;
    // Mirror u if the loops run clockwise in the parameter plane: the triangulation (counter-clockwise) then directly
    // gives triangles facing outward.
    auto& e0=s.edges[instr::abs(v.loops.front().front())-1];
    V3 p0=e0.f(.5);
    V2 w0=k.uv(p0);
    if(k.kind==2) w0[1]=norm_angle(w0[1],k.r0);
    const double mirror=dot(k.J(w0[0],w0[1]),surface_normal(v.d,p0))*(v.positive?1:-1)<0?-1:1;
    // Sphere: central projection onto the tangent plane at the mean normal, so that great circles (such as the tangent
    // circles of cylinders) become straight lines.
    V3 n0{},e1{},e2{};
    if(k.kind==1) {
        for(auto q:edge_points(s,v,4)) n0=n0+unit(q-k.c);
        n0=unit(n0);
        base_perpendicular(n0,e1,e2);
    }
    const double flank=v.positive?1:-1;
    auto flat=[&](V3 p)->V2 {
        if(k.kind==1) {
            V3 q=p-k.c;
            double t=dot(q,n0);
            if(!(t>1e-3*k.R)) refuse("trimmed spherical face larger than a half sphere");
            return {flank*k.R*dot(q,e1)/t,k.R*dot(q,e2)/t};
        }
        V2 w=k.uv(p);
        if(k.kind==2) w[1]=norm_angle(w[1],k.r0);
        if(k.kind==0) return {mirror*k.R*w[0],w[1]};
        return {mirror*k.R*w[0],sch*w[1]};
    };
    // Per edge the points in the planar image. Almost straight in space, or straight in the planar image (an isoline,
    // such as a tangent circle): only the first point in the polygon, the intermediate points later as a fan to the
    // opposite vertex (as for planar sections). A fan over a long curved isoline of a narrow face, however, gives
    // chords that stand off the face. So first attempt: a curved isoline goes entirely into the polygon and the image
    // is slightly curved (x + eps y², y + eps x²), so that its points are not on one line. If ear clipping then finds
    // no ear, the fan.
    struct Piece2 {std::vector<Id> ids; std::vector<V2> q; bool straight=false,iso=false;};
    std::vector<std::vector<Piece2>> pieces0;
    bool curved=false;
    double lo[2]={1e300,1e300},hi[2]={-1e300,-1e300};
    for(const auto& l:v.loops) {
        auto& row=pieces0.emplace_back();
        for(int id:l) {
            Piece2 st;
            st.ids=r[instr::abs(id)-1];
            if(id<0) std::reverse(st.ids.begin(),st.ids.end());
            for(Id i:st.ids) {
                st.q.push_back(flat(g.p[i]));
                for(int c=0;c<2;++c) {lo[c]=std::min(lo[c],st.q.back()[c]);hi[c]=std::max(hi[c],st.q.back()[c]);}
            }
            const auto& ids=st.ids;
            const auto& q=st.q;
            V3 a=g.p[ids.front()],d=g.p[ids.back()]-a;
            V2 a2=q.front(),d2{q.back()[0]-a2[0],q.back()[1]-a2[1]};
            double dd2=d2[0]*d2[0]+d2[1]*d2[1];
            st.straight=ids.size()>2 && std::all_of(ids.begin(),ids.end(),[&](Id i) {
                return norm(cross(d,g.p[i]-a))<=1e-4*dot(d,d);
            });
            st.iso=ids.size()>2 && std::all_of(q.begin(),q.end(),[&](V2 x) {
                return instr::abs(d2[0]*(x[1]-a2[1])-d2[1]*(x[0]-a2[0]))<=1e-9*dd2;
            });
            if(st.iso && !st.straight) curved=true;
            row.push_back(std::move(st));
        }
    }
    std::vector<std::array<Id,3>> outcome;
    auto trial=[&](bool bent)->bool {
        auto pieces=pieces0;
        if(bent) {
            const double cx=.5*(lo[0]+hi[0]),cy=.5*(lo[1]+hi[1]),L=std::max({hi[0]-lo[0],hi[1]-lo[1],1e-300});
            const double eps=.01/L;
            for(auto& row:pieces) for(auto& st:row) for(auto& x:st.q) {
                double X=x[0]-cx,Y=x[1]-cy;
                x={X+eps*Y*Y,Y+eps*X*X};
            }
        }
        std::vector<std::vector<std::pair<V2,Id>>> loops;
        std::vector<std::vector<Id>> deferred;
        for(auto& row0:pieces) {
            auto& row=loops.emplace_back();
            for(auto& st:row0) {
                const bool fan=st.straight || (st.iso && !bent);
                if(fan) deferred.push_back(st.ids);
                for(size_t j=0;j+1<st.ids.size();++j) {
                    row.push_back({st.q[j],st.ids[j]});
                    if(fan) break;
                }
            }
        }
        std::vector<std::array<Id,3>> t;
        if(bent) {
            try {t=triangulate(loops);}
            catch(const std::exception&) {return false;}
        } else t=triangulate(loops);
        // Delaunay in the planar image removes slivers from three almost collinear boundary points.
        {
            std::map<Id,int> number;
            std::vector<Id> id;
            std::vector<V2> pos;
            for(auto& l:loops) for(auto& [q,k]:l) {
                if(number.try_emplace(k,int(id.size())).second) {id.push_back(k);pos.push_back(q);}
                else pos[size_t(number.at(k))]=q;
            }
            std::vector<std::array<int,3>> local;
            for(auto& d:t) local.push_back({number.at(d[0]),number.at(d[1]),number.at(d[2])});
            delaunay(local,pos);
            for(size_t i=0;i<t.size();++i) for(size_t q=0;q<3;++q) t[i][q]=id[size_t(local[i][q])];
        }
        for(auto& ids:deferred) {
            bool ok=false;
            for(size_t i=0;i<t.size() && !ok;++i) for(int j=0;j<3;++j) {
                if(t[i][j]!=ids.front() || t[i][(j+1)%3]!=ids.back()) continue;
                Id top=t[i][(j+2)%3];
                t[i]={ids[0],ids[1],top};
                for(size_t m=1;m+1<ids.size();++m) t.push_back({ids[m],ids[m+1],top});
                ok=true;
                break;
            }
            if(!ok) {
                if(bent) return false;
                refuse("intermediate points of a straight edge on a trimmed face not found again");
            }
        }
        // An almost flat triangle can flip after rounding to STL coordinates. Then replace the diagonal of the
        // adjacent pair by the other one, if both stay properly oriented afterwards.
        const double sign=v.positive?1:-1;
        auto valid=[&](Id a,Id b,Id c) {
            auto stl=[&](Id i){V3 p=g.p[i]; for(double& h:p) h=float(h*1000/1000); return p;};
            V3 m=(1./3)*(g.p[a]+g.p[b]+g.p[c]);
            V3 n=sign*surface_normal(v.d,m);
            return dot(cross(g.p[b]-g.p[a],g.p[c]-g.p[a]),n)>0 &&
                   dot(cross(stl(b)-stl(a),stl(c)-stl(a)),n)>0;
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
            if(!ok) {
                if(bent) return false;
                if(environment_set("WKERN_SWEEP_CHECK")) {
                    std::fprintf(stderr,"triangle %s %zu loops:",v.d.type.c_str(),v.loops.size());
                    for(int q=0;q<3;++q) std::fprintf(stderr," (%.9f,%.9f,%.9f)",g.p[d[q]][0],g.p[d[q]][1],g.p[d[q]][2]);
                    V3 m=(1./3)*(g.p[d[0]]+g.p[d[1]]+g.p[d[2]]);
                    std::fprintf(stderr," area %.3g\n",dot(cross(g.p[d[1]]-g.p[d[0]],g.p[d[2]]-g.p[d[0]]),sign*surface_normal(v.d,m)));
                }
                refuse("no stable STL diagonal on a trimmed face");
            }
        }
        outcome=t;
        return true;
    };
    if(!curved || !trial(true)) trial(false);
    for(auto d:outcome) g.three(d[0],d[1],d[2]);
}
}
