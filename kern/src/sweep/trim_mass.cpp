// Measurement and mesh of a trimmed free face (Shell::freeform): a surface f on [0,1]^2 with loops also given in the
// parameters of f.
//
// Volume and area with Green's theorem: the integral of g over the region is the contour integral of G(u,v) dv with G
// the primitive of g in u from u = 0. G follows from a tensor grid of Gauss points over the whole square of the
// surface (g is smooth there), the contour integral from the loops.
#include "sweep/sweep_body.h"
#include <algorithm>
#include <map>
#include <set>
#include <memory>
#include <cstdint>
#include "core/libm.h"
#include "core/instr.h"

namespace wkern::body_sweep {
namespace {
struct Gauss {std::vector<double> x,w;};  // on [0,1]
const Gauss& gauss(int n) {
    static thread_local std::map<int,Gauss> cache;
    auto it=cache.find(n);
    if(it!=cache.end()) return it->second;
    Gauss g;
    g.x.resize(n);
    g.w.resize(n);
    for(int i=0;i<n;++i) {
        double x=dmath::cos(PI*(i+.75)/(n+.5));
        for(int it2=0;it2<100;++it2) {
            double p0=1,p1=x;
            for(int k=2;k<=n;++k) {double p2=((2*k-1)*x*p1-(k-1)*p0)/k;p0=p1;p1=p2;}
            double dp=n*(x*p1-p0)/(x*x-1);
            double dx=p1/dp;
            x-=dx;
            if(instr::abs(dx)<1e-16) {
                p0=1;p1=x;
                for(int k=2;k<=n;++k) {double p2=((2*k-1)*x*p1-(k-1)*p0)/k;p0=p1;p1=p2;}
                dp=n*(x*p1-p0)/(x*x-1);
                g.x[i]=.5*(1-x);
                g.w[i]=1/((1-x*x)*dp*dp);
                break;
            }
        }
    }
    return cache.emplace(n,std::move(g)).first->second;
}
template<class F> V3 derivative(F f,double t) {
    double h=std::min({.0001,t/3,(1-t)/3});
    if(!(h>0)) h=1e-7;
    return (1/(12*h))*(8*(f(t+h)-f(t-h))-(f(t+2*h)-f(t-2*h)));
}
template<class F> V2 derivative2(F f,double t) {
    double h=std::min({.0001,t/3,(1-t)/3});
    if(!(h>0)) {
        // one-sided at the ends
        h=1e-5;
        double s=t<.5?1:-1;
        V2 a=f(t),b=f(t+s*h),c=f(t+2*s*h);
        return {s*(-3*a[0]+4*b[0]-c[0])/(2*h),s*(-3*a[1]+4*b[1]-c[1])/(2*h)};
    }
    V2 a=f(t+h),b=f(t-h),c=f(t+2*h),d=f(t-2*h);
    return {(8*(a[0]-b[0])-(c[0]-d[0]))/(12*h),(8*(a[1]-b[1])-(c[1]-d[1]))/(12*h)};
}

// Primitive in u of a smooth field, from values on a grid of K x K panels with N x N Gauss points each.
struct Primitive {
    int K,N;
    const Gauss& q;
    std::vector<double> node,weight,bary;
    std::vector<std::vector<double>> g;     // g[j][i]: row j (v), column i (u)
    std::vector<std::vector<double>> cum;   // sum over full panels on the left
    Primitive(int K_,int N_):K(K_),N(N_),q(gauss(N_)) {
        node.resize(K*N);
        weight.resize(K*N);
        for(int p=0;p<K;++p) for(int i=0;i<N;++i) {node[p*N+i]=(p+q.x[i])/K;weight[p*N+i]=q.w[i]/K;}
        bary.resize(N);
        for(int i=0;i<N;++i) {
            double b=1;
            for(int k=0;k<N;++k) if(k!=i) b*=q.x[i]-q.x[k];
            bary[i]=1/b;
        }
    }
    void done() {
        cum.assign(K*N,std::vector<double>(K+1,0));
        for(int j=0;j<K*N;++j) for(int p=0;p<K;++p) {
            double s=0;
            for(int i=0;i<N;++i) s+=weight[p*N+i]*g[j][p*N+i];
            cum[j][p+1]=cum[j][p]+s;
        }
    }
    // Lagrange basis at the Gauss points of a panel, x local in [0,1].
    void base(double x,std::vector<double>& L) const {
        L.assign(N,0);
        for(int i=0;i<N;++i) if(x==q.x[i]) {L[i]=1;return;}
        double s=0;
        for(int i=0;i<N;++i) {L[i]=bary[i]/(x-q.x[i]);s+=L[i];}
        for(auto& l:L) l/=s;
    }
};

struct Fields {
    Primitive volume,area;
    Fields(int K,int N):volume(K,N),area(K,N) {}
    // G(u,v) for both fields
    std::pair<double,double> G(double u,double v) const {
        const auto& P=volume;
        const int K=P.K,N=P.N;
        u=std::clamp(u,0.,1.);
        v=std::clamp(v,0.,1.);
        int pu=std::min(int(u*K),K-1),pv=std::min(int(v*K),K-1);
        double a=double(pu)/K,lu=u*K-pu;
        // integrals of the basis of panel pu over [a,u]
        std::vector<double> c(N,0),L;
        for(int k=0;k<N;++k) {
            P.base(lu*P.q.x[k],L);
            double w=P.q.w[k]*(u-a);
            for(int i=0;i<N;++i) c[i]+=w*L[i];
        }
        std::vector<double> Lv;
        P.base(v*K-pv,Lv);
        double gi=0,go=0;
        for(int jj=0;jj<N;++jj) {
            int j=pv*N+jj;
            double hi=volume.cum[j][pu],ho=area.cum[j][pu];
            for(int i=0;i<N;++i) {hi+=c[i]*volume.g[j][pu*N+i];ho+=c[i]*area.g[j][pu*N+i];}
            gi+=Lv[jj]*hi;
            go+=Lv[jj]*ho;
        }
        return {gi,go};
    }
};
}

// The grid depends only on the face, n and the origin; measure() asks at the highest order for the same n with more
// panels along the edges. The last grid is kept (same numbers).
namespace {
struct Saved {const Face* v=nullptr;int n=0;V3 o{};std::shared_ptr<const Fields> w;};
Saved& saved() {static thread_local Saved b;return b;}
}
void uv_size_forget() {saved()=Saved{};}

V3 area_vector(const Face& v,double u,double t,V3& point) {
    V3 p,q;
    if(v.jet) v.jet(u,t,point,p,q);
    else {
        p=derivative([&](double s){return v.f(s,t);},u);
        q=derivative([&](double r){return v.f(u,r);},t);
        point=v.f(u,t);
    }
    return cross(p,q);
}

Coord uv_size(const Face& v,int n,V3 origin,int panels) {
    const int K=4,N=std::max(8,n/4);
    auto& bw=saved();
    if(!(bw.w && bw.v==&v && bw.n==n && bw.o==origin)) {
    auto nw=std::make_shared<Fields>(K,N);
    Fields& w=*nw;
    const int M=K*N;
    w.volume.g.assign(M,std::vector<double>(M));
    w.area.g.assign(M,std::vector<double>(M));
    const auto& x=w.volume.node;
    for(int j=0;j<M;++j) for(int i=0;i<M;++i) {
        double u=x[i],t=x[j];
        V3 x3;
        const V3 nrm=area_vector(v,u,t,x3);
        w.volume.g[j][i]=dot(x3-origin,nrm)/3;
        if(v.normal) {
            // smooth across a fold outside the region
            V3 e=v.normal(u,t);
            w.area.g[j][i]=dot(nrm,e)/norm(e);
        } else w.area.g[j][i]=norm(nrm);
    }
    w.volume.done();
    w.area.done();
    bw=Saved{&v,n,origin,nw};
    }
    const Fields& w=*bw.w;
    // contour integral over the loops, per edge in four panels (or more)
    const int m=panels==4?std::max(3,n/4):24;
    const Gauss& g=gauss(m);
    double vi=0,vo=0;
    // panels < 0: refined geometrically towards both ends of every edge, -panels panels per piece (an intersection
    // curve with a tail to a degenerate end has a short piece there that is parametrized differently)
    std::vector<double> pieces{0,1};
    if(panels<0) {
        pieces={0};
        for(int e=7;e>=1;--e) pieces.push_back(dmath::pow(10.,-e));
        pieces.push_back(.5);
        for(int e=1;e<=7;++e) pieces.push_back(1-dmath::pow(10.,-e));
        pieces.push_back(1);
    }
    const int per=panels<0?-panels:panels;
    for(auto& loop:v.uv) for(auto& k:loop) for(size_t st=0;st+1<pieces.size();++st) {
        const double t0=pieces[st],t1=pieces[st+1];
        for(int p=0;p<per;++p) for(int i=0;i<m;++i) {
            double t=t0+(t1-t0)*(p+g.x[i])/per,wt=(t1-t0)*g.w[i]/per;
            V2 q=k(t);
            V2 d=derivative2(k,t);
            auto [a,b]=w.G(q[0],q[1]);
            vi+=wt*a*d[1];
            vo+=wt*b*d[1];
        }
    }
    return {vi,vo};
}
Coord uv_size(const Face& v,int n,V3 origin) {return uv_size(v,n,origin,4);}

namespace {
// Oriented edge -> triangle. Sorted by edge like a std::map, so traversed in the same order; for an edge that occurs
// twice the last triangle holds.
struct Forward {
    using Key=std::pair<Id,Id>;
    using Pair=std::pair<Key,int>;
    std::vector<Pair> v;
    void done() {
        std::stable_sort(v.begin(),v.end(),[](const Pair& a,const Pair& b){return a.first<b.first;});
        size_t n=0;
        for(size_t i=0;i<v.size();++i) if(i+1==v.size() || v[i+1].first!=v[i].first) v[n++]=v[i];
        v.resize(n);
    }
    std::vector<Pair>::const_iterator begin() const {return v.begin();}
    std::vector<Pair>::const_iterator end() const {return v.end();}
    std::vector<Pair>::const_iterator find(Key k) const {
        auto it=std::lower_bound(v.begin(),v.end(),k,[](const Pair& a,const Key& b){return a.first<b;});
        return it!=v.end() && it->first==k?it:v.end();
    }
    size_t count(Key k) const {return find(k)!=v.end();}
};
// Smallest angle per ordered triple of nodes, in an open table. Value < 0: still empty.
struct Angles {
    std::vector<std::uint64_t> key;
    std::vector<double> value;
    size_t filled=0;
    static constexpr std::uint64_t EMPTY=~std::uint64_t(0);
    Angles():key(1024,EMPTY),value(1024,-1) {}
    size_t lookup(std::uint64_t k) const {
        size_t i=size_t((k*0x9E3779B97F4A7C15ull)>>20)&(key.size()-1);
        while(key[i]!=EMPTY && key[i]!=k) i=(i+1)&(key.size()-1);
        return i;
    }
    // nullptr if the node numbers do not fit in the key
    double* spot(Id a,Id b,Id c) {
        const std::uint64_t bound=std::uint64_t(1)<<21;
        if(std::uint64_t(a)>=bound || std::uint64_t(b)>=bound || std::uint64_t(c)>=bound) return nullptr;
        const std::uint64_t k=std::uint64_t(a)|std::uint64_t(b)<<21|std::uint64_t(c)<<42;
        size_t i=lookup(k);
        if(key[i]==EMPTY) {
            if(2*(filled+1)>key.size()) {
                std::vector<std::uint64_t> s2(2*key.size(),EMPTY);
                std::vector<double> w2(2*value.size(),-1);
                s2.swap(key);
                w2.swap(value);
                for(size_t j=0;j<s2.size();++j) if(s2[j]!=EMPTY) {
                    size_t h=lookup(s2[j]);
                    key[h]=s2[j];
                    value[h]=w2[j];
                }
                i=lookup(k);
            }
            key[i]=k;
            ++filled;
        }
        return &value[i];
    }
};
}

// Triangles of the region in the parameters, then refined by halving and flipping interior edges: the boundary edges
// stay shared with the neighbors. rough: without refining. Local nodes: a pole occurs with each of its parameter points, with the same point in
// space.
void uv_mesh(const Face& v,const std::vector<std::vector<Id>>& r,Gauze& g,bool rough) {
    struct Node {V2 q;Id id;};
    std::vector<Node> kn;
    std::vector<std::vector<std::pair<V2,Id>>> loops;
    // per boundary node the edge(s) it lies on: a vertex lies on two
    std::vector<std::array<int,2>> on_edge;
    double edge=0;
    for(size_t l=0;l<v.uv.size();++l) {
        auto& row=loops.emplace_back();
        const size_t begin=kn.size();
        for(size_t k=0;k<v.uv[l].size();++k) {
            int place=v.uv_edge.at(l).at(k);
            if(place<0) {
                // collapsed side: the point is the start of the next edge
                size_t m=k;
                int p2=-1;
                for(size_t s2=1;s2<=v.uv[l].size() && p2<0;++s2) p2=v.uv_edge[l][(k+s2)%v.uv[l].size()];
                (void)m;
                if(p2<0) refuse("mesh: loop of poles only");
                int id=v.loops[l][p2];
                auto& ids=r.at(instr::abs(id)-1);
                Id pole=id>0?ids.front():ids.back();
                row.push_back({v.uv[l][k](0),Id(kn.size())});
                kn.push_back({v.uv[l][k](0),pole});
                on_edge.push_back({-1,-1});
                continue;
            }
            int id=v.loops[l][place];
            auto ids=r.at(instr::abs(id)-1);
            if(id<0) std::reverse(ids.begin(),ids.end());
            int n=int(ids.size())-1;
            for(int j=0;j<n;++j) {
                V2 q=v.uv[l][k](double(j)/n);
                row.push_back({q,Id(kn.size())});
                kn.push_back({q,ids[j]});
                on_edge.push_back({instr::abs(id),-1});
                edge=std::max(edge,norm(g.p[ids[j+1]]-g.p[ids[j]]));
            }
        }
        // the first sample of an edge is also the end of the previous one
        const size_t n=kn.size()-begin;
        for(size_t i=0;i<n;++i) {
            auto& o=on_edge[begin+i];
            const auto& prior=on_edge[begin+(i+n-1)%n];
            if(o[0]>=0 && prior[0]!=o[0]) o[1]=prior[0];
        }
    }
    // A node where the result is not a manifold (sweep/nonmanifold_nodes.cpp) occurs twice in a loop at the same place
    // in the parameters, with different nodes in space. Move each of those vertices a fraction into its own corner, so
    // that the polygon becomes simple; the points in space stay the same.
    {
        std::vector<std::pair<size_t,size_t>> place;
        for(size_t l=0;l<loops.size();++l) for(size_t i=0;i<loops[l].size();++i) place.push_back({l,i});
        std::vector<std::pair<size_t,size_t>> shift;
        for(size_t a=0;a<place.size();++a) for(size_t b=a+1;b<place.size();++b) {
            const auto& x=loops[place[a].first][place[a].second];
            const auto& y=loops[place[b].first][place[b].second];
            if(x.first==y.first && kn[x.second].id!=kn[y.second].id) {shift.push_back(place[a]);shift.push_back(place[b]);}
        }
        for(auto [l,i]:shift) {
            auto& row=loops[l];
            const size_t n=row.size();
            V2 q=row[i].first,a=row[(i+n-1)%n].first,b=row[(i+1)%n].first;
            V2 da{a[0]-q[0],a[1]-q[1]},db{b[0]-q[0],b[1]-q[1]};
            double la=dmath::hypot(da[0],da[1]),lb=dmath::hypot(db[0],db[1]);
            if(!(la>0 && lb>0)) continue;
            V2 r{da[0]/la+db[0]/lb,da[1]/la+db[1]/lb};
            double lr=dmath::hypot(r[0],r[1]);
            if(!(lr>0)) continue;
            const double d=1e-3*std::min(la,lb);
            V2 nq{q[0]+d*r[0]/lr,q[1]+d*r[1]/lr};
            row[i].first=nq;
            kn[row[i].second].q=nq;
        }
    }
    // With v.skew_mesh: a boundary node on a side of the square of the surface lies exactly on it (the boundary curves
    // give noise such as 1e-31 there). Otherwise the triangulation puts triangles without height along that side, the
    // halving puts nodes on the edge itself, and those coincide with the boundary samples in the STL ("coincident
    // edges").
    if(v.skew_mesh) {
        auto fixed=[](double& x) {if(instr::abs(x)<1e-12) x=0; else if(instr::abs(x-1)<1e-12) x=1;};
        for(auto& k:kn) {fixed(k.q[0]);fixed(k.q[1]);}
        for(auto& l:loops) for(auto& [q,id]:l) {fixed(q[0]);fixed(q[1]);}
    }
    // With v.skew_mesh: the parameters after a fixed linear map L in which the surface is conformal on average (least
    // squares over the boundary nodes: P = P0 + A q, L^T L = A^T A). The flipping then chooses on the angles there and
    // not in space: for a strongly skewed surface (du and dv almost opposite) the angles in space make narrow
    // triangles in the parameters, which flip in space; the halving then divides them endlessly.
    double La=1,Lb=0,Lc=1;
    if(v.skew_mesh) {
        double n=0,qm[2]={0,0};
        V3 pm{};
        for(auto& k:kn) {qm[0]+=k.q[0];qm[1]+=k.q[1];pm=pm+g.p[k.id];n+=1;}
        qm[0]/=n;qm[1]/=n;pm=(1/n)*pm;
        double M00=0,M01=0,M11=0;
        V3 R0{},R1{};
        for(auto& k:kn) {
            const double a=k.q[0]-qm[0],b=k.q[1]-qm[1];
            const V3 x=g.p[k.id]-pm;
            M00+=a*a;M01+=a*b;M11+=b*b;
            R0=R0+a*x;R1=R1+b*x;
        }
        const double det=M00*M11-M01*M01;
        if(det>0) {
            const V3 A0=(1/det)*(M11*R0-M01*R1),A1=(1/det)*(M00*R1-M01*R0);
            const double G00=dot(A0,A0),G01=dot(A0,A1),G11=dot(A1,A1);
            if(G00>0) {
                const double a=instr::sqrt(G00),b=G01/a,c2=G11-b*b;
                if(c2>0) {La=a;Lb=b;Lc=instr::sqrt(c2);}
            }
        }
    }
    auto t=triangulate(loops);
    if(rough) {
        for(auto& T:t) g.three(kn[T[0]].id,kn[T[1]].id,kn[T[2]].id);
        return;
    }
    const Id nedge=Id(kn.size());
    // boundary nodes in the tip of a swallowtail
    std::vector<bool> apex(kn.size(),false);
    for(size_t i=0;i<kn.size();++i) for(V2 q:v.apex)
        if(dmath::hypot(kn[i].q[0]-q[0],kn[i].q[1]-q[1])<1e-7) apex[i]=true;
    // A chord between two nodes of the same edge can also lie in the neighboring face (the same nodes): that edge
    // would then occur twice in the mesh.
    auto chord=[&](Id a,Id b) {
        if(a>=nedge || b>=nedge) return false;
        for(int x:on_edge[a]) for(int y:on_edge[b]) if(x>=0 && x==y) return true;
        // in a wedge at a non-manifold node: also between two different edges
        if(v.pinch && kn[a].id!=kn[b].id) return true;
        return false;
    };
    std::vector<std::array<Id,3>> d(t.begin(),t.end());
    auto P=[&](Id i)->const V3& {return g.p[kn[i].id];};
    auto orient=[&](Id a,Id b,Id c) {
        V2 p=kn[a].q,q=kn[b].q,w=kn[c].q;
        return (q[0]-p[0])*(w[1]-p[1])-(q[1]-p[1])*(w[0]-p[0]);
    };
    // Sense of a triangle also after rounding to STL coordinates (float in mm).
    auto stl=[](V3 p){for(auto& x:p) x=float(x*1000/1000);return p;};
    auto stable3=[&](const V3& x,const V3& y,const V3& z) {
        return dot(cross(y-x,z-x),cross(stl(y)-stl(x),stl(z)-stl(x)))>0;
    };
    auto stable=[&](Id a,Id b,Id c) {
        if(kn[a].id==kn[b].id || kn[b].id==kn[c].id || kn[a].id==kn[c].id) return true;
        return stable3(P(a),P(b),P(c));
    };
    // smallest angle of a triangle in space The angle depends only on the three points and flipping asks for it again
    // every round: kept per triple (lookup only, no traversal).
    Angles angles;
    auto angle=[&](Id a,Id b,Id c) {
        double* spot=angles.spot(a,b,c);
        if(spot && *spot>=0) return *spot;
        double m=PI;
        if(v.skew_mesh) {
            // in the parameters after L (a planar triangle)
            V2 X[3];
            for(int i=0;i<3;++i) {const V2 q=kn[i==0?a:i==1?b:c].q;X[i]={La*q[0]+Lb*q[1],Lc*q[1]};}
            for(int i=0;i<3;++i) {
                const V2 x{X[(i+1)%3][0]-X[i][0],X[(i+1)%3][1]-X[i][1]},y{X[(i+2)%3][0]-X[i][0],X[(i+2)%3][1]-X[i][1]};
                m=std::min(m,dmath::atan2(instr::abs(x[0]*y[1]-x[1]*y[0]),x[0]*y[0]+x[1]*y[1]));
            }
        } else {
            V3 X[3]={P(a),P(b),P(c)};
            for(int i=0;i<3;++i) {
                V3 x=X[(i+1)%3]-X[i],y=X[(i+2)%3]-X[i];
                m=std::min(m,dmath::atan2(norm(cross(x,y)),dot(x,y)));
            }
        }
        if(spot) *spot=m;
        return m;
    };
    // halved edges do not come back by flipping
    std::set<std::pair<Id,Id>> halved;
    auto strict=[&](Id a,Id b,Id c) {
        V2 p=kn[a].q,q=kn[b].q,w=kn[c].q;
        double l1=dmath::hypot(q[0]-p[0],q[1]-p[1]),l2=dmath::hypot(w[0]-p[0],w[1]-p[1]);
        return orient(a,b,c)>1e-9*l1*l2;
    };
    auto chart=[&]() {
        Forward h;
        h.v.reserve(3*d.size());
        for(int i=0;i<int(d.size());++i) for(int j=0;j<3;++j) h.v.push_back({{d[i][j],d[i][(j+1)%3]},i});
        h.done();
        return h;
    };
    // Flip interior edges as long as the smallest angle improves. After halving: no flip to a diagonal longer than the
    // bound that is longer than the old one, otherwise a halved edge keeps returning.
    double bound=1e300;
    auto flip=[&]() {
        for(int rounded=0;rounded<20;++rounded) {
            Forward forward=chart();
            bool something=false;
            std::vector<bool> changed(d.size(),false);
            for(auto& [e,t1]:forward) {
                if(e.first>e.second) continue;
                auto it=forward.find({e.second,e.first});
                if(it==forward.end()) continue;
                int t2=it->second;
                if(changed[t1] || changed[t2]) continue;
                Id a=e.first,b=e.second,c=0,dd=0;
                for(int j=0;j<3;++j) if(d[t1][j]!=a && d[t1][j]!=b) c=d[t1][j];
                for(int j=0;j<3;++j) if(d[t2][j]!=a && d[t2][j]!=b) dd=d[t2][j];
                if(c==dd || kn[c].id==kn[dd].id) continue;
                if(!strict(a,dd,c) || !strict(dd,b,c)) continue;
                if(forward.count({c,dd}) || forward.count({dd,c})) continue;
                if(chord(c,dd)) continue;
                if(!stable(a,dd,c) || !stable(dd,b,c)) continue;
                if(chord(a,b)) {
                    // always away, even if the angles do not improve
                    d[t1]={a,dd,c};
                    d[t2]={dd,b,c};
                    changed[t1]=changed[t2]=true;
                    something=true;
                    continue;
                }
                if(halved.count({std::min(c,dd),std::max(c,dd)})) continue;
                // A chord between two boundary nodes may always go: the same chord can also lie in the neighboring
                // face.
                if(bound<1e300 && !(a<nedge && b<nedge)) {
                    double created=norm(P(c)-P(dd));
                    if(created>bound && created>norm(P(a)-P(b))) continue;
                }
                double before=std::min(angle(a,b,c),angle(b,a,dd)),after=std::min(angle(a,dd,c),angle(dd,b,c));
                if(!(after>before+1e-9)) continue;
                d[t1]={a,dd,c};
                d[t2]={dd,b,c};
                changed[t1]=changed[t2]=true;
                something=true;
            }
            if(!something) break;
        }
    };
    flip();
    // halve interior edges longer than one and a half times the boundary sample distance
    double target=1.5*edge;
    bound=target;
    for(int rounded=0;rounded<30 && target>0;++rounded) {
        Forward forward=chart();
        struct Cand {double l;Id a,b;};
        std::vector<Cand> cand;
        // Also the edge opposite an angle that is straight in space and much smaller in the parameters: there the
        // surface folds (the tip of a swallowtail) and the angle in space is twice that in the parameters. Only in the
        // tip itself (a boundary node, indicated by the bounding): elsewhere the rule would keep dividing endlessly
        // for a degenerate metric (close to a pole or the tip).
        auto fold_angle=[&](int t,Id a,Id b) {
            Id c=0;
            for(int j=0;j<3;++j) if(d[t][j]!=a && d[t][j]!=b) c=d[t][j];
            if(c>=nedge || !apex[c]) return false;
            V3 x=P(a)-P(c),y=P(b)-P(c);
            double h3=dmath::atan2(norm(cross(x,y)),dot(x,y));
            if(!(h3>PI*150/180)) return false;
            V2 pc=kn[c].q,pa=kn[a].q,pb=kn[b].q;
            V2 xa{pa[0]-pc[0],pa[1]-pc[1]},xb{pb[0]-pc[0],pb[1]-pc[1]};
            double h2=dmath::atan2(instr::abs(xa[0]*xb[1]-xa[1]*xb[0]),xa[0]*xb[0]+xa[1]*xb[1]);
            return h2<.75*h3;
        };
        for(auto& [e,i]:forward) {
            if(e.first>e.second) continue;
            auto j=forward.find({e.second,e.first});
            if(j==forward.end()) continue;
            double l=norm(P(e.first)-P(e.second));
            // The angle rule is scale-free: at a point where du x dv becomes zero it keeps holding down to float
            // precision. Hence a lower bound on the length.
            if(l>target || (l>2e-2*target && (fold_angle(i,e.first,e.second) || fold_angle(j->second,e.first,e.second))) ||
               (v.pinch && l>1e-6*target && chord(e.first,e.second))) cand.push_back({l,e.first,e.second});
        }
        if(cand.empty() || d.size()>60000) break;
        std::stable_sort(cand.begin(),cand.end(),[](auto& p,auto& q){return p.l>q.l;});
        std::vector<bool> changed(d.size(),false);
        int split_parts=0;
        for(auto& c:cand) {
            auto i1=forward.find({c.a,c.b}),i2=forward.find({c.b,c.a});
            if(i1==forward.end() || i2==forward.end()) continue;
            int t1=i1->second,t2=i2->second;
            if(changed[t1] || changed[t2]) continue;
            V2 qa=kn[c.a].q,qb=kn[c.b].q,q{.5*(qa[0]+qb[0]),.5*(qa[1]+qb[1])};
            const V3 pm=v.f(q[0],q[1]);
            {
                // do not halve if a new triangle degenerates after rounding
                auto third=[&](int ti,Id a,Id b) {
                    for(int j=0;j<3;++j) if(d[ti][j]!=a && d[ti][j]!=b) return d[ti][j];
                    return a;
                };
                Id c1=third(t1,c.a,c.b),c2=third(t2,c.a,c.b);
                auto good=[&](Id x,Id y) {   // triangle (x, middle, y)
                    return kn[x].id==kn[y].id || stable3(P(x),pm,P(y));
                };
                if(!good(c.a,c1) || !good(c1,c.b) || !good(c.b,c2) || !good(c2,c.a)) continue;
            }
            Id mid=Id(kn.size());
            kn.push_back({q,g.point(pm)});
            ++split_parts;
            halved.insert({std::min(c.a,c.b),std::max(c.a,c.b)});
            auto split=[&](int ti,Id a,Id b) {
                auto T=d[ti];
                int j=0;
                while(!(T[j]==a && T[(j+1)%3]==b)) ++j;
                Id c3=T[(j+2)%3];
                d[ti]={a,mid,c3};
                d.push_back({mid,b,c3});
                changed[ti]=true;
                changed.push_back(true);
            };
            split(t1,c.a,c.b);
            split(t2,c.b,c.a);
        }
        if(!split_parts) break;
        flip();
    }
    // An almost flat triangle can degenerate or flip when rounded to STL coordinates: then choose the other diagonal
    // of the pair with a neighbor, provided both new triangles keep their sense after rounding too.
    {
        Forward forward=chart();
        for(size_t i=0;i<d.size();++i) {
            if(stable(d[i][0],d[i][1],d[i][2])) continue;
            bool ok=false;
            for(int j=0;j<3 && !ok;++j) {
                Id a=d[i][j],b=d[i][(j+1)%3],c=d[i][(j+2)%3];
                auto it=forward.find({b,a});
                if(it==forward.end()) continue;
                int e=it->second;
                Id h=0;
                for(int k=0;k<3;++k) if(d[e][k]!=a && d[e][k]!=b) h=d[e][k];
                if(h==c || kn[h].id==kn[c].id) continue;
                if(!(orient(c,a,h)>0) || !(orient(h,b,c)>0)) continue;
                if(forward.count({c,h}) || forward.count({h,c})) continue;
                if(!stable(c,a,h) || !stable(h,b,c)) continue;
                d[i]={c,a,h};
                d[e]={h,b,c};
                forward=chart();
                ok=true;
            }
        }
    }
    for(auto& T:d) {
        Id a=kn[T[0]].id,b=kn[T[1]].id,c=kn[T[2]].id;
        if(a!=b && b!=c && c!=a) g.t.push_back({a,b,c});
    }
}
}
