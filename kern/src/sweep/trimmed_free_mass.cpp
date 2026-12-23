// Adaptive measurement of a trimmed free face (Shell::freeform: surface f on [0,1]^2, loops in the parameters of f).
//
// Like uv_size (sweep/trim_mass.cpp) with Green's theorem: the integral of g over the region is the contour integral
// of G(u,v) dv, with G the primitive of g in u. Two errors, brought to zero separately instead of doubling the order
// together:
//
// - the grid of G. It lies over the bounding rectangle of the loops (not over the whole square of the surface) and
//   grows until the contour integral over a fixed division of the boundary no longer changes;
// - the contour integral. Per edge panels of Gauss points; the derivative of the edge comes from the interpolant
//   through those points (no finite differences). A panel is halved where it differs from its two halves: at a kink of
//   a piecewise computed intersection curve, a tail to a degenerate end, a root at an end.
//
// Returns false if one of the two does not converge; measure() then falls back to uv_size.
#include "sweep/sweep_body.h"
#include <algorithm>
#include <array>
#include <cmath>
#include <functional>
#include <iterator>
#include <map>
#include <memory>
#include <cstdlib>
#include <iostream>
#include "core/libm.h"
#include "core/instr.h"

namespace wkern::body_sweep {
namespace {
// Gauss-Legendre on [0,1], with barycentric weights and the derivative of the interpolant at the nodes.
struct Rule {
    int n=0;
    std::vector<double> x,w,bary,D;
    // barycentric weights and derivative matrix from the nodes
    void finish() {
        bary.resize(n);
        for(int i=0;i<n;++i) {
            double b=1;
            for(int k=0;k<n;++k) if(k!=i) b*=x[i]-x[k];
            bary[i]=1/b;
        }
        D.assign(size_t(n)*n,0);
        for(int i=0;i<n;++i) {
            double s=0;
            for(int j=0;j<n;++j) if(j!=i) {
                double d=bary[j]/bary[i]/(x[i]-x[j]);
                D[size_t(i)*n+j]=d;
                s+=d;
            }
            D[size_t(i)*n+i]=-s;
        }
    }
    void base(double t,double* L) const {
        for(int i=0;i<n;++i) if(t==x[i]) {
            for(int k=0;k<n;++k) L[k]=0;
            L[i]=1;
            return;
        }
        double s=0;
        for(int i=0;i<n;++i) {L[i]=bary[i]/(t-x[i]);s+=L[i];}
        for(int i=0;i<n;++i) L[i]/=s;
    }
};
const Rule& rule(int n) {
    static thread_local std::map<int,Rule> cache;
    auto it=cache.find(n);
    if(it!=cache.end()) return it->second;
    Rule g;
    g.n=n;
    g.x.resize(n);
    g.w.resize(n);
    auto legendre=[n](double x,double& dp) {
        double p0=1,p1=x;
        for(int k=2;k<=n;++k) {double p2=((2*k-1)*x*p1-(k-1)*p0)/k;p0=p1;p1=p2;}
        dp=n*(x*p1-p0)/(x*x-1);
        return p1;
    };
    for(int i=0;i<n;++i) {
        double x=dmath::cos(PI*(i+.75)/(n+.5)),dp=0;
        for(int step=0;step<100;++step) {
            double dx=legendre(x,dp)/dp;
            x-=dx;
            if(instr::abs(dx)<1e-16) break;
        }
        legendre(x,dp);
        g.x[i]=.5*(1-x);
        g.w[i]=1/((1-x*x)*dp*dp);
    }
    g.finish();
    return cache.emplace(n,std::move(g)).first->second;
}

// Gauss-Lobatto on [0,1]: the ends are nodes, so that consecutive panels of an edge join at the same point.
const Rule& lobatto(int n) {
    static thread_local std::map<int,Rule> cache;
    auto it=cache.find(n);
    if(it!=cache.end()) return it->second;
    Rule g;
    g.n=n;
    g.x.resize(n);
    g.w.resize(n);
    const int N=n-1;
    for(int i=0;i<n;++i) {
        double x=i==0?1:i==N?-1:dmath::cos(PI*i/N),p0=1,p1=x;
        for(int step=0;step<100;++step) {
            p0=1;
            p1=x;
            for(int k=2;k<=N;++k) {double p2=((2*k-1)*x*p1-(k-1)*p0)/k;p0=p1;p1=p2;}
            if(i==0 || i==N) break;
            double dx=(x*p1-p0)/((N+1)*p1);
            x-=dx;
            if(instr::abs(dx)<1e-16) {
                p0=1;
                p1=x;
                for(int k=2;k<=N;++k) {double p2=((2*k-1)*x*p1-(k-1)*p0)/k;p0=p1;p1=p2;}
                break;
            }
        }
        g.x[i]=.5*(1-x);
        g.w[i]=1/(N*(N+1)*p1*p1);
    }
    g.finish();
    return cache.emplace(n,std::move(g)).first->second;
}

// Densities of volume and area on K x K panels of N x N Gauss points over the rectangle [u0,u1] x [v0,v1], with their
// primitive in u from u0.
struct Grid {
    static constexpr int NMAX=128;
    int K,N,M;
    double u0,u1,v0,v1;
    const Rule& q;
    std::vector<double> gi,go;   // [j*M+i]: row j (v), column i (u)
    std::vector<double> ci,co;   // [j*(K+1)+p]: integral over the panels left of p
    Grid(const Face& v,V3 origin,int K_,int N_,double a0,double a1,double b0,double b1)
        :K(K_),N(N_),M(K_*N_),u0(a0),u1(a1),v0(b0),v1(b1),q(rule(N_)) {
        gi.resize(size_t(M)*M);
        go.resize(size_t(M)*M);
        ci.assign(size_t(M)*(K+1),0);
        co.assign(size_t(M)*(K+1),0);
        const double du=(u1-u0)/K,dv=(v1-v0)/K;
        for(int j=0;j<M;++j) {
            const double t=v0+dv*(j/N+q.x[j%N]);
            const Isoline line=v.line?v.line(t,true):Isoline{};
            for(int i=0;i<M;++i) {
                const double u=u0+du*(i/N+q.x[i%N]);
                V3 x3,p,q;
                if(line) line(u,x3,&p,&q);
                const V3 nrm=line?cross(p,q):area_vector(v,u,t,x3);
                gi[size_t(j)*M+i]=dot(x3-origin,nrm)/3;
                if(v.normal) {
                    // smooth across a fold outside the region
                    V3 e=v.normal(u,t);
                    go[size_t(j)*M+i]=dot(nrm,e)/norm(e);
                } else go[size_t(j)*M+i]=norm(nrm);
            }
            for(int p=0;p<K;++p) {
                double si=0,so=0;
                for(int i=0;i<N;++i) {
                    si+=q.w[i]*gi[size_t(j)*M+p*N+i];
                    so+=q.w[i]*go[size_t(j)*M+p*N+i];
                }
                ci[size_t(j)*(K+1)+p+1]=ci[size_t(j)*(K+1)+p]+du*si;
                co[size_t(j)*(K+1)+p+1]=co[size_t(j)*(K+1)+p]+du*so;
            }
        }
    }
    // Does the point lie outside the rectangle by more than a rounding?
    bool outer(V2 p) const {
        const double e=1e-9;
        return p[0]<u0-e || p[0]>u1+e || p[1]<v0-e || p[1]>v1+e;
    }
    void G(V2 p,double& a,double& b) const {
        double x=std::clamp((p[0]-u0)/(u1-u0),0.,1.)*K,y=std::clamp((p[1]-v0)/(v1-v0),0.,1.)*K;
        int pu=std::min(int(x),K-1),pv=std::min(int(y),K-1);
        const double lu=x-pu,du=(u1-u0)/K;
        // integrals of the basis of panel pu over [0,lu]
        double c[NMAX],L[NMAX];
        for(int i=0;i<N;++i) c[i]=0;
        for(int k=0;k<N;++k) {
            q.base(lu*q.x[k],L);
            const double w=q.w[k]*lu*du;
            for(int i=0;i<N;++i) c[i]+=w*L[i];
        }
        q.base(y-pv,L);
        a=b=0;
        for(int jj=0;jj<N;++jj) {
            const size_t j=size_t(pv)*N+jj;
            double hi=ci[j*(K+1)+pu],ho=co[j*(K+1)+pu];
            const double* ri=&gi[j*M+size_t(pu)*N];
            const double* ro=&go[j*M+size_t(pu)*N];
            for(int i=0;i<N;++i) {hi+=c[i]*ri[i];ho+=c[i]*ro[i];}
            a+=L[jj]*hi;
            b+=L[jj]*ho;
        }
    }
};

// A panel of an edge: the points in the parameters and the weight times dv.
constexpr int MP=13;
struct Panel {
    double a,b;
    std::array<V2,MP> q;
    std::array<double,MP> wdv;
    Coord value;
};
Panel panel(const std::function<V2(double)>& k,double a,double b) {
    const Rule& g=lobatto(MP);
    Panel p;
    p.a=a;
    p.b=b;
    // the ends exactly at a and b: the next panel starts at the same point
    for(int i=0;i<MP;++i) {
        p.q[i]=k(i==0?a:i==MP-1?b:a+(b-a)*g.x[i]);
        if(!(std::isfinite(p.q[i][0]) && std::isfinite(p.q[i][1]))) refuse("measuring: an edge without a place in the parameters of its face");
    }
    for(int i=0;i<MP;++i) {
        double d=0;
        for(int j=0;j<MP;++j) d+=g.D[size_t(i)*MP+j]*p.q[j][1];
        p.wdv[i]=g.w[i]*d;
    }
    return p;
}
bool calc(Panel& p,const Grid& r) {
    p.value={};
    bool inner=true;
    for(int i=0;i<MP;++i) {
        if(r.outer(p.q[i])) inner=false;
        double a,b;
        r.G(p.q[i],a,b);
        p.value.volume+=p.wdv[i]*a;
        p.value.area+=p.wdv[i]*b;
    }
    return inner;
}
// A piece of an edge with its two halves; error = difference between the two. Halving does not remove noise on the
// edge itself (an ill-conditioned intersection curve): the error of the two halves together stays that of the piece,
// spread over both. At a kink or a root the sum falls; at a short deviating piece the error stays in one of the
// halves. quiet counts the consecutive generations with noise behavior; at three: fixed.
struct Piece {
    int edge;
    double parent_error=-1;
    int quiet=0;
    bool fixed=false;
    bool created=true;
    Panel whole,left,right;
    Coord sum() const {return {left.value.volume+right.value.volume,left.value.area+right.value.area};}
};
}

// L is the length unit of the whole shell: the bound for noise on the edges is relative to the solid, as at the
// highest order of the order ladder in measure().
bool uv_size_adaptive(const Face& v,V3 origin,double L,Coord& out) {
    std::vector<const std::function<V2(double)>*> edges;
    for(auto& loop:v.uv) for(auto& k:loop) edges.push_back(&k);
    if(edges.empty()) return false;
    std::vector<Piece> pieces;
    auto make=[&](int edge,const Panel* whole,double a,double b) {
        Piece s;
        s.edge=edge;
        s.whole=whole?*whole:panel(*edges[edge],a,b);
        s.left=panel(*edges[edge],a,.5*(a+b));
        s.right=panel(*edges[edge],.5*(a+b),b);
        return s;
    };
    for(int i=0;i<int(edges.size());++i) pieces.push_back(make(i,nullptr,0,1));
    // bounding rectangle of the loops, with a margin
    double lo[2]={1,1},hi[2]={0,0};
    for(auto& s:pieces) for(auto* p:{&s.left,&s.right}) for(auto& q:p->q) for(int c=0;c<2;++c) {
        if(!std::isfinite(q[c])) return false;
        lo[c]=std::min(lo[c],q[c]);
        hi[c]=std::max(hi[c],q[c]);
    }
    const double tight_lo[2]={lo[0],lo[1]},tight_hi[2]={hi[0],hi[1]};
    for(int c=0;c<2;++c) {
        const double m=.1*(hi[c]-lo[c])+1e-6;
        lo[c]=std::max(0.,lo[c]-m);
        hi[c]=std::min(1.,hi[c]+m);
        if(!(hi[c]>lo[c])) return false;
    }
    bool whole_face=false;
    // tight: the rectangle without margin (second attempt, see below); a point outside is then a failure
    bool tight=false;
    std::unique_ptr<Grid> r,prior;
    auto grid=[&](int N) {
        prior=std::move(r);
        r=whole_face?std::make_unique<Grid>(v,origin,4,N,0.,1.,0.,1.)
                  :std::make_unique<Grid>(v,origin,2,N,lo[0],hi[0],lo[1],hi[1]);
    };
    // sum over all pieces with the grid x; false if a point falls outside the rectangle
    auto sum=[&](Coord& m,double& fv,double& fo) {
        m={};
        fv=fo=0;
        for(auto& s:pieces) {
            Coord k=s.sum();
            m.volume+=k.volume;
            m.area+=k.area;
            fv+=instr::abs(k.volume-s.whole.value.volume);
            fo+=instr::abs(k.area-s.whole.value.area);
        }
    };
    auto total=[&](const Grid& x,Coord& m,double& fv,double& fo) {
        bool inner=true;
        for(auto& s:pieces) for(auto* p:{&s.whole,&s.left,&s.right}) if(!calc(*p,x)) inner=false;
        sum(m,fv,fo);
        return inner || whole_face;
    };
    static const int orders[]={8,12,16,24,32,48,64,96,128};
    size_t ordering=0;
    Coord m;
    double fv=0,fo=0;
    // Refine the grid until the contour integral over the current pieces no longer changes.
    auto refine_grid=[&]() {
        for(;;) {
            if(!r) {
                grid(orders[ordering]);
                if(!total(*r,m,fv,fo)) {
                    if(tight) return false;
                    whole_face=true;
                    r.reset();
                    continue;
                }
            }
            if(prior) {
                Coord a;
                double x,y;
                total(*prior,a,x,y);
                total(*r,m,fv,fo);
                if(!std::isfinite(m.volume+m.area)) return false;
                if(instr::abs(a.volume-m.volume)<2.5e-11*(1+instr::abs(m.volume)) &&
                   instr::abs(a.area-m.area)<2.5e-11*(1+instr::abs(m.area))) return true;
            }
            if(++ordering>=std::size(orders)) return false;
            grid(orders[ordering]);
            if(!total(*r,m,fv,fo)) {
                if(tight) return false;
                whole_face=true;
                r.reset();
                prior.reset();
            }
        }
    };
    static const bool trace=std::getenv("WKERN_MEASURE_TRACE")!=nullptr;
    auto fail=[&](const char* truthy) {
        if(trace) std::cerr<<"  adaptive fails: "<<truthy<<" order "<<orders[std::min(ordering,std::size(orders)-1)]<<" whole face "<<whole_face
            <<" pieces "<<pieces.size()<<" error "<<fv<<" "<<fo<<" size "<<m.volume<<" "<<m.area<<"\n";
        return false;
    };
    if(!refine_grid()) {
        // The surface can degenerate just outside the face: a pole or fold on the boundary (the patch of an envelope,
        // continued with margin outside its domain). Then |du x dv| has a kink there and the area in the rectangle
        // with margin converges only algebraically. Second attempt on the bounding rectangle of the loops itself.
        if(whole_face) return fail("grid");
        tight=true;
        for(int c=0;c<2;++c) {lo[c]=tight_lo[c];hi[c]=tight_hi[c];}
        r.reset();
        prior.reset();
        ordering=0;
        if(!refine_grid()) return fail("grid tight");
    }
    // Refine the edges where the error is.
    for(int rounded=0;;++rounded) {
        const double tv=5e-11*(1+instr::abs(m.volume)),to=5e-11*(1+instr::abs(m.area));
        std::vector<size_t> row;
        std::vector<double> error(pieces.size()),dv(pieces.size()),darea(pieces.size());
        for(size_t i=0;i<pieces.size();++i) {
            auto& s=pieces[i];
            Coord k=s.sum();
            dv[i]=instr::abs(k.volume-s.whole.value.volume);
            darea[i]=instr::abs(k.area-s.whole.value.area);
            error[i]=std::max(dv[i]/tv,darea[i]/to);
        }
        double open=0,noise_v=0,noise_u=0;
        for(size_t i=0;i<pieces.size();++i) {
            auto& s=pieces[i];
            if(s.created) {
                s.created=false;
                if(s.parent_error>=0) {
                    // the two halves of the same piece are next to each other
                    auto& z=pieces[i+1];
                    z.created=false;
                    const double e=error[i]+error[i+1];
                    const bool noise=e>=.6*s.parent_error && std::min(error[i],error[i+1])>=.1*e;
                    s.quiet=z.quiet=noise?s.quiet+1:0;
                    s.fixed=s.quiet>=3;
                    z.fixed=s.fixed;
                }
            }
            if(s.fixed) {
                noise_v+=dv[i];
                noise_u+=darea[i];
            } else {
                open+=error[i];
                row.push_back(i);
            }
        }
        if(open<1) {
            // Noise on the edges: the same bound as the order ladder of measure().
            if(!(noise_v<1e-9*(L*L*L+instr::abs(m.volume)) && noise_u<1e-9*(L*L+instr::abs(m.area))))
                return fail("noise on an edge");
            // Again with the finer edges: is the grid still settled?
            const size_t was=ordering;
            if(!refine_grid()) return fail("grid after edges");
            if(ordering==was) break;
            for(auto& s:pieces) s.created=false;
            continue;
        }
        if(rounded>80 || pieces.size()>6000) return fail("edges");
        // Halve the pieces with the largest error until the rest together stays below half the bound.
        std::stable_sort(row.begin(),row.end(),[&](size_t a,size_t b){return error[a]<error[b];});
        double rest=0;
        std::vector<bool> part(pieces.size(),false);
        for(size_t i:row) {
            rest+=error[i];
            if(rest>.5) part[i]=true;
        }
        std::vector<Piece> created;
        bool inner=true;
        created.reserve(pieces.size()+pieces.size()/2);
        for(size_t i=0;i<pieces.size();++i) {
            auto& s=pieces[i];
            if(!part[i]) {created.push_back(s);continue;}
            if(!(s.left.b-s.left.a>1e-13)) return fail("piece too short");
            for(auto* h:{&s.left,&s.right}) {
                created.push_back(make(s.edge,h,h->a,h->b));
                created.back().parent_error=error[i];
                created.back().quiet=s.quiet;
                for(auto* p:{&created.back().left,&created.back().right}) if(!calc(*p,*r)) inner=false;
            }
        }
        pieces.swap(created);
        sum(m,fv,fo);
        if(!inner && tight) return fail("outside the tight rectangle");
        if(!inner && !whole_face) {
            // an edge goes outside the rectangle: continue on the whole square of the surface
            whole_face=true;
            r.reset();
            prior.reset();
            ordering=0;
            if(!refine_grid()) return fail("grid whole face");
        }
    }
    if(trace) std::cerr<<"  adaptive: order "<<orders[ordering]<<" whole face "<<whole_face<<" tight "<<tight<<" pieces "<<pieces.size()<<" edges "<<edges.size()
        <<" rectangle "<<(hi[0]-lo[0])*(hi[1]-lo[1])<<"\n";
    if(!(m.area>0 && std::isfinite(m.area+m.volume))) return false;
    out=m;
    return true;
}
}
