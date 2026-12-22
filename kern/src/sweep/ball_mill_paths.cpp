// Union of slanted tracks of an upright ball-nose cutter, subtracted from a box.
//
// An upright ball-nose cutter that only translates and reaches above the workpiece removes in every motion everything
// above the lower side of its ball trace (a capsule: a slanted cylinder around the path of the ball center with a
// sphere at each end). The union of all tracks is then the region above the lower envelope G(x, y) = min_k g_k(x, y)
// of the lower sides. The result is the box below G.
//
// The envelope consists of pieces of slanted cylinders, spheres and (where nothing cuts) the top face. A piece is a
// height function over the xy plane. The cells of the envelope are bounded by
//   - intersection curves P = Q of two pieces (exact: points from one-dimensional roots),
//   - the tangent circle between a cylinder and its own end sphere (G1 edge),
//   - the sides of the box.
// Spatial subdivision: a grid over the box. Per grid cell only the pieces remain that can be minimal there by lower
// and upper bounds (convex capsules: maximum in the corners). Only pairs left together in a cell get an intersection
// curve; it is found with marching squares on the extended height functions and then trimmed exactly along the curve
// against the other pieces (sign changes of differences and domain bounds, roots with Brent). What remains is a planar
// graph; its regions become trimmed sphere and cylinder faces.
#include "sweep/sweep_body.h"
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <limits>
#include <map>
#include <unordered_map>
#include "core/libm.h"
#include "core/instr.h"

namespace wkern::body_sweep {
namespace {

using P2=std::array<double,2>;
inline P2 operator+(P2 a,P2 b){return {a[0]+b[0],a[1]+b[1]};}
inline P2 operator-(P2 a,P2 b){return {a[0]-b[0],a[1]-b[1]};}
inline P2 operator*(double s,P2 a){return {s*a[0],s*a[1]};}
using swept10::operator+;
using swept10::operator-;
using swept10::operator*;
inline double kr2(P2 a,P2 b){return a[0]*b[1]-a[1]*b[0];}
inline double in2(P2 a,P2 b){return a[0]*b[0]+a[1]*b[1];}
inline double length(P2 a){return dmath::hypot(a[0],a[1]);}
constexpr double NaN=std::numeric_limits<double>::quiet_NaN();

// Brent on [a,b] with f(a), f(b) of opposite sign.
template<class F> double root(F f,double a,double b,double fa,double fb) {
    if(fa==0) return a;
    if(fb==0) return b;
    double c=a,fc=fa,d=b-a,e=d;
    for(int i=0;i<200;++i) {
        if((fb>0)==(fc>0)) {c=a;fc=fa;d=e=b-a;}
        if(instr::abs(fc)<instr::abs(fb)) {a=b;b=c;c=a;fa=fb;fb=fc;fc=fa;}
        double tol=4e-16*instr::abs(b)+1e-300,m=.5*(c-b);
        if(instr::abs(m)<=tol || fb==0) return b;
        if(instr::abs(e)>=tol && instr::abs(fa)>instr::abs(fb)) {
            double s=fb/fa,p,q;
            if(a==c) {p=2*m*s;q=1-s;}
            else {
                double r=fb/fc;
                q=fa/fc;
                p=s*(2*m*q*(q-r)-(b-a)*(r-1));
                q=(q-1)*(r-1)*(s-1);
            }
            if(p>0) q=-q; else p=-p;
            if(2*p<std::min(3*m*q-instr::abs(tol*q),instr::abs(e*q))) {e=d;d=p/q;}
            else {d=m;e=d;}
        } else {d=m;e=d;}
        a=b;fa=fb;
        b+=instr::abs(d)>tol?d:(m>0?tol:-tol);
        fb=f(b);
        if(!std::isfinite(fb)) refuse("tracks: root outside the domain");
    }
    return b;
}

// A piece of the envelope: height function over the xy plane.
struct Piece {
    int kind=0;              // 0 sphere, 1 cylinder, 2 top face
    V3 c{};                   // center, start point of the axis or point of the top face
    double r=0;
    V3 d{};                   // cylinder: unit direction
    double L=0;
    double ux=0,uy=0,tb=0,cb=1;
    int end[2]{-1,-1};       // cylinder: spheres at the ends
    double lo[2]{},hi[2]{};
    // Extended: sphere within its disk, cylinder within its band (also past the ends).
    double h(P2 q) const {
        if(kind==2) return c[2];
        double x=q[0]-c[0],y=q[1]-c[1];
        if(kind==0) {double k=r*r-x*x-y*y; return k>0?c[2]-instr::sqrt(k):NaN;}
        double a=x*ux+y*uy,l=-x*uy+y*ux,k=r*r-l*l;
        return k>0?c[2]+a*tb-instr::sqrt(k)/cb:NaN;
    }
    double edge(P2 q) const {
        if(kind==2) return 1;
        double x=q[0]-c[0],y=q[1]-c[1];
        if(kind==0) return r-dmath::hypot(x,y);
        return r-instr::abs(-x*uy+y*ux);
    }
    // Cylinder: place of the lowest point along the axis.
    double axis(P2 q) const {
        double x=q[0]-c[0],y=q[1]-c[1];
        double a=x*ux+y*uy,l=-x*uy+y*ux,k=std::max(0.,r*r-l*l);
        return a/cb-instr::sqrt(k)*tb;
    }
    bool inner(P2 q) const {
        if(kind==2) return true;
        if(!(edge(q)>0)) return false;
        if(kind==0) return true;
        double s=axis(q);
        return s>=0 && s<=L;
    }
    V3 point(P2 q) const {return {q[0],q[1],h(q)};}
};

struct Event {double s; int kind,who;}; // kind: 0 side, 1 edge, 2 trace end, 3 intersection

struct Arc {
    int kind=0;              // 0 intersection curve, 1 G1 circle, 2 side of the box
    int P=-1,Q=-1;            // intersection curve: two pieces; circle: cylinder and sphere; side: piece
    int left=-1,right=-1;   // pieces left and right (−1 outside the box)
    std::vector<P2> p;
    int end=0;               // circle: end
    int va=-1,vb=-1;
};

struct Node {P2 p{}; double z=0; int n=0;};

struct Envelope {
    std::vector<Piece> st;
    double x0,x1,y0,y1,ztop,zbot;
    double hK;                // grid step
    int nx=0,ny=0;
    double gx0=0,gy0=0;
    std::vector<std::vector<int>> over;   // per cell: pieces that can be minimal there
    std::vector<Arc> arcs;
    double eps=1e-11;
    double l_size=1;           // length unit (a hundredth of the scale of the workpiece): absolute bounds scale along
    bool check=false;

    bool in_box(P2 q) const {return q[0]>=x0 && q[0]<=x1 && q[1]>=y0 && q[1]<=y1;}
    // Candidates in the cells touched by the box [a,b].
    void candidates(P2 a,P2 b,std::vector<int>& k) const {
        k.clear();
        double m=1e-3;
        int i0=int(std::floor((std::min(a[0],b[0])-m-gx0)/hK)),i1=int(std::floor((std::max(a[0],b[0])+m-gx0)/hK));
        int j0=int(std::floor((std::min(a[1],b[1])-m-gy0)/hK)),j1=int(std::floor((std::max(a[1],b[1])+m-gy0)/hK));
        for(int j=std::max(0,j0);j<=std::min(ny-1,j1);++j) for(int i=std::max(0,i0);i<=std::min(nx-1,i1);++i)
            for(int s:over[size_t(j*nx+i)]) k.push_back(s);
        std::stable_sort(k.begin(),k.end());
        k.erase(std::unique(k.begin(),k.end()),k.end());
    }
    bool g1(int a,int b) const {
        auto& A=st[size_t(a)];
        auto& B=st[size_t(b)];
        if(A.kind==1 && (A.end[0]==b || A.end[1]==b)) return true;
        if(B.kind==1 && (B.end[0]==a || B.end[1]==a)) return true;
        return false;
    }
    // Minimal piece at q (real domains) among the candidates.
    int minimum(P2 q,const std::vector<int>& k,double& z) const {
        int best=-1;
        z=std::numeric_limits<double>::infinity();
        for(int s:k) if(st[size_t(s)].inner(q)) {
            double h=st[size_t(s)].h(q);
            if(h<z) {z=h;best=s;}
        }
        return best;
    }

    void grid();
    void traces();
    void trace(int P,int Q,const std::vector<int>& cells);
    void prune(int P,int Q,const std::vector<P2>& chain,bool closed);
    void circles();
};

// ------------------------------------------------------------------ grid and prefilter
void Envelope::grid() {
    gx0=x0-2*hK;gy0=y0-2*hK;
    nx=int(std::ceil((x1+2*hK-gx0)/hK));
    ny=int(std::ceil((y1+2*hK-gy0)/hK));
    const size_t N=size_t(nx)*size_t(ny);
    std::vector<std::vector<int>> present(N);
    auto range=[&](const double* lo,const double* hi,int& i0,int& i1,int& j0,int& j1) {
        i0=std::max(0,int(std::floor((lo[0]-gx0)/hK)));i1=std::min(nx-1,int(std::floor((hi[0]-gx0)/hK)));
        j0=std::max(0,int(std::floor((lo[1]-gy0)/hK)));j1=std::min(ny-1,int(std::floor((hi[1]-gy0)/hK)));
    };
    for(size_t s=0;s<st.size();++s) {
        int i0,i1,j0,j1;
        if(st[s].kind==2) {i0=0;i1=nx-1;j0=0;j1=ny-1;}
        else range(st[s].lo,st[s].hi,i0,i1,j0,j1);
        for(int j=j0;j<=j1;++j) for(int i=i0;i<=i1;++i) present[size_t(j*nx+i)].push_back(int(s));
    }
    // Upper bound: every capsule (cylinder with end spheres) and every sphere, where it covers the whole cell.
    std::vector<double> upper(N,ztop);
    for(size_t s=0;s<st.size();++s) {
        auto& S=st[s];
        if(S.kind==2) continue;
        int i0,i1,j0,j1;
        range(S.lo,S.hi,i0,i1,j0,j1);
        P2 a{S.c[0],S.c[1]},b=a;
        if(S.kind==1) b={S.c[0]+S.L*S.d[0],S.c[1]+S.L*S.d[1]};
        auto shadow=[&](P2 q) {
            P2 ab=b-a;
            double t=in2(ab,ab)>0?std::clamp(in2(q-a,ab)/in2(ab,ab),0.,1.):0;
            return length(q-(a+t*ab))<S.r*(1-1e-9);
        };
        auto height=[&](P2 q) {
            double z=std::numeric_limits<double>::infinity();
            if(S.inner(q)) z=S.h(q);
            if(S.kind==1) for(int e:S.end) if(e>=0 && st[size_t(e)].inner(q)) z=std::min(z,st[size_t(e)].h(q));
            return z;
        };
        for(int j=j0;j<=j1;++j) for(int i=i0;i<=i1;++i) {
            double max=-std::numeric_limits<double>::infinity();
            bool ok=true;
            for(int k=0;k<4 && ok;++k) {
                P2 q{gx0+(i+(k&1))*hK,gy0+(j+(k>>1))*hK};
                if(!shadow(q)) ok=false;
                else max=std::max(max,height(q));
            }
            if(ok && std::isfinite(max)) upper[size_t(j*nx+i)]=std::min(upper[size_t(j*nx+i)],max);
        }
    }
    over.assign(N,{});
    for(int j=0;j<ny;++j) for(int i=0;i<nx;++i) {
        const size_t k=size_t(j*nx+i);
        double ax=gx0+i*hK,bx=ax+hK,ay=gy0+j*hK,by=ay+hK;
        for(int s:present[k]) {
            auto& S=st[size_t(s)];
            double lower;
            if(S.kind==2) lower=S.c[2];
            else if(S.kind==0) {
                double dx=std::max({ax-S.c[0],0.,S.c[0]-bx}),dy=std::max({ay-S.c[1],0.,S.c[1]-by});
                double rho=dmath::hypot(dx,dy);
                if(rho>=S.r) continue;
                lower=S.c[2]-instr::sqrt(S.r*S.r-rho*rho);
            } else {
                double amin=1e300,amax=-1e300,lmin=1e300,lmax=-1e300;
                for(int q=0;q<4;++q) {
                    double x=(q&1?bx:ax)-S.c[0],y=(q>>1?by:ay)-S.c[1];
                    double a=x*S.ux+y*S.uy,l=-x*S.uy+y*S.ux;
                    amin=std::min(amin,a);amax=std::max(amax,a);lmin=std::min(lmin,l);lmax=std::max(lmax,l);
                }
                double l=lmin<=0 && lmax>=0?0:std::min(instr::abs(lmin),instr::abs(lmax));
                if(l>=S.r) continue;
                double smin=amin/S.cb-S.r*std::max(S.tb,0.),smax=amax/S.cb+S.r*std::max(-S.tb,0.);
                if(smax<0 || smin>S.L) continue;
                lower=S.c[2]+std::min(amin*S.tb,amax*S.tb)-instr::sqrt(S.r*S.r-l*l)/S.cb;
            }
            if(lower<=upper[k]+1e-9) over[k].push_back(s);
        }
    }
}

// ------------------------------------------------------------------ intersection curves
void Envelope::traces() {
    std::map<std::pair<int,int>,std::vector<int>> pairs;
    for(size_t k=0;k<over.size();++k) {
        auto& o=over[k];
        for(size_t a=0;a<o.size();++a) for(size_t b=a+1;b<o.size();++b) {
            if(g1(o[a],o[b])) continue;
            pairs[{std::min(o[a],o[b]),std::max(o[a],o[b])}].push_back(int(k));
        }
    }
    if(check) std::fprintf(stderr,"tracks: %zu pieces, %d x %d cells, %zu pairs\n",st.size(),nx,ny,pairs.size());
    for(auto& [pq,cells]:pairs) trace(pq.first,pq.second,cells);
}

void Envelope::trace(int P,int Q,const std::vector<int>& cells) {
    const Piece& A=st[size_t(P)];
    const Piece& B=st[size_t(Q)];
    auto F=[&](P2 q){return A.h(q)-B.h(q);};
    // Cells with a border of one cell.
    std::vector<int> in;
    for(int k:cells) {
        int i=k%nx,j=k/nx;
        for(int b=-1;b<=1;++b) for(int a=-1;a<=1;++a) {
            int x=i+a,y=j+b;
            if(x>=0 && y>=0 && x<nx && y<ny) in.push_back(y*nx+x);
        }
    }
    std::stable_sort(in.begin(),in.end());
    in.erase(std::unique(in.begin(),in.end()),in.end());
    const int ns=6;
    const double h=hK/ns;
    const long long NX=(long long)nx*ns+1;
    std::unordered_map<long long,double> value;
    auto node=[&](long long I,long long J) {
        long long key=J*NX+I;
        auto it=value.find(key);
        if(it!=value.end()) return it->second;
        double f=F({gx0+double(I)*h,gy0+double(J)*h});
        value.emplace(key,f);
        return f;
    };
    // Intersections on grid edges, once per edge.
    std::unordered_map<long long,int> edge_point;
    std::vector<P2> points;
    auto intersection_point=[&](long long I,long long J,int direction)->int {
        long long key=(J*NX+I)*2+direction;
        auto it=edge_point.find(key);
        if(it!=edge_point.end()) return it->second;
        P2 a{gx0+double(I)*h,gy0+double(J)*h},b=a;
        b[size_t(direction)]+=h;
        double fa=node(I,J),fb=direction?node(I,J+1):node(I+1,J);
        double t=root([&](double t){return F(a+t*(b-a));},0.,1.,fa,fb);
        points.push_back(a+t*(b-a));
        int id=int(points.size())-1;
        edge_point.emplace(key,id);
        return id;
    };
    std::vector<std::array<int,2>> lines;
    for(int k:in) {
        long long ci=k%nx,cj=k/nx;
        for(long long J=cj*ns;J<cj*ns+ns;++J) for(long long I=ci*ns;I<ci*ns+ns;++I) {
            double f[4]={node(I,J),node(I+1,J),node(I+1,J+1),node(I,J+1)};
            if(!std::isfinite(f[0]+f[1]+f[2]+f[3])) continue;
            bool s[4];
            for(int q=0;q<4;++q) s[q]=f[q]>=0;
            int rib[4];
            int n=0;
            auto edge_id=[&](int e) {
                switch(e) {
                case 0: return intersection_point(I,J,0);
                case 1: return intersection_point(I+1,J,1);
                case 2: return intersection_point(I,J+1,0);
                default: return intersection_point(I,J,1);
                }
            };
            bool swap_ends[4];
            for(int e=0;e<4;++e) {swap_ends[e]=s[e]!=s[(e+1)%4]; if(swap_ends[e]) ++n;}
            if(n==0) continue;
            if(n==2) {
                int m=0;
                for(int e=0;e<4;++e) if(swap_ends[e]) rib[m++]=edge_id(e);
                lines.push_back({rib[0],rib[1]});
            } else {
                double fc=F({gx0+(double(I)+.5)*h,gy0+(double(J)+.5)*h});
                if(!std::isfinite(fc)) continue;
                if((fc>=0)==s[0]) {
                    lines.push_back({edge_id(0),edge_id(1)});
                    lines.push_back({edge_id(2),edge_id(3)});
                } else {
                    lines.push_back({edge_id(3),edge_id(0)});
                    lines.push_back({edge_id(1),edge_id(2)});
                }
            }
        }
    }
    if(lines.empty()) return;
    // Chains.
    std::vector<std::vector<int>> neighbors(points.size());
    for(size_t i=0;i<lines.size();++i) for(int e:lines[i]) neighbors[size_t(e)].push_back(int(i));
    std::vector<char> used(lines.size(),0);
    auto follow=[&](int start,int line,std::vector<int>& row) {
        int p=start,l=line;
        while(l>=0 && !used[size_t(l)]) {
            used[size_t(l)]=1;
            int q=lines[size_t(l)][0]==p?lines[size_t(l)][1]:lines[size_t(l)][0];
            row.push_back(q);
            p=q;
            int n=-1;
            for(int m:neighbors[size_t(p)]) if(!used[size_t(m)]) n=m;
            l=n;
        }
    };
    // First open chains (from a point with one neighbor), then closed ones.
    for(int rounded=0;rounded<2;++rounded) for(size_t p=0;p<points.size();++p) {
        if(rounded==0 && neighbors[p].size()!=1) continue;
        for(int l:neighbors[p]) if(!used[size_t(l)]) {
            std::vector<int> row{int(p)};
            follow(int(p),l,row);
            bool closed=row.size()>3 && row.front()==row.back();
            std::vector<P2> chain;
            for(int i:row) chain.push_back(points[size_t(i)]);
            if(closed) chain.pop_back();
            if(chain.size()>=2) prune(P,Q,chain,closed);
        }
    }
}

// Point on F = 0 at chord point c, along unit normal n, within [-w, w].
template<class F> bool project(F f,P2 c,P2 n,double w,P2& out) {
    double fa=f(c-w*n),fb=f(c+w*n);
    auto g=[&](double t){return f(c+t*n);};
    if(std::isfinite(fa) && std::isfinite(fb) && (fa<0)!=(fb<0)) {
        out=c+root(g,-w,w,fa,fb)*n;
        return true;
    }
    double f0=f(c);
    if(!std::isfinite(f0)) return false;
    if(std::isfinite(fa) && (fa<0)!=(f0<0)) out=c+root(g,-w,0.,fa,f0)*n;
    else if(std::isfinite(fb) && (fb<0)!=(f0<0)) out=c+root(g,0.,w,f0,fb)*n;
    else return false;
    return true;
}

// Trim a chain of P = Q to the parts where P and Q form the envelope.
void Envelope::prune(int P,int Q,const std::vector<P2>& chain,bool closed) {
    const Piece& A=st[size_t(P)];
    const Piece& B=st[size_t(Q)];
    auto F=[&](P2 q){return A.h(q)-B.h(q);};
    std::vector<int> k;
    const double x0_=x0,x1_=x1,y0_=y0,y1_=y1;
    auto valid=[&](P2 q) {
        if(!in_box(q) || !A.inner(q) || !B.inner(q)) return false;
        double z=A.h(q);
        for(int s:k) if(s!=P && s!=Q && st[size_t(s)].inner(q) && st[size_t(s)].h(q)<z-eps) return false;
        return true;
    };
    struct Step {P2 p; int status; Event g;};
    // Per segment: events and the status after each.
    const size_t n=chain.size(),m=closed?n:n-1;
    std::vector<std::vector<std::pair<Event,P2>>> happens(m);
    std::vector<std::vector<int>> status(m);
    for(size_t i=0;i<m;++i) {
        P2 a=chain[i],b=chain[(i+1)%n];
        candidates(a,b,k);
        P2 d=b-a;
        double l=length(d);
        if(!(l>0)) {status[i]={0};continue;}
        P2 nrm{-d[1]/l,d[0]/l};
        auto gamma=[&](double s)->P2 {
            if(s<=0) return a;
            if(s>=1) return b;
            P2 u;
            if(!project(F,a+s*d,nrm,.5*l,u)) refuse("tracks: intersection curve cannot be followed");
            return u;
        };
        std::vector<Event> g;
        auto look=[&](auto f,int kind,int who) {
            double fa=f(a),fb=f(b);
            if(!std::isfinite(fa) || !std::isfinite(fb) || (fa<0)==(fb<0)) return;
            double s=root([&](double s){double v=f(gamma(s)); return std::isfinite(v)?v:(fa<0?1.:-1.);},0.,1.,fa,fb);
            g.push_back({s,kind,who});
        };
        look([&](P2 q){return q[0]-x0_;},0,0);
        look([&](P2 q){return x1_-q[0];},0,1);
        look([&](P2 q){return q[1]-y0_;},0,2);
        look([&](P2 q){return y1_-q[1];},0,3);
        auto domain=[&](int s) {
            auto& S=st[size_t(s)];
            if(S.kind==2) return;
            look([&](P2 q){return S.edge(q);},1,s);
            if(S.kind==1) {
                look([&](P2 q){return S.axis(q);},2,s);
                look([&](P2 q){return S.L-S.axis(q);},2,s);
            }
        };
        domain(P);domain(Q);
        for(int s:k) if(s!=P && s!=Q) {
            auto& S=st[size_t(s)];
            look([&](P2 q){return S.h(q)-A.h(q);},3,s);
            domain(s);
        }
        std::stable_sort(g.begin(),g.end(),[](auto& x,auto& y){return x.s<y.s;});
        std::vector<double> bound{0};
        for(auto& e:g) bound.push_back(e.s);
        bound.push_back(1);
        for(size_t j=0;j+1<bound.size();++j) {
            double s=.5*(bound[j]+bound[j+1]);
            status[i].push_back(bound[j+1]-bound[j]>0?valid(gamma(s)):-1);
        }
        for(auto& e:g) happens[i].push_back({e,gamma(e.s)});
    }
    // Traversal: list of (point, status of the piece after it).
    std::vector<Step> row;
    for(size_t i=0;i<m;++i) {
        row.push_back({chain[i],status[i][0],{0,-1,-1}});
        for(size_t j=0;j<happens[i].size();++j)
            row.push_back({happens[i][j].second,status[i][j+1],happens[i][j].first});
    }
    // Undefined (empty) pieces inherit the status of their predecessor.
    for(size_t i=0;i<row.size();++i) if(row[i].status<0) row[i].status=i?row[i-1].status:0;
    if(!closed) row.push_back({chain.back(),0,{0,-1,-1}});
    const size_t R=row.size();
    auto created=[&](std::vector<P2> pts,const Event& ga,const Event& gb) {
        for(auto* e:{&ga,&gb}) if(e->kind==1) refuse("tracks: vertical wall of a track in the envelope");
        if(pts.size()<2) return;
        double long_len=0;
        for(size_t i=0;i+1<pts.size();++i) long_len+=length(pts[i+1]-pts[i]);
        if(long_len<1e-8*l_size) return;
        Arc b;
        b.kind=0;b.P=P;b.Q=Q;b.p=std::move(pts);
        // Left: the lowest of the two.
        size_t mid=b.p.size()/2;
        P2 t=b.p[std::min(mid+1,b.p.size()-1)]-b.p[mid==b.p.size()-1?mid-1:mid];
        P2 q=b.p[mid];
        double l=length(t);
        P2 nl{-t[1]/l,t[0]/l};
        if(b.p.size()==2 && !project(F,.5*(b.p[0]+b.p[1]),nl,.5*l,q) && !project(F,.5*(b.p[0]+b.p[1]),nl,2*l,q)) {
            if(check) std::fprintf(stderr,"middle: P %d Q %d (%.12f,%.12f)-(%.12f,%.12f) l=%g\n",P,Q,b.p[0][0],b.p[0][1],b.p[1][0],b.p[1][1],l);
            refuse("tracks: middle of an intersection curve");
        }
        double f=F(q+(1e-6*l_size)*nl);
        if(!std::isfinite(f)) f=-F(q-(1e-6*l_size)*nl);
        b.left=f>0?Q:P;
        b.right=b.left==P?Q:P;
        arcs.push_back(std::move(b));
    };
    if(closed) {
        // Start at a transition, otherwise the whole loop is valid or invalid.
        size_t start=R;
        for(size_t i=0;i<R;++i) if(row[i].status!=row[(i+R-1)%R].status) {start=i;break;}
        if(start==R) {
            if(!row[0].status) return;
            // Full closed arc: three pieces.
            std::vector<P2> pts;
            for(auto& r:row) pts.push_back(r.p);
            size_t t1=pts.size()/3,t2=2*pts.size()/3;
            Event empty{0,-1,-1};
            created(std::vector<P2>(pts.begin(),pts.begin()+long(t1)+1),empty,empty);
            created(std::vector<P2>(pts.begin()+long(t1),pts.begin()+long(t2)+1),empty,empty);
            std::vector<P2> last(pts.begin()+long(t2),pts.end());
            last.push_back(pts.front());
            created(last,empty,empty);
            return;
        }
        std::vector<P2> pts;
        Event ga{};
        for(size_t k2=0;k2<=R;++k2) {
            size_t i=(start+k2)%R;
            bool on=k2<R && row[i].status;
            bool was=k2>0 && row[(i+R-1)%R].status;
            if(k2==R) on=false;
            if(on && !was) {pts={row[i].p};ga=row[i].g;}
            else if(was && !on) {pts.push_back(row[i].p);created(pts,ga,row[i].g);pts.clear();}
            else if(on) pts.push_back(row[i].p);
        }
        return;
    }
    std::vector<P2> pts;
    Event ga{};
    for(size_t i=0;i<R;++i) {
        bool on=i+1<R && row[i].status;
        bool was=i>0 && row[i-1].status;
        if(on && i==0) refuse("tracks: intersection curve runs out of the grid");
        if(on && !was) {pts={row[i].p};ga=row[i].g;}
        else if(was && !on) {
            if(i+1==R) refuse("tracks: intersection curve runs out of the grid");
            pts.push_back(row[i].p);created(pts,ga,row[i].g);pts.clear();
        } else if(on) pts.push_back(row[i].p);
    }
}

// ------------------------------------------------------------------ G1 edges
void Envelope::circles() {
    std::vector<int> k;
    for(size_t c=0;c<st.size();++c) {
        auto& L=st[c];
        if(L.kind!=1) continue;
        V3 w3{-L.uy,L.ux,0},m3=cross(w3,L.d);
        for(int e=0;e<2;++e) {
            int S=L.end[e];
            if(S<0) continue;
            V3 C=L.c+(e*L.L)*L.d;
            auto pt=[&](double psi){return C+(L.r*dmath::cos(psi))*m3+(L.r*dmath::sin(psi))*w3;};
            auto xy=[&](double psi)->P2 {V3 p=pt(psi); return {p[0],p[1]};};
            // quick: outside the box?
            if(C[0]+L.r<x0 || C[0]-L.r>x1 || C[1]+L.r<y0 || C[1]-L.r>y1) continue;
            const int N=std::max(16,int(std::ceil(PI*L.r/(hK/6))));
            auto valid=[&](double psi) {
                P2 q=xy(psi);
                if(!in_box(q)) return false;
                double z=pt(psi)[2];
                for(int s:k) if(s!=int(c) && s!=S && st[size_t(s)].inner(q) && st[size_t(s)].h(q)<z-eps) return false;
                return true;
            };
            struct Step {double psi; int status; int kind;};
            std::vector<Step> row;
            for(int i=0;i<N;++i) {
                double a=-PI/2+PI*i/N,b=-PI/2+PI*(i+1)/N;
                candidates(xy(a),xy(b),k);
                std::vector<std::pair<double,int>> g;
                auto look=[&](auto f,int kind) {
                    double fa=f(a),fb=f(b);
                    if(!std::isfinite(fa) || !std::isfinite(fb) || (fa<0)==(fb<0)) return;
                    g.push_back({root([&](double t){double v=f(t); return std::isfinite(v)?v:(fa<0?1.:-1.);},a,b,fa,fb),kind});
                };
                look([&](double t){return xy(t)[0]-x0;},0);
                look([&](double t){return x1-xy(t)[0];},0);
                look([&](double t){return xy(t)[1]-y0;},0);
                look([&](double t){return y1-xy(t)[1];},0);
                for(int s:k) if(s!=int(c) && s!=S) {
                    auto& R=st[size_t(s)];
                    look([&](double t){return R.h(xy(t))-pt(t)[2];},3);
                    if(R.kind!=2) look([&](double t){return R.edge(xy(t));},1);
                    if(R.kind==1) {
                        look([&](double t){return R.axis(xy(t));},2);
                        look([&](double t){return R.L-R.axis(xy(t));},2);
                    }
                }
                std::stable_sort(g.begin(),g.end());
                std::vector<double> bound{a};
                for(auto& x:g) bound.push_back(x.first);
                bound.push_back(b);
                row.push_back({a,valid(.5*(bound[0]+bound[1])),-1});
                for(size_t j=0;j<g.size();++j)
                    row.push_back({g[j].first,valid(.5*(bound[j+1]+bound[j+2])),g[j].second});
            }
            if(row.front().status) refuse("tracks: vertical wall at the end of a track");
            row.push_back({PI/2,0,1});
            std::vector<double> psis;
            for(size_t i=0;i<row.size();++i) {
                bool on=i+1<row.size() && row[i].status,was=i>0 && row[i-1].status;
                if(on && !was) psis={row[i].psi};
                else if(was && !on) {
                    if(row[i].kind==1) refuse("tracks: vertical wall at the end of a track");
                    psis.push_back(row[i].psi);
                    if(L.r*(psis.back()-psis.front())<1e-8*l_size) continue;
                    Arc b;
                    b.kind=1;b.P=int(c);b.Q=S;b.end=e;
                    for(double p:psis) b.p.push_back(xy(p));
                    // The cylinder lies on the side of the trace.
                    size_t mid=b.p.size()/2;
                    P2 t=b.p[std::min(mid+1,b.p.size()-1)]-b.p[mid==b.p.size()-1?mid-1:mid];
                    double l=length(t);
                    P2 nl{-t[1]/l,t[0]/l},q=b.p.size()==2?xy(.5*(psis[0]+psis[1])):b.p[mid];
                    double s=L.axis(q+(1e-6*l_size)*nl);
                    bool trace_left=e==0?s>0:s<L.L;
                    b.left=trace_left?int(c):S;
                    b.right=trace_left?S:int(c);
                    arcs.push_back(std::move(b));
                } else if(on) psis.push_back(row[i].psi);
            }
        }
    }
}

// ------------------------------------------------------------------ edges of the B-rep
struct LocalEdge {
    std::vector<Curve> parts;  // in the direction of the arc
};

}

void tracks(Shell& s,const Json& o) {
    auto t0=std::chrono::steady_clock::now();
    const bool check=environment_set("WKERN_SWEEP_CHECK");
    auto& j=*o.field("tool");
    auto& m=*o.field("motion");
    auto work=o.field("workpiece");
    if(!work || !is_kind(*work,"cuboid") || work->size()!=3) refuse("tracks: workpiece must be a box along the axes");
    if(!is_kind(j,"cylinder_with_root_fillet")) refuse("tracks: only an upright cylinder with root fillet");
    const V3 tp=j[1].v3(),tq=j[2].v3();
    const double R=j[3].num(),rc=j[4].num();
    if(tp[0]!=0 || tp[1]!=0 || tq[0]!=0 || tq[1]!=0 || !(tq[2]>tp[2]))
        refuse("tracks: cutter must be upright");
    if(instr::abs(rc-R)>1e-12*R)
        refuse("tracks: slanted translations require a ball-nose cutter (root fillet equal to the radius)");
    const double H=tq[2]-tp[2];
    Box b=read_box(*work);
    Envelope omh;
    omh.check=check;
    omh.x0=b.lo[0];omh.x1=b.hi[0];omh.y0=b.lo[1];omh.y1=b.hi[1];omh.zbot=b.lo[2];omh.ztop=b.hi[2];
    const double scale=std::max({1.,instr::abs(b.lo[0]),instr::abs(b.hi[0]),instr::abs(b.lo[1]),instr::abs(b.hi[1]),
                                  instr::abs(b.lo[2]),instr::abs(b.hi[2])});
    omh.l_size=scale/100;
    omh.eps=1e-11*omh.l_size;
    // Ball centers along the path.
    if(!is_kind(m,"path") || m.size()<3) refuse("tracks: path expected");
    std::vector<V3> c{m[1].v3()+tp+V3{0,0,rc}};
    for(size_t i=2;i<m.size();++i) {
        if(!is_kind(m[i],"translate")) refuse("tracks: only translations");
        c.push_back(c.back()+m[i][1].v3());
    }
    // In every motion that touches the box the cutter must reach above the box.
    const double tol=1e-12*scale;
    for(size_t i=0;i+1<c.size();++i) {
        double lo[2],hi[2];
        for(int k=0;k<2;++k) {lo[k]=std::min(c[i][k],c[i+1][k])-R;hi[k]=std::max(c[i][k],c[i+1][k])+R;}
        if(hi[0]<omh.x0 || lo[0]>omh.x1 || hi[1]<omh.y0 || lo[1]>omh.y1) continue;
        double tip=std::min(c[i][2],c[i+1][2])-rc;
        if(tip+H<omh.ztop-tol) refuse("tracks: cutter does not reach above the workpiece in a motion");
    }
    // Merge motions: drop zero ones, merge consecutive collinear ones.
    std::vector<std::pair<V3,V3>> seg;
    for(size_t i=0;i+1<c.size();++i) {
        V3 a=c[i],e=c[i+1];
        if(norm(e-a)<=tol) continue;
        if(!seg.empty()) {
            auto& [p,q]=seg.back();
            V3 d1=q-p,d2=e-a;
            if(norm(q-a)<=tol && dot(d1,d2)>0 && norm(cross(d1,d2))<=1e-12*norm(d1)*norm(d2)) {q=e;continue;}
        }
        seg.push_back({a,e});
    }
    // Pieces: cylinders per line (overlapping ones merged), spheres at the end points.
    auto& st=omh.st;
    std::vector<V3> spheres;
    auto sphere=[&](V3 p) {
        for(size_t i=0;i<spheres.size();++i) if(norm(spheres[i]-p)<=1e-9*scale) return int(i);
        spheres.push_back(p);
        return int(spheres.size())-1;
    };
    struct Cyl {V3 a,e;};
    std::vector<Cyl> cyl;
    for(auto& [a,e]:seg) {
        sphere(a);sphere(e);
        V3 d=e-a;
        if(dmath::hypot(d[0],d[1])<=1e-12*norm(d)) continue;  // vertical: only the lowest sphere counts
        // On the same line as an existing cylinder? Then merge.
        bool done=false;
        for(auto& x:cyl) {
            V3 u=unit(x.e-x.a);
            if(norm(cross(u,unit(d)))>1e-12) continue;
            if(norm(cross(a-x.a,u))>1e-9*scale) continue;
            double s0=0,s1=dot(x.e-x.a,u),ta=dot(a-x.a,u),te=dot(e-x.a,u);
            if(std::max(ta,te)<s0-tol || std::min(ta,te)>s1+tol) continue;
            double lo=std::min({s0,ta,te}),hi=std::max({s1,ta,te});
            V3 old=x.a;
            x.a=old+lo*u;x.e=old+hi*u;
            done=true;
            break;
        }
        if(!done) cyl.push_back({a,e});
    }
    // Spheres inside a cylinder (on the axis, not at an end) drop out.
    std::vector<int> sphere_piece(spheres.size(),-1);
    for(size_t i=0;i<spheres.size();++i) {
        bool inner=false;
        for(auto& x:cyl) {
            V3 u=unit(x.e-x.a);
            double sa=dot(spheres[i]-x.a,u),l=norm(x.e-x.a);
            if(norm(cross(spheres[i]-x.a,u))<=1e-9*scale && sa>tol && sa<l-tol) {inner=true;break;}
        }
        if(inner) continue;
        Piece p;
        p.kind=0;p.c=spheres[i];p.r=R;
        p.lo[0]=p.c[0]-R;p.hi[0]=p.c[0]+R;p.lo[1]=p.c[1]-R;p.hi[1]=p.c[1]+R;
        if(p.hi[0]<omh.x0 || p.lo[0]>omh.x1 || p.hi[1]<omh.y0 || p.lo[1]>omh.y1) continue;
        sphere_piece[i]=int(st.size());
        st.push_back(p);
    }
    for(auto& x:cyl) {
        Piece p;
        p.kind=1;p.c=x.a;p.r=R;
        V3 d=x.e-x.a;
        p.L=norm(d);p.d=(1/p.L)*d;
        double hz=dmath::hypot(d[0],d[1]);
        p.ux=d[0]/hz;p.uy=d[1]/hz;
        p.cb=hz/p.L;p.tb=d[2]/hz;
        if(instr::abs(p.d[2])>=.7) refuse("tracks: slanted motion too steep");
        for(int k=0;k<2;++k) {
            p.lo[k]=std::min(x.a[k],x.e[k])-R;p.hi[k]=std::max(x.a[k],x.e[k])+R;
        }
        if(p.hi[0]<omh.x0 || p.lo[0]>omh.x1 || p.hi[1]<omh.y0 || p.lo[1]>omh.y1) continue;
        for(int k=0;k<2;++k) {
            size_t i=size_t(sphere(k?x.e:x.a));
            if(i>=sphere_piece.size()) refuse("tracks: end sphere of a merged track is missing");
            p.end[k]=sphere_piece[i];
        }
        st.push_back(p);
    }
    {
        Piece p;
        p.kind=2;p.c={0,0,omh.ztop};
        st.push_back(p);
    }
    // Nothing may go through the floor.
    for(auto& p:st) if(p.kind!=2) {
        double low=p.kind==0?p.c[2]-R:std::min(p.c[2],p.c[2]+p.L*p.d[2])-R;
        if(low<=omh.zbot+tol) refuse("tracks: cutter cuts through the floor of the workpiece");
    }
    omh.hK=R/8;
    omh.grid();
    omh.traces();
    omh.circles();
    auto t1=std::chrono::steady_clock::now();
    if(check) std::fprintf(stderr,"tracks: %zu arcs in %.2f s\n",omh.arcs.size(),
                           std::chrono::duration<double>(t1-t0).count());

    // -------------------------------------------------------------- nodes
    auto& bg=omh.arcs;
    std::vector<Node> kn;
    std::unordered_map<long long,std::vector<int>> raster;
    const double ktol=1e-7*omh.l_size,kcell=1e-6*omh.l_size;
    double spread_amount=0;
    auto node=[&](P2 p,double z)->int {
        long long i=(long long)std::floor(p[0]/kcell),jj=(long long)std::floor(p[1]/kcell);
        for(long long a=-1;a<=1;++a) for(long long bb=-1;bb<=1;++bb) {
            auto it=raster.find((i+a)*1000003LL+(jj+bb));
            if(it==raster.end()) continue;
            for(int v:it->second) if(length(kn[size_t(v)].p-p)<ktol) {
                spread_amount=std::max(spread_amount,length(kn[size_t(v)].p-p));
                auto& K=kn[size_t(v)];
                K.p=(1./(K.n+1))*(double(K.n)*K.p+p);
                K.z=(K.n*K.z+z)/(K.n+1);
                ++K.n;
                return v;
            }
        }
        kn.push_back({p,z,1});
        raster[i*1000003LL+jj].push_back(int(kn.size())-1);
        return int(kn.size())-1;
    };
    auto height=[&](const Arc& g,P2 p){return st[size_t(g.left>=0?g.left:g.right)].h(p);};
    for(auto& g:bg) {
        g.va=node(g.p.front(),height(g,g.p.front()));
        g.vb=node(g.p.back(),height(g,g.p.back()));
    }
    // Corners and sides.
    const P2 angle[4]={{omh.x0,omh.y0},{omh.x1,omh.y0},{omh.x1,omh.y1},{omh.x0,omh.y1}};
    std::vector<int> k;
    auto minimum=[&](P2 q,double& z) {
        omh.candidates(q,q,k);
        int s2=omh.minimum(q,k,z);
        if(s2<0) refuse("tracks: no piece above a point of the box");
        return s2;
    };
    int hv[4];
    for(int i=0;i<4;++i) {double z; minimum(angle[i],z); hv[i]=node(angle[i],z);}
    const size_t firstSide=bg.size();
    for(int side=0;side<4;++side) {
        P2 A=angle[side],B=angle[(side+1)%4];
        P2 d=B-A;
        double l=length(d);
        std::vector<std::pair<double,int>> op{{0.,hv[side]},{l,hv[(side+1)%4]}};
        for(size_t v=0;v<kn.size();++v) {
            if(int(v)==hv[side] || int(v)==hv[(side+1)%4]) continue;
            double t=in2(kn[v].p-A,d)/l,dist=instr::abs(kr2(d,kn[v].p-A))/l;
            if(dist<1e-9*scale && t>0 && t<l) op.push_back({t,int(v)});
        }
        std::stable_sort(op.begin(),op.end());
        for(size_t i=0;i+1<op.size();++i) {
            P2 a=kn[size_t(op[i].second)].p,e=kn[size_t(op[i+1].second)].p;
            double z;
            int lab=minimum(.5*(a+e),z);
            for(int q=1;q<8;++q) {
                double zz;
                int l2=minimum(a+(q/8.)*(e-a),zz);
                if(l2!=lab && st[size_t(lab)].h(a+(q/8.)*(e-a))>zz+1e-9) refuse("tracks: envelope along a side incomplete");
            }
            Arc g;
            g.kind=2;g.P=lab;g.left=lab;g.right=-1;g.p={a,e};
            g.va=op[i].second;g.vb=op[i+1].second;
            bg.push_back(g);
        }
    }
    (void)firstSide;
    if(check) std::fprintf(stderr,"tracks: %zu nodes, spread %.3g\n",kn.size(),spread_amount);

    // -------------------------------------------------------------- planar graph
    const size_t E=bg.size();
    auto direction=[&](size_t h)->double {
        const Arc& g=bg[h/2];
        bool forward=h%2==0;
        P2 v=forward?g.p.front():g.p.back();
        P2 w=v;
        size_t n2=g.p.size();
        for(size_t i=1;i<n2;++i) {
            w=forward?g.p[i]:g.p[n2-1-i];
            if(length(w-v)>1e-6*omh.l_size) break;
        }
        return dmath::atan2(w[1]-v[1],w[0]-v[0]);
    };
    std::vector<std::vector<std::pair<double,size_t>>> out(kn.size());
    for(size_t h=0;h<2*E;++h) {
        const Arc& g=bg[h/2];
        int v=h%2==0?g.va:g.vb;
        out[size_t(v)].push_back({direction(h),h});
    }
    for(auto& u:out) std::stable_sort(u.begin(),u.end());
    auto end_node=[&](size_t h){const Arc& g=bg[h/2]; return h%2==0?g.vb:g.va;};
    auto left_label=[&](size_t h){const Arc& g=bg[h/2]; return h%2==0?g.left:g.right;};
    std::vector<size_t> next(2*E);
    for(size_t h=0;h<2*E;++h) {
        auto& u=out[size_t(end_node(h))];
        size_t t=h^1,pos=u.size();
        for(size_t i=0;i<u.size();++i) if(u[i].second==t) pos=i;
        if(pos==u.size()) refuse("tracks: graph not connected");
        next[h]=u[(pos+u.size()-1)%u.size()].second;
    }
    struct Cycle {std::vector<size_t> h; int label; double area; std::vector<P2> polygon;};
    std::vector<Cycle> cycles;
    std::vector<char> visited(2*E,0);
    for(size_t h0=0;h0<2*E;++h0) if(!visited[h0]) {
        Cycle cy;
        cy.label=left_label(h0);
        size_t h=h0;
        while(!visited[h]) {
            visited[h]=1;
            if(left_label(h)!=cy.label) {
                if(check) {
                    size_t x=h0;
                    for(int q=0;q<40;++q) {
                        const Arc& g=bg[x/2];
                        P2 a=x%2?g.p.back():g.p.front(),e=x%2?g.p.front():g.p.back();
                        std::fprintf(stderr,"  h%zu kind %d P %d Q %d left %d  (%.9f,%.9f)->(%.9f,%.9f) n=%zu kn %d->%d\n",x,g.kind,g.P,g.Q,
                                     left_label(x),a[0],a[1],e[0],e[1],g.p.size(),x%2?g.vb:g.va,x%2?g.va:g.vb);
                        if(x==h && q>0) break;
                        x=next[x];
                    }
                    auto show=[&](int v){
                        std::fprintf(stderr," node %d (%.9f,%.9f):",v,kn[size_t(v)].p[0],kn[size_t(v)].p[1]);
                        for(auto& [angle2,hh]:out[size_t(v)]) std::fprintf(stderr," [h%zu %.4f L%d]",hh,angle2,left_label(hh));
                        std::fprintf(stderr,"\n");
                    };
                    show(end_node(h^1));
                    show(end_node(h));
                }
                refuse("tracks: conflicting sides of a cell");
            }
            cy.h.push_back(h);
            const Arc& g=bg[h/2];
            if(h%2==0) for(size_t i=0;i+1<g.p.size();++i) cy.polygon.push_back(g.p[i]);
            else for(size_t i=g.p.size()-1;i>0;--i) cy.polygon.push_back(g.p[i]);
            h=next[h];
        }
        if(h!=h0) refuse("tracks: open cycle in the graph");
        double a=0;
        for(size_t i=0;i<cy.polygon.size();++i) a+=kr2(cy.polygon[i],cy.polygon[(i+1)%cy.polygon.size()]);
        cy.area=a/2;
        cycles.push_back(std::move(cy));
    }
    // Holes to their face.
    std::vector<int> outer;
    std::vector<std::vector<size_t>> holes(cycles.size());
    auto inner=[&](const std::vector<P2>& pg,P2 q) {
        bool in=false;
        for(size_t i=0,j2=pg.size()-1;i<pg.size();j2=i++)
            if((pg[i][1]>q[1])!=(pg[j2][1]>q[1]) &&
               q[0]<(pg[j2][0]-pg[i][0])*(q[1]-pg[i][1])/(pg[j2][1]-pg[i][1])+pg[i][0]) in=!in;
        return in;
    };
    for(size_t i=0;i<cycles.size();++i) {
        auto& cy=cycles[i];
        if(cy.label<0) continue;
        if(cy.area>0) continue;
        size_t best=cycles.size();
        for(size_t j2=0;j2<cycles.size();++j2) {
            auto& o2=cycles[j2];
            if(o2.label!=cy.label || !(o2.area>0)) continue;
            if(!inner(o2.polygon,cy.polygon.front())) continue;
            if(best==cycles.size() || o2.area<cycles[best].area) best=j2;
        }
        if(best==cycles.size()) refuse("tracks: hole without a surrounding face");
        holes[best].push_back(i);
    }

    // -------------------------------------------------------------- curves
    auto point3=[&](int v){return V3{kn[size_t(v)].p[0],kn[size_t(v)].p[1],kn[size_t(v)].z};};
    std::vector<std::vector<Curve>> parts(E);
    for(size_t i=0;i<E;++i) {
        Arc& g=bg[i];
        auto& uitk=parts[i];
        if(g.kind==2) {
            const Piece S=st[size_t(g.P)];
            P2 a=kn[size_t(g.va)].p,e=kn[size_t(g.vb)].p;
            uitk.push_back([S,a,e](double t){P2 q=a+t*(e-a); return S.point(q);});
            continue;
        }
        if(g.kind==1) {
            const Piece& L=st[size_t(g.P)];
            V3 w3{-L.uy,L.ux,0},m3=cross(w3,L.d);
            V3 C=L.c+(g.end*L.L)*L.d;
            auto angle2=[&](int v){V3 q=point3(v)-C; return dmath::atan2(dot(q,w3),dot(q,m3));};
            double a=angle2(g.va),e=angle2(g.vb),r=L.r;
            uitk.push_back([=](double t){double p=a+t*(e-a); return C+(r*dmath::cos(p))*m3+(r*dmath::sin(p))*w3;});
            continue;
        }
        // Intersection curve: divide into pieces that are a graph over their chord.
        std::vector<P2> p=g.p;
        p.front()=kn[size_t(g.va)].p;
        p.back()=kn[size_t(g.vb)].p;
        const Piece A=st[size_t(g.P)];
        const Piece B=st[size_t(g.Q)];
        // Drop points closer than 1e-6 to each other (end points stay).
        {
            std::vector<P2> q{p.front()};
            for(size_t k2=1;k2+1<p.size();++k2) if(length(p[k2]-q.back())>1e-6*omh.l_size && length(p[k2]-p.back())>1e-6*omh.l_size) q.push_back(p[k2]);
            q.push_back(p.back());
            p.swap(q);
        }
        size_t i0=0;
        while(i0+1<p.size()) {
            size_t j2=i0+1;
            for(size_t k2=i0+2;k2<p.size();++k2) {
                P2 d=p[k2]-p[i0];
                double l=length(d);
                if(l>std::min(omh.l_size,.3*R)) break;
                bool ok=true;
                for(size_t q=i0;q<k2 && ok;++q) {
                    P2 s2=p[q+1]-p[q];
                    double ls=length(s2);
                    if(ls>0 && in2(s2,d)<dmath::cos(25*PI/180)*ls*l) ok=false;
                }
                if(!ok) break;
                j2=k2;
            }
            P2 a=p[i0],e=p[j2],d=e-a;
            double l=length(d),dev=0;
            for(size_t q=i0+1;q<j2;++q) dev=std::max(dev,instr::abs(kr2(d,p[q]-a))/l);
            double w=2*dev+.02*l+1e-9;
            P2 nrm{-d[1]/l,d[0]/l};
            uitk.push_back([A,B,a,d,nrm,w](double t) {
                auto F=[&](P2 q){return A.h(q)-B.h(q);};
                P2 u;
                if(!project(F,a+t*d,nrm,w,u)) refuse("tracks: edge of a cell cannot be followed");
                return A.point(u);
            });
            i0=j2;
        }
    }
    auto loop=[&](const std::vector<size_t>& hs) {
        Loop l;
        for(size_t h:hs) {
            auto& d=parts[h/2];
            if(h%2==0) for(auto& f:d) l.push_back(f);
            else for(auto it=d.rbegin();it!=d.rend();++it) l.push_back(around(*it));
        }
        return l;
    };
    // -------------------------------------------------------------- faces
    size_t top_faces=0;
    for(size_t i=0;i<cycles.size();++i) {
        auto& cy=cycles[i];
        if(cy.label<0 || !(cy.area>0)) continue;
        std::vector<Loop> hole;
        for(size_t g2:holes[i]) hole.push_back(loop(cycles[g2].h));
        const Piece& S=st[size_t(cy.label)];
        if(S.kind==2) s.face(loop(cy.h),hole);
        else if(S.kind==0) s.trim({"sphere",S.c,{1,0,0},S.r,0},false,loop(cy.h),hole);
        else s.trim(cylinder(S.c,S.d,S.r),false,loop(cy.h),hole);
        ++top_faces;
    }
    // Sides: lower edge, vertically up, upper chain back, vertically down.
    auto lower=[&](int i){return V3{angle[i][0],angle[i][1],omh.zbot};};
    for(int side=0;side<4;++side) {
        int A=side,B=(side+1)%4;
        Loop l{line(lower(A),lower(B)),line(lower(B),point3(hv[B]))};
        // Upper chain from B to A: the side arcs reversed.
        std::vector<size_t> chain;
        for(size_t e2=firstSide;e2<E;++e2) {
            P2 d=angle[B]-angle[A];
            P2 a=kn[size_t(bg[e2].va)].p,e=kn[size_t(bg[e2].vb)].p;
            double l2=length(d);
            if(instr::abs(kr2(d,a-angle[A]))/l2<1e-9*scale && instr::abs(kr2(d,e-angle[A]))/l2<1e-9*scale &&
               in2(e-a,d)>0) chain.push_back(e2);
        }
        std::stable_sort(chain.begin(),chain.end(),[&](size_t x,size_t y) {
            return in2(kn[size_t(bg[x].va)].p-angle[A],angle[B]-angle[A])>in2(kn[size_t(bg[y].va)].p-angle[A],angle[B]-angle[A]);
        });
        for(size_t e2:chain) for(auto it=parts[e2].rbegin();it!=parts[e2].rend();++it) l.push_back(around(*it));
        l.push_back(line(point3(hv[A]),lower(A)));
        s.face(l);
    }
    s.face({line(lower(0),lower(3)),line(lower(3),lower(2)),line(lower(2),lower(1)),line(lower(1),lower(0))});
    if(check) std::fprintf(stderr,"tracks: %zu upper faces, %zu faces, %zu edges in %.2f s\n",top_faces,
                           s.faces.size(),s.edges.size(),
                           std::chrono::duration<double>(std::chrono::steady_clock::now()-t0).count());
}
}
