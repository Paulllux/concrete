// Own surface for a face at a swallowtail.
//
// The surface of a free face from the boundary is the patch over the bounding rectangle of its loops, with margin. At
// a swallowtail that rectangle also contains the other branch of the double curve and the fold of the patch, which runs
// 1e-5 in the parameters along the branch (in space 1e-9 from the edge of regression). A measuring tool that projects
// the edges back onto the surface then finds, at a point of such an edge, more than one place within its tolerance
// (the other branch, the fold).
//
// Such a face gets in the STEP the patch over its own region as surface: a Coons map of the unit square onto the
// region in the parameters of the old surface, with the boundary of the face as boundary of the square. The surface
// then contains nothing outside the face; the edges (in space) stay the same. Mesh and measurement use the old
// surface. The four corners are the four sharpest corners of the loop; every side is a chain of edges, with the
// transitions at multiples of a power of one half (the B-spline gets a knot there: sweep_wall halves, the measurement
// divides in four). Only if the map keeps its sense everywhere (Jacobian positive on a dense grid) and stays inside
// the old surface; otherwise the face stays as it was.
#include "core/threads.h"
#include "sweep/sweep_body.h"
#include <algorithm>
#include <cstdlib>
#include <exception>
#include <iostream>
#include <memory>
#include "core/libm.h"
#include "core/instr.h"

namespace wkern::body_sweep {
bool edge_split(Shell&,int,double,int);   // sweep/dovetail_tips.cpp
double closest_place(const Curve&,V3);      // sweep/dovetail_tips.cpp
namespace {
bool trace() {static bool s=std::getenv("WKERN_TRIM_TRACE")!=nullptr; return s;}

struct LocalEdge {int id;std::function<V2(double)> uv;};
std::vector<LocalEdge> edges(const Face& v,size_t l) {
    std::vector<LocalEdge> r;
    for(size_t k=0;k<v.uv[l].size();++k) {
        int p=v.uv_edge[l][k];
        r.push_back({p<0?0:v.loops[l][p],v.uv[l][k]});
    }
    return r;
}
void set(Face& v,size_t l,const std::vector<LocalEdge>& r) {
    v.loops[l].clear();v.uv[l].clear();v.uv_edge[l].clear();
    for(auto& x:r) {
        v.uv[l].push_back(x.uv);
        if(x.id) {v.uv_edge[l].push_back(int(v.loops[l].size()));v.loops[l].push_back(x.id);}
        else v.uv_edge[l].push_back(-1);
    }
}
double kr(V2 a,V2 b) {return a[0]*b[1]-a[1]*b[0];}
V2 min(V2 a,V2 b) {return {a[0]-b[0],a[1]-b[1]};}
double length(V2 a) {return dmath::hypot(a[0],a[1]);}

// A side of the square: a chain of edges, each on [b[j], b[j+1]] of [0,1].
struct Side {
    std::vector<std::function<V2(double)>> piece;
    std::vector<double> b;
    V2 operator()(double t) const {
        t=std::clamp(t,0.,1.);
        size_t j=0;
        while(j+2<b.size() && t>b[j+1]) ++j;
        return piece[j]((t-b[j])/(b[j+1]-b[j]));
    }
};

// Transitions on a grid of 1/64 (the B-spline gets a knot there: sweep_wall halves), as close as possible to the
// requested places (ascending in (0,1), one per transition).
bool dyadic(const std::vector<double>& target,std::vector<double>& b) {
    constexpr double n=64;
    const size_t m=target.size()+1;
    if(double(m)>n) return false;
    b.assign(m+1,0.);
    b[m]=1;
    for(size_t j=1;j<m;++j) {
        double x=std::round(target[j-1]*n)/n;
        // at least one step after the previous one, and room for the rest
        x=std::max(x,b[j-1]+1/n);
        x=std::min(x,1-double(m-j)/n);
        if(!(x>b[j-1])) return false;
        b[j]=x;
    }
    return true;
}

// Coons map of the square onto the region within four sides (chains of curves): lower (P0 -> P1, x), right (P1 -> P2,
// y), upper (P2 -> P3, in the running direction from right to left), left (P3 -> P0, from top to bottom).
using Sides=std::array<Side,4>;
// From the places on the four sides at x and y and the four corners.
V2 coons(V2 o,V2 r,V2 b,V2 l,const std::array<V2,4>& P,double x,double y) {
    V2 p;
    for(int k=0;k<2;++k)
        p[k]=(1-y)*o[k]+y*b[k]+(1-x)*l[k]+x*r[k]
            -((1-x)*(1-y)*P[0][k]+x*(1-y)*P[1][k]+x*y*P[2][k]+(1-x)*y*P[3][k]);
    return p;
}
std::array<V2,4> corners(const Sides& z) {return {z[0](0),z[1](0),z[2](0),z[3](0)};}
V2 coons(const Sides& z,double x,double y) {return coons(z[0](x),z[1](y),z[2](1-x),z[3](1-y),corners(z),x,y);}
// Check of the map on a grid of N x N cells: inside the old surface and in every cell both triangles with the sense of
// the loop. Gives the smallest sine of the angle between the derivatives (in the parameters), or -1.
double check(const Sides& z,int N,double sense) {
    std::vector<V2> p((N+1)*(N+1)),right(N+1),left(N+1);
    const auto P=corners(z);
    for(int i=0;i<=N;++i) {
        const double x=double(i)/N;
        const V2 lower=z[0](x),upper=z[2](1-x);
        for(int j=0;j<=N;++j) {
            const double y=double(j)/N;
            if(!i) {right[j]=z[1](y);left[j]=z[3](1-y);}
            V2 q=coons(lower,right[j],upper,left[j],P,x,y);
            if(!(q[0]>=-1e-9 && q[0]<=1+1e-9 && q[1]>=-1e-9 && q[1]<=1+1e-9)) return -1;
            p[i*(N+1)+j]=q;
        }
    }
    double smallest=1;
    for(int i=0;i<N;++i) for(int j=0;j<N;++j) {
        const V2 a=p[i*(N+1)+j],b=p[(i+1)*(N+1)+j],c=p[(i+1)*(N+1)+j+1],d=p[i*(N+1)+j+1];
        const double t1=sense*kr(min(b,a),min(c,a)),t2=sense*kr(min(c,a),min(d,a));
        if(!(t1>0) || !(t2>0)) return -1;
        const V2 ps=min(b,a),pr=min(d,a);
        const double l=length(ps)*length(pr);
        if(l>0) smallest=std::min(smallest,sense*kr(ps,pr)/l);
    }
    return smallest;
}

using UV=std::function<V2(double)>;
using Afb=std::function<V2(double,double)>;
// The best Coons map of the square onto the region within the loop (edges as curves in the parameters of the surface,
// in the running direction), or empty.
Afb find(const std::vector<UV>& loop,int& choices_from) {
    struct R_ {UV uv;};
    std::vector<R_> row;
    for(auto& f:loop) row.push_back({f});
    const size_t n=row.size();
    choices_from=0;
    if(n<4) return {};
    // the edges as polygons in the parameters (for finding the corners)
    constexpr int M=64;
    std::vector<std::vector<V2>> many(n);
    std::vector<double> long_len(n,0);
    for(size_t k=0;k<n;++k) {
        for(int i=0;i<=M;++i) many[k].push_back(row[k].uv(double(i)/M));
        for(int i=0;i<M;++i) long_len[k]+=length(min(many[k][i+1],many[k][i]));
    }
    double area=0;
    for(auto& q:many) for(int i=0;i<M;++i) area+=kr(q[i],q[i+1]);
    if(!(instr::abs(area)>0)) return {};
    const double sense=area>0?1:-1;
    // turning angle at every vertex (start of edge k)
    auto touch=[](const std::function<V2(double)>& f,bool end) {
        for(double h:{1./64,1./256,1./1024}) {
            V2 d=end?min(f(1),f(1-h)):min(f(h),f(0));
            if(length(d)>0) return d;
        }
        return V2{0,0};
    };
    std::vector<size_t> cand;
    for(size_t k=0;k<n;++k) {
        V2 a=touch(row[(k+n-1)%n].uv,true),b=touch(row[k].uv,false);
        if(dmath::atan2(sense*kr(a,b),a[0]*b[0]+a[1]*b[1])>15*PI/180) cand.push_back(k);
    }
    if(cand.size()<4 || cand.size()>14) return {};
    // The sides for a choice of four corners (running direction). The transitions of a side lie at the ratios of the
    // lengths, or (variants 1-4) where its vertices are closest to the opposite side: then the rungs of the Coons map
    // are transverse in a strongly curved strip too (a face around the tongue of a swallowtail).
    auto targets=[&](const std::array<size_t,4>& angle,int i) {
        std::vector<double> d,l;
        double until=0;
        for(size_t k=angle[i];k!=angle[(i+1)%4];k=(k+1)%n) {l.push_back(long_len[k]);until+=long_len[k];}
        double sum=0;
        for(size_t j=0;j+1<l.size();++j) {sum+=l[j];d.push_back(sum/std::max(until,1e-300));}
        return d;
    };
    auto sides=[&](const std::array<size_t,4>& angle,int variant,auto piece,Sides& z) {
        std::array<std::vector<double>,4> d;
        for(int i=0;i<4;++i) d[i]=targets(angle,i);
        for(int i=0;i<4;++i) {
            z[i].piece.clear();
            for(size_t k=angle[i];k!=angle[(i+1)%4];k=(k+1)%n) z[i].piece.push_back(piece(k));
        }
        if(variant) {
            const int i=variant-1,o=(i+2)%4;   // side i follows the opposite side o
            if(d[i].empty()) return false;
            Side zo;
            zo.piece=z[o].piece;
            if(!dyadic(d[o],zo.b)) return false;
            constexpr int K=256;
            std::vector<V2> pt(K+1);
            for(int j=0;j<=K;++j) pt[j]=zo(double(j)/K);
            std::vector<double> nd;
            size_t k=angle[i];
            for(size_t j=0;j<d[i].size();++j) {
                k=(k+1)%n;
                const V2 q=many[k][0];
                int best=0;
                double bd=1e300;
                for(int t=0;t<=K;++t) {double e=length(min(pt[t],q));if(e<bd) {bd=e;best=t;}}
                const double x=1-double(best)/K;   // the opposite side runs the other way
                if(!(x>0 && x<1) || (!nd.empty() && !(x>nd.back()))) return false;
                nd.push_back(x);
            }
            d[i]=nd;
        }
        for(int i=0;i<4;++i) if(!dyadic(d[i],z[i].b)) return false;
        return true;
    };
    auto fast=[&](size_t k) {
        const std::vector<V2>* q=&many[k];
        return std::function<V2(double)>([q,M](double t) {
            double x=std::clamp(t,0.,1.)*M;
            int i=std::min(int(x),M-1);
            x-=i;
            return V2{(*q)[i][0]+x*((*q)[i+1][0]-(*q)[i][0]),(*q)[i][1]+x*((*q)[i+1][1]-(*q)[i][1])};
        });
    };
    // all choices of four corners and variants, the best (largest smallest sine) first
    struct Choice {double q;std::array<size_t,4> angle;int variant;};
    std::vector<Choice> choices;
    const size_t m=cand.size();
    for(size_t a=0;a<m;++a) for(size_t b=a+1;b<m;++b) for(size_t c=b+1;c<m;++c) for(size_t d=c+1;d<m;++d)
    for(int variant=0;variant<5;++variant) {
        std::array<size_t,4> angle{cand[a],cand[b],cand[c],cand[d]};
        Sides z;
        if(!sides(angle,variant,fast,z)) continue;
        double q=check(z,48,sense);
        if(q>1e-3) choices.push_back({q,angle,variant});
    }
    std::stable_sort(choices.begin(),choices.end(),[](auto& x,auto& y){return x.q>y.q;});
    choices_from=int(choices.size());
    for(size_t i=0;i<choices.size() && i<3;++i) {
        auto Z=std::make_shared<Sides>();
        if(!sides(choices[i].angle,choices[i].variant,[&](size_t k){return row[k].uv;},*Z)) continue;
        if(check(*Z,96,sense)>0) return [Z](double x,double y){return coons(*Z,x,y);};
    }
    return {};
}

// The Coons map for a face; an error waits until the map is asked for.
struct Map {Afb psi;int choices=0;bool tried=false;std::exception_ptr error;};
Map map_of(const Face& v) {
    Map m;
    if(!v.f || v.uv.size()!=1 || v.pinch) return m;
    m.tried=true;
    std::vector<UV> loop;
    for(auto& r:edges(v,0)) loop.push_back(r.uv);
    try {m.psi=find(loop,m.choices);}
    catch(...) {m.error=std::current_exception();}
    return m;
}
bool own(Shell& s,size_t fi,const Map& m) {
    if(m.error) std::rethrow_exception(m.error);
    if(!m.psi) {
        if(trace() && m.tried) std::cerr<<"own surface face "<<fi<<": no Coons map ("<<m.choices<<" choices)\n";
        return false;
    }
    Face& v=s.faces[fi];
    const Afb psi=m.psi;
    const Field f=v.f;
    v.own=[f,psi](double x,double y){V2 p=psi(x,y);return f(std::clamp(p[0],0.,1.),std::clamp(p[1],0.,1.));};
    v.rule_check=false;
    if(trace()) std::cerr<<"own surface face "<<fi<<"\n";
    return true;
}

// A face around the tongue of a swallowtail can have a narrow neck (the double curve comes to 3e-3 from a side of the
// patch): then the rungs of no Coons map are transverse. The face is split there along the shortest chord between two
// parts of the loop that lie far apart along it (a straight line in the parameters), if both parts have a Coons map.
bool neck(Shell& s,size_t fi) {
    if(!s.faces[fi].f || s.faces[fi].uv.size()!=1 || s.faces[fi].pinch) return false;
    auto row=edges(s.faces[fi],0);
    const size_t n=row.size();
    constexpr int M=64;
    struct Sample {size_t k;double t;V2 p;double s;};
    std::vector<Sample> m;
    double until=0;
    for(size_t k=0;k<n;++k) for(int i=0;i<M;++i) {
        V2 p=row[k].uv(double(i)/M);
        if(!m.empty()) until+=length(min(p,m.back().p));
        m.push_back({k,double(i)/M,p,until});
    }
    until+=length(min(m.front().p,m.back().p));
    auto inner=[&](V2 q) {
        bool in=false;
        for(size_t i=0,j=m.size()-1;i<m.size();j=i++) {
            const V2 a=m[i].p,b=m[j].p;
            if(((a[1]>q[1])!=(b[1]>q[1])) && q[0]<(b[0]-a[0])*(q[1]-a[1])/(b[1]-a[1])+a[0]) in=!in;
        }
        return in;
    };
    // the chord with the smallest ratio length / distance along the loop
    double best=1e300;
    size_t ba=0,bb=0;
    for(size_t i=0;i<m.size();++i) for(size_t j=i+1;j<m.size();++j) {
        const double along=std::min(m[j].s-m[i].s,until-(m[j].s-m[i].s));
        const double d=length(min(m[i].p,m[j].p));
        if(!(along>.1*until) || !(d<best*along)) continue;
        bool good=true;
        for(int k=1;k<8 && good;++k) {
            const double t=k/8.;
            good=inner({m[i].p[0]+t*(m[j].p[0]-m[i].p[0]),m[i].p[1]+t*(m[j].p[1]-m[i].p[1])});
        }
        if(!good) continue;
        best=d/along;ba=i;bb=j;
    }
    if(!(best<.05)) return false;
    // refine along both edges (alternately the closest point)
    size_t ka=m[ba].k,kb=m[bb].k;
    double ta=m[ba].t,tb=m[bb].t;
    auto is_closed=[](const UV& f,V2 q,double a,double b) {
        for(int i=0;i<60;++i) {
            double x1=(2*a+b)/3,x2=(a+2*b)/3;
            if(length(min(f(x1),q))<length(min(f(x2),q))) b=x2; else a=x1;
        }
        return (a+b)/2;
    };
    for(int it=0;it<8;++it) {
        ta=is_closed(row[ka].uv,row[kb].uv(tb),std::max(0.,ta-1./M),std::min(1.,ta+1./M));
        tb=is_closed(row[kb].uv,row[ka].uv(ta),std::max(0.,tb-1./M),std::min(1.,tb+1./M));
    }
    // an end near a vertex becomes that vertex
    auto angle=[](size_t& k,double& t,size_t n_) {if(t<1e-3) t=0; else if(t>1-1e-3) {t=0;k=(k+1)%n_;}};
    angle(ka,ta,n);angle(kb,tb,n);
    if(ka==kb || (ka>kb)) {
        if(ka==kb) return false;
        std::swap(ka,kb);std::swap(ta,tb);
    }
    const V2 pa=row[ka].uv(ta),pb=row[kb].uv(tb);
    // the two loops in the parameters: A from pa along the loop to pb, then the chord back; B the rest
    auto piece=[](const UV& f,double a,double b){return UV([f,a,b](double t){return f(a+t*(b-a));});};
    auto chord=[](V2 a,V2 b){return UV([a,b](double t){return V2{a[0]+t*(b[0]-a[0]),a[1]+t*(b[1]-a[1])};});};
    std::vector<UV> A,B;
    if(ta>0) A.push_back(piece(row[ka].uv,ta,1)); else A.push_back(row[ka].uv);
    for(size_t k=ka+1;k<kb;++k) A.push_back(row[k].uv);
    if(tb>0) A.push_back(piece(row[kb].uv,0,tb));
    A.push_back(chord(pb,pa));
    if(tb>0) B.push_back(piece(row[kb].uv,tb,1)); else B.push_back(row[kb].uv);
    for(size_t k=(kb+1)%n;k!=ka;k=(k+1)%n) B.push_back(row[k].uv);
    if(ta>0) B.push_back(piece(row[ka].uv,0,ta));
    B.push_back(chord(pa,pb));
    int ka_=0,kb_=0;
    if(!find(A,ka_) || !find(B,kb_)) {
        if(trace()) std::cerr<<"neck face "<<fi<<": parts without a Coons map\n";
        return false;
    }
    // split: points (existing vertex or a new point on the edge), chord as new edge
    const Field g=s.faces[fi].f;
    auto point=[&](size_t k,double t)->int {
        const int id=row[k].id;
        if(!id) return -1;
        const auto& e=s.edges[instr::abs(id)-1];
        if(t==0) return id>0?e.a:e.b;
        const V2 q=row[k].uv(t);
        const V3 x=g(q[0],q[1]);
        const double tr=closest_place(e.f,x);
        if(!(norm(e.f(tr)-x)<1e-9*std::max(1.,norm(x)))) return -1;
        s.points.push_back(e.f(tr));
        const int iq=int(s.points.size())-1;
        if(!edge_split(s,instr::abs(id)-1,tr,iq)) {s.points.pop_back();return -1;}
        return iq;
    };
    // first check that both end points can be made (no collapsed edge)
    if(!row[ka].id || !row[kb].id) return false;
    const int ia=point(ka,ta);
    if(ia<0) return false;
    const int ib=point(kb,tb);
    if(ib<0) refuse("neck: second end of the chord not on its edge");
    {
        const V3 xa=s.points[ia],xb=s.points[ib],ga=g(pa[0],pa[1]),gb=g(pb[0],pb[1]);
        s.edges.push_back({ia,ib,[g,pa,pb,xa,xb,ga,gb](double t) {
            V2 q{pa[0]+t*(pb[0]-pa[0]),pa[1]+t*(pb[1]-pa[1])};
            return g(q[0],q[1])+(1-t)*(xa-ga)+t*(xb-gb);
        }});
    }
    const int ic=int(s.edges.size());
    // the loop after splitting: find the edges that end in ia and ib
    auto r2=edges(s.faces[fi],0);
    const size_t n2=r2.size();
    auto end=[&](const LocalEdge& r)->int {
        if(!r.id) return -1;
        const auto& e=s.edges[instr::abs(r.id)-1];
        return r.id>0?e.b:e.a;
    };
    size_t ea=n2,eb=n2;
    for(size_t k=0;k<n2;++k) {if(end(r2[k])==ia) ea=k; if(end(r2[k])==ib) eb=k;}
    if(ea==n2 || eb==n2) refuse("neck: loop not found again after splitting");
    std::vector<LocalEdge> la,lb;
    for(size_t k=(ea+1)%n2;;k=(k+1)%n2) {la.push_back(r2[k]);if(k==eb) break;}
    la.push_back({-ic,chord(pb,pa)});
    for(size_t k=(eb+1)%n2;;k=(k+1)%n2) {lb.push_back(r2[k]);if(k==ea) break;}
    lb.push_back({ic,chord(pa,pb)});
    Face copy=s.faces[fi];
    set(s.faces[fi],0,la);
    set(copy,0,lb);
    s.faces.push_back(std::move(copy));
    if(trace()) std::cerr<<"neck face "<<fi<<": split into "<<fi<<" and "<<s.faces.size()-1<<", chord "<<norm(s.points[ia]-s.points[ib])<<"\n";
    return true;
}
}

// Every free face with a swallowtail (Face::apex) or a fold in the surface (Face::fold) from first on gets a surface of
// its own where possible.
int own_surfaces(Shell& s,size_t first) {
    std::vector<size_t> face;
    for(size_t fi=first;fi<s.faces.size();++fi)
        if((!s.faces[fi].apex.empty() || s.faces[fi].fold) && !s.faces[fi].uv.empty()) face.push_back(fi);
    // A map depends on the loops of its face alone. Look for all of them together; a neck changes the loops of other
    // faces too, so after the first one they are looked for one by one.
    std::vector<Map> map(face.size());
    threads::for_all(face.size(),[&](size_t i){map[i]=map_of(s.faces[face[i]]);});
    int n=0;
    bool split=false;
    for(size_t i=0;i<face.size();++i) {
        const size_t fi=face[i];
        if(own(s,fi,split?map_of(s.faces[fi]):map[i])) {++n;continue;}
        if(s.faces[fi].apex.empty()) continue;
        const size_t created=s.faces.size();
        if(!neck(s,fi)) continue;
        split=true;
        if(own(s,fi,map_of(s.faces[fi])) && own(s,created,map_of(s.faces[created]))) n+=2;
    }
    return n;
}
}
