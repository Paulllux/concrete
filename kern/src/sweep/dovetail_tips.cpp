// Thin tips of a swallowtail as a face of their own.
//
// Where a swallowtail is very thin (the branch of the double curve lies almost on the fold of the patch), the face runs
// out in a tip: a side of the patch arrives at a vertex V and the short branch of the double curve returns there,
// along that same side, to the coincidence point S. The tip is narrow (its width a small fraction of its length) and
// lies in the compressed region near the fold: in the parameters of the patch it is an ordinary small triangle, in
// space almost a line. A measuring tool that projects the edges back onto the surface cannot resolve the direction
// across the tip there.
//
// The face is split along a short cut from S to the point Q of the long side that is closest to S (in the parameters
// of the patch the short branch shifted to Q). The main face keeps the patch as surface; the tip gets a Coons surface
// between its three edges (pole in V). The deviation of that surface from the patch is measured over the tip and must
// be below the fit bound of the surfaces; otherwise the face stays as it was.
#include "sweep/sweep_body.h"
#include <algorithm>
#include <cstdlib>
#include <iostream>
#include <memory>
#include "core/libm.h"
#include "core/instr.h"

namespace wkern::body_sweep {
namespace {
bool trace() {static bool s=std::getenv("WKERN_TRIM_TRACE")!=nullptr; return s;}

Curve directed(const Shell& s,int id) {
    Curve f=s.edges[instr::abs(id)-1].f;
    if(id>0) return f;
    return [f](double t){return f(1-t);};
}
double length(const Curve& f,int n=256) {
    double l=0;
    V3 p=f(0);
    for(int i=1;i<=n;++i) {V3 q=f(double(i)/n);l+=norm(q-p);p=q;}
    return l;
}
// Closest point of f to x on [a,b]: coarse grid, repeatedly refined around the best sample.
double closest(const Curve& f,V3 x,double a,double b) {
    for(int rounded=0;rounded<6;++rounded) {
        const int n=64;
        int best=0;
        double d=1e300;
        for(int i=0;i<=n;++i) {
            double t=a+(b-a)*i/n,e=norm(f(t)-x);
            if(e<d) {d=e;best=i;}
        }
        double h=(b-a)/n;
        double after=std::max(a,a+h*(best-1)),nb=std::min(b,a+h*(best+1));
        a=after;b=nb;
    }
    for(int i=0;i<80;++i) {
        double x1=(2*a+b)/3,x2=(a+2*b)/3;
        if(norm(f(x1)-x)<norm(f(x2)-x)) b=x2; else a=x1;
    }
    return (a+b)/2;
}
// Smooth monotone function on [0,1] through its values at the Chebyshev-Lobatto points (barycentric formula), with the
// inverse by bisection.
struct Cheb {
    static constexpr int n=17;
    double w[n]{};
    static double node(int k) {return .5*(1-dmath::cos(PI*k/(n-1)));}
    double f(double x) const {
        double numerator=0,denominator=0;
        for(int k=0;k<n;++k) {
            double d=x-node(k);
            if(d==0) return w[k];
            double g=(k%2?-1.:1.)*((k==0 || k==n-1)?.5:1.)/d;
            numerator+=g*w[k];denominator+=g;
        }
        return numerator/denominator;
    }
    double inv(double y) const {
        if(y<=0) return 0;
        if(y>=1) return 1;
        double a=0,b=1;
        for(int i=0;i<64;++i) {double m=(a+b)/2; if(f(m)<y) a=m; else b=m;}
        return (a+b)/2;
    }
    bool monotone() const {
        double v=f(0);
        for(int i=1;i<=1024;++i) {double x=f(i/1024.); if(!(x>v)) return false; v=x;}
        return true;
    }
};

// Loops of a free face as a row of sides: edge (0 = collapsed) with its parameter curve.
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
std::function<V2(double)> part(std::function<V2(double)> f,double a,double b) {
    return [f,a,b](double t){return f(a+t*(b-a));};
}

// Split edge r (index) at Q at its parameter tr: r becomes a->Q, a new edge Q->b. Every face that uses r gets both
// parts; in a free face the parameter curve is split where its image is closest to Q.
bool split(Shell& s,int r,double tr,int q) {
    // first check: every use in a face with loops must be a free face
    for(auto& v:s.faces) for(auto& l:v.loops) for(int k:l) if(instr::abs(k)==r+1 && v.uv.empty() && v.f) return false;
    Curve f=s.edges[r].f;
    const int b=s.edges[r].b;
    s.edges[r].f=[f,tr](double t){return f(t*tr);};
    s.edges[r].b=q;
    std::vector<double> before,after;
    for(double t:s.edges[r].kinks) if(t<tr) before.push_back(t/tr); else if(t>tr) after.push_back((t-tr)/(1-tr));
    s.edges[r].kinks=std::move(before);
    s.edges.push_back({q,b,[f,tr](double t){return f(tr+t*(1-tr));},std::move(after)});
    const int created=int(s.edges.size());
    const V3 Q=s.points[q];
    for(auto& v:s.faces) for(size_t l=0;l<v.loops.size();++l) {
        bool touch=false;
        for(int k:v.loops[l]) touch|=instr::abs(k)==r+1;
        if(!touch) continue;
        if(v.uv.empty()) {
            std::vector<int> n;
            for(int k:v.loops[l]) {
                if(k==r+1) {n.push_back(r+1);n.push_back(created);}
                else if(k==-r-1) {n.push_back(-created);n.push_back(-r-1);}
                else n.push_back(k);
            }
            v.loops[l]=n;
            continue;
        }
        auto row=edges(v,l);
        std::vector<LocalEdge> n;
        for(auto& x:row) {
            if(instr::abs(x.id)!=r+1) {n.push_back(x);continue;}
            auto uv=x.uv;
            const Field g=v.f;
            Curve image=[g,uv](double t){V2 p=uv(t);return g(p[0],p[1]);};
            // in the running direction Q lies at tr (forward) or 1 - tr (back)
            double m=closest(image,Q,0,1);
            if(x.id>0) {n.push_back({r+1,part(uv,0,m)});n.push_back({created,part(uv,m,1)});}
            else {n.push_back({-created,part(uv,0,m)});n.push_back({-r-1,part(uv,m,1)});}
        }
        set(v,l,n);
    }
    return true;
}

// Try to split off the tip in face fi, loop l, at vertex V after edge k. Edge A arrives in V and edge B leaves. One of
// the two is short and runs from V back along the other (the long one) to S; Q is the point of the long edge closest
// to S.
bool apex(Shell& s,size_t fi,size_t l,size_t k,double scale) {
    const bool zeg=std::getenv("WKERN_TIP_TRACE")!=nullptr;
    auto row=edges(s.faces[fi],l);
    const size_t n=row.size();
    const LocalEdge ra=row[k],rb=row[(k+1)%n];
    if(!ra.id || !rb.id) return false;
    Curve A=directed(s,ra.id),B=directed(s,rb.id);
    const double La=length(A),Lb=length(B);
    const bool shortB=Lb<La;              // case 1: B short; case 2: A short
    const double Lk=std::min(La,Lb),Ll=std::max(La,Lb);
    if(!(Lk<.1*Ll) || !(Lk<1e-2*scale)) return false;
    // the long edge from V, the short one from V
    Curve long_len=shortB?Curve([A](double t){return A(1-t);}):B;
    Curve short_len=shortB?B:Curve([A](double t){return A(1-t);});
    const V3 V=short_len(0),S=short_len(1);
    // does the short edge return at V along the long one? (chord over a quarter of the short one)
    double h=closest([&](double t){return V3{norm(long_len(t)-V),0,0};},V3{.25*Lk,0,0},0,1);
    V3 dl=long_len(h)-V,dk=short_len(.25)-V;
    if(zeg) std::cerr<<"tip? face "<<fi<<" edge "<<k<<" short "<<Lk<<" cos "<<dot(dl,dk)/(norm(dl)*norm(dk))<<"\n";
    if(!(dot(dl,dk)>.995*norm(dl)*norm(dk))) return false;
    // Q: the point of the long edge closest to S
    const double hq=closest(long_len,S,0,1);
    const V3 Q=long_len(hq);
    const double wide=norm(Q-S);
    double widest=wide;
    for(int i=1;i<16;++i) {
        V3 x=short_len(i/16.);
        widest=std::max(widest,norm(long_len(closest(long_len,x,0,hq))-x));
    }
    if(zeg) std::cerr<<"  cut "<<wide<<" widest "<<widest<<" QV "<<norm(Q-V)<<"\n";
    if(!(widest<.1*Lk) || !(norm(Q-V)>.5*Lk)) return false;
    Face& v=s.faces[fi];
    const Field g=v.f;
    // Q and S in the parameters of the face
    const LocalEdge& rl=shortB?ra:rb;
    Curve imageL=[g,uv=rl.uv](double t){V2 p=uv(t);return g(p[0],p[1]);};
    const double mq=closest(imageL,Q,0,1);
    const V2 uq=rl.uv(mq),us=shortB?rb.uv(1):ra.uv(0),uV=rb.uv(0);
    const V3 q0=g(uq[0],uq[1]),s0=g(us[0],us[1]);
    if(zeg) std::cerr<<"  Q "<<norm(q0-Q)<<" S "<<norm(s0-S)<<"\n";
    if(!(norm(q0-Q)<1e-3*wide+1e-12) || !(norm(s0-S)<1e-3*wide+1e-12)) return false;
    // The cut from Q to S: in the parameters the straight line from uq to us, adjusted along the gradient until the
    // coordinate along the tip runs linearly (a level curve across the tip, short in space).
    const V3 axis=unit(V-.5*(Q+S));
    auto x=[g,axis,S](V2 p){return dot(g(p[0],p[1])-S,axis);};
    const double x0=x(uq),x1=x(us);
    auto uvC=[x,uq,us,x0,x1](double t) {
        V2 p{uq[0]+t*(us[0]-uq[0]),uq[1]+t*(us[1]-uq[1])};
        if(t<=0) return uq;
        if(t>=1) return us;
        const double target=x0+t*(x1-x0);
        for(int it=0;it<8;++it) {
            const double e=1e-7;
            double gu=(x({p[0]+e,p[1]})-x({p[0]-e,p[1]}))/(2*e),gv=(x({p[0],p[1]+e})-x({p[0],p[1]-e}))/(2*e);
            double n2=gu*gu+gv*gv;
            if(!(n2>0)) break;
            double r=(target-x(p))/n2;
            p={p[0]+r*gu,p[1]+r*gv};
        }
        return p;
    };
    Curve C=[g,uvC,Q,S,q0,s0](double t) {
        V2 p=uvC(t);
        return g(p[0],p[1])+(1-t)*(Q-q0)+t*(S-s0);
    };
    double out=0;
    for(int i=0;i<=64;++i) {double t=i/64.;out=std::max(out,norm(C(t)-(Q+t*(S-Q))));}
    if(zeg) std::cerr<<"  cut off the straight line "<<out<<"\n";
    if(!(out<2*wide+1e-12)) return false;
    // the cut does not cross the short edge in the parameters
    const LocalEdge& rk=shortB?rb:ra;
    auto kuv=[&](double t){return shortB?rk.uv(t):rk.uv(1-t);};   // from V to S
    for(int i=0;i<32;++i) for(int j=0;j<32;++j) {
        if(i==31 && j==31) continue;
        V2 a=uvC(i/32.),b=uvC((i+1)/32.),c=kuv(j/32.),d=kuv((j+1)/32.);
        auto flank=[](V2 p,V2 q,V2 r){return (q[0]-p[0])*(r[1]-p[1])-(q[1]-p[1])*(r[0]-p[0]);};
        if(flank(a,b,c)*flank(a,b,d)<0 && flank(c,d,a)*flank(c,d,b)<0) {
            if(zeg) std::cerr<<"  cut crosses the short edge ("<<i<<","<<j<<")\n";
            return false;
        }
    }
    // The tip keeps the patch as surface, in its own parameters: a Coons map of its triangle in the parameters of the
    // patch (s from V, a pole, to the cut; t = 1 along the arriving part, t = 0 along the leaving one). A rung (fixed
    // s) runs from the short edge to the long one, in the patch along the kernel direction of the fold: across the
    // tip. s is the parameter of the short edge; the long edge is matched at the same (scaled) place along the tip, so
    // that a rung is transverse to the tip.
    std::function<V2(double)> short_uv,long_uv;
    {
        auto ua=ra.uv,ub=rb.uv;
        const double m_=mq;
        if(shortB) {short_uv=ub;long_uv=[ua,m_](double r){return ua(1-r*(1-m_));};}
        else {short_uv=[ua](double r){return ua(1-r);};long_uv=[ub,m_](double r){return ub(r*m_);};}
    }
    const V3 along=unit(.5*(Q+S)-V);
    auto place=[g,along,V](const std::function<V2(double)>& u,double r){V2 p=u(r);return dot(g(p[0],p[1])-V,along);};
    const double Xk=place(short_uv,1),Xl=place(long_uv,1);
    {
        double vk=0,vl=0;
        for(int i=1;i<=256;++i) {
            double a=place(short_uv,i/256.),b=place(long_uv,i/256.);
            if(!(a>vk) || !(b>vl)) {if(zeg) std::cerr<<"  not monotone along the tip\n";return false;}
            vk=a;vl=b;
        }
    }
    auto sl=std::make_shared<Cheb>();
    for(int k=0;k<Cheb::n;++k) {
        const double target=place(short_uv,Cheb::node(k))*Xl/Xk;
        double a=0,b=1;
        for(int i=0;i<60;++i) {double m=(a+b)/2; if(place(long_uv,m)<target) a=m; else b=m;}
        sl->w[k]=k==0?0:k==Cheb::n-1?1:(a+b)/2;
    }
    if(!sl->monotone()) {if(zeg) std::cerr<<"  coupling along the tip not monotone\n";return false;}
    std::function<V2(double)> long_side=[long_uv,sl](double r){return long_uv(sl->f(r));};
    std::function<V2(double)> top=shortB?long_side:short_uv,floor=shortB?short_uv:long_side;
    std::function<V2(double)> slice=shortB?std::function<V2(double)>([uvC](double t){return uvC(1-t);}):std::function<V2(double)>(uvC);
    // A rung (fixed s) is the straight line in the parameters between the two edges (Coons, with the cut as fourth
    // side); through the coupling along the tip it is transverse to the tip.
    const V2 eT=top(1),eB=floor(1);
    auto uvP=[top,floor,slice,eT,eB](double s_,double t) {
        V2 a=top(s_),b=floor(s_),c=slice(t);
        return V2{t*a[0]+(1-t)*b[0]+s_*(c[0]-(t*eT[0]+(1-t)*eB[0])),
                  t*a[1]+(1-t)*b[1]+s_*(c[1]-(t*eT[1]+(1-t)*eB[1]))};
    };
    Field G=[g,uvP](double s_,double t){V2 p=uvP(s_,t);return g(p[0],p[1]);};
    // check: the rungs are transverse to the tip
    double skew=1;
    for(int i=1;i<8;++i) for(int j=0;j<=4;++j) {
        double s_=i/8.,t=j/4.,e=1e-6;
        V3 gs=G(s_+e,t)-G(s_-e,t),gt=G(s_,std::min(1.,t+e))-G(s_,std::max(0.,t-e));
        V3 kr=cross(gs,gt);
        skew=std::min(skew,dot(kr,kr)/(dot(gs,gs)*dot(gt,gt)));
    }
    // and the map of the parameters keeps the sense (the loop stays counter-clockwise)
    double sense=1e300;
    for(int i=1;i<8;++i) for(int j=1;j<8;++j) {
        double s_=i/8.,t=j/8.,e=1e-6;
        V2 a=uvP(s_+e,t),b=uvP(s_-e,t),c=uvP(s_,t+e),d=uvP(s_,t-e);
        sense=std::min(sense,(a[0]-b[0])*(c[1]-d[1])-(a[1]-b[1])*(c[0]-d[0]));
    }
    if(trace() || zeg) std::cerr<<"tip in face "<<fi<<": length "<<Lk<<" width "<<widest<<" cut "<<wide<<" sin^2 rungs "<<skew<<" sense "<<sense<<"\n";
    if(!(sense>0) || !(skew>1e-4)) return false;
    // split: the long edge at Q; the cut Q->S
    s.points.push_back(Q);
    const int iq=int(s.points.size())-1;
    const int il=instr::abs(rl.id)-1;
    const double hl=shortB?1-hq:hq;                     // Q on the long edge in the running direction
    const double tr=rl.id>0?hl:1-hl;
    if(!split(s,il,tr,iq)) {s.points.pop_back();return false;}
    const int created=int(s.edges.size());
    int is;
    {
        const auto& ek=s.edges[instr::abs(rk.id)-1];
        is=shortB?(rk.id>0?ek.b:ek.a):(rk.id>0?ek.a:ek.b);
    }
    s.edges.push_back({iq,is,C});
    const int ic=int(s.edges.size());
    // the piece of the long edge on the side of V, in the running direction of the face
    int partV;
    if(shortB) partV=rl.id>0?created:-(il+1);
    else partV=rl.id>0?il+1:-created;
    Face& w=s.faces[fi];
    auto r2=edges(w,l);
    const size_t m=r2.size();
    size_t p=0;
    const int first=shortB?partV:ra.id,second=shortB?rb.id:partV;
    for(;p<m;++p) if(r2[p].id==first && r2[(p+1)%m].id==second) break;
    if(p==m) refuse("tip: loop not found again after splitting");
    std::vector<LocalEdge> run_main;
    for(size_t i=0;i<m;++i) {
        if(i==p) {
            if(shortB) run_main.push_back({ic,uvC});
            else run_main.push_back({-ic,[uvC](double t){return uvC(1-t);}});
            continue;
        }
        if(i==(p+1)%m) continue;
        run_main.push_back(r2[i]);
    }
    set(w,l,run_main);
    Face sp{w.part,{},true,{},G};
    sp.normal=w.normal?std::function<V3(double,double)>([n=w.normal,uvP](double s_,double t){V2 p=uvP(s_,t);return n(p[0],p[1]);}):nullptr;
    sp.loops.emplace_back();sp.uv.emplace_back();sp.uv_edge.emplace_back();
    std::vector<LocalEdge> rs;
    // arriving part: point at running direction t; leaving part likewise (s = parameter of the short edge)
    if(shortB) rs.push_back({first,[sl](double t){return V2{sl->inv(1-t),1};}});
    else rs.push_back({first,[](double t){return V2{1-t,1};}});
    rs.push_back({0,[](double t){return V2{0,1-t};}});
    if(shortB) rs.push_back({second,[](double t){return V2{t,0};}});
    else rs.push_back({second,[sl](double t){return V2{sl->inv(t),0};}});
    rs.push_back({shortB?-ic:ic,[](double t){return V2{1,t};}});
    set(sp,0,rs);
    s.faces.push_back(std::move(sp));
    return true;
}
}

// For sweep/dovetail_surface.cpp: split an edge at an existing point, and the closest point on a curve.
bool edge_split(Shell& s,int r,double tr,int q) {return split(s,r,tr,q);}
double closest_place(const Curve& f,V3 x) {return closest(f,x,0,1);}

void apexes(Shell& s,size_t first,double scale) {
    const size_t end=s.faces.size();
    for(size_t fi=first;fi<end;++fi) {
        if(s.faces[fi].apex.empty() || s.faces[fi].uv.empty() || s.faces[fi].own) continue;
        for(size_t l=0;l<s.faces[fi].loops.size();++l) {
            bool again=true;
            while(again) {
                again=false;
                const size_t n=s.faces[fi].uv[l].size();
                for(size_t k=0;k<n;++k) if(apex(s,fi,l,k,scale)) {again=true;break;}
            }
        }
    }
}
}
