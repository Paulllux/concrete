// A solid with six curved side faces under two coupled rotations.
//
// The solid is the image of a box [lo,hi] in three parameters under a smooth map Phi, such as a tapered worm thread
// (axis, radius, phase). In the frame of the solid the velocity is an affine field V(p,t). On a side face with normal
// n a point lies on the envelope where g = n.V = 0 (the characteristic). Per side face with parameters (a,b) the
// characteristic is a graph a = X(b,t); over time it forms sheets in (a,b,t). On an edge the envelope touches where
// the two adjacent faces have an opposite sign of g: those pieces sweep strips. The back in the start position (g < 0)
// and the front in the end position (g > 0) close the candidate.
//
// Every sheet, every strip and every start or end piece becomes a cell: a quadrilateral of which every side lies on a
// carrying curve (the trace of a sheet on an edge of its face, the track of a vertex, a characteristic or an edge in
// the start or end position), is a pole, or is a cut inside the same sheet. Where a neighboring cell has a corner on a
// shared carrying curve the side gets an extra vertex there, so that shared sides fit exactly. sweep/trim.cpp bounds
// the cells with the depth min_t distance(M(t)^-1 x) as choice.
#include "sweep/trim.h"
#include <algorithm>
#include <array>
#include <cstdlib>
#include <iostream>
#include <map>
#include <memory>
#include <tuple>
#include "core/libm.h"

namespace wkern::body_sweep {
namespace {
using Q = std::array<double,3>;

bool curve_trace() {static bool s=std::getenv("WKERN_KROMSPOOR")!=nullptr; return s;}

V3 roll(V3 x,V3 axis,double h) {
    double c=dmath::cos(h);
    return c*x+dmath::sin(h)*cross(axis,x)+((1-c)*dot(x,axis))*axis;
}

// x = R_B(l t) (A + R_A(k t)(p - A) - B) + B
struct Two {
    V3 A,a,B,b;
    double k=0,l=0;
    V3 place(V3 p,double t) const {return roll(A+roll(p-A,a,k*t)-B,b,l*t)+B;}
    V3 back(V3 x,double t) const {return roll(roll(x-B,b,-l*t)+B-A,a,-k*t)+A;}
    V3 direction(V3 n,double t) const {return roll(roll(n,a,k*t),b,l*t);}
};
// Velocity in the frame of the solid at fixed t: k a x (p-A) + l c x (p - A + w).
struct Speed {
    V3 A,a,c,w;
    double k,l;
    V3 operator()(V3 p) const {return k*cross(a,p-A)+l*cross(c,p-A+w);}
};

// A solid as the image of a box.
struct Solid6 {
    virtual ~Solid6()=default;
    Q lo{},hi{};
    virtual void touch(const Q& q,V3& x,V3 d[3]) const=0;  // point and derivatives with respect to q
    virtual double distance(V3 p) const=0;                  // < 0 inside, roughly the distance
    V3 point(const Q& q) const {V3 x,d[3];touch(q,x,d);return x;}
};

// Tapered worm thread (see sweep/worm_tool.cpp): axis through P along X, radius R0 + s tan(taper) at distance s along
// the axis, right-handed thread with rise 1 per radian (after division by L), trapezoid with half depth H and flank
// angle. q = (s, rho, sigma) with rho = r - R(s) and phase xi = s - theta = sigma (pi/2 - rho tan(flank)). The phase
// theta counts right-handed about X from Z x X, with Z the z axis (or the y axis if X lies along z).
struct Thread : Solid6 {
    V3 P,X,e0,e1;
    double L=1,R0=0,k=0,H=0,T=0;
    void touch(const Q& q,V3& x,V3 d[3]) const override {
        const double s=q[0],rho=q[1],sig=q[2];
        const double r=R0+k*s+rho,w=PI/2-rho*T,th=s-sig*w;
        const double c=dmath::cos(th),sn=dmath::sin(th);
        const V3 er=c*e0+sn*e1,et=c*e1-sn*e0;
        x=P+L*(s*X+r*er);
        d[0]=L*(X+k*er+r*et);
        d[1]=L*(er+(r*sig*T)*et);
        d[2]=(-L*r*w)*et;
    }
    double distance(V3 p) const override {
        const V3 d=(1/L)*(p-P);
        const double s=dot(d,X),y=dot(d,e0),z=dot(d,e1);
        const double r=dmath::hypot(y,z),th=dmath::atan2(z,y);
        const double rho=r-(R0+k*s);
        double xi=s-th;
        xi-=2*PI*std::floor((xi+PI)/(2*PI));
        const double cs=std::max(lo[0]-s,s-hi[0]);
        const double cr=(std::abs(rho)-H)/std::sqrt(1+k*k);
        const double sx=xi<0?-1.:1.;
        const double gn=std::sqrt((sx-T*k)*(sx-T*k)+1/(r*r)+T*T);
        const double cf=(std::abs(xi)-(PI/2-rho*T))/gn;
        return L*std::max({cs,cr,cf});
    }
};

std::shared_ptr<Thread> read_thread(const Json& t) {
    if(!(t.size()==7 || t.size()==8)) refuse("worm: expected [axis, range, radius, taper angle, half depth, flank angle(, scale)]");
    auto d=std::make_shared<Thread>();
    d->P=t[1][0].v3();
    if(!(norm(t[1][1].v3())>0)) refuse("worm: invalid axis");
    d->X=unit(t[1][1].v3());
    V3 Z{0,0,1};
    if(std::abs(dot(Z,d->X))>.9) Z={0,1,0};
    Z=unit(Z-dot(Z,d->X)*d->X);
    d->e0=cross(Z,d->X);
    d->e1=cross(d->X,d->e0);
    d->L=t.size()>7?t[7].num():1.;
    if(!(d->L>0)) refuse("worm: invalid scale");
    const double L=d->L;
    d->R0=t[3].num()/L;
    d->k=dmath::tan(PI*t[4].num()/180);
    d->H=t[5].num()/L;
    d->T=dmath::tan(PI*t[6].num()/180);
    d->lo={t[2][0].num()/L,-d->H,-1};
    d->hi={t[2][1].num()/L,d->H,1};
    if(!(d->hi[0]>d->lo[0] && d->H>0 && d->T>=0 && PI/2-d->H*d->T>0 && std::abs(t[4].num())<45))
        refuse("worm: invalid sizes");
    // The solid may not touch the axis nor fold over itself.
    for(double s:{d->lo[0],d->hi[0]}) if(!(d->R0+d->k*s-d->H>0)) refuse("worm: thread touches the axis");
    if(!(2*(PI/2+d->H*d->T)<2*PI)) refuse("worm: turns overlap");
    return d;
}

template<class F> double loose1(const F& f,double x,double h,double window,const char* what) {
    const double x0=x;
    double fx=f(x),d=0,dx=1e300;
    for(int it=0;it<40;++it) {
        if(it%3==0) {
            d=(f(x+h)-f(x-h))/(2*h);
            if(!(std::abs(d)>0)) refuse(std::string("curved sweep: ")+what+": derivative zero");
        }
        dx=fx/d;
        x-=dx;
        if(!(std::abs(x-x0)<=window)) refuse(std::string("curved sweep: ")+what+" not found");
        fx=f(x);
        if(std::abs(dx)<=1e-15*(1+std::abs(x))) return x;
    }
    if(std::abs(dx)<=1e-11*(1+std::abs(x))) return x;
    refuse(std::string("curved sweep: ")+what+" does not converge");
}

template<class F> double halve(const F& f,double l,double r) {
    const bool a=f(l)<0;
    for(int i=0;i<200;++i) {
        double m=.5*(l+r);
        if(m==l || m==r) break;
        if((f(m)<0)==a) l=m; else r=m;
    }
    return .5*(l+r);
}

struct Face6 {int k=0,side_ix=0,a=0,b=0;double sgn=1;};

// A sheet: a characteristic a = X(b,t) of a face over time, on a grid continued over the whole rectangle [b0,b1] x
// [t0,t1] (also where a falls outside the face).
struct Sheet {
    int f=-1,r=0;          // face, sign of dX/dt
    int nb=0,nt=0;
    std::vector<double> x; // (nt+1)*(nb+1)
    double ain=0,aout=0;   // side of entry and departure (a value)
    int sense=-1,z_out=-1;    // those sides as side of the face (1: a=a1, 3: a=a0)
};

enum OpKind {T0,T1,IN,OUT,EMPTY};
struct Piece {double l,r;int lo,hi;};   // subinterval of a sheet in b

// Key of a carrying curve: (kind, i, j, z). 0: trace of sheet j of face i on side z (parameter t) 1: track of vertex i
// (t) 2: characteristic of sheet j of face i in position z (b) 3: edge i in position z (parameter along the edge)
using Key = std::array<int,4>;
const Key NO{-1,0,0,0};

struct Side {
    Key s=NO;
    std::function<double(double)> par;  // parameter on the carrying curve along the side (0..1)
    std::vector<double> extra;          // inserted vertices (0..1)
};

struct GridCell {
    std::function<V3(double,double)> f;     // without reversal
    std::function<V3(double,double)> n;     // outward normal (not normalized)
    Side z[4];                              // v=0 (u 0..1), u=1 (v 0..1), v=1 (u 1..0), u=0 (v 1..0)
    bool face=false;                         // the surface is a plane
    bool fold=false;                         // du x dv reverses inside the cell
    std::string name;
};

struct Curved {
    std::shared_ptr<const Solid6> L;
    Two m;
    double t0=0,t1=0,S=1;
    std::array<Face6,6> vl;
    std::vector<Sheet> bl;
    std::vector<std::vector<Piece>> pieces;   // per sheet

    Speed field(double t) const {
        return {m.A,m.a,roll(m.b,m.a,-m.k*t),roll(m.A-m.B,m.a,-m.k*t),m.k,m.l};
    }
    double a0(int f) const {return L->lo[vl[f].a];}
    double a1(int f) const {return L->hi[vl[f].a];}
    double b0(int f) const {return L->lo[vl[f].b];}
    double b1(int f) const {return L->hi[vl[f].b];}
    Q qv(int f,double a,double b) const {
        Q q;
        q[vl[f].k]=vl[f].side_ix?L->hi[vl[f].k]:L->lo[vl[f].k];
        q[vl[f].a]=a;
        q[vl[f].b]=b;
        return q;
    }
    void normal(int f,const Q& q,V3& x,V3& n) const {
        V3 d[3];
        L->touch(q,x,d);
        n=vl[f].sgn*unit(cross(d[vl[f].a],d[vl[f].b]));
    }
    double g(int f,const Q& q,const Speed& V) const {
        V3 x,n;
        normal(f,q,x,n);
        return dot(n,V(x));
    }
    double g(int f,double a,double b,const Speed& V) const {return g(f,qv(f,a,b),V);}

    // ------------------------------------------------------------ sheets
    double guess(const Sheet& B,double b,double t) const {
        const int f=B.f;
        double u=(b-b0(f))/(b1(f)-b0(f))*B.nb,v=(t-t0)/(t1-t0)*B.nt;
        int j=std::clamp(int(std::floor(u)),0,B.nb-1),i=std::clamp(int(std::floor(v)),0,B.nt-1);
        u-=j;v-=i;
        auto X=[&](int ii,int jj){return B.x[size_t(ii*(B.nb+1)+jj)];};
        return (1-v)*((1-u)*X(i,j)+u*X(i,j+1))+v*((1-u)*X(i+1,j)+u*X(i+1,j+1));
    }
    double ha(int f) const {return 1e-6*(a1(f)-a0(f));}
    double hb(int f) const {return 1e-6*(b1(f)-b0(f));}
    double X(const Sheet& B,double b,double t) const {
        const Speed V=field(t);
        return loose1([&](double a){return g(B.f,a,b,V);},guess(B,b,t),ha(B.f),.05*(a1(B.f)-a0(B.f)),"characteristic");
    }
    // Time at which the characteristic at b passes the side a = ac.
    double Tz(const Sheet& B,double ac,double b) const {
        // guess from the grid: the column at b
        double prior=guess(B,b,t0)-ac,best=t0;
        bool found=false;
        for(int i=1;i<=B.nt && !found;++i) {
            double t=t0+(t1-t0)*i/B.nt,t_now=guess(B,b,t)-ac;
            if((prior<0)!=(t_now<0) || t_now==0) {
                double tp=t-(t1-t0)/B.nt;
                best=t_now==prior?t:tp+(t-tp)*prior/(prior-t_now);
                found=true;
            }
            prior=t_now;
        }
        if(!found) {
            // just outside [t0,t1]: extrapolate linearly from the closest end
            const double ga=guess(B,b,t0)-ac,gb=guess(B,b,t1)-ac,sn=(gb-ga)/(t1-t0);
            if(std::abs(sn)>0) best=std::abs(ga)<std::abs(gb)?t0-ga/sn:t1-gb/sn;
        }
        return loose1([&](double t){return g(B.f,ac,b,field(t));},best,1e-7*(t1-t0),.1*(t1-t0),"passage");
    }

    void make_sheets(int f) {
        const double A0=a0(f),A1=a1(f),B0=b0(f),B1=b1(f);
        const double ht=1e-6*(t1-t0);
        // Velocities of the characteristic from zeros on a coarse grid.
        double vt=0,vb=0;
        int zeros=0;
        for(int it=0;it<=32;++it) {
            const double t=t0+(t1-t0)*it/32;
            const Speed V=field(t),Vm=field(t-ht),Vp=field(t+ht);
            for(int jb=0;jb<=8;++jb) {
                const double b=B0+(B1-B0)*jb/8;
                constexpr int N=256;
                double prior=g(f,A0,b,V);
                for(int i=1;i<=N;++i) {
                    const double a=A0+(A1-A0)*i/N,t_now=g(f,a,b,V);
                    if((prior<0)!=(t_now<0)) {
                        const double az=a-(A1-A0)/N*t_now/(t_now-prior);
                        const double ga=(g(f,az+ha(f),b,V)-g(f,az-ha(f),b,V))/(2*ha(f));
                        const double gt=(g(f,az,b,Vp)-g(f,az,b,Vm))/(2*ht);
                        const double gb=(g(f,az,b+hb(f),V)-g(f,az,b-hb(f),V))/(2*hb(f));
                        if(!(std::abs(ga)>0)) refuse("curved sweep: characteristic tangent to an isoline");
                        vt=std::max(vt,std::abs(gt/ga));
                        vb=std::max(vb,std::abs(gb/ga));
                        ++zeros;
                    }
                    prior=t_now;
                }
            }
        }
        if(!zeros) return;
        // Seeds on the center line, over an extended range in a.
        const double tm=(t0+t1)/2,bm=(B0+B1)/2;
        const double D=1.25*(vt*(t1-t0)/2+vb*(B1-B0)/2)+.05*(A1-A0);
        const Speed Vm=field(tm);
        std::vector<double> seed;
        {
            const int N=int(std::ceil((A1-A0+2*D)/(A1-A0)*400));
            double prior=g(f,A0-D,bm,Vm);
            for(int i=1;i<=N;++i) {
                const double a=A0-D+(A1-A0+2*D)*i/N,t_now=g(f,a,bm,Vm);
                if((prior<0)!=(t_now<0)) {
                    const double l=A0-D+(A1-A0+2*D)*(i-1)/N;
                    seed.push_back(halve([&](double x){return g(f,x,bm,Vm);},l,a));
                }
                prior=t_now;
            }
        }
        const int nb=16;
        const int nt=2*std::max(16,int(std::ceil(vt*(t1-t0)/(.02*(A1-A0))/2)));
        const size_t first=bl.size();
        for(double a:seed) {
            Sheet B;
            B.f=f;B.nb=nb;B.nt=nt;
            B.x.assign(size_t((nt+1)*(nb+1)),0);
            auto at=[&](int i,int j)->double&{return B.x[size_t(i*(nb+1)+j)];};
            const double ven=.05*(A1-A0);
            auto loose=[&](double gk,double b,const Speed& V){
                return loose1([&](double x){return g(f,x,b,V);},gk,ha(f),ven,"characteristic");
            };
            const int im=nt/2,jm=nb/2;
            std::vector<Speed> Vt;
            for(int i=0;i<=nt;++i) Vt.push_back(field(t0+(t1-t0)*i/nt));
            at(im,jm)=loose(a,bm,Vt[size_t(im)]);
            for(int s:{1,-1}) for(int i=im+s;i>=0 && i<=nt;i+=s) {
                const double gk=i==im+s?at(im,jm):2*at(i-s,jm)-at(i-2*s,jm);
                at(i,jm)=loose(gk,bm,Vt[size_t(i)]);
            }
            for(int i=0;i<=nt;++i) for(int s:{1,-1}) for(int j=jm+s;j>=0 && j<=nb;j+=s) {
                double gk=j==jm+s?at(i,jm):2*at(i,j-s)-at(i,j-2*s);
                at(i,j)=loose(gk,B0+(B1-B0)*j/nb,Vt[size_t(i)]);
            }
            // direction in time
            int r=0;
            for(int j=0;j<=nb;++j) for(int i=0;i<nt;++i) {
                const double d=at(i+1,j)-at(i,j);
                const int s=d>1e-9*(A1-A0)?1:d< -1e-9*(A1-A0)?-1:0;
                if(s==0 || (r && s!=r)) refuse("curved sweep: characteristic on face "+std::to_string(f)+" reverses in time");
                r=s;
            }
            B.r=r;
            B.ain=r<0?A1:A0;B.aout=r<0?A0:A1;
            B.sense=r<0?1:3;B.z_out=r<0?3:1;
            bl.push_back(std::move(B));
        }
        // Different sheets stay separate.
        for(size_t i=first;i+1<bl.size();++i) for(size_t k=0;k<bl[i].x.size();++k)
            if(!(std::abs(bl[i].x[k]-bl[i+1].x[k])>1e-6*(A1-A0))) refuse("curved sweep: two characteristics coincide");
    }

    // Subintervals in b of a sheet, with the kind of lower and upper bound in t.
    void make_pieces(size_t ib) {
        const Sheet& B=bl[ib];
        const int f=B.f;
        const double A0=a0(f),A1=a1(f),B0=b0(f),B1=b1(f);
        constexpr int N=64;
        std::vector<double> bs,x0,x1;
        for(int j=0;j<=N;++j) {
            const double b=B0+(B1-B0)*j/N;
            bs.push_back(b);
            x0.push_back(X(B,b,t0));
            x1.push_back(X(B,b,t1));
        }
        std::vector<double> part{B0,B1};
        for(int c=0;c<2;++c) for(double ac:{A0,A1}) {
            const auto& xs=c?x1:x0;
            const double tc=c?t1:t0;
            const Speed V=field(tc);
            for(int j=0;j<N;++j) if((xs[size_t(j)]<ac)!=(xs[size_t(j)+1]<ac)) {
                const double l=bs[size_t(j)],r=bs[size_t(j)+1];
                const double gk=l+(r-l)*(ac-xs[size_t(j)])/(xs[size_t(j)+1]-xs[size_t(j)]);
                const double b=loose1([&](double y){return g(f,ac,y,V);},gk,hb(f),r-l,"end of a characteristic");
                if(b>B0 && b<B1) part.push_back(b);
            }
        }
        std::stable_sort(part.begin(),part.end());
        std::vector<double> d2;
        for(double b:part) if(d2.empty() || b-d2.back()>1e-12*(B1-B0)) d2.push_back(b);
        d2.back()=B1;
        const double pin=B.r*B.ain,p_out=B.r*B.aout;
        std::vector<Piece> st;
        for(size_t i=0;i+1<d2.size();++i) {
            const double bm=(d2[i]+d2[i+1])/2;
            const double p0=B.r*X(B,bm,t0),p1=B.r*X(B,bm,t1);
            if(p1<pin || p0>p_out) continue;
            const int lo=p0>=pin?T0:IN,hi=p1<=p_out?T1:OUT;
            if(!st.empty() && st.back().r==d2[i] && st.back().lo==lo && st.back().hi==hi) st.back().r=d2[i+1];
            else st.push_back({d2[i],d2[i+1],lo,hi});
        }
        pieces[ib]=st;
    }
    double lower_bound(const Sheet& B,int kind,double b) const {return kind==T0?t0:Tz(B,B.ain,b);}
    double upper_bound(const Sheet& B,int kind,double b) const {return kind==T1?t1:Tz(B,B.aout,b);}
};

// ------------------------------------------------------------ tumbling depth
struct Depth {
    std::shared_ptr<const Solid6> L;
    Two m;
    double t0,t1;
    static constexpr int N=512;
    std::vector<std::array<double,12>> R;   // M(t_i)^-1 as 3x3 and translation
    void make() {
        for(int i=0;i<=N;++i) {
            const double t=t0+(t1-t0)*i/N;
            const V3 o=m.back({0,0,0},t);
            std::array<double,12> r{};
            for(int c=0;c<3;++c) {
                V3 e{0,0,0};e[c]=1;
                const V3 k=m.back(e,t)-o;
                for(int j=0;j<3;++j) r[size_t(3*j+c)]=k[j];
            }
            for(int j=0;j<3;++j) r[size_t(9+j)]=o[j];
            R.push_back(r);
        }
    }
    double op(V3 x,int i) const {
        const auto& r=R[size_t(i)];
        V3 y{r[0]*x[0]+r[1]*x[1]+r[2]*x[2]+r[9],r[3]*x[0]+r[4]*x[1]+r[5]*x[2]+r[10],r[6]*x[0]+r[7]*x[1]+r[8]*x[2]+r[11]};
        return L->distance(y);
    }
    double operator()(V3 x) const {
        std::vector<double> d(N+1);
        for(int i=0;i<=N;++i) d[size_t(i)]=op(x,i);
        double best=*std::min_element(d.begin(),d.end());
        for(int i=0;i<=N;++i) {
            if(!((i==0 || d[size_t(i)]<=d[size_t(i)-1]) && (i==N || d[size_t(i)]<=d[size_t(i)+1]))) continue;
            if(d[size_t(i)]>best+.05*S()) continue;
            double lo=t0+(t1-t0)*std::max(0,i-1)/N,hi=t0+(t1-t0)*std::min(N,i+1)/N;
            for(int k=0;k<50;++k) {
                double p=(2*lo+hi)/3,q=(lo+2*hi)/3;
                if(L->distance(m.back(x,p))<L->distance(m.back(x,q))) hi=q; else lo=p;
            }
            best=std::min(best,L->distance(m.back(x,(lo+hi)/2)));
        }
        return best;
    }
    double scale=1;
    double S() const {return scale;}
};
}

void curved_tumble(Shell& shell,const Json& tool,const Json& bw) {
    auto K=std::make_shared<Curved>();
    Curved& W=*K;
    if(!is_kind(tool,"worm")) refuse("curved sweep: tool is not a worm");
    W.L=read_thread(tool);
    if(bw.size()!=5) refuse("tumble requires two axes");
    auto axis=[&](const Json& j,V3& p,V3& r,double& k) {
        p=j[0].v3();
        if(!(norm(j[1].v3())>0)) refuse("tumble: invalid axis");
        r=unit(j[1].v3());
        k=j[2].num();
    };
    axis(bw[3],W.m.A,W.m.a,W.m.k);
    axis(bw[4],W.m.B,W.m.b,W.m.l);
    W.t0=bw[1].num()*PI/180;
    W.t1=bw[2].num()*PI/180;
    if(!(W.t0<W.t1)) refuse("tumble: empty angle interval");
    const Solid6& L=*W.L;
    const double t0=W.t0,t1=W.t1;
    // faces: 2k + side, parameters the two free axes in order
    for(int k=0;k<3;++k) for(int side_ix=0;side_ix<2;++side_ix) {
        Face6 v;
        v.k=k;v.side_ix=side_ix;
        v.a=k==0?1:0;v.b=k==2?1:2;
        Q q;
        for(int i=0;i<3;++i) q[size_t(i)]=(L.lo[size_t(i)]+L.hi[size_t(i)])/2;
        q[size_t(k)]=side_ix?L.hi[size_t(k)]:L.lo[size_t(k)];
        V3 x,d[3];
        L.touch(q,x,d);
        v.sgn=dot(cross(d[v.a],d[v.b]),(side_ix?1.:-1.)*d[k])>0?1:-1;
        W.vl[size_t(2*k+side_ix)]=v;
    }
    // scale: bounding box of the swept solid
    {
        V3 lo{1e300,1e300,1e300},hi{-1e300,-1e300,-1e300};
        for(int it=0;it<=64;++it) for(int i=0;i<=4;++i) for(int j=0;j<=4;++j) for(int c=0;c<=4;++c) {
            if(i%4 && j%4 && c%4) continue;
            Q q{L.lo[0]+(L.hi[0]-L.lo[0])*i/4,L.lo[1]+(L.hi[1]-L.lo[1])*j/4,L.lo[2]+(L.hi[2]-L.lo[2])*c/4};
            V3 x=W.m.place(L.point(q),t0+(t1-t0)*it/64);
            for(int a=0;a<3;++a){lo[a]=std::min(lo[a],x[a]);hi[a]=std::max(hi[a],x[a]);}
        }
        W.S=norm(hi-lo);
    }
    const double S=W.S;
    for(int f=0;f<6;++f) W.make_sheets(f);
    W.pieces.resize(W.bl.size());
    for(size_t i=0;i<W.bl.size();++i) W.make_pieces(i);
    if(curve_trace()) {
        std::cerr<<"curved sweep: S="<<S<<", "<<W.bl.size()<<" sheets\n";
        for(size_t i=0;i<W.bl.size();++i) {
            std::cerr<<"  sheet "<<i<<" face "<<W.bl[i].f<<" r "<<W.bl[i].r<<":";
            for(auto& s:W.pieces[i]) std::cerr<<" ["<<s.l<<","<<s.r<<" "<<s.lo<<"/"<<s.hi<<"]";
            std::cerr<<"\n";
        }
    }

    // ------------------------------------------------------------ edges and vertices
    struct Edge6 {int k1,z1,k2,z2,m;};
    std::vector<Edge6> edges;
    std::map<std::array<int,4>,int> edge_no;
    for(int k1=0;k1<3;++k1) for(int k2=k1+1;k2<3;++k2) for(int z1=0;z1<2;++z1) for(int z2=0;z2<2;++z2) {
        edge_no[{k1,z1,k2,z2}]=int(edges.size());
        edge_no[{k2,z2,k1,z1}]=int(edges.size());
        edges.push_back({k1,z1,k2,z2,3-k1-k2});
    }
    // edge along side z of face f (0: b=b0, 1: a=a1, 2: b=b1, 3: a=a0)
    auto side_edge=[&](int f,int z) {
        const auto& v=W.vl[size_t(f)];
        const int axis2=(z==0||z==2)?v.b:v.a,zz=(z==1||z==2)?1:0;
        return edge_no.at({v.k,v.side_ix,axis2,zz});
    };
    auto vertex=[&](const Q& q) {
        int h=0;
        for(int i=0;i<3;++i) if(q[size_t(i)]>(L.lo[size_t(i)]+L.hi[size_t(i)])/2) h|=1<<i;
        return h;
    };

    // ------------------------------------------------------------ cells
    std::vector<GridCell> cells;
    const double tt=t1-t0;
    auto place=[K](const Q& q,double t){return K->m.place(K->L->point(q),t);};

    // Sheets: one cell per piece, b = l + u (r - l), t = lower + v (upper - lower).
    for(size_t ib=0;ib<W.bl.size();++ib) {
        const int f=W.bl[ib].f;
        const double B0=W.b0(f),B1=W.b1(f);
        for(const Piece& s:W.pieces[ib]) {
            GridCell c;
            const size_t bi=ib;
            const Piece st=s;
            auto time=[K,bi,st](double u,double v,double& b) {
                const Sheet& B=K->bl[bi];
                b=st.l+u*(st.r-st.l);
                const double lo=K->lower_bound(B,st.lo,b),hi=K->upper_bound(B,st.hi,b);
                return lo+v*(hi-lo);
            };
            c.f=[K,bi,time](double u,double v) {
                double b;
                const double t=time(u,v,b);
                const Sheet& B=K->bl[bi];
                return K->m.place(K->L->point(K->qv(B.f,K->X(B,b,t),b)),t);
            };
            c.n=[K,bi,time](double u,double v) {
                double b;
                const double t=time(u,v,b);
                const Sheet& B=K->bl[bi];
                V3 x,n;
                K->normal(B.f,K->qv(B.f,K->X(B,b,t),b),x,n);
                return K->m.direction(n,t);
            };
            const int ib_=int(ib);
            // lower and upper bound: characteristic in the start or end position, or the trace on the end side of the
            // face (both with parameter b)
            c.z[0]={s.lo==T0?Key{2,f,ib_,0}:Key{0,f,ib_,W.bl[ib].sense},[st](double w){return st.l+w*(st.r-st.l);},{}};
            c.z[2]={s.hi==T1?Key{2,f,ib_,1}:Key{0,f,ib_,W.bl[ib].z_out},[st](double w){return st.r+w*(st.l-st.r);},{}};
            auto pinch=[&](double b) {
                return std::abs(W.upper_bound(W.bl[ib],s.hi,b)-W.lower_bound(W.bl[ib],s.lo,b))<1e-9*tt;
            };
            if(s.r==B1) c.z[1]={{0,f,ib_,2},[time](double w){double b;return time(1,w,b);},{}};
            else if(pinch(s.r)) c.z[1].s={-2,0,0,0};
            if(s.l==B0) c.z[3]={{0,f,ib_,0},[time](double w){double b;return time(0,1-w,b);},{}};
            else if(pinch(s.l)) c.z[3].s={-2,0,0,0};
            c.name="sheet "+std::to_string(ib)+" face "+std::to_string(f)+" b "+std::to_string(s.l)+".."+std::to_string(s.r);
            cells.push_back(std::move(c));
        }
    }

    // Traces of the sheets on the sides of their face. On a long side (b fixed) the trace is a function of t; on an
    // end side (a fixed) a function t(b).
    struct Trace {
        int sheet,z;
        bool overt;        // p(t) on [s0,s1] in t, otherwise t(p) on [s0,s1] in p
        double s0,s1;
        Key s;
        std::function<double(double)> y;
    };
    std::vector<std::vector<Trace>> on_edge(edges.size());
    for(size_t ib=0;ib<W.bl.size();++ib) {
        const Sheet& B=W.bl[ib];
        const int f=B.f;
        const auto& st=W.pieces[ib];
        if(st.empty()) continue;
        const double B0=W.b0(f),B1=W.b1(f);
        for(int z=0;z<4;++z) {
            Trace sp;
            sp.sheet=int(ib);sp.z=z;sp.s={0,f,int(ib),z};
            const size_t bi=ib;
            if(z==0 || z==2) {
                const Piece* s=nullptr;
                for(auto& x:st) if((z==0 && x.l==B0) || (z==2 && x.r==B1)) s=&x;
                if(!s) continue;
                const double b=z==0?B0:B1;
                sp.overt=true;
                sp.s0=W.lower_bound(B,s->lo,b);
                sp.s1=W.upper_bound(B,s->hi,b);
                if(!(sp.s1-sp.s0>1e-9*tt)) continue;
                sp.y=[K,bi,b](double t){return K->X(K->bl[bi],b,t);};
            } else {
                const bool in=z==B.sense;
                if(!in && z!=B.z_out) continue;
                double l=1e300,r=-1e300;
                for(auto& x:st) if((in && x.lo==IN) || (!in && x.hi==OUT)) {l=std::min(l,x.l);r=std::max(r,x.r);}
                if(!(r>l)) continue;
                for(auto& x:st) if(x.r>l && x.l<r && !((in && x.lo==IN) || (!in && x.hi==OUT)))
                    refuse("curved sweep: trace on the end side of face "+std::to_string(f)+" not connected");
                const double ac=in?B.ain:B.aout;
                sp.overt=false;
                sp.s0=l;sp.s1=r;
                sp.y=[K,bi,ac](double b){return K->Tz(K->bl[bi],ac,b);};
            }
            on_edge[size_t(side_edge(f,z))].push_back(sp);
        }
    }

    // Strips along the edges: the region in (p,t) where g1 and g2 have an opposite sign, in cells between traces. With
    // traces p(t) in bands in t, with traces t(p) in bands in p.
    struct Cell {int lo,hi;double xa,xb;};
    for(size_t e=0;e<edges.size();++e) {
        const auto& R=edges[e];
        const int f1=2*R.k1+R.z1,f2=2*R.k2+R.z2,mm=R.m;
        const double P0=L.lo[size_t(mm)],P1=L.hi[size_t(mm)];
        Q base{};
        base[size_t(R.k1)]=R.z1?L.hi[size_t(R.k1)]:L.lo[size_t(R.k1)];
        base[size_t(R.k2)]=R.z2?L.hi[size_t(R.k2)]:L.lo[size_t(R.k2)];
        auto qp=[base,mm](double p){Q q=base;q[size_t(mm)]=p;return q;};
        const int h0=vertex(qp(P0)),h1=vertex(qp(P1));
        const auto& sp=on_edge[e];
        bool overt=true;
        if(!sp.empty()) {
            overt=sp[0].overt;
            for(auto& x:sp) if(x.overt!=overt) refuse("curved sweep: traces of two kinds on edge "+std::to_string(e));
        }
        const double X0=overt?t0:P0,X1=overt?t1:P1,Y0=overt?P0:t0,Y1=overt?P1:t1;
        const double tx=X1-X0;
        auto sil=[&](double x,double y) {
            const double t=overt?x:y,p=overt?y:x;
            const Speed V=W.field(t);
            const Q q=qp(p);
            return W.g(f1,q,V)*W.g(f2,q,V)<0;
        };
        std::vector<double> ev{X0,X1};
        for(auto& s:sp) {ev.push_back(s.s0);ev.push_back(s.s1);}
        for(size_t i=0;i<sp.size();++i) for(size_t j=i+1;j<sp.size();++j) {
            if(W.bl[size_t(sp[i].sheet)].f==W.bl[size_t(sp[j].sheet)].f) continue;
            const double a=std::max(sp[i].s0,sp[j].s0),b=std::min(sp[i].s1,sp[j].s1);
            if(!(b>a)) continue;
            constexpr int M=64;
            auto d=[&](double x){return sp[i].y(x)-sp[j].y(x);};
            double prior=d(a);
            for(int k=1;k<=M;++k) {
                const double x=a+(b-a)*k/M,t_now=d(x);
                if((prior<0)!=(t_now<0)) ev.push_back(halve(d,a+(b-a)*(k-1)/M,x));
                prior=t_now;
            }
        }
        std::stable_sort(ev.begin(),ev.end());
        std::vector<double> E;
        for(double x:ev) if(E.empty() || x-E.back()>1e-11*tx) E.push_back(x);
        E.back()=X1;
        std::vector<Cell> open,done;
        for(size_t i=0;i+1<E.size();++i) {
            const double xa=E[i],xb=E[i+1],xm=(xa+xb)/2;
            std::vector<std::pair<double,int>> row{{Y0,-1},{Y1,-2}};
            for(size_t k=0;k<sp.size();++k)
                if(sp[k].s0<=xa+1e-11*tx && sp[k].s1>=xb-1e-11*tx) row.push_back({sp[k].y(xm),int(k)});
            std::stable_sort(row.begin(),row.end());
            std::vector<Cell> t_now;
            for(size_t k=0;k+1<row.size();++k)
                if(sil(xm,(row[k].first+row[k+1].first)/2)) t_now.push_back({row[k].second,row[k+1].second,xa,xb});
            std::vector<Cell> next;
            for(auto& o:t_now) {
                bool further=false;
                for(auto& x:open) if(x.lo==o.lo && x.hi==o.hi && x.xb==xa) {x.xb=xb;next.push_back(x);x.lo=-9;further=true;break;}
                if(!further) next.push_back(o);
            }
            for(auto& x:open) if(x.lo!=-9) done.push_back(x);
            open=next;
        }
        for(auto& x:open) done.push_back(x);
        for(auto& o:done) {
            GridCell c;
            auto bound=[&](int id)->std::function<double(double)> {
                if(id==-1) return [Y0](double){return Y0;};
                if(id==-2) return [Y1](double){return Y1;};
                return sp[size_t(id)].y;
            };
            auto lo=bound(o.lo),hi=bound(o.hi);
            const double xa=o.xa,xb=o.xb;
            // (x,y) on the cell; horizontal: v along x (t), u along y (p); vertical the other way around
            auto xy=[lo,hi,xa,xb,overt](double u,double v,double& x) {
                const double s=overt?v:u,r=overt?u:v;
                x=xa+s*(xb-xa);
                const double a=lo(x);
                return a+r*(hi(x)-a);
            };
            auto pt=[xy,overt](double u,double v,double& t) {double x;const double y=xy(u,v,x);t=overt?x:y;return overt?y:x;};
            c.f=[K,pt,qp](double u,double v){double t;const double p=pt(u,v,t);return K->m.place(K->L->point(qp(p)),t);};
            c.n=[K,pt,qp,f1,f2](double u,double v) {
                double t;
                const double p=pt(u,v,t);
                const Q q=qp(p);
                const Speed V=K->field(t);
                V3 x,n1,n2;
                K->normal(f1,q,x,n1);
                K->normal(f2,q,x,n2);
                const double g1=dot(n1,V(x)),g2=dot(n2,V(x));
                return K->m.direction(std::abs(g2)*n1+std::abs(g1)*n2,t);
            };
            const int er=int(e);
            // key of a bound in y and of a bound in x
            auto ybound=[&](int id)->Key {
                if(id>=0) return sp[size_t(id)].s;
                if(overt) return {1,id==-1?h0:h1,0,0};
                return {3,er,id==-1?0:1,0};
            };
            auto xbound=[&](double x)->Key {
                if(std::abs(hi(x)-lo(x))<=1e-9*(Y1-Y0)) return {-2,0,0,0};
                if(x==X0) return overt?Key{3,er,0,0}:Key{1,h0,0,0};
                if(x==X1) return overt?Key{3,er,1,0}:Key{1,h1,0,0};
                return NO;
            };
            // the parameter of a bound in y is x; of a bound in x it is y
            auto xpar=[xa,xb](bool forward){return std::function<double(double)>([xa,xb,forward](double w){return forward?xa+w*(xb-xa):xb+w*(xa-xb);});};
            auto ypar=[lo,hi](double x,bool forward){return std::function<double(double)>([lo,hi,x,forward](double w){const double a=lo(x),b=hi(x);return forward?a+w*(b-a):b+w*(a-b);});};
            if(overt) {
                // v=0: x=xa (u forward), u=1: hi (v forward), v=1: x=xb (u back), u=0: lo (v back)
                c.z[0]={xbound(xa),ypar(xa,true),{}};
                c.z[1]={ybound(o.hi),xpar(true),{}};
                c.z[2]={xbound(xb),ypar(xb,false),{}};
                c.z[3]={ybound(o.lo),xpar(false),{}};
            } else {
                // v=0: lo (u forward), u=1: x=xb (v forward), v=1: hi (u back), u=0: x=xa (v back)
                c.z[0]={ybound(o.lo),xpar(true),{}};
                c.z[1]={xbound(xb),ypar(xb,true),{}};
                c.z[2]={ybound(o.hi),xpar(false),{}};
                c.z[3]={xbound(xa),ypar(xa,false),{}};
            }
            for(auto& z:c.z) if(z.s[0]<0) z.par=nullptr;
            c.name="strip edge "+std::to_string(e)+" "+std::to_string(o.lo)+"/"+std::to_string(o.hi)+(overt?" t ":" p ")+std::to_string(xa)+".."+std::to_string(xb);
            cells.push_back(std::move(c));
        }
    }

    // Start and end position: back (g < 0) at t0, front (g > 0) at t1.
    for(int cst=0;cst<2;++cst) {
        const double tc=cst?t1:t0;
        const Speed V=W.field(tc);
        for(int f=0;f<6;++f) {
            const double A0=W.a0(f),A1=W.a1(f),B0=W.b0(f),B1=W.b1(f);
            struct Kar {int sheet;double l,r;};
            std::vector<Kar> kar;
            for(size_t ib=0;ib<W.bl.size();++ib) {
                if(W.bl[ib].f!=f) continue;
                for(auto& s:W.pieces[ib]) {
                    if((cst==0 && s.lo!=T0) || (cst==1 && s.hi!=T1)) continue;
                    if(!kar.empty() && kar.back().sheet==int(ib) && kar.back().r==s.l) kar.back().r=s.r;
                    else kar.push_back({int(ib),s.l,s.r});
                }
            }
            std::vector<double> br{B0,B1};
            for(auto& k:kar) {br.push_back(k.l);br.push_back(k.r);}
            std::stable_sort(br.begin(),br.end());
            std::vector<double> E;
            for(double b:br) if(E.empty() || b-E.back()>1e-12*(B1-B0)) E.push_back(b);
            E.back()=B1;
            struct Open {int lo,hi;double l,r;};
            std::vector<Open> open,done;
            for(size_t i=0;i+1<E.size();++i) {
                const double l=E[i],r=E[i+1],bm=(l+r)/2;
                std::vector<std::pair<double,int>> row{{A0,-1},{A1,-2}};
                for(size_t k=0;k<kar.size();++k) if(kar[k].l<=l+1e-12*(B1-B0) && kar[k].r>=r-1e-12*(B1-B0))
                    row.push_back({W.X(W.bl[size_t(kar[k].sheet)],bm,tc),int(k)});
                std::stable_sort(row.begin(),row.end());
                std::vector<Open> t_now;
                for(size_t k=0;k+1<row.size();++k) {
                    const double am=(row[k].first+row[k+1].first)/2;
                    const double gv=W.g(f,am,bm,V);
                    if(cst==0?gv<0:gv>0) t_now.push_back({row[k].second,row[k+1].second,l,r});
                }
                std::vector<Open> next;
                for(auto& o:t_now) {
                    bool further=false;
                    for(auto& x:open) if(x.lo==o.lo && x.hi==o.hi && x.r==l) {x.r=r;next.push_back(x);x.lo=-9;further=true;break;}
                    if(!further) next.push_back(o);
                }
                for(auto& x:open) if(x.lo!=-9) done.push_back(x);
                open=next;
            }
            for(auto& x:open) done.push_back(x);
            for(auto& o:done) {
                GridCell c;
                auto bound=[&](int id)->std::function<double(double)> {
                    if(id==-1) return [A0](double){return A0;};
                    if(id==-2) return [A1](double){return A1;};
                    const size_t bi=size_t(kar[size_t(id)].sheet);
                    return [K,bi,tc](double b){return K->X(K->bl[bi],b,tc);};
                };
                auto lo=bound(o.lo),hi=bound(o.hi);
                const double bl_=o.l,br_=o.r;
                auto ab=[lo,hi,bl_,br_](double u,double v,double& b){b=bl_+u*(br_-bl_);const double a=lo(b);return a+v*(hi(b)-a);};
                c.f=[K,ab,f,tc](double u,double v){double b;const double a=ab(u,v,b);return K->m.place(K->L->point(K->qv(f,a,b)),tc);};
                c.n=[K,ab,f,tc](double u,double v){double b;const double a=ab(u,v,b);V3 x,n;K->normal(f,K->qv(f,a,b),x,n);return K->m.direction(n,tc);};
                auto key=[&](int id)->Key {
                    if(id==-1) return {3,side_edge(f,3),cst,0};
                    if(id==-2) return {3,side_edge(f,1),cst,0};
                    return {2,f,kar[size_t(id)].sheet,cst};
                };
                c.z[0]={key(o.lo),[bl_,br_](double w){return bl_+w*(br_-bl_);},{}};
                c.z[2]={key(o.hi),[bl_,br_](double w){return br_+w*(bl_-br_);},{}};
                auto wide=[&](double b){return std::abs(hi(b)-lo(b))>1e-9*(A1-A0);};
                if(o.r==B1) c.z[1]={{3,side_edge(f,2),cst,0},[ab](double w){double b;return ab(1,w,b);},{}};
                else if(!wide(o.r)) c.z[1].s={-2,0,0,0};
                if(o.l==B0) c.z[3]={{3,side_edge(f,0),cst,0},[ab](double w){double b;return ab(0,1-w,b);},{}};
                else if(!wide(o.l)) c.z[3].s={-2,0,0,0};
                {
                    // planar if all points lie in the tangent plane of the middle
                    const V3 m0=c.f(.5,.5),n0=unit(c.n(.5,.5));
                    bool vl=true;
                    for(int i=0;i<=4 && vl;++i) for(int j=0;j<=4 && vl;++j)
                        if(std::abs(dot(c.f(i/4.,j/4.)-m0,n0))>1e-12*S) vl=false;
                    c.face=vl;
                }
                c.name=std::string(cst?"end":"begin")+" face "+std::to_string(f)+" b "+std::to_string(o.l)+".."+std::to_string(o.r);
                cells.push_back(std::move(c));
            }
        }
    }

    // ------------------------------------------------------------ folds, sense and vertices on shared sides
    // A fold (edge of regression of the envelope): du x dv reverses with respect to the normal. If the fold runs
    // through the cell as a graph u = U(v) from v=0 to v=1 (or v = V(u) from u=0 to u=1), the cell is divided into two
    // cells there.
    auto J=[](const GridCell& c,double u,double v) {
        constexpr double h=1e-6;
        return dot(cross(c.f(u+h,v)-c.f(u-h,v),c.f(u,v+h)-c.f(u,v-h)),c.n(u,v));
    };
    auto transpose=[](const GridCell& c) {
        GridCell d=c;
        auto f=c.f,n=c.n;
        d.f=[f](double u,double v){return f(v,u);};
        d.n=[n](double u,double v){return n(v,u);};
        // sides: v=0 (u forward) <- u=0 (v back) reversed, etc.
        auto around=[](Side z){if(z.par){auto p=z.par;z.par=[p](double w){return p(1-w);};}return z;};
        d.z[0]=around(c.z[3]);d.z[1]=around(c.z[2]);d.z[2]=around(c.z[1]);d.z[3]=around(c.z[0]);
        return d;
    };
    // The fold as u = U(v) through Chebyshev-Lobatto nodes; false if that does not fit.
    auto fold_line=[&](const GridCell& c,std::vector<double>& vk,std::vector<double>& uk) {
        constexpr int n=24,M=48;
        vk.clear();uk.clear();
        for(int k=0;k<=n;++k) {
            const double v=(1-dmath::cos(PI*k/n))/2;
            std::vector<double> j(M+1);
            for(int i=0;i<=M;++i) j[size_t(i)]=J(c,double(i)/M,v);
            int swap_ends=0,spot=-1;
            for(int i=0;i<M;++i) if((j[size_t(i)]<0)!=(j[size_t(i)+1]<0)) {++swap_ends;spot=i;}
            if(swap_ends!=1) return false;
            vk.push_back(v);
            uk.push_back(halve([&](double u){return J(c,u,v)*(j[0]<0?1:-1);},double(spot)/M,double(spot+1)/M));
        }
        return true;
    };
    {
        std::vector<GridCell> created;
        for(auto& c:cells) {
            bool plus=false,min=false;
            for(int i=0;i<=8;++i) for(int j=0;j<=8;++j) {
                const double z=J(c,.02+.96*i/8,.02+.96*j/8);
                if(z>0) plus=true; else min=true;
            }
            if(!(plus && min)) {created.push_back(c);continue;}
            // By default the cell leaves the fold in the patch, with the outward normal (Candidate::outer): the
            // bounding closes (end of the edge of regression exact, almost tangent curves seeded). Trial route
            // WKERN_KROMVOUW=deel: the cell divided along the edge of regression, as in
            // sweep/twin_rotation_polyhedron.cpp; here that leaves an open loop at the end of the edge of regression.
            const char* vchoice=std::getenv("WKERN_KROMVOUW");
            const std::string route=vchoice?vchoice:"heel";
            if(route!="deel") {GridCell e=c;e.fold=true;created.push_back(e);continue;}
            std::vector<double> vk,uk;
            bool trans=false;
            GridCell d=c;
            if(!fold_line(d,vk,uk)) {
                d=transpose(c);
                trans=true;
                if(!fold_line(d,vk,uk)) refuse("curved sweep: fold in "+c.name+" cannot be resolved");
            }
            (void)trans;
            auto U=[vk,uk](double v) {
                double numerator=0,denominator=0;
                const size_t n=vk.size()-1;
                for(size_t k=0;k<=n;++k) {
                    if(v==vk[k]) return uk[k];
                    double w=(k%2?-1.:1.)/(v-vk[k]);
                    if(k==0 || k==n) w*=.5;
                    numerator+=w*uk[k];denominator+=w;
                }
                return numerator/denominator;
            };
            const double U0=uk.front(),U1=uk.back();
            for(int flank=0;flank<2;++flank) {
                GridCell e=d;
                auto f=d.f,n=d.n;
                auto uu=[U,flank](double s,double v){const double w=U(v);return flank?w+s*(1-w):s*w;};
                e.f=[f,uu](double s,double v){return f(uu(s,v),v);};
                e.n=[n,uu](double s,double v){return n(uu(s,v),v);};
                auto part=[](Side z,double a,double b) {
                    if(z.par){auto p=z.par;z.par=[p,a,b](double w){return p(a+w*(b-a));};}
                    return z;
                };
                // side 0 runs over u (w = u), side 2 over 1-u
                if(flank==0) {
                    e.z[0]=part(d.z[0],0,U0);
                    e.z[1]=Side{};
                    e.z[2]=part(d.z[2],1-U1,1);
                } else {
                    e.z[0]=part(d.z[0],U0,1);
                    e.z[2]=part(d.z[2],0,1-U1);
                    e.z[3]=Side{};
                }
                e.name=d.name+(flank?" after fold":" before fold");
                created.push_back(e);
            }
        }
        cells=std::move(created);
    }
    for(auto& c:cells) {
        constexpr double h=1e-5;
        V3 n=cross(c.f(.5+h,.5)-c.f(.5-h,.5),c.f(.5,.5+h)-c.f(.5,.5-h));
        const double z=dot(n,c.n(.5,.5));
        if(!(std::abs(z)>0)) refuse("curved sweep: degenerate cell "+c.name);
        if(c.fold) continue;
        if(z<0) {
            auto f=c.f,nn=c.n;
            c.f=[f](double u,double v){return f(1-u,v);};
            c.n=[nn](double u,double v){return nn(1-u,v);};
            auto around=[](Side z){if(z.par){auto p=z.par;z.par=[p](double w){return p(1-w);};}return z;};
            Side z0=around(c.z[0]),z1=around(c.z[3]),z2=around(c.z[2]),z3=around(c.z[1]);
            c.z[0]=z0;c.z[1]=z1;c.z[2]=z2;c.z[3]=z3;
        }
        for(int i=0;i<=4;++i) for(int j=0;j<=4;++j) {
            const double u=.05+.9*i/4,v=.05+.9*j/4;
            V3 nn=cross(c.f(u+h,v)-c.f(u-h,v),c.f(u,v+h)-c.f(u,v-h));
            if(!(dot(nn,c.n(u,v))>0)) refuse("curved sweep: fold in "+c.name);
        }
    }
    std::map<Key,std::vector<double>> angles;
    for(auto& c:cells) for(auto& z:c.z) if(z.s[0]>=0) {
        angles[z.s].push_back(z.par(0));
        angles[z.s].push_back(z.par(1));
    }
    for(auto& [s,l]:angles) std::stable_sort(l.begin(),l.end());
    for(auto& c:cells) for(auto& z:c.z) if(z.s[0]>=0) {
        const double p0=z.par(0),p1=z.par(1);
        const double scale=std::max(1e-300,std::abs(p1-p0));
        for(double p:angles[z.s]) {
            if(!((p-p0)*(p1-p)>0)) continue;
            if(std::abs(p-p0)<1e-9*scale || std::abs(p-p1)<1e-9*scale) continue;
            z.extra.push_back(halve([&](double x){return (z.par(x)-p)*(p1>p0?1:-1);},0,1));
        }
        std::stable_sort(z.extra.begin(),z.extra.end());
        std::vector<double> w;
        for(double x:z.extra) if(w.empty() ? x>1e-9 : x-w.back()>1e-9) w.push_back(x);
        while(!w.empty() && w.back()>1-1e-9) w.pop_back();
        z.extra=w;
    }

    // ------------------------------------------------------------ bounding
    Bounding b;
    b.scale=S;
    for(auto& c:cells) {
        Candidate k;
        k.f=c.f;
        k.name=c.name;
        bool extra=false;
        for(auto& z:c.z) if(!z.extra.empty()) extra=true;
        if(extra) {
            auto append=[&](V2 p){k.domain.push_back(p);};
            append({0,0});
            for(double w:c.z[0].extra) append({w,0});
            append({1,0});
            for(double w:c.z[1].extra) append({1,w});
            append({1,1});
            for(double w:c.z[2].extra) append({1-w,1});
            append({0,1});
            for(double w:c.z[3].extra) append({0,1-w});
        }
        if(c.fold) {k.outer=c.n;k.turn_edge=true;}
        if(c.face) {
            k.d=flat();
            k.d.c=c.f(.5,.5);
            k.d.axis=unit(c.n(.5,.5));
        }
        b.patches.push_back(std::move(k));
    }
    if(curve_trace()) {
        std::cerr<<"curved sweep: "<<cells.size()<<" cells\n";
        for(auto& c:cells) {
            std::cerr<<"  "<<c.name<<" |";
            for(auto& z:c.z) {
                std::cerr<<" "<<z.s[0]<<","<<z.s[1]<<","<<z.s[2]<<","<<z.s[3]<<"+"<<z.extra.size();
                if(z.par) {std::cerr<<"["<<z.par(0);for(double w:z.extra) std::cerr<<" "<<z.par(w);std::cerr<<" "<<z.par(1)<<"]";}
            }
            std::cerr<<"\n";
        }
    }
    auto D=std::make_shared<Depth>();
    D->L=W.L;D->m=W.m;D->t0=t0;D->t1=t1;D->scale=S;
    D->make();
    b.choose=[D,S](V3 x,int) {
        const double d=(*D)(x);
        if(d>-1e-9*S) return 1;
        if(d<-1e-6*S) return -1;
        return 0;
    };
    const size_t before=shell.faces.size();
    limit(shell,b);
    // The patches are strongly skewed (the characteristic almost slides along itself): see Face::skew_mesh.
    for(size_t i=before;i<shell.faces.size();++i) shell.faces[i].skew_mesh=true;
}
}
